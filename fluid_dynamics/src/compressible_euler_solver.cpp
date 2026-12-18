#include "cfd/fluid/compressible_euler_solver.hpp"

#include <algorithm>
#include <cmath>
#include <sstream>
#include <stdexcept>

#include "cfd/fluid/fluxes.hpp"
#include "cfd/fluid/ideal_gas.hpp"
#include "cfd/fluid/inadmissible_state.hpp"

namespace cfd::fluid {

CompressibleEulerSolver::CompressibleEulerSolver(const ModelPart& fluid, double gamma,
                                                 const BoundarySettings& boundaries, FluxScheme flux)
    : fluid_(&fluid), gamma_(gamma), flux_(flux) {
    validate_gamma(gamma);
    if (!fluid.IsRoot() || !fluid.IsTopologyFrozen())
        throw std::invalid_argument("CompressibleEulerSolver: '" + fluid.FullName() +
                                    "' must be a root model part with frozen topology");
    const CellField<double> index(fluid);  // dense index map in root.CellIds() order
    cell_ids_ = fluid.CellIds();
    areas_.reserve(cell_ids_.size());
    for (CellId id : cell_ids_) areas_.push_back(fluid.GetCell(id).Area());

    faces_.reserve(fluid.FaceIds().size());
    for (FaceId fid : fluid.FaceIds()) {
        const Face& f = fluid.GetFace(fid);
        FaceData d{index.IndexOf(f.Owner()), kNone, f.Length(), f.Normal(), BoundaryType::Transmissive};
        if (f.Kind() == FaceKind::Internal)
            d.neighbour = index.IndexOf(*f.Neighbour());
        else
            d.boundary = boundaries.Get(fluid.GetConditionForFace(fid).Tag());
        faces_.push_back(d);
    }
    const bool has_farfield = std::any_of(faces_.begin(), faces_.end(), [](const FaceData& d) {
        return d.neighbour == kNone && d.boundary == BoundaryType::Farfield;
    });
    if (has_farfield) {
        if (!boundaries.FarfieldState())
            throw std::invalid_argument("CompressibleEulerSolver: far-field boundaries need a far-field state");
        farfield_ = to_conserved(*boundaries.FarfieldState(), gamma_);
    }
    residual_.resize(cell_ids_.size());
    trial_.resize(cell_ids_.size());
}

void CompressibleEulerSolver::RequireBound(const FluidSolution& solution) const {
    if (&solution.Part() != fluid_)
        throw std::invalid_argument("CompressibleEulerSolver: solution belongs to model part '" +
                                    solution.Part().FullName() + "', solver to '" + fluid_->FullName() + "'");
}

void CompressibleEulerSolver::Assemble(const std::vector<Conserved>& U, std::vector<Conserved>& R) const {
    std::fill(R.begin(), R.end(), Conserved{0.0, 0.0, 0.0, 0.0});
    for (const FaceData& f : faces_) {
        const Conserved& left = U[f.owner];
        Conserved F;
        if (f.neighbour != kNone) {
            F = numerical_flux(flux_, left, U[f.neighbour], f.normal, gamma_);
            for (std::size_t k = 0; k < 4; ++k) R[f.neighbour][k] -= f.length * F[k];
        } else if (f.boundary == BoundaryType::SlipWall) {
            F = slip_wall_flux(left, f.normal, gamma_);
        } else if (f.boundary == BoundaryType::Farfield) {
            F = numerical_flux(flux_, left, farfield_, f.normal, gamma_);
        } else {
            F = normal_flux(left, f.normal, gamma_);  // = either flux with a copied exterior state
        }
        for (std::size_t k = 0; k < 4; ++k) R[f.owner][k] += f.length * F[k];
    }
}

CellField<Conserved> CompressibleEulerSolver::ComputeResidual(const FluidSolution& solution) const {
    RequireBound(solution);
    const auto values = solution.Field().Values();
    const std::vector<Conserved> U(values.begin(), values.end());
    std::vector<Conserved> R(U.size());
    Assemble(U, R);
    CellField<Conserved> out(*fluid_);
    std::copy(R.begin(), R.end(), out.Values().begin());
    return out;
}

double CompressibleEulerSolver::EstimateDt(const FluidSolution& solution, double cfl, CellId* limiting_cell) const {
    RequireBound(solution);
    if (!(cfl > 0.0) || !std::isfinite(cfl)) throw std::invalid_argument("CFL number must be finite and positive");
    const auto U = solution.Field().Values();
    std::vector<double> rate(U.size(), 0.0);  // Σ_e A_e λ_e per cell
    for (const FaceData& f : faces_) {
        // Copied and reflected exterior states have the owner's |u.n| + c.
        double lambda = max_wave_speed(U[f.owner], f.normal, gamma_);
        if (f.neighbour != kNone) {
            lambda = std::max(lambda, max_wave_speed(U[f.neighbour], f.normal, gamma_));
            rate[f.neighbour] += f.length * lambda;
        } else if (f.boundary == BoundaryType::Farfield) {
            lambda = std::max(lambda, max_wave_speed(farfield_, f.normal, gamma_));
        }
        rate[f.owner] += f.length * lambda;
    }
    double dt = std::numeric_limits<double>::infinity();
    std::size_t worst = 0;
    for (std::size_t i = 0; i < rate.size(); ++i) {
        const double local = areas_[i] / rate[i];
        if (local < dt) {
            dt = local;
            worst = i;
        }
    }
    if (limiting_cell && !cell_ids_.empty()) *limiting_cell = cell_ids_[worst];
    return cfl * dt;
}

StepResult CompressibleEulerSolver::Advance(FluidSolution& solution, double requested_dt) {
    RequireBound(solution);
    if (!(requested_dt > 0.0) || !std::isfinite(requested_dt))
        throw std::invalid_argument("time step must be finite and positive");
    const auto U = solution.state_.Values();
    const std::vector<Conserved> old(U.begin(), U.end());
    Assemble(old, residual_);  // independent of dt: evaluate once

    double dt = requested_dt;
    std::size_t bad = 0;
    std::string reason;
    for (std::size_t retries = 0; retries <= kMaxRetries; ++retries, dt *= 0.5) {
        bool ok = true;
        for (std::size_t i = 0; i < old.size() && ok; ++i) {
            for (std::size_t k = 0; k < 4; ++k) trial_[i][k] = old[i][k] - dt * residual_[i][k] / areas_[i];
            if (auto err = admissibility_error(trial_[i], gamma_)) {
                ok = false;
                bad = i;
                reason = *err;
            }
        }
        if (ok) {
            std::copy(trial_.begin(), trial_.end(), U.begin());
            solution.time_ += dt;
            ++solution.step_;
            return {dt, retries};
        }
    }
    const Cell& cell = fluid_->GetCell(cell_ids_[bad]);
    std::ostringstream msg;
    msg.precision(10);
    msg << "no admissible step after " << kMaxRetries << " retries (requested dt " << requested_dt << ", last tried "
        << 2.0 * dt << ") at time " << solution.Time() << ": cell " << cell.Id() << " (grid " << cell.GridIndex()[0]
        << ", " << cell.GridIndex()[1] << ", centroid " << cell.Centroid()[0] << ", " << cell.Centroid()[1]
        << "): " << reason;
    throw InadmissibleState(msg.str());
}

}  // namespace cfd::fluid
