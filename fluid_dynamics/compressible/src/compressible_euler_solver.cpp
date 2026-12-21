#include "cfd/fluid/compressible/compressible_euler_solver.hpp"

#include <algorithm>
#include <cmath>
#include <sstream>
#include <stdexcept>

#include "cfd/core/parallel.hpp"
#include "cfd/fluid/compressible/fluxes.hpp"
#include "cfd/fluid/compressible/ideal_gas.hpp"
#include "cfd/fluid/compressible/inadmissible_state.hpp"

namespace cfd::fluid::compressible {

CompressibleEulerSolver::CompressibleEulerSolver(const ModelPart& fluid, double gamma,
                                                 const BoundarySettings& boundaries,
                                                 const SolverOptions& options)
    : fluid_(&fluid), gamma_(gamma), options_(options) {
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
        const Vec2& xf = f.Centroid();
        const Vec2& xo = fluid.GetCell(f.Owner()).Centroid();
        FaceData d{index.IndexOf(f.Owner()), kNone, f.Length(), f.Normal(), BoundaryType::Transmissive,
                   {xf[0] - xo[0], xf[1] - xo[1]}, {0.0, 0.0}};
        if (f.Kind() == FaceKind::Internal) {
            d.neighbour = index.IndexOf(*f.Neighbour());
            const Vec2& xn = fluid.GetCell(*f.Neighbour()).Centroid();
            d.from_neighbour = {xf[0] - xn[0], xf[1] - xn[1]};
        }
        else
            d.boundary = boundaries.Get(fluid.GetConditionForFace(fid).Tag());
        faces_.push_back(d);
    }
    const bool has_farfield = std::any_of(faces_.begin(), faces_.end(), [](const FaceData& d) {
        return d.neighbour == kNone &&
               (d.boundary == BoundaryType::Farfield || d.boundary == BoundaryType::Characteristic);
    });
    if (has_farfield) {
        if (!boundaries.FarfieldState())
            throw std::invalid_argument("CompressibleEulerSolver: far-field boundaries need a far-field state");
        farfield_ = to_conserved(*boundaries.FarfieldState(), gamma_);
    }
    const std::size_t n = cell_ids_.size();
    cell_faces_ = CellFaces(n, faces_);
    residual_.resize(n);
    stage_residual_.resize(n);
    stage_.resize(n);
    trial_.resize(n);

    // Least-squares matrices M = Σ w d dᵀ (w = 1/|d|²) over internal faces; store M⁻¹.
    std::vector<std::array<double, 3>> M(n, {0.0, 0.0, 0.0});
    for (const FaceData& f : faces_) {
        if (f.neighbour == kNone) continue;
        const Vec2 d{f.from_owner[0] - f.from_neighbour[0], f.from_owner[1] - f.from_neighbour[1]};
        const double w = 1.0 / (d[0] * d[0] + d[1] * d[1]);
        for (std::size_t c : {f.owner, f.neighbour}) {
            M[c][0] += w * d[0] * d[0];
            M[c][1] += w * d[0] * d[1];
            M[c][2] += w * d[1] * d[1];
        }
    }
    lsq_.assign(n, {0.0, 0.0, 0.0});
    for (std::size_t i = 0; i < n; ++i) {
        const double det = M[i][0] * M[i][2] - M[i][1] * M[i][1];  // dimensionless (unit-vector sums)
        if (det > 1e-8) lsq_[i] = {M[i][2] / det, -M[i][1] / det, M[i][0] / det};
    }
}

void CompressibleEulerSolver::RequireBound(const FluidSolution& solution) const {
    if (&solution.Part() != fluid_)
        throw std::invalid_argument("CompressibleEulerSolver: solution belongs to model part '" +
                                    solution.Part().FullName() + "', solver to '" + fluid_->FullName() + "'");
}

void CompressibleEulerSolver::Reconstruct(const std::vector<Conserved>& U) const {
    const std::size_t n = U.size();
    prim_.resize(n);
    grad_.resize(n);
    parallel_for(n, [&](std::size_t i) {
        const Primitive w = to_primitive(U[i], gamma_);
        prim_[i] = {w.rho, w.u, w.v, w.p};
    });
    parallel_for(n, [&](std::size_t i) {
        Values lo = prim_[i], hi = prim_[i];
        std::array<Vec2, 4> rhs{};
        for (const CellFace& e : cell_faces_.Of(i)) {
            const FaceData& f = faces_[e.face];
            if (f.neighbour == kNone) continue;
            const std::size_t o = f.owner, m = f.neighbour, other = e.owner ? m : o;
            const Vec2 d{f.from_owner[0] - f.from_neighbour[0], f.from_owner[1] - f.from_neighbour[1]};  // x_m - x_o
            const double w = 1.0 / (d[0] * d[0] + d[1] * d[1]);
            for (std::size_t k = 0; k < 4; ++k) {
                const double diff = w * (prim_[m][k] - prim_[o][k]);  // same for both cells: both signs flip
                rhs[k][0] += diff * d[0];
                rhs[k][1] += diff * d[1];
                lo[k] = std::min(lo[k], prim_[other][k]);
                hi[k] = std::max(hi[k], prim_[other][k]);
            }
        }
        const auto& M = lsq_[i];
        std::array<Vec2, 4>& g = grad_[i];
        for (std::size_t k = 0; k < 4; ++k)
            g[k] = {M[0] * rhs[k][0] + M[1] * rhs[k][1], M[1] * rhs[k][0] + M[2] * rhs[k][1]};
        // Barth-Jespersen: the largest phi in [0, 1] keeping every face value of the
        // cell within [lo, hi] of the cell and its neighbours.
        Values phi{1.0, 1.0, 1.0, 1.0};
        for (const CellFace& e : cell_faces_.Of(i)) {
            const Vec2& d = e.owner ? faces_[e.face].from_owner : faces_[e.face].from_neighbour;
            for (std::size_t k = 0; k < 4; ++k) {
                const double delta = g[k][0] * d[0] + g[k][1] * d[1];
                if (delta > 0.0)
                    phi[k] = std::min(phi[k], (hi[k] - prim_[i][k]) / delta);
                else if (delta < 0.0)
                    phi[k] = std::min(phi[k], (lo[k] - prim_[i][k]) / delta);
            }
        }
        for (std::size_t k = 0; k < 4; ++k) {
            g[k][0] *= phi[k];
            g[k][1] *= phi[k];
        }
    });
}

Conserved CompressibleEulerSolver::FaceState(const std::vector<Conserved>& U, std::size_t i, const Vec2& d) const {
    if (options_.reconstruction == Reconstruction::Constant) return U[i];
    Values w = prim_[i];
    for (std::size_t k = 0; k < 4; ++k) w[k] += grad_[i][k][0] * d[0] + grad_[i][k][1] * d[1];
    if (!(w[0] > 0.0) || !(w[3] > 0.0)) return U[i];
    return to_conserved({w[0], w[1], w[2], w[3]}, gamma_);
}

void CompressibleEulerSolver::Assemble(const std::vector<Conserved>& U, std::vector<Conserved>& R) const {
    if (options_.reconstruction == Reconstruction::Linear) Reconstruct(U);
    flux_.resize(faces_.size());
    parallel_for(faces_.size(), [&](std::size_t j) {
        const FaceData& f = faces_[j];
        const Conserved left = FaceState(U, f.owner, f.from_owner);
        Conserved F;
        if (f.neighbour != kNone) {
            F = numerical_flux(options_.flux, left, FaceState(U, f.neighbour, f.from_neighbour), f.normal, gamma_);
        } else if (f.boundary == BoundaryType::SlipWall) {
            F = slip_wall_flux(left, f.normal, gamma_, options_.wall_pressure);
        } else if (f.boundary == BoundaryType::Farfield) {
            F = numerical_flux(options_.flux, left, farfield_, f.normal, gamma_);
        } else if (f.boundary == BoundaryType::Characteristic) {
            F = normal_flux(characteristic_boundary_state(left, farfield_, f.normal, gamma_), f.normal, gamma_);
        } else {
            F = normal_flux(left, f.normal, gamma_);  // = either flux with a copied exterior state
        }
        for (std::size_t k = 0; k < 4; ++k) flux_[j][k] = f.length * F[k];
    });
    parallel_for(R.size(), [&](std::size_t i) {
        Conserved sum{0.0, 0.0, 0.0, 0.0};
        for (const CellFace& e : cell_faces_.Of(i))
            for (std::size_t k = 0; k < 4; ++k) sum[k] += e.owner ? flux_[e.face][k] : -flux_[e.face][k];
        R[i] = sum;
    });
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
    std::vector<double> wave(faces_.size());  // A_e λ_e per face
    parallel_for(faces_.size(), [&](std::size_t j) {
        const FaceData& f = faces_[j];
        // Copied and reflected exterior states have the owner's |u.n| + c.
        double lambda = max_wave_speed(U[f.owner], f.normal, gamma_);
        if (f.neighbour != kNone)
            lambda = std::max(lambda, max_wave_speed(U[f.neighbour], f.normal, gamma_));
        else if (f.boundary == BoundaryType::Farfield || f.boundary == BoundaryType::Characteristic)
            lambda = std::max(lambda, max_wave_speed(farfield_, f.normal, gamma_));
        wave[j] = f.length * lambda;
    });
    std::vector<double> step(U.size());
    parallel_for(U.size(), [&](std::size_t i) {
        double rate = 0.0;
        for (const CellFace& e : cell_faces_.Of(i)) rate += wave[e.face];
        step[i] = areas_[i] / rate;
    });
    double dt = std::numeric_limits<double>::infinity();
    std::size_t worst = 0;
    for (std::size_t i = 0; i < step.size(); ++i)
        if (step[i] < dt) {
            dt = step[i];
            worst = i;
        }
    if (limiting_cell && !cell_ids_.empty()) *limiting_cell = cell_ids_[worst];
    return cfl * dt;
}

bool CompressibleEulerSolver::Admissible(const std::vector<Conserved>& states, std::size_t& bad,
                                         std::string& reason) const {
    if (parallel_sum(states.size(), [&](std::size_t i) { return is_admissible(states[i], gamma_) ? 0.0 : 1.0; }) == 0.0)
        return true;
    for (std::size_t i = 0; i < states.size(); ++i)
        if (auto err = admissibility_error(states[i], gamma_)) {
            bad = i;
            reason = *err;
            return false;
        }
    return true;
}

StepResult CompressibleEulerSolver::Advance(FluidSolution& solution, double requested_dt) {
    RequireBound(solution);
    if (!(requested_dt > 0.0) || !std::isfinite(requested_dt))
        throw std::invalid_argument("time step must be finite and positive");
    const auto U = solution.state_.Values();
    const std::vector<Conserved> old(U.begin(), U.end());
    Assemble(old, residual_);  // independent of dt: evaluate once
    const bool two_stage = options_.integrator == TimeIntegrator::SspRk2;

    double dt = requested_dt;
    std::size_t bad = kNone;
    std::string reason;
    for (std::size_t retries = 0; retries <= kMaxRetries; ++retries, dt *= 0.5) {
        // Stage 1 (forward Euler): U1 = U0 - dt R(U0) / V.
        parallel_for(old.size(), [&](std::size_t i) {
            for (std::size_t k = 0; k < 4; ++k) stage_[i][k] = old[i][k] - dt * residual_[i][k] / areas_[i];
        });
        if (!Admissible(stage_, bad, reason)) continue;
        if (two_stage) {
            // Stage 2 (Heun): U = (U0 + U1 - dt R(U1) / V) / 2.
            try {
                Assemble(stage_, stage_residual_);
            } catch (const InadmissibleState& e) {  // e.g. wall pressure of the stage state
                bad = kNone;
                reason = e.what();
                continue;
            }
            parallel_for(old.size(), [&](std::size_t i) {
                for (std::size_t k = 0; k < 4; ++k)
                    trial_[i][k] = 0.5 * (old[i][k] + stage_[i][k] - dt * stage_residual_[i][k] / areas_[i]);
            });
            if (!Admissible(trial_, bad, reason)) continue;
        }
        const std::vector<Conserved>& next = two_stage ? trial_ : stage_;
        std::copy(next.begin(), next.end(), U.begin());
        solution.time_ += dt;
        ++solution.step_;
        return {dt, retries};
    }
    std::ostringstream msg;
    msg.precision(10);
    msg << "no admissible step after " << kMaxRetries << " retries (requested dt " << requested_dt << ", last tried "
        << 2.0 * dt << ") at time " << solution.Time();
    if (bad != kNone) {
        const Cell& cell = fluid_->GetCell(cell_ids_[bad]);
        msg << ": cell " << cell.Id() << " (grid " << cell.GridIndex()[0] << ", " << cell.GridIndex()[1]
            << ", centroid " << cell.Centroid()[0] << ", " << cell.Centroid()[1] << ")";
    }
    msg << ": " << reason;
    throw InadmissibleState(msg.str());
}

}  // namespace cfd::fluid::compressible
