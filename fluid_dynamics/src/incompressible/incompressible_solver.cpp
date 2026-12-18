#include "cfd/fluid/incompressible/incompressible_solver.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <sstream>
#include <stdexcept>

#include "cfd/fluid/incompressible/solver_failure.hpp"

namespace cfd::fluid::incompressible {
namespace {

constexpr std::size_t kNone = ProjectionFace::kNone;

/// @brief Interpolate cell vectors to the face normal velocity of internal face `f`.
double interpolate(const ProjectionFace& f, const Vec2& uo, const Vec2& un) {
    const double wo = -(f.from_neighbour[0] * f.normal[0] + f.from_neighbour[1] * f.normal[1]) / f.distance;
    const double wn = (f.from_owner[0] * f.normal[0] + f.from_owner[1] * f.normal[1]) / f.distance;
    return (wo * uo[0] + wn * un[0]) * f.normal[0] + (wo * uo[1] + wn * un[1]) * f.normal[1];
}

}  // namespace

IncompressibleSolver::IncompressibleSolver(const ModelPart& fluid, const WallVelocities& walls,
                                           const IncompressibleOptions& options)
    : fluid_(&fluid),
      options_(options),
      geometry_(fluid, options.min_cosine),
      projection_(geometry_, options.pressure_tolerance, options.max_pressure_iterations) {
    if (!(options.density > 0.0) || !std::isfinite(options.density))
        throw std::invalid_argument("IncompressibleSolver: density must be positive and finite");
    if (!(options.viscosity >= 0.0) || !std::isfinite(options.viscosity))
        throw std::invalid_argument("IncompressibleSolver: viscosity must be non-negative and finite");
    if (!(options.mass_tolerance > 0.0))
        throw std::invalid_argument("IncompressibleSolver: mass tolerance must be positive");
    wall_velocity_.assign(geometry_.Faces().size(), Vec2{0.0, 0.0});
    const auto& ids = fluid.FaceIds();
    for (std::size_t k = 0; k < ids.size(); ++k) {
        const Face& f = fluid.GetFace(ids[k]);
        if (f.Kind() == FaceKind::Internal) continue;
        const std::string& tag = fluid.GetConditionForFace(ids[k]).Tag();
        if (!walls.Has(tag))
            throw std::invalid_argument("IncompressibleSolver: no wall velocity for boundary tag '" + tag + "'");
        const Vec2& u = walls.Get(tag);
        const double un = u[0] * f.Normal()[0] + u[1] * f.Normal()[1];
        std::ostringstream s;
        s.precision(6);
        if (f.Kind() == FaceKind::EmbeddedWall && (u[0] != 0.0 || u[1] != 0.0)) {
            s << "IncompressibleSolver: embedded wall '" << tag << "' must be stationary (velocity " << u[0] << ", "
              << u[1] << ")";
            throw std::invalid_argument(s.str());
        }
        if (std::fabs(un) > 1e-12 * std::hypot(u[0], u[1])) {
            s << "IncompressibleSolver: wall velocity (" << u[0] << ", " << u[1] << ") of '" << tag
              << "' has a normal component " << un << " on face " << ids[k]
              << "; walls are impermeable, only tangential velocities are allowed";
            throw std::invalid_argument(s.str());
        }
        wall_velocity_[k] = u;
    }
}

void IncompressibleSolver::RequireBound(const IncompressibleSolution& solution) const {
    if (&solution.Part() != fluid_)
        throw std::invalid_argument("IncompressibleSolver: solution belongs to model part '" +
                                    solution.Part().FullName() + "', solver to '" + fluid_->FullName() + "'");
}

ProjectionResult IncompressibleSolver::Initialize(IncompressibleSolution& solution) const {
    RequireBound(solution);
    const auto& faces = geometry_.Faces();
    const auto u = solution.VelocityField().Values();
    std::vector<double> q(faces.size(), 0.0);
    for (std::size_t k = 0; k < faces.size(); ++k)
        if (faces[k].neighbour != kNone) q[k] = interpolate(faces[k], u[faces[k].owner], u[faces[k].neighbour]);
    std::vector<double> p(geometry_.CellCount(), 0.0);
    const ProjectionResult r = projection_.Project(q, 1.0, p);  // pseudo step s = 1
    std::vector<Vec2> G(geometry_.CellCount());
    projection_.CellGradient(p, G);
    for (std::size_t i = 0; i < u.size(); ++i) {
        u[i][0] -= G[i][0];
        u[i][1] -= G[i][1];
    }
    std::copy(q.begin(), q.end(), solution.FaceVelocityField().Values().begin());
    std::fill(solution.PressureField().Values().begin(), solution.PressureField().Values().end(), 0.0);
    return r;
}

double IncompressibleSolver::EstimateDt(const IncompressibleSolution& solution, double cfl,
                                        CellId* limiting_cell) const {
    RequireBound(solution);
    if (!(cfl > 0.0 && cfl <= 1.0)) throw std::invalid_argument("IncompressibleSolver: cfl must be in (0, 1]");
    const auto& faces = geometry_.Faces();
    const auto q = solution.FaceVelocityField().Values();
    std::vector<double> rate(geometry_.CellCount(), 0.0);
    for (std::size_t k = 0; k < faces.size(); ++k) {
        const ProjectionFace& f = faces[k];
        const double diffusion = options_.viscosity * f.length / f.distance;
        rate[f.owner] += diffusion + f.length * std::max(q[k], 0.0);
        if (f.neighbour != kNone) rate[f.neighbour] += diffusion + f.length * std::max(-q[k], 0.0);
    }
    double dt = std::numeric_limits<double>::infinity();
    std::size_t worst = 0;
    for (std::size_t i = 0; i < rate.size(); ++i) {
        const double local = geometry_.Areas()[i] / rate[i];
        if (local < dt) {
            dt = local;
            worst = i;
        }
    }
    if (limiting_cell && !rate.empty()) *limiting_cell = fluid_->CellIds()[worst];
    return cfl * dt;
}

double IncompressibleSolver::MaxDivergence(const IncompressibleSolution& solution) const {
    RequireBound(solution);
    return projection_.MaxDivergence(solution.FaceVelocityField().Values());
}

IncompressibleStepResult IncompressibleSolver::Advance(IncompressibleSolution& solution, double dt) const {
    RequireBound(solution);
    if (!(dt > 0.0) || !std::isfinite(dt)) throw std::invalid_argument("IncompressibleSolver: dt must be finite and positive");
    const auto& faces = geometry_.Faces();
    const auto& areas = geometry_.Areas();
    const std::size_t n = areas.size();
    const auto u0 = solution.VelocityField().Values();
    const auto q0 = solution.FaceVelocityField().Values();
    const double nu = options_.viscosity;

    // A. Predictor: upwind convection by q, two-point viscous fluxes.
    std::vector<Vec2> rate(n, Vec2{0.0, 0.0});
    for (std::size_t k = 0; k < faces.size(); ++k) {
        const ProjectionFace& f = faces[k];
        const Vec2& uo = u0[f.owner];
        if (f.neighbour == kNone) {
            const Vec2& uw = wall_velocity_[k];
            const double c = nu * f.length / f.distance;
            rate[f.owner][0] += c * (uw[0] - uo[0]);
            rate[f.owner][1] += c * (uw[1] - uo[1]);
            continue;
        }
        const Vec2& un = u0[f.neighbour];
        const Vec2& up = q0[k] > 0.0 ? uo : un;
        const double mass = f.length * q0[k];  // out of the owner
        const double c = nu * f.length / f.distance;
        for (std::size_t d = 0; d < 2; ++d) {
            const double flux = mass * up[d] - c * (un[d] - uo[d]);  // out of the owner
            rate[f.owner][d] -= flux;
            rate[f.neighbour][d] += flux;
        }
    }
    std::vector<Vec2> u(n);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t d = 0; d < 2; ++d) u[i][d] = u0[i][d] + dt * rate[i][d] / areas[i];

    // B. Predicted face velocities; walls keep u_w·n = 0.
    std::vector<double> q(faces.size(), 0.0);
    for (std::size_t k = 0; k < faces.size(); ++k)
        if (faces[k].neighbour != kNone) q[k] = interpolate(faces[k], u[faces[k].owner], u[faces[k].neighbour]);

    // C, D. Pressure solve and face correction (throws before touching the solution).
    const double s = dt / options_.density;
    std::vector<double> p(solution.PressureField().Values().begin(), solution.PressureField().Values().end());
    const ProjectionResult pr = projection_.Project(q, s, p);

    // E. Consistent cell correction.
    std::vector<Vec2> G(n);
    projection_.CellGradient(p, G);
    for (std::size_t i = 0; i < n; ++i) {
        u[i][0] -= s * G[i][0];
        u[i][1] -= s * G[i][1];
    }

    // F. Mass conservation in every cell, and finite values.
    std::vector<double> net(n, 0.0), magnitude(n, 0.0);
    for (std::size_t k = 0; k < faces.size(); ++k) {
        const ProjectionFace& f = faces[k];
        net[f.owner] += f.length * q[k];
        magnitude[f.owner] += f.length * std::fabs(q[k]);
        if (f.neighbour != kNone) {
            net[f.neighbour] -= f.length * q[k];
            magnitude[f.neighbour] += f.length * std::fabs(q[k]);
        }
    }
    const double scale = *std::max_element(magnitude.begin(), magnitude.end());
    for (std::size_t i = 0; i < n; ++i) {
        const bool finite = std::isfinite(u[i][0]) && std::isfinite(u[i][1]) && std::isfinite(p[i]);
        if (!finite || std::fabs(net[i]) > options_.mass_tolerance * scale) {
            std::ostringstream m;
            m << "IncompressibleSolver: step at time " << solution.Time() << " (dt " << dt << ") failed in cell "
              << fluid_->CellIds()[i] << ": "
              << (finite ? "net mass flux " + std::to_string(net[i]) + " exceeds the mass tolerance"
                         : std::string("non-finite velocity or pressure"));
            throw SolverFailure(m.str());
        }
    }

    std::copy(u.begin(), u.end(), u0.begin());
    std::copy(q.begin(), q.end(), q0.begin());
    std::copy(p.begin(), p.end(), solution.PressureField().Values().begin());
    solution.time_ += dt;
    ++solution.step_;
    return {dt, pr.iterations, pr.residual, pr.max_divergence_before, pr.max_divergence_after};
}

}  // namespace cfd::fluid::incompressible
