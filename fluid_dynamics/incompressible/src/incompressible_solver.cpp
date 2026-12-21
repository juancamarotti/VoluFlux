#include "cfd/fluid/incompressible/incompressible_solver.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <sstream>
#include <stdexcept>

#include "cfd/core/parallel.hpp"
#include "cfd/fluid/incompressible/solver_failure.hpp"
#include "cfd/fluid/incompressible/wall_distance.hpp"

namespace cfd::fluid::incompressible {
namespace {

constexpr std::size_t kNone = ProjectionFace::kNone;

using Kind = IncompressibleBoundaries::Kind;

/// @brief Per face (FaceIds() order): the outflow pressure, NaN elsewhere.
/// @throws std::invalid_argument for a boundary tag without a condition.
std::vector<double> outflow_pressures(const ModelPart& fluid, const IncompressibleBoundaries& boundaries) {
    const auto& ids = fluid.FaceIds();
    std::vector<double> p(ids.size(), std::numeric_limits<double>::quiet_NaN());
    for (std::size_t k = 0; k < ids.size(); ++k) {
        if (fluid.GetFace(ids[k]).Kind() == FaceKind::Internal) continue;
        const std::string& tag = fluid.GetConditionForFace(ids[k]).Tag();
        if (!boundaries.Has(tag))
            throw std::invalid_argument("IncompressibleSolver: no boundary condition for tag '" + tag + "'");
        const IncompressibleBoundaries::Boundary& b = boundaries.Get(tag);
        if (b.kind == Kind::Outflow && fluid.GetFace(ids[k]).Kind() == FaceKind::OuterBoundary) p[k] = b.pressure;
    }
    return p;
}

/// @brief Interpolate cell vectors to the face normal velocity of internal face `f`.
double interpolate(const ProjectionFace& f, const Vec2& uo, const Vec2& un) {
    const double wo = -(f.from_neighbour[0] * f.normal[0] + f.from_neighbour[1] * f.normal[1]) / f.distance;
    const double wn = (f.from_owner[0] * f.normal[0] + f.from_owner[1] * f.normal[1]) / f.distance;
    return (wo * uo[0] + wn * un[0]) * f.normal[0] + (wo * uo[1] + wn * un[1]) * f.normal[1];
}

}  // namespace

IncompressibleSolver::IncompressibleSolver(const ModelPart& fluid, const IncompressibleBoundaries& boundaries,
                                           const IncompressibleOptions& options)
    : fluid_(&fluid),
      options_(options),
      geometry_(fluid, options.min_cosine),
      projection_(geometry_, options.pressure_tolerance, options.max_pressure_iterations,
                  outflow_pressures(fluid, boundaries), options.preconditioner) {
    if (!(options.density > 0.0) || !std::isfinite(options.density))
        throw std::invalid_argument("IncompressibleSolver: density must be positive and finite");
    if (!(options.viscosity >= 0.0) || !std::isfinite(options.viscosity))
        throw std::invalid_argument("IncompressibleSolver: viscosity must be non-negative and finite");
    if (!(options.mass_tolerance > 0.0))
        throw std::invalid_argument("IncompressibleSolver: mass tolerance must be positive");
    if (options.convection == IncompressibleOptions::Convection::Linear &&
        options.integrator != IncompressibleOptions::TimeIntegrator::SspRk2)
        throw std::invalid_argument(
            "IncompressibleSolver: linear convection needs the SspRk2 integrator (forward Euler is unstable with it)");
    kind_.assign(geometry_.Faces().size(), Kind::Wall);
    boundary_.assign(geometry_.Faces().size(), IncompressibleBoundaries::Boundary{});
    for (std::size_t k = 0; options.skew_correction && k < geometry_.Faces().size(); ++k) {
        const ProjectionFace& f = geometry_.Faces()[k];
        if (f.neighbour == kNone) continue;
        const double wn = (f.from_owner[0] * f.normal[0] + f.from_owner[1] * f.normal[1]) / f.distance;
        SkewFace s{k, wn, {0.0, 0.0}, {0.0, 0.0}};
        for (std::size_t d = 0; d < 2; ++d) {
            s.gradient[d] = f.normal[d] - (f.from_owner[d] - f.from_neighbour[d]) / f.distance;
            s.offset[d] = (1.0 - wn) * f.from_owner[d] + wn * f.from_neighbour[d];
        }
        if (std::hypot(s.gradient[0], s.gradient[1]) > 1e-10 || std::hypot(s.offset[0], s.offset[1]) > 1e-10 * f.length)
            skew_.push_back(s);
    }
    for (const SkewFace& s : skew_)
        for (const std::size_t i : {geometry_.Faces()[s.face].owner, geometry_.Faces()[s.face].neighbour})
            skew_cells_.push_back(i);
    std::sort(skew_cells_.begin(), skew_cells_.end());
    skew_cells_.erase(std::unique(skew_cells_.begin(), skew_cells_.end()), skew_cells_.end());
    face_centroid_.reserve(geometry_.Faces().size());
    for (FaceId id : fluid.FaceIds()) face_centroid_.push_back(fluid.GetFace(id).Centroid());
    const auto& ids = fluid.FaceIds();
    for (std::size_t k = 0; k < ids.size(); ++k) {
        const Face& f = fluid.GetFace(ids[k]);
        if (f.Kind() == FaceKind::Internal) continue;
        const std::string& tag = fluid.GetConditionForFace(ids[k]).Tag();
        const IncompressibleBoundaries::Boundary& b = boundaries.Get(tag);  // exists: checked by outflow_pressures
        const Vec2 u = b.VelocityAt(f.Centroid(), 0.0);
        std::ostringstream s;
        s.precision(6);
        if (f.Kind() == FaceKind::EmbeddedWall) solid_faces_.push_back(k);
        if (f.Kind() == FaceKind::EmbeddedWall && (b.kind != Kind::Wall || u[0] != 0.0 || u[1] != 0.0)) {
            s << "IncompressibleSolver: embedded wall '" << tag << "' must be a stationary wall";
            throw std::invalid_argument(s.str());
        }
        const double un = u[0] * f.Normal()[0] + u[1] * f.Normal()[1];
        if (b.kind == Kind::Wall && std::fabs(un) > 1e-12 * std::hypot(u[0], u[1])) {
            s << "IncompressibleSolver: wall velocity (" << u[0] << ", " << u[1] << ") of '" << tag
              << "' has a normal component " << un << " on face " << ids[k]
              << "; walls are impermeable, only tangential velocities are allowed";
            throw std::invalid_argument(s.str());
        }
        kind_[k] = b.kind;
        boundary_[k] = b;
    }
    if (options.turbulence == IncompressibleOptions::Turbulence::SpalartAllmaras) {
        if (!(options.inflow_turbulence > 0.0) || !std::isfinite(options.inflow_turbulence))
            throw std::invalid_argument("IncompressibleSolver: the inflow turbulence must be positive and finite");
        turbulence_.emplace(options.viscosity);
        std::vector<std::size_t> walls;
        for (std::size_t k : geometry_.BoundaryFaces())
            if (kind_[k] == Kind::Wall) walls.push_back(k);
        wall_distance_ = wall_distances(fluid, walls);
    }
}

void IncompressibleSolver::RequireBound(const IncompressibleSolution& solution) const {
    if (&solution.Part() != fluid_)
        throw std::invalid_argument("IncompressibleSolver: solution belongs to model part '" +
                                    solution.Part().FullName() + "', solver to '" + fluid_->FullName() + "'");
}

ProjectionResult IncompressibleSolver::Initialize(IncompressibleSolution& solution) const {
    RequireBound(solution);
    const auto u = solution.VelocityField().Values();
    std::vector<double> q = FaceVelocities(u, BoundaryVelocities(solution.Time()));
    std::vector<double> p(geometry_.CellCount(), 0.0);
    const ProjectionResult r = projection_.Project(q, 1.0, p, true);  // pseudo step s = 1, p_out = 0
    std::vector<Vec2> G(geometry_.CellCount());
    projection_.CellGradient(p, G, true);
    for (std::size_t i = 0; i < u.size(); ++i) {
        u[i][0] -= G[i][0];
        u[i][1] -= G[i][1];
    }
    std::copy(q.begin(), q.end(), solution.FaceVelocityField().Values().begin());
    std::fill(solution.PressureField().Values().begin(), solution.PressureField().Values().end(), 0.0);
    std::fill(solution.TurbulenceField().Values().begin(), solution.TurbulenceField().Values().end(),
              turbulence_ ? options_.inflow_turbulence * options_.viscosity : 0.0);
    return r;
}

std::vector<Vec2> IncompressibleSolver::BoundaryVelocities(double t) const {
    std::vector<Vec2> ub(kind_.size(), Vec2{0.0, 0.0});
    for (std::size_t k : geometry_.BoundaryFaces())
        if (kind_[k] != Kind::Outflow)
            ub[k] = boundary_[k].VelocityAt(face_centroid_[k], t);
    return ub;
}

std::vector<double> IncompressibleSolver::FaceVelocities(std::span<const Vec2> u, std::span<const Vec2> ub) const {
    const auto& faces = geometry_.Faces();
    std::vector<double> q(faces.size(), 0.0);
    parallel_for(faces.size(), [&](std::size_t k) {
        const ProjectionFace& f = faces[k];
        if (f.neighbour != kNone) {
            q[k] = interpolate(f, u[f.owner], u[f.neighbour]);
            return;
        }
        const Vec2& v = kind_[k] == Kind::Outflow ? u[f.owner] : ub[k];
        q[k] = kind_[k] == Kind::Wall ? 0.0 : v[0] * f.normal[0] + v[1] * f.normal[1];
    });
    if (!skew_.empty()) {  // move the interpolated velocity from the centroid line to the face centroid
        const auto g = SkewCellGradients(u, ub);
        for (const SkewFace& s : skew_) {
            const ProjectionFace& f = faces[s.face];
            for (std::size_t d = 0; d < 2; ++d)
                for (std::size_t e = 0; e < 2; ++e)
                    q[s.face] += f.normal[d] * s.offset[e] *
                                 ((1.0 - s.weight) * g[f.owner][d][e] + s.weight * g[f.neighbour][d][e]);
        }
    }
    return q;
}

std::array<Vec2, 2> IncompressibleSolver::GradientOf(std::size_t i, std::span<const Vec2> u, std::span<const Vec2> ub,
                                                     bool limited) const {
    const auto& faces = geometry_.Faces();
    const auto cell_faces = geometry_.FacesOfCells().Of(i);
    std::array<double, 3> m{0.0, 0.0, 0.0};  // weighted normal matrix: xx, xy, yy
    std::array<Vec2, 2> rhs{Vec2{0.0, 0.0}, Vec2{0.0, 0.0}}, g = rhs;
    Vec2 lo = u[i], hi = u[i];
    for (const CellFace& e : cell_faces) {
        const ProjectionFace& f = faces[e.face];
        Vec2 dx = f.from_owner, value = ub[e.face];  // wall or inflow value at the face centroid
        if (f.neighbour != kNone) {
            const Vec2 line{f.from_owner[0] - f.from_neighbour[0], f.from_owner[1] - f.from_neighbour[1]};  // x_N − x_O
            dx = e.owner ? line : Vec2{-line[0], -line[1]};
            value = u[e.owner ? f.neighbour : f.owner];
        } else if (kind_[e.face] == Kind::Outflow) {
            continue;
        }
        const double w = 1.0 / (dx[0] * dx[0] + dx[1] * dx[1]);
        m[0] += w * dx[0] * dx[0];
        m[1] += w * dx[0] * dx[1];
        m[2] += w * dx[1] * dx[1];
        for (std::size_t d = 0; d < 2; ++d) {
            const double du = value[d] - u[i][d];
            rhs[d][0] += w * dx[0] * du;
            rhs[d][1] += w * dx[1] * du;
            lo[d] = std::min(lo[d], value[d]);
            hi[d] = std::max(hi[d], value[d]);
        }
    }
    const double det = m[0] * m[2] - m[1] * m[1];
    if (!(det > 1e-12 * m[0] * m[2])) return g;  // degenerate stencil: first order
    for (std::size_t d = 0; d < 2; ++d)
        g[d] = {(m[2] * rhs[d][0] - m[1] * rhs[d][1]) / det, (m[0] * rhs[d][1] - m[1] * rhs[d][0]) / det};
    if (!limited) return g;
    // Barth-Jespersen: no reconstructed face value outside the neighbour range.
    Vec2 phi{1.0, 1.0};
    for (const CellFace& e : cell_faces) {
        const Vec2& r = e.owner ? faces[e.face].from_owner : faces[e.face].from_neighbour;
        for (std::size_t d = 0; d < 2; ++d) {
            const double delta = g[d][0] * r[0] + g[d][1] * r[1];
            if (delta > 0.0)
                phi[d] = std::min(phi[d], (hi[d] - u[i][d]) / delta);
            else if (delta < 0.0)
                phi[d] = std::min(phi[d], (lo[d] - u[i][d]) / delta);
        }
    }
    for (std::size_t d = 0; d < 2; ++d) {
        g[d][0] *= std::max(phi[d], 0.0);
        g[d][1] *= std::max(phi[d], 0.0);
    }
    return g;
}

std::vector<std::array<Vec2, 2>> IncompressibleSolver::LimitedGradients(std::span<const Vec2> u,
                                                                        std::span<const Vec2> ub) const {
    std::vector<std::array<Vec2, 2>> g(u.size());
    parallel_for(u.size(), [&](std::size_t i) { g[i] = GradientOf(i, u, ub, true); });
    return g;
}

std::vector<std::array<Vec2, 2>> IncompressibleSolver::SkewCellGradients(std::span<const Vec2> u,
                                                                         std::span<const Vec2> ub) const {
    std::vector<std::array<Vec2, 2>> g(u.size());
    for (std::size_t i : skew_cells_) g[i] = GradientOf(i, u, ub, false);
    return g;
}

std::vector<Vec2> IncompressibleSolver::Rates(std::span<const Vec2> u, std::span<const double> q,
                                              std::span<const Vec2> ub, std::span<const double> diffusivity) const {
    const auto& faces = geometry_.Faces();
    const auto nu = [&](std::size_t k) { return diffusivity.empty() ? options_.viscosity : diffusivity[k]; };
    const bool linear = options_.convection == IncompressibleOptions::Convection::Linear;
    const std::vector<std::array<Vec2, 2>> g = linear ? LimitedGradients(u, ub) : std::vector<std::array<Vec2, 2>>{};
    const auto value = [&](std::size_t i, const Vec2& r) {
        if (!linear) return u[i];
        return Vec2{u[i][0] + g[i][0][0] * r[0] + g[i][0][1] * r[1], u[i][1] + g[i][1][0] * r[0] + g[i][1][1] * r[1]};
    };
    std::vector<Vec2> flux(faces.size());  // out of the owner
    parallel_for(faces.size(), [&](std::size_t k) {
        const ProjectionFace& f = faces[k];
        const Vec2& uo = u[f.owner];
        const double mass = f.length * q[k];  // out of the owner; 0 on walls
        if (f.neighbour == kNone) {
            const double c = kind_[k] == Kind::Outflow ? 0.0 : nu(k) * f.length / f.distance;
            const Vec2 up = kind_[k] == Kind::Inflow ? ub[k] : value(f.owner, f.from_owner);
            for (std::size_t d = 0; d < 2; ++d) flux[k][d] = mass * up[d] - c * (ub[k][d] - uo[d]);
            return;
        }
        const Vec2& un = u[f.neighbour];
        const Vec2 up = q[k] > 0.0 ? value(f.owner, f.from_owner) : value(f.neighbour, f.from_neighbour);
        const double c = nu(k) * f.length / f.distance;
        for (std::size_t d = 0; d < 2; ++d) flux[k][d] = mass * up[d] - c * (un[d] - uo[d]);
    });
    std::vector<Vec2> rate(u.size());
    parallel_for(u.size(), [&](std::size_t i) {
        Vec2 sum{0.0, 0.0};
        for (const CellFace& e : geometry_.FacesOfCells().Of(i))
            for (std::size_t d = 0; d < 2; ++d) sum[d] += e.owner ? -flux[e.face][d] : flux[e.face][d];
        rate[i] = sum;
    });
    if (!skew_.empty() && options_.viscosity > 0.0) {  // viscous flux missed by the two-point gradient
        const auto gu = SkewCellGradients(u, ub);
        for (const SkewFace& s : skew_) {
            const ProjectionFace& f = faces[s.face];
            for (std::size_t d = 0; d < 2; ++d)
                for (std::size_t e = 0; e < 2; ++e) {
                    const double missed = nu(s.face) * f.length * s.gradient[e] *
                                          ((1.0 - s.weight) * gu[f.owner][d][e] + s.weight * gu[f.neighbour][d][e]);
                    rate[f.owner][d] += missed;
                    rate[f.neighbour][d] -= missed;
                }
        }
    }
    return rate;
}

std::vector<double> IncompressibleSolver::FaceValues(std::span<const double> cell, double inflow) const {
    const auto& faces = geometry_.Faces();
    std::vector<double> value(faces.size());
    parallel_for(faces.size(), [&](std::size_t k) {
        const ProjectionFace& f = faces[k];
        if (f.neighbour == kNone) {
            value[k] = kind_[k] == Kind::Wall ? 0.0 : kind_[k] == Kind::Inflow ? inflow : cell[f.owner];
            return;
        }
        const double wn = (f.from_owner[0] * f.normal[0] + f.from_owner[1] * f.normal[1]) / f.distance;
        value[k] = (1.0 - wn) * cell[f.owner] + wn * cell[f.neighbour];
    });
    return value;
}

std::vector<double> IncompressibleSolver::TurbulenceDiffusivity(std::span<const double> nu_tilde) const {
    std::vector<double> d = FaceValues(nu_tilde, options_.inflow_turbulence * options_.viscosity);
    for (double& v : d) v = (options_.viscosity + v) / SpalartAllmaras::kSigma;
    return d;
}

void IncompressibleSolver::Stage(std::vector<Vec2>& u, std::vector<double>& nu_tilde, std::span<const double> q,
                                 std::span<const Vec2> ub, double dt) const {
    const auto& faces = geometry_.Faces();
    const auto& areas = geometry_.Areas();
    const std::size_t n = areas.size();
    const auto advance = [&](const std::vector<Vec2>& rate) {
        parallel_for(n, [&](std::size_t i) {
            for (std::size_t d = 0; d < 2; ++d) u[i][d] += dt * rate[i][d] / areas[i];
        });
    };
    if (!turbulence_) return advance(Rates(u, q, ub, {}));

    const double inflow = options_.inflow_turbulence * options_.viscosity;
    std::vector<std::array<Vec2, 2>> gradient(n);
    std::vector<double> eddy(n);
    parallel_for(n, [&](std::size_t i) {
        gradient[i] = GradientOf(i, u, ub, false);
        eddy[i] = turbulence_->EddyViscosity(nu_tilde[i]);
    });

    // Turbulence equation. ν̃ travels as the first component of a vector, so
    // that it uses the convection, diffusion and gradients of the velocity.
    std::vector<Vec2> t(n), tb(faces.size(), Vec2{0.0, 0.0});
    for (std::size_t i = 0; i < n; ++i) t[i] = {nu_tilde[i], 0.0};
    for (std::size_t k : geometry_.BoundaryFaces())
        if (kind_[k] == Kind::Inflow) tb[k] = {inflow, 0.0};
    const std::vector<Vec2> transport = Rates(t, q, tb, TurbulenceDiffusivity(nu_tilde));
    std::vector<double> next(n);
    parallel_for(n, [&](std::size_t i) {
        const double omega = std::fabs(gradient[i][1][0] - gradient[i][0][1]), d = wall_distance_[i];
        const Vec2 g = GradientOf(i, t, tb, false)[0];
        const double source = turbulence_->Production(nu_tilde[i], omega, d) +
                              SpalartAllmaras::kCb2 / SpalartAllmaras::kSigma * (g[0] * g[0] + g[1] * g[1]);
        const double value = nu_tilde[i] + dt * (transport[i][0] / areas[i] + source);
        // Destruction is point-implicit. The skewness correction could undershoot 0.
        next[i] = std::max(value, 0.0) / (1.0 + dt * turbulence_->DestructionRate(nu_tilde[i], omega, d));
    });

    // Momentum with ν + ν_t, plus the transposed gradient ν_t ∇uᵀ·n (for a
    // constant viscosity it vanishes in divergence-free flow).
    const std::vector<double> eddy_face = FaceValues(eddy, turbulence_->EddyViscosity(inflow));
    std::vector<double> viscosity = eddy_face;
    for (double& v : viscosity) v += options_.viscosity;
    std::vector<Vec2> rate = Rates(u, q, ub, viscosity), transposed(faces.size(), Vec2{0.0, 0.0});
    parallel_for(faces.size(), [&](std::size_t k) {
        const ProjectionFace& f = faces[k];
        if (eddy_face[k] == 0.0) return;
        const bool open = f.neighbour == kNone;
        const double wn = open ? 0.0 : (f.from_owner[0] * f.normal[0] + f.from_owner[1] * f.normal[1]) / f.distance;
        const auto& go = gradient[f.owner];
        const auto& gn = gradient[open ? f.owner : f.neighbour];
        for (std::size_t d = 0; d < 2; ++d)
            for (std::size_t e = 0; e < 2; ++e)
                transposed[k][d] += eddy_face[k] * f.length * f.normal[e] * ((1.0 - wn) * go[e][d] + wn * gn[e][d]);
    });
    parallel_for(n, [&](std::size_t i) {
        for (const CellFace& e : geometry_.FacesOfCells().Of(i))
            for (std::size_t d = 0; d < 2; ++d) rate[i][d] += e.owner ? transposed[e.face][d] : -transposed[e.face][d];
    });
    advance(rate);
    nu_tilde = std::move(next);
}

double IncompressibleSolver::EstimateDt(const IncompressibleSolution& solution, double cfl,
                                        CellId* limiting_cell) const {
    RequireBound(solution);
    if (!(cfl > 0.0 && cfl <= 1.0)) throw std::invalid_argument("IncompressibleSolver: cfl must be in (0, 1]");
    const auto& faces = geometry_.Faces();
    const auto q = solution.FaceVelocityField().Values();
    // Limited linear reconstruction keeps each forward-Euler stage bounded for half the upwind step.
    const double convection = options_.convection == IncompressibleOptions::Convection::Linear ? 2.0 : 1.0;
    const std::vector<double> diffusivity =
        turbulence_ ? TurbulenceDiffusivity(solution.TurbulenceField().Values()) : std::vector<double>{};
    std::vector<double> step(geometry_.CellCount());
    parallel_for(step.size(), [&](std::size_t i) {
        double rate = 0.0;
        for (const CellFace& e : geometry_.FacesOfCells().Of(i)) {
            const ProjectionFace& f = faces[e.face];
            const bool outflow = f.neighbour == kNone && kind_[e.face] == Kind::Outflow;
            const double nu = turbulence_ ? diffusivity[e.face] : options_.viscosity;
            const double diffusion = outflow ? 0.0 : nu * f.length / f.distance;
            rate += diffusion + convection * f.length * std::max(e.owner ? q[e.face] : -q[e.face], 0.0);
        }
        step[i] = geometry_.Areas()[i] / rate;
    });
    double dt = std::numeric_limits<double>::infinity();
    std::size_t worst = 0;
    for (std::size_t i = 0; i < step.size(); ++i)
        if (step[i] < dt) {
            dt = step[i];
            worst = i;
        }
    if (limiting_cell && !step.empty()) *limiting_cell = fluid_->CellIds()[worst];
    return cfl * dt;
}

double IncompressibleSolver::MaxDivergence(const IncompressibleSolution& solution) const {
    RequireBound(solution);
    return projection_.MaxDivergence(solution.FaceVelocityField().Values());
}

std::vector<double> IncompressibleSolver::EddyViscosity(const IncompressibleSolution& solution) const {
    RequireBound(solution);
    const auto nu_tilde = solution.TurbulenceField().Values();
    std::vector<double> eddy(nu_tilde.size(), 0.0);
    if (turbulence_)
        for (std::size_t i = 0; i < eddy.size(); ++i) eddy[i] = turbulence_->EddyViscosity(nu_tilde[i]);
    return eddy;
}

double IncompressibleSolver::MaxWallYPlus(const IncompressibleSolution& solution) const {
    RequireBound(solution);
    if (!(options_.viscosity > 0.0)) return 0.0;
    const auto u = solution.VelocityField().Values();
    const std::vector<Vec2> ub = BoundaryVelocities(solution.Time());
    double largest = 0.0;
    for (std::size_t k : geometry_.BoundaryFaces()) {
        if (kind_[k] != Kind::Wall) continue;
        const ProjectionFace& f = geometry_.Faces()[k];
        const Vec2 du = sub(u[f.owner], ub[k]);
        const double slip = std::fabs(du[0] * f.normal[1] - du[1] * f.normal[0]);
        largest = std::max(largest, std::sqrt(slip * f.distance / options_.viscosity));  // d u_τ/ν
    }
    return largest;
}

WallForce IncompressibleSolver::SolidForce(const IncompressibleSolution& solution) const {
    RequireBound(solution);
    const auto& faces = geometry_.Faces();
    const auto u = solution.VelocityField().Values();
    const auto p = solution.PressureField().Values();
    WallForce force;
    const double mu = options_.density * options_.viscosity;
    for (std::size_t k : solid_faces_) {
        const ProjectionFace& f = faces[k];
        const std::size_t i = f.owner;
        std::array<double, 3> m{0.0, 0.0, 0.0};
        Vec2 rhs{0.0, 0.0};
        for (const CellFace& e : geometry_.FacesOfCells().Of(i)) {
            const ProjectionFace& c = faces[e.face];
            if (c.neighbour == kNone) continue;
            // Both signs flip together if the cell is the neighbour.
            const Vec2 dx{c.from_owner[0] - c.from_neighbour[0], c.from_owner[1] - c.from_neighbour[1]};
            const double w = 1.0 / (dx[0] * dx[0] + dx[1] * dx[1]), dp = p[c.neighbour] - p[c.owner];
            m[0] += w * dx[0] * dx[0];
            m[1] += w * dx[0] * dx[1];
            m[2] += w * dx[1] * dx[1];
            rhs[0] += w * dx[0] * dp;
            rhs[1] += w * dx[1] * dp;
        }
        double pw = p[i];
        const double det = m[0] * m[2] - m[1] * m[1];
        if (det > 1e-12 * m[0] * m[2])  // otherwise: cell value
            pw += ((m[2] * rhs[0] - m[1] * rhs[1]) * f.from_owner[0] + (m[0] * rhs[1] - m[1] * rhs[0]) * f.from_owner[1]) / det;
        for (std::size_t d = 0; d < 2; ++d) {
            force.pressure[d] += pw * f.normal[d] * f.length;
            force.viscous[d] += mu * u[i][d] / f.distance * f.length;  // the solid is stationary
        }
    }
    return force;
}

IncompressibleStepResult IncompressibleSolver::Advance(IncompressibleSolution& solution, double dt) const {
    RequireBound(solution);
    if (!(dt > 0.0) || !std::isfinite(dt)) throw std::invalid_argument("IncompressibleSolver: dt must be finite and positive");
    const auto& faces = geometry_.Faces();
    const auto& areas = geometry_.Areas();
    const std::size_t n = areas.size();
    const auto u0 = solution.VelocityField().Values();
    const auto q0 = solution.FaceVelocityField().Values();
    const std::vector<Vec2> ub0 = BoundaryVelocities(solution.Time()), ub1 = BoundaryVelocities(solution.Time() + dt);
    std::vector<double> p(solution.PressureField().Values().begin(), solution.PressureField().Values().end());
    std::vector<double> nu_tilde(solution.TurbulenceField().Values().begin(), solution.TurbulenceField().Values().end());
    const std::vector<double> nu_tilde0 = nu_tilde;
    std::vector<double> q;
    IncompressibleStepResult result{dt, 0, 0.0, 0.0, 0.0};

    // B-E for predicted cell velocities `u` and s = scale: face velocities,
    // pressure solve (throws before touching the solution), face and cell corrections.
    const auto project = [&](std::vector<Vec2>& u, double scale) {
        q = FaceVelocities(u, ub1);
        std::vector<Vec2> G(n);
        if (!skew_.empty()) {  // face gradient missed by the two-point formula, from the latest pressure
            for (std::size_t i : skew_cells_) G[i] = projection_.GradientOf(i, p);
            for (const SkewFace& s : skew_) {
                const ProjectionFace& f = faces[s.face];
                for (std::size_t e = 0; e < 2; ++e)
                    q[s.face] -= scale * s.gradient[e] * ((1.0 - s.weight) * G[f.owner][e] + s.weight * G[f.neighbour][e]);
            }
        }
        const ProjectionResult pr = projection_.Project(q, scale, p);
        projection_.CellGradient(p, G);
        parallel_for(n, [&](std::size_t i) {
            u[i][0] -= scale * G[i][0];
            u[i][1] -= scale * G[i][1];
        });
        result.pressure_iterations += pr.iterations;
        result.pressure_residual = pr.residual;
        result.predicted_divergence = std::max(result.predicted_divergence, pr.max_divergence_before);
        result.max_divergence = pr.max_divergence_after;
    };

    // A. Predictor (explicit Euler stage), then projection.
    const double rho = options_.density;
    std::vector<Vec2> u(u0.begin(), u0.end());
    Stage(u, nu_tilde, q0, ub0, dt);
    project(u, dt / rho);
    if (options_.integrator == IncompressibleOptions::TimeIntegrator::SspRk2) {
        // Heun: u^{n+1} = ½ u^n + ½ (u1 + dt L(u1)), projected with s = dt/(2ρ).
        Stage(u, nu_tilde, q, ub1, dt);
        parallel_for(n, [&](std::size_t i) {
            for (std::size_t d = 0; d < 2; ++d) u[i][d] = 0.5 * u0[i][d] + 0.5 * u[i][d];
            nu_tilde[i] = 0.5 * nu_tilde0[i] + 0.5 * nu_tilde[i];
        });
        project(u, 0.5 * dt / rho);
    }

    // F. Mass conservation in every cell, and finite values.
    std::vector<double> net(n), magnitude(n);
    parallel_for(n, [&](std::size_t i) {
        for (const CellFace& e : geometry_.FacesOfCells().Of(i)) {
            const double flux = faces[e.face].length * q[e.face];
            net[i] += e.owner ? flux : -flux;
            magnitude[i] += std::fabs(flux);
        }
    });
    const double scale = *std::max_element(magnitude.begin(), magnitude.end());
    for (std::size_t i = 0; i < n; ++i) {
        const bool finite = std::isfinite(u[i][0]) && std::isfinite(u[i][1]) && std::isfinite(p[i]) &&
                            std::isfinite(nu_tilde[i]);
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
    std::copy(nu_tilde.begin(), nu_tilde.end(), solution.TurbulenceField().Values().begin());
    std::copy(p.begin(), p.end(), solution.PressureField().Values().begin());
    solution.time_ += dt;
    ++solution.step_;
    return result;
}

}  // namespace cfd::fluid::incompressible
