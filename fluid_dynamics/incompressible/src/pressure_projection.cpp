#include "cfd/fluid/incompressible/pressure_projection.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <vector>

#include "cfd/fluid/incompressible/algebraic_multigrid.hpp"
#include "cfd/fluid/incompressible/incomplete_cholesky.hpp"
#include "cfd/fluid/incompressible/solver_failure.hpp"

namespace cfd::fluid::incompressible {
namespace {

SparseMatrix assemble(const ProjectionGeometry& g, const std::vector<bool>& fixed) {
    std::vector<Triplet> t;
    for (std::size_t k = 0; k < g.Faces().size(); ++k) {
        const ProjectionFace& f = g.Faces()[k];
        if (fixed[k]) t.push_back({f.owner, f.owner, f.length / f.distance});
        if (f.neighbour == ProjectionFace::kNone) continue;
        const double w = f.length / f.distance;
        t.push_back({f.owner, f.owner, w});
        t.push_back({f.neighbour, f.neighbour, w});
        t.push_back({f.owner, f.neighbour, -w});
        t.push_back({f.neighbour, f.owner, -w});
    }
    // An isolated cell (no internal face) has an empty row; give it a unit
    // diagonal so the system stays solvable (its pressure is gauged to 0).
    std::vector<bool> has(g.CellCount(), false);
    for (const Triplet& e : t) has[e.row] = true;
    for (std::size_t i = 0; i < g.CellCount(); ++i)
        if (!has[i]) t.push_back({i, i, 1.0});
    return SparseMatrix(g.CellCount(), std::move(t));
}

void require_size(std::size_t got, std::size_t want, const char* what) {
    if (got != want) throw std::invalid_argument(std::string("PressureProjection: ") + what + " has the wrong size");
}

}  // namespace

PressureProjection::PressureProjection(const ProjectionGeometry& geometry, double tolerance,
                                       std::size_t max_iterations, std::vector<double> boundary_pressure,
                                       IncompressibleOptions::PressurePreconditioner preconditioner)
    : geometry_(&geometry),
      boundary_pressure_(boundary_pressure.empty()
                             ? std::vector<double>(geometry.Faces().size(), std::numeric_limits<double>::quiet_NaN())
                             : std::move(boundary_pressure)),
      fixed_(geometry.Faces().size(), false),
      open_(geometry.RegionCount(), false),
      matrix_(0, {}),
      tolerance_(tolerance),
      max_iterations_(max_iterations ? max_iterations : 2 * geometry.CellCount() + 100) {
    if (!(tolerance > 0.0)) throw std::invalid_argument("PressureProjection: tolerance must be positive");
    require_size(boundary_pressure_.size(), geometry.Faces().size(), "boundary pressure array");
    for (std::size_t k = 0; k < fixed_.size(); ++k) {
        if (std::isnan(boundary_pressure_[k])) continue;
        const ProjectionFace& f = geometry.Faces()[k];
        if (f.neighbour != ProjectionFace::kNone || !std::isfinite(boundary_pressure_[k]))
            throw std::invalid_argument("PressureProjection: a fixed pressure must be finite and on a boundary face");
        fixed_[k] = true;
        open_[geometry.Region()[f.owner]] = true;
    }
    matrix_ = assemble(geometry, fixed_);
    if (preconditioner == IncompressibleOptions::PressurePreconditioner::Multigrid)
        preconditioner_ = std::make_unique<AlgebraicMultigrid>(matrix_);
    else
        preconditioner_ = std::make_unique<IncompleteCholesky>(matrix_);
}

void PressureProjection::Divergence(std::span<const double> q, std::span<double> div) const {
    const auto& faces = geometry_->Faces();
    const auto& areas = geometry_->Areas();
    require_size(q.size(), faces.size(), "face array");
    require_size(div.size(), areas.size(), "cell array");
    std::fill(div.begin(), div.end(), 0.0);
    for (std::size_t k = 0; k < faces.size(); ++k) {
        const ProjectionFace& f = faces[k];
        div[f.owner] += f.length * q[k];
        if (f.neighbour != ProjectionFace::kNone) div[f.neighbour] -= f.length * q[k];
    }
    for (std::size_t i = 0; i < areas.size(); ++i) div[i] /= areas[i];
}

double PressureProjection::MaxDivergence(std::span<const double> q) const {
    std::vector<double> div(geometry_->CellCount());
    Divergence(q, div);
    double m = 0.0;
    for (double d : div) m = std::max(m, std::fabs(d));
    return m;
}

void PressureProjection::FaceGradient(std::span<const double> p, std::span<double> g, bool homogeneous) const {
    const auto& faces = geometry_->Faces();
    require_size(p.size(), geometry_->CellCount(), "cell array");
    require_size(g.size(), faces.size(), "face array");
    for (std::size_t k = 0; k < faces.size(); ++k) {
        const ProjectionFace& f = faces[k];
        if (f.neighbour != ProjectionFace::kNone)
            g[k] = (p[f.neighbour] - p[f.owner]) / f.distance;
        else if (fixed_[k])
            g[k] = ((homogeneous ? 0.0 : boundary_pressure_[k]) - p[f.owner]) / f.distance;
        else
            g[k] = 0.0;
    }
}

void PressureProjection::CellGradient(std::span<const double> p, std::span<Vec2> G, bool homogeneous) const {
    const auto& faces = geometry_->Faces();
    const std::size_t n = geometry_->CellCount();
    require_size(p.size(), n, "cell array");
    require_size(G.size(), n, "gradient array");
    std::vector<std::array<double, 3>> m(n, {0.0, 0.0, 0.0});  // weighted normal matrix: xx, xy, yy
    std::vector<Vec2> rhs(n, Vec2{0.0, 0.0});
    const auto add = [&](std::size_t i, const Vec2& dx, double dp) {
        const double w = 1.0 / (dx[0] * dx[0] + dx[1] * dx[1]);
        m[i][0] += w * dx[0] * dx[0];
        m[i][1] += w * dx[0] * dx[1];
        m[i][2] += w * dx[1] * dx[1];
        rhs[i][0] += w * dx[0] * dp;
        rhs[i][1] += w * dx[1] * dp;
    };
    for (std::size_t k = 0; k < faces.size(); ++k) {
        const ProjectionFace& f = faces[k];
        if (f.neighbour != ProjectionFace::kNone) {
            const Vec2 dx{f.from_owner[0] - f.from_neighbour[0], f.from_owner[1] - f.from_neighbour[1]};  // x_N − x_O
            add(f.owner, dx, p[f.neighbour] - p[f.owner]);
            add(f.neighbour, {-dx[0], -dx[1]}, p[f.owner] - p[f.neighbour]);
        } else if (fixed_[k]) {
            add(f.owner, f.from_owner, (homogeneous ? 0.0 : boundary_pressure_[k]) - p[f.owner]);
        }
    }
    for (std::size_t i = 0; i < n; ++i) {
        const double trace = m[i][0] + m[i][2], det = m[i][0] * m[i][2] - m[i][1] * m[i][1];
        if (det > 1e-6 * trace * trace)
            G[i] = {(m[i][2] * rhs[i][0] - m[i][1] * rhs[i][1]) / det, (m[i][0] * rhs[i][1] - m[i][1] * rhs[i][0]) / det};
        else if (trace > 0.0)  // neighbours on one line: gradient along that line
            G[i] = {rhs[i][0] / trace, rhs[i][1] / trace};
        else
            G[i] = {0.0, 0.0};
    }
}

CgResult PressureProjection::SolvePressure(std::span<const double> rhs, std::span<double> p,
                                           double reference_norm) const {
    const std::size_t n = geometry_->CellCount();
    require_size(rhs.size(), n, "right-hand side");
    require_size(p.size(), n, "pressure array");
    const auto& region = geometry_->Region();
    const std::size_t m = geometry_->RegionCount();
    // Solvability: remove the mean of the right-hand side in every region.
    std::vector<double> sum(m, 0.0), count(m, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        sum[region[i]] += rhs[i];
        count[region[i]] += 1.0;
    }
    std::vector<double> b(rhs.begin(), rhs.end());
    for (std::size_t i = 0; i < n; ++i)
        if (!open_[region[i]]) b[i] -= sum[region[i]] / count[region[i]];

    std::vector<double> x(p.begin(), p.end());
    const CgResult r = conjugate_gradient(matrix_, b, x, tolerance_, max_iterations_, reference_norm, preconditioner_.get());
    if (!r.converged) {
        std::ostringstream s;
        s << "pressure solve did not converge: relative residual " << r.residual << " after " << r.iterations
          << " conjugate-gradient iterations (tolerance " << tolerance_ << ")";
        throw SolverFailure(s.str());
    }
    // Gauge: zero area-weighted mean pressure in every region.
    std::vector<double> mean(m, 0.0), area(m, 0.0);
    const auto& areas = geometry_->Areas();
    for (std::size_t i = 0; i < n; ++i) {
        mean[region[i]] += areas[i] * x[i];
        area[region[i]] += areas[i];
    }
    for (std::size_t i = 0; i < n; ++i) p[i] = open_[region[i]] ? x[i] : x[i] - mean[region[i]] / area[region[i]];
    return r;
}

ProjectionResult PressureProjection::Project(std::span<double> q, double scale, std::span<double> pressure,
                                             bool homogeneous) const {
    if (!(scale > 0.0) || !std::isfinite(scale)) throw std::invalid_argument("PressureProjection: scale must be positive");
    const auto& faces = geometry_->Faces();
    const auto& areas = geometry_->Areas();
    const auto& region = geometry_->Region();
    require_size(q.size(), faces.size(), "face array");

    // The boundary flux of every region must cancel, otherwise no
    // divergence-free correction exists (walls are impermeable: it is 0).
    std::vector<double> net(geometry_->RegionCount(), 0.0), scale_sum(geometry_->RegionCount(), 0.0);
    for (std::size_t k = 0; k < faces.size(); ++k) {
        const ProjectionFace& f = faces[k];
        scale_sum[region[f.owner]] += f.length * std::fabs(q[k]);
        if (f.neighbour == ProjectionFace::kNone) net[region[f.owner]] += f.length * q[k];
    }
    for (std::size_t r = 0; r < net.size(); ++r)
        if (!open_[r] && std::fabs(net[r]) > 1e-12 * scale_sum[r] + 1e-300) {
            std::ostringstream s;
            s << "PressureProjection: net boundary flux " << net[r] << " of fluid region " << r
              << " does not vanish; no divergence-free projection exists";
            throw std::invalid_argument(s.str());
        }

    std::vector<double> div(areas.size());
    Divergence(q, div);
    ProjectionResult result{};
    for (double d : div) result.max_divergence_before = std::max(result.max_divergence_before, std::fabs(d));
    std::vector<double> rhs(areas.size());
    for (std::size_t i = 0; i < areas.size(); ++i) rhs[i] = -div[i] * areas[i] / scale;
    if (!homogeneous)
        for (std::size_t k = 0; k < faces.size(); ++k)
            if (fixed_[k]) rhs[faces[k].owner] += faces[k].length * boundary_pressure_[k] / faces[k].distance;
    // Reference: the cell flux magnitudes, ‖Σ_f A_f |q_f|‖ / s.
    std::vector<double> flux(areas.size(), 0.0);
    for (std::size_t k = 0; k < faces.size(); ++k) {
        flux[faces[k].owner] += faces[k].length * std::fabs(q[k]);
        if (faces[k].neighbour != ProjectionFace::kNone) flux[faces[k].neighbour] += faces[k].length * std::fabs(q[k]);
    }
    double reference = 0.0;
    for (double f : flux) reference += f * f;
    reference = std::sqrt(reference) / scale;
    std::vector<double> p(pressure.begin(), pressure.end());
    const CgResult cg = SolvePressure(rhs, p, reference);  // throws before anything is modified
    std::vector<double> g(faces.size());
    FaceGradient(p, g, homogeneous);
    for (std::size_t k = 0; k < faces.size(); ++k) q[k] -= scale * g[k];
    std::copy(p.begin(), p.end(), pressure.begin());
    result.iterations = cg.iterations;
    result.residual = cg.residual;
    result.max_divergence_after = MaxDivergence(q);
    return result;
}

}  // namespace cfd::fluid::incompressible
