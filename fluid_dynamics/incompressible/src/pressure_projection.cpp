#include "cfd/fluid/incompressible/pressure_projection.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <vector>

#include "cfd/core/parallel.hpp"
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
    parallel_for(areas.size(), [&](std::size_t i) {
        double sum = 0.0;
        for (const CellFace& e : geometry_->FacesOfCells().Of(i)) {
            const double flux = faces[e.face].length * q[e.face];
            sum += e.owner ? flux : -flux;
        }
        div[i] = sum / areas[i];
    });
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
    parallel_for(faces.size(), [&](std::size_t k) {
        const ProjectionFace& f = faces[k];
        if (f.neighbour != ProjectionFace::kNone)
            g[k] = (p[f.neighbour] - p[f.owner]) / f.distance;
        else if (fixed_[k])
            g[k] = ((homogeneous ? 0.0 : boundary_pressure_[k]) - p[f.owner]) / f.distance;
        else
            g[k] = 0.0;
    });
}

Vec2 PressureProjection::GradientOf(std::size_t i, std::span<const double> p, bool homogeneous) const {
    std::array<double, 3> m{0.0, 0.0, 0.0};  // weighted normal matrix: xx, xy, yy
    Vec2 rhs{0.0, 0.0};
    for (const CellFace& e : geometry_->FacesOfCells().Of(i)) {
        const ProjectionFace& f = geometry_->Faces()[e.face];
        Vec2 dx = f.from_owner;
        double value = 0.0;
        if (f.neighbour != ProjectionFace::kNone) {
            const Vec2 line{f.from_owner[0] - f.from_neighbour[0], f.from_owner[1] - f.from_neighbour[1]};  // x_N − x_O
            dx = e.owner ? line : Vec2{-line[0], -line[1]};
            value = p[e.owner ? f.neighbour : f.owner];
        } else if (fixed_[e.face]) {
            value = homogeneous ? 0.0 : boundary_pressure_[e.face];
        } else {
            continue;
        }
        const double w = 1.0 / (dx[0] * dx[0] + dx[1] * dx[1]), dp = value - p[i];
        m[0] += w * dx[0] * dx[0];
        m[1] += w * dx[0] * dx[1];
        m[2] += w * dx[1] * dx[1];
        rhs[0] += w * dx[0] * dp;
        rhs[1] += w * dx[1] * dp;
    }
    const double trace = m[0] + m[2], det = m[0] * m[2] - m[1] * m[1];
    if (det > 1e-6 * trace * trace)
        return {(m[2] * rhs[0] - m[1] * rhs[1]) / det, (m[0] * rhs[1] - m[1] * rhs[0]) / det};
    if (trace > 0.0) return {rhs[0] / trace, rhs[1] / trace};  // neighbours on one line: gradient along that line
    return {0.0, 0.0};
}

void PressureProjection::CellGradient(std::span<const double> p, std::span<Vec2> G, bool homogeneous) const {
    const std::size_t n = geometry_->CellCount();
    require_size(p.size(), n, "cell array");
    require_size(G.size(), n, "gradient array");
    parallel_for(n, [&](std::size_t i) { G[i] = GradientOf(i, p, homogeneous); });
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
    for (std::size_t k : geometry_->BoundaryFaces()) net[region[faces[k].owner]] += faces[k].length * q[k];
    bool check = false;
    for (std::size_t r = 0; r < net.size(); ++r) check = check || (!open_[r] && net[r] != 0.0);
    if (check)
        for (std::size_t k = 0; k < faces.size(); ++k)
            scale_sum[region[faces[k].owner]] += faces[k].length * std::fabs(q[k]);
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
    parallel_for(areas.size(), [&](std::size_t i) { rhs[i] = -div[i] * areas[i] / scale; });
    if (!homogeneous)
        for (std::size_t k : geometry_->BoundaryFaces())
            if (fixed_[k]) rhs[faces[k].owner] += faces[k].length * boundary_pressure_[k] / faces[k].distance;
    // Reference: the cell flux magnitudes, ‖Σ_f A_f |q_f|‖ / s.
    const double reference = std::sqrt(parallel_sum(areas.size(), [&](std::size_t i) {
        double flux = 0.0;
        for (const CellFace& e : geometry_->FacesOfCells().Of(i)) flux += faces[e.face].length * std::fabs(q[e.face]);
        return flux * flux;
    })) / scale;
    std::vector<double> p(pressure.begin(), pressure.end());
    const CgResult cg = SolvePressure(rhs, p, reference);  // throws before anything is modified
    std::vector<double> g(faces.size());
    FaceGradient(p, g, homogeneous);
    parallel_for(faces.size(), [&](std::size_t k) { q[k] -= scale * g[k]; });
    std::copy(p.begin(), p.end(), pressure.begin());
    result.iterations = cg.iterations;
    result.residual = cg.residual;
    result.max_divergence_after = MaxDivergence(q);
    return result;
}

}  // namespace cfd::fluid::incompressible
