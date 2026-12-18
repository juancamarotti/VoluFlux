#include "cfd/fluid/incompressible/pressure_projection.hpp"

#include <algorithm>
#include <cmath>
#include <sstream>
#include <stdexcept>
#include <vector>

#include "cfd/fluid/incompressible/solver_failure.hpp"

namespace cfd::fluid::incompressible {
namespace {

SparseMatrix assemble(const ProjectionGeometry& g) {
    std::vector<Triplet> t;
    for (const ProjectionFace& f : g.Faces()) {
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
                                       std::size_t max_iterations)
    : geometry_(&geometry),
      matrix_(assemble(geometry)),
      tolerance_(tolerance),
      max_iterations_(max_iterations ? max_iterations : 2 * geometry.CellCount() + 100) {
    if (!(tolerance > 0.0)) throw std::invalid_argument("PressureProjection: tolerance must be positive");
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

void PressureProjection::FaceGradient(std::span<const double> p, std::span<double> g) const {
    const auto& faces = geometry_->Faces();
    require_size(p.size(), geometry_->CellCount(), "cell array");
    require_size(g.size(), faces.size(), "face array");
    for (std::size_t k = 0; k < faces.size(); ++k) {
        const ProjectionFace& f = faces[k];
        g[k] = f.neighbour == ProjectionFace::kNone ? 0.0 : (p[f.neighbour] - p[f.owner]) / f.distance;
    }
}

void PressureProjection::CellGradient(std::span<const double> p, std::span<Vec2> G) const {
    const auto& faces = geometry_->Faces();
    const auto& areas = geometry_->Areas();
    require_size(G.size(), areas.size(), "gradient array");
    std::vector<double> g(faces.size());
    FaceGradient(p, g);
    std::fill(G.begin(), G.end(), Vec2{0.0, 0.0});
    for (std::size_t k = 0; k < faces.size(); ++k) {
        const ProjectionFace& f = faces[k];
        if (f.neighbour == ProjectionFace::kNone) continue;
        const double w = f.length * g[k];  // outward gradient of the owner is +g, of the neighbour −g
        G[f.owner][0] += w * f.from_owner[0];
        G[f.owner][1] += w * f.from_owner[1];
        G[f.neighbour][0] -= w * f.from_neighbour[0];
        G[f.neighbour][1] -= w * f.from_neighbour[1];
    }
    for (std::size_t i = 0; i < areas.size(); ++i) {
        G[i][0] /= areas[i];
        G[i][1] /= areas[i];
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
    for (std::size_t i = 0; i < n; ++i) b[i] -= sum[region[i]] / count[region[i]];

    std::vector<double> x(p.begin(), p.end());
    const CgResult r = conjugate_gradient(matrix_, b, x, tolerance_, max_iterations_, reference_norm);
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
    for (std::size_t i = 0; i < n; ++i) p[i] = x[i] - mean[region[i]] / area[region[i]];
    return r;
}

ProjectionResult PressureProjection::Project(std::span<double> q, double scale, std::span<double> pressure) const {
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
        if (std::fabs(net[r]) > 1e-12 * scale_sum[r] + 1e-300) {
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
    FaceGradient(p, g);
    for (std::size_t k = 0; k < faces.size(); ++k) q[k] -= scale * g[k];
    std::copy(p.begin(), p.end(), pressure.begin());
    result.iterations = cg.iterations;
    result.residual = cg.residual;
    result.max_divergence_after = MaxDivergence(q);
    return result;
}

}  // namespace cfd::fluid::incompressible
