// Stage 1 of the incompressible solver: geometry checks, sparse matrix and
// conjugate gradients, pressure gauge, manufactured gradient and Poisson
// convergence, and the projection on regular and cut-cell meshes.

#include <cmath>
#include <cstdio>
#include <functional>
#include <numbers>
#include <optional>
#include <vector>

#include "cfd/core/face_field.hpp"
#include "cfd/core/model.hpp"
#include "cfd/fv/cut_cell_builder.hpp"
#include "cfd/fluid/incompressible/algebraic_multigrid.hpp"
#include "cfd/fluid/incompressible/conjugate_gradient.hpp"
#include "cfd/fluid/incompressible/incompressible_solution.hpp"
#include "cfd/fluid/incompressible/incomplete_cholesky.hpp"
#include "cfd/fluid/incompressible/pressure_projection.hpp"
#include "cfd/fluid/incompressible/projection_geometry.hpp"
#include "cfd/fluid/incompressible/solver_failure.hpp"
#include "cfd/fluid/incompressible/sparse_matrix.hpp"
#include "cfd/fluid/incompressible/wall_velocities.hpp"
#include "test_support.hpp"

using namespace cfd;
using namespace cfd::fluid::incompressible;

namespace {

constexpr double kPi = std::numbers::pi;

/// @brief Unit-square mesh of n x n regular cells, optionally with a solid.
struct Mesh {
    Model model;
    ModelPart* fluid;
    Mesh(std::size_t n, const std::optional<Polygon>& solid = std::nullopt, double merge = 0.0, double size = 1.0) {
        const double h = size / static_cast<double>(n);
        fluid = &model.CreateModelPart("Fluid");
        fv::CutCellBuilder(fv::CartesianGrid{n, n, h, h, {0.0, 0.0}}, merge).Build(*fluid, solid);
    }
};

Polygon circle(double cx, double cy, double r, int sides) {
    Polygon p;
    for (int k = 0; k < sides; ++k) {
        const double t = (k + 0.37) * 2.0 * kPi / sides;
        p.push_back({cx + r * std::cos(t), cy + r * std::sin(t)});
    }
    return p;
}

/// @brief Face velocities u·n of a velocity field on internal faces, 0 on walls.
std::vector<double> sample_faces(const ModelPart& fluid, const std::function<Vec2(const Vec2&)>& u) {
    std::vector<double> q;
    for (FaceId id : fluid.FaceIds()) {
        const Face& f = fluid.GetFace(id);
        const Vec2 v = u(f.Centroid());
        q.push_back(f.Neighbour() ? v[0] * f.Normal()[0] + v[1] * f.Normal()[1] : 0.0);
    }
    return q;
}

void test_face_field_and_solution() {
    Mesh m(4);
    FaceField<double> f(*m.fluid, 2.5);
    CHECK(f.Size() == m.fluid->FaceIds().size());
    const FaceId id = m.fluid->FaceIds()[3];
    f.At(id) = 7.0;
    CHECK(f.Values()[3] == 7.0 && f.IdAt(3) == id && f.IndexOf(id) == 3);
    CHECK_THROWS_WITH("unknown face id", f.At(999999));
    IncompressibleSolution s(*m.fluid);
    CHECK(s.Time() == 0.0 && s.Step() == 0 && s.FaceVelocityField().Size() == f.Size());
    s.Velocity(m.fluid->CellIds()[0]) = {1.0, 2.0};
    CHECK(s.VelocityField().Values()[0][1] == 2.0);
    WallVelocities w;
    w.Set("top", {1.0, 0.0});
    CHECK(w.Has("top") && !w.Has("left") && w.Get("top")[0] == 1.0);
    CHECK_THROWS_WITH("no wall velocity for tag 'left'", w.Get("left"));
    CHECK_THROWS_WITH("not finite", w.Set("left", {std::nan(""), 0.0}));
}

void test_sparse_and_cg() {
    // Duplicates are summed; 1D Laplacian with Neumann ends (singular).
    std::vector<Triplet> t{{0, 0, 1.0}, {0, 1, -1.0}, {1, 0, -1.0}, {1, 1, 1.0}, {1, 1, 1.0},
                           {1, 2, -1.0}, {2, 1, -1.0}, {2, 2, 1.0}};
    const SparseMatrix A(3, t);
    CHECK(A.NonZeros() == 7 && A.At(1, 1) == 2.0 && A.At(0, 2) == 0.0);
    std::vector<double> x{0.0, 0.0, 0.0};
    const std::vector<double> b{1.0, 0.0, -1.0};  // in the range (sums to 0)
    const CgResult r = conjugate_gradient(A, b, x, 1e-12, 10);
    CHECK(r.converged && r.iterations <= 3);
    std::vector<double> Ax(3);
    A.Multiply(x, Ax);
    for (int i = 0; i < 3; ++i) CHECK_NEAR(Ax[i], b[i], 1e-12);
    const std::vector<double> b2{2.0, -1.5, -0.5};  // not an eigenvector: needs two iterations
    const CgResult limited = conjugate_gradient(A, b2, x = {0.0, 0.0, 0.0}, 1e-12, 1);
    CHECK(!limited.converged && limited.iterations == 1);
    CHECK_THROWS_WITH("out of range", SparseMatrix(2, {{2, 0, 1.0}}));
    std::vector<double> one{1.0}, zero{0.0};
    CHECK_THROWS_WITH("non-positive diagonal", conjugate_gradient(SparseMatrix(1, {{0, 0, 0.0}}), one, zero, 1e-8, 5));
}

void test_sparse_products() {
    const SparseMatrix A(2, 3, {{0, 0, 1.0}, {0, 2, 2.0}, {1, 1, 3.0}});
    const SparseMatrix T = A.Transposed();
    CHECK(T.Size() == 3 && T.ColumnCount() == 2 && T.At(2, 0) == 2.0 && T.At(1, 1) == 3.0 && T.At(0, 1) == 0.0);
    const SparseMatrix S = A.Times(T);  // [[5, 0], [0, 9]]
    CHECK(S.Size() == 2 && S.ColumnCount() == 2 && S.At(0, 0) == 5.0 && S.At(1, 1) == 9.0 && S.At(0, 1) == 0.0);
    CHECK_THROWS_WITH("size mismatch", A.Times(A));
}

/// @brief Right-hand side without structure, with zero sum.
std::vector<double> rough_rhs(std::size_t n) {
    std::vector<double> b(n);
    double sum = 0.0;
    for (std::size_t i = 0; i < n; ++i) sum += b[i] = std::sin(0.37 * static_cast<double>(i * i % 1009));
    for (double& v : b) v -= sum / static_cast<double>(n);
    return b;
}

void test_multigrid() {
    // Iterations nearly independent of the grid, on cut-cell meshes with a pure Neumann matrix.
    std::size_t coarse_iterations = 0;
    for (const std::size_t n : {32u, 64u, 128u}) {
        Mesh m(n, circle(0.4, 0.5, 0.15, 60), 0.5);
        const ProjectionGeometry g(*m.fluid);
        const PressureProjection proj(g);
        const SparseMatrix& A = proj.Matrix();
        const AlgebraicMultigrid mg(A);
        const IncompleteCholesky ic(A);
        const std::vector<double> b = rough_rhs(A.Size());
        std::vector<double> x(A.Size(), 0.0), y(A.Size(), 0.0);
        const CgResult r = conjugate_gradient(A, b, x, 1e-11, 1000, 0.0, &mg);
        const CgResult s = conjugate_gradient(A, b, y, 1e-11, 1000, 0.0, &ic);
        std::printf("Multigrid, n = %3zu: %zu levels, complexity %.2f, %zu iterations (incomplete Cholesky %zu)\n", n,
                    mg.Levels(), mg.OperatorComplexity(), r.iterations, s.iterations);
        CHECK(r.converged && s.converged && r.iterations <= 22 && mg.Levels() >= 2 && mg.OperatorComplexity() < 1.6);
        if (coarse_iterations == 0) coarse_iterations = r.iterations;
        CHECK(r.iterations <= coarse_iterations + 6);
        // The same solution up to a constant.
        double worst = 0.0, size = 0.0;
        for (std::size_t i = 0; i < x.size(); ++i) {
            worst = std::max(worst, std::fabs((x[i] - x[0]) - (y[i] - y[0])));
            size = std::max(size, std::fabs(x[i] - x[0]));
        }
        CHECK(worst < 1e-7 * size);
        // The cycle is symmetric and positive: u·P⁻¹v = v·P⁻¹u, b·P⁻¹b > 0.
        std::vector<double> v(b.rbegin(), b.rend()), Pb(b.size()), Pv(b.size());
        mg.Apply(b, Pb);
        mg.Apply(v, Pv);
        double bPv = 0.0, vPb = 0.0, bPb = 0.0;
        for (std::size_t i = 0; i < b.size(); ++i) {
            bPv += b[i] * Pv[i];
            vPb += v[i] * Pb[i];
            bPb += b[i] * Pb[i];
        }
        CHECK(bPb > 0.0 && std::fabs(bPv - vPb) < 1e-10 * bPb);
    }
}

void test_multigrid_special_matrices() {
    // Two separate singular chains and 300 unknowns without connections.
    const std::size_t chain = 200, n = 2 * chain + 300;
    std::vector<Triplet> t;
    for (std::size_t c = 0; c < 2; ++c)
        for (std::size_t i = c * chain; i + 1 < (c + 1) * chain; ++i) {
            t.push_back({i, i, 1.0});
            t.push_back({i + 1, i + 1, 1.0});
            t.push_back({i, i + 1, -1.0});
            t.push_back({i + 1, i, -1.0});
        }
    for (std::size_t i = 2 * chain; i < n; ++i) t.push_back({i, i, 2.0});
    const SparseMatrix A(n, std::move(t));
    std::vector<double> b(n, 1.0), x(n, 0.0), Ax(n);
    for (std::size_t i = 0; i < 2 * chain; ++i) b[i] = i % chain < chain / 2 ? 1.0 : -1.0;  // zero sum on each chain
    const AlgebraicMultigrid mg(A);
    CHECK(mg.Levels() >= 2);
    CHECK(conjugate_gradient(A, b, x, 1e-10, 100, 0.0, &mg).converged);
    A.Multiply(x, Ax);
    for (std::size_t i = 0; i < n; ++i) CHECK_NEAR(Ax[i], b[i], 1e-8);
    // No connections at all, too large for the direct solve: smoother only.
    std::vector<Triplet> d;
    for (std::size_t i = 0; i < 1500; ++i) d.push_back({i, i, 1.0 + static_cast<double>(i)});
    const SparseMatrix D(1500, std::move(d));
    const AlgebraicMultigrid diagonal(D);
    std::vector<double> ones(1500, 1.0), y(1500, 0.0);
    CHECK(diagonal.Levels() == 1);
    CHECK(conjugate_gradient(D, ones, y, 1e-12, 5, 0.0, &diagonal).converged);
    CHECK_NEAR(y[3], 0.25, 1e-12);
    CHECK_THROWS_WITH("non-positive diagonal", AlgebraicMultigrid(SparseMatrix(1, {{0, 0, 0.0}})));
    std::vector<double> wrong(3);
    CHECK_THROWS_WITH("size mismatch", mg.Apply(b, wrong));
}

void test_geometry() {
    Mesh m(8);
    const ProjectionGeometry g(*m.fluid);
    CHECK(g.CellCount() == 64 && g.RegionCount() == 1);
    CHECK_NEAR(g.MinCosine(), 1.0, 1e-14);
    for (const ProjectionFace& f : g.Faces())
        CHECK_NEAR(f.distance, f.neighbour == ProjectionFace::kNone ? 0.0625 : 0.125, 1e-14);
    CHECK_THROWS_WITH("min_cosine", ProjectionGeometry(*m.fluid, 0.0));

    // A tall sliver next to a unit square: the centroid line is almost
    // parallel to the shared face, so the two-point gradient is rejected.
    Model model;
    ModelPart& p = model.CreateModelPart("Sliver");
    p.CreateNewNode(1, {0.0, 0.0});
    p.CreateNewNode(2, {1.0, 0.0});
    p.CreateNewNode(3, {1.0, 1.0});
    p.CreateNewNode(4, {0.0, 1.0});
    p.CreateNewNode(5, {1.1, 0.0});
    p.CreateNewNode(6, {1.1, 20.0});
    p.CreateNewNode(7, {1.0, 20.0});
    p.CreateNewCell(10, {0, 0}, CellKind::Regular, {1, 2, 3, 4});
    p.CreateNewCell(20, {1, 0}, CellKind::Cut, {2, 5, 6, 7, 3});
    p.CreateNewFace(100, 10, 20, FaceKind::Internal, {2, 3});
    int cond = 1000;
    for (auto [face, cell, a, b] : std::vector<std::array<std::size_t, 4>>{
             {101, 10, 1, 2}, {102, 10, 3, 4}, {103, 10, 4, 1}, {104, 20, 2, 5}, {105, 20, 5, 6}, {106, 20, 6, 7},
             {107, 20, 7, 3}}) {
        p.CreateNewFace(face, cell, std::nullopt, FaceKind::OuterBoundary, {a, b});
        p.CreateNewCondition(cond++, face, "left");
    }
    p.FreezeTopology();
    CHECK_THROWS_WITH("the two-point gradient is invalid here", ProjectionGeometry(p));
    CHECK(ProjectionGeometry(p, 0.01).MinCosine() < 0.1);  // accepted with a looser limit
}

/// @brief Max errors of the face and interior cell gradients of p = sin(2x) cos(3y).
std::pair<double, double> gradient_errors(std::size_t n) {
    Mesh m(n);
    const ProjectionGeometry g(*m.fluid);
    const PressureProjection proj(g);
    const auto p_of = [](const Vec2& x) { return std::sin(2 * x[0]) * std::cos(3 * x[1]); };
    const auto grad = [](const Vec2& x) {
        return Vec2{2 * std::cos(2 * x[0]) * std::cos(3 * x[1]), -3 * std::sin(2 * x[0]) * std::sin(3 * x[1])};
    };
    std::vector<double> p;
    for (CellId id : m.fluid->CellIds()) p.push_back(p_of(m.fluid->GetCell(id).Centroid()));
    std::vector<double> gf(g.Faces().size());
    proj.FaceGradient(p, gf);
    double face_err = 0.0, cell_err = 0.0;
    for (std::size_t k = 0; k < gf.size(); ++k) {
        const ProjectionFace& f = g.Faces()[k];
        if (f.neighbour == ProjectionFace::kNone) continue;
        const Face& face = m.fluid->GetFace(m.fluid->FaceIds()[k]);
        const Vec2 e = grad(face.Centroid());
        face_err = std::max(face_err, std::fabs(gf[k] - (e[0] * f.normal[0] + e[1] * f.normal[1])));
    }
    std::vector<Vec2> G(g.CellCount());
    proj.CellGradient(p, G);
    const double h = 1.0 / static_cast<double>(n);
    for (std::size_t i = 0; i < G.size(); ++i) {
        const Vec2& c = m.fluid->GetCell(m.fluid->CellIds()[i]).Centroid();
        if (c[0] < h || c[0] > 1 - h || c[1] < h || c[1] > 1 - h) continue;  // wall cells: see docs
        const Vec2 e = grad(c);
        cell_err = std::max(cell_err, std::hypot(G[i][0] - e[0], G[i][1] - e[1]));
    }
    return {face_err, cell_err};
}

void test_manufactured_gradient() {
    std::printf("Manufactured gradient of sin(2x) cos(3y), max errors:\n");
    std::pair<double, double> prev{0, 0};
    for (std::size_t n : {16, 32, 64}) {
        const auto e = gradient_errors(n);
        std::printf("  n = %2zu  face %.3e", n, e.first);
        if (prev.first > 0) std::printf(" (order %.2f)", std::log2(prev.first / e.first));
        std::printf("  interior cell %.3e", e.second);
        if (prev.second > 0) std::printf(" (order %.2f)", std::log2(prev.second / e.second));
        std::printf("\n");
        if (prev.first > 0) {
            CHECK(std::log2(prev.first / e.first) > 1.9);
            CHECK(std::log2(prev.second / e.second) > 1.9);
        }
        prev = e;
    }
    // Linear pressure: cell gradients are exact everywhere, wall cells included.
    Mesh m(8);
    const ProjectionGeometry g(*m.fluid);
    const PressureProjection proj(g);
    std::vector<double> p;
    for (CellId id : m.fluid->CellIds()) p.push_back(3.0 * m.fluid->GetCell(id).Centroid()[0] - 2.0 * m.fluid->GetCell(id).Centroid()[1]);
    std::vector<Vec2> G(g.CellCount());
    proj.CellGradient(p, G);
    for (std::size_t i = 0; i < G.size(); ++i) {
        CHECK_NEAR(G[i][0], 3.0, 1e-12);
        CHECK_NEAR(G[i][1], -2.0, 1e-12);
    }
}

/// @brief Max error of the pressure solve of M p = V 2π² cos(πx) cos(πy) (zero normal derivative).
double poisson_error(std::size_t n) {
    Mesh m(n);
    const ProjectionGeometry g(*m.fluid);
    const PressureProjection proj(g, 1e-12);
    const auto exact = [](const Vec2& x) { return std::cos(kPi * x[0]) * std::cos(kPi * x[1]); };
    std::vector<double> rhs, p(g.CellCount(), 0.0), pe;
    double mean = 0.0;
    for (std::size_t i = 0; i < g.CellCount(); ++i) {
        const Vec2& c = m.fluid->GetCell(m.fluid->CellIds()[i]).Centroid();
        rhs.push_back(g.Areas()[i] * 2 * kPi * kPi * exact(c));
        pe.push_back(exact(c));
        mean += g.Areas()[i] * exact(c);
    }
    proj.SolvePressure(rhs, p);
    double err = 0.0;
    for (std::size_t i = 0; i < p.size(); ++i) err = std::max(err, std::fabs(p[i] - (pe[i] - mean)));
    return err;
}

void test_manufactured_poisson() {
    std::printf("Manufactured Poisson solve, cos(pi x) cos(pi y), max error:\n");
    double prev = 0.0;
    for (std::size_t n : {16, 32, 64}) {
        const double e = poisson_error(n);
        std::printf("  n = %2zu  %.3e", n, e);
        if (prev > 0) std::printf(" (order %.2f)", std::log2(prev / e));
        std::printf("\n");
        if (prev > 0) CHECK(std::log2(prev / e) > 1.9);
        prev = e;
    }
}

/// @brief Project a non-solenoidal field on `m`; checks and returns the result.
ProjectionResult check_projection(const ModelPart& fluid, const PressureProjection& proj) {
    std::vector<double> q = sample_faces(fluid, [](const Vec2& x) { return Vec2{x[0] * x[0] + std::sin(3 * x[1]), x[0] * x[1]}; });
    std::vector<double> p(proj.Geometry().CellCount(), 0.0);
    const ProjectionResult r = proj.Project(q, 0.01, p);
    CHECK(r.max_divergence_before > 0.1);
    CHECK(r.max_divergence_after < 1e-8 * r.max_divergence_before);
    CHECK_NEAR(r.max_divergence_after, proj.MaxDivergence(q), 1e-15);
    // Boundary faces are untouched (impermeable walls).
    for (std::size_t k = 0; k < q.size(); ++k)
        if (proj.Geometry().Faces()[k].neighbour == ProjectionFace::kNone) CHECK(q[k] == 0.0);
    // A second projection changes nothing beyond the solver tolerance.
    const std::vector<double> once = q;
    double q_max = 0.0;
    for (double v : q) q_max = std::max(q_max, std::fabs(v));
    proj.Project(q, 0.01, p);
    for (std::size_t k = 0; k < q.size(); ++k) CHECK_NEAR(q[k], once[k], 1e-8 * q_max);
    return r;
}

void test_projection_regular() {
    Mesh m(32);
    const ProjectionGeometry g(*m.fluid);
    const ProjectionResult r = check_projection(*m.fluid, PressureProjection(g));
    std::printf("Projection, 32 x 32 regular: divergence %.2e -> %.2e in %zu iterations\n", r.max_divergence_before,
                r.max_divergence_after, r.iterations);
}

void test_projection_cut_cells() {
    for (double merge : {0.0, 0.5}) {
        Mesh m(40, circle(0.503, 0.511, 0.23, 64), merge);
        const ProjectionGeometry g(*m.fluid);
        std::size_t cut = 0;
        for (CellId id : m.fluid->CellIds()) cut += m.fluid->GetCell(id).Kind() == CellKind::Cut;
        const ProjectionResult r = check_projection(*m.fluid, PressureProjection(g));
        std::printf("Projection around a cylinder (merge %.1f, %zu cut cells, min cosine %.3f): divergence %.2e -> "
                    "%.2e in %zu iterations\n",
                    merge, cut, g.MinCosine(), r.max_divergence_before, r.max_divergence_after, r.iterations);
        CHECK(cut > 40 && g.RegionCount() == 1);
    }
}

void test_gauge() {
    // A wall from bottom to top splits the box into two fluid regions.
    Mesh m(20, Polygon{{0.463, -0.1}, {0.537, -0.1}, {0.537, 1.1}, {0.463, 1.1}});
    const ProjectionGeometry g(*m.fluid);
    CHECK(g.RegionCount() == 2);
    const PressureProjection proj(g);
    std::vector<double> q = sample_faces(*m.fluid, [](const Vec2& x) { return Vec2{std::sin(5 * x[1]), x[0]}; });
    std::vector<double> p(g.CellCount(), 7.0);  // an offset initial guess must not matter
    const ProjectionResult r = proj.Project(q, 0.1, p);
    std::vector<double> mean(2, 0.0);
    for (std::size_t i = 0; i < p.size(); ++i) mean[g.Region()[i]] += g.Areas()[i] * p[i];
    CHECK_NEAR(mean[0], 0.0, 1e-12);
    CHECK_NEAR(mean[1], 0.0, 1e-12);
    CHECK(r.max_divergence_after < 1e-8 * r.max_divergence_before);
}

void test_failures() {
    Mesh m(16);
    const ProjectionGeometry g(*m.fluid);
    std::vector<double> q = sample_faces(*m.fluid, [](const Vec2& x) { return Vec2{x[0] * x[0], 0.0}; });
    const std::vector<double> before = q;
    std::vector<double> p(g.CellCount(), 0.0);
    CHECK_THROWS_WITH("did not converge", PressureProjection(g, 1e-12, 2).Project(q, 1.0, p));
    CHECK(q == before);  // unchanged after the failure
    CHECK_THROWS_WITH("scale must be positive", PressureProjection(g).Project(q, 0.0, p));
    CHECK_THROWS_WITH("tolerance must be positive", PressureProjection(g, 0.0));
    // A permeable wall: the net boundary flux does not cancel.
    for (std::size_t k = 0; k < q.size(); ++k)
        if (g.Faces()[k].neighbour == ProjectionFace::kNone) q[k] = 1.0;
    CHECK_THROWS_WITH("net boundary flux", PressureProjection(g).Project(q, 1.0, p));
    CHECK_THROWS_WITH("wrong size", PressureProjection(g).MaxDivergence(std::vector<double>(3)));
}

}  // namespace

int main() {
    cfd_test::run("face field, solution, wall velocities", test_face_field_and_solution);
    cfd_test::run("sparse matrix and conjugate gradients", test_sparse_and_cg);
    cfd_test::run("sparse products", test_sparse_products);
    cfd_test::run("multigrid", test_multigrid);
    cfd_test::run("multigrid, special matrices", test_multigrid_special_matrices);
    cfd_test::run("projection geometry", test_geometry);
    cfd_test::run("manufactured gradient", test_manufactured_gradient);
    cfd_test::run("manufactured Poisson", test_manufactured_poisson);
    cfd_test::run("projection, regular grid", test_projection_regular);
    cfd_test::run("projection, cut cells", test_projection_cut_cells);
    cfd_test::run("pressure gauge", test_gauge);
    cfd_test::run("failures", test_failures);
    return cfd_test::summary("test_incompressible_projection");
}
