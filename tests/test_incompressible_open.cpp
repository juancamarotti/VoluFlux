// Incompressible solver with open boundaries: inflow (prescribed velocity) and
// outflow (prescribed pressure). Plane Poiseuille flow against the exact
// solution, mass balance, outlet pressure, sharp solid corners (non-convex cut
// cells), and invalid boundary combinations.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <optional>

#include "cfd/core/model.hpp"
#include "cfd/fluid/incompressible/incompressible_solver.hpp"
#include "cfd/fv/cut_cell_builder.hpp"
#include "test_support.hpp"

using namespace cfd;
using namespace cfd::fluid::incompressible;

namespace {

/// @brief nx x ny channel [0, L] x [0, H] with an optional solid.
struct Channel {
    Model model;
    ModelPart* fluid;
    fv::GridCellMap map;
    Channel(std::size_t nx, std::size_t ny, double L, double H, const std::optional<Polygon>& solid = std::nullopt,
            double merge = 0.0)
        : fluid(&model.CreateModelPart("Fluid")),
          map(fv::CutCellBuilder(fv::CartesianGrid{nx, ny, L / static_cast<double>(nx), H / static_cast<double>(ny),
                                                   {0.0, 0.0}},
                                 merge)
                  .Build(*fluid, solid)) {}
};

/// @brief Inflow `u_in` on the left, outflow at pressure `p_out` on the right,
///        fixed walls on top, bottom and solid.
IncompressibleBoundaries channel_boundaries(double u_in, double p_out = 0.0) {
    IncompressibleBoundaries b;
    b.SetInflow("left", {u_in, 0.0});
    b.SetOutflow("right", p_out);
    for (const char* side : {"bottom", "top", "solid_wall"}) b.SetWall(side, {0.0, 0.0});
    return b;
}

/// @brief Run to `t_end`, checking the divergence of every step; returns the steps.
std::size_t run(const IncompressibleSolver& solver, IncompressibleSolution& s, double t_end, double cfl = 0.5) {
    solver.Initialize(s);
    while (t_end - s.Time() > 1e-12) {
        const IncompressibleStepResult r = solver.Advance(s, std::min(t_end - s.Time(), solver.EstimateDt(s, cfl)));
        if (!(r.max_divergence < 1e-6)) {
            std::printf("  step %zu: max divergence %g\n", s.Step(), r.max_divergence);
            CHECK(r.max_divergence < 1e-6);
            break;
        }
    }
    return s.Step();
}

/// @brief Plane Poiseuille flow, Re = UH/ν = 10: uniform inflow develops into
///        u = 6U y(H − y)/H² with dp/dx = −12ρνU/H² downstream.
void test_poiseuille() {
    const double L = 4.0, H = 1.0, U = 1.0, nu = 0.1;
    Channel c(64, 16, L, H);
    const IncompressibleSolver solver(*c.fluid, channel_boundaries(U), {.density = 1.0, .viscosity = nu});
    CHECK(solver.Projection().OpenRegion(0));
    IncompressibleSolution s(*c.fluid);
    const std::size_t steps = run(solver, s, 8.0);

    double err_u = 0.0, v_max = 0.0, p25 = 0.0, p35 = 0.0, n25 = 0.0, n35 = 0.0, outlet_p = 0.0, outlet_n = 0.0;
    for (CellId id : c.fluid->CellIds()) {
        const Vec2& x = c.fluid->GetCell(id).Centroid();
        const Vec2& u = s.Velocity(id);
        if (x[0] > 2.5 && x[0] < 3.5) {
            err_u = std::max(err_u, std::fabs(u[0] - 6.0 * U * x[1] * (H - x[1]) / (H * H)));
            v_max = std::max(v_max, std::fabs(u[1]));
        }
        if (std::fabs(x[0] - 2.53125) < 1e-9) p25 += s.Pressure(id), n25 += 1.0;
        if (std::fabs(x[0] - 3.53125) < 1e-9) p35 += s.Pressure(id), n35 += 1.0;
        if (x[0] > L - 1.0 / 16.0) outlet_p += s.Pressure(id), outlet_n += 1.0;
    }
    const double dpdx = (p35 / n35 - p25 / n25) / 1.0, exact = -12.0 * nu * U / (H * H);
    std::printf("  Poiseuille 64 x 16, t = 8 (%zu steps): max |u - exact| = %.4f (u_max 1.5), max |v| = %.2e, "
                "dp/dx = %.4f (exact %.4f), outlet-cell pressure %.4f\n",
                steps, err_u, v_max, dpdx, exact, outlet_p / outlet_n);
    CHECK(err_u < 0.01);
    CHECK(v_max < 1e-3);
    CHECK_NEAR(dpdx, exact, 0.015 * std::fabs(exact));

    // Mass balance: what enters on the left leaves on the right.
    double in = 0.0, out = 0.0;
    const auto& faces = solver.Geometry().Faces();
    const auto q = s.FaceVelocityField().Values();
    for (std::size_t k = 0; k < faces.size(); ++k) {
        if (faces[k].neighbour != ProjectionFace::kNone) continue;
        (q[k] < 0.0 ? in : out) += faces[k].length * q[k];
    }
    CHECK_NEAR(in, -U * H, 1e-12);
    CHECK_NEAR(out, U * H, 1e-9);
}

/// @brief Raising the outlet pressure shifts the pressure field by the same
///        constant and leaves the velocity unchanged.
void test_outlet_pressure_level() {
    Channel a(16, 4, 4.0, 1.0), b(16, 4, 4.0, 1.0);
    const IncompressibleSolver sa(*a.fluid, channel_boundaries(1.0, 0.0), {.viscosity = 0.1});
    const IncompressibleSolver sb(*b.fluid, channel_boundaries(1.0, 2.5), {.viscosity = 0.1});
    IncompressibleSolution ua(*a.fluid), ub(*b.fluid);
    run(sa, ua, 0.5);
    run(sb, ub, 0.5);
    double dp = 0.0, du = 0.0;
    for (std::size_t i = 0; i < a.fluid->CellIds().size(); ++i) {
        const CellId ia = a.fluid->CellIds()[i], ib = b.fluid->CellIds()[i];
        dp = std::max(dp, std::fabs(ub.Pressure(ib) - ua.Pressure(ia) - 2.5));
        du = std::max(du, std::fabs(ub.Velocity(ib)[0] - ua.Velocity(ia)[0]));
    }
    CHECK(dp < 1e-7);
    CHECK(du < 1e-9);
}

/// @brief A square obstacle with corners between grid lines gives non-convex
///        cut cells; their wall distance falls back to the distance to the
///        wall segment, and the flow stays divergence-free.
void test_sharp_corners() {
    const Polygon square{{1.03, 0.31}, {1.47, 0.31}, {1.47, 0.69}, {1.03, 0.69}};
    Channel c(48, 16, 3.0, 1.0, square, 0.5);
    const IncompressibleSolver solver(*c.fluid, channel_boundaries(1.0), {.viscosity = 0.05});
    std::printf("  square obstacle: %zu wall faces use the segment distance\n", solver.Geometry().SegmentDistanceFaces());
    CHECK(solver.Geometry().SegmentDistanceFaces() > 0);
    for (const ProjectionFace& f : solver.Geometry().Faces()) CHECK(f.distance > 0.0);
    IncompressibleSolution s(*c.fluid);
    run(solver, s, 0.5);
    for (CellId id : c.fluid->CellIds()) CHECK(std::isfinite(s.Velocity(id)[0]) && std::isfinite(s.Pressure(id)));
}

/// @brief 64-sided cylinder of radius `r` at (x, y).
Polygon cylinder(double x, double y, double r) {
    Polygon p;
    for (int k = 0; k < 64; ++k) {
        const double t = (k + 0.37) * 2.0 * 3.14159265358979323846 / 64;
        p.push_back({x + r * std::cos(t), y + r * std::sin(t)});
    }
    return p;
}

/// @brief Linear pressure p = ax + by on fluid at rest pushes the solid with
///        −area·(a, b), exactly (divergence theorem on the polygon).
void test_solid_force_linear_pressure() {
    const Polygon c = cylinder(1.013, 0.507, 0.21);
    Channel m(32, 16, 2.0, 1.0, c, 0.5);
    const IncompressibleSolver solver(*m.fluid, channel_boundaries(1.0), {});
    IncompressibleSolution s(*m.fluid);
    for (CellId id : m.fluid->CellIds()) {
        const Vec2& x = m.fluid->GetCell(id).Centroid();
        s.Pressure(id) = 3.0 * x[0] - 2.0 * x[1] + 5.0;
    }
    double area = 0.0;
    for (std::size_t k = 0; k < c.size(); ++k) {
        const Vec2 &a = c[k], &b = c[(k + 1) % c.size()];
        area += 0.5 * (a[0] * b[1] - a[1] * b[0]);
    }
    const WallForce f = solver.SolidForce(s);
    CHECK_NEAR(f.pressure[0], -3.0 * area, 1e-10);
    CHECK_NEAR(f.pressure[1], 2.0 * area, 1e-10);
    CHECK(f.viscous[0] == 0.0 && f.viscous[1] == 0.0);
}

/// @brief Schäfer-Turek benchmark 2D-1 (cylinder in a channel, Re = 20, steady)
///        on a coarse grid, 10 cells per diameter: drag and lift coefficients.
void test_cylinder_re20() {
    Channel m(220, 41, 2.2, 0.41, cylinder(0.2, 0.2, 0.05), 0.5);
    IncompressibleBoundaries b = channel_boundaries(0.0);
    b.SetInflow("left", [](const Vec2& x, double) { return Vec2{4.0 * 0.3 * x[1] * (0.41 - x[1]) / (0.41 * 0.41), 0.0}; });
    const IncompressibleSolver solver(*m.fluid, b,
                                      {.viscosity = 0.001,
                                       .pressure_tolerance = 1e-8,
                                       .mass_tolerance = 1e-6,
                                       .convection = IncompressibleOptions::Convection::Linear,
                                       .integrator = IncompressibleOptions::TimeIntegrator::SspRk2});
    IncompressibleSolution s(*m.fluid);
    solver.Initialize(s);
    const double dt = 0.0033;
    while (s.Time() < 2.0) solver.Advance(s, dt);
    const Vec2 f = solver.SolidForce(s).Total();
    const double scale = 2.0 / (0.2 * 0.2 * 0.1), cd = scale * f[0], cl = scale * f[1];
    std::printf("  cylinder Re = 20, 10 cells per diameter, t = 2: Cd = %.3f (reference 5.580), Cl = %.3f (0.011)\n", cd, cl);
    CHECK_NEAR(cd, 5.58, 0.15);
    CHECK(std::fabs(cl) < 0.1);
}

/// @brief A region without outflow keeps the gauge and needs zero net inflow;
///        open boundaries are not allowed on the embedded solid.
void test_invalid_open_boundaries() {
    Channel c(8, 4, 2.0, 1.0);
    IncompressibleBoundaries closed;
    closed.SetInflow("left", {1.0, 0.0});
    for (const char* side : {"right", "bottom", "top"}) closed.SetWall(side, {0.0, 0.0});
    const IncompressibleSolver solver(*c.fluid, closed, {});
    CHECK(!solver.Projection().OpenRegion(0));
    IncompressibleSolution s(*c.fluid);
    CHECK_THROWS_WITH("does not vanish; no divergence-free projection exists", solver.Initialize(s));

    // Inflow on the left balanced by an equal inflow on the right: a closed,
    // solvable region (zero net flux).
    IncompressibleBoundaries balanced = closed;
    balanced.SetInflow("right", {1.0, 0.0});
    const IncompressibleSolver through(*c.fluid, balanced, {});
    IncompressibleSolution t(*c.fluid);
    CHECK(through.Initialize(t).max_divergence_after < 1e-10);

    Channel solid(16, 8, 2.0, 1.0, Polygon{{0.83, 0.31}, {1.17, 0.31}, {1.17, 0.69}, {0.83, 0.69}}, 0.5);
    IncompressibleBoundaries outflow_solid = channel_boundaries(1.0);
    outflow_solid.SetOutflow("solid_wall", 0.0);
    CHECK_THROWS_WITH("embedded wall 'solid_wall' must be a stationary wall",
                      IncompressibleSolver(*solid.fluid, outflow_solid, {}));
    IncompressibleBoundaries b;
    CHECK_THROWS_WITH("pressure of 'right' is not finite",
                      b.SetOutflow("right", std::numeric_limits<double>::infinity()));
    CHECK_THROWS_WITH("velocity of 'left' is not finite",
                      b.SetInflow("left", {std::numeric_limits<double>::quiet_NaN(), 0.0}));
}

}  // namespace

int main() {
    cfd_test::run("plane Poiseuille flow", test_poiseuille);
    cfd_test::run("outlet pressure level", test_outlet_pressure_level);
    cfd_test::run("sharp corners", test_sharp_corners);
    cfd_test::run("solid force, linear pressure", test_solid_force_linear_pressure);
    cfd_test::run("cylinder Re = 20", test_cylinder_re20);
    cfd_test::run("invalid open boundaries", test_invalid_open_boundaries);
    return cfd_test::summary("test_incompressible_open");
}
