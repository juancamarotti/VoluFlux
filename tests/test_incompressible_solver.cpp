// Stage 2 of the incompressible solver: time stepping. Fluid at rest,
// divergence after every step, pressure gauge, time-step estimate,
// lid-driven cavity against Ghia et al. (1982), embedded cut cells, invalid
// boundary conditions and failure handling.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <numbers>
#include <optional>
#include <vector>

#include "cfd/core/model.hpp"
#include "cfd/fv/cut_cell_builder.hpp"
#include "cfd/fluid/incompressible/incompressible_solver.hpp"
#include "cfd/fluid/incompressible/solver_failure.hpp"
#include "test_support.hpp"

using namespace cfd;
using namespace cfd::fluid::incompressible;

namespace {

constexpr double kPi = std::numbers::pi;

/// @brief n x n square [0, size]² with an optional solid.
struct Box {
    Model model;
    ModelPart* fluid;
    fv::GridCellMap map;
    double h;
    Box(std::size_t n, const std::optional<Polygon>& solid = std::nullopt, double merge = 0.0, double size = 1.0)
        : fluid(&model.CreateModelPart("Fluid")),
          map(fv::CutCellBuilder(fv::CartesianGrid{n, n, size / n, size / n, {0.0, 0.0}}, merge).Build(*fluid, solid)),
          h(size / static_cast<double>(n)) {}
};

WallVelocities walls(double lid = 0.0) {
    WallVelocities w;
    for (const char* side : {"left", "right", "bottom", "solid_wall"}) w.Set(side, {0.0, 0.0});
    w.Set("top", {lid, 0.0});
    return w;
}

Polygon circle(double cx, double cy, double r, int sides) {
    Polygon p;
    for (int k = 0; k < sides; ++k) {
        const double t = (k + 0.37) * 2.0 * kPi / sides;
        p.push_back({cx + r * std::cos(t), cy + r * std::sin(t)});
    }
    return p;
}

/// @brief Run to `end` with the estimated step; checks the divergence of every step.
void run(const IncompressibleSolver& solver, IncompressibleSolution& s, double end, double cfl = 0.5) {
    while (end - s.Time() > 1e-12) {
        const IncompressibleStepResult r = solver.Advance(s, std::min(end - s.Time(), solver.EstimateDt(s, cfl)));
        CHECK(r.max_divergence <= 1e-6 * std::max(1.0, r.predicted_divergence));
    }
}

/// @brief Bilinear interpolation of the cell velocity of a regular box at x.
Vec2 sample(const Box& b, const IncompressibleSolution& s, const Vec2& x) {
    const std::size_t n = static_cast<std::size_t>(std::lround(1.0 / b.h));
    const double fx = std::clamp(x[0] / b.h - 0.5, 0.0, n - 1.000001), fy = std::clamp(x[1] / b.h - 0.5, 0.0, n - 1.000001);
    const std::size_t i = static_cast<std::size_t>(fx), j = static_cast<std::size_t>(fy);
    const double a = fx - i, c = fy - j;
    const auto at = [&](std::size_t ii, std::size_t jj) { return s.Velocity(*b.map.CellAt(ii, jj)); };
    Vec2 v{};
    for (std::size_t d = 0; d < 2; ++d)
        v[d] = (1 - a) * (1 - c) * at(i, j)[d] + a * (1 - c) * at(i + 1, j)[d] + (1 - a) * c * at(i, j + 1)[d] +
               a * c * at(i + 1, j + 1)[d];
    return v;
}

/// @brief Ghia, Ghia & Shin (1982), Re = 100: u on x = 0.5 and v on y = 0.5.
const std::vector<std::array<double, 2>> kGhiaU{{0.9766, 0.84123}, {0.9531, 0.68717}, {0.8516, 0.23151},
                                                {0.7344, 0.00332}, {0.6172, -0.13641}, {0.5000, -0.20581},
                                                {0.4531, -0.21090}, {0.2813, -0.15662}, {0.1719, -0.10150},
                                                {0.1016, -0.06434}, {0.0625, -0.04192}};
const std::vector<std::array<double, 2>> kGhiaV{{0.9688, -0.05906}, {0.9453, -0.10313}, {0.9063, -0.16914},
                                                {0.8594, -0.22445}, {0.8047, -0.24533}, {0.5000, 0.05454},
                                                {0.2344, 0.17527}, {0.1563, 0.16077}, {0.0938, 0.12317},
                                                {0.0625, 0.09233}};

/// @brief Max deviation from Ghia's centre-line velocities after running to t_end.
double cavity_error(std::size_t n, double t_end) {
    Box b(n);
    IncompressibleSolver solver(*b.fluid, walls(1.0), {.density = 1.0, .viscosity = 0.01});
    IncompressibleSolution s(*b.fluid);
    solver.Initialize(s);
    run(solver, s, t_end);
    double err = 0.0;
    for (const auto& [y, u] : kGhiaU) err = std::max(err, std::fabs(sample(b, s, {0.5, y})[0] - u));
    for (const auto& [x, v] : kGhiaV) err = std::max(err, std::fabs(sample(b, s, {x, 0.5})[1] - v));
    std::printf("  lid-driven cavity Re = 100, %3zu x %-3zu t = %4.1f: steps %zu, max |error| vs Ghia %.4f, "
                "u(0.5, 0.4531) = %.4f (Ghia -0.2109), v(0.2344, 0.5) = %.4f (0.1753), v(0.8047, 0.5) = %.4f "
                "(-0.2453)\n",
                n, n, t_end, s.Step(), err, sample(b, s, {0.5, 0.4531})[0], sample(b, s, {0.2344, 0.5})[1],
                sample(b, s, {0.8047, 0.5})[1]);
    return err;
}

void test_cavity() {
    const double e16 = cavity_error(16, 15.0), e32 = cavity_error(32, 15.0);
    CHECK(e16 < 0.12);  // measured 0.103
    CHECK(e32 < 0.03);  // measured 0.023 (64: 0.011, 128: 0.0072; see docs/incompressible.md)
    CHECK(e32 < 0.5 * e16);
}

void test_rest() {
    Box b(24, circle(0.503, 0.511, 0.23, 48), 0.5);
    IncompressibleSolver solver(*b.fluid, walls(), {.density = 1.0, .viscosity = 0.05});
    IncompressibleSolution s(*b.fluid);
    solver.Initialize(s);
    for (int k = 0; k < 20; ++k) {
        const IncompressibleStepResult r = solver.Advance(s, solver.EstimateDt(s, 0.5));
        CHECK(r.pressure_iterations == 0 && r.max_divergence == 0.0);
    }
    CHECK(s.Step() == 20 && s.Time() > 0.0);
    for (CellId id : b.fluid->CellIds()) CHECK(s.Velocity(id)[0] == 0.0 && s.Velocity(id)[1] == 0.0 && s.Pressure(id) == 0.0);
    for (FaceId id : b.fluid->FaceIds()) CHECK(s.FaceVelocity(id) == 0.0);
}

void test_initialize_and_divergence() {
    Box b(24, circle(0.503, 0.511, 0.23, 48), 0.5);
    IncompressibleSolver solver(*b.fluid, walls(0.5), {.density = 2.0, .viscosity = 0.02});
    IncompressibleSolution s(*b.fluid);
    for (CellId id : b.fluid->CellIds()) {
        const Vec2& x = b.fluid->GetCell(id).Centroid();
        s.Velocity(id) = {std::sin(kPi * x[0]) + x[1], x[0] * x[1]};  // not divergence-free
    }
    const ProjectionResult init = solver.Initialize(s);
    CHECK(init.max_divergence_before > 0.5);
    CHECK(init.max_divergence_after < 1e-8 * init.max_divergence_before);
    CHECK_NEAR(solver.MaxDivergence(s), init.max_divergence_after, 1e-15);
    run(solver, s, 0.5);  // checks the divergence after every step
    std::printf("  cylinder in a cavity: %zu steps, max divergence %.2e\n", s.Step(), solver.MaxDivergence(s));
}

void test_gauge() {
    // Two cavities separated by a wall from bottom to top, both driven by the lid.
    Box b(20, Polygon{{0.463, -0.1}, {0.537, -0.1}, {0.537, 1.1}, {0.463, 1.1}});
    IncompressibleSolver solver(*b.fluid, walls(1.0), {.density = 1.0, .viscosity = 0.05});
    CHECK(solver.Geometry().RegionCount() == 2);
    IncompressibleSolution s(*b.fluid);
    solver.Initialize(s);
    run(solver, s, 0.3);
    std::vector<double> mean(2, 0.0), pmax(2, 0.0);
    const auto& g = solver.Geometry();
    for (std::size_t i = 0; i < g.CellCount(); ++i) {
        const double p = s.PressureField().Values()[i];
        mean[g.Region()[i]] += g.Areas()[i] * p;
        pmax[g.Region()[i]] = std::max(pmax[g.Region()[i]], std::fabs(p));
    }
    for (std::size_t r = 0; r < 2; ++r) {
        CHECK(pmax[r] > 0.01);  // a real pressure field in both regions
        CHECK_NEAR(mean[r], 0.0, 1e-12 * pmax[r]);
    }
}

void test_time_step() {
    // At rest, the viscous limit: corner cells have Σ A/d = 2 (internal) + 4 (walls).
    Box b(8);
    IncompressibleSolver solver(*b.fluid, walls(), {.density = 1.0, .viscosity = 0.01});
    IncompressibleSolution s(*b.fluid);
    CellId limiting = 0;
    const double h = 0.125;
    CHECK_NEAR(solver.EstimateDt(s, 0.5, &limiting), 0.5 * h * h / (6 * 0.01), 1e-14);
    const Vec2 c = b.fluid->GetCell(limiting).Centroid();
    CHECK((c[0] < h || c[0] > 1 - h) && (c[1] < h || c[1] > 1 - h));  // a corner
    CHECK(std::isinf(IncompressibleSolver(*b.fluid, walls(), {.viscosity = 0.0}).EstimateDt(s, 0.5)));
    // Flow adds the outflow term and lowers the step.
    for (FaceId id : b.fluid->FaceIds())
        if (b.fluid->GetFace(id).Neighbour()) s.FaceVelocity(id) = 0.3;
    CHECK(solver.EstimateDt(s, 0.5) < 0.5 * h * h / (6 * 0.01));
    // Small cut cells limit the step unless merged.
    Box cut(24, circle(0.503, 0.511, 0.23, 48), 0.0), merged(24, circle(0.503, 0.511, 0.23, 48), 0.5), plain(24);
    const auto dt = [](Box& box) {
        IncompressibleSolver sv(*box.fluid, walls(), {.viscosity = 0.01});
        return sv.EstimateDt(IncompressibleSolution(*box.fluid), 0.5);
    };
    const double dt_cut = dt(cut), dt_merged = dt(merged), dt_plain = dt(plain);
    std::printf("  viscous dt: regular %.3e, cut cells %.3e, merged %.3e\n", dt_plain, dt_cut, dt_merged);
    CHECK(dt_cut < 0.5 * dt_merged && dt_merged <= dt_plain);
    CHECK_THROWS_WITH("cfl must be in (0, 1]", solver.EstimateDt(s, 1.5));
}

void test_invalid_input() {
    Box b(8), solid(16, circle(0.503, 0.511, 0.23, 32));
    WallVelocities missing;
    for (const char* side : {"left", "right", "bottom"}) missing.Set(side, {0.0, 0.0});
    CHECK_THROWS_WITH("no boundary condition for tag 'top'", IncompressibleSolver(*b.fluid, missing, {}));
    WallVelocities leaking = walls();
    leaking.Set("top", {0.0, 1.0});
    CHECK_THROWS_WITH("walls are impermeable", IncompressibleSolver(*b.fluid, leaking, {}));
    WallVelocities spinning = walls();
    spinning.Set("solid_wall", {1.0, 0.0});
    CHECK_THROWS_WITH("embedded wall 'solid_wall' must be a stationary wall", IncompressibleSolver(*solid.fluid, spinning, {}));
    CHECK_THROWS_WITH("density must be positive", IncompressibleSolver(*b.fluid, walls(), {.density = 0.0}));
    CHECK_THROWS_WITH("viscosity must be non-negative", IncompressibleSolver(*b.fluid, walls(), {.viscosity = -1.0}));
    IncompressibleSolver solver(*b.fluid, walls(1.0), {});
    IncompressibleSolution s(*b.fluid), other(*solid.fluid);
    CHECK_THROWS_WITH("dt must be finite and positive", solver.Advance(s, 0.0));
    CHECK_THROWS_WITH("solution belongs to model part", solver.Advance(other, 0.01));
}

void test_failures() {
    Box b(16);
    IncompressibleSolution s(*b.fluid);
    IncompressibleSolver(*b.fluid, walls(1.0), {}).Initialize(s);
    IncompressibleSolver good(*b.fluid, walls(1.0), {});
    good.Advance(s, good.EstimateDt(s, 0.5));  // the lid has started the flow
    const std::vector<Vec2> u(s.VelocityField().Values().begin(), s.VelocityField().Values().end());
    const std::vector<double> q(s.FaceVelocityField().Values().begin(), s.FaceVelocityField().Values().end());
    const double t = s.Time();
    // Pressure solver limited to one iteration: no convergence.
    IncompressibleSolver starved(*b.fluid, walls(1.0), {.max_pressure_iterations = 1});
    CHECK_THROWS_WITH("pressure solve did not converge", starved.Advance(s, 0.001));
    // An impossible mass tolerance: the per-cell mass check fails.
    IncompressibleSolver strict(*b.fluid, walls(1.0), {.mass_tolerance = 1e-30});
    CHECK_THROWS_WITH("exceeds the mass tolerance", strict.Advance(s, 0.001));
    // The solution is unchanged after both failures.
    CHECK(s.Time() == t && s.Step() == 1);
    for (std::size_t i = 0; i < u.size(); ++i)
        CHECK(s.VelocityField().Values()[i][0] == u[i][0] && s.VelocityField().Values()[i][1] == u[i][1]);
    for (std::size_t k = 0; k < q.size(); ++k) CHECK(s.FaceVelocityField().Values()[k] == q[k]);
}

}  // namespace

int main() {
    cfd_test::run("fluid at rest", test_rest);
    cfd_test::run("initial projection and divergence", test_initialize_and_divergence);
    cfd_test::run("pressure gauge", test_gauge);
    cfd_test::run("time step", test_time_step);
    cfd_test::run("lid-driven cavity", test_cavity);
    cfd_test::run("invalid input", test_invalid_input);
    cfd_test::run("failures", test_failures);
    return cfd_test::summary("test_incompressible_solver");
}
