// Second-order options of the incompressible solver: limited linear convection
// with SSP-RK2. Taylor-Green vortex against the exact solution (order of
// accuracy, both schemes), lid-driven cavity against Ghia et al., fluid at rest
// around a cylinder, and option checks.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <numbers>
#include <optional>
#include <vector>

#include "cfd/core/model.hpp"
#include "cfd/fluid/incompressible/incompressible_solver.hpp"
#include "cfd/fv/cut_cell_builder.hpp"
#include "cfd/fv/stretched_axis.hpp"
#include "test_support.hpp"

using namespace cfd;
using namespace cfd::fluid::incompressible;

namespace {

constexpr double kPi = std::numbers::pi;
using Options = IncompressibleOptions;

/// @brief n x n square [0, size]² with an optional solid.
struct Box {
    Model model;
    ModelPart* fluid;
    fv::GridCellMap map;
    Box(std::size_t n, double size, const std::optional<Polygon>& solid = std::nullopt, double merge = 0.0)
        : Box(fv::CartesianGrid{n, n, size / static_cast<double>(n), size / static_cast<double>(n), {0.0, 0.0}}, solid,
              merge) {}
    explicit Box(const fv::CartesianGrid& grid, const std::optional<Polygon>& solid = std::nullopt, double merge = 0.0)
        : fluid(&model.CreateModelPart("Fluid")), map(fv::CutCellBuilder(grid, merge).Build(*fluid, solid)) {}
};

Options second_order(double nu) {
    return {.viscosity = nu, .convection = Options::Convection::Linear, .integrator = Options::TimeIntegrator::SspRk2};
}

/// @brief Run to `t_end` with CFL 0.5; every step must stay divergence-free.
void run(const IncompressibleSolver& solver, IncompressibleSolution& s, double t_end) {
    solver.Initialize(s);
    while (t_end - s.Time() > 1e-12) {
        const IncompressibleStepResult r = solver.Advance(s, std::min(t_end - s.Time(), solver.EstimateDt(s, 0.5)));
        if (!(r.max_divergence < 1e-6)) {
            CHECK(r.max_divergence < 1e-6);
            return;
        }
    }
}

/// @brief Taylor-Green vortex u = (sin x cos y, −cos x sin y) e^{−2νt} on
///        [0, π]², whose boundary velocity is tangential: walls moving with the
///        exact solution. Relative L2 velocity error at t = 1.
double taylor_green_error(const fv::CartesianGrid& grid, const Options& options) {
    const double nu = options.viscosity;
    const auto exact = [nu](const Vec2& x, double t) {
        const double f = std::exp(-2.0 * nu * t);
        return Vec2{std::sin(x[0]) * std::cos(x[1]) * f, -std::cos(x[0]) * std::sin(x[1]) * f};
    };
    Box b(grid);
    IncompressibleBoundaries walls;
    for (const char* side : {"left", "right", "bottom", "top"}) walls.SetWall(side, exact);
    const IncompressibleSolver solver(*b.fluid, walls, options);
    IncompressibleSolution s(*b.fluid);
    for (CellId id : b.fluid->CellIds()) s.Velocity(id) = exact(b.fluid->GetCell(id).Centroid(), 0.0);
    run(solver, s, 1.0);
    double err = 0.0, norm = 0.0;
    for (CellId id : b.fluid->CellIds()) {
        const Cell& c = b.fluid->GetCell(id);
        const Vec2 e = exact(c.Centroid(), s.Time()), u = s.Velocity(id);
        err += c.Area() * ((u[0] - e[0]) * (u[0] - e[0]) + (u[1] - e[1]) * (u[1] - e[1]));
        norm += c.Area() * (e[0] * e[0] + e[1] * e[1]);
    }
    return std::sqrt(err / norm);
}

fv::CartesianGrid uniform(std::size_t n) {
    const double h = kPi / static_cast<double>(n);
    return {n, n, h, h, {0.0, 0.0}};
}

/// @brief Taylor-Green vortex on grids stretched towards all walls and towards
///        an inner interval; every spacing is halved from one grid to the next.
void test_taylor_green_stretched() {
    double e[3];
    std::size_t n[3];
    for (int k = 0; k < 3; ++k) {
        const double f = std::pow(0.5, k);
        const auto lines = [f](std::vector<std::array<double, 2>> fine) {
            return fv::StretchedAxis{0.0, kPi, 0.12 * f, std::pow(1.25, f), 0.4 * f, std::move(fine)}.Lines();
        };
        const fv::CartesianGrid grid(lines({{0.0, 0.0}, {kPi, kPi}}), lines({{0.0, 0.0}, {1.8, 2.1}}));
        n[k] = grid.Nx() * grid.Ny();
        e[k] = taylor_green_error(grid, second_order(0.05));
    }
    const double o1 = std::log2(e[0] / e[1]), o2 = std::log2(e[1] / e[2]);
    std::printf("  Taylor-Green on stretched grids (%zu / %zu / %zu squares, growth 1.25 on the first): "
                "%.3e %.3e %.3e (order %.2f, %.2f)\n",
                n[0], n[1], n[2], e[0], e[1], e[2], o1, o2);
    CHECK(o2 > 1.8);
}

void test_taylor_green_order() {
    const double nu = 0.05;
    const Options first{.viscosity = nu};
    double e1[3], e2[3];
    const std::size_t grids[3] = {16, 32, 64};
    for (int k = 0; k < 3; ++k) {
        e1[k] = taylor_green_error(uniform(grids[k]), first);
        e2[k] = taylor_green_error(uniform(grids[k]), second_order(nu));
    }
    const double o1 = std::log2(e1[1] / e1[2]), o2 = std::log2(e2[1] / e2[2]);
    std::printf("  Taylor-Green, nu = %.2f, t = 1, relative L2 error on 16 / 32 / 64:\n"
                "    upwind + forward Euler: %.3e %.3e %.3e (order %.2f, %.2f)\n"
                "    linear + SSP-RK2:       %.3e %.3e %.3e (order %.2f, %.2f)\n",
                nu, e1[0], e1[1], e1[2], std::log2(e1[0] / e1[1]), o1, e2[0], e2[1], e2[2],
                std::log2(e2[0] / e2[1]), o2);
    CHECK(o2 > 1.8);
    CHECK(o1 < 1.3);
    CHECK(e2[2] < 0.25 * e1[2]);
}

/// @brief Lid-driven cavity, Re = 100, 32 x 32, t = 15: largest deviation from
///        Ghia et al. on both centre lines.
void test_cavity_second_order() {
    const double ghia_u[][2] = {{0.9766, 0.84123}, {0.9531, 0.68717}, {0.8516, 0.23151}, {0.7344, 0.00332},
                                {0.6172, -0.13641}, {0.5000, -0.20581}, {0.4531, -0.21090}, {0.2813, -0.15662},
                                {0.1719, -0.10150}, {0.1016, -0.06434}, {0.0625, -0.04192}};
    const double ghia_v[][2] = {{0.9688, -0.05906}, {0.9453, -0.10313}, {0.9063, -0.16914}, {0.8594, -0.22445},
                                {0.8047, -0.24533}, {0.5000, 0.05454}, {0.2344, 0.17527}, {0.1563, 0.16077},
                                {0.0938, 0.12317}, {0.0625, 0.09233}};
    const std::size_t n = 32;
    Box b(n, 1.0);
    WallVelocities w;
    for (const char* side : {"left", "right", "bottom"}) w.Set(side, {0.0, 0.0});
    w.Set("top", {1.0, 0.0});
    const IncompressibleSolver solver(*b.fluid, w, second_order(0.01));
    IncompressibleSolution s(*b.fluid);
    run(solver, s, 15.0);
    // Bilinear interpolation of the cell-centre values (regular grid).
    const double h = 1.0 / static_cast<double>(n);
    std::vector<Vec2> grid(n * n);
    for (CellId id : b.fluid->CellIds()) {
        const auto& g = b.fluid->GetCell(id).GridIndex();
        grid[g[1] * n + g[0]] = s.Velocity(id);
    }
    const auto sample = [&](double x, double y, std::size_t d) {
        const double fx = std::clamp(x / h - 0.5, 0.0, n - 1.0001), fy = std::clamp(y / h - 0.5, 0.0, n - 1.0001);
        const auto i = static_cast<std::size_t>(fx), j = static_cast<std::size_t>(fy);
        const double a = fx - i, c = fy - j;
        return (1 - a) * (1 - c) * grid[j * n + i][d] + a * (1 - c) * grid[j * n + i + 1][d] +
               (1 - a) * c * grid[(j + 1) * n + i][d] + a * c * grid[(j + 1) * n + i + 1][d];
    };
    double err = 0.0;
    for (const auto& [y, u] : ghia_u) err = std::max(err, std::fabs(sample(0.5, y, 0) - u));
    for (const auto& [x, v] : ghia_v) err = std::max(err, std::fabs(sample(x, 0.5, 1) - v));
    std::printf("  lid-driven cavity Re = 100, 32 x 32, linear + SSP-RK2: max |error| vs Ghia %.4f "
                "(upwind + forward Euler: 0.0231), u(0.5, 0.4531) = %.4f (Ghia -0.2109)\n",
                err, sample(0.5, 0.4531, 0));
    CHECK(err < 0.012);
}

/// @brief Fluid at rest around a cylinder (merged cut cells) stays at rest.
void test_rest() {
    Polygon circle;
    for (int k = 0; k < 48; ++k) {
        const double t = (k + 0.37) * 2.0 * kPi / 48;
        circle.push_back({0.503 + 0.23 * std::cos(t), 0.511 + 0.23 * std::sin(t)});
    }
    Box b(24, 1.0, circle, 0.5);
    WallVelocities w;
    for (const char* side : {"left", "right", "bottom", "top", "solid_wall"}) w.Set(side, {0.0, 0.0});
    const IncompressibleSolver solver(*b.fluid, w, second_order(0.01));
    IncompressibleSolution s(*b.fluid);
    solver.Initialize(s);
    for (int k = 0; k < 5; ++k) solver.Advance(s, 0.01);
    double m = 0.0;
    for (CellId id : b.fluid->CellIds()) m = std::max({m, std::fabs(s.Velocity(id)[0]), std::fabs(s.Velocity(id)[1])});
    CHECK(m == 0.0);
}

void test_options() {
    Box b(4, 1.0);
    WallVelocities w;
    for (const char* side : {"left", "right", "bottom", "top"}) w.Set(side, {0.0, 0.0});
    CHECK_THROWS_WITH("linear convection needs the SspRk2 integrator",
                      IncompressibleSolver(*b.fluid, w, {.convection = Options::Convection::Linear}));
    // The convective time-step limit halves with linear convection.
    IncompressibleBoundaries lid;
    for (const char* side : {"left", "right", "bottom"}) lid.SetWall(side, {0.0, 0.0});
    lid.SetWall("top", {1.0, 0.0});
    const IncompressibleSolver up(*b.fluid, lid, {.viscosity = 0.0});
    const IncompressibleSolver lin(*b.fluid, lid, {.viscosity = 0.0, .convection = Options::Convection::Linear,
                                                   .integrator = Options::TimeIntegrator::SspRk2});
    IncompressibleSolution s(*b.fluid);
    for (CellId id : b.fluid->CellIds()) s.Velocity(id) = {0.3, 0.0};
    up.Initialize(s);
    CHECK_NEAR(lin.EstimateDt(s, 1.0), 0.5 * up.EstimateDt(s, 1.0), 1e-15);
    IncompressibleBoundaries bad;
    CHECK_THROWS_WITH("empty velocity profile", bad.SetWall("top", IncompressibleBoundaries::Profile{}));
}

}  // namespace

int main() {
    cfd_test::run("Taylor-Green order", test_taylor_green_order);
    cfd_test::run("Taylor-Green on stretched grids", test_taylor_green_stretched);
    cfd_test::run("cavity, second order", test_cavity_second_order);
    cfd_test::run("rest, second order", test_rest);
    cfd_test::run("options", test_options);
    return cfd_test::summary("test_incompressible_second_order");
}
