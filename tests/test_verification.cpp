// Verification against exact solutions (spec §8.4): exact Riemann solver,
// Sod tube grid refinement, flow past a cylinder translated by fractions of a
// cell, wall reflections, smooth advection order, oblique and bow shocks; the
// second-order scheme is checked against the first-order one. Measured values
// are printed so the tables in docs/verification.md can be reproduced.

#include <cmath>
#include <cstdio>
#include <numbers>
#include <vector>

#include "cfd/core/measures.hpp"
#include "cfd/core/model.hpp"
#include "cfd/fluid/compressible/compressible_euler_solver.hpp"
#include "cfd/fluid/compressible/exact_riemann_solver.hpp"
#include "cfd/fluid/compressible/fluxes.hpp"
#include "cfd/fluid/compressible/ideal_gas.hpp"
#include "cfd/fluid/compressible/oblique_shock.hpp"
#include "cfd/fv/cut_cell_builder.hpp"
#include "cfd/fv/stretched_axis.hpp"
#include "test_support.hpp"

using namespace cfd;
using namespace cfd::fluid::compressible;

namespace {

constexpr double kGamma = 1.4;

/// @brief Toro (2009) table 4.3: star states of five Riemann problems.
void test_exact_riemann() {
    struct Case {
        Primitive left, right;
        double p, u, rho_l, rho_r;
    };
    const Case cases[] = {
        {{1.0, 0.0, 0.0, 1.0}, {0.125, 0.0, 0.0, 0.1}, 0.30313, 0.92745, 0.42632, 0.26557},
        {{1.0, -2.0, 0.0, 0.4}, {1.0, 2.0, 0.0, 0.4}, 0.00189, 0.0, 0.02185, 0.02185},
        {{1.0, 0.0, 0.0, 1000.0}, {1.0, 0.0, 0.0, 0.01}, 460.894, 19.5975, 0.57506, 5.99924},
        {{1.0, 0.0, 0.0, 0.01}, {1.0, 0.0, 0.0, 100.0}, 46.0950, -6.19633, 5.99242, 0.57511},
        {{5.99924, 19.5975, 0.0, 460.894}, {5.99242, -6.19633, 0.0, 46.0950}, 1691.64, 8.68975, 14.2823, 31.0426},
    };
    for (const Case& c : cases) {
        const ExactRiemannSolver ex(c.left, c.right, kGamma);
        // Reference values have 5-6 significant digits (some only 3 decimals).
        const auto rel = [](double a, double b) { return std::fabs(a - b) / std::max(std::fabs(b), 1.0); };
        CHECK(rel(ex.StarPressure(), c.p) < 5e-5);
        CHECK(std::fabs(ex.StarVelocity() - c.u) < 5e-5 * std::max(1.0, std::fabs(c.u)));
        CHECK(rel(ex.Sample(ex.StarVelocity() - 1e-9).rho, c.rho_l) < 5e-5);
        CHECK(rel(ex.Sample(ex.StarVelocity() + 1e-9).rho, c.rho_r) < 5e-5);
        CHECK(ex.Sample(-1e3).rho == c.left.rho && ex.Sample(1e3).p == c.right.p);
    }
    const ExactRiemannSolver same({1.0, 0.3, 0.1, 2.0}, {1.0, 0.3, 0.1, 2.0}, kGamma);
    CHECK_NEAR(same.StarPressure(), 2.0, 1e-14);
    CHECK_NEAR(same.Sample(0.1).u, 0.3, 1e-14);
    CHECK_THROWS_WITH("vacuum", ExactRiemannSolver({1.0, -10.0, 0.0, 0.1}, {1.0, 10.0, 0.0, 0.1}, kGamma));
}

/// @brief L1 density error per unit length of the Sod tube on n x 2 cells at t = 0.2.
double sod_error(std::size_t n, const SolverOptions& options) {
    const double h = 1.0 / static_cast<double>(n);
    const fv::CartesianGrid g{n, 2, h, h, {0.0, 0.0}};
    Model model;
    ModelPart& fluid = model.CreateModelPart("Fluid");
    fv::CutCellBuilder(g).Build(fluid, std::nullopt);
    BoundarySettings bc;
    bc.Set("left", BoundaryType::Transmissive);
    bc.Set("right", BoundaryType::Transmissive);
    bc.Set("bottom", BoundaryType::SlipWall);
    bc.Set("top", BoundaryType::SlipWall);
    const Primitive left{1.0, 0.0, 0.0, 1.0}, right{0.125, 0.0, 0.0, 0.1};
    FluidSolution s(fluid);
    for (CellId id : fluid.CellIds())
        s.State(id) = to_conserved(fluid.GetCell(id).Centroid()[0] < 0.5 ? left : right, kGamma);
    CompressibleEulerSolver solver(fluid, kGamma, bc, options);
    const double end = 0.2;  // waves stay inside [0.26, 0.86]
    while (end - s.Time() > 1e-12) solver.Advance(s, std::min(end - s.Time(), solver.EstimateDt(s, 0.4)));

    const ExactRiemannSolver exact(left, right, kGamma);
    double err = 0.0, max_v = 0.0;
    for (CellId id : fluid.CellIds()) {
        const Cell& c = fluid.GetCell(id);
        const Primitive w = to_primitive(s.State(id), kGamma);
        err += c.Area() * std::fabs(w.rho - exact.Sample((c.Centroid()[0] - 0.5) / end).rho);
        max_v = std::max(max_v, std::fabs(w.v));
    }
    CHECK(max_v < 1e-12);  // the 2D embedding stays one-dimensional
    return err / (2.0 * h);  // divide by the tube height
}

/// @brief Second-order scheme: limited linear reconstruction with SSP-RK2.
const SolverOptions kSecondOrder{.reconstruction = Reconstruction::Linear, .integrator = TimeIntegrator::SspRk2};

void test_sod_convergence() {
    std::printf("Sod tube, L1 density error at t = 0.2:\n");
    const std::vector<std::pair<const char*, SolverOptions>> schemes{
        {"rusanov", {}}, {"hllc", {.flux = FluxScheme::Hllc}}, {"rusanov 2nd", kSecondOrder}};
    std::vector<double> first;
    for (const auto& [name, options] : schemes) {
        std::vector<double> errors;
        for (std::size_t n : {100, 200, 400, 800}) {
            errors.push_back(sod_error(n, options));
            const std::size_t k = errors.size() - 1;
            std::printf("  %-11s n = %4zu  error = %.5e", name, n, errors[k]);
            if (k > 0) std::printf("  observed order = %.3f", std::log2(errors[k - 1] / errors[k]));
            if (!first.empty()) std::printf("  (%.0f%% of rusanov)", 100.0 * errors[k] / first[k]);
            std::printf("\n");
        }
        for (std::size_t k = 1; k < errors.size(); ++k) CHECK(errors[k] < 0.85 * errors[k - 1]);
        if (first.empty())
            first = errors;
        else
            for (std::size_t k = 0; k < errors.size(); ++k) CHECK(errors[k] < 0.8 * first[k]);
    }
}

/// @brief L1 density error of a Gaussian density pulse advected at constant
///        velocity and pressure (an exact contact solution) across the unit
///        square, along x or diagonally.
double pulse_error(const fv::CartesianGrid& g, bool diagonal, const SolverOptions& options) {
    Model model;
    ModelPart& fluid = model.CreateModelPart("Fluid");
    fv::CutCellBuilder(g).Build(fluid, std::nullopt);
    BoundarySettings bc;
    for (const char* side : {"left", "right"}) bc.Set(side, BoundaryType::Transmissive);
    for (const char* side : {"bottom", "top"})
        bc.Set(side, diagonal ? BoundaryType::Transmissive : BoundaryType::SlipWall);
    const Vec2 u = diagonal ? Vec2{0.5, 0.5} : Vec2{1.0, 0.0};
    const Vec2 start = diagonal ? Vec2{0.3, 0.3} : Vec2{0.3, 0.0};
    const double width = diagonal ? 0.1 : 0.08, end = diagonal ? 0.6 : 0.4;
    const auto density = [&](const Vec2& x, double t) {
        const double dx = x[0] - start[0] - u[0] * t, dy = diagonal ? x[1] - start[1] - u[1] * t : 0.0;
        return 1.0 + 0.5 * std::exp(-(dx * dx + dy * dy) / (width * width));
    };
    FluidSolution s(fluid);
    for (CellId id : fluid.CellIds())
        s.State(id) = to_conserved({density(fluid.GetCell(id).Centroid(), 0.0), u[0], u[1], 1.0}, kGamma);
    CompressibleEulerSolver solver(fluid, kGamma, bc, options);
    while (end - s.Time() > 1e-12) solver.Advance(s, std::min(end - s.Time(), solver.EstimateDt(s, 0.4)));
    double err = 0.0, area = 0.0;
    for (CellId id : fluid.CellIds()) {
        const Cell& c = fluid.GetCell(id);
        err += c.Area() * std::fabs(to_primitive(s.State(id), kGamma).rho - density(c.Centroid(), end));
        area += c.Area();
    }
    return err / area;
}

/// @brief The pulse along x through a zone of squares 4 times smaller than the
///        largest; every spacing is halved from one grid to the next.
void test_smooth_order_stretched() {
    std::printf("Smooth density pulse on stretched grids, 2nd order:\n");
    std::vector<double> errors;
    for (const double f : {1.0, 0.5, 0.25}) {
        const std::vector<double> x =
            fv::StretchedAxis{0.0, 1.0, 0.005 * f, std::pow(1.15, f), 0.02 * f, {{0.45, 0.5}}}.Lines();
        errors.push_back(pulse_error({x, {0.0, 0.01, 0.02}}, false, kSecondOrder));
        std::printf("  %3zu squares  error = %.4e", x.size() - 1, errors.back());
        if (errors.size() > 1) std::printf("  order = %.2f", std::log2(errors[errors.size() - 2] / errors.back()));
        std::printf("\n");
    }
    CHECK(std::log2(errors[0] / errors[2]) / 2.0 > 1.8);
}

void test_smooth_order() {
    std::printf("Smooth density pulse, L1 density error:\n");
    for (std::size_t dims : {1, 2}) {
        const std::vector<std::size_t> grids = dims == 1 ? std::vector<std::size_t>{50, 100, 200, 400}
                                                         : std::vector<std::size_t>{25, 50, 100};
        for (const auto& [name, options] : {std::pair<const char*, SolverOptions>{"1st order", {}},
                                            std::pair<const char*, SolverOptions>{"2nd order", kSecondOrder}}) {
            std::vector<double> errors;
            for (std::size_t n : grids) {
                const double h = 1.0 / static_cast<double>(n);
                errors.push_back(pulse_error({n, dims == 1 ? 2 : n, h, h, {0.0, 0.0}}, dims == 2, options));
                std::printf("  %s %s n = %3zu  error = %.4e", dims == 1 ? "along x " : "diagonal", name, n,
                            errors.back());
                if (errors.size() > 1)
                    std::printf("  order = %.2f", std::log2(errors[errors.size() - 2] / errors.back()));
                std::printf("\n");
            }
            // Mean order over the refinements: about 2 for the second-order scheme;
            // the first-order one is still pre-asymptotic (0.4-0.7) on this narrow pulse.
            const double order = std::log2(errors.front() / errors.back()) / static_cast<double>(errors.size() - 1);
            if (options.reconstruction == Reconstruction::Linear)
                CHECK(order > 1.8);
            else
                CHECK(order > 0.3 && order < 1.2);
        }
    }
}

/// @brief L1 density error of gas moving with velocity u along a tube whose
///        left end is a slip wall, against the exact wall Riemann problem.
double wall_error(std::size_t n, double u, const SolverOptions& options) {
    const double h = 1.0 / static_cast<double>(n);
    const fv::CartesianGrid g{n, 2, h, h, {0.0, 0.0}};
    Model model;
    ModelPart& fluid = model.CreateModelPart("Fluid");
    fv::CutCellBuilder(g).Build(fluid, std::nullopt);
    BoundarySettings bc;
    bc.Set("left", BoundaryType::SlipWall);
    bc.Set("right", BoundaryType::Transmissive);
    bc.Set("bottom", BoundaryType::SlipWall);
    bc.Set("top", BoundaryType::SlipWall);
    const Primitive gas{1.4, u, 0.0, 1.0};  // c = 1
    FluidSolution s(fluid);
    for (CellId id : fluid.CellIds()) s.State(id) = to_conserved(gas, kGamma);
    CompressibleEulerSolver solver(fluid, kGamma, bc, options);
    const double end = 0.25;
    while (end - s.Time() > 1e-12) solver.Advance(s, std::min(end - s.Time(), solver.EstimateDt(s, 0.4)));
    const ExactRiemannSolver exact({1.4, -u, 0.0, 1.0}, gas, kGamma);  // mirror | gas, wall at x = 0
    double err = 0.0;
    for (CellId id : fluid.CellIds()) {
        const Cell& c = fluid.GetCell(id);
        err += c.Area() * std::fabs(to_primitive(s.State(id), kGamma).rho - exact.Sample(c.Centroid()[0] / end).rho);
    }
    return err / (2.0 * h);
}

void test_wall_reflection() {
    std::printf("Gas against / away from a wall, L1 density error at t = 0.25:\n");
    const SolverOptions exact_wall{.wall_pressure = WallPressureModel::Exact};
    for (double u : {-2.0, 1.5}) {  // compression (reflected shock), expansion at 1.5c
        for (const auto& [name, options] : {std::pair<const char*, SolverOptions>{"reflected", {}},
                                            std::pair<const char*, SolverOptions>{"exact", exact_wall}}) {
            if (u > 0.0 && options.wall_pressure == WallPressureModel::Reflected) {
                // p* = p + ρu² - (u + c)ρu < 0: the reflected model must stop.
                CHECK_THROWS_WITH("nonphysical slip-wall pressure", wall_error(100, u, options));
                continue;
            }
            const double e1 = wall_error(100, u, options), e2 = wall_error(200, u, options);
            std::printf("  u = %+.1f  %-9s n = 100: %.4e  n = 200: %.4e  order = %.2f\n", u, name, e1, e2,
                        std::log2(e1 / e2));
            CHECK(e2 < 0.8 * e1);
            CHECK(e2 < 0.05);
        }
    }
}

/// @brief Tube of n x 2 cells, slip walls on bottom and top.
struct Tube {
    Model model;
    ModelPart* fluid = nullptr;
    explicit Tube(std::size_t n) {
        const double h = 1.0 / static_cast<double>(n);
        fluid = &model.CreateModelPart("Fluid");
        fv::CutCellBuilder(fv::CartesianGrid{n, 2, h, h, {0.0, 0.0}}).Build(*fluid, std::nullopt);
    }
};

/// @brief Largest |p - p_ref| after running `s` to `end`.
double run_and_deviation(CompressibleEulerSolver& solver, FluidSolution& s, double end, double p_ref) {
    while (end - s.Time() > 1e-12) solver.Advance(s, std::min(end - s.Time(), solver.EstimateDt(s, 0.4)));
    double dev = 0.0;
    for (CellId id : s.Part().CellIds()) dev = std::max(dev, std::fabs(to_primitive(s.State(id), kGamma).p - p_ref));
    return dev;
}

void test_characteristic_boundary() {
    const std::vector<std::pair<const char*, BoundaryType>> types{{"transmissive", BoundaryType::Transmissive},
                                                                  {"farfield", BoundaryType::Farfield},
                                                                  {"characteristic", BoundaryType::Characteristic}};
    // 1. Gas of lower density (a contact, same p and u) flows out at u = 0.5.
    //    Exactly, the pressure stays 1; any change is reflected from the outlet.
    double transmissive_drho = 0.0;
    std::printf("Contact leaving through the outlet at t = 1.2 (exact: p = 1, density advected):\n");
    for (const auto& [name, type] : types) {
        Tube t(100);
        BoundarySettings bc;
        bc.Set("left", BoundaryType::Characteristic);  // inflow of the far-field gas
        bc.Set("right", type);
        bc.Set("bottom", BoundaryType::SlipWall);
        bc.Set("top", BoundaryType::SlipWall);
        bc.SetFarfieldState({1.4, 0.5, 0.0, 1.0});
        FluidSolution s(*t.fluid);
        for (CellId id : t.fluid->CellIds()) {
            const double x = t.fluid->GetCell(id).Centroid()[0];
            s.State(id) = to_conserved({1.05 + 0.35 * std::tanh((0.5 - x) / 0.05), 0.5, 0.0, 1.0}, kGamma);
        }
        CompressibleEulerSolver solver(*t.fluid, kGamma, bc, kSecondOrder);
        const double dp = run_and_deviation(solver, s, 1.2, 1.0);
        double drho = 0.0;  // largest density error against the advected profile
        for (CellId id : t.fluid->CellIds()) {
            const double x = t.fluid->GetCell(id).Centroid()[0] - 0.5 * 1.2;
            drho = std::max(drho, std::fabs(to_primitive(s.State(id), kGamma).rho -
                                            (1.05 + 0.35 * std::tanh((0.5 - x) / 0.05))));
        }
        std::printf("  %-14s max |p - 1| = %.3e  max density error = %.3e\n", name, dp, drho);
        // Transmissive is exact here (all waves leave, the state is copied);
        // characteristic must match it, the fixed far field pulls the outflow.
        if (type == BoundaryType::Transmissive) transmissive_drho = drho;
        if (type == BoundaryType::Farfield) CHECK(drho > 1.1 * transmissive_drho);
        if (type == BoundaryType::Characteristic) CHECK(dp < 1e-12 && drho < 1.0001 * transmissive_drho);
    }
    // 2. Subsonic flow (u = 0.5) starting at the wrong pressure (1.2) with the same
    //    far field on both ends must relax to the far-field pressure 1.
    std::printf("Subsonic tube relaxing to the far field, largest |p - 1| at t = 6:\n");
    for (const auto& [name, type] : types) {
        Tube t(100);
        BoundarySettings bc;
        bc.Set("left", type);
        bc.Set("right", type);
        bc.Set("bottom", BoundaryType::SlipWall);
        bc.Set("top", BoundaryType::SlipWall);
        bc.SetFarfieldState({1.4, 0.5, 0.0, 1.0});
        FluidSolution s(*t.fluid);
        for (CellId id : t.fluid->CellIds()) s.State(id) = to_conserved({1.4, 0.5, 0.0, 1.2}, kGamma);
        CompressibleEulerSolver solver(*t.fluid, kGamma, bc, kSecondOrder);
        const double left = run_and_deviation(solver, s, 6.0, 1.0);
        std::printf("  %-14s %.3e\n", name, left);
        if (type == BoundaryType::Transmissive) CHECK(left > 0.19);  // nothing pulls it back
        if (type == BoundaryType::Characteristic) CHECK(left < 1e-10);
    }
}

/// @brief x force on the solid, Σ_walls p* n_x A, after running to t_end.
struct CylinderResult {
    double fluid_area, expected_area, force_x, force_y, mass_change, boundary_mass;
    std::size_t cut_cells;
};

CylinderResult run_cylinder(double shift) {
    const double h = 1.0 / 40.0;
    const fv::CartesianGrid g{80, 40, h, h, {0.0, 0.0}};
    Polygon circle;
    for (int k = 0; k < 48; ++k) {
        const double t = 2.0 * std::numbers::pi * k / 48;
        circle.push_back({0.6 + shift * h + 0.153 * std::cos(t), 0.5 + 0.153 * std::sin(t)});
    }
    Model model;
    ModelPart& fluid = model.CreateModelPart("Fluid");
    fv::CutCellBuilder(g).Build(fluid, circle);
    BoundarySettings bc;
    bc.Set("left", BoundaryType::Transmissive);
    bc.Set("right", BoundaryType::Transmissive);
    bc.Set("bottom", BoundaryType::SlipWall);
    bc.Set("top", BoundaryType::SlipWall);
    FluidSolution s(fluid);
    const Conserved U0 = to_conserved({1.0, 0.3, 0.0, 1.0 / kGamma}, kGamma);  // Mach 0.3
    CylinderResult r{};
    for (CellId id : fluid.CellIds()) {
        s.State(id) = U0;
        r.fluid_area += fluid.GetCell(id).Area();
        r.cut_cells += fluid.GetCell(id).Kind() == CellKind::Cut;
    }
    r.expected_area = 2.0 - std::fabs(signed_area(circle));
    CompressibleEulerSolver solver(fluid, kGamma, bc);
    double mass0 = 0.0;
    for (CellId id : fluid.CellIds()) mass0 += fluid.GetCell(id).Area() * s.State(id)[0];
    const double end = 0.3;
    while (end - s.Time() > 1e-12) {
        const double dt = std::min(end - s.Time(), solver.EstimateDt(s, 0.4));
        // Mass through the outer boundary during this step (first-order consistent).
        for (FaceId fid : fluid.FaceIds()) {
            const Face& f = fluid.GetFace(fid);
            if (f.Kind() == FaceKind::OuterBoundary &&
                fluid.GetConditionForFace(fid).Tag() != "bottom" && fluid.GetConditionForFace(fid).Tag() != "top")
                r.boundary_mass += dt * f.Length() * normal_flux(s.State(f.Owner()), f.Normal(), kGamma)[0];
        }
        solver.Advance(s, dt);
    }
    double mass = 0.0;
    for (CellId id : fluid.CellIds()) mass += fluid.GetCell(id).Area() * s.State(id)[0];
    r.mass_change = mass - mass0;
    for (FaceId fid : fluid.FaceIds()) {
        const Face& f = fluid.GetFace(fid);
        if (f.Kind() != FaceKind::EmbeddedWall) continue;
        const double p_star = wall_pressure(s.State(f.Owner()), f.Normal(), kGamma);
        r.force_x += p_star * f.Normal()[0] * f.Length();
        r.force_y += p_star * f.Normal()[1] * f.Length();
    }
    return r;
}

void test_cylinder_translation() {
    // r = 0.153 keeps every vertex off the grid lines (r = 0.15 puts the lowest
    // vertex exactly on y = 0.35, a pinch point the builder rejects).
    std::printf("Cylinder (r = 0.153, 48-gon) on an 80 x 40 grid, Mach 0.3, t = 0.3:\n");
    std::vector<CylinderResult> results;
    for (double shift : {0.0, 0.3, 0.7}) {
        const CylinderResult r = run_cylinder(shift);
        std::printf("  shift = %.1f h  cut cells = %zu  area error = %.2e  Fx = %.6f  Fy = %.2e  "
                    "mass balance error = %.2e\n",
                    shift, r.cut_cells, r.fluid_area - r.expected_area, r.force_x, r.force_y,
                    r.mass_change + r.boundary_mass);
        CHECK_NEAR(r.fluid_area, r.expected_area, 1e-12);
        CHECK_NEAR(r.mass_change + r.boundary_mass, 0.0, 1e-12);  // mass change = net boundary inflow
        results.push_back(r);
    }
    for (const CylinderResult& r : results) {
        CHECK(r.force_x > 0.0);                                                // pushed downstream
        CHECK(std::fabs(r.force_x - results[0].force_x) < 0.05 * results[0].force_x);  // insensitive to shift
        CHECK(std::fabs(r.force_y) < 0.05 * r.force_x);                      // symmetric flow
    }
}

}  // namespace

/// @brief Steady Mach 2 flow over a 10° ramp compared with oblique-shock theory.
struct RampResult {
    double pressure_ratio, density_ratio, mach, shock_angle;  ///< Averages behind the shock; β in degrees.
};

RampResult run_ramp(std::size_t n, const SolverOptions& options = {}) {
    // Domain [0, 1] x [0, 0.5], ramp corner at x = 0.25 on the bottom wall; the
    // solid extends beyond the domain and is clipped.
    const double h = 1.0 / static_cast<double>(n), xc = 0.25;
    const double theta = 10.0 * std::numbers::pi / 180.0, t = std::tan(theta);
    const fv::CartesianGrid g{n, n / 2, h, h, {0.0, 0.0}};
    const Polygon ramp{{xc - 0.1 / t, -0.1}, {1.5, -0.1}, {1.5, (1.5 - xc) * t}};
    Model model;
    ModelPart& fluid = model.CreateModelPart("Fluid");
    const fv::GridCellMap map = fv::CutCellBuilder(g, 0.5).Build(fluid, ramp);
    BoundarySettings bc;
    for (const char* side : {"left", "right", "top"}) bc.Set(side, BoundaryType::Transmissive);
    bc.Set("bottom", BoundaryType::SlipWall);
    FluidSolution s(fluid);
    const Primitive W1{1.4, 2.0, 0.0, 1.0};  // c = 1, Mach 2
    for (CellId id : fluid.CellIds()) s.State(id) = to_conserved(W1, kGamma);
    CompressibleEulerSolver solver(fluid, kGamma, bc, options);
    while (1.0 - s.Time() > 1e-12) solver.Advance(s, std::min(1.0 - s.Time(), solver.EstimateDt(s, 0.4)));

    const ObliqueShock exact(2.0, theta, kGamma);
    const double tb = std::tan(exact.ShockAngle());
    RampResult r{};
    std::size_t count = 0;
    for (CellId id : fluid.CellIds()) {
        const Vec2 c = fluid.GetCell(id).Centroid();
        if (c[0] < 0.55 || c[0] > 0.85 || c[1] < (c[0] - xc) * t + 3.0 * h || c[1] > (c[0] - xc) * tb - 5.0 * h)
            continue;  // clear of the smeared shock and the wall layer
        const Primitive w = to_primitive(s.State(id), kGamma);
        r.pressure_ratio += w.p / W1.p;
        r.density_ratio += w.rho / W1.rho;
        r.mach += std::hypot(w.u, w.v) / sound_speed(w, kGamma);
        ++count;
    }
    r.pressure_ratio /= static_cast<double>(count);
    r.density_ratio /= static_cast<double>(count);
    r.mach /= static_cast<double>(count);

    // Shock position per grid column: where p falls through the mid level; fit a line.
    const double mid = 0.5 * (1.0 + exact.PressureRatio()) * W1.p;
    double sx = 0, sy = 0, sxx = 0, sxy = 0, m = 0;
    for (std::size_t i = 0; i < g.Nx(); ++i) {
        const double x = g.XLine(i) + 0.5 * h;
        if (x < 0.45 || x > 0.75) continue;
        for (std::size_t j = 0; j + 1 < g.Ny(); ++j) {
            const auto a = map.CellAt(i, j), b = map.CellAt(i, j + 1);
            if (!a || !b || *a == *b) continue;
            const double pa = to_primitive(s.State(*a), kGamma).p, pb = to_primitive(s.State(*b), kGamma).p;
            const double ya = fluid.GetCell(*a).Centroid()[1], yb = fluid.GetCell(*b).Centroid()[1];
            if (pa >= mid && pb < mid) {
                const double y = ya + (pa - mid) / (pa - pb) * (yb - ya);
                sx += x, sy += y, sxx += x * x, sxy += x * y, m += 1;
            }
        }
    }
    r.shock_angle = std::atan((m * sxy - sx * sy) / (m * sxx - sx * sx)) * 180.0 / std::numbers::pi;
    return r;
}

void test_oblique_shock_ramp() {
    const ObliqueShock exact(2.0, 10.0 * std::numbers::pi / 180.0, kGamma);
    const double beta = exact.ShockAngle() * 180.0 / std::numbers::pi;
    double previous = 1.0, first_order_40 = 1.0;
    for (std::size_t n : {40, 80}) {
        const RampResult r = run_ramp(n);
        const double ep = std::fabs(r.pressure_ratio / exact.PressureRatio() - 1.0);
        std::printf("  ramp n = %zu: p2/p1 = %.4f (exact %.4f), rho2/rho1 = %.4f (exact %.4f), M2 = %.4f "
                    "(exact %.4f), beta = %.2f deg (exact %.2f)\n",
                    n, r.pressure_ratio, exact.PressureRatio(), r.density_ratio, exact.DensityRatio(), r.mach,
                    exact.DownstreamMach(), r.shock_angle, beta);
        // First order: the numerical wall layer turns the flow slightly less than
        // 10°, so the shock is a little weak; the error shrinks with h.
        CHECK(ep < 0.05);
        CHECK(ep < 0.8 * previous);  // clearly closer on the finer grid
        previous = ep;
        CHECK(std::fabs(r.density_ratio / exact.DensityRatio() - 1.0) < 0.05);
        CHECK(std::fabs(r.mach / exact.DownstreamMach() - 1.0) < 0.02);
        CHECK(std::fabs(r.shock_angle - beta) < 1.0);
        if (n == 40) first_order_40 = ep;
    }
    const RampResult r = run_ramp(40, kSecondOrder);
    const double ep = std::fabs(r.pressure_ratio / exact.PressureRatio() - 1.0);
    std::printf("  ramp n = 40, 2nd order: p2/p1 = %.4f (exact %.4f), rho2/rho1 = %.4f, M2 = %.4f, beta = %.2f deg\n",
                r.pressure_ratio, exact.PressureRatio(), r.density_ratio, r.mach, r.shock_angle);
    CHECK(ep < 0.5 * first_order_40);
    CHECK(std::fabs(r.shock_angle - beta) < 0.5);
}

/// @brief Steady Mach 3 flow past a cylinder (upper half, symmetry plane at y = 0).
struct BowShockResult {
    double stagnation_pressure;  ///< Largest cell pressure / p∞ (stagnation region).
    double standoff;             ///< Distance from the shock (mid pressure) to the cylinder, on the axis.
};

BowShockResult run_bow_shock(std::size_t n_per_radius, const SolverOptions& options = {}) {
    const double R = 0.5, cx = 1.0, h = R / static_cast<double>(n_per_radius);
    const auto squares = [h](double length) { return static_cast<std::size_t>(std::lround(length / h)); };
    const fv::CartesianGrid g{squares(2.0), squares(1.5), h, h, {0.0, 0.0}};
    Polygon circle;  // no vertex on y = 0; the lower half lies outside the domain and is clipped
    for (int k = 0; k < 96; ++k) {
        const double t = (k + 0.5) * 2.0 * std::numbers::pi / 96;
        circle.push_back({cx + R * std::cos(t), R * std::sin(t)});
    }
    Model model;
    ModelPart& fluid = model.CreateModelPart("Fluid");
    const fv::GridCellMap map = fv::CutCellBuilder(g, 0.5).Build(fluid, circle);
    const Primitive inflow{1.4, 3.0, 0.0, 1.0};  // Mach 3 (c = 1)
    BoundarySettings bc;
    bc.Set("left", BoundaryType::Farfield);
    bc.Set("right", BoundaryType::Transmissive);
    bc.Set("top", BoundaryType::Transmissive);
    bc.Set("bottom", BoundaryType::SlipWall);  // symmetry plane
    bc.SetFarfieldState(inflow);
    FluidSolution s(fluid);
    for (CellId id : fluid.CellIds()) s.State(id) = to_conserved({1.4, 0.0, 0.0, 1.0}, kGamma);  // start at rest
    CompressibleEulerSolver solver(fluid, kGamma, bc, options);
    const double end = 8.0;
    while (end - s.Time() > 1e-12) solver.Advance(s, std::min(end - s.Time(), solver.EstimateDt(s, 0.4)));

    BowShockResult r{};
    for (CellId id : fluid.CellIds())
        r.stagnation_pressure = std::max(r.stagnation_pressure, to_primitive(s.State(id), kGamma).p / inflow.p);
    // Shock on the axis: first cell of the bottom row where p passes the mid level
    // between the free stream and the normal-shock pressure.
    const double mid = 0.5 * (1.0 + 1.0 + 2.0 * kGamma / (kGamma + 1.0) * (9.0 - 1.0));
    for (std::size_t i = 0; i + 1 < g.Nx(); ++i) {
        const auto a = map.CellAt(i, 0), b = map.CellAt(i + 1, 0);
        if (!a || !b) break;
        const double pa = to_primitive(s.State(*a), kGamma).p, pb = to_primitive(s.State(*b), kGamma).p;
        if (pa < mid && pb >= mid) {
            const double xa = fluid.GetCell(*a).Centroid()[0], xb = fluid.GetCell(*b).Centroid()[0];
            r.standoff = (cx - R) - (xa + (mid - pa) / (pb - pa) * (xb - xa));
            break;
        }
    }
    return r;
}

void test_cylinder_bow_shock() {
    // Rayleigh pitot formula (exact) and Billig's (1967) standoff correlation.
    const double M = 3.0, g = kGamma;
    const double pitot = std::pow((g + 1) * M * M / 2, g / (g - 1)) *
                         std::pow((g + 1) / (2 * g * M * M - (g - 1)), 1 / (g - 1));
    const double billig = 0.386 * std::exp(4.67 / (M * M)) * 0.5;
    double previous = 1.0, first_order_10 = 1.0;
    for (std::size_t n : {10, 20}) {
        const BowShockResult r = run_bow_shock(n);
        std::printf("  bow shock, %zu cells per radius: stagnation p = %.3f (pitot %.3f), standoff = %.4f "
                    "(Billig %.4f)\n",
                    n, r.stagnation_pressure, pitot, r.standoff, billig);
        // The stagnation pressure converges to the exact value at first order
        // (-11 % and -5 % here); the standoff stays within the scatter of the
        // empirical correlation (about +10 %).
        const double ep = std::fabs(r.stagnation_pressure / pitot - 1.0);
        CHECK(ep < 0.15);
        CHECK(ep < 0.7 * previous);
        previous = ep;
        CHECK(std::fabs(r.standoff / billig - 1.0) < 0.2);
        if (n == 10) first_order_10 = ep;
    }
    // Second order needs the exact wall pressure: behind the cylinder the
    // reconstructed flow leaves the wall fast enough to make the reflected p* negative.
    SolverOptions options = kSecondOrder;
    options.wall_pressure = WallPressureModel::Exact;
    const BowShockResult r = run_bow_shock(10, options);
    const double ep = std::fabs(r.stagnation_pressure / pitot - 1.0);
    std::printf("  bow shock, 10 cells per radius, 2nd order, exact wall: stagnation p = %.3f, standoff = %.4f\n",
                r.stagnation_pressure, r.standoff);
    CHECK(ep < 0.7 * first_order_10);  // 6.5 % vs 11.3 %: max cell pressure on a coarse grid
    CHECK(std::fabs(r.standoff / billig - 1.0) < 0.2);
}

int main() {
    cfd_test::run("exact Riemann solver", test_exact_riemann);
    cfd_test::run("Sod convergence", test_sod_convergence);
    cfd_test::run("smooth advection order", test_smooth_order);
    cfd_test::run("smooth advection order, stretched", test_smooth_order_stretched);
    cfd_test::run("wall reflection", test_wall_reflection);
    cfd_test::run("characteristic boundary", test_characteristic_boundary);
    cfd_test::run("cylinder translation", test_cylinder_translation);
    cfd_test::run("oblique shock on a ramp", test_oblique_shock_ramp);
    cfd_test::run("bow shock on a cylinder", test_cylinder_bow_shock);
    return cfd_test::summary("test_verification");
}
