// Verification against exact solutions (spec §8.4): exact Riemann solver,
// Sod tube grid refinement, and flow past a cylinder translated by fractions
// of a cell. Measured values are printed so the README table can be reproduced.

#include <cmath>
#include <cstdio>
#include <numbers>
#include <vector>

#include "cfd/core/measures.hpp"
#include "cfd/core/model.hpp"
#include "cfd/fluid/compressible_euler_solver.hpp"
#include "cfd/fluid/exact_riemann_solver.hpp"
#include "cfd/fluid/fluxes.hpp"
#include "cfd/fluid/ideal_gas.hpp"
#include "cfd/fluid/oblique_shock.hpp"
#include "cfd/fv/cut_cell_builder.hpp"
#include "test_support.hpp"

using namespace cfd;
using namespace cfd::fluid;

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
double sod_error(std::size_t n, FluxScheme flux) {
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
    CompressibleEulerSolver solver(fluid, kGamma, bc, flux);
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

void test_sod_convergence() {
    std::printf("Sod tube, L1 density error at t = 0.2:\n");
    std::vector<double> previous;
    for (FluxScheme flux : {FluxScheme::Rusanov, FluxScheme::Hllc}) {
        const bool hllc = flux == FluxScheme::Hllc;
        std::vector<double> errors;
        for (std::size_t n : {100, 200, 400, 800}) {
            errors.push_back(sod_error(n, flux));
            const std::size_t k = errors.size() - 1;
            std::printf("  %-7s n = %4zu  error = %.5e", hllc ? "hllc" : "rusanov", n, errors[k]);
            if (k > 0) std::printf("  observed order = %.3f", std::log2(errors[k - 1] / errors[k]));
            if (hllc) std::printf("  (%.0f%% of rusanov)", 100.0 * errors[k] / previous[k]);
            std::printf("\n");
        }
        for (std::size_t k = 1; k < errors.size(); ++k) CHECK(errors[k] < 0.85 * errors[k - 1]);
        if (hllc)
            for (std::size_t k = 0; k < errors.size(); ++k) CHECK(errors[k] < 0.8 * previous[k]);
        previous = errors;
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

RampResult run_ramp(std::size_t n) {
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
    CompressibleEulerSolver solver(fluid, kGamma, bc);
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
    double previous = 1.0;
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
    }
}

/// @brief Steady Mach 3 flow past a cylinder (upper half, symmetry plane at y = 0).
struct BowShockResult {
    double stagnation_pressure;  ///< Largest cell pressure / p∞ (stagnation region).
    double standoff;             ///< Distance from the shock (mid pressure) to the cylinder, on the axis.
};

BowShockResult run_bow_shock(std::size_t n_per_radius) {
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
    CompressibleEulerSolver solver(fluid, kGamma, bc);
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
    double previous = 1.0;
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
    }
}

int main() {
    cfd_test::run("exact Riemann solver", test_exact_riemann);
    cfd_test::run("Sod convergence", test_sod_convergence);
    cfd_test::run("cylinder translation", test_cylinder_translation);
    cfd_test::run("oblique shock on a ramp", test_oblique_shock_ramp);
    cfd_test::run("bow shock on a cylinder", test_cylinder_bow_shock);
    return cfd_test::summary("test_verification");
}
