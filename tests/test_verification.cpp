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
double sod_error(std::size_t n) {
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
    CompressibleEulerSolver solver(fluid, kGamma, bc);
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
    std::vector<double> errors;
    std::printf("Sod tube, L1 density error at t = 0.2:\n");
    for (std::size_t n : {100, 200, 400, 800}) {
        errors.push_back(sod_error(n));
        const std::size_t k = errors.size() - 1;
        if (k == 0)
            std::printf("  n = %4zu  error = %.5e\n", n, errors[k]);
        else
            std::printf("  n = %4zu  error = %.5e  observed order = %.3f\n", n, errors[k],
                        std::log2(errors[k - 1] / errors[k]));
    }
    for (std::size_t k = 1; k < errors.size(); ++k) CHECK(errors[k] < 0.85 * errors[k - 1]);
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

int main() {
    cfd_test::run("exact Riemann solver", test_exact_riemann);
    cfd_test::run("Sod convergence", test_sod_convergence);
    cfd_test::run("cylinder translation", test_cylinder_translation);
    return cfd_test::summary("test_verification");
}
