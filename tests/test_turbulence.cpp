// Spalart-Allmaras turbulence model: local formulas, wall distance, fully
// developed channel flow against an independent one-dimensional solution, and
// option checks.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <numbers>
#include <vector>

#include "cfd/core/model.hpp"
#include "cfd/fluid/incompressible/incompressible_solver.hpp"
#include "cfd/fluid/incompressible/spalart_allmaras.hpp"
#include "cfd/fluid/incompressible/wall_distance.hpp"
#include "cfd/fv/cut_cell_builder.hpp"
#include "cfd/fv/stretched_axis.hpp"
#include "test_support.hpp"

using namespace cfd;
using namespace cfd::fluid::incompressible;

namespace {

using Model1 = SpalartAllmaras;

void test_formulas() {
    const double nu = 1e-3;
    const Model1 model(nu);
    CHECK(model.EddyViscosity(0.0) == 0.0);
    CHECK_NEAR(model.EddyViscosity(7.1 * nu), 0.5 * 7.1 * nu, 1e-15);  // f_v1 = 1/2 at chi = c_v1
    CHECK_NEAR(model.EddyViscosity(1000.0 * nu), 1000.0 * nu, 1e-6);
    // Log layer: nu_tilde = kappa u_tau d and S = u_tau/(kappa d) balance
    // production, destruction and diffusion.
    const double u_tau = 1.0, d = 0.5, value = Model1::kKappa * u_tau * d;
    // The vorticity whose modified value is the log-layer one.
    const double s = u_tau / (Model1::kKappa * d), omega = s - (model.ModifiedVorticity(value, s, d) - s);
    CHECK_NEAR(model.ModifiedVorticity(value, omega, d), s, 1e-12);
    const double gradient = Model1::kKappa * u_tau;
    const double diffusion = (1.0 + Model1::kCb2) / Model1::kSigma * gradient * gradient;
    const double production = model.Production(value, omega, d);
    CHECK_NEAR(production + diffusion - value * model.DestructionRate(value, omega, d), 0.0, 1e-12 * diffusion);
    // At rest and far from walls: finite, no destruction.
    CHECK(std::isfinite(model.DestructionRate(value, 0.0, d)));
    CHECK(model.DestructionRate(value, 1.0, std::numeric_limits<double>::infinity()) == 0.0);
    CHECK_THROWS_WITH("viscosity must be positive", Model1(0.0));
}

void test_wall_distance() {
    // Solid square [0.4, 0.6]^2 in the unit square; bottom wall and solid count.
    Model model;
    ModelPart& fluid = model.CreateModelPart("Fluid");
    const Polygon square{{0.4, 0.4}, {0.6, 0.4}, {0.6, 0.6}, {0.4, 0.6}};
    const auto map = fv::CutCellBuilder(fv::CartesianGrid{20, 20, 0.05, 0.05, {0.0, 0.0}}).Build(fluid, square);
    std::vector<std::size_t> walls;
    for (std::size_t k = 0; k < fluid.FaceIds().size(); ++k) {
        const Face& f = fluid.GetFace(fluid.FaceIds()[k]);
        if (f.Kind() == FaceKind::Internal) continue;
        const std::string& tag = fluid.GetConditionForFace(fluid.FaceIds()[k]).Tag();
        if (tag == "bottom" || tag == "solid_wall") walls.push_back(k);
    }
    const std::vector<double> d = wall_distances(fluid, walls);
    for (std::size_t i = 0; i < d.size(); ++i) {
        const Vec2& x = fluid.GetCell(fluid.CellIds()[i]).Centroid();
        const double gap_x = std::max({0.4 - x[0], x[0] - 0.6, 0.0}), gap_y = std::max({0.4 - x[1], x[1] - 0.6, 0.0});
        CHECK_NEAR(d[i], std::min(x[1], std::hypot(gap_x, gap_y)), 1e-14);
    }
    for (double v : wall_distances(fluid, {})) CHECK(std::isinf(v));
}

/// @brief Fully developed channel of half height 1 with u_tau = 1, solved in one
///        dimension: (nu + nu_t) U' = 1 − y and the steady model equation, by
///        implicit pseudo-time steps on a fine stretched grid of its own.
struct Channel1D {
    bool converged = false;
    std::vector<double> y, u, nt;  // cell centres of the lower half, velocity, nu_tilde
    explicit Channel1D(double nu, double growth = 1.02) {
        const std::vector<double> f = fv::StretchedAxis{0.0, 1.0, 0.1 * nu, growth, 0.02, {{0.0, 0.0}}}.Lines();
        const std::size_t n = f.size() - 1;
        const Model1 model(nu);
        y.resize(n), u.resize(n);
        for (std::size_t j = 0; j < n; ++j) y[j] = 0.5 * (f[j] + f[j + 1]);
        for (double v : y) nt.push_back(0.4 * v * (1.0 - 0.5 * v));
        std::vector<double> shear(n), a(n), b(n), c(n), r(n);
        for (int it = 0; it < 20000; ++it) {
            for (std::size_t j = 0; j < n; ++j) shear[j] = (1.0 - y[j]) / (nu + model.EddyViscosity(nt[j]));
            const double dt = std::min(1e-4 * std::pow(1.02, it), 5e-3);  // production is explicit
            double change = 0.0;
            for (std::size_t j = 0; j < n; ++j) {
                const double h = f[j + 1] - f[j];
                const double lo = j ? y[j] - y[j - 1] : y[j], hi = j + 1 < n ? y[j + 1] - y[j] : 1.0;
                const double below = j ? nt[j - 1] : 0.0, above = j + 1 < n ? nt[j + 1] : nt[j];  // wall / symmetry
                const double face_lo = j ? 0.5 * (nt[j] + nt[j - 1]) : 0.0, face_hi = 0.5 * (nt[j] + above);
                const double dl = (nu + face_lo) / (Model1::kSigma * h * lo);
                const double dh = j + 1 < n ? (nu + face_hi) / (Model1::kSigma * h * hi) : 0.0;
                // Slope from the two neighbours, weighted for the uneven spacing.
                const double slope = j + 1 < n ? ((nt[j] - below) / lo * hi + (above - nt[j]) / hi * lo) / (lo + hi) : 0.0;
                a[j] = -dl;
                c[j] = -dh;
                b[j] = 1.0 / dt + dl + dh + model.DestructionRate(nt[j], shear[j], y[j]);
                r[j] = nt[j] / dt + model.Production(nt[j], shear[j], y[j]) + Model1::kCb2 / Model1::kSigma * slope * slope;
            }
            for (std::size_t j = 1; j < n; ++j) {  // Thomas algorithm
                const double m = a[j] / b[j - 1];
                b[j] -= m * c[j - 1];
                r[j] -= m * r[j - 1];
            }
            for (std::size_t j = n; j-- > 0;) {
                const double v = (r[j] - (j + 1 < n ? c[j] * r[j + 1] : 0.0)) / b[j];
                r[j] = v;
                change = std::max(change, std::fabs(v - nt[j]));
            }
            // Half steps damp the oscillation that the lagged coefficients cause.
            for (std::size_t j = 0; j < n; ++j) nt[j] = 0.5 * (nt[j] + r[j]);
            if (it > 500 && change < 1e-11) {
                converged = true;
                break;
            }
        }
        double wall_side = 0.0, y_before = 0.0, slope_before = 1.0 / nu;  // trapezoidal rule from the wall
        for (std::size_t j = 0; j < n; ++j) {
            const double slope = (1.0 - y[j]) / (nu + model.EddyViscosity(nt[j]));
            wall_side += 0.5 * (slope + slope_before) * (y[j] - y_before);
            u[j] = wall_side;
            y_before = y[j];
            slope_before = slope;
        }
    }
    double At(const std::vector<double>& v, double x) const {
        if (x <= y.front()) return v.front() * x / y.front();
        if (x >= y.back()) return v.back();
        const auto k = static_cast<std::size_t>(std::upper_bound(y.begin(), y.end(), x) - y.begin());
        const double t = (x - y[k - 1]) / (y[k] - y[k - 1]);
        return (1.0 - t) * v[k - 1] + t * v[k];
    }
};

/// @brief Largest velocity error (in u_tau) of the two-dimensional solver: a
///        channel of height 2 driven by a pressure drop of 1 per length between
///        two open ends, run to a steady state.
double channel_error(double re_tau, double wall_size, const Channel1D& reference, bool from_reference, double t_end) {
    const double nu = 1.0 / re_tau, length = 3.0;
    Model model;
    ModelPart& fluid = model.CreateModelPart("Fluid");
    const fv::CartesianGrid grid(
        {0.0, 1.0, 2.0, 3.0},
        fv::StretchedAxis{0.0, 2.0, wall_size * nu, 1.0 + 0.15 * wall_size, 0.08 * wall_size, {{0.0, 0.0}, {2.0, 2.0}}}
            .Lines());
    fv::CutCellBuilder(grid).Build(fluid, std::nullopt);
    IncompressibleBoundaries b;
    b.SetOutflow("left", length);
    b.SetOutflow("right", 0.0);
    for (const char* side : {"bottom", "top"}) b.SetWall(side, {0.0, 0.0});
    const IncompressibleSolver solver(fluid, b,
                                      {.viscosity = nu,
                                       .convection = IncompressibleOptions::Convection::Linear,
                                       .integrator = IncompressibleOptions::TimeIntegrator::SspRk2,
                                       .turbulence = IncompressibleOptions::Turbulence::SpalartAllmaras,
                                       .inflow_turbulence = 5.0});
    IncompressibleSolution s(fluid);
    const auto half = [](const Vec2& x) { return std::min(x[1], 2.0 - x[1]); };
    for (CellId id : fluid.CellIds()) {
        const double y = half(fluid.GetCell(id).Centroid());
        s.Velocity(id) = {from_reference ? reference.At(reference.u, y) : 15.0, 0.0};
    }
    solver.Initialize(s);
    if (from_reference)
        for (CellId id : fluid.CellIds())
            s.TurbulenceField().At(id) = reference.At(reference.nt, half(fluid.GetCell(id).Centroid()));
    while (t_end - s.Time() > 1e-12) solver.Advance(s, std::min(t_end - s.Time(), solver.EstimateDt(s, 0.8)));
    double error = 0.0, cross = 0.0, uneven = 0.0, bulk = 0.0;
    for (CellId id : fluid.CellIds()) {
        const Cell& c = fluid.GetCell(id);
        error = std::max(error, std::fabs(s.Velocity(id)[0] - reference.At(reference.u, half(c.Centroid()))));
        cross = std::max(cross, std::fabs(s.Velocity(id)[1]));
        const CellId first = 1 + grid.Nx() * c.GridIndex()[1];
        uneven = std::max(uneven, std::fabs(s.Velocity(id)[0] - s.Velocity(first)[0]));
        bulk += s.Velocity(id)[0] * c.Area() / (2.0 * length);
    }
    std::printf("    first cell y+ = %.2f, %zu cells across: largest error %.3f u_tau, bulk velocity %.3f, %zu steps\n",
                solver.MaxWallYPlus(s), grid.Ny(), error, bulk, s.Step());
    CHECK(cross < 1e-6);
    CHECK(uneven < 1e-6);  // the same at every x
    return error;
}

void test_channel() {
    const double re_tau = 395.0;
    const Channel1D reference(1.0 / re_tau), coarser(1.0 / re_tau, 1.04);
    const double centre = reference.u.back();
    CHECK(reference.converged && coarser.converged);
    CHECK_NEAR(coarser.u.back(), centre, 0.01);  // the reference itself is converged
    const auto law = [&](double yp) { return reference.At(reference.u, yp / re_tau); };
    std::printf("  channel at Re_tau = 395, 1D reference (%zu cells): U+ = %.3f / %.2f / %.2f at y+ = 1 / 30 / 100, "
                "centre %.2f\n", reference.y.size(), law(1.0), law(30.0), law(100.0), centre);
    CHECK_NEAR(law(1.0), 1.0, 0.01);                                    // u+ = y+
    CHECK_NEAR(law(100.0), std::log(100.0) / 0.41 + 5.0, 0.7);          // log law, loose at this Reynolds number
    CHECK_NEAR(centre, 20.1, 0.3);                                      // direct simulation of Moser et al. (1999)
    const bool full = std::getenv("CFD_FULL_CHANNEL") != nullptr;       // from a flat profile, for the documentation
    const double e1 = channel_error(re_tau, 2.0, reference, !full, full ? 80.0 : 3.0);
    const double e2 = channel_error(re_tau, 1.0, reference, !full, full ? 80.0 : 3.0);
    CHECK(e1 < 0.6);
    CHECK(e2 < 0.4 * e1);
}

void test_options() {
    Model model;
    ModelPart& fluid = model.CreateModelPart("Fluid");
    fv::CutCellBuilder(fv::CartesianGrid{4, 4, 0.25, 0.25, {0.0, 0.0}}).Build(fluid, std::nullopt);
    IncompressibleBoundaries b;
    b.SetInflow("left", {1.0, 0.0});
    b.SetOutflow("right", 0.0);
    for (const char* side : {"bottom", "top"}) b.SetWall(side, {0.0, 0.0});
    IncompressibleOptions o{.viscosity = 0.0, .turbulence = IncompressibleOptions::Turbulence::SpalartAllmaras};
    CHECK_THROWS_WITH("viscosity must be positive", IncompressibleSolver(fluid, b, o));
    o.viscosity = 1e-3;
    o.inflow_turbulence = -1.0;
    CHECK_THROWS_WITH("inflow turbulence", IncompressibleSolver(fluid, b, o));
    // Entering fluid carries its value in; nothing becomes negative.
    o.inflow_turbulence = 4.0;
    const IncompressibleSolver solver(fluid, b, o);
    IncompressibleSolution s(fluid);
    for (CellId id : fluid.CellIds()) s.Velocity(id) = {1.0, 0.0};
    solver.Initialize(s);
    for (double v : s.TurbulenceField().Values()) CHECK_NEAR(v, 4e-3, 1e-15);
    for (int k = 0; k < 20; ++k) solver.Advance(s, solver.EstimateDt(s, 0.9));
    for (double v : s.TurbulenceField().Values()) CHECK(v >= 0.0);
    CHECK(solver.EddyViscosity(s).size() == fluid.CellIds().size());
}

}  // namespace

int main() {
    cfd_test::run("formulas", test_formulas);
    cfd_test::run("wall distance", test_wall_distance);
    cfd_test::run("channel", test_channel);
    cfd_test::run("options", test_options);
    return cfd_test::summary("test_turbulence");
}
