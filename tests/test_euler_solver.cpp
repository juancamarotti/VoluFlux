#include <algorithm>
#include <cmath>
#include <memory>
#include <numbers>

#include "cfd/core/model.hpp"
#include "cfd/fluid/compressible/compressible_euler_solver.hpp"
#include "cfd/fluid/compressible/fluxes.hpp"
#include "cfd/fluid/compressible/ideal_gas.hpp"
#include "cfd/fluid/compressible/inadmissible_state.hpp"
#include "cfd/fv/cut_cell_builder.hpp"
#include "test_meshes.hpp"
#include "test_support.hpp"

using namespace cfd;
using namespace cfd::fluid::compressible;

namespace {

constexpr double kGamma = 1.4;

/// @brief A model with one fluid part built from a grid and optional solid.
struct Case {
    std::unique_ptr<Model> model = std::make_unique<Model>();
    ModelPart* fluid = nullptr;
    std::optional<fv::GridCellMap> map;
};

Case build(const fv::CartesianGrid& g, const std::optional<Polygon>& solid, double merge = 0.0) {
    Case c;
    c.fluid = &c.model->CreateModelPart("Fluid");
    c.map = fv::CutCellBuilder(g, merge).Build(*c.fluid, solid);
    return c;
}

/// @brief All four outer sides with one type.
BoundarySettings outer(BoundaryType type) {
    BoundarySettings b;
    for (const char* tag : {"left", "right", "bottom", "top"}) b.Set(tag, type);
    return b;
}

void fill(FluidSolution& s, const Primitive& W) {
    for (CellId id : s.Part().CellIds()) s.State(id) = to_conserved(W, kGamma);
}

/// @brief Largest component difference between the solution and a uniform state.
double deviation(const FluidSolution& s, const Conserved& U0) {
    double d = 0.0;
    for (const Conserved& U : s.Field().Values())
        for (std::size_t k = 0; k < 4; ++k) d = std::max(d, std::fabs(U[k] - U0[k]));
    return d;
}

/// @brief Σ V_i U_i over all cells.
Conserved totals(const FluidSolution& s) {
    Conserved t{};
    for (CellId id : s.Part().CellIds())
        for (std::size_t k = 0; k < 4; ++k) t[k] += s.Part().GetCell(id).Area() * s.State(id)[k];
    return t;
}

void check_state(const Conserved& a, const Conserved& b, double tol) {
    for (std::size_t k = 0; k < 4; ++k) CHECK_NEAR(a[k], b[k], tol);
}

void test_worked_regression() {
    // Square (1, 1) is the unit square. Local test (spec §8, worked example):
    // its left neighbour (0, 1) holds the left state, its other open neighbours
    // the current state. Cells not adjacent to (1, 1) are at rest, so walls
    // elsewhere see an admissible wall pressure.
    const fv::CartesianGrid g{3, 3, 1.0, 1.0, {-1.0, -1.0}};
    const Primitive current{1.0, 1.0, -1.0, 1.0}, left{2.0, 1.0, -1.0, 1.0};
    const Conserved R_expected{-1.59160798, -1.59160798, 1.59160798, -1.59160798};
    struct Variant {
        std::optional<Polygon> solid;
        Conserved expected;
    };
    const Variant variants[] = {
        {std::nullopt, {1.07958040, 1.07958040, -1.07958040, 3.57958040}},
        {Polygon{{1.5, -0.5}, {1.5, 1.5}, {-0.5, 1.5}}, {1.15916080, 1.15916080, -1.15916080, 3.65916080}},
    };
    for (const Variant& v : variants) {
        Case c = build(g, v.solid);
        const CellId centre = *c.map->CellAt(1, 1), west = *c.map->CellAt(0, 1);
        FluidSolution s(*c.fluid);
        fill(s, {1.0, 0.0, 0.0, 1.0});
        s.State(centre) = to_conserved(current, kGamma);
        for (FaceId fid : c.fluid->GetCell(centre).FaceIds()) {
            const Face& f = c.fluid->GetFace(fid);
            if (f.Kind() != FaceKind::Internal) continue;
            const CellId other = f.Owner() == centre ? *f.Neighbour() : f.Owner();
            s.State(other) = to_conserved(other == west ? left : current, kGamma);
        }
        CompressibleEulerSolver solver(*c.fluid, kGamma, outer(BoundaryType::Transmissive));
        check_state(solver.ComputeResidual(s).At(centre), R_expected, 1e-8);
        const StepResult r = solver.Advance(s, 0.05);
        CHECK(r.retries == 0 && r.accepted_dt == 0.05);
        check_state(s.State(centre), v.expected, 1e-8);
        CHECK(s.Step() == 1 && s.Time() == 0.05);
    }
}

/// @brief Scheme combinations the generic tests run with.
const std::vector<SolverOptions> kSchemes{
    {},
    {.flux = FluxScheme::Hllc},
    {.reconstruction = Reconstruction::Linear, .integrator = TimeIntegrator::SspRk2},
    {.flux = FluxScheme::Hllc, .wall_pressure = WallPressureModel::Exact, .reconstruction = Reconstruction::Linear,
     .integrator = TimeIntegrator::SspRk2},
};

void test_rest_state_preserved() {
    // Documented tolerance: 1e-12 per conserved component after 50 steps.
    const Primitive rest{1.0, 0.0, 0.0, 1.0};
    const Conserved U0 = to_conserved(rest, kGamma);
    const fv::CartesianGrid g{20, 20, 0.05, 0.05, {0.0, 0.0}};
    std::vector<Polygon> solids{
        Polygon{{0.31, 0.42}, {0.62, 0.27}, {0.71, 0.55}, {0.44, 0.69}},  // oblique quadrilateral
        Polygon{{0.3, 0.3}, {0.7, 0.3}, {0.7, 0.6}, {0.3, 0.6}},          // walls on grid edges
    };
    Polygon circle;
    for (int k = 0; k < 32; ++k) {
        const double t = 0.05 + 2.0 * std::numbers::pi * k / 32;
        circle.push_back({0.503 + 0.21 * std::cos(t), 0.517 + 0.21 * std::sin(t)});
    }
    solids.push_back(circle);
    for (const Polygon& solid : solids)
        for (BoundaryType type : {BoundaryType::Transmissive, BoundaryType::SlipWall})
            for (double merge : {0.0, 0.5})
                for (const SolverOptions& options : kSchemes) {
                    Case c = build(g, solid, merge);
                    FluidSolution s(*c.fluid);
                    fill(s, rest);
                    CompressibleEulerSolver solver(*c.fluid, kGamma, outer(type), options);
                    for (int n = 0; n < 50; ++n) solver.Advance(s, solver.EstimateDt(s, 0.4));
                    CHECK(s.Step() == 50);
                    CHECK(deviation(s, U0) <= 1e-12);
                }
}

void test_uniform_flow_and_nonconsecutive_ids() {
    // Hand-built two-cell mesh with IDs 101 and 205.
    Model model;
    ModelPart& fluid = model.CreateModelPart("Fluid");
    cfd_test::build_two_cell_mesh(fluid);
    const Conserved U0 = to_conserved({1.0, 0.7, -0.3, 2.0}, kGamma);
    FluidSolution s(fluid);
    s.State(101) = U0;
    s.State(205) = U0;
    CompressibleEulerSolver solver(fluid, kGamma, outer(BoundaryType::Transmissive));
    const CellField<Conserved> R = solver.ComputeResidual(s);
    for (CellId id : {101, 205})
        for (double r : R.At(id)) CHECK_NEAR(r, 0.0, 1e-14);
    for (int n = 0; n < 10; ++n) solver.Advance(s, solver.EstimateDt(s, 0.4));
    CHECK(deviation(s, U0) <= 1e-13);

    // A jump between the cells: the internal face moves equal and opposite amounts.
    s.State(205) = to_conserved({0.5, 0.7, -0.3, 1.0}, kGamma);
    const CellField<Conserved> R2 = solver.ComputeResidual(s);
    const Conserved F = rusanov_flux(s.State(101), s.State(205), {1.0, 0.0}, kGamma);
    Conserved boundary_only_101{}, boundary_only_205{};
    for (FaceId fid : fluid.FaceIds()) {
        const Face& f = fluid.GetFace(fid);
        if (f.Kind() == FaceKind::Internal) continue;
        const Conserved G = normal_flux(s.State(f.Owner()), f.Normal(), kGamma);
        Conserved& target = f.Owner() == 101 ? boundary_only_101 : boundary_only_205;
        for (std::size_t k = 0; k < 4; ++k) target[k] += f.Length() * G[k];
    }
    for (std::size_t k = 0; k < 4; ++k) {
        CHECK_NEAR(R2.At(101)[k] - boundary_only_101[k], F[k], 1e-14);
        CHECK_NEAR(R2.At(205)[k] - boundary_only_205[k], -F[k], 1e-14);
    }
}

/// @param merge Cell-merging threshold of the mesh (0: off).
void check_conservation(double merge, const SolverOptions& options) {
    const fv::CartesianGrid g{24, 16, 1.0 / 24, 1.0 / 24, {0.0, 0.0}};
    Polygon circle;
    for (int k = 0; k < 20; ++k) {
        const double t = 0.3 + 2.0 * std::numbers::pi * k / 20;
        circle.push_back({0.61 + 0.12 * std::cos(t), 0.33 + 0.12 * std::sin(t)});
    }
    Case c = build(g, circle, merge);
    FluidSolution s(*c.fluid);
    for (CellId id : c.fluid->CellIds()) {
        const bool high = c.fluid->GetCell(id).Centroid()[0] < 0.3;
        s.State(id) = to_conserved(high ? Primitive{1.0, 0.2, 0.1, 1.0} : Primitive{0.125, 0.0, 0.0, 0.1}, kGamma);
    }

    // Transmissive box: Σ_i R_i equals the integrated boundary flux (computable
    // from cell averages with constant reconstruction only).
    if (options.reconstruction == Reconstruction::Constant) {
        CompressibleEulerSolver open(*c.fluid, kGamma, outer(BoundaryType::Transmissive), options);
        const CellField<Conserved> R = open.ComputeResidual(s);
        Conserved sum_R{}, boundary{};
        for (const Conserved& r : R.Values())
            for (std::size_t k = 0; k < 4; ++k) sum_R[k] += r[k];
        for (FaceId fid : c.fluid->FaceIds()) {
            const Face& f = c.fluid->GetFace(fid);
            if (f.Kind() == FaceKind::Internal) continue;
            const Conserved& U = s.State(f.Owner());
            const Conserved G = f.Kind() == FaceKind::EmbeddedWall
                                    ? slip_wall_flux(U, f.Normal(), kGamma, options.wall_pressure)
                                    : normal_flux(U, f.Normal(), kGamma);
            for (std::size_t k = 0; k < 4; ++k) boundary[k] += f.Length() * G[k];
        }
        check_state(sum_R, boundary, 1e-13);
    }

    // Closed box with slip walls everywhere: mass and energy are conserved.
    CompressibleEulerSolver closed(*c.fluid, kGamma, outer(BoundaryType::SlipWall), options);
    const Conserved before = totals(s);
    for (int n = 0; n < 40; ++n) closed.Advance(s, closed.EstimateDt(s, 0.4));
    const Conserved after = totals(s);
    CHECK_NEAR(after[0], before[0], 1e-14 * before[0]);
    CHECK_NEAR(after[3], before[3], 1e-14 * before[3]);
}

void test_conservation() {
    for (const SolverOptions& options : kSchemes) {
        check_conservation(0.0, options);
        check_conservation(0.5, options);
    }
}

void test_time_step() {
    const fv::CartesianGrid g{8, 8, 0.125, 0.125, {0.0, 0.0}};
    Case c = build(g, std::nullopt);
    FluidSolution s(*c.fluid);
    fill(s, {1.0, 0.0, 0.0, 1.0});
    CompressibleEulerSolver solver(*c.fluid, kGamma, outer(BoundaryType::Transmissive));
    // Regular cell at rest: Σ A λ = 4 h c, so dt = CFL h / (4 c).
    CHECK_NEAR(solver.EstimateDt(s, 0.4), 0.4 * 0.125 / (4.0 * std::sqrt(1.4)), 1e-15);

    // With a solid, the smallest cut cell limits the step.
    Case cut = build(g, Polygon{{0.26, 0.26}, {0.74, 0.31}, {0.52, 0.73}});
    FluidSolution s2(*cut.fluid);
    fill(s2, {1.0, 0.0, 0.0, 1.0});
    CompressibleEulerSolver solver2(*cut.fluid, kGamma, outer(BoundaryType::Transmissive));
    CellId limiting = 0;
    const double dt = solver2.EstimateDt(s2, 0.4, &limiting);
    CHECK(dt < solver.EstimateDt(s, 0.4));
    CHECK(cut.fluid->GetCell(limiting).Kind() == CellKind::Cut);
}

void test_retries_and_failures() {
    const fv::CartesianGrid g{16, 4, 1.0 / 16, 1.0 / 16, {0.0, 0.0}};
    Case c = build(g, std::nullopt);
    CompressibleEulerSolver solver(*c.fluid, kGamma, outer(BoundaryType::Transmissive));
    FluidSolution s(*c.fluid);
    for (CellId id : c.fluid->CellIds()) {
        const bool left = c.fluid->GetCell(id).Centroid()[0] < 0.5;
        s.State(id) = to_conserved(left ? Primitive{1.0, 0.0, 0.0, 1000.0} : Primitive{1.0, 0.0, 0.0, 0.01}, kGamma);
    }
    // A step far above the CFL limit is halved until admissible.
    const double dt_cfl = solver.EstimateDt(s, 0.4);
    const StepResult r = solver.Advance(s, 50.0 * dt_cfl);
    CHECK(r.retries > 0);
    CHECK_NEAR(r.accepted_dt, 50.0 * dt_cfl / std::pow(2.0, static_cast<double>(r.retries)), 1e-18);
    CHECK(s.Step() == 1 && s.Time() == r.accepted_dt);
    for (const Conserved& U : s.Field().Values()) CHECK(is_admissible(U, kGamma));

    // No admissible step within 12 halvings: error names the cell, nothing changes.
    const std::vector<Conserved> before(s.Field().Values().begin(), s.Field().Values().end());
    CHECK_THROWS_WITH("no admissible step after 12 retries", solver.Advance(s, 1e8));
    CHECK(s.Step() == 1 && s.Time() == r.accepted_dt);
    CHECK(std::equal(before.begin(), before.end(), s.Field().Values().begin()));

    // Strong expansion away from a slip wall: reported, not clipped.
    Case w = build(g, std::nullopt);
    BoundarySettings walls = outer(BoundaryType::Transmissive);
    walls.Set("left", BoundaryType::SlipWall);
    CompressibleEulerSolver wall_solver(*w.fluid, kGamma, walls);
    FluidSolution sw(*w.fluid);
    fill(sw, {1.0, 5.0, 0.0, 1.0});
    CHECK_THROWS_WITH("nonphysical slip-wall pressure", wall_solver.Advance(sw, 1e-4));
    CHECK(sw.Step() == 0 && sw.Time() == 0.0);

    // Usage errors.
    FluidSolution unset(*w.fluid);
    CHECK_THROWS_WITH("non-positive density", wall_solver.EstimateDt(unset, 0.4));
    CHECK_THROWS_WITH("belongs to model part", solver.Advance(sw, 1e-4));
    CHECK_THROWS(solver.EstimateDt(s, 0.0));
    CHECK_THROWS(solver.Advance(s, -1.0));
    CHECK_THROWS_WITH("no boundary type configured for tag 'left'",
                      CompressibleEulerSolver(*c.fluid, kGamma, BoundarySettings{}));
    CHECK_THROWS(CompressibleEulerSolver(*c.fluid, 1.0, outer(BoundaryType::Transmissive)));
    BoundarySettings b;
    CHECK(b.Get("solid_wall") == BoundaryType::SlipWall);
    CHECK_THROWS_WITH("only supports slip_wall", b.Set("solid_wall", BoundaryType::Transmissive));
}

}  // namespace

void test_farfield_boundary() {
    const fv::CartesianGrid g{40, 4, 0.025, 0.025, {0.0, 0.0}};
    const Primitive inflow{1.4, 3.0, 0.0, 1.0};  // Mach 3 (c = 1)

    // A far-field state equal to the interior leaves a uniform flow unchanged.
    {
        Case c = build(g, std::nullopt);
        BoundarySettings bc = outer(BoundaryType::Farfield);
        bc.SetFarfieldState(inflow);
        FluidSolution s(*c.fluid);
        fill(s, inflow);
        CompressibleEulerSolver solver(*c.fluid, kGamma, bc);
        for (int n = 0; n < 20; ++n) solver.Advance(s, solver.EstimateDt(s, 0.4));
        CHECK(deviation(s, to_conserved(inflow, kGamma)) == 0.0);
    }

    // Supersonic inflow into gas at rest: the start-up shock is swept out and
    // the tube fills with the far-field state.
    {
        Case c = build(g, std::nullopt);
        BoundarySettings bc = outer(BoundaryType::SlipWall);
        bc.Set("left", BoundaryType::Farfield);
        bc.Set("right", BoundaryType::Transmissive);
        bc.SetFarfieldState(inflow);
        FluidSolution s(*c.fluid);
        fill(s, {1.4, 0.0, 0.0, 1.0});
        CompressibleEulerSolver solver(*c.fluid, kGamma, bc);
        while (2.0 - s.Time() > 1e-12) solver.Advance(s, std::min(2.0 - s.Time(), solver.EstimateDt(s, 0.4)));
        CHECK(deviation(s, to_conserved(inflow, kGamma)) < 1e-5);  // decays exponentially (6.6e-7 at t = 2)
    }

    // A far-field side needs a state.
    {
        Case c = build(g, std::nullopt);
        CHECK_THROWS_WITH("far-field state", CompressibleEulerSolver(*c.fluid, kGamma, outer(BoundaryType::Farfield)));
    }
}

int main() {
    cfd_test::run("worked regression", test_worked_regression);
    cfd_test::run("rest state preserved", test_rest_state_preserved);
    cfd_test::run("uniform flow, non-consecutive ids", test_uniform_flow_and_nonconsecutive_ids);
    cfd_test::run("conservation", test_conservation);
    cfd_test::run("time step", test_time_step);
    cfd_test::run("retries and failures", test_retries_and_failures);
    cfd_test::run("far-field boundary", test_farfield_boundary);
    return cfd_test::summary("test_euler_solver");
}
