// Parallel loops: every index once, exceptions, sums, and the same bits from
// both flow solvers for every number of threads.

#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>
#include <vector>

#include "cfd/core/cell_faces.hpp"
#include "cfd/core/model.hpp"
#include "cfd/core/parallel.hpp"
#include "cfd/fluid/compressible/compressible_euler_solver.hpp"
#include "cfd/fluid/compressible/ideal_gas.hpp"
#include "cfd/fluid/incompressible/incompressible_solver.hpp"
#include "cfd/fv/cut_cell_builder.hpp"
#include "test_support.hpp"

using namespace cfd;

namespace {

void test_loops() {
    for (const int threads : {1, 3, 8}) {
        set_thread_count(threads);
        for (const std::size_t n : {std::size_t{0}, std::size_t{1}, std::size_t{5}, std::size_t{10007}}) {
            std::vector<int> visits(n, 0);
            parallel_for(n, [&](std::size_t i) { ++visits[i]; }, 1);
            for (int v : visits) CHECK(v == 1);
        }
        // The exception of the lowest index is the one that is reported.
        CHECK_THROWS_WITH("index 700", parallel_for(10000, [](std::size_t i) {
            if (i == 700 || i == 5000 || i == 9999) throw std::runtime_error("index " + std::to_string(i));
        }));
    }
    set_thread_count(0);
    CHECK(thread_count() == 1);
}

void test_sum() {
    const auto term = [](std::size_t i) { return std::sin(static_cast<double>(i)) * 1e3 + 1e-7; };
    for (const std::size_t n : {std::size_t{0}, std::size_t{10}, std::size_t{2048}, std::size_t{100003}}) {
        set_thread_count(1);
        const double one = parallel_sum(n, term);
        double plain = 0.0;
        for (std::size_t i = 0; i < n; ++i) plain += term(i);
        CHECK_NEAR(one, plain, 1e-7);
        for (const int threads : {2, 5, 8}) {
            set_thread_count(threads);
            CHECK(parallel_sum(n, term) == one);
        }
    }
}

void test_cell_faces() {
    struct Face {
        std::size_t owner, neighbour;
    };
    constexpr std::size_t kNone = std::numeric_limits<std::size_t>::max();
    const std::vector<Face> faces{{1, 0}, {0, kNone}, {1, 2}, {2, kNone}};
    const CellFaces c(4, faces);
    CHECK(c.Of(0).size() == 2 && c.Of(0)[0].face == 0 && !c.Of(0)[0].owner && c.Of(0)[1].face == 1 && c.Of(0)[1].owner);
    CHECK(c.Of(1).size() == 2 && c.Of(1)[0].face == 0 && c.Of(1)[0].owner && c.Of(1)[1].face == 2 && c.Of(1)[1].owner);
    CHECK(c.Of(2).size() == 2 && c.Of(2)[0].face == 2 && !c.Of(2)[0].owner && c.Of(3).empty());
}

/// @brief 80 x 80 channel with a circular solid (more cells than kParallelThreshold).
void build(ModelPart& fluid) {
    Polygon circle;
    for (int k = 0; k < 40; ++k) {
        const double t = (k + 0.37) * 2.0 * std::numbers::pi / 40;
        circle.push_back({0.4 + 0.12 * std::cos(t), 0.5 + 0.12 * std::sin(t)});
    }
    fv::CutCellBuilder(fv::CartesianGrid{80, 80, 1.0 / 80, 1.0 / 80, {0.0, 0.0}}, 0.5).Build(fluid, circle);
    CHECK(fluid.CellIds().size() > kParallelThreshold);
}

void test_incompressible_same_bits() {
    using namespace fluid::incompressible;
    Model model;
    ModelPart& part = model.CreateModelPart("Fluid");
    build(part);
    IncompressibleBoundaries b;
    b.SetInflow("left", Vec2{1.0, 0.0});
    b.SetOutflow("right", 0.0);
    for (const char* tag : {"bottom", "top", "solid_wall"}) b.SetWall(tag, {0.0, 0.0});
    IncompressibleOptions options;
    options.convection = IncompressibleOptions::Convection::Linear;
    options.integrator = IncompressibleOptions::TimeIntegrator::SspRk2;
    const auto run = [&](int threads) {
        set_thread_count(threads);
        const IncompressibleSolver solver(part, b, options);
        IncompressibleSolution s(part);
        solver.Initialize(s);
        for (int k = 0; k < 5; ++k) solver.Advance(s, solver.EstimateDt(s, 0.5));
        std::vector<double> out{s.Time()};
        for (const Vec2& u : s.VelocityField().Values()) out.insert(out.end(), {u[0], u[1]});
        out.insert(out.end(), s.PressureField().Values().begin(), s.PressureField().Values().end());
        out.insert(out.end(), s.FaceVelocityField().Values().begin(), s.FaceVelocityField().Values().end());
        return out;
    };
    const std::vector<double> one = run(1);
    CHECK(run(2) == one);
    CHECK(run(7) == one);
}

void test_compressible_same_bits() {
    using namespace fluid::compressible;
    Model model;
    ModelPart& part = model.CreateModelPart("Fluid");
    build(part);
    BoundarySettings b;
    b.Set("left", BoundaryType::Farfield);
    b.Set("right", BoundaryType::Transmissive);
    for (const char* tag : {"bottom", "top", "solid_wall"}) b.Set(tag, BoundaryType::SlipWall);
    const Primitive inflow{1.4, 0.4, 0.0, 1.0};
    b.SetFarfieldState(inflow);
    SolverOptions options;
    options.reconstruction = Reconstruction::Linear;
    options.integrator = TimeIntegrator::SspRk2;
    const auto run = [&](int threads) {
        set_thread_count(threads);
        CompressibleEulerSolver solver(part, 1.4, b, options);
        FluidSolution s(part);
        for (CellId id : part.CellIds()) s.State(id) = to_conserved(inflow, 1.4);
        for (int k = 0; k < 10; ++k) solver.Advance(s, solver.EstimateDt(s, 0.4));
        std::vector<double> out{s.Time()};
        for (const Conserved& U : s.Field().Values()) out.insert(out.end(), U.begin(), U.end());
        return out;
    };
    const std::vector<double> one = run(1);
    CHECK(run(2) == one);
    CHECK(run(7) == one);
}

}  // namespace

int main() {
    cfd_test::run("loops", test_loops);
    cfd_test::run("sum", test_sum);
    cfd_test::run("cell faces", test_cell_faces);
    cfd_test::run("incompressible, same bits", test_incompressible_same_bits);
    cfd_test::run("compressible, same bits", test_compressible_same_bits);
    return cfd_test::summary("test_parallel");
}
