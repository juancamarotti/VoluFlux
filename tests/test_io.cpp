#include <filesystem>
#include <fstream>
#include <sstream>
#include <optional>
#include <string>

#include "cfd/core/model.hpp"
#include "cfd/fluid/compressible/ideal_gas.hpp"
#include "cfd/fv/cut_cell_builder.hpp"
#include "cfd/io/config_error.hpp"
#include "cfd/io/checkpoint.hpp"
#include "cfd/io/config_loader.hpp"
#include "cfd/io/resume_log.hpp"
#include "cfd/io/diagnostics.hpp"
#include "cfd/io/diagnostics_writer.hpp"
#include "cfd/io/vtk_writer.hpp"
#include "test_meshes.hpp"
#include "test_support.hpp"

using namespace cfd;
namespace fs = std::filesystem;

namespace {

const char* kValid = R"({
  "schema_version": 1,
  "application": "fluid_dynamics",
  "solver": {"type": "compressible_euler", "flux": "rusanov", "integrator": "forward_euler"},
  "mesh": {"nx": 40, "ny": 20, "dx": 0.025, "dy": 0.025, "origin": [0.0, 0.0]},
  "geometry": {"type": "polygon", "vertices": [[0.41,0.16],[0.56,0.16],[0.56,0.34],[0.41,0.34]]},
  "gas": {"gamma": 1.4},
  "initial": {"type": "riemann_x", "x_split": 0.5,
              "left": {"rho": 1.0, "velocity": [0.0, 0.0], "pressure": 1.0},
              "right": {"rho": 0.125, "velocity": [0.5, -0.1], "pressure": 0.1}},
  "boundaries": {"left": "transmissive", "right": "slip_wall", "bottom": "transmissive", "top": "slip_wall"},
  "time": {"end": 0.1, "cfl": 0.4},
  "output": {"directory": "out/run", "write_every": 10}
})";

/// @brief kValid with `from` replaced by `to` (must occur).
std::string edited(const std::string& from, const std::string& to) {
    std::string s = kValid;
    const auto pos = s.find(from);
    CHECK(pos != std::string::npos);
    return pos == std::string::npos ? s : s.replace(pos, from.size(), to);
}

std::string read_file(const fs::path& p) {
    std::ifstream in(p);
    std::ostringstream s;
    s << in.rdbuf();
    return s.str();
}

std::size_t occurrences(const std::string& text, const std::string& what) {
    std::size_t n = 0;
    for (auto pos = text.find(what); pos != std::string::npos; pos = text.find(what, pos + what.size())) ++n;
    return n;
}

void test_parse_valid() {
    const io::RunConfig c = io::parse_run_config(kValid, "/base/dir");
    CHECK(c.mesh.x.size() == 41 && c.mesh.y.size() == 21 && c.mesh.x[1] == 0.025);
    CHECK(c.mesh.merge_threshold == 0.0);  // default: no merging
    CHECK(!c.farfield);
    CHECK(c.solver.flux == fluid::compressible::FluxScheme::Rusanov);
    CHECK(io::parse_run_config(edited(R"("rusanov")", R"("hllc")"), "/base").solver.flux == fluid::compressible::FluxScheme::Hllc);
    const io::RunConfig ff = io::parse_run_config(
        edited(R"("left": "transmissive")",
               R"("left": "farfield", "farfield": {"rho": 1.4, "velocity": [3.0, 0.0], "pressure": 1.0})"),
        "/base");
    CHECK(ff.boundaries.at("left") == fluid::compressible::BoundaryType::Farfield);
    CHECK(ff.farfield && ff.farfield->u == 3.0 && ff.farfield->rho == 1.4);
    CHECK(io::parse_run_config(edited(R"("left": "transmissive")",
                                      R"("left": "characteristic", "farfield": {"rho": 1.4, "velocity": [0.5, 0.0],
                                         "pressure": 1.0})"),
                               "/base")
              .boundaries.at("left") == fluid::compressible::BoundaryType::Characteristic);
    CHECK_THROWS_WITH("boundaries.farfield: missing required entry (a side uses 'farfield' or 'characteristic')",
                      io::parse_run_config(edited(R"("left": "transmissive")", R"("left": "characteristic")"),
                                           "/base"));
    CHECK(io::parse_run_config(edited(R"("nx": 40)", R"("nx": 40, "merge_threshold": 0.5)"), "/base")
              .mesh.merge_threshold == 0.5);
    CHECK(c.solid && c.solid->size() == 4 && (*c.solid)[1][0] == 0.56);
    CHECK(c.initial.type == io::RunConfig::InitialType::RiemannX && c.initial.x_split == 0.5);
    CHECK(c.initial.right.rho == 0.125 && c.initial.right.u == 0.5 && c.initial.right.v == -0.1);
    CHECK(c.boundaries.at("right") == fluid::compressible::BoundaryType::SlipWall);
    CHECK(c.boundaries.at("left") == fluid::compressible::BoundaryType::Transmissive);
    CHECK(c.end_time == 0.1 && c.cfl == 0.4 && c.output.write_every == 10);
    CHECK(c.output.directory == fs::path("/base/dir/out/run"));
    // Absolute output paths are kept; geometry null and default gamma.
    const io::RunConfig d = io::parse_run_config(
        edited(R"("out/run")", R"("/abs/out")").replace(0, 0, ""), "/base");
    CHECK(d.output.directory == fs::path("/abs/out"));
    const io::RunConfig e = io::parse_run_config(
        edited(R"("geometry": {"type": "polygon", "vertices": [[0.41,0.16],[0.56,0.16],[0.56,0.34],[0.41,0.34]]},)",
               R"("geometry": null,)"),
        "/base");
    CHECK(!e.solid);
    const io::RunConfig f = io::parse_run_config(edited(R"("gas": {"gamma": 1.4},)", ""), "/base");
    CHECK(f.gamma == fluid::compressible::kDefaultGamma);
}

void test_parse_errors() {
    const auto parse = [](const std::string& text) { return io::parse_run_config(text, "/base"); };
    CHECK_THROWS_WITH("solver.flux: unknown value 'roe' (expected: rusanov, hllc)",
                      parse(edited(R"("rusanov")", R"("roe")")));
    CHECK_THROWS_WITH("solver.type: unknown value", parse(edited(R"("compressible_euler")", R"("incompressible")")));
    CHECK_THROWS_WITH("solver.integrator: unknown value", parse(edited(R"("forward_euler")", R"("rk4")")));
    CHECK_THROWS_WITH("boundaries.right: unknown value 'outflow' (expected: transmissive, slip_wall, farfield, characteristic)",
                      parse(edited(R"("right": "slip_wall")", R"("right": "outflow")")));
    CHECK_THROWS_WITH("initial.type: unknown value", parse(edited(R"("riemann_x")", R"("vortex")")));
    CHECK_THROWS_WITH("schema_version", parse(edited(R"("schema_version": 1)", R"("schema_version": 2)")));
    CHECK_THROWS_WITH("mesh.nx: must be at least 1", parse(edited(R"("nx": 40)", R"("nx": 0)")));
    CHECK_THROWS_WITH("mesh.nx: expected an integer", parse(edited(R"("nx": 40)", R"("nx": 4.5)")));
    CHECK_THROWS_WITH("mesh.dx: must be greater than 0", parse(edited(R"("dx": 0.025)", R"("dx": -1)")));
    CHECK_THROWS_WITH("mesh.origin: expected an array of two numbers", parse(edited("[0.0, 0.0]}", "[0.0]}")));
    CHECK_THROWS_WITH("initial.right.rho: must be greater than 0", parse(edited(R"("rho": 0.125)", R"("rho": -1)")));
    CHECK_THROWS_WITH("gas.gamma: must be greater than 1", parse(edited(R"("gamma": 1.4)", R"("gamma": 1.0)")));
    CHECK_THROWS_WITH("time.cfl: must not exceed 1", parse(edited(R"("cfl": 0.4)", R"("cfl": 1.5)")));
    CHECK_THROWS_WITH("time.end: missing required entry", parse(edited(R"("end": 0.1, )", "")));
    CHECK_THROWS_WITH("mesh.merge_threshold: must be in [0, 1)",
                      parse(edited(R"("nx": 40)", R"("nx": 40, "merge_threshold": 1.0)")));
    CHECK_THROWS_WITH("boundaries.farfield: missing required entry",
                      parse(edited(R"("left": "transmissive")", R"("left": "farfield")")));
    CHECK_THROWS_WITH("mesh.nz: unknown key", parse(edited(R"("nx": 40)", R"("nx": 40, "nz": 1)")));
    CHECK_THROWS_WITH("geometry.vertices[1]: expected an array of two numbers", parse(edited("[0.56,0.16]", "[0.56]")));
    CHECK_THROWS_WITH("invalid JSON", parse("{\"schema_version\": 1"));
    CHECK_THROWS_WITH("(top level): expected an object", parse("[1, 2]"));
    // load_run_config names the file.
    CHECK_THROWS_WITH("cannot open configuration file", io::load_run_config("/nonexistent/config.json"));
    bool typed = false;
    try {
        parse(edited(R"("rusanov")", R"("roe")"));
    } catch (const io::ConfigError&) {
        typed = true;
    }
    CHECK(typed);
}

/// @brief Small incompressible config (lid-driven cavity).
const std::string kCavity = R"({
  "schema_version": 1,
  "application": "fluid_dynamics",
  "solver": {"type": "incompressible_navier_stokes", "density": 2.0, "viscosity": 0.05},
  "mesh": {"nx": 8, "ny": 8, "dx": 0.125, "dy": 0.125, "origin": [0.0, 0.0]},
  "initial": {"type": "uniform", "velocity": [0.25, 0.0]},
  "boundaries": {"left": "no_slip_wall", "right": "no_slip_wall", "bottom": "no_slip_wall",
                 "top": {"type": "moving_wall", "velocity": [1.5, 0.0]}},
  "time": {"end": 1.0, "cfl": 0.5},
  "output": {"directory": "out", "write_every": 10}
})";

void test_parse_incompressible() {
    const auto parse = [](const std::string& text) { return io::parse_run_config(text, "/base"); };
    const auto with = [](std::string from, std::string to) {
        std::string s = kCavity;
        const auto k = s.find(from);
        if (k == std::string::npos) throw std::logic_error("test edit not found: " + from);
        return s.replace(k, from.size(), to);
    };
    const io::RunConfig c = parse(kCavity);
    CHECK(c.solver_type == io::RunConfig::SolverType::IncompressibleNavierStokes);
    CHECK(c.incompressible.options.density == 2.0 && c.incompressible.options.viscosity == 0.05);
    CHECK(c.incompressible.initial_velocity[0] == 0.25);
    using Kind = fluid::incompressible::IncompressibleBoundaries::Kind;
    CHECK(c.incompressible.boundaries.Get("top").velocity[0] == 1.5);
    CHECK(c.incompressible.boundaries.Get("left").kind == Kind::Wall && c.incompressible.boundaries.Get("left").velocity[0] == 0.0);
    const io::RunConfig open = parse(with(R"("left": "no_slip_wall", "right": "no_slip_wall")",
                                          R"("left": {"type": "inflow", "velocity": [2.0, 0.0]}, "right": {"type": "outflow", "pressure": 0.5})"));
    CHECK(open.incompressible.boundaries.Get("left").kind == Kind::Inflow && open.incompressible.boundaries.Get("left").velocity[0] == 2.0);
    CHECK(open.incompressible.boundaries.Get("right").kind == Kind::Outflow && open.incompressible.boundaries.Get("right").pressure == 0.5);
    CHECK(parse(with(R"("right": "no_slip_wall")", R"("right": "outflow")")).incompressible.boundaries.Get("right").pressure == 0.0);
    CHECK(c.cfl == 0.5 && c.output.write_every == 10);
    CHECK(parse(with(R"("viscosity": 0.05})", R"("viscosity": 0.05, "pressure_tolerance": 1e-8, "max_pressure_iterations": 50})"))
              .incompressible.options.max_pressure_iterations == 50);
    parse(with(R"("schema_version": 1,)", R"("schema_version": 1, "editor": {"anything": 1},)"));  // ignored
    using Pre = fluid::incompressible::IncompressibleOptions::PressurePreconditioner;
    CHECK(c.incompressible.options.preconditioner == Pre::Multigrid);
    CHECK(parse(with(R"("viscosity": 0.05})", R"("viscosity": 0.05, "preconditioner": "incomplete_cholesky"})"))
              .incompressible.options.preconditioner == Pre::IncompleteCholesky);
    CHECK_THROWS_WITH("solver.preconditioner: unknown value 'jacobi'",
                      parse(with(R"("viscosity": 0.05})", R"("viscosity": 0.05, "preconditioner": "jacobi"})")));
    CHECK(parse(kValid).solver_type == io::RunConfig::SolverType::CompressibleEuler);
    const io::RunConfig par = parse(with(R"("left": "no_slip_wall")",
                                         R"("left": {"type": "inflow", "profile": "parabolic", "velocity": [2.0, 0.0]})"));
    const auto& inflow = par.incompressible.boundaries.Get("left");
    CHECK(inflow.kind == Kind::Inflow);
    CHECK_NEAR(inflow.VelocityAt({0.0, 0.5}, 0.0)[0], 2.0, 1e-14);
    CHECK_NEAR(inflow.VelocityAt({0.0, 0.25}, 0.0)[0], 1.5, 1e-14);
    CHECK_NEAR(inflow.VelocityAt({0.0, 1.0}, 0.0)[0], 0.0, 1e-14);
    CHECK_THROWS_WITH("boundaries.left.profile: unknown value 'cubic' (expected: uniform, parabolic)",
                      parse(with(R"("left": "no_slip_wall")",
                                 R"("left": {"type": "inflow", "profile": "cubic", "velocity": [2.0, 0.0]})")));
    using Options = fluid::incompressible::IncompressibleOptions;
    const io::RunConfig second = parse(with(R"("viscosity": 0.05})", R"("viscosity": 0.05, "convection": "linear", "integrator": "ssp_rk2"})"));
    CHECK(second.incompressible.options.convection == Options::Convection::Linear);
    CHECK(second.incompressible.options.integrator == Options::TimeIntegrator::SspRk2);
    CHECK(c.incompressible.options.convection == Options::Convection::Upwind);
    CHECK_THROWS_WITH("solver.convection: 'linear' needs integrator 'ssp_rk2'",
                      parse(with(R"("viscosity": 0.05})", R"("viscosity": 0.05, "convection": "linear"})")));
    CHECK_THROWS_WITH("solver.convection: unknown value 'quick' (expected: upwind, linear)",
                      parse(with(R"("viscosity": 0.05})", R"("viscosity": 0.05, "convection": "quick"})")));

    CHECK_THROWS_WITH("solver.density: missing required entry", parse(with(R"("density": 2.0, )", "")));
    CHECK_THROWS_WITH("solver.viscosity: must not be negative", parse(with("0.05", "-1.0")));
    using Turbulence = fluid::incompressible::IncompressibleOptions::Turbulence;
    CHECK(c.incompressible.options.turbulence == Turbulence::None);
    const io::RunConfig turbulent =
        parse(with(R"("viscosity": 0.05})", R"("viscosity": 0.05, "turbulence": "spalart_allmaras", "inflow_turbulence": 5})"));
    CHECK(turbulent.incompressible.options.turbulence == Turbulence::SpalartAllmaras &&
          turbulent.incompressible.options.inflow_turbulence == 5.0);
    CHECK_THROWS_WITH("solver.turbulence: unknown value 'k_epsilon'",
                      parse(with(R"("viscosity": 0.05})", R"("viscosity": 0.05, "turbulence": "k_epsilon"})")));
    CHECK_THROWS_WITH("solver.viscosity: must be greater than 0 with a turbulence model",
                      parse(with(R"("viscosity": 0.05})", R"("viscosity": 0.0, "turbulence": "spalart_allmaras"})")));
    CHECK_THROWS_WITH("solver.flux: unknown key", parse(with(R"("density": 2.0)", R"("density": 2.0, "flux": "hllc")")));
    CHECK_THROWS_WITH("gas: only allowed with solver.type 'compressible_euler'",
                      parse(with(R"("initial")", R"("gas": {"gamma": 1.4}, "initial")")));
    CHECK_THROWS_WITH("boundaries.left: unknown value 'slip_wall' (expected: no_slip_wall, outflow)",
                      parse(with(R"("left": "no_slip_wall")", R"("left": "slip_wall")")));
    CHECK_THROWS_WITH("boundaries.top.velocity: missing required entry",
                      parse(with(R"(, "velocity": [1.5, 0.0]})", "}")));
    CHECK_THROWS_WITH("boundaries.top.type: unknown value 'inlet' (expected: no_slip_wall, moving_wall, inflow, outflow)",
                      parse(with(R"("moving_wall")", R"("inlet")")));
    CHECK_THROWS_WITH("boundaries.top.velocity: unknown key",
                      parse(with(R"("moving_wall", "velocity": [1.5, 0.0])", R"("outflow", "velocity": [1.5, 0.0])")));
    CHECK_THROWS_WITH("initial.pressure: unknown key",
                      parse(with(R"("velocity": [0.25, 0.0]})", R"("velocity": [0.25, 0.0], "pressure": 1.0})")));
    CHECK_THROWS_WITH("boundaries.farfield: unknown key",
                      parse(with(R"("top": {)", R"("farfield": {}, "top": {)")));
}

void test_load_resolves_relative_output() {
    const fs::path dir = fs::path(CFD_TEST_OUTPUT_DIR) / "config";
    fs::create_directories(dir);
    std::ofstream(dir / "run.json") << kValid;
    const io::RunConfig c = io::load_run_config(dir / "run.json");
    CHECK(c.output.directory == (fs::absolute(dir) / "out/run").lexically_normal());
}

void test_writers() {
    Model model;
    ModelPart& fluid = model.CreateModelPart("Fluid");
    cfd_test::build_two_cell_mesh(fluid);
    fluid::compressible::FluidSolution s(fluid);
    s.State(101) = fluid::compressible::to_conserved({1.0, 0.5, -0.25, 1.0}, 1.4);
    s.State(205) = fluid::compressible::to_conserved({0.5, 0.0, 0.0, 0.2}, 1.4);

    const io::Diagnostics d = io::compute_diagnostics(fluid, s, 1.4);
    CHECK_NEAR(d.min_density, 0.5, 1e-15);
    CHECK_NEAR(d.min_pressure, 0.2, 1e-14);
    CHECK_NEAR(d.total_mass, 1.5, 1e-15);  // unit areas
    CHECK(d.force_x == 0.0 && d.force_y == 0.0);  // no solid

    const fs::path dir = fs::path(CFD_TEST_OUTPUT_DIR) / "writers";
    fs::create_directories(dir);
    io::write_vtu(dir / "s.vtu", fluid, s, 1.4, fv::CartesianGrid(2, 1, 1.0, 2.0, {0.0, 0.0}));  // squares of area 2: fluid fraction 0.5
    const std::string vtu = read_file(dir / "s.vtu");
    CHECK(vtu.find(R"(NumberOfPoints="6" NumberOfCells="2")") != std::string::npos);
    for (const char* name : {"density", "velocity", "pressure", "total_energy_density", "fluid_fraction", "cell_id",
                             "cell_kind"})
        CHECK(vtu.find(std::string("Name=\"") + name + "\"") != std::string::npos);
    CHECK(vtu.find("0.5 -0.25 0\n") != std::string::npos);                // velocity with z = 0
    CHECK(vtu.find("0 1 2 3 \n1 4 5 2 \n") != std::string::npos);        // connectivity (node order)
    CHECK(vtu.find(">\n4\n8\n</DataArray>") != std::string::npos);      // offsets
    CHECK(occurrences(vtu, "</DataArray>") == 11);  // points, 3 cell arrays, 7 fields
    CHECK(vtu.find(">\n0.5\n0.5\n</DataArray>") != std::string::npos);  // fluid fraction

    io::write_pvd(dir / "run.pvd", {{0.0, "a.vtu"}, {0.25, "b.vtu"}});
    const std::string pvd = read_file(dir / "run.pvd");
    CHECK(pvd.find(R"(<DataSet timestep="0.25" part="0" file="b.vtu"/>)") != std::string::npos);

    {
        io::DiagnosticsWriter w(dir / "diagnostics.csv");
        w.Append(0, 0.0, 0.0, d);
        w.Append(1, 0.125, 0.125, d);
    }
    const std::string csv = read_file(dir / "diagnostics.csv");
    CHECK(csv.rfind("step,time,dt,min_density,min_pressure,total_mass,force_x,force_y\n0,0,0,0.5,", 0) == 0);
    CHECK(occurrences(csv, "\n") == 3);

    CHECK_THROWS_WITH("cannot open", io::write_vtu("/nonexistent/dir/s.vtu", fluid, s, 1.4, fv::CartesianGrid(2, 1, 1.0, 1.0, {0.0, 0.0})));
    CHECK_THROWS_WITH("cannot open", io::DiagnosticsWriter("/nonexistent/dir/d.csv"));
}

}  // namespace

void test_stretched_mesh_config() {
    const auto with_mesh = [](const std::string& mesh) {
        std::string t = kValid;
        const auto begin = t.find("\"mesh\":"), end = t.find('}', begin);
        return io::parse_run_config(t.replace(begin, end + 1 - begin, "\"mesh\": " + mesh), "/base/dir");
    };
    const std::string y = R"("y": {"from": -1, "to": 1, "size": 0.1})";
    const io::RunConfig c = with_mesh(
        R"({"x": {"from": 0, "to": 1, "size": 0.01, "growth": 1.2, "max_size": 0.1, "fine": [[0, 0]]}, )" + y +
        R"(, "merge_threshold": 0.5})");
    CHECK(c.mesh.x.front() == 0.0 && c.mesh.x.back() == 1.0 && c.mesh.x[1] <= 0.01 && c.mesh.x.size() < 30);
    CHECK(c.mesh.y.size() == 21 && c.mesh.merge_threshold == 0.5);
    CHECK_THROWS_WITH("mesh.x", with_mesh("{" + y + "}"));
    CHECK_THROWS_WITH("mesh.nx", with_mesh(R"({"nx": 4, "x": {"from": 0, "to": 1, "size": 0.1}, )" + y + "}"));
    CHECK_THROWS_WITH("mesh.x: 'to' must be", with_mesh(R"({"x": {"from": 1, "to": 1, "size": 0.1}, )" + y + "}"));
    CHECK_THROWS_WITH("mesh.x.max_size",
                      with_mesh(R"({"x": {"from": 0, "to": 1, "size": 0.1, "fine": [[0, 0]]}, )" + y + "}"));
}

void test_solid_force() {
    // Gas at rest around the box [0.3, 0.7] x [0.3, 0.6]: p = 2 on the left
    // half, 1 on the right. At rest p* = p, so Fx = (2 - 1) * 0.3 and the top
    // and bottom contributions cancel.
    Model model;
    ModelPart& fluid = model.CreateModelPart("Fluid");
    const fv::CartesianGrid g{10, 10, 0.1, 0.1, {0.0, 0.0}};
    fv::CutCellBuilder(g).Build(fluid, Polygon{{0.3, 0.3}, {0.7, 0.3}, {0.7, 0.6}, {0.3, 0.6}});
    fluid::compressible::FluidSolution s(fluid);
    for (CellId id : fluid.CellIds()) {
        const double p = fluid.GetCell(id).Centroid()[0] < 0.5 ? 2.0 : 1.0;
        s.State(id) = fluid::compressible::to_conserved({1.0, 0.0, 0.0, p}, 1.4);
    }
    const io::Diagnostics d = io::compute_diagnostics(fluid, s, 1.4);
    CHECK_NEAR(d.force_x, 0.3, 1e-14);
    CHECK_NEAR(d.force_y, 0.0, 1e-14);
}

void test_checkpoint_files() {
    const std::filesystem::path file = std::filesystem::path(CFD_TEST_OUTPUT_DIR) / "checkpoint_test.bin";
    std::filesystem::create_directories(file.parent_path());
    std::filesystem::remove(file);
    CHECK_THROWS_WITH("no saved state", io::Checkpoint(file));
    std::ofstream(file) << "something else\n";
    CHECK_THROWS_WITH("not a valid saved state", io::Checkpoint(file));

    Model model;
    ModelPart& fluid = model.CreateModelPart("Fluid");
    fv::CutCellBuilder(fv::CartesianGrid{3, 2, 0.5, 0.5, {0.0, 0.0}}).Build(fluid, std::nullopt);
    fluid::compressible::FluidSolution s(fluid), restored(fluid);
    double value = 1.0 / 3.0;
    for (CellId id : fluid.CellIds())
        for (double& U : s.State(id)) U = value *= 1.1;
    s.ResumeAt(0.1, 7);
    io::Checkpoint(s, {{0.0, "a.vtu"}, {0.1, "b.vtu"}}).Write(file);
    const io::Checkpoint read(file);
    read.Restore(restored);
    CHECK(read.Step() == 7 && read.WrittenSnapshots().size() == 2 && read.WrittenSnapshots()[1].second == "b.vtu");
    CHECK(restored.Time() == 0.1 && restored.Step() == 7);
    for (CellId id : fluid.CellIds()) CHECK(restored.State(id) == s.State(id));
    fluid::incompressible::IncompressibleSolution other(fluid);
    CHECK_THROWS_WITH("is from solver 'compressible_euler'", read.Restore(other));
    Model model2;
    ModelPart& finer = model2.CreateModelPart("Fluid");
    fv::CutCellBuilder(fv::CartesianGrid{2, 3, 0.5, 0.5, {0.0, 0.0}}).Build(finer, std::nullopt);
    fluid::compressible::FluidSolution foreign(finer);
    CHECK_THROWS_WITH("another grid", read.Restore(foreign));
    std::filesystem::resize_file(file, std::filesystem::file_size(file) - 8);
    CHECK_THROWS_WITH("not a valid saved state", io::Checkpoint(file));

    const std::filesystem::path log = file.parent_path() / "trim_test.csv";
    std::ofstream(log) << "step,time\n0,0\n1,0.1\n2,0.2\n3,0.";
    io::trim_log(log, 1);
    std::ostringstream text;
    text << std::ifstream(log).rdbuf();
    CHECK(text.str() == "step,time\n0,0\n1,0.1\n");
}

int main() {
    cfd_test::run("parse valid", test_parse_valid);
    cfd_test::run("parse errors", test_parse_errors);
    cfd_test::run("parse incompressible", test_parse_incompressible);
    cfd_test::run("relative output", test_load_resolves_relative_output);
    cfd_test::run("writers", test_writers);
    cfd_test::run("stretched mesh config", test_stretched_mesh_config);
    cfd_test::run("solid force", test_solid_force);
    cfd_test::run("checkpoint files", test_checkpoint_files);
    return cfd_test::summary("test_io");
}
