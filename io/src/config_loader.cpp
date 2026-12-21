#include "cfd/io/config_loader.hpp"

#include <cmath>
#include <fstream>
#include <initializer_list>
#include <nlohmann/json.hpp>
#include <sstream>

#include "cfd/fv/cartesian_grid.hpp"
#include "cfd/fv/stretched_axis.hpp"
#include "cfd/io/config_error.hpp"

namespace cfd::io {
namespace {

using json = nlohmann::json;

/// @brief Throw ConfigError for the entry at `path`.
[[noreturn]] void fail(const std::string& path, const std::string& message) { throw ConfigError(path + ": " + message); }

/// @brief `parent.key`, or `key` at the top level.
std::string join(const std::string& parent, const std::string& key) { return parent.empty() ? key : parent + "." + key; }

/// @brief Throw unless `j` is an object containing only `allowed` keys.
void require_object(const json& j, const std::string& path, std::initializer_list<const char*> allowed) {
    if (!j.is_object()) fail(path.empty() ? "(top level)" : path, "expected an object");
    for (const auto& item : j.items()) {
        bool known = false;
        for (const char* key : allowed) known = known || item.key() == key;
        if (!known) fail(join(path, item.key()), "unknown key");
    }
}

/// @brief Required member `key` of object `j`. Returns a pointer (not a
///        reference) to avoid GCC's -Wdangling-reference false positive.
const json* member(const json& j, const std::string& path, const char* key) {
    if (!j.contains(key)) fail(join(path, key), "missing required entry");
    return &j.at(key);
}

/// @brief Finite number.
double number(const json& j, const std::string& path) {
    if (!j.is_number()) fail(path, "expected a number");
    const double v = j.get<double>();
    if (!std::isfinite(v)) fail(path, "expected a finite number");
    return v;
}

/// @brief Finite number > 0.
double positive(const json& j, const std::string& path) {
    const double v = number(j, path);
    if (!(v > 0.0)) fail(path, "must be greater than 0");
    return v;
}

/// @brief Integer >= 1.
std::size_t count(const json& j, const std::string& path) {
    if (!j.is_number_integer()) fail(path, "expected an integer");
    if (j.get<long long>() < 1) fail(path, "must be at least 1");
    return j.get<std::size_t>();
}

/// @brief String.
std::string text(const json& j, const std::string& path) {
    if (!j.is_string()) fail(path, "expected a string");
    return j.get<std::string>();
}

/// @brief String that must equal one of `choices`; returns its index.
std::size_t choice(const json& j, const std::string& path, std::initializer_list<const char*> choices) {
    const std::string value = text(j, path);
    std::size_t k = 0;
    std::string expected;
    for (const char* c : choices) {
        if (value == c) return k;
        expected += (k++ ? ", " : "") + std::string(c);
    }
    fail(path, "unknown value '" + value + "' (expected: " + expected + ")");
}

/// @brief Array of two finite numbers.
Vec2 vec2(const json& j, const std::string& path) {
    if (!j.is_array() || j.size() != 2) fail(path, "expected an array of two numbers");
    return {number(j[0], path + "[0]"), number(j[1], path + "[1]")};
}

/// @brief Flow state object `{rho, velocity, pressure}`.
fluid::compressible::Primitive flow_state(const json& j, const std::string& path, bool allow_type) {
    if (allow_type)
        require_object(j, path, {"type", "rho", "velocity", "pressure"});
    else
        require_object(j, path, {"rho", "velocity", "pressure"});
    const Vec2 u = vec2(*member(j, path, "velocity"), join(path, "velocity"));
    return {positive(*member(j, path, "rho"), join(path, "rho")), u[0], u[1],
            positive(*member(j, path, "pressure"), join(path, "pressure"))};
}

/// @brief Grid lines of `mesh.x` or `mesh.y`.
std::vector<double> stretched_lines(const json& j, const std::string& path) {
    require_object(j, path, {"from", "to", "size", "growth", "max_size", "fine"});
    fv::StretchedAxis axis;
    axis.from = number(*member(j, path, "from"), join(path, "from"));
    axis.to = number(*member(j, path, "to"), join(path, "to"));
    axis.size = positive(*member(j, path, "size"), join(path, "size"));
    if (j.contains("fine")) {
        const json& fine = j.at("fine");
        if (!fine.is_array()) fail(join(path, "fine"), "expected a list of [begin, end]");
        for (std::size_t k = 0; k < fine.size(); ++k)
            axis.fine.push_back(vec2(fine[k], join(path, "fine[" + std::to_string(k) + "]")));
    }
    if (j.contains("growth")) axis.growth = number(j.at("growth"), join(path, "growth"));
    if (!axis.fine.empty()) axis.max_size = positive(*member(j, path, "max_size"), join(path, "max_size"));
    try {
        return axis.Lines();
    } catch (const std::invalid_argument& e) {
        fail(path, e.what());
    }
}

/// @brief Sections of a `compressible_euler` run: solver options, gas, initial
///        state and boundaries.
void parse_compressible(const json& root, RunConfig& cfg) {
    const json& solver = root.at("solver");
    require_object(solver, "solver", {"type", "flux", "integrator", "reconstruction", "wall_pressure"});
    fluid::compressible::SolverOptions& opt = cfg.solver;
    opt.flux = choice(*member(solver, "solver", "flux"), "solver.flux", {"rusanov", "hllc"}) == 0
                   ? fluid::compressible::FluxScheme::Rusanov
                   : fluid::compressible::FluxScheme::Hllc;
    opt.integrator = choice(*member(solver, "solver", "integrator"), "solver.integrator",
                            {"forward_euler", "ssp_rk2"}) == 0
                         ? fluid::compressible::TimeIntegrator::ForwardEuler
                         : fluid::compressible::TimeIntegrator::SspRk2;
    if (solver.contains("reconstruction"))
        opt.reconstruction = choice(solver.at("reconstruction"), "solver.reconstruction", {"constant", "linear"}) == 0
                                 ? fluid::compressible::Reconstruction::Constant
                                 : fluid::compressible::Reconstruction::Linear;
    if (solver.contains("wall_pressure"))
        opt.wall_pressure = choice(solver.at("wall_pressure"), "solver.wall_pressure", {"reflected", "exact"}) == 0
                                ? fluid::compressible::WallPressureModel::Reflected
                                : fluid::compressible::WallPressureModel::Exact;
    if (opt.reconstruction == fluid::compressible::Reconstruction::Linear && opt.integrator == fluid::compressible::TimeIntegrator::ForwardEuler)
        fail("solver.reconstruction", "'linear' needs integrator 'ssp_rk2' (forward Euler is unstable with it)");


    if (root.contains("gas")) {
        const json& gas = root.at("gas");
        require_object(gas, "gas", {"gamma"});
        if (gas.contains("gamma")) {
            cfg.gamma = number(gas.at("gamma"), "gas.gamma");
            if (!(cfg.gamma > 1.0)) fail("gas.gamma", "must be greater than 1");
        }
    }

    const json& init = *member(root, "", "initial");
    if (!init.is_object()) fail("initial", "expected an object");
    if (choice(*member(init, "initial", "type"), "initial.type", {"uniform", "riemann_x"}) == 0) {
        cfg.initial.type = RunConfig::InitialType::Uniform;
        cfg.initial.state = flow_state(init, "initial", true);
    } else {
        cfg.initial.type = RunConfig::InitialType::RiemannX;
        require_object(init, "initial", {"type", "x_split", "left", "right"});
        cfg.initial.x_split = number(*member(init, "initial", "x_split"), "initial.x_split");
        cfg.initial.left = flow_state(*member(init, "initial", "left"), "initial.left", false);
        cfg.initial.right = flow_state(*member(init, "initial", "right"), "initial.right", false);
    }

    const json& bc = *member(root, "", "boundaries");
    require_object(bc, "boundaries", {"left", "right", "bottom", "top", "farfield"});
    bool uses_farfield = false;
    for (const char* side : {"left", "right", "bottom", "top"}) {
        const std::string path = std::string("boundaries.") + side;
        constexpr fluid::compressible::BoundaryType types[] = {fluid::compressible::BoundaryType::Transmissive, fluid::compressible::BoundaryType::SlipWall,
                                                 fluid::compressible::BoundaryType::Farfield, fluid::compressible::BoundaryType::Characteristic};
        cfg.boundaries[side] = types[choice(*member(bc, "boundaries", side), path,
                                            {"transmissive", "slip_wall", "farfield", "characteristic"})];
        uses_farfield = uses_farfield || cfg.boundaries[side] == fluid::compressible::BoundaryType::Farfield ||
                        cfg.boundaries[side] == fluid::compressible::BoundaryType::Characteristic;
    }
    if (bc.contains("farfield"))
        cfg.farfield = flow_state(bc.at("farfield"), "boundaries.farfield", false);
    else if (uses_farfield)
        fail("boundaries.farfield", "missing required entry (a side uses 'farfield' or 'characteristic')");

}

/// @brief Inflow side: uniform, or a parabola along the side with its peak
///        `velocity` in the middle and zero at both ends.
void set_inflow(const json& b, const std::string& path, const std::string& side, RunConfig& cfg) {
    require_object(b, path, {"type", "velocity", "profile"});
    const Vec2 peak = vec2(*member(b, path, "velocity"), join(path, "velocity"));
    auto& boundaries = cfg.incompressible.boundaries;
    if (!b.contains("profile") || choice(b.at("profile"), join(path, "profile"), {"uniform", "parabolic"}) == 0) {
        boundaries.SetInflow(side, peak);
        return;
    }
    const std::size_t d = side == "left" || side == "right" ? 1 : 0;  // coordinate along the side
    const std::vector<double>& lines = d == 0 ? cfg.mesh.x : cfg.mesh.y;
    const double start = lines.front(), length = lines.back() - start;
    boundaries.SetInflow(side, [=](const Vec2& x, double) {
        const double e = (x[d] - start) / length, shape = 4.0 * e * (1.0 - e);
        return Vec2{peak[0] * shape, peak[1] * shape};
    });
}

/// @brief Sections of an `incompressible_navier_stokes` run: solver options,
///        initial velocity and wall boundaries.
void parse_incompressible(const json& root, RunConfig& cfg) {
    cfg.solver_type = RunConfig::SolverType::IncompressibleNavierStokes;
    if (root.contains("gas")) fail("gas", "only allowed with solver.type 'compressible_euler'");
    const json& solver = root.at("solver");
    require_object(solver, "solver",
                   {"type", "density", "viscosity", "pressure_tolerance", "max_pressure_iterations", "preconditioner",
                    "convection", "integrator", "turbulence", "inflow_turbulence"});
    fluid::incompressible::IncompressibleOptions& opt = cfg.incompressible.options;
    opt.density = positive(*member(solver, "solver", "density"), "solver.density");
    opt.viscosity = number(*member(solver, "solver", "viscosity"), "solver.viscosity");
    if (opt.viscosity < 0.0) fail("solver.viscosity", "must not be negative");
    if (solver.contains("pressure_tolerance"))
        opt.pressure_tolerance = positive(solver.at("pressure_tolerance"), "solver.pressure_tolerance");
    if (solver.contains("max_pressure_iterations"))
        opt.max_pressure_iterations = count(solver.at("max_pressure_iterations"), "solver.max_pressure_iterations");
    using Options = fluid::incompressible::IncompressibleOptions;
    if (solver.contains("preconditioner"))
        opt.preconditioner =
            choice(solver.at("preconditioner"), "solver.preconditioner", {"multigrid", "incomplete_cholesky"}) == 0
                ? Options::PressurePreconditioner::Multigrid
                : Options::PressurePreconditioner::IncompleteCholesky;
    if (solver.contains("convection"))
        opt.convection = choice(solver.at("convection"), "solver.convection", {"upwind", "linear"}) == 0
                             ? Options::Convection::Upwind
                             : Options::Convection::Linear;
    if (solver.contains("integrator"))
        opt.integrator = choice(solver.at("integrator"), "solver.integrator", {"forward_euler", "ssp_rk2"}) == 0
                             ? Options::TimeIntegrator::ForwardEuler
                             : Options::TimeIntegrator::SspRk2;
    if (opt.convection == Options::Convection::Linear && opt.integrator != Options::TimeIntegrator::SspRk2)
        fail("solver.convection", "'linear' needs integrator 'ssp_rk2' (forward Euler is unstable with it)");

    if (solver.contains("turbulence"))
        opt.turbulence = choice(solver.at("turbulence"), "solver.turbulence", {"none", "spalart_allmaras"}) == 0
                             ? Options::Turbulence::None
                             : Options::Turbulence::SpalartAllmaras;
    if (solver.contains("inflow_turbulence"))
        opt.inflow_turbulence = positive(solver.at("inflow_turbulence"), "solver.inflow_turbulence");
    if (opt.turbulence != Options::Turbulence::None && !(opt.viscosity > 0.0))
        fail("solver.viscosity", "must be greater than 0 with a turbulence model");

    const json& init = *member(root, "", "initial");
    require_object(init, "initial", {"type", "velocity"});
    choice(*member(init, "initial", "type"), "initial.type", {"uniform"});
    cfg.incompressible.initial_velocity = vec2(*member(init, "initial", "velocity"), "initial.velocity");

    const json& bc = *member(root, "", "boundaries");
    require_object(bc, "boundaries", {"left", "right", "bottom", "top"});
    auto& boundaries = cfg.incompressible.boundaries;
    for (const char* side : {"left", "right", "bottom", "top"}) {
        const std::string path = std::string("boundaries.") + side;
        const json& b = *member(bc, "boundaries", side);
        if (!b.is_object()) {
            if (choice(b, path, {"no_slip_wall", "outflow"}) == 0)
                boundaries.SetWall(side, {0.0, 0.0});
            else
                boundaries.SetOutflow(side, 0.0);
            continue;
        }
        const std::string type_path = join(path, "type");
        switch (choice(*member(b, path, "type"), type_path, {"no_slip_wall", "moving_wall", "inflow", "outflow"})) {
            case 0:
                require_object(b, path, {"type"});
                boundaries.SetWall(side, {0.0, 0.0});
                break;
            case 1:
                require_object(b, path, {"type", "velocity"});
                boundaries.SetWall(side, vec2(*member(b, path, "velocity"), join(path, "velocity")));
                break;
            case 2:
                set_inflow(b, path, side, cfg);
                break;
            default:
                require_object(b, path, {"type", "pressure"});
                boundaries.SetOutflow(side, b.contains("pressure") ? number(b.at("pressure"), join(path, "pressure"))
                                                                   : 0.0);
        }
    }
}

}  // namespace

RunConfig parse_run_config(const std::string& json_text, const std::filesystem::path& base_dir) {
    json root;
    try {
        root = json::parse(json_text);
    } catch (const json::parse_error& e) {
        throw ConfigError(std::string("invalid JSON: ") + e.what());
    }
    require_object(root, "", {"schema_version", "application", "solver", "mesh", "geometry", "gas", "initial",
                              "boundaries", "time", "output", "editor"});
    RunConfig cfg;

    const json& version = *member(root, "", "schema_version");
    if (!version.is_number_integer() || version.get<long long>() != 1)
        fail("schema_version", "unsupported schema version (expected 1)");
    choice(*member(root, "", "application"), "application", {"fluid_dynamics"});

    const json& solver = *member(root, "", "solver");
    if (!solver.is_object()) fail("solver", "expected an object");
    const bool compressible = choice(*member(solver, "solver", "type"), "solver.type",
                                     {"compressible_euler", "incompressible_navier_stokes"}) == 0;

    const json& mesh = *member(root, "", "mesh");
    if (mesh.is_object() && (mesh.contains("x") || mesh.contains("y"))) {
        require_object(mesh, "mesh", {"x", "y", "merge_threshold"});
        cfg.mesh.x = stretched_lines(*member(mesh, "mesh", "x"), "mesh.x");
        cfg.mesh.y = stretched_lines(*member(mesh, "mesh", "y"), "mesh.y");
    } else {
        require_object(mesh, "mesh", {"nx", "ny", "dx", "dy", "origin", "merge_threshold"});
        const std::size_t nx = count(*member(mesh, "mesh", "nx"), "mesh.nx");
        const std::size_t ny = count(*member(mesh, "mesh", "ny"), "mesh.ny");
        const double dx = positive(*member(mesh, "mesh", "dx"), "mesh.dx");
        const double dy = positive(*member(mesh, "mesh", "dy"), "mesh.dy");
        const Vec2 origin = vec2(*member(mesh, "mesh", "origin"), "mesh.origin");
        const fv::CartesianGrid grid(nx, ny, dx, dy, origin);
        for (std::size_t i = 0; i <= nx; ++i) cfg.mesh.x.push_back(grid.XLine(i));
        for (std::size_t j = 0; j <= ny; ++j) cfg.mesh.y.push_back(grid.YLine(j));
    }
    if (mesh.contains("merge_threshold")) {
        cfg.mesh.merge_threshold = number(mesh.at("merge_threshold"), "mesh.merge_threshold");
        if (!(cfg.mesh.merge_threshold >= 0.0 && cfg.mesh.merge_threshold < 1.0))
            fail("mesh.merge_threshold", "must be in [0, 1)");
    }

    if (root.contains("geometry") && !root.at("geometry").is_null()) {
        const json& g = root.at("geometry");
        require_object(g, "geometry", {"type", "vertices"});
        choice(*member(g, "geometry", "type"), "geometry.type", {"polygon"});
        const json& vertices = *member(g, "geometry", "vertices");
        if (!vertices.is_array() || vertices.size() < 3)
            fail("geometry.vertices", "expected an array of at least three [x, y] points");
        Polygon polygon;
        for (std::size_t k = 0; k < vertices.size(); ++k)
            polygon.push_back(vec2(vertices[k], "geometry.vertices[" + std::to_string(k) + "]"));
        cfg.solid = std::move(polygon);
    }

    if (compressible)
        parse_compressible(root, cfg);
    else
        parse_incompressible(root, cfg);  // uses cfg.mesh

    const json& time = *member(root, "", "time");
    require_object(time, "time", {"end", "cfl"});
    cfg.end_time = positive(*member(time, "time", "end"), "time.end");
    if (time.contains("cfl")) {
        cfg.cfl = positive(time.at("cfl"), "time.cfl");
        if (cfg.cfl > 1.0) fail("time.cfl", "must not exceed 1");
    }

    const json& out = *member(root, "", "output");
    require_object(out, "output", {"directory", "write_every"});
    const std::filesystem::path dir = text(*member(out, "output", "directory"), "output.directory");
    if (dir.empty()) fail("output.directory", "must not be empty");
    cfg.output.directory = (dir.is_absolute() ? dir : base_dir / dir).lexically_normal();
    cfg.output.write_every = count(*member(out, "output", "write_every"), "output.write_every");
    return cfg;
}

RunConfig load_run_config(const std::filesystem::path& file) {
    std::ifstream in(file);
    if (!in) throw ConfigError(file.string() + ": cannot open configuration file");
    std::ostringstream text;
    text << in.rdbuf();
    try {
        return parse_run_config(text.str(), std::filesystem::absolute(file).parent_path());
    } catch (const ConfigError& e) {
        throw ConfigError(file.string() + ": " + e.what());
    }
}

}  // namespace cfd::io
