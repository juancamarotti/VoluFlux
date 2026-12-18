#include "simulation.hpp"

#include <algorithm>
#include <cstdio>
#include <limits>
#include <string>
#include <utility>
#include <vector>

#include "cfd/core/model.hpp"
#include "cfd/fluid/compressible/compressible_euler_solver.hpp"
#include "cfd/fv/cut_cell_builder.hpp"
#include "cfd/io/diagnostics_writer.hpp"
#include "cfd/io/vtk_writer.hpp"

namespace cfd::cli {
namespace {

/// @brief Fluid fractions below this trigger a small-cell warning.
constexpr double kSmallCellFraction = 0.1;

/// @brief `snapshot_000042.vtu`.
std::string snapshot_name(std::size_t step) {
    char buf[64];
    std::snprintf(buf, sizeof buf, "snapshot_%06zu.vtu", step);
    return buf;
}

/// @brief Log mesh counts and the smallest fluid fraction.
void log_mesh(const ModelPart& fluid, const fv::CartesianGrid& grid, const fv::GridCellMap& map, std::ostream& log) {
    std::size_t fluid_squares = 0;
    for (std::size_t j = 0; j < grid.Ny(); ++j)
        for (std::size_t i = 0; i < grid.Nx(); ++i)
            if (map.CellAt(i, j)) ++fluid_squares;
    std::size_t cut = 0, internal = 0, outer = 0, walls = 0;
    double min_kappa = std::numeric_limits<double>::infinity();
    CellId min_cell = 0;
    for (CellId id : fluid.CellIds()) {
        const Cell& c = fluid.GetCell(id);
        if (c.Kind() == CellKind::Cut) ++cut;
        if (c.Area() / grid.SquareArea() < min_kappa) {
            min_kappa = c.Area() / grid.SquareArea();
            min_cell = id;
        }
    }
    for (FaceId id : fluid.FaceIds()) {
        const FaceKind k = fluid.GetFace(id).Kind();
        (k == FaceKind::Internal ? internal : k == FaceKind::OuterBoundary ? outer : walls)++;
    }
    const std::size_t cells = fluid.CellIds().size();
    log << "mesh: " << grid.Nx() << " x " << grid.Ny() << " grid, " << cells << " cells (" << cells - cut
        << " regular, " << cut << " cut, " << grid.Nx() * grid.Ny() - fluid_squares << " solid squares";
    if (fluid_squares > cells) log << ", " << fluid_squares - cells << " small cells merged";
    log << "), "
        << fluid.NodeIds().size() << " nodes, " << fluid.FaceIds().size() << " faces (" << internal << " internal, "
        << outer << " outer, " << walls << " wall)\n";
    const auto& g = fluid.GetCell(min_cell).GridIndex();
    log << "smallest fluid fraction: " << min_kappa << " (cell " << min_cell << ", square " << g[0] << ", " << g[1]
        << ")\n";
}

}  // namespace

void run_simulation(const io::RunConfig& cfg, std::ostream& log) {
    const fv::CartesianGrid grid(cfg.mesh.nx, cfg.mesh.ny, cfg.mesh.dx, cfg.mesh.dy, cfg.mesh.origin);
    Model model;
    ModelPart& fluid = model.CreateModelPart("Fluid");
    const fv::CutCellBuilder builder(grid, cfg.mesh.merge_threshold);
    const fv::GridCellMap map = builder.Build(fluid, cfg.solid);
    log_mesh(fluid, grid, map, log);

    fluid::compressible::BoundarySettings boundaries;
    for (const auto& [tag, type] : cfg.boundaries) boundaries.Set(tag, type);
    if (cfg.farfield) boundaries.SetFarfieldState(*cfg.farfield);
    fluid::compressible::CompressibleEulerSolver solver(fluid, cfg.gamma, boundaries, cfg.solver);

    fluid::compressible::FluidSolution solution(fluid);
    for (CellId id : fluid.CellIds()) {
        fluid::compressible::Primitive w = cfg.initial.state;
        if (cfg.initial.type == io::RunConfig::InitialType::RiemannX)
            w = fluid.GetCell(id).Centroid()[0] < cfg.initial.x_split ? cfg.initial.left : cfg.initial.right;
        solution.State(id) = fluid::compressible::to_conserved(w, cfg.gamma);
    }

    const auto& out = cfg.output.directory;
    std::filesystem::create_directories(out);
    io::DiagnosticsWriter diagnostics(out / "diagnostics.csv");
    std::vector<std::pair<double, std::string>> snapshots;
    const auto write_snapshot = [&] {
        const std::string name = snapshot_name(solution.Step());
        io::write_vtu(out / name, fluid, solution, cfg.gamma, grid.SquareArea());
        snapshots.emplace_back(solution.Time(), name);
        io::write_pvd(out / "run.pvd", snapshots);
    };
    diagnostics.Append(0, 0.0, 0.0, io::compute_diagnostics(fluid, solution, cfg.gamma, cfg.solver.wall_pressure));
    write_snapshot();
    std::size_t last_written = 0;

    CellId limiting = 0;
    const double dt0 = solver.EstimateDt(solution, cfg.cfl, &limiting);
    const Cell& lc = fluid.GetCell(limiting);
    const double kappa = lc.Area() / grid.SquareArea();
    log << "initial time step " << dt0 << ", limited by cell " << limiting << " (square " << lc.GridIndex()[0]
        << ", " << lc.GridIndex()[1] << ", fluid fraction " << kappa << ")\n";
    if (lc.Kind() == CellKind::Cut && kappa < kSmallCellFraction)
        log << "warning: a small cut cell limits the global time step; consider moving the solid or the grid\n";

    const double end = cfg.end_time;
    std::size_t total_retries = 0;
    while (end - solution.Time() > 1e-12 * end) {
        const double dt = std::min(end - solution.Time(), solver.EstimateDt(solution, cfg.cfl));
        const fluid::compressible::StepResult r = solver.Advance(solution, dt);
        total_retries += r.retries;
        if (r.retries > 0)
            log << "warning: step " << solution.Step() << " needed " << r.retries << " halving(s); accepted dt "
                << r.accepted_dt << "\n";
        const io::Diagnostics d = io::compute_diagnostics(fluid, solution, cfg.gamma, cfg.solver.wall_pressure);
        diagnostics.Append(solution.Step(), solution.Time(), r.accepted_dt, d);
        if (solution.Step() % cfg.output.write_every == 0) {
            write_snapshot();
            last_written = solution.Step();
            log << "step " << solution.Step() << "  t = " << solution.Time() << "  dt = " << r.accepted_dt
                << "  min rho = " << d.min_density << "  min p = " << d.min_pressure << "\n";
        }
    }
    if (last_written != solution.Step()) write_snapshot();
    log << "finished: " << solution.Step() << " steps, t = " << solution.Time() << ", " << total_retries
        << " retries, " << snapshots.size() << " snapshots in " << out.string() << "\n";
}

}  // namespace cfd::cli
