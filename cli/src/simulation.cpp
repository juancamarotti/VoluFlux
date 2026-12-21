#include "simulation.hpp"

#include <algorithm>
#include <chrono>
#include <csignal>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <stdexcept>
#include <limits>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "cfd/core/model.hpp"
#include "cfd/core/parallel.hpp"
#include "cfd/fluid/compressible/compressible_euler_solver.hpp"
#include "cfd/fluid/incompressible/incompressible_solver.hpp"
#include "cfd/fv/boundary_tags.hpp"
#include "cfd/fv/cut_cell_builder.hpp"
#include "cfd/io/checkpoint.hpp"
#include "cfd/io/diagnostics_evaluator.hpp"
#include "cfd/io/diagnostics_writer.hpp"
#include "cfd/io/resume_log.hpp"
#include "cfd/io/vtk_writer.hpp"

namespace cfd::cli {
namespace {

/// @brief Set by request_stop(), read between the steps.
volatile std::sig_atomic_t stop_requested = 0;

constexpr const char* kCheckpointFile = "checkpoint.bin";

/// @brief Text at the end of a run that was stopped by request_stop().
void log_stopped(std::size_t step, double time, std::ostream& log) {
    log << "stopped: step " << step << ", t = " << time << "; continue with --continue\n";
}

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
        if (grid.FluidFraction(c) < min_kappa) {
            min_kappa = grid.FluidFraction(c);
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

/// @brief Wall-clock time of a run, with the snapshot output counted apart.
class RunTimer {
public:
    /// @brief Call `write()` and count its time as output.
    template <class Write>
    void Output(const Write& write) {
        const auto start = Clock::now();
        write();
        output_ += Clock::now() - start;
    }
    /// @brief Log the times since construction and the number of threads.
    void Log(std::ostream& log) const {
        const std::chrono::duration<double> total = Clock::now() - start_;
        log << "time stepping " << (total - output_).count() << " s on " << thread_count() << " thread(s), output "
            << output_.count() << " s\n";
    }

private:
    using Clock = std::chrono::steady_clock;
    Clock::time_point start_ = Clock::now();
    std::chrono::duration<double> output_{0.0};
};

/// @brief Log the cell that limits the first time step; warn if it is a small cut cell.
void log_limiting_cell(const ModelPart& fluid, const fv::CartesianGrid& grid, double dt, CellId limiting,
                       std::ostream& log) {
    const Cell& lc = fluid.GetCell(limiting);
    const double kappa = grid.FluidFraction(lc);
    log << "initial time step " << dt << ", limited by cell " << limiting << " (square " << lc.GridIndex()[0]
        << ", " << lc.GridIndex()[1] << ", fluid fraction " << kappa << ")\n";
    if (lc.Kind() == CellKind::Cut && kappa < kSmallCellFraction)
        log << "warning: a small cut cell limits the global time step; consider moving the solid or the grid\n";
}

/// @brief Run the incompressible Navier-Stokes solver on `fluid`.
void run_incompressible(const io::RunConfig& cfg, const ModelPart& fluid, const fv::CartesianGrid& grid,
                        bool resume, std::ostream& log) {
    namespace inc = fluid::incompressible;
    inc::IncompressibleBoundaries boundaries = cfg.incompressible.boundaries;
    boundaries.SetWall(std::string(fv::tags::kSolidWall), {0.0, 0.0});
    const inc::IncompressibleSolver solver(fluid, boundaries, cfg.incompressible.options);
    std::size_t open = 0;
    for (std::size_t r = 0; r < solver.Geometry().RegionCount(); ++r) open += solver.Projection().OpenRegion(r);
    log << "pressure system: " << solver.Geometry().RegionCount() << " fluid region(s) (" << open
        << " with an outflow), smallest face cosine " << solver.Geometry().MinCosine() << "\n";
    if (solver.Geometry().SegmentDistanceFaces() > 0)
        log << "note: " << solver.Geometry().SegmentDistanceFaces()
            << " wall face(s) of non-convex cut cells use the distance to the wall segment\n";

    const bool turbulent = solver.Options().turbulence != inc::IncompressibleOptions::Turbulence::None;
    inc::IncompressibleSolution solution(fluid);
    const auto& out = cfg.output.directory;
    std::filesystem::create_directories(out);
    std::vector<std::pair<double, std::string>> snapshots;
    inc::ProjectionResult init{};
    if (resume) {
        const io::Checkpoint saved(out / kCheckpointFile);
        saved.Restore(solution);
        const auto t = solution.TurbulenceField().Values();
        if (turbulent != std::any_of(t.begin(), t.end(), [](double v) { return v != 0.0; }))
            throw std::runtime_error("cannot continue: the saved state was computed with another turbulence model");
        snapshots = saved.WrittenSnapshots();
        io::trim_log(out / "diagnostics.csv", saved.Step());
        log << "continuing at step " << solution.Step() << ", t = " << solution.Time() << "\n";
    } else {
        for (CellId id : fluid.CellIds()) solution.Velocity(id) = cfg.incompressible.initial_velocity;
        init = solver.Initialize(solution);
        log << "initial projection: max divergence " << init.max_divergence_before << " -> "
            << init.max_divergence_after << " in " << init.iterations << " pressure iterations\n";
    }
    std::ofstream csv(out / "diagnostics.csv", resume ? std::ios::app : std::ios::out);
    if (!csv) throw std::runtime_error((out / "diagnostics.csv").string() + ": cannot open for writing");
    csv.precision(12);
    const double rho = cfg.incompressible.options.density;
    const auto kinetic_energy = [&] {
        const auto u = solution.VelocityField().Values();
        const auto& areas = solver.Geometry().Areas();
        return parallel_sum(areas.size(), [&](std::size_t i) {
            return 0.5 * rho * (u[i][0] * u[i][0] + u[i][1] * u[i][1]) * areas[i];
        });
    };
    const auto write_force = [&] {
        const inc::WallForce f = solver.SolidForce(solution);
        csv << ',' << f.pressure[0] << ',' << f.pressure[1] << ',' << f.viscous[0] << ',' << f.viscous[1];
        if (turbulent) csv << ',' << solver.MaxWallYPlus(solution);
        csv << '\n';
    };
    if (!resume) {
        csv << "step,time,dt,pressure_iterations,pressure_residual,max_divergence,kinetic_energy,"
               "pressure_force_x,pressure_force_y,viscous_force_x,viscous_force_y"
            << (turbulent ? ",max_y_plus\n" : "\n");
        csv << "0,0,0," << init.iterations << ',' << 0 << ',' << init.max_divergence_after << ',' << kinetic_energy();
        write_force();
    }

    std::vector<double> divergence(fluid.CellIds().size());
    const auto write_snapshot = [&] {
        solver.Projection().Divergence(solution.FaceVelocityField().Values(), divergence);
        const std::string name = snapshot_name(solution.Step());
        io::write_vtu(out / name, fluid, solution, divergence, grid,
                      turbulent ? solver.EddyViscosity(solution) : std::vector<double>{});
        snapshots.emplace_back(solution.Time(), name);
        io::write_pvd(out / "run.pvd", snapshots);
        csv.flush();
        io::Checkpoint(solution, snapshots).Write(out / kCheckpointFile);
    };
    if (!resume) write_snapshot();
    std::size_t last_written = solution.Step();

    CellId limiting = 0;
    const double dt0 = solver.EstimateDt(solution, cfg.cfl, &limiting);
    log_limiting_cell(fluid, grid, dt0, limiting, log);

    RunTimer timer;
    const double end = cfg.end_time;
    std::size_t total_iterations = 0;
    double worst_divergence = 0.0;
    while (end - solution.Time() > 1e-12 * end && !stop_requested) {
        // Equal steps to the end time: a much shorter last step would disturb the pressure.
        const double remaining = end - solution.Time(), limit = solver.EstimateDt(solution, cfg.cfl);
        const double dt = remaining < 100.0 * limit ? remaining / std::ceil(remaining / limit) : limit;
        const inc::IncompressibleStepResult r = solver.Advance(solution, dt);
        total_iterations += r.pressure_iterations;
        worst_divergence = std::max(worst_divergence, r.max_divergence);
        csv << solution.Step() << ',' << solution.Time() << ',' << r.dt << ',' << r.pressure_iterations << ','
            << r.pressure_residual << ',' << r.max_divergence << ',' << kinetic_energy();
        write_force();
        if (solution.Step() % cfg.output.write_every == 0) {
            timer.Output(write_snapshot);
            last_written = solution.Step();
            log << "step " << solution.Step() << "  t = " << solution.Time() << "  dt = " << r.dt
                << "  pressure iterations = " << r.pressure_iterations << "  max divergence = " << r.max_divergence
                << "\n";
        }
    }
    if (last_written != solution.Step()) timer.Output(write_snapshot);
    timer.Log(log);
    if (stop_requested) return log_stopped(solution.Step(), solution.Time(), log);
    if (!csv) throw std::runtime_error((out / "diagnostics.csv").string() + ": write failed");
    if (turbulent) {
        const double y_plus = solver.MaxWallYPlus(solution);
        log << "largest y+ of a cell at a wall: " << y_plus << "\n";
        if (y_plus > 5.0)
            log << "warning: the turbulence model needs y+ of about 1 at the walls; use smaller squares there\n";
    }
    log << "finished: " << solution.Step() << " steps, t = " << solution.Time() << ", " << total_iterations
        << " pressure iterations, largest divergence " << worst_divergence << ", " << snapshots.size()
        << " snapshots in " << out.string() << "\n";
}

/// @brief Run the compressible Euler solver on `fluid`.
void run_compressible(const io::RunConfig& cfg, ModelPart& fluid, const fv::CartesianGrid& grid, bool resume,
                      std::ostream& log) {
    fluid::compressible::BoundarySettings boundaries;
    for (const auto& [tag, type] : cfg.boundaries) boundaries.Set(tag, type);
    if (cfg.farfield) boundaries.SetFarfieldState(*cfg.farfield);
    fluid::compressible::CompressibleEulerSolver solver(fluid, cfg.gamma, boundaries, cfg.solver);

    fluid::compressible::FluidSolution solution(fluid);
    const auto& out = cfg.output.directory;
    std::filesystem::create_directories(out);
    std::vector<std::pair<double, std::string>> snapshots;
    if (resume) {
        const io::Checkpoint saved(out / kCheckpointFile);
        saved.Restore(solution);
        snapshots = saved.WrittenSnapshots();
        io::trim_log(out / "diagnostics.csv", saved.Step());
        log << "continuing at step " << solution.Step() << ", t = " << solution.Time() << "\n";
    }
    for (CellId id : fluid.CellIds()) {
        if (resume) break;
        fluid::compressible::Primitive w = cfg.initial.state;
        if (cfg.initial.type == io::RunConfig::InitialType::RiemannX)
            w = fluid.GetCell(id).Centroid()[0] < cfg.initial.x_split ? cfg.initial.left : cfg.initial.right;
        solution.State(id) = fluid::compressible::to_conserved(w, cfg.gamma);
    }

    const io::DiagnosticsEvaluator evaluator(fluid, cfg.gamma, cfg.solver.wall_pressure);
    io::DiagnosticsWriter diagnostics(out / "diagnostics.csv", resume);
    const auto write_snapshot = [&] {
        const std::string name = snapshot_name(solution.Step());
        io::write_vtu(out / name, fluid, solution, cfg.gamma, grid);
        snapshots.emplace_back(solution.Time(), name);
        io::write_pvd(out / "run.pvd", snapshots);
        io::Checkpoint(solution, snapshots).Write(out / kCheckpointFile);
    };
    if (!resume) {
        diagnostics.Append(0, 0.0, 0.0, evaluator.Evaluate(solution));
        write_snapshot();
    }
    std::size_t last_written = solution.Step();

    CellId limiting = 0;
    const double dt0 = solver.EstimateDt(solution, cfg.cfl, &limiting);
    log_limiting_cell(fluid, grid, dt0, limiting, log);

    RunTimer timer;
    const double end = cfg.end_time;
    std::size_t total_retries = 0;
    while (end - solution.Time() > 1e-12 * end && !stop_requested) {
        const double dt = std::min(end - solution.Time(), solver.EstimateDt(solution, cfg.cfl));
        const fluid::compressible::StepResult r = solver.Advance(solution, dt);
        total_retries += r.retries;
        if (r.retries > 0)
            log << "warning: step " << solution.Step() << " needed " << r.retries << " halving(s); accepted dt "
                << r.accepted_dt << "\n";
        const io::Diagnostics d = evaluator.Evaluate(solution);
        diagnostics.Append(solution.Step(), solution.Time(), r.accepted_dt, d);
        if (solution.Step() % cfg.output.write_every == 0) {
            timer.Output(write_snapshot);
            last_written = solution.Step();
            log << "step " << solution.Step() << "  t = " << solution.Time() << "  dt = " << r.accepted_dt
                << "  min rho = " << d.min_density << "  min p = " << d.min_pressure << "\n";
        }
    }
    if (last_written != solution.Step()) timer.Output(write_snapshot);
    timer.Log(log);
    if (stop_requested) return log_stopped(solution.Step(), solution.Time(), log);
    log << "finished: " << solution.Step() << " steps, t = " << solution.Time() << ", " << total_retries
        << " retries, " << snapshots.size() << " snapshots in " << out.string() << "\n";
}

}  // namespace

void request_stop() noexcept { stop_requested = 1; }

void run_simulation(const io::RunConfig& cfg, std::ostream& log, bool resume) {
    const fv::CartesianGrid grid(cfg.mesh.x, cfg.mesh.y);
    Model model;
    ModelPart& fluid = model.CreateModelPart("Fluid");
    const fv::CutCellBuilder builder(grid, cfg.mesh.merge_threshold);
    const fv::GridCellMap map = builder.Build(fluid, cfg.solid);
    log_mesh(fluid, grid, map, log);
    if (cfg.solver_type == io::RunConfig::SolverType::IncompressibleNavierStokes)
        run_incompressible(cfg, fluid, grid, resume, log);
    else
        run_compressible(cfg, fluid, grid, resume, log);
}

}  // namespace cfd::cli
