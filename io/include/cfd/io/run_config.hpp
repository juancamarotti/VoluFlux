#pragma once
/// @file
/// @brief Validated contents of a run configuration file (schema version 1).

#include <cstddef>
#include <filesystem>
#include <map>
#include <optional>
#include <string>

#include "cfd/core/types.hpp"
#include "cfd/fluid/compressible/boundary_type.hpp"
#include "cfd/fluid/compressible/solver_options.hpp"
#include "cfd/fluid/compressible/ideal_gas.hpp"
#include "cfd/fluid/compressible/primitive.hpp"
#include "cfd/fluid/incompressible/incompressible_boundaries.hpp"
#include "cfd/fluid/incompressible/incompressible_options.hpp"

namespace cfd::io {

/// @brief Run configuration as produced by load_run_config(). Sections that
///        belong to the other solver type keep their defaults.
struct RunConfig {
    /// @brief Flow solver (`solver.type`).
    enum class SolverType {
        CompressibleEuler,          ///< `compressible_euler`: CompressibleEulerSolver.
        IncompressibleNavierStokes  ///< `incompressible_navier_stokes`: IncompressibleSolver.
    };

    /// @brief Settings of the incompressible solver.
    struct Incompressible {
        fluid::incompressible::IncompressibleOptions options;  ///< Density, viscosity, tolerances.
        Vec2 initial_velocity{0.0, 0.0};                         ///< Uniform initial velocity.
        fluid::incompressible::IncompressibleBoundaries boundaries;  ///< left/right/bottom/top conditions.
    };

    /// @brief Background grid (`mesh` section).
    struct Mesh {
        std::size_t nx = 0;    ///< Squares in x.
        std::size_t ny = 0;    ///< Squares in y.
        double dx = 0.0;       ///< Square width.
        double dy = 0.0;       ///< Square height.
        Vec2 origin{0.0, 0.0};  ///< Lower-left domain corner.
        double merge_threshold = 0.0;  ///< Cut cells below this fluid fraction are merged (0: off).
    };

    /// @brief Kind of initial condition.
    enum class InitialType {
        Uniform,  ///< One state everywhere.
        RiemannX  ///< `left` where the cell centroid has x < x_split, else `right`.
    };

    /// @brief Initial condition (`initial` section).
    struct Initial {
        InitialType type = InitialType::Uniform;  ///< Kind of initial condition.
        fluid::compressible::Primitive state{};                 ///< Uniform state.
        double x_split = 0.0;                     ///< Riemann split position.
        fluid::compressible::Primitive left{};                  ///< Riemann state for x < x_split.
        fluid::compressible::Primitive right{};                 ///< Riemann state for x >= x_split.
    };

    /// @brief Output settings (`output` section).
    struct Output {
        std::filesystem::path directory;  ///< Absolute, resolved against the config file.
        std::size_t write_every = 1;      ///< Snapshot interval in steps (>= 1).
    };

    SolverType solver_type = SolverType::CompressibleEuler;  ///< Which flow solver runs.
    Incompressible incompressible;                          ///< Incompressible settings.
    Mesh mesh;                                                ///< Background grid.
    std::optional<Polygon> solid;                             ///< Solid polygon, if any.
    fluid::compressible::SolverOptions solver;                              ///< `solver` section (numerical choices).
    double gamma = fluid::compressible::kDefaultGamma;                      ///< Ratio of specific heats.
    Initial initial;                                          ///< Initial condition.
    std::map<std::string, fluid::compressible::BoundaryType> boundaries;    ///< left/right/bottom/top.
    std::optional<fluid::compressible::Primitive> farfield;                 ///< State of `farfield` sides.
    double end_time = 0.0;                                    ///< Final time (> 0).
    double cfl = 0.4;                                         ///< Courant number in (0, 1].
    Output output;                                            ///< Output settings.
};

}  // namespace cfd::io
