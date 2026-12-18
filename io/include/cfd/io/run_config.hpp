#pragma once
/// @file
/// @brief Validated contents of a run configuration file (schema version 1).

#include <cstddef>
#include <filesystem>
#include <map>
#include <optional>
#include <string>

#include "cfd/core/types.hpp"
#include "cfd/fluid/boundary_type.hpp"
#include "cfd/fluid/flux_scheme.hpp"
#include "cfd/fluid/ideal_gas.hpp"
#include "cfd/fluid/primitive.hpp"

namespace cfd::io {

/// @brief Run configuration as produced by load_run_config(). The solver type
///        and integrator are validated but have only one choice each in this
///        release, so they are not stored; the flux is.
struct RunConfig {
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
        fluid::Primitive state{};                 ///< Uniform state.
        double x_split = 0.0;                     ///< Riemann split position.
        fluid::Primitive left{};                  ///< Riemann state for x < x_split.
        fluid::Primitive right{};                 ///< Riemann state for x >= x_split.
    };

    /// @brief Output settings (`output` section).
    struct Output {
        std::filesystem::path directory;  ///< Absolute, resolved against the config file.
        std::size_t write_every = 1;      ///< Snapshot interval in steps (>= 1).
    };

    Mesh mesh;                                                ///< Background grid.
    std::optional<Polygon> solid;                             ///< Solid polygon, if any.
    fluid::FluxScheme flux = fluid::FluxScheme::Rusanov;      ///< `solver.flux`.
    double gamma = fluid::kDefaultGamma;                      ///< Ratio of specific heats.
    Initial initial;                                          ///< Initial condition.
    std::map<std::string, fluid::BoundaryType> boundaries;    ///< left/right/bottom/top.
    std::optional<fluid::Primitive> farfield;                 ///< State of `farfield` sides.
    double end_time = 0.0;                                    ///< Final time (> 0).
    double cfl = 0.4;                                         ///< Courant number in (0, 1].
    Output output;                                            ///< Output settings.
};

}  // namespace cfd::io
