#pragma once
/// @file
/// @brief Repeated evaluation of the diagnostics of a compressible run.

#include <cstddef>
#include <vector>

#include "cfd/core/model_part.hpp"
#include "cfd/fluid/compressible/fluid_solution.hpp"
#include "cfd/fluid/compressible/fluxes.hpp"
#include "cfd/io/diagnostics.hpp"

namespace cfd::io {

/// @brief compute_diagnostics() for every time step: the cell areas and solid
///        wall faces are looked up once, in the constructor.
class DiagnosticsEvaluator {
public:
    /// @brief Collect the geometry of `fluid` (root with frozen topology).
    /// @param fluid Mesh; must be the one of the solutions passed to Evaluate().
    /// @param gamma Ratio of specific heats.
    /// @param wall Wall-pressure model of the force on the solid.
    DiagnosticsEvaluator(const ModelPart& fluid, double gamma, fluid::compressible::WallPressureModel wall);

    /// @brief Diagnostics of `solution`.
    Diagnostics Evaluate(const fluid::compressible::FluidSolution& solution) const;

private:
    /// @brief One face of the embedded solid.
    struct WallFace {
        std::size_t owner;  ///< Dense index of the fluid cell.
        double length;      ///< Face length.
        Vec2 normal;        ///< Unit normal out of the fluid.
    };
    double gamma_;
    fluid::compressible::WallPressureModel wall_;
    std::vector<double> areas_;     ///< Cell areas, dense order.
    std::vector<WallFace> walls_;  ///< Solid faces, in FaceIds() order.
};

}  // namespace cfd::io
