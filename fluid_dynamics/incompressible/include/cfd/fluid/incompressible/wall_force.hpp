#pragma once
/// @file
/// @brief Force of the fluid on the embedded solid.

#include "cfd/core/types.hpp"

namespace cfd::fluid::incompressible {

/// @brief Force of the fluid on the embedded solid, per unit depth, split into
///        its pressure and viscous parts (see IncompressibleSolver::SolidForce()).
struct WallForce {
    Vec2 pressure{0.0, 0.0};  ///< Σ_walls p_w n A, n pointing into the solid.
    Vec2 viscous{0.0, 0.0};   ///< Σ_walls ρν (u_O − u_w)/d A.

    /// @brief Pressure plus viscous force.
    Vec2 Total() const { return {pressure[0] + viscous[0], pressure[1] + viscous[1]}; }
};

}  // namespace cfd::fluid::incompressible
