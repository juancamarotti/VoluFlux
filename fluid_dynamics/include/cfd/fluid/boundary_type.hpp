#pragma once
/// @file
/// @brief Boundary treatments available in this release.

namespace cfd::fluid {

/// @brief How a boundary face exchanges flux with the exterior.
enum class BoundaryType {
    Transmissive,  ///< Exterior state = interior state (flux = physical flux).
    SlipWall,      ///< Stationary impermeable wall (reflected-state Rusanov flux).
    Farfield,      ///< Fixed exterior state (BoundarySettings::FarfieldState); Rusanov flux.
};

}  // namespace cfd::fluid
