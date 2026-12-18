#pragma once
/// @file
/// @brief Boundary treatments available in this release.

namespace cfd::fluid::compressible {

/// @brief How a boundary face exchanges flux with the exterior.
enum class BoundaryType {
    Transmissive,  ///< Exterior state = interior state (flux = physical flux).
    SlipWall,      ///< Stationary impermeable wall (reflected-state Rusanov flux).
    Farfield,      ///< Fixed exterior state (BoundarySettings::FarfieldState); numerical flux.
    Characteristic,  ///< Far field by Riemann invariants (characteristic_boundary_state()):
                     ///< incoming waves from the far-field state, outgoing ones from inside.
};

}  // namespace cfd::fluid::compressible
