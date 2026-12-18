#pragma once
/// @file
/// @brief Choice of numerical flux for internal and far-field faces.

namespace cfd::fluid::compressible {

/// @brief Approximate Riemann solver used on internal and far-field faces.
///
/// Slip walls (outer `slip_wall` sides and solid surfaces) do not depend on it:
/// they always use slip_wall_flux().
enum class FluxScheme {
    Rusanov,  ///< Local Lax-Friedrichs: one wave speed, very dissipative, robust.
    Hllc,     ///< HLLC (Toro): resolves contact and shear waves; Einfeldt wave speeds.
};

}  // namespace cfd::fluid::compressible
