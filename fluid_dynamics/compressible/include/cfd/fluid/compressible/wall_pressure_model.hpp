#pragma once
/// @file
/// @brief Choice of slip-wall pressure.

namespace cfd::fluid::compressible {

/// @brief How wall_pressure() computes the pressure p* on a slip wall from
///        the adjacent state and its normal velocity uₙ towards the wall.
enum class WallPressureModel {
    /// Rusanov flux against the mirrored state: p* = p + ρuₙ² + (|uₙ| + c)ρuₙ.
    /// Becomes negative for flow leaving the wall faster than about c/γ.
    Reflected,
    /// Exact solution of the wall Riemann problem: a shock for uₙ > 0, a
    /// rarefaction p* = p (1 + (γ−1)uₙ/(2c))^(2γ/(γ−1)) for uₙ < 0. Positive
    /// until the rarefaction reaches vacuum (uₙ ≤ −2c/(γ−1)).
    Exact,
};

}  // namespace cfd::fluid::compressible
