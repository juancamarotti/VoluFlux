#pragma once
/// @file
/// @brief Physical and numerical fluxes through a face with unit normal `n`.
///
/// All fluxes are per unit face length; the solver multiplies by the face
/// length when assembling residuals. Every function checks the admissibility
/// of its input states before evaluating a sound speed and throws
/// InadmissibleState otherwise. Normals must have unit length
/// (std::invalid_argument otherwise, tolerance 1e-12).

#include "cfd/core/types.hpp"
#include "cfd/fluid/conserved.hpp"
#include "cfd/fluid/flux_scheme.hpp"

namespace cfd::fluid {

/// @brief Physical flux of one state normal to `n`:
///        `(ρ uₙ, ρ u uₙ + p nₓ, ρ v uₙ + p n_y, (ρE + p) uₙ)` with `uₙ = u · n`.
Conserved normal_flux(const Conserved& U, const Vec2& n, double gamma);

/// @brief Fastest signal speed normal to `n`, `|u · n| + c`.
double max_wave_speed(const Conserved& U, const Vec2& n, double gamma);

/// @brief Rusanov (local Lax-Friedrichs) flux from `left` to `right`:
///        `½ [F(U_L) + F(U_R)] - ½ λ (U_R - U_L)`, with
///        `λ = max(|u_L · n| + c_L, |u_R · n| + c_R)`.
/// @param left State on the side `n` points away from (the owner).
/// @param right State on the side `n` points into (the neighbour).
/// @param n Unit face normal.
/// @param gamma Ratio of specific heats.
Conserved rusanov_flux(const Conserved& left, const Conserved& right, const Vec2& n, double gamma);

/// @brief HLLC flux (Toro) through unit normal `n`, from `left` to `right`.
///
/// Wave speeds follow Einfeldt: S_L = min(uₙL − c_L, ũₙ − c̃),
/// S_R = max(uₙR + c_R, ũₙ + c̃) with Roe averages (~). The contact speed S*
/// and star states are the standard HLLC ones; the tangential velocity is
/// carried unchanged across the contact. Consistent (F(U, U) = normal flux)
/// and conservative (F(L, R, n) = −F(R, L, −n)); it resolves an isolated
/// stationary contact or shear wave exactly.
/// @throws InadmissibleState if either state is inadmissible.
/// @throws std::invalid_argument if `n` is not a unit vector.
Conserved hllc_flux(const Conserved& left, const Conserved& right, const Vec2& n, double gamma);

/// @brief Numerical flux of the chosen `scheme` (rusanov_flux() or hllc_flux()).
/// @throws as the selected flux function.
Conserved numerical_flux(FluxScheme scheme, const Conserved& left, const Conserved& right, const Vec2& n,
                         double gamma);

/// @brief Mirror state across a wall: same density, energy and pressure, with
///        the normal velocity reversed, `u_R = u - 2 (u · n) n`.
Conserved reflect(const Conserved& U, const Vec2& n);

/// @brief Wall pressure `p* = p + ρ uₙ² + λ ρ uₙ`, `λ = |uₙ| + c`: the pressure
///        the Rusanov flux exerts against the reflected state.
/// @throws InadmissibleState if `p*` is not positive and finite (strong
///         expansion away from the wall); the value is never clipped.
double wall_pressure(const Conserved& U, const Vec2& n, double gamma);

/// @brief Stationary slip-wall flux `(0, p* nₓ, p* n_y, 0)`, equal to
///        `rusanov_flux(U, reflect(U, n), n, gamma)`.
/// @param U Interior state.
/// @param n Unit normal pointing from the fluid into the wall.
/// @param gamma Ratio of specific heats.
/// @throws InadmissibleState as wall_pressure().
Conserved slip_wall_flux(const Conserved& U, const Vec2& n, double gamma);

}  // namespace cfd::fluid
