#pragma once
/// @file
/// @brief Conserved state of the compressible Euler equations.

#include <array>

/// @brief Compressible Euler physics: states, ideal gas, fluxes.
namespace cfd::fluid::compressible {

/// @brief Conserved variables `(ρ, ρu, ρv, ρE)`: density, x and y momentum
///        density, and total energy density. This is the state the solver stores.
using Conserved = std::array<double, 4>;

}  // namespace cfd::fluid::compressible
