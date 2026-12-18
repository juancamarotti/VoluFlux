#pragma once
/// @file
/// @brief Calorically perfect ideal gas: conversions and admissibility.
///
/// `p = (γ - 1) [ρE - ½ ρ (u² + v²)]`, `c = sqrt(γ p / ρ)`. A state is
/// admissible if it is finite with `ρ > 0` and `p > 0`; `γ` must exceed 1.

#include <optional>
#include <string>

#include "cfd/fluid/compressible/conserved.hpp"
#include "cfd/fluid/compressible/primitive.hpp"

namespace cfd::fluid::compressible {

/// @brief Default ratio of specific heats (air).
inline constexpr double kDefaultGamma = 1.4;

/// @brief Check the ratio of specific heats.
/// @throws std::invalid_argument unless `gamma` is finite and greater than 1.
void validate_gamma(double gamma);

/// @brief Reason why a conserved state is inadmissible, or empty if it is admissible.
/// @param U Conserved state.
/// @param gamma Ratio of specific heats (assumed valid).
/// @return Message naming the offending quantity and the full state.
std::optional<std::string> admissibility_error(const Conserved& U, double gamma);

/// @brief True if `U` is finite with positive density and pressure.
bool is_admissible(const Conserved& U, double gamma);

/// @brief Primitive variables of an admissible conserved state.
/// @throws InadmissibleState if the state is not admissible.
Primitive to_primitive(const Conserved& U, double gamma);

/// @brief Conserved variables of a primitive state,
///        `ρE = p / (γ - 1) + ½ ρ (u² + v²)`.
/// @throws InadmissibleState if the primitive state is non-finite or has
///         non-positive density or pressure.
Conserved to_conserved(const Primitive& W, double gamma);

/// @brief Speed of sound `sqrt(γ p / ρ)` of an admissible primitive state.
double sound_speed(const Primitive& W, double gamma);

}  // namespace cfd::fluid::compressible
