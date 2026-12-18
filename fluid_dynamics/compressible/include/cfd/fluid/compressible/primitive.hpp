#pragma once
/// @file
/// @brief Primitive state of the compressible Euler equations.

namespace cfd::fluid::compressible {

/// @brief Primitive variables: density, velocity components and pressure.
///        Derived from a Conserved state by to_primitive().
struct Primitive {
    double rho;  ///< Density ρ (> 0 when admissible).
    double u;    ///< x velocity.
    double v;    ///< y velocity.
    double p;    ///< Pressure (> 0 when admissible).
};

}  // namespace cfd::fluid::compressible
