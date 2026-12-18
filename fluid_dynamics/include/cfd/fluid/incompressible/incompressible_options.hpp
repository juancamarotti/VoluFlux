#pragma once
/// @file
/// @brief Physical and numerical parameters of IncompressibleSolver.

#include <cstddef>

namespace cfd::fluid::incompressible {

/// @brief Physical and numerical parameters of IncompressibleSolver.
struct IncompressibleOptions {
    double density = 1.0;                  ///< ρ (> 0).
    double viscosity = 0.01;               ///< Kinematic viscosity ν (≥ 0).
    double pressure_tolerance = 1e-10;     ///< Relative residual of the pressure solve.
    std::size_t max_pressure_iterations = 0;  ///< Conjugate-gradient limit (0: 2 × cells + 100).
    double min_cosine = 0.1;               ///< Geometry check, see ProjectionGeometry.
    /// Mass check after each step: every cell's net flux |Σ_f A_f q_f| must be
    /// at most this times the largest cell flux magnitude Σ_f A_f |q_f|.
    double mass_tolerance = 1e-8;
};

}  // namespace cfd::fluid::incompressible
