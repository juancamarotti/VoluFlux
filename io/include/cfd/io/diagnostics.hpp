#pragma once
/// @file
/// @brief Scalar run diagnostics.

#include "cfd/core/model_part.hpp"
#include "cfd/fluid/fluid_solution.hpp"

namespace cfd::io {

/// @brief Global quantities monitored during a run.
struct Diagnostics {
    double min_density;   ///< Smallest cell density.
    double min_pressure;  ///< Smallest cell pressure.
    double total_mass;    ///< Σ V_i ρ_i.
};

/// @brief Diagnostics of an admissible solution.
/// @throws fluid::InadmissibleState if a state is inadmissible.
Diagnostics compute_diagnostics(const ModelPart& fluid, const fluid::FluidSolution& solution, double gamma);

}  // namespace cfd::io
