#pragma once
/// @file
/// @brief Scalar run diagnostics.

#include "cfd/core/model_part.hpp"
#include "cfd/fluid/compressible/fluid_solution.hpp"
#include "cfd/fluid/compressible/wall_pressure_model.hpp"

namespace cfd::io {

/// @brief Global quantities monitored during a run.
struct Diagnostics {
    double min_density;   ///< Smallest cell density.
    double min_pressure;  ///< Smallest cell pressure.
    double total_mass;    ///< Σ V_i ρ_i.
    double force_x;       ///< x force of the gas on the solid, Σ_walls p* n_x A.
    double force_y;       ///< y force of the gas on the solid, Σ_walls p* n_y A.
};

/// @brief Diagnostics of an admissible solution.
///
/// The force sums the slip-wall pressure p* (the pressure the wall flux
/// applies) times the wall normal, which points into the solid, over every
/// embedded-wall face, from the cell-average state with the `wall` model.
/// With constant reconstruction it is exactly the momentum the solver removes
/// from the gas; with linear reconstruction the solver uses face values, so
/// the two differ by the reconstruction error.
/// @throws fluid::compressible::InadmissibleState if a state, or a wall pressure, is
///         inadmissible.
Diagnostics compute_diagnostics(const ModelPart& fluid, const fluid::compressible::FluidSolution& solution, double gamma,
                                fluid::compressible::WallPressureModel wall = fluid::compressible::WallPressureModel::Reflected);

}  // namespace cfd::io
