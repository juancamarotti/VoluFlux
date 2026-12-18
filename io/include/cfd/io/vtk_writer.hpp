#pragma once
/// @file
/// @brief VTK XML output for ParaView.

#include <filesystem>
#include <string>
#include <utility>
#include <vector>

#include "cfd/core/model_part.hpp"
#include "cfd/fluid/compressible/fluid_solution.hpp"

namespace cfd::io {

/// @brief Write one `.vtu` snapshot (ASCII VTK XML unstructured grid).
///
/// One polygon per fluid cell, using the clipped fluid polygon; points have a
/// zero z coordinate. Cell data: `density`, `velocity` (3 components, z = 0),
/// `pressure`, `total_energy_density` (ρE), `fluid_fraction` κ = V / `square_area`,
/// `cell_id` and `cell_kind` (0 regular, 1 cut).
/// @param file Output path; parent directories must exist.
/// @param fluid Root model part of the solution.
/// @param solution Admissible solution bound to `fluid`.
/// @param gamma Ratio of specific heats.
/// @param square_area Background square area `dx · dy`, for κ.
/// @throws std::runtime_error if the file cannot be written.
/// @throws fluid::compressible::InadmissibleState if a state is inadmissible.
void write_vtu(const std::filesystem::path& file, const ModelPart& fluid, const fluid::compressible::FluidSolution& solution,
               double gamma, double square_area);

/// @brief Write a `.pvd` time collection referencing `.vtu` snapshots.
/// @param file Output path.
/// @param snapshots `(time, file name relative to the .pvd)` in time order.
/// @throws std::runtime_error if the file cannot be written.
void write_pvd(const std::filesystem::path& file, const std::vector<std::pair<double, std::string>>& snapshots);

}  // namespace cfd::io
