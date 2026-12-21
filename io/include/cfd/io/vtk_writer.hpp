#pragma once
/// @file
/// @brief VTK XML output for ParaView.

#include <filesystem>
#include <span>
#include <string>
#include <utility>
#include <vector>

#include "cfd/core/model_part.hpp"
#include "cfd/fluid/compressible/fluid_solution.hpp"
#include "cfd/fluid/incompressible/incompressible_solution.hpp"
#include "cfd/fv/cartesian_grid.hpp"

namespace cfd::io {

/// @brief Write one `.vtu` snapshot (ASCII VTK XML unstructured grid).
///
/// One polygon per fluid cell, using the clipped fluid polygon; points have a
/// zero z coordinate. Cell data: `density`, `velocity` (3 components, z = 0),
/// `pressure`, `total_energy_density` (ρE), `fluid_fraction` κ (area / square area),
/// `cell_id` and `cell_kind` (0 regular, 1 cut).
/// @param file Output path; parent directories must exist.
/// @param fluid Root model part of the solution.
/// @param solution Admissible solution bound to `fluid`.
/// @param gamma Ratio of specific heats.
/// @param grid Background grid of `fluid`, for κ.
/// @throws std::runtime_error if the file cannot be written.
/// @throws fluid::compressible::InadmissibleState if a state is inadmissible.
void write_vtu(const std::filesystem::path& file, const ModelPart& fluid, const fluid::compressible::FluidSolution& solution,
               double gamma, const fv::CartesianGrid& grid);

/// @brief Write one incompressible snapshot as a VTK XML unstructured grid:
///        cell polygons with velocity, pressure, divergence (per unit area,
///        from the face velocities), fluid fraction, cell ID and cell kind.
/// @param file Output path (overwritten).
/// @param fluid Fluid model part.
/// @param solution Velocity and pressure on `fluid`.
/// @param divergence Divergence per cell, in `fluid.CellIds()` order.
/// @param grid Background grid of `fluid` (for the fluid fraction).
/// @param eddy_viscosity Per cell, in the same order; empty: not written.
/// @throws std::runtime_error if the file cannot be written.
void write_vtu(const std::filesystem::path& file, const ModelPart& fluid,
               const fluid::incompressible::IncompressibleSolution& solution, std::span<const double> divergence,
               const fv::CartesianGrid& grid, std::span<const double> eddy_viscosity = {});

/// @brief Write a `.pvd` time collection referencing `.vtu` snapshots.
/// @param file Output path.
/// @param snapshots `(time, file name relative to the .pvd)` in time order.
/// @throws std::runtime_error if the file cannot be written.
void write_pvd(const std::filesystem::path& file, const std::vector<std::pair<double, std::string>>& snapshots);

}  // namespace cfd::io
