#pragma once
/// @file
/// @brief Distance from every cell to the nearest wall.

#include <span>
#include <vector>

#include "cfd/core/model_part.hpp"

namespace cfd::fluid::incompressible {

/// @brief Distance from each cell centroid to the nearest point of the given faces.
/// @param fluid Model part.
/// @param walls Dense indices (in `fluid.FaceIds()` order) of the wall faces.
/// @return One value per cell in `fluid.CellIds()` order; +infinity without walls.
std::vector<double> wall_distances(const ModelPart& fluid, std::span<const std::size_t> walls);

}  // namespace cfd::fluid::incompressible
