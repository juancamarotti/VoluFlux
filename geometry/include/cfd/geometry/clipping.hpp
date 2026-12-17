#pragma once
/// @file
/// @brief Polygon Boolean operations (backed by Boost.Geometry).

#include <vector>

#include "cfd/core/types.hpp"
#include "cfd/geometry/polygon_with_holes.hpp"

namespace cfd::geometry {

/// @brief Region of `subject` not covered by `clip`, i.e. `subject \ clip`.
/// @param subject Simple polygon, either orientation.
/// @param clip Simple polygon, either orientation.
/// @return Zero or more disjoint pieces (outer ring counterclockwise, holes
///         clockwise). Zero pieces means `subject` lies inside `clip`.
/// @throws std::runtime_error if the Boolean operation fails.
std::vector<PolygonWithHoles> subtract(const Polygon& subject, const Polygon& clip);

}  // namespace cfd::geometry
