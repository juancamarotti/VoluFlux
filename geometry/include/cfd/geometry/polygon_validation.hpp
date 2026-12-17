#pragma once
/// @file
/// @brief Validation and orientation of simple polygons.

#include "cfd/core/types.hpp"

namespace cfd::geometry {

/// @brief Check that a polygon is simple and usable as a solid boundary.
///
/// Edge `k` runs from vertex `k` to vertex `k + 1` (cyclically). Checks, in
/// order: at least three vertices; finite coordinates; no coincident
/// consecutive vertices (the end vertex must not repeat the first); non-zero
/// area; adjacent edges do not fold back onto each other; non-adjacent edges
/// do not intersect or touch. Either orientation is accepted.
/// @throws std::invalid_argument naming the offending vertices or edges.
void validate_simple_polygon(const Polygon& polygon);

/// @brief The same polygon with counterclockwise vertex order.
/// @return `polygon` unchanged if its signed area is positive, else reversed.
Polygon to_counterclockwise(Polygon polygon);

}  // namespace cfd::geometry
