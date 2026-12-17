#pragma once
/// @file
/// @brief Polygon with an outer boundary and optional holes.

#include <vector>

#include "cfd/core/types.hpp"

/// @brief Polygon validation and Boolean operations.
namespace cfd::geometry {

/// @brief Result piece of a polygon Boolean operation.
///
/// Rings are open (no repeated end vertex). The outer ring is counterclockwise
/// and holes are clockwise, so the piece's area is the sum of the signed ring
/// areas.
struct PolygonWithHoles {
    Polygon outer;               ///< Outer boundary, counterclockwise.
    std::vector<Polygon> holes;  ///< Interior boundaries, clockwise.
};

}  // namespace cfd::geometry
