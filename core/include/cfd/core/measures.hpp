#pragma once
/// @file
/// @brief Elementary polygon and segment measures used to compute cached
///        entity geometry. Independent of any clipping library.

#include "cfd/core/types.hpp"

namespace cfd {

/// @brief Signed area of a polygon by the shoelace formula.
/// @param polygon Vertices in order, without a repeated end vertex.
/// @return Area, positive for counterclockwise order, negative for clockwise,
///         and 0 for fewer than three vertices or a degenerate polygon.
/// @note Computed relative to the first vertex for accuracy far from the origin.
double signed_area(const Polygon& polygon);

/// @brief Area centroid of a simple polygon.
/// @param polygon Vertices in either orientation, without a repeated end vertex.
/// @return Centroid coordinates.
/// @throws std::invalid_argument for fewer than three vertices or zero area.
Vec2 polygon_centroid(const Polygon& polygon);

/// @brief Cached measures of a directed segment `a -> b`.
struct SegmentMeasures {
    double length;  ///< Euclidean length, > 0.
    Vec2 centroid;  ///< Midpoint.
    Vec2 normal;    ///< Unit right-hand normal `(dy, -dx) / length`. For an edge
                    ///< of a counterclockwise polygon it points outward.
};

/// @brief Length, midpoint and right-hand unit normal of the segment `a -> b`.
/// @throws std::invalid_argument for a zero-length or non-finite segment.
SegmentMeasures segment_measures(const Vec2& a, const Vec2& b);

}  // namespace cfd
