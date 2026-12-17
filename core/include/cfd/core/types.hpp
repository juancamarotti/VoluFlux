#pragma once
/// @file
/// @brief Basic identifier and vector types shared by all modules, plus small
///        2D vector helpers.

#include <array>
#include <cmath>
#include <cstdint>
#include <vector>

/// @brief Root namespace of the CFD playground.
namespace cfd {

/// @brief Identifier of any entity. IDs are positive and unique per entity kind
///        within one root model part; they need not be contiguous.
using EntityId = std::uint64_t;
using NodeId = EntityId;       ///< Identifier of a Node.
using CellId = EntityId;       ///< Identifier of a Cell.
using FaceId = EntityId;       ///< Identifier of a Face.
using ConditionId = EntityId;  ///< Identifier of a Condition.

/// @brief 2D point or vector, `{x, y}`.
using Vec2 = std::array<double, 2>;

/// @brief Polygon as an ordered vertex list without a repeated end vertex.
using Polygon = std::vector<Vec2>;

// std::array has no arithmetic operators, and operators declared in cfd would
// not be found by ADL for it, so the helpers are named functions.

/// @brief Component-wise sum `a + b`.
inline Vec2 add(const Vec2& a, const Vec2& b) noexcept { return {a[0] + b[0], a[1] + b[1]}; }

/// @brief Component-wise difference `a - b`.
inline Vec2 sub(const Vec2& a, const Vec2& b) noexcept { return {a[0] - b[0], a[1] - b[1]}; }

/// @brief Scalar multiple `s * a`.
inline Vec2 scale(const Vec2& a, double s) noexcept { return {a[0] * s, a[1] * s}; }

/// @brief Dot product `a · b`.
inline double dot(const Vec2& a, const Vec2& b) noexcept { return a[0] * b[0] + a[1] * b[1]; }

/// @brief Scalar 2D cross product `a_x b_y - a_y b_x`; positive when `b` is
///        counterclockwise from `a`.
inline double cross(const Vec2& a, const Vec2& b) noexcept { return a[0] * b[1] - a[1] * b[0]; }

/// @brief Euclidean length `|a|`, computed without intermediate overflow.
inline double norm(const Vec2& a) noexcept { return std::hypot(a[0], a[1]); }

}  // namespace cfd
