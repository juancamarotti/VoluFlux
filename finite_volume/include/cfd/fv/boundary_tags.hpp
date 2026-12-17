#pragma once
/// @file
/// @brief Condition tags created by the cut-cell builder.

#include <string_view>

/// @brief Cartesian cut-cell finite-volume mesh and geometry.
namespace cfd::fv {

/// @brief Tags of the conditions on outer-boundary and embedded-wall faces.
namespace tags {
inline constexpr std::string_view kLeft = "left";             ///< Outer side x = x_min.
inline constexpr std::string_view kRight = "right";           ///< Outer side x = x_max.
inline constexpr std::string_view kBottom = "bottom";         ///< Outer side y = y_min.
inline constexpr std::string_view kTop = "top";               ///< Outer side y = y_max.
inline constexpr std::string_view kSolidWall = "solid_wall";  ///< Embedded solid boundary.
}  // namespace tags

}  // namespace cfd::fv
