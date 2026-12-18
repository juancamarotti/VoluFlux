#pragma once
/// @file
/// @brief Velocities of the no-slip walls, by condition tag.

#include <map>
#include <string>

#include "cfd/core/types.hpp"

namespace cfd::fluid::incompressible {

/// @brief Velocity of every wall, keyed by the condition tag of its faces
///        (`left`, `right`, `bottom`, `top`, `solid_wall`).
///
/// Every boundary of the incompressible solver is an impermeable no-slip wall;
/// the wall velocity must be tangential (checked by ProjectionGeometry against
/// the face normals). A moving lid is a side with a non-zero tangential
/// velocity; embedded solid walls must be stationary.
class WallVelocities {
public:
    /// @brief Set the velocity of the walls tagged `tag`.
    /// @throws std::invalid_argument for a non-finite velocity.
    void Set(const std::string& tag, const Vec2& velocity);

    /// @brief True if `tag` has a velocity.
    bool Has(const std::string& tag) const { return velocities_.count(tag) != 0; }

    /// @brief Velocity of the walls tagged `tag`.
    /// @throws std::out_of_range if `tag` has none.
    const Vec2& Get(const std::string& tag) const;

private:
    std::map<std::string, Vec2> velocities_;  ///< Tag -> wall velocity.
};

}  // namespace cfd::fluid::incompressible
