#pragma once
/// @file
/// @brief Boundary conditions of the incompressible solver, by condition tag.

#include <functional>
#include <map>
#include <string>

#include "cfd/core/types.hpp"
#include "cfd/fluid/incompressible/wall_velocities.hpp"

namespace cfd::fluid::incompressible {

/// @brief Boundary condition of every boundary, keyed by the condition tag of
///        its faces (`left`, `right`, `bottom`, `top`, `solid_wall`).
///
/// - **Wall**: impermeable no-slip wall moving with a tangential velocity
///   (zero for a fixed wall). No pressure condition (zero normal gradient).
/// - **Inflow**: prescribed velocity; the face flux is u·n. No pressure
///   condition.
/// - **Outflow**: prescribed pressure; the velocity leaves with zero normal
///   gradient (no viscous flux), and the face flux follows from the projection.
///
/// A fluid region without an outflow face keeps the pressure gauge (zero mean);
/// its inflow must then cancel, otherwise the projection is rejected. Embedded
/// solid walls must be stationary walls (checked by IncompressibleSolver).
class IncompressibleBoundaries {
public:
    /// @brief Kind of boundary condition.
    enum class Kind {
        Wall,    ///< No-slip wall with a tangential velocity.
        Inflow,  ///< Prescribed velocity.
        Outflow  ///< Prescribed pressure, zero-gradient velocity.
    };

    /// @brief Condition of one tag.
    /// @brief Velocity as a function of position and time.
    using Profile = std::function<Vec2(const Vec2& x, double t)>;

    /// @brief Condition of one tag.
    struct Boundary {
        Kind kind = Kind::Wall;    ///< Kind of condition.
        Vec2 velocity{0.0, 0.0};   ///< Wall or inflow velocity (when `profile` is empty).
        double pressure = 0.0;     ///< Outflow pressure.
        Profile profile;           ///< Optional wall or inflow velocity u(x, t) at face centroids.

        /// @brief Velocity at face centroid `x` and time `t`.
        Vec2 VelocityAt(const Vec2& x, double t) const { return profile ? profile(x, t) : velocity; }
    };

    /// @brief No boundaries.
    IncompressibleBoundaries() = default;
    /// @brief Walls only, with the velocities of `walls` (implicit, so code
    ///        written for walls-only runs keeps working).
    IncompressibleBoundaries(const WallVelocities& walls);  // NOLINT(google-explicit-constructor)

    /// @brief No-slip wall moving with `velocity` (must be tangential).
    /// @throws std::invalid_argument for a non-finite velocity.
    void SetWall(const std::string& tag, const Vec2& velocity);
    /// @brief No-slip wall moving with `profile(x, t)`, evaluated at the face
    ///        centroids. It must stay tangential (checked at t = 0), e.g. an
    ///        exact solution on the domain boundary.
    void SetWall(const std::string& tag, Profile profile);
    /// @brief Inflow with prescribed `velocity`.
    /// @throws std::invalid_argument for a non-finite velocity.
    void SetInflow(const std::string& tag, const Vec2& velocity);
    /// @brief Inflow with velocity `profile(x, t)`, evaluated at the face centroids.
    /// @throws std::invalid_argument for an empty profile.
    void SetInflow(const std::string& tag, Profile profile);
    /// @brief Outflow at prescribed `pressure`.
    /// @throws std::invalid_argument for a non-finite pressure.
    void SetOutflow(const std::string& tag, double pressure);

    /// @brief True if `tag` has a condition.
    bool Has(const std::string& tag) const { return boundaries_.count(tag) != 0; }
    /// @brief Condition of `tag`.
    /// @throws std::out_of_range if `tag` has none.
    const Boundary& Get(const std::string& tag) const;

private:
    std::map<std::string, Boundary> boundaries_;  ///< Tag -> condition.
};

}  // namespace cfd::fluid::incompressible
