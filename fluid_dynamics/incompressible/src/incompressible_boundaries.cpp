#include "cfd/fluid/incompressible/incompressible_boundaries.hpp"

#include <cmath>
#include <stdexcept>
#include <utility>

namespace cfd::fluid::incompressible {
namespace {

void require_finite(const std::string& tag, const Vec2& v) {
    if (!std::isfinite(v[0]) || !std::isfinite(v[1]))
        throw std::invalid_argument("IncompressibleBoundaries: velocity of '" + tag + "' is not finite");
}

}  // namespace

IncompressibleBoundaries::IncompressibleBoundaries(const WallVelocities& walls) {
    for (const auto& [tag, velocity] : walls.All()) SetWall(tag, velocity);
}

void IncompressibleBoundaries::SetWall(const std::string& tag, const Vec2& velocity) {
    require_finite(tag, velocity);
    boundaries_[tag] = {Kind::Wall, velocity, 0.0, {}};
}

void IncompressibleBoundaries::SetWall(const std::string& tag, Profile profile) {
    if (!profile) throw std::invalid_argument("IncompressibleBoundaries: empty velocity profile for '" + tag + "'");
    boundaries_[tag] = {Kind::Wall, {0.0, 0.0}, 0.0, std::move(profile)};
}

void IncompressibleBoundaries::SetInflow(const std::string& tag, const Vec2& velocity) {
    require_finite(tag, velocity);
    boundaries_[tag] = {Kind::Inflow, velocity, 0.0, {}};
}

void IncompressibleBoundaries::SetInflow(const std::string& tag, Profile profile) {
    if (!profile) throw std::invalid_argument("IncompressibleBoundaries: empty velocity profile for '" + tag + "'");
    boundaries_[tag] = {Kind::Inflow, {0.0, 0.0}, 0.0, std::move(profile)};
}

void IncompressibleBoundaries::SetOutflow(const std::string& tag, double pressure) {
    if (!std::isfinite(pressure))
        throw std::invalid_argument("IncompressibleBoundaries: pressure of '" + tag + "' is not finite");
    boundaries_[tag] = {Kind::Outflow, {0.0, 0.0}, pressure, {}};
}

const IncompressibleBoundaries::Boundary& IncompressibleBoundaries::Get(const std::string& tag) const {
    const auto it = boundaries_.find(tag);
    if (it == boundaries_.end())
        throw std::out_of_range("IncompressibleBoundaries: no boundary condition for tag '" + tag + "'");
    return it->second;
}

}  // namespace cfd::fluid::incompressible
