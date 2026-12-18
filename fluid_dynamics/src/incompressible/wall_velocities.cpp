#include "cfd/fluid/incompressible/wall_velocities.hpp"

#include <cmath>
#include <stdexcept>

namespace cfd::fluid::incompressible {

void WallVelocities::Set(const std::string& tag, const Vec2& velocity) {
    if (!std::isfinite(velocity[0]) || !std::isfinite(velocity[1]))
        throw std::invalid_argument("WallVelocities: velocity of '" + tag + "' is not finite");
    velocities_[tag] = velocity;
}

const Vec2& WallVelocities::Get(const std::string& tag) const {
    const auto it = velocities_.find(tag);
    if (it == velocities_.end()) throw std::out_of_range("WallVelocities: no wall velocity for tag '" + tag + "'");
    return it->second;
}

}  // namespace cfd::fluid::incompressible
