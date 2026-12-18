#include "cfd/fluid/compressible/boundary_settings.hpp"

#include <stdexcept>

namespace cfd::fluid::compressible {
namespace {
constexpr const char* kSolidWallTag = "solid_wall";  ///< Embedded-wall tag (see cfd::fv::tags).
}

BoundarySettings::BoundarySettings() { types_[kSolidWallTag] = BoundaryType::SlipWall; }

BoundaryType BoundarySettings::Get(const std::string& tag) const {
    const auto it = types_.find(tag);
    if (it == types_.end()) throw std::out_of_range("no boundary type configured for tag '" + tag + "'");
    return it->second;
}

void BoundarySettings::Set(const std::string& tag, BoundaryType type) {
    if (tag.empty()) throw std::invalid_argument("boundary tag must not be empty");
    if (tag == kSolidWallTag && type != BoundaryType::SlipWall)
        throw std::invalid_argument("tag 'solid_wall' only supports slip_wall in this release");
    types_[tag] = type;
}

bool BoundarySettings::Has(const std::string& tag) const { return types_.count(tag) != 0; }

}  // namespace cfd::fluid::compressible
