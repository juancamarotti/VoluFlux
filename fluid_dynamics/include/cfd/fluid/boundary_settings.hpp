#pragma once
/// @file
/// @brief Mapping from condition tags to boundary types.

#include <map>
#include <string>

#include "cfd/fluid/boundary_type.hpp"

namespace cfd::fluid {

/// @brief Boundary type per condition tag (e.g. `left`, `top`).
///
/// The embedded-wall tag `solid_wall` is preset to BoundaryType::SlipWall and
/// cannot be changed in this release. Every other tag used by the mesh must be
/// set before constructing a CompressibleEulerSolver.
class BoundarySettings {
public:
    /// @brief Settings with only `solid_wall` -> SlipWall.
    BoundarySettings();

    /// @brief Type configured for `tag`.
    /// @throws std::out_of_range if the tag has no type.
    BoundaryType Get(const std::string& tag) const;

    /// @brief Configure `tag`.
    /// @throws std::invalid_argument for an empty tag or for `solid_wall` with
    ///         a type other than SlipWall.
    void Set(const std::string& tag, BoundaryType type);

    /// @brief True if `tag` has a type.
    bool Has(const std::string& tag) const;

private:
    std::map<std::string, BoundaryType> types_;  ///< Tag -> type.
};

}  // namespace cfd::fluid
