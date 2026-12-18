#pragma once
/// @file
/// @brief Builds the cut-cell fluid mesh of a Cartesian grid and one solid.

#include <optional>

#include "cfd/core/model_part.hpp"
#include "cfd/core/types.hpp"
#include "cfd/fv/cartesian_grid.hpp"
#include "cfd/fv/grid_cell_map.hpp"

namespace cfd::fv {

/// @brief Creates the fluid mesh `C_i \ Ω_s` in an empty root model part.
///
/// For every background square the fluid region is computed by polygon
/// subtraction. The builder then:
/// - merges vertices closer than Tolerance() into one Node and snaps vertices
///   within Tolerance() of a grid line exactly onto it;
/// - splits each grid edge into intervals using the vertices of both adjacent
///   squares. Fluid on both sides gives an internal Face, fluid on one side
///   an embedded-wall face of that cell (aligned walls are counted once) or,
///   on the domain boundary, an outer face;
/// - turns every other fluid boundary edge into an embedded-wall face;
/// - inserts the interval end points into the cell polygons, orients every
///   face so its normal leaves the owner and creates one Condition per
///   outer/wall face (tags in boundary_tags.hpp);
/// - checks geometric closure `Σ A n = 0` and the fluid area of every cell, and
///   only then creates the entities and freezes the topology.
///
/// Cell IDs are `1 + i + nx * j`; node, face and condition IDs are assigned
/// sequentially. A cell is CellKind::Cut if it has an embedded-wall face.
///
/// Supported input: no solid, or one simple polygon. The polygon may extend
/// beyond the domain (it is clipped to it, e.g. a ramp on the bottom wall), but
/// no vertex may lie on the domain boundary.
/// Rejected with std::invalid_argument naming the square and the reason:
/// a fluid region that is disconnected, has a hole, or touches itself; more
/// than one open interval on a shared grid edge; and fluid regions whose area
/// changes noticeably when vertices are merged (unresolvable geometry). Fluid
/// pieces thinner than Tolerance() (area below `Tolerance() * (dx + dy)`) are
/// treated as round-off and dropped.
class CutCellBuilder {
public:
    /// @brief Builder for `grid` (copied).
    ///
    /// Tolerance() is `max(1e-10 * min(dx, dy), 1000 * ε * L)`, where ε is the
    /// machine epsilon and L the largest absolute domain coordinate.
    /// @param grid Background grid.
    /// @param merge_threshold Cell merging: a cut cell whose fluid fraction
    ///        (area / square area) is below this value is merged with one face
    ///        neighbour whose fraction is at least this value. 0 (default)
    ///        disables merging; typical value 0.5.
    /// @throws std::invalid_argument if the spacing is too small for the
    ///         coordinate magnitude (tolerance above `1e-6 * min(dx, dy)`), or
    ///         if merge_threshold is outside [0, 1).
    explicit CutCellBuilder(const CartesianGrid& grid, double merge_threshold = 0.0);

    /// @brief Fluid-fraction threshold below which cut cells are merged (0: off).
    double MergeThreshold() const noexcept { return merge_threshold_; }

    /// @brief Geometric tolerance used for merging and snapping vertices.
    double Tolerance() const noexcept { return tolerance_; }

    /// @brief Build the mesh in `root`, freeze its topology and return the map.
    /// @param root Empty, unfrozen root model part.
    /// @param solid Optional solid polygon, either orientation.
    ///
    /// With merging enabled, a merged cell is one polygon covering its own
    /// square and the small cells merged into it. It keeps the ID and grid
    /// index of that square; the map returns its ID for every square it
    /// covers. A small cell with no eligible neighbour, or whose union with
    /// the chosen neighbour would not be a simple polygon, stays unmerged.
    /// @throws std::invalid_argument for a non-empty or non-root part, an
    ///         invalid solid polygon, or unsupported/unresolvable geometry. The
    ///         part is left unchanged in these cases.
    GridCellMap Build(ModelPart& root, const std::optional<Polygon>& solid) const;

private:
    CartesianGrid grid_;
    double tolerance_;
    double merge_threshold_;
};

}  // namespace cfd::fv
