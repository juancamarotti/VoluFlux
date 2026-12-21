#pragma once
/// @file
/// @brief Checked geometry of the two-point operators of the pressure projection.

#include <cstddef>
#include <limits>
#include <vector>

#include "cfd/core/cell_faces.hpp"
#include "cfd/core/model_part.hpp"
#include "cfd/core/types.hpp"

namespace cfd::fluid::incompressible {

/// @brief Dense geometry of one face, in `FaceIds()` order.
struct ProjectionFace {
    static constexpr std::size_t kNone = std::numeric_limits<std::size_t>::max();  ///< No neighbour.
    std::size_t owner;      ///< Dense index of the owner cell.
    std::size_t neighbour;  ///< Dense index of the neighbour, or kNone on a boundary.
    double length;          ///< Face length A_f.
    Vec2 normal;            ///< Unit normal out of the owner.
    Vec2 from_owner;        ///< Face centroid minus owner centroid.
    Vec2 from_neighbour;    ///< Face centroid minus neighbour centroid (internal faces).
    /// Internal: projected centre distance d_f = (x_N − x_O)·n. Boundary:
    /// projected distance from the owner centroid to the face, (x_f − x_O)·n, or,
    /// where that is below `min_cosine`·|x_f − x_O| (non-convex cut cells at sharp
    /// solid corners), the distance from the owner centroid to the face segment.
    double distance;
};

/// @brief Geometry of the two-point gradient `(p_N − p_O)/d_f` on every face
///        of a root model part, checked once.
///
/// A two-point gradient is the derivative along the line joining the two
/// centroids. It equals the normal derivative only if that line is parallel to
/// the face normal; the cosine of the angle between them,
/// `d_f / |x_N − x_O|`, measures the non-orthogonality. Regular Cartesian
/// cells are orthogonal; cut and merged cells are not, and the normal gradient
/// gains an error proportional to the tangential variation (not corrected).
/// Faces whose cosine is below `min_cosine`, or whose projected distance is
/// not positive, are rejected with an exception rather than ignored.
///
/// Connected fluid regions (cells linked by internal faces) are found here;
/// the pressure is defined up to a constant in each of them.
class ProjectionGeometry {
public:
    /// @brief Check and store the geometry of `fluid`.
    /// @param fluid Root model part with frozen topology.
    /// @param min_cosine Smallest accepted cosine between the centroid line and
    ///        the face normal, in (0, 1].
    /// @throws std::invalid_argument for a non-root or unfrozen part, a
    ///         `min_cosine` outside (0, 1], a non-positive projected distance or
    ///         a cosine below `min_cosine` (the message names the face and cells).
    explicit ProjectionGeometry(const ModelPart& fluid, double min_cosine = 0.1);

    /// @brief Number of cells.
    std::size_t CellCount() const noexcept { return areas_.size(); }
    /// @brief Cell areas in `CellIds()` order.
    const std::vector<double>& Areas() const noexcept { return areas_; }
    /// @brief Faces in `FaceIds()` order.
    const std::vector<ProjectionFace>& Faces() const noexcept { return faces_; }
    /// @brief Faces of every cell (dense indices into Faces()).
    const CellFaces& FacesOfCells() const noexcept { return cell_faces_; }
    /// @brief Dense indices of the boundary faces, increasing.
    const std::vector<std::size_t>& BoundaryFaces() const noexcept { return boundary_faces_; }
    /// @brief Region (0, 1, ...) of each cell in `CellIds()` order.
    const std::vector<std::size_t>& Region() const noexcept { return region_; }
    /// @brief Number of connected fluid regions.
    std::size_t RegionCount() const noexcept { return region_count_; }
    /// @brief Smallest cosine between centroid line and normal over internal faces.
    double MinCosine() const noexcept { return min_cosine_found_; }
    /// @brief Number of boundary faces whose distance is the distance to the face
    ///        segment instead of the projected distance (see ProjectionFace::distance).
    std::size_t SegmentDistanceFaces() const noexcept { return segment_distance_faces_; }
    /// @brief Model part the geometry belongs to.
    const ModelPart& Part() const noexcept { return *part_; }

private:
    const ModelPart* part_;
    std::vector<double> areas_;
    std::vector<ProjectionFace> faces_;
    CellFaces cell_faces_;
    std::vector<std::size_t> boundary_faces_;
    std::vector<std::size_t> region_;
    std::size_t region_count_ = 0;
    double min_cosine_found_ = 1.0;
    std::size_t segment_distance_faces_ = 0;  ///< See SegmentDistanceFaces().
};

}  // namespace cfd::fluid::incompressible
