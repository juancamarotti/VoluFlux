#pragma once
/// @file
/// @brief Cell entity and its kind.

#include <array>
#include <cstddef>
#include <utility>
#include <vector>

#include "cfd/core/types.hpp"

namespace cfd {

class ModelPart;

/// @brief Classification of a fluid cell.
enum class CellKind {
    Regular,  ///< Full background square with no embedded wall.
    Cut,      ///< Cut by the solid, or bounded by an embedded wall on a grid edge.
};

/// @brief Fluid control volume: the fluid part of one background grid square.
///
/// Stores the counterclockwise polygon of node IDs, the incident face IDs, and
/// the fluid area and centroid computed from the node coordinates. Created only
/// by ModelPart::CreateNewCell and owned by the root model part. Face IDs are
/// attached by ModelPart::CreateNewFace. Not copyable or movable.
class Cell {
public:
    Cell(const Cell&) = delete;
    Cell& operator=(const Cell&) = delete;
    Cell(Cell&&) = delete;
    Cell& operator=(Cell&&) = delete;
    ~Cell() = default;

    /// @brief Positive ID, unique among the cells of the root part. Never use
    ///        it as a vector index; see CellField.
    CellId Id() const noexcept { return id_; }

    /// @brief Regular or cut.
    CellKind Kind() const noexcept { return kind_; }

    /// @brief Background grid index `{i, j}` of the square this cell lies in.
    const std::array<std::size_t, 2>& GridIndex() const noexcept { return grid_index_; }

    /// @brief Polygon vertices as node IDs, counterclockwise, no repeated end.
    const std::vector<NodeId>& NodeIds() const noexcept { return node_ids_; }

    /// @brief IDs of all incident faces (internal, outer and embedded-wall), in
    ///        creation order.
    const std::vector<FaceId>& FaceIds() const noexcept { return face_ids_; }

    /// @brief Fluid area `V_i` (> 0).
    double Area() const noexcept { return area_; }

    /// @brief Centroid of the fluid polygon.
    const Vec2& Centroid() const noexcept { return centroid_; }

private:
    friend class ModelPart;

    /// @brief Constructed only by ModelPart, which validates the polygon and
    ///        computes area and centroid from the node coordinates.
    Cell(CellId id, std::array<std::size_t, 2> grid_index, CellKind kind, std::vector<NodeId> node_ids,
         double area, const Vec2& centroid)
        : id_(id), grid_index_(grid_index), kind_(kind), node_ids_(std::move(node_ids)), area_(area),
          centroid_(centroid) {}

    CellId id_;
    std::array<std::size_t, 2> grid_index_;
    CellKind kind_;
    std::vector<NodeId> node_ids_;
    std::vector<FaceId> face_ids_;
    double area_;
    Vec2 centroid_;
};

}  // namespace cfd
