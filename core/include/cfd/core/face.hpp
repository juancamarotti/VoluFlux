#pragma once
/// @file
/// @brief Face entity and its kind.

#include <array>
#include <optional>

#include "cfd/core/types.hpp"

namespace cfd {

class ModelPart;

/// @brief Classification of a face.
enum class FaceKind {
    Internal,       ///< Open interval shared by two fluid cells; has a neighbour.
    OuterBoundary,  ///< On the outer domain boundary; has one Condition.
    EmbeddedWall,   ///< Segment of the solid boundary; has one Condition.
};

/// @brief Straight face between two nodes.
///
/// The endpoints are ordered so that the right-hand normal points out of the
/// owner cell (into the neighbour for internal faces, into the solid for
/// embedded walls). Length, centroid and normal are computed from the node
/// coordinates. Only internal faces have a neighbour. Created only by
/// ModelPart::CreateNewFace and owned by the root model part. Not copyable or
/// movable.
class Face {
public:
    Face(const Face&) = delete;
    Face& operator=(const Face&) = delete;
    Face(Face&&) = delete;
    Face& operator=(Face&&) = delete;
    ~Face() = default;

    /// @brief Positive ID, unique among the faces of the root part.
    FaceId Id() const noexcept { return id_; }

    /// @brief Internal, outer boundary or embedded wall.
    FaceKind Kind() const noexcept { return kind_; }

    /// @brief Endpoint node IDs, ordered so the right-hand normal leaves the owner.
    const std::array<NodeId, 2>& NodeIds() const noexcept { return node_ids_; }

    /// @brief Cell the normal points out of.
    CellId Owner() const noexcept { return owner_; }

    /// @brief Cell on the other side; present only for internal faces.
    std::optional<CellId> Neighbour() const noexcept { return neighbour_; }

    /// @brief Face length `A_f` (> 0).
    double Length() const noexcept { return length_; }

    /// @brief Midpoint of the face.
    const Vec2& Centroid() const noexcept { return centroid_; }

    /// @brief Unit normal pointing out of the owner. Use its negative for the
    ///        neighbour.
    const Vec2& Normal() const noexcept { return normal_; }

private:
    friend class ModelPart;

    /// @brief Constructed only by ModelPart, which validates the references and
    ///        computes the measures.
    Face(FaceId id, FaceKind kind, std::array<NodeId, 2> node_ids, CellId owner, std::optional<CellId> neighbour,
         double length, const Vec2& centroid, const Vec2& normal)
        : id_(id), kind_(kind), node_ids_(node_ids), owner_(owner), neighbour_(neighbour), length_(length),
          centroid_(centroid), normal_(normal) {}

    FaceId id_;
    FaceKind kind_;
    std::array<NodeId, 2> node_ids_;
    CellId owner_;
    std::optional<CellId> neighbour_;
    double length_;
    Vec2 centroid_, normal_;
};

}  // namespace cfd
