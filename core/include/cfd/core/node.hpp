#pragma once
/// @file
/// @brief Node entity.

#include "cfd/core/types.hpp"

namespace cfd {

class ModelPart;

/// @brief Mesh vertex: an ID and 2D coordinates.
///
/// Includes grid corners and vertices created where the solid cuts grid edges.
/// Nodes carry no flow state. They are created only by
/// ModelPart::CreateNewNode and owned by the root model part; obtain them
/// through ModelPart::GetNode. Not copyable or movable, so references stay
/// bound to the stored object.
class Node {
public:
    Node(const Node&) = delete;
    Node& operator=(const Node&) = delete;
    Node(Node&&) = delete;
    Node& operator=(Node&&) = delete;
    ~Node() = default;

    /// @brief Positive ID, unique among the nodes of the root part.
    NodeId Id() const noexcept { return id_; }

    /// @brief Coordinates in physical units.
    const Vec2& Coordinates() const noexcept { return coordinates_; }

private:
    friend class ModelPart;

    /// @brief Constructed only by ModelPart, which validates the arguments.
    Node(NodeId id, const Vec2& coordinates) : id_(id), coordinates_(coordinates) {}

    NodeId id_;
    Vec2 coordinates_;
};

}  // namespace cfd
