#pragma once
/// @file
/// @brief Hierarchical model part that owns or selects mesh entities.

#include <array>
#include <cstddef>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <unordered_set>
#include <vector>

#include "cfd/core/cell.hpp"
#include "cfd/core/condition.hpp"
#include "cfd/core/face.hpp"
#include "cfd/core/node.hpp"
#include "cfd/core/types.hpp"

namespace cfd {

/// @brief Hierarchical container of mesh entities.
///
/// A **root** part (created by Model::CreateModelPart) owns its nodes, cells,
/// faces and conditions. A **submodel part** selects existing root entities by
/// ID and may contain further subparts. One entity can belong to several
/// overlapping subparts without being copied; every accessor returns a
/// reference to the single root-owned object.
///
/// Lifecycle:
/// 1. Create entities on the root with the `CreateNew*` functions.
/// 2. Call FreezeTopology(). It checks that every outer and embedded face has a
///    condition. Creation is refused afterwards.
/// 3. Populate subparts with the `Add*` functions.
///
/// Errors are reported as exceptions:
/// - `std::invalid_argument`: invalid input (duplicate or zero ID, bad geometry);
/// - `std::out_of_range`: unknown ID, or an entity that is not a member;
/// - `std::logic_error`: operation in the wrong state (for example creation on a
///   subpart or after freezing).
///
/// Model parts cannot be copied or moved, so their addresses stay stable.
class ModelPart {
public:
    ModelPart(const ModelPart&) = delete;
    ModelPart& operator=(const ModelPart&) = delete;
    ModelPart(ModelPart&&) = delete;
    ModelPart& operator=(ModelPart&&) = delete;
    ~ModelPart();

    /// @name Hierarchy
    /// @{

    /// @brief Local name, without the parent path.
    const std::string& Name() const noexcept { return name_; }

    /// @brief Dotted path from the root, e.g. `"Fluid.SolidWall"`.
    std::string FullName() const;

    /// @brief True for a root part, which owns the entities.
    bool IsRoot() const noexcept { return parent_ == nullptr; }

    /// @brief The root this part belongs to (itself for a root).
    ModelPart& GetRootModelPart() noexcept;
    /// @copydoc GetRootModelPart()
    const ModelPart& GetRootModelPart() const noexcept;

    /// @brief Create a direct child part.
    /// @param name Non-empty, without `'.'`, unique among the children.
    /// @return The new, empty subpart.
    /// @throws std::invalid_argument for an invalid or duplicate name.
    ModelPart& CreateSubModelPart(const std::string& name);

    /// @brief Direct child by local name.
    /// @throws std::out_of_range if there is no such child.
    ModelPart& GetSubModelPart(const std::string& name);
    /// @copydoc GetSubModelPart(const std::string&)
    const ModelPart& GetSubModelPart(const std::string& name) const;

    /// @brief True if a direct child with this name exists.
    bool HasSubModelPart(const std::string& name) const;

    /// @}
    /// @name Entity creation (root only, before FreezeTopology())
    /// All references are validated before storage is modified, so a failed
    /// call leaves the part unchanged.
    /// @{

    /// @brief Create a node.
    /// @param id Positive ID not yet used by a node of this root.
    /// @param coordinates Finite coordinates.
    /// @throws std::invalid_argument for a zero, duplicate ID or non-finite coordinates.
    /// @throws std::logic_error on a subpart or after freezing.
    Node& CreateNewNode(NodeId id, const Vec2& coordinates);

    /// @brief Create a cell from existing nodes; area and centroid are computed.
    /// @param id Positive ID not yet used by a cell of this root.
    /// @param grid_index Background grid index `{i, j}`.
    /// @param kind Regular or cut.
    /// @param polygon At least three distinct node IDs in counterclockwise order.
    /// @throws std::invalid_argument for a bad ID, repeated node, or a polygon
    ///         that is clockwise or has zero area.
    /// @throws std::out_of_range for an unknown node.
    /// @throws std::logic_error on a subpart or after freezing.
    Cell& CreateNewCell(CellId id, std::array<std::size_t, 2> grid_index, CellKind kind,
                        const std::vector<NodeId>& polygon);

    /// @brief Create a face and attach its ID to the owner (and neighbour) cell.
    ///
    /// Length, centroid and the right-hand normal of `nodes[0] -> nodes[1]` are
    /// computed; the caller orders the nodes so this normal leaves the owner.
    /// @param id Positive ID not yet used by a face of this root.
    /// @param owner Existing cell the normal points out of.
    /// @param neighbour Required for FaceKind::Internal (distinct from the
    ///        owner); must be empty otherwise.
    /// @param kind Internal, outer boundary or embedded wall.
    /// @param nodes Two distinct existing nodes at distinct positions.
    /// @throws std::invalid_argument for a bad ID, a neighbour rule violation or
    ///         a degenerate segment.
    /// @throws std::out_of_range for an unknown cell or node.
    /// @throws std::logic_error on a subpart or after freezing.
    Face& CreateNewFace(FaceId id, CellId owner, std::optional<CellId> neighbour, FaceKind kind,
                        std::array<NodeId, 2> nodes);

    /// @brief Create the condition of a boundary face.
    /// @param id Positive ID not yet used by a condition of this root.
    /// @param face Existing outer-boundary or embedded-wall face without a condition.
    /// @param tag Non-empty boundary tag, e.g. `"left"` or `"solid_wall"`.
    /// @throws std::invalid_argument for a bad ID, an internal face, a face that
    ///         already has a condition, or an empty tag.
    /// @throws std::out_of_range for an unknown face.
    /// @throws std::logic_error on a subpart or after freezing.
    Condition& CreateNewCondition(ConditionId id, FaceId face, const std::string& tag);

    /// @brief Finish mesh construction. Idempotent.
    /// @throws std::logic_error if called on a subpart, or if an outer or
    ///         embedded face has no condition (the root stays unfrozen).
    void FreezeTopology();

    /// @brief True once the root topology has been frozen.
    bool IsTopologyFrozen() const noexcept;

    /// @}
    /// @name Access (checks membership of this part)
    /// @{

    /// @brief Node by ID. @throws std::out_of_range if not a member.
    const Node& GetNode(NodeId id) const;
    /// @brief Cell by ID. @throws std::out_of_range if not a member.
    const Cell& GetCell(CellId id) const;
    /// @brief Face by ID. @throws std::out_of_range if not a member.
    const Face& GetFace(FaceId id) const;
    /// @brief Condition by ID. @throws std::out_of_range if not a member.
    const Condition& GetCondition(ConditionId id) const;

    /// @brief The condition attached to a boundary face.
    /// @throws std::out_of_range if the face is unknown, has no condition
    ///         (internal face), or its condition is not a member of this part.
    const Condition& GetConditionForFace(FaceId id) const;

    /// @brief True if the node is a member of this part.
    bool HasNode(NodeId id) const { return nodes_.Contains(id); }
    /// @brief True if the cell is a member of this part.
    bool HasCell(CellId id) const { return cells_.Contains(id); }
    /// @brief True if the face is a member of this part.
    bool HasFace(FaceId id) const { return faces_.Contains(id); }
    /// @brief True if the condition is a member of this part.
    bool HasCondition(ConditionId id) const { return conditions_.Contains(id); }

    /// @}
    /// @name Membership (requires frozen topology)
    /// Adding is idempotent and propagates to all ancestor parts. Closure rules:
    /// a cell brings its faces and nodes, a face its nodes, a condition its face
    /// and nodes. Adjacent cells are never added.
    /// @{

    /// @brief Add an existing root node.
    /// @throws std::out_of_range for an unknown ID; std::logic_error before freezing.
    void AddNode(NodeId id);
    /// @brief Add an existing root cell with its faces and nodes.
    /// @throws std::out_of_range for an unknown ID; std::logic_error before freezing.
    void AddCell(CellId id);
    /// @brief Add an existing root face with its nodes.
    /// @throws std::out_of_range for an unknown ID; std::logic_error before freezing.
    void AddFace(FaceId id);
    /// @brief Add an existing root condition with its face and nodes.
    /// @throws std::out_of_range for an unknown ID; std::logic_error before freezing.
    void AddCondition(ConditionId id);

    /// @}
    /// @name ID lists (insertion order; creation order on the root)
    /// @{

    /// @brief IDs of the member nodes.
    const std::vector<NodeId>& NodeIds() const noexcept { return nodes_.order; }
    /// @brief IDs of the member cells.
    const std::vector<CellId>& CellIds() const noexcept { return cells_.order; }
    /// @brief IDs of the member faces.
    const std::vector<FaceId>& FaceIds() const noexcept { return faces_.order; }
    /// @brief IDs of the member conditions.
    const std::vector<ConditionId>& ConditionIds() const noexcept { return conditions_.order; }

    /// @}

private:
    friend class Model;
    struct RootStorage;  ///< Entity storage owned by the root (see model_part.cpp).

    /// @brief Ordered set of member IDs: insertion order plus O(1) lookup.
    struct IdSet {
        std::vector<EntityId> order;          ///< IDs in insertion order.
        std::unordered_set<EntityId> lookup;  ///< Same IDs, for membership tests.

        /// @brief Insert `id` if absent. @return true if it was inserted.
        bool Insert(EntityId id) {
            if (!lookup.insert(id).second) return false;
            order.push_back(id);
            return true;
        }
        /// @brief True if `id` is present.
        bool Contains(EntityId id) const { return lookup.count(id) != 0; }
    };

    /// @brief Create a root (`parent == nullptr`) or a child of `parent`.
    /// @throws std::invalid_argument if the name is empty or contains `'.'`.
    ModelPart(const std::string& name, ModelPart* parent);

    /// @brief Throw unless this is an unfrozen root. `what` names the entity kind.
    void RequireCreatable(const char* what) const;
    /// @brief Throw unless the root topology is frozen. `what` names the entity kind.
    void RequireAddable(const char* what) const;
    /// @brief Throw std::out_of_range for a non-member entity.
    [[noreturn]] void ThrowNotMember(const char* kind, EntityId id) const;

    std::unique_ptr<RootStorage> owned_storage_;  ///< Set on the root only.
    RootStorage* storage_;                        ///< Root storage (non-owning).
    ModelPart* parent_;                           ///< Null for the root.
    std::string name_;                            ///< Local name.
    std::map<std::string, std::unique_ptr<ModelPart>> children_;  ///< Direct subparts.
    IdSet nodes_, cells_, faces_, conditions_;    ///< Members of this part.
};

}  // namespace cfd
