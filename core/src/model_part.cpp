#include "cfd/core/model_part.hpp"

#include <algorithm>
#include <sstream>
#include <stdexcept>
#include <unordered_map>

#include "cfd/core/measures.hpp"

namespace cfd {

/// @brief Entity storage owned by a root model part and shared, non-owning, by
///        its subparts. Entities live behind unique_ptr so references stay valid.
struct ModelPart::RootStorage {
    std::unordered_map<NodeId, std::unique_ptr<Node>> nodes;
    std::unordered_map<CellId, std::unique_ptr<Cell>> cells;
    std::unordered_map<FaceId, std::unique_ptr<Face>> faces;
    std::unordered_map<ConditionId, std::unique_ptr<Condition>> conditions;
    std::unordered_map<FaceId, ConditionId> face_condition;  ///< Boundary face -> its condition.
    bool frozen = false;                                      ///< Set by FreezeTopology().
};

namespace {

/// @brief Throw std::invalid_argument if `id` is zero or already in `map`.
template <class Map>
void require_new_id(const Map& map, EntityId id, const char* kind, const ModelPart& root) {
    if (id == 0) throw std::invalid_argument(std::string(kind) + " id must be positive (got 0)");
    if (map.count(id))
        throw std::invalid_argument(std::string("duplicate ") + kind + " id " + std::to_string(id) +
                                    " in root model part '" + root.Name() + "'");
}

/// @brief Entity with this ID from root storage.
/// @throws std::out_of_range naming the kind and part if it does not exist.
template <class Map>
auto& require_existing(const Map& map, EntityId id, const char* kind, const ModelPart& part) {
    const auto it = map.find(id);
    if (it == map.end())
        throw std::out_of_range(std::string("unknown ") + kind + " id " + std::to_string(id) + " in root of '" +
                                part.FullName() + "'");
    return *it->second;
}

/// @brief Lower-case name of a face kind, for error messages.
const char* face_kind_name(FaceKind kind) {
    switch (kind) {
        case FaceKind::Internal: return "internal";
        case FaceKind::OuterBoundary: return "outer-boundary";
        case FaceKind::EmbeddedWall: return "embedded-wall";
    }
    return "?";
}

}  // namespace

ModelPart::ModelPart(const std::string& name, ModelPart* parent) : storage_(nullptr), parent_(parent), name_(name) {
    if (name.empty() || name.find('.') != std::string::npos)
        throw std::invalid_argument("model part name '" + name + "' must be non-empty and contain no '.'");
    if (parent_) {
        storage_ = parent_->storage_;
    } else {
        owned_storage_ = std::make_unique<RootStorage>();
        storage_ = owned_storage_.get();
    }
}

ModelPart::~ModelPart() = default;

std::string ModelPart::FullName() const { return parent_ ? parent_->FullName() + "." + name_ : name_; }

ModelPart& ModelPart::GetRootModelPart() noexcept {
    ModelPart* p = this;
    while (p->parent_) p = p->parent_;
    return *p;
}

const ModelPart& ModelPart::GetRootModelPart() const noexcept {
    return const_cast<ModelPart*>(this)->GetRootModelPart();
}

ModelPart& ModelPart::CreateSubModelPart(const std::string& name) {
    if (children_.count(name))
        throw std::invalid_argument("submodel part '" + name + "' already exists in '" + FullName() + "'");
    std::unique_ptr<ModelPart> child(new ModelPart(name, this));
    return *children_.emplace(name, std::move(child)).first->second;
}

ModelPart& ModelPart::GetSubModelPart(const std::string& name) {
    return const_cast<ModelPart&>(static_cast<const ModelPart&>(*this).GetSubModelPart(name));
}

const ModelPart& ModelPart::GetSubModelPart(const std::string& name) const {
    const auto it = children_.find(name);
    if (it == children_.end())
        throw std::out_of_range("no submodel part '" + name + "' in '" + FullName() + "'");
    return *it->second;
}

bool ModelPart::HasSubModelPart(const std::string& name) const { return children_.count(name) != 0; }

void ModelPart::RequireCreatable(const char* what) const {
    if (!IsRoot())
        throw std::logic_error(std::string("cannot create ") + what + " in submodel part '" + FullName() +
                               "': entities are created on the root");
    if (storage_->frozen)
        throw std::logic_error(std::string("cannot create ") + what + " in '" + name_ + "': topology is frozen");
}

void ModelPart::RequireAddable(const char* what) const {
    if (!storage_->frozen)
        throw std::logic_error(std::string("cannot add ") + what + " to '" + FullName() +
                               "' before the root topology is frozen");
}

Node& ModelPart::CreateNewNode(NodeId id, const Vec2& coordinates) {
    RequireCreatable("node");
    require_new_id(storage_->nodes, id, "node", *this);
    if (!std::isfinite(coordinates[0]) || !std::isfinite(coordinates[1]))
        throw std::invalid_argument("node " + std::to_string(id) + " has non-finite coordinates");
    std::unique_ptr<Node> node(new Node(id, coordinates));
    Node& ref = *node;
    storage_->nodes.emplace(id, std::move(node));
    nodes_.Insert(id);
    return ref;
}

Cell& ModelPart::CreateNewCell(CellId id, std::array<std::size_t, 2> grid_index, CellKind kind,
                               const std::vector<NodeId>& polygon) {
    RequireCreatable("cell");
    require_new_id(storage_->cells, id, "cell", *this);
    const std::string where = "cell " + std::to_string(id);
    if (polygon.size() < 3) throw std::invalid_argument(where + ": polygon needs at least three nodes");
    Polygon coords;
    coords.reserve(polygon.size());
    std::unordered_set<NodeId> seen;
    for (NodeId nid : polygon) {
        if (!seen.insert(nid).second)
            throw std::invalid_argument(where + ": node " + std::to_string(nid) + " repeats in its polygon");
        coords.push_back(require_existing(storage_->nodes, nid, "node", *this).Coordinates());
    }
    const double area = signed_area(coords);
    if (!(area > 0.0)) {
        std::ostringstream msg;
        msg << where << ": polygon must be counterclockwise with positive area (signed area " << area << ")";
        throw std::invalid_argument(msg.str());
    }
    std::unique_ptr<Cell> cell(new Cell(id, grid_index, kind, polygon, area, polygon_centroid(coords)));
    Cell& ref = *cell;
    storage_->cells.emplace(id, std::move(cell));
    cells_.Insert(id);
    return ref;
}

Face& ModelPart::CreateNewFace(FaceId id, CellId owner, std::optional<CellId> neighbour, FaceKind kind,
                               std::array<NodeId, 2> nodes) {
    RequireCreatable("face");
    require_new_id(storage_->faces, id, "face", *this);
    const std::string where = "face " + std::to_string(id);
    Cell& owner_cell = require_existing(storage_->cells, owner, "cell", *this);
    Cell* neighbour_cell = nullptr;
    if (kind == FaceKind::Internal) {
        if (!neighbour) throw std::invalid_argument(where + ": an internal face needs a neighbour cell");
        if (*neighbour == owner) throw std::invalid_argument(where + ": owner and neighbour are the same cell");
        neighbour_cell = &require_existing(storage_->cells, *neighbour, "cell", *this);
    } else if (neighbour) {
        throw std::invalid_argument(where + ": only internal faces have a neighbour (kind is " +
                                    face_kind_name(kind) + ")");
    }
    if (nodes[0] == nodes[1]) throw std::invalid_argument(where + ": endpoints are the same node");
    const Vec2& a = require_existing(storage_->nodes, nodes[0], "node", *this).Coordinates();
    const Vec2& b = require_existing(storage_->nodes, nodes[1], "node", *this).Coordinates();
    const SegmentMeasures m = segment_measures(a, b);

    std::unique_ptr<Face> face(new Face(id, kind, nodes, owner, neighbour, m.length, m.centroid, m.normal));
    Face& ref = *face;
    storage_->faces.emplace(id, std::move(face));
    faces_.Insert(id);
    owner_cell.face_ids_.push_back(id);
    if (neighbour_cell) neighbour_cell->face_ids_.push_back(id);
    return ref;
}

Condition& ModelPart::CreateNewCondition(ConditionId id, FaceId face, const std::string& tag) {
    RequireCreatable("condition");
    require_new_id(storage_->conditions, id, "condition", *this);
    const std::string where = "condition " + std::to_string(id);
    const Face& f = require_existing(storage_->faces, face, "face", *this);
    if (f.Kind() == FaceKind::Internal)
        throw std::invalid_argument(where + ": face " + std::to_string(face) + " is internal and takes no condition");
    if (storage_->face_condition.count(face))
        throw std::invalid_argument(where + ": face " + std::to_string(face) + " already has condition " +
                                    std::to_string(storage_->face_condition.at(face)));
    if (tag.empty()) throw std::invalid_argument(where + ": tag must not be empty");
    std::unique_ptr<Condition> cond(new Condition(id, face, tag));
    Condition& ref = *cond;
    storage_->conditions.emplace(id, std::move(cond));
    storage_->face_condition.emplace(face, id);
    conditions_.Insert(id);
    return ref;
}

void ModelPart::FreezeTopology() {
    if (!IsRoot()) throw std::logic_error("FreezeTopology must be called on the root, not '" + FullName() + "'");
    if (storage_->frozen) return;
    for (FaceId fid : faces_.order) {
        const Face& f = *storage_->faces.at(fid);
        if (f.Kind() != FaceKind::Internal && !storage_->face_condition.count(fid))
            throw std::logic_error("cannot freeze '" + name_ + "': " + face_kind_name(f.Kind()) + " face " +
                                   std::to_string(fid) + " has no condition");
    }
    storage_->frozen = true;
}

bool ModelPart::IsTopologyFrozen() const noexcept { return storage_->frozen; }

void ModelPart::ThrowNotMember(const char* kind, EntityId id) const {
    throw std::out_of_range(std::string(kind) + " " + std::to_string(id) + " is not in model part '" +
                            FullName() + "'");
}

const Node& ModelPart::GetNode(NodeId id) const {
    if (!nodes_.Contains(id)) ThrowNotMember("node", id);
    return *storage_->nodes.at(id);
}

const Cell& ModelPart::GetCell(CellId id) const {
    if (!cells_.Contains(id)) ThrowNotMember("cell", id);
    return *storage_->cells.at(id);
}

const Face& ModelPart::GetFace(FaceId id) const {
    if (!faces_.Contains(id)) ThrowNotMember("face", id);
    return *storage_->faces.at(id);
}

const Condition& ModelPart::GetCondition(ConditionId id) const {
    if (!conditions_.Contains(id)) ThrowNotMember("condition", id);
    return *storage_->conditions.at(id);
}

const Condition& ModelPart::GetConditionForFace(FaceId id) const {
    const auto it = storage_->face_condition.find(id);
    if (it == storage_->face_condition.end()) {
        if (!storage_->faces.count(id)) ThrowNotMember("face", id);
        throw std::out_of_range("face " + std::to_string(id) + " has no condition");
    }
    return GetCondition(it->second);
}

void ModelPart::AddNode(NodeId id) {
    RequireAddable("node");
    (void)require_existing(storage_->nodes, id, "node", *this);
    for (ModelPart* p = this; p; p = p->parent_) p->nodes_.Insert(id);
}

void ModelPart::AddFace(FaceId id) {
    RequireAddable("face");
    const Face& f = require_existing(storage_->faces, id, "face", *this);
    for (NodeId nid : f.NodeIds()) AddNode(nid);
    for (ModelPart* p = this; p; p = p->parent_) p->faces_.Insert(id);
}

void ModelPart::AddCell(CellId id) {
    RequireAddable("cell");
    const Cell& c = require_existing(storage_->cells, id, "cell", *this);
    for (NodeId nid : c.NodeIds()) AddNode(nid);
    for (FaceId fid : c.FaceIds()) AddFace(fid);
    for (ModelPart* p = this; p; p = p->parent_) p->cells_.Insert(id);
}

void ModelPart::AddCondition(ConditionId id) {
    RequireAddable("condition");
    const Condition& c = require_existing(storage_->conditions, id, "condition", *this);
    AddFace(c.GetFaceId());
    for (ModelPart* p = this; p; p = p->parent_) p->conditions_.Insert(id);
}

}  // namespace cfd
