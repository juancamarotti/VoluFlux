#pragma once
/// @file
/// @brief Condition entity.

#include <string>
#include <utility>

#include "cfd/core/types.hpp"

namespace cfd {

class ModelPart;

/// @brief Marks where a boundary rule applies: one boundary face and a tag.
///
/// Every outer-boundary and embedded-wall face has exactly one condition;
/// internal faces have none. Tags used by the mesh builder are `left`, `right`,
/// `bottom`, `top` and `solid_wall`. The condition holds no physics; the solver
/// maps the tag to a boundary rule. Created only by
/// ModelPart::CreateNewCondition. Not copyable or movable.
class Condition {
public:
    Condition(const Condition&) = delete;
    Condition& operator=(const Condition&) = delete;
    Condition(Condition&&) = delete;
    Condition& operator=(Condition&&) = delete;
    ~Condition() = default;

    /// @brief Positive ID, unique among the conditions of the root part.
    ConditionId Id() const noexcept { return id_; }

    /// @brief The boundary face this condition applies to.
    FaceId GetFaceId() const noexcept { return face_id_; }

    /// @brief Boundary tag, non-empty.
    const std::string& Tag() const noexcept { return tag_; }

private:
    friend class ModelPart;

    /// @brief Constructed only by ModelPart, which validates the face and tag.
    Condition(ConditionId id, FaceId face_id, std::string tag)
        : id_(id), face_id_(face_id), tag_(std::move(tag)) {}

    ConditionId id_;
    FaceId face_id_;
    std::string tag_;
};

}  // namespace cfd
