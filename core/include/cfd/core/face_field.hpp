#pragma once
/// @file
/// @brief Per-face field with checked access by face ID.

#include <cstddef>
#include <span>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

#include "cfd/core/model_part.hpp"

namespace cfd {

/// @brief One value of type `T` per face of a root model part (the face
///        counterpart of FaceField).
///
/// Values are stored contiguously in `root.FaceIds()` order. The field is
/// bound to one root with frozen topology.
///
/// @tparam T Value type, e.g. `double` for a face-normal velocity.
template <class T>
class FaceField {
public:
    /// @brief Create a field over all faces of `root`, each set to `initial`.
    /// @throws std::invalid_argument if `root` is not a root part or its
    ///         topology is not frozen.
    explicit FaceField(const ModelPart& root, const T& initial = T{}) {
        if (!root.IsRoot())
            throw std::invalid_argument("FaceField: '" + root.FullName() + "' is not a root model part");
        if (!root.IsTopologyFrozen())
            throw std::invalid_argument("FaceField: topology of '" + root.Name() + "' is not frozen");
        ids_ = root.FaceIds();
        index_.reserve(ids_.size());
        for (std::size_t k = 0; k < ids_.size(); ++k) index_.emplace(ids_[k], k);
        values_.assign(ids_.size(), initial);
    }

    /// @brief Value of the face with this ID.
    /// @throws std::out_of_range for an unknown face ID.
    T& At(FaceId id) { return values_[IndexOf(id)]; }
    /// @copydoc At(FaceId)
    const T& At(FaceId id) const { return values_[IndexOf(id)]; }

    /// @brief Dense index of a face ID, for use with Values().
    /// @throws std::out_of_range for an unknown face ID.
    std::size_t IndexOf(FaceId id) const {
        const auto it = index_.find(id);
        if (it == index_.end()) throw std::out_of_range("FaceField: unknown face id " + std::to_string(id));
        return it->second;
    }

    /// @brief Face ID stored at a dense index.
    /// @throws std::out_of_range if `index >= Size()`.
    FaceId IdAt(std::size_t index) const { return ids_.at(index); }

    /// @brief Number of faces.
    std::size_t Size() const noexcept { return values_.size(); }

    /// @brief Contiguous values in dense-index order.
    std::span<T> Values() noexcept { return values_; }
    /// @copydoc Values()
    std::span<const T> Values() const noexcept { return values_; }

private:
    std::vector<FaceId> ids_;                        ///< Dense index -> face ID.
    std::unordered_map<FaceId, std::size_t> index_;  ///< Face ID -> dense index.
    std::vector<T> values_;                          ///< Values, dense order.
};

}  // namespace cfd
