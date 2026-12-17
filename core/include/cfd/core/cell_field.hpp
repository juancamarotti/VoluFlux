#pragma once
/// @file
/// @brief Per-cell field with checked access by cell ID.

#include <cstddef>
#include <span>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

#include "cfd/core/model_part.hpp"

namespace cfd {

/// @brief One value of type `T` per cell of a root model part.
///
/// Cell IDs are identifiers, not indices. The field builds an ID-to-dense-index
/// map when constructed and stores values contiguously in `root.CellIds()`
/// order, so numerical loops can use Values() and precomputed indices. The
/// field is bound to one root with frozen topology; rebuilding the mesh
/// requires rebuilding the field.
///
/// @tparam T Value type, e.g. `double` or a conserved-state array.
template <class T>
class CellField {
public:
    /// @brief Create a field over all cells of `root`, each set to `initial`.
    /// @throws std::invalid_argument if `root` is not a root part or its
    ///         topology is not frozen.
    explicit CellField(const ModelPart& root, const T& initial = T{}) {
        if (!root.IsRoot())
            throw std::invalid_argument("CellField: '" + root.FullName() + "' is not a root model part");
        if (!root.IsTopologyFrozen())
            throw std::invalid_argument("CellField: topology of '" + root.Name() + "' is not frozen");
        ids_ = root.CellIds();
        index_.reserve(ids_.size());
        for (std::size_t k = 0; k < ids_.size(); ++k) index_.emplace(ids_[k], k);
        values_.assign(ids_.size(), initial);
    }

    /// @brief Value of the cell with this ID.
    /// @throws std::out_of_range for an unknown cell ID.
    T& At(CellId id) { return values_[IndexOf(id)]; }
    /// @copydoc At(CellId)
    const T& At(CellId id) const { return values_[IndexOf(id)]; }

    /// @brief Dense index of a cell ID, for use with Values().
    /// @throws std::out_of_range for an unknown cell ID.
    std::size_t IndexOf(CellId id) const {
        const auto it = index_.find(id);
        if (it == index_.end()) throw std::out_of_range("CellField: unknown cell id " + std::to_string(id));
        return it->second;
    }

    /// @brief Cell ID stored at a dense index.
    /// @throws std::out_of_range if `index >= Size()`.
    CellId IdAt(std::size_t index) const { return ids_.at(index); }

    /// @brief Number of cells.
    std::size_t Size() const noexcept { return values_.size(); }

    /// @brief Contiguous values in dense-index order.
    std::span<T> Values() noexcept { return values_; }
    /// @copydoc Values()
    std::span<const T> Values() const noexcept { return values_; }

private:
    std::vector<CellId> ids_;                        ///< Dense index -> cell ID.
    std::unordered_map<CellId, std::size_t> index_;  ///< Cell ID -> dense index.
    std::vector<T> values_;                          ///< Values, dense order.
};

}  // namespace cfd
