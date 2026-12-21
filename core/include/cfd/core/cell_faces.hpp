#pragma once
/// @file
/// @brief Faces of every cell, as dense indices.

#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <stdexcept>
#include <vector>

namespace cfd {

/// @brief One face of a cell.
struct CellFace {
    std::uint32_t face;  ///< Dense face index.
    bool owner;          ///< True if the cell owns the face (its normal points out of the cell).
};

/// @brief The faces of every cell in increasing face index.
///
/// Lets each cell gather its face fluxes, instead of each face adding to two
/// cells: a loop over cells then writes only to its own cell and can run in
/// parallel. The sums have the same order as in a loop over the faces.
class CellFaces {
public:
    /// @brief No cells.
    CellFaces() : start_(1, 0) {}
    /// @brief Collect the faces of `cell_count` cells.
    /// @param cell_count Number of cells.
    /// @param faces Range of faces with dense members `owner` and `neighbour`
    ///        (the largest std::size_t: no neighbour).
    /// @throws std::invalid_argument for more than 2³² − 1 faces.
    template <class Faces>
    CellFaces(std::size_t cell_count, const Faces& faces) : start_(cell_count + 1, 0) {
        if (faces.size() > std::numeric_limits<std::uint32_t>::max())
            throw std::invalid_argument("CellFaces: too many faces");
        constexpr std::size_t kNone = std::numeric_limits<std::size_t>::max();
        for (const auto& f : faces) {
            ++start_[f.owner + 1];
            if (f.neighbour != kNone) ++start_[f.neighbour + 1];
        }
        for (std::size_t i = 0; i < cell_count; ++i) start_[i + 1] += start_[i];
        entries_.resize(start_.back());
        std::vector<std::size_t> next(start_.begin(), start_.end() - 1);
        for (std::size_t k = 0; k < faces.size(); ++k) {
            entries_[next[faces[k].owner]++] = {static_cast<std::uint32_t>(k), true};
            if (faces[k].neighbour != kNone) entries_[next[faces[k].neighbour]++] = {static_cast<std::uint32_t>(k), false};
        }
    }

    /// @brief Faces of the cell with dense index `cell`.
    std::span<const CellFace> Of(std::size_t cell) const {
        return {entries_.data() + start_[cell], start_[cell + 1] - start_[cell]};
    }

private:
    std::vector<std::size_t> start_;  ///< Offsets into entries_.
    std::vector<CellFace> entries_;
};

}  // namespace cfd
