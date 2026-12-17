#pragma once
/// @file
/// @brief Map from background grid squares to fluid cell IDs.

#include <cstddef>
#include <optional>
#include <vector>

#include "cfd/core/types.hpp"

namespace cfd::fv {

/// @brief Optional fluid cell ID per background square, produced by
///        CutCellBuilder::Build. Fully solid squares have no cell.
class GridCellMap {
public:
    /// @brief Cell in square `(i, j)`, or empty if the square is fully solid.
    /// @throws std::out_of_range if `i >= Nx()` or `j >= Ny()`.
    std::optional<CellId> CellAt(std::size_t i, std::size_t j) const;

    std::size_t Nx() const noexcept { return nx_; }  ///< Squares in x.
    std::size_t Ny() const noexcept { return ny_; }  ///< Squares in y.

private:
    friend class CutCellBuilder;

    /// @brief All-empty map; filled by CutCellBuilder.
    GridCellMap(std::size_t nx, std::size_t ny) : nx_(nx), ny_(ny), cells_(nx * ny) {}

    std::size_t nx_, ny_;
    std::vector<std::optional<CellId>> cells_;  ///< Indexed by `i + nx * j`.
};

}  // namespace cfd::fv
