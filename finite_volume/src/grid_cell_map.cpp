#include "cfd/fv/grid_cell_map.hpp"

#include <stdexcept>
#include <string>

namespace cfd::fv {

std::optional<CellId> GridCellMap::CellAt(std::size_t i, std::size_t j) const {
    if (i >= nx_ || j >= ny_)
        throw std::out_of_range("GridCellMap: square (" + std::to_string(i) + ", " + std::to_string(j) +
                                ") is outside the grid");
    return cells_[i + nx_ * j];
}

}  // namespace cfd::fv
