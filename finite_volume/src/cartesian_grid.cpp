#include "cfd/fv/cartesian_grid.hpp"

#include <cmath>
#include <stdexcept>
#include <string>

namespace cfd::fv {

CartesianGrid::CartesianGrid(std::size_t nx, std::size_t ny, double dx, double dy, Vec2 origin)
    : nx_(nx), ny_(ny), dx_(dx), dy_(dy), origin_(origin) {
    if (nx == 0 || ny == 0) throw std::invalid_argument("CartesianGrid: nx and ny must be at least 1");
    if (!(dx > 0.0) || !(dy > 0.0) || !std::isfinite(dx) || !std::isfinite(dy))
        throw std::invalid_argument("CartesianGrid: dx and dy must be finite and positive");
    if (!std::isfinite(origin[0]) || !std::isfinite(origin[1]))
        throw std::invalid_argument("CartesianGrid: origin must be finite");
}

double CartesianGrid::XLine(std::size_t i) const {
    if (i > nx_) throw std::out_of_range("CartesianGrid: x line " + std::to_string(i) + " beyond nx");
    return origin_[0] + static_cast<double>(i) * dx_;
}

double CartesianGrid::YLine(std::size_t j) const {
    if (j > ny_) throw std::out_of_range("CartesianGrid: y line " + std::to_string(j) + " beyond ny");
    return origin_[1] + static_cast<double>(j) * dy_;
}

}  // namespace cfd::fv
