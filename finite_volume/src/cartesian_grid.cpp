#include "cfd/fv/cartesian_grid.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>

namespace cfd::fv {
namespace {

std::vector<double> uniform_lines(std::size_t n, double h, double origin) {
    if (n == 0) throw std::invalid_argument("CartesianGrid: nx and ny must be at least 1");
    if (!(h > 0.0) || !std::isfinite(h))
        throw std::invalid_argument("CartesianGrid: dx and dy must be finite and positive");
    if (!std::isfinite(origin)) throw std::invalid_argument("CartesianGrid: origin must be finite");
    std::vector<double> lines(n + 1);
    for (std::size_t i = 0; i <= n; ++i) lines[i] = origin + static_cast<double>(i) * h;
    return lines;
}

/// @brief Smallest distance between consecutive lines; checks that they increase.
double smallest_step(const std::vector<double>& lines, const char* axis) {
    if (lines.size() < 2)
        throw std::invalid_argument(std::string("CartesianGrid: at least two ") + axis + " lines are needed");
    double h = std::numeric_limits<double>::infinity();
    for (std::size_t i = 0; i + 1 < lines.size(); ++i) {
        const double step = lines[i + 1] - lines[i];
        if (!(step > 0.0) || !std::isfinite(step))
            throw std::invalid_argument(std::string("CartesianGrid: ") + axis +
                                        " lines must be finite and strictly increasing (line " + std::to_string(i + 1) +
                                        ")");
        h = std::min(h, step);
    }
    return h;
}

double nearest(const std::vector<double>& lines, double v) {
    const auto above = std::lower_bound(lines.begin(), lines.end(), v);
    if (above == lines.begin()) return lines.front();
    if (above == lines.end()) return lines.back();
    return *above - v < v - *(above - 1) ? *above : *(above - 1);
}

}  // namespace

CartesianGrid::CartesianGrid(std::size_t nx, std::size_t ny, double dx, double dy, Vec2 origin)
    : CartesianGrid(uniform_lines(nx, dx, origin[0]), uniform_lines(ny, dy, origin[1])) {}

CartesianGrid::CartesianGrid(std::vector<double> x, std::vector<double> y)
    : x_(std::move(x)), y_(std::move(y)), min_spacing_(std::min(smallest_step(x_, "x"), smallest_step(y_, "y"))) {}

double CartesianGrid::XLine(std::size_t i) const {
    if (i >= x_.size()) throw std::out_of_range("CartesianGrid: x line " + std::to_string(i) + " beyond nx");
    return x_[i];
}

double CartesianGrid::YLine(std::size_t j) const {
    if (j >= y_.size()) throw std::out_of_range("CartesianGrid: y line " + std::to_string(j) + " beyond ny");
    return y_[j];
}

double CartesianGrid::NearestXLine(double x) const { return nearest(x_, x); }

double CartesianGrid::NearestYLine(double y) const { return nearest(y_, y); }

double CartesianGrid::SquareArea(std::size_t i, std::size_t j) const {
    return (XLine(i + 1) - XLine(i)) * (YLine(j + 1) - YLine(j));
}

double CartesianGrid::FluidFraction(const Cell& cell) const {
    const auto& g = cell.GridIndex();
    return cell.Area() / SquareArea(static_cast<std::size_t>(g[0]), static_cast<std::size_t>(g[1]));
}

}  // namespace cfd::fv
