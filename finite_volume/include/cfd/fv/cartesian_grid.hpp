#pragma once
/// @file
/// @brief Background Cartesian grid, uniform or stretched.

#include <cstddef>
#include <vector>

#include "cfd/core/cell.hpp"
#include "cfd/core/types.hpp"

namespace cfd::fv {

/// @brief Grid of `nx` by `ny` rectangles ("squares") between straight grid lines.
///
/// Square `(i, j)` covers `[XLine(i), XLine(i+1)] x [YLine(j), YLine(j+1)]`.
/// The lines may have any spacing; every user reads the same stored coordinates.
class CartesianGrid {
public:
    /// @brief Create a uniform grid with lines at `origin + (i * dx, j * dy)`.
    /// @param nx Number of squares in x (>= 1).
    /// @param ny Number of squares in y (>= 1).
    /// @param dx Square width (finite, > 0).
    /// @param dy Square height (finite, > 0).
    /// @param origin Lower-left corner of the domain (finite).
    /// @throws std::invalid_argument for invalid dimensions or spacing.
    CartesianGrid(std::size_t nx, std::size_t ny, double dx, double dy, Vec2 origin);

    /// @brief Create a grid from its line coordinates.
    /// @param x Vertical lines, at least two, finite and strictly increasing.
    /// @param y Horizontal lines, likewise.
    /// @throws std::invalid_argument otherwise.
    CartesianGrid(std::vector<double> x, std::vector<double> y);

    std::size_t Nx() const noexcept { return x_.size() - 1; }  ///< Squares in x.
    std::size_t Ny() const noexcept { return y_.size() - 1; }  ///< Squares in y.

    /// @brief x coordinate of vertical grid line `i`.
    /// @throws std::out_of_range if `i > Nx()`.
    double XLine(std::size_t i) const;

    /// @brief y coordinate of horizontal grid line `j`.
    /// @throws std::out_of_range if `j > Ny()`.
    double YLine(std::size_t j) const;

    /// @brief Coordinate of the vertical grid line closest to `x`.
    double NearestXLine(double x) const;

    /// @brief Coordinate of the horizontal grid line closest to `y`.
    double NearestYLine(double y) const;

    /// @brief Smallest side of any square.
    double MinSpacing() const noexcept { return min_spacing_; }

    /// @brief Area of square `(i, j)`.
    /// @throws std::out_of_range if there is no such square.
    double SquareArea(std::size_t i, std::size_t j) const;

    /// @brief Area of a cell divided by the area of its background square
    ///        (above 1 for a cell that absorbed small neighbours).
    /// @throws std::out_of_range if the cell's grid index is outside this grid.
    double FluidFraction(const Cell& cell) const;

private:
    std::vector<double> x_, y_;
    double min_spacing_;
};

}  // namespace cfd::fv
