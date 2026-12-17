#pragma once
/// @file
/// @brief Uniform background Cartesian grid.

#include <cstddef>

#include "cfd/core/types.hpp"

namespace cfd::fv {

/// @brief Uniform `nx` by `ny` grid of rectangles of size `dx` by `dy`.
///
/// Square `(i, j)` covers `[XLine(i), XLine(i+1)] x [YLine(j), YLine(j+1)]`.
/// Grid-line coordinates are always computed by XLine() and YLine() so that
/// every user obtains bit-identical values.
class CartesianGrid {
public:
    /// @brief Create a grid.
    /// @param nx Number of squares in x (>= 1).
    /// @param ny Number of squares in y (>= 1).
    /// @param dx Square width (finite, > 0).
    /// @param dy Square height (finite, > 0).
    /// @param origin Lower-left corner of the domain (finite).
    /// @throws std::invalid_argument for invalid dimensions or spacing.
    CartesianGrid(std::size_t nx, std::size_t ny, double dx, double dy, Vec2 origin);

    std::size_t Nx() const noexcept { return nx_; }       ///< Squares in x.
    std::size_t Ny() const noexcept { return ny_; }       ///< Squares in y.
    double Dx() const noexcept { return dx_; }            ///< Square width.
    double Dy() const noexcept { return dy_; }            ///< Square height.
    const Vec2& Origin() const noexcept { return origin_; }  ///< Lower-left domain corner.

    /// @brief x coordinate of vertical grid line `i`, `origin_x + i * dx`.
    /// @throws std::out_of_range if `i > Nx()`.
    double XLine(std::size_t i) const;

    /// @brief y coordinate of horizontal grid line `j`, `origin_y + j * dy`.
    /// @throws std::out_of_range if `j > Ny()`.
    double YLine(std::size_t j) const;

    /// @brief Area of one background square, `dx * dy`.
    double SquareArea() const noexcept { return dx_ * dy_; }

private:
    std::size_t nx_, ny_;
    double dx_, dy_;
    Vec2 origin_;
};

}  // namespace cfd::fv
