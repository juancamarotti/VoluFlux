#pragma once
/// @file
/// @brief Grid lines that are close together at chosen places and spread out elsewhere.

#include <array>
#include <vector>

namespace cfd::fv {

/// @brief Description of the grid lines along one axis.
///
/// The spacing is at most `size` inside the `fine` intervals and grows by the
/// factor `growth` from one square to the next away from them, up to
/// `max_size`. An interval may be a single point (`{0, 0}`: small squares at a
/// wall). Without intervals the spacing is uniform.
///
/// At distance d from the nearest interval the spacing is
/// `h(d) = min(max_size, a + ln(growth) d)` with `a = size ln(growth) / (growth - 1)`.
/// The lines divide the integral of 1/h into equal parts, at most 1 each, so
/// all three limits hold for every square and both ends are met exactly.
struct StretchedAxis {
    double from = 0.0;      ///< First line.
    double to = 1.0;        ///< Last line (> from).
    double size = 0.1;      ///< Largest spacing in the fine intervals (> 0).
    double growth = 1.1;    ///< Largest ratio of neighbouring spacings (> 1).
    double max_size = 0.1;  ///< Largest spacing anywhere (>= size).
    std::vector<std::array<double, 2>> fine;  ///< Fine intervals `{begin, end}`, inside `[from, to]`.

    /// @brief The grid lines, from `from` to `to`.
    /// @throws std::invalid_argument for invalid values or more than 1e6 squares.
    std::vector<double> Lines() const;
};

}  // namespace cfd::fv
