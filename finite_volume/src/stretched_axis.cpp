#include "cfd/fv/stretched_axis.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>

namespace cfd::fv {
namespace {

/// @brief Interval on which the spacing h is linear: h0 at `begin`, slope `k`.
struct Piece {
    double begin, length, h0, k;
    /// @brief Integral of 1/h over the piece: its number of squares.
    double Squares() const { return k == 0.0 ? length / h0 : std::log1p(k * length / h0) / k; }
    /// @brief Coordinate after `s` squares from `begin`.
    double At(double s) const { return begin + (k == 0.0 ? s * h0 : h0 * std::expm1(k * s) / k); }
};

}  // namespace

std::vector<double> StretchedAxis::Lines() const {
    if (!std::isfinite(from) || !std::isfinite(to) || !(to > from))
        throw std::invalid_argument("'to' must be greater than 'from'");
    if (!(size > 0.0) || !std::isfinite(size)) throw std::invalid_argument("'size' must be greater than 0");
    if (!fine.empty() && (!(growth > 1.0) || !std::isfinite(growth)))
        throw std::invalid_argument("'growth' must be greater than 1");
    if (!fine.empty() && (!(max_size >= size) || !std::isfinite(max_size)))
        throw std::invalid_argument("'max_size' must be at least 'size'");
    for (const auto& zone : fine)
        if (!(zone[0] >= from && zone[1] >= zone[0] && zone[1] <= to))
            throw std::invalid_argument("each 'fine' interval must be [begin, end] with from <= begin <= end <= to");

    std::vector<Piece> pieces;
    if (fine.empty()) {
        pieces.push_back({from, to - from, size, 0.0});
    } else {
        const double slope = std::log(growth), a = size * slope / (growth - 1.0);
        const double reach = (max_size - a) / slope;  // distance at which the largest spacing is met
        const auto distance = [&](double x) {
            double d = std::numeric_limits<double>::infinity();
            for (const auto& zone : fine) d = std::min(d, std::max({zone[0] - x, x - zone[1], 0.0}));
            return d;
        };
        const auto h = [&](double x) { return a + slope * std::min(distance(x), reach); };
        // h is linear between these points: ends of the intervals, points
        // halfway between two of them, and points where max_size is reached.
        std::vector<double> knots{from, to};
        for (const auto& zone : fine) {
            knots.insert(knots.end(), {zone[0], zone[1], zone[0] - reach, zone[1] + reach});
            for (const auto& other : fine)
                if (other[0] > zone[1]) knots.push_back(0.5 * (zone[1] + other[0]));
        }
        std::erase_if(knots, [&](double x) { return x < from || x > to; });
        std::sort(knots.begin(), knots.end());
        for (std::size_t i = 0; i + 1 < knots.size(); ++i) {
            const double length = knots[i + 1] - knots[i], h0 = h(knots[i]), h1 = h(knots[i + 1]);
            if (length <= 1e-13 * (to - from)) continue;
            const bool flat = std::fabs(h1 - h0) <= 1e-12 * h0;
            pieces.push_back({knots[i], length, h0, flat ? 0.0 : (h1 - h0) / length});
        }
    }

    double total = 0.0;
    for (const Piece& p : pieces) total += p.Squares();
    if (!(total <= 1e6)) throw std::invalid_argument("more than a million squares along one axis");
    // The small tolerance keeps e.g. length 1 with size 0.1 at 10 squares.
    const auto n = static_cast<std::size_t>(std::max(1.0, std::ceil(total * (1.0 - 1e-12))));
    std::vector<double> lines{from};
    lines.reserve(n + 1);
    std::size_t piece = 0;
    double before = 0.0;  // squares in the pieces already passed
    for (std::size_t i = 1; i < n; ++i) {
        const double s = total * static_cast<double>(i) / static_cast<double>(n);
        while (piece + 1 < pieces.size() && s > before + pieces[piece].Squares()) before += pieces[piece++].Squares();
        lines.push_back(pieces[piece].At(s - before));
    }
    lines.push_back(to);
    return lines;
}

}  // namespace cfd::fv
