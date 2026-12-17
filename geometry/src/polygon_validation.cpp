#include "cfd/geometry/polygon_validation.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

#include "cfd/core/measures.hpp"

namespace cfd::geometry {
namespace {

/// @brief Sign of the turn a -> b -> c: +1 left, -1 right, 0 collinear.
int orientation(const Vec2& a, const Vec2& b, const Vec2& c) {
    const double v = cross(sub(b, a), sub(c, a));
    return (v > 0.0) - (v < 0.0);
}

/// @brief For `p` collinear with segment ab: true if `p` lies on the segment.
bool within_box(const Vec2& a, const Vec2& b, const Vec2& p) {
    return std::min(a[0], b[0]) <= p[0] && p[0] <= std::max(a[0], b[0]) && std::min(a[1], b[1]) <= p[1] &&
           p[1] <= std::max(a[1], b[1]);
}

/// @brief True if closed segments ab and cd share at least one point.
bool segments_intersect(const Vec2& a, const Vec2& b, const Vec2& c, const Vec2& d) {
    const int o1 = orientation(a, b, c), o2 = orientation(a, b, d);
    const int o3 = orientation(c, d, a), o4 = orientation(c, d, b);
    if (o1 != o2 && o3 != o4) return true;
    return (o1 == 0 && within_box(a, b, c)) || (o2 == 0 && within_box(a, b, d)) ||
           (o3 == 0 && within_box(c, d, a)) || (o4 == 0 && within_box(c, d, b));
}

}  // namespace

void validate_simple_polygon(const Polygon& p) {
    const std::size_t n = p.size();
    if (n < 3) throw std::invalid_argument("polygon needs at least 3 vertices (got " + std::to_string(n) + ")");
    for (std::size_t k = 0; k < n; ++k)
        if (!std::isfinite(p[k][0]) || !std::isfinite(p[k][1]))
            throw std::invalid_argument("polygon vertex " + std::to_string(k) + " is not finite");
    for (std::size_t k = 0; k < n; ++k)
        if (p[k] == p[(k + 1) % n])
            throw std::invalid_argument("polygon vertices " + std::to_string(k) + " and " +
                                        std::to_string((k + 1) % n) +
                                        " coincide (do not repeat the first vertex at the end)");
    if (signed_area(p) == 0.0) throw std::invalid_argument("polygon has zero area");

    for (std::size_t k = 0; k < n; ++k) {
        for (std::size_t m = k + 1; m < n; ++m) {
            const Vec2 &a = p[k], &b = p[(k + 1) % n], &c = p[m], &d = p[(m + 1) % n];
            const std::string edges = "edges " + std::to_string(k) + " and " + std::to_string(m);
            const bool next = (m == k + 1), wrap = (k == 0 && m == n - 1);
            if (next || wrap) {
                // Shared vertex v; x and y are the far endpoints of the two edges.
                const Vec2& v = next ? b : a;
                const Vec2& x = next ? a : b;
                const Vec2& y = next ? d : c;
                if (orientation(x, v, y) == 0 && dot(sub(x, v), sub(y, v)) > 0.0)
                    throw std::invalid_argument("polygon " + edges + " overlap (the boundary folds back on itself)");
            } else if (segments_intersect(a, b, c, d)) {
                throw std::invalid_argument("polygon " + edges + " intersect: the polygon is not simple");
            }
        }
    }
}

Polygon to_counterclockwise(Polygon polygon) {
    if (signed_area(polygon) < 0.0) std::reverse(polygon.begin(), polygon.end());
    return polygon;
}

}  // namespace cfd::geometry
