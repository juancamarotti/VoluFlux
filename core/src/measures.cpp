#include "cfd/core/measures.hpp"

#include <sstream>
#include <stdexcept>

namespace cfd {

double signed_area(const Polygon& polygon) {
    const std::size_t n = polygon.size();
    if (n < 3) return 0.0;
    // Relative to the first vertex for better conditioning away from the origin.
    const Vec2& o = polygon[0];
    double twice_area = 0.0;
    for (std::size_t k = 1; k + 1 < n; ++k) {
        twice_area += cross(sub(polygon[k], o), sub(polygon[k + 1], o));
    }
    return 0.5 * twice_area;
}

Vec2 polygon_centroid(const Polygon& polygon) {
    const std::size_t n = polygon.size();
    if (n < 3) throw std::invalid_argument("polygon_centroid: polygon needs at least three vertices");
    const Vec2& o = polygon[0];
    double twice_area = 0.0;
    Vec2 moment{0.0, 0.0};
    for (std::size_t k = 1; k + 1 < n; ++k) {
        const Vec2 a = sub(polygon[k], o);
        const Vec2 b = sub(polygon[k + 1], o);
        const double c = cross(a, b);
        twice_area += c;
        moment = add(moment, scale(add(a, b), c));
    }
    if (twice_area == 0.0) throw std::invalid_argument("polygon_centroid: polygon has zero area");
    return add(o, scale(moment, 1.0 / (3.0 * twice_area)));
}

SegmentMeasures segment_measures(const Vec2& a, const Vec2& b) {
    const Vec2 d = sub(b, a);
    const double length = norm(d);
    if (!(length > 0.0) || !std::isfinite(length)) {
        std::ostringstream msg;
        msg << "segment_measures: degenerate segment (" << a[0] << ", " << a[1] << ") -> (" << b[0] << ", "
            << b[1] << ")";
        throw std::invalid_argument(msg.str());
    }
    return {length, scale(add(a, b), 0.5), {d[1] / length, -d[0] / length}};
}

}  // namespace cfd
