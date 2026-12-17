#include "cfd/geometry/clipping.hpp"

#include <algorithm>
#include <boost/geometry.hpp>
#include <stdexcept>

#include "cfd/core/measures.hpp"

namespace cfd::geometry {
namespace {

namespace bg = boost::geometry;
using BPoint = bg::model::d2::point_xy<double>;
using BPolygon = bg::model::polygon<BPoint, /*ClockWise=*/false, /*Closed=*/true>;
using BMultiPolygon = bg::model::multi_polygon<BPolygon>;

/// @brief Convert an open cfd polygon to a corrected, closed Boost polygon.
BPolygon to_boost(const Polygon& p) {
    BPolygon out;
    for (const Vec2& v : p) bg::append(out.outer(), BPoint(v[0], v[1]));
    if (!p.empty()) bg::append(out.outer(), BPoint(p.front()[0], p.front()[1]));
    bg::correct(out);
    return out;
}

/// @brief Convert a closed Boost ring to an open cfd polygon.
template <class Ring>
Polygon from_boost(const Ring& ring) {
    Polygon out;
    out.reserve(ring.size());
    for (const BPoint& pt : ring) out.push_back({pt.x(), pt.y()});
    if (out.size() > 1 && out.front() == out.back()) out.pop_back();
    return out;
}

}  // namespace

std::vector<PolygonWithHoles> subtract(const Polygon& subject, const Polygon& clip) {
    BMultiPolygon result;
    try {
        bg::difference(to_boost(subject), to_boost(clip), result);
    } catch (const std::exception& e) {
        throw std::runtime_error(std::string("polygon difference failed: ") + e.what());
    }
    std::vector<PolygonWithHoles> pieces;
    pieces.reserve(result.size());
    for (const BPolygon& poly : result) {
        PolygonWithHoles piece{from_boost(poly.outer()), {}};
        if (signed_area(piece.outer) < 0.0) std::reverse(piece.outer.begin(), piece.outer.end());
        for (const auto& inner : poly.inners()) {
            Polygon hole = from_boost(inner);
            if (signed_area(hole) > 0.0) std::reverse(hole.begin(), hole.end());
            piece.holes.push_back(std::move(hole));
        }
        pieces.push_back(std::move(piece));
    }
    return pieces;
}

}  // namespace cfd::geometry
