#include "cfd/core/measures.hpp"
#include "cfd/geometry/clipping.hpp"
#include "cfd/geometry/polygon_validation.hpp"
#include "test_support.hpp"

using namespace cfd;
using namespace cfd::geometry;

namespace {

double piece_area(const PolygonWithHoles& p) {
    double a = signed_area(p.outer);
    for (const Polygon& h : p.holes) a += signed_area(h);
    return a;
}

const Polygon kUnitSquare{{0, 0}, {1, 0}, {1, 1}, {0, 1}};

}  // namespace

int main() {
    cfd_test::run("validation accepts simple polygons", [] {
        validate_simple_polygon(kUnitSquare);
        validate_simple_polygon({{0, 0}, {0, 1}, {1, 1}, {1, 0}});            // clockwise
        validate_simple_polygon({{0, 0}, {2, 0}, {2, 2}, {1, 0.5}, {0, 2}});  // non-convex
        validate_simple_polygon({{0, 0}, {1, 0}, {2, 0}, {1, 1}});            // collinear vertex
    });
    cfd_test::run("validation rejects invalid polygons", [] {
        CHECK_THROWS_WITH("at least 3", validate_simple_polygon({{0, 0}, {1, 0}}));
        CHECK_THROWS_WITH("not finite", validate_simple_polygon({{0, 0}, {1, 0}, {0, 1.0 / 0.0}}));
        CHECK_THROWS_WITH("coincide", validate_simple_polygon({{0, 0}, {1, 0}, {1, 1}, {0, 0}}));
        CHECK_THROWS_WITH("zero area", validate_simple_polygon({{0, 0}, {1, 0}, {2, 0}}));
        CHECK_THROWS_WITH("edges 0 and 2 intersect", validate_simple_polygon({{0, 0}, {2, 2}, {2, 0}, {0, 1}}));
        CHECK_THROWS_WITH("overlap", validate_simple_polygon({{0, 0}, {2, 0}, {1, 0}, {1, 1}}));
        // Touching non-adjacent edges (vertex on an edge) is not simple either.
        CHECK_THROWS_WITH("intersect", validate_simple_polygon({{0, 0}, {2, 0}, {2, 2}, {1, 0}, {0, 2}}));
    });
    cfd_test::run("orientation", [] {
        const Polygon ccw = to_counterclockwise({{0, 0}, {0, 1}, {1, 1}, {1, 0}});
        CHECK(signed_area(ccw) > 0.0);
        CHECK(to_counterclockwise(kUnitSquare) == kUnitSquare);
    });
    cfd_test::run("subtract", [] {
        // Half-cut square: fluid x + y < 1.
        auto pieces = subtract(kUnitSquare, {{1.5, -0.5}, {1.5, 1.5}, {-0.5, 1.5}});
        CHECK(pieces.size() == 1);
        CHECK_NEAR(piece_area(pieces[0]), 0.5, 1e-15);
        CHECK(signed_area(pieces[0].outer) > 0.0 && pieces[0].outer.front() != pieces[0].outer.back());

        pieces = subtract(kUnitSquare, {{0.4, 0.4}, {0.6, 0.4}, {0.6, 0.6}, {0.4, 0.6}});  // hole
        CHECK(pieces.size() == 1 && pieces[0].holes.size() == 1);
        CHECK(signed_area(pieces[0].holes[0]) < 0.0);
        CHECK_NEAR(piece_area(pieces[0]), 0.96, 1e-15);

        pieces = subtract(kUnitSquare, {{-1, 0.4}, {2, 0.4}, {2, 0.6}, {-1, 0.6}});  // split in two
        CHECK(pieces.size() == 2);

        CHECK(subtract(kUnitSquare, {{-1, -1}, {2, -1}, {2, 2}, {-1, 2}}).empty());   // fully covered
        pieces = subtract(kUnitSquare, {{3, 3}, {4, 3}, {4, 4}});                     // disjoint
        CHECK(pieces.size() == 1);
        CHECK_NEAR(piece_area(pieces[0]), 1.0, 1e-15);
    });
    return cfd_test::summary("test_geometry");
}
