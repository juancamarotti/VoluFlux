#include <cmath>

#include "cfd/core/measures.hpp"
#include "test_support.hpp"

using namespace cfd;

int main() {
    cfd_test::run("unit square", [] {
        const Polygon sq{{0, 0}, {1, 0}, {1, 1}, {0, 1}};
        CHECK_NEAR(signed_area(sq), 1.0, 1e-15);
        const Vec2 c = polygon_centroid(sq);
        CHECK_NEAR(c[0], 0.5, 1e-15);
        CHECK_NEAR(c[1], 0.5, 1e-15);
    });
    cfd_test::run("half-cut triangle and orientation", [] {
        const Polygon tri{{0, 0}, {1, 0}, {0, 1}};
        CHECK_NEAR(signed_area(tri), 0.5, 1e-15);
        const Vec2 c = polygon_centroid(tri);
        CHECK_NEAR(c[0], 1.0 / 3.0, 1e-15);
        CHECK_NEAR(c[1], 1.0 / 3.0, 1e-15);
        CHECK_NEAR(signed_area({{0, 0}, {0, 1}, {1, 0}}), -0.5, 1e-15);  // clockwise
    });
    cfd_test::run("far from origin", [] {
        // Side h = 2^-10 is exactly representable at 1e6, so only the algorithm is tested.
        const double o = 1e6, h = 0.0009765625;
        const Polygon sq{{o, o}, {o + h, o}, {o + h, o + h}, {o, o + h}};
        CHECK_NEAR(signed_area(sq), h * h, 1e-15 * h * h);
        CHECK_NEAR(polygon_centroid(sq)[0], o + 0.5 * h, 1e-9);
    });
    cfd_test::run("segment measures", [] {
        const SegmentMeasures m = segment_measures({1, 0}, {0, 1});  // wall of the half-cut square
        CHECK_NEAR(m.length, std::sqrt(2.0), 1e-15);
        CHECK_NEAR(m.normal[0], 1.0 / std::sqrt(2.0), 1e-15);
        CHECK_NEAR(m.normal[1], 1.0 / std::sqrt(2.0), 1e-15);
        CHECK_NEAR(m.centroid[0], 0.5, 1e-15);
        CHECK_THROWS_WITH("degenerate", segment_measures({1, 1}, {1, 1}));
        CHECK_THROWS(polygon_centroid({{0, 0}, {1, 1}, {2, 2}}));
    });
    return cfd_test::summary("test_measures");
}
