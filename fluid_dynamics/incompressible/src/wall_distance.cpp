#include "cfd/fluid/incompressible/wall_distance.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

#include "cfd/core/measures.hpp"
#include "cfd/core/parallel.hpp"

namespace cfd::fluid::incompressible {

std::vector<double> wall_distances(const ModelPart& fluid, std::span<const std::size_t> walls) {
    struct Segment {
        Vec2 start, along;  ///< Start point and vector to the end point.
    };
    std::vector<Segment> segments;
    segments.reserve(walls.size());
    for (std::size_t k : walls) {
        const auto& nodes = fluid.GetFace(fluid.FaceIds()[k]).NodeIds();
        const Vec2 a = fluid.GetNode(nodes[0]).Coordinates(), b = fluid.GetNode(nodes[1]).Coordinates();
        segments.push_back({a, sub(b, a)});
    }
    std::vector<Vec2> centroids;
    centroids.reserve(fluid.CellIds().size());
    for (CellId id : fluid.CellIds()) centroids.push_back(fluid.GetCell(id).Centroid());

    std::vector<double> distance(centroids.size());
    parallel_for(centroids.size(), [&](std::size_t i) {
        double nearest = std::numeric_limits<double>::infinity();  // squared
        for (const Segment& s : segments) {
            const Vec2 r = sub(centroids[i], s.start);
            const double t = std::clamp(dot(r, s.along) / dot(s.along, s.along), 0.0, 1.0);
            const Vec2 gap = sub(r, scale(s.along, t));
            nearest = std::min(nearest, dot(gap, gap));
        }
        distance[i] = std::sqrt(nearest);
    });
    return distance;
}

}  // namespace cfd::fluid::incompressible
