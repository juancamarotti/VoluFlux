#include "cfd/fluid/incompressible/projection_geometry.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <sstream>
#include <stdexcept>

#include "cfd/core/cell_field.hpp"

namespace cfd::fluid::incompressible {

ProjectionGeometry::ProjectionGeometry(const ModelPart& fluid, double min_cosine) : part_(&fluid) {
    if (!(min_cosine > 0.0 && min_cosine <= 1.0))
        throw std::invalid_argument("ProjectionGeometry: min_cosine must be in (0, 1]");
    const CellField<char> index(fluid);  // validates root + frozen; dense order
    const auto& cell_ids = fluid.CellIds();
    areas_.reserve(cell_ids.size());
    for (CellId id : cell_ids) areas_.push_back(fluid.GetCell(id).Area());

    // Union-find over internal faces for the connected regions.
    std::vector<std::size_t> parent(cell_ids.size());
    std::iota(parent.begin(), parent.end(), std::size_t{0});
    const auto find = [&](std::size_t i) {
        while (parent[i] != i) i = parent[i] = parent[parent[i]];
        return i;
    };

    faces_.reserve(fluid.FaceIds().size());
    for (FaceId fid : fluid.FaceIds()) {
        const Face& f = fluid.GetFace(fid);
        const Vec2& xf = f.Centroid();
        const Vec2& xo = fluid.GetCell(f.Owner()).Centroid();
        const Vec2& n = f.Normal();
        ProjectionFace d{index.IndexOf(f.Owner()), ProjectionFace::kNone, f.Length(), n,
                         {xf[0] - xo[0], xf[1] - xo[1]}, {0.0, 0.0}, 0.0};
        std::ostringstream where;
        where.precision(6);
        where << "ProjectionGeometry: face " << fid << " (centroid " << xf[0] << ", " << xf[1] << ") of cell "
              << f.Owner();
        if (f.Neighbour()) {
            const Vec2& xn = fluid.GetCell(*f.Neighbour()).Centroid();
            d.neighbour = index.IndexOf(*f.Neighbour());
            d.from_neighbour = {xf[0] - xn[0], xf[1] - xn[1]};
            const Vec2 line{xn[0] - xo[0], xn[1] - xo[1]};
            d.distance = line[0] * n[0] + line[1] * n[1];
            const double cosine = d.distance / std::hypot(line[0], line[1]);
            if (!(d.distance > 0.0) || !(cosine >= min_cosine)) {
                where << " and cell " << *f.Neighbour() << ": projected centroid distance " << d.distance
                      << ", cosine to the normal " << cosine << " (minimum " << min_cosine
                      << "); the two-point gradient is invalid here";
                throw std::invalid_argument(where.str());
            }
            min_cosine_found_ = std::min(min_cosine_found_, cosine);
            const std::size_t a = find(d.owner), b = find(d.neighbour);
            if (a != b) parent[a] = b;
        } else {
            d.distance = d.from_owner[0] * n[0] + d.from_owner[1] * n[1];
            if (!(d.distance >= min_cosine * std::hypot(d.from_owner[0], d.from_owner[1]))) {
                // Non-convex cut cell (sharp solid corner): the centroid lies (nearly)
                // behind the face line. Use the distance to the face segment instead.
                const Vec2& a = fluid.GetNode(f.NodeIds()[0]).Coordinates();
                const Vec2& b = fluid.GetNode(f.NodeIds()[1]).Coordinates();
                const Vec2 ab{b[0] - a[0], b[1] - a[1]}, ao{xo[0] - a[0], xo[1] - a[1]};
                const double t = std::clamp((ao[0] * ab[0] + ao[1] * ab[1]) / (ab[0] * ab[0] + ab[1] * ab[1]), 0.0, 1.0);
                d.distance = std::hypot(ao[0] - t * ab[0], ao[1] - t * ab[1]);
                ++segment_distance_faces_;
            }
            if (!(d.distance > 1e-12 * std::sqrt(areas_[d.owner]))) {
                where << ": centroid-to-wall distance " << d.distance << " is not positive";
                throw std::invalid_argument(where.str());
            }
        }
        faces_.push_back(d);
    }

    cell_faces_ = CellFaces(cell_ids.size(), faces_);
    for (std::size_t k = 0; k < faces_.size(); ++k)
        if (faces_[k].neighbour == ProjectionFace::kNone) boundary_faces_.push_back(k);

    region_.assign(cell_ids.size(), 0);
    std::vector<std::size_t> label(cell_ids.size(), ProjectionFace::kNone);
    for (std::size_t i = 0; i < cell_ids.size(); ++i) {
        const std::size_t r = find(i);
        if (label[r] == ProjectionFace::kNone) label[r] = region_count_++;
        region_[i] = label[r];
    }
}

}  // namespace cfd::fluid::incompressible
