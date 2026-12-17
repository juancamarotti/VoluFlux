#include "cfd/fv/mesh_checks.hpp"

namespace cfd::fv {

Vec2 closure_vector(const ModelPart& part, CellId cell) {
    Vec2 sum{0.0, 0.0};
    for (FaceId fid : part.GetCell(cell).FaceIds()) {
        const Face& f = part.GetFace(fid);
        const double sign = f.Owner() == cell ? 1.0 : -1.0;
        sum = add(sum, scale(f.Normal(), sign * f.Length()));
    }
    return sum;
}

}  // namespace cfd::fv
