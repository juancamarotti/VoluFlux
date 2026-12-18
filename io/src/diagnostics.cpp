#include "cfd/io/diagnostics.hpp"

#include <algorithm>
#include <limits>

#include "cfd/fluid/compressible/fluxes.hpp"
#include "cfd/fluid/compressible/ideal_gas.hpp"

namespace cfd::io {

Diagnostics compute_diagnostics(const ModelPart& fluid, const fluid::compressible::FluidSolution& solution, double gamma,
                                fluid::compressible::WallPressureModel wall) {
    Diagnostics d{std::numeric_limits<double>::infinity(), std::numeric_limits<double>::infinity(), 0.0, 0.0,
                  0.0};
    for (CellId id : fluid.CellIds()) {
        const fluid::compressible::Primitive w = fluid::compressible::to_primitive(solution.State(id), gamma);
        d.min_density = std::min(d.min_density, w.rho);
        d.min_pressure = std::min(d.min_pressure, w.p);
        d.total_mass += fluid.GetCell(id).Area() * w.rho;
    }
    for (FaceId id : fluid.FaceIds()) {
        const Face& f = fluid.GetFace(id);
        if (f.Kind() != FaceKind::EmbeddedWall) continue;
        const double p_star = fluid::compressible::wall_pressure(solution.State(f.Owner()), f.Normal(), gamma, wall);
        d.force_x += p_star * f.Normal()[0] * f.Length();
        d.force_y += p_star * f.Normal()[1] * f.Length();
    }
    return d;
}

}  // namespace cfd::io
