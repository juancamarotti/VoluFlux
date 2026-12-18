#include "cfd/io/diagnostics.hpp"

#include <algorithm>
#include <limits>

#include "cfd/fluid/ideal_gas.hpp"

namespace cfd::io {

Diagnostics compute_diagnostics(const ModelPart& fluid, const fluid::FluidSolution& solution, double gamma) {
    Diagnostics d{std::numeric_limits<double>::infinity(), std::numeric_limits<double>::infinity(), 0.0};
    for (CellId id : fluid.CellIds()) {
        const fluid::Primitive w = fluid::to_primitive(solution.State(id), gamma);
        d.min_density = std::min(d.min_density, w.rho);
        d.min_pressure = std::min(d.min_pressure, w.p);
        d.total_mass += fluid.GetCell(id).Area() * w.rho;
    }
    return d;
}

}  // namespace cfd::io
