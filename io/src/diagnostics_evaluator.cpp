#include "cfd/io/diagnostics_evaluator.hpp"

#include <algorithm>
#include <limits>

#include "cfd/core/cell_field.hpp"
#include "cfd/core/parallel.hpp"
#include "cfd/fluid/compressible/ideal_gas.hpp"

namespace cfd::io {

DiagnosticsEvaluator::DiagnosticsEvaluator(const ModelPart& fluid, double gamma,
                                           fluid::compressible::WallPressureModel wall)
    : gamma_(gamma), wall_(wall) {
    const CellField<char> index(fluid);
    areas_.reserve(fluid.CellIds().size());
    for (CellId id : fluid.CellIds()) areas_.push_back(fluid.GetCell(id).Area());
    for (FaceId id : fluid.FaceIds()) {
        const Face& f = fluid.GetFace(id);
        if (f.Kind() == FaceKind::EmbeddedWall) walls_.push_back({index.IndexOf(f.Owner()), f.Length(), f.Normal()});
    }
}

Diagnostics DiagnosticsEvaluator::Evaluate(const fluid::compressible::FluidSolution& solution) const {
    Diagnostics d{std::numeric_limits<double>::infinity(), std::numeric_limits<double>::infinity(), 0.0, 0.0,
                  0.0};
    const auto states = solution.Field().Values();
    std::vector<double> pressure(areas_.size());
    parallel_for(areas_.size(),
                 [&](std::size_t i) { pressure[i] = fluid::compressible::to_primitive(states[i], gamma_).p; });
    for (std::size_t i = 0; i < areas_.size(); ++i) {
        d.min_density = std::min(d.min_density, states[i][0]);
        d.min_pressure = std::min(d.min_pressure, pressure[i]);
        d.total_mass += areas_[i] * states[i][0];
    }
    for (const WallFace& f : walls_) {
        const double p_star = fluid::compressible::wall_pressure(states[f.owner], f.normal, gamma_, wall_);
        d.force_x += p_star * f.normal[0] * f.length;
        d.force_y += p_star * f.normal[1] * f.length;
    }
    return d;
}

}  // namespace cfd::io
