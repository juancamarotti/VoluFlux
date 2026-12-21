#include "cfd/io/diagnostics.hpp"

#include "cfd/io/diagnostics_evaluator.hpp"

namespace cfd::io {

Diagnostics compute_diagnostics(const ModelPart& fluid, const fluid::compressible::FluidSolution& solution, double gamma,
                                fluid::compressible::WallPressureModel wall) {
    return DiagnosticsEvaluator(fluid, gamma, wall).Evaluate(solution);
}

}  // namespace cfd::io
