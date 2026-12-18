#include "cfd/fluid/compressible/fluid_solution.hpp"

namespace cfd::fluid::compressible {

FluidSolution::FluidSolution(const ModelPart& fluid) : part_(&fluid), state_(fluid, Conserved{0.0, 0.0, 0.0, 0.0}) {}

}  // namespace cfd::fluid::compressible
