#include "cfd/fluid/fluid_solution.hpp"

namespace cfd::fluid {

FluidSolution::FluidSolution(const ModelPart& fluid) : part_(&fluid), state_(fluid, Conserved{0.0, 0.0, 0.0, 0.0}) {}

}  // namespace cfd::fluid
