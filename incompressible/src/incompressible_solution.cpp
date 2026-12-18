#include "cfd/incompressible/incompressible_solution.hpp"

namespace cfd::incompressible {

IncompressibleSolution::IncompressibleSolution(const ModelPart& fluid)
    : part_(&fluid), velocity_(fluid, Vec2{0.0, 0.0}), pressure_(fluid, 0.0), face_velocity_(fluid, 0.0) {}

}  // namespace cfd::incompressible
