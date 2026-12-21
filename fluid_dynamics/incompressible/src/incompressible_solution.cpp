#include "cfd/fluid/incompressible/incompressible_solution.hpp"

namespace cfd::fluid::incompressible {

IncompressibleSolution::IncompressibleSolution(const ModelPart& fluid)
    : part_(&fluid),
      velocity_(fluid, Vec2{0.0, 0.0}),
      pressure_(fluid, 0.0),
      face_velocity_(fluid, 0.0),
      turbulence_(fluid, 0.0) {}

}  // namespace cfd::fluid::incompressible
