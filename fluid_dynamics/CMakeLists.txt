add_library(cfd_fluid_dynamics
  src/ideal_gas.cpp
  src/fluxes.cpp
  src/boundary_settings.cpp
  src/fluid_solution.cpp
  src/compressible_euler_solver.cpp
  src/exact_riemann_solver.cpp
  src/oblique_shock.cpp
  src/incompressible/wall_velocities.cpp
  src/incompressible/incompressible_solution.cpp
  src/incompressible/projection_geometry.cpp
  src/incompressible/sparse_matrix.cpp
  src/incompressible/conjugate_gradient.cpp
  src/incompressible/pressure_projection.cpp
  src/incompressible/incompressible_solver.cpp
)
add_library(cfd::fluid_dynamics ALIAS cfd_fluid_dynamics)
target_include_directories(cfd_fluid_dynamics PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_link_libraries(cfd_fluid_dynamics PUBLIC cfd::core PRIVATE cfd_options)
