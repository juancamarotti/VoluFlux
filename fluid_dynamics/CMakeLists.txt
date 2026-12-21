# Both flow solvers build into one library, cfd::fluid_dynamics:
#   compressible/    compressible Euler (namespace cfd::fluid::compressible)
#   incompressible/  incompressible Navier-Stokes (namespace cfd::fluid::incompressible)
add_library(cfd_fluid_dynamics
  compressible/src/ideal_gas.cpp
  compressible/src/fluxes.cpp
  compressible/src/boundary_settings.cpp
  compressible/src/fluid_solution.cpp
  compressible/src/compressible_euler_solver.cpp
  compressible/src/exact_riemann_solver.cpp
  compressible/src/oblique_shock.cpp
  incompressible/src/wall_velocities.cpp
  incompressible/src/incompressible_boundaries.cpp
  incompressible/src/incompressible_solution.cpp
  incompressible/src/projection_geometry.cpp
  incompressible/src/sparse_matrix.cpp
  incompressible/src/incomplete_cholesky.cpp
  incompressible/src/algebraic_multigrid.cpp
  incompressible/src/conjugate_gradient.cpp
  incompressible/src/pressure_projection.cpp
  incompressible/src/spalart_allmaras.cpp
  incompressible/src/wall_distance.cpp
  incompressible/src/incompressible_solver.cpp
)
add_library(cfd::fluid_dynamics ALIAS cfd_fluid_dynamics)
target_include_directories(cfd_fluid_dynamics PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/compressible/include
                                                     ${CMAKE_CURRENT_SOURCE_DIR}/incompressible/include)
target_link_libraries(cfd_fluid_dynamics PUBLIC cfd::core PRIVATE cfd_options)
