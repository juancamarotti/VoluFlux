add_library(cfd_fluid_dynamics
  src/ideal_gas.cpp
  src/fluxes.cpp
  src/boundary_settings.cpp
  src/fluid_solution.cpp
  src/compressible_euler_solver.cpp
  src/exact_riemann_solver.cpp
  src/oblique_shock.cpp
)
add_library(cfd::fluid_dynamics ALIAS cfd_fluid_dynamics)
target_include_directories(cfd_fluid_dynamics PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_link_libraries(cfd_fluid_dynamics PUBLIC cfd::core PRIVATE cfd_options)
