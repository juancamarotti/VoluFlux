add_library(cfd_incompressible
  src/wall_velocities.cpp
  src/incompressible_solution.cpp
  src/projection_geometry.cpp
  src/sparse_matrix.cpp
  src/conjugate_gradient.cpp
  src/pressure_projection.cpp
)
add_library(cfd::incompressible ALIAS cfd_incompressible)
target_include_directories(cfd_incompressible PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_link_libraries(cfd_incompressible PUBLIC cfd::core PRIVATE cfd_options)
