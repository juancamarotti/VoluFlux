add_library(cfd_finite_volume
  src/cartesian_grid.cpp
  src/stretched_axis.cpp
  src/grid_cell_map.cpp
  src/cut_cell_builder.cpp
  src/mesh_checks.cpp
)
add_library(cfd::finite_volume ALIAS cfd_finite_volume)
target_include_directories(cfd_finite_volume PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_link_libraries(cfd_finite_volume PUBLIC cfd::core PRIVATE cfd::geometry cfd_options)
