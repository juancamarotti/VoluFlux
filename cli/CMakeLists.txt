add_executable(cfd_playground
  src/main.cpp
  src/simulation.cpp
)
target_link_libraries(cfd_playground PRIVATE cfd::finite_volume cfd::fluid_dynamics cfd::io cfd_options)
# Place the executable at the top of the build tree: ./build/cfd_playground
set_target_properties(cfd_playground PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR})
