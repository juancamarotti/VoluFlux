# Each test is a small executable using tests/test_support.hpp. Checks stay
# active in release builds (no assert()).
function(cfd_add_test name)
  add_executable(${name} ${name}.cpp)
  target_link_libraries(${name} PRIVATE ${ARGN} cfd_options)
  target_include_directories(${name} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
  add_test(NAME ${name} COMMAND ${name})
endfunction()

cfd_add_test(test_measures cfd::core)
cfd_add_test(test_model_part cfd::core)
cfd_add_test(test_cell_field cfd::core)
cfd_add_test(test_geometry cfd::geometry)
cfd_add_test(test_cut_cell_builder cfd::finite_volume)
cfd_add_test(test_euler_physics cfd::fluid_dynamics)
cfd_add_test(test_euler_solver cfd::fluid_dynamics cfd::finite_volume)
