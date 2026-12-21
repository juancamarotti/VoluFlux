# Each test is a small executable using tests/test_support.hpp. Checks stay
# active in release builds (no assert()).
function(cfd_add_test name)
  add_executable(${name} ${name}.cpp)
  target_link_libraries(${name} PRIVATE ${ARGN} cfd_options)
  target_include_directories(${name} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
  add_test(NAME ${name} COMMAND ${name})
  # One thread per test: CTest runs several tests at once (test_parallel sets its own number).
  set_tests_properties(${name} PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1")
endfunction()

cfd_add_test(test_measures cfd::core)
cfd_add_test(test_model_part cfd::core)
cfd_add_test(test_cell_field cfd::core)
cfd_add_test(test_geometry cfd::geometry)
cfd_add_test(test_cut_cell_builder cfd::finite_volume)
cfd_add_test(test_euler_physics cfd::fluid_dynamics)
cfd_add_test(test_euler_solver cfd::fluid_dynamics cfd::finite_volume)
cfd_add_test(test_incompressible_projection cfd::fluid_dynamics cfd::finite_volume)
cfd_add_test(test_incompressible_solver cfd::fluid_dynamics cfd::finite_volume)
cfd_add_test(test_incompressible_open cfd::fluid_dynamics cfd::finite_volume)
cfd_add_test(test_turbulence cfd::fluid_dynamics cfd::finite_volume)
cfd_add_test(test_parallel cfd::fluid_dynamics cfd::finite_volume)
cfd_add_test(test_io cfd::io cfd::finite_volume)
target_compile_definitions(test_io PRIVATE CFD_TEST_OUTPUT_DIR="${CMAKE_CURRENT_BINARY_DIR}/io_output")

# Command-line integration: examples run, write output, and bad input fails cleanly.
add_test(NAME cli_help COMMAND cfd_playground --help)
foreach(example uniform sod_shock_tube obstacle)
  set(dir ${CMAKE_CURRENT_BINARY_DIR}/example_output/${example})
  add_test(NAME cli_run_${example}
           COMMAND cfd_playground run ${CMAKE_SOURCE_DIR}/examples/compressible/${example}/${example}.json --output-dir ${dir})
  set_tests_properties(cli_run_${example} PROPERTIES FIXTURES_SETUP run_${example})
  add_test(NAME cli_output_${example}
           COMMAND ${CMAKE_COMMAND} -DDIR=${dir} -P ${CMAKE_CURRENT_SOURCE_DIR}/check_run_output.cmake)
  set_tests_properties(cli_output_${example} PROPERTIES FIXTURES_REQUIRED run_${example})
endforeach()

# Incompressible solver through the command line:
# Cavity with a cylinder, cavity with a sharp-cornered obstacle, channel with inflow and outflow,
# the same channel with a turbulence model on a stretched grid.
foreach(case cavity_small cavity_sharp_corner channel_obstacle channel_turbulent)
  set(dir ${CMAKE_CURRENT_BINARY_DIR}/example_output/${case})
  add_test(NAME cli_run_${case}
           COMMAND cfd_playground run ${CMAKE_CURRENT_SOURCE_DIR}/data/${case}.json --output-dir ${dir})
  set_tests_properties(cli_run_${case} PROPERTIES FIXTURES_SETUP run_${case})
  add_test(NAME cli_output_${case}
           COMMAND ${CMAKE_COMMAND} -DDIR=${dir} -P ${CMAKE_CURRENT_SOURCE_DIR}/check_run_output.cmake)
  set_tests_properties(cli_output_${case} PROPERTIES FIXTURES_REQUIRED run_${case})
endforeach()

# name | config | expected stderr pattern
set(cli_failures
  "unknown_flux|data/unknown_flux.json|solver.flux: unknown value 'roe' (expected: rusanov, hllc)"
  "unknown_boundary|data/unknown_boundary.json|boundaries.top: unknown value 'inflow'"
  "invalid_json|data/invalid_json.json|invalid JSON"
  "missing_entry|data/missing_entry.json|mesh.dx: missing required entry"
  "bad_geometry|data/bad_geometry.json|solid polygon: polygon edges 0 and 2 intersect"
  "missing_file|data/does_not_exist.json|cannot open configuration file"
  "normal_wall_velocity|data/cavity_normal_wall.json|walls are impermeable"
  "closed_inflow|data/cavity_closed_inflow.json|no divergence-free projection exists")
foreach(entry ${cli_failures})
  string(REPLACE "|" ";" parts "${entry}")
  list(GET parts 0 name)
  list(GET parts 1 config)
  list(GET parts 2 pattern)
  add_test(NAME cli_rejects_${name}
           COMMAND ${CMAKE_COMMAND} -DEXE=$<TARGET_FILE:cfd_playground>
                   -DARGS=run\;${CMAKE_CURRENT_SOURCE_DIR}/${config}\;--output-dir\;${CMAKE_CURRENT_BINARY_DIR}/rejected
                   -DEXPECT_CODE=1 -DPATTERN=${pattern} -P ${CMAKE_CURRENT_SOURCE_DIR}/expect_failure.cmake)
endforeach()
# --threads is accepted, and rejected unless it is a positive number.
add_test(NAME cli_threads
         COMMAND cfd_playground run ${CMAKE_CURRENT_SOURCE_DIR}/data/cavity_small.json --threads 2
                 --output-dir ${CMAKE_CURRENT_BINARY_DIR}/example_output/cavity_small_threads)
add_test(NAME cli_rejects_threads
         COMMAND ${CMAKE_COMMAND} -DEXE=$<TARGET_FILE:cfd_playground>
                 -DARGS=run\;${CMAKE_CURRENT_SOURCE_DIR}/data/cavity_small.json\;--threads\;0 -DEXPECT_CODE=2
                 -DPATTERN=usage -P ${CMAKE_CURRENT_SOURCE_DIR}/expect_failure.cmake)
add_test(NAME cli_rejects_usage
         COMMAND ${CMAKE_COMMAND} -DEXE=$<TARGET_FILE:cfd_playground> -DARGS=frobnicate -DEXPECT_CODE=2
                 -DPATTERN=usage -P ${CMAKE_CURRENT_SOURCE_DIR}/expect_failure.cmake)
# The slow cases run as separate CTest entries (see CFD_TEST_PART in test_support.hpp), so ctest -j can spread them.
function(cfd_add_split_test name parts)
  add_executable(${name} ${name}.cpp)
  target_link_libraries(${name} PRIVATE cfd::fluid_dynamics cfd::finite_volume cfd_options)
  target_include_directories(${name} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
  foreach(part RANGE 1 ${parts})
    math(EXPR index "${part} - 1")
    add_test(NAME ${name}_${part} COMMAND ${name})
    set_tests_properties(${name}_${part} PROPERTIES ENVIRONMENT "CFD_TEST_PART=${index}/${parts};OMP_NUM_THREADS=1")
  endforeach()
endfunction()
cfd_add_split_test(test_verification 9)
cfd_add_split_test(test_incompressible_second_order 5)

# Inspect the exported example snapshots (needs Python 3, standard library only).
find_package(Python3 COMPONENTS Interpreter QUIET)
if(Python3_Interpreter_FOUND)
  # A stopped and continued run gives the same output (needs POSIX signals).
  if(UNIX)
    foreach(config data/channel_obstacle.json data/channel_turbulent.json ../examples/compressible/obstacle/obstacle.json)
      get_filename_component(name ${config} NAME_WE)
      add_test(NAME cli_continue_${name}
               COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/check_continue.py $<TARGET_FILE:cfd_playground>
                       ${CMAKE_CURRENT_SOURCE_DIR}/${config} ${CMAKE_CURRENT_BINARY_DIR}/continue_${name})
    endforeach()
  endif()
  # example | expected fluid area (domain minus solid)
  foreach(entry "uniform|0.5" "sod_shock_tube|0.01" "obstacle|0.473")
    string(REPLACE "|" ";" parts "${entry}")
    list(GET parts 0 example)
    list(GET parts 1 area)
    add_test(NAME vtu_check_${example}
             COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/check_vtu.py
                     ${CMAKE_CURRENT_BINARY_DIR}/example_output/${example}/snapshot_000000.vtu --expect-area ${area})
    set_tests_properties(vtu_check_${example} PROPERTIES FIXTURES_REQUIRED run_${example})
  endforeach()
endif()
