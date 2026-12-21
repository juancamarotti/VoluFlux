add_library(cfd_io
  src/config_loader.cpp
  src/vtk_writer.cpp
  src/checkpoint.cpp
  src/resume_log.cpp
  src/diagnostics.cpp
  src/diagnostics_evaluator.cpp
  src/diagnostics_writer.cpp
)
add_library(cfd::io ALIAS cfd_io)
target_include_directories(cfd_io PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
# nlohmann_json is an implementation detail: public headers use only cfd types.
target_link_libraries(cfd_io PUBLIC cfd::core cfd::finite_volume cfd::fluid_dynamics PRIVATE nlohmann_json::nlohmann_json cfd_options)
