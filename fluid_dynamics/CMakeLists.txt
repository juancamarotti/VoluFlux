add_library(cfd_fluid_dynamics
  src/ideal_gas.cpp
  src/fluxes.cpp
)
add_library(cfd::fluid_dynamics ALIAS cfd_fluid_dynamics)
target_include_directories(cfd_fluid_dynamics PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_link_libraries(cfd_fluid_dynamics PUBLIC cfd::core PRIVATE cfd_options)
