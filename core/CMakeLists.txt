add_library(cfd_core
  src/measures.cpp
  src/model_part.cpp
  src/model.cpp
)
add_library(cfd::core ALIAS cfd_core)
target_include_directories(cfd_core PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_link_libraries(cfd_core PRIVATE cfd_options)
