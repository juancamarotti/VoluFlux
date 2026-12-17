add_library(cfd_geometry
  src/polygon_validation.cpp
  src/clipping.cpp
)
add_library(cfd::geometry ALIAS cfd_geometry)
target_include_directories(cfd_geometry PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
# Boost.Geometry is an implementation detail: public headers use only cfd types.
target_link_libraries(cfd_geometry PUBLIC cfd::core PRIVATE Boost::headers cfd_options)
