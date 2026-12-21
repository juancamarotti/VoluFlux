cmake_minimum_required(VERSION 3.20)
project(VoluFlux VERSION 0.2.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

option(CFD_ENABLE_SANITIZERS "Build with AddressSanitizer and UndefinedBehaviorSanitizer (GCC/Clang)" OFF)
option(CFD_ENABLE_OPENMP "Run the solver loops on several threads (OpenMP), if available" ON)
option(CFD_BUILD_TESTS "Build the CTest test executables" ON)
option(CFD_WARNINGS_AS_ERRORS "Treat compiler warnings as errors (used in CI)" OFF)
option(CFD_DOCS_FAIL_ON_WARNINGS "Make the docs target fail on Doxygen warnings (used in CI)" OFF)

# Shared compile options, linked privately into every target.
add_library(cfd_options INTERFACE)
if(MSVC)
  target_compile_options(cfd_options INTERFACE /W4 /permissive-)
  if(CFD_WARNINGS_AS_ERRORS)
    target_compile_options(cfd_options INTERFACE /WX)
  endif()
else()
  target_compile_options(cfd_options INTERFACE -Wall -Wextra -Wpedantic -Wshadow -Wnon-virtual-dtor)
  if(CFD_WARNINGS_AS_ERRORS)
    target_compile_options(cfd_options INTERFACE -Werror)
  endif()
  if(CFD_ENABLE_SANITIZERS)
    target_compile_options(cfd_options INTERFACE -fsanitize=address,undefined -fno-omit-frame-pointer)
    target_link_options(cfd_options INTERFACE -fsanitize=address,undefined)
  endif()
endif()

# Boost.Geometry (header-only) for polygon Boolean operations.
find_package(Boost 1.71 REQUIRED)
# nlohmann_json for configuration parsing.
find_package(nlohmann_json 3.2 REQUIRED)
# OpenMP for the parallel loops (core/include/cfd/core/parallel.hpp).
if(CFD_ENABLE_OPENMP)
  find_package(OpenMP COMPONENTS CXX)
  if(NOT OpenMP_CXX_FOUND)
    message(STATUS "OpenMP not found: the solvers run on one thread")
  endif()
endif()

add_subdirectory(core)
add_subdirectory(geometry)
add_subdirectory(finite_volume)
add_subdirectory(fluid_dynamics)
add_subdirectory(io)
add_subdirectory(cli)

# API documentation: `cmake --build build --target docs` (needs Doxygen).
find_package(Doxygen QUIET)
if(DOXYGEN_FOUND)
  set(DOXYGEN_EXTRACT_PRIVATE NO)
  set(DOXYGEN_WARN_IF_UNDOCUMENTED YES)
  if(CFD_DOCS_FAIL_ON_WARNINGS)
    set(DOXYGEN_WARN_AS_ERROR FAIL_ON_WARNINGS)
  else()
    set(DOXYGEN_WARN_AS_ERROR NO)
  endif()
  set(DOXYGEN_QUIET YES)
  set(DOXYGEN_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/docs)
  set(DOXYGEN_USE_MDFILE_AS_MAINPAGE ${CMAKE_SOURCE_DIR}/README.md)
  # Markdown pages and example READMEs (linked from the README), with their figures.
  set(DOXYGEN_EXCLUDE_PATTERNS "*/out/*")
  set(DOXYGEN_IMAGE_PATH ${CMAKE_SOURCE_DIR}/docs ${CMAKE_SOURCE_DIR}/examples)
  doxygen_add_docs(docs ${CMAKE_SOURCE_DIR}/README.md ${CMAKE_SOURCE_DIR}/gui/README.md ${CMAKE_SOURCE_DIR}/docs ${CMAKE_SOURCE_DIR}/examples
                   ${CMAKE_SOURCE_DIR}/core/include
                   ${CMAKE_SOURCE_DIR}/geometry/include ${CMAKE_SOURCE_DIR}/finite_volume/include
                   ${CMAKE_SOURCE_DIR}/fluid_dynamics/compressible/include
                   ${CMAKE_SOURCE_DIR}/fluid_dynamics/incompressible/include ${CMAKE_SOURCE_DIR}/io/include
                   COMMENT "Generating API documentation")
endif()

if(CFD_BUILD_TESTS)
  enable_testing()
  add_subdirectory(tests)
endif()
