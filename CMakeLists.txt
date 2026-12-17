cmake_minimum_required(VERSION 3.20)
project(VoluFlux VERSION 0.2.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

option(CFD_ENABLE_SANITIZERS "Build with AddressSanitizer and UndefinedBehaviorSanitizer (GCC/Clang)" OFF)
option(CFD_BUILD_TESTS "Build the CTest test executables" ON)

# Shared compile options, linked privately into every target.
add_library(cfd_options INTERFACE)
if(MSVC)
  target_compile_options(cfd_options INTERFACE /W4 /permissive-)
else()
  target_compile_options(cfd_options INTERFACE -Wall -Wextra -Wpedantic -Wshadow -Wnon-virtual-dtor)
  if(CFD_ENABLE_SANITIZERS)
    target_compile_options(cfd_options INTERFACE -fsanitize=address,undefined -fno-omit-frame-pointer)
    target_link_options(cfd_options INTERFACE -fsanitize=address,undefined)
  endif()
endif()

add_subdirectory(core)

# API documentation: `cmake --build build --target docs` (needs Doxygen).
find_package(Doxygen QUIET)
if(DOXYGEN_FOUND)
  set(DOXYGEN_EXTRACT_PRIVATE NO)
  set(DOXYGEN_WARN_IF_UNDOCUMENTED YES)
  set(DOXYGEN_WARN_AS_ERROR NO)
  set(DOXYGEN_QUIET YES)
  set(DOXYGEN_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/docs)
  set(DOXYGEN_USE_MDFILE_AS_MAINPAGE ${CMAKE_SOURCE_DIR}/README.md)
  doxygen_add_docs(docs ${CMAKE_SOURCE_DIR}/README.md ${CMAKE_SOURCE_DIR}/core/include
                   COMMENT "Generating API documentation")
endif()

if(CFD_BUILD_TESTS)
  enable_testing()
  add_subdirectory(tests)
endif()
