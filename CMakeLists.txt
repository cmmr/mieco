# Builds the core library (src/core/) without R: for its own tests, and
# later for the command-line program and the Python package
# (plans/core_library.md). The R package does not use this file: R builds
# the same sources with src/Makevars, and .Rbuildignore leaves this out.
#
#   cmake -B build && cmake --build build && ctest --test-dir build

cmake_minimum_required(VERSION 3.15)

# One version number: DESCRIPTION's.
file(STRINGS "${CMAKE_CURRENT_SOURCE_DIR}/DESCRIPTION" MIECO_VERSION_LINE REGEX "^Version:")
string(REGEX REPLACE "^Version:[ \t]*" "" MIECO_VERSION "${MIECO_VERSION_LINE}")
string(REGEX MATCH "^[0-9]+\\.[0-9]+\\.[0-9]+" MIECO_VERSION_CMAKE "${MIECO_VERSION}")

project(mieco VERSION ${MIECO_VERSION_CMAKE} LANGUAGES C)

# src/core/version.h says the same.
file(STRINGS "${CMAKE_CURRENT_SOURCE_DIR}/src/core/version.h" MIECO_VERSION_H REGEX "#define MIECO_VERSION")
if(NOT MIECO_VERSION_H MATCHES "\"${MIECO_VERSION}\"")
  message(FATAL_ERROR "src/core/version.h is not at DESCRIPTION's version, ${MIECO_VERSION}: ${MIECO_VERSION_H}")
endif()

if(MSVC)
  message(FATAL_ERROR
    "mieco's core is not built with Microsoft's compiler: its long double "
    "is a double and it has no pthreads, so results would differ from the "
    "R package's and run on one thread. Use MinGW-w64 (UCRT), as Rtools "
    "does (plans/core_library.md).")
endif()

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release)
endif()

set(CMAKE_C_STANDARD 99)
set(CMAKE_C_EXTENSIONS ON)

# The core's files: src/core/SOURCES, which the Makevars' lists are
# written from too (data-raw/makevars_objects.r).
set(CORE_DIR "${CMAKE_CURRENT_SOURCE_DIR}/src/core")
file(STRINGS "${CORE_DIR}/SOURCES" CORE_NAMES)
file(GLOB CORE_ON_DISK RELATIVE "${CORE_DIR}" CONFIGURE_DEPENDS "${CORE_DIR}/*.c")
list(SORT CORE_NAMES)
list(SORT CORE_ON_DISK)
if(NOT "${CORE_NAMES}" STREQUAL "${CORE_ON_DISK}")
  message(FATAL_ERROR
    "src/core/SOURCES and the .c files of src/core differ. Run "
    "sh data-raw/to_core.sh, or Rscript data-raw/makevars_objects.r after "
    "editing SOURCES.\n  SOURCES: ${CORE_NAMES}\n  on disk: ${CORE_ON_DISK}")
endif()
list(TRANSFORM CORE_NAMES PREPEND "${CORE_DIR}/" OUTPUT_VARIABLE CORE_SOURCES)

add_library(mieco_core STATIC ${CORE_SOURCES})
target_include_directories(mieco_core PUBLIC "${CORE_DIR}")
set_target_properties(mieco_core PROPERTIES POSITION_INDEPENDENT_CODE ON)

set(THREADS_PREFER_PTHREAD_FLAG ON)
find_package(Threads REQUIRED)
target_link_libraries(mieco_core PUBLIC Threads::Threads)
if(NOT WIN32)
  target_link_libraries(mieco_core PUBLIC m)
endif()

if(CMAKE_C_COMPILER_ID MATCHES "GNU|Clang")
  target_compile_options(mieco_core PRIVATE -Wall -Wextra -Wno-unused-parameter -Wno-sign-compare)
endif()

# The core must link by itself: a kernel that calls something still in
# R's binding (src/) would only fail when a program used it. A shared
# library of the same files, with undefined symbols an error (the default
# on macOS and Windows), is that check. Nothing installs or uses it.
add_library(mieco_core_links SHARED ${CORE_SOURCES})
target_include_directories(mieco_core_links PRIVATE "${CORE_DIR}")
target_link_libraries(mieco_core_links PRIVATE Threads::Threads)
if(NOT WIN32)
  target_link_libraries(mieco_core_links PRIVATE m)
endif()
if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
  target_link_options(mieco_core_links PRIVATE -Wl,--no-undefined)
endif()

include(CTest)
if(BUILD_TESTING)
  add_executable(test_core "${CORE_DIR}/tests/test_core.c")
  target_link_libraries(test_core PRIVATE mieco_core)
  add_test(NAME core COMMAND test_core)
endif()
