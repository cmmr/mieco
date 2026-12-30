# Builds the core library (src/core/) without R: for its own tests, and
# for the Python package, whose build (pyproject.toml, scikit-build-core)
# runs this file; later for the command-line program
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
    "mieco's core is not built with Microsoft's compiler: it has no pthreads, "
    "so everything would run on one thread. Use MinGW-w64 (UCRT), as Rtools "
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

# Zstandard, for moxi files, is in an archive, as R's Makevars have
# it: unpacked beside the build, where src/core/moxi_zstd.c and moxi's own
# files find it.
set(ZSTD_DIR "${CMAKE_CURRENT_BINARY_DIR}/zstd")
set(ZSTD_ARCHIVE "${CORE_DIR}/moxi/zstd.tar.gz")
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${ZSTD_ARCHIVE}")
file(MAKE_DIRECTORY "${ZSTD_DIR}/moxi")
execute_process(
  COMMAND ${CMAKE_COMMAND} -E tar xzf "${ZSTD_ARCHIVE}"
  WORKING_DIRECTORY "${ZSTD_DIR}/moxi" RESULT_VARIABLE ZSTD_FAILED)
if(ZSTD_FAILED)
  message(FATAL_ERROR "${ZSTD_ARCHIVE} can't be unpacked.")
endif()

add_library(mieco_core STATIC ${CORE_SOURCES})
target_include_directories(mieco_core PUBLIC "${CORE_DIR}" PRIVATE "${ZSTD_DIR}" "${ZSTD_DIR}/moxi")
set_target_properties(mieco_core PROPERTIES POSITION_INDEPENDENT_CODE ON)

set(THREADS_PREFER_PTHREAD_FLAG ON)
find_package(Threads REQUIRED)
target_link_libraries(mieco_core PUBLIC Threads::Threads)
if(NOT WIN32)
  target_link_libraries(mieco_core PUBLIC m)
endif()

# For finding results that hang on the last bit of exp() and the like
# (plans/perturbation.md), and never otherwise: everything linked with the core has a
# maths library whose last bits MIECO_PERTURB=<mode>, in the environment, moves.
option(MIECO_PERTURB "Move the last bits of the maths functions (x86-64 Linux, for tests)" OFF)
if(MIECO_PERTURB)
  set(PERTURB_DIR "${CMAKE_CURRENT_SOURCE_DIR}/data-raw/perturb")
  add_library(mieco_perturb SHARED "${PERTURB_DIR}/perturb.c")
  target_compile_options(mieco_perturb PRIVATE -fno-builtin)
  target_link_libraries(mieco_perturb PRIVATE m)
  file(READ "${PERTURB_DIR}/perturb.syms" PERTURB_SYMS)
  string(REGEX MATCHALL "[a-z0-9]+" PERTURB_SYMS "${PERTURB_SYMS}")
  list(TRANSFORM PERTURB_SYMS PREPEND "-Wl,--wrap=")
  target_link_libraries(mieco_core PUBLIC mieco_perturb)
  target_link_options(mieco_core PUBLIC ${PERTURB_SYMS})
endif()

if(CMAKE_C_COMPILER_ID MATCHES "GNU|Clang")
  target_compile_options(mieco_core PRIVATE -Wall -Wextra -Wno-unused-parameter -Wno-sign-compare)
endif()

# The command-line program (src/cli/), which needs neither R nor Python
# (plans/cli_native.md). The Python package carries it as its command `mieco`;
# conda's, beside a package of the program, is built with -DMIECO_CLI=OFF.
option(MIECO_CLI "Build the command-line program" ON)
# Nothing to look for at run time: neither MinGW's libraries nor, on Linux,
# the C library. (macOS has no static C library.) A static glibc is not on
# every machine, and the sanitizers refuse it, so it is left to be asked for.
if(WIN32)
  set(MIECO_CLI_STATIC_DEFAULT ON)
else()
  set(MIECO_CLI_STATIC_DEFAULT OFF)
endif()
option(MIECO_CLI_STATIC "Link the command-line program statically" ${MIECO_CLI_STATIC_DEFAULT})
if(MIECO_CLI)
  set(CLI_DIR "${CMAKE_CURRENT_SOURCE_DIR}/src/cli")
  add_executable(mieco_cli
    "${CLI_DIR}/main.c" "${CLI_DIR}/args.c" "${CLI_DIR}/run.c" "${CLI_DIR}/help.c" "${CLI_DIR}/files.c"
    "${CLI_DIR}/md5.c" "${CLI_DIR}/plot.c" "${CLI_DIR}/schema.c" "${CLI_DIR}/schema_data.c"
    "${CLI_DIR}/letters.c" "${CLI_DIR}/figure_pdf.c" "${CLI_DIR}/figure_png.c")
  set_target_properties(mieco_cli PROPERTIES OUTPUT_NAME mieco)
  # Files that the program carries, as arrays of bytes, and not the core: VALENCIA's
  # reference centroids, for `mieco valencia` without --centroids (21 kB;
  # data-raw/valencia_centroids.r), and the letters of figures in PDF and PNG
  # (two of 35 kB; data-raw/figure_widths.py).
  function(mieco_cli_carries name file)
    set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${file}")
    file(READ "${file}" BYTES HEX)
    string(REGEX REPLACE "(................................)" "\\1\n" BYTES "${BYTES}")
    string(REGEX REPLACE "([0-9a-f][0-9a-f])" "0x\\1," BYTES "${BYTES}")
    file(WRITE "${CMAKE_CURRENT_BINARY_DIR}/${name}.c"
      "const unsigned char cli_${name}[] = {\n${BYTES}};\nconst unsigned long cli_${name}_size = sizeof cli_${name};\n")
    target_sources(mieco_cli PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/${name}.c")
  endfunction()
  mieco_cli_carries(centroids "${CMAKE_CURRENT_SOURCE_DIR}/data-raw/reference/valencia_centroids.moxi")
  mieco_cli_carries(font_plain "${CLI_DIR}/fonts/arimo.ttf")
  mieco_cli_carries(font_bold "${CLI_DIR}/fonts/arimo_bold.ttf")
  target_link_libraries(mieco_cli PRIVATE mieco_core)
  if(CMAKE_C_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(mieco_cli PRIVATE -Wall -Wextra)
  endif()
  if(WIN32)
    target_link_options(mieco_cli PRIVATE -municode)
  endif()
  if(MIECO_CLI_STATIC)
    target_link_options(mieco_cli PRIVATE -static)
  endif()
  if(SKBUILD)
    install(TARGETS mieco_cli RUNTIME DESTINATION "${SKBUILD_SCRIPTS_DIR}")
  else()
    install(TARGETS mieco_cli RUNTIME DESTINATION bin)
  endif()
endif()

# The Python package's extension module: only when scikit-build-core runs
# this file, or with -DMIECO_PYTHON=ON (then `cmake --install` puts the
# module and its schema.json under <prefix>/mieco).
if(SKBUILD)
  set(MIECO_PYTHON_DEFAULT ON)
else()
  set(MIECO_PYTHON_DEFAULT OFF)
endif()
option(MIECO_PYTHON "Build the Python package's extension module" ${MIECO_PYTHON_DEFAULT})
if(MIECO_PYTHON)
  # One module for every Python from 3.9 on (the stable ABI), but for the
  # free-threaded builds, which have none: then for the one at hand.
  # (scikit-build-core sets SKBUILD_SABI_COMPONENT to nothing for those.)
  if(NOT SKBUILD)
    set(SKBUILD_SABI_COMPONENT Development.SABIModule)
  endif()
  if(CMAKE_VERSION VERSION_LESS 3.26)
    message(FATAL_ERROR "The Python module needs CMake 3.26 or later (Development.SABIModule). pip fetches it by itself.")
  endif()
  find_package(Python 3.9 REQUIRED COMPONENTS Interpreter Development.Module ${SKBUILD_SABI_COMPONENT})
  set(PYTHON_SOURCE "${CMAKE_CURRENT_SOURCE_DIR}/python/mieco/_core.c")
  if(SKBUILD_SABI_COMPONENT)
    python_add_library(mieco_python MODULE USE_SABI 3.9 WITH_SOABI "${PYTHON_SOURCE}")
  else()
    python_add_library(mieco_python MODULE WITH_SOABI "${PYTHON_SOURCE}")
  endif()
  set_target_properties(mieco_python PROPERTIES OUTPUT_NAME _core)
  target_link_libraries(mieco_python PRIVATE mieco_core)
  if(CMAKE_C_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(mieco_python PRIVATE -Wall -Wextra -Wno-unused-parameter -Wno-missing-field-initializers)
  endif()
  # The core is this module's own: none of its symbols show outside.
  if(APPLE)
    target_link_options(mieco_python PRIVATE "LINKER:-exported_symbol,_PyInit__core")
  elseif(WIN32)
    # No DLL of MinGW's (libgcc, winpthreads) to look for at run time.
    target_link_options(mieco_python PRIVATE -static)
  else()
    target_link_options(mieco_python PRIVATE "LINKER:--exclude-libs,ALL")
  endif()
  install(TARGETS mieco_python DESTINATION mieco)
  install(FILES inst/schema/schema.json data-raw/reference/valencia_centroids.moxi DESTINATION mieco)
endif()

if(SKBUILD)
  return()   # What follows is for the core's own tests.
endif()

# The core must link by itself: a kernel that calls something still in
# R's binding (src/) would only fail when a program used it. A shared
# library of the same files, with undefined symbols an error (the default
# on macOS and Windows), is that check. Nothing installs or uses it.
add_library(mieco_core_links SHARED ${CORE_SOURCES})
target_include_directories(mieco_core_links PRIVATE "${CORE_DIR}" "${ZSTD_DIR}" "${ZSTD_DIR}/moxi")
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
  # GNU's linker (and LLVM's) can put the test between the core and malloc(), to refuse it.
  if(NOT APPLE AND CMAKE_C_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_definitions(test_core PRIVATE MIECO_TEST_WRAP)
    target_link_options(test_core PRIVATE -Wl,--wrap=malloc -Wl,--wrap=calloc -Wl,--wrap=realloc -Wl,--wrap=free)
    if(NOT WIN32)
      target_link_options(test_core PRIVATE -Wl,--wrap=realpath)
    endif()
  endif()
  add_test(NAME core COMMAND test_core)
  # Again, with every call ended at its every allocation, interrupt and warning in
  # turn: it must leave no memory behind. (In a folder of its own, for its files.)
  if(NOT APPLE AND CMAKE_C_COMPILER_ID MATCHES "GNU|Clang")
    file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/exits")
    add_test(NAME core_exits COMMAND test_core WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/exits")
    set_tests_properties(core_exits PROPERTIES ENVIRONMENT "MIECO_STARVE_ALL=0.05" TIMEOUT 3600)
  endif()
  # The program against what mieco's program on R gives (src/cli/tests).
  find_package(Python3 COMPONENTS Interpreter)
  if(MIECO_CLI AND Python3_Interpreter_FOUND)
    add_test(NAME cli COMMAND ${Python3_EXECUTABLE} "${CLI_DIR}/tests/run_cases.py" $<TARGET_FILE:mieco_cli>)
  endif()
endif()
