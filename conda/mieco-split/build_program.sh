#!/bin/bash
# The program alone: no Python module, no tests of the core's own.
set -eux
cmake -G Ninja -S . -B build_cli ${CMAKE_ARGS:-} \
  -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="$PREFIX" -DBUILD_TESTING=OFF -DMIECO_PYTHON=OFF
cmake --build build_cli --target mieco_cli -j "${CPU_COUNT:-2}"
install -d "$PREFIX/bin"
install -m 755 build_cli/mieco "$PREFIX/bin/mieco"
