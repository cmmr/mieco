#!/bin/bash
# The Python package and the program `mieco`, which its wheel carries.
set -eux
export CMAKE_GENERATOR=Ninja
$PYTHON -m pip install . -vv --no-deps --no-build-isolation --no-cache-dir
test -x "$PREFIX/bin/mieco"
