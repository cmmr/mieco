#!/bin/bash
set -eux
export CMAKE_GENERATOR=Ninja
$PYTHON -m pip install . -vv --no-deps --no-build-isolation --no-cache-dir -C cmake.define.MIECO_CLI=OFF
