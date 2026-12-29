#!/bin/sh
# Builds eval.c with port.sh's files, on every platform there is a compiler for here, and
# compares what they give (check.py):
#
#   sh data-raw/core_math/build.sh - <dir of inputs.py> [<python with numpy>]
#
# (with <dir of port.sh> in place of -, CORE-MATH's functions too).
#
# gcc and clang on x86-64, each without a fused multiply-add and with one; -O0 and -O3; MinGW
# under Wine, both ways; Arm under QEMU. plans/core_math.md.
set -eu
here=$(cd "$(dirname "$0")" && pwd)
port=; [ "$1" = - ] || port=$(cd "$1" && pwd)
dir=$(cd "$2" && pwd); python=${3:-python3}
core="$here/../../src/core"
mkdir -p "$dir/bin" "$dir/out" "$dir/wine"
wine="env -i HOME=$dir/wine PATH=/usr/bin:/bin WINEDEBUG=-all wine"
build () {   # <name> <how to run it> <compiler and flags>
  name=$1; how=$2; shift 2
  command -v "$1" > /dev/null || { echo "$name: no $1"; return 0; }
  o="$dir/bin/$name.d"; rm -rf "$o"; mkdir -p "$o"
  if [ -n "$port" ]; then files="$port/cm_*.c"; only="CM_ONLY -ffp-contract=off"; else files=; only=FX_ONLY; fi
  for f in $files "$core/fixed_math.c" "$here/eval.c"; do
    "$@" -w -D$only -I"${port:-$core}" -I"$core" -c "$f" -o "$o/$(basename "$f" .c).o"
  done
  "$@" -o "$dir/bin/$name" "$o"/*.o -lm -lpthread
  [ -f "$dir/bin/$name" ] || mv "$dir/bin/$name.exe" "$dir/bin/$name"
  for f in "$dir"/in/*.bin; do
    fn=$(basename "$f" .bin)
    case $fn in t_*) continue ;; esac
    for set in cm fx sys; do $how "$dir/bin/$name" $set "$fn" "$f" "$dir/out/$name.$set.$fn.bin" > /dev/null 2>&1 || rm -f "$dir/out/$name.$set.$fn.bin"; done
  done
}
build gcc      ""    gcc -O2 &
build gccfma   ""    gcc -O2 -march=haswell -ffp-contract=fast &
build gccO0    ""    gcc -O0 &
build gccO3    ""    gcc -O3 -march=native &
wait
build clang    ""    clang -O2 &
build clangfma ""    clang -O2 -march=haswell &
build arm      qemu-aarch64-static aarch64-linux-gnu-gcc -O2 -static &
build mingw    "$wine" x86_64-w64-mingw32-gcc -O2 -static &
wait
build mingwfma "$wine" x86_64-w64-mingw32-gcc -O2 -static -march=haswell
"$python" "$here/check.py" "$dir" cm,fx,sys gcc gccfma gccO0 gccO3 clang clangfma arm mingw mingwfma
