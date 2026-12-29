#!/bin/sh
# (Stopped by the owner's decision, plans/core_math.md: nothing uses it.)
#
# A copy of the tree whose core calls CORE-MATH's functions in place of the C library's, to see
# what that would change (plans/core_math.md); never the core itself:
#
#   sh data-raw/core_math/wire.sh <dir of port.sh> <dir for the copy>
#
# src/core/ of the copy has each function twice, cm_<fn>.c for any processor and, on x86-64,
# cm_<fn>_fma.c for those with a fused multiply-add, and wire.h, whose macros send exp(x) to one of them. The copy
# builds as the tree does, with `-include <copy>/src/core/wire.h` among the compiler's flags.
set -eu
here=$(cd "$(dirname "$0")" && pwd); root=$(cd "$here/../.." && pwd)
port=$(cd "$1" && pwd); mkdir -p "$2"; copy=$(cd "$2" && pwd)
(cd "$root" && git ls-files -z) | rsync -a --files-from=- --from0 "$root/" "$copy/"
core="$copy/src/core"
cp "$port/core_math.h" "$port"/cm_*.c "$core/"
one=; two=
for f in "$port"/cm_*.c; do
  fn=$(basename "$f" .c); fn=${fn#cm_}
  case $fn in fma) continue ;; pow|atan2|hypot) two="$two $fn" ;; *) one="$one $fn" ;; esac
  cat > "$core/cm_${fn}_fma.c" <<C
// cm_$fn() for x86-64 with a fused multiply-add.
#if defined(__x86_64__) || defined(_M_X64)
#  if defined(__clang__)
#    pragma clang attribute push (__attribute__((target("fma"))), apply_to = function)
#  else
#    pragma GCC target ("fma")
#  endif
#  define CM_HARDWARE_FMA
#  define cm_$fn cm_${fn}_fma
#  include "cm_$fn.c"
#  if defined(__clang__)
#    pragma clang attribute pop
#  endif
#else
typedef int cm_${fn}_none;
#endif
C
done
{
  echo '#ifndef MIECO_WIRE_H'; echo '#define MIECO_WIRE_H'; echo '#ifndef _GNU_SOURCE'; echo '#  define _GNU_SOURCE   // (cpus.c asks for it before its first header.)'; echo '#endif'; echo '#include <math.h>'
  echo '#if (defined(__x86_64__) || defined(_M_X64)) && !defined(__FMA__) && !defined(CM_SOFT)'
  echo '#  define CM_CALL(f, args) (__builtin_cpu_supports("fma") ? cm_##f##_fma args : cm_##f args)'
  echo '#else'; echo '#  define CM_CALL(f, args) cm_##f args'; echo '#endif'
  for f in $one; do echo "double cm_$f (double); double cm_${f}_fma (double);"; echo "static inline double wire_$f (double x) { return CM_CALL($f, (x)); }"; done
  for f in $two; do echo "double cm_$f (double, double); double cm_${f}_fma (double, double);"; echo "static inline double wire_$f (double x, double y) { return CM_CALL($f, (x, y)); }"; done
  for f in $one; do echo "#define $f(x) wire_$f(x)"; done
  for f in $two; do echo "#define $f(x, y) wire_$f((x), (y))"; done
  echo '#endif'
} > "$core/wire.h"
(cd "$copy" && sh data-raw/to_core.sh > /dev/null)
echo "$copy: $(ls "$core"/cm_*.c | wc -l) files"
