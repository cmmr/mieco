#!/bin/sh
# (Stopped by the owner's decision, plans/core_math.md: nothing uses it.)
#
# Makes, of a clone of CORE-MATH (https://gitlab.inria.fr/core-math/core-math), files for mieco:
#
#   sh data-raw/core_math/port.sh <clone> <musl's fma.c> <dir> [<fn> ...]
#
# <dir>/cm_<fn>.c for each function: one file, with the headers that it includes, its
# licence, and only what the preprocessor would keep for portable C in round-to-nearest, without
# errno and flags. cm_fma.c is musl's (MIT). Needs unifdef. plans/core_math.md.
set -eu
here=$(cd "$(dirname "$0")" && pwd)
from=$1; musl=$2; to=$3; shift 3
mkdir -p "$to"
[ $# -gt 0 ] || set -- exp exp2 expm1 log log1p log2 log10 pow sin cos tan asin atan atan2 sinh cosh tanh asinh atanh cbrt hypot lgamma
at=$(git -C "$from" log -1 --format=%h 2>/dev/null || echo unknown)
cp "$here/core_math.h" "$to/"
for f in "$@"; do
  python3 - "$from/src/binary64/$f/$f.c" "$f" "$at" > "$to/cm_$f.c.tmp" <<'P'
import re, sys
from pathlib import Path
path, fn, at = Path(sys.argv[1]), sys.argv[2], sys.argv[3]

def read(p):
    out = []
    for line in p.read_text().splitlines():
        m = re.match(r'\s*#\s*include\s+"([^"]+)"', line)
        out += read(p.parent / m.group(1)) if m else [line]
    return out

s = "\n".join(read(path))
# What core_math.h gives, or what is left out.
s = re.sub(r"^\s*#\s*include\s*<(fenv|errno|x86intrin|math|stdint|string|stdio|stdlib|inttypes|immintrin)\.h>.*$", "", s, flags=re.M)
s = re.sub(r"^\s*#\s*pragma\s+(STDC\s+FENV_ACCESS|GCC\s+diagnostic).*$", "", s, flags=re.M)
s = re.sub(r"__builtin_fma\b ?", "cm_fma", s).replace("__builtin_roundeven", "cm_roundeven")
s = re.sub(r"\bsigngam\s*=[^;]*;", ";", s)
s = re.sub(r"\b(printf|exit) ?\(((?:[^()]|\((?:[^()]|\([^()]*\))*\))*)\)", "(void) 0", s)   # (Of its own debugging.)
s = re.sub(rf"\bcr_{fn}\b", f"cm_{fn}", s)
print(f"// CORE-MATH's {fn}() at {at}, made a file of mieco's by data-raw/core_math/port.sh.\n#include \"core_math.h\"\n")
print(s)
P
  unifdef -B -U__x86_64__ -U__aarch64__ -U__i386__ -UCORE_MATH_SUPPORT_ERRNO -UCORE_MATH_CHECK_INEXACT -DCORE_MATH_NOCHECK_UNDERFLOW=1 -U__riscv -U__STDC_IEC_559__ "$to/cm_$f.c.tmp" > "$to/cm_$f.c" || [ $? -eq 1 ]
  rm "$to/cm_$f.c.tmp"
done
{
  echo "// musl's fma() (src/math/fma.c), as cm_fma_slow(); https://musl.libc.org, MIT:"
  echo "// Copyright (c) 2005-2020 Rich Felker, et al."
  sed -e 's/#include "atomic.h"/#include "core_math.h"\n#define a_clz_64 __builtin_clzll/' -e 's/^double fma(/double cm_fma_slow(/' -e 's/double_t/double/; /#pragma STDC/d' "$musl"
} > "$to/cm_fma.c"
