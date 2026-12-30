#!/bin/sh
# Builds what the perturbation survey runs (plans/perturbation.md), into <dir>:
#
#   sh data-raw/perturb/build.sh <dir>
#
#   libperturb.so      perturb.c: the maths library with its last bits moved
#   lib/               an R library with mieco linked to it: every perturbation of the
#                      maths functions, by a mode; mode 0 is the plain package
#   fma/mieco.so       the same C with -march=haswell -ffp-contract=fast. mieco_core.h
#                      forbids the contraction, so this shows whether that holds
#   clang/mieco.so     the same C by Clang, whose order of operands and use of registers
#                      are others: what macOS's compiler could change
#   contract/mieco.so  the same without mieco_core.h's pragma: other last bits of the
#                      arithmetic itself, which no platform has today
#   x87/mieco.so       with -mfpmath=387: of NA + NaN always NA (perturb.c)
#
# (Only some of them: MIECO_BUILDS="lib clang" in the environment. With ccache, if it is
# there, a second build is quick.)
#
# Nothing is compiled in the repository, and nothing in it changes a normal build: R's
# own per-user Makevars (R_MAKEVARS_USER) has the flags. x86-64 Linux with GNU ld.
# Where a last-bit difference is of interest, CMake has the same for test_core and the
# program: cmake -B <dir> -DMIECO_PERTURB=ON, then MIECO_PERTURB=<mode> in the environment.
set -eu
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
mkdir -p "$1/lib"
dir=$(cd "$1" && pwd)
jobs=${MIECO_JOBS:-4}
cache=$(command -v ccache || true)

${CC:-gcc} -O2 -fPIC -fno-builtin -shared -o "$dir/libperturb.so" "$here/perturb.c" -lm
wrap=
for f in $(cat "$here/perturb.syms"); do wrap="$wrap -Wl,--wrap=$f"; done

# <name> <CFLAGS>: into lib/ (`lib`), or only its .so.
build () {
  case " ${MIECO_BUILDS:-$1} " in *" $1 "*) ;; *) return 0 ;; esac
  src="$dir/src-$1"
  mkdir -p "$src"
  (cd "$root" && git ls-files -z -- DESCRIPTION NAMESPACE LICENSE R data exec inst man src .Rbuildignore) |
    rsync -a --files-from=- --from0 "$root/" "$src/"
  [ "$1" != contract ] || sed -i 's/^#  pragma GCC optimize.*$//' "$src/src/core/mieco_core.h"
  printf 'CFLAGS = %s\nSHLIB_LIBADD = -L%s -Wl,-rpath,%s -Wl,--no-as-needed -lperturb %s\n' "$2" "$dir" "$dir" "$wrap" > "$dir/$1.mk"
  # (R's Makevars track no headers, and the flags may be others now.)
  find "$src/src" -name '*.o' -delete
  rm -f "$src"/src/*.so
  mkdir -p "$dir/lib-$1"
  if [ "$1" = clang ]; then printf 'CC = %s clang\n' "$cache" >> "$dir/$1.mk"
  elif [ -n "$cache" ]; then printf 'CC = %s gcc\n' "$cache" >> "$dir/$1.mk"; fi
  if ! R_MAKEVARS_USER="$dir/$1.mk" MAKEFLAGS=-j$jobs R CMD INSTALL --no-docs --no-test-load --library="$dir/lib-$1" "$src" > "$dir/$1.log" 2>&1; then
    tail -20 "$dir/$1.log"; exit 1
  fi
  if [ "$1" = lib ]; then rm -rf "$dir/lib/mieco"; mv "$dir/lib-$1/mieco" "$dir/lib/"
  else mkdir -p "$dir/$1"; mv "$dir/lib-$1/mieco/libs/mieco.so" "$dir/$1/mieco.so"; fi
  rm -rf "$dir/lib-$1"
  echo "$1: built"
}
build lib      '-g -O2 -fno-builtin-sqrt'   # (perturb.c, mode 9)
build fma      '-g -O2 -march=haswell -ffp-contract=fast'
[ -z "$(command -v clang)" ] || build clang '-g -O2'
build contract '-g -O2 -march=haswell -ffp-contract=fast'
build x87      '-g -O2 -mfpmath=387'

# Every function of the maths library that mieco calls is moved, or is exact (rounded
# one way by IEEE 754, or by its definition).
exact=' ceil floor fma fmax fmin fmod frexp ldexp nearbyint nextafter remainder remquo rint round sqrt sqrtf trunc scalbn fabs copysign logb ilogb modf '
left=
for f in $(nm -D --defined-only "$(ldconfig -p | sed -n 's/.*libm\.so\.6 .*x86-64.* => //p' | head -1)" | awk '{ sub(/@.*/, "", $3); print $3 }' | sort -u); do
  if nm -D --undefined-only "$dir/lib/mieco/libs/mieco.so" | awk '{ sub(/@.*/, "", $2); print $2 }' | grep -qx "$f"; then
    case "$exact" in *" $f "*) ;; *) left="$left $f" ;; esac
  fi
done
[ -z "$left" ] || { echo "Not moved, and not exact:$left (perturb.syms, perturb.c)"; exit 1; }
