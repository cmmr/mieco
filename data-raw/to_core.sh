#!/bin/sh
# Moves C files that take nothing from R into the core, and gives them the
# core's names for what they took from R's headers (src/core/mieco_core.h).
#
#   sh data-raw/to_core.sh knn.c lanczos.c fixed_math.h
#   sh data-raw/to_core.sh          # only rewrite the lists
#
# From the repository's root. A file with SEXP in it is not moved: split it
# first (plans/core_library.md, "How a file moves into the core"). Then
# writes src/core/SOURCES and both Makevars' lists of objects.
set -e
for f in "$@"; do
  if grep -q 'SEXP\|Rinternals\|Rf_\|PROTECT' "src/$f"; then
    echo "to_core: src/$f still has R's objects in it: not moved" >&2; exit 1
  fi
  git mv "src/$f" "src/core/$f"
  sed -i -E \
    -e 's/#include "mieco\.h"/#include "mieco_core.h"/' \
    -e 's/\bR_alloc[ ]?\(/mi_alloc(/g' \
    -e 's/\bmieco_input_error[ ]?\(/mi_input_error(/g' \
    -e 's/\b(Rf_)?error[ ]?\(/mi_error(/g' \
    -e 's/\b(Rf_)?warning[ ]?\(/mi_warning(/g' \
    -e 's/\bR_CheckUserInterrupt[ ]?\(/mi_check_interrupt(/g' \
    -e 's/\buser_interrupted[ ]?\(/mi_interrupted(/g' \
    -e 's/\bNA_REAL\b/MI_NA_REAL/g' \
    -e 's/\bNA_INTEGER\b/MI_NA_INT/g' \
    -e 's/\bNA_LOGICAL\b/MI_NA_INT/g' \
    -e 's/\bISNAN[ ]?\(/mi_isnan(/g' \
    -e 's/\bISNA[ ]?\(/mi_is_na(/g' \
    -e 's/\bR_FINITE[ ]?\(/mi_isfinite(/g' \
    -e 's/\bR_NaN\b/NAN/g' \
    -e 's/\bR_PosInf\b/INFINITY/g' \
    -e 's/\bR_NegInf\b/(-INFINITY)/g' \
    -e 's/\bNORET\b/MI_NORET/g' \
    -e 's/\b(pt|qt|pf|qf|pchisq|qchisq|pbeta|qbeta|pgamma|qgamma|pnbinom|qnbinom|pnbinom_mu|qnbinom_mu|psignrank|pnorm|qnorm|dnorm|plogis|lgammafn|digamma|trigamma|choose|lchoose)[ ]?\(/mi_\1(/g' \
    -e 's/\bRprintf[ ]?\(/mi_printf(/g' \
    -e 's/\b(Rf_)?df[ ]?\(/mi_df(/g' \
    -e 's/\bvmaxget[ ]?\(/mi_mark(/g' -e 's/\bvmaxset[ ]?\(/mi_release(/g' \
    -e '/^#include <Rmath\.h>/d' \
    "src/core/$f"
  # The records of whose code it is, and the rules' pointers, follow it.
  esc=$(printf '%s' "$f" | sed 's/\./\\./g')
  sed -i -E "s#(^|[^A-Za-z0-9_/])src/$esc([^A-Za-z0-9_]|\$)#\\1src/core/$f\\2#g" inst/COPYRIGHTS plans/README.md
done
( cd src/core && ls *.c | LC_ALL=C sort > SOURCES )
Rscript data-raw/makevars_objects.r
