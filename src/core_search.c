// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// For the tests alone: edger()'s, limma()'s and combat_seq()'s searches stop where
// edgeR's and limma's do (eb_as_reference(), src/core/ebayes.c), so that all that
// follows can be compared with those packages' numbers to the digits it has.
// (And random_forest() splits as scikit-learn does where two entropies are the same.)

#include "mieco.h"

SEXP C_search_as_reference(SEXP sexp_on) {
  return ScalarLogical(eb_as_reference(asLogical(sexp_on) == 1));
}
