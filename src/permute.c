// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/permute.c.

#include "mieco.h"


//======================================================
// Sets up `ps` for n samples, from R's objects (see
// perm_source_set()).
//
// sexp_perms:  n x n_perm integer matrix of 0-based
//              permutations (one per column), or NULL for
//              random ones.
// sexp_strata: each sample's stratum, 0 .. n_strata - 1
//              (integer), or NULL for free permutation.
// seed:        the seed for random permutations.
//======================================================
void perm_source_init(
    perm_source_t *ps, int n, SEXP sexp_perms, SEXP sexp_strata, int seed ) {
  perm_source_set(
    ps, n,
    isNull(sexp_perms)  ? NULL : INTEGER(sexp_perms),
    isNull(sexp_strata) ? NULL : INTEGER(sexp_strata),
    seed );
}


// Also the seed of each simulated study (1, 2, ...) of
// permanova_power(): see power.c.
SEXP C_pair_seed(SEXP sexp_seed, SEXP sexp_pair) {
  return ScalarInteger(pair_seed(asInteger(sexp_seed), asInteger(sexp_pair)));
}


//======================================================
// Permutations 1 .. n_perm of n samples, as an n x n_perm
// integer matrix (1-based, so R can index with them):
// column k is perm_source_get()'s permutation k, the same
// one the C tests use for (seed, k), with `strata`
// (0-based codes, or NULL). For tests whose statistic is
// computed in R.
//======================================================
SEXP C_perm_indices(SEXP sexp_n, SEXP sexp_n_perm, SEXP sexp_strata, SEXP sexp_seed) {

  int n      = asInteger(sexp_n);
  int n_perm = asInteger(sexp_n_perm);
  if (n < 1 || n_perm < 0) error("Invalid arguments to C_perm_indices()."); // # nocov

  perm_source_t ps;
  perm_source_init(&ps, n, R_NilValue, sexp_strata, asInteger(sexp_seed));

  SEXP res = PROTECT(allocMatrix(INTSXP, n, n_perm));
  int *p   = INTEGER(res);
  for (int k = 1; k <= n_perm; k++) {
    int *col = p + (size_t) (k - 1) * n;
    perm_source_get(&ps, k, col);
    for (int a = 0; a < n; a++) col[a]++;
  }

  UNPROTECT(1);
  return res;
}
