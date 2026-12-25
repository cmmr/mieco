// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/coinertia.c.

#include "mieco.h"
#include "coinertia.h"


//======================================================
// fa, fb:  ra x n and rb x n factors (factor mode), or
//          NULL.
// ga, gb:  n x n cross-product matrices (gram mode), or
//          NULL.
// perms:   n x n_perm integer matrix of 0-based
//          permutations, or NULL for random ones.
// opts:    c(n, n_perm, seed, n_threads).
//
// Returns the n_perm + 1 numerators, the first for the
// observed samples.
//======================================================
SEXP C_coinertia_rv(
    SEXP sexp_fa, SEXP sexp_fb, SEXP sexp_ga, SEXP sexp_gb,
    SEXP sexp_perms, SEXP sexp_opts ) {

  int n         = INTEGER(sexp_opts)[0];
  int n_perm    = INTEGER(sexp_opts)[1];
  int seed      = INTEGER(sexp_opts)[2];
  int n_threads = INTEGER(sexp_opts)[3];
  int gram      = !isNull(sexp_ga);

  if (n < 1 || n_perm < 0 || n_threads < 1 ||
      (gram  && (isNull(sexp_gb) || nrows(sexp_ga) != n || ncols(sexp_ga) != n ||
                 nrows(sexp_gb) != n || ncols(sexp_gb) != n)) ||
      (!gram && (isNull(sexp_fa) || isNull(sexp_fb) ||
                 ncols(sexp_fa) != n || ncols(sexp_fb) != n)))
    error("Invalid arguments to C_coinertia_rv()."); // # nocov

  perm_source_t ps;
  perm_source_init(&ps, n, sexp_perms, R_NilValue, seed);

  SEXP sexp_num = PROTECT(allocVector(REALSXP, n_perm + 1));
  coinertia_rv(
    gram ? NULL : REAL(sexp_fa),
    gram ? NULL : REAL(sexp_fb),
    gram ? 0 : nrows(sexp_fa),
    gram ? 0 : nrows(sexp_fb),
    gram ? REAL(sexp_ga) : NULL,
    gram ? REAL(sexp_gb) : NULL,
    n, &ps, n_perm, n_threads, REAL(sexp_num) );

  UNPROTECT(1);
  return sexp_num;
}
