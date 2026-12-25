// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/procrustes.c.

#include "mieco.h"
#include "procrustes.h"


//======================================================
// x, y:    k x n matrices (so each sample's coordinates
//          are contiguous): the target and the
//          configuration permuted, centred, scaled to unit
//          sum of squares, and zero-padded to k rows.
// perms:   n x n_perm integer matrix of 0-based
//          permutations, or NULL for random ones.
// strata:  Each sample's stratum, 0 .. n_strata - 1, or NULL.
// opts:    c(n_perm, seed, n_threads).
//
// Returns the n_perm + 1 values of r, the first for the
// observed samples.
//======================================================
SEXP C_protest(
    SEXP sexp_x, SEXP sexp_y, SEXP sexp_perms, SEXP sexp_strata,
    SEXP sexp_opts ) {

  int k         = nrows(sexp_x);
  int n         = ncols(sexp_x);
  int n_perm    = INTEGER(sexp_opts)[0];
  int seed      = INTEGER(sexp_opts)[1];
  int n_threads = INTEGER(sexp_opts)[2];

  if (n < 1 || k < 1 || n_perm < 0 || n_threads < 1 ||
      nrows(sexp_y) != k || ncols(sexp_y) != n)
    error("Invalid arguments to C_protest()."); // # nocov

  perm_source_t ps;
  perm_source_init(&ps, n, sexp_perms, sexp_strata, seed);

  SEXP sexp_r = PROTECT(allocVector(REALSXP, n_perm + 1));
  procrustes_protest(
    REAL(sexp_x), REAL(sexp_y), k, n, &ps, n_perm, n_threads, REAL(sexp_r) );

  UNPROTECT(1);
  return sexp_r;
}
