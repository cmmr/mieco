// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/capda.c.

#include "mieco.h"
#include "capda.h"


//======================================================
// Q:      n x m double matrix, orthonormal centered
//         columns (the PCoA axes scaled to unit length).
// grp:    each sample's group, 0 .. g - 1 (integer).
// g:      number of groups.
// perms:  n x n_perm integer matrix of 0-based
//         permutations, or NULL for random ones.
// strata: each sample's stratum, 0 .. n_strata - 1, or
//         NULL.
// opts:   c(n_perm, seed, n_threads).
//
// Returns the trace for the observed groups, then for
// each permutation (length n_perm + 1).
//======================================================
SEXP C_capda_trace(
    SEXP sexp_Q, SEXP sexp_grp, SEXP sexp_g, SEXP sexp_perms,
    SEXP sexp_strata, SEXP sexp_opts ) {

  int n         = nrows(sexp_Q);
  int m         = ncols(sexp_Q);
  int g         = asInteger(sexp_g);
  int n_perm    = INTEGER(sexp_opts)[0];
  int seed      = INTEGER(sexp_opts)[1];
  int n_threads = INTEGER(sexp_opts)[2];

  if (!isReal(sexp_Q) || !isInteger(sexp_grp) || XLENGTH(sexp_grp) != n ||
      n < 2 || m < 1 || g < 1 || n_perm < 0 || n_threads < 1)
    error("Invalid arguments to C_capda_trace()."); // # nocov

  perm_source_t ps;
  perm_source_init(&ps, n, sexp_perms, sexp_strata, seed);

  SEXP sexp_out = PROTECT(allocVector(REALSXP, n_perm + 1));
  capda_trace(
    REAL(sexp_Q), n, m, INTEGER(sexp_grp), g, &ps, n_perm, n_threads,
    REAL(sexp_out) );

  UNPROTECT(1);
  return sexp_out;
}
