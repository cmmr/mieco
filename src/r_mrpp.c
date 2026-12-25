// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/mrpp.c.

#include "mieco.h"
#include "mrpp.h"


//======================================================
// R interface.
//
// dm:     packed lower triangle of D (double), checked.
// n:      number of samples.
// grp:    each sample's group, 0 .. g - 1 (integer).
// coef:   c_g = w_g / (W P_g) for each group (double); 0
//         for groups left out of delta.
// perms:  n x n_perm integer matrix of 0-based permutations,
//         or NULL for random ones.
// strata: each sample's stratum, 0 .. n_strata - 1, or NULL.
// opts:   c(n_perm, seed, n_threads).
//
// Returns list(delta, class_sum): delta has n_perm + 1
// values, the observed one first; class_sum is S_g for the
// observed groups.
//======================================================
SEXP C_mrpp(
    SEXP sexp_dm, SEXP sexp_n, SEXP sexp_grp, SEXP sexp_coef,
    SEXP sexp_perms, SEXP sexp_strata, SEXP sexp_opts ) {

  int n         = asInteger(sexp_n);
  int n_perm    = INTEGER(sexp_opts)[0];
  int seed      = INTEGER(sexp_opts)[1];
  int n_threads = INTEGER(sexp_opts)[2];
  int g         = LENGTH(sexp_coef);

  if (n < 2 || n_perm < 0 || n_threads < 1 || g < 1 ||
      XLENGTH(sexp_dm) != (R_xlen_t) n * (n - 1) / 2 ||
      LENGTH(sexp_grp) != n)
    error("Invalid arguments to C_mrpp()."); // # nocov

  perm_source_t ps;
  perm_source_init(&ps, n, sexp_perms, sexp_strata, seed);

  SEXP sexp_cs    = PROTECT(allocVector(REALSXP, g));
  SEXP sexp_delta = PROTECT(allocVector(REALSXP, n_perm + 1));

  mrpp_deltas(
    n, REAL(sexp_dm), INTEGER(sexp_grp), g, REAL(sexp_coef),
    &ps, n_perm, n_threads, REAL(sexp_delta), REAL(sexp_cs) );

  const char *names[] = { "delta", "class_sum", "" };
  SEXP sexp_result = PROTECT(mkNamed(VECSXP, names));
  SET_VECTOR_ELT(sexp_result, 0, sexp_delta);
  SET_VECTOR_ELT(sexp_result, 1, sexp_cs);

  UNPROTECT(3);
  return sexp_result;
}
