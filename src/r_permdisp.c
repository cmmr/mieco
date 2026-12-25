// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/permdisp.c.

#include "mieco.h"
#include "permdisp.h"


//======================================================
// R interface.
//
// dm:   packed lower triangle of D (double).
// grp:  each sample's group, 0 .. n_groups - 1.
// opts: c(n_groups, median (0/1), n_threads).
//
// Returns list(z2, n_pos, n_neg, converged): z2 is each
// sample's signed squared distance to its group's centre
// (negative when the imaginary part is larger).
//======================================================
SEXP C_permdisp(SEXP sexp_dm, SEXP sexp_grp, SEXP sexp_opts) {

  int n         = length(sexp_grp);
  int ng        = INTEGER(sexp_opts)[0];
  int median    = INTEGER(sexp_opts)[1];
  int n_threads = INTEGER(sexp_opts)[2];

  if (n < 1 || ng < 1 || n_threads < 1 ||
      XLENGTH(sexp_dm) != (R_xlen_t) n * (n - 1) / 2)
    error("Invalid arguments to C_permdisp()."); // # nocov

  SEXP sexp_z2 = PROTECT(allocVector(REALSXP, n));
  int  n_pos, n_neg, converged;

  permdisp_dist(
    n, REAL(sexp_dm), INTEGER(sexp_grp), ng, median, n_threads,
    REAL(sexp_z2), &n_pos, &n_neg, &converged );

  const char *names[] = { "z2", "n_pos", "n_neg", "converged", "" };
  SEXP sexp_result = PROTECT(mkNamed(VECSXP, names));
  SET_VECTOR_ELT(sexp_result, 0, sexp_z2);
  SET_VECTOR_ELT(sexp_result, 1, ScalarInteger(n_pos));
  SET_VECTOR_ELT(sexp_result, 2, ScalarInteger(n_neg));
  SET_VECTOR_ELT(sexp_result, 3, ScalarLogical(converged));

  UNPROTECT(2);
  return sexp_result;
}


//======================================================
// R interface.
//
// res:    the residuals (each distance minus its group's
//         mean).
// z:      the distances.
// grp:    each sample's group, 0 .. n_groups - 1; every
//         group non-empty.
// perms:  n x n_perm integer matrix of 0-based
//         permutations, or NULL for random ones.
// strata: each sample's stratum, 0 .. n_strata - 1, or
//         NULL.
// opts:   c(n_groups, n_perm, seed, n_threads, pairwise).
//
// Returns list(f = n_perm F statistics, t = n_pairs x
// n_perm t statistics, or NULL).
//======================================================
SEXP C_permdisp_perm(
    SEXP sexp_res, SEXP sexp_z, SEXP sexp_grp, SEXP sexp_perms,
    SEXP sexp_strata, SEXP sexp_opts ) {

  int n         = length(sexp_grp);
  int ng        = INTEGER(sexp_opts)[0];
  int n_perm    = INTEGER(sexp_opts)[1];
  int seed      = INTEGER(sexp_opts)[2];
  int n_threads = INTEGER(sexp_opts)[3];
  int pairwise  = INTEGER(sexp_opts)[4];

  if (n < 1 || ng < 1 || n_perm < 0 || n_threads < 1 ||
      length(sexp_res) != n || length(sexp_z) != n)
    error("Invalid arguments to C_permdisp_perm()."); // # nocov

  perm_source_t ps;
  perm_source_init(&ps, n, sexp_perms, sexp_strata, seed);

  SEXP sexp_f = PROTECT(allocVector(REALSXP, n_perm));
  SEXP sexp_t = PROTECT(pairwise ? allocMatrix(REALSXP, ng * (ng - 1) / 2, n_perm) : R_NilValue);

  permdisp_perm(
    n, REAL(sexp_res), REAL(sexp_z), INTEGER(sexp_grp), ng,
    &ps, n_perm, pairwise, n_threads,
    REAL(sexp_f), pairwise ? REAL(sexp_t) : NULL );

  const char *names[] = { "f", "t", "" };
  SEXP sexp_result = PROTECT(mkNamed(VECSXP, names));
  SET_VECTOR_ELT(sexp_result, 0, sexp_f);
  SET_VECTOR_ELT(sexp_result, 1, sexp_t);

  UNPROTECT(3);
  return sexp_result;
}


//======================================================
// The spatial median of one group's points, for the
// spiders of plot_scatter() and plot_ternary().
//
// Y:  an m x r matrix (double, column-major), r >= 2.
// wt: NULL, or the m points' weights (double, > 0).
//
// Returns the median (length r).
//======================================================
SEXP C_spatial_median(SEXP sexp_Y, SEXP sexp_wt) {

  int m = nrows(sexp_Y), r = ncols(sexp_Y);
  const double *wt = isNull(sexp_wt) ? NULL : REAL(sexp_wt);

  SEXP sexp_med = PROTECT(allocVector(REALSXP, r));
  permdisp_median(REAL(sexp_Y), wt, m, r, REAL(sexp_med));

  UNPROTECT(1);
  return sexp_med;
}
