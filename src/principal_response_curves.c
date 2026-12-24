// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/principal_response_curves.c.

#include "mieco.h"
#include "principal_response_curves.h"


//======================================================
// counts, margin, norm, pseudocount: as for C_rda().
// x:      n x m design columns (centred; without
//         conditions, orthonormal), as design_basis()
//         gives them.
// qz:     n x pz orthonormal basis of the conditions, or
//         NULL.
// perms:  n x n_perm 0-based permutations, or NULL.
// strata: 0-based codes, or NULL.
// ints:   c(n_perm, seed, n_threads).
//
// Returns list(stats = 2 x (n_perm + 1) matrix of lambda1
// and trace(C), sums of squares (not divided by n - 1),
// column 1 the observed; total = trace(A' A); ss_z = the
// conditions' sum of squares).
//======================================================
SEXP C_prc_perm(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_norm, SEXP sexp_pseudocount,
    SEXP sexp_x, SEXP sexp_qz, SEXP sexp_perms, SEXP sexp_strata, SEXP sexp_ints ) {

  int    norm        = asInteger(sexp_norm);
  double pseudocount = asReal(sexp_pseudocount);
  int    n_perm      = INTEGER(sexp_ints)[0];
  int    seed        = INTEGER(sexp_ints)[1];
  int    n_threads   = INTEGER(sexp_ints)[2];
  int    m           = ncols(sexp_x);

  if (n_perm < 0 || n_threads < 1 || m < 1)
    error("Invalid arguments to C_prc_perm()."); // # nocov

  init_n_ptrs(10);

  pca_table_t tbl;
  double total = pca_table_init(
    sexp_counts, sexp_margin, norm, pseudocount, 0, n_threads, &tbl );

  int n = tbl.n;

  if (nrows(sexp_x) != n || (!isNull(sexp_qz) && nrows(sexp_qz) != n)) {
    free_all();                                  // # nocov
    error("Invalid arguments to C_prc_perm()."); // # nocov
  }

  perm_source_t ps;
  perm_source_init(&ps, n, sexp_perms, sexp_strata, seed);

  SEXP sexp_stats = PROTECT(allocMatrix(REALSXP, 2, n_perm + 1));
  double ss_z = prc_perm(
    &tbl, REAL(sexp_x), m,
    isNull(sexp_qz) ? NULL : REAL(sexp_qz),
    isNull(sexp_qz) ? 0 : ncols(sexp_qz),
    &ps, n_perm, n_threads, REAL(sexp_stats) );

  const char *names[] = { "stats", "total", "ss_z", "" };
  SEXP sexp_result = PROTECT(mkNamed(VECSXP, names));
  SET_VECTOR_ELT(sexp_result, 0, sexp_stats);
  SET_VECTOR_ELT(sexp_result, 1, ScalarReal(total));
  SET_VECTOR_ELT(sexp_result, 2, ScalarReal(ss_z));

  UNPROTECT(2);
  return sexp_result;
}
