// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/fastancom.c.

#include "mieco.h"
#include "fastancom.h"


//======================================================
// R interface. X (n x P, full rank) with its intercept in
// column icol (0-based); cmp a list of comparisons, each
// list(L (P x q contrasts), A (q x q), crit); df = n - P;
// nref the size of the reference sets.
//
// Returns list(coef (D x P), W (D x m integer), est, se,
// stat (D x m; est and se NaN for q > 1, stat t for q = 1
// and F for q > 1), ref (m integer vectors, 1-based, in
// the order chosen), mean (D)).
//======================================================
SEXP C_fastancom(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_pseudocount, SEXP sexp_X,
    SEXP sexp_icol, SEXP sexp_cmp, SEXP sexp_nref, SEXP sexp_n_threads ) {

  int n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;

  da_table_t tab;
  da_table_init(sexp_counts, sexp_margin, 0, 0, n_thr, &tab);
  int n = tab.n, D = tab.D;

  SEXP dims = getAttrib(sexp_X, R_DimSymbol);
  if (INTEGER(dims)[0] != n) error("The design must have one row per sample.");  // # nocov
  int P = INTEGER(dims)[1];

  int m = length(sexp_cmp);
  int    *q    = (int *)    R_alloc((size_t) m, sizeof(int));
  const double **Ls = (const double **) R_alloc((size_t) m, sizeof(double *));
  const double **As = (const double **) R_alloc((size_t) m, sizeof(double *));
  double *crit = (double *) R_alloc((size_t) m, sizeof(double));
  for (int c = 0; c < m; c++) {
    SEXP cm = VECTOR_ELT(sexp_cmp, c);
    q[c]    = ncols(VECTOR_ELT(cm, 0));
    Ls[c]   = REAL(VECTOR_ELT(cm, 0));
    As[c]   = REAL(VECTOR_ELT(cm, 1));
    crit[c] = asReal(VECTOR_ELT(cm, 2));
  }

  const char *nms[] = { "coef", "W", "est", "se", "stat", "ref", "mean", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, nms));
  SEXP s_coef = allocMatrix(REALSXP, D, P); SET_VECTOR_ELT(result, 0, s_coef);
  SEXP s_W    = allocMatrix(INTSXP,  D, m); SET_VECTOR_ELT(result, 1, s_W);
  SEXP s_est  = allocMatrix(REALSXP, D, m); SET_VECTOR_ELT(result, 2, s_est);
  SEXP s_se   = allocMatrix(REALSXP, D, m); SET_VECTOR_ELT(result, 3, s_se);
  SEXP s_stat = allocMatrix(REALSXP, D, m); SET_VECTOR_ELT(result, 4, s_stat);
  SEXP s_ref  = allocVector(VECSXP, m);     SET_VECTOR_ELT(result, 5, s_ref);
  SEXP s_mean = allocVector(REALSXP, D);    SET_VECTOR_ELT(result, 6, s_mean);

  int nref = asInteger(sexp_nref);
  if (nref < 1) nref = 1;
  if (nref > D) nref = D;

  int **ref = (int **) R_alloc((size_t) m, sizeof(int *));
  for (int c = 0; c < m; c++) {
    SEXP s_r = allocVector(INTSXP, nref);
    SET_VECTOR_ELT(s_ref, c, s_r);
    ref[c] = INTEGER(s_r);
  }

  fastancom_fit(
    &tab, asReal(sexp_pseudocount), REAL(sexp_X), P, asInteger(sexp_icol),
    m, q, Ls, As, crit, nref, n_thr, REAL(s_coef), INTEGER(s_W),
    REAL(s_est), REAL(s_se), REAL(s_stat), ref, REAL(s_mean) );

  UNPROTECT(1);
  return result;
}
