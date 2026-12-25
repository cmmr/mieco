// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/edger.c.

#include "mieco.h"
#include "edger.h"


//======================================================
// edger(): returns list(keep (D), lib_size, norm_factors
// (n), ave_log_cpm (G), dispersion, average_ql, s2, df,
// deviance (G),
// coef (G x p, natural log, with prior counts), lr (G x
// K), n_top (features used for the dispersion), and with
// details, unit_dev, unit_df, leverage, fitted (G x n).
// X: n x p; Xred: K reduced designs; dispersion: NA to
// estimate.
//======================================================
SEXP C_edger(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_norm, SEXP sexp_X,
    SEXP sexp_Xred, SEXP sexp_filter, SEXP sexp_disp, SEXP sexp_n_threads,
    SEXP sexp_details ) {

  int    norm    = asInteger(sexp_norm);
  int    filter  = asLogical(sexp_filter);
  double disp    = asReal(sexp_disp);
  int    n_thr   = asInteger(sexp_n_threads);
  int    details = asLogical(sexp_details) == 1;
  if (n_thr < 1) n_thr = 1;

  SEXP dims = getAttrib(sexp_X, R_DimSymbol);
  int n_X = INTEGER(dims)[0], p = INTEGER(dims)[1];

  lim_prep_t pp;
  lim_prepare(sexp_counts, sexp_margin, norm, REAL(sexp_X), p, filter, n_thr, &pp);
  int n = pp.n, D = pp.D, G = pp.G;
  if (n_X != n) error("The design must have one row per sample.");  // # nocov

  int K = LENGTH(sexp_Xred);
  const double **Xred  = (const double **) R_alloc((size_t) K + 1, sizeof(double *));
  int           *p_red = (int *)           R_alloc((size_t) K + 1, sizeof(int));
  for (int k = 0; k < K; k++) {
    SEXP Xk  = VECTOR_ELT(sexp_Xred, k);
    Xred[k]  = REAL(Xk);
    p_red[k] = INTEGER(getAttrib(Xk, R_DimSymbol))[1];
  }

  const char *nms[] = {
    "keep", "lib_size", "norm_factors", "ave_log_cpm", "dispersion",
    "average_ql", "s2", "df", "deviance", "coef", "lr", "n_top",
    "unit_dev", "unit_df", "leverage", "fitted", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, nms));
  SEXP s_keep = allocVector(LGLSXP, D);     SET_VECTOR_ELT(result, 0, s_keep);
  SEXP s_L    = allocVector(REALSXP, n);    SET_VECTOR_ELT(result, 1, s_L);
  SEXP s_nf   = allocVector(REALSXP, n);    SET_VECTOR_ELT(result, 2, s_nf);
  SEXP s_ave  = allocVector(REALSXP, G);    SET_VECTOR_ELT(result, 3, s_ave);
  SEXP s_s2   = allocVector(REALSXP, G);    SET_VECTOR_ELT(result, 6, s_s2);
  SEXP s_df   = allocVector(REALSXP, G);    SET_VECTOR_ELT(result, 7, s_df);
  SEXP s_dev  = allocVector(REALSXP, G);    SET_VECTOR_ELT(result, 8, s_dev);
  SEXP s_coef = allocMatrix(REALSXP, G, p); SET_VECTOR_ELT(result, 9, s_coef);
  SEXP s_lr   = allocMatrix(REALSXP, G, K); SET_VECTOR_ELT(result, 10, s_lr);
  for (int f = 0; f < D; f++) LOGICAL(s_keep)[f] = pp.keep[f];
  memcpy(REAL(s_L),  pp.L,  (size_t) n * sizeof(double));
  memcpy(REAL(s_nf), pp.nf, (size_t) n * sizeof(double));

  edger_out_t out;
  memset(&out, 0, sizeof(out));
  out.ave_log_cpm = REAL(s_ave);
  out.s2          = REAL(s_s2);
  out.df          = REAL(s_df);
  out.deviance    = REAL(s_dev);
  out.coef        = REAL(s_coef);
  out.lr          = REAL(s_lr);
  if (details) {
    for (int k = 12; k <= 15; k++) SET_VECTOR_ELT(result, k, allocMatrix(REALSXP, G, n));
    out.unit_dev = REAL(VECTOR_ELT(result, 12));
    out.unit_df  = REAL(VECTOR_ELT(result, 13));
    out.leverage = REAL(VECTOR_ELT(result, 14));
    out.fitted   = REAL(VECTOR_ELT(result, 15));
  }

  edger_fit(&pp, REAL(sexp_X), p, K, Xred, p_red, disp, n_thr, &out);

  SET_VECTOR_ELT(result, 4, ScalarReal(out.dispersion));
  SET_VECTOR_ELT(result, 5, ScalarReal(out.average_ql));
  SET_VECTOR_ELT(result, 11, ScalarInteger(out.n_top));

  UNPROTECT(1);
  return result;
}


//======================================================
// For the tests: the exact moments of the NB unit
// deviance at each m (table = 1: from the table).
//======================================================
SEXP C_edger_moments(SEXP sexp_m, SEXP sexp_phi, SEXP sexp_table) {
  int n = LENGTH(sexp_m);
  double phi = asReal(sexp_phi);
  const double *m = REAL(sexp_m);
  SEXP out = PROTECT(allocMatrix(REALSXP, n, 2));
  edger_moments(m, n, phi, asLogical(sexp_table) == 1, REAL(out));
  UNPROTECT(1);
  return out;
}
