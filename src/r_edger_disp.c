// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/edger_disp.c.

#include "mieco.h"
#include "edger_disp.h"


//======================================================
// C_edger_disp(counts, margin, norm, X, Xred, group,
// pair, filter, cpus): estimateDisp() and then glmLRT()
// (group NULL) or exactTest() (group: 0-based integer
// per sample; pair: the two groups compared, 0-based).
// Returns list(keep (D), lib_size, norm_factors (n),
// ave_log_cpm (G, at the common dispersion), common,
// trended, tagwise (G), prior_df, prior_n, span, n_used,
// and for glmLRT(): lr (G x K), coef (G x p), deviance
// (G); for exactTest(): p_value, log_fc (G)).
//======================================================
SEXP C_edger_disp(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_norm, SEXP sexp_X,
    SEXP sexp_Xred, SEXP sexp_group, SEXP sexp_pair, SEXP sexp_filter,
    SEXP sexp_n_threads ) {

  int norm   = asInteger(sexp_norm);
  int filter = asLogical(sexp_filter);
  int n_thr  = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;
  int classic = !isNull(sexp_group);

  SEXP dims = getAttrib(sexp_X, R_DimSymbol);
  int n_X = INTEGER(dims)[0], p = INTEGER(dims)[1];

  lim_prep_t pp;
  lim_prepare(sexp_counts, sexp_margin, norm, REAL(sexp_X), p, filter, n_thr, &pp);
  int n = pp.n, D = pp.D, G = pp.G;
  if (n_X != n) error("The design must have one row per sample.");  // # nocov

  int K = classic ? 0 : LENGTH(sexp_Xred);
  const double **Xred  = (const double **) R_alloc((size_t) K + 1, sizeof(double *));
  int           *p_red = (int *)           R_alloc((size_t) K + 1, sizeof(int));
  for (int k = 0; k < K; k++) {
    SEXP Xk  = VECTOR_ELT(sexp_Xred, k);
    Xred[k]  = REAL(Xk);
    p_red[k] = INTEGER(getAttrib(Xk, R_DimSymbol))[1];
  }

  const char *nms[] = {
    "keep", "lib_size", "norm_factors", "ave_log_cpm", "common", "trended",
    "tagwise", "prior_df", "prior_n", "span", "n_used", "lr", "coef",
    "deviance", "p_value", "log_fc", "used", "sq_var", "sq_df", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, nms));
  SEXP s_keep = allocVector(LGLSXP, D);  SET_VECTOR_ELT(result, 0, s_keep);
  SEXP s_L    = allocVector(REALSXP, n); SET_VECTOR_ELT(result, 1, s_L);
  SEXP s_nf   = allocVector(REALSXP, n); SET_VECTOR_ELT(result, 2, s_nf);
  SEXP s_ave  = allocVector(REALSXP, G); SET_VECTOR_ELT(result, 3, s_ave);
  SEXP s_tr   = allocVector(REALSXP, G); SET_VECTOR_ELT(result, 5, s_tr);
  SEXP s_tag  = allocVector(REALSXP, G); SET_VECTOR_ELT(result, 6, s_tag);
  for (int f = 0; f < D; f++) LOGICAL(s_keep)[f] = pp.keep[f];
  memcpy(REAL(s_L),  pp.L,  (size_t) n * sizeof(double));
  memcpy(REAL(s_nf), pp.nf, (size_t) n * sizeof(double));

  edger_disp_out_t out;
  memset(&out, 0, sizeof(out));
  out.ave_log_cpm = REAL(s_ave);
  out.trended     = REAL(s_tr);
  out.tagwise     = REAL(s_tag);
  if (!classic) {
    SEXP s_lr   = allocMatrix(REALSXP, G, K); SET_VECTOR_ELT(result, 11, s_lr);
    SEXP s_coef = allocMatrix(REALSXP, G, p); SET_VECTOR_ELT(result, 12, s_coef);
    SEXP s_dev  = allocVector(REALSXP, G);    SET_VECTOR_ELT(result, 13, s_dev);
    out.lr = REAL(s_lr); out.coef = REAL(s_coef); out.deviance = REAL(s_dev);
  }
  else {
    SEXP s_p  = allocVector(REALSXP, G); SET_VECTOR_ELT(result, 14, s_p);
    SEXP s_fc = allocVector(REALSXP, G); SET_VECTOR_ELT(result, 15, s_fc);
    out.p_value = REAL(s_p); out.log_fc = REAL(s_fc);
  }
  SEXP s_used = allocVector(LGLSXP, G); SET_VECTOR_ELT(result, 16, s_used);
  out.used = LOGICAL(s_used);

  edger_disp(
    &pp, REAL(sexp_X), p, K, Xred, p_red,
    classic ? INTEGER(sexp_group) : NULL,
    classic ? INTEGER(sexp_pair)  : NULL, n_thr, &out );

  SEXP s_sv = allocVector(REALSXP, out.n_used); SET_VECTOR_ELT(result, 17, s_sv);
  SEXP s_sd = allocVector(REALSXP, out.n_used); SET_VECTOR_ELT(result, 18, s_sd);
  memcpy(REAL(s_sv), out.sq_var, (size_t) out.n_used * sizeof(double));
  memcpy(REAL(s_sd), out.sq_df,  (size_t) out.n_used * sizeof(double));

  SET_VECTOR_ELT(result, 4, ScalarReal(out.common));
  SET_VECTOR_ELT(result, 7, ScalarReal(out.prior_df));
  SET_VECTOR_ELT(result, 8, ScalarReal(out.prior_n));
  SET_VECTOR_ELT(result, 9, ScalarReal(out.span));
  SET_VECTOR_ELT(result, 10, ScalarInteger(out.n_used));

  UNPROTECT(1);
  return result;
}


// For the tests: dg_locfit0() of each column of Y (n x m) over x.
SEXP C_edger_locfit(SEXP sexp_x, SEXP sexp_Y, SEXP sexp_span) {
  int n = LENGTH(sexp_x), m = INTEGER(getAttrib(sexp_Y, R_DimSymbol))[1];
  double *Yr = (double *) R_alloc((size_t) n * m, sizeof(double));
  double *Fr = (double *) R_alloc((size_t) n * m, sizeof(double));
  for (int i = 0; i < n; i++) for (int j = 0; j < m; j++) Yr[(size_t) i * m + j] = REAL(sexp_Y)[i + (size_t) n * j];
  dg_locfit0(n, REAL(sexp_x), m, Yr, asReal(sexp_span), Fr);
  SEXP out = PROTECT(allocMatrix(REALSXP, n, m));
  for (int i = 0; i < n; i++) for (int j = 0; j < m; j++) REAL(out)[i + (size_t) n * j] = Fr[(size_t) i * m + j];
  UNPROTECT(1);
  return out;
}
