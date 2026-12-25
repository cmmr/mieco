// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/limma.c.

#include "mieco.h"
#include "limma.h"


// Where a fit's results go: in the vectors of an R list.
typedef struct { double *coef, *sdu, *sigma, *df, *amean; } lim_out_t;


// The results' list, whose first elements are the fit's (D features).
static SEXP lim_result (int D, int P, lim_out_t *s) {

  const char *nms[] = {
    "coef", "stdev_unscaled", "sigma", "df", "amean", "rank",
    "keep", "lib_size", "norm_factors", "span", "voom_x", "voom_y",
    "line_x", "line_y", "voom_i", "weights", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, nms));
  SEXP s_coef = allocMatrix(REALSXP, D, P); SET_VECTOR_ELT(result, 0, s_coef);
  SEXP s_sdu  = allocMatrix(REALSXP, D, P); SET_VECTOR_ELT(result, 1, s_sdu);
  SEXP s_sig  = allocVector(REALSXP, D);    SET_VECTOR_ELT(result, 2, s_sig);
  SEXP s_df   = allocVector(REALSXP, D);    SET_VECTOR_ELT(result, 3, s_df);
  SEXP s_am   = allocVector(REALSXP, D);    SET_VECTOR_ELT(result, 4, s_am);
  s->coef  = REAL(s_coef);
  s->sdu   = REAL(s_sdu);
  s->sigma = REAL(s_sig);
  s->df    = REAL(s_df);
  s->amean = REAL(s_am);
  UNPROTECT(1);
  return result;
}


//======================================================
// filterByExpr() (filter = 1), the kept features' table by
// feature, and their effective library sizes, of a table
// of R's (see lim_prepare_table()): shared by limma_voom()
// and edger().
//======================================================
void lim_prepare (
    SEXP sexp_counts, SEXP sexp_margin, int norm, const double *Xd, int P,
    int filter, int n_thr, lim_prep_t *pp ) {

  init_n_ptrs(10);
  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);
  lim_prepare_table(em, norm, Xd, P, filter, n_thr, pp);
  free_all();
}


//======================================================
// limma(): lmFit() of the normalized table. Returns
// list(coef, stdev_unscaled (D x P), sigma, df, amean,
// rank).
//======================================================
SEXP C_limma(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_norm, SEXP sexp_pseudocount,
    SEXP sexp_X, SEXP sexp_n_threads ) {

  int n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;

  da_table_t tab;
  da_table_init(sexp_counts, sexp_margin, asInteger(sexp_norm), asReal(sexp_pseudocount), n_thr, &tab);

  SEXP dims = getAttrib(sexp_X, R_DimSymbol);
  if (INTEGER(dims)[0] != tab.n) error("The design must have one row per sample.");  // # nocov
  int P = INTEGER(dims)[1];

  lim_out_t s;
  SEXP result = PROTECT(lim_result(tab.D, P, &s));
  int rank = limma_fit(
    &tab, REAL(sexp_X), P, n_thr, s.coef, s.sdu, s.sigma, s.df, s.amean );
  SET_VECTOR_ELT(result, 5, ScalarInteger(rank));
  UNPROTECT(1);
  return result;
}


//======================================================
// limma_voom(): filterByExpr() (filter = 1), the
// effective library sizes of the kept features (norm: a
// size-factor code, or NORM_NONE), voom's weights, and
// the weighted fits of the kept features. span: NA for
// chooseLowessSpan(G, 50, 0.3, 1/3). Returns C_limma()'s
// list for the kept features, plus keep (D), lib_size,
// norm_factors (n), span, voom_x, voom_y (the curve's
// points: kept features with counts), line_x, line_y,
// voom_i (those points' features, 1-based among the
// kept), and with save_w, weights (G x n).
//======================================================
SEXP C_limma_voom(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_norm, SEXP sexp_X,
    SEXP sexp_filter, SEXP sexp_span, SEXP sexp_n_threads, SEXP sexp_save_w ) {

  int    norm   = asInteger(sexp_norm);
  int    filter = asLogical(sexp_filter);
  double span   = asReal(sexp_span);
  int    n_thr  = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;

  SEXP dims = getAttrib(sexp_X, R_DimSymbol);
  int n_X = INTEGER(dims)[0], P = INTEGER(dims)[1];

  lim_prep_t pp;
  lim_prepare(sexp_counts, sexp_margin, norm, REAL(sexp_X), P, filter, n_thr, &pp);
  int n = pp.n, D = pp.D, G = pp.G;
  int *keep = pp.keep;
  if (n_X != n) error("The design must have one row per sample.");  // # nocov
  SEXP sexp_L  = PROTECT(allocVector(REALSXP, n));
  SEXP sexp_nf = PROTECT(allocVector(REALSXP, n));
  memcpy(REAL(sexp_L), pp.L, (size_t) n * sizeof(double));
  memcpy(REAL(sexp_nf), pp.nf, (size_t) n * sizeof(double));

  lim_out_t s;
  SEXP result = PROTECT(lim_result(G, P, &s));
  SEXP s_w    = PROTECT(asLogical(sexp_save_w) == 1 ? allocMatrix(REALSXP, G, n) : R_NilValue);

  voom_curve_t cv;
  int rank = limma_voom_fit(
    &pp, REAL(sexp_X), P, span, n_thr, s.coef, s.sdu, s.sigma, s.df, s.amean,
    isNull(s_w) ? NULL : REAL(s_w), &cv );
  SET_VECTOR_ELT(result, 5, ScalarInteger(rank));

  SEXP s_vx = PROTECT(allocVector(REALSXP, cv.m));
  SEXP s_vy = PROTECT(allocVector(REALSXP, cv.m));
  SEXP s_vi = PROTECT(allocVector(INTSXP,  cv.m));
  SEXP s_lx = PROTECT(allocVector(REALSXP, cv.m));
  SEXP s_ly = PROTECT(allocVector(REALSXP, cv.m));
  memcpy(REAL(s_vx),    cv.x,      (size_t) cv.m * sizeof(double));
  memcpy(REAL(s_vy),    cv.y,      (size_t) cv.m * sizeof(double));
  memcpy(INTEGER(s_vi), cv.i,      (size_t) cv.m * sizeof(int));
  memcpy(REAL(s_lx),    cv.line_x, (size_t) cv.m * sizeof(double));
  memcpy(REAL(s_ly),    cv.line_y, (size_t) cv.m * sizeof(double));

  SEXP s_keep = PROTECT(allocVector(LGLSXP, D));
  for (int f = 0; f < D; f++) LOGICAL(s_keep)[f] = keep[f];

  SET_VECTOR_ELT(result,  6, s_keep);
  SET_VECTOR_ELT(result,  7, sexp_L);
  SET_VECTOR_ELT(result,  8, sexp_nf);
  SET_VECTOR_ELT(result,  9, ScalarReal(cv.span));
  SET_VECTOR_ELT(result, 10, s_vx);
  SET_VECTOR_ELT(result, 11, s_vy);
  SET_VECTOR_ELT(result, 12, s_lx);
  SET_VECTOR_ELT(result, 13, s_ly);
  SET_VECTOR_ELT(result, 14, s_vi);
  SET_VECTOR_ELT(result, 15, s_w);

  UNPROTECT(10);
  return result;
}
