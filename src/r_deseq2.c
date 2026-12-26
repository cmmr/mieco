// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/deseq2.c.

#include "mieco.h"
#include "deseq2.h"


// The table by feature, the size factors, the design and the controls (ctl:
// min_disp, max_disp, minmu, lam, beta_tol, maxit, linear_mu).
static void ds_data (
    deseq2_data_t *d, da_table_t *tab, SEXP sexp_counts, SEXP sexp_margin,
    SEXP sexp_sf, SEXP sexp_X, SEXP sexp_ctl, int n_thr ) {

  da_table_init(sexp_counts, sexp_margin, 0, 0, n_thr, tab);
  int n = tab->n;
  if (nrows(sexp_X) != n || length(sexp_sf) != n)  // # nocov start
    error("The design and size factors must have one row per sample.");  // # nocov end

  d->tab = tab;
  d->sf  = REAL(sexp_sf);
  d->X   = REAL(sexp_X);
  d->P   = ncols(sexp_X);
  d->ctl = REAL(sexp_ctl);
}


// ctl: min_disp, max_disp, minmu, lam, beta_tol, maxit, linear_mu.
// Returns list(base_mean, base_var, disp_gene, all_zero, disp_init, iter).
SEXP C_deseq2_gene (
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_sf, SEXP sexp_X, SEXP sexp_ctl,
    SEXP sexp_n_threads ) {

  int n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;
  da_table_t tab;
  deseq2_data_t d;
  ds_data(&d, &tab, sexp_counts, sexp_margin, sexp_sf, sexp_X, sexp_ctl, n_thr);
  int D = tab.D;

  const char *nms[] = { "base_mean", "base_var", "disp_gene", "all_zero", "disp_init", "iter", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, nms));
  SEXP s_m = allocVector(REALSXP, D); SET_VECTOR_ELT(result, 0, s_m);
  SEXP s_v = allocVector(REALSXP, D); SET_VECTOR_ELT(result, 1, s_v);
  SEXP s_d = allocVector(REALSXP, D); SET_VECTOR_ELT(result, 2, s_d);
  SEXP s_z = allocVector(LGLSXP,  D); SET_VECTOR_ELT(result, 3, s_z);
  SEXP s_i = allocVector(REALSXP, D); SET_VECTOR_ELT(result, 4, s_i);
  SEXP s_t = allocVector(INTSXP,  D); SET_VECTOR_ELT(result, 5, s_t);

  deseq2_gene(
    &d, n_thr, REAL(s_m), REAL(s_v), REAL(s_d), LOGICAL(s_z), REAL(s_i),
    INTEGER(s_t) );

  UNPROTECT(1);
  return result;
}


// disp: the gene-wise (fixed = FALSE) or final (TRUE) dispersions;
// log_trend: the trend's log at each feature (NULL when fixed); prior:
// c(prior_var, outlier_log, cooks_cutoff, min_replicates, want_cooks);
// X0: the reduced design or NULL; C: P x K contrasts (K >= 0).
SEXP C_deseq2_fit (
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_sf, SEXP sexp_X, SEXP sexp_ctl,
    SEXP sexp_disp, SEXP sexp_log_trend, SEXP sexp_fixed, SEXP sexp_prior,
    SEXP sexp_X0, SEXP sexp_C, SEXP sexp_n_threads ) {

  int n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;
  da_table_t tab;
  deseq2_data_t d;
  ds_data(&d, &tab, sexp_counts, sexp_margin, sexp_sf, sexp_X, sexp_ctl, n_thr);
  int D = tab.D, n = tab.n, P = d.P;

  double *pr = REAL(sexp_prior);
  int     K  = ncols(sexp_C);

  const char *nms[] = {
    "disp_map", "dispersion", "disp_outlier", "beta", "se", "contrast",
    "contrast_se", "deviance", "converged", "iter", "max_cooks", "n_replace",
    "deviance0", "converged0", "cooks", "iter_map", "n_above", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, nms));
  SEXP s;
  deseq2_fit_t out;
  memset(&out, 0, sizeof(out));
  s = allocVector(REALSXP, D);    SET_VECTOR_ELT(result, 0, s);  out.disp_map = REAL(s);
  s = allocVector(REALSXP, D);    SET_VECTOR_ELT(result, 1, s);  out.dispersion = REAL(s);
  s = allocVector(LGLSXP, D);     SET_VECTOR_ELT(result, 2, s);  out.disp_outlier = LOGICAL(s);
  s = allocMatrix(REALSXP, D, P); SET_VECTOR_ELT(result, 3, s);  out.beta = REAL(s);
  s = allocMatrix(REALSXP, D, P); SET_VECTOR_ELT(result, 4, s);  out.se = REAL(s);
  s = allocMatrix(REALSXP, D, K); SET_VECTOR_ELT(result, 5, s);  out.contrast = REAL(s);
  s = allocMatrix(REALSXP, D, K); SET_VECTOR_ELT(result, 6, s);  out.contrast_se = REAL(s);
  s = allocVector(REALSXP, D);    SET_VECTOR_ELT(result, 7, s);  out.deviance = REAL(s);
  s = allocVector(LGLSXP, D);     SET_VECTOR_ELT(result, 8, s);  out.converged = LOGICAL(s);
  s = allocVector(INTSXP, D);     SET_VECTOR_ELT(result, 9, s);  out.iter = INTEGER(s);
  s = allocVector(REALSXP, D);    SET_VECTOR_ELT(result, 10, s); out.max_cooks = REAL(s);
  s = allocVector(INTSXP, D);     SET_VECTOR_ELT(result, 11, s); out.n_replace = INTEGER(s);
  if (!isNull(sexp_X0)) {
    s = allocVector(REALSXP, D);  SET_VECTOR_ELT(result, 12, s); out.deviance0 = REAL(s);
    s = allocVector(LGLSXP, D);   SET_VECTOR_ELT(result, 13, s); out.converged0 = LOGICAL(s);
  }
  if ((int) pr[4]) {
    s = allocMatrix(REALSXP, n, D); SET_VECTOR_ELT(result, 14, s); out.cooks = REAL(s);
  }
  s = allocVector(INTSXP, D);     SET_VECTOR_ELT(result, 15, s); out.iter_map = INTEGER(s);
  s = allocVector(INTSXP, D);     SET_VECTOR_ELT(result, 16, s); out.n_above = INTEGER(s);

  deseq2_fit(
    &d, REAL(sexp_disp),
    isNull(sexp_log_trend) ? NULL : REAL(sexp_log_trend),
    asLogical(sexp_fixed), pr,
    isNull(sexp_X0) ? NULL : REAL(sexp_X0),
    isNull(sexp_X0) ? 0    : ncols(sexp_X0),
    REAL(sexp_C), K, n_thr, &out );

  UNPROTECT(1);
  return result;
}


// The counts of features idx (1-based) as an n x m matrix.
SEXP C_deseq2_columns (SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_idx) {
  da_table_t tab;
  da_table_init(sexp_counts, sexp_margin, 0, 0, 1, &tab);
  int n = tab.n, m = length(sexp_idx);
  SEXP out = PROTECT(allocMatrix(REALSXP, n, m));
  deseq2_columns(&tab, INTEGER(sexp_idx), m, REAL(out));
  UNPROTECT(1);
  return out;
}


// Per feature, whether it is non-zero in any sample where `use` is TRUE.
SEXP C_deseq2_nonzero (SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_use) {
  da_table_t tab;
  da_table_init(sexp_counts, sexp_margin, 0, 0, 1, &tab);
  SEXP out = PROTECT(allocVector(LGLSXP, tab.D));
  deseq2_nonzero(&tab, LOGICAL(sexp_use), LOGICAL(out));
  UNPROTECT(1);
  return out;
}


// mle: D x P coefficients (natural log) to start from; disp: D final
// dispersions; coef: the shrunk column (1-based); scale: the Cauchy
// scale. Returns list(map, sd) of that coefficient (natural log).
SEXP C_deseq2_shrink (
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_sf, SEXP sexp_X, SEXP sexp_ctl,
    SEXP sexp_mle, SEXP sexp_disp, SEXP sexp_coef, SEXP sexp_scale,
    SEXP sexp_n_threads ) {

  int n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;
  da_table_t tab;
  deseq2_data_t d;
  ds_data(&d, &tab, sexp_counts, sexp_margin, sexp_sf, sexp_X, sexp_ctl, n_thr);
  int D = tab.D;

  const char *nms[] = { "map", "sd", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, nms));
  SEXP s_m = allocVector(REALSXP, D); SET_VECTOR_ELT(result, 0, s_m);
  SEXP s_s = allocVector(REALSXP, D); SET_VECTOR_ELT(result, 1, s_s);

  deseq2_shrink(
    &d, REAL(sexp_mle), REAL(sexp_disp), asInteger(sexp_coef),
    asReal(sexp_scale), n_thr, REAL(s_m), REAL(s_s) );

  UNPROTECT(1);
  return result;
}


// norm = 'iterate', one update of the size factors (see deseq2_iterate_sf()).
SEXP C_deseq2_iterate_sf (
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_sf, SEXP sexp_disp, SEXP sexp_q,
    SEXP sexp_quant ) {

  da_table_t tab;
  da_table_init(sexp_counts, sexp_margin, 0, 0, 1, &tab);
  SEXP out = PROTECT(allocVector(REALSXP, tab.n));
  deseq2_iterate_sf(
    &tab, REAL(sexp_sf), REAL(sexp_disp), REAL(sexp_q), asReal(sexp_quant),
    REAL(out) );
  UNPROTECT(1);
  return out;
}


// Each sample's total count.
SEXP C_deseq2_sample_totals (SEXP sexp_counts, SEXP sexp_margin) {
  da_table_t tab;
  da_table_init(sexp_counts, sexp_margin, 0, 0, 1, &tab);
  SEXP out = PROTECT(allocVector(REALSXP, tab.n));
  deseq2_sample_totals(&tab, REAL(out));
  UNPROTECT(1);
  return out;
}


// The Cox-Reid adjusted profile log likelihood of each feature (with the
// initial mu of pass A) at dispersions `disp`, and its derivative in
// log(a): list(value, slope). For the tests: mieco's maximum is never
// below the references' estimates.
SEXP C_deseq2_cr (
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_sf, SEXP sexp_X, SEXP sexp_ctl,
    SEXP sexp_disp ) {
  da_table_t tab;
  deseq2_data_t d;
  ds_data(&d, &tab, sexp_counts, sexp_margin, sexp_sf, sexp_X, sexp_ctl, 1);
  int D = tab.D;
  const char *nms[] = { "value", "slope", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, nms));
  SEXP s_v = allocVector(REALSXP, D); SET_VECTOR_ELT(result, 0, s_v);
  SEXP s_s = allocVector(REALSXP, D); SET_VECTOR_ELT(result, 1, s_s);
  deseq2_cr(&d, REAL(sexp_disp), REAL(s_v), REAL(s_s));
  UNPROTECT(1);
  return result;
}


// The steps between the passes (core/deseq2_steps.c), by number: 0, the trend
// of the dispersions (args: disp, m, zero, mean), list(status, coef, values);
// 1, their prior (disp, trend, zero, df), c(var_log, prior_var); 2, independent
// filtering (p, m, alpha, method), list(p_adjusted, threshold, thetas,
// rejections, at (from 0)); 3, the prior scale of the shrinkage (b, s).
SEXP C_deseq2_steps (SEXP sexp_step, SEXP sexp_args) {

#define ARG(k) VECTOR_ELT(sexp_args, k)
  const double *a = REAL(ARG(0)), *b = REAL(ARG(1));
  int  D = LENGTH(ARG(0));
  SEXP out;

  switch (asInteger(sexp_step)) {

    case 0: {
      const char *nms[] = { "status", "coef", "values", "" };
      out = PROTECT(mkNamed(VECSXP, nms));
      SET_VECTOR_ELT(out, 1, allocVector(REALSXP, 2));
      SET_VECTOR_ELT(out, 2, allocVector(REALSXP, D));
      SET_VECTOR_ELT(out, 0, ScalarInteger(deseq2_trend(
        a, b, LOGICAL(ARG(2)), D, asLogical(ARG(3)), REAL(VECTOR_ELT(out, 1)), REAL(VECTOR_ELT(out, 2)))));
      break;
    }

    case 1:
      out = PROTECT(allocVector(REALSXP, 2));
      deseq2_prior(a, b, LOGICAL(ARG(2)), D, asInteger(ARG(3)), REAL(out), REAL(out) + 1);
      break;

    case 2: {
      const char *nms[] = { "p_adjusted", "threshold", "thetas", "rejections", "at", "" };
      double theta[DESEQ2_THETAS], rej[DESEQ2_THETAS], cut;
      int    at;
      out = PROTECT(mkNamed(VECSXP, nms));
      SET_VECTOR_ELT(out, 0, allocVector(REALSXP, D));
      int n = deseq2_filter(a, b, D, asReal(ARG(2)), mi_p_adjust_method(CHAR(asChar(ARG(3)))), REAL(VECTOR_ELT(out, 0)), &cut, theta, rej, &at);
      SET_VECTOR_ELT(out, 1, ScalarReal(cut));
      SET_VECTOR_ELT(out, 2, allocVector(REALSXP, n));
      SET_VECTOR_ELT(out, 3, allocVector(REALSXP, n));
      if (n) {
        memcpy(REAL(VECTOR_ELT(out, 2)), theta, (size_t) n * sizeof(double));
        memcpy(REAL(VECTOR_ELT(out, 3)), rej,   (size_t) n * sizeof(double));
      }
      SET_VECTOR_ELT(out, 4, ScalarInteger(at));
      break;
    }

    default:
      out = PROTECT(ScalarReal(deseq2_prior_scale(a, b, D)));
  }
#undef ARG

  UNPROTECT(1);
  return out;
}
