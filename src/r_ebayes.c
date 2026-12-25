// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/ebayes.c.

#include "mieco.h"
#include "ebayes.h"


// squeezeVar(var, df, covariate, method): list(var_post, var_prior,
// df_prior, flags, df_outlier). df: length 1 or G; covariate NULL or G;
// method EB_FIT_LEGACY, EB_FIT_UNEQUAL_DF1 or EB_FIT_UNEQUAL_DF1_ROBUST
// (df_prior then per value, and df_outlier).
SEXP C_ebayes_squeeze(SEXP sexp_var, SEXP sexp_df, SEXP sexp_cov, SEXP sexp_method) {

  int G = LENGTH(sexp_var);
  const double *df = REAL(sexp_df);
  if (LENGTH(sexp_df) != G) {
    double *d = (double *) R_alloc((size_t) G + 1, sizeof(double));
    for (int g = 0; g < G; g++) d[g] = df[0];
    df = d;
  }
  const double *cov = isNull(sexp_cov) ? NULL : REAL(sexp_cov);

  const char *nms[] = { "var_post", "var_prior", "df_prior", "flags", "df_outlier", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, nms));
  SEXP s_post  = allocVector(REALSXP, G);             SET_VECTOR_ELT(result, 0, s_post);
  SEXP s_prior = allocVector(REALSXP, cov ? G : 1);   SET_VECTOR_ELT(result, 1, s_prior);
  int method = asInteger(sexp_method), flags = 0;
  if (method == EB_FIT_UNEQUAL_DF1_ROBUST) {
    SEXP s_d0 = allocVector(REALSXP, G);              SET_VECTOR_ELT(result, 2, s_d0);
    double dout;
    flags = eb_squeeze_var_robust(G, REAL(sexp_var), df, cov, REAL(s_post), REAL(s_prior), REAL(s_d0), &dout);
    SET_VECTOR_ELT(result, 4, ScalarReal(dout));
  }
  else {
    double d0;
    flags = eb_squeeze_var(G, REAL(sexp_var), df, cov, method, REAL(s_post), REAL(s_prior), &d0);
    SET_VECTOR_ELT(result, 2, ScalarReal(d0));
  }
  SET_VECTOR_ELT(result, 3, ScalarInteger(flags));

  UNPROTECT(1);
  return result;
}


// fitFDist(x, df1, covariate): list(scale, df2, flags).
SEXP C_ebayes_fit_fdist(SEXP sexp_x, SEXP sexp_df1, SEXP sexp_cov) {

  int G = LENGTH(sexp_x);
  const double *cov = isNull(sexp_cov) ? NULL : REAL(sexp_cov);
  const char *nms[] = { "scale", "df2", "flags", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, nms));
  SEXP s_scale = allocVector(REALSXP, cov ? G : 1); SET_VECTOR_ELT(result, 0, s_scale);
  double d2;
  int flags = eb_fit_fdist(G, REAL(sexp_x), REAL(sexp_df1), cov, REAL(s_scale), &d2);
  SET_VECTOR_ELT(result, 1, ScalarReal(d2));
  SET_VECTOR_ELT(result, 2, ScalarInteger(flags));
  UNPROTECT(1);
  return result;
}


// eb_trigamma_inverse() (what = 0) or eb_logmdigamma() (what = 1) of
// each x, for the tests.
SEXP C_ebayes_special(SEXP sexp_x, SEXP sexp_what) {
  int n = LENGTH(sexp_x), what = asInteger(sexp_what);
  SEXP out = PROTECT(allocVector(REALSXP, n));
  for (int i = 0; i < n; i++) {
    double x = REAL(sexp_x)[i];
    REAL(out)[i] = what == 0 ? eb_trigamma_inverse(x) : eb_logmdigamma(x);
  }
  UNPROTECT(1);
  return out;
}


// eBayes(): moderated t (G x P) and df_total (G) from coef and
// stdev_unscaled (G x P), df_residual and var_post (G) and df_prior; and
// the moderated F of the columns f_cols (0-based; empty: none), whose
// correlation is chol (lower triangular, q x q). Returns list(t,
// df_total, f).
SEXP C_ebayes_moderate(
    SEXP sexp_coef, SEXP sexp_sdu, SEXP sexp_df, SEXP sexp_var_post,
    SEXP sexp_df_prior, SEXP sexp_f_cols, SEXP sexp_chol ) {

  int G = nrows(sexp_coef), P = ncols(sexp_coef), q = LENGTH(sexp_f_cols);
  const char *nms[] = { "t", "df_total", "f", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, nms));
  SEXP s_t  = allocMatrix(REALSXP, G, P); SET_VECTOR_ELT(result, 0, s_t);
  SEXP s_dt = allocVector(REALSXP, G);    SET_VECTOR_ELT(result, 1, s_dt);
  SEXP s_f  = allocVector(REALSXP, q ? G : 0); SET_VECTOR_ELT(result, 2, s_f);

  eb_moderated_t(
    G, P, REAL(sexp_coef), REAL(sexp_sdu), REAL(sexp_df), REAL(sexp_var_post),
    asReal(sexp_df_prior), REAL(s_t), REAL(s_dt) );

  if (q) eb_moderated_f_all(G, q, INTEGER(sexp_f_cols), REAL(s_t), REAL(sexp_chol), REAL(s_f));

  UNPROTECT(1);
  return result;
}


// The weighted lowess eb_wlowess() (limma's weightedLowess(), iterations
// = 1), for the tests: fitted values at x.
SEXP C_ebayes_wlowess(SEXP sexp_x, SEXP sexp_y, SEXP sexp_w, SEXP sexp_span, SEXP sexp_npts) {
  int n = LENGTH(sexp_x);
  SEXP out = PROTECT(allocVector(REALSXP, n));
  eb_wlowess(REAL(sexp_x), REAL(sexp_y), REAL(sexp_w), n, asReal(sexp_span),
             asInteger(sexp_npts), REAL(out));
  UNPROTECT(1);
  return out;
}


// fitFDistUnequalDF1(x, df1, covariate, prior.weights, robust):
// list(scale, df2, df2_shrunk, df2_outlier), for tests.
SEXP C_ebayes_fit_ud1(SEXP sexp_x, SEXP sexp_df1, SEXP sexp_cov, SEXP sexp_pw, SEXP sexp_robust) {
  int G = LENGTH(sexp_x);
  const double *cov = isNull(sexp_cov) ? NULL : REAL(sexp_cov);
  const double *pw  = isNull(sexp_pw)  ? NULL : REAL(sexp_pw);
  const char *nms[] = { "scale", "df2", "df2_shrunk", "df2_outlier", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, nms));
  SEXP s_scale = allocVector(REALSXP, cov ? G : 1); SET_VECTOR_ELT(result, 0, s_scale);
  SEXP s_shr   = allocVector(REALSXP, G);           SET_VECTOR_ELT(result, 2, s_shr);
  double d2, d2o = R_NaN;
  if (asLogical(sexp_robust) == 1)
    eb_fit_fdist_unequal_df1_robust(G, REAL(sexp_x), REAL(sexp_df1), cov, REAL(s_scale), &d2, REAL(s_shr), &d2o);
  else {
    eb_fit_fdist_unequal_df1(G, REAL(sexp_x), REAL(sexp_df1), cov, pw, REAL(s_scale), &d2);
    for (int g = 0; g < G; g++) REAL(s_shr)[g] = d2;
  }
  SET_VECTOR_ELT(result, 1, ScalarReal(d2));
  SET_VECTOR_ELT(result, 3, ScalarReal(d2o));
  UNPROTECT(1);
  return result;
}
