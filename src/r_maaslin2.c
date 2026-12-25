// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/maaslin2.c.

#include "mieco.h"
#include "maaslin2.h"


//======================================================
// R interface.
//
//   counts, margin  The table (any supported class).
//   min_abundance   A value counts toward prevalence when
//                   above this.
//   min_samples     A feature is kept when more samples
//                   than this have such values,
//   min_variance    and its variance (n - 1) is above this.
//   norm            0 none, 1 percent (TSS), 2 clr (CLR),
//                   3 css (CSS), 4 tmm (TMM). css and tmm
//                   raise "m2_sample <code> <sample>" (1
//                   empty over the kept features, 2 a CSS
//                   factor that isn't positive), which R
//                   rewords with the sample's name.
//   transform       0 none, 1 log, 2 logit, 3 ast.
//   X               n x P design.
//   groups          1-based random intercept groups, or
//                   NULL.
//
// Returns list(coef, se, df (D x P), status, n_nonzero,
// n_above, variance, mean, resid_sd, theta (D)). status:
// 0 fitted, 1 / 2 filtered by prevalence / variance, 3
// all values the same, 4 the mixed model failed, 5 AST
// out of range. mean: the mean transformed value.
//======================================================
SEXP C_maaslin2_fit(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_min_abundance,
    SEXP sexp_min_samples, SEXP sexp_min_variance, SEXP sexp_norm,
    SEXP sexp_transform, SEXP sexp_X, SEXP sexp_groups, SEXP sexp_n_threads ) {

  int n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;

  double min_ab  = asReal(sexp_min_abundance);
  double min_smp = asReal(sexp_min_samples);
  double min_var = asReal(sexp_min_variance);

  da_table_t tab;
  da_table_init(sexp_counts, sexp_margin, 0, 0, n_thr, &tab);
  int n = tab.n, D = tab.D;

  if (nrows(sexp_X) != n) error("The design must have one row per sample.");  // # nocov
  int P = ncols(sexp_X);

  const char *nms[] = {
    "coef", "se", "df", "status", "n_nonzero", "n_above", "variance",
    "mean", "resid_sd", "theta", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, nms));
  SEXP s_coef = allocMatrix(REALSXP, D, P); SET_VECTOR_ELT(result, 0, s_coef);
  SEXP s_se   = allocMatrix(REALSXP, D, P); SET_VECTOR_ELT(result, 1, s_se);
  SEXP s_df   = allocMatrix(REALSXP, D, P); SET_VECTOR_ELT(result, 2, s_df);
  SEXP s_st   = allocVector(INTSXP, D);     SET_VECTOR_ELT(result, 3, s_st);
  SEXP s_nz   = allocVector(INTSXP, D);     SET_VECTOR_ELT(result, 4, s_nz);
  SEXP s_ab   = allocVector(INTSXP, D);     SET_VECTOR_ELT(result, 5, s_ab);
  SEXP s_var  = allocVector(REALSXP, D);    SET_VECTOR_ELT(result, 6, s_var);
  SEXP s_mn   = allocVector(REALSXP, D);    SET_VECTOR_ELT(result, 7, s_mn);
  SEXP s_rsd  = allocVector(REALSXP, D);    SET_VECTOR_ELT(result, 8, s_rsd);
  SEXP s_th   = allocVector(REALSXP, D);    SET_VECTOR_ELT(result, 9, s_th);

  maaslin2_fit(
    &tab, min_ab, min_smp, min_var, asInteger(sexp_norm),
    asInteger(sexp_transform), REAL(sexp_X), P,
    isNull(sexp_groups) ? NULL : INTEGER(sexp_groups), n_thr,
    REAL(s_coef), REAL(s_se), REAL(s_df), INTEGER(s_st), INTEGER(s_nz),
    INTEGER(s_ab), REAL(s_var), REAL(s_mn), REAL(s_rsd), REAL(s_th) );

  UNPROTECT(1);
  return result;
}
