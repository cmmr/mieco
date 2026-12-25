// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/maaslin3.c.

#include "mieco.h"
#include "maaslin3.h"


//======================================================
// R interface. Fits every feature's abundance (model 0)
// or prevalence (model 1) model.
//
//   norm       0 none, 1 percent (TSS), 2 rclr (CLR).
//   log        1: log2 of the normalized values.
//   X          n x P design.
//   groups     1-based random intercept groups, or NULL.
//   base       n x K integer matrix: each sample's level
//              of factor k (1: the reference; abundance),
//              or NULL.
//   a          The augmentation's weight (0: none).
//
// Returns list(coef, se, df, xsd (D x P), status, warn,
// n_obs, mean, resid_sd, theta (D)). df: residual (lm),
// Satterthwaite (lmer) or Inf (logistic). xsd: the design
// column's standard deviation over the samples fitted,
// NaN where it is 0 / 1. mean: the mean log2 abundance
// where present, or the prevalence.
//======================================================
SEXP C_maaslin3_fit(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_norm, SEXP sexp_log,
    SEXP sexp_X, SEXP sexp_model, SEXP sexp_groups, SEXP sexp_base,
    SEXP sexp_a, SEXP sexp_n_threads ) {

  int n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;

  da_table_t tab;
  da_table_init(sexp_counts, sexp_margin, 0, 0, n_thr, &tab);
  int n = tab.n, D = tab.D;
  if (nrows(sexp_X) != n) error("The design must have one row per sample.");  // # nocov
  int P = ncols(sexp_X);

  const char *nms[] = { "coef", "se", "df", "xsd", "status", "warn", "n_obs", "mean", "resid_sd", "theta", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, nms));
  SEXP s_coef = allocMatrix(REALSXP, D, P); SET_VECTOR_ELT(result, 0, s_coef);
  SEXP s_se   = allocMatrix(REALSXP, D, P); SET_VECTOR_ELT(result, 1, s_se);
  SEXP s_df   = allocMatrix(REALSXP, D, P); SET_VECTOR_ELT(result, 2, s_df);
  SEXP s_xsd  = allocMatrix(REALSXP, D, P); SET_VECTOR_ELT(result, 3, s_xsd);
  SEXP s_st   = allocVector(INTSXP, D);     SET_VECTOR_ELT(result, 4, s_st);
  SEXP s_wn   = allocVector(INTSXP, D);     SET_VECTOR_ELT(result, 5, s_wn);
  SEXP s_no   = allocVector(REALSXP, D);    SET_VECTOR_ELT(result, 6, s_no);
  SEXP s_mn   = allocVector(REALSXP, D);    SET_VECTOR_ELT(result, 7, s_mn);
  SEXP s_rsd  = allocVector(REALSXP, D);    SET_VECTOR_ELT(result, 8, s_rsd);
  SEXP s_th   = allocVector(REALSXP, D);    SET_VECTOR_ELT(result, 9, s_th);

  maaslin3_fit(
    &tab, asInteger(sexp_norm), asInteger(sexp_log), REAL(sexp_X), P,
    asInteger(sexp_model),
    isNull(sexp_groups) ? NULL : INTEGER(sexp_groups),
    isNull(sexp_base)   ? NULL : INTEGER(sexp_base),
    isNull(sexp_base)   ? 0    : ncols(sexp_base), asReal(sexp_a), n_thr,
    REAL(s_coef), REAL(s_se), REAL(s_df), REAL(s_xsd), INTEGER(s_st),
    INTEGER(s_wn), REAL(s_no), REAL(s_mn), REAL(s_rsd), REAL(s_th) );

  UNPROTECT(1);
  return result;
}


//======================================================
// R interface: for features with coefficients `coef`
// and standard errors `se`, n_sims draws of them all
// (coef + se z, z standard normal: from PCG streams
// keyed by (seed, key, draw), or the columns of `sims`),
// the median of the `use` ones in each draw, and each
// feature's sample covariance with it. `center` (near
// the medians) is subtracted from them for accuracy.
// Returns list(cov (nc), medians (n_sims)).
//======================================================
SEXP C_maaslin3_median(
    SEXP sexp_coef, SEXP sexp_se, SEXP sexp_use, SEXP sexp_n_sims, SEXP sexp_seed,
    SEXP sexp_key, SEXP sexp_sims, SEXP sexp_center, SEXP sexp_n_threads ) {

  int nc     = length(sexp_coef);
  int n_sims = asInteger(sexp_n_sims);
  int n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;

  const char *nms[] = { "cov", "medians", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, nms));
  SEXP s_cov  = allocVector(REALSXP, nc);    SET_VECTOR_ELT(result, 0, s_cov);
  SEXP s_med  = allocVector(REALSXP, n_sims); SET_VECTOR_ELT(result, 1, s_med);

  maaslin3_median(
    nc, REAL(sexp_coef), REAL(sexp_se), LOGICAL(sexp_use), n_sims,
    asInteger(sexp_seed), asInteger(sexp_key),
    isNull(sexp_sims) ? NULL : REAL(sexp_sims), asReal(sexp_center), n_thr,
    REAL(s_cov), REAL(s_med) );

  UNPROTECT(1);
  return result;
}
