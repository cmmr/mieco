// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/ancombc.c.

#include "mieco.h"
#include "ancombc.h"


//======================================================
// R interface.
//
//   counts, margin  The table.
//   pseudocount     Added to every value; 0 = none (zeros are
//                   then missing, which R allows only for
//                   ANCOM-BC2).
//   v2              ANCOM-BC2: centre the logs, correct for the
//                   sampling fractions, refit.
//   X               n x P design (with the intercept, if any).
//   Xinv            P x n: its pseudoinverse.
//   gsum            P: (X'X)+ 1.
//   factors         A list, one element per factor with a main-
//                   effect term: integer c(standard, rebase, L,
//                   level_col[1..L], codes[1..n]), with standard
//                   = 1 for treatment coding (level 0 the
//                   reference), rebase = 1 when it may be re-
//                   expressed against a feature-local reference,
//                   level_col the 0-based design column of each
//                   level (-1 for the reference), codes each
//                   sample's 0-based level.
//   intercept       0-based column of the intercept, or -1.
//   max_iters, tol  The bias EM.
//   n_threads
//   bias_counts,    ANCOM-BC2 only: NULL, or the table (with its
//   bias_margin,    margin) whose initial fit gives the biases and
//   bias_idx        the sampling fractions (ANCOMBC's `data` with
//                   `aggregate_data`, or `tax_level`), and the
//                   1-based sample of it for each sample of
//                   `counts`. `counts` then gets only the final
//                   fit.
//
// Returns a list:
//   beta       D x P coefficients before bias correction (initial fit
//              for ANCOM-BC; final fit for ANCOM-BC2).
//   var        D x P variances (unadjusted).
//   vcov       D x P x P covariances.
//   valid      D logical, or NULL when every fit succeeded.
//   rank       D integer masked-design ranks, or NULL (no missing values).
//   n_missing  D integer, or NULL.
//   bias       P x 3: delta_em, delta_wls, var_delta.
//   n_iters    P integer: EM iterations.
//   converged  P logical: FALSE where the EM stopped at max_iters.
//   n_used     P integer: features in each covariate's EM.
//   theta      n sampling fractions (ANCOM-BC2), else NULL.
//   rss        D residual sums of squares of the fit whose variances
//              these are (NaN for failed fits).
//   mean       D mean clr values (rclr with missing values).
// With bias_counts, bias, n_iters, converged, n_used and theta are of its
// fit, the rest of counts'; when a covariate has no features for its EM (n_used
// 0), the rest are NULL.
//======================================================
SEXP C_ancombc(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_pc, SEXP sexp_v2,
    SEXP sexp_X, SEXP sexp_Xinv, SEXP sexp_gsum, SEXP sexp_factors,
    SEXP sexp_intercept, SEXP sexp_max_iters, SEXP sexp_tol,
    SEXP sexp_n_threads, SEXP sexp_bias_counts, SEXP sexp_bias_margin,
    SEXP sexp_bias_idx ) {

  double pc       = asReal(sexp_pc);
  int    v2       = asLogical(sexp_v2);
  int    n_thr    = asInteger(sexp_n_threads);
  int    has_bias = !isNull(sexp_bias_counts);
  if (n_thr < 1) n_thr = 1;

  init_n_ptrs(60);
  ecomatrix_t *em  = new_ecomatrix(sexp_counts, sexp_margin);
  ecomatrix_t *bem = has_bias ? new_ecomatrix(sexp_bias_counts, sexp_bias_margin) : NULL;

  int n = em->n_samples, D = em->n_otus, P = ncols(sexp_X);

  int n_fac = length(sexp_factors);
  const int **factors = (const int **) R_alloc((size_t) n_fac + 1, sizeof(int *));
  for (int k = 0; k < n_fac; k++) factors[k] = INTEGER(VECTOR_ELT(sexp_factors, k));

  SEXP sexp_beta  = PROTECT(allocMatrix(REALSXP, D, P));
  SEXP sexp_var   = PROTECT(allocMatrix(REALSXP, D, P));
  SEXP sexp_cov   = PROTECT(alloc3DArray(REALSXP, D, P, P));
  SEXP sexp_rss   = PROTECT(allocVector(REALSXP, D));
  SEXP sexp_mclr  = PROTECT(allocVector(REALSXP, D));
  SEXP sexp_bias  = PROTECT(allocMatrix(REALSXP, P, 3));
  SEXP sexp_iters = PROTECT(allocVector(INTSXP, P));
  SEXP sexp_conv  = PROTECT(allocVector(LGLSXP, P));
  SEXP sexp_used  = PROTECT(allocVector(INTSXP, P));
  SEXP sexp_theta = PROTECT(allocVector(REALSXP, n));

  ancombc_fit_t out;
  memset(&out, 0, sizeof(out));
  out.beta    = REAL(sexp_beta);
  out.var     = REAL(sexp_var);
  out.vcov    = REAL(sexp_cov);
  out.rss     = REAL(sexp_rss);
  out.mean    = REAL(sexp_mclr);
  out.bias    = REAL(sexp_bias);
  out.n_iters = INTEGER(sexp_iters);
  out.converged = LOGICAL(sexp_conv);
  out.n_used  = INTEGER(sexp_used);
  out.theta   = REAL(sexp_theta);

  const char *msg = ancombc_fit(
    em, bem, has_bias ? INTEGER(sexp_bias_idx) : NULL, pc, v2, REAL(sexp_X),
    P, REAL(sexp_Xinv), REAL(sexp_gsum), factors, n_fac,
    asInteger(sexp_intercept), asInteger(sexp_max_iters), asReal(sexp_tol),
    n_thr, &out );
  if (msg) errorcall(R_NilValue, "%s", msg);

  if (!out.has_theta) sexp_theta = R_NilValue;

  SEXP sexp_valid = R_NilValue, sexp_rank = R_NilValue, sexp_nmiss = R_NilValue;
  if (out.has_missing) {
    if (out.valid) {
      sexp_valid = allocVector(LGLSXP, D);
      for (int f = 0; f < D; f++) LOGICAL(sexp_valid)[f] = out.valid[f];
    }
    PROTECT(sexp_valid);
    sexp_rank = PROTECT(allocVector(INTSXP, D));
    for (int f = 0; f < D; f++) INTEGER(sexp_rank)[f] = out.rank[f];
    sexp_nmiss = PROTECT(allocVector(INTSXP, D));
    for (int f = 0; f < D; f++) INTEGER(sexp_nmiss)[f] = out.n_missing[f];
  }
  else {
    PROTECT(sexp_valid); PROTECT(sexp_rank); PROTECT(sexp_nmiss);
  }

  if (!out.counts_fit) {
    sexp_beta = R_NilValue;
    sexp_var = R_NilValue; sexp_cov = R_NilValue;
    sexp_rss = R_NilValue; sexp_mclr = R_NilValue;
  }

  const char *nms[] = {
    "beta", "var", "vcov", "valid", "rank", "n_missing", "bias", "n_iters",
    "converged", "n_used", "theta", "rss", "mean" };
  SEXP vals[] = {
    sexp_beta, sexp_var, sexp_cov, sexp_valid, sexp_rank, sexp_nmiss,
    sexp_bias, sexp_iters, sexp_conv, sexp_used, sexp_theta, sexp_rss, sexp_mclr };

  SEXP result = PROTECT(allocVector(VECSXP, 13));
  SEXP names  = PROTECT(allocVector(STRSXP, 13));
  for (int i = 0; i < 13; i++) {
    SET_VECTOR_ELT(result, i, vals[i]);
    SET_STRING_ELT(names, i, mkChar(nms[i]));
  }
  setAttrib(result, R_NamesSymbol, names);

  free_all();
  UNPROTECT(15);
  return result;
}


//======================================================
// R interface: the global test's quadratic forms, over the k
// grouping coefficients (beta: D x k; vcov: D x k x k). NaN
// where `valid` (logical D, or NULL) is FALSE.
//======================================================
SEXP C_ancombc_global (SEXP sexp_beta, SEXP sexp_vcov, SEXP sexp_valid, SEXP sexp_n_threads) {
  int D = nrows(sexp_beta), k = ncols(sexp_beta);
  SEXP res = PROTECT(allocVector(REALSXP, D));
  ancombc_global(
    REAL(sexp_beta), REAL(sexp_vcov),
    isNull(sexp_valid) ? NULL : LOGICAL(sexp_valid), D, k,
    asInteger(sexp_n_threads), REAL(res) );
  UNPROTECT(1);
  return res;
}


//======================================================
// R interface: Dunnett's global screen, the number of
// bootstraps whose max |W_null| exceeds the observed, per
// feature (W: D x k; dof: D or NULL; draws: NULL, or a D x
// k x B array).
//======================================================
SEXP C_ancombc_dunnett (
    SEXP sexp_W, SEXP sexp_dof, SEXP sexp_B, SEXP sexp_seed, SEXP sexp_draws,
    SEXP sexp_n_threads ) {
  int D = nrows(sexp_W), k = ncols(sexp_W);
  SEXP res = PROTECT(allocVector(INTSXP, D));
  ancombc_dunnett(
    REAL(sexp_W), isNull(sexp_dof) ? NULL : REAL(sexp_dof), D, k,
    asInteger(sexp_B), asInteger(sexp_seed),
    isNull(sexp_draws) ? NULL : REAL(sexp_draws), asInteger(sexp_n_threads),
    INTEGER(res) );
  UNPROTECT(1);
  return res;
}


//======================================================
// R interface: the trend test (_trend_test()).
//
//   beta, var  D x k; vcov D x k x k (the grouping block).
//   valid      logical D, or NULL.
//   patterns   list of m_i x k constraint matrices (C x >= 0).
//   nodes      0-based node of each pattern.
//   draws      NULL, or a D x k x B array of N(0, 1) null draws.
//
// Returns list(W (D), counts (2 D: the bootstraps above W, then
// the winning pattern, 1-based), beta (D x k: its constrained
// estimates)).
//======================================================
SEXP C_ancombc_trend (
    SEXP sexp_beta, SEXP sexp_var, SEXP sexp_vcov, SEXP sexp_valid,
    SEXP sexp_patterns, SEXP sexp_nodes, SEXP sexp_B, SEXP sexp_seed,
    SEXP sexp_draws, SEXP sexp_n_threads ) {

  int D = nrows(sexp_beta), k = ncols(sexp_beta);
  int n_pat = length(sexp_patterns);
  const double **pmat = (const double **) R_alloc((size_t) n_pat + 1, sizeof(double *));
  int           *pm   = (int *)           R_alloc((size_t) n_pat + 1, sizeof(int));
  for (int t = 0; t < n_pat; t++) {
    pmat[t] = REAL(VECTOR_ELT(sexp_patterns, t));
    pm[t]   = nrows(VECTOR_ELT(sexp_patterns, t));
  }

  SEXP sexp_W     = PROTECT(allocVector(REALSXP, D));
  SEXP sexp_ex    = PROTECT(allocVector(INTSXP, 2 * (R_xlen_t) D));
  SEXP sexp_beta2 = PROTECT(allocMatrix(REALSXP, D, k));

  ancombc_trend(
    REAL(sexp_beta), REAL(sexp_var), REAL(sexp_vcov),
    isNull(sexp_valid) ? NULL : LOGICAL(sexp_valid), D, k, n_pat, pmat, pm,
    INTEGER(sexp_nodes), asInteger(sexp_B), asInteger(sexp_seed),
    isNull(sexp_draws) ? NULL : REAL(sexp_draws), asInteger(sexp_n_threads),
    REAL(sexp_W), INTEGER(sexp_ex), REAL(sexp_beta2) );

  SEXP res = PROTECT(allocVector(VECSXP, 4));
  SEXP nms = PROTECT(allocVector(STRSXP, 4));
  SET_VECTOR_ELT(res, 0, sexp_W);   SET_STRING_ELT(nms, 0, mkChar("W"));
  SET_VECTOR_ELT(res, 1, sexp_ex);  SET_STRING_ELT(nms, 1, mkChar("counts"));
  SET_VECTOR_ELT(res, 2, sexp_beta2); SET_STRING_ELT(nms, 2, mkChar("beta"));
  setAttrib(res, R_NamesSymbol, nms);
  UNPROTECT(5);
  return res;
}


//======================================================
// R interface: structural_zeros()'s counts: the number of
// non-zero values of each feature in each group (D x n_groups,
// integer); groups are 0-based codes per sample.
//======================================================
SEXP C_ancombc_nonzero (SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_groups, SEXP sexp_n_groups) {
  init_n_ptrs(20);
  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);
  int D = em->n_otus, G = asInteger(sexp_n_groups);
  SEXP res = PROTECT(allocMatrix(INTSXP, D, G));
  ancombc_nonzero(em, INTEGER(sexp_groups), G, INTEGER(res));
  free_all();
  UNPROTECT(1);
  return res;
}


// ancombc_pinv() of a design: list(Xinv, gsum, rank).
SEXP C_ancombc_pinv (SEXP sexp_X) {
  int n = nrows(sexp_X), P = ncols(sexp_X);
  SEXP res = PROTECT(allocVector(VECSXP, 3));
  SET_VECTOR_ELT(res, 0, allocMatrix(REALSXP, P, n));
  SET_VECTOR_ELT(res, 1, allocVector(REALSXP, P));
  SET_VECTOR_ELT(res, 2, ScalarInteger(ancombc_pinv(REAL(sexp_X), n, P, REAL(VECTOR_ELT(res, 0)), REAL(VECTOR_ELT(res, 1)))));
  UNPROTECT(1);
  return res;
}
