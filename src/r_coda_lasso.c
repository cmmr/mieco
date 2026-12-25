// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/coda_lasso.c.

#include "mieco.h"
#include "coda_lasso.h"


//======================================================
// R interface.
//
// x        n x P (log abundances, then covariates)
// y        n (gaussian), or 0/1 (binomial)
// foldid   n, 1..K (ignored when K = 0)
// u, v     P: zero-sum weights and penalty factors
// lambdas  decreasing
//
// max_steps  zeroSum's outer steps for each lambda; without
//            the constraint, the sweeps of each training set
//            along the whole path (glmnet's maxit)
//
// Returns list(beta (P x L), intercept (L), cv_error (L),
// cv_sd (L), train_error (L), fold_error ((K+1) x L),
// cv_link (n x L), n_fit, maxit (K + 1: max_steps ran out)),
// on the uncentered x.
//======================================================
SEXP C_coda_lasso (
    SEXP sexp_x, SEXP sexp_y, SEXP sexp_foldid, SEXP sexp_K, SEXP sexp_family,
    SEXP sexp_alpha, SEXP sexp_lambdas, SEXP sexp_u, SEXP sexp_v,
    SEXP sexp_standardize, SEXP sexp_precision, SEXP sexp_max_steps,
    SEXP sexp_polish, SEXP sexp_zero_sum, SEXP sexp_n_threads ) {

  int n = nrows(sexp_x), P = ncols(sexp_x);
  int K = asInteger(sexp_K), L = length(sexp_lambdas);
  int n_threads = asInteger(sexp_n_threads);
  if (n_threads < 1) n_threads = 1;

  SEXP sexp_beta  = PROTECT(allocMatrix(REALSXP, P, L));
  SEXP sexp_icpt  = PROTECT(allocVector(REALSXP, L));
  SEXP sexp_cve   = PROTECT(allocVector(REALSXP, L));
  SEXP sexp_cvsd  = PROTECT(allocVector(REALSXP, L));
  SEXP sexp_train = PROTECT(allocVector(REALSXP, L));
  SEXP sexp_ferr  = PROTECT(allocMatrix(REALSXP, K + 1, L));
  SEXP sexp_link  = PROTECT(allocMatrix(REALSXP, n, L));
  SEXP sexp_hit   = PROTECT(allocVector(LGLSXP, K + 1));

  coda_lasso_in_t in = {
    n, P, K, L, REAL(sexp_x), REAL(sexp_y), INTEGER(sexp_foldid),
    asInteger(sexp_family), asReal(sexp_alpha), REAL(sexp_lambdas),
    REAL(sexp_u), REAL(sexp_v), asInteger(sexp_standardize),
    asReal(sexp_precision), asInteger(sexp_max_steps),
    asInteger(sexp_polish), asInteger(sexp_zero_sum)
  };
  coda_lasso_t out = {
    REAL(sexp_beta), REAL(sexp_icpt), REAL(sexp_cve), REAL(sexp_cvsd),
    REAL(sexp_train), REAL(sexp_ferr), REAL(sexp_link), LOGICAL(sexp_hit), 0
  };
  coda_lasso(&in, n_threads, &out);

  SEXP res = PROTECT(allocVector(VECSXP, 9));
  SET_VECTOR_ELT(res, 0, sexp_beta);
  SET_VECTOR_ELT(res, 1, sexp_icpt);
  SET_VECTOR_ELT(res, 2, sexp_cve);
  SET_VECTOR_ELT(res, 3, sexp_cvsd);
  SET_VECTOR_ELT(res, 4, sexp_train);
  SET_VECTOR_ELT(res, 5, sexp_ferr);
  SET_VECTOR_ELT(res, 6, sexp_link);
  SET_VECTOR_ELT(res, 7, ScalarInteger(out.n_fit));
  SET_VECTOR_ELT(res, 8, sexp_hit);
  SEXP nms = PROTECT(allocVector(STRSXP, 9));
  const char *nm[] = { "beta", "intercept", "cv_error", "cv_sd", "train_error",
                       "fold_error", "cv_link", "n_fit", "maxit" };
  for (int i = 0; i < 9; i++) SET_STRING_ELT(nms, i, mkChar(nm[i]));
  setAttrib(res, R_NamesSymbol, nms);
  UNPROTECT(10);
  return res;
}
