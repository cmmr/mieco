// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/coda_lasso_pairwise.c.

#include "mieco.h"
#include "coda_lasso_pairwise.h"


//======================================================
// R interface.
//
// Returns list(beta (p x L), intercept (L), dev_ratio (L),
// cv_link (n x L), n_done (K+1: the full fit last),
// maxit (K+1), pairs = data.frame-like list(l, j, k, t),
// 1-based).
//======================================================
SEXP C_coda_lasso_pairwise (
    SEXP sexp_x, SEXP sexp_y, SEXP sexp_offset, SEXP sexp_foldid, SEXP sexp_K,
    SEXP sexp_family, SEXP sexp_alpha, SEXP sexp_lambdas, SEXP sexp_standardize,
    SEXP sexp_tol, SEXP sexp_maxit, SEXP sexp_early_stop, SEXP sexp_n_threads ) {

  int n = nrows(sexp_x), p = ncols(sexp_x);
  int K = asInteger(sexp_K), L = length(sexp_lambdas);
  int n_threads = asInteger(sexp_n_threads);
  if (n_threads < 1) n_threads = 1;

  SEXP sexp_beta = PROTECT(allocMatrix(REALSXP, p, L));
  SEXP sexp_icpt = PROTECT(allocVector(REALSXP, L));
  SEXP sexp_dr   = PROTECT(allocVector(REALSXP, L));
  SEXP sexp_link = PROTECT(allocMatrix(REALSXP, n, L));
  SEXP sexp_done = PROTECT(allocVector(INTSXP, K + 1));
  SEXP sexp_hit  = PROTECT(allocVector(INTSXP, K + 1));

  coda_pairwise_in_t in = {
    n, p, K, L, REAL(sexp_x), REAL(sexp_y), REAL(sexp_offset),
    INTEGER(sexp_foldid), asInteger(sexp_family), asReal(sexp_alpha),
    REAL(sexp_lambdas), asInteger(sexp_standardize), asReal(sexp_tol),
    asInteger(sexp_maxit), asInteger(sexp_early_stop)
  };
  coda_pairwise_t out;
  out.beta      = REAL(sexp_beta);
  out.intercept = REAL(sexp_icpt);
  out.dev_ratio = REAL(sexp_dr);
  out.cv_link   = REAL(sexp_link);
  out.n_done    = INTEGER(sexp_done);
  out.maxit     = INTEGER(sexp_hit);
  coda_lasso_pairwise(&in, n_threads, &out);

  SEXP sexp_pairs = PROTECT(allocVector(VECSXP, 4));
  SEXP pl = PROTECT(allocVector(INTSXP, (R_xlen_t) out.n_pairs));
  SEXP pj = PROTECT(allocVector(INTSXP, (R_xlen_t) out.n_pairs));
  SEXP pk = PROTECT(allocVector(INTSXP, (R_xlen_t) out.n_pairs));
  SEXP pt = PROTECT(allocVector(REALSXP, (R_xlen_t) out.n_pairs));
  if (out.n_pairs) {
    memcpy(INTEGER(pl), out.pair_l, out.n_pairs * sizeof(int));
    memcpy(INTEGER(pj), out.pair_j, out.n_pairs * sizeof(int));
    memcpy(INTEGER(pk), out.pair_k, out.n_pairs * sizeof(int));
    memcpy(REAL(pt),    out.pair_t, out.n_pairs * sizeof(double));
  }
  SET_VECTOR_ELT(sexp_pairs, 0, pl); SET_VECTOR_ELT(sexp_pairs, 1, pj);
  SET_VECTOR_ELT(sexp_pairs, 2, pk); SET_VECTOR_ELT(sexp_pairs, 3, pt);
  SEXP pn = PROTECT(allocVector(STRSXP, 4));
  SET_STRING_ELT(pn, 0, mkChar("l")); SET_STRING_ELT(pn, 1, mkChar("j"));
  SET_STRING_ELT(pn, 2, mkChar("k")); SET_STRING_ELT(pn, 3, mkChar("t"));
  setAttrib(sexp_pairs, R_NamesSymbol, pn);

  SEXP res = PROTECT(allocVector(VECSXP, 7));
  SET_VECTOR_ELT(res, 0, sexp_beta);
  SET_VECTOR_ELT(res, 1, sexp_icpt);
  SET_VECTOR_ELT(res, 2, sexp_dr);
  SET_VECTOR_ELT(res, 3, sexp_link);
  SET_VECTOR_ELT(res, 4, sexp_done);
  SET_VECTOR_ELT(res, 5, sexp_hit);
  SET_VECTOR_ELT(res, 6, sexp_pairs);
  SEXP nms = PROTECT(allocVector(STRSXP, 7));
  const char *nm[] = { "beta", "intercept", "dev_ratio", "cv_link", "n_done", "maxit", "pairs" };
  for (int i = 0; i < 7; i++) SET_STRING_ELT(nms, i, mkChar(nm[i]));
  setAttrib(res, R_NamesSymbol, nms);
  UNPROTECT(14);
  return res;
}
