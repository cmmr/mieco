// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/spiec_easi.c.

#include "mieco.h"
#include "spiec_easi.h"


//======================================================
// R interface: the clr of x + pseudocount, dense, samples x features.
//======================================================
SEXP C_spiec_easi_clr (SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_pc,
                       SEXP sexp_n_threads) {
  da_table_t t;
  da_table_init(sexp_counts, sexp_margin, 2, asReal(sexp_pc),
                asInteger(sexp_n_threads), &t);
  SEXP res = PROTECT(allocMatrix(REALSXP, t.n, t.D));
  double *z = REAL(res);
  for (int f = 0; f < t.D; f++) da_table_column(&t, f, z + (size_t) f * t.n);
  UNPROTECT(1);
  return res;
}



//======================================================
// R interface: the lambda path and the StARS edge counts.
//
// Z          n x D clr values
// lambda     the path (decreasing), or NULL for n_lambdas values from
//            the largest |correlation| down to ratio times it
// subs       m x B integer matrix of 0-based sample indices, or NULL to
//            draw B subsamples of m with PCG from `seed`
// cap        StARS's cap: stop after the first lambda whose monotonized
//            instability is above it (unless `full`)
// full       fit the whole path (for the tests)
// state_bytes  the most memory for the subsamples' saved states, to run
//            by rounds
//
// Returns list(lambda, counts (npairs x L), subsamples (m x B), nonconv
// (L: fits that hit max_iter at each lambda), n_fit (the lambdas fitted on
// every subsample; counts and nonconv are 0 after them), stop (0: the end
// of the path, 1: the cap, 2: a fit failed at lambda n_fit + 1), fail (1:
// memory), n_const (full data)).
//======================================================
SEXP C_spiec_easi_stars (
    SEXP sexp_Z, SEXP sexp_lambda, SEXP sexp_n_lambdas, SEXP sexp_ratio,
    SEXP sexp_subs, SEXP sexp_B, SEXP sexp_m, SEXP sexp_seed,
    SEXP sexp_estimator, SEXP sexp_rule_and, SEXP sexp_pen_diag,
    SEXP sexp_max_iter, SEXP sexp_tol, SEXP sexp_cap, SEXP sexp_full,
    SEXP sexp_state_bytes, SEXP sexp_n_threads ) {

  int n = nrows(sexp_Z), D = ncols(sexp_Z);
  int B = isNull(sexp_subs) ? asInteger(sexp_B) : ncols(sexp_subs);
  int m = isNull(sexp_subs) ? asInteger(sexp_m) : nrows(sexp_subs);

  // The lambda path, and constant features, from the full data.
  int    n_const;
  double lmax = spiec_easi_lambda_max(n, D, REAL(sexp_Z), &n_const);

  SEXP sexp_path;
  if (isNull(sexp_lambda)) {
    sexp_path = PROTECT(allocVector(REALSXP, asInteger(sexp_n_lambdas)));
    spiec_easi_path(lmax, asReal(sexp_ratio), length(sexp_path), REAL(sexp_path));
  } else {
    sexp_path = PROTECT(duplicate(sexp_lambda));
  }
  int L = length(sexp_path);

  size_t npairs = (size_t) D * (D - 1) / 2;
  SEXP sexp_counts = PROTECT(allocMatrix(INTSXP, (int) npairs, L));
  SEXP sexp_drawn  = PROTECT(allocMatrix(INTSXP, m, B));
  SEXP sexp_nc     = PROTECT(allocVector(INTSXP, L));

  spiec_easi_args_t arg;
  arg.n           = n;
  arg.D           = D;
  arg.Z           = REAL(sexp_Z);
  arg.L           = L;
  arg.lambda      = REAL(sexp_path);
  arg.B           = B;
  arg.m           = m;
  arg.subs        = isNull(sexp_subs) ? NULL : INTEGER(sexp_subs);
  arg.seed        = asInteger(sexp_seed);
  arg.estimator   = asInteger(sexp_estimator);
  arg.rule_and    = asInteger(sexp_rule_and);
  arg.pen_diag    = asInteger(sexp_pen_diag);
  arg.max_iter    = asInteger(sexp_max_iter);
  arg.tol         = asReal(sexp_tol);
  arg.cap         = asReal(sexp_cap);
  arg.full        = asLogical(sexp_full) == TRUE;
  arg.state_bytes = asReal(sexp_state_bytes);
  arg.n_threads   = asInteger(sexp_n_threads);

  spiec_easi_result_t out;
  out.counts     = INTEGER(sexp_counts);
  out.subsamples = INTEGER(sexp_drawn);
  out.nonconv    = INTEGER(sexp_nc);

  spiec_easi_stars(&arg, &out);

  SEXP res = PROTECT(allocVector(VECSXP, 8));
  SET_VECTOR_ELT(res, 0, sexp_path);
  SET_VECTOR_ELT(res, 1, sexp_counts);
  SET_VECTOR_ELT(res, 2, sexp_drawn);
  SET_VECTOR_ELT(res, 3, sexp_nc);
  SET_VECTOR_ELT(res, 4, ScalarInteger(out.n_fit));
  SET_VECTOR_ELT(res, 5, ScalarInteger(out.stop));
  SET_VECTOR_ELT(res, 6, ScalarInteger(out.fail));
  SET_VECTOR_ELT(res, 7, ScalarInteger(n_const));
  SEXP nms = PROTECT(allocVector(STRSXP, 8));
  const char *nm[] = { "lambda", "counts", "subsamples", "nonconv", "n_fit", "stop", "fail", "n_const" };
  for (int i = 0; i < 8; i++) SET_STRING_ELT(nms, i, mkChar(nm[i]));
  setAttrib(res, R_NamesSymbol, nms);
  UNPROTECT(6);
  return res;
}



//======================================================
// R interface: the full-data fit down the path `lambda`, warm started.
// Returns list(weights (packed, at the last lambda), constant (D
// logical), nonconv (L), n_fit (the lambdas fitted before one failed;
// the weights are NA unless all were), and with `details`: path (D x D x L
// matrices: the precision for glasso, the coefficients for MB, column i
// = node i), cov (glasso: D x D x L)).
//======================================================
SEXP C_spiec_easi_fit (
    SEXP sexp_Z, SEXP sexp_lambda, SEXP sexp_estimator, SEXP sexp_rule_and,
    SEXP sexp_pen_diag, SEXP sexp_max_iter, SEXP sexp_tol, SEXP sexp_details ) {

  int n = nrows(sexp_Z), D = ncols(sexp_Z), L = length(sexp_lambda);
  int estimator = asInteger(sexp_estimator);
  int details   = asLogical(sexp_details) == TRUE;
  size_t npairs = (size_t) D * (D - 1) / 2;

  // R's allocations first, so that none can fail while the kernel's own
  // memory is held.
  SEXP sexp_w     = PROTECT(allocVector(REALSXP, (R_xlen_t) npairs));
  SEXP sexp_const = PROTECT(allocVector(LGLSXP, D));
  SEXP sexp_nc    = PROTECT(allocVector(INTSXP, L));
  SEXP dims       = PROTECT(allocVector(INTSXP, 3));
  INTEGER(dims)[0] = D; INTEGER(dims)[1] = D; INTEGER(dims)[2] = details ? L : 0;
  SEXP sexp_path  = PROTECT(allocArray(REALSXP, dims));
  if (!(details && estimator == SE_GLASSO)) INTEGER(dims)[2] = 0;
  SEXP sexp_cov   = PROTECT(allocArray(REALSXP, dims));
  SEXP res        = PROTECT(allocVector(VECSXP, 6));
  SEXP nms        = PROTECT(allocVector(STRSXP, 6));

  int n_fit = spiec_easi_fit(
    n, D, REAL(sexp_Z), REAL(sexp_lambda), L, estimator, asInteger(sexp_rule_and),
    asInteger(sexp_pen_diag), asInteger(sexp_max_iter), asReal(sexp_tol),
    REAL(sexp_w), LOGICAL(sexp_const), INTEGER(sexp_nc),
    details ? REAL(sexp_path) : NULL,
    (details && estimator == SE_GLASSO) ? REAL(sexp_cov) : NULL );

  SET_VECTOR_ELT(res, 0, sexp_w);
  SET_VECTOR_ELT(res, 1, sexp_const);
  SET_VECTOR_ELT(res, 2, sexp_nc);
  SET_VECTOR_ELT(res, 3, ScalarInteger(n_fit));
  SET_VECTOR_ELT(res, 4, sexp_path);
  SET_VECTOR_ELT(res, 5, sexp_cov);
  const char *nm[] = { "weights", "constant", "nonconv", "n_fit", "path", "cov" };
  for (int i = 0; i < 6; i++) SET_STRING_ELT(nms, i, mkChar(nm[i]));
  setAttrib(res, R_NamesSymbol, nms);
  UNPROTECT(8);
  return res;
}



//======================================================
// R interface, for the tests: scikit-learn's graphical_lasso(S, alpha,
// tol, enet_tol) (pen_diag = 0) on a given S, from cov_init (NULL: S),
// and one lasso on a Gram matrix. Returns list(covariance, precision, fail, n_nonconv).
//======================================================
SEXP C_se_glasso (SEXP sexp_S, SEXP sexp_alpha, SEXP sexp_pen_diag,
                  SEXP sexp_max_iter, SEXP sexp_tol, SEXP sexp_enet_tol,
                  SEXP sexp_cov_init) {
  int D = nrows(sexp_S);
  SEXP sC = PROTECT(allocMatrix(REALSXP, D, D));
  SEXP sP = PROTECT(allocMatrix(REALSXP, D, D));

  int nnc;
  int fail = spiec_easi_glasso(
    D, REAL(sexp_S), asReal(sexp_alpha), asInteger(sexp_pen_diag),
    asInteger(sexp_max_iter), asReal(sexp_tol), asReal(sexp_enet_tol),
    isNull(sexp_cov_init) ? NULL : REAL(sexp_cov_init), REAL(sC), REAL(sP), &nnc );

  SEXP res = PROTECT(allocVector(VECSXP, 4));
  SET_VECTOR_ELT(res, 0, sC);
  SET_VECTOR_ELT(res, 1, sP);
  SET_VECTOR_ELT(res, 2, ScalarInteger(fail));
  SET_VECTOR_ELT(res, 3, ScalarInteger(nnc));
  UNPROTECT(3);
  return res;
}


SEXP C_se_lasso_gram (SEXP sexp_Q, SEXP sexp_q, SEXP sexp_y_norm2,
                      SEXP sexp_alpha, SEXP sexp_max_iter, SEXP sexp_tol) {
  int p = nrows(sexp_Q);
  SEXP res = PROTECT(allocVector(REALSXP, p + 1));
  spiec_easi_lasso_gram(
    p, REAL(sexp_Q), REAL(sexp_q), asReal(sexp_y_norm2), asReal(sexp_alpha),
    asInteger(sexp_max_iter), asReal(sexp_tol), REAL(res) );
  UNPROTECT(1);
  return res;
}
