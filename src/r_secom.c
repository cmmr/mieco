// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/secom.c.

#include "mieco.h"
#include "secom.h"
#include "select.h"


//------------------------------------------------------
// sexp_counts, sexp_margin:  the table to correlate.
// sexp_pc:                   its pseudocount (0: zeros missing).
// sexp_bias, sexp_bmargin:   the table for the biases, or NULL
//                            (the same table); same samples.
// sexp_wins:                 c(lower, upper) probabilities.
//
// Returns list(bias (n), n_bias (features used), y (n x D),
// w (n x D), corr_s (D)).
//------------------------------------------------------
SEXP C_secom_prep(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_pc, SEXP sexp_bias,
    SEXP sexp_bmargin, SEXP sexp_wins ) {

  double pc = asReal(sexp_pc);
  double p1 = REAL(sexp_wins)[0], p2 = REAL(sexp_wins)[1];

  SEXP sexp_bt = isNull(sexp_bias) ? sexp_counts : sexp_bias;
  SEXP sexp_bm = isNull(sexp_bias) ? sexp_margin : sexp_bmargin;

  init_n_ptrs(20);
  ecomatrix_t *eb = new_ecomatrix(sexp_bt, sexp_bm);
  int n = eb->n_samples;

  // 1. The sample biases.
  SEXP    sexp_s = PROTECT(allocVector(REALSXP, n));
  double *sb     = REAL(sexp_s);
  int     n_used = secom_bias(eb, sb);   // Releases eb.

  // 2. The bias-corrected abundances.
  init_n_ptrs(20);
  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);
  int D = em->n_otus;
  if (em->n_samples != n) { free_all(); error("The two tables have different samples."); } // # nocov

  SEXP sexp_y = PROTECT(allocMatrix(REALSXP, n, D));
  SEXP sexp_w = PROTECT(allocMatrix(REALSXP, n, D));
  SEXP sexp_c = PROTECT(allocVector(REALSXP, D));
  double *y  = REAL(sexp_y), *w = REAL(sexp_w), *cs = REAL(sexp_c);

  secom_logs(em, pc, y);
  free_all();

  double *srt = (double *) R_alloc((size_t) n, sizeof(double));
  double *xs  = (double *) R_alloc((size_t) n, sizeof(double));
  double *ys  = (double *) R_alloc((size_t) n, sizeof(double));

  for (int f = 0; f < D; f++) {
    double *yf = y + (size_t) f * n;
    double *wf = w + (size_t) f * n;
    // 3. The correlation of the feature with the biases.
    int m = secom_correct(n, sb, yf, wf, cs + f, srt, xs, ys);
    // 4. Winsorised.
    sort_values(srt, m);
    secom_winsorise(n, wf, srt, m, p1, p2);
  }

  SEXP res = PROTECT(allocVector(VECSXP, 5));
  SEXP nms = PROTECT(allocVector(STRSXP, 5));
  SET_VECTOR_ELT(res, 0, sexp_s);                    SET_STRING_ELT(nms, 0, mkChar("bias"));
  SET_VECTOR_ELT(res, 1, ScalarInteger(n_used));     SET_STRING_ELT(nms, 1, mkChar("n_bias"));
  SET_VECTOR_ELT(res, 2, sexp_y);                    SET_STRING_ELT(nms, 2, mkChar("y"));
  SET_VECTOR_ELT(res, 3, sexp_w);                    SET_STRING_ELT(nms, 3, mkChar("w"));
  SET_VECTOR_ELT(res, 4, sexp_c);                    SET_STRING_ELT(nms, 4, mkChar("corr_s"));
  setAttrib(res, R_NamesSymbol, nms);

  UNPROTECT(6);
  return res;
}


//------------------------------------------------------
// sexp_w:     n x D winsorised values (NA = missing).
// sexp_kind:  0 Pearson, 1 Spearman, 2 distance correlation.
// sexp_perms: permutations (distance correlation).
//
// Returns list(r, n_pairs, hits), packed as a dist (hits
// NULL unless distance correlation with permutations).
//------------------------------------------------------
SEXP C_secom_assoc(
    SEXP sexp_w, SEXP sexp_kind, SEXP sexp_perms, SEXP sexp_seed,
    SEXP sexp_n_threads ) {

  int n     = nrows(sexp_w), D = ncols(sexp_w);
  int n_thr = asInteger(sexp_n_threads);

  int kind  = asInteger(sexp_kind);
  int perms = kind == SC_DCOR ? asInteger(sexp_perms) : 0;

  size_t P = (size_t) D * (D - 1) / 2;
  SEXP sexp_r = PROTECT(allocVector(REALSXP, P));
  SEXP sexp_m = PROTECT(allocVector(INTSXP,  P));
  SEXP sexp_h = PROTECT(perms > 0 ? allocVector(INTSXP, P) : R_NilValue);

  secom_assoc(
    n, D, REAL(sexp_w), kind, perms, asInteger(sexp_seed), n_thr,
    REAL(sexp_r), INTEGER(sexp_m), perms > 0 ? INTEGER(sexp_h) : NULL );

  SEXP res = PROTECT(allocVector(VECSXP, 3));
  SEXP nms = PROTECT(allocVector(STRSXP, 3));
  SET_VECTOR_ELT(res, 0, sexp_r); SET_STRING_ELT(nms, 0, mkChar("r"));
  SET_VECTOR_ELT(res, 1, sexp_m); SET_STRING_ELT(nms, 1, mkChar("n_pairs"));
  SET_VECTOR_ELT(res, 2, sexp_h); SET_STRING_ELT(nms, 2, mkChar("hits"));
  setAttrib(res, R_NamesSymbol, nms);

  UNPROTECT(5);
  return res;
}


//------------------------------------------------------
// sexp_w:      n x D winsorised values (NA = missing).
// sexp_kind:   0 Pearson, 1 Spearman.
// sexp_grid:   the thresholds, increasing.
// sexp_splits: NULL, or an n1 x n_splits integer matrix
//              of 1-based training samples.
// sexp_ns:     the number of splits; sexp_n1 the training
//              set's size.
//
// Returns list(loss (n_splits x T), splits (n1 x n_splits,
// 1-based)). Split s (1, 2, ...) takes the first n1 of a
// partial Fisher-Yates shuffle from PCG stream s of the
// seed (xor a constant, apart from other streams).
//------------------------------------------------------
SEXP C_secom_cv(
    SEXP sexp_w, SEXP sexp_kind, SEXP sexp_grid, SEXP sexp_splits,
    SEXP sexp_ns, SEXP sexp_n1, SEXP sexp_seed, SEXP sexp_n_threads ) {

  int n     = nrows(sexp_w), D = ncols(sexp_w);
  int ns    = asInteger(sexp_ns), n1 = asInteger(sexp_n1);
  int n_thr = asInteger(sexp_n_threads);

  int T = length(sexp_grid);

  SEXP sexp_loss = PROTECT(allocMatrix(REALSXP, ns, T));
  SEXP sexp_spl  = PROTECT(allocMatrix(INTSXP, n1, ns));

  secom_cv(
    n, D, REAL(sexp_w), asInteger(sexp_kind), REAL(sexp_grid), T,
    isNull(sexp_splits) ? NULL : INTEGER(sexp_splits), ns, n1, asInteger(sexp_seed),
    n_thr, REAL(sexp_loss), INTEGER(sexp_spl) );

  SEXP res = PROTECT(allocVector(VECSXP, 2));
  SEXP nms = PROTECT(allocVector(STRSXP, 2));
  SET_VECTOR_ELT(res, 0, sexp_loss); SET_STRING_ELT(nms, 0, mkChar("loss"));
  SET_VECTOR_ELT(res, 1, sexp_spl);  SET_STRING_ELT(nms, 1, mkChar("splits"));
  setAttrib(res, R_NamesSymbol, nms);

  UNPROTECT(4);
  return res;
}


//------------------------------------------------------
// The permutations secom_assoc() uses for pair `pair`
// (1-based packed index) with m complete samples: an
// m x n_perm matrix of 1-based indices, for the tests.
//------------------------------------------------------
SEXP C_secom_perms(SEXP sexp_m, SEXP sexp_n_perm, SEXP sexp_seed, SEXP sexp_pair) {

  int m = asInteger(sexp_m), np = asInteger(sexp_n_perm);
  SEXP res = PROTECT(allocMatrix(INTSXP, m, np));
  secom_perms(m, np, asInteger(sexp_seed), asInteger(sexp_pair), INTEGER(res));

  UNPROTECT(1);
  return res;
}
