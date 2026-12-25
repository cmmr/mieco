// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/da_tests.c.

#include "mieco.h"
#include "da_tests.h"


//======================================================
// A table of R's, normalized and by feature (see
// da_table_set()).
//======================================================
void da_table_init(
    SEXP sexp_counts, SEXP sexp_margin, int norm, double pc, int n_threads,
    da_table_t *t ) {

  init_n_ptrs(10);
  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);
  da_table_set(em, norm, pc, n_threads, t);
  free_all();
}


//======================================================
// The columns of the per-column models (alpha_tests.c):
// an n x m matrix, or a counts table normalized by
// da_table_init(), given from R as list(counts, margin,
// norm, pseudocount). The da_ tests run the alpha_
// tests' models on the second, without a dense copy.
//======================================================
void ysrc_init(SEXP sexp_Y, int n_threads, ysrc_t *s) {
  if (TYPEOF(sexp_Y) == VECSXP) {
    da_table_init(
      VECTOR_ELT(sexp_Y, 0), VECTOR_ELT(sexp_Y, 1), asInteger(VECTOR_ELT(sexp_Y, 2)),
      asReal(VECTOR_ELT(sexp_Y, 3)), n_threads, &s->tab );
    s->Y = NULL;
    s->n = s->tab.n;
    s->m = s->tab.D;
  }
  else {
    s->Y = REAL(sexp_Y);
    s->n = nrows(sexp_Y);
    s->m = ncols(sexp_Y);
  }
}


//======================================================
// R interface: da_wilcoxon() (test 1) and da_ttest()
// (test 2). Returns a D x 9 matrix: n1, n2 (the values
// on each side), then
//   Wilcoxon: W, sum(t^3 - t) over ties, median1,
//             median2, and with ties and both sides under
//             50 the exact P(W <= w) and P(W >= w) (else
//             NaN);
//   t-test:   mean1, mean2, var1, var2, mean of both, NaN;
// and last, the mean of both sides' values (both tests).
//======================================================
SEXP C_da_tests(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_norm, SEXP sexp_pseudocount,
    SEXP sexp_side, SEXP sexp_test, SEXP sexp_n_threads ) {

  int    norm  = asInteger(sexp_norm);
  double pc    = asReal(sexp_pseudocount);
  int    n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;

  da_table_t tab;
  da_table_init(sexp_counts, sexp_margin, norm, pc, n_thr, &tab);
  int n = tab.n, D = tab.D;

  if (LENGTH(sexp_side) != n) error("`side` must have one value per sample.");  // # nocov

  SEXP result = PROTECT(allocMatrix(REALSXP, D, 9));

  da_tests(&tab, INTEGER(sexp_side), asInteger(sexp_test), n_thr, REAL(result));

  UNPROTECT(1);
  return result;
}


//======================================================
// R interface. Y: the columns (an n x m matrix, or
// list(counts, margin, norm, pseudocount)). side: per
// sample, 1, 2 or 0. probs: the quantiles. Returns the
// m generalized fold changes.
//======================================================
SEXP C_da_gfc(SEXP sexp_Y, SEXP sexp_side, SEXP sexp_probs, SEXP sexp_n_threads) {

  int n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;

  ysrc_t src;
  ysrc_init(sexp_Y, n_thr, &src);
  int n = src.n, m = src.m;
  if (LENGTH(sexp_side) != n) error("`side` must have one value per sample.");  // # nocov

  SEXP result = PROTECT(allocVector(REALSXP, m));

  da_gfc(
    &src, INTEGER(sexp_side), REAL(sexp_probs), LENGTH(sexp_probs), n_thr,
    REAL(result) );

  UNPROTECT(1);
  return result;
}


//======================================================
// R interface. Y: the columns, as C_da_gfc(). side: per
// sample, 1, 2 or 0. blocks: per sample, its block
// (0-based). method: 0 coin's (the ranks of all the
// values), 1 ranks within blocks, 2 the same weighted
// 1 / (N_b + 1) (van Elteren's). Returns an m x 11
// matrix: n1, n2, the statistic (coin's: the
// unstratified W; else the blocks' U, weighted and
// summed), its mean and variance,
// the unweighted sum of U, the sum of n1_b n2_b, the
// sides' medians, the mean of both sides' values, and
// the number of blocks with both sides.
//======================================================
SEXP C_strat_tests(
    SEXP sexp_Y, SEXP sexp_side, SEXP sexp_blocks, SEXP sexp_method,
    SEXP sexp_n_threads ) {

  int n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;

  ysrc_t src;
  ysrc_init(sexp_Y, n_thr, &src);
  int n = src.n, m = src.m;
  if (LENGTH(sexp_side) != n || LENGTH(sexp_blocks) != n)
    error("`side` and `blocks` must have one value per sample.");  // # nocov

  SEXP result = PROTECT(allocMatrix(REALSXP, m, 11));

  strat_tests(
    &src, INTEGER(sexp_side), INTEGER(sexp_blocks), asInteger(sexp_method),
    n_thr, REAL(result) );

  UNPROTECT(1);
  return result;
}


//======================================================
// R interface. Y: the columns, as C_da_gfc(). i1, i2:
// the samples (0-based) of each pair, side 1's and side
// 2's. test: 1 signed rank, 2 paired t. probs: the gfc's
// quantiles, or NULL. Returns an m x 14 matrix, column 0
// the number of complete pairs k; then
//   signed rank: 1 the nonzero differences, 2 V of the
//     ranks with zeros (Pratt's), 3 V without them
//     (Wilcoxon's), 4 the nonzero ties' sum of t^3 - t,
//     5 whether there are ties or zeros, 6-7 the exact
//     P(V <= v) and P(V >= v) of V with zeros (k < 50;
//     else NaN), 8 the nonzero differences' rank sum
//     (with zeros), 9 the median difference, 10 the
//     differences' ties (equal values), 11 the mean of
//     both sides' values, 12 the gfc;
//   paired t: 1 the mean difference, 2 its variance, 3-4
//     each side's mean, 11 the mean of both.
//======================================================
SEXP C_paired_tests(
    SEXP sexp_Y, SEXP sexp_i1, SEXP sexp_i2, SEXP sexp_test, SEXP sexp_probs,
    SEXP sexp_n_threads ) {

  int n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;

  ysrc_t src;
  ysrc_init(sexp_Y, n_thr, &src);
  int m = src.m;
  int P = LENGTH(sexp_i1);
  if (LENGTH(sexp_i2) != P) error("`i1` and `i2` must have the same length.");  // # nocov

  SEXP result = PROTECT(allocMatrix(REALSXP, m, 14));

  paired_tests(
    &src, INTEGER(sexp_i1), INTEGER(sexp_i2), P, asInteger(sexp_test),
    isNull(sexp_probs) ? NULL : REAL(sexp_probs),
    isNull(sexp_probs) ? 0 : LENGTH(sexp_probs), n_thr, REAL(result) );

  UNPROTECT(1);
  return result;
}
