// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The Bray-Curtis curve of core_occupancy() (R/core_occupancy.r): for each
// feature, the sum over every pair of samples of the absolute difference of
// its values,
//
//   d_f = sum_{i < j} |x_if - x_jf|.
//
// ShadeLab's Core_prioritizing_script.R (MIT; its notice is below)
// computes, for the top k ranked features, each pair's Bray-Curtis
// sum(|x_i - x_j|) / (2 nReads) on those features and averages over the
// pairs, recomputing every prefix (O(n^2 k^2)). Summed over pairs, the
// curve is a running sum over the ranked features of d_f / (2 N n_pairs),
// so it needs only d_f, which for one feature is
//
//   d_f = sum_r (r_before * v_(r) - S_(r))
//
// over its values sorted ascending, r_before the number of values before
// v_(r) and S_(r) their sum (zeros first: they add nothing to S). Each
// term is the sum of v_(r)'s differences from the values before it, so
// none is negative, and for whole counts (below 2^53) every step is exact.
// O(nnz log nnz) per feature, sparse tables stay sparse.
//
// The table is read by feature (da_table_init() in da_tests.c, with norm
// 'none' or 'percent': each sample's share of its total). Each feature's
// sum depends only on its own values, in a fixed order, so the output is
// identical for any number of threads, for dense and sparse input, and for
// either margin.
//
// ShadeLab's notice:
//
//   MIT License
//
//   Copyright (c) 2019 ShadeLab
//
//   Permission is hereby granted, free of charge, to any person obtaining a
//   copy of this software and associated documentation files (the
//   "Software"), to deal in the Software without restriction, including
//   without limitation the rights to use, copy, modify, merge, publish,
//   distribute, sublicense, and/or sell copies of the Software, and to
//   permit persons to whom the Software is furnished to do so, subject to
//   the following conditions:
//
//   The above copyright notice and this permission notice shall be included
//   in all copies or substantial portions of the Software.
//
//   THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS
//   OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
//   MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT.
//   IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY
//   CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT,
//   TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE
//   SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.

#include "mieco.h"

#define NORM_NONE    0
#define NORM_PERCENT 1


static const da_table_t *co_tab;
static const int        *co_use;    // per sample: >= 0 to use it, -1 to leave it out
static int               co_n;      // the samples used
static double           *co_buf;    // per thread: n doubles
static double           *co_out;    // D


static int co_cmp (const void *a, const void *b) {
  double x = *(const double *) a, y = *(const double *) b;
  return (x > y) - (x < y);
}


static void *co_worker (void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;

  const da_table_t *tab = co_tab;
  int     D   = tab->D;
  double *buf = co_buf + (size_t) thread_i * tab->n;

  for (int f = thread_i; f < D; f += n_threads) {

    int m = 0;
    for (int e = tab->fpos[f]; e < tab->fpos[f + 1]; e++) {
      double v = tab->fval[e];
      if (co_use[tab->fsam[e]] >= 0 && v != 0) buf[m++] = v;
    }
    if (m > 1) qsort(buf, (size_t) m, sizeof(double), co_cmp);

    int    z   = co_n - m;   // zeros, sorted before the (positive) values
    double sum = 0, d = 0;
    for (int r = 0; r < m; r++) {
      d   += (double) (z + r) * buf[r] - sum;
      sum += buf[r];
    }
    co_out[f] = d;
  }

  return NULL;
}



//======================================================
// R interface. For a table of n samples and D features
// (`margin` as in ecomatrix.c) of values of at least 0,
// normalized by `norm` (NORM_NONE or NORM_PERCENT), and
// `use` (one integer per sample: -1 to leave it out):
//
// Returns a double vector of D: each feature's sum over
// the pairs of used samples of |x_i - x_j|.
//======================================================
SEXP C_occupancy_bc(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_norm, SEXP sexp_use,
    SEXP sexp_n_threads ) {

  int norm  = asInteger(sexp_norm);
  int n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;
  if (norm != NORM_NONE && norm != NORM_PERCENT)
    error("`norm` must be 'none' or 'percent'.");  // # nocov

  da_table_t tab;
  da_table_init(sexp_counts, sexp_margin, norm, 0, n_thr, &tab);
  int n = tab.n, D = tab.D;

  if (LENGTH(sexp_use) != n)
    error("`use` must have one value per sample.");  // # nocov

  int n_use = 0;
  for (int s = 0; s < n; s++) if (INTEGER(sexp_use)[s] >= 0) n_use++;

  SEXP sexp_out = PROTECT(allocVector(REALSXP, D));

  // Threads only for enough work: about 30 ns per stored value (with its
  // sort).
  int nnz = tab.fpos[D];
  int nt  = threads_for(n_thr, ((double) nnz * 30 + (double) D * 10), 1e6);

  co_tab = &tab;
  co_use = INTEGER(sexp_use);
  co_n   = n_use;
  co_buf = (double *) R_alloc((size_t) nt * n + 1, sizeof(double));
  co_out = REAL(sexp_out);

  run_parallel(co_worker, nt, D < 100 ? 100 : D);

  UNPROTECT(1);
  return sexp_out;
}
