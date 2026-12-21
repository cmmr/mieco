// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// percentile_norm() (R/percentile_norm.r): a C port of percentile
// normalization from q2-perc-norm (github.com/cduvallet/q2-perc-norm, commit
// f8492bc of 2025-08-22: q2_perc_norm/_methods.py, _percentile_normalize_one_df()
// and percentile_normalize(); Gibbons, Duvallet & Alm 2018), with SciPy
// 1.18.1's scipy.stats.percentileofscore(kind = 'mean')
// (scipy/stats/_stats_py.py), which it calls. Restructured for mieco, see
// plans/percentile_norm.md:
//
//   * threaded over features, one pass per feature over every batch, with
//     the controls of each batch sorted once and binary searches in place
//     of percentileofscore()'s two comparisons with every control;
//   * zeros are replaced by draws from mieco's PCG streams (one per feature
//     and batch, so results are the same for any number of threads), not
//     NumPy's global generator, below a tenth of the smallest non-zero
//     relative abundance of the batch's kept features (q2-perc-norm's, of
//     the whole table's; only the zeros' order among themselves matters to
//     a percentile, and it is the same for either);
//   * samples stay in their input order (q2-perc-norm returns each batch's
//     controls, then its cases), and every feature kept in any batch is one
//     column, in input order, NA (q2-perc-norm's NaN) in the batches that
//     didn't keep it;
//   * the batches' means of the percentiles against the controls of every
//     batch pooled (a diagnostic of mieco's, for plot_means()).
//
// q2-perc-norm's notice:
//
//   Copyright (c) 2016, Claire Duvallet.
//   All rights reserved.
//
//   Redistribution and use in source and binary forms, with or without
//   modification, are permitted provided that the following conditions are
//   met:
//
//   * Redistributions of source code must retain the above copyright
//     notice, this list of conditions and the following disclaimer.
//
//   * Redistributions in binary form must reproduce the above copyright
//     notice, this list of conditions and the following disclaimer in the
//     documentation and/or other materials provided with the distribution.
//
//   * Neither the name of the copyright holder nor the names of its
//     contributors may be used to endorse or promote products derived from
//     this software without specific prior written permission.
//
//   THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS
//   IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED
//   TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A
//   PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER
//   OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL,
//   EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO,
//   PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR
//   PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF
//   LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING
//   NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
//   SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
//
// SciPy's notice:
//
//   Copyright (c) 2001-2002 Enthought, Inc. 2003, SciPy Developers.
//   All rights reserved.
//
//   Redistribution and use in source and binary forms, with or without
//   modification, are permitted provided that the following conditions
//   are met:
//
//   1. Redistributions of source code must retain the above copyright
//      notice, this list of conditions and the following disclaimer.
//
//   2. Redistributions in binary form must reproduce the above
//      copyright notice, this list of conditions and the following
//      disclaimer in the documentation and/or other materials provided
//      with the distribution.
//
//   3. Neither the name of the copyright holder nor the names of its
//      contributors may be used to endorse or promote products derived
//      from this software without specific prior written permission.
//
//   THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
//   "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
//   LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
//   A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
//   OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
//   SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT
//   LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
//   DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
//   THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
//   (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
//   OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
//
// The steps:
//
//   1. The table by feature, as relative abundances (da_table_init(),
//      'percent': each sample's values over its total).
//   2. Per feature (threads): in each batch, whether it is kept (non-zero
//      in at least `min_prevalence` of the batch's controls, or of its
//      cases), and its smallest non-zero value.
//   3. Per batch (main thread): m, the smallest non-zero value of its kept
//      features (1 if none).
//   4. Per feature (threads), in each batch that keeps it: zeros become
//      U * m / 10, U uniform on (0, 1) from stream f * B + b, drawn for the
//      batch's zeros in sample order (or given, `draws`); the controls'
//      values are sorted, and each sample's value v becomes
//      (#{c < v} + #{c <= v}) * (50 / n_c), percentileofscore(kind =
//      'mean'). Then the same against the controls of every batch that
//      keeps the feature, pooled, for the batches' means only.
//
// Each feature's results depend only on its own values and streams, and
// its sums run in sample order, so the output is identical for any number
// of threads, for dense and sparse input, and for either margin.

#include "mieco.h"

#define NORM_PERCENT 1


static const da_table_t *pn_tab;
static const int    *pn_batch;   // per sample: 0 .. B - 1
static const int    *pn_ctrl;    // per sample: 1 for a control
static const int    *pn_beg;     // B + 1 offsets into pn_sam
static const int    *pn_sam;     // each batch's samples, in sample order
static const int    *pn_nc;      // per batch: controls
static const int    *pn_nx;      // per batch: other samples (cases)
static int           pn_B;
static double        pn_thr;
static uint64_t      pn_seed;
static const double *pn_draws;   // NULL, or n x D uniforms
static const double *pn_m;       // per batch: the zeros' scale
static int          *pn_kept;    // D x B
static double       *pn_min;     // D x B: smallest non-zero value
static double       *pn_out;     // n x D
static double       *pn_before;  // D x B
static double       *pn_after;   // D x B
static double       *pn_overall; // D
static double       *pn_col;     // per thread: n
static double       *pn_cbuf;    // per thread: per
static size_t        pn_per;     // max(n, B)


static int cmp_double (const void *a, const void *b) {
  double x = *(const double *) a, y = *(const double *) b;
  return (x > y) - (x < y);
}


// The numbers of the m sorted values in v below d, and at most d.
static int n_below (const double *v, int m, double d) {
  int lo = 0, hi = m;
  while (lo < hi) {
    int mid = lo + (hi - lo) / 2;
    if (v[mid] < d) lo = mid + 1;
    else            hi = mid;
  }
  return lo;
}

static int n_at_most (const double *v, int m, double d) {
  int lo = 0, hi = m;
  while (lo < hi) {
    int mid = lo + (hi - lo) / 2;
    if (v[mid] <= d) lo = mid + 1;
    else             hi = mid;
  }
  return lo;
}


// SciPy's percentileofscore(controls, v, kind = 'mean'), the m controls
// sorted in c.
static double pct_mean (const double *c, int m, double v) {
  return (double) (n_below(c, m, v) + n_at_most(c, m, v)) * (50.0 / (double) m);
}


// Step 2: which features each batch keeps, and their smallest non-zero
// values.
static void *pn_filter_worker (void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;

  const da_table_t *tab = pn_tab;
  int B = pn_B;
  int *nzc = (int *) (pn_cbuf + (size_t) thread_i * pn_per);  // 2 B ints
  int *nzx = nzc + B;

  for (int f = thread_i; f < tab->D; f += n_threads) {

    double *mn = pn_min + (size_t) f * B;
    for (int b = 0; b < B; b++) { nzc[b] = 0; nzx[b] = 0; mn[b] = R_PosInf; }

    for (int e = tab->fpos[f]; e < tab->fpos[f + 1]; e++) {
      double v = tab->fval[e];
      if (v == 0) continue;
      int s = tab->fsam[e], b = pn_batch[s];
      if (pn_ctrl[s]) nzc[b]++; else nzx[b]++;
      if (v < mn[b]) mn[b] = v;
    }

    // q2-perc-norm's (ctrls >= otu_thresh) | (cases >= otu_thresh), each a
    // share of the batch's samples of that kind; a batch without cases
    // keeps by its controls alone (0 / 0 is NaN in pandas: not kept).
    for (int b = 0; b < B; b++) {
      int keep = (double) nzc[b] / (double) pn_nc[b] >= pn_thr;
      if (!keep && pn_nx[b] > 0) keep = (double) nzx[b] / (double) pn_nx[b] >= pn_thr;
      pn_kept[(size_t) f + (size_t) b * tab->D] = keep;
    }
  }

  return NULL;
}


// Step 4: the percentiles.
static void *pn_worker (void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;

  const da_table_t *tab = pn_tab;
  int     n = tab->n, D = tab->D, B = pn_B;
  double *y = pn_col  + (size_t) thread_i * n;
  double *c = pn_cbuf + (size_t) thread_i * n;

  for (int f = thread_i; f < D; f += n_threads) {

    double *out = pn_out + (size_t) f * n;
    da_table_column(tab, f, y);

    // The zeros of the batches that keep the feature.
    int any = 0;
    for (int b = 0; b < B; b++) {
      if (!pn_kept[(size_t) f + (size_t) b * D]) continue;
      any = 1;
      double scale = pn_m[b] / 10.0;
      rng_t  r;
      rng_seed(&r, pn_seed, (uint64_t) f * (uint64_t) B + (uint64_t) b);
      for (int k = pn_beg[b]; k < pn_beg[b + 1]; k++) {
        int s = pn_sam[k];
        if (y[s] != 0) continue;
        double u = pn_draws ? pn_draws[(size_t) s + (size_t) f * n] : rng_unif(&r);
        y[s] = u * scale;
      }
    }

    // Each batch's percentiles against its own controls.
    for (int b = 0; b < B; b++) {
      size_t o = (size_t) f + (size_t) b * D;
      if (!pn_kept[o]) {
        for (int k = pn_beg[b]; k < pn_beg[b + 1]; k++) out[pn_sam[k]] = NA_REAL;
        pn_after[o] = pn_before[o] = NA_REAL;
        continue;
      }
      int m = 0;
      for (int k = pn_beg[b]; k < pn_beg[b + 1]; k++)
        if (pn_ctrl[pn_sam[k]]) c[m++] = y[pn_sam[k]];
      qsort(c, (size_t) m, sizeof(double), cmp_double);
      double sum = 0;
      for (int k = pn_beg[b]; k < pn_beg[b + 1]; k++) {
        int s = pn_sam[k];
        out[s] = pct_mean(c, m, y[s]);
        sum   += out[s];
      }
      pn_after[o] = sum / (double) (pn_beg[b + 1] - pn_beg[b]);
    }

    if (!any) { pn_overall[f] = NA_REAL; continue; }

    // Against the controls of every batch that keeps it, pooled.
    int m = 0;
    for (int s = 0; s < n; s++)
      if (pn_ctrl[s] && pn_kept[(size_t) f + (size_t) pn_batch[s] * D]) c[m++] = y[s];
    qsort(c, (size_t) m, sizeof(double), cmp_double);
    double total = 0;
    int    n_all = 0;
    for (int b = 0; b < B; b++) {
      size_t o = (size_t) f + (size_t) b * D;
      if (!pn_kept[o]) continue;
      double sum = 0;
      for (int k = pn_beg[b]; k < pn_beg[b + 1]; k++) sum += pct_mean(c, m, y[pn_sam[k]]);
      pn_before[o] = sum / (double) (pn_beg[b + 1] - pn_beg[b]);
      total += sum;
      n_all += pn_beg[b + 1] - pn_beg[b];
    }
    pn_overall[f] = total / (double) n_all;
  }

  return NULL;
}



//======================================================
// R interface. For a table of n samples and D features
// (`margin` as in ecomatrix.c), with `batch` (one integer
// per sample, 0 .. n_batches - 1, every batch with at
// least one control), `ctrl` (one integer per sample, 1
// for a control), `min_prevalence` (in [0, 1]), `seed`,
// and `draws` (NULL, or an n x D matrix of uniforms on
// (0, 1) to use for the zeros, sample by sample):
//
// Returns list(
//   adjusted       double n x D: the percentiles, NA in
//                  the batches that don't keep a feature;
//   kept           logical D x B;
//   means_before   double D x B: each batch's mean
//                  percentile against the pooled controls;
//   means_after    double D x B: against its own;
//   overall        double D: the mean pooled percentile
//                  over the batches that keep the feature;
//   zero_scale     double B: m, the zeros are below m / 10).
//======================================================
SEXP C_percentile_norm(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_batch, SEXP sexp_ctrl,
    SEXP sexp_n_batches, SEXP sexp_min_prevalence, SEXP sexp_seed,
    SEXP sexp_draws, SEXP sexp_n_threads ) {

  int B     = asInteger(sexp_n_batches);
  int n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;
  if (B < 1) error("No batches.");  // # nocov

  da_table_t tab;
  da_table_init(sexp_counts, sexp_margin, NORM_PERCENT, 0, n_thr, &tab);
  int n = tab.n, D = tab.D;

  if (LENGTH(sexp_batch) != n || LENGTH(sexp_ctrl) != n)
    error("`batch` and `ctrl` must have one value per sample.");  // # nocov
  if (!isNull(sexp_draws) && (size_t) XLENGTH(sexp_draws) != (size_t) n * D)
    error("`draws` must be an n x D matrix.");  // # nocov

  const int *batch = INTEGER(sexp_batch);
  const int *ctrl  = INTEGER(sexp_ctrl);

  // Each batch's samples, in sample order, and its controls and cases.
  int *beg = (int *) R_alloc((size_t) B + 1, sizeof(int));
  int *sam = (int *) R_alloc((size_t) n + 1, sizeof(int));
  int *nc  = (int *) R_alloc((size_t) B, sizeof(int));
  int *nx  = (int *) R_alloc((size_t) B, sizeof(int));
  for (int b = 0; b <= B; b++) beg[b] = 0;
  for (int b = 0; b < B; b++)  nc[b] = nx[b] = 0;
  for (int s = 0; s < n; s++) {
    int b = batch[s];
    if (b < 0 || b >= B) error("`batch` must be in 0 .. n_batches - 1.");  // # nocov
    beg[b + 1]++;
    if (ctrl[s]) nc[b]++; else nx[b]++;
  }
  for (int b = 0; b < B; b++) {
    if (nc[b] < 1) error("Every batch needs a control.");  // # nocov
    beg[b + 1] += beg[b];
  }
  int *fill = (int *) R_alloc((size_t) B, sizeof(int));
  for (int b = 0; b < B; b++) fill[b] = beg[b];
  for (int s = 0; s < n; s++) sam[fill[batch[s]]++] = s;

  SEXP sexp_out     = PROTECT(allocMatrix(REALSXP, n, D));
  SEXP sexp_kept    = PROTECT(allocMatrix(LGLSXP, D, B));
  SEXP sexp_before  = PROTECT(allocMatrix(REALSXP, D, B));
  SEXP sexp_after   = PROTECT(allocMatrix(REALSXP, D, B));
  SEXP sexp_overall = PROTECT(allocVector(REALSXP, D));
  SEXP sexp_scale   = PROTECT(allocVector(REALSXP, B));

  // Threads only for enough work: about 40 ns per sample and feature, with
  // its two binary searches, and the sorts.
  double work = (double) n * D * 40 + (double) tab.fpos[D] * 10;
  int    nt   = threads_for(n_thr, work, 1e6);

  pn_tab     = &tab;
  pn_batch   = batch;
  pn_ctrl    = ctrl;
  pn_beg     = beg;
  pn_sam     = sam;
  pn_nc      = nc;
  pn_nx      = nx;
  pn_B       = B;
  pn_thr     = asReal(sexp_min_prevalence);
  pn_seed    = (uint64_t) (int64_t) asInteger(sexp_seed);
  pn_draws   = isNull(sexp_draws) ? NULL : REAL(sexp_draws);
  pn_kept    = LOGICAL(sexp_kept);
  pn_min     = (double *) R_alloc((size_t) D * B + 1, sizeof(double));
  pn_out     = REAL(sexp_out);
  pn_before  = REAL(sexp_before);
  pn_after   = REAL(sexp_after);
  pn_overall = REAL(sexp_overall);
  // Per thread: a column, and the controls (or 2 B counts).
  size_t per = (size_t) n > (size_t) B ? (size_t) n : (size_t) B;
  pn_per     = per;
  pn_col     = (double *) R_alloc((size_t) nt * per + 1, sizeof(double));
  pn_cbuf    = (double *) R_alloc((size_t) nt * per + 1, sizeof(double));

  run_parallel(pn_filter_worker, nt, D < 100 ? 100 : D);

  // Each batch's zero scale: the smallest non-zero value of its kept
  // features (1 when they are all zero).
  double *m = REAL(sexp_scale);
  for (int b = 0; b < B; b++) {
    double mb = R_PosInf;
    for (int f = 0; f < D; f++) {
      size_t o = (size_t) f + (size_t) b * D;
      double v = pn_min[(size_t) f * B + b];
      if (pn_kept[o] && v < mb) mb = v;
    }
    m[b] = R_FINITE(mb) ? mb : 1;
  }
  pn_m = m;

  run_parallel(pn_worker, nt, D < 100 ? 100 : D);

  SEXP result = PROTECT(allocVector(VECSXP, 6));
  SET_VECTOR_ELT(result, 0, sexp_out);
  SET_VECTOR_ELT(result, 1, sexp_kept);
  SET_VECTOR_ELT(result, 2, sexp_before);
  SET_VECTOR_ELT(result, 3, sexp_after);
  SET_VECTOR_ELT(result, 4, sexp_overall);
  SET_VECTOR_ELT(result, 5, sexp_scale);

  SEXP names = PROTECT(allocVector(STRSXP, 6));
  SET_STRING_ELT(names, 0, mkChar("adjusted"));
  SET_STRING_ELT(names, 1, mkChar("kept"));
  SET_STRING_ELT(names, 2, mkChar("means_before"));
  SET_STRING_ELT(names, 3, mkChar("means_after"));
  SET_STRING_ELT(names, 4, mkChar("overall"));
  SET_STRING_ELT(names, 5, mkChar("zero_scale"));
  setAttrib(result, R_NamesSymbol, names);

  UNPROTECT(8);
  return result;
}
