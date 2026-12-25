// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// dirmult_ttest() follows dirmult_ttest(), _dirmult_draw() and
// _welch_draw_stats() from scikit-bio 0.7.4
// (skbio/stats/composition/_dirmult.py), under this license:
//
//   Copyright (c) 2013--, scikit-bio development team.
//   All rights reserved.
//
//   Redistribution and use in source and binary forms, with or without
//   modification, are permitted provided that the following conditions are
//   met:
//
//   * Redistributions of source code must retain the above copyright notice,
//     this list of conditions and the following disclaimer.
//
//   * Redistributions in binary form must reproduce the above copyright
//     notice, this list of conditions and the following disclaimer in the
//     documentation and/or other materials provided with the distribution.
//
//   * Neither the names scikit-bio, skbio, or biocore nor the names of its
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
// Its scale model (scale_sd) follows clr.sm() from ALDEx3 1.4.0
// (R/scale.R), and its pooled_sd, mean and effect follow aldex.effect()
// and .aldex_pooled_var() from ALDEx3 1.4.0 (R/aldex-summary.R), under
// this license:
//
//   Copyright (c) 2026 ALDEx3 authors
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
//
// clr.sm() gives each sample the log2 scale -mean(log2 composition) + X' L,
// with one N(0, gamma^2) coefficient per row of the design X per Monte
// Carlo draw: samples with the same design share the shift. For the two
// sides of a contrast (X = intercept + treatment indicator), the
// intercept's shift cancels from every difference, and the treatment's,
// L ~ N(0, scale_sd^2) in log2 units, is added to each draw's difference
// of clr means (scaled by log 2 here, which works in natural logs); the
// variances, being within sides, don't change.
//
// aldex.effect() reports, per feature, the mean over the draws of the
// pooled within-group standard deviation, sqrt(((n0 - 1) var0 + (n1 - 1)
// var1) / (n0 + n1 - 2)) of the log abundances (clr plus the scale shift,
// which a side shares, so the clr's variances), and the mean over the
// draws of the coefficient divided by it (cohens.d), the coefficient being
// the difference of the sides' means for the design "treatment versus
// reference". Here: pooled_sd and effect, with the scale model's shift in
// the difference; and mean, the mean clr over the samples of the contrast,
// averaged over the draws.
//
// The rest of this file is Copyright 2026 mieco authors, under the MIT
// license above. The Gamma draws are rng_dist.c's (on PCG, not NumPy's
// PCG64 sampler, so the draws themselves differ from scikit-bio's); the
// t distribution is R's mi_pt() and mi_qt() (scikit-bio: SciPy's stdtr() and
// stdtrit()).
//
// For each draw d = 0 .. n_draws - 1:
//
//   Phase A (threads, one task per sample of the contrast): the sample's
//   row of log G, G_f ~ Gamma(x_f + pseudocount, 1), from its own PCG
//   stream (seed, d * (n + 1) + s), features in order; then the clr, by
//   subtracting the row's mean. (Or, for the tests, the log of given G.)
//
//   Phase B (threads, one task per block of features): Welch's difference
//   (treatment minus reference), standard error and degrees of freedom,
//   in scikit-bio's order of operations; and the pooled standard deviation
//   and the mean of both sides.
//
//   Then, on this thread (R's mi_pt() and mi_qt() are not thread-safe when they
//   warn): the scale model's shift of every difference (one normal draw
//   from stream (seed, d * (n + 1) + n)), t, the one-sided tail
//   probability, the interval's bounds, the effect (the shifted difference
//   over the pooled standard deviation), and the running sums, minima and
//   maxima across draws, in draw order, as scikit-bio's loop.
//
// Every task depends only on its own sample or features, and the sums run
// in draw order on one thread, so results are identical for any number of
// threads. Memory: one (samples in the contrast) x D buffer of doubles.

#include "dirmult.h"

#define DM_BLOCK 64     // features per phase B task

static int           dm_D;
static int           dm_m;          // samples in the contrast
static const int    *dm_sam;        // their indices in the table
static const int    *dm_side;       // 1 treatment, 2 reference, per contrast sample
static int           dm_n1, dm_n2;
static const int    *dm_pos;        // the table, by sample (ecomatrix)
static const int    *dm_otu;
static const double *dm_val;
static double        dm_pc;
static uint64_t      dm_seed;
static uint64_t      dm_n;          // samples in the table
static int           dm_draw;
static const double *dm_given;      // n x D x n_draws given G, or NULL
static double       *dm_clr;        // m x D, row by row
static double       *dm_diff, *dm_se, *dm_dof;
static double       *dm_psd, *dm_mean;  // pooled sd, mean of both sides


// Phase A: each sample's row of clr values.
static void *draw_worker (void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  int D = dm_D;

  for (int i = thread_i; i < dm_m; i += n_threads) {

    int     s   = dm_sam[i];
    double *row = dm_clr + (size_t) i * D;

    if (dm_given) {
      const double *g = dm_given + (size_t) dm_draw * dm_n * D + s;
      for (int f = 0; f < D; f++) row[f] = log(g[(size_t) f * dm_n]);
    }
    else {
      // The sample's values, densely, then the draws in feature order, so
      // that a sparse table gives the same numbers as a dense one.
      for (int f = 0; f < D; f++) row[f] = 0;
      for (int e = dm_pos[s]; e < dm_pos[s + 1]; e++) row[dm_otu[e]] = dm_val[e];

      rng_t rng;
      rng_seed(&rng, dm_seed, (uint64_t) dm_draw * (dm_n + 1) + (uint64_t) s);
      for (int f = 0; f < D; f++) row[f] = rng_log_gamma(&rng, row[f] + dm_pc);
    }

    double sum = 0;
    for (int f = 0; f < D; f++) sum += row[f];
    double mean = sum / D;
    for (int f = 0; f < D; f++) row[f] -= mean;
  }
  return NULL;
}


// Phase B: Welch's difference, standard error and degrees of freedom, per
// feature, as _welch_draw_stats(): means, then variances (ddof = 1) as
// sums of squared deviations from them, summed in sample order.
static void *welch_worker (void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  int D = dm_D, m = dm_m;
  double n1 = dm_n1, n2 = dm_n2;

  double s1[DM_BLOCK], s2[DM_BLOCK], q1[DM_BLOCK], q2[DM_BLOCK];
  int n_blocks = (D + DM_BLOCK - 1) / DM_BLOCK;

  for (int b = thread_i; b < n_blocks; b += n_threads) {

    int f0 = b * DM_BLOCK;
    int nf = D - f0 < DM_BLOCK ? D - f0 : DM_BLOCK;

    for (int k = 0; k < nf; k++) s1[k] = s2[k] = q1[k] = q2[k] = 0;

    for (int i = 0; i < m; i++) {
      const double *row = dm_clr + (size_t) i * D + f0;
      double       *acc = dm_side[i] == 1 ? s1 : s2;
      for (int k = 0; k < nf; k++) acc[k] += row[k];
    }
    for (int k = 0; k < nf; k++) { s1[k] /= n1; s2[k] /= n2; }   // means

    for (int i = 0; i < m; i++) {
      const double *row  = dm_clr + (size_t) i * D + f0;
      const double *mean = dm_side[i] == 1 ? s1 : s2;
      double       *acc  = dm_side[i] == 1 ? q1 : q2;
      for (int k = 0; k < nf; k++) { double r = row[k] - mean[k]; acc[k] += r * r; }
    }

    for (int k = 0; k < nf; k++) {
      dm_psd[f0 + k]  = sqrt((q1[k] + q2[k]) / (n1 + n2 - 2));
      dm_mean[f0 + k] = (n1 * s1[k] + n2 * s2[k]) / (n1 + n2);
      double vn1 = (q1[k] / (n1 - 1)) / n1;
      double vn2 = (q2[k] / (n2 - 1)) / n2;
      double var_sum = vn1 + vn2;
      double den = (vn1 * vn1) / (n1 - 1) + (vn2 * vn2) / (n2 - 1);
      dm_diff[f0 + k] = s1[k] - s2[k];
      dm_dof[f0 + k]  = (var_sum * var_sum) / den;
      dm_se[f0 + k]   = sqrt(var_sum);
    }
  }
  return NULL;
}


// NaN-propagating minimum and maximum, as numpy.minimum() and maximum().
static inline double nan_min (double a, double b) {
  return (mi_isnan(a) || mi_isnan(b)) ? NAN : (b < a ? b : a);
}
static inline double nan_max (double a, double b) {
  return (mi_isnan(a) || mi_isnan(b)) ? NAN : (b > a ? b : a);
}


//======================================================
// dirmult_ttest(), of a table of n samples and D features
// by sample (pos, otu, val: as ecomatrix_t's, in memory
// that an error or an interrupt frees).
//
// side_all: per sample of the table: 1 treatment, 2
//           reference, 0 not in the contrast.
// prob:     the t quantile of the interval (0.975 for a
//           95% interval).
// sc_sd:    the scale model's sd, in log2 units (0 for
//           none), negative to negate the shifts (when the
//           reference group sorts first).
// given:    NULL, or n x D x n_draws Gamma draws to use
//           instead of sampling (tests).
//
// Fills `out` (see dirmult.h).
//======================================================
void dirmult_ttest(
    int n, int D, const int *pos, const int *otu, const double *val,
    const int *side_all, double pc, int n_draws, double prob, double sc_sd,
    int seed, const double *given, int n_thr, const dirmult_ttest_t *out ) {

  // The samples in the contrast, in table order.
  int m = 0, n1 = 0, n2 = 0;
  for (int s = 0; s < n; s++) if (side_all[s]) m++;
  int *sam  = (int *) mi_alloc((size_t) m + 1, sizeof(int));
  int *side = (int *) mi_alloc((size_t) m + 1, sizeof(int));
  m = 0;
  for (int s = 0; s < n; s++)
    if (side_all[s]) {
      sam[m] = s; side[m++] = side_all[s];
      if (side_all[s] == 1) n1++; else n2++;
    }

  double *clr  = (double *) mi_alloc((size_t) m * D + 1, sizeof(double));
  double *diff = (double *) mi_alloc((size_t) D, sizeof(double));
  double *se   = (double *) mi_alloc((size_t) D, sizeof(double));
  double *dof  = (double *) mi_alloc((size_t) D, sizeof(double));
  double *psd  = (double *) mi_alloc((size_t) D, sizeof(double));
  double *mn   = (double *) mi_alloc((size_t) D, sizeof(double));

  dm_D     = D;
  dm_m     = m;
  dm_sam   = sam;
  dm_side  = side;
  dm_n1    = n1;
  dm_n2    = n2;
  dm_pos   = pos;
  dm_otu   = otu;
  dm_val   = val;
  dm_pc    = pc;
  dm_seed  = (uint64_t) seed;
  dm_n     = (uint64_t) n;
  dm_given = given;
  dm_clr   = clr;
  dm_diff  = diff;
  dm_se    = se;
  dm_dof   = dof;
  dm_psd   = psd;
  dm_mean  = mn;

  // Threads only for enough work: about 30 ns per Gamma draw, 3 ns per
  // value in phase B.
  int nt_a = threads_for(n_thr, (double) m * D * 30, 1e6);
  int nt_b = threads_for(n_thr, (double) m * D * 3,  1e6);
  int n_blocks = (D + DM_BLOCK - 1) / DM_BLOCK;

  // Running sums, minima and maxima, as scikit-bio.
  double *tstat_sum = out->t,        *delta_sum = out->log2_fc;
  double *lower     = out->ci_lower, *upper     = out->ci_upper;
  double *pval_sum  = out->p_value;
  double *psd_sum   = out->pooled_sd, *mean_sum = out->mean;
  double *eff_sum   = out->effect;
  for (int f = 0; f < D; f++) {
    tstat_sum[f] = delta_sum[f] = pval_sum[f] = 0;
    psd_sum[f] = mean_sum[f] = eff_sum[f] = 0;
    lower[f] = INFINITY;
    upper[f] = (-INFINITY);
  }

  int details = out->draws[0] != NULL;
  double *d_diff = out->draws[0], *d_se   = out->draws[1], *d_dof = out->draws[2],
         *d_t    = out->draws[3], *d_p    = out->draws[4], *d_lo  = out->draws[5],
         *d_hi   = out->draws[6], *d_psd  = out->draws[7], *d_mean = out->draws[8];

  double *shift_d = out->shift;
  double  log2_   = log(2.0);

  for (int d = 0; d < n_draws; d++) {

    dm_draw = d;
    run_parallel(draw_worker,  nt_a, m < 100 ? 100 : m);
    run_parallel(welch_worker, nt_b, n_blocks < 100 ? 100 : n_blocks);

    // The scale model: the same shift of every difference in this draw.
    double shift = 0;
    if (sc_sd != 0) {
      rng_t rng;
      rng_seed(&rng, dm_seed, (uint64_t) d * (dm_n + 1) + dm_n);
      shift = rng_norm(&rng) * sc_sd * log2_;
      for (int f = 0; f < D; f++) diff[f] += shift;
    }
    shift_d[d] = shift;

    for (int f = 0; f < D; f++) {

      double t = diff[f] / se[f];
      tstat_sum[f] += t;

      // The one-sided tail; doubled once, after the loop. No mi_pt() or mi_qt()
      // for degrees of freedom that aren't positive (NaN from a side of
      // one sample, or a feature constant on both sides).
      double p = NAN, q = NAN;
      if (dof[f] > 0) {
        p = mi_pt(-fabs(t), dof[f], 1, 0);
        q = mi_qt(prob, dof[f], 1, 0);
      }
      pval_sum[f] += p;

      double margin = q * se[f];
      double lo = diff[f] - margin;
      double hi = diff[f] + margin;
      lower[f] = nan_min(lower[f], lo);
      upper[f] = nan_max(upper[f], hi);

      delta_sum[f] += diff[f];

      psd_sum[f]  += psd[f];
      mean_sum[f] += mn[f];
      eff_sum[f]  += diff[f] / psd[f];

      if (details) {
        size_t k = (size_t) f * n_draws + d;
        d_diff[k] = diff[f]; d_se[k] = se[f]; d_dof[k] = dof[f];
        d_t[k] = t; d_p[k] = p; d_lo[k] = lo; d_hi[k] = hi;
        d_psd[k] = psd[f]; d_mean[k] = mn[f];
      }
    }

    if (d + 1 < n_draws && mi_interrupted()) {  // # nocov start: needs a user interrupt
      mi_error("Interrupted.");
    }                                             // # nocov end
  }

  // Averages across draws, then base 2, in scikit-bio's order.
  for (int f = 0; f < D; f++) {
    delta_sum[f] /= n_draws;
    tstat_sum[f] /= n_draws;
    pval_sum[f]  *= 2.0 / n_draws;
    delta_sum[f] /= log2_;
    upper[f]     /= log2_;
    lower[f]     /= log2_;
    psd_sum[f]   /= n_draws;
    mean_sum[f]  /= n_draws;
    eff_sum[f]   /= n_draws;
    psd_sum[f]   /= log2_;
    mean_sum[f]  /= log2_;
  }
}
