// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit

/*
 * Power by simulation for permanova_power() and alpha_power().
 *
 * A study of size s draws sizes[s, c] subjects from each group c
 * of a pilot study: without replacement (a partial Fisher-Yates
 * shuffle of the group's members, as scikit-bio's
 * subsample_power()), or with replacement (a bootstrap, as
 * micropower's bootDM()). Study k = s * n_draws + b + 1 (s and b
 * from 0) draws from PCG stream (pair_seed(seed, k), 0), so any
 * study can be redrawn on its own, by any thread.
 *
 * permanova_power() then runs a one-way PERMANOVA on each study,
 * with permanova()'s own kernel (permanova_factor_block() in
 * permanova.c) on the study's packed triangle of distances (a
 * repeated subject is at distance 0 from its copies). Its
 * permutations come from perm_source_get() with seed
 * pair_seed(seed, k), streams 1 .. n_perm: exactly those of
 * permanova(dm_k, groups_k, permutations = n_perm, seed =
 * pair_seed(seed, k)), so each study's F and p-value are
 * identical to that call's.
 *
 * Studies are independent tasks for run_parallel(); each runs
 * serially and writes only its own outputs, so results are
 * bit-identical for any number of threads.
 *
 * The draw scheme follows scikit-bio 0.7.4's subsample_power()
 * (skbio/stats/power.py), restructured for mieco. scikit-bio is
 * covered by this license:
 *
 * Copyright (c) 2013--, scikit-bio development team.
 * All rights reserved.
 *
 * Redistribution and use in source and binary forms, with or without modification,
 * are permitted provided that the following conditions are met:
 *
 * * Redistributions of source code must retain the above copyright notice, this
 *   list of conditions and the following disclaimer.
 *
 * * Redistributions in binary form must reproduce the above copyright notice, this
 *   list of conditions and the following disclaimer in the documentation and/or
 *   other materials provided with the distribution.
 *
 * * Neither the names scikit-bio, skbio, or biocore nor the names of its
 *   contributors may be used to endorse or promote products derived from
 *   this software without specific prior written permission.
 *
 * THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND
 * ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED
 * WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
 * DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR
 * ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES
 * (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
 * LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON
 * ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
 * (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
 * SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
 */

#include "power.h"

#include <float.h> // DBL_EPSILON


//======================================================
// Draw one study's subjects into idx (0-based, group by
// group in level order).
//
// members: the pilot's samples, sorted by group; group c
//          is members[gbeg[c]] .. members[gbeg[c + 1] - 1].
// size:    subjects to draw from each of the G groups.
// buf:     scratch, as long as the largest group.
//======================================================
static void draw_study(
    int seed, int k, const int *members, const int *gbeg, int G,
    const int *size, int replace, int *buf, int *idx ) {

  pcg32_random_t rng;
  pcg32_srandom_r(&rng, (uint64_t) pair_seed(seed, k), 0);

  int pos = 0;
  for (int c = 0; c < G; c++) {
    const int *mem = members + gbeg[c];
    int        len = gbeg[c + 1] - gbeg[c];
    if (replace) {
      for (int t = 0; t < size[c]; t++)
        idx[pos++] = mem[pcg32_bounded(&rng, (uint32_t) len)];
    }
    else {
      for (int t = 0; t < len; t++) buf[t] = mem[t];
      for (int t = 0; t < size[c]; t++) {
        int u   = t + (int) pcg32_bounded(&rng, (uint32_t) (len - t));
        int tmp = buf[t]; buf[t] = buf[u]; buf[u] = tmp;
        idx[pos++] = buf[t];
      }
    }
  }
}


// Group members, sorted by group (stable), and where each
// group starts. grp: 0 .. G - 1.
static void group_members(const int *grp, int n, int G, int *members, int *gbeg) {
  for (int c = 0; c <= G; c++) gbeg[c] = 0;
  for (int a = 0; a < n; a++) gbeg[grp[a] + 1]++;
  for (int c = 0; c < G; c++) gbeg[c + 1] += gbeg[c];
  int *fill = (int *) mi_alloc(G, sizeof(int));
  for (int c = 0; c < G; c++) fill[c] = gbeg[c];
  for (int a = 0; a < n; a++) members[fill[grp[a]]++] = a;
}


//======================================================
// The subjects of studies k = s * n_draws + b + 1, b = 0 ..
// n_draws - 1, for one size s, into out: N x n_draws, 1-based
// sample indices, N = sum(size). For alpha_power()'s draws,
// and for tests.
//
// grp:    each of the n pilot samples' group, 0 .. G - 1.
// size:   subjects per group (length G).
//======================================================
void power_draws(
    int n, const int *grp, int G, const int *size, int s, int n_draws,
    int seed, int replace, int *out ) {

  int *members = (int *) mi_alloc(n, sizeof(int));
  int *gbeg    = (int *) mi_alloc(G + 1, sizeof(int));
  int *buf     = (int *) mi_alloc(n, sizeof(int));
  group_members(grp, n, G, members, gbeg);

  int N = 0;
  for (int c = 0; c < G; c++) N += size[c];

  for (int b = 0; b < n_draws; b++) {
    int *idx = out + (size_t) b * N;
    draw_study(seed, s * n_draws + b + 1, members, gbeg, G, size, replace, buf, idx);
    for (int a = 0; a < N; a++) idx[a]++;
  }
}


//------------------------------------------------------
// permanova_power(): shared with the worker threads,
// read-only except for each task's outputs and each
// thread's workspace.
//------------------------------------------------------
static int           pp_n;        // Pilot samples.
static const double *pp_d;        // Pilot's packed triangle.
static int           pp_G;        // Groups.
static const int    *pp_members;  // See group_members().
static const int    *pp_gbeg;
static const int    *pp_size;     // This size: subjects per group.
static int           pp_N;        // ... their sum.
static int           pp_s;        // Its index (from 0).
static int           pp_n_draws;
static int           pp_n_perm;
static int           pp_seed;
static int           pp_replace;
static const int    *pp_order;    // 0 .. N - 1, for perm_source_t.
static double       *pp_work;     // Per-thread workspace ...
static size_t        pp_wlen;     // ... of this many doubles,
static int          *pp_iwork;    // ... and ints.
static size_t        pp_iwlen;
static double       *pp_p, *pp_f, *pp_r2, *pp_w2;  // n_draws x n_sizes


static void *power_worker(void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  int N         = pp_N;
  int G         = pp_G;
  size_t npair  = (size_t) N * (N - 1) / 2;

  double *d      = pp_work + (size_t) thread_i * pp_wlen;  // npair
  double *inv_ng = d + npair;                              // G
  double *fb     = inv_ng + G;                             // PERMANOVA_FW
  double *work   = fb + PERMANOVA_FW;                      // PERMANOVA_FW_WORK(N)
  int    *idx    = pp_iwork + (size_t) thread_i * pp_iwlen; // N
  int    *grp    = idx + N;                                 // N
  int    *p      = grp + N;                                 // N
  int    *buf    = p + N;                                   // pp_n

  // The study's groups: the first size[0] subjects are
  // group 0, and so on.
  int pos = 0;
  for (int c = 0; c < G; c++) {
    for (int t = 0; t < pp_size[c]; t++) grp[pos++] = c;
    inv_ng[c] = 1.0 / pp_size[c];
  }

  double df1 = G - 1, df2 = N - G;
  double tol = sqrt(DBL_EPSILON);  // perm_p()'s

  for (int b = thread_i; b < pp_n_draws; b += n_threads) {

    int k = pp_s * pp_n_draws + b + 1;
    draw_study(pp_seed, k, pp_members, pp_gbeg, G, pp_size, pp_replace, buf, idx);

    //--------------------------------------------------
    // The study's distances (0 between copies), and
    // trace(G) summed as permanova_ss() does: by column,
    // then over columns.
    //--------------------------------------------------
    double total = 0;
    for (int j = 0; j < N - 1; j++) {
      double *dj = d + dist_col_start(j, N);
      int     oj = idx[j];
      double  ss = 0;
      for (int i = j + 1; i < N; i++) {
        int    oi = idx[i];
        double v  = 0;
        if (oi > oj)      v = pp_d[dist_col_start(oj, pp_n) + (size_t) (oi - oj - 1)];
        else if (oi < oj) v = pp_d[dist_col_start(oi, pp_n) + (size_t) (oj - oi - 1)];
        dj[i - j - 1] = v;
        ss += v * v;
      }
      total += ss;
    }
    double sst = total / N;

    //--------------------------------------------------
    // F for the study (permutation 0) and each
    // permutation, as permanova(): (SS_A / df1) /
    // ((total - SS_A) / df2), with perm_p()'s ties.
    //--------------------------------------------------
    perm_source_t ps;
    int sbeg[2] = { 0, N };
    ps.n     = N;
    ps.perms = NULL;
    ps.seed  = (uint64_t) pair_seed(pp_seed, k);
    ps.order = pp_order;
    ps.sbeg  = sbeg;
    ps.ns    = 1;

    int    ok    = (sst > 0) && (df2 > 0);
    double f_obs = NAN, ss_obs = NAN;
    int    hits  = 0;

    for (int k0 = 0; k0 <= pp_n_perm && ok; k0 += PERMANOVA_FW) {
      int nb = pp_n_perm + 1 - k0;
      if (nb > PERMANOVA_FW) nb = PERMANOVA_FW;
      permanova_factor_block(d, N, grp, inv_ng, sst, &ps, k0, nb, work, p, fb);
      for (int t = 0; t < nb; t++) {
        double ss = fb[t];
        double f  = (ss / df1) / ((sst - ss) / df2);
        if (k0 + t == 0) { f_obs = f; ss_obs = ss; }
        else if (f >= f_obs - tol) hits++;
      }
    }

    size_t o = (size_t) pp_s * pp_n_draws + b;
    if (ok && !mi_isnan(f_obs)) {
      double ssw = sst - ss_obs;
      pp_p[o]  = (hits + 1.0) / (pp_n_perm + 1.0);
      pp_f[o]  = f_obs;
      pp_r2[o] = ss_obs / sst;
      pp_w2[o] = (ss_obs - df1 * ssw / df2) / (sst + ssw / df2);
    }
    else {
      pp_p[o] = pp_f[o] = pp_r2[o] = pp_w2[o] = MI_NA_REAL;
    }
  }

  return NULL;
}


//======================================================
// permanova_power()'s simulated studies: each one's p-value,
// pseudo-F, R^2 and omega^2 into p, F, r2 and w2, each
// n_draws x n_sizes (missing where it can't be tested: no
// residual degrees of freedom, or all distances 0).
//
// dm:     the pilot's packed lower triangle, n samples.
// grp:    each pilot sample's group, 0 .. G - 1.
// sizes:  n_sizes x G matrix (column-major) of subjects per
//         group.
//======================================================
void permanova_power(
    int n, const double *dm, const int *grp, int G, int n_sizes, const int *sizes,
    int n_draws, int n_perm, int seed, int replace, int n_threads,
    double *p, double *F, double *r2, double *w2 ) {

  pp_n       = n;
  pp_d       = dm;
  pp_G       = G;
  pp_n_draws = n_draws;
  pp_n_perm  = n_perm;
  pp_seed    = seed;
  pp_replace = replace;

  for (int a = 0; a < n; a++)
    if (grp[a] < 0 || grp[a] >= G) mi_error("Invalid arguments to C_permanova_power()."); // # nocov

  int *members = (int *) mi_alloc(n, sizeof(int));
  int *gbeg    = (int *) mi_alloc(G + 1, sizeof(int));
  group_members(grp, n, G, members, gbeg);
  pp_members = members;
  pp_gbeg    = gbeg;

  int *size = (int *) mi_alloc(G, sizeof(int));
  int  Nmax = 0;
  for (int s = 0; s < n_sizes; s++) {
    int N = 0;
    for (int c = 0; c < G; c++) {
      int v = sizes[s + (size_t) c * n_sizes];
      if (v < 1 || (!pp_replace && v > gbeg[c + 1] - gbeg[c]))
        mi_error("Invalid arguments to C_permanova_power()."); // # nocov
      N += v;
    }
    if (N > Nmax) Nmax = N;
  }

  int *order = (int *) mi_alloc(Nmax, sizeof(int));
  for (int a = 0; a < Nmax; a++) order[a] = a;
  pp_order = order;

  int nt_max = (n_threads < n_draws) ? n_threads : n_draws;
  pp_wlen  = (size_t) Nmax * (Nmax - 1) / 2 + G + PERMANOVA_FW + PERMANOVA_FW_WORK(Nmax);
  pp_iwlen = 3 * (size_t) Nmax + n;
  pp_work  = (double *) mi_alloc(pp_wlen  * nt_max, sizeof(double));
  pp_iwork = (int *)    mi_alloc(pp_iwlen * nt_max, sizeof(int));

  pp_p  = p;
  pp_f  = F;
  pp_r2 = r2;
  pp_w2 = w2;

  //--------------------------------------------------
  // One round per size, checking for interrupts
  // between them.
  //--------------------------------------------------
  for (int s = 0; s < n_sizes; s++) {

    int N = 0;
    for (int c = 0; c < G; c++) N += (size[c] = sizes[s + (size_t) c * n_sizes]);
    pp_size = size;
    pp_N    = N;
    pp_s    = s;

    // run_parallel() starts threads only when told of
    // at least 100 tasks: tell it so when each study
    // is enough work.
    double task_work = (double) N * (N - 1) / 2 * (n_perm + 1);
    int    hint      = (task_work > 1e5 && n_draws > 1) ? 100 : n_draws;
    run_parallel(power_worker, nt_max, hint);

    mi_check_interrupt();
  }
}
