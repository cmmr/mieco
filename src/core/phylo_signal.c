// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The two taxa x taxa distances behind phylo_signal() (Stegen et al. 2012,
// 2013): each taxon's niche optima, and the patristic distances among the
// tips of a tree, as a packed triangle.
//
//   ps_optima()      For taxon t and variable k, the mean of the variable
//                    over the samples weighted by the taxon's relative
//                    abundance in each, o_tk = sum_i a_it v_ik / sum_i a_it,
//                    a_it = x_it / X_i. Read sparsely (ecomatrix_t);
//                    the samples are summed in their order, so the values
//                    are the same however the table is stored. O(nnz k).
//
//   patristic()      d(i, j) for every pair of tips, in the order of a
//                    `dist` (by column of the lower triangle): the path
//                    lengths from each tip up to their lowest common
//                    ancestor, found in O(1) per pair from ptree_init()'s
//                    sparse table (phylo_structure.c). No tips x tips
//                    matrix but the result; the pairs are split over the
//                    threads, each writing its own, so the values are the
//                    same for any number of threads.

#include "mieco_core.h"
#include "phylo_signal.h"


//======================================================
// The optima, for a table `em` of n samples and p taxa.
//
//   env  n x k, the variables, one row per sample.
//
// Fills opt (p x k; NaN for a taxon absent from every
// sample) and w (p: sums of relative abundances).
//======================================================
void ps_optima (const ecomatrix_t *em, const double *env, int k, double *opt, double *w) {

  int n = em->n_samples, p = em->n_otus;

  const int    *pos = em->pos_vec;
  const int    *otu = em->otu_vec;
  const double *val = em->val_vec;

  for (size_t i = 0; i < (size_t) p * k; i++) opt[i] = 0;
  for (int t = 0; t < p; t++) w[t] = 0;

  for (int s = 0; s < n; s++) {
    double total = 0;
    for (int e = pos[s]; e < pos[s + 1]; e++) total += val[e];
    if (!(total > 0)) continue;
    for (int e = pos[s]; e < pos[s + 1]; e++) {
      double a = val[e] / total;
      int    t = otu[e];
      w[t] += a;
      for (int c = 0; c < k; c++) opt[t + (size_t) c * p] += a * env[s + (size_t) c * n];
    }
  }

  for (int t = 0; t < p; t++)
    for (int c = 0; c < k; c++)
      opt[t + (size_t) c * p] = (w[t] > 0) ? opt[t + (size_t) c * p] / w[t] : NAN;
}


//======================================================
// The patristic distances.
//======================================================
static ptree_t ps_pt;
static double *ps_out;
static int     ps_T;
static size_t  ps_k0, ps_k1;  // This round's pairs.


static size_t ps_col_start (int n, int j) {
  return (size_t) j * n - (size_t) j * (j + 1) / 2;
}


static void *ps_worker (void *arg) {

  worker_t *w = (worker_t *) arg;
  size_t len  = ps_k1 - ps_k0;
  size_t k    = ps_k0 + len * w->i / w->n;
  size_t end  = ps_k0 + len * (w->i + 1) / w->n;
  if (k >= end) return NULL;

  // The column of pair k: the last j whose column starts
  // at or before it.
  int lo = 0, hi = ps_T - 2;
  while (lo < hi) {
    int mid = lo + (hi - lo + 1) / 2;
    if (ps_col_start(ps_T, mid) <= k) lo = mid; else hi = mid - 1;
  }
  int j = lo;
  int i = j + 1 + (int) (k - ps_col_start(ps_T, j));

  for (; k < end; k++) {
    ps_out[k] = ptree_dist(&ps_pt, i, j);
    if (++i == ps_T) { j++; i = j + 1; }
  }

  return NULL;
}


//======================================================
// The patristic distances among the T tips of a binary
// tree (C_philr_tree()'s edges: tips 0 .. T - 1, internal
// nodes T .. 2T - 2; 2T - 2 of them), as a packed lower
// triangle (T >= 2), into out.
//======================================================
void patristic (int T, const int *epar, const int *echd, const double *elen,
                int cpus, double *out) {

  if (ptree_init(&ps_pt, T, epar, echd, elen))
    mi_error("The tree is not a binary tree over its tips."); // # nocov

  size_t N = (size_t) T * (T - 1) / 2;
  ps_out = out;
  ps_T   = T;

  // Rounds of pairs, checking for interrupts between them.
  size_t per_round = (size_t) 1 << 24;
  for (ps_k0 = 0; ps_k0 < N; ps_k0 = ps_k1) {
    ps_k1 = (N - ps_k0 > per_round) ? ps_k0 + per_round : N;
    int nt = threads_for(cpus, (double) (ps_k1 - ps_k0) * 4, 2e4);
    run_parallel(ps_worker, nt, nt > 1 ? 100 : 1);
    if (ps_k1 < N) mi_check_interrupt();
  }
}
