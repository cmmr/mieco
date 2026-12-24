// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The per-feature sums behind neutral_model() (R/neutral_model.r): for each
// group of samples and each feature, its total count and the number of the
// group's samples it is present in. Everything else (the fit of the
// immigration probability m, the intervals and the alternative models) is
// done in R over these K-length vectors.
//
// One pass over the table's stored values, in feature order (da_table_init()
// in da_tests.c, with no normalization). Each feature's sums run over its
// samples in order, so the results are the same for any number of threads.

#include "neutral_model.h"


static const da_table_t *nm_tab;
static const int        *nm_group;  // per sample: 0 .. G - 1, or -1 (left out)
static int               nm_G;
static double           *nm_total;  // G x D
static int              *nm_occ;    // G x D


static void *nm_worker (void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;

  const da_table_t *tab = nm_tab;
  int D = tab->D, G = nm_G;

  for (int f = thread_i; f < D; f += n_threads) {

    size_t  o     = (size_t) f * G;
    double *total = nm_total + o;
    int    *occ   = nm_occ   + o;

    for (int g = 0; g < G; g++) { total[g] = 0; occ[g] = 0; }

    for (int e = tab->fpos[f]; e < tab->fpos[f + 1]; e++) {
      int    g = nm_group[tab->fsam[e]];
      double v = tab->fval[e];
      if (g < 0) continue;
      total[g] += v;
      if (v > 0) occ[g]++;
    }
  }

  return NULL;
}



//======================================================
// The sums. For a count table of n samples and D
// features, by feature, `group` (one integer per sample:
// 0 .. G - 1, or -1 to leave the sample out) and G:
//
// Fills total and occ: G x D matrices of each feature's
// total count, and the number of samples it is present in
// (count > 0), in each group.
//======================================================
void neutral_stats(
    const da_table_t *tab, const int *group, int G, int n_thr,
    double *total, int *occ ) {

  int D = tab->D;

  // Threads only for enough work: about 10 ns per stored value.
  int nnz = tab->fpos[D];
  int nt  = threads_for(n_thr, ((double) nnz + D) * 10, 1e6);

  nm_tab   = tab;
  nm_group = group;
  nm_G     = G;
  nm_total = total;
  nm_occ   = occ;

  run_parallel(nm_worker, nt, D < 100 ? 100 : D);
}
