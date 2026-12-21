// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The two taxa x taxa distances behind phylo_signal() (Stegen et al. 2012,
// 2013): each taxon's niche optima, and the patristic distances among the
// tips of a tree, as a packed triangle.
//
//   C_ps_optima()    For taxon t and variable k, the mean of the variable
//                    over the samples weighted by the taxon's relative
//                    abundance in each, o_tk = sum_i a_it v_ik / sum_i a_it,
//                    a_it = x_it / X_i. Read sparsely (new_ecomatrix());
//                    the samples are summed in their order, so the values
//                    are the same however the table is stored. O(nnz k).
//
//   C_patristic()    d(i, j) for every pair of tips, in the order of a
//                    `dist` (by column of the lower triangle): the path
//                    lengths from each tip up to their lowest common
//                    ancestor, found in O(1) per pair from ptree_init()'s
//                    sparse table (phylo_structure.c). No tips x tips
//                    matrix but the result; the pairs are split over the
//                    threads, each writing its own, so the values are the
//                    same for any number of threads.

#include "mieco.h"


//======================================================
// R interface: the optima.
//
//   sexp_counts, sexp_margin  The table (any type that
//                             new_ecomatrix() reads).
//   sexp_env                  n x k double matrix, the
//                             variables, one row per sample.
//
// Returns list(optima = p x k matrix (NaN for a taxon
// absent from every sample), weight = p sums of relative
// abundances).
//======================================================
SEXP C_ps_optima (SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_env) {

  init_n_ptrs(20);
  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);

  int n = em->n_samples, p = em->n_otus, k = ncols(sexp_env);
  if (nrows(sexp_env) != n) { free_all(); error("`env` must have one row per sample."); } // # nocov

  const double *env = REAL(sexp_env);
  const int    *pos = em->pos_vec;
  const int    *otu = em->otu_vec;
  const double *val = em->val_vec;

  SEXP sexp_opt = PROTECT(allocMatrix(REALSXP, p, k));
  SEXP sexp_w   = PROTECT(allocVector(REALSXP, p));
  double *opt = REAL(sexp_opt), *w = REAL(sexp_w);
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
      opt[t + (size_t) c * p] = (w[t] > 0) ? opt[t + (size_t) c * p] / w[t] : R_NaN;

  free_all();

  SEXP sexp_res = PROTECT(allocVector(VECSXP, 2));
  SEXP sexp_nms = PROTECT(allocVector(STRSXP, 2));
  SET_VECTOR_ELT(sexp_res, 0, sexp_opt); SET_STRING_ELT(sexp_nms, 0, mkChar("optima"));
  SET_VECTOR_ELT(sexp_res, 1, sexp_w);   SET_STRING_ELT(sexp_nms, 1, mkChar("weight"));
  setAttrib(sexp_res, R_NamesSymbol, sexp_nms);

  UNPROTECT(4);
  return sexp_res;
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
// R interface: the patristic distances among the T tips
// of a binary tree (C_philr_tree()'s edges: tips 0 ..
// T - 1, internal nodes T .. 2T - 2), as a packed lower
// triangle (T >= 2).
//======================================================
SEXP C_patristic (SEXP sexp_epar, SEXP sexp_echd, SEXP sexp_elen,
                  SEXP sexp_T, SEXP sexp_cpus) {

  int T = asInteger(sexp_T), cpus = asInteger(sexp_cpus);
  if (T < 2 || length(sexp_epar) != 2 * T - 2 || length(sexp_echd) != 2 * T - 2 ||
      length(sexp_elen) != 2 * T - 2)
    error("Invalid arguments to C_patristic()."); // # nocov

  if (ptree_init(&ps_pt, T, INTEGER(sexp_epar), INTEGER(sexp_echd), REAL(sexp_elen)))
    error("The tree is not a binary tree over its tips."); // # nocov

  size_t N = (size_t) T * (T - 1) / 2;
  SEXP sexp_d = PROTECT(allocVector(REALSXP, (R_xlen_t) N));
  ps_out = REAL(sexp_d);
  ps_T   = T;

  // Rounds of pairs, checking for interrupts between them.
  size_t per_round = (size_t) 1 << 24;
  for (ps_k0 = 0; ps_k0 < N; ps_k0 = ps_k1) {
    ps_k1 = (N - ps_k0 > per_round) ? ps_k0 + per_round : N;
    int nt = threads_for(cpus, (double) (ps_k1 - ps_k0) * 4, 2e4);
    run_parallel(ps_worker, nt, nt > 1 ? 100 : 1);
    if (ps_k1 < N) R_CheckUserInterrupt();
  }

  UNPROTECT(1);
  return sexp_d;
}
