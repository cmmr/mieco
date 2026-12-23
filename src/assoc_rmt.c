// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The eigenvalues behind assoc_rmt()'s random-matrix-theory threshold,
// written from the papers of Luo et al. (2006, 2007) and Deng et al.
// (2012); MENAP and iNAP publish no code, and RMThreshold (GPL) was run for
// its outputs only. See plans/network_null_models.md and R/assoc_rmt.r.
//
// For each cutoff t, the matrix of absolute associations |r_ij| with the
// values below t (and the zeros) set to 0 and 1 on the diagonal, over the
// features with at least one value left off the diagonal, and its
// eigenvalues (lz_sym_eigenvalues(), lanczos.c: dense, O(k^3) for k
// features). The unfolding and the tests of the spacings are done in R.
//
// Threads: one task per cutoff, each writing its own result vector, so
// results are identical for any number of threads.
//
// Luo, F., Yang, Y., Zhong, J., et al. (2007). Constructing gene
//   co-expression networks and predicting functions of unknown genes by
//   random matrix theory. BMC Bioinformatics, 8, 299.
// Deng, Y., Jiang, Y.-H., Yang, Y., He, Z., Luo, F., & Zhou, J. (2012).
//   Molecular ecological network analyses. BMC Bioinformatics, 13, 113.

#include "mieco.h"

#include <math.h>


static const double *rm_v;      // p(p - 1)/2: |r| of the pairs, packed by column.
static int           rm_p;      // Features.
static const double *rm_t;      // The cutoffs.
static int           rm_nt;     // ... how many.
static const int    *rm_k;      // Features kept at each cutoff.
static double      **rm_out;    // Each cutoff's eigenvalues (k of them).
static char         *rm_work;   // Per-thread workspace ...
static size_t        rm_wlen;   // ... of this many bytes.
static int           rm_failed;


static void *rm_worker(void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  int p         = rm_p;

  char   *w    = rm_work + (size_t) thread_i * rm_wlen;
  int    *idx  = (int *) w;      w += (size_t) p * sizeof(int);
  double *tmp  = (double *) w;   w += 2 * (size_t) p * sizeof(double);
  double *A    = (double *) w;

  for (int c = thread_i; c < rm_nt; c += n_threads) {

    int k = rm_k[c];
    if (k < 2) continue;
    double t = rm_t[c];

    // The kept features' local indices.
    for (int i = 0; i < p; i++) idx[i] = -1;
    size_t x = 0;
    for (int j = 0; j < p; j++)
      for (int i = j + 1; i < p; i++, x++)
        if (rm_v[x] > 0 && rm_v[x] >= t) idx[i] = idx[j] = 0;
    int kk = 0;
    for (int i = 0; i < p; i++) if (idx[i] == 0) idx[i] = kk++;

    // The thresholded matrix, lower triangle (column-major).
    memset(A, 0, (size_t) k * k * sizeof(double));
    for (int i = 0; i < k; i++) A[(size_t) i * k + i] = 1;
    x = 0;
    for (int j = 0; j < p; j++) {
      for (int i = j + 1; i < p; i++, x++) {
        double v = rm_v[x];
        if (v > 0 && v >= t) A[(size_t) idx[j] * k + idx[i]] = v;
      }
    }

    // A is read (lower triangle) as it is copied into
    // itself, so it can be its own workspace.
    if (lz_sym_eigenvalues(A, k, rm_out[c], A, tmp)) rm_failed = 1; // # nocov
  }

  return NULL;
}


//======================================================
// R interface.
//
// v:     |r| of every pair, packed by column as in a
//        dist (p(p - 1)/2 values, none NA).
// p:     features.
// t:     the cutoffs.
// cpus:  threads.
//
// Returns list(n_nodes, n_edges, eigenvalues): for each
// cutoff, the features with an edge (a pair with
// |r| >= t and |r| > 0), the edges, and the eigenvalues
// of their matrix (decreasing; none below 2 features).
//======================================================
SEXP C_assoc_rmt(SEXP sexp_v, SEXP sexp_p, SEXP sexp_t, SEXP sexp_cpus) {

  int p    = asInteger(sexp_p);
  int cpus = asInteger(sexp_cpus);
  int nt   = LENGTH(sexp_t);
  if (p < 2 || cpus < 1 || (double) LENGTH(sexp_v) != (double) p * (p - 1) / 2)
    error("Invalid arguments to C_assoc_rmt()."); // # nocov

  const double *v = REAL(sexp_v);
  const double *t = REAL(sexp_t);

  // Each feature's largest |r|, which says whether it is
  // kept at a cutoff.
  double *vmax = (double *) R_alloc((size_t) p, sizeof(double));
  for (int i = 0; i < p; i++) vmax[i] = 0;
  size_t x = 0;
  for (int j = 0; j < p; j++)
    for (int i = j + 1; i < p; i++, x++) {
      if (v[x] > vmax[i]) vmax[i] = v[x];
      if (v[x] > vmax[j]) vmax[j] = v[x];
    }

  SEXP res = PROTECT(allocVector(VECSXP, 3));
  SEXP sk  = PROTECT(allocVector(INTSXP,  nt)); SET_VECTOR_ELT(res, 0, sk);
  SEXP se  = PROTECT(allocVector(REALSXP, nt)); SET_VECTOR_ELT(res, 1, se);
  SEXP sev = PROTECT(allocVector(VECSXP,  nt)); SET_VECTOR_ELT(res, 2, sev);
  int    *k = INTEGER(sk);
  double *e = REAL(se);

  int    kmax = 0;
  double work = 0;
  rm_out = (double **) R_alloc((size_t) nt > 0 ? (size_t) nt : 1, sizeof(double *));
  for (int c = 0; c < nt; c++) {
    int kc = 0;
    for (int i = 0; i < p; i++) if (vmax[i] > 0 && vmax[i] >= t[c]) kc++;
    double ec = 0;
    size_t len = (size_t) p * (p - 1) / 2;
    for (size_t y = 0; y < len; y++) if (v[y] > 0 && v[y] >= t[c]) ec++;
    k[c] = kc;
    e[c] = ec;
    SEXP ev = allocVector(REALSXP, kc >= 2 ? kc : 0);
    SET_VECTOR_ELT(sev, c, ev);
    rm_out[c] = REAL(ev);
    if (kc >= 2) {
      if (kc > kmax) kmax = kc;
      work += (double) kc * kc * kc;
    }
  }

  if (kmax >= 2) {
    rm_v  = v;
    rm_p  = p;
    rm_t  = t;
    rm_nt = nt;
    rm_k  = k;
    rm_failed = 0;

    rm_wlen = (size_t) p * sizeof(int) + 2 * (size_t) p * sizeof(double) +
              (size_t) kmax * kmax * sizeof(double);
    rm_wlen = (rm_wlen + 15) / 16 * 16;

    int n_thr = threads_for(cpus, work, 2e6);
    if (n_thr > nt) n_thr = nt;
    rm_work = R_alloc((size_t) n_thr * rm_wlen, 1);

    run_parallel(rm_worker, n_thr, n_thr > 1 ? 100 : 1);

    if (rm_failed) warning("An eigenvalue did not converge."); // # nocov
  }

  UNPROTECT(4);
  return res;
}
