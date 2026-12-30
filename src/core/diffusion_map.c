// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The fixed-bandwidth Gaussian kernel, its Berry-Harlim-Giannakis
// bandwidth choice, and the alpha normalization follow pydiffmap 0.2.0.1
// (pydiffmap/kernel.py and pydiffmap/diffusion_map.py), which carries this
// notice:
//
//   MIT License
//
//   Copyright (c) 2018 Ralf Banisch, Erik Henning Thiede, Zofia Trstanova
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
// The adaptive Gaussian kernel (Haghverdi et al. 2016) and the symmetric
// transition matrix follow scanpy 1.13.0 (scanpy/neighbors/_connectivity.py,
// gauss(); scanpy/neighbors/__init__.py, Neighbors.compute_transitions()),
// which carries this notice:
//
//   BSD 3-Clause License
//
//   Copyright (c) 2025 scverse(R)
//   Copyright (c) 2017 F. Alexander Wolf, P. Angerer, Theis Lab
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
//   IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO,
//   THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR
//   PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR
//   CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL,
//   EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO,
//   PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR
//   PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF
//   LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING
//   NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
//   SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
//
// Both are C ports, restructured for mieco (see plans/diffusion_map.md).
// scanpy's default UMAP kernel is built by C_umap_graph() in umap.c.

/*
 * Diffusion maps (Coifman & Lafon 2006), from a distance matrix.
 *
 * Two stages, each an entry point, so that R can check each and
 * the tests can feed a reference's kernel to the second:
 *
 *   C_diffmap_kernel()  Exact k nearest neighbours (excluding
 *                       self) from the packed dist triangle, then
 *                       a symmetric sparse kernel on the union of
 *                       the neighbour lists (an edge if either end
 *                       lists the other):
 *
 *     1 "gaussian" (pydiffmap): K_ij = exp(-d_ij^2 / (4 eps)),
 *       with K_ii = 1 (pydiffmap's neighbour lists include each
 *       sample itself). eps is given, or chosen by Berry,
 *       Harlim & Giannakis's rule, as pydiffmap's
 *       choose_optimal_epsilon_BGH(): over eps = 2^-40, ...,
 *       2^40, the eps where log T(eps) = log sum exp(-v / 4 eps)
 *       rises fastest against log eps, where v runs over the
 *       squared neighbour distances, n zeros for the samples
 *       themselves included. pydiffmap symmetrizes by the
 *       elementwise maximum, which is the same weight, as
 *       K_ij depends only on d_ij.
 *
 *     2 "adaptive" (scanpy's method = "gauss"): sigma_i^2 is the
 *       median of the squared distances to i's k neighbours, and
 *       K_ij = sqrt(2 s_i s_j / (s_i^2 + s_j^2))
 *              * exp(-d_ij^2 / (s_i^2 + s_j^2)),
 *       with K_ii = 0. Symmetric in i and j, so the union is
 *       again simply the edge set.
 *
 *   C_diffmap_eigen()   From any symmetric kernel K (sparse, by
 *                       rows), the alpha-normalized kernel
 *                       K_a = Q^-a K Q^-a (Q = diag of K's row
 *                       sums), its row sums d, and the symmetric
 *                       T = D^-1/2 K_a D^-1/2, which has the
 *                       eigenvalues of the transition matrix
 *                       P = D^-1 K_a; P's right eigenvectors are
 *                       psi = D^-1/2 phi for T's eigenvectors phi.
 *                       (pydiffmap normalizes K D^-a by rows, the
 *                       same P; scanpy uses a = 1.)
 *
 *     T's top eigenvalue is 1, once per connected component of
 *     the graph, with eigenvectors u_m = sqrt(d) on component m
 *     (normalized), 0 elsewhere. The trivial one, constant psi,
 *     is sum_m sqrt(D_m / D) u_m (D_m: component m's sum of d;
 *     D: the total). The other c - 1 eigenvalue-1 vectors are
 *     built explicitly, by Gram-Schmidt in the span of the u_m
 *     (on e_2, e_3, ... in component order), so that they are
 *     well defined. The rest are the top eigenpairs of
 *
 *         B = T - (1 - s) sum_m u_m u_m'
 *
 *     which moves the u_m from eigenvalue 1 to s, below the rest
 *     of T's spectrum: by dense QL for n <= DM_DENSE (s = -1),
 *     else by the shared block Lanczos solver (lanczos.c), as
 *     umap.c's spectral initialization does for one component.
 *     There, s is a little below Gershgorin's lower bound on
 *     P's (and so T's) eigenvalues, min_i (2 P_ii - 1), and at
 *     least -1. A Gaussian kernel with a small bandwidth makes
 *     P nearly the identity, its spectrum a narrow band below
 *     1; keeping B's spectrum as narrow speeds up Lanczos
 *     several fold, since its convergence depends on the gaps
 *     between eigenvalues relative to the spectrum's width.
 *     Lanczos actually runs on a polynomial in B that spreads
 *     the eigenvalues near 1 further apart (see below).
 *
 *     Each psi is scaled so that sum_i pi_i psi_i^2 = 1, with
 *     pi = d / D the stationary distribution: psi_i =
 *     phi_i sqrt(D / d_i) for unit phi. R scales them by
 *     lambda^t.
 *
 * Determinism: neighbours, kernel rows, row sums and products
 * with T are each computed by one thread per row (or block of
 * rows, or per eps), in a fixed order; reductions across rows
 * run on the main thread in row order. Results are identical
 * for any number of threads.
 */

#include "diffusion_map.h"

#include <float.h>  // DBL_MAX
#include <limits.h> // INT_MAX

// Up to this many samples, eigenpairs come from a dense solver.
#define DM_LINK  1e-8   // The smallest link (diffmap_eigen()).
#define DM_DENSE 64

// Lanczos basis: up to DM_BASIS vectors, within DM_BASIS_BYTES
// for each of its two n x M blocks (V and f(B) V); a
// Rayleigh-Ritz step every DM_RR_EVERY products; and the
// degree of the polynomial f (odd).
#define DM_BASIS       100
#define DM_BASIS_BYTES 67108864.0
#define DM_RR_EVERY    4
#define DM_DEGREE      5

// Rows per task in products with T.
#define DM_ROWS 256

// BGH's grid: eps = 2^DM_EPS_LO, ..., 2^DM_EPS_HI.
#define DM_EPS_LO -40
#define DM_EPS_HI  40
#define DM_N_EPS   (DM_EPS_HI - DM_EPS_LO + 1)


//======================================================
// Stage 1: neighbours and kernel.
//======================================================

static int     kn_n;
static int     kn_k;
static int    *kn_idx;   // n x k, row-major, 0-based.
static double *kn_dist;  // n x k, row-major.

static int     kr_kernel;
static int     kr_diag;  // Include K_ii (= 1)?
static double  kr_eps;
static double *kr_ssq;   // sigma^2 (adaptive)
static double *kr_sig;   // sigma   (adaptive)

static int    *kr_rp;     // Reverse lists: n + 1 offsets.
static int    *kr_rj;     // Sources, ascending within a list.
static double *kr_rd;     // Their distances.
static int    *kr_sorted; // n x k: row slots by neighbour index.
static int    *kr_cnt;    // n: entries in each output row.
static int    *kr_p;      // n + 1 output offsets (pass 2).
static int    *kr_j;      // Output column indices.
static double *kr_x;      // Output kernel values.


// The kernel's value for samples i != j at distance d.
static inline double kernel_val(int i, int j, double d) {

  double d2 = d * d;

  if (kr_kernel == KERNEL_GAUSSIAN)
    return exp(-d2 / (4.0 * kr_eps));

  double num = 2 * kr_sig[i] * kr_sig[j];
  double den = kr_ssq[i] + kr_ssq[j];
  return sqrt(num / den) * exp(-d2 / den);
}


// Pass 1 (kr_p == NULL) counts each row's entries; pass 2
// writes them. Each row merges its own neighbours (by
// index) with the samples that list it.
static void *kernel_worker(void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  int n         = kn_n;
  int k         = kn_k;

  for (int i = thread_i; i < n; i += n_threads) {

    const int    *idx = kn_idx    + (size_t) i * k;
    const double *nd  = kn_dist   + (size_t) i * k;
    const int    *ord = kr_sorted + (size_t) i * k;

    int a = 0, b = kr_rp[i], b_end = kr_rp[i + 1];
    int cnt = 0, out = kr_p ? kr_p[i] : 0;
    int diag = kr_diag;

    while (a < k || b < b_end || diag) {

      int    ja = INT_MAX, jb = INT_MAX, j;
      double d  = 0;

      if (a < k)     ja = idx[ord[a]];
      if (b < b_end) jb = kr_rj[b];

      // The diagonal, in its place among the columns.
      if (diag && i < ja && i < jb) {
        if (kr_p) { kr_j[out] = i; kr_x[out] = 1.0; out++; }
        cnt++;
        diag = 0;
        continue;
      }

      if (ja <= jb) { j = ja; d = nd[ord[a]]; a++; if (jb == j) b++; }
      else          { j = jb; d = kr_rd[b];   b++; }

      if (kr_p) { kr_j[out] = j; kr_x[out] = kernel_val(i, j, d); out++; }
      cnt++;
    }

    kr_cnt[i] = cnt;
  }

  return NULL;
}


// BGH: log T(eps) for each eps on the grid, one eps per task.
static const double *bgh_v;    // n x k squared distances.
static size_t        bgh_len;
static double       *bgh_logt; // DM_N_EPS


static void *bgh_worker(void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  int n         = kn_n;

  for (int e = thread_i; e < DM_N_EPS; e += n_threads) {

    double eps4 = 4.0 * ldexp(1.0, DM_EPS_LO + e);

    // The largest exponent is 0 (the samples themselves),
    // so log-sum-exp needs no shift: n ones, plus the rest.
    double s = (double) n;
    for (size_t r = 0; r < bgh_len; r++)
      s += exp(-bgh_v[r] / eps4);

    bgh_logt[e] = log(s);
  }

  return NULL;
}


//------------------------------------------------------
// `kernel` is KERNEL_GAUSSIAN or KERNEL_ADAPTIVE; `eps` is
// the gaussian's, or NaN to choose it by BGH. Fills `res`
// (arrays mi_alloc()'d) and, for the adaptive kernel,
// `sigma` (n; else not used, and may be NULL).
//------------------------------------------------------
void diffmap_kernel(
    const double *dist, int n, int k, int kernel, double eps, int n_threads,
    double *sigma, diffmap_kernel_t *res ) {

  size_t nk = (size_t) n * k;

  kn_n    = n;
  kn_k    = k;
  kn_idx  = (int *)    mi_alloc(nk, sizeof(int));
  kn_dist = (double *) mi_alloc(nk, sizeof(double));

  knn_from_dist(dist, n, k, 0, kn_idx, kn_dist, n_threads); // knn.c

  kr_kernel = kernel;
  kr_diag   = (kernel == KERNEL_GAUSSIAN);
  kr_ssq    = NULL;
  kr_sig    = NULL;

  double dimension = MI_NA_REAL;


  //--------------------------------------------------
  // Bandwidths.
  //--------------------------------------------------
  if (kernel == KERNEL_GAUSSIAN) {

    if (mi_isnan(eps)) {

      double *v = (double *) mi_alloc(nk, sizeof(double));
      for (size_t r = 0; r < nk; r++) v[r] = kn_dist[r] * kn_dist[r];

      double logt[DM_N_EPS];
      bgh_v    = v;
      bgh_len  = nk;
      bgh_logt = logt;
      run_parallel(bgh_worker, threads_for(n_threads, (double) nk * DM_N_EPS, 1e5), 100);

      // Steepest rise of log T against log eps; the first
      // if tied, as numpy.argmax().
      int    best  = 0;
      double top   = -DBL_MAX;
      for (int e = 0; e < DM_N_EPS - 1; e++) {
        double lo  = log(ldexp(1.0, DM_EPS_LO + e));
        double hi  = log(ldexp(1.0, DM_EPS_LO + e + 1));
        double der = (logt[e + 1] - logt[e]) / (hi - lo);
        if (der > top) { top = der; best = e; }
      }

      eps       = ldexp(1.0, DM_EPS_LO + best);
      dimension = nearbyint(2 * top); // numpy.round(): half to even
    }

    kr_eps = eps;
  }
  else {

    eps    = MI_NA_REAL;
    kr_sig = sigma;
    kr_ssq = (double *) mi_alloc(n, sizeof(double));

    // Median of the squared distances (sorted already).
    for (int i = 0; i < n; i++) {
      const double *nd = kn_dist + (size_t) i * k;
      double ssq = (k % 2)
        ? nd[k / 2] * nd[k / 2]
        : (nd[k / 2 - 1] * nd[k / 2 - 1] + nd[k / 2] * nd[k / 2]) / 2;
      kr_ssq[i] = ssq;
      kr_sig[i] = sqrt(ssq);
    }
  }


  //--------------------------------------------------
  // The union of the neighbour lists.
  //--------------------------------------------------

  // Reverse lists: (i -> j, d) filed under j, by i.
  kr_rp = (int *) mi_alloc(n + 1, sizeof(int));
  memset(kr_rp, 0, (n + 1) * sizeof(int));
  for (size_t e = 0; e < nk; e++) kr_rp[kn_idx[e] + 1]++;
  for (int i = 0; i < n; i++) kr_rp[i + 1] += kr_rp[i];

  int *fill = (int *) mi_alloc(n, sizeof(int));
  memcpy(fill, kr_rp, n * sizeof(int));
  kr_rj = (int *)    mi_alloc(nk, sizeof(int));
  kr_rd = (double *) mi_alloc(nk, sizeof(double));
  for (size_t e = 0; e < nk; e++) {
    int j = kn_idx[e];
    kr_rj[fill[j]] = (int) (e / k);
    kr_rd[fill[j]] = kn_dist[e];
    fill[j]++;
  }

  // Each row's neighbour slots, by neighbour index
  // (insertion sort; k is usually small).
  kr_sorted = (int *) mi_alloc(nk, sizeof(int));
  for (int i = 0; i < n; i++) {
    const int *idx = kn_idx    + (size_t) i * k;
    int       *ord = kr_sorted + (size_t) i * k;
    for (int a = 0; a < k; a++) {
      int b = a;
      while (b > 0 && idx[ord[b - 1]] > idx[a]) { ord[b] = ord[b - 1]; b--; }
      ord[b] = a;
    }
  }

  kr_cnt = (int *) mi_alloc(n, sizeof(int));
  kr_p   = NULL;
  run_parallel(kernel_worker, n_threads, n);

  int *p = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  p[0] = 0;
  for (int i = 0; i < n; i++) p[i + 1] = p[i] + kr_cnt[i];

  kr_p = p;
  kr_j = (int *)    mi_alloc((size_t) p[n] + 1, sizeof(int));
  kr_x = (double *) mi_alloc((size_t) p[n] + 1, sizeof(double));
  run_parallel(kernel_worker, n_threads, n);
  kr_p = NULL;

  res->p         = p;
  res->j         = kr_j;
  res->x         = kr_x;
  res->epsilon   = eps;
  res->dimension = dimension;
}



//======================================================
// Stage 2: transition matrix and eigenvectors.
//======================================================

static int           tr_n;
static const int    *tr_p;
static const int    *tr_j;
static double       *tr_x;    // Kernel, then K_a, then T, in place.
static const double *tr_s;    // Row scaling for the current pass.
static double       *tr_sum;  // Row sums out.
static const int    *tr_memb; // Component of each sample (0-based).
static const double *tr_u;    // u_m(i), for i's component m.
static int           tr_c;    // Components.

static int           tr_m;    // Columns in this product.
static const double *tr_in;   // n x tr_m, column-major.
static double       *tr_out;  // n x tr_m, column-major.


// Row sums of tr_x, after scaling it: x_ij <- (s_i x_ij) s_j
// (if tr_s), in place.
static void *rows_worker(void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  int n         = tr_n;
  int n_tasks   = (n + DM_ROWS - 1) / DM_ROWS;

  for (int task = thread_i; task < n_tasks; task += n_threads) {
    int i1 = (task + 1) * DM_ROWS;
    if (i1 > n) i1 = n;
    for (int i = task * DM_ROWS; i < i1; i++) {
      double s = 0;
      for (int e = tr_p[i]; e < tr_p[i + 1]; e++) {
        if (tr_s) tr_x[e] = (tr_s[i] * tr_x[e]) * tr_s[tr_j[e]];
        s += tr_x[e];
      }
      if (tr_sum) tr_sum[i] = s;
    }
  }

  return NULL;
}


// tr_out = T tr_in, by blocks of rows.
static void *prod_worker(void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  int n         = tr_n;
  int n_tasks   = (n + DM_ROWS - 1) / DM_ROWS;

  for (int task = thread_i; task < n_tasks; task += n_threads) {
    int i1 = (task + 1) * DM_ROWS;
    if (i1 > n) i1 = n;
    for (int c = 0; c < tr_m; c++) {
      const double *in  = tr_in  + (size_t) c * n;
      double       *out = tr_out + (size_t) c * n;
      for (int i = task * DM_ROWS; i < i1; i++) {
        double s = 0;
        for (int e = tr_p[i]; e < tr_p[i + 1]; e++)
          s += tr_x[e] * in[tr_j[e]];
        out[i] = s;
      }
    }
  }

  return NULL;
}


typedef struct {
  int     n_threads;
  double  shift; // 1 - s
  int     degree;
  double  a, b;  // f(x) = (a x - b)^degree
  double *tmp;   // n x (block size)
  double *h;     // tr_c
} diffmap_ctx_t;


// W = B V = T V - (1 - s) sum_m u_m (u_m' V), for m columns.
static void b_apply(const double *V, double *W, int m, diffmap_ctx_t *dc) {

  int n = tr_n;

  tr_m   = m;
  tr_in  = V;
  tr_out = W;
  int n_tasks = (n + DM_ROWS - 1) / DM_ROWS;
  run_parallel(prod_worker, n_tasks >= 4 ? threads_for(dc->n_threads, (double) tr_p[n] * m, 2e5) : 1, 100);

  for (int c = 0; c < m; c++) {
    const double *v = V + (size_t) c * n;
    double       *w = W + (size_t) c * n;
    memset(dc->h, 0, tr_c * sizeof(double));
    for (int i = 0; i < n; i++) dc->h[tr_memb[i]] += tr_u[i] * v[i];
    for (int i = 0; i < n; i++) w[i] -= dc->shift * dc->h[tr_memb[i]] * tr_u[i];
  }
}


// W = f(B) V. A lanczos_op_t.
static void diffmap_op(const double *V, double *W, int m, void *ctx) {

  diffmap_ctx_t *dc = (diffmap_ctx_t *) ctx;
  size_t len = (size_t) tr_n * m;

  const double *in = V;
  for (int r = 0; r < dc->degree; r++) {
    double *out = (r % 2 == dc->degree % 2) ? dc->tmp : W;
    if (dc->degree == 1) out = W;
    b_apply(in, out, m, dc);
    if (dc->degree > 1)
      for (size_t i = 0; i < len; i++) out[i] = dc->a * out[i] - dc->b * in[i];
    in = out;
  }
}


//------------------------------------------------------
// A symmetric kernel by rows (0-based p and
// j, ascending columns, values x_in), alpha, the number of
// non-trivial eigenpairs wanted (k <= n - 1), and threads.
// Fills `memb`, each sample's component (1-based, numbered
// in order of first sample), and `res` (arrays
// mi_alloc()'d).
//------------------------------------------------------
void diffmap_eigen(
    const int *p, const int *j_in, const double *x_in, int n, double alpha,
    int k, int n_threads, int *memb, diffmap_eigen_t *res ) {

  int     nnz = p[n];
  double *x   = (double *) mi_alloc(nnz > 0 ? nnz : 1, sizeof(double));
  memcpy(x, x_in, nnz * sizeof(double));

  tr_n = n;
  tr_p = p;
  tr_j = j_in;
  tr_x = x;

  double *q = (double *) mi_alloc(n, sizeof(double));
  double *s = (double *) mi_alloc(n, sizeof(double));
  double *d = (double *) mi_alloc(n, sizeof(double));

  // run_parallel() runs fewer than 100 tasks on one thread,
  // so the workers' own count of tasks isn't passed.
  int n_tasks       = (n + DM_ROWS - 1) / DM_ROWS;
  int n_row_threads = (n_tasks >= 4) ? threads_for(n_threads, (double) nnz, 2e5) : 1;


  //--------------------------------------------------
  // K_a = Q^-a K Q^-a, its row sums d, and
  // T = D^-1/2 K_a D^-1/2, all in place.
  //--------------------------------------------------
  tr_s = NULL; tr_sum = q;
  run_parallel(rows_worker, n_row_threads, 100);

  for (int i = 0; i < n; i++)
    if (!(q[i] > 0))
      mi_error("Sample %d has no positive kernel weight to any sample.", i + 1);  // # nocov: each kernel links every sample with a positive weight

  if (alpha != 0) {
    for (int i = 0; i < n; i++)
      s[i] = (alpha == 1) ? 1.0 / q[i] : pow(q[i], -alpha);
    tr_s = s; tr_sum = d;
    run_parallel(rows_worker, n_row_threads, 100);
  }
  else {
    memcpy(d, q, n * sizeof(double));
  }

  for (int i = 0; i < n; i++) {
    if (!(d[i] > 0 && mi_isfinite(d[i])))
      mi_error("The normalized kernel's row sums must be positive and finite; try a smaller `alpha`.");  // # nocov: kernel weights are at most 1 and their row sums positive, so no overflow
    s[i] = 1.0 / sqrt(d[i]);
  }
  tr_s = s; tr_sum = NULL;
  run_parallel(rows_worker, n_row_threads, 100);


  //--------------------------------------------------
  // Connected components, by union-find, numbered in
  // order of first sample. A link that a walk takes once
  // in 1e8 steps is none: the eigenvalues that it keeps
  // from 1 differ by as little, and their vectors would
  // be any mixture that rounding makes of them.
  //--------------------------------------------------
  int *parent = (int *) mi_alloc(n, sizeof(int));
  for (int i = 0; i < n; i++) parent[i] = i;
  for (int i = 0; i < n; i++) {
    for (int e = tr_p[i]; e < tr_p[i + 1]; e++) {
      if (x[e] < DM_LINK || tr_j[e] == i) continue;
      int a = i, b = tr_j[e];
      while (parent[a] != a) a = parent[a] = parent[parent[a]];
      while (parent[b] != b) b = parent[b] = parent[parent[b]];
      if (a != b) { if (a < b) parent[b] = a; else parent[a] = b; }
    }
  }

  int  c    = 0;
  for (int i = 0; i < n; i++) {
    int a = i;
    while (parent[a] != a) a = parent[a];
    memb[i] = (a == i) ? c++ : memb[a];
  }
  for (int i = 0; i < n; i++)
    for (int e = tr_p[i]; e < tr_p[i + 1]; e++) if (memb[i] != memb[tr_j[e]]) x[e] = 0;


  //--------------------------------------------------
  // u_m, and the totals of d.
  //--------------------------------------------------
  double *Dm = (double *) mi_alloc(c, sizeof(double));
  double *u  = (double *) mi_alloc(n, sizeof(double));
  double  D  = 0;
  memset(Dm, 0, c * sizeof(double));
  for (int i = 0; i < n; i++) { Dm[memb[i]] += d[i]; D += d[i]; }
  for (int i = 0; i < n; i++) u[i] = sqrt(d[i]) / sqrt(Dm[memb[i]]);

  int kexp = (c - 1 < k) ? c - 1 : k;
  int klz  = k - kexp;
  if (klz > n - c) klz = n - c;
  int kout = kexp + klz;

  double *val   = (double *) mi_alloc((size_t) kout + 1, sizeof(double));
  double *vec   = (double *) mi_alloc((size_t) n * kout + 1, sizeof(double));
  int converged = 1;


  //--------------------------------------------------
  // The c - 1 non-trivial eigenvalue-1 vectors: in the
  // basis u_1..u_c, Gram-Schmidt of e_2, e_3, ...
  // against a = (sqrt(D_m / D)) and each other. On
  // component m, psi_i = b_m sqrt(D / D_m).
  //--------------------------------------------------
  if (kexp > 0) {

    double *a = (double *) mi_alloc(c, sizeof(double));
    double *B = (double *) mi_alloc((size_t) c * kexp, sizeof(double));
    for (int m = 0; m < c; m++) a[m] = sqrt(Dm[m] / D);

    for (int r = 0; r < kexp; r++) {

      double *b = B + (size_t) r * c;
      for (int m = 0; m < c; m++) b[m] = 0;
      b[r + 1] = 1;

      // Twice, for orthogonality to rounding.
      for (int pass = 0; pass < 2; pass++) {
        double h = lz_dot(a, b, c);
        for (int m = 0; m < c; m++) b[m] -= h * a[m];
        for (int r2 = 0; r2 < r; r2++) {
          const double *b2 = B + (size_t) r2 * c;
          h = lz_dot(b2, b, c);
          for (int m = 0; m < c; m++) b[m] -= h * b2[m];
        }
      }

      double nrm = sqrt(lz_dot(b, b, c));
      for (int m = 0; m < c; m++) b[m] /= nrm;

      val[r] = 1;
      double *out = vec + (size_t) r * n;
      for (int i = 0; i < n; i++)
        out[i] = b[memb[i]] * sqrt(D / Dm[memb[i]]);
    }
  }


  //--------------------------------------------------
  // The top klz eigenpairs of B = T - (1 - s) sum u_m u_m'.
  //--------------------------------------------------
  if (klz > 0) {

    double *lzvec = vec + (size_t) kexp * n;
    double *lzval = val + kexp;

    if (n <= DM_DENSE) {

      double *A   = (double *) mi_alloc((size_t) n * n, sizeof(double));
      double *ev  = (double *) mi_alloc((size_t) n * n, sizeof(double));
      double *ew  = (double *) mi_alloc(n, sizeof(double));
      double *tmp = (double *) mi_alloc(2 * (size_t) n, sizeof(double));

      memset(A, 0, (size_t) n * n * sizeof(double));
      for (int i = 0; i < n; i++)
        for (int e = tr_p[i]; e < tr_p[i + 1]; e++)
          A[i + (size_t) tr_j[e] * n] = x[e];
      for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
          if (memb[i] == memb[j]) A[i + (size_t) j * n] -= 2 * u[i] * u[j];

      if (lz_sym_eigen(A, n, ew, ev, tmp)) converged = 0; // # nocov
      lz_tied_axes(ew, n, ev, n, NULL, 0, tmp);

      memcpy(lzval, ew, klz * sizeof(double));
      memcpy(lzvec, ev, (size_t) n * klz * sizeof(double));
    }
    else {

      tr_memb = memb;
      tr_u    = u;
      tr_c    = c;

      // s: below Gershgorin's bound min_i (2 T_ii - 1) on T's
      // eigenvalues (T_ii = P_ii; P's rows sum to 1), by a tenth
      // of the band's width, and at least -1.
      double lo = 1;
      for (int i = 0; i < n; i++)
        for (int e = tr_p[i]; e < tr_p[i + 1]; e++)
          if (tr_j[e] == i && 2 * x[e] - 1 < lo) lo = 2 * x[e] - 1;
      int has_diag = 1;
      for (int i = 0; i < n && has_diag; i++) {
        has_diag = 0;
        for (int e = tr_p[i]; e < tr_p[i + 1]; e++) if (tr_j[e] == i) has_diag = 1;
      }
      if (!has_diag) lo = -1;
      double sft = lo - 0.1 * (1 - lo);
      if (sft < -1) sft = -1;

      int deg = DM_DEGREE;
      diffmap_ctx_t ctx = {
        .n_threads = n_threads,
        .shift     = 1 - sft,
        .degree    = deg,
        .a         = 2 / (1 - sft),
        .b         = (1 + sft) / (1 - sft),
        .tmp       = (double *) mi_alloc((size_t) n * (klz + 4), sizeof(double)),
        .h         = (double *) mi_alloc(c, sizeof(double)) };

      // Lanczos runs on f(B) = ((2 B - (1 + s) I) / (1 - s))^5,
      // which maps B's spectrum [s, 1] onto [-1, 1] (so its scale
      // is 1) and, being odd, keeps the order of its eigenvalues,
      // so the top eigenvectors are the same. Those near 1 are
      // usually close together (P is close to the identity on
      // smooth vectors, its eigenvalues about 1 - eps times the
      // Laplacian's), and Lanczos converges slowly on such
      // clusters; f spreads them 2 * 5 / (1 - s) times as far
      // apart relative to the spectrum's width, for 5 cheap
      // sparse products per step, so it needs several times
      // fewer steps, each with the same cost of keeping the basis
      // orthogonal. A Rayleigh-Ritz step with B itself then gives
      // B's eigenvalues. The basis has up to DM_BASIS vectors,
      // while V and f(B) V stay within 2 x 64 MB, and Rayleigh-
      // Ritz runs every DM_RR_EVERY steps: a larger basis needs
      // fewer steps on clusters, but each Rayleigh-Ritz step
      // costs the cube of its size.
      double fit = DM_BASIS_BYTES / (8.0 * n);
      int    mb  = (fit >= DM_BASIS) ? DM_BASIS : (fit <= 60) ? 60 : (int) fit;

      lanczos_t lz = {
        .n = n, .k = klz, .dims = n, .deflate = 0, .scale = 1,
        .max_basis = mb, .rr_every = DM_RR_EVERY,
        .op = diffmap_op, .ctx = &ctx, .n_threads = n_threads,
        .vecs = lzvec, .vals = lzval,
        .resid = (double *) mi_alloc(klz, sizeof(double)) };

      lanczos(&lz);
      converged = lz.converged;

      if (deg > 1) {
        // Rayleigh-Ritz with B itself on the vectors found.
        double *BV  = (double *) mi_alloc((size_t) n * klz, sizeof(double));
        double *H   = (double *) mi_alloc((size_t) klz * klz, sizeof(double));
        double *Y   = (double *) mi_alloc((size_t) klz * klz, sizeof(double));
        double *ew  = (double *) mi_alloc(klz, sizeof(double));
        double *tmp = (double *) mi_alloc((size_t) klz + n, sizeof(double));
        double *nv  = (double *) mi_alloc((size_t) n * klz, sizeof(double));
        b_apply(lzvec, BV, klz, &ctx);
        for (int a = 0; a < klz; a++)
          for (int b = 0; b < klz; b++)
            H[a + (size_t) b * klz] = lz_dot(lzvec + (size_t) a * n, BV + (size_t) b * n, n);
        for (int a = 0; a < klz; a++)
          for (int b = 0; b < a; b++)
            H[a + (size_t) b * klz] = H[b + (size_t) a * klz] = (H[a + (size_t) b * klz] + H[b + (size_t) a * klz]) / 2;
        lz_sym_eigen(H, klz, ew, Y, tmp);
        lz_combine(lzvec, n, klz, Y, klz, nv);
        lz_tied_axes(ew, klz, nv, n, NULL, 0, tmp);
        memcpy(lzvec, nv, (size_t) n * klz * sizeof(double));
        memcpy(lzval, ew, klz * sizeof(double));
      }
    }

    // psi = phi sqrt(D / d).
    for (int i = 0; i < n; i++) s[i] = sqrt(D / d[i]);
    for (int r = 0; r < klz; r++) {
      double *out = lzvec + (size_t) r * n;
      for (int i = 0; i < n; i++) out[i] *= s[i];
    }
  }

  for (int i = 0; i < n; i++) memb[i]++;

  res->k          = kout;
  res->values     = val;
  res->vectors    = vec;
  res->components = c;
  res->converged  = converged;
}
