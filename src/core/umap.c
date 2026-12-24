// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The smooth-kNN calibration, fuzzy union, and batch-mode optimizer
// (UMAP's and LargeVis's gradients, edge sampling and Adam) follow the C++ header library of the
// uwot R package (inst/include/uwot/*.h: smooth_knn.h, gradient.h,
// sampler.h, epoch.h, update.h, optimize.h), which carries this notice:
//
//   BSD 2-Clause License
//
//   Copyright 2020-2021 James Melville
//
//   Redistribution and use in source and binary forms, with or without
//   modification, are permitted provided that the following conditions are
//   met:
//
//   1. Redistributions of source code must retain the above copyright
//      notice, this list of conditions and the following disclaimer.
//
//   2. Redistributions in binary form must reproduce the above copyright
//      notice, this list of conditions and the following disclaimer in the
//      documentation and/or other materials provided with the distribution.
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
// No code from uwot's GPL-licensed R or src/ files is included.

/*
 * Uniform Manifold Approximation and Projection (UMAP), from
 * a distance matrix, following the uwot R package's defaults.
 *
 * Stages, each a separate entry point so that R can check it:
 *
 *   C_umap_graph()     Exact k nearest neighbours (including
 *                      self) from the packed dist triangle,
 *                      smooth-kNN calibration (rho, sigma),
 *                      membership strengths, and their fuzzy
 *                      union, as a symmetric sparse matrix.
 *   C_umap_spectral()  Eigenvectors of the graph's normalized
 *                      Laplacian, by the shared block Lanczos
 *                      solver (lanczos.c).
 *   C_umap_sgd()       The layout optimization: uwot's batch
 *                      mode (gradients from each epoch's start,
 *                      then Adam), with the same arithmetic
 *                      (single precision coordinates) and the
 *                      same random number scheme, so that given
 *                      the same seeds the result is the same as
 *                      uwot's batch = TRUE.
 *   C_largevis_sgd()   The same optimization with LargeVis's
 *                      gradient (gradient.h), for largevis(),
 *                      from the affinities of C_tsne_p().
 *   C_umap_rand()      Uniform or normal deviates from PCG,
 *                      for random starts and jitter.
 *   C_umap_scale()     Centres and scales a PCoA start.
 *
 * Determinism: the kNN, smooth-kNN, graph and Laplacian
 * products are split into fixed tasks (per point or block of
 * points), each written by one thread with no shared
 * accumulators; reductions run on the main thread in a fixed
 * order. The SGD sums each vertex's gradient within the task
 * that owns the vertex. Results are thus identical for any
 * number of threads.
 */

#include "umap.h"
#include "fixed_math.h" // fx_exp(), fx_powf(), ...

#include <float.h>  // FLT_EPSILON, DBL_MAX
#include <limits.h> // INT_MAX


// Rows per task in Laplacian products.
#define UMAP_LZ_ROWS 256

// PCG streams, so that different uses of `seed` are
// independent.
#define UMAP_STREAM_UNIF   1
#define UMAP_STREAM_NORM   2
#define UMAP_STREAM_EPOCH  3

// pcg-cpp's default stream, which uwot's pcg32 uses:
// increment 1442695040888963407 = (this << 1) | 1.
#define UWOT_PCG_STREAM 721347520444481703ULL

// smooth-kNN settings, as in uwot::smooth_knn().
#define SKNN_ITER   64
#define SKNN_TOL    1e-5
#define SKNN_MINK   1e-3


#define col_start dist_col_start // mieco_core.h


//======================================================
// Stage 1: k nearest neighbours.
//======================================================

static int           kn_n;     // Points.
static int           kn_k;     // Neighbours, including self.
static const double *kn_d;     // Packed lower triangle.
static int          *kn_idx;   // n x k, row-major, 0-based.
static double       *kn_dist;  // n x k, row-major.



//======================================================
// Stage 2: smooth-kNN calibration and membership
// strengths, as in uwot's smooth_knn.h, with uwot's
// defaults: skip_first = TRUE, n_iter = 64, tol = 1e-5,
// min_k_dist_scale = 1e-3.
//======================================================

static double  sk_target;   // log2(k) * bandwidth
static double  sk_local;    // local_connectivity
static double  sk_mean;     // Mean of all neighbour distances.
static double *sk_sigma;    // n
static double *sk_rho;      // n
static double *sk_w;        // n x k, row-major.
static int    *sk_fails;    // n: 1 where the search failed.


// Welford mean, as uwot's mean_average(), but in double:
// uwot's long double differs in precision between platforms.
static double mean_average(const double *v, size_t len) {
  double mean = 0.0;
  for (size_t i = 0; i < len; i++)
    mean += (v[i] - mean) / (double) (i + 1);
  return mean;
}


static void *sknn_worker(void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  int n         = kn_n;
  int k         = kn_k;

  for (int i = thread_i; i < n; i += n_threads) {

    const double *nd = kn_dist + (size_t) i * k;
    double       *w  = sk_w    + (size_t) i * k;

    // First non-zero distance.
    int nz = k;
    for (int j = 0; j < k; j++)
      if (nd[j] > 0.0) { nz = j; break; }

    // rho
    double rho    = 0.0;
    int    nnzero = k - nz;
    if ((double) nnzero >= sk_local) {
      int    index  = (int) floor(sk_local);
      double interp = sk_local - index;
      if (index > 0) {
        rho = nd[nz + index - 1];
        if (interp >= SKNN_TOL)
          rho += interp * (nd[nz + index] - rho);
      } else if (nnzero > 0) {   // # nocov start: local_connectivity >= 1 (checked in R)
        rho = interp * nd[nz];
      }                          // # nocov end
    } else if (nnzero > 0) {
      rho = nd[k - 1];
    }

    // sigma, by binary search, skipping the first (self).
    double sigma = 1.0, sigma_best = 1.0, adiff_min = DBL_MAX;
    double lo = 0.0, hi = DBL_MAX;
    int    converged = 0;

    for (int iter = 0; iter < SKNN_ITER; iter++) {

      double val = 0.0;
      for (int j = 1; j < k; j++) {
        double rj = nd[j] - rho;
        val += (rj <= 0.0) ? 1.0 : fx_exp(-rj / sigma);
      }

      double adiff = fabs(val - sk_target);
      if (adiff < SKNN_TOL) { converged = 1; break; }

      if (adiff < adiff_min) { adiff_min = adiff; sigma_best = sigma; }

      if (val > sk_target) {
        hi    = sigma;
        sigma = 0.5 * (lo + hi);
      } else {
        lo = sigma;
        if (hi == DBL_MAX) { sigma *= 2;                }
        else               { sigma = 0.5 * (lo + hi);   }
      }
    }

    if (!converged) sigma = sigma_best;
    sk_fails[i] = !converged;

    // Safeguard sigma.
    double floor_sigma = (rho > 0.0)
      ? SKNN_MINK * mean_average(nd, (size_t) k)
      : SKNN_MINK * sk_mean;
    if (floor_sigma > sigma) sigma = floor_sigma;

    for (int j = 0; j < k; j++) {
      double rj = nd[j] - rho;
      w[j] = (rj <= 0.0) ? 1.0 : fx_exp(-rj / sigma);
    }

    sk_sigma[i] = sigma;
    sk_rho[i]   = rho;
  }

  return NULL;
}


//======================================================
// Stage 3: fuzzy union of the membership strengths,
//   mix * (P + P' - P o P') + (1 - mix) * (P o P'),
// as uwot's fuzzy_set_union(), dropping the diagonal and
// zeros. The result is symmetric, stored by rows with
// ascending column indices (the same as uwot's
// column-compressed matrix, read by columns).
//======================================================

static double  un_mix;
static int    *un_rp;     // Reverse lists: n + 1 offsets.
static int    *un_rj;     // Sources, ascending within a list.
static double *un_rw;     // Their weights.
static int    *un_sorted; // n x k: each row's neighbour slots,
                          // ordered by neighbour index.
static int    *un_cnt;    // n: entries in each output row.
static int    *un_p;      // n + 1 output offsets (pass 2).
static int    *un_j;      // Output column indices.
static double *un_x;      // Output values.


// Union value from p_ij = a and p_ji = b, with Matrix's
// order of operations.
static inline double union_val(double a, double b) {
  double xx = a * b;
  if (un_mix == 1) return (a + b) - xx;
  if (un_mix == 0) return xx;
  return un_mix * ((a + b) - xx) + (1 - un_mix) * xx;
}


// Pass 1 (un_p == NULL) counts each row's entries; pass 2
// writes them.
static void *union_worker(void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  int n         = kn_n;
  int k         = kn_k;

  for (int i = thread_i; i < n; i += n_threads) {

    const int    *idx = kn_idx    + (size_t) i * k;
    const double *w   = sk_w      + (size_t) i * k;
    const int    *ord = un_sorted + (size_t) i * k;

    int a = 0, b = un_rp[i], b_end = un_rp[i + 1];
    int cnt = 0, out = un_p ? un_p[i] : 0;

    while (a < k || b < b_end) {

      int    ja = INT_MAX, jb = INT_MAX;
      double wa = 0,       wb = 0;

      // Skip self and zero weights in the forward list.
      while (a < k && (idx[ord[a]] == i || w[ord[a]] == 0)) a++;
      if (a < k)     { ja = idx[ord[a]]; wa = w[ord[a]]; }
      if (b < b_end) { jb = un_rj[b];    wb = un_rw[b];  }
      if (ja == INT_MAX && jb == INT_MAX) break;

      int    j;
      double pa = 0, pb = 0;
      if (ja <= jb) { j = ja; pa = wa; a++; }
      else          { j = jb;             }
      if (jb == j)  { pb = wb; b++;       }

      double v = union_val(pa, pb);
      if (v != 0) {
        if (un_p) { un_j[out] = j; un_x[out] = v; out++; }
        cnt++;
      }
    }

    un_cnt[i] = cnt;
  }

  return NULL;
}


//======================================================
// The n x k neighbour indices (`idx`, 1-based) and
// distances (`ndist`), column-major, each point's sigma and
// rho (n each), and, to `g`, the symmetric fuzzy graph by
// rows (mi_alloc()'d), with the number of points whose
// search failed and of connected components.
//======================================================
void umap_graph(
    const double *dist, int n, int k, double local_connectivity,
    double bandwidth, double set_op_mix_ratio, int n_threads, int *idx_out,
    double *ndist, double *sigma, double *rho, umap_graph_t *g ) {

  size_t nk = (size_t) n * k;

  kn_n    = n;
  kn_k    = k;
  kn_d    = dist;
  kn_idx  = (int *)    mi_alloc(nk, sizeof(int));
  kn_dist = (double *) mi_alloc(nk, sizeof(double));

  knn_from_dist(kn_d, n, k, 1, kn_idx, kn_dist, n_threads); // knn.c


  //--------------------------------------------------
  // Smooth kNN.
  //--------------------------------------------------
  sk_local  = local_connectivity;
  sk_target = log2((double) k) * bandwidth;
  sk_mean   = mean_average(kn_dist, nk);
  sk_sigma  = sigma;
  sk_rho    = rho;
  sk_w      = (double *) mi_alloc(nk, sizeof(double));
  sk_fails  = (int *)    mi_alloc(n,  sizeof(int));

  run_parallel(sknn_worker, n_threads, n);

  int n_fails = 0;
  for (int i = 0; i < n; i++) n_fails += sk_fails[i];


  //--------------------------------------------------
  // Fuzzy union.
  //--------------------------------------------------
  un_mix = set_op_mix_ratio;

  // Reverse lists: (i -> j, w) filed under j, by i.
  un_rp = (int *) mi_alloc(n + 1, sizeof(int));
  memset(un_rp, 0, (n + 1) * sizeof(int));
  for (size_t e = 0; e < nk; e++) {
    int i = (int) (e / k), j = kn_idx[e];
    if (j != i && sk_w[e] != 0) un_rp[j + 1]++;
  }
  for (int i = 0; i < n; i++) un_rp[i + 1] += un_rp[i];

  int nrev = un_rp[n];
  int *fill = (int *) mi_alloc(n, sizeof(int));
  memcpy(fill, un_rp, n * sizeof(int));
  un_rj = (int *)    mi_alloc(nrev > 0 ? nrev : 1, sizeof(int));
  un_rw = (double *) mi_alloc(nrev > 0 ? nrev : 1, sizeof(double));
  for (size_t e = 0; e < nk; e++) {
    int i = (int) (e / k), j = kn_idx[e];
    if (j != i && sk_w[e] != 0) {
      un_rj[fill[j]] = i;
      un_rw[fill[j]] = sk_w[e];
      fill[j]++;
    }
  }

  // Each row's neighbour slots, by neighbour index
  // (insertion sort; k is small).
  un_sorted = (int *) mi_alloc(nk, sizeof(int));
  for (int i = 0; i < n; i++) {
    const int *idx = kn_idx    + (size_t) i * k;
    int       *ord = un_sorted + (size_t) i * k;
    for (int a = 0; a < k; a++) {
      int b = a;
      while (b > 0 && idx[ord[b - 1]] > idx[a]) { ord[b] = ord[b - 1]; b--; }
      ord[b] = a;
    }
  }

  un_cnt = (int *) mi_alloc(n, sizeof(int));
  un_p   = NULL;
  run_parallel(union_worker, n_threads, n);

  int *p = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  p[0] = 0;
  for (int i = 0; i < n; i++) p[i + 1] = p[i] + un_cnt[i];

  un_p = p;
  un_j = (int *)    mi_alloc((size_t) p[n] + 1, sizeof(int));
  un_x = (double *) mi_alloc((size_t) p[n] + 1, sizeof(double));
  run_parallel(union_worker, n_threads, n);
  un_p = NULL;


  //--------------------------------------------------
  // Connected components, by union-find.
  //--------------------------------------------------
  int *parent = fill; // reuse
  for (int i = 0; i < n; i++) parent[i] = i;
  for (int i = 0; i < n; i++) {
    for (int e = p[i]; e < p[i + 1]; e++) {
      int a = i, b = un_j[e];
      while (parent[a] != a) a = parent[a] = parent[parent[a]];
      while (parent[b] != b) b = parent[b] = parent[parent[b]];
      if (a != b) { if (a < b) parent[b] = a; else parent[a] = b; }
    }
  }
  int n_comp = 0;
  for (int i = 0; i < n; i++) if (parent[i] == i) n_comp++;


  //--------------------------------------------------
  // Neighbours to column-major layout, 1-based.
  //--------------------------------------------------
  int    *ri = idx_out;
  double *rd = ndist;
  for (int i = 0; i < n; i++)
    for (int j = 0; j < k; j++) {
      ri[i + (size_t) j * n] = kn_idx [(size_t) i * k + j] + 1;
      rd[i + (size_t) j * n] = kn_dist[(size_t) i * k + j];
    }

  g->p            = p;
  g->j            = un_j;
  g->x            = un_x;
  g->n_failures   = n_fails;
  g->n_components = n_comp;
}



//======================================================
// Stage 4: spectral initialization.
//
// uwot takes the eigenvectors of the k + 1 smallest
// eigenvalues of L = I - D^-1/2 A D^-1/2 (D = A's column
// sums), and drops the first, trivial one (eigenvalue 0,
// eigenvector v0 = D^1/2 1, normalized). Those are the
// eigenvectors of the k largest eigenvalues of
// M = D^-1/2 A D^-1/2 other than v0's (which is 1).
//
// They are found by the shared block Lanczos solver
// (lanczos.c), as the k largest algebraic eigenpairs of
//
//     B = M - 2 v0 v0'
//
// which has M's eigenpairs, except that v0's eigenvalue
// moves from 1 to -1, the bottom of M's spectrum [-1, 1].
// Products with M run in parallel, each task owning a
// fixed block of rows, so the result is the same for any
// number of threads.
//======================================================

static int           lz_n;
static int           lz_m;     // Columns in this product.
static const int    *lz_p;
static const int    *lz_j;
static const double *lz_x;
static const double *lz_s;     // D^-1/2
static const double *lz_in;    // n x lz_m, column-major.
static double       *lz_out;   // n x lz_m, column-major.


static void *lz_worker(void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  int n         = lz_n;
  int n_tasks   = (n + UMAP_LZ_ROWS - 1) / UMAP_LZ_ROWS;

  for (int task = thread_i; task < n_tasks; task += n_threads) {
    int i1 = (task + 1) * UMAP_LZ_ROWS;
    if (i1 > n) i1 = n;
    for (int c = 0; c < lz_m; c++) {
      const double *in  = lz_in  + (size_t) c * n;
      double       *out = lz_out + (size_t) c * n;
      for (int i = task * UMAP_LZ_ROWS; i < i1; i++) {
        double s = 0;
        for (int e = lz_p[i]; e < lz_p[i + 1]; e++)
          s += lz_x[e] * lz_s[lz_j[e]] * in[lz_j[e]];
        out[i] = lz_s[i] * s;
      }
    }
  }

  return NULL;
}


typedef struct {
  const double *v0;
  int           n_threads;
} spectral_ctx_t;


// W = B * V = M * V - 2 v0 (v0' V), for m columns. A
// lanczos_op_t.
static void spectral_op(const double *V, double *W, int m, void *ctx) {

  const spectral_ctx_t *sc = (const spectral_ctx_t *) ctx;
  int n = lz_n;

  lz_m   = m;
  lz_in  = V;
  lz_out = W;
  int n_tasks = (n + UMAP_LZ_ROWS - 1) / UMAP_LZ_ROWS;
  run_parallel(lz_worker, n_tasks >= 4 ? sc->n_threads : 1, 100);

  for (int c = 0; c < m; c++) {
    const double *v = V + (size_t) c * n;
    double       *w = W + (size_t) c * n;
    double        h = 2 * lz_dot(sc->v0, v, n);
    for (int i = 0; i < n; i++) w[i] -= h * sc->v0[i];
  }
}


//======================================================
// The graph (umap_graph()'s p, j and x, for n points).
// Fills `vec`, the n x nev
// unit eigenvectors of L for its 2nd to (nev + 1)th
// smallest eigenvalues, in that order, and `val`, those
// eigenvalues. Each vector's largest coordinate in
// absolute value is positive. Returns 1 if converged.
//======================================================
int umap_spectral(
    const int *p, const int *j, const double *x, int n, int nev, int n_threads,
    double *vec, double *val ) {

  lz_n = n;
  lz_p = p;
  lz_j = j;
  lz_x = x;

  // Degrees (column sums = row sums, as A is symmetric).
  double *s  = (double *) mi_alloc(n, sizeof(double));
  double *v0 = (double *) mi_alloc(n, sizeof(double));
  for (int i = 0; i < n; i++) {
    double d = 0;
    for (int e = lz_p[i]; e < lz_p[i + 1]; e++) d += lz_x[e];
    s[i]  = (d > 0) ? 1 / sqrt(d) : 0;
    v0[i] = sqrt(d);
  }
  lz_s = s;
  double nrm0 = sqrt(lz_dot(v0, v0, n));
  for (int i = 0; i < n; i++) v0[i] /= nrm0;

  spectral_ctx_t ctx = { .v0 = v0, .n_threads = n_threads };

  // B's eigenvalues are in [-1, 1], so its scale is 1.
  lanczos_t lz = {
    .n = n, .k = nev, .dims = n, .deflate = 0, .scale = 1,
    .op = spectral_op, .ctx = &ctx, .n_threads = n_threads,
    .vecs = vec, .vals = val,
    .resid = (double *) mi_alloc(nev, sizeof(double)) };

  lanczos(&lz);


  //--------------------------------------------------
  // L's eigenvalues, and each vector's sign.
  //--------------------------------------------------
  for (int c = 0; c < nev; c++) {

    double *out = vec + (size_t) c * n;
    int     big = lz_sign_index(out, n);
    if (out[big] < 0)
      for (int r = 0; r < n; r++) out[r] = -out[r];

    val[c] = 1 - val[c];
  }

  return lz.converged;
}



//======================================================
// Stage 5: layout optimization.
//
// uwot's optimize_layout() in batch mode (uwot::umap(...,
// batch = TRUE)), with its defaults. Each epoch, every
// vertex sums the gradient of its own edges, computed from
// the coordinates as they were at the start of the epoch:
// attraction along each sampled edge (twice its gradient,
// as the graph is symmetric and each edge is listed under
// both of its ends) and repulsion from negative samples.
// Gradients are clipped to [-4, 4]. At the end of the
// epoch, Adam moves every coordinate, with a learning rate
// that decays linearly. The arithmetic follows uwot's:
// coordinates, gradients and sampling schedules in single
// precision, and the same mixed float/double expressions.
//
// Random numbers, as uwot's batch mode: each epoch draws
// two 32-bit seeds per vertex, and each vertex draws its
// negative samples from its own pcg32 stream, seeded with
// ((seed[2i] << 32) | seed[2i + 1]) on pcg-cpp's default
// stream. uwot draws the seeds from R's RNG; here they come
// from `seed` via PCG, or are given.
//
// Determinism: a vertex's gradient depends only on the
// start-of-epoch coordinates and its own seeds, and is
// written only by the task that owns the vertex, so the
// result is the same for any number of threads. Tasks are
// independent of each other (they read the sampling
// schedule from one buffer and write it to another).
// fixed_math.h's fx_powf() (glibc's, on every platform)
// makes it the same on any platform.
//
// LargeVis (sg_largevis) differs only in the gradient
// (uwot's largevis_gradient): the similarity of two points
// is 1 / (1 + d^2), so that attraction is -2 / (1 + d^2)
// and repulsion 2 gamma / ((0.1 + d^2) (1 + d^2)), clipped
// to [-5, 5].
//======================================================

// Vertices per SGD task.
#define UMAP_SGD_ROWS 64

static inline float clampf(float g, float lim) {
  return (g < -lim) ? -lim : (lim < g) ? lim : g;
}


static int             sg_n;
static int             sg_ndim;
static const int      *sg_ptr;    // n + 1 edge offsets, by head.
static const int      *sg_tail;   // Each edge's tail.
static const float    *sg_eps;    // Epochs per sample.
static const float    *sg_epns;   // Epochs per negative sample.
static const float    *sg_eons0;  // Epoch of next sample (in).
static const float    *sg_eonn0;  // Epoch of next negative sample (in).
static float          *sg_eons1;  // (out)
static float          *sg_eonn1;  // (out)
static const uint32_t *sg_seeds;  // 2 per vertex.
static const float    *sg_x;      // n x ndim, point-major.
static float          *sg_grad;   // n x ndim, point-major.
static float          *sg_disp;   // ndim per thread.
static float           sg_epoch;
static float           sg_a, sg_b, sg_a_b_m2, sg_gamma_b_2;
static int             sg_largevis;  // LargeVis's gradient, not UMAP's?
static float           sg_gamma_2;   // LargeVis: 2 * gamma.


static void *sgd_worker(void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  int n         = sg_n;
  int ndim      = sg_ndim;
  int n_tasks   = (n + UMAP_SGD_ROWS - 1) / UMAP_SGD_ROWS;

  const float *x    = sg_x;
  float       *disp = sg_disp + (size_t) thread_i * ndim;
  float        a    = sg_a, b = sg_b, fepoch = sg_epoch;
  const int    lv   = sg_largevis;
  const float  lim  = lv ? 5.0f : 4.0f;

  for (int task = thread_i; task < n_tasks; task += n_threads) {

    int p1 = (task + 1) * UMAP_SGD_ROWS;
    if (p1 > n) p1 = n;

    for (int p = task * UMAP_SGD_ROWS; p < p1; p++) {

      size_t dj   = (size_t) ndim * p;
      float *grad = sg_grad + dj;
      for (int d = 0; d < ndim; d++) grad[d] = 0.0f;

      pcg32_random_t rng;
      pcg32_srandom_r(
        &rng, ((uint64_t) sg_seeds[2 * (size_t) p] << 32) | sg_seeds[2 * (size_t) p + 1],
        UWOT_PCG_STREAM );

      for (int e = sg_ptr[p]; e < sg_ptr[p + 1]; e++) {

        if (!(sg_eons0[e] <= fepoch)) {
          sg_eons1[e] = sg_eons0[e];
          sg_eonn1[e] = sg_eonn0[e];
          continue;
        }

        size_t dk = (size_t) ndim * sg_tail[e];

        // Attraction.
        float d2 = 0.0f;
        for (int d = 0; d < ndim; d++) {
          float diff = x[dj + d] - x[dk + d];
          disp[d] = diff;
          d2 += diff * diff;
        }
        if (!(FLT_EPSILON < d2)) d2 = FLT_EPSILON;

        float coeff;
        if (lv) {
          coeff = (float) (-2.0 / (d2 + 1.0));
        } else {
          float pd2b = fx_powf(d2, b);
          coeff = (float) ((sg_a_b_m2 * pd2b) / (d2 * (a * pd2b + 1.0)));
        }

        for (int d = 0; d < ndim; d++)
          grad[d] = (float) (grad[d] + 2.0 * clampf(coeff * disp[d], lim));

        // Repulsion from negative samples.
        // For extreme rates the quotient can round to -1 or be NaN;
        // converting that to size_t would loop without end.
        float  q_neg = (fepoch - sg_eonn0[e]) / sg_epns[e];
        size_t n_neg = q_neg > 0 ? (size_t) q_neg : 0;

        for (size_t q = 0; q < n_neg; q++) {

          size_t dkn = (size_t) pcg32_bounded(&rng, (uint32_t) n) * ndim;
          if (dj == dkn) continue;

          d2 = 0.0f;
          for (int d = 0; d < ndim; d++) {
            float diff = x[dj + d] - x[dkn + d];
            disp[d] = diff;
            d2 += diff * diff;
          }
          if (!(FLT_EPSILON < d2)) d2 = FLT_EPSILON;

          coeff = (float) (lv
            ? sg_gamma_2   / ((0.1   + d2) * (d2 + 1.0))
            : sg_gamma_b_2 / ((0.001 + d2) * (a * fx_powf(d2, b) + 1.0)) );

          for (int d = 0; d < ndim; d++)
            grad[d] += clampf(coeff * disp[d], lim);
        }

        sg_eons1[e] = sg_eons0[e] + sg_eps[e];
        sg_eonn1[e] = sg_eonn0[e] + (float) n_neg * sg_epns[e];
      }
    }
  }

  return NULL;
}


//======================================================
// The optimization, for umap_sgd() and largevis_sgd(),
// which set the gradient's parameters. The symmetric graph
// is given by rows (0-based offsets, column indices, and
// weights), and `opt` is learning_rate,
// negative_sample_rate, beta1, beta2, eps.
//======================================================
static void sgd_layout(
    const int *gp, const int *gj, const double *gx, int n, const double *init,
    int ndim, int n_epochs, const double *opt, int seed, const double *given,
    int n_threads, double *res ) {

  float alpha0 = (float) opt[0];
  float nsr_in = (float) opt[1];
  float beta1  = (float) opt[2];
  float beta2  = (float) opt[3];
  float eps    = (float) opt[4];


  //--------------------------------------------------
  // Edges, by head, as uwot: drop weights below
  // max / n_epochs; epochs_per_sample =
  // n_epochs / (n_epochs * w / max).
  //--------------------------------------------------
  int nnz = gp[n];
  double wmax = 0;
  for (int e = 0; e < nnz; e++) if (gx[e] > wmax) wmax = gx[e];

  size_t n_edges = 0;
  for (int e = 0; e < nnz; e++)
    if (!(gx[e] < wmax / n_epochs)) n_edges++;

  // Each epoch samples about every edge, and negative_sample_rate
  // negative samples for each.
  n_threads = threads_for(n_threads, (double) n_edges * (1 + nsr_in) * ndim * 20, 1e6);

  size_t ea = n_edges > 0 ? n_edges : 1;
  int   *ptr  = (int *)   mi_alloc(n + 1, sizeof(int));
  int   *tail = (int *)   mi_alloc(ea, sizeof(int));
  float *eps_ = (float *) mi_alloc(ea, sizeof(float));
  float *epns = (float *) mi_alloc(ea, sizeof(float));
  float *eons[2], *eonn[2];
  for (int t = 0; t < 2; t++) {
    eons[t] = (float *) mi_alloc(ea, sizeof(float));
    eonn[t] = (float *) mi_alloc(ea, sizeof(float));
  }

  float nsr = (float) (1.0 / nsr_in);

  int ne = 0;
  ptr[0] = 0;
  for (int r = 0; r < n; r++) {
    for (int e = gp[r]; e < gp[r + 1]; e++) {
      if (gx[e] < wmax / n_epochs) continue;
      double n_samples = n_epochs * (gx[e] / wmax);
      tail[ne]    = gj[e];
      eps_[ne]    = (float) (n_epochs / n_samples);
      epns[ne]    = eps_[ne] * nsr;
      eons[0][ne] = eps_[ne];
      eonn[0][ne] = epns[ne];
      ne++;
    }
    ptr[r + 1] = ne;
  }


  //--------------------------------------------------
  // Coordinates and Adam's state: point-major, single
  // precision.
  //--------------------------------------------------
  size_t nk = (size_t) n * ndim;

  float *x    = (float *) mi_alloc(nk, sizeof(float));
  float *grad = (float *) mi_alloc(nk, sizeof(float));
  float *mt   = (float *) mi_alloc(nk, sizeof(float));
  float *vt   = (float *) mi_alloc(nk, sizeof(float));
  for (int i = 0; i < n; i++)
    for (int d = 0; d < ndim; d++)
      x[(size_t) i * ndim + d] = (float) init[i + (size_t) d * n];
  memset(mt, 0, nk * sizeof(float));
  memset(vt, 0, nk * sizeof(float));

  uint32_t *seeds = (uint32_t *) mi_alloc(2 * (size_t) n, sizeof(uint32_t));

  pcg32_random_t master;
  if (!given)
    pcg32_srandom_r(&master, (uint64_t) seed /* sign-extended, as elsewhere */, UMAP_STREAM_EPOCH);

  // Adam, as uwot's: debiasing folded into ad_scale and epsc.
  float beta11   = (float) (1.0 - beta1);
  float beta21   = (float) (1.0 - beta2);
  float beta1t   = beta1;
  float beta2t   = beta2;
  float epsc     = eps * sqrtf(beta21);
  float ad_scale = alpha0 * sqrtf(beta21) / beta11;

  sg_n         = n;
  sg_ndim      = ndim;
  sg_ptr       = ptr;
  sg_tail      = tail;
  sg_eps       = eps_;
  sg_epns      = epns;
  sg_seeds     = seeds;
  sg_x         = x;
  sg_grad      = grad;
  sg_disp      = (float *) mi_alloc((size_t) n_threads * ndim, sizeof(float));

  for (int epoch = 0; epoch < n_epochs; epoch++) {

    for (size_t i = 0; i < 2 * (size_t) n; i++)
      seeds[i] = given
        ? (uint32_t) given[(size_t) epoch * 2 * n + i]
        : pcg32_random_r(&master);

    sg_epoch = (float) epoch;
    sg_eons0 = eons[epoch & 1]; sg_eons1 = eons[(epoch + 1) & 1];
    sg_eonn0 = eonn[epoch & 1]; sg_eonn1 = eonn[(epoch + 1) & 1];

    run_parallel(sgd_worker, n_threads, n);

    for (size_t i = 0; i < nk; i++) {
      vt[i] += beta21 * (grad[i] * grad[i] - vt[i]);
      mt[i] += beta11 * (grad[i] - mt[i]);
      x[i]  += ad_scale * mt[i] / (sqrtf(vt[i]) + epsc);
    }

    float alpha = (float) (alpha0 * (1.0 - ((float) epoch / (float) n_epochs)));
    beta1t *= beta1;
    beta2t *= beta2;
    float sqrt_b2t1 = (float) sqrt(1.0 - beta2t);
    ad_scale = (float) (alpha * sqrt_b2t1 / (1.0 - beta1t));
    epsc     = sqrt_b2t1 * eps;

    if (epoch % 10 == 9) mi_check_interrupt();
  }

  for (int i = 0; i < n; i++)
    for (int d = 0; d < ndim; d++)
      res[i + (size_t) d * n] = x[(size_t) i * ndim + d];
}


//======================================================
// The graph is umap_graph()'s p, j and x, for n points;
// `init` the n x ndim starting coordinates; `opt`
// learning_rate, negative_sample_rate, beta1, beta2, eps
// (the last three for Adam); `given` NULL, to draw from
// PCG with `seed`, or the 2 * n * n_epochs per-vertex
// seeds (doubles in [0, 2^32)), epoch by epoch. `res` is
// the n x ndim coordinates (not centered).
//======================================================
void umap_sgd(
    const int *gp, const int *gj, const double *gx, int n, const double *init,
    int ndim, int n_epochs, float a, float b, float gamma, const double *opt,
    int seed, const double *given, int n_threads, double *res ) {

  sg_largevis  = 0;
  sg_a         = a;
  sg_b         = b;
  sg_a_b_m2    = (float) (-2.0 * a * b);
  sg_gamma_b_2 = (float) (2.0 * gamma * b);

  sgd_layout(
    gp, gj, gx, n, init, ndim, n_epochs, opt, seed, given, n_threads, res );
}


//======================================================
// LargeVis's layout: as umap_sgd(), but the graph is
// tsne_p()'s sparse affinities.
//======================================================
void largevis_sgd(
    const int *gp, const int *gj, const double *gx, int n, const double *init,
    int ndim, int n_epochs, float gamma, const double *opt, int seed,
    const double *given, int n_threads, double *res ) {

  sg_largevis = 1;
  sg_gamma_2  = (float) (gamma * 2.0);

  sgd_layout(
    gp, gj, gx, n, init, ndim, n_epochs, opt, seed, given, n_threads, res );
}


//======================================================
// A copy (`res`) of the n x k matrix x, each column
// centred and scaled to standard deviation `sdev`, as
// R's scale() does, but summed in plain double: R's mean()
// and sd() use long double, which differs between
// platforms, and the layout amplifies the last bit. No
// column may be constant.
//======================================================
void umap_scale(const double *x, int n, int k, double sdev, double *res) {

  for (int c = 0; c < k; c++) {

    const double *in  = x   + (size_t) c * n;
    double       *out = res + (size_t) c * n;

    double mean = 0, ss = 0;
    for (int i = 0; i < n; i++) mean += in[i];
    mean /= n;
    for (int i = 0; i < n; i++) ss += (in[i] - mean) * (in[i] - mean);

    double unit = sqrt(ss / (n - 1)) / sdev;
    for (int i = 0; i < n; i++) out[i] = (in[i] - mean) / unit;
  }
}



// A 53-bit uniform deviate on [0, 1).
static inline double unif53(pcg32_random_t *rng) {
  uint32_t hi = pcg32_random_r(rng) >> 5;
  uint32_t lo = pcg32_random_r(rng) >> 6;
  return (hi * 67108864.0 + lo) / 9007199254740992.0;
}


//======================================================
// `len` deviates (to `res`) from PCG stream `seed`:
// uniform on [-10, 10) for kind 0, standard normal (by
// Box-Muller) for kind 1.
//======================================================
void umap_rand(ptrdiff_t len, int kind, int seed, double *res) {

  pcg32_random_t rng;
  pcg32_srandom_r(
    &rng, (uint64_t) seed, // sign-extended, as elsewhere
    kind == 0 ? UMAP_STREAM_UNIF : UMAP_STREAM_NORM );

  for (ptrdiff_t i = 0; i < len; i++) {
    if (kind == 0) {
      res[i] = 20 * unif53(&rng) - 10;
    } else {
      double u1 = 1 - unif53(&rng); // (0, 1]
      double u2 = unif53(&rng);
      double r  = sqrt(-2 * fx_log(u1)), sn, cs;
      fx_sincos_turn(u2, &sn, &cs);
      res[i] = r * cs;
      if (++i < len) res[i] = r * sn;
    }
  }
}



//======================================================
// The a and b of the curve 1 / (1 + a * x^(2b)), fitted
// by least squares to 300 points of exp(-(x - min_dist) /
// spread) (1 below min_dist) on [0, 3 * spread], the
// target umap-learn's find_ab_params() fits (McInnes et
// al. 2018). Levenberg-Marquardt over (log a, log b), from
// a = b = 1.
//
// The problem is scale-free: with x = spread * u, the curve
// is 1 / (1 + a spread^(2b) u^(2b)), and the target depends
// on u and min_dist / spread only. So the fit is made for
// spread = 1 and min_dist / spread, where it is well
// conditioned, and a is then divided by spread^(2b).
//======================================================
#define AB_POINTS 300

// Sum of squared residuals at (p, q) = (log a, log b), and,
// if JtJ is given, the Gauss-Newton system J'J (3 values:
// [0,0], [0,1], [1,1]) and J'r.
static double ab_eval(
    const double *x, const double *y, double p, double q,
    double *JtJ, double *Jtr ) {

  double b  = fx_exp(q);
  double ss = 0;

  if (JtJ) { JtJ[0] = JtJ[1] = JtJ[2] = Jtr[0] = Jtr[1] = 0; }

  for (int i = 0; i < AB_POINTS; i++) {

    double f, g0, g1;

    if (x[i] > 0) {
      // f = logistic(-t), with t = log(a * x^(2b)).
      double lx = fx_log(x[i]);
      double t  = p + 2 * b * lx;
      double et = fx_exp(-fabs(t));
      double s  = 1 / (1 + et); // logistic(|t|)
      double omf;
      if (t >= 0) { f = 1 - s; omf = s;     }
      else        { f = s;     omf = 1 - s; }
      double fo = f * omf;      // -df/dt
      g0 = -fo;                 // df/dp
      g1 = -fo * 2 * b * lx;    // df/dq
    }
    else {
      f = 1; g0 = g1 = 0;
    }

    double r = f - y[i];
    ss += r * r;

    if (JtJ) {
      JtJ[0] += g0 * g0;
      JtJ[1] += g0 * g1;
      JtJ[2] += g1 * g1;
      Jtr[0] += g0 * r;
      Jtr[1] += g1 * r;
    }
  }

  return ss;
}


// a and b for `spread` and `min_dist`, both positive and
// finite.
void umap_ab(double spread, double min_dist, double *a_out, double *b_out) {

  double ratio  = min_dist / spread;

  // Beyond the fitted range the target is constant: no curve to fit.
  if (!(ratio < 3))
    mi_error("Cannot fit a and b for spread = %g and min_dist = %g.", spread, ratio * spread);

  double x[AB_POINTS], y[AB_POINTS];
  for (int i = 0; i < AB_POINTS; i++) {
    x[i] = 3 * i / (AB_POINTS - 1.0);
    y[i] = (x[i] < ratio) ? 1 : fx_exp(-(x[i] - ratio));
  }

  double p = 0, q = 0, lambda = 1e-3;
  double JtJ[3], Jtr[2];
  double ss = ab_eval(x, y, p, q, JtJ, Jtr);
  int    converged = 0;

  for (int iter = 0; iter < 1000 && !converged; iter++) {

    // Solve (J'J + lambda * diag(J'J)) delta = -J'r, raising
    // lambda until the step lowers the sum of squares.
    for (int tries = 0; tries < 60; tries++) {

      double h00 = JtJ[0] * (1 + lambda), h11 = JtJ[2] * (1 + lambda), h01 = JtJ[1];
      double det = h00 * h11 - h01 * h01;
      double dp  = 0, dq = 0;
      if (det > 0) {
        dp = -( h11 * Jtr[0] - h01 * Jtr[1]) / det;
        dq = -(-h01 * Jtr[0] + h00 * Jtr[1]) / det;
      }

      double ss2 = ab_eval(x, y, p + dp, q + dq, NULL, NULL);

      if (ss2 <= ss) {
        int small = fabs(dp) <= 1e-12 * (1 + fabs(p)) && fabs(dq) <= 1e-12 * (1 + fabs(q));
        converged = small || ss - ss2 <= 1e-15 * ss;
        p += dp; q += dq; ss = ss2;
        lambda = (lambda / 10 > 1e-12) ? lambda / 10 : 1e-12;
        ab_eval(x, y, p, q, JtJ, Jtr);
        break;
      }

      lambda *= 10;
      if (tries == 59) converged = 1; // # nocov (no step lowers the sum)
    }
  }

  double b = fx_exp(q);
  double a = fx_exp(p - 2 * b * fx_log(spread));

  // The layout computes in floats.
  if (!(a >= FLT_MIN && a <= FLT_MAX && b >= FLT_MIN && b <= FLT_MAX))
    mi_error("Cannot fit a and b for spread = %g and min_dist = %g.", spread, ratio * spread);

  *a_out = a;
  *b_out = b;
}
