// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// halla(): the parts of HAllA (Ghazi et al. 2022) that cross_assoc.c
// doesn't do.
//
// 1. Hierarchical clustering of each table's features (halla_linkage()):
//    a C port of scipy.cluster.hierarchy.linkage() for the methods
//    'single' (mst_single_linkage()), 'complete', 'average' and 'weighted'
//    (nn_chain()), with label() and LinkageUnionFind, from SciPy 1.18.1
//    (scipy/cluster/hierarchy/_hierarchy.pyx and
//    _hierarchy_distance_update.pxi), under this license:
//
//      Copyright (c) 2001-2002 Enthought, Inc. 2003, SciPy Developers.
//      All rights reserved.
//
//      Redistribution and use in source and binary forms, with or without
//      modification, are permitted provided that the following conditions
//      are met:
//
//      1. Redistributions of source code must retain the above copyright
//         notice, this list of conditions and the following disclaimer.
//
//      2. Redistributions in binary form must reproduce the above
//         copyright notice, this list of conditions and the following
//         disclaimer in the documentation and/or other materials provided
//         with the distribution.
//
//      3. Neither the name of the copyright holder nor the names of its
//         contributors may be used to endorse or promote products derived
//         from this software without specific prior written permission.
//
//      THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
//      "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
//      LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
//      A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
//      OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
//      SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT
//      LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
//      DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
//      THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
//      (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
//      OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
//
//    The trees decide HAllA's blocks, and with tied distances (common for
//    Spearman on taxa with many zeros) R's hclust() can merge in another
//    order than SciPy's, so SciPy's algorithms are ported, ties and all.
//
// 2. The similarities within a table with missing values
//    (halla_pairwise()): each pair of columns on the samples where both
//    are present, as HAllA's remove_missing_values() and spearman() /
//    pearson() do. (Tables without NAs use cross_assoc.c's kernel.)
//
// 3. The block search (halla_blocks()): a C port of HAllA 0.8.40's
//    compare_and_find_dense_block() and bifurcate_one()
//    (halla/utils/tree.py), under this license:
//
//      The HAllA software is licensed under the MIT license.
//
//      Copyright (c) 2019 Harvard School of Public Health
//
//      Permission is hereby granted, free of charge, to any person
//      obtaining a copy of this software and associated documentation
//      files (the "Software"), to deal in the Software without
//      restriction, including without limitation the rights to use,
//      copy, modify, merge, publish, distribute, sublicense, and/or sell
//      copies of the Software, and to permit persons to whom the
//      Software is furnished to do so, subject to the following
//      conditions:
//
//      The above copyright notice and this permission notice shall be
//      included in all copies or substantial portions of the Software.
//
//      THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
//      EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES
//      OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
//      NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT
//      HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY,
//      WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING
//      FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR
//      OTHER DEALINGS IN THE SOFTWARE.
//
//    The leaves of every subtree are a contiguous run of the tree's
//    pre-order, so with the reject flags in pre-order (rows and columns),
//    a 2-D prefix sum gives any block's count of significant cells in
//    O(1), instead of HAllA's indexing of the block each time. The
//    recursion is a stack, visiting the same blocks in the same order. A
//    block with no significant cell is not split further: with fnr < 1
//    none of its sub-blocks can be dense, so the blocks are HAllA's.
//
// The rest of this file is Copyright 2026 mieco authors, under the MIT
// license above. Every result is computed by one task, with sums in a
// fixed order, so it is the same for any number of threads.

#include "mieco.h"

#define HL_SINGLE   0
#define HL_COMPLETE 1
#define HL_AVERAGE  2
#define HL_WEIGHTED 6


// SciPy's condensed_index(): element (i, j), i != j, of the condensed
// (`dist` order) distances of n points.
static inline int64_t hl_cidx (int64_t n, int64_t i, int64_t j) {
  if (i < j) return n * i - (i * (i + 1) / 2) + (j - i - 1);
  return n * j - (j * (j + 1) / 2) + (i - j - 1);
}


// SciPy's linkage_distance_update functions.
static inline double hl_update (int method, double d_xi, double d_yi, int size_x, int size_y) {
  switch (method) {
    case HL_COMPLETE: return (d_xi > d_yi) ? d_xi : d_yi;
    case HL_WEIGHTED: return 0.5 * (d_xi + d_yi);
    default:          return (size_x * d_xi + size_y * d_yi) / (size_x + size_y);
  }
}


//------------------------------------------------------
// Stable merge sort of idx[0 .. m) by v[idx] (as numpy's
// argsort(kind = 'mergesort')).
//------------------------------------------------------
static void hl_sort_index (const double *v, int *idx, int *tmp, int m) {
  for (int w = 1; w < m; w *= 2) {
    for (int lo = 0; lo < m; lo += 2 * w) {
      int mid = (lo + w < m)     ? lo + w     : m;
      int hi  = (lo + 2 * w < m) ? lo + 2 * w : m;
      int l = lo, r = mid, o = lo;
      while (l < mid && r < hi)
        tmp[o++] = (v[idx[r]] < v[idx[l]]) ? idx[r++] : idx[l++];
      while (l < mid) tmp[o++] = idx[l++];
      while (r < hi)  tmp[o++] = idx[r++];
    }
    memcpy(idx, tmp, (size_t) m * sizeof(int));
  }
}


//------------------------------------------------------
// One tree: n points, condensed distances D (a copy, which
// nn_chain() overwrites), into Z (n - 1 rows, column-major:
// left, right, height, size).
//
// Workspace: iw, 3 n + 2 (2 n - 1) + 2 (n - 1) ints; dw,
// 3 (n - 1) + n doubles.
//------------------------------------------------------
static void hl_linkage (int method, double *D, int n, double *Z, int *iw, double *dw) {

  int     m      = n - 1;
  int    *size   = iw;                 // n
  int    *chain  = iw + n;             // n
  int    *merged = iw + 2 * n;         // n
  int    *par    = iw + 3 * n;         // 2n - 1
  int    *usz    = par + (2 * n - 1);  // 2n - 1
  int    *ord    = usz + (2 * n - 1);  // n - 1
  int    *tmp    = ord + m;            // n - 1
  double *zl = dw, *zr = dw + m, *zh = dw + 2 * m;  // the merges, unsorted
  double *best = dw + 3 * m;                         // n

  if (method == HL_SINGLE) {
    // mst_single_linkage(): Prim's algorithm; best[i] is point i's
    // distance to the tree so far.
    for (int i = 0; i < n; i++) { merged[i] = 0; best[i] = INFINITY; }
    int x = 0, y = 0;
    for (int k = 0; k < m; k++) {
      double current_min = INFINITY;
      merged[x] = 1;
      for (int i = 0; i < n; i++) {
        if (merged[i] == 1) continue;
        double dist = D[hl_cidx(n, x, i)];
        if (best[i] > dist) best[i] = dist;
        if (best[i] < current_min) { y = i; current_min = best[i]; }
      }
      zl[k] = x; zr[k] = y; zh[k] = current_min;
      x = y;
    }
  }
  else {
    // nn_chain(): the nearest-neighbour chain.
    for (int i = 0; i < n; i++) size[i] = 1;
    int chain_length = 0, x = 0, y = 0;

    for (int k = 0; k < m; k++) {
      if (chain_length == 0) {
        chain_length = 1;
        for (int i = 0; i < n; i++)
          if (size[i] > 0) { chain[0] = i; break; }
      }

      // Through the chain of neighbours until two are mutual.
      double current_min;
      for (;;) {
        x = chain[chain_length - 1];
        // Prefer the previous element of the chain, to avoid cycles.
        if (chain_length > 1) {
          y = chain[chain_length - 2];
          current_min = D[hl_cidx(n, x, y)];
        }
        else current_min = INFINITY;

        for (int i = 0; i < n; i++) {
          if (size[i] == 0 || x == i) continue;
          double dist = D[hl_cidx(n, x, i)];
          if (dist < current_min) { current_min = dist; y = i; }
        }
        if (chain_length > 1 && y == chain[chain_length - 2]) break;
        chain[chain_length++] = y;
      }

      // Merge x and y and pop them from the chain.
      chain_length -= 2;
      if (x > y) { int t = x; x = y; y = t; }   // fastcluster's convention
      int nx = size[x], ny = size[y];
      zl[k] = x; zr[k] = y; zh[k] = current_min;
      size[x] = 0;          // x is dropped,
      size[y] = nx + ny;    // y becomes the new cluster.

      for (int i = 0; i < n; i++) {
        if (size[i] == 0 || i == y) continue;
        int64_t iy = hl_cidx(n, i, y);
        D[iy] = hl_update(method, D[hl_cidx(n, i, x)], D[iy], nx, ny);
      }
    }
  }

  // Sorted by height (stable), ...
  for (int k = 0; k < m; k++) ord[k] = k;
  hl_sort_index(zh, ord, tmp, m);

  // ... then label(): the clusters' ids, by union-find.
  for (int i = 0; i < 2 * n - 1; i++) { par[i] = i; usz[i] = 1; }
  int next_label = n;
  for (int k = 0; k < m; k++) {
    int o = ord[k];
    int r[2];
    for (int s = 0; s < 2; s++) {
      int a = (int) (s == 0 ? zl[o] : zr[o]), p = a;
      while (par[a] != a) a = par[a];
      while (par[p] != a) { int t = par[p]; par[p] = a; p = t; }
      r[s] = a;
    }
    int lo = (r[0] < r[1]) ? r[0] : r[1], hi = (r[0] < r[1]) ? r[1] : r[0];
    par[lo] = next_label; par[hi] = next_label;
    usz[next_label] = usz[lo] + usz[hi];
    Z[k]         = lo;
    Z[m + k]     = hi;
    Z[2 * m + k] = zh[o];
    Z[3 * m + k] = usz[next_label];
    next_label++;
  }
}


static int      hl_method, hl_ntree;
static int     *hl_n;
static double **hl_D, **hl_Z, **hl_dw;
static int    **hl_iw;

static void *hl_link_worker (void *arg) {
  worker_t *w = (worker_t *) arg;
  for (int t = w->i; t < hl_ntree; t += w->n)
    if (hl_n[t] > 1) hl_linkage(hl_method, hl_D[t], hl_n[t], hl_Z[t], hl_iw[t], hl_dw[t]);
  return NULL;
}


//======================================================
// R interface: C_halla_linkage(dists, method, cpus).
//
// dists:  a list of condensed distance vectors (any
//         number of trees; each of n (n - 1) / 2 values).
// method: SciPy's code: 0 single, 1 complete, 2 average,
//         6 weighted.
//
// Returns a list of SciPy linkage matrices (n - 1 x 4:
// left, right, height, size; ids 0-based).
//======================================================
SEXP C_halla_linkage (SEXP sexp_dists, SEXP sexp_method, SEXP sexp_cpus) {

  hl_method = asInteger(sexp_method);
  hl_ntree  = LENGTH(sexp_dists);
  int n_threads = asInteger(sexp_cpus);

  hl_n  = (int *)     R_alloc(hl_ntree, sizeof(int));
  hl_D  = (double **) R_alloc(hl_ntree, sizeof(double *));
  hl_Z  = (double **) R_alloc(hl_ntree, sizeof(double *));
  hl_dw = (double **) R_alloc(hl_ntree, sizeof(double *));
  hl_iw = (int **)    R_alloc(hl_ntree, sizeof(int *));

  SEXP res = PROTECT(allocVector(VECSXP, hl_ntree));
  double work = 0;
  for (int t = 0; t < hl_ntree; t++) {
    SEXP    d   = VECTOR_ELT(sexp_dists, t);
    int64_t len = XLENGTH(d);
    int     n   = (int) floor((1 + sqrt(1 + 8 * (double) len)) / 2 + 0.5);
    hl_n[t] = n;
    int m = n > 1 ? n - 1 : 0;
    SEXP Z = allocMatrix(REALSXP, m, 4);
    SET_VECTOR_ELT(res, t, Z);
    hl_Z[t] = REAL(Z);
    hl_D[t] = (double *) R_alloc(len > 0 ? (size_t) len : 1, sizeof(double));
    if (len > 0) memcpy(hl_D[t], REAL(d), (size_t) len * sizeof(double));
    hl_iw[t] = (int *)    R_alloc((size_t) 7 * n + 2 * (size_t) m, sizeof(int));
    hl_dw[t] = (double *) R_alloc((size_t) 3 * m + n, sizeof(double));
    work += (double) n * n;
  }

  int nt = threads_for(n_threads, work, 1e6);
  if (nt > hl_ntree) nt = hl_ntree > 0 ? hl_ntree : 1;
  run_parallel(hl_link_worker, nt, (nt > 1) ? 100 : 1);

  UNPROTECT(1);
  return res;
}



//------------------------------------------------------
// The similarities of a table with NAs, pair by pair.
//------------------------------------------------------
typedef struct { double v; int i; } hl_vi_t;

static int hl_cmp (const void *a, const void *b) {
  double x = ((const hl_vi_t *) a)->v, y = ((const hl_vi_t *) b)->v;
  return (x < y) ? -1 : (x > y) ? 1 : 0;
}

static int           pw_n, pw_q, pw_method, pw_min;
static const double *pw_Y;
static double       *pw_r, *pw_work;

// Average ranks of v[0 .. m) into r (ties averaged).
static void hl_rank (const double *v, double *r, hl_vi_t *s, int m) {
  for (int t = 0; t < m; t++) { s[t].v = v[t]; s[t].i = t; }
  qsort(s, (size_t) m, sizeof(hl_vi_t), hl_cmp);
  for (int lo = 0; lo < m; ) {
    int hi = lo + 1;
    while (hi < m && s[hi].v == s[lo].v) hi++;
    double rk = (double) (lo + 1 + hi) / 2;
    for (int t = lo; t < hi; t++) r[s[t].i] = rk;
    lo = hi;
  }
}

static void *pw_worker (void *arg) {

  worker_t *w   = (worker_t *) arg;
  int       n   = pw_n;
  double   *a   = pw_work + (size_t) w->i * 6 * n;
  double   *b   = a + n, *ra = b + n, *rb = ra + n;
  hl_vi_t  *s   = (hl_vi_t *) (rb + n);

  for (int f = w->i; f < pw_q; f += w->n) {
    const double *yf = pw_Y + (size_t) f * n;
    for (int col = 0; col < f; col++) {
      const double *yc = pw_Y + (size_t) col * n;
      int m = 0;
      for (int t = 0; t < n; t++)
        if (!ISNAN(yf[t]) && !ISNAN(yc[t])) { a[m] = yf[t]; b[m] = yc[t]; m++; }

      size_t at = (size_t) col * pw_q - (size_t) col * (col + 1) / 2 + (size_t) (f - col - 1);
      int ca = 1, cb = 1;
      for (int t = 1; t < m; t++) { if (a[t] != a[0]) ca = 0; if (b[t] != b[0]) cb = 0; }
      if (m < pw_min || ca || cb) { pw_r[at] = NAN; continue; }

      const double *u = a, *v = b;
      if (pw_method == 1) { hl_rank(a, ra, s, m); hl_rank(b, rb, s, m); u = ra; v = rb; }
      double mu = 0, mv = 0;
      for (int t = 0; t < m; t++) { mu += u[t]; mv += v[t]; }
      mu /= m; mv /= m;
      double suu = 0, svv = 0, suv = 0;
      for (int t = 0; t < m; t++) {
        double du = u[t] - mu, dv = v[t] - mv;
        suu += du * du; svv += dv * dv; suv += du * dv;
      }
      double r = suv / sqrt(suu * svv);
      pw_r[at] = (r > 1) ? 1 : (r < -1) ? -1 : r;
    }
  }
  return NULL;
}


//======================================================
// R interface: C_halla_pairwise(Y, method, min, cpus).
//
// Y:      n x q double matrix, with NAs.
// method: 0 Pearson, 1 Spearman.
// min:    the fewest samples a pair needs.
//
// Returns the correlations of every pair of columns, in a
// `dist`'s order, each on the samples where both are
// present; NaN for fewer than `min` samples or a column
// constant over them.
//======================================================
SEXP C_halla_pairwise (SEXP sexp_Y, SEXP sexp_method, SEXP sexp_min, SEXP sexp_cpus) {

  pw_n      = nrows(sexp_Y);
  pw_q      = ncols(sexp_Y);
  pw_Y      = REAL(sexp_Y);
  pw_method = asInteger(sexp_method);
  pw_min    = asInteger(sexp_min);
  int n_threads = asInteger(sexp_cpus);
  if (n_threads < 1) n_threads = 1;

  size_t len = (size_t) pw_q * (pw_q - 1) / 2;
  SEXP res = PROTECT(allocVector(REALSXP, len));
  pw_r = REAL(res);

  int nt = threads_for(n_threads, (double) len * pw_n * (pw_method ? 8 : 1), 1e6);
  if (nt > pw_q) nt = pw_q > 0 ? pw_q : 1;
  // a, b, ra, rb, and the sort's (value, index) pairs (2 doubles each).
  pw_work = (double *) R_alloc((size_t) nt * 6 * (pw_n > 0 ? pw_n : 1), sizeof(double));
  run_parallel(pw_worker, nt, (nt > 1) ? 100 : 1);

  UNPROTECT(1);
  return res;
}



//------------------------------------------------------
// HAllA's weighted Gini impurity of two blocks with
// counts c1, c2 of significant cells among s1, s2:
// calc_weighted_gini_impurity(), in its order of
// operations.
//------------------------------------------------------
static inline double hl_gini1 (double c, double s) {
  double pt = c / s;
  double pf = 1 - pt;
  double a  = pt * pt, b = pf * pf;
  return 1 - a - b;
}

static inline double hl_gini2 (double c1, double s1, double c2, double s2) {
  double total = s1 + s2;
  double w1 = s1 / total * hl_gini1(c1, s1);
  double w2 = s2 / total * hl_gini1(c2, s2);
  return 0 + w1 + w2;
}


//======================================================
// R interface: C_halla_blocks(R, xl, xr, xlo, xhi, xroot,
// yl, yr, ylo, yhi, yroot, fnr, gini).
//
// R:    p x q integer matrix (0/1), the reject flags with
//       rows in x's tree pre-order and columns in y's.
// xl, xr: each node's children (-1 for leaves), by node
//       id (SciPy's: leaves 0 .. p - 1, then the merges).
// xlo, xhi: each node's leaves, as pre-order positions
//       [lo, hi).
// xroot: the root's id. Likewise for y.
// fnr, gini: fnr_thresh, gini_uncertainty_level.
//
// Returns an integer matrix of the blocks found (x node,
// y node), in HAllA's order of discovery.
//======================================================
SEXP C_halla_blocks (
    SEXP sexp_R, SEXP sexp_xl, SEXP sexp_xr, SEXP sexp_xlo, SEXP sexp_xhi, SEXP sexp_xroot,
    SEXP sexp_yl, SEXP sexp_yr, SEXP sexp_ylo, SEXP sexp_yhi, SEXP sexp_yroot,
    SEXP sexp_fnr, SEXP sexp_gini ) {

  int p = nrows(sexp_R), q = ncols(sexp_R);
  const int *R = INTEGER(sexp_R);
  const int *xl = INTEGER(sexp_xl), *xr = INTEGER(sexp_xr);
  const int *xlo = INTEGER(sexp_xlo), *xhi = INTEGER(sexp_xhi);
  const int *yl = INTEGER(sexp_yl), *yr = INTEGER(sexp_yr);
  const int *ylo = INTEGER(sexp_ylo), *yhi = INTEGER(sexp_yhi);
  double fnr = asReal(sexp_fnr), gini = asReal(sexp_gini);
  double dense = 1 - fnr;

  // S[i, j]: significant cells in rows < i, columns < j.
  size_t ld = (size_t) p + 1;
  double *S = (double *) R_alloc(ld * ((size_t) q + 1), sizeof(double));
  for (size_t i = 0; i < ld; i++) S[i] = 0;
  for (int j = 0; j < q; j++) {
    double *Sj = S + (size_t) (j + 1) * ld, *Sp = S + (size_t) j * ld;
    double  run = 0;
    Sj[0] = 0;
    for (int i = 0; i < p; i++) { run += R[(size_t) j * p + i]; Sj[i + 1] = Sp[i + 1] + run; }
  }

  #define HL_COUNT(a, b, c, d) \
    (S[(size_t) (d) * ld + (b)] - S[(size_t) (d) * ld + (a)] - S[(size_t) (c) * ld + (b)] + S[(size_t) (c) * ld + (a)])

  // The stack of blocks to check; each step pops one and pushes at most
  // two, and the depth is at most that of the two trees together.
  size_t cap = 2 * ((size_t) p + q) + 4;
  int   *stack = (int *) R_alloc(2 * cap, sizeof(int));
  size_t top = 0;
  stack[0] = asInteger(sexp_xroot);
  stack[1] = asInteger(sexp_yroot);
  top = 1;

  size_t nb = 0, bcap = 64;
  int *found = (int *) malloc(2 * bcap * sizeof(int));
  if (!found) error("Out of memory."); // # nocov

  while (top > 0) {
    top--;
    int xn = stack[2 * top], yn = stack[2 * top + 1];
    int a = xlo[xn], b = xhi[xn], c = ylo[yn], d = yhi[yn];
    double size = (double) (b - a) * (d - c);
    double cnt  = HL_COUNT(a, b, c, d);

    // is_densely_associated(): report the block and stop.
    if (cnt / size >= dense) {
      if (nb == bcap) {
        bcap *= 2;
        int *nf = (int *) realloc(found, 2 * bcap * sizeof(int));
        if (!nf) { free(found); error("Out of memory."); } // # nocov
        found = nf;
      }
      found[2 * nb] = xn; found[2 * nb + 1] = yn; nb++;
      continue;
    }
    // No significant cell: no sub-block can be dense (fnr < 1).
    if (cnt == 0) continue;

    // bifurcate_one().
    int x_leaf = xl[xn] < 0, y_leaf = yl[yn] < 0;
    if (x_leaf && y_leaf) continue;
    int split_x;
    if (x_leaf)      split_x = 0;
    else if (y_leaf) split_x = 1;
    else {
      int    l = xl[xn], r = xr[xn];
      double g1 = hl_gini2(
        HL_COUNT(xlo[l], xhi[l], c, d), (double) (xhi[l] - xlo[l]) * (d - c),
        HL_COUNT(xlo[r], xhi[r], c, d), (double) (xhi[r] - xlo[r]) * (d - c) );
      l = yl[yn]; r = yr[yn];
      double g2 = hl_gini2(
        HL_COUNT(a, b, ylo[l], yhi[l]), (double) (b - a) * (yhi[l] - ylo[l]),
        HL_COUNT(a, b, ylo[r], yhi[r]), (double) (b - a) * (yhi[r] - ylo[r]) );
      double nx = b - a, ny = d - c;
      if (gini > 0 && fabs(g1 - g2) < gini && nx * ny > 25)
        split_x = nx > ny;
      else
        split_x = g1 < g2;
    }

    // Left before right: pushed right first.
    if (split_x) {
      stack[2 * top] = xr[xn]; stack[2 * top + 1] = yn; top++;
      stack[2 * top] = xl[xn]; stack[2 * top + 1] = yn; top++;
    }
    else {
      stack[2 * top] = xn; stack[2 * top + 1] = yr[yn]; top++;
      stack[2 * top] = xn; stack[2 * top + 1] = yl[yn]; top++;
    }
  }
  #undef HL_COUNT

  SEXP res = PROTECT(allocMatrix(INTSXP, (int) nb, 2));
  for (size_t k = 0; k < nb; k++) {
    INTEGER(res)[k]      = found[2 * k];
    INTEGER(res)[nb + k] = found[2 * k + 1];
  }
  free(found);
  UNPROTECT(1);
  return res;
}
