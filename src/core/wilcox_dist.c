// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit

// The exact null distribution of Wilcoxon's rank sum statistic W (the
// Mann-Whitney U) without ties, for samples of m and n values: P(W = u)
// for u = 0 .. m n, the share of the choose(m + n, m) ways to give the
// first sample m of the ranks 1 .. m + n whose ranks sum to
// u + m (m + 1) / 2. mieco computes it itself, so that its intervals (like
// its p-values, stats_tests.c) don't depend on the running R's
// [pq]wilcox(): rewritten in R 4.6.0, and in every R 4.6 so far, 4.6.2
// included, wrong for a smaller m or n after a larger one in the same call
// (PR#19375; fixed in R-devel).
//
// The distribution of W for (m, n) is that for (n, m), so the smaller
// side k is counted: the k-subsets of 0 .. N - 1 (the ranks less one) by
// their sum, adding one value at a time. One pass for a total N gives
// every split of N, so each distinct N is counted once.
//
// signrank_dist() is the same for the signed rank statistic V of n
// paired differences (psignrank()), for the exact intervals of the paired
// test; its p-values, also given ties and zeros, are stats_tests.c's.

#include "wilcox_dist.h"


//======================================================
// The largest total M[j] + Nn[j] of np pairs of sample
// sizes, once they are checked.
//======================================================
int wilcox_dist_max(int np, const int *M, const int *Nn) {

  int Nmax = 0;
  for (int j = 0; j < np; j++) {
    if (M[j] == MI_NA_INT || Nn[j] == MI_NA_INT || M[j] < 0 || Nn[j] < 0 ||
        M[j] + Nn[j] > 1000)
      mi_error("Wilcoxon's exact distribution needs sample sizes from 0 to 1000 in all.");
    if (M[j] + Nn[j] > Nmax) Nmax = M[j] + Nn[j];
  }

  return Nmax;
}


//======================================================
// P(W = 0 .. m n) of every pair whose total is N, into
// that pair's out[j] (M[j] * Nn[j] + 1 values). Its
// scratch is mi_alloc()'d and large (half a gigabyte or
// more near N = 1000): wilcox_dist() releases it between
// one N and the next.
//======================================================
static void wilcox_dist_total(int np, const int *M, const int *Nn, int N, double **out) {

  // The largest smaller side among the pairs with this total.
  int kmax = -1;
  for (int j = 0; j < np; j++) {
    if (M[j] + Nn[j] != N) continue;
    int k = M[j] < Nn[j] ? M[j] : Nn[j];
    if (k > kmax) kmax = k;
  }
  if (kmax < 0) return;

  // f[k * w + s]: the k-subsets of the values added so far with sum s.
  // The largest sum of k values of 0 .. N - 1 grows with k (k <= N / 2).
  size_t w    = (size_t) kmax * (N - 1) - (size_t) kmax * (kmax - 1) / 2 + 1;
  double *f   = (double *) mi_alloc((size_t) (kmax + 1) * w, sizeof(double));
  int    *top = (int *)    mi_alloc((size_t) kmax + 1, sizeof(int));
  memset(f, 0, (size_t) (kmax + 1) * w * sizeof(double));
  for (int k = 0; k <= kmax; k++) top[k] = -1;
  f[0]   = 1;
  top[0] = 0;

  for (int i = 0; i < N; i++) {
    for (int k = (i + 1 < kmax ? i + 1 : kmax); k >= 1; k--) {
      if (top[k - 1] < 0) continue;
      const double *src = f + (size_t) (k - 1) * w;
      double       *dst = f + (size_t) k * w + i;
      for (int s = 0; s <= top[k - 1]; s++) dst[s] += src[s];
      if (top[k - 1] + i > top[k]) top[k] = top[k - 1] + i;
    }
  }

  for (int j = 0; j < np; j++) {
    if (M[j] + Nn[j] != N) continue;
    int    k   = M[j] < Nn[j] ? M[j] : Nn[j];
    int    mn  = M[j] * Nn[j];
    size_t off = (size_t) k * w + (size_t) k * (k - 1) / 2;  // W = sum - k (k - 1) / 2
    double *pp = out[j];
    mi_sum_t tot = { 0, 0 };
    for (int u = 0; u <= mn; u++) mi_sum_add(&tot, f[off + u]);
    double all = mi_sum_get(tot);
    for (int u = 0; u <= mn; u++) pp[u] = f[off + u] / all;
  }
}


// P(W = 0 .. m n) of every pair, into its out[j]; Nmax: their largest
// total (wilcox_dist_max()).
void wilcox_dist(int np, const int *M, const int *Nn, int Nmax, double **out) {
  for (int N = 0; N <= Nmax; N++) {
    void *vmax = mi_mark();
    wilcox_dist_total(np, M, Nn, N, out);
    mi_release(vmax);
  }
}


//======================================================
// The exact null distribution of Wilcoxon's signed rank
// statistic V without ties or zeros, for n differences:
// P(V = v) for v = 0 .. n (n + 1) / 2, the share of the
// 2^n subsets of the ranks 1 .. n whose ranks sum to v
// (as psignrank()). One pass adds the ranks 1, 2, ... in
// turn, so every n of N (np of them, none above nmax) is
// read off on the way, into its out[j].
//======================================================
void signrank_dist(int np, const int *N, int nmax, double **out) {

  size_t  w = (size_t) nmax * (nmax + 1) / 2 + 1;
  double *f = (double *) mi_alloc(w, sizeof(double));
  memset(f, 0, w * sizeof(double));
  f[0] = 1;

  for (int k = 0; k <= nmax; k++) {

    // f: the subsets of 1 .. k by their sum.
    if (k > 0) {
      size_t top = (size_t) k * (k + 1) / 2;
      for (size_t s = top; s >= (size_t) k; s--) f[s] += f[s - k];
    }

    for (int j = 0; j < np; j++) {
      if (N[j] != k) continue;
      size_t top = (size_t) k * (k + 1) / 2;
      double *pp = out[j];
      mi_sum_t tot = { 0, 0 };
      for (size_t s = 0; s <= top; s++) mi_sum_add(&tot, f[s]);
      double all = mi_sum_get(tot);
      for (size_t s = 0; s <= top; s++) pp[s] = f[s] / all;
    }
  }
}


// The largest of the np numbers of differences N, once they are checked.
int signrank_dist_max(int np, const int *N) {

  int nmax = 0;
  for (int j = 0; j < np; j++) {
    if (N[j] == MI_NA_INT || N[j] < 0 || N[j] > 1000)
      mi_error("The signed rank distribution needs from 0 to 1000 differences.");
    if (N[j] > nmax) nmax = N[j];
  }

  return nmax;
}
