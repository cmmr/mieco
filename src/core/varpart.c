// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The inertia that unions of sets of explanatory variables explain, and what
// is made of it (varpart.h). Ported from mieco's own R code (MIT, the
// owner's), which now calls these: subset_inertia() and adj_r_squared() of
// R/varpart.r; hp_reduce(), hp_unions(), hp_commonality() and hp_individual()
// of R/varpart_hierarchical.r. The rank is qr()'s, with tolerance 1e-7, as
// vegan decides it.

#include "varpart.h"
#include "linalg.h"


// The QR decomposition of some of X's columns, and R^-1 of those it keeps:
// with X_S P = Q R, Q = X_S P R^-1.
typedef struct { la_qr_t q; double *work, *inv; int *at; } union_t;

static union_t union_new (int n, int m) {
  union_t u;
  memset(&u, 0, sizeof(u));
  u.q.n     = n;
  u.q.qr    = (double *) mi_alloc((size_t) n * (size_t) m + 1, sizeof(double));
  u.q.qraux = (double *) mi_alloc((size_t) m + 1, sizeof(double));
  u.q.pivot = (int *)    mi_alloc((size_t) m + 1, sizeof(int));
  u.work    = (double *) mi_alloc(la_qr_wlen(m) + 1, sizeof(double));
  u.inv     = (double *) mi_alloc((size_t) m * (size_t) m + 1, sizeof(double));
  u.at      = (int *)    mi_alloc((size_t) m + 1, sizeof(int));
  return u;
}

static int union_fit (union_t *u, const double *X, const int *cols, int nc) {
  size_t n = (size_t) u->q.n;
  int    bad;
  u->q.p = nc;
  for (int j = 0; j < nc; j++) memcpy(u->q.qr + n * (size_t) j, X + n * (size_t) cols[j], n * sizeof(double));
  la_qr(&u->q, 1e-7, u->work);
  int r = u->q.rank;
  memset(u->inv, 0, (size_t) r * (size_t) r * sizeof(double));
  for (int j = 0; j < r; j++) {
    u->inv[(size_t) j * (size_t) (r + 1)] = 1;
    u->at[j] = cols[u->q.pivot[j]];
  }
  la_backsolve(u->q.qr, u->q.n, r, u->inv, r, r, 1, 0, &bad);
  return r;
}

int vp_inertia (const double *X, int n, int m, const int *cols, int nc, const double *cross, double *inertia, int *kept) {
  *inertia = 0;
  if (!nc) return 0;
  union_t  u = union_new(n, nc);
  int      r = union_fit(&u, X, cols, nc);
  mi_sum_t s = { 0, 0 };
  for (int j = 0; j < r; j++) for (int i = 0; i < r; i++) {
    double t = 0;
    for (int a = 0; a < r; a++) t += cross[(size_t) u.at[i] + (size_t) m * (size_t) u.at[a]] * u.inv[a + r * j];
    mi_sum_add(&s, u.inv[i + r * j] * t);
  }
  *inertia = mi_sum_get(s);
  memcpy(kept, u.at, (size_t) r * sizeof(int));
  return r;
}

// One weighted sum of the cross products per union and matrix of them.
void vp_unions (const double *M, int rows, int m, const int *owner, int k, const double *cross, int q, double *inertia, int *rank) {
  union_t u    = union_new(rows, m);
  size_t  all  = ((size_t) 1 << k) - 1;
  int    *cols = (int *)    mi_alloc((size_t) m + 1, sizeof(int));
  double *w    = (double *) mi_alloc((size_t) m * (size_t) m + 1, sizeof(double));
  for (size_t mask = 1; mask <= all; mask++) {
    int nc = 0;
    for (int j = 0; j < m; j++) if (mask >> owner[j] & 1) cols[nc++] = j;
    int r = rank[mask - 1] = nc ? union_fit(&u, M, cols, nc) : 0;
    la_tcrossprod(u.inv, r, r, u.inv, r, w);
    for (int c = 0; c < q; c++) {
      const double *x = cross + (size_t) m * (size_t) m * (size_t) c;
      double        s = 0;
      for (int b = 0; b < r; b++) for (int a = 0; a < r; a++) s += x[(size_t) u.at[a] + (size_t) m * (size_t) u.at[b]] * w[a + r * b];
      inertia[mask - 1 + all * (size_t) c] = s;
    }
    if (!(mask & 1023)) mi_check_interrupt();
  }
}

int vp_reduce (const double *X, int n, int m, double *M) {
  la_qr_t q;
  la_qr_new(&q, X, n, m, 0);
  la_qr_r(&q, n < m ? n : m, m, M);
  return n < m ? n : m;
}

double vp_adjusted (double r2, int n, int rank) {
  int df = n - rank - 1;
  return df > 0 ? 1 - (1 - r2) * (n - 1) / df : MI_NA_REAL;
}

// The Moebius inversion, over the subsets T of each union, of g(T) = v(all) -
// v(all but T), one set at a time.
void vp_commonality (const double *v, int k, int q, double *out) {
  size_t  all = ((size_t) 1 << k) - 1;
  double *h   = (double *) mi_alloc(all + 1, sizeof(double));
  for (int c = 0; c < q; c++, v += all, out += all) {
    for (size_t t = 0; t <= all; t++) h[t] = v[all - 1] - (t < all ? v[all - t - 1] : 0);
    for (int b = 0; b < k; b++) for (size_t t = 0; t <= all; t++) if (t >> b & 1) h[t] -= h[t - ((size_t) 1 << b)];
    memcpy(out, h + 1, all * sizeof(double));
  }
}

void vp_individual (const double *comm, int k, int q, double *out) {
  size_t all = ((size_t) 1 << k) - 1;
  for (int c = 0; c < q; c++, comm += all) for (int j = 0; j < k; j++) {
    mi_sum_t s  = { 0, 0 };
    double   na = 0;
    for (size_t t = 1; t <= all; t++) if (t >> j & 1) {
      int size = 0;
      for (int b = 0; b < k; b++) size += (int) (t >> b & 1);
      if (mi_isnan(comm[t - 1]) && !mi_isnan(na)) na = comm[t - 1];
      mi_sum_add(&s, comm[t - 1] / size);
    }
    out[j + k * c] = mi_isnan(na) ? na : mi_sum_get(s);
  }
}
