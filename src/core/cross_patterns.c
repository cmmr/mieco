// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The columns of the second table of cross_assoc.c's kernel, made ready for it,
// and the p-values of its correlations. Ported from mieco's own R code (MIT,
// the owner's), R/cross_assoc.r, which calls these now; the p-values follow
// scipy.stats.pearsonr(), spearmanr() and kendalltau(method = 'asymptotic')
// (SciPy 1.18, BSD-3: cross_assoc.c has the notice).

#include "cross_assoc.h"
#include "linalg.h"
#include "select.h"
#include "stats.h"

static double *doubles (size_t n) { return (double *) mi_alloc(n + 1, sizeof(double)); }
static int    *ints    (size_t n) { return (int *)    mi_alloc(n + 1, sizeof(int)); }

// An orthonormal basis of the covariates (their ranks) and an intercept.
static double *covariates (const double *G, int n_used, int k, const int *row, int m, int ranks, int *kq) {
  size_t  M = (size_t) m;
  double *D = doubles(M * ((size_t) k + 1)), *v = doubles(M), *Q;
  int    *w = ints(2 * M);
  la_qr_t q;
  for (int i = 0; i < m; i++) D[i] = 1;
  for (int j = 0; j < k; j++) {
    double *to = D + ((size_t) j + 1) * M;
    for (int i = 0; i < m; i++) v[i] = G[row[i] + (size_t) j * (size_t) n_used];
    if (ranks) mi_rank(v, m, MI_TIES_AVERAGE, to, w); else memcpy(to, v, M * sizeof(double));
  }
  la_qr_new(&q, D, m, k + 1, 1e-7);
  *kq = q.rank;
  Q   = doubles(M * (size_t) q.rank);
  la_qr_q(&q, q.rank, Q);
  return Q;
}

// Kendall's: the values as codes, by value, and three sums over the ties.
// Returns how many values there are.
static int coded (const double *v, int m, double *sorted, int *codes, int by, double *ystat) {
  int u = 0;
  memcpy(sorted, v, (size_t) m * sizeof(double));
  sort_values(sorted, m);
  ystat[0] = ystat[1] = ystat[2] = 0;
  for (int i = 0, run = 1; i < m; i++, run++) {
    if (i < m - 1 && sorted[i + 1] == sorted[i]) continue;
    double c = run;
    if (run > 1) { ystat[0] += c * (c - 1) / 2; ystat[1] += c * (c - 1) * (c - 2); ystat[2] += c * (c - 1) * (2 * c + 5); }
    sorted[u++] = sorted[i];
    run = 0;
  }
  for (int i = 0; i < m; i++) {
    int lo = 0, hi = u - 1;
    while (lo < hi) { int mid = (lo + hi) / 2; if (sorted[mid] < v[i]) lo = mid + 1; else hi = mid; }
    codes[(size_t) i * (size_t) by] = lo;
  }
  return u;
}

// Centred and of length 1, less its part along Q, in place; 0 when it is
// constant, or but for that part.
static int scaled (double *v, int m, const double *Q, int kq) {
  double mean = mi_mean(v, (size_t) m, 0), *sq = doubles((size_t) m), s0, s;
  for (int i = 0; i < m; i++) { v[i] -= mean; sq[i] = v[i] * v[i]; }
  s0 = sqrt(mi_sum(sq, (size_t) m, 0));
  if (Q) {
    double *c = doubles((size_t) kq), *fit = doubles((size_t) m);
    la_crossprod(Q, m, kq, v, 1, c);
    la_matmul(Q, m, kq, c, 1, fit);
    for (int i = 0; i < m; i++) v[i] -= fit[i];
  }
  for (int i = 0; i < m; i++) sq[i] = v[i] * v[i];
  s = sqrt(mi_sum(sq, (size_t) m, 0));
  if (!(s > 1e-10 * s0)) return 0;
  for (int i = 0; i < m; i++) v[i] /= s;
  return 1;
}

static int cmp_int (const void *a, const void *b) { return (*(const int *) a > *(const int *) b) - (*(const int *) a < *(const int *) b); }

void cross_patterns (const double *ym, int n_used, int q, const int *used, const double *G, int k, int method,
                     int min_samples, int n_perm, const int *perms, const int *strata, int seed, ca_columns_t *c) {

  size_t N   = (size_t) n_used;
  int   *pat = ints((size_t) q), *first = ints((size_t) q), n_pat = 0;
  c->n     = ints((size_t) q);
  c->df    = doubles((size_t) q);
  c->why   = (char *) mi_alloc((size_t) q + 1, 1);
  c->n_pat = 0;
  memset(c->why, 0, (size_t) q + 1);

  // The columns' patterns, in the order of their first.
  for (int j = 0; j < q; j++) {
    const double *v = ym + (size_t) j * N;
    pat[j] = -1;
    for (int g = 0; g < n_pat && pat[j] < 0; g++) {
      const double *u = ym + (size_t) first[g] * N;
      int i = 0;
      while (i < n_used && mi_isnan(u[i]) == mi_isnan(v[i])) i++;
      if (i == n_used) pat[j] = g;
    }
    if (pat[j] < 0) { first[n_pat] = j; pat[j] = n_pat++; }
    for (int i = 0; i < n_used && perms; i++) if (mi_isnan(v[i])) {
      mi_condition_t bad = { "A `permutations` matrix needs `y` without NAs: with NAs, each set of samples gets its own permutations.", "mieco_na_error", "permutations", NULL, NULL, 0, 0 };
      mi_raise(&bad);
    }
  }
  c->pats = (ca_pattern_t *) mi_alloc((size_t) n_pat + 1, sizeof(ca_pattern_t));

  for (int g = 0; g < n_pat; g++) {

    int *row = ints(N), *rows = ints(N), *cols = ints((size_t) q), m = 0, qp = 0, kq = 0;
    const double *of = ym + (size_t) first[g] * N;
    for (int i = 0; i < n_used; i++) if (!mi_isnan(of[i])) { row[m] = i; rows[m++] = used[i]; }
    for (int j = first[g]; j < q; j++) if (pat[j] == g) cols[qp++] = j;
    double *Q = G && m > 0 ? covariates(G, n_used, k, row, m, method == CA_SPEARMAN, &kq) : NULL;
    int     p = kq > 0 ? kq - 1 : 0, few = m < min_samples || m - 2 - p < 1;
    for (int t = 0; t < qp; t++) { c->n[cols[t]] = m; c->df[cols[t]] = m - 2 - p; if (few) c->why[cols[t]] = CA_FEW; }
    if (few) continue;

    ca_pattern_t  *P = &c->pats[c->n_pat++];
    size_t         M = (size_t) m;
    double        *v = doubles(M), *u = doubles(M), *Y = NULL, *ystat = NULL;
    int           *codes = NULL, *w = ints(2 * M);
    if (method == CA_KENDALL) { codes = ints(M * (size_t) qp); ystat = doubles(3 * (size_t) qp); }
    else                      { Y = doubles(M * (size_t) qp); memset(Y, 0, M * (size_t) qp * sizeof(double)); }
    for (int t = 0; t < qp; t++) {
      void *mark = mi_mark();
      int   same = 1;
      for (int i = 0; i < m; i++) { v[i] = ym[row[i] + (size_t) cols[t] * N]; same &= v[i] == v[0]; }
      if (codes) coded(v, m, u, codes + t, qp, ystat + 3 * (size_t) t);
      else if (!same) {
        if (method == CA_SPEARMAN) { mi_rank(v, m, MI_TIES_AVERAGE, u, w); memcpy(v, u, M * sizeof(double)); }
        same = !scaled(v, m, Q, kq);
        for (int i = 0; i < m && !same; i++) Y[t + (size_t) i * (size_t) qp] = v[i];
      }
      if (same) c->why[cols[t]] = CA_CONSTANT;
      mi_release(mark);
    }

    perm_source_t *ps = NULL;
    if (n_perm > 0) {
      int *st = NULL;
      if (strata) {   // As codes of those that these samples have.
        int *had = ints(M), n_had = 0;
        st = ints(M);
        for (int i = 0; i < m; i++) st[i] = had[i] = strata[row[i]];
        qsort(had, M, sizeof(int), cmp_int);
        for (int i = 0; i < m; i++) if (!i || had[i] != had[i - 1]) had[n_had++] = had[i];
        for (int i = 0; i < m; i++) st[i] = (int) ((int *) bsearch(&st[i], had, (size_t) n_had, sizeof(int), cmp_int) - had);
      }
      ps = (perm_source_t *) mi_alloc(1, sizeof(perm_source_t));
      perm_source_set(ps, m, perms, st, g ? pair_seed(seed, g) : seed);
    }
    P->m = m; P->rows = rows; P->qp = qp; P->cols = cols; P->Y = Y; P->codes = codes; P->ystat = ystat; P->kq = Q ? kq : 0; P->Q = Q; P->ps = ps;
  }
}

void cross_correlate (const ca_table_t *x, const double *ym, int n_used, int q, const int *used, const double *G, int k,
                      int method, int min_samples, int n_perm, const int *perms, const int *strata, int seed, int tri,
                      int n_threads, ca_columns_t *c, double *r, double *stat, double *p) {

  size_t  len  = tri ? (size_t) q * (size_t) (q > 0 ? q - 1 : 0) / 2 : (size_t) x->p * (size_t) q, e = 0;
  double *z    = method == CA_KENDALL ? doubles(len) : NULL;
  int    *hits = n_perm > 0 ? ints(len) : NULL;
  cross_patterns(ym, n_used, q, used, G, k, method, min_samples, n_perm, perms, strata, seed, c);
  cross_assoc(x, c->pats, c->n_pat, method, q, n_perm, tri, n_threads, r, z, hits);

  for (int f = 0; f < (tri ? q - 1 : x->p); f++)
    for (int j = tri ? f + 1 : 0; j < q; j++, e++) {
      double v = r[e], d = c->df[j], t, pv;
      int    none = mi_isnan(v) || c->why[j] || (tri && c->why[f]);
      if (none) r[e] = MI_NA_REAL;
      if (!p) continue;
      if (none) { stat[e] = p[e] = MI_NA_REAL; continue; }
      if (z) { t = z[e]; pv = 2 * mi_pnorm(-fabs(t), 0, 1, 1, 0); }
      else {
        t  = fabs(v) == 1 ? v * INFINITY : v * sqrt(d / ((1 + v) * (1 - v)));
        pv = 2 * mi_pt(-fabs(t), d, 1, 0);
      }
      stat[e] = t;
      p[e]    = hits ? (hits[e] + 1) / ((double) n_perm + 1) : pv;
    }
}
