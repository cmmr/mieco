// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Tests of the coefficients of linear and mixed models (lm_tests.h), for
// alpha_lm() and da_lm(). Ported from mieco's own R code (MIT, the owner's):
// lm_contrast() and lmm_kr_df() of R/lm_grid.r, lmm_ftest(), lmm_ftest_kr()
// and lmm_wald() of R/alpha_tests.r, which now call these.
//
//   lm_ftest()     Satterthwaite's degrees of freedom for one contrast, and
//                  for several Fai and Cornelius' (1996), as lmerTest has them.
//   lm_ftest_kr()  Kenward and Roger's (1997), as pbkrtest has them.

#include "lm_tests.h"
#include "linalg.h"


//======================================================
// One contrast, of m models.
//======================================================
void lm_along (const double *l, int m, int p, const double *b, double *out) {
  for (int j = 0; j < m; j++) {
    double s = 0;
    for (int a = 0; a < p; a++) if (l[a] != 0) s += b[(size_t) a * (size_t) m + (size_t) j] * l[a];
    out[j] = s;
  }
}

void lm_quad (const double *l, int m, int p, const double *A, double *out) {
  size_t M = (size_t) m;
  for (int j = 0; j < m; j++) {
    double s = 0;
    for (int a = 0; a < p; a++) {
      if (l[a] == 0) continue;
      double t = 0;
      for (int b = 0; b < p; b++) if (l[b] != 0) t += A[(size_t) j + M * ((size_t) a + (size_t) p * (size_t) b)] * l[b];
      s += t * l[a];
    }
    out[j] = s;
  }
}

static double df_of (double v, double q) { return mi_isfinite(q) && q > 0 ? 2 * (v * v) / q : NAN; }

void lm_satterthwaite_df (const double *l, int m, int p, const double *v, const double *dV, const double *A, const double *sigma, double *out) {
  lm_quad(l, m, p, dV, out);
  for (int j = 0; j < m; j++) {
    double gt = out[j], gs = 2 * v[j] / sigma[j];
    out[j] = df_of(v[j], gt * gt * A[j] + 2 * gt * gs * A[m + j] + gs * gs * A[2 * m + j]);
  }
}

void lm_kenward_df (const double *l, int m, int p, const double *Phi, const double *P, int K, const double *W, double *out) {
  size_t  M = (size_t) m;
  double *g = (double *) mi_alloc(M * (size_t) (K + 1) + 1, sizeof(double)), *v = g + M * (size_t) K;
  lm_quad(l, m, p, Phi, v);
  for (int k = 0; k < K; k++) lm_quad(l, m, p, P + M * (size_t) p * (size_t) p * (size_t) k, g + M * (size_t) k);
  for (size_t j = 0; j < M; j++) {
    double q = 0;
    for (int t = 0; t < K; t++) {
      double s = 0;
      for (int k = 0; k < K; k++) s += g[j + M * (size_t) k] * W[j + M * (size_t) (k + K * t)];
      q += g[j + M * (size_t) t] * s;
    }
    out[j] = df_of(v[j], q);
  }
}


//======================================================
// Several contrasts, of one model.
//======================================================
static int any_nan (const double *x, size_t n) {
  for (size_t k = 0; k < n; k++) if (mi_isnan(x[k])) return 1;
  return 0;
}

// x' A x
static double form (const double *x, const double *A, int p) {
  double s = 0;
  for (int b = 0; b < p; b++) {
    double t = 0;
    for (int a = 0; a < p; a++) t += x[a] * A[(size_t) a + (size_t) p * (size_t) b];
    s += t * x[b];
  }
  return s;
}

// L A L' (l x l); `work`: l x p.
static void between (const double *L, int l, int p, const double *A, double *work, double *out) {
  la_matmul(L, l, p, A, p, work);
  la_tcrossprod(work, l, p, L, l, out);
}

size_t lm_test_wlen (int l, int p, int K) {
  size_t d = (size_t) (l > p ? l : p) + 1;
  return (6 + (size_t) K) * d * d + 8 * d;
}

// (L b)' (L A L')^-1 (L b), or NaN where that has no inverse. Lb: l doubles.
static double wald (const double *L, int l, int p, const double *b, const double *A, double *work, int *iwork, double *Lb) {
  size_t  d = (size_t) (l > p ? l : p);
  double *M = work, *LA = M + d * d, *x = LA + d * d, *w = x + d;
  int     at;
  la_matmul(L, l, p, b, 1, Lb);
  between(L, l, p, A, LA, M);
  memcpy(x, Lb, (size_t) l * sizeof(double));
  if (la_solve(M, l, x, 1, DBL_EPSILON, NULL, w, iwork, &at)) return NAN;
  double s = 0;
  for (int k = 0; k < l; k++) s += Lb[k] * x[k];
  return s;
}

double lm_wald (const double *L, int l, int p, const double *b, const double *V, double *work, int *iwork) {
  size_t d = (size_t) (l > p ? l : p);
  if (any_nan(b, (size_t) p) || any_nan(V, (size_t) p * (size_t) p)) return NAN;
  return wald(L, l, p, b, V, work + d, iwork, work);
}

// Satterthwaite's degrees of freedom of one contrast x (p).
static double satterthwaite (const double *x, int p, const double *V, const double *dV, const double *A, double sigma) {
  double v = form(x, V, p), g1 = form(x, dV, p), g2 = 2 * v / sigma;
  double q = (g1 * A[0] + g2 * A[1]) * g1 + (g1 * A[1] + g2 * A[2]) * g2;
  return q > 0 ? 2 * (v * v) / q : NAN;
}

void lm_ftest (const double *L, int l, int p, const double *b, const double *V, const double *dV, const double *A, double sigma,
               double *work, double *out) {

  size_t P = (size_t) p, n = (size_t) l, d = (size_t) (l > p ? l : p);
  out[0] = out[1] = NAN;
  if (any_nan(b, P) || any_nan(V, P * P) || any_nan(dV, P * P) || any_nan(A, 3) || !mi_isfinite(sigma)) return;
  double *Lb = work, *M = Lb + d, *vec = M + d * d, *w = vec + d * d, *PL = w, *val = w + d * d + 2 * d, *nu = val + d;
  la_matmul(L, l, p, b, 1, Lb);
  if (l == 1) {
    out[0] = Lb[0] * Lb[0] / form(L, V, p);
    out[1] = satterthwaite(L, p, V, dV, A, sigma);
    return;
  }

  // Along each eigenvector of L V L'.
  between(L, l, p, V, w, M);
  la_eigen(M, l, val, vec, w);
  double f = 0;
  for (size_t k = 0; k < n; k++) {
    double s = 0;
    for (size_t i = 0; i < n; i++) s += vec[i + n * k] * Lb[i];
    f += s * s / val[k];
  }
  out[0] = f / l;
  int    low = 0;
  double lo = INFINITY, hi = -INFINITY;
  for (size_t k = 0; k < n; k++) {
    for (size_t c = 0; c < P; c++) {
      PL[c] = 0;
      for (size_t i = 0; i < n; i++) PL[c] += vec[i + n * k] * L[i + n * c];
    }
    nu[k] = satterthwaite(PL, p, V, dV, A, sigma);
    if (mi_isnan(nu[k])) return;
    low |= nu[k] <= 2;
    lo   = nu[k] < lo ? nu[k] : lo;
    hi   = nu[k] > hi ? nu[k] : hi;
  }

  // Settled from lmerTest's outputs: equal degrees of freedom (as a balanced
  // design's between-subject contrasts have) are those; otherwise any up to 2
  // gives 2.
  int    same = hi - lo <= 1e-6 * hi;
  double E    = 0;
  for (size_t k = 0; k < n; k++) E += same ? nu[k] : nu[k] / (nu[k] - 2);
  out[1] = same ? E / l : low ? 2 : 2 * E / (E - l);
}

void lm_ftest_kr (const double *L, int l, int p, const double *b, const double *Phi, const double *PhiA, const double *P, int K,
                  const double *W, double *work, int *iwork, double *out) {

  size_t pp = (size_t) p * (size_t) p, d = (size_t) (l > p ? l : p);
  int    at;
  out[0] = out[1] = NAN;
  if (any_nan(b, (size_t) p) || any_nan(PhiA, pp) || any_nan(P, pp * (size_t) K) || any_nan(W, (size_t) K * (size_t) K)) return;
  double f = wald(L, l, p, b, PhiA, work + d, iwork, work) / l;
  if (l == 1) {
    double v = form(L, Phi, p), q = 0;
    for (int j = 0; j < K; j++) for (int i = 0; i < K; i++) q += form(L, P + pp * (size_t) i, p) * W[i + K * j] * form(L, P + pp * (size_t) j, p);
    out[0] = f;
    out[1] = q > 0 ? 2 * (v * v) / q : NAN;
    return;
  }

  // Theta = L' (L Phi L')^-1 L; A1 and A2 from the traces of Theta P_k and of
  // their products in pairs.
  double *M = work, *X = M + d * d, *Th = X + d * d, *w = Th + d * d, *T = w + 4 * d;
  between(L, l, p, Phi, X, M);
  memcpy(X, L, (size_t) l * (size_t) p * sizeof(double));
  if (la_solve(M, l, X, p, DBL_EPSILON, NULL, w, iwork, &at)) return;
  la_crossprod(L, l, p, X, p, Th);
  for (int k = 0; k < K; k++) la_matmul(Th, p, p, P + pp * (size_t) k, p, T + pp * (size_t) k);
  double A1 = 0, A2 = 0;
  for (int i = 0; i < K; i++) for (int j = 0; j < K; j++) {
    const double *TA = T + pp * (size_t) i, *TB = T + pp * (size_t) j;
    double ti = 0, tj = 0, both = 0;
    for (size_t a = 0; a < (size_t) p; a++) {
      ti += TA[a * ((size_t) p + 1)];
      tj += TB[a * ((size_t) p + 1)];
      for (size_t c = 0; c < (size_t) p; c++) both += TA[c + (size_t) p * a] * TB[a + (size_t) p * c];
    }
    A1 += W[i + K * j] * ti * tj;
    A2 += W[i + K * j] * both;
  }

  double n   = l, B = (A1 + 6 * A2) / (2 * n);
  double g   = ((n + 1) * A1 - (n + 4) * A2) / ((n + 2) * A2), den = 3 * n + 2 * (1 - g);
  double c1  = g / den, c2 = (n - g) / den, c3 = (n + 2 - g) / den;
  double Es  = 1 / (1 - A2 / n), x2 = 1 - c2 * B;
  double Vs  = (2 / n) * (1 + c1 * B) / (x2 * x2 * (1 - c3 * B));
  double rho = Vs / (2 * (Es * Es)), ddf = 4 + (n + 2) / (n * rho - 1), lam = ddf / (Es * (ddf - 2));
  if (!mi_isfinite(ddf) || !(ddf > 0) || !mi_isfinite(lam)) return;
  out[0] = lam * f;
  out[1] = ddf;
}
