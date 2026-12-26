// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Whether a feature is separated in a design of corncob()'s, so that its model
// has no finite estimate. Moved here from mieco's own R code (MIT, the
// owner's); the test is written from Stiemke's lemma, and the non-negative
// least squares from Lawson & Hanson (1974), chapter 23.

#include "corncob.h"
#include "linalg.h"
#include "sum.h"

static double *doubles (size_t n) { return (double *) mi_alloc(n + 1, sizeof(double)); }

double corncob_nnls (const double *A, int n, int m, const double *b) {

  double *z = doubles((size_t) m), *s = doubles((size_t) m), *w = doubles((size_t) m), *res = doubles((size_t) n), *sub = doubles((size_t) n * (size_t) m);
  double *y = doubles((size_t) n), *coef = doubles((size_t) m);
  int    *in = (int *) mi_alloc((size_t) m + 1, sizeof(int)), *at = (int *) mi_alloc((size_t) m + 1, sizeof(int));
  for (int j = 0; j < m; j++) { z[j] = 0; in[j] = 0; }
  for (int it = 0; ; it++) {

    // The residuals, and what each variable that is 0 would gain.
    double most = 1, best = -INFINITY;
    int    j = -1, k = 0;
    la_matmul(A, n, m, z, 1, res);
    for (int i = 0; i < n; i++) res[i] = b[i] - res[i];
    la_crossprod(A, n, m, res, 1, w);
    for (int c = 0; c < m; c++) {
      if (fabs(w[c]) > most) most = fabs(w[c]);
      if (!in[c] && w[c] > best) { best = w[c]; j = c; }
    }
    if (it >= 3 * m || j < 0 || best <= 1e-12 * most) break;
    in[j] = 1;
    for (;;) {
      la_qr_t q;
      int     ok = 1;
      k = 0;
      for (int c = 0; c < m; c++) if (in[c]) { memcpy(sub + (size_t) k * (size_t) n, A + (size_t) c * (size_t) n, (size_t) n * sizeof(double)); at[k++] = c; }
      memcpy(y, b, (size_t) n * sizeof(double));
      la_qr_new(&q, sub, n, k, 1e-7);
      la_qr_coef(&q, y, 0, coef);
      for (int c = 0; c < m; c++) s[c] = 0;
      for (int c = 0; c < k; c++) { s[at[c]] = coef[c]; ok &= coef[c] > 0; }
      if (ok) break;
      double a = INFINITY;
      for (int c = 0; c < k; c++) if (!(coef[c] > 0)) {
        double x = z[at[c]] / (z[at[c]] - coef[c]);
        if (!(x > 0)) x = 0;
        if (x < a) a = x;
      }
      for (int c = 0; c < m; c++) {
        z[c] += a * (s[c] - z[c]);
        if (!in[c] || !(z[c] > 1e-12)) { in[c] = 0; z[c] = 0; }
      }
    }
    memcpy(z, s, (size_t) m * sizeof(double));
  }
  mi_sum_t t = { 0, 0 };
  for (int i = 0; i < n; i++) mi_sum_add(&t, res[i] * res[i]);
  return sqrt(mi_sum_get(t));
}

int corncob_separated (const double *w, const double *M, const double *X, int n, int P, int variability) {

  int     inner = 0, c = P, m = 0, rows, r = 0;
  double *N = doubles((size_t) P * (size_t) P);
  for (int i = 0; i < n; i++) inner += w[i] > 0 && w[i] < M[i];
  if (inner) {
    // (With rows of 0, so that there are P vectors.)
    rows = inner > P ? inner : P;
    double *x = doubles((size_t) rows * (size_t) P), *d = doubles((size_t) P);
    for (int j = 0; j < P; j++) {
      int k = 0;
      for (int i = 0; i < n; i++) if (w[i] > 0 && w[i] < M[i]) x[(size_t) j * (size_t) rows + (size_t) k++] = X[(size_t) j * (size_t) n + (size_t) i];
      for (; k < rows; k++) x[(size_t) j * (size_t) rows + (size_t) k] = 0;
    }
    la_svd(x, rows, P, d, NULL, N);
    for (int j = 0; j < P; j++) r += d[j] > rows * d[0] * 1e-10;
    if (r == P) return 0;   // (From corncob(), never: the scan found a lower rank.)
    c = P - r;
  }
  else for (int j = 0; j < P * P; j++) N[j] = j % (P + 1) == 0;

  // The other samples' rows of X N, with the signs of the ways that raise
  // their likelihood.
  double *x = doubles((size_t) (n - inner) * (size_t) P), *V = doubles((size_t) (n - inner) * (size_t) c), scale = 1;
  int     k = 0;
  rows = n - inner;
  for (int i = 0; i < n; i++) if (!(w[i] > 0 && w[i] < M[i])) { for (int j = 0; j < P; j++) x[k + (size_t) j * (size_t) rows] = X[i + (size_t) j * (size_t) n]; k++; }
  la_matmul(x, rows, P, N + (size_t) r * (size_t) P, c, V);
  for (size_t e = 0; e < (size_t) rows * (size_t) c; e++) if (fabs(V[e]) > scale) scale = fabs(V[e]);
  double *A = doubles((size_t) rows * (size_t) c), *b = doubles((size_t) c);
  k = 0;
  for (int i = 0; i < n; i++) {
    if (w[i] > 0 && w[i] < M[i]) continue;
    double sum = 0, sign = !variability && w[i] > 0 ? -1 : 1;
    for (int j = 0; j < c; j++) sum += fabs(A[(size_t) m * (size_t) c + (size_t) j] = sign * V[k + (size_t) j * (size_t) rows]);
    m += sum > 1e-9 * scale;
    k++;
  }
  if (!m) return 0;         // # nocov: then X N = 0, and X has full rank
  for (int j = 0; j < c; j++) {
    mi_sum_t t = { 0, 0 };
    for (int i = 0; i < m; i++) mi_sum_add(&t, A[(size_t) i * (size_t) c + (size_t) j]);
    b[j] = -mi_sum_get(t);
  }
  return corncob_nnls(A, c, m, b) > 1e-8 * scale * m;
}
