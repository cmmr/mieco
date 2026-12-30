// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The eigenvectors of a symmetric matrix and the singular value
// decomposition, with the numbers of R's eigen() and svd() but not their
// bits, nor their signs.
//
// No code was ported here. la_eigen() is lanczos.c's lz_sym_eigen() (JAMA's
// tred2() and tql2()), and la_svd() a QR decomposition (linalg_qr.c) and
// the one-sided Jacobi iteration of lda.c. R's come from LAPACK's dsyevr
// and dgesdd, whose vectors have the signs that their arithmetic happens to
// leave, others with another BLAS: so there is no sign of R's to keep. Here
// every vector's sign is fixed by a rule (la_sign(), which is R/'s
// ord_flip()), and so is the basis of the vectors of a tied value
// (lz_tied_axes()). plans/core_linalg.md, "Vectors", has the reasons.

#include "linalg_loops.h"

double la_sign(const double *x, int n) {
  return n > 0 && x[lz_sign_index(x, n)] < 0 ? -1 : 1;
}


int la_eigen(const double *a, int n, double *values, double *vectors, double *work) {

  for (int j = 0; j < n; j++) if (!la_finite(a + (size_t) n * j + j, (size_t) (n - j))) return LA_NOT_FINITE;
  if (n == 0) return LA_OK;

  // Scaled by a power of 2, which changes no digit, so that no square
  // overflows or vanishes.
  double top = 0;
  for (int j = 0; j < n; j++)
    for (int i = j; i < n; i++) if (fabs(a[(size_t) n * j + i]) > top) top = fabs(a[(size_t) n * j + i]);
  int e = 0;
  if (top > 0) (void) frexp(top, &e);
  double *A = work;
  for (int j = 0; j < n; j++)
    for (int i = 0; i < n; i++)
      A[(size_t) n * j + i] = ldexp(a[i >= j ? (size_t) n * j + i : (size_t) n * i + j], -e);

  int failed = lz_sym_eigen(A, n, values, vectors, work + (size_t) n * n);
  lz_tied_axes(values, n, vectors, n, NULL, 0, work);
  for (int j = 0; j < n; j++) {
    double *v = vectors + (size_t) n * j;
    values[j] = ldexp(values[j], e);
    if (la_sign(v, n) < 0) for (int i = 0; i < n; i++) v[i] = -v[i];
  }
  return failed ? LA_NO_CONV : LA_OK;
}


//======================================================
// Unit vectors for the columns of u (n x m) from `have`
// on, orthogonal to those before: of the coordinate
// axes, the one that keeps most of its length after the
// columns are taken out of it, twice.
//======================================================
static void complete (double *u, int n, int m, int have) {
  for (int c = have; c < m; c++) {
    double *v = u + (size_t) n * c;
    int     best = 0;
    double  most = -1;
    for (int i = 0; i < n; i++) {
      double left = 1;
      for (int j = 0; j < c; j++) { double t = u[(size_t) n * j + i]; left -= t * t; }
      if (left > most * (1 + 1e-8) + 1e-14) { most = left; best = i; }
    }
    for (int i = 0; i < n; i++) v[i] = i == best;
    for (int pass = 0; pass < 2; pass++)
      for (int j = 0; j < c; j++) {
        const double *w = u + (size_t) n * j;
        la_axpy(n, -la_dot(n, w, v), w, v);
      }
    la_scal(n, 1 / la_nrm2(n, v), v);
  }
}


int la_svd(const double *x, int n, int p, double *d, double *u, double *v) {

  int m = n < p ? n : p, big = n < p ? p : n, wide = n < p;
  if (m == 0) return LA_OK;
  if (!la_finite(x, (size_t) n * p)) return LA_NOT_FINITE;

  // The taller of x and x', scaled by a power of 2, as Q R.
  double top = 0;
  for (size_t i = 0; i < (size_t) n * p; i++) if (fabs(x[i]) > top) top = fabs(x[i]);
  int e = 0;
  if (top > 0) (void) frexp(top, &e);
  double *A = (double *) mi_alloc((size_t) n * p, sizeof(double));
  for (int j = 0; j < p; j++)
    for (int i = 0; i < n; i++) {
      double t = ldexp(x[(size_t) n * j + i], -e);
      if (wide) A[(size_t) p * i + j] = t; else A[(size_t) n * j + i] = t;
    }
  la_qr_t q;
  la_qr_new(&q, A, big, m, 0);

  // R V = W D, by rotations of R's columns.
  double *W   = (double *) mi_alloc((size_t) m * m, sizeof(double));
  double *V   = (double *) mi_alloc((size_t) m * m, sizeof(double));
  double *tmp = (double *) mi_alloc(2 * (size_t) m + 1, sizeof(double));
  la_qr_r(&q, m, m, W);
  int failed = lda_jacobi_svd(W, m, m, V, d, tmp);

  // W's columns, of unit length; those at rounding level are any vectors
  // orthogonal to the others.
  double total = 0;
  for (int j = 0; j < m; j++) total += d[j] * d[j];
  double tiny = 2 * DBL_EPSILON * sqrt(total);
  int    have = 0;
  while (have < m && d[have] > tiny) {
    la_scal(m, 1 / d[have], W + (size_t) m * have);
    have++;
  }
  complete(W, m, m, have);

  // The vectors of the taller side: Q W, and of the shorter: V.
  double *tall = wide ? v : u, *lean = wide ? u : v;
  double *Y    = tall ? tall : (double *) mi_alloc((size_t) big * m, sizeof(double));
  for (int j = 0; j < m; j++) {
    double *y = Y + (size_t) big * j;
    memset(y, 0, (size_t) big * sizeof(double));
    memcpy(y, W + (size_t) m * j, (size_t) m * sizeof(double));
  }
  la_qr_qy_cols(&q, m, m, Y);

  // Tied values: the axes are chosen on v's side, and u's are turned with
  // them, but for those of 0, which u's never belonged to.
  double *work = (double *) mi_alloc((size_t) m + big, sizeof(double));
  for (int part = 0; part < 2; part++) {
    int     from = part ? have : 0, len = part ? m - have : have;
    double *vm = V + (size_t) m * from, *yb = Y + (size_t) big * from;
    if (len < 2) continue;
    if (part) for (int j = 0; j < len; j++) tmp[j] = 0;
    const double *val = part ? tmp : d;
    if (wide) lz_tied_axes(val, len, yb, big, part ? NULL : vm, m, work);
    else      lz_tied_axes(val, len, vm, m, part ? NULL : yb, big, work);
  }
  for (int j = 0; j < m; j++) d[j] = ldexp(d[j], e);
  for (int j = 0; j < m; j++) {
    double *y = Y + (size_t) big * j;
    double  s = wide ? la_sign(y, big) : la_sign(V + (size_t) m * j, m);
    if (s < 0) la_scal(big, -1, y);
    if (lean) for (int i = 0; i < m; i++) lean[(size_t) m * j + i] = s * V[(size_t) m * j + i];
  }
  return failed ? LA_NO_CONV : LA_OK;
}
