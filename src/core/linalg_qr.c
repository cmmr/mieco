// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The QR decomposition as R's qr() gives it by default, what R derives from
// it (qr.coef(), qr.qty(), qr.qy(), qr.resid(), qr.fitted(), qr.Q(),
// qr.R()), and lm.fit().
//
// Ported from LINPACK's dqrdc (G. W. Stewart, University of Maryland and
// Argonne National Laboratory, version of 08/14/78) and dqrsl (the same),
// from https://www.netlib.org/linpack/, which are in the public domain.
//
// R's own version of dqrdc, dqrdc2, was not read. What it does otherwise
// is from ?qr ("It differs by using the tolerance `tol` for a pivoting
// strategy which moves columns with near-zero 2-norm to the right-hand edge
// of the x matrix") and from R's results (plans/core_linalg.md, "How
// qr()'s rule was found"):
//
//   - dqrdc's pivoting on the largest norm is gone. Instead, when the
//     column whose turn it is has a norm, after the reflections so far,
//     below `tol` times its original norm (or `tol` if that was 0), it is
//     moved to the last place, the columns after it move one to the left,
//     and the rank falls by 1.
//   - The moved columns are still reduced when their turn comes, but no
//     longer tested.
//   - The norms are downdated as in dqrdc, but computed anew when the share
//     of the squared norm left by one reflection is below 1e-6 (dqrdc has a
//     test of its own, against rounding).
//   - Column n of an n-row matrix, and those after it, keep their norms in
//     qraux.
//
// One difference is meant: for a column with nothing left to reduce, qraux
// is 0, as dqrdc has it, and so no reflection. R leaves the column's last
// norm there, which qr.qy() takes for a reflection. Only `tol = 0` lets such
// a column count (elsewhere it is past the rank, where nothing reads qraux):
// the Q of R's qr(x, tol = 0) is then not orthogonal.

#include "linalg_loops.h"

#define QR(i, j) qr[(size_t) n * (j) + (i)]


size_t la_qr_wlen(int p) { return (size_t) p; }

int la_qr(la_qr_t *q, double tol, double *work) {

  int     n = q->n, p = q->p;
  double *qr = q->qr, *norm = q->qraux;
  double *orig = work;           // The original norms (1 for 0).
  int    *pivot = q->pivot;

  q->rank = 0;
  if (!la_finite(qr, (size_t) n * p)) return LA_NOT_FINITE;

  for (int j = 0; j < p; j++) {
    pivot[j] = j;
    norm[j]  = la_nrm2(n, &QR(0, j));
    orig[j]  = norm[j] == 0 ? 1 : norm[j];
  }

  int rank = p;   // The columns not moved so far.
  int last = n < p ? n : p;

  for (int l = 0; l < last; l++) {

    while (l < rank && norm[l] < orig[l] * tol) {
      for (int i = 0; i < n; i++) {
        double t = QR(i, l);
        for (int j = l; j < p - 1; j++) QR(i, j) = QR(i, j + 1);
        QR(i, p - 1) = t;
      }
      int    pl = pivot[l];
      double nl = norm[l], ol = orig[l];
      for (int j = l; j < p - 1; j++) {
        pivot[j] = pivot[j + 1];
        norm[j]  = norm[j + 1];
        orig[j]  = orig[j + 1];
      }
      pivot[p - 1] = pl;
      norm[p - 1]  = nl;
      orig[p - 1]  = ol;
      rank--;
    }

    if (l == n - 1) break;

    // The Householder reflection of column l.
    double *x = &QR(l, l);
    int     m = n - l;
    double  s = la_nrm2(m, x);
    if (s == 0) { norm[l] = 0; continue; }
    if (x[0] != 0) s = copysign(s, x[0]);
    la_scal(m, 1 / s, x);
    x[0] += 1;

    double dots[4];
    for (int j = l + 1; j < p; j++) {
      double *y = &QR(l, j);
      int     c = (j - l - 1) % 4;        // Four columns' products at once.
      if (c == 0) la_dot4(m, x, y, n, p - j < 4 ? p - j : 4, dots);
      la_axpy(m, -dots[c] / x[0], x, y);
      if (norm[j] == 0) continue;
      double r = fabs(y[0]) / norm[j];
      double t = 1 - r * r;               // The share of the norm^2 left.
      if (t < 1e-6) norm[j] = la_nrm2(m - 1, y + 1);
      else          norm[j] *= sqrt(t);
    }

    norm[l] = x[0];
    x[0]    = -s;
  }

  q->rank = rank < n ? rank : n;
  return LA_OK;
}


int la_qr_new(la_qr_t *q, const double *x, int n, int p, double tol) {
  q->n     = n;
  q->p     = p;
  q->qr    = (double *) mi_alloc((size_t) n * p + 1, sizeof(double));
  q->qraux = (double *) mi_alloc((size_t) p + 1, sizeof(double));
  q->pivot = (int *)    mi_alloc((size_t) p + 1, sizeof(int));
  double *work = (double *) mi_alloc(la_qr_wlen(p) + 1, sizeof(double));
  memcpy(q->qr, x, (size_t) n * p * sizeof(double));
  return la_qr(q, tol, work);
}


//======================================================
// Reflection j applied to y (n). Its first element is in
// qraux, whose place in qr has R's diagonal.
//======================================================
static void reflect (const la_qr_t *q, int j, double *y) {

  double head = q->qraux[j];
  if (head == 0) return;

  int           m = q->n - j;
  const double *x = q->qr + (size_t) q->n * j + j;

  double d = head * y[j];
  for (int i = 1; i < m; i++) d += x[i] * y[j + i];
  double t = -d / head;
  y[j] += t * head;
  la_axpy(m - 1, t, x + 1, y + j + 1);
}

// The same for four columns of Y at once, whose sums don't wait on each other.
static void reflect4 (const la_qr_t *q, int j, double *Y) {

  double head = q->qraux[j];
  if (head == 0) return;

  int           m = q->n - j;
  const double *x = q->qr + (size_t) q->n * j + j;
  double       *y[4], d[4];
  for (int c = 0; c < 4; c++) y[c] = Y + (size_t) q->n * c + j;

  double d0 = head * y[0][0], d1 = head * y[1][0], d2 = head * y[2][0], d3 = head * y[3][0];
  for (int i = 1; i < m; i++) {
    d0 += x[i] * y[0][i];
    d1 += x[i] * y[1][i];
    d2 += x[i] * y[2][i];
    d3 += x[i] * y[3][i];
  }
  d[0] = d0;  d[1] = d1;  d[2] = d2;  d[3] = d3;
  for (int c = 0; c < 4; c++) {
    double t = -d[c] / head;
    y[c][0] += t * head;
    la_axpy(m - 1, t, x + 1, y[c] + 1);
  }
}

static int reflections (const la_qr_t *q, int k) {
  return k < q->n - 1 ? k : q->n - 1;
}

void la_qr_qty(const la_qr_t *q, int k, double *y) {
  k = reflections(q, k);
  for (int j = 0; j < k; j++) reflect(q, j, y);
}

void la_qr_qy(const la_qr_t *q, int k, double *y) {
  for (int j = reflections(q, k) - 1; j >= 0; j--) reflect(q, j, y);
}

void la_qr_qy_cols(const la_qr_t *q, int k, int cols, double *Y) {
  int c = 0;
  for (; c + 4 <= cols; c += 4)
    for (int j = reflections(q, k) - 1; j >= 0; j--) reflect4(q, j, Y + (size_t) q->n * c);
  for (; c < cols; c++) la_qr_qy(q, k, Y + (size_t) q->n * c);
}


int la_qr_coef(const la_qr_t *q, double *qty, double alias, double *coef) {
  la_qr_qty(q, q->rank, qty);
  return la_qr_back(q, qty, alias, coef);
}

int la_qr_back(const la_qr_t *q, const double *qty, double alias, double *coef) {

  int           n = q->n, k = q->rank;
  const double *qr = q->qr;

  for (int j = 0; j < q->p; j++) coef[j] = alias;
  if (k == 0) return LA_OK;
  for (int j = 0; j < k; j++) if (QR(j, j) == 0) return LA_SINGULAR;

  // Back substitution by columns, each coefficient in its column's place.
  // b[i] for i < j is still needed, so work on coef through the pivot.
  for (int j = 0; j < k; j++) coef[q->pivot[j]] = qty[j];
  for (int j = k - 1; j >= 0; j--) {
    double b = coef[q->pivot[j]] / QR(j, j);
    coef[q->pivot[j]] = b;
    for (int i = 0; i < j; i++) coef[q->pivot[i]] += -b * QR(i, j);
  }
  return LA_OK;
}


void la_qr_resid(const la_qr_t *q, const double *qty, double *resid, double *fitted) {
  int n = q->n, k = q->rank;
  if (resid) {
    for (int i = 0; i < n; i++) resid[i] = i < k ? 0 : qty[i];
    la_qr_qy(q, k, resid);
  }
  if (fitted) {
    for (int i = 0; i < n; i++) fitted[i] = i < k ? qty[i] : 0;
    la_qr_qy(q, k, fitted);
  }
}


void la_qr_q(const la_qr_t *q, int m, double *Q) {
  size_t n = (size_t) q->n;
  for (int j = 0; j < m; j++) {
    double *y = Q + n * j;
    for (size_t i = 0; i < n; i++) y[i] = 0;
    y[j] = 1;
    la_qr_qy(q, q->rank, y);
  }
}


void la_qr_r(const la_qr_t *q, int k, int cols, double *R) {
  int           n = q->n;
  const double *qr = q->qr;
  for (int j = 0; j < cols; j++)
    for (int i = 0; i < k; i++)
      R[(size_t) k * j + i] = i <= j ? QR(i, j) : 0;
}


int la_lm_fit(const la_qr_t *q, const double *y, double alias, double *coef,
              double *effects, double *resid, double *fitted) {
  memcpy(effects, y, (size_t) q->n * sizeof(double));
  int status = la_qr_coef(q, effects, alias, coef);
  la_qr_resid(q, effects, resid, fitted);
  if (resid && fitted) for (int i = 0; i < q->n; i++) fitted[i] = y[i] - resid[i];
  return status;
}
