// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Matrix products, triangular systems, chol(), chol2inv(), solve() and the
// eigenvalues of a symmetric matrix, as R's functions give them on the
// reference BLAS and LAPACK.
//
// C port of these routines of LAPACK 3.12.0 and its reference BLAS
// (https://github.com/Reference-LAPACK/lapack), cut down to the cases that
// R calls and restructured for mieco (0-based, column-major, no error
// handler): dgetrf, dgetrf2, dlaswp, dgetrs, dgecon, dlacn2, dlatrs,
// drscl; dpotrf, dpotrf2, dtrtri, dtrti2, dlauum, dlauu2; dsyevr (its
// eigenvalues-only path), dsytrd, dsytd2, dlatrd, dlarfg, dlapy2, dsterf,
// dlae2, dlascl; dgemm, dsyrk, dtrsm, dtrsv, dtrmm, dsymv, dsyr2, dsyr2k; and, in
// linalg_loops.h, dnrm2. Each is covered by this license:
//
//   Copyright (c) 1992-2023 The University of Tennessee and The University
//                           of Tennessee Research Foundation.  All rights
//                           reserved.
//   Copyright (c) 2000-2023 The University of California Berkeley. All
//                           rights reserved.
//   Copyright (c) 2006-2023 The University of Colorado Denver.  All rights
//                           reserved.
//
//   Redistribution and use in source and binary forms, with or without
//   modification, are permitted provided that the following conditions are
//   met:
//
//   - Redistributions of source code must retain the above copyright
//     notice, this list of conditions and the following disclaimer.
//
//   - Redistributions in binary form must reproduce the above copyright
//     notice, this list of conditions and the following disclaimer listed
//     in this license in the documentation and/or other materials
//     provided with the distribution.
//
//   - Neither the name of the copyright holders nor the names of its
//     contributors may be used to endorse or promote products derived from
//     this software without specific prior written permission.
//
//   The copyright holders provide no reassurances that the source code
//   provided does not infringe any patent, copyright, or any other
//   intellectual property rights of third parties.  The copyright holders
//   disclaim any liability to any recipient for claims brought against
//   recipient by any third party for infringement of that parties
//   intellectual property rights.
//
//   THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
//   "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
//   LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
//   A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
//   OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
//   SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT
//   LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
//   DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
//   THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
//   (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
//   OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
//
// Where LAPACK works in blocks (of 64 columns, 28 for the reduction to
// tridiagonal form), so does this: the order of the sums, and so the last
// bits, depend on it.

#include "linalg_loops.h"

#define NB 64
#define AT(m, ld, i, j) ((m) + (size_t) (ld) * (j) + (i))

// LAPACK's machine constants: dlamch('S'), ('E') and ('P').
#define SAFE_MIN DBL_MIN
#define EPS      (DBL_EPSILON / 2)
#define PREC     DBL_EPSILON

static inline int imin (int a, int b) { return a < b ? a : b; }


//======================================================
// Products. Every element is one sum, in order.
//======================================================

// C += s A B (A: n x k, B: k x m)
static void gemm_nn (int n, int m, int k, double s, const double *A, int lda,
                     const double *B, int ldb, double *C, int ldc) {
  for (int j = 0; j < m; j++)
    for (int l = 0; l < k; l++)
      la_axpy(n, s * *AT(B, ldb, l, j), AT(A, lda, 0, l), AT(C, ldc, 0, j));
}

// C += s A' B (A: k x n, B: k x m)
static void gemm_tn (int n, int m, int k, double s, const double *A, int lda,
                     const double *B, int ldb, double *C, int ldc) {
  for (int j = 0; j < m; j++)
    for (int i = 0; i < n; i++)
      *AT(C, ldc, i, j) = s * la_dot(k, AT(A, lda, 0, i), AT(B, ldb, 0, j)) + *AT(C, ldc, i, j);
}

// C += s A B' (A: n x k, B: m x k); its upper triangle only, for dsyrk's.
static void gemm_nt (int n, int m, int k, double s, const double *A, int lda,
                     const double *B, int ldb, double *C, int ldc, int upper) {
  for (int j = 0; j < m; j++)
    for (int l = 0; l < k; l++)
      la_axpy(upper ? j + 1 : n, s * *AT(B, ldb, j, l), AT(A, lda, 0, l), AT(C, ldc, 0, j));
}

void la_matmul(const double *A, int n, int k, const double *B, int m, double *C) {
  memset(C, 0, (size_t) n * m * sizeof(double));
  gemm_nn(n, m, k, 1, A, n, B, k, C, n);
}

void la_crossprod(const double *A, int k, int n, const double *B, int m, double *C) {
  if (A == B && n == m) {
    for (int j = 0; j < n; j++)
      for (int i = 0; i <= j; i++)
        *AT(C, n, i, j) = *AT(C, n, j, i) = la_dot(k, AT(A, k, 0, i), AT(A, k, 0, j));
    return;
  }
  for (int j = 0; j < m; j++)
    for (int i = 0; i < n; i++)
      *AT(C, n, i, j) = la_dot(k, AT(A, k, 0, i), AT(B, k, 0, j));
}

void la_tcrossprod(const double *A, int n, int k, const double *B, int m, double *C) {
  memset(C, 0, (size_t) n * m * sizeof(double));
  gemm_nt(n, m, k, 1, A, n, B, m, C, n, 0);
}


//======================================================
// Triangular systems: B (k x m) = T^-1 B, or T'^-1 B.
//======================================================
static void trsm_left (int upper, int trans, int unit, int k, int m,
                       const double *T, int ldt, double *B, int ldb) {
  for (int j = 0; j < m; j++) {
    double *b = AT(B, ldb, 0, j);
    if (!trans && upper) {
      for (int c = k - 1; c >= 0; c--) {
        if (b[c] == 0) continue;
        if (!unit) b[c] /= *AT(T, ldt, c, c);
        la_axpy(c, -b[c], AT(T, ldt, 0, c), b);
      }
    }
    else if (!trans) {
      for (int c = 0; c < k; c++) {
        if (b[c] == 0) continue;
        if (!unit) b[c] /= *AT(T, ldt, c, c);
        la_axpy(k - c - 1, -b[c], AT(T, ldt, c + 1, c), b + c + 1);
      }
    }
    else if (upper) {
      for (int i = 0; i < k; i++) {
        double        s = b[i];
        const double *t = AT(T, ldt, 0, i);
        for (int c = 0; c < i; c++) s -= t[c] * b[c];
        b[i] = unit ? s : s / t[i];
      }
    }
    else {
      for (int i = k - 1; i >= 0; i--) {
        double        s = b[i];
        const double *t = AT(T, ldt, 0, i);
        for (int c = i + 1; c < k; c++) s -= t[c] * b[c];
        b[i] = unit ? s : s / t[i];
      }
    }
  }
}

int la_backsolve(const double *r, int ldr, int k, double *x, int ldx, int nrhs,
                 int upper, int transpose, int *at) {
  for (int i = 0; i < k; i++)
    if (*AT(r, ldr, i, i) == 0) {
      if (at) *at = i + 1;
      return LA_SINGULAR;
    }
  trsm_left(upper, transpose, 0, k, nrhs, r, ldr, x, ldx);
  return LA_OK;
}


//======================================================
// chol(): dpotrf('U').
//======================================================

// C -= A'A in C's upper triangle (A: k x n): dsyrk('U', 'T').
static void syrk_ut (int n, int k, const double *A, int lda, double *C, int ldc) {
  for (int j = 0; j < n; j++)
    for (int i = 0; i <= j; i++)
      *AT(C, ldc, i, j) = -la_dot(k, AT(A, lda, 0, i), AT(A, lda, 0, j)) + *AT(C, ldc, i, j);
}

static int potrf2 (double *A, int lda, int n) {
  if (n == 1) {
    if (A[0] <= 0 || mi_isnan(A[0])) return 1;
    A[0] = sqrt(A[0]);
    return 0;
  }
  int n1 = n / 2, n2 = n - n1;
  int info = potrf2(A, lda, n1);
  if (info) return info;
  trsm_left(1, 1, 0, n1, n2, A, lda, AT(A, lda, 0, n1), lda);
  syrk_ut(n2, n1, AT(A, lda, 0, n1), lda, AT(A, lda, n1, n1), lda);
  info = potrf2(AT(A, lda, n1, n1), lda, n2);
  return info ? info + n1 : 0;
}

int la_chol(double *a, int n, int *at) {

  int info = 0;
  if (n <= NB) info = n ? potrf2(a, n, n) : 0;
  else for (int j = 0; j < n; j += NB) {
    int jb = imin(NB, n - j), rest = n - j - jb;
    syrk_ut(jb, j, AT(a, n, 0, j), n, AT(a, n, j, j), n);
    info = potrf2(AT(a, n, j, j), n, jb);
    if (info) { info += j; break; }
    if (rest > 0) {
      gemm_tn(jb, rest, j, -1, AT(a, n, 0, j), n, AT(a, n, 0, j + jb), n, AT(a, n, j, j + jb), n);
      trsm_left(1, 1, 0, jb, rest, AT(a, n, j, j), n, AT(a, n, j, j + jb), n);
    }
  }
  if (info) {
    if (at) *at = info;
    return LA_NOT_POSDEF;
  }

  for (int j = 0; j < n; j++)
    for (int i = j + 1; i < n; i++) *AT(a, n, i, j) = 0;
  return LA_OK;
}


//======================================================
// chol2inv(): dpotri('U'), the inverse of the triangle
// (dtrtri) and its product with its transpose (dlauum).
//======================================================

// x (n) = T x, T upper: dtrmv('U', 'N').
static void trmv_un (int n, const double *T, int ldt, double *x) {
  for (int j = 0; j < n; j++) {
    if (x[j] == 0) continue;
    la_axpy(j, x[j], AT(T, ldt, 0, j), x);
    x[j] *= *AT(T, ldt, j, j);
  }
}

static void trti2 (double *A, int lda, int n) {
  for (int j = 0; j < n; j++) {
    *AT(A, lda, j, j) = 1 / *AT(A, lda, j, j);
    trmv_un(j, A, lda, AT(A, lda, 0, j));
    la_scal(j, -*AT(A, lda, j, j), AT(A, lda, 0, j));
  }
}

static void lauu2 (double *A, int lda, int n) {
  for (int i = 0; i < n; i++) {
    double aii = *AT(A, lda, i, i);
    if (i == n - 1) { la_scal(i + 1, aii, AT(A, lda, 0, i)); break; }
    double s = 0;
    for (int j = i; j < n; j++) s += *AT(A, lda, i, j) * *AT(A, lda, i, j);
    *AT(A, lda, i, i) = s;
    la_scal(i, aii, AT(A, lda, 0, i));
    for (int j = i + 1; j < n; j++) la_axpy(i, *AT(A, lda, i, j), AT(A, lda, 0, j), AT(A, lda, 0, i));
  }
}

int la_chol2inv(const double *r, int ldr, int k, double *out, int *at) {

  for (int j = 0; j < k; j++) for (int i = 0; i < k; i++) *AT(out, k, i, j) = *AT(r, ldr, i, j);
  for (int i = 0; i < k; i++)
    if (*AT(out, k, i, i) == 0) {
      if (at) *at = i + 1;
      return LA_SINGULAR;
    }

  if (k <= NB) {
    trti2(out, k, k);
    lauu2(out, k, k);
  }
  else {
    for (int j = 0; j < k; j += NB) {
      int     jb = imin(NB, k - j);
      double *B  = AT(out, k, 0, j);     // j x jb, above the block.
      for (int c = 0; c < jb; c++) trmv_un(j, out, k, AT(B, k, 0, c));
      // B = -B T^-1, T the block: dtrsm('R', 'U', 'N').
      const double *T = AT(out, k, j, j);
      for (int c = 0; c < jb; c++) {
        double *b = AT(B, k, 0, c);
        for (int i = 0; i < j; i++) b[i] = -b[i];
        for (int l = 0; l < c; l++)
          if (*AT(T, k, l, c) != 0) la_axpy(j, -*AT(T, k, l, c), AT(B, k, 0, l), b);
        la_scal(j, 1 / *AT(T, k, c, c), b);
      }
      trti2(AT(out, k, j, j), k, jb);
    }
    for (int i = 0; i < k; i += NB) {
      int     ib = imin(NB, k - i), rest = k - i - ib;
      double *B  = AT(out, k, 0, i);     // i x ib
      // B = B T', T the block: dtrmm('R', 'U', 'T').
      const double *T = AT(out, k, i, i);
      for (int c = 0; c < ib; c++) {
        for (int j = 0; j < c; j++)
          if (*AT(T, k, j, c) != 0) la_axpy(i, *AT(T, k, j, c), AT(B, k, 0, c), AT(B, k, 0, j));
        la_scal(i, *AT(T, k, c, c), AT(B, k, 0, c));
      }
      lauu2(AT(out, k, i, i), k, ib);
      if (rest > 0) {
        gemm_nt(i, ib, rest, 1, AT(out, k, 0, i + ib), k, AT(out, k, i, i + ib), k, B, k, 0);
        gemm_nt(ib, ib, rest, 1, AT(out, k, i, i + ib), k, AT(out, k, i, i + ib), k, AT(out, k, i, i), k, 1);
      }
    }
  }

  for (int j = 0; j < k; j++) for (int i = j + 1; i < k; i++) *AT(out, k, i, j) = *AT(out, k, j, i);
  return LA_OK;
}


//======================================================
// solve(): dgesv, and dgecon for the condition number.
//======================================================
static void swap_rows (double *A, int lda, int cols, int from, int to, const int *piv) {
  for (int i = from; i < to; i++) {
    if (piv[i] == i) continue;
    for (int j = 0; j < cols; j++) {
      double t = *AT(A, lda, i, j);
      *AT(A, lda, i, j)      = *AT(A, lda, piv[i], j);
      *AT(A, lda, piv[i], j) = t;
    }
  }
}

// The LU of an m x n matrix; returns the first zero pivot (from 1) or 0.
static int getrf2 (double *A, int lda, int m, int n, int *piv) {

  if (m == 1) {
    piv[0] = 0;
    return A[0] == 0;
  }
  if (n == 1) {
    int i = la_imax(m, A);
    piv[0] = i;
    if (A[i] == 0) return 1;
    if (i) { double t = A[0]; A[0] = A[i]; A[i] = t; }
    if (fabs(A[0]) >= SAFE_MIN) la_scal(m - 1, 1 / A[0], A + 1);
    else for (int r = 1; r < m; r++) A[r] /= A[0];
    return 0;
  }

  int     n1 = imin(m, n) / 2, n2 = n - n1;
  double *R  = AT(A, lda, 0, n1);
  int     info = getrf2(A, lda, m, n1, piv);
  swap_rows(R, lda, n2, 0, n1, piv);
  trsm_left(0, 0, 1, n1, n2, A, lda, R, lda);
  gemm_nn(m - n1, n2, n1, -1, A + n1, lda, R, lda, R + n1, lda);
  int second = getrf2(R + n1, lda, m - n1, n2, piv + n1);
  if (!info && second) info = second + n1;
  for (int i = n1; i < imin(m, n); i++) piv[i] += n1;
  swap_rows(A, lda, n1, n1, imin(m, n), piv);
  return info;
}

static int getrf (double *A, int n, int *piv) {
  if (n <= NB) return getrf2(A, n, n, n, piv);
  int info = 0;
  for (int j = 0; j < n; j += NB) {
    int jb = imin(NB, n - j), rest = n - j - jb;
    int zero = getrf2(AT(A, n, j, j), n, n - j, jb, piv + j);
    if (!info && zero) info = zero + j;
    for (int i = j; i < j + jb; i++) piv[i] += j;
    swap_rows(A, n, j, j, j + jb, piv);
    if (rest > 0) {
      swap_rows(AT(A, n, 0, j + jb), n, rest, j, j + jb, piv);
      trsm_left(0, 0, 1, jb, rest, AT(A, n, j, j), n, AT(A, n, j, j + jb), n);
      gemm_nn(rest, rest, jb, -1, AT(A, n, j + jb, j), n, AT(A, n, j, j + jb), n,
              AT(A, n, j + jb, j + jb), n);
    }
  }
  return info;
}


// x = T^-1 x (or T'^-1 x) scaled by *scale so that it can't overflow:
// dlatrs. cnorm: the sums of the magnitudes off T's diagonal, by column,
// which may not be above 1e292 (rcond_1() sees to it, where dlatrs scales).
static void latrs (int upper, int trans, int unit, int n, const double *A,
                  double *x, double *scale, const double *cnorm) {

  const double small = SAFE_MIN / PREC, large = 1 / small;
  *scale = 1;

  double xmax = fabs(x[la_imax(n, x)]);
  int    down  = upper == !trans;        // From the last column to the first.
  int    first = down ? n - 1 : 0, step = down ? -1 : 1;

  // A bound on the growth of the solution's elements.
  double grow = 1 / (xmax > small ? xmax : small);
  if (unit) {
    if (grow > 1) grow = 1;
    for (int c = 0, j = first; c < n && grow > small; c++, j += step)
      grow = trans ? grow / (1 + cnorm[j]) : grow * (1 / (1 + cnorm[j]));
  }
  else {
    double bound = grow;
    int    c = 0;
    for (int j = first; c < n && grow > small; c++, j += step) {
      double t = fabs(*AT(A, n, j, j));
      if (!trans) {
        double b = (t < 1 ? t : 1) * grow;
        if (b < bound) bound = b;
        grow = t + cnorm[j] >= small ? grow * (t / (t + cnorm[j])) : 0;
      }
      else {
        double xj = 1 + cnorm[j];
        if (bound / xj < grow) grow = bound / xj;
        if (xj > t) bound *= t / xj;
      }
    }
    if (c == n) grow = trans && grow < bound ? grow : bound;
  }

  if (grow > small) {
    // dtrsv, whose sums are dtrsm's but for a transposed lower triangle:
    // from the last row up.
    if (upper || !trans) trsm_left(upper, trans, unit, n, 1, A, n, x, n);
    else for (int j = n - 1; j >= 0; j--) {
      const double *a = AT(A, n, 0, j);
      double        s = x[j];
      for (int i = n - 1; i > j; i--) s -= a[i] * x[i];
      x[j] = unit ? s : s / a[j];
    }
    return;
  }

  #define RESCALE(f) do { double f_ = (f); la_scal(n, f_, x); *scale *= f_; xmax *= f_; } while (0)

  if (xmax > large) {
    *scale = large / xmax;
    la_scal(n, *scale, x);
    xmax = large;
  }
  for (int c = 0, j = first; c < n; c++, j += step) {

    const double *a = AT(A, n, 0, j);
    int           m = upper ? j : n - j - 1;      // The rest of column j,
    const double *r = upper ? a : a + j + 1;      // and x's elements there.
    double       *y = upper ? x : x + j + 1;
    double        xj = fabs(x[j]), d = unit ? 1 : a[j], t = fabs(d), sum = 0;
    double        part = 1;
    int           divided = 0;

    if (trans) {
      double rec = 1 / (xmax > 1 ? xmax : 1);
      if (cnorm[j] > (large - xj) * rec) {
        rec *= 0.5;
        if (t > 1) {
          rec   = rec * t < 1 ? rec * t : 1;
          part /= d;
        }
        if (rec < 1) RESCALE(rec);
      }
      if (part == 1) sum = la_dot(m, r, y);
      else for (int i = 0; i < m; i++) sum += (r[i] * part) * y[i];
      if (part == 1) {
        x[j] -= sum;
        xj    = fabs(x[j]);
      }
      else {
        x[j]    = x[j] / d - sum;
        divided = 1;
      }
    }

    if (!unit && !divided) {
      if (t > small) {
        if (t < 1 && xj > t * large) RESCALE(1 / xj);
        x[j] /= d;
      }
      else if (t > 0) {
        if (xj > t * large) {
          double rec = (t * large) / xj;
          if (!trans && cnorm[j] > 1) rec /= cnorm[j];
          RESCALE(rec);
        }
        x[j] /= d;
      }
      else {
        for (int i = 0; i < n; i++) x[i] = 0;
        x[j]   = 1;
        *scale = 0;
        xmax   = 0;
      }
      xj = fabs(x[j]);
    }

    if (trans) {
      if (fabs(x[j]) > xmax) xmax = fabs(x[j]);
      continue;
    }

    // Make room for the subtraction.
    if (xj > 1) {
      double rec = 1 / xj;
      if (cnorm[j] > (large - xmax) * rec) {
        la_scal(n, rec * 0.5, x);
        *scale *= rec * 0.5;
      }
    }
    else if (xj * cnorm[j] > large - xmax) {
      la_scal(n, 0.5, x);
      *scale *= 0.5;
    }
    if (m > 0) {
      la_axpy(m, -x[j], r, y);
      xmax = fabs(y[la_imax(m, y)]);
    }
  }
  #undef RESCALE
}

// x = (LU)^-1 x (or its transpose): 0 if it would overflow.
static int lu_apply (const double *A, int n, int trans, double *x,
                     const double *norm_l, const double *norm_u) {
  double sl, su;
  if (trans) {
    latrs(1, 1, 0, n, A, x, &su, norm_u);
    latrs(0, 1, 1, n, A, x, &sl, norm_l);
  }
  else {
    latrs(0, 0, 1, n, A, x, &sl, norm_l);
    latrs(1, 0, 0, n, A, x, &su, norm_u);
  }
  double s = sl * su;
  if (s == 1) return 1;
  if (s < fabs(x[la_imax(n, x)]) * SAFE_MIN || s == 0) return 0;

  // x / s, in steps that don't overflow: drscl.
  double den = s, num = 1;
  for (;;) {
    double d1 = den * SAFE_MIN, n1 = num / (1 / SAFE_MIN);
    if (fabs(d1) > fabs(num) && num != 0) { la_scal(n, SAFE_MIN, x);     den = d1; }
    else if (fabs(n1) > fabs(den))        { la_scal(n, 1 / SAFE_MIN, x); num = n1; }
    else                                  { la_scal(n, num / den, x);    return 1; }
  }
}

// The reciprocal of the condition number in the 1-norm, estimated from the
// LU: dgecon, with Higham's estimator of the norm of an inverse (dlacn2).
// `work`: 3 n doubles; sgn: n.
static double rcond_1 (double *A, int n, double anorm, double *work, int *sgn) {

  if (n == 0) return 1;
  if (anorm == 0) return 0;
  if (!mi_isfinite(anorm)) return mi_isnan(anorm) ? anorm : 0;

  double *x = work, *norm_l = work + n, *norm_u = work + 2 * (size_t) n;
  for (int j = 0; j < n; j++) {
    double sl = 0, su = 0;
    const double *a = AT(A, n, 0, j);
    for (int i = 0; i < j; i++)     su += fabs(a[i]);
    for (int i = j + 1; i < n; i++) sl += fabs(a[i]);
    norm_l[j] = sl;
    norm_u[j] = su;
  }

  // A matrix near the largest double: the same number for U / 2^64.
  if (!(anorm < 1e290) || !(norm_u[la_imax(n, norm_u)] < 1e290)) {
    for (int j = 0; j < n; j++) {
      la_scal(j + 1, 1 / 18446744073709551616.0, AT(A, n, 0, j));
      norm_u[j] = 0;
      for (int i = 0; i < j; i++) norm_u[j] += fabs(*AT(A, n, i, j));
    }
    anorm /= 18446744073709551616.0;
  }

  #define SOLVE(trans) do { if (!lu_apply(A, n, trans, x, norm_l, norm_u)) return 0; } while (0)
  #define ASUM(s) do { s = 0; for (int i_ = 0; i_ < n; i_++) s += fabs(x[i_]); } while (0)

  double est;
  for (int i = 0; i < n; i++) x[i] = 1 / (double) n;
  SOLVE(0);
  if (n == 1) est = fabs(x[0]);
  else {
    ASUM(est);
    for (int i = 0; i < n; i++) x[i] = sgn[i] = x[i] >= 0 ? 1 : -1;
    SOLVE(1);
    int j = la_imax(n, x);
    for (int iter = 2; ; iter++) {
      for (int i = 0; i < n; i++) x[i] = 0;
      x[j] = 1;
      SOLVE(0);
      double old = est;
      ASUM(est);
      int same = 1;
      for (int i = 0; i < n && same; i++) same = (x[i] >= 0 ? 1 : -1) == sgn[i];
      if (same || est <= old) break;
      for (int i = 0; i < n; i++) x[i] = sgn[i] = x[i] >= 0 ? 1 : -1;
      SOLVE(1);
      int before = j;
      j = la_imax(n, x);
      if (x[before] == fabs(x[j]) || iter >= 5) break;
    }
    double alt = 1;
    for (int i = 0; i < n; i++) {
      x[i] = alt * (1 + (double) i / (double) (n - 1));
      alt  = -alt;
    }
    SOLVE(0);
    double t;
    ASUM(t);
    t = 2 * (t / (double) (3 * (double) n));
    if (t > est) est = t;
  }
  #undef SOLVE
  #undef ASUM
  return est != 0 ? (1 / est) / anorm : 0;
}


int la_solve(double *a, int n, double *b, int nrhs, double tol, double *rcond,
             double *work, int *iwork, int *at) {

  double anorm = 0;
  for (int j = 0; j < n; j++) {
    double s = 0;
    for (int i = 0; i < n; i++) s += fabs(*AT(a, n, i, j));
    if (anorm < s || mi_isnan(s)) anorm = s;
  }

  if (n == 0) return LA_OK;
  int info = getrf(a, n, iwork);
  if (info) {
    if (at)    *at    = info;
    if (rcond) *rcond = 0;
    return LA_SINGULAR;
  }
  swap_rows(b, n, nrhs, 0, n, iwork);
  trsm_left(0, 0, 1, n, nrhs, a, n, b, n);
  trsm_left(1, 0, 0, n, nrhs, a, n, b, n);

  if (tol > 0 || rcond) {
    double r = rcond_1(a, n, anorm, work, iwork + n);
    if (rcond) *rcond = r;
    if (r < tol) return LA_RCOND;
  }
  return LA_OK;
}


int la_inverse(const double *a, int n, double tol, double *inv, double *rcond, int *at) {
  double *A     = (double *) mi_alloc((size_t) n * n + 1, sizeof(double));
  double *work  = (double *) mi_alloc(4 * (size_t) n + 1, sizeof(double));
  int    *iwork = (int *)    mi_alloc(2 * (size_t) n + 1, sizeof(int));
  memcpy(A, a, (size_t) n * n * sizeof(double));
  memset(inv, 0, (size_t) n * n * sizeof(double));
  for (int i = 0; i < n; i++) *AT(inv, n, i, i) = 1;
  return la_solve(A, n, inv, n, tol, rcond, work, iwork, at);
}


//======================================================
// The eigenvalues of a symmetric matrix: dsyevr('N', 'A',
// 'L'), that is dsytrd('L') and dsterf.
//======================================================

// sqrt(x^2 + y^2): dlapy2.
static double lapy2 (double x, double y) {
  double a = fabs(x), b = fabs(y);
  double w = a > b ? a : b, z = a > b ? b : a;
  if (z == 0 || w > DBL_MAX) return w;
  return w * sqrt(1 + (z / w) * (z / w));
}

// The reflection that maps (*alpha, x) to (beta, 0), of n elements with
// *alpha: dlarfg. Returns tau; *alpha becomes beta and x the reflection's
// vector.
static double larfg (int n, double *alpha, double *x) {
  if (n <= 1) return 0;
  double xnorm = la_nrm2(n - 1, x);
  if (xnorm == 0) return 0;
  double beta = -copysign(lapy2(*alpha, xnorm), *alpha);
  const double safe = SAFE_MIN / EPS;
  int    k = 0;
  if (fabs(beta) < safe) {
    do {
      k++;
      la_scal(n - 1, 1 / safe, x);
      beta   *= 1 / safe;
      *alpha *= 1 / safe;
    } while (fabs(beta) < safe && k < 20);
    xnorm = la_nrm2(n - 1, x);
    beta  = -copysign(lapy2(*alpha, xnorm), *alpha);
  }
  double tau = (beta - *alpha) / beta;
  la_scal(n - 1, 1 / (*alpha - beta), x);
  for (int j = 0; j < k; j++) beta *= safe;
  *alpha = beta;
  return tau;
}

// y = s A x, A symmetric with its lower triangle given: dsymv.
static void symv (int n, double s, const double *A, int lda, const double *x, double *y) {
  for (int i = 0; i < n; i++) y[i] = 0;
  for (int j = 0; j < n; j++) {
    const double *a = AT(A, lda, 0, j);
    double t1 = s * x[j], t2 = 0;
    y[j] += t1 * a[j];
    for (int i = j + 1; i < n; i++) {
      y[i] += t1 * a[i];
      t2   += a[i] * x[i];
    }
    y[j] += s * t2;
  }
}

// y += s A x, A n x m; x's elements ldx apart. dgemv('N').
static void gemv_n (int n, int m, double s, const double *A, int lda, const double *x, int ldx, double *y) {
  for (int j = 0; j < m; j++) la_axpy(n, s * x[(size_t) ldx * j], AT(A, lda, 0, j), y);
}

// The unblocked reduction (dsytd2) of the trailing n x n matrix.
static void sytd2 (int n, double *A, int lda, double *d, double *e, double *w) {
  for (int i = 0; i < n - 1; i++) {
    int     m = n - i - 1;
    double *v = AT(A, lda, i + 1, i), *T = AT(A, lda, i + 1, i + 1);
    double  tau = larfg(m, v, v + 1);
    e[i] = v[0];
    if (tau != 0) {
      v[0] = 1;
      symv(m, tau, T, lda, v, w);
      la_axpy(m, -0.5 * tau * la_dot(m, w, v), v, w);
      for (int j = 0; j < m; j++) {
        if (v[j] == 0 && w[j] == 0) continue;
        double t1 = -w[j], t2 = -v[j];
        double *t = AT(T, lda, 0, j);
        for (int r = j; r < m; r++) t[r] = t[r] + v[r] * t1 + w[r] * t2;
      }
      v[0] = e[i];
    }
    d[i] = *AT(A, lda, i, i);
  }
  d[n - 1] = *AT(A, lda, n - 1, n - 1);
}

// dsyevr gives dsytrd room for 28 columns of W, not the 32 it asks for, so
// its blocks are of 28; the last 32 to 59 columns are done one by one.
#define NB_TRD 28
#define NX_TRD 32

// The reduction of the first nb columns of an n x n matrix, and the matrix
// W (n x nb) for the update of the rest: dlatrd('L').
static void latrd (int n, int nb, double *A, int lda, double *e, double *W, int ldw) {
  for (int i = 0; i < nb; i++) {
    double *c = AT(A, lda, i, i);
    gemv_n(n - i, i, -1, AT(A, lda, i, 0), lda, AT(W, ldw, i, 0), ldw, c);
    gemv_n(n - i, i, -1, AT(W, ldw, i, 0), ldw, AT(A, lda, i, 0), lda, c);
    if (i == n - 1) break;
    int     m = n - i - 1;
    double *v = c + 1, *w = AT(W, ldw, i + 1, i), *t = AT(W, ldw, 0, i);
    double  tau = larfg(m, v, v + 1);
    e[i] = v[0];
    v[0] = 1;
    symv(m, 1, AT(A, lda, i + 1, i + 1), lda, v, w);
    for (int j = 0; j < i; j++) t[j] = la_dot(m, AT(W, ldw, i + 1, j), v);
    gemv_n(m, i, -1, AT(A, lda, i + 1, 0), lda, t, 1, w);
    for (int j = 0; j < i; j++) t[j] = la_dot(m, AT(A, lda, i + 1, j), v);
    gemv_n(m, i, -1, AT(W, ldw, i + 1, 0), ldw, t, 1, w);
    la_scal(m, tau, w);
    la_axpy(m, -0.5 * tau * la_dot(m, w, v), v, w);
  }
}

static void sytrd (int n, double *A, double *d, double *e, double *W) {
  int i = 0;
  for (; i < n - NX_TRD; i += NB_TRD) {
    int     m = n - i, rest = m - NB_TRD;
    double *B = AT(A, n, i, i);
    latrd(m, NB_TRD, B, n, e + i, W, n);
    for (int j = 0; j < rest; j++) {                  // dsyr2k('L', 'N')
      double *c = AT(B, n, NB_TRD, NB_TRD + j);
      for (int l = 0; l < NB_TRD; l++) {
        const double *a = AT(B, n, NB_TRD, l), *b = AT(W, n, NB_TRD, l);
        if (a[j] == 0 && b[j] == 0) continue;
        double t1 = -b[j], t2 = -a[j];
        for (int r = j; r < rest; r++) c[r] = c[r] + a[r] * t1 + b[r] * t2;
      }
    }
    for (int j = i; j < i + NB_TRD; j++) {
      *AT(A, n, j + 1, j) = e[j];
      d[j] = *AT(A, n, j, j);
    }
  }
  sytd2(n - i, AT(A, n, i, i), n, d + i, e + i, W);
}


// x * to / from without overflow: dlascl('G').
static void lascl (int n, double from, double to, double *x) {
  double f = from, t = to;
  for (int done = 0; !done; ) {
    double f1 = f * SAFE_MIN, t1 = t / (1 / SAFE_MIN), mul;
    if (f1 == f)                         { mul = t / f; done = 1; }
    else if (t1 == t)                    { mul = t; done = 1; }
    else if (fabs(f1) > fabs(t) && t != 0) { mul = SAFE_MIN; f = f1; }
    else if (fabs(t1) > fabs(f))         { mul = 1 / SAFE_MIN; t = t1; }
    else {
      mul  = t / f;
      done = 1;
      if (mul == 1) return;
    }
    la_scal(n, mul, x);
  }
}

// The eigenvalues of [a b; b c]: dlae2. *r1 has the larger magnitude.
static void lae2 (double a, double b, double c, double *r1, double *r2) {
  double sm = a + c, adf = fabs(a - c), ab = fabs(b + b);
  double mx = fabs(a) > fabs(c) ? a : c, mn = fabs(a) > fabs(c) ? c : a, rt;
  if (adf > ab)      rt = adf * sqrt(1 + (ab / adf) * (ab / adf));
  else if (adf < ab) rt = ab * sqrt(1 + (adf / ab) * (adf / ab));
  else               rt = ab * sqrt(2);
  if (sm != 0) {
    *r1 = sm < 0 ? 0.5 * (sm - rt) : 0.5 * (sm + rt);
    *r2 = (mx / *r1) * mn - (b / *r1) * b;
  }
  else {
    *r1 = 0.5 * rt;
    *r2 = -0.5 * rt;
  }
}

static int by_value (const void *a, const void *b) {
  double x = *(const double *) a, y = *(const double *) b;
  return (x > y) - (x < y);
}

// The eigenvalues, increasing, of the tridiagonal matrix (d, e): dsterf,
// the Pal-Walker-Kahan variant of the QL or QR iteration, whichever goes
// from the smaller end. e's elements are squared as they are used.
static int sterf (int n, double *d, double *e) {

  if (n <= 1) return LA_OK;
  const double eps2 = EPS * EPS;
  const double hi = sqrt(1 / SAFE_MIN) / 3, lo = sqrt(SAFE_MIN) / eps2;
  int left = n * 30;

  for (int l1 = 0; l1 < n; ) {

    if (l1 > 0) e[l1 - 1] = 0;
    int m;
    for (m = l1; m < n - 1; m++)
      if (fabs(e[m]) <= (sqrt(fabs(d[m])) * sqrt(fabs(d[m + 1]))) * EPS) { e[m] = 0; break; }
    int l = l1, end = m;
    int from = l, len = end - l + 1;
    l1 = m + 1;
    if (len == 1) continue;

    double norm = fabs(d[end]), to = 0;
    for (int i = l; i < end; i++) {
      if (norm < fabs(d[i])) norm = fabs(d[i]);
      if (norm < fabs(e[i])) norm = fabs(e[i]);
    }
    if (norm == 0) continue;
    if (norm > hi) to = hi; else if (norm < lo) to = lo;
    if (to > 0) {
      lascl(len, norm, to, d + l);
      lascl(len - 1, norm, to, e + l);
    }
    for (int i = l; i < end; i++) e[i] *= e[i];

    int s = 1;                          // QL, from the first to the last;
    if (fabs(d[end]) < fabs(d[l])) {    // or QR, the other way.
      int t = l; l = end; end = t;
      s = -1;
    }
    #define E(i) e[s > 0 ? (i) : (i) - 1]   // Between i and i + s.

    while (s > 0 ? l <= end : l >= end) {
      for (m = l; m != end; m += s)
        if (fabs(E(m)) <= eps2 * fabs(d[m] * d[m + s])) break;
      if (m != end) E(m) = 0;
      double p = d[l];
      if (m == l) { l += s; continue; }
      if (m == l + s) {
        double r1, r2;
        lae2(d[l], sqrt(E(l)), d[l + s], &r1, &r2);
        d[l]     = r1;
        d[l + s] = r2;
        E(l)     = 0;
        l += 2 * s;
        continue;
      }
      if (left == 0) break;
      left--;
      double rte = sqrt(E(l));
      double sigma = (d[l + s] - p) / (2 * rte);
      sigma = p - rte / (sigma + copysign(lapy2(sigma, 1), sigma));
      double c = 1, sn = 0, gamma = d[m] - sigma;
      p = gamma * gamma;
      for (int i = m - s; ; i -= s) {
        double bb = E(i), r = p + bb;
        if (i != m - s) E(i + s) = sn * r;
        double oldc = c, oldg = gamma, alpha = d[i];
        c     = p / r;
        sn    = bb / r;
        gamma = c * (alpha - sigma) - sn * oldg;
        d[i + s] = oldg + (alpha - gamma);
        p = c != 0 ? (gamma * gamma) / c : oldc * bb;
        if (i == l) break;
      }
      E(l) = sn * p;
      d[l] = sigma + gamma;
    }
    #undef E
    if (to > 0) lascl(len, to, norm, d + from);
    if (left == 0) {
      for (int i = 0; i < n - 1; i++) if (e[i] != 0) return LA_NO_CONV;
      break;
    }
  }
  qsort(d, (size_t) n, sizeof(double), by_value);
  return LA_OK;
}


size_t la_eigenvalues_wlen(int n) { return (size_t) n * (NB_TRD + 1) + 1; }

int la_eigenvalues(double *a, int n, double *values, double *work) {

  if (n == 0) return LA_OK;
  if (n == 1) { values[0] = a[0]; return mi_isfinite(a[0]) ? LA_OK : LA_NOT_FINITE; }

  double top = 0;
  for (int j = 0; j < n; j++) {
    const double *c = AT(a, n, 0, j);
    for (int i = j; i < n; i++) {
      if (!mi_isfinite(c[i])) return LA_NOT_FINITE;
      if (fabs(c[i]) > top) top = fabs(c[i]);
    }
  }
  const double small = SAFE_MIN / PREC, rmin = sqrt(small);
  double rmax = sqrt(1 / small), alt = 1 / sqrt(sqrt(SAFE_MIN)), sigma = 0;
  if (alt < rmax) rmax = alt;
  if (top > 0 && top < rmin) sigma = rmin / top;
  else if (top > rmax)       sigma = rmax / top;
  if (sigma > 0) for (int j = 0; j < n; j++) la_scal(n - j, sigma, AT(a, n, j, j));

  double *e = work, *W = work + n;
  sytrd(n, a, values, e, W);
  int status = sterf(n, values, e);
  if (sigma > 0) la_scal(n, 1 / sigma, values);
  for (int i = 0, j = n - 1; i < j; i++, j--) { double t = values[i]; values[i] = values[j]; values[j] = t; }
  return status;
}
