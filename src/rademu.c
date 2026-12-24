// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit

/*
 * rademu(): radEmu's log fold differences and robust score tests (Clausen,
 * Teichman & Willis 2026).
 *
 * The algorithms are ported from radEmu 2.3.2.0 (CRAN; emuFit_micro.R,
 * emuFit_micro_penalized.R, emuFit_micro_discrete.R, get_augmentations.R,
 * micro_fisher.R, micro_wald.R, pseudohuber_median.R, fit_null.R,
 * macro_fisher_null.R, fit_null_symmetric.R, fit_null_discrete.R,
 * fit_null_discrete_micro_fs.R, get_score_stat.R, score_test.R), with the
 * same starts, steps, line searches and stopping rules, because its null
 * fits stop well short of full precision: the same path gives the same
 * statistics. The linear algebra is mieco's own. radEmu is distributed
 * under the MIT license:
 *
 *   Copyright (c) 2023 radEmu authors
 *
 *   Permission is hereby granted, free of charge, to any person obtaining a copy
 *   of this software and associated documentation files (the "Software"), to deal
 *   in the Software without restriction, including without limitation the rights
 *   to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 *   copies of the Software, and to permit persons to whom the Software is
 *   furnished to do so, subject to the following conditions:
 *
 *   The above copyright notice and this permission notice shall be included in all
 *   copies or substantial portions of the Software.
 *
 *   THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 *   IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 *   FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 *   AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 *   LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 *   OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 *   SOFTWARE.
 *
 * The model: E[Y_ij] = exp(z_i + x_i'b_j), n samples, J taxa, p design
 * columns, B = [b_1 .. b_J] identified by a constraint on each row k: its
 * pseudo-Huber smoothed median is 0.
 *
 * Two facts keep the work small:
 *
 * 1. Rows. Given its total, sample i's expected proportions depend only on
 *    x_i, so the likelihood, its derivatives and the information need only
 *    the sums over the samples that share a design row: G distinct rows,
 *    2 for two groups however many samples there are. (For a numeric
 *    covariate, G is about n.) Only the empirical covariance of the scores
 *    needs the samples, one sparse pass over the table.
 *
 * 2. The information. radEmu's pJ x pJ information matrix is the Schur
 *    complement of the arrow-shaped one of the equivalent Poisson model,
 *
 *      [ D   C ]   D: one p x p block X'M_jX per taxon,
 *      [ C'  T ]   T: a diagonal, one total per distinct row,
 *
 *    so a system with it is J small solves and one of size G, in S = T -
 *    C'D^-1 C. The scores' systems use conjugate gradients on S (two passes
 *    over the G x J table of means per step, and few steps); the penalty
 *    and the standard errors, which need all of its inverse, form S.
 *
 * The small systems are solved in the coordinates of an orthonormal basis
 * Q of the design's distinct rows (X = QR), so that a covariate far from 0
 * (a year) costs no accuracy. Where radEmu adds a ridge to the information,
 * which is not the same in other coordinates, they are solved as written.
 *
 * Each test is one task, on its own from the full fit, so results are
 * identical for any number of threads. exp() and log() are fixed_math.h's,
 * and a line search allows for rounding, so that the choices made on the
 * way (when to stop, which taxa to pair) are the same on every platform.
 */

#include "mieco.h"
#include "fixed_math.h" // fx_exp(), fx_log()

#if defined(__SSE2__)
#  include <emmintrin.h> // re_wsums()
#endif

#define RE_MAXP    64       // most design columns (rademu_fit() checks)
#define RE_NOISE   1e-13    // rounding allowed in a line search, relative
#define SW_NOISE   2e-16    // and in the sandwich's, over three taxa: its steps are
                            // not always downhill, and must not pass for rounding
#define RE_CHUNK   64       // taxa per pass of re_arrow()

#define ALG_LAGRANGE 0
#define ALG_DISCRETE 1
#define ALG_SANDWICH 2

// radEmu's control_fn() and emuFit() defaults for the null fits.
#define NULL_MAXIT     1000
#define NULL_INNER     25
#define NULL_TRIES     4
#define SW_INNER_TOL   0.01
#define SW_TOL_LIK     1e-5
#define SW_TOL_STAT    0.01
#define SW_WINDOW      5
#define DS_TOL         0.01
#define DS_RIDGE       1e-4
#define AL_INNER_TOL   1.0
#define AL_B_TOL       1e-3
#define AL_GAP_TOL     1e-5
#define ARMIJO         1e-4


// An orthonormal basis of some columns of the distinct rows: Q (q x G, by
// row) and the inverse of the triangular R (q x q, column-major).
typedef struct {
  int     q;
  int    *col;      // q: which design columns
  double *Q;        // q x G
  double *Ri;       // q x q
} basis_t;

typedef struct {
  int           n, J, p, G;
  const int    *grp;       // n: each sample's distinct row
  double       *X;         // p x G: the distinct rows
  basis_t       all;       // of every column
  basis_t      *but;       // p: of every column but k
  const int    *fpos, *fsam;
  const double *fval;
  int          *feat;      // J: the tables' feature
  double        d;         // the pseudo-Huber parameter
  double        max_abs, tol;
  int           max_iters, penalize;
  int           ref;       // radEmu's j_ref
  double       *T;         // n: the samples' totals
  double       *Tg;        // G: their sums
  double       *ng;        // G: samples per distinct row
  double       *Yg;        // G x J: the counts' sums

  // The table the fits read: the counts plus, for each sample i of row g,
  // the constant c0 or the penalty's P0_gj (1 + T_i V_gj) / 2.
  double        c0;
  int           aug;
  double       *P0, *V;    // G x J
  double       *YA;        // G x J: its sums by row
  double       *TA, *TAg;  // n, G: its totals
  double        ll_const;  // sum of TA_i log(TA_i) - TA_i

  int           nc;        // clusters, 0 for none
  const int    *clust;     // n
  int           aref;      // the taxon left out of the information
  int           ref2;      // the sandwich's stand-in when it tests j_ref
} re_t;



//======================================================
// Small dense systems: k x k, column-major.
//======================================================

// The Cholesky factor of A, in its lower triangle; 0 when a pivot is
// lost to rounding.
static int re_chol (double *A, int k) {
  for (int j = 0; j < k; j++) {
    double d0 = A[j + k * j], s = d0;
    for (int l = 0; l < j; l++) s -= A[j + k * l] * A[j + k * l];
    if (!(s > 1e-14 * d0) || !R_FINITE(s)) return 0;
    double r = sqrt(s);
    A[j + k * j] = r;
    for (int i = j + 1; i < k; i++) {
      double t = A[i + k * j];
      for (int l = 0; l < j; l++) t -= A[i + k * l] * A[j + k * l];
      A[i + k * j] = t / r;
    }
  }
  return 1;
}

static void re_solve (const double *L, int k, double *b) {
  for (int i = 0; i < k; i++) {
    double t = b[i];
    for (int l = 0; l < i; l++) t -= L[i + k * l] * b[l];
    b[i] = t / L[i + k * i];
  }
  for (int i = k - 1; i >= 0; i--) {
    double t = b[i];
    for (int l = i + 1; l < k; l++) t -= L[l + k * i] * b[l];
    b[i] = t / L[i + k * i];
  }
}

// The Cholesky factor of a taxon's block A of the information, to L. A
// block without an inverse (a taxon whose means vanish in some rows, its
// coefficients running off to infinity without the penalty) gets a ridge
// too small to matter for the other taxa, and returns 0: there is nothing
// to say about the taxon itself.
static int re_factor (const double *A, int k, double *L) {
  double top = 0, add = 0;
  for (int i = 0; i < k; i++) if (A[i + k * i] > top) top = A[i + k * i];
  for (int it = 0; ; it++) {
    memcpy(L, A, (size_t) k * k * sizeof(double));
    for (int i = 0; i < k; i++) L[i + k * i] += add;
    if (re_chol(L, k)) return it == 0;
    add = it == 0 ? (top > 1e-290 ? 1e-10 * top : 1) : 10 * add;
  }
}

static inline double dot_p (const double *a, const double *b, int p) {
  double s = 0;
  for (int k = 0; k < p; k++) s += a[k] * b[k];
  return s;
}

// A = sum over the rows of w_g q_g q_g', the lower triangle and the rest.
static void re_gram (const double *Q, int q, int G, const double *w, double *A) {
  for (int k = 0; k < q * q; k++) A[k] = 0;
  for (int g = 0; g < G; g++) {
    const double *x = Q + (size_t) q * g;
    for (int j = 0; j < q; j++) {
      double t = w[g] * x[j];
      for (int i = j; i < q; i++) A[i + q * j] += t * x[i];
    }
  }
  for (int j = 0; j < q; j++) for (int i = 0; i < j; i++) A[i + q * j] = A[j + q * i];
}

// x = Ri u: from the basis's coordinates to the design's.
static void re_back (const basis_t *b, const double *u, double *x) {
  int q = b->q;
  for (int i = 0; i < q; i++) {
    double s = 0;
    for (int j = i; j < q; j++) s += b->Ri[i + q * j] * u[j];
    x[i] = s;
  }
}


// Gram-Schmidt, twice over, on the columns of X (p x G, by row) but `drop`.
// The design has full rank, which R checks.
static void re_basis (const re_t *c, int drop, basis_t *b) {
  int p = c->p, G = c->G, q = 0;
  b->col = (int *) R_alloc((size_t) p, sizeof(int));
  for (int k = 0; k < p; k++) if (k != drop) b->col[q++] = k;
  b->q  = q;
  b->Q  = (double *) R_alloc((size_t) q * G, sizeof(double));
  b->Ri = (double *) R_alloc((size_t) q * q, sizeof(double));
  double *Q = b->Q, *Ri = b->Ri;
  double *R = (double *) R_alloc((size_t) q * q, sizeof(double));
  for (int k = 0; k < q * q; k++) R[k] = Ri[k] = 0;
  for (int g = 0; g < G; g++) for (int j = 0; j < q; j++) Q[j + (size_t) q * g] = c->X[b->col[j] + (size_t) p * g];
  for (int j = 0; j < q; j++) {
    for (int pass = 0; pass < 2; pass++)
      for (int l = 0; l < j; l++) {
        double s = 0;
        for (int g = 0; g < G; g++) s += Q[l + (size_t) q * g] * Q[j + (size_t) q * g];
        for (int g = 0; g < G; g++) Q[j + (size_t) q * g] -= s * Q[l + (size_t) q * g];
        R[l + q * j] += s;
      }
    double s = 0;
    for (int g = 0; g < G; g++) s += Q[j + (size_t) q * g] * Q[j + (size_t) q * g];
    s = sqrt(s);
    R[j + q * j] = s;
    for (int g = 0; g < G; g++) Q[j + (size_t) q * g] /= s;
  }
  for (int j = 0; j < q; j++) {
    Ri[j + q * j] = 1 / R[j + q * j];
    for (int i = j - 1; i >= 0; i--) {
      double s = 0;
      for (int l = i + 1; l <= j; l++) s += R[i + q * l] * Ri[l + q * j];
      Ri[i + q * j] = -s / R[i + q * i];
    }
  }
}



//======================================================
// The constraint: the pseudo-Huber smoothed median of x,
// leaving out element `skip` (-1: none), the minimiser y
// of the sum of d^2 (sqrt(1 + ((x_j - y) / d)^2) - 1).
// radEmu iterates weighted means until y moves by less
// than 1e-8; Newton's method, bracketed, gets the same y
// to full precision in a few passes. y0: a guess. s3: the
// sum of w^3, w_j = (1 + ((x_j - y) / d)^2)^-1/2, of which
// w_j^3 / s3 is y's derivative by x_j.
//======================================================
static double re_center (const double *x, int J, int skip, double d, double y0, double *s3) {

  double lo = R_PosInf, hi = R_NegInf;
  for (int j = 0; j < J; j++) {
    if (j == skip) continue;
    if (x[j] < lo) lo = x[j];
    if (x[j] > hi) hi = x[j];
  }
  double y = y0 > lo && y0 < hi ? y0 : lo + (hi - lo) / 2;
  int    m = skip < 0 ? J : skip;  // two runs, around the element left out

  for (int it = 0; it < 200; it++) {
    double f = 0, h = 0;
    for (int j = 0; j < m; j++) {
      double r = (x[j] - y) / d, w = 1 / sqrt(1 + r * r);
      f += r * w;
      h += w * w * w;
    }
    for (int j = m + 1; j < J; j++) {
      double r = (x[j] - y) / d, w = 1 / sqrt(1 + r * r);
      f += r * w;
      h += w * w * w;
    }
    *s3 = h;
    if (f > 0) lo = y; else hi = y;
    double y1 = y + d * f / h;
    if (!(y1 >= lo && y1 <= hi)) y1 = lo + (hi - lo) / 2;
    double step = fabs(y1 - y);
    y = y1;
    if (step <= 1e-9 * d || step <= 4e-16 * fabs(y)) break;
  }
  return y;
}

// The k-th smallest (0-based) of x (m values, reordered).
static double re_select (double *x, int m, int k) {
  int lo = 0, hi = m - 1;
  while (lo < hi) {
    double v = x[lo + (hi - lo) / 2];
    int i = lo, j = hi;
    while (i <= j) {
      while (x[i] < v) i++;
      while (x[j] > v) j--;
      if (i <= j) { double t = x[i]; x[i] = x[j]; x[j] = t; i++; j--; }
    }
    if      (k <= j) hi = j;
    else if (k >= i) lo = i;
    else break;
  }
  return x[k];
}

// The sums of w and of w x over x (m values), w = (1 + ((x - y) / d)^2)^-1/2
// and di = 1 / d: nearly all of the constraint sandwich's work. In two
// halves (the even and the odd elements), whether or not the processor
// does two at a time, so that the sums are the same.
static void re_wsums (const double *x, int m, double y, double di, double *sw, double *sx) {
  double w0 = 0, w1 = 0, x0 = 0, x1 = 0;
  int    i  = 0;
  #if defined(__SSE2__)
    __m128d vw = _mm_setzero_pd(), vx = vw, one = _mm_set1_pd(1), vy = _mm_set1_pd(y), vd = _mm_set1_pd(di);
    for (; i + 1 < m; i += 2) {
      __m128d v = _mm_loadu_pd(x + i);
      __m128d r = _mm_mul_pd(_mm_sub_pd(v, vy), vd);
      __m128d w = _mm_div_pd(one, _mm_sqrt_pd(_mm_add_pd(one, _mm_mul_pd(r, r))));
      vw = _mm_add_pd(vw, w);
      vx = _mm_add_pd(vx, _mm_mul_pd(w, v));
    }
    double h[2];
    _mm_storeu_pd(h, vw); w0 = h[0]; w1 = h[1];
    _mm_storeu_pd(h, vx); x0 = h[0]; x1 = h[1];
  #else
    for (; i + 1 < m; i += 2) {
      double r0 = (x[i] - y) * di, r1 = (x[i + 1] - y) * di;
      double a0 = 1 / sqrt(1 + r0 * r0), a1 = 1 / sqrt(1 + r1 * r1);
      w0 += a0;
      w1 += a1;
      x0 += a0 * x[i];
      x1 += a1 * x[i + 1];
    }
  #endif
  if (i < m) {
    double r = (x[i] - y) * di, a = 1 / sqrt(1 + r * r);
    w0 += a;
    x0 += a * x[i];
  }
  *sw = w0 + w1;
  *sx = x0 + x1;
}

// The same by radEmu's own iteration (pseudohuber_median()): from the
// median, weighted means until one moves by less than 1e-8, which is
// within about 1e-8 of the minimiser. The constraint sandwich needs that
// value, not the exact one: its line searches amplify the difference, to
// up to 1% of a statistic. buf: J.
static double re_center_ref (const double *x, int J, int skip, double d, double *buf) {
  int m = 0;
  for (int j = 0; j < J; j++) if (j != skip) buf[m++] = x[j];
  double y = re_select(buf, m, m / 2), di = 1 / d;
  if (m % 2 == 0) {
    double y1 = R_NegInf;  // the largest of the lower half
    for (int i = 0; i < m / 2; i++) if (buf[i] > y1) y1 = buf[i];
    y = (y + y1) / 2;
  }
  for (;;) {  // # nocov: gcov counts no run of the loop's own line
    double sw, sx, y0 = y;
    re_wsums(buf, m, y, di, &sw, &sx);
    y = sx / sw;
    if (!(fabs(y - y0) >= 1e-8)) return y;
  }
}

static inline double re_w3 (double x, double y, double d) {
  double r = (x - y) / d, w = 1 / sqrt(1 + r * r);
  return w * w * w;
}

// Shifts each row of B (p x J) so that its constraint holds.
static void re_recenter (const re_t *c, double *B, double *row) {
  int p = c->p, J = c->J;
  double s3;
  for (int k = 0; k < p; k++) {
    for (int j = 0; j < J; j++) row[j] = B[k + (size_t) p * j];
    double y = re_center(row, J, -1, c->d, 0, &s3);
    for (int j = 0; j < J; j++) B[k + (size_t) p * j] = row[j] - y;
  }
}

static void re_to_ref (const re_t *c, double *B, int ref) {
  int p = c->p;
  double b0[RE_MAXP];
  for (int k = 0; k < p; k++) b0[k] = B[k + (size_t) p * ref];
  for (int j = 0; j < c->J; j++) for (int k = 0; k < p; k++) B[k + (size_t) p * j] -= b0[k];
}



//======================================================
// The table the fits read (re_t's comment): its sums and
// totals, from c0 or from P0 and V.
//======================================================
static void re_set_table (re_t *c) {
  int G = c->G, J = c->J;
  double *half = (double *) R_alloc((size_t) G, sizeof(double));
  for (int g = 0; g < G; g++) { half[g] = 0; c->TAg[g] = 0; }
  for (int j = 0; j < J; j++)
    for (int g = 0; g < G; g++) {
      size_t e = g + (size_t) G * j;
      double a = c->ng[g] * c->c0;
      if (c->aug) {
        a        = c->P0[e] * (c->ng[g] + c->Tg[g] * c->V[e]) / 2;
        half[g] += c->P0[e] * c->V[e] / 2;
      }
      c->YA[e] = c->Yg[e] + a;
    }
  c->ll_const = 0;
  for (int i = 0; i < c->n; i++) {
    int g = c->grp[i];
    c->TA[i] = c->T[i] + (c->aug ? 0.5 + c->T[i] * half[g] : J * c->c0);
    c->TAg[g] += c->TA[i];
    c->ll_const += c->TA[i] * fx_log(c->TA[i]) - c->TA[i];
  }
}

// The value the table adds to sample i's count of taxon j.
static inline double re_added (const re_t *c, int i, int j) {
  size_t e = c->grp[i] + (size_t) c->G * j;
  return c->aug ? c->P0[e] * (1 + c->T[i] * c->V[e]) / 2 : c->c0;
}


// The fitted means' sums by row, mu (G x J), and lse: the log of the sum
// of exp(x_g'b_j) over taxa. (Sample i's z_i is log(TA_i) - lse_g.)
static void re_means (const re_t *c, const double *B, double *mu, double *lse) {
  int G = c->G, J = c->J, p = c->p;
  for (int g = 0; g < G; g++) lse[g] = R_NegInf;
  for (int j = 0; j < J; j++)
    for (int g = 0; g < G; g++) {
      double e = dot_p(c->X + (size_t) p * g, B + (size_t) p * j, p);
      mu[g + (size_t) G * j] = e;
      if (e > lse[g]) lse[g] = e;
    }
  double *top = lse + G, *sum = top + G;
  for (int g = 0; g < G; g++) { top[g] = lse[g]; sum[g] = 0; }
  for (int j = 0; j < J; j++)
    for (int g = 0; g < G; g++) {
      double v = fx_exp(mu[g + (size_t) G * j] - top[g]);
      mu[g + (size_t) G * j] = v;
      sum[g] += v;
    }
  for (int g = 0; g < G; g++) { lse[g] = top[g] + fx_log(sum[g]); sum[g] = c->TAg[g] / sum[g]; }
  for (int j = 0; j < J; j++) for (int g = 0; g < G; g++) mu[g + (size_t) G * j] *= sum[g];
}

// The Poisson log-likelihood (radEmu's, without log(Y!)).
static double re_loglik (const re_t *c, const double *B, const double *lse) {
  double s = c->ll_const;
  for (int j = 0; j < c->J; j++) {
    const double *ya = c->YA + (size_t) c->G * j, *b = B + (size_t) c->p * j;
    for (int g = 0; g < c->G; g++) s += ya[g] * dot_p(c->X + (size_t) c->p * g, b, c->p);
  }
  for (int g = 0; g < c->G; g++) s -= c->TAg[g] * lse[g];
  return s;
}



//======================================================
// All of the information's inverse: the Cholesky factors
// L_j of Q'M_jQ (`ok`: see re_factor()) and the
// inverse Si of S (G x G), taxon `aref` left out. The sums
// run in a fixed order: by chunks of taxa, each row of S
// to one thread.
//======================================================
typedef struct {
  const re_t   *c;
  const double *mu;
  double       *L, *S, *W, *hd;
  int          *ok;
  int           j0, j1, col;
} arrow_t;

static arrow_t AR;

static void *ar_factor (void *arg) {
  int t = ((worker_t *) arg)->i, nt = ((worker_t *) arg)->n;
  const re_t *c = AR.c;
  int G = c->G, p = c->p;
  for (int j = AR.j0 + t; j < AR.j1; j += nt) {
    double *Lj = AR.L + (size_t) p * p * j, e[RE_MAXP], A[RE_MAXP * RE_MAXP];
    const double *mu = AR.mu + (size_t) G * j;
    re_gram(c->all.Q, p, G, mu, A);
    AR.ok[j] = re_factor(A, p, Lj);
    int o = (j - AR.j0) * p, w = RE_CHUNK * p;
    double *hd = AR.hd + (size_t) G * (j - AR.j0);
    for (int g = 0; g < G; g++) {
      double *wg = AR.W + (size_t) w * g + o, h = 0;
      if (j == c->aref) {
        for (int k = 0; k < p; k++) wg[k] = 0;
        hd[g] = mu[g];
        continue;
      }
      // W = mu L^-1 q, and mu (1 - the leverage).
      const double *q = c->all.Q + (size_t) p * g;
      for (int i = 0; i < p; i++) {
        double s = q[i];
        for (int l = 0; l < i; l++) s -= Lj[i + p * l] * e[l];
        e[i] = s / Lj[i + p * i];
        h   += e[i] * e[i];
        wg[i] = mu[g] * e[i];
      }
      h = mu[g] * h;
      hd[g] = h < 1 ? mu[g] * (1 - h) : 0;
    }
  }
  return NULL;
}

static void *ar_sum (void *arg) {
  int t = ((worker_t *) arg)->i, nt = ((worker_t *) arg)->n;
  int G = AR.c->G, w = RE_CHUNK * AR.c->p, m = (AR.j1 - AR.j0) * AR.c->p;
  for (int g = t; g < G; g += nt) {
    double *Sg = AR.S + (size_t) G * g;
    const double *a = AR.W + (size_t) w * g;
    for (int h = 0; h < g; h++) Sg[h] -= dot_p(a, AR.W + (size_t) w * h, m);
    for (int j = 0; j < AR.j1 - AR.j0; j++) Sg[g] += AR.hd[g + (size_t) G * j];
  }
  return NULL;
}

// Row col of the factor, then of its inverse: S holds row g in S[G g ..].
static void *ar_chol (void *arg) {
  int t = ((worker_t *) arg)->i, nt = ((worker_t *) arg)->n;
  int G = AR.c->G, k = AR.col;
  const double *Sk = AR.S + (size_t) G * k;
  for (int g = k + 1 + t; g < G; g += nt) {
    double *Sg = AR.S + (size_t) G * g;
    Sg[k] = (Sg[k] - dot_p(Sg, Sk, k)) / Sk[k];
  }
  return NULL;
}

static void *ar_invert (void *arg) {
  int t = ((worker_t *) arg)->i, nt = ((worker_t *) arg)->n;
  int G = AR.c->G;
  double *x = AR.W + (size_t) G * t;
  // Column g of the inverse, from S x = e_g; written above the diagonal,
  // which the factor does not use, and to hd for the diagonal.
  for (int g = t; g < G; g += nt) {
    for (int i = 0; i < g; i++) x[i] = 0;
    for (int i = g; i < G; i++) {
      const double *Li = AR.S + (size_t) G * i;
      x[i] = ((i == g) - dot_p(Li + g, x + g, i - g)) / Li[i];
    }
    for (int i = G - 1; i >= g; i--) {
      double s = x[i];
      for (int l = i + 1; l < G; l++) s -= AR.S[i + (size_t) G * l] * x[l];
      x[i] = s / AR.S[i + (size_t) G * i];
    }
    AR.hd[g] = x[g];
    for (int i = g + 1; i < G; i++) AR.S[i + (size_t) G * g] = x[i];
  }
  return NULL;
}

static int re_arrow (
    const re_t *c, const double *mu, double *L, int *ok, double *Si, int n_thr ) {

  int G = c->G, J = c->J, p = c->p;
  size_t w = (size_t) RE_CHUNK * p > (size_t) n_thr ? (size_t) RE_CHUNK * p : (size_t) n_thr;
  const void *vmax = vmaxget();
  AR.c  = c;
  AR.mu = mu;
  AR.L  = L;
  AR.ok = ok;
  AR.S  = Si;
  AR.W  = (double *) R_alloc(w * G, sizeof(double));
  AR.hd = (double *) R_alloc((size_t) RE_CHUNK * G, sizeof(double));
  for (size_t e = 0; e < (size_t) G * G; e++) Si[e] = 0;
  for (int j0 = 0; j0 < J; j0 += RE_CHUNK) {
    AR.j0 = j0;
    AR.j1 = j0 + RE_CHUNK < J ? j0 + RE_CHUNK : J;
    double m = AR.j1 - j0;
    run_parallel(ar_factor, threads_for(n_thr, m * G * p * p, 1e6), 100);
    run_parallel(ar_sum, threads_for(n_thr, m * G * G * p / 2, 1e6), G < 100 ? 100 : G);
  }
  int good = 1;
  for (int k = 0; k < G; k++) {
    double *Sk = Si + (size_t) G * k, s = Sk[k] - dot_p(Sk, Sk, k);
    if (!(s > 0) || !R_FINITE(s)) { good = 0; break; }  // # nocov: S has the means of `aref` on its diagonal
    Sk[k] = sqrt(s);
    AR.col = k;
    run_parallel(ar_chol, threads_for(n_thr, (double) (G - k) * k, 1e6), 100);
  }
  if (good) {
    run_parallel(ar_invert, threads_for(n_thr, (double) G * G * G / 2, 1e6), G < 100 ? 100 : G);
    for (int g = 0; g < G; g++) {
      Si[g + (size_t) G * g] = AR.hd[g];
      for (int h = 0; h < g; h++) Si[h + (size_t) G * g] = Si[g + (size_t) G * h];
    }
  }
  vmaxset(vmax);
  return good;
}


// The taxon to leave out of the information: any does, in exact
// arithmetic; the one that is most abundant where it is rarest keeps S
// furthest from singular.
static int re_pick_aref (const re_t *c, const double *mu) {
  int best = 0;
  double top = -1;
  for (int j = 0; j < c->J; j++) {
    double lo = R_PosInf;
    for (int g = 0; g < c->G; g++) {
      double v = mu[g + (size_t) c->G * j] / c->TAg[g];
      if (v < lo) lo = v;
    }
    if (lo > top) { top = lo; best = j; }
  }
  return best;
}



//======================================================
// The penalty: Firth's bias reduction as data to add,
// half of each cell's leverage in the equivalent Poisson
// model (Kosmidis & Firth 2011), at the coefficients B.
// Sets c's table. The leverage's part from the sample's
// own total is 1 / T_i, and the rest V_gj is its row's.
//======================================================
typedef struct {
  re_t         *c;
  const double *mu, *L, *Si;
  double       *u;       // per thread: G x p
} firth_t;

static firth_t FI;

static void *fi_worker (void *arg) {
  int t = ((worker_t *) arg)->i, nt = ((worker_t *) arg)->n;
  re_t *c = FI.c;
  int G = c->G, p = c->p;
  double *u = FI.u + (size_t) G * p * t, K[RE_MAXP], a[RE_MAXP];
  const double *Q = c->all.Q;

  for (int j = t; j < c->J; j += nt) {
    const double *mu = FI.mu + (size_t) G * j, *L = FI.L + (size_t) p * p * j;
    double *V = c->V + (size_t) G * j, *P0 = c->P0 + (size_t) G * j;
    for (int g = 0; g < G; g++) P0[g] = mu[g] / c->Tg[g];
    if (j == c->aref) {
      for (int g = 0; g < G; g++) V[g] = FI.Si[g + (size_t) G * g] - 1 / c->Tg[g];
      continue;
    }
    // u = Si M_j Q, then for each row the variance of its linear
    // predictor: q'D^-1 q + (e - MQa)' Si (e - MQa), a = D^-1 q.
    for (int g = 0; g < G; g++) {
      const double *s = FI.Si + (size_t) G * g;
      double *ug = u + (size_t) p * g;
      for (int k = 0; k < p; k++) ug[k] = 0;
      for (int h = 0; h < G; h++) {
        double m = s[h] * mu[h];
        for (int k = 0; k < p; k++) ug[k] += m * Q[k + (size_t) p * h];
      }
    }
    for (int g = 0; g < G; g++) {
      const double *q = Q + (size_t) p * g, *ug = u + (size_t) p * g;
      for (int k = 0; k < p; k++) a[k] = q[k];
      re_solve(L, p, a);
      double v = dot_p(q, a, p) + FI.Si[g + (size_t) G * g] - 2 * dot_p(ug, a, p);
      for (int k = 0; k < p; k++) K[k] = 0;
      for (int h = 0; h < G; h++) {
        double m = mu[h] * dot_p(Q + (size_t) p * h, a, p);
        for (int k = 0; k < p; k++) K[k] += m * u[k + (size_t) p * h];
      }
      V[g] = v + dot_p(K, a, p) - 1 / c->Tg[g];
    }
  }
  return NULL;
}

static int re_firth (re_t *c, const double *B, double *mu, double *lse, double *L, int *ok, double *Si, int n_thr) {
  int G = c->G, p = c->p, J = c->J;
  // The information's means are of the counts' own totals.
  double *TAg = c->TAg;
  c->TAg = c->Tg;
  re_means(c, B, mu, lse);
  c->aref = re_pick_aref(c, mu);
  c->TAg = TAg;
  if (!re_arrow(c, mu, L, ok, Si, n_thr)) return 0;
  int nt = threads_for(n_thr, (double) J * G * G * p * 2, 1e6);
  const void *vmax = vmaxget();
  FI.c = c; FI.mu = mu; FI.L = L; FI.Si = Si;
  FI.u = (double *) R_alloc((size_t) nt * G * p, sizeof(double));
  run_parallel(fi_worker, nt, J < 100 ? 100 : J);
  c->aug = 1;
  re_set_table(c);
  vmaxset(vmax);
  return 1;
}



//======================================================
// The full fit by maximum likelihood (emuFit_micro):
// cycles of a Poisson regression that shifts every taxon
// but the reference together, and of one Fisher step for
// each taxon, the samples' effects z held.
//======================================================
typedef struct {
  const re_t   *c;
  double       *B;
  const double *logE;    // G: the log of the sum of exp(z_i)
  double       *work;    // per thread: 3 G
} micro_t;

static micro_t MI;

static void *mi_worker (void *arg) {
  int t = ((worker_t *) arg)->i, nt = ((worker_t *) arg)->n;
  const re_t *c = MI.c;
  int G = c->G, p = c->p;
  double *eta = MI.work + (size_t) 3 * G * t, *mu = eta + G, *de = mu + G;
  double A[RE_MAXP * RE_MAXP], L[RE_MAXP * RE_MAXP], r[RE_MAXP], u[RE_MAXP], x[RE_MAXP];

  for (int j = t; j < c->J; j += nt) {
    if (j == c->ref) continue;
    double *b = MI.B + (size_t) p * j;
    const double *ya = c->YA + (size_t) G * j;
    for (int k = 0; k < p; k++) r[k] = 0;
    for (int g = 0; g < G; g++) {
      eta[g] = dot_p(c->X + (size_t) p * g, b, p) + MI.logE[g];
      mu[g]  = fx_exp(eta[g]);
      const double *q = c->all.Q + (size_t) p * g;
      for (int k = 0; k < p; k++) r[k] += q[k] * (ya[g] - mu[g]);
    }
    re_gram(c->all.Q, p, G, mu, A);

    // Where the information is singular (a taxon without counts in some
    // group, unpenalized), more and more of its mean diagonal is added.
    double avg = 0, reg = 0;
    for (int k = 0; k < p; k++) avg += A[k + p * k] * A[k + p * k];
    avg = sqrt(avg / p);
    for (;;) {
      memcpy(L, A, (size_t) p * p * sizeof(double));
      for (int k = 0; k < p; k++) L[k + p * k] += reg * avg;
      if (re_chol(L, p) || reg > 1e10) break;
      reg = reg == 0 ? 0.01 : 10 * reg;
    }
    if (reg > 1e10) continue;  // every mean is 0
    memcpy(u, r, (size_t) p * sizeof(double));
    re_solve(L, p, u);
    double slope = dot_p(r, u, p), step = 1;
    for (int g = 0; g < G; g++) de[g] = dot_p(c->all.Q + (size_t) p * g, u, p);

    for (int h = 0; h < 60; h++, step /= 2) {
      double s = 0, a = 0;
      for (int g = 0; g < G; g++) {
        double m = fx_exp(eta[g] + step * de[g]), y = ya[g] * step * de[g];
        s += (m - mu[g]) - y;
        a += m + mu[g] + fabs(y);
      }
      if (R_FINITE(s) && s <= -ARMIJO * step * slope + RE_NOISE * a) break;
    }
    re_back(&c->all, u, x);
    for (int k = 0; k < p; k++) b[k] += step * x[k];
  }
  return NULL;
}


// glm(y ~ X - 1, poisson, offset = off, maxit = 3): y the samples' totals
// but for the reference's, and off the logs of what the model gives them.
static int re_shift (const re_t *c, const double *y, const double *off, double *w, double *eps) {
  int p = c->p, n = c->n, G = c->G;
  double A[RE_MAXP * RE_MAXP], r[RE_MAXP];
  double *ws = w, *wr = w + G, *mu = wr + G, *eta = mu + n, dev0 = 0;

  for (int i = 0; i < n; i++) {
    mu[i]  = y[i] + 0.1;
    eta[i] = fx_log(mu[i]) - off[i];
    dev0  += (y[i] > 0 ? y[i] * fx_log(y[i] / mu[i]) : 0) - (y[i] - mu[i]);
  }
  for (int it = 0; it < 3; it++) {
    for (int g = 0; g < G; g++) ws[g] = wr[g] = 0;
    for (int i = 0; i < n; i++) {
      ws[c->grp[i]] += mu[i];
      wr[c->grp[i]] += mu[i] * eta[i] + (y[i] - mu[i]);
    }
    re_gram(c->all.Q, p, G, ws, A);
    for (int k = 0; k < p; k++) r[k] = 0;
    for (int g = 0; g < G; g++) for (int k = 0; k < p; k++) r[k] += c->all.Q[k + (size_t) p * g] * wr[g];
    if (!re_chol(A, p)) return 0;
    re_solve(A, p, r);
    double dev = 0;
    for (int i = 0; i < n; i++) {
      eta[i] = dot_p(c->all.Q + (size_t) p * c->grp[i], r, p);
      mu[i]  = fx_exp(eta[i] + off[i]);
      dev   += (y[i] > 0 ? y[i] * fx_log(y[i] / mu[i]) : 0) - (y[i] - mu[i]);
    }
    dev *= 2;
    if (it == 0) dev0 *= 2;
    if (fabs(dev - dev0) / (fabs(dev) + 0.1) < 1e-8) break;
    dev0 = dev;
  }
  re_back(&c->all, r, eps);
  for (int k = 0; k < p; k++) if (!R_FINITE(eps[k])) return 0;
  return 1;
}


// Whether the cycles stopped before max_iters; -1 when the shift failed.
static int re_micro (const re_t *c, double *B, int max_iters, double *mu, double *lse, int n_thr) {

  int n = c->n, J = c->J, p = c->p, G = c->G, ref = c->ref, done = 0;
  const void *vmax = vmaxget();
  double *y     = (double *) R_alloc((size_t) n, sizeof(double));
  double *off   = (double *) R_alloc((size_t) n, sizeof(double));
  double *w     = (double *) R_alloc(2 * ((size_t) G + n), sizeof(double));
  double *logE  = (double *) R_alloc((size_t) G, sizeof(double));
  double *old   = (double *) R_alloc((size_t) p * J, sizeof(double));
  double *row   = (double *) R_alloc((size_t) J, sizeof(double));
  double eps[RE_MAXP];
  int nt = threads_for(n_thr, (double) J * G * (p * p + 20), 1e5);
  MI.c = c; MI.B = B; MI.logE = logE;
  MI.work = (double *) R_alloc((size_t) 3 * G * nt, sizeof(double));

  for (int i = 0; i < n; i++) y[i] = c->TA[i] - re_added(c, i, ref);
  int f = c->feat[ref];
  for (int e = c->fpos[f]; e < c->fpos[f + 1]; e++) y[c->fsam[e]] -= c->fval[e];

  re_to_ref(c, B, ref);
  for (int iter = 1; ; iter++) {
    memcpy(old, B, (size_t) p * J * sizeof(double));
    double top = 10;
    for (int h = 0; h < 1000 && top > 0.01; h++) {
      re_means(c, B, mu, lse);
      // The share of the row's total that is not the reference's.
      for (int g = 0; g < G; g++) {
        double s = 0;
        for (int j = 0; j < J; j++) if (j != ref) s += mu[g + (size_t) G * j];
        lse[G + g] = fx_log(s / c->TAg[g]);
      }
      for (int i = 0; i < n; i++) off[i] = fx_log(c->TA[i]) + lse[G + c->grp[i]];
      if (!re_shift(c, y, off, w, eps)) { done = -1; break; }
      top = 0;
      for (int k = 0; k < p; k++) if (fabs(eps[k]) > top) top = fabs(eps[k]);
      for (int j = 0; j < J; j++) if (j != ref) for (int k = 0; k < p; k++) B[k + (size_t) p * j] += eps[k];
    }
    if (done < 0) break;
    re_means(c, B, mu, lse);
    for (int g = 0; g < G; g++) logE[g] = fx_log(c->TAg[g]) - lse[g];
    run_parallel(mi_worker, nt, J < 100 ? 100 : J);

    double diff = 0;
    for (size_t e = 0; e < (size_t) p * J; e++) {
      if (B[e] < -c->max_abs) B[e] = -c->max_abs;
      if (B[e] >  c->max_abs) B[e] =  c->max_abs;
      double v = fabs(B[e] - old[e]);
      if (fabs(B[e]) < 0.5 * c->max_abs && v > diff) diff = v;
    }
    if (diff < c->tol) { done = 1; break; }
    if (iter > max_iters) break;
    R_CheckUserInterrupt();
  }
  re_recenter(c, B, row);
  vmaxset(vmax);
  return done;
}


// With as many distinct rows as columns and no zeros, the fit is each
// row's proportions (emuFit_micro_discrete).
static void re_saturated (const re_t *c, double *B) {
  int G = c->G, p = c->p, ref = c->ref;
  double u[RE_MAXP];
  for (int j = 0; j < c->J; j++) {
    double *b = B + (size_t) p * j;
    for (int k = 0; k < p; k++) u[k] = 0;
    for (int g = 0; g < G && j != ref; g++) {
      double e = fx_log(c->YA[g + (size_t) G * j] / c->YA[g + (size_t) G * ref]);
      for (int k = 0; k < p; k++) u[k] += c->all.Q[k + (size_t) p * g] * e;
    }
    re_back(&c->all, u, b);
    for (int k = 0; k < p; k++) {
      if (b[k] < -c->max_abs) b[k] = -c->max_abs;
      if (b[k] >  c->max_abs) b[k] =  c->max_abs;
    }
  }
  double *row = (double *) R_alloc((size_t) c->J, sizeof(double));
  re_recenter(c, B, row);
}


// The start: least squares on the centred logs of the table plus 1% of
// its mean.
static void re_start (const re_t *c, double *B) {
  int n = c->n, J = c->J, p = c->p;
  double tot = 0, u[RE_MAXP], A[RE_MAXP * RE_MAXP];
  for (int i = 0; i < n; i++) tot += c->TA[i];
  double add = c->c0 + 0.01 * tot / ((double) n * J), l0 = fx_log(add);
  double *m = (double *) R_alloc((size_t) n, sizeof(double));
  for (int i = 0; i < n; i++) m[i] = 0;
  for (int j = 0; j < J; j++)
    for (int e = c->fpos[c->feat[j]]; e < c->fpos[c->feat[j] + 1]; e++)
      m[c->fsam[e]] += fx_log(c->fval[e] + add) - l0;
  for (int i = 0; i < n; i++) m[i] = l0 - (l0 + m[i] / J);  // a zero's centred log
  re_gram(c->all.Q, p, c->G, c->ng, A);
  re_chol(A, p);
  double u0[RE_MAXP];
  for (int k = 0; k < p; k++) u0[k] = 0;
  for (int i = 0; i < n; i++) for (int k = 0; k < p; k++) u0[k] += c->all.Q[k + (size_t) p * c->grp[i]] * m[i];
  for (int j = 0; j < J; j++) {
    memcpy(u, u0, (size_t) p * sizeof(double));
    for (int e = c->fpos[c->feat[j]]; e < c->fpos[c->feat[j] + 1]; e++) {
      double v = fx_log(c->fval[e] + add) - l0;
      const double *q = c->all.Q + (size_t) p * c->grp[c->fsam[e]];
      for (int k = 0; k < p; k++) u[k] += q[k] * v;
    }
    re_solve(A, p, u);
    re_back(&c->all, u, B + (size_t) p * j);
  }
}



//======================================================
// One test's scratch memory.
//======================================================
typedef struct {
  double *B, *B1;          // p x J
  double *mu, *mu1;        // G x J
  double *lse;             // 3 G
  double *row, *row1;      // J: row k of B
  double *L;               // p p J
  double *t;               // p J
  double *cg;              // 5 G
  double *q;               // G x J
  double *a;               // n
  double *ac;              // nc
  double *f;               // the sandwich's columns: 15 G
  double *A;               // and its small systems: 4 p p
  double *logE;            // G
  int    *set;             // 2 J
  double *key;             // J
} test_ws_t;



//======================================================
// The robust score statistic (get_score_stat) of the test
// of row k, taxon js, at coefficients with means mu (G x
// J) and row k `row`: (U'I^-1 H)^2 / (H'I^-1 D I^-1 H), D
// the covariance of the scores of the samples (of their
// clusters, when `by_cluster`), H the constraint's
// gradient. NaN where the tested taxon's information is singular.
//======================================================

// out = S v, S the information's system in the rows' totals.
static void re_S (const re_t *c, const double *mu, const double *L, const double *v, double *out) {
  int G = c->G, p = c->p;
  double s[RE_MAXP];
  const double *Q = c->all.Q, *m = mu + (size_t) G * c->aref;
  for (int g = 0; g < G; g++) out[g] = m[g] * v[g];
  for (int j = 0; j < c->J; j++) {
    if (j == c->aref) continue;
    m = mu + (size_t) G * j;
    for (int k = 0; k < p; k++) s[k] = 0;
    for (int g = 0; g < G; g++) {
      double t = m[g] * v[g];
      for (int k = 0; k < p; k++) s[k] += t * Q[k + (size_t) p * g];
    }
    re_solve(L + (size_t) p * p * j, p, s);
    for (int g = 0; g < G; g++) out[g] += m[g] * (v[g] - dot_p(Q + (size_t) p * g, s, p));
  }
}

static double re_score_stat (
    const re_t *c, test_ws_t *w, const double *mu, const double *row, int k, int js, int by_cluster ) {

  int G = c->G, J = c->J, p = c->p, n = c->n;
  const double *Q = c->all.Q;
  double s3, rho[RE_MAXP], s[RE_MAXP], A[RE_MAXP * RE_MAXP];
  double y = re_center(row, J, -1, c->d, row[js], &s3);
  for (int l = 0; l < p; l++) rho[l] = c->all.Ri[k + p * l];

  double *x = w->cg, *r = x + G, *z = r + G, *d = z + G, *Sd = d + G, *P = w->lse + G;
  for (int g = 0; g < G; g++) { r[g] = 0; P[g] = mu[g + (size_t) G * c->aref]; }

  for (int j = 0; j < J; j++) {
    if (j == c->aref) continue;
    const double *m = mu + (size_t) G * j;
    double *L = w->L + (size_t) p * p * j, *t = w->t + (size_t) p * j;
    re_gram(Q, p, G, m, A);
    int ok = re_factor(A, p, L);
    if (!ok && j == js) return R_NaN;
    double h = ok ? re_w3(row[j], y, c->d) / s3 - (j == js) : 0;
    for (int l = 0; l < p; l++) t[l] = h * rho[l];
    re_solve(L, p, t);
    for (int g = 0; g < G; g++) {
      const double *q = Q + (size_t) p * g;
      double e = 0;
      r[g] -= m[g] * dot_p(q, t, p);
      for (int i = 0; i < p; i++) {
        double v = q[i];
        for (int l = 0; l < i; l++) v -= L[i + p * l] * s[l];
        s[i] = v / L[i + p * i];
        e   += s[i] * s[i];
      }
      if (m[g] * e < 1) P[g] += m[g] * (1 - m[g] * e);
    }
  }

  // S x = r, by conjugate gradients, until the residual no longer falls.
  double rz = 0, best;
  for (int g = 0; g < G; g++) { x[g] = 0; z[g] = r[g] / P[g]; d[g] = z[g]; rz += r[g] * z[g]; }
  double rz0 = best = rz;
  for (int it = 0, last = 0; it < 4 * G + 20 && rz > 1e-28 * rz0 && it - last < 12; it++) {
    double ds = 0, rz1 = 0;
    re_S(c, mu, w->L, d, Sd);
    for (int g = 0; g < G; g++) ds += d[g] * Sd[g];
    double a = rz / ds;
    for (int g = 0; g < G; g++) {
      x[g] += a * d[g];
      r[g] -= a * Sd[g];
      z[g]  = r[g] / P[g];
      rz1  += r[g] * z[g];
    }
    for (int g = 0; g < G; g++) d[g] = z[g] + rz1 / rz * d[g];
    rz = rz1;
    if (rz < 0.5 * best) { best = rz; last = it; }
  }

  // The direction I^-1 H as each row's change of each taxon's linear
  // predictor, less their mean (x is minus that mean).
  double *q = w->q, *a = w->a;
  for (int g = 0; g < G; g++) q[g + (size_t) G * c->aref] = x[g];
  for (int j = 0; j < J; j++) {
    if (j == c->aref) continue;
    const double *m = mu + (size_t) G * j;
    double *t = w->t + (size_t) p * j, *qj = q + (size_t) G * j;
    for (int l = 0; l < p; l++) s[l] = 0;
    for (int g = 0; g < G; g++) for (int l = 0; l < p; l++) s[l] += m[g] * x[g] * Q[l + (size_t) p * g];
    re_solve(w->L + (size_t) p * p * j, p, s);
    for (int l = 0; l < p; l++) s[l] = t[l] - s[l];
    for (int g = 0; g < G; g++) qj[g] = dot_p(Q + (size_t) p * g, s, p) + x[g];
  }

  // Each sample's score along it: the counts', and the penalty's.
  double *add0 = r, *add1 = z;
  for (int g = 0; g < G; g++) add0[g] = add1[g] = 0;
  for (int j = 0; j < J && c->aug; j++)
    for (int g = 0; g < G; g++) {
      size_t e = g + (size_t) G * j;
      double v = c->P0[e] * q[e] / 2;
      add0[g] += v;
      add1[g] += v * c->V[e];
    }
  for (int i = 0; i < n; i++) a[i] = add0[c->grp[i]] + c->T[i] * add1[c->grp[i]];
  for (int j = 0; j < J; j++) {
    const double *qj = q + (size_t) G * j;
    for (int e = c->fpos[c->feat[j]]; e < c->fpos[c->feat[j] + 1]; e++)
      a[c->fsam[e]] += c->fval[e] * qj[c->grp[c->fsam[e]]];
  }

  double num = 0, den = 0, m = n;
  if (by_cluster && c->nc) {
    m = c->nc;
    for (int i = 0; i < c->nc; i++) w->ac[i] = 0;
    for (int i = 0; i < n; i++) w->ac[c->clust[i]] += a[i];
    a = w->ac;
  }
  for (int i = 0; i < (int) m; i++) { num += a[i]; den += a[i] * a[i]; }
  return num * num / den * (m / (m - 1));
}



//======================================================
// The null fits. Each starts from w->B, leaves its
// coefficients there, and returns whether it converged.
//======================================================

static void re_get_row (const re_t *c, const double *B, int k, double *row) {
  for (int j = 0; j < c->J; j++) row[j] = B[k + (size_t) c->p * j];
}


// 1. The augmented Lagrangian (fit_null, macro_fisher_null).
static int re_null_lagrange (const re_t *c, test_ws_t *w, int k, int js, double tau, int inner, int *niter) {

  int G = c->G, J = c->J, p = c->p, ref = c->ref;
  double *B = w->B, *dir = w->t, *old = w->B1, *row = w->row, *row1 = w->row1, *mu = w->mu, *logE = w->logE;
  double s3;
  size_t pJ = (size_t) p * J;
  double *sh = w->mu1;             // p x J: the rank-one update's direction
  double *gl = w->q;               // p x J: the Lagrangian's gradient

  re_to_ref(c, B, ref);
  re_get_row(c, B, k, row);
  double y   = re_center(row, J, -1, c->d, 0, &s3);
  double gap = y - row[js], rho = 1, u = rho * gap;
  int all_inner = 0;
  re_means(c, B, mu, w->lse);

  for (int iter = 1; ; iter++) {

    double gap0 = gap, diff = R_PosInf;
    memcpy(old, B, pJ * sizeof(double));

    for (int in = 0; in == 0 || ((diff > AL_INNER_TOL || all_inner) && in <= inner); in++) {

      // The information's blocks, with a ridge of a tenth of its mean
      // diagonal, and the Lagrangian's gradient.
      double diag = 0;
      for (int j = 0; j < J; j++) {
        double *L = w->L + (size_t) p * p * j;
        re_gram(c->X, p, G, mu + (size_t) G * j, L);
        for (int l = 0; l < p; l++) diag += L[l + p * l];
      }
      diag = 0.1 * diag / pJ;
      re_center(row, J, -1, c->d, y, &s3);
      double den = 1, sl = 0, sr = sqrt(rho), top = 0, armijo = 0;
      for (int j = 0; j < J; j++) {
        double *L = w->L + (size_t) p * p * j, *gj = gl + (size_t) p * j, *sj = sh + (size_t) p * j, *dj = dir + (size_t) p * j;
        for (int l = 0; l < p; l++) gj[l] = sj[l] = dj[l] = 0;
        if (j == ref) continue;
        for (int l = 0; l < p; l++) L[l + p * l] += diag;
        re_chol(L, p);
        double h = re_w3(row[j], y, c->d) / s3 - (j == js);
        for (int g = 0; g < G; g++) {
          double r = c->YA[g + (size_t) G * j] - mu[g + (size_t) G * j];
          for (int l = 0; l < p; l++) gj[l] -= c->X[l + (size_t) p * g] * r;
        }
        gj[k] += (u + rho * gap) * h;
        for (int l = 0; l < p; l++) dj[l] = -gj[l];
        re_solve(L, p, dj);
        sj[k] = sr * h;
        re_solve(L, p, sj);
        den += sr * h * sj[k];
        sl  += dot_p(sj, gj, p);
      }
      for (int j = 0; j < J; j++) if (j != ref) for (int l = 0; l < p; l++) {
        double v = dir[l + (size_t) p * j] += sh[l + (size_t) p * j] * sl / den;
        if (fabs(v) > top) top = fabs(v);
      }
      if (!R_FINITE(top)) { *niter = iter; return 0; }  // # nocov: the ridge keeps the steps finite
      double sc = top > 5 ? 1 / top : 1;
      for (int j = 0; j < J; j++) if (j != ref) {
        for (int l = 0; l < p; l++) dir[l + (size_t) p * j] *= sc;
        armijo += dot_p(dir + (size_t) p * j, gl + (size_t) p * j, p);
      }

      // Halve the step from 1/2 until the Lagrangian falls enough.
      double step = 0.5, gap1 = gap, y1 = y;
      for (int h = 0; h < 60; h++, step /= 2) {
        for (int j = 0; j < J; j++) row1[j] = row[j] + step * dir[k + (size_t) p * j];
        y1   = re_center(row1, J, -1, c->d, y, &s3);
        gap1 = y1 - row1[js];
        double s = 0, a = 0;
        for (int j = 0; j < J; j++) if (j != ref)
          for (int g = 0; g < G; g++) {
            size_t e = g + (size_t) G * j;
            double de = step * dot_p(c->X + (size_t) p * g, dir + (size_t) p * j, p);
            double m = mu[e] * fx_exp(de), v = c->YA[e] * de;
            s += (m - mu[e]) - v;
            a += m + mu[e] + fabs(v);
          }
        double v0 = u * gap + rho / 2 * gap * gap, v1 = u * gap1 + rho / 2 * gap1 * gap1;
        s += v1 - v0;
        a += fabs(v1) + fabs(v0);
        if (R_FINITE(s) && s <= ARMIJO * armijo * step + RE_NOISE * a) break;
      }
      diff = 0;
      for (size_t e = 0; e < pJ; e++) {
        double b0 = B[e];
        B[e] += step * dir[e];
        if (fabs(B[e] - b0) > diff) diff = fabs(B[e] - b0);
      }
      re_get_row(c, B, k, row);
      y = y1; gap = gap1;
      re_means(c, B, mu, w->lse);
    }

    double Bd = 0;
    for (size_t e = 0; e < pJ; e++) if (fabs(B[e] - old[e]) > Bd) Bd = fabs(B[e] - old[e]);
    if (fabs(gap) > AL_GAP_TOL) {
      u += rho * gap;
      if (fabs(gap / gap0) > 0.8) rho *= tau;
    }
    all_inner = fabs(gap) < AL_GAP_TOL;
    if (fabs(gap) <= AL_GAP_TOL && Bd <= AL_B_TOL) { *niter = iter; return 1; }
    if (iter >= NULL_MAXIT || !R_FINITE(rho)) { *niter = iter; return 0; }
  }
}


// 2. As many distinct rows as columns, with an intercept
// (fit_null_discrete): Fisher scoring on every coefficient at once, the
// tested one held to the constraint, with a small ridge. Solved as the
// bordered arrow of the taxa's blocks, the rows' totals, and the
// constraint's own multiplier.
static int re_null_discrete (const re_t *c, test_ws_t *w, int k, int js, int *niter) {

  int G = c->G, J = c->J, p = c->p;
  int ref = c->ref == js ? (js == 0) : c->ref;
  double *B = w->B, *B1 = w->B1, *mu = w->mu, *row = w->row, *row1 = w->row1;
  double *dir = w->t, *qh = w->mu1, *U = w->q;  // U: p x G for one taxon
  double S[RE_MAXP * RE_MAXP], v[RE_MAXP], Ca[RE_MAXP], z1[RE_MAXP], z2[RE_MAXP], s3;
  size_t pJ = (size_t) p * J;

  for (size_t e = 0; e < pJ; e++) B[e] = 0;
  for (int j = 0; j < J; j++) row[j] = 0;
  re_means(c, B, mu, w->lse);

  for (int iter = 1; iter <= NULL_MAXIT; iter++) {

    double y = re_center(row, J, js, c->d, row[js], &s3), rms = 0;
    // dir: the scores, for now.
    for (int j = 0; j < J; j++) {
      double *sj = dir + (size_t) p * j;
      for (int l = 0; l < p; l++) sj[l] = 0;
      if (j == ref) continue;
      for (int g = 0; g < G; g++) {
        double r = c->YA[g + (size_t) G * j] - mu[g + (size_t) G * j];
        for (int l = 0; l < p; l++) sj[l] += c->X[l + (size_t) p * g] * r;
      }
    }
    double sk = dir[k + (size_t) p * js];
    for (int j = 0; j < J; j++) if (j != ref) for (int l = 0; l < p; l++) {
      double s = dir[l + (size_t) p * j];
      if (l == k) s = j == js ? 0 : s + sk * re_w3(row[j], y, c->d) / s3;
      rms += s * s;
    }
    rms = sqrt(rms / ((double) p * (J - 1) - 1));
    if (rms < DS_TOL) { *niter = iter - 1; return 1; }

    // Each taxon's block, factored; what they leave of the rows' system
    // (S), and of the constraint's (v, hq, ha, Ca).
    double hq = 0, ha = 0;
    for (int g = 0; g < G; g++) {
      for (int h = 0; h < G; h++) S[g + G * h] = 0;
      S[g + G * g] = mu[g + (size_t) G * ref];
      v[g] = Ca[g] = 0;
    }
    for (int j = 0; j < J; j++) {
      if (j == ref) continue;
      const double *m = mu + (size_t) G * j;
      double *L = w->L + (size_t) p * p * j, *a = dir + (size_t) p * j, *q = qh + (size_t) p * j;
      double h = j == js ? -1 : re_w3(row[j], y, c->d) / s3;
      re_gram(c->X, p, G, m, L);
      for (int l = 0; l < p; l++) if (!(j == js && l == k)) L[l + p * l] += DS_RIDGE;
      if (!re_chol(L, p)) { *niter = iter - 1; return 0; }
      for (int l = 0; l < p; l++) q[l] = l == k ? h : 0;
      re_solve(L, p, a);
      re_solve(L, p, q);
      hq += h * q[k];
      ha += h * a[k];
      for (int g = 0; g < G; g++) {
        double *ug = U + (size_t) p * g;
        const double *x = c->X + (size_t) p * g;
        for (int l = 0; l < p; l++) ug[l] = m[g] * x[l];
        re_solve(L, p, ug);
        v[g]  += m[g] * dot_p(x, q, p);
        Ca[g] += m[g] * dot_p(x, a, p);
        for (int g2 = 0; g2 < g; g2++) S[g + G * g2] -= m[g2] * dot_p(c->X + (size_t) p * g2, ug, p);
        double lev = dot_p(x, ug, p);
        S[g + G * g] += lev < 1 ? m[g] * (1 - lev) : 0;
      }
    }
    if (!re_chol(S, G)) { *niter = iter - 1; return 0; }  // # nocov: S has the reference's means on its diagonal
    for (int g = 0; g < G; g++) { z1[g] = v[g]; z2[g] = Ca[g]; }
    re_solve(S, G, z1);
    re_solve(S, G, z2);
    double lam = (ha + dot_p(v, z2, G)) / (hq + dot_p(v, z1, G)), sn = 0;
    for (int j = 0; j < J; j++) {
      if (j == ref) continue;
      double *a = dir + (size_t) p * j, *q = qh + (size_t) p * j, t[RE_MAXP];
      for (int l = 0; l < p; l++) t[l] = 0;
      for (int g = 0; g < G; g++) {
        double m = mu[g + (size_t) G * j] * (z1[g] * lam - z2[g]);
        for (int l = 0; l < p; l++) t[l] += m * c->X[l + (size_t) p * g];
      }
      re_solve(w->L + (size_t) p * p * j, p, t);
      for (int l = 0; l < p; l++) {
        a[l] += -t[l] - q[l] * lam;
        if (!(j == js && l == k)) sn += a[l] * a[l];
      }
    }
    sn = sqrt(sn);
    if (sn > 5) {
      for (size_t e = 0; e < pJ; e++) dir[e] *= 5 / sn;
      sn = 5;
    }
    if (!(sn >= DS_TOL)) { *niter = iter - 1; return 1; }

    // Halve the step until the likelihood does not fall.
    double step = 1;
    int found = 0;
    for (int ls = 0; ls < 20 && !found; ls++, step /= 2) {
      for (size_t e = 0; e < pJ; e++) B1[e] = B[e] + step * dir[e];
      re_get_row(c, B1, k, row1);
      row1[js] = B1[k + (size_t) p * js] = re_center(row1, J, js, c->d, y, &s3);
      double s = 0, a = 0, *sum = w->lse, *top = sum + G;
      for (int g = 0; g < G; g++) { sum[g] = 0; top[g] = 0; }
      for (int j = 0; j < J; j++) for (int g = 0; g < G; g++) {
        size_t e = g + (size_t) G * j;
        const double *x = c->X + (size_t) p * g;
        double de = 0;
        for (int l = 0; l < p; l++) de += x[l] * (B1[l + (size_t) p * j] - B[l + (size_t) p * j]);
        w->mu1[e + pJ] = de;
        if (de > top[g]) top[g] = de;
      }
      for (int j = 0; j < J; j++) for (int g = 0; g < G; g++) {
        size_t e = g + (size_t) G * j;
        double de = w->mu1[e + pJ];
        sum[g] += mu[e] * fx_exp(de - top[g]);
        s += c->YA[e] * de;
        a += c->YA[e] * fabs(de);
      }
      for (int g = 0; g < G; g++) {
        double v1 = c->TAg[g] * (top[g] + fx_log(sum[g] / c->TAg[g]));
        s -= v1;
        a += fabs(v1);
      }
      found = R_FINITE(s) && s >= -RE_NOISE * a;
    }
    if (!found) { *niter = iter - 1; return 1; }
    memcpy(B, B1, pJ * sizeof(double));
    memcpy(row, row1, (size_t) J * sizeof(double));
    re_means(c, B, mu, w->lse);
  }
  *niter = NULL_MAXIT;
  return 0;
}


// 3. The "constraint sandwich" (fit_null_symmetric): the tested taxon with
// two others at a time, one above the constraint's value and one below, so
// that moving them moves the value little. Each group of three takes Fisher
// steps, the samples' effects held for the pass.
typedef struct { double v; int j; } sw_key_t;

static int sw_cmp (const void *a, const void *b) {
  const sw_key_t *x = (const sw_key_t *) a, *y = (const sw_key_t *) b;
  if (x->v != y->v) return x->v < y->v ? -1 : 1;
  return x->j - y->j;
}

// The taxa in the order of the pass, `above` and `below` the constraint's
// value, nearest first, in w->set: the number of pairs, then of the rest.
// Values within about 1e-9 tie, as taxa with the same counts do but for
// rounding, and go in the table's order.
static int sw_order (const re_t *c, test_ws_t *w, int js, int ref, int *n_single) {
  int J = c->J, na = 0, nb = 0;
  double y = re_center_ref(w->row, J, -1, c->d, w->row1);
  sw_key_t *up = (sw_key_t *) w->key, *dn = up + J;
  for (int j = 0; j < J; j++) {
    if (j == js || j == ref) continue;
    double v = floor(w->row[j] * 1073741824.0 + 0.5);
    if      (w->row[j] > y) { up[na].v =  v; up[na++].j = j; }
    else if (w->row[j] < y) { dn[nb].v = -v; dn[nb++].j = j; }
  }
  qsort(up, (size_t) na, sizeof(sw_key_t), sw_cmp);
  qsort(dn, (size_t) nb, sizeof(sw_key_t), sw_cmp);
  int np = na < nb ? na : nb, m = 0;
  for (int i = 0; i < np; i++)  { w->set[m++] = up[i].j; w->set[m++] = dn[i].j; }
  for (int i = np; i < na; i++) w->set[m++] = up[i].j;
  for (int i = np; i < nb; i++) w->set[m++] = dn[i].j;
  *n_single = na + nb - 2 * np;
  return np;
}

// One group: taxa js[0 .. m - 2] and the tested one, js[m - 1].
static void sw_group (const re_t *c, test_ws_t *w, int k, const int *js, int m) {

  int G = c->G, J = c->J, p = c->p, jt = js[m - 1];
  const basis_t *bt = c->but + k;
  double *row = w->row;
  double b[3][RE_MAXP], u[3][RE_MAXP], st[3][RE_MAXP], r[3][RE_MAXP], h[2], s3;
  double *A[3] = { w->A, w->A + (size_t) p * p, w->A + 2 * (size_t) p * p }, *L = w->A + 3 * (size_t) p * p;
  double *eta = w->f, *mu = eta + 3 * G, *eta1 = mu + 3 * G, *mu1 = eta1 + 3 * G, *de = mu1 + 3 * G;

  // The constraint's value now, and its slope by each taxon.
  double y = row[jt];
  s3 = -re_w3(row[jt], y, c->d);
  for (int j = 0; j < J; j++) s3 += re_w3(row[j], y, c->d);
  for (int a = 0; a < m - 1; a++) h[a] = re_w3(row[js[a]], y, c->d) / s3;
  for (int a = 0; a < m; a++) {
    memcpy(b[a], w->B + (size_t) p * js[a], (size_t) p * sizeof(double));
    for (int g = 0; g < G; g++) {
      eta[g + G * a] = dot_p(c->X + (size_t) p * g, b[a], p) + w->logE[g];
      mu[g + G * a]  = fx_exp(eta[g + G * a]);
    }
  }

  for (int it = 0; it < NULL_INNER; it++) {

    // The gradient: the tested taxon's own slope in row k reaches the
    // others through the constraint.
    double sk = 0, slope = 0, top = 0, big = 0;
    const double *yt = c->YA + (size_t) G * jt;
    for (int g = 0; g < G; g++) sk += c->X[k + (size_t) p * g] * (yt[g] - mu[g + G * (m - 1)]);
    for (int a = 0; a < m; a++) {
      const basis_t *bs = a < m - 1 ? &c->all : bt;
      const double *ya = c->YA + (size_t) G * js[a], *ma = mu + G * a;
      int q = bs->q;
      for (int l = 0; l < q; l++) r[a][l] = 0;
      for (int g = 0; g < G; g++) for (int l = 0; l < q; l++) r[a][l] += bs->Q[l + (size_t) q * g] * (ya[g] - ma[g]);
      if (a < m - 1) for (int l = 0; l < q; l++) r[a][l] += h[a] * sk * c->all.Ri[k + p * l];
      re_gram(bs->Q, q, G, ma, A[a]);
      for (int l = 0; l < q; l++) if (A[a][l + q * l] > big) big = A[a][l + q * l];
    }
    for (double lam = 0; ; lam = lam == 0 ? 1e-4 : 10 * lam) {
      int good = 1;
      for (int a = 0; a < m && good; a++) {
        int q = a < m - 1 ? p : p - 1;
        memcpy(L, A[a], (size_t) q * q * sizeof(double));
        for (int l = 0; l < q; l++) L[l + q * l] += lam * big;
        good = re_chol(L, q);
        if (!good) break;
        memcpy(u[a], r[a], (size_t) q * sizeof(double));
        re_solve(L, q, u[a]);
      }
      if (good) break;
      // Every mean of the group is 0 (exp() underflowed in all its taxa).
      if (lam > 1e6) return;  // # nocov: takes estimates below -745 in three taxa at once
    }
    for (int a = 0; a < m; a++) {
      const basis_t *bs = a < m - 1 ? &c->all : bt;
      re_back(bs, u[a], st[a]);
      for (int l = 0; l < bs->q; l++) if (fabs(st[a][l]) > top) top = fabs(st[a][l]);
      slope -= dot_p(r[a], u[a], bs->q);
    }
    double sc = top > 1 ? 1 / top : 1;
    slope *= sc;
    top   *= sc;
    for (int a = 0; a < m; a++) {
      const basis_t *bs = a < m - 1 ? &c->all : bt;
      for (int l = 0; l < bs->q; l++) st[a][l] *= sc;
      for (int g = 0; g < G; g++) de[g + G * a] = sc * dot_p(bs->Q + (size_t) bs->q * g, u[a], bs->q);
    }

    double step = 1, last = 0, y1 = y, s = 0;
    for (int bk = 0; bk < NULL_INNER; bk++) {
      last = step;
      for (int a = 0; a < m - 1; a++) row[js[a]] = b[a][k] + step * st[a][k];
      y1 = re_center_ref(row, J, jt, c->d, w->row1);
      double noise = 0;
      s = 0;
      for (int a = 0; a < m; a++) {
        const double *ya = c->YA + (size_t) G * js[a];
        for (int g = 0; g < G; g++) {
          double e = step * de[g + G * a];
          if (a == m - 1) e += c->X[k + (size_t) p * g] * (y1 - b[a][k]);
          double v = ya[g] * e;
          eta1[g + G * a] = eta[g + G * a] + e;
          mu1[g + G * a]  = fx_exp(eta1[g + G * a]);
          s     += (mu1[g + G * a] - mu[g + G * a]) - v;
          noise += mu1[g + G * a] + mu[g + G * a] + fabs(v);
        }
      }
      if (R_FINITE(s) && s <= ARMIJO * step * slope + SW_NOISE * noise) break;
      step /= 2;
    }
    if (!R_FINITE(s)) {  // # nocov start: 25 halvings of a step of at most 1 give finite means
      for (int a = 0; a < m - 1; a++) row[js[a]] = b[a][k];
      break;
    }                    // # nocov end
    for (int a = 0; a < m - 1; a++) for (int l = 0; l < p; l++) b[a][l] += last * st[a][l];
    for (int l = 0; l < p - 1; l++) b[m - 1][bt->col[l]] += last * st[m - 1][l];
    b[m - 1][k] = y = y1;
    memcpy(eta, eta1, 3 * (size_t) G * sizeof(double));
    memcpy(mu,  mu1,  3 * (size_t) G * sizeof(double));
    if (step * top < SW_INNER_TOL) break;
  }

  row[jt] = y;
  for (int a = 0; a < m; a++) memcpy(w->B + (size_t) p * js[a], b[a], (size_t) p * sizeof(double));
}

static int re_null_sandwich (const re_t *c, test_ws_t *w, int k, int js, int *niter) {

  int G = c->G, J = c->J, p = c->p;
  int ref = c->ref == js ? c->ref2 : c->ref;
  double *B = w->B, stat = 0, dll[SW_WINDOW - 1], dst[SW_WINDOW - 1];

  re_to_ref(c, B, ref);
  re_get_row(c, B, k, w->row);
  B[k + (size_t) p * js] = w->row[js] = re_center_ref(w->row, J, js, c->d, w->row1);
  re_means(c, B, w->mu, w->lse);
  double ll = re_loglik(c, B, w->lse);

  for (int iter = 1; iter <= NULL_MAXIT; iter++) {
    for (int g = 0; g < G; g++) w->logE[g] = fx_log(c->TAg[g]) - w->lse[g];
    int ns, np = sw_order(c, w, js, ref, &ns), grp[3];
    for (int s = 0; s < np + ns; s++) {
      int m = 0;
      if (s < np) { grp[m++] = w->set[2 * s]; grp[m++] = w->set[2 * s + 1]; }
      else          grp[m++] = w->set[np + s];
      grp[m++] = js;
      sw_group(c, w, k, grp, m);
    }
    re_means(c, B, w->mu, w->lse);
    double ll1 = re_loglik(c, B, w->lse);
    double st1 = re_score_stat(c, w, w->mu, w->row, k, js, 0);
    *niter = iter + 1;
    if (!R_FINITE(st1)) return 0;
    if (iter > 1) {
      int o = (iter - 2) % (SW_WINDOW - 1), still = iter >= SW_WINDOW;
      dll[o] = fabs(ll1 - ll) / fabs(ll);
      dst[o] = fabs((st1 - stat) / stat);
      for (int i = 0; i < SW_WINDOW - 1 && still; i++)
        still = dll[i] < SW_TOL_LIK && dst[i] < SW_TOL_STAT;
      if (still) return 1;
    }
    ll   = ll1;
    stat = st1;
  }
  return 0;
}



//======================================================
// The tests, each from the full fit.
//======================================================
typedef struct {
  const re_t   *c;
  const double *B;         // the full fit
  const int    *tk, *tj;   // 0-based
  int           alg, t0, t1, next;
  double       *stat;
  int          *conv, *niter, *used;
  test_ws_t    *ws;
} tests_t;

static tests_t TE;

static void *te_worker (void *arg) {
  const re_t *c = TE.c;
  test_ws_t *w = TE.ws + ((worker_t *) arg)->i;
  size_t pJ = (size_t) c->p * c->J;
  for (;;) {  // # nocov: gcov counts no run of the loop's own line
    int t = __atomic_fetch_add(&TE.next, 1, __ATOMIC_RELAXED);
    if (t >= TE.t1) break;
    int k = TE.tk[t], js = TE.tj[t], ok = 0, it = 0, alg = TE.alg;
    memcpy(w->B, TE.B, pJ * sizeof(double));
    if (alg == ALG_DISCRETE) ok = re_null_discrete(c, w, k, js, &it);
    if (alg == ALG_SANDWICH) ok = re_null_sandwich(c, w, k, js, &it);
    // The augmented Lagrangian, or its help where the others failed.
    double tau = 2;
    for (int try = 0, inner = NULL_INNER; !ok && try < NULL_TRIES; try++) {
      alg = ALG_LAGRANGE;
      memcpy(w->B, TE.B, pJ * sizeof(double));
      ok    = re_null_lagrange(c, w, k, js, tau, inner, &it);
      tau   = sqrt(tau * sqrt(tau));  // tau^(3/4)
      inner = 2 * inner;
    }
    re_get_row(c, w->B, k, w->row);
    re_means(c, w->B, w->mu, w->lse);
    TE.stat[t]  = re_score_stat(c, w, w->mu, w->row, k, js, 1);
    TE.conv[t]  = ok;
    TE.niter[t] = it;
    TE.used[t]  = alg;
  }
  return NULL;
}



//======================================================
// The robust (sandwich) variances of the estimates, less
// their constraint: for each taxon and column but the
// first, the sum over samples (or clusters) of (s'I^-1 H)^2,
// s its score. By blocks of clusters, summed in order.
//======================================================
#define WA_BLOCK 16

typedef struct {
  const re_t   *c;
  const double *mu, *L, *Si, *W3;   // W3: J x p, the constraint's gradient
  const int    *cbeg, *cord;        // each cluster's samples
  double       *out;                // per block: J x (p - 1)
  double       *work;               // per thread
  const int    *spos, *sfea;        // the table by sample
  const double *sval;
  int           nc;
} wald_t;

static wald_t WA;

static void *wa_worker (void *arg) {
  int t = ((worker_t *) arg)->i, nt = ((worker_t *) arg)->n;
  const re_t *c = WA.c;
  int G = c->G, J = c->J, p = c->p, nb = (WA.nc + WA_BLOCK - 1) / WA_BLOCK;
  size_t pJ = (size_t) p * J;
  double *r = WA.work + (2 * (size_t) G + 2 * pJ) * t, *z = r + G, *s = z + G, *v = s + pJ;

  for (int b = t; b < nb; b += nt) {
    double *out = WA.out + (size_t) J * (p - 1) * b;
    for (size_t e = 0; e < (size_t) J * (p - 1); e++) out[e] = 0;
    int c1 = (b + 1) * WA_BLOCK < WA.nc ? (b + 1) * WA_BLOCK : WA.nc;
    for (int cl = b * WA_BLOCK; cl < c1; cl++) {

      // The cluster's score, in the basis's coordinates.
      for (size_t e = 0; e < pJ; e++) s[e] = 0;
      for (int o = WA.cbeg[cl]; o < WA.cbeg[cl + 1]; o++) {
        int i = WA.cord[o], g = c->grp[i];
        const double *q = c->all.Q + (size_t) p * g;
        for (int j = 0; j < J; j++) {
          double e = re_added(c, i, j) - WA.mu[g + (size_t) G * j] * (c->TA[i] / c->TAg[g]);
          for (int l = 0; l < p; l++) s[l + (size_t) p * j] += e * q[l];
        }
        for (int e = WA.spos[i]; e < WA.spos[i + 1]; e++)
          for (int l = 0; l < p; l++) s[l + (size_t) p * WA.sfea[e]] += WA.sval[e] * q[l];
      }

      // I^-1 s = D^-1 (s + C Si C'D^-1 s).
      for (int g = 0; g < G; g++) r[g] = 0;
      for (int j = 0; j < J; j++) {
        if (j == c->aref) continue;
        double *vj = v + (size_t) p * j;
        memcpy(vj, s + (size_t) p * j, (size_t) p * sizeof(double));
        re_solve(WA.L + (size_t) p * p * j, p, vj);
        for (int g = 0; g < G; g++) r[g] += WA.mu[g + (size_t) G * j] * dot_p(c->all.Q + (size_t) p * g, vj, p);
      }
      for (int g = 0; g < G; g++) z[g] = dot_p(WA.Si + (size_t) G * g, r, G);
      for (int j = 0; j < J; j++) {
        double *sj = s + (size_t) p * j, *vj = v + (size_t) p * j;
        if (j == c->aref) { for (int l = 0; l < p; l++) vj[l] = 0; continue; }
        for (int g = 0; g < G; g++) {
          double e = WA.mu[g + (size_t) G * j] * z[g];
          for (int l = 0; l < p; l++) sj[l] += e * c->all.Q[l + (size_t) p * g];
        }
        re_solve(WA.L + (size_t) p * p * j, p, sj);
        re_back(&c->all, sj, vj);
      }
      for (int k = 1; k < p; k++) {
        const double *w3 = WA.W3 + (size_t) J * k;
        double m = 0;
        for (int j = 0; j < J; j++) m += w3[j] * v[k + (size_t) p * j];
        for (int j = 0; j < J; j++) {
          double e = m - v[k + (size_t) p * j];
          out[j + (size_t) J * (k - 1)] += e * e;
        }
      }
    }
  }
  return NULL;
}

static int re_wald (
    re_t *c, const double *B, double *mu, double *lse, double *L, int *ok, double *Si,
    double *se, int n_thr ) {

  int n = c->n, J = c->J, p = c->p, G = c->G, nc = c->nc ? c->nc : n;
  re_means(c, B, mu, lse);
  c->aref = re_pick_aref(c, mu);
  if (!re_arrow(c, mu, L, ok, Si, n_thr)) return 0;

  const void *vmax = vmaxget();
  int *cbeg = (int *) R_alloc((size_t) nc + 1, sizeof(int)), *cord = (int *) R_alloc((size_t) n, sizeof(int));
  int *fill = (int *) R_alloc((size_t) (nc > n ? nc : n) + 1, sizeof(int));
  for (int i = 0; i <= nc; i++) cbeg[i] = 0;
  for (int i = 0; i < n; i++) cbeg[(c->nc ? c->clust[i] : i) + 1]++;
  for (int i = 0; i < nc; i++) cbeg[i + 1] += cbeg[i];
  memcpy(fill, cbeg, (size_t) nc * sizeof(int));
  for (int i = 0; i < n; i++) cord[fill[c->nc ? c->clust[i] : i]++] = i;

  // The table by sample.
  int nnz = 0;
  for (int j = 0; j < J; j++) nnz += c->fpos[c->feat[j] + 1] - c->fpos[c->feat[j]];
  int    *spos = (int *)    R_alloc((size_t) n + 1,   sizeof(int));
  int    *sfea = (int *)    R_alloc((size_t) nnz + 1, sizeof(int));
  double *sval = (double *) R_alloc((size_t) nnz + 1, sizeof(double));
  for (int i = 0; i <= n; i++) spos[i] = 0;
  for (int j = 0; j < J; j++) for (int e = c->fpos[c->feat[j]]; e < c->fpos[c->feat[j] + 1]; e++) spos[c->fsam[e] + 1]++;
  for (int i = 0; i < n; i++) spos[i + 1] += spos[i];
  memcpy(fill, spos, (size_t) n * sizeof(int));
  for (int j = 0; j < J; j++) for (int e = c->fpos[c->feat[j]]; e < c->fpos[c->feat[j] + 1]; e++) {
    int o = fill[c->fsam[e]]++;
    sfea[o] = j;
    sval[o] = c->fval[e];
  }

  double *W3 = (double *) R_alloc((size_t) J * p, sizeof(double)), *row = (double *) R_alloc((size_t) J, sizeof(double)), s3;
  for (int k = 0; k < p; k++) {
    re_get_row(c, B, k, row);
    double y = re_center(row, J, -1, c->d, 0, &s3);
    for (int j = 0; j < J; j++) W3[j + (size_t) J * k] = ok[j] ? re_w3(row[j], y, c->d) / s3 : 0;
  }

  int nb = (nc + WA_BLOCK - 1) / WA_BLOCK;
  int nt = threads_for(n_thr, (double) nc * (4.0 * G * J * p + (double) G * G), 1e6);
  WA.c = c; WA.mu = mu; WA.L = L; WA.Si = Si; WA.W3 = W3;
  WA.cbeg = cbeg; WA.cord = cord; WA.spos = spos; WA.sfea = sfea; WA.sval = sval;
  WA.nc   = nc;
  WA.out  = (double *) R_alloc((size_t) nb * J * (p - 1), sizeof(double));
  WA.work = (double *) R_alloc((2 * (size_t) G + 2 * (size_t) p * J) * nt, sizeof(double));
  run_parallel(wa_worker, nt, nb < 100 ? 100 : nb);
  for (size_t e = 0; e < (size_t) J * (p - 1); e++) {
    double s = 0;
    for (int b = 0; b < nb; b++) s += WA.out[e + (size_t) J * (p - 1) * b];
    se[e] = ok[e % J] ? sqrt(s) : R_NaN;
  }
  vmaxset(vmax);
  return 1;
}



//======================================================
// feats: the features to fit, 1-based (those with
// counts); X: p x G, the distinct design rows; grp, clust:
// 0-based (clust NULL for none); ctl: c(constraint_param,
// tol, max_abs_coef, max_iters, penalize); tests: a T x 2
// integer matrix (design column, position in feats),
// 0-based. Returns list(B (p x J), z (n), se (J x (p -
// 1)), converged, iters, stat, null_converged, null_iters,
// algorithm (T: 0 augmented Lagrangian, 1 discrete, 2
// constraint sandwich)).
//======================================================
SEXP C_rademu (
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_feats, SEXP sexp_X, SEXP sexp_grp,
    SEXP sexp_clust, SEXP sexp_ctl, SEXP sexp_tests, SEXP sexp_n_threads ) {

  int n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;
  da_table_t tab;
  da_table_init(sexp_counts, sexp_margin, 0, 0, n_thr, &tab);

  re_t C, *c = &C;
  memset(c, 0, sizeof(re_t));
  int n = c->n = tab.n, J = c->J = length(sexp_feats), p = c->p = nrows(sexp_X), G = c->G = ncols(sexp_X);
  if (p > RE_MAXP || length(sexp_grp) != n) error("Unexpected design.");  // # nocov
  size_t GJ = (size_t) G * J, pJ = (size_t) p * J;
  const double *ctl = REAL(sexp_ctl);
  c->d         = ctl[0];
  c->tol       = ctl[1];
  c->max_abs   = ctl[2];
  c->max_iters = (int) ctl[3];
  c->penalize  = ctl[4] != 0;
  c->X    = REAL(sexp_X);
  c->grp  = INTEGER(sexp_grp);
  c->fpos = tab.fpos; c->fsam = tab.fsam; c->fval = tab.fval;
  c->feat = (int *) R_alloc((size_t) J, sizeof(int));
  for (int j = 0; j < J; j++) c->feat[j] = INTEGER(sexp_feats)[j] - 1;
  if (sexp_clust != R_NilValue) {
    c->clust = INTEGER(sexp_clust);
    for (int i = 0; i < n; i++) if (c->clust[i] >= c->nc) c->nc = c->clust[i] + 1;
  }
  re_basis(c, -1, &c->all);
  c->but = (basis_t *) R_alloc((size_t) p, sizeof(basis_t));
  for (int k = 1; k < p; k++) re_basis(c, k, c->but + k);

  c->T   = (double *) R_alloc((size_t) n, sizeof(double));
  c->TA  = (double *) R_alloc((size_t) n, sizeof(double));
  c->Tg  = (double *) R_alloc((size_t) G, sizeof(double));
  c->TAg = (double *) R_alloc((size_t) G, sizeof(double));
  c->ng  = (double *) R_alloc((size_t) G, sizeof(double));
  c->Yg  = (double *) R_alloc(GJ, sizeof(double));
  c->YA  = (double *) R_alloc(GJ, sizeof(double));
  c->P0  = (double *) R_alloc(GJ, sizeof(double));
  c->V   = (double *) R_alloc(GJ, sizeof(double));
  for (int i = 0; i < n; i++) c->T[i] = 0;
  for (int g = 0; g < G; g++) c->Tg[g] = c->ng[g] = 0;
  for (int i = 0; i < n; i++) c->ng[c->grp[i]]++;
  for (size_t e = 0; e < GJ; e++) c->Yg[e] = 0;
  int most = -1;
  double total = 0;
  for (int j = 0; j < J; j++) {
    int f = c->feat[j], m = 0;
    for (int e = c->fpos[f]; e < c->fpos[f + 1]; e++) {
      int i = c->fsam[e];
      c->T[i] += c->fval[e];
      c->Yg[c->grp[i] + (size_t) G * j] += c->fval[e];
      m += c->fval[e] > 0;
    }
    if (m > most) { most = m; c->ref = j; }
  }
  for (int i = 0; i < n; i++) { c->Tg[c->grp[i]] += c->T[i]; total += c->T[i]; }

  double *mu  = (double *) R_alloc(GJ, sizeof(double));
  double *lse = (double *) R_alloc(3 * (size_t) G, sizeof(double));
  double *L   = (double *) R_alloc(pJ * p, sizeof(double));
  int    *ok  = (int *)    R_alloc((size_t) J, sizeof(int));
  double *Si  = (double *) R_alloc((size_t) G * G, sizeof(double));

  int T = nrows(sexp_tests);
  const char *nms[] = {
    "B", "z", "se", "converged", "iters", "stat", "null_converged", "null_iters", "algorithm", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, nms));
  SEXP s_B  = allocMatrix(REALSXP, p, J);     SET_VECTOR_ELT(result, 0, s_B);
  SEXP s_z  = allocVector(REALSXP, n);        SET_VECTOR_ELT(result, 1, s_z);
  SEXP s_se = allocMatrix(REALSXP, J, p - 1); SET_VECTOR_ELT(result, 2, s_se);
  SEXP s_st = allocVector(REALSXP, T);        SET_VECTOR_ELT(result, 5, s_st);
  SEXP s_nc = allocVector(LGLSXP, T);         SET_VECTOR_ELT(result, 6, s_nc);
  SEXP s_ni = allocVector(INTSXP, T);         SET_VECTOR_ELT(result, 7, s_ni);
  SEXP s_al = allocVector(INTSXP, T);         SET_VECTOR_ELT(result, 8, s_al);
  double *B = REAL(s_B), *se = REAL(s_se);


  //----------------------------------------------------
  // The full fit: by turns the penalty at the current
  // coefficients and a few cycles of maximum likelihood
  // (all of it, for a design with a row per column).
  //----------------------------------------------------
  int converged = 0, iters = 0, any0 = 0;
  for (size_t e = 0; e < GJ; e++) if (c->Yg[e] == 0) any0 = 1;
  if (!c->penalize) {
    // radEmu asks for no zero count, not for no taxon absent from a row.
    double nnz = 0;
    for (int j = 0; j < J; j++) nnz += c->fpos[c->feat[j] + 1] - c->fpos[c->feat[j]];
    any0 = any0 || nnz < (double) n * J;
    re_set_table(c);
    if (G == p && !any0) { re_saturated(c, B); converged = iters = 1; }
    else {
      re_start(c, B);
      converged = re_micro(c, B, c->max_iters, mu, lse, n_thr) == 1;
    }
  }
  else {
    double *old = (double *) R_alloc(pJ, sizeof(double));
    c->c0 = 1e-3 * total / ((double) n * J);
    re_set_table(c);
    if (G != p) re_start(c, B);
    for (iters = 0; ; iters++) {
      if (iters) {
        memcpy(old, B, pJ * sizeof(double));
        if (!re_firth(c, B, mu, lse, L, ok, Si, n_thr)) break;  // # nocov: see re_arrow()
      }
      if (G == p) re_saturated(c, B);
      else if (re_micro(c, B, 5, mu, lse, n_thr) < 0) break;
      double diff = iters ? 0 : R_PosInf;
      for (size_t e = 0; e < pJ && iters; e++)
        if (fabs(B[e]) < c->max_abs && fabs(B[e] - old[e]) > diff) diff = fabs(B[e] - old[e]);
      if (iters > c->max_iters) break;
      if (diff < c->tol) { converged = 1; break; }
      R_CheckUserInterrupt();
    }
  }
  SET_VECTOR_ELT(result, 3, ScalarLogical(converged));
  SET_VECTOR_ELT(result, 4, ScalarInteger(iters));

  if (!re_wald(c, B, mu, lse, L, ok, Si, se, n_thr))              // # nocov start: see re_arrow()
    for (size_t e = 0; e < (size_t) J * (p - 1); e++) se[e] = R_NaN;  // # nocov end
  for (int i = 0; i < n; i++) REAL(s_z)[i] = fx_log(c->TA[i]) - lse[c->grp[i]];


  //----------------------------------------------------
  // The tests.
  //----------------------------------------------------
  if (T > 0) {
    // The taxon with the most values above 1, but for the reference.
    most = -1;
    for (int j = 0; j < J; j++) {
      if (j == c->ref) continue;
      int m = 0, f = c->feat[j], e = c->fpos[f];
      for (int i = 0; i < n; i++) {
        double y = re_added(c, i, j);
        if (e < c->fpos[f + 1] && c->fsam[e] == i) y += c->fval[e++];
        m += y > 1;
      }
      if (m > most) { most = m; c->ref2 = j; }
    }

    int nt = threads_for(n_thr, (double) T * J * G * p * 1000, 1e6);
    if (nt > T) nt = T;
    test_ws_t *ws = (test_ws_t *) R_alloc((size_t) nt, sizeof(test_ws_t));
    size_t big = GJ > pJ ? GJ : pJ;
    if (big < (size_t) p * G) big = (size_t) p * G;
    for (int t = 0; t < nt; t++) {
      test_ws_t *w = ws + t;
      w->B    = (double *) R_alloc(pJ,  sizeof(double));
      w->B1   = (double *) R_alloc(pJ,  sizeof(double));
      w->mu   = (double *) R_alloc(GJ,  sizeof(double));
      w->mu1  = (double *) R_alloc(pJ + big, sizeof(double));
      w->lse  = (double *) R_alloc(3 * (size_t) G, sizeof(double));
      w->row  = (double *) R_alloc((size_t) J, sizeof(double));
      w->row1 = (double *) R_alloc((size_t) J, sizeof(double));
      w->L    = (double *) R_alloc(pJ * p, sizeof(double));
      w->t    = (double *) R_alloc(pJ,  sizeof(double));
      w->cg   = (double *) R_alloc(5 * (size_t) G, sizeof(double));
      w->q    = (double *) R_alloc(big, sizeof(double));
      w->a    = (double *) R_alloc((size_t) n, sizeof(double));
      w->ac   = (double *) R_alloc((size_t) c->nc + 1, sizeof(double));
      w->f    = (double *) R_alloc(15 * (size_t) G, sizeof(double));
      w->A    = (double *) R_alloc(4 * (size_t) p * p, sizeof(double));
      w->logE = (double *) R_alloc((size_t) G, sizeof(double));
      w->set  = (int *)    R_alloc(2 * (size_t) J, sizeof(int));
      w->key  = (double *) R_alloc(2 * (size_t) J, sizeof(sw_key_t));
    }
    TE.c = c; TE.B = B; TE.ws = ws;
    TE.tk    = INTEGER(sexp_tests);
    TE.tj    = INTEGER(sexp_tests) + T;
    TE.alg   = J < 20 ? ALG_LAGRANGE : G == p && J < 150 ? ALG_DISCRETE : ALG_SANDWICH;
    TE.stat  = REAL(s_st);
    TE.conv  = LOGICAL(s_nc);
    TE.niter = INTEGER(s_ni);
    TE.used  = INTEGER(s_al);
    // In rounds, between which the user can interrupt.
    int round = ((double) GJ * J < 1e6 ? 32 : 4) * nt;
    for (int t0 = 0; t0 < T; t0 = TE.t1) {
      TE.next = t0;
      TE.t1   = t0 + round < T ? t0 + round : T;
      run_parallel(te_worker, nt, 100);
      R_CheckUserInterrupt();
    }
  }

  UNPROTECT(1);
  return result;
}


// The smoothed median of x.
SEXP C_rademu_center (SEXP sexp_x, SEXP sexp_d) {
  double s3;
  return ScalarReal(re_center(REAL(sexp_x), length(sexp_x), -1, asReal(sexp_d), 0, &s3));
}


// Each feature's sum over the samples of each column of W, an n x k matrix
// of 0 and 1: D x k.
SEXP C_rademu_group_sums (SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_W) {
  da_table_t tab;
  da_table_init(sexp_counts, sexp_margin, 0, 0, 1, &tab);
  int n = tab.n, D = tab.D, k = ncols(sexp_W);
  const double *W = REAL(sexp_W);
  SEXP out = PROTECT(allocMatrix(REALSXP, D, k));
  for (int h = 0; h < k; h++)
    for (int f = 0; f < D; f++) {
      double s = 0;
      for (int e = tab.fpos[f]; e < tab.fpos[f + 1]; e++) s += tab.fval[e] * W[tab.fsam[e] + (size_t) n * h];
      REAL(out)[f + (size_t) D * h] = s;
    }
  UNPROTECT(1);
  return out;
}
