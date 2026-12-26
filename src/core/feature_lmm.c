// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Linear mixed models with one random intercept, fitted by REML (or by
// maximum likelihood), for one design and many responses (features): for
// linda(), dirmult_lm(), maaslin2(), maaslin3() (REML), alpha_lm() and
// da_lm() (either).
//
//   y = X b + Z u + e,  u ~ N(0, s^2 t^2 I_J),  e ~ N(0, s^2 I_n),
//
// with Z the indicators of J groups (sizes n_j) and t the ratio of the
// random intercept's standard deviation to the residual's (lme4's theta).
// Written from Bates, Maechler, Bolker & Walker (2015, J. Stat. Softw.
// 67(1), the profiled REML criterion) and Kuznetsova, Brockhoff &
// Christensen (2017, J. Stat. Softw. 82(13), Satterthwaite's degrees of
// freedom from the variance parameters (t, s)); no lme4 or lmerTest code
// was read.
//
// With H = I + t^2 Z Z', block j of H^-1 is I - (t^2 / (1 + n_j t^2)) 1 1',
// so with c_j = n_j / (1 + n_j t^2), group means xbar_j, ybar_j and
// within-group centred Xc, yc:
//
//   M(t)  = X' H^-1 X = Xc'Xc + sum_j c_j xbar_j xbar_j'
//   X'H^-1 y          = Xc'yc + sum_j c_j ybar_j xbar_j
//   r2(t) = (y - X b)' H^-1 (y - X b)
//         = |yc - Xc b|^2 + sum_j c_j (ybar_j - xbar_j' b)^2
//
// (no subtraction of nearly equal terms), b = M^-1 X'H^-1 y, and the
// profiled REML deviance is
//
//   d(t) = sum_j log(1 + n_j t^2) + log|M| + (n - p)(1 + log(2 pi r2 / (n - p))).
//
// d is even in t, so its derivative is t h(t) with h analytic, and every
// minimum is t = 0 or a root of h where it goes from below 0 to above. h is
// followed upward from 0 by factors of 2 until nothing further can come, each
// such root is bracketed and made exact, and the estimate is the lowest of
// these minima and t = 0: the optimum itself, and not where a search stopped.
// (There can be two, 0 and one inside.)
//
// Some data have no estimate, and get NaN:
//
//   * The random intercept can't be told from the rest: every contrast of y
//     free of b has the same variance s^2 (1 + l t^2), so that d is flat in
//     t. By REML, when X spans the groups (two subjects, one in each arm), or
//     when nothing is left within groups and the l are equal (two samples of
//     one subject, one of each other, and as many coefficients).
//   * The residual variance's estimate is 0 (t is infinite): the fixed effects
//     fit exactly within the groups. By chance, or since there are no more
//     samples than groups and coefficients that vary within them; by REML d
//     is finite as t goes to infinity then, and t is estimated unless that
//     is the lowest value.
//
// lme4 warns of these fits ("Hessian is numerically singular", from its
// output) and returns the t that its search happened to stop at.
//
// Then s^2 = r2 / (n - p), Var(b) =
// s^2 M^-1, and for each coefficient k, Satterthwaite's
//
//   df_k = 2 V_kk^2 / (g' A g),  g = dV_kk / d(t, s),  A = 2 Hess^-1,
//
// with Hess the Hessian of the (unprofiled) REML deviance in (t, s), all
// derivatives analytic.
//
// Maximum likelihood (Bates et al. 2015, eq. 34, the profiled deviance):
//
//   d(t) = sum_j log(1 + n_j t^2) + n (1 + log(2 pi r2 / n)),
//
// without log|M| and with n for n - p; b and M are as above, s^2 = r2 / n
// and Var(b) = s^2 M^-1. Its derivative is again t h(t), and the Hessian in
// (t, s) of the unprofiled ML deviance (b profiled) drops log|M|'s second
// derivative and has n for n - p; at a singular fit (t = 0) Satterthwaite's
// df is then n, as lmerTest's for an ML fit.

#include "feature_lmm.h"
#include "stats.h"


//======================================================
// The design, once for all responses.
//======================================================
void lmm_design_init(lmm_design_t *d, const double *X, const int *grp, int n, int p, int J) {
  double *mem = (double *) mi_alloc(lmm_design_doubles(n, p, J), sizeof(double));
  lmm_design_init_mem(d, X, grp, n, p, J, mem, mi_alloc_sums((size_t) J));
}


// The same, in the caller's memory (lmm_design_doubles(n, p, J) doubles and
// J sums), so that worker threads can set up a design per response
// (maaslin3(), whose responses are observed in different samples).
size_t lmm_design_doubles(int n, int p, int J) {
  return (size_t) J + 2 * (size_t) J * p + 3 * (size_t) n * p + 4 * (size_t) p * p + 2 * (size_t) p + 4;
}


static int  chol(double *A, int p, double *logdet);
static void chol_solve(const double *L, int p, double *x);


// Columns made orthonormal one after the other (Gram and Schmidt, twice).
typedef struct {
  int     n, p, rank;
  double *Q;       // n x rank
  double *R;       // p x p: column k in them, for the columns at[] that they are of
  double *at;      // p
  double *b;       // p: a column in terms of those
} gs_t;

static void gs_init (gs_t *g, int n, int p, double *work) {   // work: n p + p^2 + 2 p doubles
  g->n  = n; g->p = p; g->rank = 0;
  g->Q  = work;  work += (size_t) n * p;
  g->R  = work;  work += (size_t) p * p;
  g->at = work;  work += p;
  g->b  = work;
}

// Column k, c: the share of its sum of squares that those before it leave.
static double gs_project (gs_t *g, int k, const double *c) {
  double *q = g->Q + (size_t) g->n * g->rank, *r = g->R + (size_t) g->p * k, was = 0, left = 0;
  for (int i = 0; i < g->n; i++) { q[i] = c[i]; was += c[i] * c[i]; }
  for (int a = 0; a < g->p; a++) r[a] = 0;
  for (int pass = 0; pass < 2; pass++)
    for (int a = 0; a < g->rank; a++) {
      const double *u = g->Q + (size_t) g->n * a;
      double dot = 0;
      for (int i = 0; i < g->n; i++) dot += u[i] * q[i];
      for (int i = 0; i < g->n; i++) q[i] -= dot * u[i];
      r[a] += dot;
    }
  for (int i = 0; i < g->n; i++) left += q[i] * q[i];
  return was > 0 ? left / was : 0;
}

// What was left, as the next of them.
static void gs_take (gs_t *g, int k) {
  double *q = g->Q + (size_t) g->n * g->rank, s = 0;
  for (int i = 0; i < g->n; i++) s += q[i] * q[i];
  s = sqrt(s);
  for (int i = 0; i < g->n; i++) q[i] /= s;
  g->R[g->rank + (size_t) g->p * k] = s;
  g->at[g->rank++] = k;
}

// The rest of column k, as b of the columns taken; and T's column k less b of theirs.
static void gs_solve (gs_t *g, int k, double *T) {
  const double *r = g->R + (size_t) g->p * k;
  for (int a = g->rank - 1; a >= 0; a--) {
    double v = r[a];
    for (int m = a + 1; m < g->rank; m++) v -= g->R[a + (size_t) g->p * (size_t) g->at[m]] * g->b[m];
    g->b[a] = v / g->R[a + (size_t) g->p * (size_t) g->at[a]];
  }
  for (int a = 0; a < g->rank; a++) for (int i = 0; i < g->p; i++) T[i + (size_t) g->p * k] -= g->b[a] * T[i + (size_t) g->p * (size_t) g->at[a]];
}


// A column that is almost those before it (a year, or a time in seconds, beside
// the intercept: 1e-6 or less of its sum of squares is its own) would leave M
// few right digits. It is replaced by what is its own. xt: n x p, the design
// then; the fits are of the design X T, T unit upper triangular. Returns whether
// any was; work: gs_init()'s.
static int lmm_condition (int n, int p, const double *X, double *xt, double *T, double *work) {
  gs_t g;
  int  any = 0;
  gs_init(&g, n, p, work);
  for (int k = 0; k < p; k++) {
    double *x = xt + (size_t) n * k;
    memcpy(x, X + (size_t) n * k, (size_t) n * sizeof(double));
    double share = gs_project(&g, k, x);
    if (!(share > 1e-28)) continue;   // # nocov (a design of full rank)
    if (share < 1e-6) {
      gs_solve(&g, k, T);
      for (int a = 0; a < g.rank; a++) {
        const double *u = xt + (size_t) n * (size_t) g.at[a];
        for (int i = 0; i < n; i++) x[i] -= g.b[a] * u[i];
      }
      gs_project(&g, k, x);
      any = 1;
    }
    gs_take(&g, k);
  }
  return any;
}


// How many combinations of the design's columns vary within groups (their
// rank, in the columns' order, with qr()'s tolerance). When others vary only as
// those do (a factor's level that is the rest of one, in the few groups that a
// feature has), they are made constant within groups by subtracting B of the
// first, in xc, xbar and T. At a large t the part of M within groups is t^2
// times that between them, which would be lost to it otherwise.
static int lmm_within (int n, int p, int J, const double *X, double *xbar, double *xc, double *T, int *mixed, double *work) {
  gs_t g;
  gs_init(&g, n, p, work);
  for (int k = 0; k < p && g.rank < n; k++) {
    const double *x = X + (size_t) n * k;
    double       *c = xc + (size_t) n * k, all = 0, was = 0;
    for (int i = 0; i < n; i++) { all += x[i] * x[i]; was += c[i] * c[i]; }
    if (!(was > 1e-14 * all)) continue;
    if (gs_project(&g, k, c) > 1e-14) { gs_take(&g, k); continue; }
    gs_solve(&g, k, T);
    for (int a = 0; a < g.rank; a++) for (int j = 0; j < J; j++) xbar[j + (size_t) J * k] -= g.b[a] * xbar[j + (size_t) J * (size_t) g.at[a]];
    for (int i = 0; i < n; i++) c[i] = 0;
    *mixed = 1;
  }
  return g.rank;
}


// Whether REML can't tell t when nothing is left within groups: whether the
// n - p contrasts' variances 1 + l t^2 are one, l being the eigenvalues other
// than 0 of S = Z'Z - Z'X (X'X)^-1 X'Z: (n - p) tr(S^2) = tr(S)^2.
// work: J p + p^2 doubles.
static int lmm_flat (int n, int p, int J, const double *nj, const double *xbar, const double *wxx, double *work) {
  double *M = work, *V = work + (size_t) p * p, ld, tr = 0, tr2 = 0;   // V: p x J, (X'X)^-1 X'Z
  for (int a = 0; a < p; a++) for (int c = 0; c < p; c++) {
    double v = wxx[a + (size_t) p * c];
    for (int j = 0; j < J; j++) v += nj[j] * xbar[j + (size_t) J * a] * xbar[j + (size_t) J * c];
    M[a + (size_t) p * c] = v;
  }
  if (!chol(M, p, &ld)) return 0;   // # nocov (a design of full rank)
  for (int j = 0; j < J; j++) {
    double *v = V + (size_t) p * j;
    for (int a = 0; a < p; a++) v[a] = nj[j] * xbar[j + (size_t) J * a];
    chol_solve(M, p, v);
  }
  for (int j = 0; j < J; j++) for (int k = 0; k <= j; k++) {
    double s = 0;
    for (int a = 0; a < p; a++) s -= nj[j] * xbar[j + (size_t) J * a] * V[a + (size_t) p * k];
    if (j == k) { s += nj[j]; tr += s; }
    tr2 += (j == k ? 1 : 2) * s * s;
  }
  return !((n - p) * tr2 > tr * tr * (1 + 1e-9));
}


void lmm_design_init_mem(
    lmm_design_t *d, const double *X, const int *grp, int n, int p, int J,
    double *mem, mi_sum_t *acc ) {

  d->n = n; d->p = p; d->J = J; d->grp = grp;

  double *nj   = mem;  mem += J;
  double *xbar = mem;  mem += (size_t) J * p;   // J x p
  double *xc   = mem;  mem += (size_t) n * p;   // n x p
  double *wxx  = mem;  mem += (size_t) p * p;
  double *T    = mem;  mem += (size_t) p * p;
  double *xt   = mem;  mem += (size_t) n * p;   // the design, conditioned

  for (int a = 0; a < p * p; a++) T[a] = a % (p + 1) == 0;
  int mixed = lmm_condition(n, p, X, xt, T, mem);

  for (int j = 0; j < J; j++) nj[j] = 0;
  for (int i = 0; i < n; i++) nj[grp[i]]++;

  for (int k = 0; k < p; k++) {
    const double *x = xt + (size_t) n * k;
    for (int j = 0; j < J; j++) xbar[j + (size_t) J * k] = 0;
    for (int j = 0; j < J; j++) acc[j] = (mi_sum_t) { 0, 0 };
    for (int i = 0; i < n; i++) mi_sum_add(&acc[grp[i]], x[i]);
    for (int j = 0; j < J; j++) xbar[j + (size_t) J * k] = mi_sum_div(acc[j], nj[j]);
    for (int i = 0; i < n; i++) xc[i + (size_t) n * k] = x[i] - xbar[grp[i] + (size_t) J * k];
  }
  int within = lmm_within(n, p, J, xt, xbar, xc, T, &mixed, mem);

  for (int a = 0; a < p; a++)
    for (int b = 0; b <= a; b++) {
      mi_sum_t s = { 0, 0 };
      const double *u = xc + (size_t) n * a, *v = xc + (size_t) n * b;
      for (int i = 0; i < n; i++) mi_sum_add(&s, u[i] * v[i]);
      wxx[a + (size_t) p * b] = wxx[b + (size_t) p * a] = mi_sum_get(s);
    }

  d->nj = nj; d->xbar = xbar; d->xc = xc; d->wxx = wxx;
  d->T = mixed ? T : NULL;
  d->left = n - J - within;
  d->flat = J + within <= p || (d->left <= 0 && n > p && lmm_flat(n, p, J, nj, xbar, wxx, mem));
}


size_t lmm_doubles(int n, int p, int J) {
  return (size_t) n + (size_t) J * 3 + (size_t) p * p * 8 + (size_t) p * 8 + 16;
}


//======================================================
// One response.
//======================================================
typedef struct {
  const lmm_design_t *d;
  double *yc;      // n: within-group centred y
  double *ybar;    // J
  double *wxy;     // p
  double *e;       // J: ybar_j - xbar_j' b
  double *M;       // p x p, then its Cholesky factor (lower)
  double *Mi;      // p x p inverse
  double *b;       // p
  double *t1, *t2, *t3, *t4;   // p x p scratch
  double *v;       // p scratch
  double  r2, rw, logdetM;   // rw: r2's part within groups
  int     ok;
  int     reml;    // 1: REML; 0: maximum likelihood
} lmm_work_t;


// Cholesky (lower, in place) of a p x p matrix; log determinant. 0 if not
// positive definite.
static int chol (double *A, int p, double *logdet) {
  double ld = 0;
  for (int j = 0; j < p; j++) {
    double s = A[j + (size_t) p * j];
    for (int k = 0; k < j; k++) s -= A[j + (size_t) p * k] * A[j + (size_t) p * k];
    if (!(s > 0)) return 0;
    double ljj = sqrt(s);
    A[j + (size_t) p * j] = ljj;
    ld += 2 * log(ljj);
    for (int i = j + 1; i < p; i++) {
      double t = A[i + (size_t) p * j];
      for (int k = 0; k < j; k++) t -= A[i + (size_t) p * k] * A[j + (size_t) p * k];
      A[i + (size_t) p * j] = t / ljj;
    }
  }
  *logdet = ld;
  return 1;
}


// Solves L L' x = b in place.
static void chol_solve (const double *L, int p, double *x) {
  for (int i = 0; i < p; i++) {
    double s = x[i];
    for (int k = 0; k < i; k++) s -= L[i + (size_t) p * k] * x[k];
    x[i] = s / L[i + (size_t) p * i];
  }
  for (int i = p - 1; i >= 0; i--) {
    double s = x[i];
    for (int k = i + 1; k < p; k++) s -= L[k + (size_t) p * i] * x[k];
    x[i] = s / L[i + (size_t) p * i];
  }
}


// M, b, e, r2 and log|M| at t. Returns 0 if M isn't positive definite.
static int lmm_eval (lmm_work_t *w, double t) {

  const lmm_design_t *d = w->d;
  int n = d->n, p = d->p, J = d->J;
  double t2 = t * t;

  for (int a = 0; a < p; a++) {
    w->b[a] = w->wxy[a];
    for (int c = 0; c <= a; c++) w->M[a + (size_t) p * c] = d->wxx[a + (size_t) p * c];
  }
  for (int j = 0; j < J; j++) {
    double cj = d->nj[j] / (1 + d->nj[j] * t2);
    for (int a = 0; a < p; a++) {
      double xa = d->xbar[j + (size_t) J * a];
      w->b[a] += cj * w->ybar[j] * xa;
      for (int c = 0; c <= a; c++) w->M[a + (size_t) p * c] += cj * xa * d->xbar[j + (size_t) J * c];
    }
  }
  for (int a = 0; a < p; a++) for (int c = 0; c < a; c++) w->M[c + (size_t) p * a] = w->M[a + (size_t) p * c];

  if (!chol(w->M, p, &w->logdetM)) return (w->ok = 0);
  chol_solve(w->M, p, w->b);

  mi_sum_t ss = { 0, 0 };
  for (int i = 0; i < n; i++) {
    double r = w->yc[i];
    for (int a = 0; a < p; a++) r -= d->xc[i + (size_t) n * a] * w->b[a];
    mi_sum_add(&ss, r * r);
  }
  w->rw = mi_sum_get(ss);
  for (int j = 0; j < J; j++) {
    double ej = w->ybar[j];
    for (int a = 0; a < p; a++) ej -= d->xbar[j + (size_t) J * a] * w->b[a];
    w->e[j] = ej;
    mi_sum_add(&ss, (d->nj[j] / (1 + d->nj[j] * t2)) * ej * ej);
  }
  w->r2 = mi_sum_get(ss);
  return (w->ok = w->r2 > 0 && mi_isfinite(w->r2));
}


static double lmm_dev (lmm_work_t *w, double t) {
  const lmm_design_t *d = w->d;
  if (!lmm_eval(w, t)) return INFINITY;
  mi_sum_t s = { 0, 0 };
  for (int j = 0; j < d->J; j++) mi_sum_add(&s, log1p(d->nj[j] * t * t));
  if (w->reml) {
    int np = d->n - d->p;
    return mi_sum_get(s) + w->logdetM + np * (1 + log(2 * M_PI * w->r2 / np));
  }
  int n = d->n;
  return mi_sum_get(s) + n * (1 + log(2 * M_PI * w->r2 / n));
}


// The inverse of M from its Cholesky factor, into Mi.
static void lmm_inverse (lmm_work_t *w) {
  int p = w->d->p;
  for (int c = 0; c < p; c++) {
    for (int a = 0; a < p; a++) w->v[a] = a == c;
    chol_solve(w->M, p, w->v);
    for (int a = 0; a < p; a++) w->Mi[a + (size_t) p * c] = w->v[a];
  }
}


// T A, in place, for A of m columns; v: p doubles.
static void lmm_back (const double *T, int p, double *A, int m, double *v) {
  for (int c = 0; c < m; c++) {
    double *x = A + (size_t) p * c;
    for (int a = 0; a < p; a++) { v[a] = 0; for (int k = 0; k < p; k++) v[a] += T[a + (size_t) p * k] * x[k]; }
    memcpy(x, v, (size_t) p * sizeof(double));
  }
}


// h(t) = d'(t) / t, at t (after lmm_eval(w, t)).
static double lmm_h (lmm_work_t *w, double t) {

  const lmm_design_t *d = w->d;
  int p = d->p, J = d->J, np = w->reml ? d->n - d->p : d->n;
  double t2 = t * t;

  if (w->reml) lmm_inverse(w);

  mi_sum_t s = { 0, 0 }, tr = { 0, 0 }, rr = { 0, 0 };
  for (int j = 0; j < J; j++) {
    double nj = d->nj[j], aj = 1 + nj * t2;
    double vj = 2 * nj * nj / (aj * aj);           // -c_j' / t
    mi_sum_add(&s, 2 * nj / aj);
    if (w->reml) {
      double q = 0;                           // xbar_j' Mi xbar_j
      for (int a = 0; a < p; a++) {
        double r = 0;
        for (int c = 0; c < p; c++) r += w->Mi[a + (size_t) p * c] * d->xbar[j + (size_t) J * c];
        q += r * d->xbar[j + (size_t) J * a];
      }
      mi_sum_add(&tr, -vj * q);
    }
    mi_sum_add(&rr, -vj * w->e[j] * w->e[j]);
  }
  return mi_sum_get(s) + mi_sum_get(tr) + np * mi_sum_get(rr) / w->r2;
}


// The root of h between lo and up, h(lo) < 0 <= h(up): the Illinois method,
// then bisection to the last bit.
static double lmm_root (lmm_work_t *w, double lo, double hlo, double up, double hup) {
  int side = 0;
  for (int k = 0; k < 300; k++) {
    if (hup == 0) return up;
    if (up - lo <= 4 * DBL_EPSILON * up) break;
    double m = (lo * hup - up * hlo) / (hup - hlo);
    if (!(m > lo && m < up) || k > 100) m = 0.5 * (lo + up);
    if (!lmm_eval(w, m)) return NAN;   // # nocov (it evaluates on either side)
    double hm = lmm_h(w, m);
    if (hm < 0) { lo = m; hlo = hm; if (side == -1) hup /= 2; side = -1; }
    else        { up = m; hup = hm; if (side == +1) hlo /= 2; side = +1; }
  }
  return 0.5 * (lo + up);
}


// The REML (or ML) estimate of t: the lowest of d's minima, NaN when there is
// none (see the top). A sum of squares of `small` or less is 0.
static double lmm_theta (lmm_work_t *w, double small) {

  const lmm_design_t *d = w->d;
  if (w->reml && d->flat) return NAN;

  // Within groups, at a t where only that counts; and at t = 0.
  lmm_eval(w, 1e8);
  double rw  = w->rw;
  int    end = d->left <= 0;       // d has a limit as t goes to infinity
  if (!(rw > small) && !(end && w->reml)) return NAN;
  double best = lmm_dev(w, 0), at = 0;
  if (!w->ok || !(w->r2 > small)) return NAN;

  double nmax = 1;
  for (int j = 0; j < d->J; j++) if (d->nj[j] > nmax) nmax = d->nj[j];
  double lo = 0, hlo = lmm_h(w, 0);
  int    np = w->reml ? d->n - d->p : d->n;

  for (double t = 0.125 / sqrt(nmax); t < 1e9; t *= 2) {
    if (!lmm_eval(w, t)) return NAN;   // # nocov (it evaluates at 0 and at 1e8)
    double h = lmm_h(w, t), between = w->r2 - w->rw;
    if (hlo < 0 && h >= 0) {
      double x = lmm_root(w, lo, hlo, t, h), dx = lmm_dev(w, x);
      if (dx < best) { best = dx; at = x; }
    }
    lo = t; hlo = h;
    // Beyond, d only rises: the groups' part of r2, which falls as 1 / t^2,
    // is too small to outweigh log(t^2); or it has come to its limit.
    if (end ? t > 1e4 : h > 0 && t > 1 && 4 * np * between < rw) break;
  }
  if (end && lmm_dev(w, lo) < best) return NAN;
  return at;
}


// What is no more than rounding of a sum of squares of y's residuals: 1e-16 of
// that about its mean, or 1e-28 of that of its values.
double lmm_nothing (const double *y, int n) {
  double   mean = mi_mean(y, (size_t) n, 0);
  mi_sum_t about = { 0, 0 }, all = { 0, 0 };
  for (int i = 0; i < n; i++) { mi_sum_add(&about, (y[i] - mean) * (y[i] - mean)); mi_sum_add(&all, y[i] * y[i]); }
  double a = 1e-16 * mi_sum_get(about), b = 1e-28 * mi_sum_get(all);
  return a > b ? a : b;
}


// Fits response y (n), at the REML estimate of t, or at `theta` when it is
// >= 0. Writes coef (p), vcov (p x p), df (p), and returns t; *sigma gets
// the residual standard deviation and *dev the REML criterion (lme4's
// REMLcrit()). NaN where there is no estimate (see the top).
double lmm_fit(
    const lmm_design_t *d, const double *y, double theta, double *mem,
    double *coef, double *vcov, double *df, double *sigma, double *dev ) {
  return lmm_fit_ext(d, y, theta, mem, coef, vcov, df, sigma, dev, NULL, NULL);
}


// lmm_fit(), and for contrasts of the coefficients (alpha_lm()): dvdt
// (p x p), the derivative of Var(b) = s^2 M^-1 in t, -s^2 M^-1 M' M^-1
// (its derivative in s is 2 V / s), and amat (3), A = 2 Hess^-1 as (A_tt,
// A_ts, A_ss), so that a contrast l b has Satterthwaite's df 2 (l'Vl)^2 /
// (g' A g) with g = (l' dvdt l, 2 l'Vl / s). Either may be NULL; NaN
// where not computed.
double lmm_fit_ext(
    const lmm_design_t *d, const double *y, double theta, double *mem,
    double *coef, double *vcov, double *df, double *sigma, double *dev,
    double *dvdt, double *amat ) {
  return lmm_fit_crit(d, y, theta, 1, mem, coef, vcov, df, sigma, dev, NULL, dvdt, amat);
}


// lmm_fit_ext() by REML (reml = 1) or maximum likelihood (0); *dev is then
// the REML criterion or the deviance (-2 log-likelihood), and *dev0
// (unless NULL) the same criterion at t = 0: the linear model's, for a
// likelihood-ratio test of the random intercept.
double lmm_fit_crit(
    const lmm_design_t *d, const double *y, double theta, int reml, double *mem,
    double *coef, double *vcov, double *df, double *sigma, double *dev,
    double *dev0, double *dvdt, double *amat ) {

  int n = d->n, p = d->p, J = d->J, np = reml ? n - p : n;
  lmm_work_t w;
  w.d    = d;
  w.reml = reml;
  w.yc   = mem;            mem += n;
  w.ybar = mem;            mem += J;
  w.e    = mem;            mem += J;
  w.wxy  = mem;            mem += p;
  w.b    = mem;            mem += p;
  w.v    = mem;            mem += p;
  w.M    = mem;            mem += (size_t) p * p;
  w.Mi   = mem;            mem += (size_t) p * p;
  w.t1   = mem;            mem += (size_t) p * p;
  w.t2   = mem;            mem += (size_t) p * p;
  w.t3   = mem;            mem += (size_t) p * p;
  w.t4   = mem;

  for (int k = 0; k < p; k++) { coef[k] = df[k] = NAN; for (int c = 0; c < p; c++) vcov[k + (size_t) p * c] = NAN; }
  if (dvdt) for (int k = 0; k < p * p; k++) dvdt[k] = NAN;
  if (amat) amat[0] = amat[1] = amat[2] = NAN;
  *sigma = NAN;
  *dev   = NAN;
  if (dev0) *dev0 = NAN;

  // Sums by group, compensated (Kahan; e holds the compensations).
  for (int j = 0; j < J; j++) { w.ybar[j] = 0; w.e[j] = 0; }
  for (int i = 0; i < n; i++) {
    int g = d->grp[i];
    double yv = y[i] - w.e[g];
    double t  = w.ybar[g] + yv;
    w.e[g] = (t - w.ybar[g]) - yv;
    w.ybar[g] = t;
  }
  for (int j = 0; j < J; j++) w.ybar[j] /= d->nj[j];
  for (int i = 0; i < n; i++) w.yc[i] = y[i] - w.ybar[d->grp[i]];
  for (int a = 0; a < p; a++) {
    mi_sum_t s = { 0, 0 };
    for (int i = 0; i < n; i++) mi_sum_add(&s, d->xc[i + (size_t) n * a] * w.yc[i]);
    w.wxy[a] = mi_sum_get(s);
  }

  double t = theta >= 0 ? theta : lmm_theta(&w, lmm_nothing(y, n));
  if (mi_isnan(t)) return NAN;
  *dev = lmm_dev(&w, t);
  if (!w.ok) return NAN;
  lmm_inverse(&w);

  double s2 = w.r2 / np, s = sqrt(s2);
  *sigma = s;

  //--------------------------------------------------------
  // Satterthwaite. M' and M'' (t1, t2), Mi M' Mi (t3).
  //--------------------------------------------------------
  double tt = t * t;
  mi_sum_t dHH = { 0, 0 }, r2p = { 0, 0 }, r2pp = { 0, 0 };
  for (int a = 0; a < p * p; a++) w.t1[a] = w.t2[a] = 0;
  for (int a = 0; a < p; a++) w.v[a] = 0;   // u = sum c_j' e_j xbar_j
  for (int j = 0; j < J; j++) {
    double nj = d->nj[j], aj = 1 + nj * tt;
    double c1 = -2 * t * nj * nj / (aj * aj);
    double c2 = 2 * nj * nj * (3 * nj * tt - 1) / (aj * aj * aj);
    mi_sum_add(&dHH, 2 * nj * (1 - nj * tt) / (aj * aj));
    mi_sum_add(&r2p, c1 * w.e[j] * w.e[j]);
    mi_sum_add(&r2pp, c2 * w.e[j] * w.e[j]);
    for (int a = 0; a < p; a++) {
      double xa = d->xbar[j + (size_t) J * a];
      w.v[a] += c1 * w.e[j] * xa;
      for (int c = 0; c < p; c++) {
        double xx = xa * d->xbar[j + (size_t) J * c];
        w.t1[a + (size_t) p * c] += c1 * xx;
        w.t2[a + (size_t) p * c] += c2 * xx;
      }
    }
  }
  // u' Mi u
  double uMu = 0;
  for (int a = 0; a < p; a++) for (int c = 0; c < p; c++)
    uMu += w.v[a] * w.Mi[a + (size_t) p * c] * w.v[c];
  mi_sum_add(&r2pp, -2 * uMu);

  // t4 = Mi M'; t3 = Mi M' Mi.
  for (int a = 0; a < p; a++) for (int c = 0; c < p; c++) {
    double q = 0;
    for (int k = 0; k < p; k++) q += w.Mi[a + (size_t) p * k] * w.t1[k + (size_t) p * c];
    w.t4[a + (size_t) p * c] = q;
  }
  for (int a = 0; a < p; a++) for (int c = 0; c < p; c++) {
    double q = 0;
    for (int k = 0; k < p; k++) q += w.t4[a + (size_t) p * k] * w.Mi[k + (size_t) p * c];
    w.t3[a + (size_t) p * c] = q;
  }
  double trMM2 = 0, trMiM1sq = 0;
  for (int a = 0; a < p; a++) for (int k = 0; k < p; k++) {
    trMM2    += w.Mi[a + (size_t) p * k] * w.t2[k + (size_t) p * a];
    trMiM1sq += w.t4[a + (size_t) p * k] * w.t4[k + (size_t) p * a];
  }

  // Back to the design's own columns: b = T b~, Var(b) = T V~ T'.
  if (d->T) {
    lmm_back(d->T, p, w.b, 1, w.v);
    double *both[2] = { w.Mi, w.t3 };
    for (int m = 0; m < 2; m++) for (int side = 0; side < 2; side++) {
      lmm_back(d->T, p, both[m], p, w.v);
      for (int a = 0; a < p; a++) for (int c = 0; c < a; c++) {
        double v = both[m][a + (size_t) p * c];
        both[m][a + (size_t) p * c] = both[m][c + (size_t) p * a];
        both[m][c + (size_t) p * a] = v;
      }
    }
  }
  for (int k = 0; k < p; k++) {
    coef[k] = w.b[k];
    for (int c = 0; c < p; c++) vcov[k + (size_t) p * c] = s2 * w.Mi[k + (size_t) p * c];
  }
  if (dvdt) for (int k = 0; k < p * p; k++) dvdt[k] = -s2 * w.t3[k];

  double Dtt = mi_sum_get(dHH) + (reml ? trMM2 - trMiM1sq : 0) + mi_sum_get(r2pp) / s2;
  double Dts = -2 * mi_sum_get(r2p) / (s2 * s);
  double Dss = -2.0 * np / s2 + 6 * w.r2 / (s2 * s2);
  double det = Dtt * Dss - Dts * Dts;
  if (dev0) *dev0 = lmm_dev(&w, 0);   // last: it leaves w at t = 0
  if (!(det != 0) || !mi_isfinite(det)) return t;
  // A = 2 Hess^-1
  double Att =  2 * Dss / det, Ats = -2 * Dts / det, Ass = 2 * Dtt / det;
  if (amat) { amat[0] = Att; amat[1] = Ats; amat[2] = Ass; }

  for (int k = 0; k < p; k++) {
    double V  = vcov[k + (size_t) p * k];
    double gt = -s2 * w.t3[k + (size_t) p * k];
    double gs = 2 * s * w.Mi[k + (size_t) p * k];
    double q  = gt * gt * Att + 2 * gt * gs * Ats + gs * gs * Ass;
    df[k] = q > 0 ? 2 * V * V / q : NAN;
  }

  return t;
}


//======================================================
// For the tests and linda()'s adaptive choice: each column
// of Y (n x m) fitted to X (n x p) with random intercepts
// by `groups` (1-based codes), at the REML estimates, or at
// `theta` (one per column) if not NULL. Fills s_coef, s_se
// and s_df (m x p), s_th (theta), s_sg (sigma) and s_dev
// (the deviance) (m), and s_vc (m x p x p).
//======================================================
void feature_lmm_fits(
    int n, int p, int m, const double *X, const double *Y, const int *groups,
    const double *theta, double *s_coef, double *s_se, double *s_df, double *s_th,
    double *s_sg, double *s_vc, double *s_dev ) {

  int *grp = (int *) mi_alloc((size_t) n, sizeof(int));
  int J = 0;
  for (int i = 0; i < n; i++) { grp[i] = groups[i] - 1; if (grp[i] + 1 > J) J = grp[i] + 1; }

  lmm_design_t d;
  lmm_design_init(&d, X, grp, n, p, J);

  double *mem  = (double *) mi_alloc(lmm_doubles(n, p, J), sizeof(double));
  double *coef = (double *) mi_alloc((size_t) p, sizeof(double));
  double *df   = (double *) mi_alloc((size_t) p, sizeof(double));
  double *vc   = (double *) mi_alloc((size_t) p * p, sizeof(double));

  for (int c = 0; c < m; c++) {
    double sigma, dev;
    double th = !theta ? -1 : theta[c];
    double t  = lmm_fit(&d, Y + (size_t) n * c, th, mem, coef, vc, df, &sigma, &dev);
    s_dev[c] = dev;
    s_th[c] = t;
    s_sg[c] = sigma;
    for (int k = 0; k < p; k++) {
      s_coef[c + (size_t) m * k] = coef[k];
      s_se[c + (size_t) m * k]   = sqrt(vc[k + (size_t) p * k]);
      s_df[c + (size_t) m * k]   = df[k];
      for (int l = 0; l < p; l++)
        s_vc[c + (size_t) m * (k + (size_t) p * l)] = vc[k + (size_t) p * l];
    }
  }
}
