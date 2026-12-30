// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Negative binomial (NB) generalized linear models as edgeR fits them,
// shared by edger() (item 93) and batch_combat_seq() (item 99): the unit
// deviance, GLM fits with offsets at a given dispersion, leverages, the
// Cox-Reid adjusted profile likelihood (APL), the common dispersion that
// maximizes the APL summed over features, average log CPM, and the exact
// mean and variance of the NB unit deviance (edgeR v4's bias adjustment).
//
// Clean room: written from McCarthy, Chen & Smyth (2012, NAR 40:4288),
// Cox & Reid (1987), Chen et al. (2025, NAR 53:gkaf018: "the df and the
// scaling factor are chosen to match the first two moments ... of the
// unit deviances exactly"), and edgeR's documentation (glmfit.Rd, mglm.Rd,
// adjustedProfileLik.Rd, dispCoxReid.Rd, estimateGLMCommonDisp.Rd,
// aveLogCPM.Rd, addPriorCount.Rd, nbinomUnitDeviance.Rd); edgeR (GPL) was
// run for its outputs only, never read. What the documentation leaves
// open was settled from edgeR 5.0.0's outputs (plans/edger.md, item 93).
//
// Interface (declared in mieco_core.h; every function may run in threads,
// given its own scratch memory, except where noted):
//
//   egl_design_init(d, X, n, p)   the design (n x p, column-major, full
//                                 rank): detects one-way layouts (exactly
//                                 p distinct rows), whose fits are per
//                                 group. Main thread (R_alloc).
//   egl_work_doubles(n, p)        scratch size for the functions below.
//   egl_unit_dev(y, mu, phi)      2 [y log(y / mu) - (y + 1/phi) log((1 +
//                                 phi y) / (1 + phi mu))], accurate as phi
//                                 -> 0 (the Poisson deviance at phi = 0).
//   egl_fit(d, y, off, phi, beta, mu, work)
//                                 the maximum likelihood fit of log(mu) =
//                                 X beta + off at dispersion phi: Newton per
//                                 group for one-way designs (mu = 0 for a
//                                 group with no counts), else Fisher scoring
//                                 with Levenberg damping. Returns the
//                                 iterations (-1: not converged). beta may
//                                 be NULL.
//   egl_leverage(d, mu, phi, h, work)
//                                 the hat values of the fit's working
//                                 weights mu / (1 + phi mu).
//   egl_apl(d, y, off, phi, work) the Cox-Reid APL at phi: the NB log
//                                 likelihood of the fit minus half the log
//                                 determinant of X'WX (a zero pivot counts
//                                 as 1e-20, as edgeR).
//   egl_common_disp(d, G, Y, off, n_threads)
//                                 the dispersion phi = t^4 maximizing the
//                                 APL summed over G features (Y: G x n,
//                                 off: n), t in [0, 4^(1/4)] by Brent's
//                                 method (tol 1e-5), as dispCoxReid().
//                                 Main thread (it starts the workers).
//   egl_ave_log_cpm(y, n, L, prior, phi)
//                                 aveLogCPM(): prior counts prior * L_i /
//                                 mean(L) added, library sizes L_i + 2
//                                 prior_i, the one-group fit at phi, as
//                                 log2 counts per million.
//   egl_dev_moments(m, phi, E, V) the exact mean and variance of the unit
//                                 deviance of Y ~ NB(m, phi) at (m, phi),
//                                 by summing the distribution (its far
//                                 tails by Gauss-Legendre quadrature with
//                                 an Euler-Maclaurin correction).
//   egl_mtab_*                    a table of those moments in m for one
//                                 phi (Chebyshev interpolation in log m),
//                                 to about 1e-13: built on the main thread
//                                 (panels in parallel), read by threads.

#include "mieco_core.h"
#include "special.h"



//======================================================
// The design.
//======================================================
void egl_design_init (egl_design_t *d, const double *X, int n, int p) {

  d->n = n; d->p = p; d->X = X;
  d->grp  = (int *)    mi_alloc((size_t) n + 1, sizeof(int));
  d->ginv = (double *) mi_alloc((size_t) p * p + 1, sizeof(double));
  d->xtx  = (double *) mi_alloc((size_t) p * p + 1, sizeof(double));

  // Distinct rows.
  int *first = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  int ng = 0;
  for (int i = 0; i < n; i++) {
    int g = -1;
    for (int k = 0; k < ng && g < 0; k++) {
      int same = 1, r = first[k];
      for (int j = 0; j < p && same; j++)
        if (X[i + (size_t) n * j] != X[r + (size_t) n * j]) same = 0;
      if (same) g = k;
    }
    if (g < 0) { first[ng] = i; g = ng++; }
    d->grp[i] = g;
  }

  // One-way: as many distinct rows as columns, and they are independent
  // (their p x p matrix inverts).
  d->oneway = 0;
  d->ngrp   = ng;
  if (ng == p) {
    double *A = (double *) mi_alloc((size_t) p * p, sizeof(double));
    for (int k = 0; k < p; k++)
      for (int j = 0; j < p; j++) A[k + (size_t) p * j] = X[first[k] + (size_t) n * j];
    // Gauss-Jordan with partial pivoting: ginv = A^-1, so that beta =
    // ginv b maps the groups' log means b to coefficients.
    double *I = d->ginv;
    for (int k = 0; k < p * p; k++) I[k] = 0;
    for (int k = 0; k < p; k++) I[k + (size_t) p * k] = 1;
    int ok = 1;
    for (int c = 0; c < p && ok; c++) {
      int piv = c;
      for (int r = c + 1; r < p; r++) if (fabs(A[r + (size_t) p * c]) > fabs(A[piv + (size_t) p * c])) piv = r;
      if (fabs(A[piv + (size_t) p * c]) < 1e-10) { ok = 0; break; }
      if (piv != c)
        for (int j = 0; j < p; j++) {
          double t = A[c + (size_t) p * j]; A[c + (size_t) p * j] = A[piv + (size_t) p * j]; A[piv + (size_t) p * j] = t;
          t = I[c + (size_t) p * j]; I[c + (size_t) p * j] = I[piv + (size_t) p * j]; I[piv + (size_t) p * j] = t;
        }
      double dv = A[c + (size_t) p * c];
      for (int j = 0; j < p; j++) { A[c + (size_t) p * j] /= dv; I[c + (size_t) p * j] /= dv; }
      for (int r = 0; r < p; r++) {
        if (r == c) continue;
        double f = A[r + (size_t) p * c];
        if (f == 0) continue;
        for (int j = 0; j < p; j++) { A[r + (size_t) p * j] -= f * A[c + (size_t) p * j]; I[r + (size_t) p * j] -= f * I[c + (size_t) p * j]; }
      }
    }
    // Now I = A^-1, but A's rows map coefficients to groups: b = A beta,
    // so beta = A^-1 b.
    d->oneway = ok;
  }

  // X'X, for the starting values of general fits.
  for (int j = 0; j < p; j++)
    for (int k = 0; k < p; k++) {
      mi_sum_t s = { 0, 0 };
      for (int i = 0; i < n; i++) mi_sum_add(&s, X[i + (size_t) n * j] * X[i + (size_t) n * k]);
      d->xtx[j + (size_t) p * k] = mi_sum_get(s);
    }
}


size_t egl_work_doubles (int n, int p) {
  return 8 * (size_t) n + 6 * (size_t) p * p + 8 * (size_t) p + 16;
}



//======================================================
// The unit deviance.
//======================================================
double egl_unit_dev (double y, double mu, double phi) {
  if (!(mu > 0)) return (y > 0) ? INFINITY : 0;
  if (phi * y > 1 && phi * mu > 1) {
    // y, mu >> r = 1/phi: -r log(y/mu) - (y + r) log1p(r (mu - y) / (y
    // (mu + r))), without the cancellation of the other form's terms.
    double r = 1 / phi, L = log1p((y - mu) / mu);
    double dv = 2 * (-r * L - (y + r) * log1p(r * (mu - y) / (y * (mu + r))));
    return dv > 0 ? dv : 0;
  }
  double a = (y > 0) ? y * log1p((y - mu) / mu) : 0;
  double b;
  if (phi > 0) b = (y + 1 / phi) * log1p((y - mu) / (mu + 1 / phi));
  else         b = y - mu;
  double dv = 2 * (a - b);
  return dv > 0 ? dv : 0;
}


// The unit deviance at mean m0 less that at m1, for a likelihood ratio: taken
// from the two means' ratio, so that a ratio near 0 is as exact as another
// (the difference of the two deviances has only their own digits).
double egl_dev_gain (double y, double m1, double m0, double phi) {
  if (!(m1 > 0) || !(m0 > 0)) return egl_unit_dev(y, m0, phi) - egl_unit_dev(y, m1, phi);
  double u = m1 - m0, a = y > 0 ? y * log1p(u / m0) : 0;
  if (!(phi > 0)) return 2 * (a - u);
  double r = 1 / phi;
  if (phi * y > 1) return 2 * ((y + r) * log1p(r * u / (m0 * (m1 + r))) - r * log1p(u / m0));
  return 2 * (a - (y + r) * log1p(u / (m0 + r)));
}


// The NB log density at y (whole or fractional) with mean mu > 0 or 0.
static double egl_logdens (double y, double mu, double phi) {
  if (!(mu > 0)) return (y > 0) ? (-INFINITY) : 0;
  if (!(phi > 0)) return (y > 0 ? y * log(mu) : 0) - mu - sp_lgamma(y + 1);
  if (y == floor(y) && y <= 1e6) return nb_logdens(y, mu, phi, NAN);
  double r = 1 / phi, g;
  if (phi * (y + 1) * (y + 1) < 1e-4) {
    // lgamma(y + r) - lgamma(r) + y log(phi), by its series in 1 / r.
    double t1 = y * (y - 1) / 2, t2 = y * (y - 1) * (2 * y - 1) / 12;
    g = t1 * phi - t2 * phi * phi + t1 * t1 / 3 * phi * phi * phi;
  }
  else g = sp_lgamma(y + r) - sp_lgamma(r) + y * log(phi);
  return g - sp_lgamma(y + 1) + y * log(mu) - (y + r) * log1p(phi * mu);
}



//======================================================
// Small dense linear algebra (p x p, column-major).
//======================================================

// Cholesky of the p x p positive definite A (lower, in place). Pivots
// below rel times the largest diagonal become `floor` (and are counted).
// Returns the log determinant.
static double egl_chol (double *A, int p, double rel, double floor, int *n_floored) {
  double dmax = 0;
  for (int j = 0; j < p; j++) if (A[j + (size_t) p * j] > dmax) dmax = A[j + (size_t) p * j];
  double ld = 0;
  if (n_floored) *n_floored = 0;
  for (int j = 0; j < p; j++) {
    double s = A[j + (size_t) p * j];
    for (int k = 0; k < j; k++) s -= A[j + (size_t) p * k] * A[j + (size_t) p * k];
    double piv = s;
    if (!(piv > rel * dmax)) { piv = floor; if (n_floored) (*n_floored)++; }
    double l = sqrt(piv);
    A[j + (size_t) p * j] = l;
    ld += log(piv);
    for (int i = j + 1; i < p; i++) {
      double t = A[i + (size_t) p * j];
      for (int k = 0; k < j; k++) t -= A[i + (size_t) p * k] * A[j + (size_t) p * k];
      A[i + (size_t) p * j] = t / l;
    }
  }
  return ld;
}

// Solves L L' x = b (L from egl_chol), in place.
static void egl_chol_solve (const double *L, int p, double *b) {
  for (int i = 0; i < p; i++) {
    double s = b[i];
    for (int k = 0; k < i; k++) s -= L[i + (size_t) p * k] * b[k];
    b[i] = s / L[i + (size_t) p * i];
  }
  for (int i = p - 1; i >= 0; i--) {
    double s = b[i];
    for (int k = i + 1; k < p; k++) s -= L[k + (size_t) p * i] * b[k];
    b[i] = s / L[i + (size_t) p * i];
  }
}



//======================================================
// GLM fits.
//======================================================

// One group's log mean b (mu_i = exp(b + off_i)): Newton's method on the
// score sum (y - mu) / (1 + phi mu). -Inf when the group has no counts.
static double egl_fit_group (
    const double *y, const double *off, const int *rows, int m,
    const double *phi, int ps ) {

  mi_sum_t sy = { 0, 0 }, se = { 0, 0 };
  for (int k = 0; k < m; k++) { mi_sum_add(&sy, y[rows[k]]); mi_sum_add(&se, exp(off[rows[k]])); }
  if (!(mi_sum_get(sy) > 0)) return (-INFINITY);
  double b = log(mi_sum_div(sy, mi_sum_get(se)));
  for (int it = 0; it < 100; it++) {
    mi_sum_t u = { 0, 0 }, inf = { 0, 0 };
    for (int k = 0; k < m; k++) {
      int i = rows[k];
      double ph = phi[(size_t) i * ps];
      double mu = exp(b + off[i]), v = 1 + ph * mu;
      mi_sum_add(&u, (y[i] - mu) / v);
      mi_sum_add(&inf, mu * (1 + ph * y[i]) / (v * v));
    }
    double step = mi_sum_div(u, mi_sum_get(inf));
    b += step;
    if (fabs(step) < 1e-13 * (1 + fabs(b))) break;
  }
  return b;
}


static double egl_dev (const double *y, const double *mu, int n, const double *phi, int ps) {
  mi_sum_t s = { 0, 0 };
  for (int i = 0; i < n; i++) mi_sum_add(&s, egl_unit_dev(y[i], mu[i], phi[(size_t) i * ps]));
  return mi_sum_get(s);
}


int egl_fit (
    const egl_design_t *d, const double *y, const double *off, double phi,
    double *beta, double *mu, double *work ) {
  return egl_fit_from(d, y, off, phi, NULL, beta, mu, work);
}


static int egl_fit_core (
    const egl_design_t *d, const double *y, const double *off,
    const double *phi, int ps, const double *start, double *beta, double *mu,
    double *work );

// As egl_fit(), starting from the coefficients `start` (p, finite) when
// given (a warm start; one-way layouts need none). start may be beta.
int egl_fit_from (
    const egl_design_t *d, const double *y, const double *off, double phi,
    const double *start, double *beta, double *mu, double *work ) {
  return egl_fit_core(d, y, off, &phi, 0, start, beta, mu, work);
}


// As egl_fit_from(), with a dispersion per observation (phis: n), as
// glmFit() with a dispersion matrix (batch_combat_seq()).
int egl_fit_phis (
    const egl_design_t *d, const double *y, const double *off, const double *phis,
    const double *start, double *beta, double *mu, double *work ) {
  return egl_fit_core(d, y, off, phis, 1, start, beta, mu, work);
}


// The fit; observation i's dispersion is phi[i * ps].
static int egl_fit_core (
    const egl_design_t *d, const double *y, const double *off,
    const double *phi, int ps, const double *start, double *beta, double *mu,
    double *work ) {

  int n = d->n, p = d->p;
  const double *X = d->X;

  if (d->oneway) {
    int    *rows = (int *) (work + 4 * (size_t) n);   // n ints fit in n doubles
    double *b    = work;                               // p
    for (int g = 0; g < p; g++) {
      int m = 0;
      for (int i = 0; i < n; i++) if (d->grp[i] == g) rows[m++] = i;
      b[g] = egl_fit_group(y, off, rows, m, phi, ps);
    }
    for (int i = 0; i < n; i++) mu[i] = mi_isfinite(b[d->grp[i]]) ? exp(b[d->grp[i]] + off[i]) : 0;
    if (beta)
      for (int j = 0; j < p; j++) {
        double s = 0;
        for (int g = 0; g < p; g++) s += d->ginv[j + (size_t) p * g] * b[g];
        beta[j] = s;
      }
    return 1;
  }

  double *bt  = work;                        // p: current coefficients
  double *bn  = bt  + p;                     // p: trial
  double *U   = bn  + p;                     // p: score
  double *del = U   + p;                     // p
  double *I   = del + p;                     // p x p information
  double *A   = I   + (size_t) p * p;        // p x p damped
  double *mt  = A   + (size_t) p * p;        // n: trial means
  double *eta = mt  + n;                     // n

  // Start: the null model's rate, as least squares coefficients.
  mi_sum_t sy = { 0, 0 }, se = { 0, 0 };
  for (int i = 0; i < n; i++) { mi_sum_add(&sy, y[i]); mi_sum_add(&se, exp(off[i])); }
  if (!(mi_sum_get(sy) > 0)) {
    for (int i = 0; i < n; i++) mu[i] = 0;
    if (beta) for (int j = 0; j < p; j++) beta[j] = NAN;
    return 1;
  }
  int warm = start != NULL;
  for (int j = 0; warm && j < p; j++) warm = mi_isfinite(start[j]);
  if (warm) memcpy(bt, start, (size_t) p * sizeof(double));
  else {
    double lr = log(mi_sum_div(sy, mi_sum_get(se)));
    for (int j = 0; j < p; j++) {
      mi_sum_t s = { 0, 0 };
      for (int i = 0; i < n; i++) mi_sum_add(&s, X[i + (size_t) n * j]);
      bt[j] = mi_sum_get(s) * lr;
    }
    memcpy(A, d->xtx, (size_t) p * p * sizeof(double));
    egl_chol(A, p, 1e-12, 1e-20, NULL);
    egl_chol_solve(A, p, bt);
  }

  for (int i = 0; i < n; i++) {
    double s = off[i];
    for (int j = 0; j < p; j++) s += X[i + (size_t) n * j] * bt[j];
    eta[i] = fmin(s, 700);
    mu[i]  = exp(eta[i]);
  }
  double dev = egl_dev(y, mu, n, phi, ps);
  double lambda = 0;
  int it, conv = 0;

  for (it = 1; it <= 250 && !conv; it++) {

    // Score and information.
    for (int j = 0; j < p; j++) {
      mi_sum_t s = { 0, 0 };
      for (int i = 0; i < n; i++) mi_sum_add(&s, X[i + (size_t) n * j] * (y[i] - mu[i]) / (1 + phi[(size_t) i * ps] * mu[i]));
      U[j] = mi_sum_get(s);
      for (int k = 0; k <= j; k++) {
        mi_sum_t t = { 0, 0 };
        for (int i = 0; i < n; i++)
          mi_sum_add(&t, X[i + (size_t) n * j] * X[i + (size_t) n * k] * (mu[i] / (1 + phi[(size_t) i * ps] * mu[i])));
        I[j + (size_t) p * k] = I[k + (size_t) p * j] = mi_sum_get(t);
      }
    }

    // Levenberg-damped steps until the deviance does not increase.
    int accepted = 0;
    for (int tries = 0; tries < 40 && !accepted; tries++) {
      memcpy(A, I, (size_t) p * p * sizeof(double));
      for (int j = 0; j < p; j++) A[j + (size_t) p * j] *= 1 + lambda;
      int nf;
      egl_chol(A, p, 1e-14, 1e-300, &nf);
      memcpy(del, U, (size_t) p * sizeof(double));
      if (nf == 0) egl_chol_solve(A, p, del);
      else { lambda = (lambda == 0) ? 1e-6 : lambda * 10; continue; }  // # nocov: damping makes it positive definite

      for (int j = 0; j < p; j++) bn[j] = bt[j] + del[j];
      for (int i = 0; i < n; i++) {
        double s = off[i];
        for (int j = 0; j < p; j++) s += X[i + (size_t) n * j] * bn[j];
        mt[i] = exp(fmin(s, 700));
      }
      double dn = egl_dev(y, mt, n, phi, ps);
      if (dn <= dev + 1e-13 * (fabs(dev) + 1)) {
        accepted = 1;
        double g = 0;
        for (int j = 0; j < p; j++) g += del[j] * U[j];
        if (g < 1e-8 * (dev + 1) || dev - dn < 1e-14 * (dev + 1)) conv = 1;
        memcpy(bt, bn, (size_t) p * sizeof(double));
        memcpy(mu, mt, (size_t) n * sizeof(double));
        dev = dn;
        lambda = (lambda < 1e-10) ? 0 : lambda / 10;
      }
      else lambda = (lambda == 0) ? 1e-6 : lambda * 10;
    }
    if (!accepted) break;          // # nocov: no descent direction left
  }

  // Those steps go by the expected information, and near the end gain by a
  // factor: where they stop is as good as the rule that stops them, which left a
  // coefficient of an outlying count 2e-5 off at a large dispersion. The last ones
  // are Newton's, by the observed information (always positive definite), whose
  // digits double, until they gain no more. (Where a group has no counts, and its
  // mean goes to 0 by a factor of e each time, one is all.)
  double gain = INFINITY;
  for (int k = 0; k < 20; k++) {
    for (int j = 0; j < p; j++) {
      mi_sum_t s = { 0, 0 };
      for (int i = 0; i < n; i++) mi_sum_add(&s, X[i + (size_t) n * j] * (y[i] - mu[i]) / (1 + phi[(size_t) i * ps] * mu[i]));
      U[j] = del[j] = mi_sum_get(s);
      for (int l = 0; l <= j; l++) {
        mi_sum_t t = { 0, 0 };
        for (int i = 0; i < n; i++) {
          double q = 1 + phi[(size_t) i * ps] * mu[i];
          mi_sum_add(&t, X[i + (size_t) n * j] * X[i + (size_t) n * l] * (mu[i] * (1 + phi[(size_t) i * ps] * y[i]) / (q * q)));
        }
        A[j + (size_t) p * l] = A[l + (size_t) p * j] = mi_sum_get(t);
      }
    }
    int nf;
    egl_chol(A, p, 1e-14, 1e-300, &nf);
    if (nf) break;
    egl_chol_solve(A, p, del);
    double g = 0;
    for (int j = 0; j < p; j++) g += del[j] * U[j];
    if (!(g < 0.01 * gain) || !(g > 0)) break;
    gain = g;
    for (int j = 0; j < p; j++) bt[j] += del[j];
    for (int i = 0; i < n; i++) {
      double s = off[i];
      for (int j = 0; j < p; j++) s += X[i + (size_t) n * j] * bt[j];
      mu[i] = exp(fmin(s, 700));
    }
  }

  if (beta) memcpy(beta, bt, (size_t) p * sizeof(double));
  return conv ? it - 1 : -1;
}



//======================================================
// Leverages: h_i = w_i x_i' (X'WX)^-1 x_i.
//======================================================
void egl_leverage (
    const egl_design_t *d, const double *mu, double phi, double *h, double *work ) {

  int n = d->n, p = d->p;
  const double *X = d->X;

  if (d->oneway) {
    double *sw = work;
    for (int g = 0; g < p; g++) sw[g] = 0;
    for (int i = 0; i < n; i++) sw[d->grp[i]] += mu[i] / (1 + phi * mu[i]);
    for (int i = 0; i < n; i++) {
      double w = mu[i] / (1 + phi * mu[i]);
      h[i] = (sw[d->grp[i]] > 0) ? w / sw[d->grp[i]] : 0;
    }
    return;
  }

  double *A = work, *v = A + (size_t) p * p;
  for (int j = 0; j < p; j++)
    for (int k = 0; k <= j; k++) {
      mi_sum_t t = { 0, 0 };
      for (int i = 0; i < n; i++)
        mi_sum_add(&t, X[i + (size_t) n * j] * X[i + (size_t) n * k] * (mu[i] / (1 + phi * mu[i])));
      A[j + (size_t) p * k] = A[k + (size_t) p * j] = mi_sum_get(t);
    }
  egl_chol(A, p, 1e-14, 1e-300, NULL);
  for (int i = 0; i < n; i++) {
    double w = mu[i] / (1 + phi * mu[i]);
    if (!(w > 0)) { h[i] = 0; continue; }
    // |L^-1 x_i|^2 w_i.
    double s2 = 0;
    for (int j = 0; j < p; j++) {
      double s = X[i + (size_t) n * j];
      for (int k = 0; k < j; k++) s -= A[j + (size_t) p * k] * v[k];
      v[j] = s / A[j + (size_t) p * j];
      s2 += v[j] * v[j];
    }
    h[i] = s2 * w;
  }
}



//======================================================
// The Cox-Reid adjusted profile likelihood.
//======================================================
double egl_apl (
    const egl_design_t *d, const double *y, const double *off, double phi,
    double *work ) {
  return egl_apl_from(d, y, off, phi, NULL, work);
}


// As egl_apl(), the fit warm-started from beta (p; in and out) when given.
double egl_apl_from (
    const egl_design_t *d, const double *y, const double *off, double phi,
    double *beta, double *work ) {

  int n = d->n, p = d->p;
  double *mu = work + egl_work_doubles(n, p) - 2 * (size_t) n - (size_t) p * p - 4;
  double *A  = mu + n;
  egl_fit_from(d, y, off, phi, beta, beta, mu, work);

  mi_sum_t ll = { 0, 0 };
  for (int i = 0; i < n; i++) mi_sum_add(&ll, egl_logdens(y[i], mu[i], phi));

  const double *X = d->X;
  for (int j = 0; j < p; j++)
    for (int k = 0; k <= j; k++) {
      mi_sum_t t = { 0, 0 };
      for (int i = 0; i < n; i++)
        mi_sum_add(&t, X[i + (size_t) n * j] * X[i + (size_t) n * k] * (mu[i] / (1 + phi * mu[i])));
      A[j + (size_t) p * k] = A[k + (size_t) p * j] = mi_sum_get(t);
    }
  double ld = egl_chol(A, p, 1e-10, 1e-20, NULL);
  return mi_sum_get(ll) - 0.5 * ld;
}



// The slope of egl_apl() in phi, all of it: the log-likelihood's at the fitted
// means (which are its maximum, so that their own movement counts for nothing),
// less half the trace of the information's, sum_i h_i (e_i - mu_i) / (1 + phi mu_i)
// / 2, with h the leverages and e_i = x_i'b' how the linear predictors move: J b' =
// -X'[(y - mu) mu / (1 + phi mu)^2], J = X'diag(mu (1 + phi y) / (1 + phi mu)^2) X. A
// column that egl_apl() finds dependent, at nearly no counts, has no part in either.
static double egl_apl_slope (
    const egl_design_t *d, const double *y, const double *off, double phi, double *work ) {

  int n = d->n, p = d->p, *out;
  const double *X = d->X;
  double *mu = work + 5 * (size_t) n + 4 * (size_t) p + 2 * (size_t) p * p;
  double *A  = mu + n, *J = A + (size_t) p * p, *b = J + (size_t) p * p, *v = b + p;
  egl_fit(d, y, off, phi, NULL, mu, work);

  double r = 1 / phi;
  mi_sum_t t = { 0, 0 };
  for (int i = 0; i < n; i++) if (mu[i] > 0) {
    double q = phi * mu[i];
    mi_sum_add(&t, r * r * (log1p(q) - sp_digamma_diff(r, y[i])));
    mi_sum_add(&t, r * (y[i] - mu[i]) / (1 + q));
  }

  // The information's Cholesky factor, as egl_apl()'s, and J, of the columns that
  // are left.
  out = (int *) (v + p);
  double dmax = 0;
  for (int j = 0; j < p; j++) for (int k = 0; k <= j; k++) {
    mi_sum_t a = { 0, 0 }, c = { 0, 0 };
    for (int i = 0; i < n; i++) {
      double q = 1 + phi * mu[i], xx = X[i + (size_t) n * j] * X[i + (size_t) n * k] * mu[i] / q;
      mi_sum_add(&a, xx);
      mi_sum_add(&c, xx * (1 + phi * y[i]) / q);
    }
    A[j + (size_t) p * k] = mi_sum_get(a);
    J[j + (size_t) p * k] = mi_sum_get(c);
    if (j == k && A[j + (size_t) p * j] > dmax) dmax = A[j + (size_t) p * j];
  }
  for (int j = 0; j < p; j++) {
    double s = A[j + (size_t) p * j], u = J[j + (size_t) p * j];
    for (int k = 0; k < j; k++) { s -= A[j + (size_t) p * k] * A[j + (size_t) p * k]; u -= J[j + (size_t) p * k] * J[j + (size_t) p * k]; }
    out[j] = !(s > 1e-10 * dmax) || !(u > 0);
    s = out[j] ? 1 : sqrt(s);
    u = out[j] ? 1 : sqrt(u);
    A[j + (size_t) p * j] = s;
    J[j + (size_t) p * j] = u;
    for (int i = j + 1; i < p; i++) {
      double a = A[i + (size_t) p * j], c = J[i + (size_t) p * j];
      for (int k = 0; k < j; k++) { a -= A[i + (size_t) p * k] * A[j + (size_t) p * k]; c -= J[i + (size_t) p * k] * J[j + (size_t) p * k]; }
      A[i + (size_t) p * j] = out[j] ? 0 : a / s;
      J[i + (size_t) p * j] = out[j] ? 0 : c / u;
    }
    if (out[j]) for (int k = 0; k < j; k++) A[j + (size_t) p * k] = J[j + (size_t) p * k] = 0;
  }

  for (int j = 0; j < p; j++) {
    mi_sum_t s = { 0, 0 };
    for (int i = 0; i < n && !out[j]; i++) {
      double q = 1 + phi * mu[i];
      mi_sum_add(&s, -X[i + (size_t) n * j] * (y[i] - mu[i]) * mu[i] / (q * q));
    }
    b[j] = mi_sum_get(s);
  }
  egl_chol_solve(J, p, b);

  for (int i = 0; i < n; i++) if (mu[i] > 0) {
    double move = 0, h = 0, q = 1 + phi * mu[i];
    for (int j = 0; j < p; j++) {
      if (!out[j]) move += X[i + (size_t) n * j] * b[j];
      double s = out[j] ? 0 : X[i + (size_t) n * j];
      for (int k = 0; k < j; k++) s -= A[j + (size_t) p * k] * v[k];
      v[j] = s / A[j + (size_t) p * j];
      h += v[j] * v[j];
    }
    mi_sum_add(&t, -0.5 * h * mu[i] / q * (move - mu[i]) / q);
  }
  return mi_sum_get(t);
}



//======================================================
// The common dispersion (dispCoxReid()): maximize the
// summed APL over phi = t^4, t in [0, 4^(1/4)]. edgeR's
// search by values stops at 1e-5 of t, and on a flat
// sum anywhere within that; here the maximum is made
// exact by the slope's zero (eb_top()). At an end (0: no
// more than Poisson's variance; or 4), where edgeR's
// search does; and at 0's too where the maximum is no
// higher than there but for rounding (a phi of 1e-8).
//======================================================
typedef struct {
  const egl_design_t *d;
  int           G;
  const double *Y, *off;
  double        phi;
  double       *apl;            // G
  double       *work;           // per thread
  size_t        wsz;
  int           n_threads, slope;
} egl_cd_t;

static egl_cd_t EGL_CD;

static void *egl_cd_worker (void *arg) {
  int ti = ((worker_t *) arg)->i, nt = ((worker_t *) arg)->n;
  const egl_cd_t *s = &EGL_CD;
  int n = s->d->n;
  double *w = s->work + (size_t) ti * (s->wsz + n);
  double *y = w + s->wsz;
  for (int g = ti; g < s->G; g += nt) {
    for (int i = 0; i < n; i++) y[i] = s->Y[g + (size_t) s->G * i];
    s->apl[g] = s->slope ? egl_apl_slope(s->d, y, s->off, s->phi, w) : egl_apl(s->d, y, s->off, s->phi, w);
  }
  return NULL;
}

static double egl_cd_sum (double t, egl_cd_t *s, int slope) {
  s->phi   = t * t * t * t;
  s->slope = slope;
  int nt = threads_for(s->n_threads, (double) s->G * s->d->n * (s->d->p + 2) * 8, 1e6);
  run_parallel(egl_cd_worker, nt, s->G < 100 ? 100 : s->G);
  mi_sum_t tot = { 0, 0 };
  for (int g = 0; g < s->G; g++) mi_sum_add(&tot, s->apl[g]);
  return mi_sum_get(tot);
}
static double egl_cd_obj   (double t, void *ctx) { return -egl_cd_sum(t, ctx, 0); }
static double egl_cd_slope (double t, void *ctx) { return egl_cd_sum(t, ctx, 1); }
static double egl_cd_end   (double t, void *ctx) { (void) ctx; return t; }

double egl_common_disp (
    const egl_design_t *d, int G, const double *Y, const double *off,
    int n_threads ) {

  egl_cd_t *s = &EGL_CD;
  s->d = d; s->G = G; s->Y = Y; s->off = off;
  s->n_threads = n_threads < 1 ? 1 : n_threads;
  s->wsz  = egl_work_doubles(d->n, d->p);
  s->apl  = (double *) mi_alloc((size_t) G + 1, sizeof(double));
  s->work = (double *) mi_alloc((size_t) s->n_threads * (s->wsz + d->n), sizeof(double));
  double t = eb_fmin(egl_cd_obj, s, 0, sqrt(2.0), 1e-3);
  if (t < 0.01 || !eb_top(egl_cd_slope, s, &t, 2e-3, 0.01, sqrt(2.0))) t = eb_fmin(egl_cd_obj, s, 0, sqrt(2.0), 1e-5);
  if (t < 0.03) {
    double end = eb_fmin(egl_cd_end, NULL, 0, sqrt(2.0), 1e-5), at = egl_cd_obj(end, s);
    if (!(egl_cd_obj(t, s) < at - 1e-11 * (1 + fabs(at)))) t = end;
  }
  return t * t * t * t;
}



//======================================================
// aveLogCPM() of one feature.
//======================================================
double egl_ave_log_cpm (
    const double *y, int n, const double *L, double prior, double phi ) {

  mi_sum_t ml = { 0, 0 };
  for (int i = 0; i < n; i++) mi_sum_add(&ml, L[i]);
  double mL = mi_sum_div(ml, n);
  mi_sum_t sy = { 0, 0 }, se = { 0, 0 };
  for (int i = 0; i < n; i++) {
    double pc = prior * L[i] / mL;
    mi_sum_add(&sy, y[i] + pc);
    mi_sum_add(&se, L[i] + 2 * pc);
  }
  double b = log(mi_sum_div(sy, mi_sum_get(se)));
  for (int it = 0; it < 100; it++) {
    mi_sum_t u = { 0, 0 }, inf = { 0, 0 };
    for (int i = 0; i < n; i++) {
      double pc = prior * L[i] / mL;
      double yy = y[i] + pc;
      double mu = exp(b) * (L[i] + 2 * pc), v = 1 + phi * mu;
      mi_sum_add(&u, (yy - mu) / v);
      mi_sum_add(&inf, mu * (1 + phi * yy) / (v * v));
    }
    double step = mi_sum_div(u, mi_sum_get(inf));
    b += step;
    if (fabs(step) < 1e-13 * (1 + fabs(b))) break;
  }
  return (b + log(1e6)) / M_LN2;
}



//======================================================
// The exact mean and variance of the unit deviance
// d(Y; m, phi) for Y ~ NB(m, phi) (Var = m + phi m^2).
//
// The probabilities relative to the mode come from the
// ratio p(y + 1) / p(y) = q (y + r) / (y + 1), r = 1 /
// phi, q = m / (m + r), within exact stretches: 0 ..
// 4095, and 2048 either side of the mode. Beyond those,
// the sums over whole y are integrals of the continuous
// extension (lgamma) by 8-point Gauss-Legendre on blocks
// of growing width, with the Euler-Maclaurin correction
// (f'(a) - f'(b)) / 24 for the midpoint rule.
//======================================================

static const double EGL_GLX[4] = {
  0.1834346424956498049394761, 0.5255324099163289858177390,
  0.7966664774136267395915539, 0.9602898564975362316835609 };
static const double EGL_GLW[4] = {
  0.3626837833783619829651504, 0.3137066458778872873379622,
  0.2223810344533744705443560, 0.1012285362903762591525314 };

typedef struct { double m, r, lq, lbase, sd; int pois; } egl_nb_t;

// Stirling's series remainder: lgamma(x) - ((x - 1/2) log x - x + log(2
// pi) / 2), for x >= 10.
static double egl_stirling (double x) {
  double f = 1 / (x * x);
  return (1.0 / 12 + f * (-1.0 / 360 + f * (1.0 / 1260 + f * (-1.0 / 1680 +
          f * (1.0 / 1188 + f * (-691.0 / 360360 + f * (1.0 / 156))))))) / x;
}

// lgamma(t + r) - lgamma(t + 1), without the cancellation of the
// difference for large t: (t + 1/2) log1p((r - 1) / (t + 1)) + (r - 1)
// log(t + r) - (r - 1) and the series' difference.
static double egl_lgdiff (double t, double r) {
  if (t + 1 < 10 || t + r < 10) return sp_lgamma(t + r) - sp_lgamma(t + 1);
  return (t + 0.5) * log1p((r - 1) / (t + 1)) + (r - 1) * log(t + r) - (r - 1) +
         egl_stirling(t + r) - egl_stirling(t + 1);
}

// log p(t) - log p(mode), any real t >= 0.
static double egl_lp (const egl_nb_t *s, double t) {
  double L;
  if (s->pois) L = t * log(s->m) - sp_lgamma(t + 1);
  else         L = egl_lgdiff(t, s->r) + t * s->lq;
  return L - s->lbase;
}

static void egl_quad_add (const egl_nb_t *s, double phi, double t, mi_sum_t *S) {
  double p = exp(egl_lp(s, t));
  if (!(p > 0)) return;
  double d = egl_unit_dev(t, s->m, phi);
  mi_sum_add(&S[0], p); mi_sum_add(&S[1], p * d); mi_sum_add(&S[2], p * d * d);
}

// f'(t) of the three summands, by a central difference.
static void egl_quad_deriv (const egl_nb_t *s, double phi, double t, double *F) {
  mi_sum_t a[3] = { { 0, 0 } }, b[3] = { { 0, 0 } };
  egl_quad_add(s, phi, t + 0.5, a);
  egl_quad_add(s, phi, t - 0.5, b);
  for (int k = 0; k < 3; k++) F[k] = a[k].s - b[k].s;
}

// Adds sum_{y = ya}^{yb} f(y) (yb = Inf: the whole tail) by quadrature.
static void egl_quad (
    const egl_nb_t *s, double phi, double ya, double yb, mi_sum_t *S ) {

  double a = ya - 0.5, b = yb + 0.5;
  mi_sum_t I[3] = { { 0, 0 } };
  double t0 = a;
  int right = !mi_isfinite(yb);
  for (int it = 0; it < 100000; it++) {
    double h = fmax(16, fmin(t0 / 16, s->sd / 4));
    double t1 = right ? t0 + h : fmin(t0 + h, b);
    double c = (t0 + t1) / 2, hw = (t1 - t0) / 2;
    double B[3] = { 0, 0, 0 };
    for (int k = 0; k < 4; k++) {
      mi_sum_t u[3] = { { 0, 0 } }, v[3] = { { 0, 0 } };
      egl_quad_add(s, phi, c - hw * EGL_GLX[k], u);
      egl_quad_add(s, phi, c + hw * EGL_GLX[k], v);
      for (int j = 0; j < 3; j++) B[j] += EGL_GLW[k] * (u[j].s + v[j].s) * hw;
    }
    for (int j = 0; j < 3; j++) mi_sum_add(&I[j], B[j]);
    t0 = t1;
    if (!right && t0 >= b) break;
    if (right && t0 > s->m && B[0] < 1e-19 * (S[0].s + I[0].s)) break;
  }
  double Fa[3], Fb[3] = { 0, 0, 0 };
  egl_quad_deriv(s, phi, a, Fa);
  if (!right) egl_quad_deriv(s, phi, b, Fb);
  for (int j = 0; j < 3; j++) { mi_sum_add(&S[j], mi_sum_get(I[j])); mi_sum_add(&S[j], (Fa[j] - Fb[j]) / 24); }
}

// Adds f(y) for whole y from y0 stepping by dir (+1 or -1) up to y1
// (inclusive), from the relative probability p0 at y0. Stops early once
// the terms are negligible and falling. Returns the last y added.
static double egl_exact (
    const egl_nb_t *s, double phi, double y0, double y1, int dir, double p0,
    mi_sum_t *S ) {

  double y = y0, p = p0;
  for (;;) {
    double d = egl_unit_dev(y, s->m, phi);
    mi_sum_add(&S[0], p); mi_sum_add(&S[1], p * d); mi_sum_add(&S[2], p * d * d);
    if (y == y1) break;
    double pn;
    if (dir > 0) pn = s->pois ? p * s->m / (y + 1) : p * exp(s->lq) * (y + s->r) / (y + 1);
    else         pn = s->pois ? p * y / s->m       : p * y / (exp(s->lq) * (y - 1 + s->r));
    y += dir;
    p = pn;
    if (p < 1e-20 * S[0].s && ((dir > 0 && y > s->m) || (dir < 0 && y < s->m))) {
      // The rest of this direction is negligible.
      return NAN;
    }
  }
  return y;
}

// p(y - 1) / p(y).
static double egl_back (const egl_nb_t *s, double y) {
  return s->pois ? y / s->m : y / (exp(s->lq) * (y - 1 + s->r));
}

void egl_dev_moments (double m, double phi, double *E, double *V) {

  if (!(m > 0)) { *E = 0; *V = 0; return; }
  egl_nb_t s;
  s.m = m;
  s.pois = !(phi > 0) || phi < 1e-14;
  s.r  = s.pois ? INFINITY : 1 / phi;
  s.lq = s.pois ? 0 : -log1p(s.r / m);          // log(m / (m + r))
  s.sd = sqrt(m + (s.pois ? 0 : phi) * m * m);
  double mode = s.pois ? floor(m) : (s.r > 1 ? floor(m * (s.r - 1) / s.r) : 0);
  s.lbase = 0;
  s.lbase = egl_lp(&s, mode);

  const double W = 2048, B0 = 4096;
  mi_sum_t S[3] = { { 0, 0 } };

  if (mode <= B0 + W) {
    double hi = mode + W;
    double end = egl_exact(&s, phi, mode, hi, +1, 1, S);
    if (mode > 0) egl_exact(&s, phi, mode - 1, 0, -1, egl_back(&s, mode), S);
    if (!mi_isnan(end)) egl_quad(&s, phi, hi + 1, INFINITY, S);
  }
  else if (s.sd > 8 * W) {
    // Wide: smooth on the scale of whole counts beyond B0, the mode's
    // neighbourhood included (and a stretch around the mode could not be
    // summed for means beyond 2^53).
    egl_quad(&s, phi, B0, INFINITY, S);
    double p0 = exp(egl_lp(&s, B0 - 1));
    if (p0 > 0) egl_exact(&s, phi, B0 - 1, 0, -1, p0, S);
  }
  else {
    double lo = mode - W, hi = mode + W;
    double end = egl_exact(&s, phi, mode, hi, +1, 1, S);
    double beg = egl_exact(&s, phi, mode - 1, lo, -1, egl_back(&s, mode), S);
    if (!mi_isnan(end)) egl_quad(&s, phi, hi + 1, INFINITY, S);
    if (!mi_isnan(beg)) {
      egl_quad(&s, phi, B0, lo - 1, S);
      double p0 = exp(egl_lp(&s, B0 - 1));
      if (p0 > 1e-20 * S[0].s) egl_exact(&s, phi, B0 - 1, 0, -1, p0, S);
    }
  }

  double e  = mi_sum_get(S[1]) / mi_sum_get(S[0]);
  double e2 = mi_sum_get(S[2]) / mi_sum_get(S[0]);
  *E = e;
  *V = e2 - e * e;
}



//======================================================
// A table of the moments in m for one phi: Chebyshev
// interpolation of log E and log V in u = log m on
// panels of width EGL_H, from EGL_DEG + 1 exact values
// each; m below EGL_MLO directly.
//======================================================
#define EGL_H     0.5
#define EGL_DEG   22
#define EGL_MLO   1e-5
#define EGL_KMIN  (-24)
#define EGL_KMAX  80

void egl_mtab_init (egl_mtab_t *t, double phi) {
  int np = EGL_KMAX - EGL_KMIN + 1;
  t->phi  = phi;
  t->have = (int *)    mi_alloc((size_t) np, sizeof(int));
  t->cf   = (double *) mi_alloc((size_t) np * 2 * (EGL_DEG + 1), sizeof(double));
  for (int k = 0; k < np; k++) t->have[k] = 0;
}

typedef struct {
  egl_mtab_t *t;
  int        *todo, n_todo;
  double     *vals;        // n_todo x 2 x (DEG + 1)
} egl_mt_job_t;

static egl_mt_job_t EGL_MT;

static void *egl_mt_worker (void *arg) {
  int ti = ((worker_t *) arg)->i, nt = ((worker_t *) arg)->n;
  const egl_mt_job_t *j = &EGL_MT;
  int D1 = EGL_DEG + 1;
  int total = j->n_todo * D1;
  for (int z = ti; z < total; z += nt) {
    int pi = z / D1, k = z % D1;
    int panel = j->todo[pi];
    double u0 = panel * EGL_H, u1 = u0 + EGL_H;
    double c  = cos(M_PI * (k + 0.5) / D1);
    double u  = (u0 + u1) / 2 + (u1 - u0) / 2 * c;
    double E, V;
    egl_dev_moments(exp(u), j->t->phi, &E, &V);
    j->vals[(size_t) pi * 2 * D1 + k]      = log(E);
    j->vals[(size_t) pi * 2 * D1 + D1 + k] = log(V);
  }
  return NULL;
}

void egl_mtab_need (egl_mtab_t *t, double mlo, double mhi, int n_threads) {
  if (!(mhi > 0)) return;
  if (!(mlo > EGL_MLO)) mlo = EGL_MLO;
  if (mlo > mhi) return;
  int k0 = (int) floor(log(mlo) / EGL_H), k1 = (int) floor(log(mhi) / EGL_H);
  if (k0 < EGL_KMIN) k0 = EGL_KMIN;
  if (k1 > EGL_KMAX) k1 = EGL_KMAX;
  int D1 = EGL_DEG + 1;

  int *todo = (int *) mi_alloc((size_t) (k1 - k0 + 1) + 1, sizeof(int));
  int nt = 0;
  for (int k = k0; k <= k1; k++) if (!t->have[k - EGL_KMIN]) todo[nt++] = k;
  if (nt == 0) return;

  EGL_MT.t = t; EGL_MT.todo = todo; EGL_MT.n_todo = nt;
  EGL_MT.vals = (double *) mi_alloc((size_t) nt * 2 * D1, sizeof(double));
  int nthr = threads_for(n_threads < 1 ? 1 : n_threads, (double) nt * D1 * 2e4, 1e6);
  run_parallel(egl_mt_worker, nthr, nt * D1 < 100 ? 100 : nt * D1);

  // Chebyshev coefficients (the discrete cosine transform of the values).
  for (int pi = 0; pi < nt; pi++) {
    int k = todo[pi];
    for (int w = 0; w < 2; w++) {
      const double *v = EGL_MT.vals + (size_t) pi * 2 * D1 + (size_t) w * D1;
      double *c = t->cf + ((size_t) (k - EGL_KMIN) * 2 + w) * D1;
      for (int j = 0; j < D1; j++) {
        mi_sum_t s = { 0, 0 };
        for (int i = 0; i < D1; i++) mi_sum_add(&s, v[i] * cos(M_PI * j * (i + 0.5) / D1));
        c[j] = mi_sum_get(s) * 2 / D1;
      }
      c[0] /= 2;
    }
    t->have[k - EGL_KMIN] = 1;
  }
}

void egl_mtab_get (const egl_mtab_t *t, double m, double *E, double *V) {
  if (!(m > 0)) { *E = 0; *V = 0; return; }
  double u = log(m);
  int k = (int) floor(u / EGL_H);
  if (m < EGL_MLO || k < EGL_KMIN || k > EGL_KMAX || !t->have[k - EGL_KMIN]) {
    egl_dev_moments(m, t->phi, E, V);
    return;
  }
  int D1 = EGL_DEG + 1;
  double u0 = k * EGL_H;
  double x = 2 * (u - u0) / EGL_H - 1;
  double out[2];
  for (int w = 0; w < 2; w++) {
    const double *c = t->cf + ((size_t) (k - EGL_KMIN) * 2 + w) * D1;
    double b1 = 0, b2 = 0;
    for (int j = D1 - 1; j >= 1; j--) { double b0 = 2 * x * b1 - b2 + c[j]; b2 = b1; b1 = b0; }
    out[w] = x * b1 - b2 + c[0];
  }
  *E = exp(out[0]);
  *V = exp(out[1]);
}
