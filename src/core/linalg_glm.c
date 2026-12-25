// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Generalized linear models by iteratively reweighted least squares, as R's
// glm.fit() gives them.
//
// Clean room: R's code was not read. Written from McCullagh and Nelder
// (1989), Generalized Linear Models, 2nd ed., section 2.5; from R's help
// pages (?glm, ?glm.control: the starting values, `epsilon`, `maxit`, the
// convergence rule |dev - dev_old| / (|dev| + 0.1) < epsilon, the tolerance
// of the decomposition, `boundary`); and from glm.fit()'s results, which
// settled the order of the operations (plans/core_linalg.md).
//
// The deviance is the one sum here that isn't the BLAS's, and is compensated
// (sum.h), as R's sum() is where it adds in extended precision.

#include "linalg_loops.h"


//======================================================
// Families.
//======================================================

// Outside +-30, probabilities a unit of rounding from 0 and 1.
static double logit_inv (double eta) {
  double e = eta < -30 ? DBL_EPSILON : (eta > 30 ? 1 / DBL_EPSILON : exp(eta));
  return e / (1 + e);
}
static double logit_mu_eta (double eta) {
  if (eta > 30 || eta < -30) return DBL_EPSILON;
  double e = exp(eta);
  return e / ((1 + e) * (1 + e));
}
static double logit_link (double mu) { return log(mu / (1 - mu)); }
static double binom_var  (double mu) { return mu * (1 - mu); }
static double binom_dev  (double y, double mu, double w) {
  double a = y != 0 ? y * log(y / mu) : 0;
  double b = y != 1 ? (1 - y) * log((1 - y) / (1 - mu)) : 0;
  return 2 * w * (a + b);
}
static double binom_start (double y, double w) { return (w * y + 0.5) / (w + 1); }
static int    binom_valid (double mu)          { return mi_isfinite(mu) && mu > 0 && mu < 1; }

const la_family_t la_binomial_logit = {
  logit_inv, logit_mu_eta, binom_var, logit_link, binom_dev, binom_start, binom_valid, 1 };

static double same       (double x)           { return x; }
static double one        (double x)           { (void) x; return 1; }
static double square     (double mu)          { return mu * mu; }
static double gamma_dev  (double y, double mu, double w) {
  return -2 * w * (log(y == 0 ? 1 : y / mu) - (y - mu) / mu);
}
static double gamma_start (double y, double w) { (void) w; return y; }
static int    positive    (double mu)          { return mi_isfinite(mu) && mu > 0; }

const la_family_t la_gamma_identity = {
  same, one, square, same, gamma_dev, gamma_start, positive, 0 };


//======================================================
// The fit.
//======================================================

size_t la_glm_wlen(int n, int p) {
  return 2 * (size_t) n * p + 3 * (size_t) n + 5 * (size_t) p + 1;
}

// A response with no weight counts as 0 (binomial), which its working
// residual shows.
static double response (const la_glm_t *g, int i) {
  return g->family->binomial && g->weights && g->weights[i] == 0 ? 0 : g->y[i];
}

// eta = offset + X b, and mu; 0 if a mean isn't valid.
static int predict (la_glm_t *g, const double *b) {
  int n = g->n, valid = 1;
  for (int i = 0; i < n; i++) g->eta[i] = 0;
  for (int j = 0; j < g->p; j++) la_axpy(n, b[j], g->x + (size_t) n * j, g->eta);
  for (int i = 0; i < n; i++) {
    if (g->offset) g->eta[i] += g->offset[i];
    g->mu[i] = g->family->linkinv(g->eta[i]);
    if (!mi_isfinite(g->eta[i]) || (g->family->valid_mu && !g->family->valid_mu(g->mu[i]))) valid = 0;
  }
  return valid;
}

// mu2: the means of the two samples that stand beside each one (g->both), or
// NULL where they are its own.
static double deviance (const la_glm_t *g, const double *mu2) {
  mi_sum_t s = { 0, 0 };
  for (int i = 0; i < g->n; i++)
    mi_sum_add(&s, g->family->dev_resid(response(g, i), g->mu[i], g->weights ? g->weights[i] : 1));
  if (g->both > 0)
    for (int i = 0; i < g->n; i++) {
      mi_sum_add(&s, g->family->dev_resid(1, mu2 ? mu2[0] : g->mu[i], g->both));
      mi_sum_add(&s, g->family->dev_resid(0, mu2 ? mu2[1] : g->mu[i], g->both));
    }
  return mi_sum_get(s);
}

// The working weight and response of such a sample, its own and theirs in
// one: least squares has the same normal equations either way.
static void add_both (const la_glm_t *g, int i, const double *eta2, const double *mu2, double *w, double *z) {
  const la_family_t *f = g->family;
  double W = *w * *w, WZ = *w * *z;
  for (int r = 0; r < 2; r++) {
    double eta = eta2 ? eta2[r] : g->eta[i], mu = mu2 ? mu2[r] : g->mu[i], me = f->mu_eta(eta);
    double w2  = g->both * (me * me) / f->variance(mu);
    W  += w2;
    WZ += w2 * (eta + ((r == 0) - mu) / me);
  }
  *w = sqrt(W);
  *z = WZ / *w;
}

int la_glm_fit(la_glm_t *g, double *work, int *iwork) {

  const la_family_t *f = g->family;
  int    n = g->n, p = g->p;
  double epsilon = g->epsilon > 0 ? g->epsilon : 1e-8;
  int    maxit   = g->maxit > 0 ? g->maxit : 25;
  double tol     = epsilon / 1000 < 1e-7 ? epsilon / 1000 : 1e-7;

  double *A = work;              work += (size_t) n * p;   // The weighted design.
  double *z = work;              work += n;                // Its response.
  double *w = work;              work += n;                // Square roots of the weights.
  double *b = work;              work += p;                // This step's coefficients,
  double *old = work;            work += p;                // and the last one's.
  g->qr.qraux = work;            work += p;
  double *qwork = work;          work += p;
  g->qr.pivot = iwork;
  g->qr.qr    = A;

  g->iter = g->converged = g->boundary = g->rank = 0;
  g->non_integer = g->fitted_01 = 0;
  g->deviance = NAN;

  int used = 0;
  for (int i = 0; i < n; i++) {
    double pw = g->weights ? g->weights[i] : 1;
    if (!(pw > 0)) continue;
    used++;
    if (f->binomial && fabs(pw * g->y[i] - nearbyint(pw * g->y[i])) > 0.001) g->non_integer = 1;
  }

  // Starting values.
  double dev, dev_old;
  if (g->start) {
    memcpy(old, g->start, (size_t) p * sizeof(double));
    if (!predict(g, old)) return LA_GLM_NO_START;
  }
  else {
    for (int j = 0; j < p; j++) old[j] = 0;
    for (int i = 0; i < n; i++) {
      double pw = g->weights ? g->weights[i] : 1;
      g->eta[i] = f->linkfun(f->mustart(response(g, i), pw));
      g->mu[i]  = f->linkinv(g->eta[i]);
      if (!mi_isfinite(g->eta[i]) || (f->valid_mu && !f->valid_mu(g->mu[i]))) return LA_GLM_NO_START;
    }
  }
  // (Of the samples beside each, all alike: the success, the failure.)
  double eta2[2], mu2[2];
  for (int r = 0; r < 2 && g->both > 0; r++) {
    eta2[r] = f->linkfun(f->mustart(r == 0, g->both));
    mu2[r]  = f->linkinv(eta2[r]);
  }
  int have_old = g->start != NULL, apart = g->both > 0 && !have_old;
  dev_old = deviance(g, apart ? mu2 : NULL);

  for (int it = 1; it <= maxit; it++) {

    g->iter = it;

    // The working response and weights, of the samples with both a prior
    // weight and a slope. The others are left out: no rows.
    int m = 0;
    for (int i = 0; i < n; i++) {
      double pw = g->weights ? g->weights[i] : 1, me = f->mu_eta(g->eta[i]);
      w[i] = 0;
      if (!(pw > 0)) continue;
      double v = f->variance(g->mu[i]);
      if (mi_isnan(v) || v == 0 || mi_isnan(me)) return LA_GLM_VAR;
      if (me == 0) continue;
      double off = g->offset ? g->offset[i] : 0;
      w[i] = sqrt(pw * (me * me) / v);
      z[m] = ((g->eta[i] - off) + (g->y[i] - g->mu[i]) / me) * w[i];
      if (g->both > 0) add_both(g, i, apart ? eta2 : NULL, apart ? mu2 : NULL, &w[i], &z[m]);
      m++;
    }
    if (m == 0) return LA_GLM_NO_OBS;
    for (int j = 0; j < p; j++) {
      const double *x = g->x + (size_t) n * j;
      double       *a = A + (size_t) m * j;
      for (int i = 0, r = 0; i < n; i++) if (w[i] > 0) a[r++] = x[i] * w[i];
    }

    g->qr.n = m;
    g->qr.p = p;
    if (la_qr(&g->qr, tol, qwork) != LA_OK || !la_finite(z, (size_t) m)) return LA_NOT_FINITE;
    g->rank = g->qr.rank;
    if (used < g->rank) return LA_GLM_RANK;
    int status = la_qr_coef(&g->qr, z, 0, b);
    if (status) return status;

    int valid = predict(g, b);
    dev   = deviance(g, NULL);
    apart = 0;
    g->boundary = 0;

    // Back towards the last coefficients, by halves, from a step that
    // leaves the deviance infinite or a mean out of range.
    for (int k = 0; !mi_isfinite(dev) || !valid; k++) {
      if (!have_old || k >= maxit) return LA_GLM_START;
      for (int j = 0; j < p; j++) b[j] = (b[j] + old[j]) / 2;
      valid = predict(g, b);
      dev   = deviance(g, NULL);
      g->boundary = 1;
    }

    if (fabs(dev - dev_old) / (fabs(dev) + 0.1) < epsilon) { g->converged = 1; break; }
    dev_old  = dev;
    have_old = 1;
    memcpy(old, b, (size_t) p * sizeof(double));
  }

  g->deviance = dev;
  for (int j = 0; j < p; j++) g->coef[j] = b[j];
  for (int j = g->rank; j < p; j++) g->coef[g->qr.pivot[j]] = g->alias;
  if (g->resid) for (int i = 0; i < n; i++) g->resid[i] = (response(g, i) - g->mu[i]) / f->mu_eta(g->eta[i]);
  if (g->w)     for (int i = 0; i < n; i++) g->w[i] = w[i] * w[i];

  if (f->binomial) {
    const double eps = 10 * DBL_EPSILON;
    for (int i = 0; i < n; i++) if (g->mu[i] > 1 - eps || g->mu[i] < eps) { g->fitted_01 = 1; break; }
  }
  return LA_OK;
}
