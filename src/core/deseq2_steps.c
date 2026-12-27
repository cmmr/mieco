// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The steps of DESeq2 between the passes over the features (deseq2.c): the
// dispersions' trend and prior, independent filtering, the scale of the
// shrinkage's prior. Moved here from mieco's own R code (MIT, the owner's),
// which was written clean room from Love, Huber & Anders (2014), Zhu et al.
// (2019) and the documentation and outputs of DESeq2 (plans/deseq2.md).

#include "deseq2.h"
#include "linalg.h"
#include "select.h"
#include "stats.h"

static double *doubles (size_t n) { return (double *) mi_alloc(n + 1, sizeof(double)); }


//======================================================
// The trend of the dispersions on the mean: a0 + a1 / m.
//======================================================

// The deviance of a gamma GLM.
static double gamma_deviance (const double *y, const double *mu, int n) {
  mi_sum_t s = { 0, 0 };
  for (int i = 0; i < n; i++) mi_sum_add(&s, -2 * (log(y[i] / mu[i]) - (y[i] - mu[i]) / mu[i]));
  return mi_sum_get(s);
}

// mu = b0 + b1 x; 0 unless all are positive.
static int line (const double *x, int n, const double *b, double *mu) {
  int ok = 1;
  for (int i = 0; i < n; i++) {
    mu[i] = b[0] + b[1] * x[i];
    if (!(mu[i] > 0)) ok = 0;
  }
  return ok;
}

// glm(y ~ x, family = Gamma(link = "identity"), start = b)'s coefficients, by
// its IRLS (Fisher scoring) as ?glm.control describes it: weights 1 / mu^2,
// until |dev - dev_old| / (|dev| + 0.1) < 1e-8, halving the steps that leave
// the fitted means non-positive. Returns 0 if it fails.
static int gamma_glm (const double *x, const double *y, int n, double *b) {
  double *mu = doubles((size_t) n), *mun = doubles((size_t) n), *xw = doubles(2 * (size_t) n), *yw = doubles((size_t) n), new[2];
  if (!line(x, n, b, mu)) return 0;  // # nocov: the start is the last fit
  double dev = gamma_deviance(y, mu, n);
  for (int it = 0; it < 25; it++) {
    la_qr_t q;
    for (int i = 0; i < n; i++) {
      double w = 1 / mu[i];
      xw[i]     = w;
      xw[n + i] = x[i] * w;
      yw[i]     = y[i] * w;
    }
    la_qr_new(&q, xw, n, 2, 1e-7);
    la_qr_coef(&q, yw, MI_NA_REAL, new);
    int ok = line(x, n, new, mun);
    for (int k = 0; !ok && k < 50; k++) {
      new[0] = (new[0] + b[0]) / 2;
      new[1] = (new[1] + b[1]) / 2;
      ok     = line(x, n, new, mun);
    }
    if (!ok) return 0;  // # nocov
    double devn = gamma_deviance(y, mun, n);
    b[0] = new[0];
    b[1] = new[1];
    memcpy(mu, mun, (size_t) n * sizeof(double));
    if (fabs(devn - dev) / (fabs(devn) + 0.1) < 1e-8) return 1;
    dev = devn;
  }
  return 0;
}

// The gamma GLM of the dispersions, refitted on the features whose ratio to
// the fit lies in (1e-4, 15) until the coefficients' log changes square-sum
// below 1e-6. Returns 0 when it fails (no convergence in 10 refits, or a
// coefficient not positive).
static int parametric (const double *disp, const double *m, int n, double *coef) {
  double *x = doubles((size_t) n), *y = doubles((size_t) n);
  coef[0] = 0.1;
  coef[1] = 1;
  for (int it = 0; it < 10; it++) {
    int k = 0;
    for (int i = 0; i < n; i++) {
      double inv = 1 / m[i], r = disp[i] / (coef[0] + coef[1] * inv);
      if (r > 1e-4 && r < 15) { x[k] = inv; y[k++] = disp[i]; }
    }
    double new[2] = { coef[0], coef[1] };
    if (k < 3 || !gamma_glm(x, y, k, new) || !(new[0] > 0) || !(new[1] > 0)) return 0;
    double a = log(new[0] / coef[0]), b = log(new[1] / coef[1]);
    coef[0] = new[0];
    coef[1] = new[1];
    if (a * a + b * b < 1e-6) return 1;
  }
  return 0;  // # nocov: no convergence in 10 refits
}

double deseq2_trend_at (const double *coef, int mean, double m) { return mean ? coef[0] : coef[0] + coef[1] / m; }

int deseq2_trend (const double *disp, const double *m, const int *zero, int D, int mean, double *coef, double *values) {
  double *d = doubles((size_t) D), *x = doubles((size_t) D);
  int     n = 0;
  for (int f = 0; f < D; f++) if (!zero[f] && disp[f] >= 1e-7) { d[n] = disp[f]; x[n++] = m[f]; }
  if (!n) return DESEQ2_TREND_NONE;
  if (!mean && !parametric(d, x, n, coef)) mean = 1;
  if (mean) { coef[0] = mi_mean_trim(d, n, 0.001, x); coef[1] = MI_NA_REAL; }
  for (int f = 0; f < D; f++) values[f] = zero[f] ? NAN : deseq2_trend_at(coef, mean, m[f]);
  return mean ? DESEQ2_TREND_MEAN : DESEQ2_TREND_PARAMETRIC;
}


//======================================================
// The prior on the log dispersions.
//======================================================

// Residuals r (n) ~ log(X / df) + N(0, s^2), X ~ chi^2_df: minus their log
// likelihood at s, or its derivative (`slope`), from the density of log(X / df)
// on a fine grid of u, convolved with the normal on a grid of r and
// interpolated.
#define N_U 4001
#define N_R 801
typedef struct { int n; const double *r; double *u, *g, lo, by, du, *d, *d1; int slope; } prior_ll_t;

static double prior_nll (double s, void *ctx) {
  prior_ll_t *l = (prior_ll_t *) ctx;
  mi_sum_t    t = { 0, 0 };
  if (s < 1e-6) s = 1e-6;
  // (The density is 0 beyond 39 s.)
  for (int i = 0; i < N_R; i++) {
    double r = l->lo + i * l->by, sum = 0, sum1 = 0;
    int    a = (int) floor((r - 39 * s - l->u[0]) / l->du) - 1, b = (int) ceil((r + 39 * s - l->u[0]) / l->du) + 1;
    for (int j = a > 0 ? a : 0; j < N_U && j <= b; j++) {
      double z = (r - l->u[j]) / s, p = mi_dnorm(r - l->u[j], 0, s, 0) * l->g[j];
      sum  += p;
      sum1 += p * (z * z - 1) / s;
    }
    l->d[i]  = sum * l->du;
    l->d1[i] = sum1 * l->du;
  }
  for (int i = 0; i < l->n; i++) {
    double at = (l->r[i] - l->lo) / l->by;
    int    k  = (int) floor(at);
    if (k < 0) k = 0;
    if (k > N_R - 2) k = N_R - 2;
    double p = l->d[k] + (l->d[k + 1] - l->d[k]) * (at - k), p1 = l->d1[k] + (l->d1[k + 1] - l->d1[k]) * (at - k);
    if (l->slope) mi_sum_add(&t, p > 1e-300 ? p1 / p : 0);
    else          mi_sum_add(&t, log(p > 1e-300 ? p : 1e-300));
  }
  return -mi_sum_get(t);
}

static double prior_ml (const double *r, int n, int df) {
  prior_ll_t l = { n, r, doubles(N_U), doubles(N_U), INFINITY, 0, 0, doubles(N_R), doubles(N_R), 0 };
  double     hi = -INFINITY, by = 51.0 / (N_U - 1);
  for (int j = 0; j < N_U; j++) {
    l.u[j] = j == N_U - 1 ? 6 : -45 + j * by;
    l.g[j] = mi_dchisq(df * exp(l.u[j]), df, 0) * df * exp(l.u[j]);
  }
  for (int i = 0; i < n; i++) { if (r[i] < l.lo) l.lo = r[i]; if (r[i] > hi) hi = r[i]; }
  l.du  = l.u[1] - l.u[0];
  l.lo -= 1e-6;
  l.by  = (hi + 1e-6 - l.lo) / (N_R - 1);
  // The least is found to some 1e-8, which rounding decides; the derivative's
  // zero there, to all digits.
  double s = la_optimize(prior_nll, &l, 0, 10, 1e-8), a = s * (1 - 1e-4), b = s * (1 + 1e-4);
  l.slope = 1;
  double fa = prior_nll(a, &l), fb = prior_nll(b, &l);
  if (a > 1e-6 && fa < 0 && fb > 0) {
    la_root_t root;
    la_uniroot(prior_nll, &l, a, b, fa, fb, 1e-14, 1000, &root);
    s = root.root;
  }
  return s * s;
}

void deseq2_prior (const double *disp, const double *trend, const int *zero, int D, int df, double *var_log, double *prior_var) {
  double *r = doubles((size_t) D), v = MI_NA_REAL;
  int     n = 0;
  for (int f = 0; f < D; f++) if (!zero[f] && disp[f] >= 1e-6) r[n++] = log(disp[f]) - log(trend[f]);
  *var_log = *prior_var = v;
  if (!n) return;
  v        = mi_mad(r, n, doubles((size_t) n));
  *var_log = v * v;
  double p = df > 3 ? *var_log - mi_trigamma(df / 2.0) : prior_ml(r, n, df);
  *prior_var = p > 0.25 ? p : 0.25;
}


//======================================================
// Independent filtering (Bourgon et al. 2010), as
// DESeq2's results(): at 50 quantiles theta of the base
// means, from the fraction of them that are zero to
// 0.95, the number of rejections at alpha after
// adjusting the p-values of the features at or above
// that quantile; a lowess() fit (f = 1/5) of those
// numbers on theta; the smallest theta whose number
// exceeds the fit's maximum less the root mean square of
// its residuals where there are rejections, or, where no
// number does, 0.9 of that maximum, or 0.8 of it (the
// first theta, when none does, or no number exceeds 10).
// The last three rules are from DESeq2 1.50.2's answers to
// 3,101 made-up sets of p-values (plans/deseq2.md).
//======================================================
static int adjust_above (const double *p, const double *m, int D, double cut, int method, double *q, double *work) {
  int n = 0;
  for (int f = 0; f < D; f++) if (!mi_isnan(p[f]) && m[f] >= cut) q[n++] = p[f];
  mi_p_adjust(q, n, method, n, q, work);
  return n;
}

int deseq2_filter (const double *p, const double *m, int D, double alpha, int method, double *padj, double *threshold, double *theta, double *rej, int *at) {

  int     none = 0, any = 0, n = 1, j = 0;
  double *q = doubles((size_t) D), *work = doubles(mi_p_adjust_wlen(D) + (size_t) D), cuts[DESEQ2_THETAS];
  for (int f = 0; f < D; f++) { none += m[f] == 0; any |= !mi_isnan(p[f]); padj[f] = MI_NA_REAL; }
  *threshold = MI_NA_REAL;
  *at        = 0;
  if (!any) return 0;

  double lo = (double) none / D, by = (0.95 - lo) / (DESEQ2_THETAS - 1);
  if (lo < 0.95) n = DESEQ2_THETAS;
  for (int k = 0; k < n; k++) theta[k] = k && k == n - 1 ? 0.95 : lo + k * by;
  mi_quantile(m, D, theta, n, cuts, work);
  double most = 0;
  for (int k = 0; k < n; k++) {
    int kept = adjust_above(p, m, D, cuts[k], method, q, work);
    rej[k] = 0;
    for (int i = 0; i < kept; i++) rej[k] += q[i] < alpha;
    if (rej[k] > most) most = rej[k];
  }
  if (n > 1 && most > 10) {
    double fit[DESEQ2_THETAS], res[DESEQ2_THETAS], rw[DESEQ2_THETAS], buf[2 * DESEQ2_THETAS], top = -INFINITY;
    lowess(theta, rej, n, 1.0 / 5, 3, 0.01 * (theta[n - 1] - theta[0]), fit, rw, res, buf);
    int some = 0;
    for (int k = 0; k < n; k++) {
      double r = rej[k] - fit[k];
      if (rej[k] > 0) res[some++] = r * r;
      if (fit[k] > top) top = fit[k];
    }
    const double least[] = { top - sqrt(mi_mean(res, (size_t) some, 0)), 0.9 * top, 0.8 * top };
    for (int t = 0, found = 0; t < 3 && !found; t++)
      for (int k = 0; k < n && !found; k++) if (rej[k] > least[t]) { j = k; found = 1; }
  }

  adjust_above(p, m, D, cuts[j], method, q, work);
  for (int f = 0, i = 0; f < D; f++) if (!mi_isnan(p[f]) && m[f] >= cuts[j]) padj[f] = q[i++];
  *threshold = cuts[j];
  *at        = j;
  return n;
}


//======================================================
// The scale of the Cauchy prior (Zhu et al. 2019):
// min(sqrt(A), 1), A the maximum likelihood variance of
// the true effects given the estimates b and standard
// errors s (b ~ N(0, A + s^2), over features with both),
// within [1e-6, 400].
//======================================================
typedef struct { const double *b, *s; int n; } scale_ctx_t;

static double scale_score (double A, void *ctx) {
  const scale_ctx_t *c = (const scale_ctx_t *) ctx;
  mi_sum_t t = { 0, 0 };
  for (int f = 0; f < c->n; f++) if (mi_isfinite(c->b[f]) && mi_isfinite(c->s[f])) {
    double v = c->s[f] * c->s[f], w = A + v;
    mi_sum_add(&t, (c->b[f] * c->b[f] - A - v) / (w * w));
  }
  return mi_sum_get(t);
}

double deseq2_prior_scale (const double *b, const double *s, int D) {
  scale_ctx_t c  = { b, s, D };
  double      lo = scale_score(1e-6, &c), hi = scale_score(400, &c), A = 400;
  if (lo <= 0) A = 1e-6;
  else if (hi < 0) {
    la_root_t r;
    la_uniroot(scale_score, &c, 1e-6, 400, lo, hi, 1e-12, 1000, &r);
    A = r.root;
  }
  A = sqrt(A);
  return A < 1 ? A : 1;
}
