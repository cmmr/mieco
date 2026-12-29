// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// maaslin3() is a C port of the fitting steps of MaAsLin 3 (maaslin3 1.4.0,
// Bioconductor: R/utility_scripts.R TSSnorm(), CLRnorm(), NONEnorm(),
// LOG(); R/fit.R augment_data(), check_for_zero_one_obs(),
// check_missing_first_factor_level(), fit.model() and
// run_median_comparison_general()), restructured for mieco (see
// plans/maaslin3.md), under this license:
//
//   Copyright (c) 2025 Harvard School of Public Health
//
//   Permission is hereby granted, free of charge, to any person obtaining a
//   copy of this software and associated documentation files (the
//   "Software"), to deal in the Software without restriction, including
//   without limitation the rights to use, copy, modify, merge, publish,
//   distribute, sublicense, and/or sell copies of the Software, and to
//   permit persons to whom the Software is furnished to do so, subject to
//   the following conditions:
//
//   The above copyright notice and this permission notice shall be included
//   in all copies or substantial portions of the Software.
//
//   THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS
//   OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
//   MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT.
//   IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY
//   CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT,
//   TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE
//   SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.
//
// The rest of this file is Copyright 2026 mieco authors, under the MIT
// license above. maaslin3 fits one R model per feature (lm(), glm(),
// lmerTest::lmer(), lme4::glmer(); those packages are GPL and their code
// was not read); here:
//
//   * Abundance, fixed effects: least squares on the feature's non-zero
//     samples, with feature_lm.c's pivoted QR (lm()'s tolerance, 1e-7).
//   * Abundance, a random intercept: REML at the exact optimum with
//     Satterthwaite's degrees of freedom (feature_lmm.c), on the feature's
//     non-zero samples and the design columns of full rank among them.
//   * Prevalence, fixed effects: iteratively reweighted least squares for
//     a logistic model, as glm() documents it (convergence when |dev -
//     dev_old| / (|dev| + 0.1) < 1e-8, at most 25 iterations, starting
//     values (w y + 1/2) / (w + 1)), with maaslin3's augmentation: every
//     sample twice more, once present and once absent, each with weight a =
//     p / (2 n). The copies share the sample's covariates, so each
//     iteration's weighted least squares collapses them into one row per
//     sample (the same normal equations). Standard errors come from the
//     last iteration's weighted QR (dispersion 1), as summary.glm()'s.
//     The logit's inverse and derivative saturate beyond |eta| = 30, as R's
//     binomial() family's do (settled from their outputs).
//   * Prevalence, a random intercept: the Laplace approximation of lme4's
//     glmer() (nAGQ = 1), at its lowest minimum over (theta, beta)
//     (glmm_minimum(), Newton's method with exact derivatives). With the augmentation's fractional
//     weights, glmer's criterion (found from its devFunOnly outputs) is
//     -2 log L of the original samples only (the copies' binomial
//     likelihood has round(a) = 0 trials), plus |u|^2 and log det(I +
//     theta^2 Z'WZ), with the conditional modes u and the working weights
//     W of the augmented data. Standard errors: the fixed-effects block of
//     2 Hess^-1 of that criterion in (theta, beta), as glmer's (also
//     settled from outputs). A feature that the design separates has no
//     finite estimate (m3_separated()): glmer() returns where its
//     optimizer stopped.
//   * The median comparison's Monte Carlo: maaslin3 draws 10,000 sets of
//     coefficients from R's rnorm(); here each draw has its own PCG stream
//     (random.c), keyed by (seed, covariate, draw), so the results are
//     the same for any number of threads. Its covariances are summed in
//     blocks of draws, in a fixed order.

#include "maaslin3.h"
#include "linalg.h"

#define M3_NORM_NONE    0
#define M3_NORM_PERCENT 1
#define M3_NORM_RCLR    2

// Feature statuses (all of the feature's coefficients).
#define M3_OK          0
#define M3_SAME        1   // all values the same
#define M3_BASELINE    2   // no non-zero sample at a factor's reference level
#define M3_ONE_GROUP   3   // the random intercept: fewer than two groups
#define M3_MANY_GROUPS 4   //   as many groups as samples, or more
#define M3_FAILED      5   // the fit failed
#define M3_NO_CONV     6   // the mixed logistic model did not converge
#define M3_ONE_LEVEL   7   // a factor with one level among the samples fitted
#define M3_NO_VARIANCE 8   // the random intercept can't be told from the rest
#define M3_SEPARATED   9   // the design tells presence from absence


//======================================================
// The table, by feature, and each sample's divisor:
// its total (percent) or the geometric mean of its
// non-zero values (rclr).
//======================================================
static da_table_t m3_tab;
static double    *m3_div;
static int        m3_norm, m3_log;


static void m3_prepare (const da_table_t *tab, int norm) {

  m3_tab = *tab;
  int n = m3_tab.n, D = m3_tab.D;
  m3_div = (double *) mi_alloc((size_t) n + 1, sizeof(double));

  if (norm == M3_NORM_PERCENT) {
    // TSSnorm(): x / max(eps, rowSums(x)), summed in feature order.
    mi_sum_t *tot = mi_alloc_sums((size_t) n);
    for (int f = 0; f < D; f++)
      for (int e = m3_tab.fpos[f]; e < m3_tab.fpos[f + 1]; e++)
        mi_sum_add(&tot[m3_tab.fsam[e]], m3_tab.fval[e]);
    for (int s = 0; s < n; s++) {
      double t = mi_sum_get(tot[s]);
      m3_div[s] = t > DBL_EPSILON ? t : DBL_EPSILON;
    }
  }

  else if (norm == M3_NORM_RCLR) {
    // CLRnorm(): x / exp(1)^mean(log(x[x > 0])).
    mi_sum_t *sum = mi_alloc_sums((size_t) n);
    int      *cnt = (int *) mi_alloc((size_t) n + 1, sizeof(int));
    for (int s = 0; s < n; s++) cnt[s] = 0;
    for (int f = 0; f < D; f++)
      for (int e = m3_tab.fpos[f]; e < m3_tab.fpos[f + 1]; e++)
        if (m3_tab.fval[e] > 0) { mi_sum_add(&sum[m3_tab.fsam[e]], log(m3_tab.fval[e])); cnt[m3_tab.fsam[e]]++; }
    for (int s = 0; s < n; s++) m3_div[s] = pow(M_E, cnt[s] ? mi_sum_div(sum[s], cnt[s]) : NAN);
  }

  else {
    for (int s = 0; s < n; s++) m3_div[s] = 1;
  }

  m3_norm = norm;
}


// Feature f in every sample: its normalized (and log2) value where it is
// present, NaN where not (abundance); or 1 / 0 (prevalence).
static void m3_column (int f, double *y, int prevalence) {
  int n = m3_tab.n;
  for (int s = 0; s < n; s++) y[s] = prevalence ? 0 : NAN;
  for (int e = m3_tab.fpos[f]; e < m3_tab.fpos[f + 1]; e++) {
    double v = m3_tab.fval[e];
    if (!(v > 0)) continue;
    int s = m3_tab.fsam[e];
    if (prevalence) { y[s] = 1; continue; }
    if      (m3_norm == M3_NORM_PERCENT) v = v / m3_div[s];
    else if (m3_norm == M3_NORM_RCLR)    v = log(v / m3_div[s]);
    if (m3_log) v = log2(v);
    y[s] = v;
  }
}



//======================================================
// Shared state of the workers.
//======================================================
static const double *m3_X;          // n x P design (all samples)
static const double *m3_Q;          // a basis of X, for m3_separated()
static int           m3_P;
static const int    *m3_grp;        // n: random intercept groups (0-based), or NULL
static int           m3_J;
static const int    *m3_base;       // n x K: each sample's level of factor k (1: the reference)
static int           m3_K;
static double        m3_a;          // the augmentation's weight (0: none)
static int           m3_prev;       // 1: prevalence model

static double *m3_coef, *m3_se, *m3_df, *m3_xsd;   // D x P
static double *m3_nobs, *m3_mean, *m3_rsd, *m3_theta;
static int    *m3_status, *m3_warn;

static double *m3_mem;    static size_t m3_mem_sz;    // per thread doubles
static int    *m3_imem;   static size_t m3_imem_sz;   // per thread ints
static mi_sum_t *m3_acc;                              // per thread J sums


// The standard deviation of x[rows] (or x, rows NULL), as sd(); NaN when
// every value is 0 or 1 (maaslin3 then leaves its threshold unscaled).
// `copies` > 1: the values repeated that many times (the augmented data).
static double m3_xsd_of (const double *x, const int *rows, int n, int copies) {
  int binary = 1;
  mi_sum_t s = { 0, 0 };
  for (int i = 0; i < n; i++) {
    double v = rows ? x[rows[i]] : x[i];
    if (v != 0 && v != 1) binary = 0;
    mi_sum_add(&s, v);
  }
  if (binary || n < 2) return NAN;
  mi_sum_t ss = { 0, 0 };
  double m = mi_sum_div(s, n);
  for (int i = 0; i < n; i++) { double v = (rows ? x[rows[i]] : x[i]) - m; mi_sum_add(&ss, v * v); }
  return sqrt(mi_sum_get(ss) * copies / ((double) n * copies - 1));
}



//======================================================
// One feature's logistic regression (glm(), with
// maaslin3's augmentation when a > 0). Writes coef, se
// (P), returns the warnings: 1 not converged, 2 fitted
// probabilities numerically 0 or 1.
//======================================================
typedef struct {
  double *mu, *eta, *rinv, *work;
  int    *iwork;                        // P
} glm_work_t;

static size_t m3_glm_doubles (int n, int P) {
  return 2 * (size_t) n + (size_t) P * P + la_glm_wlen(n, P);
}

static void m3_glm_init (glm_work_t *w, double *mem, int *imem, int n, int P) {
  w->mu    = mem;  mem += n;
  w->eta   = mem;  mem += n;
  w->rinv  = mem;  mem += (size_t) P * P;
  w->work  = mem;
  w->iwork = imem;
}

static int m3_glm (
    const double *X, int n, int P, const double *y, double a, glm_work_t *w,
    double *coef, double *se ) {

  la_glm_t g;
  memset(&g, 0, sizeof g);
  g.family = &la_binomial_logit;
  g.x      = X;      g.y  = y;
  g.n      = n;      g.p  = P;
  g.both   = a;      g.alias = NAN;
  g.coef   = coef;   g.mu = w->mu;   g.eta = w->eta;
  int status = la_glm_fit(&g, w->work, w->iwork), at;
  for (int j = 0; j < P; j++) { se[j] = NAN; if (status) coef[j] = NAN; }
  if (status) return 1;                      // # nocov: a finite design has a fit

  // Standard errors from the last weighted QR, dispersion 1.
  int k = g.rank;
  for (int j = 0; j < k * k; j++) w->rinv[j] = j % (k + 1) == 0;
  la_backsolve(g.qr.qr, g.qr.n, k, w->rinv, k, k, 1, 0, &at);
  for (int i = 0; i < k; i++) {
    double ss = 0;
    for (int m = i; m < k; m++) { double v = w->rinv[i + (size_t) k * m]; ss += v * v; }
    se[g.qr.pivot[i]] = sqrt(ss);
  }
  return (g.converged ? 0 : 1) | (g.fitted_01 ? 2 : 0);
}



//======================================================
// Whether the design tells the samples with y = 1 from
// those with y = 0: some b has x_s'b >= 0 where y = 1
// and <= 0 where y = 0, and not 0 everywhere. The
// likelihood then rises for ever along b, and the mixed
// model, whose likelihood is of the samples without the
// augmentation, has no finite estimate.
//
// By Stiemke's lemma there is no such b if and only if
// sum_s w_s a_s = 0 for some weights w > 0, with a_s =
// x_s where y = 1 and -x_s where y = 0; scaled, w >= 1.
// So |sum_s (1 + v_s) a_s| is minimised over v >= 0, by
// Lawson & Hanson's (1974, ch. 23) active sets: it
// comes to 0, or its negative gradient is such a b.
//
// q: n x P, a basis of the design's columns, orthonormal
// (m3_basis()). work: n + 2 P^2 + 4 P doubles; iwork: n + P.
//======================================================
static int m3_separated (const double *q, int n, int P, const double *y, double *work, int *iwork) {

  double *v  = work;  work += n;                  // the weights above 1
  double *A  = work;  work += (size_t) P * P;     // the free ones' a_s, made orthonormal
  double *R  = work;  work += (size_t) P;         // one's coefficients in them
  double *to = work;  work += P;                  // -sum_s a_s
  double *r  = work;  work += P;                  // the residual, to - sum_s v_s a_s
  double *z  = work;                              // P, then P^2: the free ones' solution
  int    *on = iwork, k = 0;                      // P: the free ones
  int    *is   = iwork + P;                       // n: whether free

  double scale = 0;
  for (int c = 0; c < P; c++) to[c] = 0;
  for (int s = 0; s < n; s++) {
    double sum = 0;
    v[s] = is[s] = 0;
    for (int c = 0; c < P; c++) { double x = q[s + (size_t) n * c]; to[c] -= y[s] ? x : -x; sum += x * x; }
    scale += sqrt(sum);
  }
  memcpy(r, to, (size_t) P * sizeof(double));

  for (int it = 0; it < 10 * (n + P); it++) {

    double left = 0;
    for (int c = 0; c < P; c++) left += r[c] * r[c];
    if (sqrt(left) <= 1e-9 * scale) return 0;

    // The sample that gains most; none, and r is the least there is.
    int    add  = -1;
    double best = 1e-9 * sqrt(left);
    for (int s = 0; s < n; s++) if (!is[s]) {
      double g = 0;
      for (int c = 0; c < P; c++) g += q[s + (size_t) n * c] * r[c];
      if (!y[s]) g = -g;
      if (g > best) { best = g; add = s; }
    }
    if (add < 0 || k == P) return 1;
    on[k++] = add; is[add] = 1;

    // Least squares over the free ones; back to where the first of them
    // would go below 0, which is then no longer free, until none does.
    for (;;) {
      double *Rk = z + P;                         // k x k, by column
      memcpy(r, to, (size_t) P * sizeof(double));
      for (int j = 0; j < k; j++) {
        double *a = A + (size_t) P * j, norm = 0;
        double  sg = y[on[j]] ? 1 : -1;
        for (int c = 0; c < P; c++) a[c] = sg * q[on[j] + (size_t) n * c];
        for (int i = 0; i < k; i++) Rk[i + (size_t) P * j] = 0;
        for (int pass = 0; pass < 2; pass++) for (int i = 0; i < j; i++) {
          double dot = 0;
          for (int c = 0; c < P; c++) dot += A[c + (size_t) P * i] * a[c];
          for (int c = 0; c < P; c++) a[c] -= dot * A[c + (size_t) P * i];
          Rk[i + (size_t) P * j] += dot;
        }
        for (int c = 0; c < P; c++) norm += a[c] * a[c];
        norm = sqrt(norm);
        Rk[j + (size_t) P * j] = norm;
        for (int c = 0; c < P; c++) a[c] = norm > 0 ? a[c] / norm : 0;
        R[j] = 0;
        for (int c = 0; c < P; c++) R[j] += a[c] * r[c];
        for (int c = 0; c < P; c++) r[c] -= R[j] * a[c];
      }
      for (int j = k - 1; j >= 0; j--) {
        double x = R[j];
        for (int i = j + 1; i < k; i++) x -= Rk[j + (size_t) P * i] * z[i];
        z[j] = x / Rk[j + (size_t) P * j];
      }
      double t = 1;
      int    out = -1;
      for (int j = 0; j < k; j++) if (!(z[j] > 0)) {
        double was = v[on[j]], u = was > 0 ? was / (was - z[j]) : 0;
        if (out < 0 || u < t) { t = u; out = j; }
      }
      for (int j = 0; j < k; j++) v[on[j]] += t * (z[j] - v[on[j]]);
      if (out < 0) break;
      v[on[out]] = 0; is[on[out]] = 0;
      for (int j = out; j + 1 < k; j++) on[j] = on[j + 1];
      k--;
    }
  }
  return 0;   // # nocov (the sets end)
}


// An orthonormal basis of X's columns (Gram and Schmidt, twice), into q.
static void m3_basis (const double *X, int n, int P, double *q) {
  memcpy(q, X, (size_t) n * P * sizeof(double));
  for (int j = 0; j < P; j++) {
    double *a = q + (size_t) n * j, was = 0, norm = 0;
    for (int s = 0; s < n; s++) was += a[s] * a[s];
    for (int pass = 0; pass < 2; pass++) for (int i = 0; i < j; i++) {
      const double *b = q + (size_t) n * i;
      double dot = 0;
      for (int s = 0; s < n; s++) dot += a[s] * b[s];
      for (int s = 0; s < n; s++) a[s] -= dot * b[s];
    }
    for (int s = 0; s < n; s++) norm += a[s] * a[s];
    for (int s = 0; s < n; s++) a[s] = norm > 1e-14 * was ? a[s] / sqrt(norm) : 0;
  }
}



//======================================================
// One feature's logistic model with a random intercept
// (glmer(), Laplace). par = (theta, beta).
//======================================================
typedef struct {
  const double *X;     // n x P
  const double *y;     // n: 0 / 1
  const int    *gidx;  // samples ordered by group
  const int    *gpos;  // J + 1: group j is gidx[gpos[j] .. gpos[j + 1] - 1]
  int     n, P, J;
  double  a;           // augmentation weight
  double *u;           // J: conditional modes (warm starts)
  double *xb;          // n
  double *mu, *nu;     // n: the probabilities at the modes, and 1 less these
  double *sums;        // 6 (P + 2) scratch
} glmm_t;


// mu and 1 - mu at eta, each to the last digits; e: exp(-|eta|).
static inline double lg_both (double eta, double *nu, double *exp_e) {
  double e = *exp_e = exp(-fabs(eta)), small = e / (1 + e), large = 1 / (1 + e);
  *nu = eta > 0 ? small : large;
  return eta > 0 ? large : small;
}


// The conditional mode of group j: the root of F(u) = u - theta sum (y + a -
// W mu), W = 1 + 2 a, which only rises. By Newton from the last mode, within
// the bracket seen so far, or halving it: a step from where the probabilities
// are near 0 or 1 can go anywhere.
static double glmm_mode (const glmm_t *m, int j, double th) {
  double u = m->u[j], below = -INFINITY, above = INFINITY, last = INFINITY, W = 1 + 2 * m->a;
  for (int it = 0; it < 200; it++) {
    double F = u, Fu = 1, nu, e;
    for (int i = m->gpos[j]; i < m->gpos[j + 1]; i++) {
      int    s  = m->gidx[i];
      double mu = lg_both(m->xb[s] + th * u, &nu, &e);
      F  -= th * (m->y[s] ? W * nu - m->a : m->a - W * mu);
      Fu += th * th * W * mu * nu;
    }
    if (F < 0) below = u; else if (F > 0) above = u; else break;
    double was = u, step;
    u -= F / Fu;
    if (!(u > below && u < above))
      u = below > -INFINITY && above < INFINITY ? 0.5 * (below + above) : F < 0 ? 2 * fabs(below) + 1 : -2 * fabs(above) - 1;
    step = fabs(u - was);
    if (step <= 1e-15 * (1 + fabs(u)) || (step < 1e-12 * (1 + fabs(u)) && step >= last)) break;
    last = step;
  }
  return u;
}


// The criterion at par, C = sum_j K_j(par, u_j(par)) with
//
//   K = -2 log L + u^2 + log(1 + l),  l = theta^2 S,  S = W sum v,  v = mu (1 - mu);
//
// its gradient in g and, unless H is NULL, its Hessian in H (k x k, k = P + 1).
// The modes u_j move with par: with F(par, u) = 0 their equation (glmm_mode()),
// u_a = -F_a / F_u and u_ab = -(F_ab + F_au u_b + F_bu u_a + F_uu u_a u_b) / F_u, so
//
//   C_a  = K_a + K_u u_a,
//   C_ab = K_ab + K_au u_b + K_bu u_a + K_uu u_a u_b + K_u u_ab.
//
// Everything is a sum over the group's samples of the derivatives of log L and
// of v in eta = x'beta + theta u (v' = v (1 - 2 mu), v'' = v (1 - 6 v)), times
// the derivative of eta: x in beta, u in theta and theta in u.
static double glmm_eval (glmm_t *m, const double *par, double *g, double *H) {

  int n = m->n, P = m->P, k = P + 1;
  double th = par[0], W = 1 + 2 * m->a, tt = th * th;

  // By variable: beta's, then what stands for 1 (times u: theta's; times
  // theta: u's). Sums of r = -2 (y - mu), W v, W v', W v'' times them.
  double *sr = m->sums, *s0 = sr + P + 2, *s1 = s0 + P + 2, *s2 = s1 + P + 2;
  double *ua = s2 + P + 2, *la = ua + P + 2;       // u_a and l_a, theta's first; l_u last

  for (int s = 0; s < n; s++) {
    double e = 0;
    for (int c = 0; c < P; c++) e += m->X[s + (size_t) n * c] * par[c + 1];
    m->xb[s] = e;
  }
  for (int c = 0; c < k; c++) g[c] = 0;
  if (H) for (int c = 0; c < k * k; c++) H[c] = 0;

  mi_sum_t D = { 0, 0 };
  for (int j = 0; j < m->J; j++) {
    int    lo = m->gpos[j], hi = m->gpos[j + 1];
    double u  = m->u[j] = glmm_mode(m, j, th), R = 0, nu, e;

    mi_sum_t ll = { 0, 0 };
    for (int c = 0; c < 4 * (P + 2); c++) sr[c] = 0;
    for (int i = lo; i < hi; i++) {
      int    s   = m->gidx[i], y = m->y[s] != 0;
      double eta = m->xb[s] + th * u, mu = lg_both(eta, &nu, &e);
      double r = y ? -2 * nu : 2 * mu, v = W * mu * nu, v1 = v * (nu - mu), v2 = v * (1 - 6 * mu * nu);
      m->mu[s] = mu; m->nu[s] = nu;
      mi_sum_add(&ll, -log1p(e) - ((eta < 0) == y ? fabs(eta) : 0));   // -log(1 + exp(-eta)), or of eta
      R += y ? W * nu - m->a : m->a - W * mu;
      for (int c = 0; c <= P; c++) {
        double x = c < P ? m->X[s + (size_t) n * c] : 1;
        sr[c] += r * x; s0[c] += v * x; s1[c] += v1 * x; s2[c] += v2 * x;
      }
    }

    double S = s0[P], L = 1 + tt * S;
    mi_sum_add(&D, -2 * mi_sum_get(ll) + u * u + log1p(tt * S));

    // F_u = L; u_a; l_a.
    double lu = tt * th * s1[P], Ku = th * sr[P] + 2 * u + lu / L;
    ua[0] = (R - th * u * S) / L;
    la[0] = tt * u * s1[P] + 2 * th * S;
    for (int c = 0; c < P; c++) { ua[c + 1] = -th * s0[c] / L; la[c + 1] = tt * s1[c]; }
    g[0] += u * sr[P] + la[0] / L + Ku * ua[0];
    for (int c = 0; c < P; c++) g[c + 1] += sr[c] + la[c + 1] / L + Ku * ua[c + 1];
    if (!H) continue;

    // 2 sum v = 2 s0 / W: the second derivative of -2 log L.
    double Fuu = tt * th * s1[P], q = 2 / W;
    double Kuu = q * tt * S + 2 + tt * tt * s2[P] / L - lu * lu / (L * L);
    for (int a = 0; a < k; a++) {
      // Of a with u: eta_theta,u = 1.
      double sa0 = a ? s0[a - 1] : u * S, sa1 = a ? s1[a - 1] : u * s1[P], sa2 = a ? s2[a - 1] : u * s2[P];
      double Fau = tt * sa1 + (a ? 0 : 2 * th * S);
      double lau = tt * th * sa2 + (a ? 0 : 2 * tt * s1[P] + tt * s1[P]);
      double Kau = q * th * sa0 + lau / L - la[a] * lu / (L * L) + (a ? 0 : sr[P]);
      for (int b = 0; b <= a; b++) {
        double sb0 = b ? s0[b - 1] : u * S, sb1 = b ? s1[b - 1] : u * s1[P], sb2 = b ? s2[b - 1] : u * s2[P];
        double Fbu = tt * sb1 + (b ? 0 : 2 * th * S);
        double lbu = tt * th * sb2 + (b ? 0 : 3 * tt * s1[P]);
        double Kbu = q * th * sb0 + lbu / L - la[b] * lu / (L * L) + (b ? 0 : sr[P]);
        // What isn't a sum of x x' (those are added below).
        double Kab = -la[a] * la[b] / (L * L), Fab = 0;
        if (!a) {        // theta, theta
          Kab += q * u * u * S + (tt * u * u * s2[P] + 4 * th * u * s1[P] + 2 * S) / L;
          Fab  = 2 * u * S + th * u * u * s1[P];
        }
        else if (!b) {   // beta, theta
          Kab += q * u * sa0 + (tt * u * sa2 + 2 * th * sa1) / L;
          Fab  = sa0 + th * u * sa1;
        }
        double uab = -(Fab + Fau * ua[b] + Fbu * ua[a] + Fuu * ua[a] * ua[b]) / L;
        H[a + (size_t) k * b] += Kab + Kau * ua[b] + Kbu * ua[a] + Kuu * ua[a] * ua[b] + Ku * uab;
      }
    }
    for (int i = lo; i < hi; i++) {
      int    s = m->gidx[i];
      double mu = m->mu[s], v = mu * (nu = m->nu[s]);
      double w = 2 * v + W * v * (tt * (1 - 6 * v) - Ku * th * (nu - mu)) / L;
      for (int a = 0; a < P; a++) {
        double x = w * m->X[s + (size_t) n * a];
        for (int b = 0; b <= a; b++) H[a + 1 + (size_t) k * (b + 1)] += x * m->X[s + (size_t) n * b];
      }
    }
  }
  if (H) for (int a = 0; a < k; a++) for (int b = 0; b < a; b++) H[b + (size_t) k * a] = H[a + (size_t) k * b];

  return mi_sum_get(D);
}


// Cholesky solve of the k x k system H x = b (H overwritten by its factor);
// 0 if H isn't positive definite.
static int m3_chol_solve (double *H, int k, double *b) {
  for (int j = 0; j < k; j++) {
    double d = H[j + (size_t) k * j];
    for (int m = 0; m < j; m++) d -= H[j + (size_t) k * m] * H[j + (size_t) k * m];
    if (!(d > 0)) return 0;
    d = sqrt(d);
    H[j + (size_t) k * j] = d;
    for (int i = j + 1; i < k; i++) {
      double v = H[i + (size_t) k * j];
      for (int m = 0; m < j; m++) v -= H[i + (size_t) k * m] * H[j + (size_t) k * m];
      H[i + (size_t) k * j] = v / d;
    }
  }
  if (b) {
    for (int i = 0; i < k; i++) {
      double v = b[i];
      for (int m = 0; m < i; m++) v -= H[i + (size_t) k * m] * b[m];
      b[i] = v / H[i + (size_t) k * i];
    }
    for (int i = k - 1; i >= 0; i--) {
      double v = b[i];
      for (int m = i + 1; m < k; m++) v -= H[m + (size_t) k * i] * b[m];
      b[i] = v / H[i + (size_t) k * i];
    }
  }
  return 1;
}


// Newton's method with a line search, from par, which gets the minimum: over
// (theta, beta), or over beta alone (`fixed`). 1 at the minimum, which is when
// a step is below `tol` (the next would be its square), 0 if it stopped short.
// *crit: the criterion there; g, H: its gradient and Hessian there. work: 2 k + k^2 doubles, k = P + 1.
static int glmm_newton (glmm_t *m, double *par, int fixed, double tol, double *g, double *H, double *work, double *crit) {

  int k = m->P + 1, f = fixed ? 1 : 0, K = k - f;
  double *d  = work;  work += k;
  double *pn = work;  work += k;
  double *A  = work;

  double C = *crit = glmm_eval(m, par, g, H);
  for (int it = 0; it < 200; it++) {
    if (!mi_isfinite(C)) return 0;

    // Newton's direction, regularized until H is positive definite.
    double lam = 0, dmax = 0;
    for (int c = f; c < k; c++) if (fabs(H[c + (size_t) k * c]) > dmax) dmax = fabs(H[c + (size_t) k * c]);
    for (int tries = 0; ; tries++) {
      for (int a = 0; a < K; a++) {
        for (int b = 0; b < K; b++) A[a + (size_t) K * b] = H[a + f + (size_t) k * (b + f)];
        A[a + (size_t) K * a] += lam;
        d[a + f] = -g[a + f];
      }
      if (m3_chol_solve(A, K, d + f)) break;
      if (tries == 60) return 0;
      lam = lam > 0 ? lam * 10 : 1e-8 * (dmax > 0 ? dmax : 1);
    }

    // Half as far, until the criterion falls (it is flat to rounding when the
    // step should gain less than its last digits).
    double slope = 0, t = 1, Cn = NAN, smax = 0;
    int    ok = 0;
    for (int c = f; c < k; c++) slope += g[c] * d[c];
    for (int ls = 0; ls < 60 && !ok; ls++) {
      if (ls) t /= 2;
      pn[0] = par[0];
      for (int c = f; c < k; c++) pn[c] = par[c] + t * d[c];
      pn[0] = fabs(pn[0]);
      Cn = glmm_eval(m, pn, g, H);
      ok = mi_isfinite(Cn) && (Cn <= C + 1e-4 * t * slope || -slope < 1e-12 * (1 + fabs(C)));
    }
    if (!ok) { *crit = glmm_eval(m, par, g, H); return 0; }
    for (int c = f; c < k; c++) { double v = fabs(t * d[c]) / (1 + fabs(par[c])); if (v > smax) smax = v; }
    memcpy(par, pn, (size_t) k * sizeof(double));
    *crit = C = Cn;
    if (smax < tol && !(lam > 0)) return 1;
  }
  return 0;
}


// The minimum over (theta, beta), into best (theta >= 0), from the fixed
// effects' fit in par. The criterion can have several: theta = 0, where its
// derivative is always 0, and up to two seen inside, when a feature is rare or
// the groups are nearly all of one kind. So the criterion's minimum over beta
// is followed from theta = 0 upward, by factors of 2, and every theta between
// two of these where its derivative turns from below 0 to above is taken as a
// start for Newton's method over both: the lowest is the estimate, whatever a
// search from one start would find. 0 when there is none.
// work: 5 k + 2 k^2 doubles.
static int glmm_minimum (glmm_t *m, double *par, double *best, double *work, double *crit) {

  int k = m->P + 1, missed = 0;
  double *g   = work;  work += k;
  double *H   = work;  work += (size_t) k * k;
  double *was = work;  work += k;
  double *at  = work;  work += k;
  double  C, slope;

  *crit = INFINITY;
  for (int j = 0; j < m->J; j++) m->u[j] = 0;

  par[0] = 0;
  if (!glmm_newton(m, par, 1, 1e-9, g, H, work, &C)) return 0;   // # nocov (a logistic regression's minimum)
  slope = H[0];                       // (H is diagonal between theta and beta there.)
  memcpy(best, par, (size_t) k * sizeof(double));   // (If it is a saddle, a minimum near it is lower.)
  *crit = C;

  for (double th = 0.125; th < 5000; th *= 2) {
    memcpy(was, par, (size_t) k * sizeof(double));
    par[0] = th;
    glmm_newton(m, par, 1, 1e-3, g, H, work, &C);  // (Where it stops short, on a ridge, it goes on from there.)
    if (!mi_isfinite(C)) return 0;                 // # nocov
    if (slope < 0 && g[0] >= 0) {
      double w = was[0] > 0 ? -slope / (g[0] - slope) : 0.5;
      for (int c = 0; c < k; c++) at[c] = was[c] + w * (par[c] - was[c]);
      slope = g[0];
      double Ct;
      int    ok = glmm_newton(m, at, 0, 1e-9, g, H, work, &Ct);
      if (Ct < *crit) { memcpy(best, at, (size_t) k * sizeof(double)); *crit = Ct; missed = !ok; }
    }
    else slope = g[0];
    if (th >= 32 && slope > 0) break;
  }
  return !missed;
}


// Fits; writes coef, se (P) and *theta; returns a status.
// work: 9 k + 4 k^2 doubles, k = P + 1.
static int m3_glmm (glmm_t *m, double *par, double *work, double *coef, double *se, double *theta) {

  int P = m->P, k = P + 1;
  double *best = work;  work += k;
  double *d    = work;  work += k;
  double *H    = work;  work += (size_t) k * k;
  double *A    = work;  work += (size_t) k * k;
  double *g    = work;

  for (int c = 0; c < P; c++) coef[c] = se[c] = NAN;
  *theta = NAN;

  double crit;
  if (!glmm_minimum(m, par, best, work, &crit)) return M3_NO_CONV;
  for (int c = 1; c < k; c++) if (!(fabs(best[c]) < 1e3)) return M3_NO_CONV;

  glmm_eval(m, best, g, H);
  int f = 0;

  // A singular fit (theta < 1e-4, lme4's isSingular()): glmer computes no
  // Hessian, and its standard errors are those of the penalized least
  // squares at the conditional modes, the fixed effects' Schur complement
  // X'WX - sum_j theta^2 / (1 + theta^2 S_j) (X'W 1_j)(X'W 1_j)'.
  if (best[0] < 1e-4) {
    int    n = m->n;
    double th = best[0], W = 1 + 2 * m->a;
    f = 1;
    for (int r = 0; r < P * P; r++) H[r] = 0;
    for (int j = 0; j < m->J; j++) {
      double S = 0;
      for (int c = 0; c < P; c++) d[c] = 0;
      for (int i = m->gpos[j]; i < m->gpos[j + 1]; i++) {
        int    s = m->gidx[i];
        double w = W * m->mu[s] * m->nu[s];
        S += w;
        for (int c = 0; c < P; c++) {
          d[c] += w * m->X[s + (size_t) n * c];
          for (int r = 0; r < P; r++) H[r + (size_t) P * c] += w * m->X[s + (size_t) n * c] * m->X[s + (size_t) n * r];
        }
      }
      double q = th * th / (1 + th * th * S);
      for (int c = 0; c < P; c++) for (int r = 0; r < P; r++) H[r + (size_t) P * c] -= q * d[c] * d[r];
    }
  }

  // Otherwise the fixed-effects block of 2 H^-1.
  int K = k - f;
  for (int c = 0; c < P; c++) {
    for (int r = 0; r < K; r++) d[r] = r == c + 1 - f;
    memcpy(A, H, (size_t) K * K * sizeof(double));
    if (!m3_chol_solve(A, K, d)) return M3_NO_CONV;
    se[c]   = sqrt((f ? 1 : 2) * d[c + 1 - f]);
    coef[c] = best[c + 1];
  }
  *theta = best[0];
  return M3_OK;
}



//======================================================
// Each feature's fit.
//======================================================
static void *m3_worker (void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;

  int n = m3_tab.n, D = m3_tab.D, P = m3_P, J = m3_J;
  double      *mem  = m3_mem  + (size_t) thread_i * m3_mem_sz;
  int         *imem = m3_imem + (size_t) thread_i * m3_imem_sz;
  mi_sum_t *acc = m3_acc ? m3_acc + (size_t) thread_i * ((size_t) J + 1) : NULL;

  double *y    = mem;  mem += n;
  double *yo   = mem;  mem += n;
  double *qty  = mem;  mem += n;
  double *coef = mem;  mem += P;
  double *se   = mem;  mem += P;
  double *df   = mem;  mem += P;
  double *vc   = mem;  mem += (size_t) P * P;
  double *Xr   = mem;  mem += (size_t) n * P;
  double *fmem = mem;  mem += flm_doubles(n, P, 0);
  int    *rows = imem; imem += n;
  int    *gr   = imem; imem += n;
  int    *gmap = imem; imem += J + 1;
  int    *keep = imem; imem += P;
  int    *piv  = imem; imem += P;

  flm_t q;
  flm_init(&q, fmem, piv, n, P, 0);

  // Prevalence, fixed effects.
  glm_work_t gw;
  if (m3_prev) {
    m3_glm_init(&gw, mem, piv, n, P);  mem += m3_glm_doubles(n, P);
  }

  // Prevalence, a random intercept.
  glmm_t gm;
  double *gpar = NULL, *gwork = NULL, *swork = NULL;
  int    *gidx = NULL, *gpos = NULL;
  if (m3_prev && m3_grp) {
    gidx = imem; imem += n;
    gpos = imem; imem += J + 1;
    for (int j = 0; j <= J; j++) gpos[j] = 0;
    for (int s = 0; s < n; s++) gpos[m3_grp[s] + 1]++;
    for (int j = 0; j < J; j++) gpos[j + 1] += gpos[j];
    for (int j = 0; j < J; j++) gmap[j] = gpos[j];
    for (int s = 0; s < n; s++) gidx[gmap[m3_grp[s]]++] = s;
    gm.X = m3_X; gm.gidx = gidx; gm.gpos = gpos; gm.n = n; gm.P = P; gm.J = J; gm.a = m3_a;
    gm.u  = mem; mem += J;
    gm.xb = mem; mem += n;
    gm.mu = mem; mem += n;
    gm.nu = mem; mem += n;
    gm.sums = mem; mem += 6 * ((size_t) P + 2);
    gpar  = mem; mem += P + 1;
    gwork = mem; mem += 9 * ((size_t) P + 1) + 4 * ((size_t) P + 1) * (P + 1);
    swork = mem; mem += n + 2 * (size_t) P * P + 4 * (size_t) P;
  }

  // Abundance, a random intercept.
  double *lxd = NULL, *lmm = NULL;
  if (!m3_prev && m3_grp) {
    lxd = mem; mem += lmm_design_doubles(n, P, J);
    lmm = mem; mem += lmm_doubles(n, P, J);
  }

  for (int f = thread_i; f < D; f += n_threads) {

    m3_column(f, y, m3_prev);

    int no = 0;
    for (int s = 0; s < n; s++) if (!mi_isnan(y[s])) { rows[no] = s; yo[no++] = y[s]; }

    for (int j = 0; j < P; j++) {
      coef[j] = se[j] = df[j] = NAN;
      m3_xsd[f + (size_t) D * j] = m3_xsd_of(
        m3_X + (size_t) n * j, m3_prev ? NULL : rows, no, m3_prev && m3_a > 0 ? 3 : 1 );
    }
    double rsd = NAN, th = NAN;
    int status = M3_OK, warn = 0;

    // All values the same (none, one, or equal).
    int same = 1;
    for (int i = 1; i < no; i++) if (yo[i] != yo[0]) { same = 0; break; }
    if (same) status = M3_SAME;

    // A factor's reference level without a sample (maaslin3's check), or
    // a factor with a single level among the samples (lm()'s contrasts
    // fail).
    if (!status && !m3_prev)
      for (int k = 0; k < m3_K && !status; k++) {
        const int *lv = m3_base + (size_t) n * k;
        int any = 0, two = 0;
        for (int i = 0; i < no; i++) {
          if (lv[rows[i]] == 1) any = 1;
          if (lv[rows[i]] != lv[rows[0]]) two = 1;
        }
        if (!any) status = M3_BASELINE;
        else if (!two) status = M3_ONE_LEVEL;
      }

    if (!status && !m3_prev && !m3_grp) {
      double rss;
      flm_decompose(&q, m3_X, n, rows, no, P, 1e-7);
      flm_fit(&q, yo, qty, coef, &rss);
      flm_se(&q, yo, qty, rss, 0, se, NULL);
      double dof = no - q.rank;
      for (int j = 0; j < P; j++) df[j] = dof;
      if (dof > 0) rsd = sqrt(rss / dof);
    }

    else if (!status && !m3_prev) {
      // The groups among the feature's samples.
      for (int j = 0; j < J; j++) gmap[j] = -1;
      int Jo = 0;
      for (int i = 0; i < no; i++) {
        int g0 = m3_grp[rows[i]];
        if (gmap[g0] < 0) gmap[g0] = Jo++;
      }
      // Number the groups in their original order.
      for (int j = 0, c = 0; j < J; j++) if (gmap[j] >= 0) gmap[j] = c++;
      for (int i = 0; i < no; i++) gr[i] = gmap[m3_grp[rows[i]]];

      if (Jo < 2)        status = M3_ONE_GROUP;
      else if (Jo >= no) status = M3_MANY_GROUPS;
      else {
        // The design columns of full rank among these samples.
        flm_decompose(&q, m3_X, n, rows, no, P, 1e-7);
        int r = q.rank;
        for (int j = 0; j < P; j++) keep[j] = 0;
        for (int j = 0; j < r; j++) keep[q.pivot[j]] = 1;
        int c = 0;
        for (int j = 0; j < P; j++) if (keep[j]) {
          for (int i = 0; i < no; i++) Xr[i + (size_t) no * c] = m3_X[rows[i] + (size_t) n * j];
          c++;
        }
        if (no - r <= 0) status = M3_FAILED;
        else {
          lmm_design_t des;
          lmm_design_init_mem(&des, Xr, gr, no, r, Jo, lxd, acc);
          double sigma, dev;
          double t = lmm_fit(&des, yo, -1, lmm, coef, vc, df, &sigma, &dev);
          if (mi_isnan(t)) status = M3_NO_VARIANCE;
          else {
            // Back to the design's columns.
            for (int j = P - 1, cc = r - 1; j >= 0; j--) {
              if (keep[j]) {
                double cf = coef[cc], v = vc[cc + (size_t) r * cc], dd = df[cc];
                coef[j] = cf; se[j] = sqrt(v); df[j] = dd; cc--;
              }
              else coef[j] = se[j] = df[j] = NAN;
            }
            rsd = sigma;
            th  = t;
          }
        }
      }
      if (status) for (int j = 0; j < P; j++) coef[j] = se[j] = df[j] = NAN;
    }

    else if (!status && !m3_grp) {
      warn = m3_glm(m3_X, n, P, y, m3_a, &gw, coef, se);
      for (int j = 0; j < P; j++) df[j] = INFINITY;
    }

    else if (!status && m3_separated(m3_Q, n, P, y, swork, rows)) status = M3_SEPARATED;

    else if (!status) {
      // From the fixed-effects fit.
      m3_glm(m3_X, n, P, y, m3_a, &gw, coef, se);
      for (int j = 0; j < P; j++) gpar[j + 1] = mi_isfinite(coef[j]) ? coef[j] : 0;
      gm.y = y;
      status = m3_glmm(&gm, gpar, gwork, coef, se, &th);
      for (int j = 0; j < P; j++) df[j] = INFINITY;
    }

    for (int j = 0; j < P; j++) {
      m3_coef[f + (size_t) D * j] = coef[j];
      m3_se[f + (size_t) D * j]   = se[j];
      m3_df[f + (size_t) D * j]   = df[j];
    }
    m3_status[f] = status;
    m3_warn[f]   = warn;
    m3_nobs[f]   = no;
    m3_rsd[f]    = rsd;
    m3_theta[f]  = th;

    mi_sum_t s = { 0, 0 };
    for (int i = 0; i < no; i++) mi_sum_add(&s, yo[i]);
    m3_mean[f] = (no && !m3_prev) ? mi_sum_div(s, no) : (m3_prev ? mi_sum_div(s, n) : NAN);
  }

  return NULL;
}



//======================================================
// Fits every feature's abundance (model 0)
// or prevalence (model 1) model, for a table by feature
// (not normalized).
//
//   norm       0 none, 1 percent (TSS), 2 rclr (CLR).
//   log2_values  1: log2 of the normalized values.
//   X          n x P design.
//   groups     1-based random intercept groups, or NULL.
//   base       n x K matrix: each sample's level
//              of factor k (1: the reference; abundance),
//              or NULL.
//   a          The augmentation's weight (0: none).
//
// Fills coef, se, df, xsd (D x P), status, warn, n_obs,
// mean, rsd, theta (D). df: residual (lm),
// Satterthwaite (lmer) or Inf (logistic). xsd: the design
// column's standard deviation over the samples fitted,
// NaN where it is 0 / 1. mean: the mean log2 abundance
// where present, or the prevalence.
//======================================================
void maaslin3_fit(
    const da_table_t *tab, int norm, int log2_values, const double *X, int P,
    int model, const int *groups, const int *base, int K, double a,
    int n_thr, double *coef, double *se, double *df, double *xsd,
    int *status, int *warn, double *n_obs, double *mean, double *rsd,
    double *theta ) {

  // The mixed logistic model takes a design of full rank: that of the columns that are no
  // combination of the others (as glmer() drops these), whose coefficients are then NaN.
  if (model && groups && P > 1) {
    int     n = tab->n, D = tab->D;
    flm_t   q;
    flm_init(&q, (double *) mi_alloc(flm_doubles(n, P, 0), sizeof(double)), (int *) mi_alloc((size_t) P + 1, sizeof(int)), n, P, 0);
    flm_decompose(&q, X, n, NULL, n, P, 1e-7);
    int r = q.rank;
    if (r < P) {
      int    *at = (int *) mi_alloc((size_t) P, sizeof(int)), c = 0;
      double *Xr = (double *) mi_alloc((size_t) n * r + 1, sizeof(double)), *part = (double *) mi_alloc(4 * (size_t) D * r + 1, sizeof(double));
      for (int j = 0; j < P; j++) at[j] = -1;
      for (int j = 0; j < r; j++) at[q.pivot[j]] = 0;
      for (int j = 0; j < P; j++) if (at[j] == 0) { memcpy(Xr + (size_t) n * c, X + (size_t) n * j, (size_t) n * sizeof(double)); at[j] = c++; }
      double *to[4] = { coef, se, df, xsd };
      maaslin3_fit(tab, norm, log2_values, Xr, r, model, groups, base, K, a, n_thr, part, part + (size_t) D * r, part + 2 * (size_t) D * r, part + 3 * (size_t) D * r,
                   status, warn, n_obs, mean, rsd, theta);
      for (int k = 0; k < 4; k++) for (int j = 0; j < P; j++) for (int f = 0; f < D; f++)
        to[k][f + (size_t) D * j] = at[j] < 0 ? NAN : part[(size_t) k * D * r + f + (size_t) D * at[j]];
      return;
    }
  }

  m3_prepare(tab, norm);
  m3_log  = log2_values;
  m3_prev = model;
  m3_a    = a;

  int n = m3_tab.n, D = m3_tab.D;
  m3_X = X;
  m3_P = P;
  if (model && groups) {
    double *q = (double *) mi_alloc((size_t) n * P + 1, sizeof(double));
    m3_basis(X, n, P, q);
    m3_Q = q;
  }

  int *grp = NULL, J = 0;
  if (groups) {
    grp = (int *) mi_alloc((size_t) n + 1, sizeof(int));
    for (int s = 0; s < n; s++) { grp[s] = groups[s] - 1; if (grp[s] + 1 > J) J = grp[s] + 1; }
  }
  m3_grp = grp;
  m3_J   = J;

  m3_base = base;
  m3_K    = base ? K : 0;

  int nt = threads_for(n_thr, (double) D * n * (P + 2) * (grp ? 40 : 4) * (m3_prev ? 10 : 1), 1e6);

  m3_mem_sz = 3 * (size_t) n + 3 * (size_t) P + (size_t) P * P + (size_t) n * P + flm_doubles(n, P, 0) + 16;
  if (m3_prev) m3_mem_sz += m3_glm_doubles(n, P);
  if (m3_prev && grp) m3_mem_sz += J + 4 * (size_t) n + 20 * ((size_t) P + 2) + 6 * ((size_t) P + 1) * (P + 1);
  if (!m3_prev && grp) m3_mem_sz += lmm_design_doubles(n, P, J) + lmm_doubles(n, P, J);
  m3_imem_sz = 4 * (size_t) n + 2 * ((size_t) J + 1) + 2 * (size_t) P + 8;

  m3_mem  = (double *) mi_alloc((size_t) nt * m3_mem_sz, sizeof(double));
  m3_imem = (int *)    mi_alloc((size_t) nt * m3_imem_sz, sizeof(int));
  m3_acc = grp ? mi_alloc_sums((size_t) nt * ((size_t) J + 1)) : NULL;

  m3_coef = coef; m3_se = se; m3_df = df; m3_xsd = xsd;
  m3_status = status; m3_warn = warn;
  m3_nobs = n_obs; m3_mean = mean; m3_rsd = rsd; m3_theta = theta;

  run_parallel(m3_worker, nt, D < 100 ? 100 : D);
}



//======================================================
// The median comparison's covariances.
//======================================================
#define M3_BLOCK 256

static const double *mc_coef, *mc_se, *mc_sims;
static const int    *mc_use;
static int           mc_nc, mc_nsims, mc_nblocks;
static uint64_t      mc_seed, mc_key;
static double        mc_center;
static double       *mc_med, *mc_bz, *mc_bzm, *mc_buf;


// The k-th smallest (0-based) of x[0..n-1], rearranging x.
static double m3_select (double *x, int n, int k) {
  int lo = 0, hi = n - 1;
  while (hi > lo) {
    int mid = lo + (hi - lo) / 2;
    // Median of three as the pivot.
    double a = x[lo], b = x[mid], c = x[hi];
    double pv = a < b ? (b < c ? b : (a < c ? c : a)) : (a < c ? a : (b < c ? c : b));
    int i = lo, j = hi;
    while (i <= j) {
      while (x[i] < pv) i++;
      while (x[j] > pv) j--;
      if (i <= j) { double t = x[i]; x[i] = x[j]; x[j] = t; i++; j--; }
    }
    if (k <= j) hi = j;
    else if (k >= i) lo = i;
    else return x[k];
  }
  return x[k];
}


static void *mc_worker (void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  int nc = mc_nc;

  double *z   = mc_buf + (size_t) thread_i * 2 * ((size_t) nc + 1);
  double *buf = z + nc + 1;

  for (int b = thread_i; b < mc_nblocks; b += n_threads) {

    double *bz  = mc_bz  + (size_t) b * nc;
    double *bzm = mc_bzm + (size_t) b * nc;
    for (int j = 0; j < nc; j++) bz[j] = bzm[j] = 0;

    int s1 = (b + 1) * M3_BLOCK;
    if (s1 > mc_nsims) s1 = mc_nsims;

    for (int s = b * M3_BLOCK; s < s1; s++) {
      if (mc_sims) memcpy(z, mc_sims + (size_t) nc * s, (size_t) nc * sizeof(double));
      else {
        rng_t rng;
        rng_seed(&rng, mc_seed, (mc_key << 32) + (uint64_t) s);
        for (int j = 0; j < nc; j++) z[j] = rng_norm(&rng);
      }
      int nu = 0;
      for (int j = 0; j < nc; j++) if (mc_use[j]) buf[nu++] = mc_coef[j] + mc_se[j] * z[j];
      double med;
      if (nu == 0) med = NAN;
      else if (nu % 2) med = m3_select(buf, nu, nu / 2);
      else {
        double hi = m3_select(buf, nu, nu / 2);
        double lo = buf[0];
        for (int i = 1; i < nu / 2; i++) if (buf[i] > lo) lo = buf[i];
        med = (lo + hi) / 2;
      }
      mc_med[s] = med;
      double dm = med - mc_center;
      for (int j = 0; j < nc; j++) { bz[j] += z[j]; bzm[j] += z[j] * dm; }
    }
  }
  return NULL;
}


//======================================================
// For nc features with coefficients `coef` and standard errors `se`, n_sims draws of them all
// (coef + se z, z standard normal: from PCG streams
// keyed by (seed, key, draw), or the columns of `sims`),
// the median of the `use` ones in each draw, and each
// feature's sample covariance with it. `center` (near
// the medians) is subtracted from them for accuracy.
// Fills cov (nc) and medians (n_sims).
//======================================================
void maaslin3_median(
    int nc, const double *coef, const double *se, const int *use, int n_sims,
    int seed, int key, const double *sims, double center, int n_thr,
    double *cov, double *medians ) {

  mc_nc     = nc;
  mc_nsims  = n_sims;
  mc_coef   = coef;
  mc_se     = se;
  mc_use    = use;
  mc_seed   = (uint64_t) (uint32_t) seed;
  mc_key    = (uint64_t) key;
  mc_sims   = sims;
  mc_center = center;
  mc_nblocks = (mc_nsims + M3_BLOCK - 1) / M3_BLOCK;

  int nt = threads_for(n_thr, (double) mc_nsims * mc_nc * 20, 1e6);
  if (nt > mc_nblocks) nt = mc_nblocks;
  if (nt < 1) nt = 1;

  mc_med = medians;
  mc_bz  = (double *) mi_alloc((size_t) mc_nblocks * mc_nc + 1, sizeof(double));
  mc_bzm = (double *) mi_alloc((size_t) mc_nblocks * mc_nc + 1, sizeof(double));
  mc_buf = (double *) mi_alloc((size_t) nt * 2 * ((size_t) mc_nc + 1), sizeof(double));

  run_parallel(mc_worker, nt, mc_nblocks < 100 ? 100 : mc_nblocks);

  // Sums over the blocks, in order.
  mi_sum_t sm = { 0, 0 };
  for (int s = 0; s < mc_nsims; s++) mi_sum_add(&sm, mc_med[s] - mc_center);
  double N = mc_nsims;
  for (int j = 0; j < mc_nc; j++) {
    mi_sum_t sz = { 0, 0 }, szm = { 0, 0 };
    for (int b = 0; b < mc_nblocks; b++) {
      mi_sum_add(&sz, mc_bz[(size_t) b * mc_nc + j]);
      mi_sum_add(&szm, mc_bzm[(size_t) b * mc_nc + j]);
    }
    cov[j] = mc_se[j] * ((mi_sum_get(szm) - mi_sum_get(sz) * mi_sum_get(sm) / N) / (N - 1));
  }
}
