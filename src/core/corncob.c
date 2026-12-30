// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// corncob's beta-binomial regression (Martin, Witten & Willis 2020), written
// clean room from the paper, corncob 0.4.2's documentation and its outputs;
// corncob's code (GPL) was not read. How each rule was settled is recorded
// in plans/corncob.md. R/corncob.r is the front end.
//
// Feature f's count W_i of sample i, out of the sample's total M_i, is
// beta-binomial with mean proportion mu_i and over-dispersion phi_i:
//
//   logit(mu_i) = eta_i = X_i beta,   logit(phi_i) = zeta_i = Z_i gamma,
//
// so the beta's shapes are a_i = mu_i tau_i, b_i = (1 - mu_i) tau_i, with
// tau_i = 1 / phi_i - 1 = exp(-zeta_i). Up to the binomial coefficient,
//
//   l_i = lgamma(W + a) - lgamma(a) + lgamma(M - W + b) - lgamma(b)
//         - lgamma(M + tau) + lgamma(tau),
//
// whose derivatives in (mu, tau) are differences of digamma and trigamma
// functions (cc_obs()). The fit maximizes the log-likelihood by Newton
// steps on the observed information (the Hessian corncob's standard errors
// use), damped as Levenberg-Marquardt where a step fails, from a binomial
// GLM's coefficients and a moment estimate of phi.
//
// Counts that vary no more than a binomial's (or less) have their highest
// likelihood at phi = 0, which no coefficient of logit(phi) reaches: gamma runs
// to minus infinity, and where the steps stop is the tolerance's. cc_fit() then
// takes the limit itself: the samples whose phi goes to 0 are binomial, the others
// keep the part of gamma that they determine, and a coefficient that they
// don't determine is NaN. The abundance coefficients, their standard
// errors and the likelihood are those of that limit.
//
//   corncob_scan()  Per feature: -1 if it is zero everywhere, else bit 1 if
//                   the abundance design restricted to the samples with
//                   0 < W < M has lower rank than the design, bit 2 the
//                   same for the variability design. Only then can the
//                   fit diverge (separation); R checks those exactly.
//   corncob_fit()   The fits, the Wald and likelihood ratio statistics of
//                   single coefficients, and the parametric bootstrap.

#include "corncob.h"
#include "special.h"
#include "stats.h"

#define CC_SMALL  8     // sum the terms of a gamma ratio up to this many
#define CC_ETA    100   // |eta| beyond this: a step is refused
#define CC_ZETA   200   // |zeta| beyond this: a step is refused (without
                        // over-dispersion, zeta drifts to about -40 before
                        // the likelihood stops rising)


typedef struct {
  const da_table_t *tab;
  int           n, p, q, k;    // samples; columns of X, Z; p + q
  double        all;           // the sum of the totals
  const double *M, *X, *Z;     // totals; n x p; n x q (column-major)
  int           max_iters;
  double        tol;
  const int    *skip;          // per feature: 1 to leave unfitted
  int           T;             // tests
  const int    *t_mod;         // per test: 0 abundance (X), 1 variability (Z)
  const int    *t_col;         //           its column, 0-based
  int           lrt, n_draws;
  uint64_t      seed;
  size_t        ws_size;
  double       *ws;
  const double *x0, *z0;       // p, q: what was taken from the columns; or NULL
  int           xi, zi;        // the intercepts' columns
  flm_t        *flm;           // per thread, for the rank checks
  // Out.
  double *coef, *se, *loglik, *stat, *n_ge, *n_ok;
  int    *conv, *iters, *conv0;
} cc_t;

static const cc_t *CC;


//======================================================
// Differences of gamma functions at x > 0 and x + k,
// k a whole number >= 0: sums for small k, asymptotic
// series for large x, else the functions themselves.
//======================================================
static inline double cc_lgd (double x, double k) {   // lgamma(x + k) - lgamma(x)
  if (k == 0) return 0;
  if (k <= CC_SMALL) {
    double s = 0;
    for (int i = 0; i < (int) k; i++) s += log(x + i);
    return s;
  }
  if (x >= 1e3) {
    double y = x + k;
    return (x - 0.5) * log1p(k / x) + k * log(y) - k - k / (12 * x * y) -
      (1 / (y * y * y) - 1 / (x * x * x)) / 360;
  }
  return sp_lgamma(x + k) - sp_lgamma(x);
}

static inline double cc_psd (double x, double k) {   // mi_digamma(x + k) - mi_digamma(x)
  if (k == 0) return 0;
  if (k <= CC_SMALL) {
    double s = 0;
    for (int i = 0; i < (int) k; i++) s += 1 / (x + i);
    return s;
  }
  if (x >= 1e3) {
    double y = x + k, x2 = x * x, y2 = y * y;
    return log1p(k / x) + k / (2 * x * y) + k * (x + y) / (12 * x2 * y2) -
      (1 / (x2 * x2) - 1 / (y2 * y2)) / 120;
  }
  return sp_digamma(x + k) - sp_digamma(x);
}

static inline double cc_trd (double x, double k) {   // mi_trigamma(x + k) - mi_trigamma(x)
  if (k == 0) return 0;
  if (k <= CC_SMALL) {
    double s = 0;
    for (int i = 0; i < (int) k; i++) s -= 1 / ((x + i) * (x + i));
    return s;
  }
  if (x >= 1e3) {
    double y = x + k, x2 = x * x, y2 = y * y;
    return -(k / (x * y) + k * (x + y) / (2 * x2 * y2) +
             k * (y2 + x * y + x2) / (6 * x2 * x * y2 * y) -
             (1 / (x2 * x2 * x) - 1 / (y2 * y2 * y)) / 30);
  }
  return sp_trigamma(x + k) - sp_trigamma(x);
}


//======================================================
// Near the binomial limit (tau much larger than the
// counts), the terms in tau cancel to leading order, and
// their differences are computed from series in 1/x of
// the power sums sigma_p(k; x) = sum_{i < k} (i / x)^p:
// with beta_p = sigma_p(W; a) + sigma_p(V; b) -
// sigma_p(M; tau) and gamma_p = sigma_p(W; a) / mu -
// sigma_p(V; b) / (1 - mu),
//
//   l          = W log mu + V log(1 - mu) + sum (-1)^(p+1) beta_p / p
//   dl/dzeta   = sum (-1)^(p+1) beta_p
//   d2l/dzeta2 = sum (-1)^(p+1) p beta_p
//   dl/dmu     = sum_{p >= 0} (-1)^p gamma_p
//   tau d2l/(dmu dtau) = sum (-1)^(p+1) p gamma_p
//   d2l/dmu2   = -sum_{p >= 0} (-1)^p (p + 1) (sigma_p(W; a) / mu^2
//                + sigma_p(V; b) / (1 - mu)^2)
//
// (sums from p = 1 unless shown), from the expansions of
// log(x + i), 1 / (x + i) and 1 / (x + i)^2 in i / x.
//======================================================
#define CC_SERIES 0.1   // the series when every (k - 1) / x is below this
#define CC_TERMS  40

// s[p] = sigma_p(k; x), p = 0 .. P: directly for small k, else by the
// recurrence k^(p+1) = sum_{j <= p} mi_choose(p + 1, j) S_j(k) of the power
// sums S_p(k) = x^p sigma_p(k; x).
static void cc_sigma (double k, double x, int P, double *s) {
  for (int p = 0; p <= P; p++) s[p] = 0;
  if (k <= 0) return;
  if (k <= 32) {
    for (int i = 0; i < (int) k; i++) {
      double t = 1, u = i / x;
      for (int p = 0; p <= P; p++) { s[p] += t; t *= u; }
    }
    return;
  }
  double ix[CC_TERMS + 2], C[CC_TERMS + 2];
  ix[0] = 1;
  for (int p = 1; p <= P; p++) ix[p] = ix[p - 1] / x;
  for (int j = 0; j <= P + 1; j++) C[j] = 0;
  C[0] = 1; C[1] = 1;                     // row p + 1 = 1 of Pascal's triangle
  double kp = k;                          // k (k / x)^p
  s[0] = k;
  for (int p = 1; p <= P; p++) {
    for (int j = p + 1; j >= 1; j--) C[j] += C[j - 1];   // row p + 1
    kp *= k / x;
    double acc = kp;
    for (int j = 0; j < p; j++) acc -= C[j] * s[j] * ix[p - j];
    s[p] = acc / (p + 1);
  }
}

static double cc_obs_series (
    double W, double M, double eta, double mu, double omu, double tau,
    double a, double b, double r, int deriv, double *d ) {

  double V = M - W;
  int P = r > 0 ? (int) ceil(-39.2 / log(r)) + 1 : 1;   // r^P below 1e-17
  if (P > CC_TERMS) P = CC_TERMS;  // # nocov: r <= CC_SERIES gives P <= 19
  double sW[CC_TERMS + 1], sV[CC_TERMS + 1], sM[CC_TERMS + 1];
  cc_sigma(W, a, P, sW);
  cc_sigma(V, b, P, sV);
  cc_sigma(M, tau, P, sM);

  // log(mu) and log(1 - mu) from eta.
  double lmu  = eta >= 0 ? -log1p(exp(-eta)) : eta - log1p(exp(eta));
  double lomu = eta >= 0 ? -eta - log1p(exp(-eta)) : -log1p(exp(eta));
  double ll = (W > 0 ? W * lmu : 0) + (V > 0 ? V * lomu : 0);
  double lz = 0, lzz = 0, lm = W / mu - V / omu, lmt = 0;
  double lmm = -(W / (mu * mu) + V / (omu * omu));
  for (int p = 1; p <= P; p++) {
    double sg = (p & 1) ? 1 : -1;          // (-1)^(p + 1)
    double bp = sW[p] + sV[p] - sM[p];
    double gp = sW[p] / mu - sV[p] / omu;
    ll  += sg * bp / p;
    lz  += sg * bp;
    lzz += sg * p * bp;
    lm  -= sg * gp;
    lmt += sg * p * gp;
    lmm += sg * (p + 1) * (sW[p] / (mu * mu) + sV[p] / (omu * omu));
  }
  if (!deriv) return ll;

  double g = mu * omu;
  d[0] = lm * g;
  d[1] = lz;
  d[2] = lmm * g * g + lm * g * (omu - mu);
  d[3] = -g * lmt;
  d[4] = lzz;
  return ll;
}


//======================================================
// One sample's log-likelihood (without the binomial
// coefficient) at eta, zeta, and with `deriv` its first
// and second derivatives in them.
//======================================================
static inline double cc_obs (
    double W, double M, double eta, double zeta, int deriv, double *d ) {

  double mu, omu;
  if (eta >= 0) { double e = exp(-eta); mu = 1 / (1 + e); omu = e / (1 + e); }
  else          { double e = exp(eta);  mu = e / (1 + e); omu = 1 / (1 + e); }
  double tau = exp(-zeta);
  double a = mu * tau, b = omu * tau, V = M - W;

  double r = 0;
  if (W > 1     && (W - 1) / a   > r) r = (W - 1) / a;
  if (V > 1     && (V - 1) / b   > r) r = (V - 1) / b;
  if (M > 1     && (M - 1) / tau > r) r = (M - 1) / tau;
  if (r < CC_SERIES) return cc_obs_series(W, M, eta, mu, omu, tau, a, b, r, deriv, d);

  double ll = cc_lgd(a, W) + cc_lgd(b, V) - cc_lgd(tau, M);
  if (!deriv) return ll;

  double d1a = cc_psd(a, W), d1b = cc_psd(b, V), d1t = cc_psd(tau, M);
  double t1a = cc_trd(a, W), t1b = cc_trd(b, V), t1t = cc_trd(tau, M);

  double lm  = tau * (d1a - d1b);
  double lmm = tau * tau * (t1a + t1b);
  double lt  = mu * d1a + omu * d1b - d1t;
  double ltt = mu * mu * t1a + omu * omu * t1b - t1t;
  double lmt = (d1a - d1b) + tau * (mu * t1a - omu * t1b);
  double g   = mu * omu;

  d[0] = lm * g;                               // d/d eta
  d[1] = -tau * lt;                            // d/d zeta
  d[2] = lmm * g * g + lm * g * (omu - mu);    // d2/d eta2
  d[3] = -tau * g * lmt;                       // d2/d eta d zeta
  d[4] = tau * tau * ltt + tau * lt;           // d2/d zeta2
  return ll;
}


// The same at phi = 0: a binomial count.
static double cc_obs_binomial (double W, double M, double eta, double *d) {
  double mu, omu, V = M - W;
  if (eta >= 0) { double e = exp(-eta); mu = 1 / (1 + e); omu = e / (1 + e); }
  else          { double e = exp(eta);  mu = e / (1 + e); omu = 1 / (1 + e); }
  d[0] = W * omu - V * mu;
  d[1] = 0;
  d[2] = -M * mu * omu;
  d[3] = 0;
  d[4] = 0;
  double lmu  = eta >= 0 ? -log1p(exp(-eta)) : eta - log1p(exp(eta));
  double lomu = eta >= 0 ? -eta - log1p(exp(-eta)) : -log1p(exp(eta));
  return (W > 0 ? W * lmu : 0) + (V > 0 ? V * lomu : 0);
}


//======================================================
// Small dense linear algebra (k x k, column-major).
//======================================================

// Cholesky factor L of A + diag(dl) (lower, in L; dl NULL: none). 0
// unless positive definite.
static int cc_chol (const double *A, const double *dl, int k, double *L) {
  for (int j = 0; j < k; j++) {
    for (int i = j; i < k; i++) {
      double s = A[i + (size_t) k * j] + (i == j && dl ? dl[i] : 0);
      for (int m = 0; m < j; m++) s -= L[i + (size_t) k * m] * L[j + (size_t) k * m];
      if (i == j) {
        if (!(s > 0)) return 0;
        L[j + (size_t) k * j] = sqrt(s);
      }
      else L[i + (size_t) k * j] = s / L[j + (size_t) k * j];
    }
  }
  return 1;
}

// x = (L L')^{-1} b.
static void cc_chol_solve (const double *L, int k, const double *b, double *x) {
  for (int i = 0; i < k; i++) {
    double s = b[i];
    for (int m = 0; m < i; m++) s -= L[i + (size_t) k * m] * x[m];
    x[i] = s / L[i + (size_t) k * i];
  }
  for (int i = k - 1; i >= 0; i--) {
    double s = x[i];
    for (int m = i + 1; m < k; m++) s -= L[m + (size_t) k * i] * x[m];
    x[i] = s / L[i + (size_t) k * i];
  }
}

// The diagonal of (L L')^{-1}, column by column (e: k scratch).
static void cc_chol_invdiag (const double *L, int k, double *diag, double *e, double *x) {
  for (int j = 0; j < k; j++) {
    memset(e, 0, (size_t) k * sizeof(double));
    e[j] = 1;
    cc_chol_solve(L, k, e, x);
    diag[j] = x[j];
  }
}


//======================================================
// The model with the active columns xa (pa of them) of
// X and za (qa) of Z: theta = (beta, gamma).
//======================================================
typedef struct {
  const int  *xa, *za;
  int         pa, qa, k;
  const char *binom;     // n: 1 for a sample whose phi is 0; or NULL
} cc_cols_t;


// Linear predictors at theta. 0 if any is beyond CC_ETA or CC_ZETA.
static int cc_predict (const cc_t *c, const cc_cols_t *m, const double *th, double *eta, double *zeta) {
  int n = c->n, ok = 1;
  for (int i = 0; i < n; i++) {
    double e = 0, z = 0;
    for (int j = 0; j < m->pa; j++) e += c->X[i + (size_t) n * m->xa[j]] * th[j];
    for (int j = 0; j < m->qa; j++) z += c->Z[i + (size_t) n * m->za[j]] * th[m->pa + j];
    eta[i] = e; zeta[i] = z;
    if (!(fabs(e) <= CC_ETA && (fabs(z) <= CC_ZETA || (m->binom && m->binom[i])))) ok = 0;
  }
  return ok;
}


// The log-likelihood at theta (-Inf where refused); with g and H (k, k x
// k), the gradient and Hessian. ws: 7 n.
static double cc_loglik (
    const cc_t *c, const cc_cols_t *m, const double *W, const double *th,
    double *g, double *H, double *ws ) {

  int n = c->n, k = m->k, pa = m->pa;
  double *eta = ws, *zeta = ws + n, *d = ws + 2 * (size_t) n;   // d: 5 n
  if (!cc_predict(c, m, th, eta, zeta)) return (-INFINITY);

  mi_sum_t ll = { 0, 0 };
  for (int i = 0; i < n; i++)
    mi_sum_add(&ll, m->binom && m->binom[i] ? cc_obs_binomial(W[i], c->M[i], eta[i], d + 5 * (size_t) i)
                                            : cc_obs(W[i], c->M[i], eta[i], zeta[i], g != NULL, d + 5 * (size_t) i));
  if (!g) return mi_sum_get(ll);

  memset(g, 0, (size_t) k * sizeof(double));
  memset(H, 0, (size_t) k * k * sizeof(double));
  for (int i = 0; i < n; i++) {
    const double *di = d + 5 * (size_t) i;
    for (int r = 0; r < k; r++) {
      int    rz = r >= pa;
      double xr = rz ? c->Z[i + (size_t) n * m->za[r - pa]] : c->X[i + (size_t) n * m->xa[r]];
      g[r] += di[rz] * xr;
      for (int s = 0; s <= r; s++) {
        int    sz = s >= pa;
        double xs = sz ? c->Z[i + (size_t) n * m->za[s - pa]] : c->X[i + (size_t) n * m->xa[s]];
        H[r + (size_t) k * s] += di[2 + rz + sz] * xr * xs;
      }
    }
  }
  for (int r = 0; r < k; r++)
    for (int s = r + 1; s < k; s++) H[r + (size_t) k * s] = H[s + (size_t) k * r];
  return mi_sum_get(ll);
}


// Starting values: a binomial GLM's coefficients (IRLS on W / M with
// weights M), and gamma the least squares fit of logit(phi0) on Z, phi0
// the moment estimate (Pearson X^2 / (n - pa) - 1) / (mean(M) - 1) in
// [0.1 / mean(M), 0.5]. ws: 4 n + 3 k^2 + 2 k.
static void cc_start (const cc_t *c, const cc_cols_t *m, const double *W, double *th, double *ws) {

  int n = c->n, pa = m->pa, qa = m->qa;
  double *eta = ws, *mu = ws + n, *w = ws + 2 * (size_t) n, *z = ws + 3 * (size_t) n;
  int     K = pa > qa ? pa : qa;
  double *A = z + n, *L = A + (size_t) K * K, *b = L + (size_t) K * K, *x = b + K;

  for (int i = 0; i < n; i++) {
    double p = (W[i] + 0.5) / (c->M[i] + 1);
    eta[i] = log(p / (1 - p));
  }
  memset(th, 0, (size_t) m->k * sizeof(double));

  for (int it = 0; it < 25; it++) {
    for (int i = 0; i < n; i++) {
      double e = eta[i] > 30 ? 30 : (eta[i] < -30 ? -30 : eta[i]);
      double p = 1 / (1 + exp(-e));
      mu[i] = p;
      w[i]  = c->M[i] * p * (1 - p);
      z[i]  = e + (W[i] - c->M[i] * p) / (c->M[i] * p * (1 - p));
    }
    for (int r = 0; r < pa; r++) {
      const double *xr = c->X + (size_t) n * m->xa[r];
      mi_sum_t s = { 0, 0 };
      for (int i = 0; i < n; i++) mi_sum_add(&s, w[i] * xr[i] * z[i]);
      b[r] = mi_sum_get(s);
      for (int t = 0; t <= r; t++) {
        const double *xt = c->X + (size_t) n * m->xa[t];
        mi_sum_t h = { 0, 0 };
        for (int i = 0; i < n; i++) mi_sum_add(&h, w[i] * xr[i] * xt[i]);
        A[r + (size_t) pa * t] = A[t + (size_t) pa * r] = mi_sum_get(h);
      }
    }
    if (!cc_chol(A, NULL, pa, L)) break;  // # nocov: the design has full rank
    cc_chol_solve(L, pa, b, x);
    double change = 0;
    for (int r = 0; r < pa; r++) {
      double dlt = fabs(x[r] - th[r]);
      if (dlt > change) change = dlt;
      th[r] = x[r];
    }
    for (int i = 0; i < n; i++) {
      double e = 0;
      for (int r = 0; r < pa; r++) e += c->X[i + (size_t) n * m->xa[r]] * th[r];
      eta[i] = e;
    }
    if (change < 1e-8) break;
  }

  mi_sum_t x2 = { 0, 0 }, msum = { 0, 0 };
  for (int i = 0; i < n; i++) {
    double e = eta[i] > 30 ? 30 : (eta[i] < -30 ? -30 : eta[i]);
    double p = 1 / (1 + exp(-e)), v = c->M[i] * p * (1 - p);
    if (v > 0) mi_sum_add(&x2, (W[i] - c->M[i] * p) * (W[i] - c->M[i] * p) / v);
    mi_sum_add(&msum, c->M[i]);
  }
  double mbar = mi_sum_div(msum, n);
  // At least 0.1 / mbar: from much nearer the binomial limit, where the
  // likelihood is nearly flat in phi, the fit can drift towards phi = 0
  // when the maximum is inside.
  double phi0 = mbar > 1 ? (mi_sum_get(x2) / (n - pa) - 1) / (mbar - 1) : 0.01;
  double low  = mbar > 1 ? 0.1 / mbar : 1e-6;
  if (!(phi0 >= low)) phi0 = low;
  if (phi0 > 0.5) phi0 = 0.5;
  double lz = log(phi0 / (1 - phi0));

  // gamma: Z'Z gamma = Z' lz.
  for (int r = 0; r < qa; r++) {
    const double *zr = c->Z + (size_t) n * m->za[r];
    mi_sum_t s = { 0, 0 };
    for (int i = 0; i < n; i++) mi_sum_add(&s, zr[i]);
    b[r] = mi_sum_get(s) * lz;
    for (int t = 0; t <= r; t++) {
      const double *zt = c->Z + (size_t) n * m->za[t];
      mi_sum_t h = { 0, 0 };
      for (int i = 0; i < n; i++) mi_sum_add(&h, zr[i] * zt[i]);
      A[r + (size_t) qa * t] = A[t + (size_t) qa * r] = mi_sum_get(h);
    }
  }
  if (cc_chol(A, NULL, qa, L)) cc_chol_solve(L, qa, b, th + pa);
}


// How far off two log-likelihoods of the size of f can be by rounding: they are
// sums of terms up to M log(M).
static double cc_slack (const cc_t *c, double f) {
  return 1e-12 * fabs(f) + 1e-14 * c->all;
}

// Maximizes the log-likelihood from the starting values th. Sets *ll, and
// returns the iterations (negative: not converged). With `se` (k), the
// standard errors from the inverse observed information (NaN if it is not
// positive definite). ws: cc_newton_ws().
static int cc_newton (
    const cc_t *c, const cc_cols_t *m, const double *W, double *th,
    double *ll, double *se, double *ws ) {

  int k = m->k;
  double *g  = ws,  *H = g + k, *A = H + (size_t) k * k, *L = A + (size_t) k * k;
  double *s  = L + (size_t) k * k, *t = s + k, *e = t + k, *x = e + k;
  double *rest = x + k;

  double f = cc_loglik(c, m, W, th, g, H, rest);
  if (!mi_isfinite(f)) {
    // # nocov start: the binomial start keeps |eta| within bounds
    memset(th, 0, (size_t) k * sizeof(double));
    f = cc_loglik(c, m, W, th, g, H, rest);
    // # nocov end
  }

  // Damping as Marquardt's: lambda times each parameter's own curvature
  // (at least 1e-10 of the largest), so that the abundance and the
  // variability coefficients, whose curvatures differ by orders of
  // magnitude, are damped alike.
  double *dsc = e, *dl = x;
  double  lambda = 0;
  int     it, done = 0;
  for (it = 1; it <= c->max_iters && !done; it++) {

    double dmax = 0;
    for (int r = 0; r < k; r++) {
      for (int q = 0; q < k; q++) A[r + (size_t) k * q] = -H[r + (size_t) k * q];
      if (fabs(A[r + (size_t) k * r]) > dmax) dmax = fabs(A[r + (size_t) k * r]);
    }
    if (!(dmax > 0)) dmax = 1;  // # nocov: the binomial part has curvature
    for (int r = 0; r < k; r++) {
      double a = fabs(A[r + (size_t) k * r]);
      dsc[r] = a > 1e-10 * dmax ? a : 1e-10 * dmax;
    }

    // A step that raises the log-likelihood: Newton's (lambda = 0), or
    // damped until one does.
    double fn = (-INFINITY), dec = 0;
    for (;;) {
      for (int r = 0; r < k; r++) dl[r] = lambda * dsc[r];
      if (cc_chol(A, lambda > 0 ? dl : NULL, k, L)) {
        cc_chol_solve(L, k, g, s);
        double smax = 0;
        dec = 0;
        for (int r = 0; r < k; r++) {
          if (fabs(s[r]) > smax) smax = fabs(s[r]);
          dec += g[r] * s[r];
        }
        double scale = smax > 10 ? 10 / smax : 1;
        for (int r = 0; r < k; r++) t[r] = th[r] + scale * s[r];
        fn = cc_loglik(c, m, W, t, NULL, NULL, rest);
        if (fn >= f - cc_slack(c, f)) break;
      }
      lambda = lambda > 0 ? lambda * 10 : 1e-3;
      if (lambda > 1e20) break;
    }
    if (!(fn >= f - cc_slack(c, f))) { it = -it; break; }  // # nocov: no ascent direction

    // Converged: an undamped step whose predicted gain is below tol, which
    // is taken.
    if (lambda == 0 && dec / 2 < c->tol) done = 1;
    memcpy(th, t, (size_t) k * sizeof(double));
    f = cc_loglik(c, m, W, th, g, H, rest);
    lambda = lambda >= 1e-2 ? lambda / 10 : 0;
  }
  if (it > 0) it = done ? it - 1 : -(it - 1);
  *ll = f;

  if (se) {
    for (int r = 0; r < k; r++)
      for (int q = 0; q < k; q++) A[r + (size_t) k * q] = -H[r + (size_t) k * q];
    if (cc_chol(A, NULL, k, L)) {
      cc_chol_invdiag(L, k, se, e, x);
      // (An intercept's, of columns that were centred: of b_0 - sum_j m_j b_j.)
      for (int r = 0; r < k; r++) {
        int           rz = r >= m->pa, at = rz ? m->za[r - m->pa] : m->xa[r];
        const double *of = rz ? c->z0 : c->x0;
        if (!of || at != (rz ? c->zi : c->xi)) continue;
        for (int s = 0; s < k; s++) e[s] = s == r ? 1 : (s >= m->pa) != rz ? 0 : -of[rz ? m->za[s - m->pa] : m->xa[s]];
        cc_chol_solve(L, k, e, x);
        se[r] = 0;
        for (int s = 0; s < k; s++) se[r] += e[s] * x[s];
      }
      for (int r = 0; r < k; r++) se[r] = sqrt(se[r]);
    }
    else for (int r = 0; r < k; r++) se[r] = NAN;  // # nocov: a maximum's information
  }
  return it;
}


// Doubles of workspace that cc_newton() needs for k parameters.
static size_t cc_newton_ws (int n, int k) {
  return 8 * (size_t) k + 6 * (size_t) k * k + 11 * (size_t) n;
}


// Of the qa columns za of Z on the samples that aren't binomial, those that
// are no combination of the ones before them (to 1e-7 of their length), but without
// column `out` (-1: with all): into keep (NULL: only counted). Returns their
// number. Q: n x qa.
static int cc_basis (const cc_t *c, const int *za, int qa, const char *binom, int out, int *keep, double *Q) {
  int n = c->n, r = 0;
  for (int j = 0; j < qa; j++) {
    if (j == out) continue;
    const double *z = c->Z + (size_t) n * za[j];
    double       *q = Q + (size_t) n * r, all = 0, left = 0;
    for (int i = 0; i < n; i++) { q[i] = binom[i] ? 0 : z[i]; all += q[i] * q[i]; }
    for (int twice = 0; twice < 2; twice++)
      for (int t = 0; t < r; t++) {
        const double *u = Q + (size_t) n * t;
        double s = 0;
        for (int i = 0; i < n; i++) s += u[i] * q[i];
        for (int i = 0; i < n; i++) q[i] -= s * u[i];
      }
    for (int i = 0; i < n; i++) left += q[i] * q[i];
    if (!(left > 1e-14 * all)) continue;
    left = sqrt(left);
    for (int i = 0; i < n; i++) q[i] /= left;
    if (keep) keep[r] = za[j];
    r++;
  }
  return r;
}

// M (M - 1) phi, by which a sample's phi can move the log-likelihood: below this
// (where a fit without over-dispersion ends, far below what one with any has), the
// limit phi = 0 is tried.
#define CC_BINOMIAL 1e-4

// A standard error of logit(phi) this large, over the range of its variable, is of a
// coefficient that has no estimate (they come out at 1e5 and more).
#define CC_NO_SE 1e3

// The fit of model m, from cc_start()'s values: cc_newton()'s, or that of its limit
// where some samples have no over-dispersion, whose likelihood is no lower.
// th, se: k, NaN for a coefficient of gamma that has no finite estimate. zout (n, or NULL):
// each sample's logit(phi), -Inf at the limit. ws: cc_fit_ws().
static int cc_fit (
    const cc_t *c, const cc_cols_t *m, const double *W, double *th,
    double *ll, double *se, double *zout, double *ws ) {

  int     n = c->n, k = m->k, pa = m->pa, it, tried = 0, taken = 0;
  double *rest = ws + 2 * (size_t) k + (size_t) n * (k + 2) + n + (size_t) k * k * 2 + 6 * (size_t) k;

  cc_start(c, m, W, th, rest);
  it = cc_newton(c, m, W, th, ll, se, rest);

  // The samples that end at phi = 0, more of them at each turn.
  double *t2 = ws, *se2 = t2 + k, *Q = se2 + k, *eta = Q + (size_t) n * k, *zeta = eta + n;
  char   *was = (char *) (zeta + n), *binom = was + n;             // (2 n of the n doubles)
  double *A = zeta + 2 * (size_t) n, *L = A + (size_t) k * k, *b = L + (size_t) k * k, *x = b + k, *wide = x + k;
  int    *cols = (int *) (wide + k), *more = cols + k, *kept = more + k;
  cc_cols_t lim = *m;
  double    f   = *ll;
  double    near = 100 * c->tol > CC_BINOMIAL ? 100 * c->tol : CC_BINOMIAL;
  int       all_it = it < 0 ? -it : it;
  if (zout) cc_predict(c, m, th, eta, zout);
  memset(was, 0, (size_t) n);
  memcpy(cols, m->za, (size_t) m->qa * sizeof(int));
  lim.za = cols;
  memcpy(t2, th, (size_t) k * sizeof(double));
  while (lim.qa > 0) {
    int found = 0;
    cc_predict(c, &lim, t2, eta, zeta);
    for (int i = 0; i < n; i++) {
      binom[i] = was[i] || c->M[i] * (c->M[i] - 1) * exp(zeta[i]) < near;
      found   |= binom[i] && !was[i];
    }
    if (!found) break;
    int r = cc_basis(c, m->za, m->qa, binom, -1, more, Q);
    if (r == lim.qa) break;                       // (Its phi is small, but the others determine it.)

    // gamma on that basis: the same logit(phi) of the others.
    for (int a = 0; a < r; a++) {
      const double *za = c->Z + (size_t) n * more[a];
      b[a] = 0;
      for (int i = 0; i < n; i++) if (!binom[i]) b[a] += za[i] * zeta[i];
      for (int e = 0; e <= a; e++) {
        const double *ze = c->Z + (size_t) n * more[e];
        double s = 0;
        for (int i = 0; i < n; i++) if (!binom[i]) s += za[i] * ze[i];
        A[a + (size_t) r * e] = A[e + (size_t) r * a] = s;
      }
    }
    if (r > 0) {
      if (!cc_chol(A, NULL, r, L)) break;  // # nocov: a basis
      cc_chol_solve(L, r, b, x);
      for (int a = 0; a < r; a++) t2[pa + a] = x[a];
    }
    memcpy(cols, more, (size_t) r * sizeof(int));
    memcpy(was, binom, (size_t) n);
    lim.qa    = r;
    lim.k     = pa + r;
    lim.binom = was;
    double f2;
    int    it2 = cc_newton(c, &lim, W, t2, &f2, se ? se2 : NULL, rest);
    all_it += it2 < 0 ? -it2 : it2;
    if (it2 < 0 || !(f2 >= f - 1e-9 - cc_slack(c, f))) break;   // The maximum is inside.

    // Taken: into the places of m's coefficients.
    tried = 1;
    taken = r;
    memcpy(kept, cols, (size_t) r * sizeof(int));
    f     = f2;
    if (se) memcpy(wide, se2 + pa, (size_t) r * sizeof(double));
    if (zout) {
      cc_predict(c, &lim, t2, eta, zout);
      for (int i = 0; i < n; i++) if (was[i]) zout[i] = -INFINITY;
    }
    memcpy(th, t2, (size_t) pa * sizeof(double));
    if (se) memcpy(se, se2, (size_t) pa * sizeof(double));
    for (int j = 0, a = 0; j < m->qa; j++) {
      th[pa + j] = NAN;
      if (se) se[pa + j] = NAN;
      if (a == r || more[a] != m->za[j]) continue;
      // (Its own only if the others can't stand in for it.)
      if (cc_basis(c, m->za, m->qa, binom, j, NULL, Q) < r) { th[pa + j] = t2[pa + a]; if (se) se[pa + j] = se2[pa + a]; }
      a++;
    }
  }
  if (tried) { *ll = f; it = all_it; }

  // Still without a maximum (few samples for the columns of Z, so that some phi goes to 1, or
  // to 0 along a slope): not converged, whatever the last step had to gain.
  if (se && it >= 0) for (int j = 0; j < (tried ? taken : m->qa); j++) {
    int           at = (tried ? kept : m->za)[j];
    const double *z  = c->Z + (size_t) n * at;
    double        lo = z[0], hi = z[0];
    if (c->z0 && at == c->zi) continue;   // (Its standard error is that far from the samples' dates.)
    for (int i = 1; i < n; i++) { if (z[i] < lo) lo = z[i]; if (z[i] > hi) hi = z[i]; }
    if (!((tried ? wide : se + pa)[j] * (hi > lo ? hi - lo : fabs(hi)) < CC_NO_SE)) return it > 0 ? -it : -1;
  }
  return it;
}

// Doubles of workspace that cc_fit() needs for k parameters.
static size_t cc_fit_ws (int n, int k) {
  return 8 * (size_t) k + (size_t) n * (k + 3) + 2 * (size_t) k * k + cc_newton_ws(n, k);
}


// 1 if X's (`which` 0) or Z's (1) columns restricted to the samples with
// 0 < W < M have full rank. rows: n ints.
static int cc_full_rank (const cc_t *c, const double *W, int which, flm_t *q, int *rows) {
  int n = c->n, nr = 0;
  for (int i = 0; i < n; i++) if (W[i] > 0 && W[i] < c->M[i]) rows[nr++] = i;
  int P = which ? c->q : c->p;
  if (nr < P) return 0;
  flm_decompose(q, which ? c->Z : c->X, n, rows, nr, P, 1e-7);
  return q->rank == P;
}


static int cc_any (const double *W, int n) {
  for (int i = 0; i < n; i++) if (W[i] != 0) return 1;
  return 0;
}



//======================================================
// The scan: which features may be separated.
//======================================================
static int *cs_out;

static void *cs_worker (void *arg) {
  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  const cc_t *c = CC;
  int n = c->n, D = c->tab->D;
  double *W    = c->ws + (size_t) thread_i * c->ws_size;
  int    *rows = (int *) (W + n);
  for (int f = thread_i; f < D; f += n_threads) {
    da_table_column(c->tab, f, W);
    if (!cc_any(W, n)) { cs_out[f] = -1; continue; }
    int flag = 0;
    if (!cc_full_rank(c, W, 0, c->flm + thread_i, rows)) flag |= 1;
    if (!cc_full_rank(c, W, 1, c->flm + thread_i, rows)) flag |= 2;
    cs_out[f] = flag;
  }
  return NULL;
}


static void cc_setup (
    cc_t *c, const da_table_t *tab, const double *M, const double *X, int p,
    const double *Z, int q, int nt, size_t extra ) {

  memset(c, 0, sizeof(cc_t));
  int n = tab->n;
  c->tab = tab;
  c->n   = n;
  c->p   = p;
  c->q   = q;
  c->k   = c->p + c->q;
  c->M = M;
  for (int i = 0; i < n; i++) c->all += M[i];
  c->X = X;
  c->Z = Z;

  int P = c->p > c->q ? c->p : c->q;
  c->ws_size = 2 * (size_t) n + extra + 8;
  c->ws  = (double *) mi_alloc((size_t) nt * c->ws_size, sizeof(double));
  c->flm = (flm_t *)  mi_alloc((size_t) nt, sizeof(flm_t));
  for (int t = 0; t < nt; t++) {
    double *mem = (double *) mi_alloc(flm_doubles(n, P, 0), sizeof(double));
    int   *imem = (int *)    mi_alloc((size_t) P + 1, sizeof(int));
    flm_init(c->flm + t, mem, imem, n, P, 0);
  }
}


// Of the counts by feature, the totals M (n) and the designs X (n x p) and
// Z (n x q). Fills out (D).
void corncob_scan (
    const da_table_t *tab, const double *M, const double *X, int p,
    const double *Z, int q, int n_thr, int *out ) {

  int D = tab->D, n = tab->n, P = p > q ? p : q;
  int nt = threads_for(n_thr, (double) D * n * P * P, 1e6);

  cc_t c;
  cc_setup(&c, tab, M, X, p, Z, q, nt, 0);
  cs_out = out;
  CC = &c;
  run_parallel(cs_worker, nt, D < 100 ? 100 : D);
}



//======================================================
// The fits and tests.
//======================================================

// The columns of the full model (all of X and Z), or without test t's.
static void cc_cols (const cc_t *c, int t, int *xa, int *za, cc_cols_t *m) {
  int pa = 0, qa = 0;
  for (int j = 0; j < c->p; j++) if (!(t >= 0 && c->t_mod[t] == 0 && c->t_col[t] == j)) xa[pa++] = j;
  for (int j = 0; j < c->q; j++) if (!(t >= 0 && c->t_mod[t] == 1 && c->t_col[t] == j)) za[qa++] = j;
  m->xa = xa; m->za = za; m->pa = pa; m->qa = qa; m->k = pa + qa; m->binom = NULL;
}


// Beta-binomial draws from the fit `th` of model m, whose logit(phi_i) are zeta
// (cc_fit()): W*_i ~ BB(M_i, mu_i, phi_i), from Gamma draws (on the log scale,
// for small shapes) and a binomial draw.
static void cc_draw (
    const cc_t *c, const cc_cols_t *m, const double *th, const double *zeta, rng_t *rng,
    double *Wb ) {

  int n = c->n;
  for (int i = 0; i < n; i++) {
    double eta = 0;
    for (int j = 0; j < m->pa; j++) eta += c->X[i + (size_t) n * m->xa[j]] * th[j];
    double mu = 1 / (1 + exp(-eta)), p = mu;
    if (zeta[i] != -INFINITY) {
      double tau = exp(-zeta[i]);
      double a = mu * tau, b = (1 - mu) * tau;
      double la = rng_log_gamma(rng, a), lb = rng_log_gamma(rng, b);
      p = 1 / (1 + exp(lb - la));
      if (!(p >= 0 && p <= 1)) p = mu;  // # nocov: both draws underflow
    }
    Wb[i] = (double) rng_binom(rng, (int64_t) c->M[i], p);
  }
}


static void *cc_worker (void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  const cc_t *c = CC;
  int n = c->n, D = c->tab->D, k = c->k, T = c->T;

  double *W   = c->ws + (size_t) thread_i * c->ws_size;
  double *Wb  = W + n;
  double *th  = Wb + n, *th0 = th + k, *thb = th0 + k, *thb0 = thb + k, *se = thb0 + k, *seb = se + k;
  int    *xa  = (int *) (seb + k), *za = xa + k, *xa0 = za + k, *za0 = xa0 + k;
  int    *rows = za0 + k;
  double *z0   = seb + k + (4 * (size_t) k + (size_t) n + 2) / 2 + 1;   // n
  double *fws  = z0 + n;
  flm_t  *q    = c->flm + thread_i;

  cc_cols_t full, null;
  cc_cols(c, -1, xa, za, &full);

  for (int f = thread_i; f < D; f += n_threads) {

    size_t fD = (size_t) D;
    if (c->skip[f]) {
      for (int j = 0; j < k; j++) { c->coef[f + fD * j] = NAN; c->se[f + fD * j] = NAN; }
      c->loglik[f] = NAN; c->conv[f] = MI_NA_INT; c->iters[f] = 0;
      for (int t = 0; t < T; t++) {
        c->stat[f + fD * t] = NAN; c->conv0[f + fD * t] = MI_NA_INT;
        if (c->n_ge) { c->n_ge[f + fD * t] = NAN; c->n_ok[f + fD * t] = NAN; }
      }
      continue;
    }

    da_table_column(c->tab, f, W);
    double ll;
    int it = cc_fit(c, &full, W, th, &ll, se, NULL, fws);
    c->loglik[f] = ll;
    c->conv[f]   = it >= 0;
    c->iters[f]  = it >= 0 ? it : -it;
    for (int j = 0; j < k; j++) { c->coef[f + fD * j] = th[j]; c->se[f + fD * j] = se[j]; }
    if (c->x0) for (int j = 0; j < c->p; j++) if (c->x0[j] != 0) c->coef[f + fD * c->xi] -= th[j] * c->x0[j];
    if (c->z0) for (int j = 0; j < c->q; j++) if (c->z0[j] != 0) c->coef[f + fD * (c->p + c->zi)] -= th[c->p + j] * c->z0[j];

    for (int t = 0; t < T; t++) {

      int    j = c->t_mod[t] ? c->p + c->t_col[t] : c->t_col[t];
      double obs, ll0 = NAN;
      int    need0 = c->lrt || c->n_draws > 0;

      cc_cols(c, t, xa0, za0, &null);
      int it0 = need0 ? cc_fit(c, &null, W, th0, &ll0, NULL, z0, fws) : 0;
      c->conv0[f + fD * t] = need0 ? it0 >= 0 : MI_NA_INT;

      if (c->lrt) {
        obs = 2 * (ll - ll0);
        if (obs < 0) obs = 0;
      }
      else obs = th[j] / se[j];
      c->stat[f + fD * t] = obs;

      if (c->n_draws <= 0) continue;

      // The parametric bootstrap, from the null fit.
      double cmp = c->lrt ? obs : obs * obs;
      int    ge = 0, ok = 0;
      rng_t  rng;
      rng_seed(&rng, c->seed, (uint64_t) f * (uint64_t) T + (uint64_t) t);
      for (int b = 0; b < c->n_draws; b++) {
        cc_draw(c, &null, th0, z0, &rng, Wb);
        if (!cc_full_rank(c, Wb, 0, q, rows) || !cc_full_rank(c, Wb, 1, q, rows)) continue;
        double llb, llb0, sb;
        int itb = cc_fit(c, &full, Wb, thb, &llb, c->lrt ? NULL : seb, NULL, fws);
        if (itb < 0) continue;  // # nocov: draws converge
        if (c->lrt) {
          int itb0 = cc_fit(c, &null, Wb, thb0, &llb0, NULL, NULL, fws);
          if (itb0 < 0) continue;  // # nocov: draws converge
          sb = 2 * (llb - llb0);
        }
        else {
          sb = thb[j] / seb[j];
          sb = sb * sb;
        }
        if (!mi_isfinite(sb)) continue;  // # nocov: a full-rank fit has an information
        ok++;
        if (sb >= cmp * (1 - 1e-10)) ge++;
      }
      c->n_ge[f + fD * t] = ge;
      c->n_ok[f + fD * t] = ok;
    }
  }
  return NULL;
}


// A design with an intercept and a column far from 0 for its spread (a date, a year): with
// that column centred, which changes only the intercept, taken back in cc_worker(); without
// it, the fit's equations are of columns that are nearly the same, and its last digits
// are lost. x0: what was taken from each column, or NULL (and X as it is).
static const double *cc_centred (const double *X, int n, int p, int *at, const double **x0) {
  double *m = (double *) mi_alloc((size_t) p + 1, sizeof(double)), *Y = NULL;
  *x0 = NULL;
  *at = -1;
  for (int j = 0; j < p && *at < 0; j++) {
    int i = 0;
    while (i < n && X[i + (size_t) n * j] == 1) i++;
    if (i == n) *at = j;
  }
  if (*at < 0) return X;
  for (int j = 0; j < p; j++) {
    const double *x = X + (size_t) n * j;
    double mean = mi_mean(x, (size_t) n, 0), far = 0;
    for (int i = 0; i < n; i++) if (fabs(x[i] - mean) > far) far = fabs(x[i] - mean);
    m[j] = j != *at && far > 0 && fabs(mean) > 100 * far ? mean : 0;
    if (m[j] == 0) continue;
    if (!Y) {
      Y = (double *) mi_alloc((size_t) n * p, sizeof(double));
      memcpy(Y, X, (size_t) n * p * sizeof(double));
    }
    for (int i = 0; i < n; i++) Y[i + (size_t) n * j] = x[i] - mean;
  }
  if (Y) *x0 = m;
  return Y ? Y : X;
}

// tests: T x 2 (model: 0 abundance, 1 variability; column, 0-based); lrt:
// likelihood ratio (1) or Wald (0) statistics; ctl: max_iters, tol; skip:
// per feature. Fills `out` (see corncob.h).
void corncob_fit (
    const da_table_t *tab, const double *M, const double *X, int p,
    const double *Z, int q, const int *skip, int T, const int *tests,
    int lrt, const double *ctl, int n_draws, int seed, int n_thr,
    const corncob_fit_t *out ) {

  int D = tab->D, n = tab->n;
  int k = p + q;

  double work = (double) D * n * k * k * 60 * (1 + T * (lrt || n_draws > 0)) *
                (1 + (double) n_draws * (1 + lrt));
  int nt = threads_for(n_thr, work, 1e6);

  size_t extra = 6 * (size_t) k + 5 * (size_t) k + 2 * (size_t) n + 4 + cc_fit_ws(n, k);
  cc_t c;
  const double *x0, *z0;
  int           xi, zi;
  X = cc_centred(X, n, p, &xi, &x0);
  Z = cc_centred(Z, n, q, &zi, &z0);
  cc_setup(&c, tab, M, X, p, Z, q, nt, extra);
  c.x0 = x0; c.xi = xi;
  c.z0 = z0; c.zi = zi;
  c.max_iters = (int) ctl[0];
  c.tol       = ctl[1];
  c.skip      = skip;
  c.T         = T;
  c.t_mod     = tests;
  c.t_col     = tests + T;
  c.lrt       = lrt;
  c.n_draws   = n_draws;
  c.seed      = (uint64_t) (uint32_t) seed;

  c.coef   = out->coef;
  c.se     = out->se;
  c.loglik = out->loglik;
  c.conv   = out->converged;
  c.iters  = out->iters;
  c.stat   = out->stat;
  c.conv0  = out->converged0;
  if (n_draws > 0) {
    c.n_ge = out->n_ge;
    c.n_ok = out->n_ok;
  }

  CC = &c;
  run_parallel(cc_worker, nt, D < 100 ? 100 : D);
}


// Per feature: the sum over samples of log mi_choose(M_i, W_i), and the mean
// relative abundance W_i / M_i. In lc and mn (D).
void corncob_summary (const da_table_t *tab, const double *M, double *lc, double *mn) {

  int D = tab->D, n = tab->n;

  // A feature's zeros contribute log choose(M, 0) = 0.
  for (int f = 0; f < D; f++) {
    mi_sum_t l = { 0, 0 }, m = { 0, 0 };
    for (int e = tab->fpos[f]; e < tab->fpos[f + 1]; e++) {
      double w = tab->fval[e], Mi = M[tab->fsam[e]];
      mi_sum_add(&l, sp_lgamma(Mi + 1) - sp_lgamma(w + 1) - sp_lgamma(Mi - w + 1));
      mi_sum_add(&m, w / Mi);
    }
    lc[f] = mi_sum_get(l);
    mn[f] = mi_sum_div(m, n);
  }
}
