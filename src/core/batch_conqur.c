// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// batch_conqur() (R/batch_conqur.r): batch correction by conditional
// quantile regression (ConQuR; Ling et al. 2022, Nature Communications 13,
// 5418), threaded over taxa.
//
// Clean room: written from the paper and its Supplementary Information,
// ConQuR 2.0's README, vignette and reference manual, and Machado & Santos
// Silva (2005) on quantiles for counts. ConQuR (GPL-3) was run for its
// outputs only; its calls to R, quantreg, glmnet and cqrReg were traced
// (their arguments and results recorded, as data) to settle what the
// documents leave open, with the user's permission; its source was never
// read. The rules (plans/batch_correction.md, item 99):
//
//   1. Per taxon, the presence probabilities pi (logistic regression on
//      the intercept, covariates and batch indicators, the reference batch
//      the baseline) for the original samples and with every sample moved
//      to the reference batch (pi*), by la_glm_fit() (conqur_presence()), or by
//      the logistic lasso (lambda.min of 10-fold CV, then refitted).
//   2. The non-zero counts are jittered, W = Y + U, U ~ Uniform(0, 1)
//      (none for the library-size model, which uses log(Y / libsize)), and
//      their quantile regressions are fitted at every tau on the design of
//      the non-zero samples: batch and covariate indicators that are 0 for
//      all of them are dropped; the lasso and composite designs are
//      standardised on those samples (mean, sd) without the intercept.
//   3. Each sample's conditional quantile function on the tau grid: 0 for
//      tau <= 1 - pi, else Q_Y = ceiling(Q_W(tau') - 1) at the grid level
//      tau' nearest (tau - (1 - pi)) / pi (ties to the lower one). With
//      interpolation, for 1 - pi < tau <= 1 - pi + w, w = n^-delta,
//      Q_Y = ceiling(W_top (tau - (1 - pi)) / w - 1), W_top = Q_W at the
//      level nearest w / pi, or 1 if w / pi > 1. The batch-free function
//      uses pi* and the batch indicators set to 0. Library-size model:
//      Q_Y = exp(Q) * libsize, not rounded.
//   4. Matching: the grid levels where the original function equals the
//      count; if any, the corrected count is round(mean) of the batch-free
//      function there; else the batch-free value at the highest level
//      below the count (else the lowest level). Negative results are 0;
//      the library-size model's are rounded, and its quantiles within 1e-8
//      (relative) of the count count as equal (ConQuR compares exactly,
//      which depends on the arithmetic's last bits).
//   5. Simple matching: each batch's type-1 empirical quantiles of the
//      counts at the taus, matched to the reference batch's.
//
// Taxa are fitted when they have more non-zero counts than the design has
// columns (the lasso: at least 2); others are returned unchanged.
// Randomness (the jitter, the CV folds) comes from PCG streams per taxon,
// or from the caller (tests: ConQuR's own draws), so results do not
// depend on the number of threads.

#include "batch_conqur.h"
#include "linalg.h"
#include "stats.h"
#include <float.h>

#define CQ_STANDARD  0
#define CQ_LASSO     1
#define CQ_COMPOSITE 2

// Two levels (or shares of the samples) nearer than this are one: 1 - pi of a feature that
// is in 3 of 4 samples is the level 0.25, whichever way its last bit fell.
#define CQ_TIE   1e-10

#define CQ_PMIN  1e-5    // glmnet's pmin
#define CQ_FDEV  1e-5    // glmnet's fdev
#define CQ_DEVMAX 0.999  // glmnet's devmax


typedef struct {
  int     n, J, P, K, nb;      // samples, taxa, design columns, taus, batch columns
  const da_table_t *tab;
  const double *X;             // n x P: intercept, covariates, batch indicators
  const int    *bcol;          // nb: the batch columns (0-based)
  const double *taus;          // K
  const double *pio, *pic;     // n x J: presence probabilities (NaN: lasso here)
  int     qtype, interp, libsize, lasso_logit, lambda_kind;
  double  delta;
  const double *L;             // n: library sizes (libsize)
  const double **hU;           // J: jitter draws per taxon, or NULL
  uint64_t seed;
  int     n_folds;
  double *out;                 // n x J
  int    *fitted;              // J: 1 fitted, 2 its fit failed (unchanged)
  double *buf; size_t buf_sz;  // per thread
  int    *ibuf; size_t ibuf_sz;
  int     status;              // the number of taxa whose fit failed
} cq_t;

static cq_t CQ;



//======================================================
// The logistic lasso (glmnet's binomial lasso with
// standardize = TRUE, alpha = 1, 100 lambdas, 10-fold
// CV on the deviance, lambda.min, refitted at it), for
// a design without intercept: Z (n x q).
//======================================================

typedef struct {
  int n, q;
  const double *Z;     // n x q
  const double *y;     // n: 0/1
  double *w;           // n: observation weights (0 outside the training set), sum 1
  double *mu, *sd;     // q: weighted means and sds (standardisation)
  double *beta, b0;    // q (standardised scale)
  double *eta, *W, *r; // n
  double nulldev;
} cq_lg_t;

static void cq_lg_irls (cq_lg_t *F) {
  for (int i = 0; i < F->n; i++) {
    if (F->w[i] == 0) { F->W[i] = 0; F->r[i] = 0; continue; }
    double p = 1 / (1 + exp(-F->eta[i]));
    if (p < CQ_PMIN) p = CQ_PMIN; else if (p > 1 - CQ_PMIN) p = 1 - CQ_PMIN;
    F->W[i] = F->w[i] * p * (1 - p);
    F->r[i] = (F->y[i] - p) / (p * (1 - p));
  }
}

static double cq_lg_dev (const cq_lg_t *F) {
  mi_sum_t d = { 0, 0 };
  for (int i = 0; i < F->n; i++) {
    if (F->w[i] == 0) continue;
    double e = F->eta[i];
    double l1pe = e > 0 ? e + log1p(exp(-e)) : log1p(exp(e));
    mi_sum_add(&d, 2 * F->w[i] * (l1pe - F->y[i] * e));
  }
  return mi_sum_get(d);
}

static inline double cq_lg_x (const cq_lg_t *F, int i, int j) {
  return (F->Z[i + (size_t) F->n * j] - F->mu[j]) / F->sd[j];
}

static void cq_lg_eta (cq_lg_t *F) {
  for (int i = 0; i < F->n; i++) {
    double e = F->b0;
    for (int j = 0; j < F->q; j++) if (F->beta[j] != 0) e += cq_lg_x(F, i, j) * F->beta[j];
    F->eta[i] = e;
  }
}

// Coordinate descent at lambda, from the current solution, to tol.
static void cq_lg_fit (cq_lg_t *F, double lambda, double tol) {
  int n = F->n, q = F->q;
  for (int outer = 0; outer < 1000; outer++) {
    cq_lg_irls(F);
    double dmax_all = 0;
    for (int pass = 0; pass < 10000; pass++) {
      double dmax = 0;
      mi_sum_t sw = { 0, 0 }, sr = { 0, 0 };
      for (int i = 0; i < n; i++) { mi_sum_add(&sw, F->W[i]); mi_sum_add(&sr, F->W[i] * F->r[i]); }
      if (mi_sum_get(sw) > 0) {
        double d = mi_sum_div(sr, mi_sum_get(sw));
        F->b0 += d;
        for (int i = 0; i < n; i++) F->r[i] -= d;
        if (mi_sum_get(sw) * d * d > dmax) dmax = mi_sum_get(sw) * d * d;
      }
      for (int j = 0; j < q; j++) {
        mi_sum_t g = { 0, 0 }, xv = { 0, 0 };
        for (int i = 0; i < n; i++) {
          if (F->W[i] == 0) continue;
          double x = cq_lg_x(F, i, j);
          mi_sum_add(&g, F->W[i] * x * F->r[i]);
          mi_sum_add(&xv, F->W[i] * x * x);
        }
        if (!(mi_sum_get(xv) > 0)) continue;
        double u = mi_sum_get(g) + mi_sum_get(xv) * F->beta[j];
        double bn = fabs(u) <= lambda ? 0 : (u > 0 ? u - lambda : u + lambda) / mi_sum_get(xv);
        double d = bn - F->beta[j];
        if (d != 0) {
          F->beta[j] = bn;
          for (int i = 0; i < n; i++) if (F->W[i] != 0) F->r[i] -= d * cq_lg_x(F, i, j);
          if (mi_sum_get(xv) * d * d > dmax) dmax = mi_sum_get(xv) * d * d;
        }
      }
      if (pass == 0) dmax_all = dmax;
      if (dmax < tol * F->nulldev) break;
    }
    cq_lg_eta(F);
    if (dmax_all < tol * F->nulldev) break;
  }
}

// Weighted means and population sds of the columns, the null deviance,
// and the intercept-only start.
static void cq_lg_init (cq_lg_t *F) {
  int n = F->n, q = F->q;
  mi_sum_t sy = { 0, 0 };
  for (int i = 0; i < n; i++) mi_sum_add(&sy, F->w[i] * F->y[i]);
  double ybar = mi_sum_get(sy);
  for (int j = 0; j < q; j++) {
    mi_sum_t m = { 0, 0 }, v = { 0, 0 };
    for (int i = 0; i < n; i++) mi_sum_add(&m, F->w[i] * F->Z[i + (size_t) n * j]);
    double mu = mi_sum_get(m);
    for (int i = 0; i < n; i++) { double d = F->Z[i + (size_t) n * j] - mu; mi_sum_add(&v, F->w[i] * d * d); }
    F->mu[j] = mu;
    F->sd[j] = mi_sum_get(v) > 0 ? sqrt(mi_sum_get(v)) : 1;
    F->beta[j] = 0;
  }
  if (ybar <= 0) ybar = CQ_PMIN; else if (ybar >= 1) ybar = 1 - CQ_PMIN;
  F->b0 = log(ybar / (1 - ybar));
  cq_lg_eta(F);
  F->nulldev = cq_lg_dev(F);
}

// lambda_max: the largest |<x_j, y - ybar>|_w over the standardised columns.
static double cq_lg_lmax (cq_lg_t *F) {
  int n = F->n;
  mi_sum_t sy = { 0, 0 };
  for (int i = 0; i < n; i++) mi_sum_add(&sy, F->w[i] * F->y[i]);
  double lm = 0;
  for (int j = 0; j < F->q; j++) {
    mi_sum_t g = { 0, 0 };
    for (int i = 0; i < n; i++) mi_sum_add(&g, F->w[i] * cq_lg_x(F, i, j) * (F->y[i] - mi_sum_get(sy)));
    if (fabs(mi_sum_get(g)) > lm) lm = fabs(mi_sum_get(g));
  }
  return lm;
}

// The presence probabilities at the CV-chosen lambda, for the samples
// (Z) and with the batch columns at 0 (Zc). work: 8 n + 4 q + 300 +
// n x 100 (CV predictions) doubles.
static void cq_logit_lasso (
    int n, int q, const double *Z, const double *Zc, const double *y,
    const int *fold, int K, double *pio, double *pic, double *work ) {

  cq_lg_t F;
  F.n = n; F.q = q; F.Z = Z; F.y = y;
  F.w = work; F.eta = F.w + n; F.W = F.eta + n; F.r = F.W + n;
  F.mu = F.r + n; F.sd = F.mu + q; F.beta = F.sd + q;
  double *lam  = F.beta + q;          // 100
  double *cvm  = lam + 100;           // 100
  double *dev  = cvm + 100;           // 100
  double *bsave = dev + 100;          // q
  double *cvp  = bsave + q;           // n x 100: held-out probabilities
  double *pw   = cvp + (size_t) n * 100;   // n

  // The full-data path.
  for (int i = 0; i < n; i++) F.w[i] = 1.0 / n;
  cq_lg_init(&F);
  double lmax = cq_lg_lmax(&F);
  double ratio = (n < q) ? 0.01 : 1e-4;
  int L = 100;
  for (int l = 0; l < L; l++) lam[l] = lmax * exp(log(ratio) * l / (L - 1.0));
  int Lf = L;
  for (int l = 0; l < L; l++) {
    cq_lg_fit(&F, lam[l], 1e-10);
    dev[l] = 1 - cq_lg_dev(&F) / F.nulldev;
    if (l >= 4 && (dev[l] > CQ_DEVMAX || dev[l] - dev[l - 1] < CQ_FDEV)) { Lf = l + 1; break; }
  }

  // CV: each fold's path on the same lambdas (stopping by the same rule,
  // predicting from its last fit beyond), the held-out deviance.
  for (int k = 1; k <= K; k++) {
    double tw = 0;
    for (int i = 0; i < n; i++) if (fold[i] != k) tw++;
    for (int i = 0; i < n; i++) F.w[i] = (fold[i] != k) ? 1.0 / tw : 0;
    cq_lg_init(&F);
    double prev = 0;
    int stopped = 0;
    for (int l = 0; l < Lf; l++) {
      if (!stopped) {
        cq_lg_fit(&F, lam[l], 1e-10);
        double dr = 1 - cq_lg_dev(&F) / F.nulldev;
        if (l >= 4 && (dr > CQ_DEVMAX || dr - prev < CQ_FDEV)) stopped = 1;
        prev = dr;
      }
      for (int i = 0; i < n; i++) {
        if (fold[i] != k) continue;
        double e = F.b0;
        for (int j = 0; j < q; j++) if (F.beta[j] != 0) e += cq_lg_x(&F, i, j) * F.beta[j];
        cvp[i + (size_t) n * l] = 1 / (1 + exp(-e));
      }
    }
  }
  for (int l = 0; l < Lf; l++) {
    double s = 0;
    for (int k = 1; k <= K; k++) {
      mi_sum_t d = { 0, 0 }; int m = 0;
      for (int i = 0; i < n; i++) {
        if (fold[i] != k) continue;
        double p = cvp[i + (size_t) n * l];
        if (p < CQ_PMIN) p = CQ_PMIN; else if (p > 1 - CQ_PMIN) p = 1 - CQ_PMIN;
        mi_sum_add(&d, -2 * (y[i] * log(p) + (1 - y[i]) * log(1 - p)));
        m++;
      }
      if (m) s += mi_sum_get(d);   // fold-size-weighted mean of the folds' means
    }
    cvm[l] = s / n;
  }
  int best = 0;
  for (int l = 1; l < Lf; l++) if (cvm[l] < cvm[best] * (1 - 1e-11)) best = l;   // (Of equal ones the largest lambda.)
  double lmin = lam[best];
  (void) pw;

  // Refit on all samples at lambda.min.
  for (int i = 0; i < n; i++) F.w[i] = 1.0 / n;
  cq_lg_init(&F);
  for (int l = 0; l <= best; l++) cq_lg_fit(&F, lam[l], 1e-12);
  (void) lmin;
  for (int j = 0; j < q; j++) bsave[j] = F.beta[j];
  for (int i = 0; i < n; i++) {
    double e = F.b0, ec = F.b0;
    for (int j = 0; j < q; j++) {
      if (bsave[j] == 0) continue;
      e  += (Z[i + (size_t) n * j]  - F.mu[j]) / F.sd[j] * bsave[j];
      ec += (Zc[i + (size_t) n * j] - F.mu[j]) / F.sd[j] * bsave[j];
    }
    pio[i] = 1 / (1 + exp(-e));
    pic[i] = 1 / (1 + exp(-ec));
  }
}



//======================================================
// Quantile functions and matching.
//======================================================

// The grid level nearest t (ties: the lower), taus increasing.
static inline int cq_near (const double *taus, int K, double t) {
  int lo = 0, hi = K - 1;
  if (t <= taus[0]) return 0;
  if (t >= taus[K - 1]) return K - 1;
  while (hi - lo > 1) { int m = (lo + hi) / 2; if (taus[m] <= t) lo = m; else hi = m; }
  return (fabs(taus[hi] - t) < fabs(taus[lo] - t) - CQ_TIE) ? hi : lo;
}

// ceiling(), of a number that is a whole one but for rounding that one.
static inline double cq_ceil (double x) {
  double r = nearbyint(x);
  return fabs(x - r) <= CQ_TIE * (fabs(x) > 1 ? fabs(x) : 1) ? r : ceil(x);
}

// round() to the even one of two as near, where a number is halfway but for rounding.
static inline double cq_round (double x) {
  double h = nearbyint(2 * x) / 2;
  return nearbyint(fabs(x - h) <= CQ_TIE * (fabs(x) > 1 ? fabs(x) : 1) ? h : x);
}

// One sample's quantile function on the grid: qw (K) the fitted quantiles
// of W (or of log(Y / libsize)), pi its presence probability.
static void cq_qfun (const cq_t *s, const double *qw, double pi, double Li, double *v) {
  int K = s->K;
  const double *taus = s->taus;
  double cp = 1 - pi;
  double w = pow((double) s->n, -s->delta);
  double wtop = 1;
  if (s->interp && !(w / pi > 1 + CQ_TIE)) wtop = qw[cq_near(taus, K, w / pi)];
  for (int k = 0; k < K; k++) {
    double t = taus[k];
    if (t <= cp + CQ_TIE) { v[k] = 0; continue; }
    if (s->libsize) {
      if (s->interp && t <= cp + w + CQ_TIE) v[k] = exp(wtop) * Li * (t - cp) / w;
      else v[k] = exp(qw[cq_near(taus, K, (t - cp) / pi)]) * Li;
      continue;
    }
    if (s->interp && t <= cp + w + CQ_TIE) v[k] = cq_ceil(wtop * (t - cp) / w - 1);
    else v[k] = cq_ceil(qw[cq_near(taus, K, (t - cp) / pi)] - 1);
  }
}

// The corrected value of y, from the original (qo) and batch-free (qc)
// functions.
static double cq_match (double y, const double *qo, const double *qc, int K, double tol) {
  double s = 0;
  int m = 0, below = -1;
  double eq = tol * (y > 1 ? y : 1);
  for (int k = 0; k < K; k++) {
    if (fabs(qo[k] - y) <= eq) { s += qc[k]; m++; }
    else if (qo[k] < y) below = k;
  }
  if (m) return cq_round(s / m);
  return (below >= 0) ? qc[below] : qc[0];
}


// R's quantile(type = 1) of the sorted x (m values) at t: x[j + h], j =
// floor(m t + 4 eps), h = (m t > j) (the fuzz only in the floor; checked
// against quantile() for 2 to 300 values at ConQuR's taus).
static double cq_q1 (const double *x, int m, double t) {
  double fuzz = 4 * DBL_EPSILON;
  double np = m * t;
  int j = (int) floor(np + fuzz);
  int h = (np > j) ? 1 : 0;
  int idx = j + h;          // 1-based index
  if (idx < 1) idx = 1;
  if (idx > m) idx = m;
  return x[idx - 1];
}

static int cq_cmp_dbl (const void *a, const void *b) {
  double x = *(const double *) a, y = *(const double *) b;
  return (x > y) - (x < y);
}



//======================================================
// One taxon.
//======================================================
static void cq_taxon (const cq_t *s, int j, double *buf, int *ibuf) {

  int n = s->n, P = s->P, K = s->K;
  double *y    = buf;                    // n
  double *outj = s->out + (size_t) n * j;
  da_table_column(s->tab, j, y);
  memcpy(outj, y, (size_t) n * sizeof(double));

  int nnz = 0;
  for (int i = 0; i < n; i++) if (y[i] != 0) nnz++;
  if (nnz == 0) return;

  //--------------------------------------------------------
  // Simple matching: type-1 empirical quantiles per batch.
  //--------------------------------------------------------
  if (s->qtype < 0) {
    double *qr = y + n;                  // K: the reference batch's
    double *qb = qr + K;                 // K
    double *xs = qb + K;                 // n
    int    *bt = ibuf;                   // n: batch (0 = reference)
    int     nbat = s->nb + 1;
    for (int i = 0; i < n; i++) {
      bt[i] = 0;
      for (int c = 0; c < s->nb; c++) if (s->X[i + (size_t) n * s->bcol[c]] != 0) bt[i] = c + 1;
    }
    int m = 0;
    for (int i = 0; i < n; i++) if (bt[i] == 0) xs[m++] = y[i];
    qsort(xs, (size_t) m, sizeof(double), cq_cmp_dbl);
    for (int k = 0; k < K; k++) qr[k] = cq_q1(xs, m, s->taus[k]);
    for (int bb = 1; bb < nbat; bb++) {
      int mm = 0;
      for (int i = 0; i < n; i++) if (bt[i] == bb) xs[mm++] = y[i];
      if (!mm) continue;
      qsort(xs, (size_t) mm, sizeof(double), cq_cmp_dbl);
      for (int k = 0; k < K; k++) qb[k] = cq_q1(xs, mm, s->taus[k]);
      for (int i = 0; i < n; i++) {
        if (bt[i] != bb) continue;
        double v = cq_match(y[i], qb, qr, K, 0);
        outj[i] = v > 0 ? v : 0;
      }
    }
    CQ.fitted[j] = 1;
    return;
  }

  int lasso = s->qtype == CQ_LASSO, comp = s->qtype == CQ_COMPOSITE;
  if (lasso ? nnz < 2 : nnz <= P) return;

  //--------------------------------------------------------
  // The non-zero samples' design: columns all 0 there are
  // dropped (absent factor levels); standardised for the
  // lasso and composite (intercept first, unpenalised).
  //--------------------------------------------------------
  int    *rows = ibuf;                   // nnz
  int    *cols = rows + n;               // P
  double *W    = y + n;                  // nnz
  double *cen  = W + n;                  // P
  double *scl  = cen + P;                // P
  double *Xs   = scl + P;                // nnz x P
  double *B    = Xs + (size_t) n * P;    // P x K coefficients
  double *qwo  = B + (size_t) P * K;     // K
  double *qwc  = qwo + K;                // K
  double *qo   = qwc + K;                // K
  double *qc   = qo + K;                 // K
  double *lam  = qc + K;                 // P
  double *Gs   = lam + P;                // n: Gram-Schmidt scratch
  double *Qs   = Gs + n;                 // n x P
  double *rw   = Qs + (size_t) n * P;    // the solver's work
  int    *basis = cols + P;              // P
  int    *riw   = basis + P;             // the solver's ints

  int m = 0;
  for (int i = 0; i < n; i++) if (y[i] != 0) rows[m++] = i;

  // Jitter (or the library-size model's response).
  if (s->libsize) {
    for (int a = 0; a < m; a++) W[a] = log(y[rows[a]] / s->L[rows[a]]);   // (Equal shares are the same number.)
  }
  else if (s->hU) {
    const double *u = s->hU[j];
    for (int a = 0; a < m; a++) W[a] = y[rows[a]] + u[a];
  }
  else {
    rng_t r;
    rng_seed(&r, s->seed, (uint64_t) 2 * j);
    for (int a = 0; a < m; a++) W[a] = y[rows[a]] + rng_unif(&r);
  }

  int p = 0;
  for (int c = 0; c < P; c++) {
    int keep = 1;
    if (c > 0) {
      keep = 0;
      for (int a = 0; a < m && !keep; a++) if (s->X[rows[a] + (size_t) n * c] != 0) keep = 1;
    }
    if ((lasso || comp) && c > 0 && keep) {
      // Standardised: a column constant on the subset can't be scaled.
      mi_sum_t mu = { 0, 0 }, v = { 0, 0 };
      for (int a = 0; a < m; a++) mi_sum_add(&mu, s->X[rows[a] + (size_t) n * c]);
      double mean = mi_sum_div(mu, m);
      for (int a = 0; a < m; a++) { double d = s->X[rows[a] + (size_t) n * c] - mean; mi_sum_add(&v, d * d); }
      double sd = (m > 1) ? sqrt(mi_sum_div(v, m - 1)) : 0;
      if (!(sd > 0)) keep = 0;
      cen[p] = mean; scl[p] = sd;
    }
    else { cen[p] = 0; scl[p] = 1; }
    if (keep) cols[p++] = c;
  }
  if (comp) {
    // The intercepts are per tau: drop the intercept column.
    for (int a = 0; a < p - 1; a++) { cols[a] = cols[a + 1]; cen[a] = cen[a + 1]; scl[a] = scl[a + 1]; }
    p--;
  }
  for (int a = 0; a < m; a++)
    for (int b = 0; b < p; b++)
      Xs[a + (size_t) m * b] = (s->X[rows[a] + (size_t) n * cols[b]] - cen[b]) / scl[b];

  // Columns that are combinations of earlier ones on these samples (a
  // factor with one level left, collinear covariates) are dropped too.
  if (!lasso && !comp) {
    double *G = Gs;    // the residual of one column
    double *Q = Qs;    // m x p: orthonormal columns kept so far
    int pk = 0;
    for (int b = 0; b < p; b++) {
      mi_sum_t n0 = { 0, 0 }, n1 = { 0, 0 };
      double *col = Xs + (size_t) m * b;
      for (int a = 0; a < m; a++) mi_sum_add(&n0, col[a] * col[a]);
      for (int a = 0; a < m; a++) G[a] = col[a];
      for (int t = 0; t < pk; t++) {
        mi_sum_t d = { 0, 0 };
        for (int a = 0; a < m; a++) mi_sum_add(&d, Q[a + (size_t) m * t] * G[a]);
        for (int a = 0; a < m; a++) G[a] -= mi_sum_get(d) * Q[a + (size_t) m * t];
      }
      for (int a = 0; a < m; a++) mi_sum_add(&n1, G[a] * G[a]);
      if (!(mi_sum_get(n1) > 1e-14 * (mi_sum_get(n0) > 0 ? mi_sum_get(n0) : 1)) || pk >= m) continue;
      double nn = sqrt(mi_sum_get(n1));
      for (int a = 0; a < m; a++) Q[a + (size_t) m * pk] = G[a] / nn;
      if (pk != b) {
        memcpy(Xs + (size_t) m * pk, col, (size_t) m * sizeof(double));
        cols[pk] = cols[b]; cen[pk] = cen[b]; scl[pk] = scl[b];
      }
      pk++;
    }
    p = pk;
  }

  //--------------------------------------------------------
  // The quantile regressions.
  //--------------------------------------------------------
  int ok = 1;
  if (comp) ok = cqr_fit_composite(m, p, Xs, W, K, s->taus, 2.0 * p / (s->lambda_kind ? log((double) m) : m), B, rw, riw) >= 0;
  else {
    const double *lp = NULL;
    if (lasso) {
      double lv = 2.0 * (p - 1) / (s->lambda_kind ? log((double) m) : m);
      lam[0] = 0;
      for (int b = 1; b < p; b++) lam[b] = lv;
      lp = lam;
    }
    basis[0] = -1;
    for (int k = 0; k < K && ok; k++) {
      if (rqs_fit(m, p, Xs, W, s->taus[k], NULL, lp, basis, B + (size_t) p * k, rw, riw) < 0) ok = 0;
    }
  }
  if (!ok) { CQ.fitted[j] = 2; return; }   // # nocov: a singular fit leaves the taxon unchanged

  //--------------------------------------------------------
  // Each sample: its functions and corrected count.
  //--------------------------------------------------------
  for (int i = 0; i < n; i++) {
    double pio = s->pio[i + (size_t) n * j], pic = s->pic[i + (size_t) n * j];
    for (int k = 0; k < K; k++) {
      double eo = 0, ec = 0;   // in column order, in double (as R's %*%)
      const double *bk = comp ? B : B + (size_t) p * k;
      for (int b = 0; b < p; b++) {
        int c = cols[b];
        double x  = s->X[i + (size_t) n * c];
        int isb = 0;
        for (int t = 0; t < s->nb; t++) if (s->bcol[t] == c) isb = 1;
        double xo = (x - cen[b]) / scl[b];
        double xc = ((isb ? 0 : x) - cen[b]) / scl[b];
        eo += xo * bk[b];
        ec += xc * bk[b];
      }
      if (comp) { eo += B[p + k]; ec += B[p + k]; }
      qwo[k] = (double) eo;
      qwc[k] = (double) ec;
    }
    double Li = s->libsize ? s->L[i] : 1;
    cq_qfun(s, qwo, pio, Li, qo);
    cq_qfun(s, qwc, pic, Li, qc);
    // The library-size model's quantiles are continuous: one equal to the
    // count up to rounding (the sample's own fitted point) is equal.
    double v = cq_match(y[i], qo, qc, K, s->libsize ? 1e-8 : 0);
    if (s->libsize) v = cq_round(v);
    outj[i] = v > 0 ? v : 0;
  }
  CQ.fitted[j] = 1;
}


static void *cq_worker (void *arg) {
  int ti = ((worker_t *) arg)->i, nt = ((worker_t *) arg)->n;
  double *buf  = CQ.buf  + (size_t) ti * CQ.buf_sz;
  int    *ibuf = CQ.ibuf + (size_t) ti * CQ.ibuf_sz;
  for (int j = ti; j < CQ.J; j += nt) cq_taxon(&CQ, j, buf, ibuf);
  return NULL;
}



//======================================================
// The logistic lasso for the taxa marked (pio NaN):
// threads over taxa.
//======================================================
typedef struct {
  int n, J, q, K;
  const da_table_t *tab;
  const double *Z, *Zc;      // n x q: design without intercept, standardised in R
  double *pio, *pic;         // n x J
  const int *todo;           // J
  const int **hF;            // J: folds per taxon, or NULL
  uint64_t seed;
  double *buf; size_t buf_sz;
  int *ibuf;
} cql_t;

static cql_t CQL;

static void *cql_worker (void *arg) {
  int ti = ((worker_t *) arg)->i, nt = ((worker_t *) arg)->n;
  int n = CQL.n, K = CQL.K;
  double *buf = CQL.buf + (size_t) ti * CQL.buf_sz;
  double *yv  = buf, *pres = yv + n, *work = pres + n;
  int    *fold = CQL.ibuf + (size_t) ti * (n + 1);
  for (int j = ti; j < CQL.J; j += nt) {
    if (!CQL.todo[j]) continue;
    da_table_column(CQL.tab, j, yv);
    for (int i = 0; i < n; i++) pres[i] = yv[i] != 0;
    if (CQL.hF) {
      const int *f = CQL.hF[j];
      for (int i = 0; i < n; i++) fold[i] = f[i];
    }
    else {
      // glmnet's folds: a random permutation of rep(1:K, length = n).
      rng_t r;
      rng_seed(&r, CQL.seed, (uint64_t) 2 * j + 1);
      for (int i = 0; i < n; i++) fold[i] = i % K + 1;
      for (int i = n - 1; i > 0; i--) {
        int c = (int) rng_below(&r, (uint64_t) i + 1);
        int t = fold[i]; fold[i] = fold[c]; fold[c] = t;
      }
    }
    cq_logit_lasso(n, CQL.q, CQL.Z, CQL.Zc, pres, fold, K,
                   CQL.pio + (size_t) n * j, CQL.pic + (size_t) n * j, work);
  }
  return NULL;
}



//======================================================
// batch_conqur().
//
//   pio, pic   n x J presence probabilities. NaN (a feature's
//              first): replaced by the logistic lasso's.
//   out        n x J: the adjusted counts.
//   fitted     J: 1 fitted, 0 left as it was.
//
// Returns the number of features whose fit failed.
//======================================================
void conqur_presence (batch_conqur_in_t *in, int logistic_lasso, double *pio, double *pic) {

  const da_table_t *tab = in->tab;
  int    n = tab->n, J = tab->D, P = in->P, qt = (int) in->opts[0], libsize = (int) in->opts[2], m = P + (libsize != 0), any = 0;
  size_t cells = (size_t) n * (size_t) J, nx = (size_t) n * (size_t) m;

  in->L = in->Zl = in->Zlc = NULL;
  in->q = 0;
  for (size_t k = 0; k < cells; k++) pio[k] = pic[k] = 0;
  if (qt < 0) return;

  // The logistic design (with the library sizes for libsize), and with every
  // sample moved to the reference batch.
  double *X = (double *) mi_alloc(3 * nx + 1, sizeof(double)), *Xc = X + nx, *L = X + (size_t) n * (size_t) P;
  memcpy(X, in->X, (size_t) n * (size_t) P * sizeof(double));
  if (libsize) {
    for (int s = 0; s < n; s++) L[s] = 0;
    for (int e = 0; e < tab->fpos[J]; e++) L[tab->fsam[e]] += tab->fval[e];
    in->L = L;
  }
  memcpy(Xc, X, nx * sizeof(double));
  for (int c = 0; c < in->nb; c++) for (int s = 0; s < n; s++) Xc[s + (size_t) (in->bcol[c] - 1) * (size_t) n] = 0;

  int      *iwork = (int *) mi_alloc((size_t) m + 1, sizeof(int));
  double   *work = (double *) mi_alloc(la_glm_wlen(n, m) + 1, sizeof(double)), *y = (double *) mi_alloc(4 * (size_t) n + (size_t) m + 1, sizeof(double));
  double   *mu = y + n, *eta = mu + n, *w = eta + n, *coef = w + n;
  for (int j = 0; j < J; j++) {
    double *o = pio + (size_t) j * (size_t) n, *c = pic + (size_t) j * (size_t) n;
    int     nnz = 0;
    for (int s = 0; s < n; s++) y[s] = 0;
    for (int e = tab->fpos[j]; e < tab->fpos[j + 1]; e++) if (tab->fval[e] > 0) { y[tab->fsam[e]] = 1; nnz++; }
    if (qt == CQ_LASSO ? nnz < 2 : nnz <= P) continue;
    if (logistic_lasso && nnz >= 9 && n - nnz >= 9) {
      any = 1;
      for (int s = 0; s < n; s++) o[s] = NAN;
      continue;
    }
    la_glm_t g;
    memset(&g, 0, sizeof(g));
    g.family = &la_binomial_logit;
    g.x = X; g.y = y; g.n = n; g.p = m;
    g.epsilon = 1e-8; g.maxit = 25;
    g.coef = coef; g.mu = mu; g.eta = eta; g.w = w;   // (An aliased column's is 0.)
    if (la_glm_fit(&g, work, iwork)) mi_error("glm.fit: no fit"); // # nocov
    la_matmul(X,  n, m, coef, 1, eta);
    for (int s = 0; s < n; s++) o[s] = la_binomial_logit.linkinv(eta[s]);
    la_matmul(Xc, n, m, coef, 1, eta);
    for (int s = 0; s < n; s++) c[s] = la_binomial_logit.linkinv(eta[s]);
  }

  // The lasso's designs: without the intercept and constant columns, by the
  // first's means and standard deviations.
  if (!any) return;
  double *Z = X + 2 * nx, *Zc = (double *) mi_alloc(nx + 1, sizeof(double));
  for (int j = 1; j < m; j++) {
    const double *x = X + (size_t) j * (size_t) n, *xc = Xc + (size_t) j * (size_t) n;
    double        mean = mi_mean(x, (size_t) n, 0), sd = mi_sd(x, (size_t) n, 0);
    if (!(sd > 0)) continue;
    for (int s = 0; s < n; s++) {
      Z [s + (size_t) in->q * (size_t) n] = (x[s]  - mean) / sd;
      Zc[s + (size_t) in->q * (size_t) n] = (xc[s] - mean) / sd;
    }
    in->q++;
  }
  in->Zl = Z; in->Zlc = Zc;
}


int batch_conqur (
    const batch_conqur_in_t *in, int n_thr, double *pio, double *pic,
    double *out, int *fitted ) {

  const da_table_t *tab = in->tab;
  int n = tab->n, J = tab->D;
  int P = in->P;
  int K = in->K;
  const double *opts = in->opts;

  // The logistic lasso, where asked for.
  if (in->Zl) {
    int q = in->q;
    int *todo = (int *) mi_alloc((size_t) J + 1, sizeof(int));
    int nt = 0;
    for (int j = 0; j < J; j++) { todo[j] = mi_isnan(pio[(size_t) n * j]); nt += todo[j]; }
    if (nt) {
      CQL.n = n; CQL.J = J; CQL.q = q; CQL.K = (int) opts[5];
      CQL.tab = tab; CQL.Z = in->Zl; CQL.Zc = in->Zlc;
      CQL.pio = pio; CQL.pic = pic; CQL.todo = todo;
      CQL.hF = in->hook_fold;
      CQL.seed = (uint64_t) (int64_t) opts[4];
      CQL.buf_sz = 2 * (size_t) n + 8 * (size_t) n + 4 * (size_t) q + 400 + (size_t) n * 100;
      CQL.buf  = (double *) mi_alloc((size_t) n_thr * CQL.buf_sz, sizeof(double));
      CQL.ibuf = (int *)    mi_alloc((size_t) n_thr * (n + 1), sizeof(int));
      int lt = threads_for(n_thr, (double) nt * n * q * 2000, 1e6);
      run_parallel(cql_worker, lt, J < 100 ? 100 : J);
    }
  }

  cq_t *s = &CQ;
  s->n = n; s->J = J; s->P = P; s->K = K;
  s->nb = in->nb;
  s->tab = tab;
  s->X = in->X;
  int *bcol = (int *) mi_alloc((size_t) s->nb + 1, sizeof(int));
  for (int c = 0; c < s->nb; c++) bcol[c] = in->bcol[c] - 1;
  s->bcol = bcol;
  s->taus = in->taus;
  s->pio = pio; s->pic = pic;
  s->qtype   = (int) opts[0];
  s->interp  = (int) opts[1];
  s->libsize = (int) opts[2];
  s->lambda_kind = (int) opts[3];
  s->seed    = (uint64_t) (int64_t) opts[4];
  s->delta   = in->delta;
  s->L       = in->L;
  s->hU      = in->hook_U;
  s->out     = out;
  s->fitted  = fitted;
  s->status  = 0;
  for (int j = 0; j < J; j++) s->fitted[j] = 0;

  int pp = P + 1;
  int Nq = (s->qtype == CQ_COMPOSITE) ? n * K + pp : n + pp;
  int pq = (s->qtype == CQ_COMPOSITE) ? K + pp : pp;
  s->buf_sz = 7 * (size_t) n + 4 * (size_t) P + 2 * (size_t) n * P + (size_t) P * K + 4 * (size_t) K + 4
              + ((s->qtype == CQ_COMPOSITE) ? cqr_work_doubles(n, P, K) : rqs_work_doubles(Nq, pq));
  s->ibuf_sz = 2 * (size_t) n + 2 * (size_t) P + 4
              + ((s->qtype == CQ_COMPOSITE) ? cqr_work_ints(n, P, K) : rqs_work_ints(Nq, pq));
  s->buf  = (double *) mi_alloc((size_t) n_thr * s->buf_sz, sizeof(double));
  s->ibuf = (int *)    mi_alloc((size_t) n_thr * s->ibuf_sz, sizeof(int));

  int ct = threads_for(n_thr, (double) J * n * K * P * 4, 1e6);
  run_parallel(cq_worker, ct, J < 100 ? 100 : J);
  for (int j = 0; j < J; j++) if (s->fitted[j] == 2) s->status++;   // # nocov

  return s->status;
}
