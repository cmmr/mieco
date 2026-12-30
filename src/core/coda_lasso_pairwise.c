// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// coda_lasso_pairwise(): the elastic net on all pairwise log ratios
// log(x_j / x_k), j < k (coda4microbiome's coda_glmnet() model), without
// forming the n x p(p-1)/2 matrix of log ratios. Column (j,k) is
// L_j - L_k (L = log x), so the gradient of pair (j,k) is G_j - G_k with
// G = L'Wr, and its variance under the weights is C_jj + C_kk - 2 C_jk
// with C the weighted covariance of L.
//
// The coordinate update (soft thresholding) and its convergence measure
// (the largest weighted squared change of a coefficient) are those of
// Friedman, Hastie & Tibshirani (2010); the screening uses the sequential
// strong rules (Tibshirani et al. 2012) with a KKT check over all pairs; the
// binomial family is fitted by iteratively reweighted least squares around
// it (Friedman et al. 2010). No code is ported. glmnet's conventions (the objective's scaling, the
// standardization of each column and, for gaussian y, of y, the lambda
// path and when it stops early) come from its documentation and Friedman
// et al. (2010), and were checked against its output.
//
// For samples i with weights w_i summing to 1 and pairs c = (j,k) with
// penalty weights a_c (sd of the column with standardize, else 1):
//
//   gaussian:  sum_i w_i r_i^2 / 2
//              + lambda sum_c [ alpha a_c |t_c| + (1 - alpha) a_c^2 t_c^2 / (2 s_y) ]
//   binomial:  -sum_i w_i (y_i eta_i - log(1 + exp(eta_i)))
//              + lambda sum_c [ alpha a_c |t_c| + (1 - alpha) a_c^2 t_c^2 / 2 ]
//
// with s_y the weighted sd of y (glmnet fits y / s_y with lambda / s_y).

#include "coda_lasso_pairwise.h"
#include "coda_lasso.h"
#include <float.h>  // DBL_EPSILON

#define PW_GAUSSIAN 0
#define PW_BINOMIAL 1
#define PW_PMIN 1e-5      // glmnet.control()'s pmin
#define PW_FDEV 1e-5      // glmnet.control()'s fdev
#define PW_DEVMAX 0.999   // glmnet.control()'s devmax
#define PW_MNLAM 5        // glmnet.control()'s mnlam


typedef struct {
  int     n, p, K, L, family, standardize, early_stop, maxit;
  double  alpha, tol;
  const double *x;          // n x p log abundances
  const double *y, *off;    // n
  const int    *foldid;     // n, 1..K
  const double *lambdas;    // L
  // Full-data fit:
  double *beta_path;        // p x L
  double *intercept_path;   // L
  double *dev_ratio;        // L
  // Pairs of the full-data fit, per lambda: grown by the full fit's thread.
  int    *pr_l, *pr_j, *pr_k; double *pr_t; size_t pr_n, pr_cap;
  // CV:
  double *cv_link;          // n x L
  int    *n_done;           // K + 1
  int    *n_iter_hit;       // K + 1: maxit reached
  int     next;
} pw_shared_t;

static pw_shared_t pw;


// A gradient within 1e-12 of the threshold is at it, and its coefficient
// 0: the largest gradient at the largest lambda is, but for rounding, and a
// feature must not be selected (with a coefficient of 1e-17) on some
// platforms only.
#define PW_AT (1 + 1e-12)

typedef struct {
  int j, k;
  double t;     // the coefficient
  double xv;    // sum_i w_i x_c^2 (weights of the current IRLS step)
  double a;     // penalty weight
} pw_pair_t;


typedef struct {
  int     f;
  double *w;        // observation weights (0 out of the training set)
  double *W;        // IRLS weights (gaussian: w)
  double *z;        // working response (without the offset)
  double *r;        // residuals z - b0 - sum_c t_c x_c
  double *eta;      // linear predictor (with the offset)
  double *mu;       // p: weighted means of L
  double *C;        // p x p weighted covariance (standardize only)
  double *G;        // p: L'Wr (centered columns)
  double *xc;       // n: one column
  double  b0, ys, nulldev;
  pw_pair_t *S; int nS, capS;   // the working set, sorted by (j, k)
  char   *ever;                 // p x p (upper): ever in the working set; or never to be, as one of
                                // the two features says the same as one before it
  int     passes;
} pw_fit_t;


// A pair whose log ratio is constant over the samples (two features that are the same, or in
// proportion) has no coefficient. Its variance comes out as rounding errors of either sign,
// of this much of the features' own at most (squared, where the ratio itself is summed), and
// a coefficient of 1e16 would come of dividing by it.
#define PW_NONE  1e-12
#define PW_NONE2 1e-24

static inline double pw_a (const pw_fit_t *F, int j, int k) {
  if (!pw.standardize) return 1.0;
  int p = pw.p;
  double v = F->C[j + (size_t) j * p] + F->C[k + (size_t) k * p] - 2.0 * F->C[j + (size_t) k * p];
  return v > PW_NONE * (F->C[j + (size_t) j * p] + F->C[k + (size_t) k * p]) ? sqrt(v) : 0.0;
}

static inline void pw_column (const pw_fit_t *F, int j, int k, double *xc) {
  int n = pw.n;
  const double *xj = pw.x + (size_t) j * n, *xk = pw.x + (size_t) k * n;
  double m = F->mu[j] - F->mu[k];
  for (int i = 0; i < n; i++) xc[i] = (xj[i] - xk[i]) - m;
}

// The pair's sum_i w_i x_c^2, with its column in F->xc.
static double pw_square (pw_fit_t *F, int j, int k) {
  int n = pw.n;
  const double *xj = pw.x + (size_t) j * n, *xk = pw.x + (size_t) k * n;
  double xv = 0.0, all = 0.0;
  pw_column(F, j, k, F->xc);
  for (int i = 0; i < n; i++) {
    double s = fabs(xj[i]) + fabs(xk[i]);
    xv  += F->W[i] * F->xc[i] * F->xc[i];
    all += F->W[i] * s * s;
  }
  return xv > PW_NONE2 * all ? xv : 0.0;
}

static int pw_add (pw_fit_t *F, int j, int k) {
  // Insert (j,k) in order; 1 if new.
  int lo = 0, hi = F->nS;
  while (lo < hi) {
    int m = (lo + hi) >> 1;
    pw_pair_t *q = F->S + m;
    if (q->j < j || (q->j == j && q->k < k)) lo = m + 1; else hi = m;
  }
  if (lo < F->nS && F->S[lo].j == j && F->S[lo].k == k) return 0;
  if (F->nS == F->capS) {
    int cap = F->capS ? 2 * F->capS : 64;
    pw_pair_t *S = (pw_pair_t *) realloc(F->S, (size_t) cap * sizeof(pw_pair_t));
    if (!S) return -1;
    F->S = S; F->capS = cap;
  }
  memmove(F->S + lo + 1, F->S + lo, (size_t) (F->nS - lo) * sizeof(pw_pair_t));
  pw_pair_t *q = F->S + lo;
  q->j = j; q->k = k; q->t = 0.0; q->a = pw_a(F, j, k);
  q->xv = pw_square(F, j, k);
  F->nS++;
  F->ever[j + (size_t) k * pw.p] = 1;
  return 1;
}

// G = L_c' W r, with L centered by the observation-weighted means.
static void pw_gradient (pw_fit_t *F) {
  int n = pw.n, p = pw.p;
  for (int j = 0; j < p; j++) {
    const double *xj = pw.x + (size_t) j * n;
    double m = F->mu[j], g = 0.0;
    for (int i = 0; i < n; i++) g += F->W[i] * (xj[i] - m) * F->r[i];
    F->G[j] = g;
  }
}

// The working response, weights and residuals at the current fit.
static void pw_irls (pw_fit_t *F) {
  int n = pw.n;
  for (int i = 0; i < n; i++) {
    if (F->w[i] == 0) { F->W[i] = 0; F->z[i] = 0; continue; }
    double p = 1.0 / (1.0 + exp(-F->eta[i]));
    if (p < PW_PMIN) p = PW_PMIN; else if (p > 1 - PW_PMIN) p = 1 - PW_PMIN;
    double v = p * (1 - p);
    F->W[i] = F->w[i] * v;
    F->z[i] = (F->eta[i] - pw.off[i]) + (pw.y[i] - p) / v;
  }
  // r = z - (eta - off)
  for (int i = 0; i < n; i++) F->r[i] = F->z[i] - (F->eta[i] - pw.off[i]);
  for (int c = 0; c < F->nS; c++) {
    pw_pair_t *q = F->S + c;
    q->xv = pw_square(F, q->j, q->k);
  }
}

static double pw_deviance (const pw_fit_t *F) {
  int n = pw.n;
  double d = 0.0;
  if (pw.family == PW_GAUSSIAN) {
    for (int i = 0; i < n; i++) {
      if (F->w[i] == 0) continue;
      double e = pw.y[i] - F->eta[i];
      d += F->w[i] * e * e;
    }
    return d;
  }
  for (int i = 0; i < n; i++) {
    if (F->w[i] == 0) continue;
    double e = F->eta[i];
    // -2 loglik = 2 (log(1 + exp(e)) - y e)
    double l1pe = e > 0 ? e + log1p(exp(-e)) : log1p(exp(e));
    d += 2.0 * F->w[i] * (l1pe - pw.y[i] * e);
  }
  return d;
}

// Coordinate descent on the working set until the largest weighted squared
// change falls below tol * nulldev; returns the passes made, or -1 at maxit.
static int pw_cd (pw_fit_t *F, double lambda) {
  int n = pw.n;
  double l1 = lambda * pw.alpha;
  double l2 = lambda * (1.0 - pw.alpha) / (pw.family == PW_GAUSSIAN ? F->ys : 1.0);
  double thr = pw.tol * F->nulldev;
  int binom = pw.family == PW_BINOMIAL;
  for (int pass = 0; ; pass++) {
    if (F->passes++ >= pw.maxit) return -1;
    double dmax = 0.0;
    if (binom) {
      // The intercept.
      double sw = 0.0, sr = 0.0;
      for (int i = 0; i < n; i++) { sw += F->W[i]; sr += F->W[i] * F->r[i]; }
      if (sw > 0) {
        double d = sr / sw;
        F->b0 += d;
        for (int i = 0; i < n; i++) F->r[i] -= d;
        if (sw * d * d > dmax) dmax = sw * d * d;
      }
    }
    for (int c = 0; c < F->nS; c++) {
      pw_pair_t *q = F->S + c;
      if (q->xv <= 0) continue;
      pw_column(F, q->j, q->k, F->xc);
      double g = 0.0;
      for (int i = 0; i < n; i++) g += F->W[i] * F->xc[i] * F->r[i];
      double u = g + q->xv * q->t;
      double thrs = l1 * q->a * PW_AT;
      double tn = fabs(u) <= thrs ? 0.0 : (u > 0 ? u - thrs : u + thrs) / (q->xv + l2 * q->a * q->a);
      double d = tn - q->t;
      if (d != 0.0) {
        q->t = tn;
        for (int i = 0; i < n; i++) F->r[i] -= d * F->xc[i];
        double ch = q->xv * d * d;
        if (ch > dmax) dmax = ch;
      }
    }
    if (dmax < thr) return pass + 1;
  }
}

static void pw_eta (pw_fit_t *F) {
  // eta = off + b0 + sum_c t_c x_c  (from the working set)
  int n = pw.n;
  for (int i = 0; i < n; i++) F->eta[i] = pw.off[i] + F->b0;
  for (int c = 0; c < F->nS; c++) {
    pw_pair_t *q = F->S + c;
    if (q->t == 0.0) continue;
    pw_column(F, q->j, q->k, F->xc);
    for (int i = 0; i < n; i++) F->eta[i] += q->t * F->xc[i];
  }
}

// Fits one lambda; returns 0, 1 at maxit, -1 on allocation failure.
static int pw_fit_lambda (pw_fit_t *F, double lambda, double lambda_prev) {
  int p = pw.p;
  int binom = pw.family == PW_BINOMIAL;

  // The strong set, from the gradient at the previous solution.
  if (binom) pw_irls(F);
  pw_gradient(F);
  double cut = pw.alpha * (2.0 * lambda - lambda_prev);
  for (int j = 0; j < p - 1; j++)
    for (int k = j + 1; k < p; k++) {
      if (F->ever[j + (size_t) k * p]) continue;
      double a = pw_a(F, j, k);
      if (fabs(F->G[j] - F->G[k]) >= cut * a && a > 0)
        if (pw_add(F, j, k) < 0) return -1;
    }

  for (;;) {
    if (binom) {
      // IRLS around coordinate descent.
      for (int it = 0; ; it++) {
        pw_irls(F);
        int np = pw_cd(F, lambda);
        if (np < 0) return 1;
        pw_eta(F);
        if (np == 1) break;
      }
      pw_irls(F);
    }
    else {
      if (pw_cd(F, lambda) < 0) return 1;
      pw_eta(F);
    }

    // KKT over the pairs outside the working set.
    pw_gradient(F);
    int added = 0;
    double l1 = lambda * pw.alpha;
    for (int j = 0; j < p - 1; j++)
      for (int k = j + 1; k < p; k++) {
        if (F->ever[j + (size_t) k * p]) continue;
        double a = pw_a(F, j, k);
        if (a > 0 && fabs(F->G[j] - F->G[k]) > l1 * a * PW_AT) {
          int s = pw_add(F, j, k);
          if (s < 0) return -1;
          added += s;
        }
      }
    if (!added) break;
  }
  return 0;
}


static int pw_path (int f) {
  int n = pw.n, p = pw.p, K = pw.K, L = pw.L;
  pw_fit_t F;
  memset(&F, 0, sizeof(F));
  F.f = f;
  double *mem = (double *) calloc((size_t) 7 * n + 2 * (size_t) p + 1, sizeof(double));
  F.ever = (char *) calloc((size_t) p * p, 1);
  if (pw.standardize) F.C = (double *) calloc((size_t) p * p, sizeof(double));
  if (!mem || !F.ever || (pw.standardize && !F.C)) { free(mem); free(F.ever); free(F.C); return -1; }
  F.w = mem; F.W = F.w + n; F.z = F.W + n; F.r = F.z + n; F.eta = F.r + n;
  F.xc = F.eta + n; F.mu = F.xc + 2 * (size_t) n; F.G = F.mu + p;

  int nt = 0;
  for (int i = 0; i < n; i++) if (f == K || pw.foldid[i] - 1 != f) nt++;
  for (int i = 0; i < n; i++) F.w[i] = (f == K || pw.foldid[i] - 1 != f) ? 1.0 / nt : 0.0;

  for (int j = 0; j < p; j++) {
    const double *xj = pw.x + (size_t) j * n;
    double m = 0.0;
    for (int i = 0; i < n; i++) m += F.w[i] * xj[i];
    F.mu[j] = m;
  }
  if (pw.standardize) {
    for (int j = 0; j < p; j++) {
      const double *xj = pw.x + (size_t) j * n;
      for (int k = j; k < p; k++) {
        const double *xk = pw.x + (size_t) k * n;
        double s = 0.0;
        for (int i = 0; i < n; i++) s += F.w[i] * (xj[i] - F.mu[j]) * (xk[i] - F.mu[k]);
        F.C[j + (size_t) k * p] = F.C[k + (size_t) j * p] = s;
      }
    }
  }

  // A lasso can share a coefficient between such features' pairs in any way (coda_lasso.h).
  if (pw.alpha == 1) {
    unsigned char *twin = (unsigned char *) calloc((size_t) p + 1, 1);
    double        *one  = (double *) malloc((size_t) p * sizeof(double));
    for (int j = 0; one && j < p; j++) one[j] = 1;
    int lost = !twin || !one || coda_twins(n, p, pw.x, F.w, one, 0, twin);
    if (!lost) {
      for (int j = 0; j < p; j++) for (int k = j + 1; k < p; k++) if (twin[j] || twin[k]) F.ever[j + (size_t) k * p] = 1;
    }
    free(twin); free(one);
    if (lost) { free(mem); free(F.ever); free(F.C); return -1; }
  }

  // The null model (intercept with the offset).
  if (pw.family == PW_GAUSSIAN) {
    double ym = 0.0;
    for (int i = 0; i < n; i++) ym += F.w[i] * (pw.y[i] - pw.off[i]);
    double v = 0.0;
    for (int i = 0; i < n; i++) if (F.w[i] > 0) { double e = pw.y[i] - pw.off[i] - ym; v += F.w[i] * e * e; }
    F.b0 = ym; F.ys = sqrt(v); F.nulldev = v;
    for (int i = 0; i < n; i++) {
      F.W[i] = F.w[i];
      F.z[i] = pw.y[i] - pw.off[i];
      F.eta[i] = pw.off[i] + ym;
      F.r[i] = F.z[i] - ym;
    }
  }
  else {
    double b = 0.0, ybar = 0.0;
    for (int i = 0; i < n; i++) ybar += F.w[i] * pw.y[i];
    b = log(ybar / (1 - ybar));
    for (int it = 0; it < 100; it++) {
      double g = 0.0, h = 0.0;
      for (int i = 0; i < n; i++) {
        if (F.w[i] == 0) continue;
        double q = 1.0 / (1.0 + exp(-(pw.off[i] + b)));
        g += F.w[i] * (pw.y[i] - q); h += F.w[i] * q * (1 - q);
      }
      double d = g / h;
      b += d;
      if (fabs(d) < 1e-12) break;
    }
    F.b0 = b;
    for (int i = 0; i < n; i++) F.eta[i] = pw.off[i] + b;
    F.nulldev = pw_deviance(&F);
    pw_irls(&F);
  }
  F.ys = pw.family == PW_GAUSSIAN ? F.ys : 1.0;

  int done = L, hit = 0;
  double dr_prev = 0.0;
  double *beta = (double *) malloc(2 * (size_t) p * sizeof(double)), *size = beta + p;
  if (!beta) { free(mem); free(F.ever); free(F.C); free(F.S); return -1; }
  for (int l = 0; l < L; l++) {
    double lam = pw.lambdas[l];
    double lprev = l == 0 ? lam : pw.lambdas[l - 1];
    int st = pw_fit_lambda(&F, lam, lprev);
    if (st < 0) { free(mem); free(F.ever); free(F.C); free(F.S); free(beta); return -1; }
    if (st == 1) { hit = 1; done = l; break; }

    if (f < K) {
      for (int i = 0; i < n; i++)
        if (pw.foldid[i] - 1 == f) pw.cv_link[i + (size_t) l * n] = F.eta[i];
    }
    else {
      for (int j = 0; j < p; j++) beta[j] = size[j] = 0.0;
      double b0 = F.b0;
      for (int c = 0; c < F.nS; c++) {
        pw_pair_t *q = F.S + c;
        if (q->t == 0.0) continue;
        beta[q->j] += q->t; beta[q->k] -= q->t;
        size[q->j] += fabs(q->t); size[q->k] += fabs(q->t);
        b0 -= q->t * (F.mu[q->j] - F.mu[q->k]);
        if (pw.pr_n == pw.pr_cap) {
          size_t cap = pw.pr_cap ? 2 * pw.pr_cap : 1024;
          int *a1 = (int *) realloc(pw.pr_l, cap * sizeof(int));
          if (a1) pw.pr_l = a1;
          int *a2 = (int *) realloc(pw.pr_j, cap * sizeof(int));
          if (a2) pw.pr_j = a2;
          int *a3 = (int *) realloc(pw.pr_k, cap * sizeof(int));
          if (a3) pw.pr_k = a3;
          double *a4 = (double *) realloc(pw.pr_t, cap * sizeof(double));
          if (a4) pw.pr_t = a4;
          if (!a1 || !a2 || !a3 || !a4) { free(mem); free(F.ever); free(F.C); free(F.S); free(beta); return -1; }
          pw.pr_cap = cap;
        }
        pw.pr_l[pw.pr_n] = l; pw.pr_j[pw.pr_n] = q->j; pw.pr_k[pw.pr_n] = q->k;
        pw.pr_t[pw.pr_n] = q->t; pw.pr_n++;
      }
      // (A feature whose pairs cancel is not in the signature, whatever rounding leaves of it.)
      for (int j = 0; j < p; j++) if (fabs(beta[j]) <= 1e-12 * size[j]) beta[j] = 0.0;
      memcpy(pw.beta_path + (size_t) l * p, beta, (size_t) p * sizeof(double));
      pw.intercept_path[l] = b0;
    }

    // glmnet's early stop of a default path.
    double dr = 1.0 - pw_deviance(&F) / F.nulldev;
    if (f == K) pw.dev_ratio[l] = dr;
    if (pw.early_stop && l + 1 >= PW_MNLAM) {
      int stop = dr > PW_DEVMAX;
      if (pw.family == PW_GAUSSIAN) stop = stop || (dr - dr_prev < PW_FDEV * dr);
      else                          stop = stop || (dr - dr_prev < PW_FDEV);
      if (stop) { done = l + 1; break; }
    }
    dr_prev = dr;
  }

  // Beyond a fold's stop, its last fit predicts (as glmnet's predict()).
  if (f < K && done > 0)
    for (int l = done; l < L; l++)
      for (int i = 0; i < n; i++)
        if (pw.foldid[i] - 1 == f)
          pw.cv_link[i + (size_t) l * n] = pw.cv_link[i + (size_t) (done - 1) * n];

  pw.n_done[f] = done;
  pw.n_iter_hit[f] = hit;
  free(mem); free(F.ever); free(F.C); free(F.S); free(beta);
  return 0;
}


static void *pw_worker (void *arg) {
  (void) arg;
  for (;;) {
    int f = __atomic_fetch_add(&pw.next, 1, __ATOMIC_RELAXED);
    if (f > pw.K) break;
    if (pw_path(f)) pw.n_done[f] = -1;
  }
  return NULL;
}


//======================================================
// The fits of the full data and of each fold's training
// set. Fills `out` (see coda_lasso_pairwise.h).
//======================================================
void coda_lasso_pairwise (const coda_pairwise_in_t *in, int n_threads, coda_pairwise_t *out) {

  int n = in->n, p = in->p, K = in->K, L = in->L;

  memset(out->beta, 0, (size_t) p * L * sizeof(double));
  for (int l = 0; l < L; l++) { out->intercept[l] = MI_NA_REAL; out->dev_ratio[l] = MI_NA_REAL; }
  for (size_t i = 0; i < (size_t) n * L; i++) out->cv_link[i] = MI_NA_REAL;

  // (The pairs' arrays of a call that an error ended, where mi_alloc() below was
  // refused: they are freed here, by the next.)
  free(pw.pr_l); free(pw.pr_j); free(pw.pr_k); free(pw.pr_t);
  memset(&pw, 0, sizeof(pw));
  pw.n = n; pw.p = p; pw.K = K; pw.L = L;
  pw.family = in->family;
  pw.standardize = in->standardize;
  pw.early_stop = in->early_stop;
  pw.maxit = in->maxit;
  pw.alpha = in->alpha;
  pw.tol = in->tol;
  pw.x = in->x; pw.y = in->y; pw.off = in->offset;
  pw.foldid = in->foldid; pw.lambdas = in->lambdas;
  pw.beta_path = out->beta; pw.intercept_path = out->intercept;
  pw.dev_ratio = out->dev_ratio; pw.cv_link = out->cv_link;
  pw.n_done = out->n_done; pw.n_iter_hit = out->maxit;

  int nt = n_threads < K + 1 ? n_threads : K + 1;
  run_parallel(pw_worker, nt, nt > 1 ? 100 : 1);

  int failed = 0;
  for (int f = 0; f <= K; f++) if (pw.n_done[f] < 0) failed = 1;
  if (failed) {
    free(pw.pr_l); free(pw.pr_j); free(pw.pr_k); free(pw.pr_t);  // # nocov start (malloc() failed)
    pw.pr_l = pw.pr_j = pw.pr_k = NULL; pw.pr_t = NULL;
    mi_no_memory("Memory allocation failed.");
  }                                                             // # nocov end

  // The pairs, out of the full fit's own memory.
  out->n_pairs = pw.pr_n;
  out->pair_l  = (int *)    mi_alloc(pw.pr_n + 1, sizeof(int));
  out->pair_j  = (int *)    mi_alloc(pw.pr_n + 1, sizeof(int));
  out->pair_k  = (int *)    mi_alloc(pw.pr_n + 1, sizeof(int));
  out->pair_t  = (double *) mi_alloc(pw.pr_n + 1, sizeof(double));
  for (size_t i = 0; i < pw.pr_n; i++) {
    out->pair_l[i] = pw.pr_l[i] + 1; out->pair_j[i] = pw.pr_j[i] + 1;
    out->pair_k[i] = pw.pr_k[i] + 1; out->pair_t[i] = pw.pr_t[i];
  }
  free(pw.pr_l); free(pw.pr_j); free(pw.pr_k); free(pw.pr_t);
  pw.pr_l = pw.pr_j = pw.pr_k = NULL; pw.pr_t = NULL;
}
