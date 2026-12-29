// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The per-feature sums behind neutral_model() (R/neutral_model.r): for each
// group of samples and each feature, its total count and the number of the
// group's samples it is present in; and neutral_fit(), over those of a group: the
// fit of the immigration probability m, its interval, the band, and the binomial
// and Poisson models (ported from mieco's own R code, MIT, the owner's).
//
// One pass over the table's stored values, in feature order (da_table_set()
// in da_tests.c, with no normalization). Each feature's sums run over its
// samples in order, so the results are the same for any number of threads.

#include "neutral_model.h"
#include "dist.h"
#include "linalg.h"
#include "stats.h"


static const da_table_t *nm_tab;
static const int        *nm_group;  // per sample: 0 .. G - 1, or -1 (left out)
static int               nm_G;
static double           *nm_total;  // G x D
static int              *nm_occ;    // G x D


static void *nm_worker (void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;

  const da_table_t *tab = nm_tab;
  int D = tab->D, G = nm_G;

  for (int f = thread_i; f < D; f += n_threads) {

    size_t  o     = (size_t) f * G;
    double *total = nm_total + o;
    int    *occ   = nm_occ   + o;

    for (int g = 0; g < G; g++) { total[g] = 0; occ[g] = 0; }

    for (int e = tab->fpos[f]; e < tab->fpos[f + 1]; e++) {
      int    g = nm_group[tab->fsam[e]];
      double v = tab->fval[e];
      if (g < 0) continue;
      total[g] += v;
      if (v > 0) occ[g]++;
    }
  }

  return NULL;
}



//======================================================
// The sums. For a count table of n samples and D
// features, by feature, `group` (one integer per sample:
// 0 .. G - 1, or -1 to leave the sample out) and G:
//
// Fills total and occ: G x D matrices of each feature's
// total count, and the number of samples it is present in
// (count > 0), in each group.
//======================================================
void neutral_stats(
    const da_table_t *tab, const int *group, int G, int n_thr,
    double *total, int *occ ) {

  int D = tab->D;

  // Threads only for enough work: about 10 ns per stored value.
  int nnz = tab->fpos[D];
  int nt  = threads_for(n_thr, ((double) nnz + D) * 10, 1e6);

  nm_tab   = tab;
  nm_group = group;
  nm_G     = G;
  nm_total = total;
  nm_occ   = occ;

  run_parallel(nm_worker, nt, D < 100 ? 100 : D);
}


//======================================================
// The fit (R/neutral_model.r says what it is, and whose):
// least squares over log m, for K features of abundances
// p and occurrences occ (all above 0) in n samples of N
// reads.
//======================================================
typedef struct { const double *p, *occ; int K; double N, s2, cut; double *work; } fit_t;

// The chance that a feature is above the detection limit 1 / N.
static double curve (const fit_t *f, int k, double m) {
  return mi_pbeta(1 / f->N, f->N * m * f->p[k], f->N * m * (1 - f->p[k]), 0, 0);
}

static double sum_sq (const double *x, int n, double *work) {
  for (int k = 0; k < n; k++) work[k] = x[k] * x[k];
  return mi_sum(work, (size_t) n, 0);
}

static double rss (double u, void *ctx) {
  const fit_t *f = (const fit_t *) ctx;
  double       m = exp(u);
  for (int k = 0; k < f->K; k++) f->work[k] = f->occ[k] - curve(f, k, m);
  return sum_sq(f->work, f->K, f->work);
}

// The gradient of rss() over -2, each feature's slope by central differences
// with Richardson's extrapolation.
static double gradient (double u, void *ctx) {
  const fit_t *f = (const fit_t *) ctx;
  const double h = 1e-3, up = exp(u + h), down = exp(u - h), up2 = exp(u + h / 2), down2 = exp(u - h / 2), m = exp(u);
  for (int k = 0; k < f->K; k++) {
    double d1  = (curve(f, k, up) - curve(f, k, down)) / (2 * h), d2 = (curve(f, k, up2) - curve(f, k, down2)) / h;
    f->work[k] = (f->occ[k] - curve(f, k, m)) * (4 * d2 - d1) / 3;
  }
  return mi_sum(f->work, (size_t) f->K, 0);
}

// Where it is 0: rss() has reached what the F distribution allows.
static double profile (double u, void *ctx) {
  const fit_t *f = (const fit_t *) ctx;
  return rss(u, ctx) / f->s2 - (f->K - 1) - f->cut;
}

static double zero_of (la_fn1_t fn, fit_t *f, double a, double b, double tol, double none) {
  double    fa = fn(a, f), fb = fn(b, f);
  la_root_t r;
  if (!(fa * fb < 0)) return none;
  la_uniroot(fn, f, a, b, fa, fb, tol, 1000, &r);
  return exp(r.root);
}

#define GRID 61
static const double M_RANGE[2] = { 1e-12, 1e4 };

static double fit_m (fit_t *f, neutral_fit_t *out) {

  double low = log(M_RANGE[0]), high = log(M_RANGE[1]), by = (high - low) / (GRID - 1), grid[GRID], vals[GRID], at[GRID], obj[GRID];
  int    n = 0, best = 0;
  for (int i = 0; i < GRID; i++) vals[i] = rss(grid[i] = i < GRID - 1 ? low + i * by : high, f);
  // Around each of the grid's minima (a plateau's first point), the minimum. (On a plateau every
  // value is the same but for rounding, which must not say where it is lowest.)
  double tie = 0;
  for (int i = 0; i < GRID; i++) if (1e-12 * vals[i] > tie) tie = 1e-12 * vals[i];
  for (int i = 0; i < GRID; i++) {
    if ((i && !(vals[i] < vals[i - 1] - tie)) || (i < GRID - 1 && !(vals[i] <= vals[i + 1] + tie))) continue;
    double u = la_optimize(rss, f, grid[i ? i - 1 : 0], grid[i < GRID - 1 ? i + 1 : i], 1e-12), ss = rss(u, f);
    at[n]    = ss < vals[i] - tie ? u : grid[i];
    obj[n++] = ss < vals[i] - tie ? ss : vals[i];
  }
  for (int i = 1; i < n; i++) if (obj[i] < obj[best] - tie) best = i;
  double u = at[best], r0 = obj[best];
  for (int i = 0; i < n; i++) if (fabs(at[i] - u) > 1e-3 && obj[i] <= r0 + 1e-8 * (r0 > DBL_MIN ? r0 : DBL_MIN)) out->several = 1;
  if (u <= low + 1e-6 || u >= high - 1e-6) { out->edge = u < 0 ? -1 : 1; return exp(u); }

  // The gradient's zero nearby.
  double a = u - 1e-3, b = u + 1e-3, ga = gradient(a, f), gb = gradient(b, f);
  if (mi_isfinite(ga) && mi_isfinite(gb) && ga > 0 && gb < 0) {
    la_root_t r;
    la_uniroot(gradient, f, a, b, ga, gb, 1e-15, 1000, &r);
    if (rss(r.root, f) <= r0 * (1 + 1e-12)) u = r.root;
  }
  return exp(u);
}

// R squared, the root mean square, AIC and BIC of the residuals of a model with
// two parameters: the variance and m, or (`mu`) their mean.
static void goodness (double *r, double sst, int K, int mu, double *work, double *out) {
  double ss = sum_sq(r, K, work), s2 = ss / K;
  if (mu) {
    double mean = mi_mean(r, (size_t) K, 0);
    for (int k = 0; k < K; k++) r[k] -= mean;
    s2 = sum_sq(r, K, work) / K;
  }
  double ll = s2 > 0 ? -(double) K / 2 * (log(2 * 3.141592653589793 * s2) + 1) : MI_NA_REAL;
  out[0] = sst > 0 ? 1 - ss / sst : MI_NA_REAL;
  out[1] = K > 1 ? sqrt(ss / (K - 1)) : MI_NA_REAL;
  out[2] = -2 * ll + 4;
  out[3] = -2 * ll + 2 * log(K);
}

void neutral_fit (const double *p, const double *occ, int K, double N, double n, double conf_level, neutral_fit_t *out) {

  double *work = (double *) mi_alloc(3 * (size_t) K, sizeof(double)), *r = work + K, *x = r + K;
  fit_t   f    = { p, occ, K, N, 0, 0, work };
  out->several = out->edge = 0;
  double m = out->m = fit_m(&f, out);

  double mean = mi_mean(occ, (size_t) K, 0);
  for (int k = 0; k < K; k++) x[k] = occ[k] - mean;
  double sst = sum_sq(x, K, work);
  for (int k = 0; k < K; k++) r[k] = occ[k] - (out->predicted[k] = curve(&f, k, m));
  double ss  = sum_sq(r, K, work);
  // (Exactly: up to what fit_m() takes for a tie. The curve nears 1 for ever, so that no m is the
  // first to reach it.)
  out->exact = ss <= 2e-12 * sum_sq(occ, K, work);
  if (out->exact) { ss = 0; for (int k = 0; k < K; k++) r[k] = 0; }
  out->flat  = !(sst > 0);

  // The profile interval, and the delta method's standard error.
  out->lower = out->upper = out->se = MI_NA_REAL;
  if (K > 1 && ss > 0) {
    double u = log(m), low = log(M_RANGE[0]), high = log(M_RANGE[1]), h = 1e-4 * m;
    f.s2  = ss / (K - 1);
    f.cut = mi_qf(conf_level, 1, K - 1, 1, 0);
    out->lower = u > low  ? zero_of(profile, &f, low, u, 1e-13, 0) : 0;
    out->upper = u < high ? zero_of(profile, &f, u, high, 1e-13, INFINITY) : INFINITY;
    for (int k = 0; k < K; k++) x[k] = (curve(&f, k, m + h) - curve(&f, k, m - h)) / (2 * h);
    out->se = sqrt(f.s2 / sum_sq(x, K, work));
    // (At an end of the range the curve doesn't depend on m, and its slopes are rounding errors.)
    if (out->edge) out->se = MI_NA_REAL;
  }

  // Wilson's interval around the curve, without cancellation, and which side of
  // it each feature is on.
  double z = mi_qnorm(1 - (1 - conf_level) / 2, 0, 1, 1, 0), z2 = z * z;
  for (int k = 0; k < K; k++) {
    double end[2];
    for (int e = 0; e < 2; e++) {
      double c = e ? n - out->predicted[k] * n : out->predicted[k] * n, in = c * (n - c) / n;
      end[e] = c * c / (n * (c + z2 / 2 + z * sqrt((in > 0 ? in : 0) + z2 / 4)));
    }
    out->band_lower[k] = end[0];
    out->band_upper[k] = 1 - end[1];
    out->partition[k]  = occ[k] - out->band_upper[k] > 1e-12 ? 0 : out->band_lower[k] - occ[k] > 1e-12 ? 2 : 1;
  }

  goodness(r, sst, K, 0, work, out->gof);
  for (int k = 0; k < K; k++) r[k] = occ[k] - (out->binomial[k] = -expm1(N * log1p(-p[k])));
  goodness(r, sst, K, 1, work, out->gof + 4);
  for (int k = 0; k < K; k++) r[k] = occ[k] - (out->poisson[k] = -expm1(-N * p[k]));
  goodness(r, sst, K, 1, work, out->gof + 8);
}
