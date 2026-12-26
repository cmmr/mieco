// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// LinDA (Zhou et al. 2022): linear models of each feature's centred log2
// ratios, with the compositional bias of every coefficient estimated as
// the mode of that coefficient over the features.
//
// Written from the paper and from the documentation and outputs of
// MicrobiomeStat's linda() (GPL-3, never read): see plans/linda.md for how
// each step below was settled from outputs.
//
// The table is read by feature (da_table_set(), norm 'none'). Per feature:
//
//   1. Winsorization of high values at the type-7 quantile 1 - outlier_pct
//      of the feature's values: of its proportions y / N (N: the sample
//      totals) for counts, capped and turned back into counts as
//      round(q N); of the values as given for proportions.
//   2. Zeros: a pseudocount added to every value; imputation, a zero in
//      sample s becoming M_s / max M_k over the samples k where the feature
//      is zero (M: the winsorized totals); or, for proportions, half the
//      feature's smallest non-zero value.
//   3. log2, centred per sample over all features (the clr in log2).
//   4. The least squares fit to the design (feature_lm.c).
//
// The per-sample means of step 3 are sums over features: each block of
// LD_BLOCK features adds its own partial sums, and the blocks are added in
// order, so results are identical for any number of threads.

#include "linda.h"
#include "dist.h"
#include "linalg.h"
#include "select.h"
#include "stats.h"

#define LD_BLOCK 64

#define LD_ZERO_NONE    0
#define LD_ZERO_PSEUDO  1
#define LD_ZERO_IMPUTE  2
#define LD_ZERO_HALFMIN 3


//======================================================
// The shared state of both passes.
//======================================================
typedef struct {
  const da_table_t *tab;
  int     is_count;     // 1: counts (winsorize proportions); 0: as given.
  int     winsor;       // 0: no winsorization.
  double  prob;         // 1 - outlier_pct.
  const double *depth;  // n: the sample totals (counts).
  const double *depth_w;// n: the winsorized totals (imputation), or NULL.
  int     zero_mode;
  double  pc;
} ld_spec_t;


// Feature f's values after steps 1 and 2 (`y`, n), with `buf` (n) scratch.
// Returns, through *min_nz, the smallest non-zero winsorized value (Inf if
// none).
static void ld_column (const ld_spec_t *sp, int f, double *y, double *buf, double *min_nz) {

  const da_table_t *tab = sp->tab;
  int n = tab->n;

  da_table_column(tab, f, y);

  if (sp->winsor) {
    if (sp->is_count) {
      for (int s = 0; s < n; s++) buf[n + s] = y[s] / sp->depth[s];
      double q;
      mi_quantile(buf + n, n, &sp->prob, 1, &q, buf);
      for (int s = 0; s < n; s++)
        if (buf[n + s] > q) y[s] = nearbyint(q * sp->depth[s]);
    }
    else {
      double q;
      mi_quantile(y, n, &sp->prob, 1, &q, buf);
      for (int s = 0; s < n; s++) if (y[s] > q) y[s] = q;
    }
  }

  double mn = INFINITY;
  for (int s = 0; s < n; s++) if (y[s] != 0 && y[s] < mn) mn = y[s];
  if (min_nz) *min_nz = mn;

  switch (sp->zero_mode) {

    case LD_ZERO_PSEUDO:
      for (int s = 0; s < n; s++) y[s] += sp->pc;
      break;

    case LD_ZERO_IMPUTE: {
      double mx = 0;
      for (int s = 0; s < n; s++) if (y[s] == 0 && sp->depth_w[s] > mx) mx = sp->depth_w[s];
      for (int s = 0; s < n; s++) if (y[s] == 0) y[s] = sp->depth_w[s] / mx;
      break;
    }

    case LD_ZERO_HALFMIN:
      for (int s = 0; s < n; s++) if (y[s] == 0) y[s] = mn / 2;
      break;
  }
}



//======================================================
// Pass 0: the winsorized totals, and each feature's
// smallest non-zero winsorized value.
//======================================================
static const ld_spec_t *ld_sp;
static double          *ld_buf;       // per thread: 4 n + 2 P doubles
static double          *ld_part;      // per block: n partial sums
static double          *ld_minnz;     // D
static int             *ld_nzero;     // D


static void *ld_prep_worker (void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  const ld_spec_t *sp = ld_sp;
  int n = sp->tab->n, D = sp->tab->D;
  int nb = (D + LD_BLOCK - 1) / LD_BLOCK;

  double *y   = ld_buf + (size_t) thread_i * 3 * n;
  double *buf = y + n;

  for (int b = thread_i; b < nb; b += n_threads) {
    double *part = ld_part + (size_t) b * n;
    for (int s = 0; s < n; s++) part[s] = 0;
    int f1 = (b + 1) * LD_BLOCK; if (f1 > D) f1 = D;
    for (int f = b * LD_BLOCK; f < f1; f++) {
      ld_column(sp, f, y, buf, ld_minnz + f);
      int nz = 0;
      for (int s = 0; s < n; s++) { part[s] += y[s]; nz += y[s] == 0; }
      ld_nzero[f] = nz;
    }
  }
  return NULL;
}


// Fills depth (n: the totals), dw (n: the winsorized totals), min_nz (per
// feature, Inf if none) and n_zero (per feature, after winsorization) of a
// table by feature. pct: the proportion of each feature's values that are
// outliers (0: no winsorization). Totals of counts are exact (whole numbers).
void linda_prep(
    const da_table_t *tab, int is_count, double pct, int n_thr,
    double *depth, double *dw, double *min_nz, int *n_zero ) {

  int n = tab->n, D = tab->D;

  for (int s = 0; s < n; s++) depth[s] = 0;
  for (int f = 0; f < D; f++)
    for (int e = tab->fpos[f]; e < tab->fpos[f + 1]; e++) depth[tab->fsam[e]] += tab->fval[e];

  ld_spec_t sp = {
    tab, is_count, pct > 0, 1.0 - pct, depth, NULL, LD_ZERO_NONE, 0 };

  int nb = (D + LD_BLOCK - 1) / LD_BLOCK;
  int nt = threads_for(n_thr, (double) D * n * 8, 1e6);
  if (nt > nb) nt = nb;

  ld_sp    = &sp;
  ld_buf   = (double *) mi_alloc((size_t) nt * 3 * n, sizeof(double));
  ld_part  = (double *) mi_alloc((size_t) nb * n, sizeof(double));
  ld_minnz = min_nz;
  ld_nzero = n_zero;

  run_parallel(ld_prep_worker, nt, nb < 100 ? 100 : nb);

  for (int s = 0; s < n; s++) {
    mi_sum_t t = { 0, 0 };
    for (int b = 0; b < nb; b++) mi_sum_add(&t, ld_part[(size_t) b * n + s]);
    dw[s] = mi_sum_get(t);
  }
}



//======================================================
// Passes 1 and 2: the per-sample means of the log2
// values, then each feature's fit.
//======================================================
static int           ld_P;
static const flm_t  *ld_full;
static const double *ld_center;       // n: per-sample means
static double       *ld_coef, *ld_se, *ld_rss, *ld_mean;
static const lmm_design_t *ld_lmm;    // mixed models: the design, or NULL
static double       *ld_lmem;         // per thread: lmm workspace
static size_t        ld_lmem_sz;
static double       *ld_df, *ld_theta, *ld_vcov;


static void *ld_sum_worker (void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  const ld_spec_t *sp = ld_sp;
  int n = sp->tab->n, D = sp->tab->D, P = ld_P;
  int nb = (D + LD_BLOCK - 1) / LD_BLOCK;

  double *y   = ld_buf + (size_t) thread_i * (4 * (size_t) n + 2 * (size_t) P);
  double *buf = y + n;

  for (int b = thread_i; b < nb; b += n_threads) {
    double *part = ld_part + (size_t) b * n;
    for (int s = 0; s < n; s++) part[s] = 0;
    int f1 = (b + 1) * LD_BLOCK; if (f1 > D) f1 = D;
    for (int f = b * LD_BLOCK; f < f1; f++) {
      ld_column(sp, f, y, buf, NULL);
      for (int s = 0; s < n; s++) part[s] += log2(y[s]);
    }
  }
  return NULL;
}


static void *ld_fit_worker (void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  const ld_spec_t *sp = ld_sp;
  int n = sp->tab->n, D = sp->tab->D, P = ld_P;

  double *y     = ld_buf + (size_t) thread_i * (4 * (size_t) n + 2 * (size_t) P);
  double *buf   = y + n;          // 2 n (the proportions, for winsorizing)
  double *qty   = buf + 2 * (size_t) n;
  double *coef  = qty + n;
  double *se    = coef + P;

  for (int f = thread_i; f < D; f += n_threads) {

    ld_column(sp, f, y, buf, NULL);

    mi_sum_t m = { 0, 0 };
    for (int s = 0; s < n; s++) { y[s] = log2(y[s]) - ld_center[s]; mi_sum_add(&m, y[s]); }
    ld_mean[f] = mi_sum_div(m, n);

    if (ld_lmm) {
      double *lm  = ld_lmem + (size_t) thread_i * ld_lmem_sz;
      double *vc  = lm + lmm_doubles(n, P, ld_lmm->J);
      double *df  = vc + (size_t) P * P;
      double sigma, dev;
      ld_theta[f] = lmm_fit(ld_lmm, y, -1, lm, coef, vc, df, &sigma, &dev);
      for (int j = 0; j < P; j++) {
        ld_coef[f + (size_t) D * j] = coef[j];
        ld_se[f + (size_t) D * j]   = sqrt(vc[j + (size_t) P * j]);
        ld_df[f + (size_t) D * j]   = df[j];
        for (int l = 0; l < P; l++)
          ld_vcov[f + (size_t) D * (j + (size_t) P * l)] = vc[j + (size_t) P * l];
      }
      ld_rss[f] = sigma;
      continue;
    }

    double rss;
    flm_fit(ld_full, y, qty, coef, &rss);
    flm_se(ld_full, y, qty, rss, 0, se, NULL);

    for (int j = 0; j < P; j++) {
      ld_coef[f + (size_t) D * j] = coef[j];
      ld_se[f + (size_t) D * j]   = se[j];
    }
    ld_rss[f] = rss;
  }

  return NULL;
}


// Fills coef, se (D x P), rss and mean (D: each feature's mean centred log2
// value) of a table by feature, for the design X (n x P); depth, depth_w:
// linda_prep()'s. With `groups` (1-based group codes, or NULL), each feature
// gets a random-intercept model (feature_lmm.c) instead, which also fills df
// (D x P, Satterthwaite's), theta (D) and vcov (D x P x P); rss is then the
// residual standard deviation. Returns the rank of the design.
int linda_fit(
    const da_table_t *tab, int is_count, double pct, const double *depth,
    const double *depth_w, int zmode, double pc, const double *X, int P,
    double tol, const int *groups, int n_thr, double *coef, double *se,
    double *rss, double *mean, double *df, double *theta, double *vcov ) {

  int n = tab->n, D = tab->D;

  ld_spec_t sp = {
    tab, is_count, pct > 0, 1.0 - pct, depth, depth_w, zmode, pc };

  // The design's QR, on this thread.
  size_t  msz   = flm_doubles(n, P, 0);
  double *fmem  = (double *) mi_alloc(msz, sizeof(double));
  int    *fimem = (int *)    mi_alloc((size_t) P + 1, sizeof(int));
  flm_t   full;
  flm_init(&full, fmem, fimem, n, P, 0);
  flm_decompose(&full, X, n, NULL, n, P, tol);

  int mixed = groups != NULL;

  lmm_design_t lmm;
  ld_lmm = NULL;
  if (mixed) {
    int *grp = (int *) mi_alloc((size_t) n + 1, sizeof(int));
    int J = 0;
    for (int i = 0; i < n; i++) { grp[i] = groups[i] - 1; if (grp[i] + 1 > J) J = grp[i] + 1; }
    lmm_design_init(&lmm, X, grp, n, P, J);
    ld_lmm = &lmm;
    ld_df    = df;
    ld_theta = theta;
    ld_vcov  = vcov;
  }

  int nb = (D + LD_BLOCK - 1) / LD_BLOCK;
  int nt  = threads_for(n_thr, (double) D * n * (P + 8), 1e6);
  int nt1 = nt > nb ? nb : nt;
  // A mixed model's fit iterates: worth threads for smaller tables.
  if (mixed) nt = threads_for(n_thr, (double) D * (n * P + ld_lmm->J * P * P) * 60, 1e6);
  if (nt < nt1) nt = nt1;

  size_t per = 4 * (size_t) n + 2 * (size_t) P;
  ld_sp     = &sp;
  ld_P      = P;
  ld_full   = &full;
  ld_buf    = (double *) mi_alloc((size_t) nt * per, sizeof(double));
  ld_part   = (double *) mi_alloc((size_t) nb * n, sizeof(double));

  // Pass 1: the per-sample means of the log2 values.
  run_parallel(ld_sum_worker, nt1, nb < 100 ? 100 : nb);

  double *center = (double *) mi_alloc((size_t) n + 1, sizeof(double));
  for (int s = 0; s < n; s++) {
    mi_sum_t t = { 0, 0 };
    for (int b = 0; b < nb; b++) mi_sum_add(&t, ld_part[(size_t) b * n + s]);
    center[s] = mi_sum_div(t, D);
  }

  // Pass 2: the fits.
  ld_center = center;
  ld_coef   = coef;
  ld_se     = se;
  ld_rss    = rss;
  ld_mean   = mean;

  if (mixed) {
    ld_lmem_sz = lmm_doubles(n, P, ld_lmm->J) + (size_t) P * P + P;
    ld_lmem    = (double *) mi_alloc((size_t) nt * ld_lmem_sz, sizeof(double));
  }

  run_parallel(ld_fit_worker, nt, D < 100 ? 100 : D);

  return full.rank;
}



//======================================================
// The mode of each column of B (D x P) by the mean shift
// algorithm with a Gaussian kernel: from start[j], with
// bandwidth hs[j], x <- sum w b / sum w, w = exp(-((x -
// b) / h)^2 / 2), until a step is smaller than
// tol |x| (then the point before it is the mode) or
// max_i steps. NaN coefficients are left out.
// Fills mode and n_iters (P).
//======================================================
void linda_mode(
    const double *B, int D, int P, const double *start, const double *hs,
    double tol, int max_i, double *mode, int *n_iters ) {

  for (int j = 0; j < P; j++) {
    const double *b = B + (size_t) D * j;
    double x = start[j], h = hs[j];
    int it = 0;
    if (mi_isnan(x) || !(h > 0)) { mode[j] = NAN; n_iters[j] = 0; continue; }
    for (it = 1; it <= max_i; it++) {
      mi_sum_t sw = { 0, 0 }, swb = { 0, 0 };
      for (int k = 0; k < D; k++) {
        if (mi_isnan(b[k])) continue;
        double z = (x - b[k]) / h;
        double w = exp(-0.5 * z * z);
        mi_sum_add(&sw, w);
        double wb = w * b[k];
        mi_sum_add(&swb, wb);
      }
      double xn = mi_sum_div(swb, mi_sum_get(sw));
      if (fabs(xn - x) < tol * fabs(x)) break;
      x = xn;
    }
    mode[j]    = x;
    n_iters[j] = it > max_i ? max_i : it;
  }
}


//======================================================
// What stands before the fits and after them, moved here
// from mieco's own R code (MIT, the owner's).
//======================================================
double linda_shorth (double *x, int m) {
  int      k = (m + 1) / 2 - 1, count = 0;
  double   least = INFINITY, at = 0;
  mi_sum_t t = { 0, 0 };
  sort_values(x, m);
  for (int i = 0; i + k < m; i++) {
    double w = x[i + k] - x[i];
    if (w < least) { least = w; at = 0; count = 0; }
    if (w == least) { at += i + 1; count++; }
  }
  int from = (int) floor(at / count) - 1;
  for (int i = from; i <= from + k; i++) mi_sum_add(&t, x[i]);
  return mi_sum_div(t, k + 1);
}

double linda_lm_least_p (const double *X, const double *y, int n, int p) {
  la_qr_t  q;
  int      at;
  double  *coef = (double *) mi_alloc((size_t) p, sizeof(double)), *res = (double *) mi_alloc((size_t) n, sizeof(double));
  double  *eff = (double *) mi_alloc((size_t) n, sizeof(double)), best = INFINITY;
  la_qr_new(&q, X, n, p, 1e-7);
  int      r = q.rank, df = n - r;
  double  *V = (double *) mi_alloc((size_t) r * (size_t) r + 1, sizeof(double));
  mi_sum_t rss = { 0, 0 };
  la_lm_fit(&q, y, MI_NA_REAL, coef, eff, res, NULL);
  if (df <= 0 || r < 1) return best;  // # nocov: linda() needs more samples than design columns
  for (int i = 0; i < n; i++) mi_sum_add(&rss, res[i] * res[i]);
  la_chol2inv(q.qr, n, r, V, &at);
  double s2 = mi_sum_get(rss) / df;
  for (int j = 0; j < r; j++) if (q.pivot[j]) {
    double t = coef[q.pivot[j]] / sqrt(V[j + (size_t) j * (size_t) r] * s2), pv = 2 * mi_pt(-fabs(t), df, 1, 0);
    if (pv < best) best = pv;
  }
  return best;
}

void linda_modes (const double *B, int D, int K, double *mode) {
  double *start = (double *) mi_alloc((size_t) K + 1, sizeof(double)), *h = (double *) mi_alloc((size_t) K + 1, sizeof(double));
  double *x = (double *) mi_alloc((size_t) D + 1, sizeof(double)), *work = (double *) mi_alloc((size_t) D + 1, sizeof(double));
  int    *iters = (int *) mi_alloc((size_t) K + 1, sizeof(int));
  for (int j = 0; j < K; j++) {
    int m = 0;
    for (int f = 0; f < D; f++) if (!mi_isnan(B[(size_t) j * (size_t) D + (size_t) f])) x[m++] = B[(size_t) j * (size_t) D + (size_t) f];
    start[j] = h[j] = NAN;
    if (m < 2) continue;
    h[j]     = mi_bw_nrd0(x, m, work);
    start[j] = linda_shorth(x, m);
  }
  linda_mode(B, D, K, start, h, sqrt(DBL_EPSILON), 1000, mode, iters);
}
