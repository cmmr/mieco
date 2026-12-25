// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// limma() and limma_voom(): limma's per-feature linear models (lmFit()),
// and voom's precision weights (Law et al. 2014). The empirical Bayes
// step is in ebayes.c, called from R.
//
// Clean room: written from Law, Chen, Shi & Smyth (2014, "voom: precision
// weights unlock linear model analysis tools for RNA-seq read counts",
// Genome Biology 15:R29), limma's documentation (voom.Rd, lmFit.Rd,
// chooseLowessSpan.Rd) and edgeR's (filterByExpr.Rd, normLibSizes.Rd);
// limma and edgeR (GPL) were run for their outputs only, never read. The
// rules settled from limma 4.0.0's and edgeR 5.0.0's outputs are in
// plans/edger.md ("Decisions made while implementing (item 87)"):
//
//   filterByExpr(): a feature is kept when its count x makes x 1e6 / N_s
//     >= 10 / median(N) 1e6 in at least k samples (N: the samples' totals,
//     k: the smallest inverse leverage of the design, or 10 + 0.7 (k - 10)
//     up to 40 when that is above 10), within 1e-14, and its total is at
//     least 15.
//   voom: log2 CPM y = log2((x + 0.5) / (L + 1) 1e6) with the effective
//     library sizes L of the kept features; per feature the least squares
//     fit; a lowess() curve of sqrt(sigma) on the average log count
//     (mean(y) + mean(log2(L + 1)) - log2(1e6)), leaving out features with
//     no counts; each observation's weight 1 / f(log2(2^fitted 1e-6 (L +
//     1)))^4, with f the curve interpolated linearly (constant beyond its
//     ends); then each feature's weighted least squares fit.
//
// Every per-feature step runs in worker threads, each feature on its own,
// so results are identical for any number of threads; the curve is fitted
// once, on the main thread.

#include "limma.h"


//======================================================
// The per-feature fits' shared state.
//======================================================
typedef struct {
  const da_table_t *tab;     // values by feature
  const double     *X;       // n x P design
  int               P;
  const flm_t      *full;    // the design's QR
  int               voom;    // 0: limma() (values as they are); 1: log2 CPM
  const double     *L;       // voom: effective library sizes
  // Pass 2 (voom weights):
  int               pass;
  const double     *coef1;   // D x P: the unweighted coefficients
  const double     *lx, *ly; // the curve's points (m of them)
  int               lm;
  // Scratch, per thread:
  double           *mem;
  int              *imem;
  size_t            mem_sz;
  double           *buf;
  // Results:
  double *coef, *sdu, *sigma, *df, *amean;
  double *w;                 // voom: G x n weights, or NULL (for the tests)
} lim_t;

static lim_t LIM;

#define LIM_BUF(n, P) (6 * (size_t) (n) + (size_t) (n) * (P) + 3 * (size_t) (P))


// voom's log2 CPM of feature f, as limma computes it.
static void lim_column (const lim_t *s, int f, double *y) {
  da_table_column(s->tab, f, y);
  if (!s->voom) return;
  int n = s->tab->n;
  for (int i = 0; i < n; i++) y[i] = log2((y[i] + 0.5) / (s->L[i] + 1) * 1e6);
}


// The curve at v: linear interpolation of (lx, ly), constant beyond the
// ends (R's approx(rule = 2)).
static double lim_curve (const lim_t *s, double v) {
  const double *x = s->lx, *y = s->ly;
  int m = s->lm;
  if (v <= x[0])     return y[0];
  if (v >= x[m - 1]) return y[m - 1];
  int i = 0, j = m - 1;
  while (i < j - 1) {
    int ij = (i + j) / 2;
    if (v < x[ij]) j = ij; else i = ij;
  }
  if (v == x[j]) return y[j];
  if (v == x[i]) return y[i];
  return y[i] + (y[j] - y[i]) * ((v - x[i]) / (x[j] - x[i]));
}


// The unscaled standard deviations (p) of a QR's coefficients:
// sqrt(diag((R'R)^-1)), NaN where aliased.
static void lim_unscaled (const flm_t *q, double *sdu) {
  int p = q->p, rank = q->rank;
  for (int j = 0; j < p; j++) sdu[j] = NAN;
  for (int k = 0; k < rank; k++) {
    long double s = 0;
    for (int m = k; m < rank; m++) { double v = q->rinv[k + (size_t) p * m]; s += (long double) v * v; }
    sdu[q->pivot[k]] = sqrt((double) s);
  }
}


static void *lim_worker (void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  const lim_t *s = &LIM;

  int n = s->tab->n, D = s->tab->D, P = s->P;

  double *y    = s->buf + (size_t) thread_i * LIM_BUF(n, P);
  double *yo   = y   + n;
  double *qty  = yo  + n;
  double *w    = qty + n;
  double *tmp  = w   + n;
  double *Xw   = tmp + 2 * (size_t) n;
  double *coef = Xw  + (size_t) n * P;
  double *sdu  = coef + P;
  int    *imem = s->imem + (size_t) thread_i * ((size_t) P + n);
  int    *rows = imem + P;

  flm_t mq;
  flm_init(&mq, s->mem + (size_t) thread_i * s->mem_sz, imem, n, P, 0);

  for (int f = thread_i; f < D; f += n_threads) {

    lim_column(s, f, y);

    double rss = NAN, dof = NAN;
    const flm_t *q = NULL;
    int n_obs = 0;

    if (s->pass == 1) {

      for (int i = 0; i < n; i++) if (!mi_isnan(y[i])) { rows[n_obs] = i; yo[n_obs++] = y[i]; }

      // rowMeans(y, na.rm = TRUE): a long double sum.
      long double a = 0;
      for (int i = 0; i < n_obs; i++) a += yo[i];
      s->amean[f] = n_obs ? (double) (a / n_obs) : NAN;

      if (n_obs == n)    q = s->full;
      else if (n_obs > 0) { flm_decompose(&mq, s->X, n, rows, n_obs, P, 1e-7); q = &mq; }
    }

    else {

      // voom's weights, from the unweighted fit, then the weighted fit.
      for (int i = 0; i < n; i++) {
        long double fv = 0;
        for (int j = 0; j < P; j++) {
          double c = s->coef1[f + (size_t) D * j];
          if (!mi_isnan(c)) fv += (long double) c * s->X[i + (size_t) n * j];
        }
        double lc = log2(exp2((double) fv) * 1e-6 * (s->L[i] + 1));
        double sd = lim_curve(s, lc);
        double wi = 1 / (sd * sd * sd * sd);
        double rw = sqrt(wi);
        for (int j = 0; j < P; j++) Xw[i + (size_t) n * j] = s->X[i + (size_t) n * j] * rw;
        yo[i] = y[i] * rw;
        w[i]  = wi;
      }
      if (s->w) for (int i = 0; i < n; i++) s->w[f + (size_t) D * i] = w[i];
      n_obs = n;
      flm_decompose(&mq, Xw, n, NULL, n, P, 1e-7);
      q = &mq;
    }

    if (q) {
      flm_t qq = *q;
      qq.work  = mq.work;
      flm_fit(&qq, yo, qty, coef, &rss);
      lim_unscaled(&qq, sdu);
      dof = n_obs - qq.rank;
    }
    else {
      for (int j = 0; j < P; j++) coef[j] = sdu[j] = NAN;
    }

    for (int j = 0; j < P; j++) {
      s->coef[f + (size_t) D * j] = coef[j];
      s->sdu[f + (size_t) D * j]  = sdu[j];
    }
    s->df[f]    = dof;
    s->sigma[f] = dof > 0 ? sqrt(rss / dof) : NAN;
  }

  return NULL;
}


// Runs a pass of lim_worker() over every feature.
static void lim_run (lim_t *s, int n_thr, int pass) {
  int n = s->tab->n, D = s->tab->D, P = s->P;
  s->pass = pass;
  int nt  = threads_for(n_thr, (double) D * n * (P + 2) * (pass == 2 ? P + 8 : 4), 1e6);
  if (s->mem == NULL) {
    // Workspace for as many threads as asked for, once.
    s->mem_sz = flm_doubles(n, P, 0);
    s->mem    = (double *) mi_alloc((size_t) n_thr * s->mem_sz, sizeof(double));
    s->imem   = (int *)    mi_alloc((size_t) n_thr * ((size_t) P + n), sizeof(int));
    s->buf    = (double *) mi_alloc((size_t) n_thr * LIM_BUF(n, P), sizeof(double));
  }
  run_parallel(lim_worker, nt, D < 100 ? 100 : D);
}


// The design's QR, and where the results go.
static void lim_setup (
    lim_t *s, const da_table_t *tab, const double *X, int P, flm_t *full,
    int want_h, double *coef, double *sdu, double *sigma, double *df,
    double *amean ) {

  int n = tab->n;

  double *fmem  = (double *) mi_alloc(flm_doubles(n, P, want_h), sizeof(double));
  int    *fimem = (int *)    mi_alloc((size_t) P + 1, sizeof(int));
  flm_init(full, fmem, fimem, n, P, want_h);
  flm_decompose(full, X, n, NULL, n, P, 1e-7);

  memset(s, 0, sizeof(lim_t));
  s->tab  = tab;
  s->X    = X;
  s->P    = P;
  s->full = full;
  s->coef  = coef;
  s->sdu   = sdu;
  s->sigma = sigma;
  s->df    = df;
  s->amean = amean;
}



//======================================================
// limma(): lmFit() of the normalized table, by feature.
// Fills coef, sdu (D x P: the coefficients and their
// unscaled standard deviations), sigma, df and amean (D);
// returns the design's rank.
//======================================================
int limma_fit(
    const da_table_t *tab, const double *X, int P, int n_thr, double *coef,
    double *sdu, double *sigma, double *df, double *amean ) {

  flm_t full;
  lim_t *s = &LIM;
  lim_setup(s, tab, X, P, &full, 0, coef, sdu, sigma, df, amean);
  lim_run(s, n_thr, 1);
  return full.rank;
}



//======================================================
// voom.
//======================================================
typedef struct { double x; int i; } lim_pair_t;

static int cmp_pair (const void *a, const void *b) {
  const lim_pair_t *p = a, *q = b;
  if (p->x < q->x) return -1;
  if (p->x > q->x) return  1;
  return (p->i > q->i) - (p->i < q->i);
}

static int cmp_double (const void *a, const void *b) {
  double x = *(const double *) a, y = *(const double *) b;
  return (x > y) - (x < y);
}


//======================================================
// filterByExpr() (filter = 1), the kept features' table
// by feature, and their effective library sizes (norm:
// a size-factor code, or NORM_NONE): shared by
// limma_voom() and edger(). Fills pp (mi_alloc memory,
// so em may be freed after the call). Xd: the n x P
// design (its leverages set filterByExpr()'s sample
// count).
//======================================================
void lim_prepare_table (
    const ecomatrix_t *em, int norm, const double *Xd, int P, int filter,
    int n_thr, lim_prep_t *pp ) {

  int n = em->n_samples, D = em->n_otus, nnz = em->nnz;
  const int    *pos = em->pos_vec;
  const int    *otu = em->otu_vec;
  const double *val = em->val_vec;



  //--------------------------------------------------------
  // filterByExpr(), on the samples' totals.
  //--------------------------------------------------------
  int *keep = (int *) mi_alloc((size_t) D + 1, sizeof(int));
  double *N = (double *) mi_alloc((size_t) n + 1, sizeof(double));
  for (int s = 0; s < n; s++) {
    long double t = 0;
    for (int e = pos[s]; e < pos[s + 1]; e++) t += val[e];
    N[s] = (double) t;
  }

  if (filter) {

    double *srt = (double *) mi_alloc((size_t) n, sizeof(double));
    memcpy(srt, N, (size_t) n * sizeof(double));
    qsort(srt, (size_t) n, sizeof(double), cmp_double);
    double med = (n % 2) ? srt[n / 2] : (double) (((long double) srt[n / 2 - 1] + srt[n / 2]) / 2);
    double cut = 10 / med * 1e6;

    // The smallest inverse leverage of the design.
    flm_t hq;
    double *hmem  = (double *) mi_alloc(flm_doubles(n, P, 1), sizeof(double));
    int    *himem = (int *)    mi_alloc((size_t) P + 1, sizeof(int));
    flm_init(&hq, hmem, himem, n, P, 1);
    flm_decompose(&hq, Xd, n, NULL, n, P, 1e-7);
    double hmax = 0;
    for (int i = 0; i < n; i++) if (hq.h[i] > hmax) hmax = hq.h[i];
    double k = 1 / hmax;
    if (k > 10) { k = 10 + (k - 10) * 0.7; if (k > 40) k = 40; }

    int         *cnt = (int *) mi_alloc((size_t) D + 1, sizeof(int));
    long double *tot = alloc_ldouble((size_t) D + 1);
    for (int f = 0; f < D; f++) { cnt[f] = 0; tot[f] = 0; }
    for (int s = 0; s < n; s++)
      for (int e = pos[s]; e < pos[s + 1]; e++) {
        if (val[e] * 1e6 / N[s] >= cut) cnt[otu[e]]++;
        tot[otu[e]] += val[e];
      }
    // A zero count passes when the cutoff is 0 or below (not reached:
    // the median total is positive), so only stored values count.
    for (int f = 0; f < D; f++)
      keep[f] = cnt[f] >= k - 1e-14 && (double) tot[f] >= 15 - 1e-14;
  }
  else {
    for (int f = 0; f < D; f++) keep[f] = 1;
  }

  // The kept features, renumbered 0 .. G - 1.
  int *newid = (int *) mi_alloc((size_t) D + 1, sizeof(int));
  int  G = 0;
  for (int f = 0; f < D; f++) newid[f] = keep[f] ? G++ : -1;
  if (G == 0) {
    free_all();
    mi_input_error("counts", NULL, "No feature passed the filter (filter = TRUE): every feature has too few counts.");
  }


  //--------------------------------------------------------
  // The kept table, by sample, and its library sizes.
  //--------------------------------------------------------
  int    *kpos = (int *)    mi_alloc((size_t) n + 1, sizeof(int));
  int    *kotu = (int *)    mi_alloc((size_t) nnz + 1, sizeof(int));
  double *kval = (double *) mi_alloc((size_t) nnz + 1, sizeof(double));
  int knnz = 0;
  for (int s = 0; s < n; s++) {
    kpos[s] = knnz;
    for (int e = pos[s]; e < pos[s + 1]; e++)
      if (keep[otu[e]]) { kotu[knnz] = newid[otu[e]]; kval[knnz] = val[e]; knnz++; }
  }
  kpos[n] = knnz;

  ecomatrix_t ke;
  memcpy(&ke, em, sizeof(ecomatrix_t));
  ke.n_otus  = G;
  ke.nnz     = knnz;
  ke.pos_vec = kpos;
  ke.otu_vec = kotu;
  ke.val_vec = kval;
  ke.clr_vec = NULL;

  double *Nk = (double *) mi_alloc((size_t) n + 1, sizeof(double));
  for (int s = 0; s < n; s++) {
    long double t = 0;
    for (int e = kpos[s]; e < kpos[s + 1]; e++) t += kval[e];
    Nk[s] = (double) t;
    if (!(Nk[s] > 0)) {
      free_all();
      mi_input_error("counts", NULL, "Sample %d has no counts%s; remove it.", s + 1,
            filter ? " in the features that pass the filter" : "");
    }
  }

  double *L  = (double *) mi_alloc((size_t) n + 1, sizeof(double));
  double *nf = (double *) mi_alloc((size_t) n + 1, sizeof(double));

  if (norm == NORM_NONE) {
    for (int s = 0; s < n; s++) { nf[s] = 1; L[s] = Nk[s]; }
  }
  else {
    double   *sf = (double *) mi_alloc((size_t) n + 1, sizeof(double));
    sf_info_t info;
    memset(&info, 0, sizeof(info));
    info.norm_factors = (double *) mi_alloc((size_t) n + 1, sizeof(double));
    info.lib_size     = (double *) mi_alloc((size_t) n + 1, sizeof(double));
    sf_compute(&ke, norm, n_thr, NULL, sf, &info);
    if (norm == NORM_TMM) {
      for (int s = 0; s < n; s++) { nf[s] = info.norm_factors[s]; L[s] = info.lib_size[s] * nf[s]; }
    }
    else {
      // edgeR's convention: factors sf / N, scaled to a geometric mean of 1.
      long double lg = 0;
      for (int s = 0; s < n; s++) { nf[s] = sf[s] / Nk[s]; lg += log(nf[s]); }
      double gm = exp((double) (lg / n));
      for (int s = 0; s < n; s++) { nf[s] /= gm; L[s] = Nk[s] * nf[s]; }
    }
  }


  //--------------------------------------------------------
  // The kept table by feature.
  //--------------------------------------------------------
  da_table_t tab;
  tab.n    = n;
  tab.D    = G;
  tab.fpos = (int *)    mi_alloc((size_t) G + 1,    sizeof(int));
  tab.fsam = (int *)    mi_alloc((size_t) knnz + 1, sizeof(int));
  tab.fval = (double *) mi_alloc((size_t) knnz + 1, sizeof(double));
  tab.z0   = (double *) mi_alloc((size_t) n + 1,    sizeof(double));
  memset(tab.fpos, 0, ((size_t) G + 1) * sizeof(int));
  for (int e = 0; e < knnz; e++) tab.fpos[kotu[e] + 1]++;
  for (int f = 0; f < G; f++)    tab.fpos[f + 1] += tab.fpos[f];
  int *fill = (int *) mi_alloc((size_t) G + 1, sizeof(int));
  memcpy(fill, tab.fpos, ((size_t) G + 1) * sizeof(int));
  for (int s = 0; s < n; s++)
    for (int e = kpos[s]; e < kpos[s + 1]; e++) {
      int d = fill[kotu[e]]++;
      tab.fsam[d] = s;
      tab.fval[d] = kval[e];
    }
  for (int s = 0; s < n; s++) tab.z0[s] = 0;

  pp->n = n; pp->D = D; pp->G = G;
  pp->keep = keep; pp->N = N; pp->Nk = Nk;
  pp->L = L; pp->nf = nf;
  pp->tab = tab;
}



//======================================================
// limma_voom(): voom's weights, and the weighted fits, of
// the features kept by lim_prepare_table() (G of them).
// span: NaN for chooseLowessSpan(G, 50, 0.3, 1/3). Fills
// limma_fit()'s results for the kept features, w (G x n:
// the weights; or NULL) and cv, the curve; returns the
// design's rank.
//======================================================
int limma_voom_fit(
    const lim_prep_t *pp, const double *X, int P, double span, int n_thr,
    double *coef, double *sdu, double *sigma, double *df, double *amean,
    double *w, voom_curve_t *cv ) {

  int n = pp->n, G = pp->G;
  da_table_t    tab = pp->tab;
  const double *L   = pp->L;


  //--------------------------------------------------------
  // Pass 1: the unweighted fits of log2 CPM.
  //--------------------------------------------------------
  flm_t  full;
  lim_t *st = &LIM;
  lim_setup(st, &tab, X, P, &full, 0, coef, sdu, sigma, df, amean);
  st->voom = 1;
  st->L    = L;
  lim_run(st, n_thr, 1);


  //--------------------------------------------------------
  // The mean-variance curve.
  //--------------------------------------------------------
  // mean(log2(L + 1)), as R's mean(): a long double sum, refined.
  long double ml = 0;
  for (int s = 0; s < n; s++) ml += log2(L[s] + 1);
  ml /= n;
  long double mr = 0;
  for (int s = 0; s < n; s++) mr += log2(L[s] + 1) - ml;
  double mlog = (double) (ml + mr / n);

  if (mi_isnan(span)) span = G <= 50 ? 1 : 0.3 + 0.7 * pow(50.0 / G, 1.0 / 3);

  lim_pair_t *pr = (lim_pair_t *) mi_alloc((size_t) G + 1, sizeof(lim_pair_t));
  double     *sy = (double *)     mi_alloc((size_t) G + 1, sizeof(double));
  int m = 0;
  for (int f = 0; f < G; f++) {
    if (tab.fpos[f + 1] == tab.fpos[f]) continue;   // no counts
    pr[m].x = (st->amean[f] + mlog) - log2(1e6);
    pr[m].i = f;
    sy[f]   = sqrt(st->sigma[f]);
    m++;
  }

  cv->span = span;
  cv->m    = m;
  cv->x    = (double *) mi_alloc((size_t) m + 1, sizeof(double));
  cv->y    = (double *) mi_alloc((size_t) m + 1, sizeof(double));
  cv->i    = (int *)    mi_alloc((size_t) m + 1, sizeof(int));
  for (int k = 0; k < m; k++) {
    cv->x[k] = pr[k].x; cv->y[k] = sy[pr[k].i]; cv->i[k] = pr[k].i + 1;
  }

  if (m < 1) mi_error("Every feature has zero counts.");  // # nocov: filtered or refused
  for (int k = 0; k < m; k++)
    if (!mi_isfinite(sy[pr[k].i]))  // # nocov: R checks n > ncol(X)
      mi_error("voom needs residual degrees of freedom: more samples than design columns.");  // # nocov

  qsort(pr, (size_t) m, sizeof(lim_pair_t), cmp_pair);
  double *lx = (double *) mi_alloc((size_t) m, sizeof(double));
  double *ly = (double *) mi_alloc((size_t) m, sizeof(double));
  double *yy = (double *) mi_alloc((size_t) m, sizeof(double));
  for (int k = 0; k < m; k++) { lx[k] = pr[k].x; yy[k] = sy[pr[k].i]; }

  double *rw   = (double *) mi_alloc((size_t) m, sizeof(double));
  double *res  = (double *) mi_alloc((size_t) m, sizeof(double));
  double *work = (double *) mi_alloc(2 * (size_t) m, sizeof(double));
  lowess(lx, yy, m, span, 3, 0.01 * (lx[m - 1] - lx[0]), ly, rw, res, work);

  cv->line_x = lx;
  cv->line_y = ly;

  // approxfun(ties = mean): tied x collapse to their mean y.
  double *ux = (double *) mi_alloc((size_t) m, sizeof(double));
  double *uy = (double *) mi_alloc((size_t) m, sizeof(double));
  int um = 0;
  for (int k = 0; k < m; ) {
    int j = k;
    long double s = 0;
    while (j < m && lx[j] == lx[k]) s += ly[j++];
    ux[um] = lx[k];
    uy[um] = (j - k == 1) ? ly[k] : (double) (s / (j - k));
    um++;
    k = j;
  }


  //--------------------------------------------------------
  // Pass 2: the weighted fits.
  //--------------------------------------------------------
  double *coef1 = (double *) mi_alloc((size_t) G * P + 1, sizeof(double));
  memcpy(coef1, st->coef, (size_t) G * P * sizeof(double));
  st->coef1 = coef1;
  st->lx    = ux;
  st->ly    = uy;
  st->lm    = um;
  st->w     = w;
  lim_run(st, n_thr, 2);

  return full.rank;
}
