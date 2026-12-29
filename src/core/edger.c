// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// edger(): edgeR's quasi-likelihood (QL) pipeline as edgeR v4 runs it
// (glmQLFit(legacy = FALSE) + glmQLFTest()), up to the empirical Bayes
// step, which R runs (ebayes.c's fitFDistUnequalDF1()).
//
// Clean room: written from Chen, Chen, Lun, Baldoni & Smyth (2025, "edgeR
// v4", NAR 53:gkaf018), Lund et al. (2012), Lun, Chen & Smyth (2016) and
// edgeR's documentation (glmQLFit.Rd, glmQLFTest.Rd, filterByExpr.Rd,
// normLibSizes.Rd, aveLogCPM.Rd, chooseLowessSpan.Rd); edgeR (GPL) was run
// for its outputs only, never read. The rules settled from edgeR 5.0.0's
// outputs (plans/edger.md, item 93):
//
//   1. filterByExpr() and TMM, as limma_voom() (limma.c's lim_prepare_table()).
//   2. AveLogCPM: aveLogCPM(prior.count = 2) at dispersion 0.05 (or the
//      given dispersion), on the effective library sizes.
//   3. The NB dispersion phi: the common dispersion (Cox-Reid APL) of the
//      top ceiling(s G) features by AveLogCPM (at most 10,000; ties in
//      input order) with at least 5 counts, s = chooseLowessSpan(G sqrt(n
//      - p), 20, 0.02); phi = t^4, t maximizing the summed APL in [0,
//      4^(1/4)] (optimize(), tol 1e-5).
//   4. The average QL dispersion a: from the fits at phi, twice a <- max(1,
//      q^4), q the 0.9 quantile (type 7) of lowess(AveLogCPM, s2^(1/4), f =
//      1/2) (R's lowess(), iter 3), s2 each feature's adjusted QL
//      dispersion at a (step 5, with the means of the fits at phi and the
//      leverages of their weights at phi / a), starting from a = 1.
//   5. The GLMs refitted at phi / a; each unit deviance d (at phi / a) is
//      treated as s chi^2_k with E, V the exact mean and variance of the
//      unit deviance of NB(mu / a, phi): adjusted deviance d 2E / V,
//      adjusted df (1 - h) 2E^2 / V (h the leverage; 0 and 0 where mu =
//      0). s2 = their sums' ratio. (edgeR approximates E and V by
//      Chebyshev polynomials, statmod's expectedDeviance(); mieco sums
//      the distribution, so they differ by up to about 1e-4 relative, more
//      for tiny means with large dispersions.)
//   6. glmQLFTest(): the reduced models refitted at phi / a; LR = the
//      deviances' difference (unadjusted, at phi / a); F = max(LR, 0) / q
//      / s2_post on min(df_prior + df_g, G (n - p)) df (in R).
//   7. log fold changes: the fit at phi / a with prior counts 0.125 L_i /
//      mean(L) added and library sizes L_i + 2 of them (predFC()); logCPM
//      in the table: the AveLogCPM of step 2.
//
// Every per-feature step runs in worker threads, each feature on its own,
// and cross-feature reductions (the APL sum, the lowess, the quantile) run
// in a fixed order, so results are identical for any number of threads.

#include "edger.h"
#include "stats.h"


//======================================================
// The per-feature passes' shared state.
//======================================================
typedef struct {
  const da_table_t   *tab;
  const egl_design_t *des;
  int                 K;            // tests
  const egl_design_t *red;          // K reduced designs
  const double       *off;          // n: log effective library sizes
  const double       *L;            // n
  int                 pass;         // see ed_worker()
  double              phi;          // the NB dispersion
  double              a;            // the average QL dispersion
  double              disp_ave;     // aveLogCPM's dispersion
  const egl_mtab_t   *tab_m;        // moments in mu / a
  double             *work;         // per thread
  size_t              wsz;
  // Results (G):
  double *ave, *mumin, *mumax, *s2, *df, *dev, *coef, *lr;
  double *mu_phi;                         // n x G: the fits at phi, or NULL
  double *unit_d, *unit_k, *lev, *fit;   // details: G x n, or NULL
} ed_t;

static ed_t ED;

// The likelihood ratio of the fits mu and mu0.
static double ed_gain (const double *y, const double *mu, const double *mu0, int n, double phi) {
  mi_sum_t t = { 0, 0 };
  for (int i = 0; i < n; i++) mi_sum_add(&t, egl_dev_gain(y[i], mu[i], mu0[i], phi));
  return mi_sum_get(t);
}

#define ED_PASS_AVE    0   // aveLogCPM
#define ED_PASS_RANGE  1   // fit at phi: the range of mu (and the fits kept)
#define ED_PASS_S2     2   // the fits at phi, s2 at a (for the average)
#define ED_PASS_FINAL  3   // fit at phi / a: s2, df, deviance, LR, coefficients


static void *ed_worker (void *arg) {

  int ti = ((worker_t *) arg)->i, nt = ((worker_t *) arg)->n;
  const ed_t *s = &ED;
  int n = s->tab->n, G = s->tab->D, p = s->des->p;

  double *w    = s->work + (size_t) ti * s->wsz;
  double *y    = w;
  double *mu   = y   + n;
  double *h    = mu  + n;
  double *yp   = h   + n;
  double *op   = yp  + n;
  double *beta = op  + n;
  double *gw   = beta + p + 1;

  double pw = s->phi / s->a;

  for (int g = ti; g < G; g += nt) {

    da_table_column(s->tab, g, y);

    if (s->pass == ED_PASS_AVE) {
      s->ave[g] = egl_ave_log_cpm(y, n, s->L, 2, s->disp_ave);
      continue;
    }

    if (s->pass == ED_PASS_S2 && s->mu_phi)
      memcpy(mu, s->mu_phi + (size_t) n * g, (size_t) n * sizeof(double));
    else
      egl_fit(s->des, y, s->off, s->pass == ED_PASS_FINAL ? pw : s->phi, NULL, mu, gw);

    if (s->pass == ED_PASS_RANGE) {
      double lo = INFINITY, hi = 0;
      for (int i = 0; i < n; i++) if (mu[i] > 0) { if (mu[i] < lo) lo = mu[i]; if (mu[i] > hi) hi = mu[i]; }
      s->mumin[g] = lo; s->mumax[g] = hi;
      if (s->mu_phi) memcpy(s->mu_phi + (size_t) n * g, mu, (size_t) n * sizeof(double));
      continue;
    }

    // The adjusted unit deviances and df, at a.
    egl_leverage(s->des, mu, pw, h, gw);           // W at phi / a, either pass
    mi_sum_t sd = { 0, 0 }, sk = { 0, 0 }, dv = { 0, 0 };
    double   tot = 0;
    for (int i = 0; i < n; i++) tot += y[i];
    for (int i = 0; i < n; i++) {
      double ud = egl_unit_dev(y[i], mu[i], pw), ad = 0, ak = 0;
      mi_sum_add(&dv, ud);
      if (mu[i] > 0) {
        double E, V;
        egl_mtab_get(s->tab_m, mu[i] / s->a, &E, &V);
        ad = ud * 2 * E / V;
        ak = 2 * E * E / V * (1 - h[i]);
      }
      mi_sum_add(&sd, ad); mi_sum_add(&sk, ak);
      if (s->unit_d) {
        size_t z = g + (size_t) G * i;
        s->unit_d[z] = ad; s->unit_k[z] = ak; s->lev[z] = h[i]; s->fit[z] = mu[i];
      }
    }
    // (Counts in proportion to the library sizes are fitted exactly: their deviance is 0,
    // not the 1e-28 that rounding leaves, which has a logarithm.)
    if (mi_sum_get(dv) <= 1e-20 * tot) sd = dv = (mi_sum_t) { 0, 0 };
    s->s2[g] = (mi_sum_get(sk) > 0) ? mi_sum_div(sd, mi_sum_get(sk)) : NAN;
    s->df[g] = mi_sum_get(sk);
    if (s->pass == ED_PASS_S2) continue;

    s->dev[g] = mi_sum_get(dv);

    // The reduced models' deviances.
    for (int k = 0; k < s->K; k++) {
      egl_fit(&s->red[k], y, s->off, pw, NULL, yp, gw);
      s->lr[g + (size_t) G * k] = ed_gain(y, mu, yp, n, pw);
    }

    // The coefficients with prior counts (predFC()).
    mi_sum_t ml = { 0, 0 };
    for (int i = 0; i < n; i++) mi_sum_add(&ml, s->L[i]);
    double mL = mi_sum_div(ml, n);
    for (int i = 0; i < n; i++) {
      double pc = 0.125 * s->L[i] / mL;
      yp[i] = y[i] + pc;
      op[i] = log(s->L[i] + 2 * pc);
    }
    egl_fit(s->des, yp, op, pw, beta, h, gw);
    for (int j = 0; j < p; j++) s->coef[g + (size_t) G * j] = beta[j];
  }
  return NULL;
}


static void ed_run (ed_t *s, int n_thr, int pass) {
  int n = s->tab->n, G = s->tab->D, p = s->des->p;
  s->pass = pass;
  double work = (double) G * n * (pass == ED_PASS_AVE ? 20 : (p + 4) * (p + 4) * (s->K + 2));
  run_parallel(ed_worker, threads_for(n_thr, work, 1e6), G < 100 ? 100 : G);
}


// The range of the positive means of the fits at phi (after a pass
// ED_PASS_RANGE).
static void ed_range (const ed_t *s, double *lo, double *hi) {
  *lo = INFINITY; *hi = 0;
  for (int g = 0; g < s->tab->D; g++) {
    if (s->mumin[g] < *lo) *lo = s->mumin[g];
    if (s->mumax[g] > *hi) *hi = s->mumax[g];
  }
}


// The average QL dispersion's update from s2: max(1, q^4), q the 0.9
// quantile of lowess(ave, s2^(1/4), f = 1/2).
typedef struct { double x, y; int i; } ed_pt_t;

static int ed_cmp_pt (const void *a, const void *b) {
  const ed_pt_t *p = a, *q = b;
  if (p->x < q->x) return -1;
  if (p->x > q->x) return  1;
  return (p->i > q->i) - (p->i < q->i);
}

static int ed_cmp_dbl (const void *a, const void *b) {
  double x = *(const double *) a, y = *(const double *) b;
  return (x > y) - (x < y);
}

static double ed_average (const double *ave, const double *s2, int G) {
  ed_pt_t *pt = (ed_pt_t *) mi_alloc((size_t) G + 1, sizeof(ed_pt_t));
  int m = 0;
  for (int g = 0; g < G; g++)
    if (mi_isfinite(s2[g]) && s2[g] >= 0 && mi_isfinite(ave[g])) {
      pt[m].x = ave[g]; pt[m].y = sqrt(sqrt(s2[g])); pt[m].i = g; m++;
    }
  if (m == 0) return 1;
  double *at = (double *) mi_alloc(2 * (size_t) m, sizeof(double));
  for (int i = 0; i < m; i++) at[i] = pt[i].x;
  mi_snap(at, m, 0, at + m);
  for (int i = 0; i < m; i++) pt[i].x = at[i];
  qsort(pt, (size_t) m, sizeof(ed_pt_t), ed_cmp_pt);
  double *x  = (double *) mi_alloc((size_t) m, sizeof(double));
  double *y  = (double *) mi_alloc((size_t) m, sizeof(double));
  double *f  = (double *) mi_alloc((size_t) m, sizeof(double));
  double *rw = (double *) mi_alloc((size_t) m, sizeof(double));
  double *rs = (double *) mi_alloc((size_t) m, sizeof(double));
  double *wk = (double *) mi_alloc(2 * (size_t) m, sizeof(double));
  for (int i = 0; i < m; i++) { x[i] = pt[i].x; y[i] = pt[i].y; }
  lowess(x, y, m, 0.5, 3, 0.01 * (x[m - 1] - x[0]), f, rw, rs, wk);

  // Ties share the mean of their fits (approx(ties = mean) at each x).
  for (int i = 0; i < m; ) {
    int j = i;
    mi_sum_t t = { 0, 0 };
    while (j < m && x[j] == x[i]) mi_sum_add(&t, f[j++]);
    for (int k = i; k < j; k++) f[k] = mi_sum_div(t, j - i);
    i = j;
  }
  qsort(f, (size_t) m, sizeof(double), ed_cmp_dbl);
  double q = mi_quantile_sorted(f, m, 0.9);
  double a = q * q * q * q;
  return a > 1 ? a : 1;
}



//======================================================
// edger(), of the features kept by lim_prepare_table()
// (G of them). X: n x p; Xred: K reduced designs, of
// p_red[k] columns; disp: the dispersion, NaN to
// estimate. Fills `out` (see edger.h).
//======================================================
void edger_fit(
    const lim_prep_t *pp, const double *X, int p, int K,
    const double **Xred, const int *p_red, double disp, int n_thr,
    edger_out_t *out ) {

  int n = pp->n, G = pp->G;

  egl_design_t des;
  egl_design_init(&des, X, n, p);
  egl_design_t *red = (egl_design_t *) mi_alloc((size_t) K + 1, sizeof(egl_design_t));
  for (int k = 0; k < K; k++) egl_design_init(&red[k], Xred[k], n, p_red[k]);

  double *off = (double *) mi_alloc((size_t) n, sizeof(double));
  for (int i = 0; i < n; i++) off[i] = log(pp->L[i]);

  ed_t *s = &ED;
  memset(s, 0, sizeof(ed_t));
  s->tab = &pp->tab; s->des = &des; s->K = K; s->red = red;
  s->off = off; s->L = pp->L;
  s->wsz  = 5 * (size_t) n + (size_t) p + 1 + egl_work_doubles(n, p > 1 ? p : 1) + 8;
  s->work = (double *) mi_alloc((size_t) n_thr * s->wsz, sizeof(double));
  s->ave    = out->ave_log_cpm;
  s->s2     = out->s2;
  s->df     = out->df;
  s->dev    = out->deviance;
  s->coef   = out->coef;
  s->lr     = out->lr;
  s->mumin  = (double *) mi_alloc((size_t) G + 1, sizeof(double));
  s->mumax  = (double *) mi_alloc((size_t) G + 1, sizeof(double));
  s->unit_d = out->unit_dev;
  s->unit_k = out->unit_df;
  s->lev    = out->leverage;
  s->fit    = out->fitted;


  //--------------------------------------------------------
  // AveLogCPM, and the NB dispersion.
  //--------------------------------------------------------
  int estimate = mi_isnan(disp);
  s->disp_ave = estimate ? 0.05 : disp;
  s->a        = 1;
  ed_run(s, n_thr, ED_PASS_AVE);

  int n_top = 0;
  if (estimate) {
    double rdf  = n - p;
    double tot  = G * sqrt(rdf > 0 ? rdf : 0);
    double span = (tot <= 20) ? 1 : 0.02 + 0.98 * pow(20 / tot, 1.0 / 3);
    int m = (int) ceil(span * G - 1e-12);
    if (m > 10000) m = 10000;
    if (m > G) m = G;

    // The top m by AveLogCPM (decreasing; ties in input order), with at
    // least 5 counts.
    ed_pt_t *pt = (ed_pt_t *) mi_alloc((size_t) G + 1, sizeof(ed_pt_t));
    for (int g = 0; g < G; g++) { pt[g].x = -s->ave[g]; pt[g].i = g; }
    qsort(pt, (size_t) G, sizeof(ed_pt_t), ed_cmp_pt);
    double *Y = (double *) mi_alloc((size_t) m * n + 1, sizeof(double));
    double *y = (double *) mi_alloc((size_t) n, sizeof(double));
    int *rows = (int *) mi_alloc((size_t) m + 1, sizeof(int));
    for (int k = 0; k < m; k++) {
      int g = pt[k].i;
      da_table_column(&pp->tab, g, y);
      mi_sum_t t = { 0, 0 };
      for (int i = 0; i < n; i++) mi_sum_add(&t, y[i]);
      if (mi_sum_get(t) >= 5) rows[n_top++] = g;
    }
    if (n_top == 0)
      mi_input_error("counts", NULL, "Too few counts to estimate the dispersion: no feature among the most abundant has 5 or more.");
    for (int k = 0; k < n_top; k++) {
      da_table_column(&pp->tab, rows[k], y);
      for (int i = 0; i < n; i++) Y[k + (size_t) n_top * i] = y[i];
    }
    s->phi = egl_common_disp(&des, n_top, Y, off, n_thr);
  }
  else {
    s->phi = disp > 4 ? 4 : disp;
  }
  out->dispersion = s->phi;
  out->n_top      = n_top;


  //--------------------------------------------------------
  // The average QL dispersion: two updates from a = 1,
  // on the fits at phi.
  //--------------------------------------------------------
  egl_mtab_t mt;
  egl_mtab_init(&mt, s->phi);
  s->tab_m = &mt;
  s->a = 1;
  if ((double) G * n <= 2e7)
    s->mu_phi = (double *) mi_alloc((size_t) G * n + 1, sizeof(double));
  ed_run(s, n_thr, ED_PASS_RANGE);             // the fits at phi, kept
  double lo, hi;
  ed_range(s, &lo, &hi);
  for (int it = 0; it < 2; it++) {
    if (hi > 0) egl_mtab_need(&mt, lo / s->a, hi / s->a, n_thr);
    ed_run(s, n_thr, ED_PASS_S2);
    s->a = ed_average(s->ave, s->s2, G);
  }
  out->average_ql = s->a;


  //--------------------------------------------------------
  // The final fits at phi / a.
  //--------------------------------------------------------
  // The fits at phi / a move the means little (not at all for one-way
  // layouts): the table covers 4 times their range at phi, and means
  // beyond it (if any) get exact moments.
  if (hi > 0) egl_mtab_need(&mt, lo / s->a / 4, hi / s->a * 4, n_thr);
  ed_run(s, n_thr, ED_PASS_FINAL);
}



//======================================================
// For the tests: the exact moments of the NB unit
// deviance at each m (table = 1: from the table), in out
// (n x 2: means, variances).
//======================================================
void edger_moments(const double *m, int n, double phi, int table, double *out) {
  egl_mtab_t t;
  if (table) {
    egl_mtab_init(&t, phi);
    double lo = INFINITY, hi = 0;
    for (int i = 0; i < n; i++) if (m[i] > 0) { if (m[i] < lo) lo = m[i]; if (m[i] > hi) hi = m[i]; }
    egl_mtab_need(&t, lo, hi, 1);
  }
  for (int i = 0; i < n; i++) {
    double E, V;
    if (table) egl_mtab_get(&t, m[i], &E, &V);
    else egl_dev_moments(m[i], phi, &E, &V);
    out[i] = E; out[i + n] = V;
  }
}
