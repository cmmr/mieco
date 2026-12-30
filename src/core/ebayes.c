// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// limma's empirical Bayes moderation of per-feature variances: shared by
// limma(), limma_voom() and, later, edger() (item 93) and metagenomeseq()
// (item 94). See plans/edger.md, "Shared empirical Bayes".
//
// Clean room: written from Smyth (2004, "Linear models and empirical Bayes
// methods for assessing differential expression in microarray
// experiments", SAGMB 3(1), article 3: section 6.2 and the appendix),
// Phipson et al. (2016, AOAS 10:946-963) and limma's documentation
// (fitfdist.Rd, squeezeVar.Rd, ebayes.Rd, trigammainverse.Rd,
// classifytestsF.Rd); limma (GPL) was run for its outputs only, never
// read. The details its documentation leaves open were settled from
// limma 4.0.0's outputs, as plans/edger.md records:
//
//   - fitFDist() leaves out values that are NA, negative or infinite, and
//     those with df1 NA or <= 0; with none left, scale and df2 are NaN;
//     with one, scale is that value and df2 is 0.
//   - Values below 1e-5 times their median are raised to it (a median of
//     0 counts as 1), with limma's warnings (flags here).
//   - With a covariate, log(x) + logmdigamma(df1 / 2) is regressed on a
//     natural cubic spline in it with k = 0, 1, 2, 3 degrees of freedom
//     for 1-2, 3-5, 6-29 and 30+ values (at most the number of distinct
//     covariate values - 1), interior knots at type 7 quantiles of the
//     covariate (as splines::ns(x, df = k)); the residual variance divides
//     by G - k - 1. Left-out values get the curve's prediction.
//   - When the moments give no finite df2 (the log variances vary no more
//     than chance), df2 is infinite and the scale is the mean of the
//     (raised) values without a covariate, the exponentiated trend of the
//     log values with one.
//   - squeezeVar(): a feature with df 0 gets the prior variance; with
//     df2 infinite every feature does.
//
// Interface (declared in mieco_core.h):
//
//   eb_logmdigamma(x)             log(x) - digamma(x), accurate for large x.
//   eb_trigamma_inverse(x)        y with trigamma(y) = x.
//   eb_fit_fdist(G, x, df1, cov, scale, df2)
//                                 limma's fitFDist(): scale (G values with
//                                 a covariate, else 1) and df2; returns
//                                 EB_WARN_* flags.
//   eb_squeeze_var(G, var, df, cov, method, var_post, var_prior, df_prior)
//                                 limma's squeezeVar(): method EB_FIT_LEGACY
//                                 (fitFDist()); EB_FIT_UNEQUAL_DF1 is the
//                                 place for fitFDistUnequalDF1() (item 93).
//   eb_moderated_t(...)           moderated t and total df (eBayes()).
//   eb_moderated_f(q, t, chol)    moderated F of q t-statistics, given the
//                                 Cholesky factor of their correlation.
//
// Everything here runs on one thread, in a fixed order: nothing of the
// binding's beyond memory (mi_alloc()), so
// threads could call eb_moderated_*(), but the fits are cross-feature
// reductions and run once.

#include "mieco_core.h"
#include "ebayes.h"
#include "special.h"
#include "stats.h"


//======================================================
// log(x) - digamma(x) for x > 0, without the
// cancellation of the difference for large x: the
// recurrence up to x >= 10, then the asymptotic series
// 1/(2x) + sum B_2k / (2k x^2k).
//======================================================
double eb_logmdigamma (double x) {
  if (!(x > 0)) return NAN;
  if (!mi_isfinite(x)) return 0;
  double r = 0, x0 = x;
  while (x < 10) { r += 1 / x; x += 1; }
  double f = 1 / (x * x);
  double t = f * (1.0 / 12 + f * (-1.0 / 120 + f * (1.0 / 252 + f * (-1.0 / 240 +
             f * (1.0 / 132 + f * (-691.0 / 32760 + f * (1.0 / 12)))))));
  return r + log(x0 / x) + 0.5 / x + t;
}



//======================================================
// The inverse of trigamma (Smyth 2004, appendix):
// Newton's method on 1/trigamma(y), from y = 1/2 + 1/x,
// which converges monotonically; 1/x and 1/sqrt(x) for
// extreme x, where trigamma(y) is 1/y and 1/y^2.
//======================================================
double eb_trigamma_inverse (double x) {
  if (mi_isnan(x))   return x;
  if (!(x > 0))   return NAN;
  if (x > 1e7)    return 1 / sqrt(x);
  if (x < 1e-6)   return 1 / x;
  double y = 0.5 + 1 / x;
  for (int it = 0; it < 50; it++) {
    double tri = sp_trigamma(y);
    double dif = tri * (1 - tri / x) / sp_tetragamma(y);
    y += dif;
    if (-dif / y < 1e-8) break;
  }
  return y;
}



static int cmp_dbl (const void *a, const void *b) {
  double x = *(const double *) a, y = *(const double *) b;
  return (x > y) - (x < y);
}


//======================================================
// The natural cubic spline basis of x (k + 1 columns:
// 1, x, and k - 1 truncated-power columns) for knots
// kn[0] < ... < kn[k] (boundaries kn[0], kn[k]): the
// space splines::ns(x, df = k) spans with an intercept,
// linear beyond the boundaries. x is scaled to the
// boundaries first, for conditioning. B: ldb x (k + 1),
// rows 0 .. m - 1 filled.
//======================================================
static void eb_ns_basis (
    const double *x, int m, const double *kn, int k, double *B, int ldb ) {

  double a = kn[0], w = kn[k] - kn[0];
  if (!(w > 0)) w = 1;

  for (int i = 0; i < m; i++) {
    double u = (x[i] - a) / w;
    B[i] = 1;
    if (k >= 1) B[i + (size_t) ldb] = u;
    if (k < 2) continue;
    double uK = 1;                                      // the last knot, scaled
    double pK = u > uK ? (u - uK) * (u - uK) * (u - uK) : 0;
    double uL = (kn[k - 1] - a) / w;                    // the next to last
    double pL = u > uL ? (u - uL) * (u - uL) * (u - uL) : 0;
    double dL = (pL - pK) / (uK - uL);
    for (int j = 0; j < k - 1; j++) {
      double uj = (kn[j] - a) / w;
      double pj = u > uj ? (u - uj) * (u - uj) * (u - uj) : 0;
      B[i + (size_t) ldb * (j + 2)] = (pj - pK) / (uK - uj) - dL;
    }
  }
}



//======================================================
// fitFDist() (Smyth 2004, section 6.2): x ~ scale *
// F(df1, df2), by the moments of log(x). Without a
// covariate, scale[0] is set; with one, scale[0 .. G-1].
//======================================================
int eb_fit_fdist (
    int G, const double *x, const double *df1, const double *covariate,
    double *scale, double *df2 ) {

  int flags = 0;
  int ns = covariate ? G : 1;

  // The values in use.
  int    *ok  = (int *)    mi_alloc((size_t) G + 1, sizeof(int));
  double *xv  = (double *) mi_alloc((size_t) G + 1, sizeof(double));
  double *e   = (double *) mi_alloc((size_t) G + 1, sizeof(double));
  double *tg  = (double *) mi_alloc((size_t) G + 1, sizeof(double));
  int m = 0;
  for (int g = 0; g < G; g++) {
    double d = df1[g];
    if (mi_isfinite(x[g]) && x[g] >= 0 && !mi_isnan(d) && d > 0 &&
        (!covariate || mi_isfinite(covariate[g]))) {
      ok[m] = g;
      xv[m] = x[g];
      m++;
    }
  }

  if (m == 0) {
    for (int s = 0; s < ns; s++) scale[s] = NAN;
    *df2 = NAN;
    return flags;
  }
  if (m == 1) {
    for (int s = 0; s < ns; s++) scale[s] = xv[0];
    *df2 = 0;
    return flags;
  }

  // Raise small values to 1e-5 times the median.
  double *srt = (double *) mi_alloc((size_t) m, sizeof(double));
  memcpy(srt, xv, (size_t) m * sizeof(double));
  qsort(srt, (size_t) m, sizeof(double), cmp_dbl);
  double med = (m % 2) ? srt[m / 2] : (srt[m / 2 - 1] + srt[m / 2]) / 2;
  if (med == 0) { flags |= EB_WARN_HALF; med = 1; }
  else if (srt[0] == 0) flags |= EB_WARN_ZERO;
  double lo = 1e-5 * med;
  for (int i = 0; i < m; i++) if (xv[i] < lo) xv[i] = lo;

  for (int i = 0; i < m; i++) {
    double d = df1[ok[i]];
    e[i]  = log(xv[i]) + eb_logmdigamma(d / 2);
    tg[i] = sp_trigamma(d / 2);
  }

  double  emean = 0, evar;
  double *fit   = NULL;           // with a covariate: the trend at every g

  if (!covariate) {
    emean = mi_mean(e, (size_t) m, 0);
    mi_sum_t ss = { 0, 0 };
    for (int i = 0; i < m; i++) { double r = e[i] - emean; mi_sum_add(&ss, r * r); }
    evar = mi_sum_div(ss, m - 1);
  }

  else {

    // The spline's degrees of freedom.
    double *cv = (double *) mi_alloc((size_t) m, sizeof(double));
    for (int i = 0; i < m; i++) cv[i] = covariate[ok[i]];
    qsort(cv, (size_t) m, sizeof(double), cmp_dbl);
    int u = 1;
    for (int i = 1; i < m; i++) if (cv[i] != cv[i - 1]) u++;
    int k = m < 3 ? 0 : m < 6 ? 1 : m < 30 ? 2 : 3;
    if (k > u - 1) k = u - 1;

    // Knots: the range, and k - 1 interior quantiles.
    double kn[4];
    kn[0] = cv[0];
    kn[k > 0 ? k : 0] = cv[m - 1];
    for (int j = 1; j < k; j++) kn[j] = mi_quantile_sorted(cv, m, (double) j / k);

    int     P  = k + 1;
    double *B  = (double *) mi_alloc((size_t) m * P, sizeof(double));
    double *ce = (double *) mi_alloc((size_t) m, sizeof(double));
    for (int i = 0; i < m; i++) ce[i] = covariate[ok[i]];
    eb_ns_basis(ce, m, kn, k, B, m);

    flm_t   q;
    double *mem  = (double *) mi_alloc(flm_doubles(m, P, 0), sizeof(double));
    int    *imem = (int *)    mi_alloc((size_t) P + 1, sizeof(int));
    double *qty  = (double *) mi_alloc((size_t) m, sizeof(double));
    double *res  = (double *) mi_alloc((size_t) m, sizeof(double));
    double  coef[4], rss;
    flm_init(&q, mem, imem, m, P, 0);
    flm_decompose(&q, B, m, NULL, m, P, 1e-7);
    flm_fit(&q, e, qty, coef, &rss);
    flm_resid(&q, qty, res);

    mi_sum_t ss = { 0, 0 };
    for (int i = 0; i < m; i++) mi_sum_add(&ss, res[i] * res[i]);
    evar = mi_sum_div(ss, m - P);

    // The trend at every feature, used or not.
    fit = (double *) mi_alloc((size_t) G, sizeof(double));
    double *b1 = (double *) mi_alloc((size_t) P, sizeof(double));
    for (int g = 0; g < G; g++) {
      double c = covariate[g];
      if (!mi_isfinite(c)) { fit[g] = NAN; continue; }
      eb_ns_basis(&c, 1, kn, k, b1, 1);
      double s = 0;
      for (int j = 0; j < P; j++) if (!mi_isnan(coef[j])) s += coef[j] * b1[j];
      fit[g] = s;
    }
    for (int i = 0; i < m; i++) fit[ok[i]] = e[i] - res[i];
  }

  evar -= mi_mean(tg, (size_t) m, 0);

  double d0, adj;
  if (evar > 0) {
    d0  = 2 * eb_trigamma_inverse(evar);
    adj = eb_logmdigamma(d0 / 2);
  }
  else {
    d0  = INFINITY;
    adj = 0;
  }

  *df2 = d0;
  if (!covariate) scale[0] = mi_isfinite(d0) ? exp(emean - adj) : mi_mean(xv, (size_t) m, 0);
  else for (int g = 0; g < G; g++) scale[g] = exp(fit[g] - adj);

  return flags;
}



//======================================================
// squeezeVar(): the posterior variances (var_post, G),
// the prior (var_prior: G values with a covariate, else
// 1) and its df (df_prior, 1).
//======================================================
int eb_squeeze_var (
    int G, const double *var, const double *df, const double *covariate,
    int method, double *var_post, double *var_prior, double *df_prior ) {

  int flags = (method == EB_FIT_UNEQUAL_DF1) ?
    eb_fit_fdist_unequal_df1(G, var, df, covariate, NULL, var_prior, df_prior) :
    eb_fit_fdist(G, var, df, covariate, var_prior, df_prior);
  double d0 = *df_prior;

  for (int g = 0; g < G; g++) {
    double s0 = var_prior[covariate ? g : 0];
    double d  = df[g];
    if (mi_isnan(d0) || mi_isnan(d)) var_post[g] = NAN;
    else if (!mi_isfinite(d0) || d == 0) var_post[g] = s0;
    else var_post[g] = (d0 * s0 + d * var[g]) / (d0 + d);
  }
  return flags;
}



// squeezeVar(robust = TRUE) with fitFDistUnequalDF1(): df_prior per
// value (G), df_outlier (NaN without outliers).
int eb_squeeze_var_robust (
    int G, const double *var, const double *df, const double *covariate,
    double *var_post, double *var_prior, double *df_prior, double *df_outlier ) {

  double d2;
  eb_fit_fdist_unequal_df1_robust(G, var, df, covariate, var_prior, &d2, df_prior, df_outlier);
  for (int g = 0; g < G; g++) {
    double s0 = var_prior[covariate ? g : 0];
    double d0 = df_prior[g], d = df[g];
    if (mi_isnan(d0) || mi_isnan(d)) var_post[g] = NAN;
    else if (!mi_isfinite(d0) || d == 0) var_post[g] = s0;
    else var_post[g] = (d0 * s0 + d * var[g]) / (d0 + d);
  }
  return 0;
}



//======================================================
// eBayes()'s moderated t-statistics: t (G x P) =
// coef / (stdev_unscaled sqrt(var_post)), on df_total
// (G) = min(df_prior + df_residual, sum(df_residual)).
//======================================================
void eb_moderated_t (
    int G, int P, const double *coef, const double *stdev_unscaled,
    const double *df_residual, const double *var_post, double df_prior,
    double *t, double *df_total ) {

  mi_sum_t dsum = { 0, 0 };
  for (int g = 0; g < G; g++) if (!mi_isnan(df_residual[g])) mi_sum_add(&dsum, df_residual[g]);

  for (int g = 0; g < G; g++) {
    double dt = df_prior + df_residual[g];
    if (dt > mi_sum_get(dsum)) dt = mi_sum_get(dsum);
    df_total[g] = dt;
    double s = sqrt(var_post[g]);
    for (int j = 0; j < P; j++) {
      size_t i = g + (size_t) G * j;
      t[i] = coef[i] / stdev_unscaled[i] / s;
    }
  }
}



//======================================================
// The moderated F-statistic of q t-statistics whose
// correlation is L L' (L: q x q lower triangular,
// column-major): |L^-1 t|^2 / q (classifyTestsF()).
// NaN if any t is.
//======================================================
double eb_moderated_f (int q, const double *t, const double *L, double *work) {
  double ss = 0;
  for (int i = 0; i < q; i++) {
    if (mi_isnan(t[i])) return NAN;
    double s = t[i];
    for (int k = 0; k < i; k++) s -= L[i + (size_t) q * k] * work[k];
    work[i] = s / L[i + (size_t) q * i];
    ss += work[i] * work[i];
  }
  return ss / q;
}


// eb_moderated_f() of every feature, from the columns `cols` (q of them,
// 0-based) of t (G x P): f (G).
void eb_moderated_f_all (
    int G, int q, const int *cols, const double *t, const double *chol, double *f ) {

  double *tv   = (double *) mi_alloc((size_t) q, sizeof(double));
  double *work = (double *) mi_alloc((size_t) q, sizeof(double));
  for (int g = 0; g < G; g++) {
    for (int k = 0; k < q; k++) tv[k] = t[g + (size_t) G * cols[k]];
    f[g] = eb_moderated_f(q, tv, chol, work);
  }
}



//======================================================
// Brent's (1973) minimizer of a function of one
// variable on [a, b] without derivatives: golden
// section steps, parabolic interpolation when it is
// safe, and the stopping rule |x - m| <= 2 tol1 -
// (b - a) / 2 with tol1 = sqrt(eps) |x| + tol / 3 (as
// R's optimize(), whose results it reproduces; R's code
// was not read: the algorithm is Brent's procedure
// localmin). For a maximum, minimize -f.
//======================================================
double eb_fmin (double (*f)(double, void *), void *ctx, double a, double b, double tol) {

  const double c   = (3 - sqrt(5.0)) * 0.5;
  const double eps = sqrt(DBL_EPSILON);

  double v = a + c * (b - a), w = v, x = v;
  double d = 0, e = 0;
  double fx = f(x, ctx), fv = fx, fw = fx;
  double tol3 = tol / 3;

  for (;;) {
    double xm   = (a + b) * 0.5;
    double tol1 = eps * fabs(x) + tol3;
    double t2   = tol1 * 2;
    if (fabs(x - xm) <= t2 - (b - a) * 0.5) break;

    double p = 0, q = 0, r = 0;
    if (fabs(e) > tol1) {
      r = (x - w) * (fx - fv);
      q = (x - v) * (fx - fw);
      p = (x - v) * q - (x - w) * r;
      q = (q - r) * 2;
      if (q > 0) p = -p; else q = -q;
      r = e;
      e = d;
    }

    double u;
    if (fabs(p) >= fabs(q * 0.5 * r) || p <= q * (a - x) || p >= q * (b - x)) {
      e = (x < xm) ? b - x : a - x;          // golden section
      d = c * e;
    }
    else {
      d = p / q;                              // parabolic step
      u = x + d;
      if (u - a < t2 || b - u < t2) { d = tol1; if (x >= xm) d = -d; }
    }

    if (fabs(d) >= tol1) u = x + d;
    else u = (d > 0) ? x + tol1 : x - tol1;

    double fu = f(u, ctx);
    if (fu <= fx) {
      if (u < x) b = x; else a = x;
      v = w; fv = fw;
      w = x; fw = fx;
      x = u; fx = fu;
    }
    else {
      if (u < x) a = u; else b = u;
      if (fu <= fw || w == x) { v = w; fv = fw; w = u; fw = fu; }
      else if (fu <= fv || v == x || v == w) { v = u; fv = fu; }
    }
  }
  return x;
}


//======================================================
// The maximum that a search by values came near to, *x,
// made exact: the zero of the slope df, whose sign alone
// matters, above 0 below the maximum. A bracket within
// [a, b] from w either side of *x, 4 times as wide each
// time; then the Illinois method. Returns 0, *x as it
// was, where the slope has one sign up to an end: the
// maximum is that end, where the search goes one way
// whatever the last digits are.
//======================================================
static int eb_reference = 0;
int eb_as_reference (int on) { int was = eb_reference; eb_reference = on; return was; }
int eb_is_reference (void) { return eb_reference; }

int eb_top (double (*df)(double, void *), void *ctx, double *x, double w, double a, double b) {

  if (eb_reference) return 0;

  double lo = *x, hi = *x, flo = df(*x, ctx), fhi = flo;
  if (mi_isnan(flo)) return 0;
  while (flo < 0) { if (lo <= a) return 0; hi = lo; fhi = flo; lo = fmax(lo - w, a); w *= 4; flo = df(lo, ctx); }
  while (fhi > 0) { if (hi >= b) return 0; lo = hi; flo = fhi; hi = fmin(hi + w, b); w *= 4; fhi = df(hi, ctx); }
  if (!(flo >= 0) || !(fhi <= 0)) return 0;   // # nocov (NaN)
  if (flo == 0) { *x = lo; return 1; }
  if (fhi == 0) { *x = hi; return 1; }

  int side = 0;
  for (int k = 0; k < 200 && hi - lo > 4 * DBL_EPSILON * fabs(hi); k++) {
    double m = (lo * fhi - hi * flo) / (fhi - flo);
    if (!(m > lo && m < hi) || k > 60) m = 0.5 * (lo + hi);
    if (!(m > lo && m < hi)) break;
    double fm = df(m, ctx);
    if (fm == 0) { lo = hi = m; break; }
    if (fm > 0) { lo = m; flo = fm; if (side ==  1) fhi /= 2; side =  1; }
    else        { hi = m; fhi = fm; if (side == -1) flo /= 2; side = -1; }
  }
  *x = 0.5 * (lo + hi);
  return 1;
}



//======================================================
// A lowess with prior weights, as limma's
// weightedLowess() documents it (iterations = 1: no
// robustness steps), clean room: limma's code (GPL) was
// not read; the details its documentation leaves open
// were settled from its outputs (plans/edger.md, item
// 93):
//
//   - anchors: the smallest x, then each next x more
//     than delta beyond the last anchor, and the largest
//     x; other points are interpolated linearly between
//     anchors (tied x share the anchor's value);
//   - delta: 0 for n <= npts; else the fixed point of
//     delta = sum(gaps <= delta) / (npts - #(gaps >
//     delta)) over the sorted x's gaps, from range /
//     npts;
//   - each anchor's window: its nearest neighbours (the
//     nearer side first, the left on ties) until their
//     weights reach span times the total; radius h the
//     farthest distance in it; weights w (1 - (d/h)^3)^3;
//     a weighted straight-line fit (the weighted mean when
//     the window's x spread is negligible).
//
// x, y, w: n values in any order; fit: n fitted values
// in the same order. iw: n ints and dw: 3 n doubles of
// scratch.
//======================================================
typedef struct { double x; int i; } eb_pair_t;

static int eb_cmp_pair (const void *a, const void *b) {
  const eb_pair_t *p = a, *q = b;
  if (p->x < q->x) return -1;
  if (p->x > q->x) return  1;
  return (p->i > q->i) - (p->i < q->i);
}

static double eb_wl_delta (const double *xs, int n, int npts, double *gap) {
  if (n <= npts) return 0;
  mi_sum_t tot = { 0, 0 };
  for (int i = 0; i < n - 1; i++) { gap[i] = xs[i + 1] - xs[i]; mi_sum_add(&tot, gap[i]); }
  double d = mi_sum_div(tot, npts);
  for (int it = 0; it < 10000; it++) {
    mi_sum_t s = { 0, 0 };
    int k = 0;
    for (int i = 0; i < n - 1; i++) { if (gap[i] > d) k++; else mi_sum_add(&s, gap[i]); }
    double dn = (npts - k > 0) ? mi_sum_div(s, npts - k) : d;
    if (dn == d) break;
    d = dn;
  }
  return d;
}

void eb_wlowess (
    const double *x, const double *y, const double *w, int n, double span,
    int npts, double *fit ) {

  if (n < 1) return;
  eb_pair_t *pr = (eb_pair_t *) mi_alloc((size_t) n, sizeof(eb_pair_t));
  for (int i = 0; i < n; i++) { pr[i].x = x[i]; pr[i].i = i; }
  qsort(pr, (size_t) n, sizeof(eb_pair_t), eb_cmp_pair);

  double *xs = (double *) mi_alloc((size_t) n, sizeof(double));
  double *ys = (double *) mi_alloc((size_t) n, sizeof(double));
  double *ws = (double *) mi_alloc((size_t) n, sizeof(double));
  double *fs = (double *) mi_alloc((size_t) n, sizeof(double));
  double *gp = (double *) mi_alloc((size_t) n, sizeof(double));
  mi_sum_t tot = { 0, 0 };
  for (int i = 0; i < n; i++) {
    xs[i] = pr[i].x; ys[i] = y[pr[i].i]; ws[i] = w[pr[i].i];
    mi_sum_add(&tot, ws[i]);
  }
  double need  = span * mi_sum_get(tot);
  double slack = 1e-12 * mi_sum_get(tot);
  double range = xs[n - 1] - xs[0];
  double delta = eb_wl_delta(xs, n, npts, gp);

  int last = -1;
  for (int i = 0; i < n; ) {

    // The local fit at anchor i.
    int lo = i, hi = i;
    mi_sum_t sw = { ws[i], 0 };
    while (mi_sum_get(sw) < need - slack && (lo > 0 || hi < n - 1)) {
      double dl = lo > 0     ? xs[i] - xs[lo - 1] : INFINITY;
      double dr = hi < n - 1 ? xs[hi + 1] - xs[i] : INFINITY;
      if (dl <= dr) mi_sum_add(&sw, ws[--lo]); else mi_sum_add(&sw, ws[++hi]);
    }
    double h = fmax(xs[i] - xs[lo], xs[hi] - xs[i]);

    mi_sum_t s0 = { 0, 0 }, sx = { 0, 0 }, sy = { 0, 0 };
    for (int j = lo; j <= hi; j++) {
      double d = fabs(xs[j] - xs[i]);
      double t = (h > 0) ? d / h : 0;
      double tw = (h > 0) ? (t < 1 ? (1 - t * t * t) * (1 - t * t * t) * (1 - t * t * t) : 0) : 1;
      gp[j] = ws[j] * tw;
      mi_sum_add(&s0, gp[j]); mi_sum_add(&sx, gp[j] * xs[j]); mi_sum_add(&sy, gp[j] * ys[j]);
    }
    double mx = mi_sum_div(sx, mi_sum_get(s0)), my = mi_sum_div(sy, mi_sum_get(s0));
    mi_sum_t sxx = { 0, 0 }, sxy = { 0, 0 };
    for (int j = lo; j <= hi; j++) {
      double dx = xs[j] - mx;
      mi_sum_add(&sxx, gp[j] * dx * dx);
      mi_sum_add(&sxy, gp[j] * dx * (ys[j] - my));
    }
    double v = my;
    if (mi_sum_get(sxx) > 0 && sqrt(mi_sum_div(sxx, mi_sum_get(s0))) > 1e-7 * range)
      v = my + mi_sum_div(sxy, mi_sum_get(sxx)) * (xs[i] - mx);
    fs[i] = v;

    // Points tied with the anchor take its value; those between it and
    // the last anchor are interpolated.
    int j = i + 1;
    while (j < n && xs[j] == xs[i]) fs[j++] = v;
    if (last >= 0)
      for (int k = last + 1; k < i; k++)
        fs[k] = fs[last] + (v - fs[last]) * ((xs[k] - xs[last]) / (xs[i] - xs[last]));
    last = j - 1;

    // The next anchor: the first x beyond delta of this one, or the last.
    if (j >= n) break;
    int nx = j;
    while (nx < n && xs[nx] <= xs[i] + delta) nx++;
    if (nx >= n) nx = n - 1;
    // Its tied predecessors are not anchors: start at the first of them.
    while (nx > j && xs[nx - 1] == xs[nx]) nx--;
    i = nx;
  }

  for (int i = 0; i < n; i++) fit[pr[i].i] = fs[i];
}



// R's df(x, d1, d2, log = TRUE), on the main thread.
static double eb_logdf (double x, double d1, double d2) {
  return mi_df(x, d1, d2, 1);
}



//======================================================
// limma's fitFDistUnequalDF1() (limma >= 3.61.8, the
// estimator of eBayes() and squeezeVar() for unequal
// df), with optional prior weights. Clean room:
// written from fitfdist.Rd's outline and settled from
// limma 4.0.0's outputs (plans/edger.md, item 93):
//
//   - informative: x finite and >= 0, df1 >= 0.01, and
//     the covariate finite; the others are left out of
//     the fit (and get the trend's value);
//   - x is raised to 1e-12 times the median of the
//     informative positive x;
//   - e = log(x) + logmdigamma(df1 / 2), each weighted
//     by w = prior weight / trigamma(df1 / 2);
//   - without a covariate the location is the weighted
//     mean of e; with one, a weighted lowess of e
//     (weights w / their 0.75 quantile, clipped to [1e-8,
//     100]; non-informative ones 0 before clipping, with
//     e as for df1 = 1 and x as 0 if missing) with span
//     chooseLowessSpan(n, 500,
//     0.3) and 200 anchor points, or R's lowess() with no
//     robustness steps when the fitted values' weights are equal;
//   - df2 = 2 d2 with d2 = p / (1 - p), p maximizing the
//     profile likelihood (each term times its prior
//     weight) of x ~ s0 F(df1, df2), s0 =
//     exp(location - logmdigamma(d2)), over [0.5, 0.9998]
//     (optimize(), tol 2^-13, in limma, which stops up to
//     1e-4 from the maximum; here made exact, eb_top());
//   - fewer than two informative values: scale and df2
//     NaN.
//======================================================
typedef struct {
  int           m;
  const double *x, *d1, *loc, *pw;
} eb_ud1_t;

static double eb_ud1_obj (double p, void *ctx) {
  const eb_ud1_t *s = ctx;
  double d2  = p / (1 - p);
  double lmd = eb_logmdigamma(d2);
  mi_sum_t ll = { 0, 0 };
  for (int i = 0; i < s->m; i++) {
    double s0 = exp(s->loc[i] - lmd);
    double li = eb_logdf(s->x[i] / s0, 2 * s->d1[i], 2 * d2) - log(s0);
    mi_sum_add(&ll, s->pw ? s->pw[i] * li : li);
  }
  return -2 * mi_sum_get(ll);
}

// log(1 + z) - z.
static double log1p_less (double z) {
  if (fabs(z) > 0.1) return log1p(z) - z;
  double s = 0;
  for (int k = 18; k >= 2; k--) s = 1.0 / k - z * s;
  return -z * z * s;
}

// Half of the slope of -eb_ud1_obj() in d2. With q = d1 u / d2, u = x / s0, of
// each value: log(1 + z) - z, z = (d1 / d2 - q) / (1 + q), plus the difference of
// log(x) - digamma(x) between d2 and d1 + d2, plus what s0 moves by; nothing of
// it is a difference of nearly equal numbers at a large d2.
static double eb_ud1_slope (double p, void *ctx) {
  const eb_ud1_t *s = ctx;
  double d2 = p / (1 - p), lmd = eb_logmdigamma(d2), f = 1 / (d2 * d2);
  double ds = d2 < 10 ? sp_trigamma(d2) - 1 / d2 : 0.5 * f + f / d2 * (1.0 / 6 + f * (-1.0 / 30 + f * (1.0 / 42 + f * (-1.0 / 30 + f * (5.0 / 66)))));
  mi_sum_t t = { 0, 0 };
  for (int i = 0; i < s->m; i++) {
    double d1 = s->d1[i], u = s->x[i] / exp(s->loc[i] - lmd), q = d1 * u / d2;
    double li = log1p_less((d1 / d2 - q) / (1 + q)) + (lmd - eb_logmdigamma(d1 + d2)) + d1 * (u - 1) / (1 + q) * ds;
    mi_sum_add(&t, s->pw ? s->pw[i] * li : li);
  }
  return mi_sum_get(t);
}

int eb_fit_fdist_unequal_df1 (
    int G, const double *x, const double *df1, const double *covariate,
    const double *prior_weights, double *scale, double *df2 ) {

  int ns = covariate ? G : 1;
  int *inf = (int *) mi_alloc((size_t) G + 1, sizeof(int));
  int m = 0;
  for (int g = 0; g < G; g++) {
    double d = df1[g];
    inf[g] = mi_isfinite(x[g]) && x[g] >= 0 && !mi_isnan(d) && d >= 0.01 &&
             (!covariate || mi_isfinite(covariate[g]));
    m += inf[g];
  }
  if (m < 2) {
    for (int s = 0; s < ns; s++) scale[s] = NAN;
    *df2 = NAN;
    return 0;
  }

  // The floor: 1e-12 times the median of the positive informative x.
  double *srt = (double *) mi_alloc((size_t) m, sizeof(double));
  int np = 0;
  for (int g = 0; g < G; g++) if (inf[g] && x[g] > 0) srt[np++] = x[g];
  double med = 0;
  if (np) {
    qsort(srt, (size_t) np, sizeof(double), cmp_dbl);
    med = (np % 2) ? srt[np / 2] : (srt[np / 2 - 1] + srt[np / 2]) / 2;
  }
  double lo = 1e-12 * med;

  double *xi  = (double *) mi_alloc((size_t) m, sizeof(double));
  double *d1  = (double *) mi_alloc((size_t) m, sizeof(double));
  double *loc = (double *) mi_alloc((size_t) m, sizeof(double));
  double *e   = (double *) mi_alloc((size_t) G + 1, sizeof(double));
  double *w   = (double *) mi_alloc((size_t) G + 1, sizeof(double));
  double *pwi = prior_weights ? (double *) mi_alloc((size_t) m, sizeof(double)) : NULL;
  int k = 0;
  for (int g = 0; g < G; g++) {
    double d = inf[g] ? df1[g] / 2 : 0.5;
    double v = mi_isfinite(x[g]) ? fmax(x[g], lo) : lo;   // NA: as 0 (weight 0)
    e[g] = log(v) + eb_logmdigamma(d);
    w[g] = inf[g] ? (prior_weights ? prior_weights[g] : 1) / sp_trigamma(d) : 0;
    if (inf[g]) { xi[k] = fmax(x[g], lo); d1[k] = d; if (pwi) pwi[k] = prior_weights[g]; k++; }
  }

  if (!covariate) {
    mi_sum_t sw = { 0, 0 }, swe = { 0, 0 };
    for (int g = 0; g < G; g++) if (inf[g]) { mi_sum_add(&sw, w[g]); mi_sum_add(&swe, w[g] * e[g]); }
    double em = mi_sum_div(swe, mi_sum_get(sw));
    for (int i = 0; i < m; i++) loc[i] = em;
  }
  else {
    // The trend: over the values with a finite covariate (which set the
    // span and the weights' scale), fitted to those with a finite e and
    // interpolated at the others.
    double *cx  = (double *) mi_alloc((size_t) G + 1, sizeof(double));
    double *cy  = (double *) mi_alloc((size_t) G + 1, sizeof(double));
    double *cw  = (double *) mi_alloc((size_t) G + 1, sizeof(double));
    double *cf  = (double *) mi_alloc((size_t) G + 1, sizeof(double));
    int nt = 0;
    for (int g = 0; g < G; g++) if (mi_isfinite(covariate[g])) cw[nt++] = w[g];
    double span = (nt <= 500) ? 1 : 0.3 + 0.7 * pow(500.0 / nt, 1.0 / 3);

    // The weights' scale: their 0.75 quantile over the values with a
    // finite covariate.
    qsort(cw, (size_t) nt, sizeof(double), cmp_dbl);
    double q75 = mi_quantile_sorted(cw, nt, 0.75);

    int nc = 0;
    for (int g = 0; g < G; g++) {
      if (!mi_isfinite(covariate[g]) || !mi_isfinite(e[g])) continue;
      cx[nc] = covariate[g]; cy[nc] = e[g];
      cw[nc] = fmin(fmax(w[g] / q75, 1e-8), 100);
      nc++;
    }

    // Equal weights over the values fitted: R's lowess() instead.
    int equal = 1;
    for (int i = 1; i < nc; i++) if (cw[i] != cw[0]) { equal = 0; break; }

    // The fitted curve, sorted by covariate.
    eb_pair_t *pr = (eb_pair_t *) mi_alloc((size_t) nc + 1, sizeof(eb_pair_t));
    for (int i = 0; i < nc; i++) { pr[i].x = cx[i]; pr[i].i = i; }
    qsort(pr, (size_t) nc, sizeof(eb_pair_t), eb_cmp_pair);
    double *sx = (double *) mi_alloc((size_t) nc + 1, sizeof(double));
    double *sf = (double *) mi_alloc((size_t) nc + 1, sizeof(double));
    for (int i = 0; i < nc; i++) sx[i] = pr[i].x;

    if (equal) {
      // R's lowess(x, y, f = span, iter = 0).
      double *sy = (double *) mi_alloc((size_t) nc, sizeof(double));
      double *rw = (double *) mi_alloc((size_t) nc, sizeof(double));
      double *rs = (double *) mi_alloc((size_t) nc, sizeof(double));
      double *wk = (double *) mi_alloc(2 * (size_t) nc, sizeof(double));
      for (int i = 0; i < nc; i++) sy[i] = cy[pr[i].i];
      lowess(sx, sy, nc, span, 0, 0.01 * (sx[nc - 1] - sx[0]), sf, rw, rs, wk);
    }
    else {
      eb_wlowess(cx, cy, cw, nc, span, 200, cf);
      for (int i = 0; i < nc; i++) sf[i] = cf[pr[i].i];
    }

    // Ties share the mean of their fits.
    int nu = 0;
    for (int i = 0; i < nc; ) {
      int j = i;
      mi_sum_t s = { 0, 0 };
      while (j < nc && sx[j] == sx[i]) mi_sum_add(&s, sf[j++]);
      sx[nu] = sx[i]; sf[nu] = mi_sum_div(s, j - i); nu++;
      i = j;
    }

    // Each value's trend: interpolated linearly, constant beyond the ends.
    double *tr = (double *) mi_alloc((size_t) G + 1, sizeof(double));
    for (int g = 0; g < G; g++) {
      double v = covariate[g];
      if (!mi_isfinite(v) || nu == 0) { tr[g] = NAN; continue; }
      if (v <= sx[0])      { tr[g] = sf[0];      continue; }
      if (v >= sx[nu - 1]) { tr[g] = sf[nu - 1]; continue; }
      int a = 0, b = nu - 1;
      while (a < b - 1) { int c = (a + b) / 2; if (v < sx[c]) b = c; else a = c; }
      if (v == sx[b]) tr[g] = sf[b];
      else if (v == sx[a]) tr[g] = sf[a];
      else tr[g] = sf[a] + (sf[b] - sf[a]) * ((v - sx[a]) / (sx[b] - sx[a]));  // # nocov: every finite covariate was fitted, as e is finite
    }

    // Each informative value's location.
    k = 0;
    for (int g = 0; g < G; g++) if (inf[g]) loc[k++] = tr[g];
    memcpy(e, tr, (size_t) G * sizeof(double));       // e now holds the trend
  }

  eb_ud1_t ctx = { m, xi, d1, loc, pwi };
  double p  = eb_fmin(eb_ud1_obj, &ctx, 0.5, 0.9998, 1.0 / 8192);
  eb_top(eb_ud1_slope, &ctx, &p, 1.0 / 4096, 0.5, 0.9998);
  double d2 = p / (1 - p);
  double lmd = eb_logmdigamma(d2);
  *df2 = 2 * d2;
  if (!covariate) scale[0] = exp(loc[0] - lmd);
  else for (int g = 0; g < G; g++) scale[g] = exp(e[g] - lmd);
  return 0;
}



//======================================================
// fitFDistUnequalDF1(robust = TRUE) (limma 4.0.0):
// outliers are downweighted through prior weights.
// Clean room, settled from limma's outputs (plans/
// edger.md, robust = TRUE):
//
//   1. the plain fit (scale0, df2_0); F = x / scale0;
//      right and left tail p of F(df1, df2_0); two-sided
//      p = 2 min(left, right); BH-adjusted (the FDR);
//   2. no FDR <= 0.3: the plain fit, no outliers (returns
//      0; df2_shrunk = df2, df2_outlier NaN);
//   3. prior weights: the FDR where it is <= 0.3, else 1;
//      the weighted refit gives scale and df2;
//   4. df2_outlier: d = df2 log(0.5) / log(min right p),
//      then one step d log(0.5) / log(pf(F_i, df1_i, d,
//      upper)) at the value i with the smallest right p;
//   5. each value's chance of not being an outlier: right
//      p over its uniform quantile (rank of -F, ties
//      averaged, minus 0.5, over n), at most 1; in order
//      of the right p, made increasing: the first values
//      share the smallest running mean (the first block
//      of an isotonic regression), the rest a running
//      maximum;
//   6. df2_shrunk = df2_outlier + (df2 - df2_outlier)
//      times that chance.
// Returns 1 with outliers, else 0.
//======================================================
typedef struct { double v; int i; } eb_ord_t;

static int eb_cmp_ord (const void *a, const void *b) {
  const eb_ord_t *p = a, *q = b;
  if (p->v < q->v) return -1;
  if (p->v > q->v) return  1;
  return (p->i > q->i) - (p->i < q->i);
}

int eb_fit_fdist_unequal_df1_robust (
    int G, const double *x, const double *df1, const double *covariate,
    double *scale, double *df2, double *df2_shrunk, double *df2_outlier ) {

  double d20;
  eb_fit_fdist_unequal_df1(G, x, df1, covariate, NULL, scale, &d20);
  *df2 = d20;
  *df2_outlier = NAN;
  for (int g = 0; g < G; g++) df2_shrunk[g] = d20;
  if (mi_isnan(d20)) return 0;

  double   *F  = (double *)   mi_alloc((size_t) G + 1, sizeof(double));
  double   *rp = (double *)   mi_alloc((size_t) G + 1, sizeof(double));
  double   *pw = (double *)   mi_alloc((size_t) G + 1, sizeof(double));
  eb_ord_t *o  = (eb_ord_t *) mi_alloc((size_t) G + 1, sizeof(eb_ord_t));
  double   *d1 = (double *)   mi_alloc((size_t) G + 1, sizeof(double));
  double   *xv = (double *)   mi_alloc((size_t) G + 1, sizeof(double));
  for (int g = 0; g < G; g++) {
    d1[g] = (!mi_isnan(df1[g]) && df1[g] >= 0.01) ? df1[g] : 1;   // as the fit's e
    xv[g] = mi_isnan(x[g]) ? 0 : x[g];
    F[g]  = xv[g] / scale[covariate ? g : 0];
    rp[g] = mi_pf(F[g], d1[g], d20, 0, 0);
    double lp = mi_pf(F[g], d1[g], d20, 1, 0);
    o[g].v = 2 * fmin(lp, rp[g]); o[g].i = g;
  }

  // BH: the FDR of each two-sided p.
  qsort(o, (size_t) G, sizeof(eb_ord_t), eb_cmp_ord);
  double cm = 1;
  int any = 0;
  for (int k = G - 1; k >= 0; k--) {
    cm = fmin(cm, o[k].v * G / (k + 1));
    double fdr = fmin(cm, 1);
    pw[o[k].i] = (fdr <= 0.3) ? fdr : 1;
    any |= (fdr <= 0.3);
  }
  if (!any) return 0;

  // The weighted refit.
  eb_fit_fdist_unequal_df1(G, xv, d1, covariate, pw, scale, df2);
  double d2 = *df2;

  // df2_outlier, from the smallest right p.
  int im = 0;
  for (int g = 1; g < G; g++) if (rp[g] < rp[im]) im = g;
  double d2o = d2 * log(0.5) / log(rp[im]);
  d2o = d2o * log(0.5) / mi_pf(F[im], d1[im], d2o, 0, 1);
  *df2_outlier = d2o;

  // Each value's chance of not being an outlier: right p over the
  // uniform quantile of its rank of -F (ties averaged).
  for (int g = 0; g < G; g++) { o[g].v = F[g]; o[g].i = g; }
  qsort(o, (size_t) G, sizeof(eb_ord_t), eb_cmp_ord);
  double *pno = (double *) mi_alloc((size_t) G + 1, sizeof(double));
  for (int a = 0; a < G; ) {
    int b = a;
    while (b + 1 < G && o[b + 1].v == o[a].v) b++;
    double rk = (a + b) / 2.0 + 1;                     // average rank of F
    for (int k = a; k <= b; k++) {
      int g = o[k].i;
      pno[g] = fmin(rp[g] / ((G - rk + 0.5) / G), 1);
    }
    a = b + 1;
  }

  // Made increasing in the order of the right p.
  for (int g = 0; g < G; g++) { o[g].v = rp[g]; o[g].i = g; }
  qsort(o, (size_t) G, sizeof(eb_ord_t), eb_cmp_ord);
  mi_sum_t run = { 0, 0 };
  double best = INFINITY;
  int kb = 0;
  for (int k = 0; k < G; k++) {
    mi_sum_add(&run, pno[o[k].i]);
    double mk = mi_sum_div(run, k + 1);
    if (mk < best) { best = mk; kb = k; }
  }
  double mx = best;
  for (int k = 0; k < G; k++) {
    int g = o[k].i;
    if (k > kb) mx = fmax(mx, pno[g]);
    df2_shrunk[g] = d2o + (d2 - d2o) * mx;
  }
  return 1;
}
