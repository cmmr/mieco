// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The noncentral t, chi-squared, F and beta distribution functions.
//
// Written from the definitions (Johnson, Kotz and Balakrishnan 1995,
// Continuous Univariate Distributions, volume 2, chapters 29 to 31; DLMF
// 8.17.20 to 8.17.22). No code was ported, and no program for them was read.
// Each tail is a sum or an integral of positive terms, so either keeps its
// digits however small it is. That is where the usual series (Lenth 1989,
// Applied Statistics 38:185-189; Benton and Krishnamoorthy 2003,
// Computational Statistics & Data Analysis 43:249-267), which are of the
// lower tail alone for t, lose them: the other is 1 less a sum.
//
//   chi-squared, F, beta   Poisson mixtures of the central ones: sum_j
//                    mu^j e^-mu / j! P(a + j), mu half the noncentrality.
//                    The terms are log-concave in j. If their peak is far
//                    from 0, they are the values of a smooth function some
//                    sqrt(j) wide, whose sum over every j is, to rounding,
//                    h times that over every h-th (Poisson's summation
//                    formula: the difference is of the order of
//                    exp(-2 pi^2 (width / h)^2)). So it takes some 50 terms
//                    whatever the noncentrality.
//   t                T = (Z + d) / S, S^2 a chi-squared over its df n: P(T >
//                    t) is the integral over s of S's density times
//                    Phi(d - t s). In u = log(s), relative to its value near
//                    its peak, it is done by panels of 32 points of
//                    Gauss-Legendre, each as wide as the function's own
//                    scale there: 1 / (sqrt(2 n) s) for S, 1 / (t s) for
//                    Phi where d - t s is near 0 or below, and in proportion
//                    to d - t s above.
// The exponents at the peaks are sums of two doubles (dist_dd.h).

#include "dist.h"
#include "dist_dd.h"

#define NCT_WIDTH 4   // Of a panel of t's integral, in units of the function's scale.


//======================================================
// Poisson mixtures.
//======================================================

typedef struct {
  double a, b;      // The shapes for j = 0; b 0 for a gamma.
  dd_t   x, y;      // x + y = 1; a gamma's: x alone.
  double mu;        // Half the noncentrality.
  int    lower;     // The tail.
} mix_t;

// The term of j, whose shape a + j is A: exp(*e) *f. j need not be a whole
// number. *f is 0 for a term that is too small for a double.
static void mix_term (const mix_t *m, double A, dd_t j, dd_t *e, double *f) {
  if (j.h > 0) {
    // log(mu^j e^-mu / Gamma(j)), and for the rest of j by its derivative.
    *e = dd_add_d(mi_gamma_front(j.h, dd_set(m->mu, 0)), j.l * log(m->mu / j.h));
    *f = 1 / j.h;
  } else {
    *e = dd_set(-m->mu, 0);
    *f = 1;
  }
  if (A == 0) { if (!m->lower) *f = 0; return; }      // All its mass is at 0.
  mi_tails_t t;
  if (m->b > 0) mi_beta_tails(A, m->b, m->x, m->y, &t);
  else          mi_gamma_tails(A, m->x, &t);
  if (t.upper != m->lower) { *e = dd_add(*e, t.e); *f *= t.f; }
  else                     *f *= t.other;
}

// One tail.
static void mix_tail (const mix_t *m, mi_tails_t *t) {

  // The terms of the density peak where their ratio is 1: j (a + j) =
  // mu x (a + b + j), a gamma's without the last factor. Those of a tail
  // peak there or at mu, whichever is further out.
  double c = m->mu * m->x.h, p = m->b > 0 ? m->a - c : m->a, q = m->b > 0 ? c * (m->a + m->b) : c;
  double r = sqrt(p * p + 4 * q);
  double peak = p > 0 ? 2 * q / (p + r) : (r - p) / 2;
  if (m->lower ? peak > m->mu : peak < m->mu) peak = m->mu;

  // Every j; or every h-th, the terms being nil long before j = 0. Those are
  // moved by what a has below the last bit of a + j, so that the shapes are
  // doubles as they stand and the steps between them equal.
  int    all = peak < 150;
  double h   = all ? 1 : floor(sqrt(peak) / 2.5), j0 = floor(peak), a = m->a;
  if (!all) {
    int k;
    (void) frexp(m->a + 3 * peak, &k);
    a = ldexp(floor(ldexp(m->a, 53 - k)), k - 53);
  }
  dd_t   e0, e;
  double f0, f;
  mix_term(m, a + j0, dd_sum2(j0, a - m->a), &e0, &f0);
  double sum = f0, top = f0;
  for (int side = -1; side <= 1; side += 2) {
    double last = f0;
    for (int k = 1; k < 100000; k++) {
      double j = j0 + side * k * h;
      if (j < 0) break;
      mix_term(m, a + j, dd_sum2(j, a - m->a), &e, &f);
      f   *= exp(dd_sub(e, e0).h);
      sum += f;
      if (f > top) top = f;
      if (f <= last && f < 1e-18 * top) break;
      last = f;
    }
  }
  t->upper = !m->lower;
  t->e     = e0;
  t->f     = h * sum;
  t->tail  = mi_exp_dd(t->e, t->f);
  t->other = 1 - t->tail;
}

// Both tails, from the smaller, or what isn't much more than it. `below`:
// a guess that this is the lower one.
static double mix_value (mix_t *m, int below, int lower_tail, int log_p) {
  mi_tails_t t;
  m->lower = below;
  mix_tail(m, &t);
  if (t.tail > 0.9) { m->lower = !below; mix_tail(m, &t); }
  if (t.tail > 1)   { t.tail = 1; t.other = 0; }                             // # nocov: rounding
  return mi_tail_value(&t, lower_tail, log_p);
}

double mi_pchisq_nc (double x, double df, double ncp, int lower_tail, int log_p) {
  if (mi_isnan(x) || mi_isnan(df) || mi_isnan(ncp)) return x + df + ncp;
  if (!mi_isfinite(df) || !mi_isfinite(ncp) || df < 0 || ncp < 0) return NAN;
  if (x < 0)         return MI_PLEFT(lower_tail, log_p);
  if (x == INFINITY) return MI_PRIGHT(lower_tail, log_p);
  if (df == 0 && ncp == 0) return MI_PRIGHT(lower_tail, log_p);
  if (x == 0) {
    if (df > 0) return MI_PLEFT(lower_tail, log_p);
    // The mass at 0: no chi-squareds in the mixture.
    double q = -ncp / 2;
    if (log_p) return lower_tail ? q : log(-expm1(q));
    return lower_tail ? exp(q) : -expm1(q);
  }
  if (ncp == 0) return mi_pchisq(x, df, lower_tail, log_p);
  if (df > MI_HUGE_SHAPE || ncp > MI_HUGE_SHAPE)
    return x < df + ncp ? MI_PLEFT(lower_tail, log_p) : MI_PRIGHT(lower_tail, log_p);
  mix_t m = { df / 2, 0, dd_set(x / 2, 0), dd_set(0, 0), ncp / 2, 0 };
  return mix_value(&m, x < df + ncp, lower_tail, log_p);
}

double mi_pbeta_nc (double x, double a, double b, double ncp, int lower_tail, int log_p) {
  if (mi_isnan(x) || mi_isnan(a) || mi_isnan(b) || mi_isnan(ncp)) return x + a + b + ncp;
  if (!mi_isfinite(a) || !mi_isfinite(b) || !mi_isfinite(ncp) || a <= 0 || b <= 0 || ncp < 0) return NAN;
  if (x <= 0) return MI_PLEFT(lower_tail, log_p);
  if (x >= 1) return MI_PRIGHT(lower_tail, log_p);
  double N = a + ncp / 2;
  if (ncp == 0) return mi_pbeta(x, a, b, lower_tail, log_p);
  if (N > MI_HUGE_SHAPE || b > MI_HUGE_SHAPE) return mi_pbeta(x, N, b, lower_tail, log_p);
  mix_t m = { a, b, dd_set(x, 0), dd_sum2(1, -x), ncp / 2, 0 };
  return mix_value(&m, x * b < N * m.y.h, lower_tail, log_p);
}

double mi_pf_nc (double x, double df1, double df2, double ncp, int lower_tail, int log_p) {
  if (mi_isnan(x) || mi_isnan(df1) || mi_isnan(df2) || mi_isnan(ncp)) return x + df1 + df2 + ncp;
  if (ncp == 0) return mi_pf(x, df1, df2, lower_tail, log_p);
  if (df1 <= 0 || df2 <= 0 || ncp < 0 || !mi_isfinite(ncp)) return NAN;
  if (x <= 0)            return MI_PLEFT(lower_tail, log_p);
  if (x == INFINITY)     return MI_PRIGHT(lower_tail, log_p);
  if (!mi_isfinite(df1)) return NAN;
  if (df2 > MI_HUGE_SHAPE) return mi_pchisq_nc(x * df1, df1, ncp, lower_tail, log_p);
  // The noncentral chi-squared varies too little to matter.
  double N = df1 + ncp;
  if (N > MI_HUGE_SHAPE || (ncp > 1e16 && ncp > 1e16 * df2))
    return mi_pf(x * (df1 / N), N, df2, lower_tail, log_p);
  dd_t r = mi_f_odds(x, df1, df2);
  if (!(r.h > 0))        return MI_PLEFT(lower_tail, log_p);
  if (!mi_isfinite(r.h)) return MI_PRIGHT(lower_tail, log_p);
  dd_t  s = dd_add_d(r, 1);
  mix_t m = { df1 / 2, df2 / 2, dd_div(r, s), dd_div(dd_set(1, 0), s), ncp / 2, 0 };
  return mix_value(&m, x * df1 < N, lower_tail, log_p);
}


//======================================================
// Student's t: P(T > t), noncentrality d.
//======================================================

// The integrand in v = log(s / s0), as exp(*l) times the value returned, less
// a factor that depends on s0 alone.
typedef struct {
  double d, y0, z0;      // y0 = t s0, z0 = d - t s0
  double nx;             // n s0^2 / 2
  double lin;            // l's slope at v = 0
} nct_t;

static double nct_term (const nct_t *c, double v, double *z, double *l) {
  double m1 = mi_expm1mx(v), m2 = mi_expm1mx(2 * v), w = c->y0 * (v + m1);
  // z = d - t s, by whichever difference is of the smaller numbers.
  double y = c->y0 * exp(v);
  *z = fabs(c->z0) + fabs(w) < fabs(c->d) + fabs(y) ? c->z0 - w : c->d - y;
  *l = c->lin * v - c->nx * m2;
  if (c->z0 < 0) {
    // Relative to exp(-z0^2 / 2): z0^2 - z^2 = w (2 z0 - w).
    if (*z < 0) { *l += c->z0 * c->y0 * m1 - w * w / 2;   return mi_mills(-*z); }
    *l += c->z0 * (c->z0 / 2 - c->y0 * v);
  }
  else if (*z < 0) { *l -= *z * *z / 2;                   return mi_mills(-*z); }
  return mi_pnorm(*z, 0, 1, 1, 0);
}

// phi(z) / Phi(z).
static double normal_ratio (double z) {
  if (z < 0) return MI_1_SQRT_2PI / mi_mills(-z);
  return z > 40 ? 0 : MI_1_SQRT_2PI * exp(-z * z / 2) / mi_pnorm(z, 0, 1, 1, 0);
}

// The slope in log(s) of the logarithm of the integrand, which falls through 0
// once, at its peak.
static double nct_slope (double t, double n, double d, double u) {
  double s = exp(u), y = t * s;
  return n * (1 - s * s) - y * normal_ratio(d - y);
}

// exp(*l) times the value returned: the integral over v from `from` to `to`.
static double nct_panel (const nct_t *c, double from, double to) {
  double sum = 0, z, l;
  for (int i = 0; i < 32; i++) {
    double f = nct_term(c, from + (to - from) * MI_GL_NODE[i][0], &z, &l);
    sum += MI_GL_NODE[i][1] * exp(l) * f;
  }
  return (to - from) * sum;
}

static void nct_upper (double t, double n, double d, mi_tails_t *out) {

  // P(T > t) is in proportion to t^-n where only an s next to 0 matters.
  dd_t   far = dd_set(0, 0);
  double at  = fabs(t);
  if (at > 1e100 && fabs(d) < 1e50) {
    far = dd_mul_d(dd_sub(dd_log(dd_set(1e100, 0)), dd_log(dd_set(at, 0))), n);
    t   = t > 0 ? 1e100 : -1e100;
    at  = 1e100;
  }

  // s0: near the peak, by bisection. (Any place near it will do.)
  double step = n > 0.5 ? 1 / sqrt(2 * n) : 1, lo = 0, hi = 0, u;
  if (nct_slope(t, n, d, 0) > 0) {
    do { lo = hi; hi += step; step *= 2; } while (nct_slope(t, n, d, hi) > 0);
  } else {
    do { hi = lo; lo -= step; step *= 2; } while (!(nct_slope(t, n, d, lo) > 0) && lo > -600);
  }
  for (int k = 0; k < 100; k++) {
    u = (lo + hi) / 2;
    double s = exp(u), y = t * s;
    if ((hi - lo) * sqrt((2 * n * s) * s + y * y) < 0.5 && hi - lo < 1) break;
    if (nct_slope(t, n, d, u) > 0) lo = u; else hi = u;
  }
  double s0 = exp((lo + hi) / 2);

  nct_t c;
  dd_t  y0 = dd_prod2(t, s0), z0 = dd_add_d(dd_neg(y0), d), nx = dd_mul_d(dd_prod2(s0, s0), n / 2);
  dd_t  lin = dd_add_d(dd_mul_d(nx, -2), n);
  dd_t  e   = dd_add(mi_gamma_front(n / 2, nx), far);
  if (z0.h < 0) {
    lin = dd_add(lin, dd_mul(z0, y0));
    e   = dd_add(e, dd_mul_d(dd_mul(z0, z0), -0.5));
  }
  c.d  = d;     c.y0  = y0.h;  c.z0 = z0.h;
  c.nx = nx.h;  c.lin = lin.h;

  // Panels to the right and to the left of the peak, until they are nil.
  double sum = 0, z, l;
  for (int side = 1; side >= -1; side -= 2) {
    double v = 0;
    for (int k = 0; k < 500; k++) {
      double f = nct_term(&c, v, &z, &l) * exp(l), s = s0 * exp(v), y = at * s;
      // From here to s = 0 the integrand is in proportion to s^n.
      if (side < 0 && y * (normal_ratio(z) + (t < 0)) + n * s * s < 1e-18) { sum += f / n; break; }
      // The next panel's length, 1 / w: by S's scale, Phi's, a fall by a
      // factor of e^30, and at most 1 (4 to the left, where s is smaller).
      double z1 = z > 6 ? 0.6 * z : NCT_WIDTH;
      double w1 = sqrt(2 * n) * s / NCT_WIDTH, w2 = 1 / log1p(z1 / y), w = sqrt(w1 * w1 + w2 * w2);
      double w3 = fabs(n * (1 - s * s) - t * s * normal_ratio(z)) / 30, w4 = side > 0 ? 1 : 0.25;
      if (w3 > w) w = w3;
      if (w4 > w) w = w4;
      double to = v + side / w;
      double p  = side > 0 ? nct_panel(&c, v, to) : nct_panel(&c, to, v);
      sum += p;
      v = to;
      if (p < 1e-18 * sum && (side > 0 || p * (1 + 30 / n) < 1e-18 * sum)) break;
    }
  }
  out->upper = 1;
  out->e     = e;
  out->f     = 2 * sum;
  out->tail  = mi_exp_dd(e, out->f);
  out->other = 1 - out->tail;
}

double mi_pt_nc (double x, double n, double ncp, int lower_tail, int log_p) {
  if (mi_isnan(x) || mi_isnan(n) || mi_isnan(ncp)) return x + n + ncp;
  if (n <= 0) return NAN;
  if (!mi_isfinite(x))   return x < 0   ? MI_PLEFT(lower_tail, log_p) : MI_PRIGHT(lower_tail, log_p);
  if (!mi_isfinite(ncp)) return ncp > 0 ? MI_PLEFT(lower_tail, log_p) : MI_PRIGHT(lower_tail, log_p);
  if (ncp == 0) return mi_pt(x, n, lower_tail, log_p);
  if (x == 0 || n > MI_HUGE_SHAPE) return mi_pnorm(x, ncp, 1, lower_tail, log_p);
  // Z is nothing beside d: P(S < d / x).
  if (fabs(ncp) > 1e12 && n < 1e8 && (x > 0) == (ncp > 0))
    return mi_pchisq(n * (ncp / x) * (ncp / x), n, x > 0 ? !lower_tail : lower_tail, log_p);
  // The smaller tail, or what isn't much more than it.
  mi_tails_t t;
  int upper = x > ncp;
  nct_upper(upper ? x : -x, n, upper ? ncp : -ncp, &t);
  if (t.tail > 0.9) {
    upper = !upper;
    nct_upper(upper ? x : -x, n, upper ? ncp : -ncp, &t);
  }
  t.upper = upper;
  if (t.tail > 1) { t.tail = 1; t.other = 0; }                               // # nocov: rounding
  return mi_tail_value(&t, lower_tail, log_p);
}
