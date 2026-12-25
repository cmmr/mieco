// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The gamma distribution, and those that are gammas: chi-squared, Poisson.
//
// Written from the mathematics (no code was ported). With G(a) the gamma
// function and front = x^a exp(-x) / G(a), the tails are, by region:
//   a <= 1, x <= 1.5 lower: the power series of the lower incomplete
//                    gamma function, x^a / G(a + 1) (1 + a sum_{n >= 1}
//                    (-x)^n / (n! (a + n))) (A&S 6.5.29); the upper tail
//                    is 1 less that by expm1(), so that it is right when
//                    it is small (as a -> 0);
//   x <= a           lower: front / a (1 + x / (a + 1) + x^2 / ((a + 1)
//                    (a + 2)) + ...) (A&S 6.5.29), all terms positive;
//   x > a            upper: front times Legendre's continued fraction
//                    (A&S 6.5.31, contracted: DLMF 8.9.2);
//   a large, x near  either: with t = x exp(-v), or x exp(v) for the
//                    upper tail, the integral is front times that of
//                    exp(-|a - x| v - x (exp(-v) - 1 + v)) over v > 0,
//                    whose exponent is convex and has no singularity: 32
//                    points of Gauss-Legendre are exact to rounding.
// The front factor's exponent is a sum of two doubles (dist_dd.h). The
// quantile is Halley's method on the logarithm of the smaller tail, which
// is concave in log(x), from Wilson and Hilferty's approximation (1931,
// PNAS 17:684-688) or the series' first term.

#include "dist.h"
#include "dist_dd.h"

#define GAMMA_QUAD_A 60   // The integral from this shape on.


dd_t mi_gamma_front (double a, dd_t x) {
  if (a >= 16) {
    dd_t y = dd_mul_d(dd_log_dev(x, dd_set(a, 0)), a);
    return dd_add_d(y, 0.5 * log(a) - MI_LN_SQRT_2PI - mi_stirling_error(a));
  }
  dd_t y = dd_mul_d(dd_log(x), a);
  return dd_sub(dd_sub(y, x), dd_lgamma(dd_set(a, 0)));
}

// The integral over v from 0 on of exp(-g(v)), g(v) = lin v + x (e^s - 1
// - s), with s = v (upper tail) or -v. It ends where g reaches 40: one
// step of Newton's method on a convex g ends at or beyond that.
static double gamma_integral (double lin, double x, int upper) {
  double sg = upper ? 1 : -1;
  double v  = 80 / (lin + sqrt(lin * lin + 80 * x));
  if (!(v > 0)) v = 40 / lin;
  double e2 = mi_expm1mx(sg * v);
  double g  = lin * v + x * e2, dg = lin + x * (v + sg * e2);
  v += (40 - g) / dg;
  double sum = 0;
  for (int k = 0; k < 32; k++) {
    double u = v * MI_GL_NODE[k][0];
    sum += MI_GL_NODE[k][1] * exp(-(lin * u + x * mi_expm1mx(sg * u)));
  }
  return v * sum;
}

void mi_gamma_tails (double a, dd_t x, mi_tails_t *t) {
  double X = x.h;

  if (a <= 1 && X <= 1.5) {
    double s = 0, c = 1;
    for (int n = 1; n < 40; n++) {
      c *= -X / n;
      double d = c / (a + n);
      s += d;
      if (fabs(d) < 1e-18 * fabs(s)) break;
    }
    t->upper = 0;
    t->e     = dd_add_d(dd_mul_d(dd_log(x), a), -mi_lgamma1p(a));
    t->f     = 1 + a * s;
    t->tail  = mi_exp_dd(t->e, t->f);
    t->other = -expm1(t->e.h) - exp(t->e.h) * (t->e.l + a * s);
    t->slope = a * exp(-X) / t->f;
    return;
  }

  t->upper = X > a;
  t->e     = mi_gamma_front(a, x);
  double lin = dd_sub(x, dd_set(a, 0)).h;

  if (a >= GAMMA_QUAD_A && X > 0.5 * a && X < 2 * a) {
    t->f = gamma_integral(fabs(lin), X, t->upper);
  }
  else if (!t->upper) {
    double c = 1, s = 0;
    for (int n = 1; n < 2000; n++) {
      c *= X / (a + n);
      s += c;
      if (c < 1e-17 * s) break;
    }
    t->f = (1 + s) / a;
  }
  else {
    // 1 / (b0 - 1 (1 - a) / (b1 - 2 (2 - a) / (b2 - ...))), bn = x - a + 2n + 1,
    // by Lentz's method.
    double b = lin + 1, C = b, D = 0, h = b;
    for (int n = 1; n < 5000; n++) {
      double an = -n * (n - a);
      b += 2;
      D = 1 / (b + an * D);
      C = b + an / C;
      double d = C * D;
      h *= d;
      if (fabs(d - 1) < 1e-16) break;
    }
    t->f = 1 / h;
  }
  t->tail  = mi_exp_dd(t->e, t->f);
  t->other = 1 - t->tail;
  t->slope = 1 / t->f;
}


//======================================================
// Quantiles.
//======================================================

double mi_gamma_quantile (const mi_prob_t *pr, double a) {
  dd_t   lg = a < 1 ? dd_set(mi_lgamma1p(a), 0) : dd_lgamma(dd_sum2(a, 1));
  double x  = 0;

  // The first term of the lower tail's series, a lower bound: x^a =
  // p G(a + 1).
  if (!pr->upper || a < 1) {
    dd_t lp = pr->upper ? dd_set(log1p(-pr->p), 0) : pr->lp;
    dd_t u  = dd_div(dd_add(lp, lg), dd_set(a, 0));
    x = mi_exp_dd(u, 1);
    if (x < 1e-17) return x;   // The second term is 1 in 1e17 or less.
  }
  if (pr->upper && (a >= 1 || x > 0.5)) {
    // G(a) p = x^(a - 1) exp(-x), about.
    double L = -(pr->lp.h + lg.h - log(a));
    x = L > 2 ? L + (a - 1) * log(L) : 1;
  }
  if (a >= 1 && !(pr->upper && x > 4 * a)) {
    double z = mi_qnorm(pr->lp.h, 0, 1, !pr->upper, 1), c = 1 / (9 * a);
    double w = 1 - c + z * sqrt(c);
    double y = w > 0 ? a * w * w * w : 0;
    if (mi_isfinite(y) && (pr->upper ? y > 0 : y > x)) x = y;
  }

  for (int i = 0; i < 100; i++) {
    mi_tails_t t;
    mi_gamma_tails(a, dd_set(x, 0), &t);
    double h = mi_tail_log_ratio(&t, pr);
    double s = t.upper == pr->upper ? t.slope : t.slope * (t.tail / t.other);
    // From far above the root the lower tail's tangent is too flat: its
    // slope rises to a at the left end.
    if (!pr->upper && h > 1) s = sqrt(s * a);
    // Halley's method, by the second derivative: a step in log(x) for the
    // lower tail, and in x for the upper one, whose logarithm is nearly
    // linear in x.
    double d = h / s;
    double c = pr->upper ? 1 + d * (a - 1 - x + s) / 2 : 1 - d * (a - x - s) / 2;
    if (c > 0.5 && c < 2) d /= c;
    if (!pr->upper) x += x * expm1(-d);
    else            x += x * (d > -0.99 ? d : -0.99);
    MI_COUNT_ITER
    if (!(fabs(h) > 1e-6 - 1e-15 * pr->lp.h) || fabs(d) < 4e-16) break;
  }
  return x;
}


//======================================================
// The distributions, with R's arguments.
//======================================================

double mi_pgamma (double x, double shape, double scale, int lower_tail, int log_p) {
  if (mi_isnan(x) || mi_isnan(shape) || mi_isnan(scale)) return x + shape + scale;
  if (shape < 0 || scale <= 0) return NAN;
  dd_t   z = dd_div(dd_set(x, 0), dd_set(scale, 0));
  if (mi_isnan(z.h)) return z.h;                             // Inf / Inf
  if (shape == 0) return z.h <= 0 ? MI_PLEFT(lower_tail, log_p) : MI_PRIGHT(lower_tail, log_p);
  if (!(z.h > 0)) return MI_PLEFT(lower_tail, log_p);
  if (!mi_isfinite(z.h)) return MI_PRIGHT(lower_tail, log_p);
  if (shape > MI_HUGE_SHAPE)          // All the mass at the shape.
    return z.h < shape ? MI_PLEFT(lower_tail, log_p) : MI_PRIGHT(lower_tail, log_p);
  mi_tails_t t;
  mi_gamma_tails(shape, z, &t);
  return mi_tail_value(&t, lower_tail, log_p);
}

double mi_pchisq (double x, double df, int lower_tail, int log_p) {
  return mi_pgamma(x, df / 2, 2, lower_tail, log_p);
}

double mi_qgamma (double p, double shape, double scale, int lower_tail, int log_p) {
  if (mi_isnan(p) || mi_isnan(shape) || mi_isnan(scale)) return p + shape + scale;
  mi_prob_t pr;
  int       at;
  if (!mi_prob(p, lower_tail, log_p, &pr, &at)) return NAN;
  if (at) return at < 0 ? 0 : INFINITY;
  if (shape < 0 || scale <= 0) return NAN;
  if (shape == 0) return 0;
  if (shape > MI_HUGE_SHAPE) return shape * scale;
  return scale * mi_gamma_quantile(&pr, shape);
}

double mi_qchisq (double p, double df, int lower_tail, int log_p) {
  return mi_qgamma(p, df / 2, 2, lower_tail, log_p);
}

// (x / 2)^(df / 2) exp(-x / 2) / (gamma(df / 2) x).
double mi_dchisq (double x, double df, int give_log) {
  if (mi_isnan(x) || mi_isnan(df)) return x + df;
  if (df < 0) return NAN;
  if (x < 0)  return MI_P0(give_log);
  if (df == 0) return x == 0 ? INFINITY : MI_P0(give_log);
  if (x == 0)  return df < 2 ? INFINITY : (df > 2 ? MI_P0(give_log) : (give_log ? -M_LN2 : 0.5));
  if (!mi_isfinite(x) || df > MI_HUGE_SHAPE) return MI_P0(give_log);
  dd_t e = mi_gamma_front(df / 2, dd_set(x / 2, 0));
  if (give_log) return dd_sub(e, dd_log(dd_set(x, 0))).h;
  return mi_exp_dd(e, 1) / x;
}
