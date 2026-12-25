// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The pieces of the distribution functions: logarithms and log-gamma as
// sums of two doubles, and how a tail becomes a number. See dist_dd.h.
//
// Written from the mathematics (no code was ported):
//   - the logarithm: a table of ln(c) for 1/c near the argument, then
//     ln(1 + r)'s power series, |r| <= 1/128 (P. T. P. Tang 1990,
//     "Table-driven implementation of the logarithm function in IEEE
//     floating-point arithmetic", ACM TOMS 16:378-400, for the idea);
//   - log-gamma: Stirling's series from 16 on (Abramowitz & Stegun
//     6.1.41), and below it the recurrence Gamma(x + 1) = x Gamma(x), a
//     product of 8 or 16 terms; near its zeros at 1 and 2 its power
//     series (A&S 6.1.33), where a difference would keep no digits.
//
// Nothing here has state, allocates or raises an error: threads may call
// all of it.

#include "dist_dd.h"

static const dd_t LN2         = { 0x1.62e42fefa39efp-1, 0x1.abc9e3b39803fp-56 };
static const dd_t LN_SQRT_2PI = { 0x1.d67f1c864beb5p-1, -0x1.65b5a1b7ff5dfp-55 };
static const dd_t LN_SQRT_PI  = { 0x1.250d048e7a1bdp-1, 0x1.7abf2ad8d5088p-58 };
static const dd_t THIRD       = { 0x1.5555555555555p-2, 0x1.5555555555555p-56 };


//======================================================
// In doubles.
//======================================================

// 1/3, 1/5, ..., 1/33 and 1/2!, 1/3!, ..., 1/15!.
static const double ODD[16] = {
  1. / 3,  1. / 5,  1. / 7,  1. / 9,  1. / 11, 1. / 13, 1. / 15, 1. / 17,
  1. / 19, 1. / 21, 1. / 23, 1. / 25, 1. / 27, 1. / 29, 1. / 31, 1. / 33 };
static const double FAC[14] = {
  1. / 2,        1. / 6,         1. / 24,         1. / 120,          1. / 720,
  1. / 5040,     1. / 40320,     1. / 362880,     1. / 3628800,      1. / 39916800,
  1. / 479001600, 1. / 6227020800., 1. / 87178291200., 1. / 1307674368000. };

// log(1 + u) - u. With s = u / (2 + u), log(1 + u) = 2 atanh(s) =
// 2 (s + s^3/3 + s^5/5 + ...), and 2s - u = -us.
double mi_log1pmx (double u) {
  if (u < -0.5 || u > 1) return log1p(u) - u;
  double s = u / (2 + u), s2 = s * s, t = 0;   // s2 <= 1/9
  for (int k = s2 < 1e-3 ? 4 : s2 < 0.03 ? 9 : 15; k >= 0; k--) t = t * s2 + ODD[k];
  return s * (2 * s2 * t - u);
}

// exp(u) - 1 - u.
double mi_expm1mx (double u) {
  double a = fabs(u), t = 0;
  if (a > 0.5) return expm1(u) - u;
  for (int k = a < 0.02 ? 6 : a < 0.12 ? 9 : 13; k >= 0; k--) t = t * u + FAC[k];
  return t * u * u;
}

// lgamma(z) - ((z - 1/2) log(z) - z + log(sqrt(2 pi))), z >= 16.
double mi_stirling_error (double z) {
  double v = 1 / z, f = v * v;
  return v * (1. / 12 + f * (-1. / 360 + f * (1. / 1260 + f * (-1. / 1680 + f * (
              1. / 1188 + f * (-691. / 360360 + f * (1. / 156 + f * (-3617. / 122400))))))));
}

// mi_stirling_error(b + a) - mi_stirling_error(b), a factored out:
// u^m - v^m = (u - v) (u^(m - 1) + u^(m - 2) v + ... + v^(m - 1)).
double mi_stirling_diff (double b, double a) {
  static const double c[8] = {
    1. / 12, -1. / 360, 1. / 1260, -1. / 1680, 1. / 1188, -691. / 360360, 1. / 156, -3617. / 122400 };
  double u = 1 / (b + a), v = 1 / b;
  double d = 1, vm = v, r = c[0];
  for (int k = 1; k < 8; k++) {
    d = u * d + vm; vm *= v;
    d = u * d + vm; vm *= v;
    r += c[k] * d;
  }
  return -a * u * v * r;
}


//======================================================
// Logarithms as sums of two doubles.
//======================================================

// log(1 + z) - z for |z| <= 1/64: -z^2/2 + z^3/3 in full precision, and
// the rest, below z^2 / 8192, in doubles.
static dd_t log1pmx_series (dd_t z) {
  double r  = z.h;
  dd_t   z2 = dd_mul(z, z);
  dd_t   s  = dd_add_d(dd_mul(z, THIRD), -0.5);
  double q  = -1. / 4 + r * (1. / 5 + r * (-1. / 6 + r * (1. / 7 + r * (-1. / 8 + r * (
               1. / 9 + r * (-1. / 10 + r * (1. / 11 + r * (-1. / 12 + r * (1. / 13)))))))));
  return dd_mul(z2, dd_add_d(s, r * r * q));
}

dd_t dd_log (dd_t x) {
  if (!(x.h > 0))         return dd_set(x.h == 0 ? -INFINITY : NAN, 0);
  if (!mi_isfinite(x.h))  return dd_set(x.h, 0);
  int    k;
  double m = 2 * frexp(x.h, &k), l = ldexp(x.l, 1 - k);
  k--;
  int    i = (int) ((m - 1) * 128);
  if (i >= 53) { m /= 2; l /= 2; k++; }        // sqrt(1/2) < m < sqrt(2), about
  const double *tab = MI_LOG_TAB[i];
  dd_t   p = dd_prod2(m, tab[0]);
  dd_t   z = dd_sum2(p.h - 1, p.l + l * tab[0]);

  // log(1 + z): z - z^2/2 exactly, and the rest in doubles, below z / 2^15.
  double r = z.h, r2 = r * r;
  dd_t   s = dd_prod2_near1(r, r);
  double q = 1. / 3 + r * (-1. / 4 + r * (1. / 5 + r * (-1. / 6 + r * (1. / 7 + r * (
             -1. / 8 + r * (1. / 9 + r * (-1. / 10 + r * (1. / 11))))))));
  dd_t   y = dd_sum2(r, -s.h / 2);
  y.l += z.l - (s.l / 2 + r * z.l) + r * r2 * q;
  if (tab[1] != 0) {
    dd_t t = dd_sum2(tab[1], y.h);
    y = dd_set(t.h, t.l + (y.l + tab[2]));
  }
  if (k != 0) {
    dd_t w = dd_prod2_near1(LN2.h, k), t = dd_sum2(w.h, y.h);
    y = dd_set(t.h, t.l + (y.l + (w.l + LN2.l * k)));
  }
  return dd_quick(y.h, y.l);
}

dd_t dd_log1pmx (dd_t z) {
  if (fabs(z.h) <= 1. / 64) return log1pmx_series(z);
  return dd_sub(dd_log(dd_add_d(z, 1)), z);
}

dd_t dd_log1p (dd_t z) {
  if (fabs(z.h) <= 1. / 64) return dd_add(z, log1pmx_series(z));
  return dd_log(dd_add_d(z, 1));
}

dd_t dd_log_dev (dd_t num, dd_t den) {
  dd_t z = dd_div(dd_sub(num, den), den);
  if (fabs(z.h) <= 1. / 64) return log1pmx_series(z);
  dd_t r = dd_div(num, den);
  dd_t y = (r.h > 1e-290 && r.h < 1e290) ? dd_log(r) : dd_sub(dd_log(num), dd_log(den));
  return dd_sub(y, z);
}


//======================================================
// log-gamma.
//======================================================

static dd_t lgamma_stirling (dd_t x) {
  dd_t y = dd_mul(dd_add_d(x, -0.5), dd_log(x));
  y = dd_add(dd_sub(y, x), LN_SQRT_2PI);
  return dd_add_d(y, mi_stirling_error(x.h));
}

// x (x + 1) ... (x + n - 1), n = 8 or 16, by pairs of factors (x + i)
// (x + n - 1 - i) = x (x + n - 1) + i (n - 1 - i).
static const double RISE8[4]  = { 0, 6, 10, 12 };
static const double RISE16[8] = { 0, 14, 26, 36, 44, 50, 54, 56 };

dd_t dd_lgamma (dd_t x) {
  if (x.h == 0.5 && x.l == 0) return LN_SQRT_PI;
  if (x.h >= 16) return x.h < 1e306 ? lgamma_stirling(x) : dd_set(INFINITY, 0);
  int           n = x.h >= 8 ? 8 : 16;
  const double *c = x.h >= 8 ? RISE8 : RISE16;
  dd_t t = dd_mul(x, dd_add_d(x, n - 1)), p = t;
  for (int i = 1; i < n / 2; i++) p = dd_mul(p, dd_add_d(t, c[i]));
  return dd_sub(lgamma_stirling(dd_add_d(x, n)), dd_log(p));
}

// lgamma(b + a) - lgamma(b): right to about 1e-16 of itself however small
// a is, which the difference of two lgammas is not. Below 16, with P(z)
// the rising product above, it is the same from b + n on, less
// log(P(b + a) / P(b)); D = P(b + a) - P(b) grows by D (t_a + c) + P d,
// where d = a (2b + a + n - 1) is the difference of the first factors.
static dd_t lgamma_diff (dd_t b, double a) {
  if (b.h < 16) {
    int           n = b.h >= 8 ? 8 : 16;
    const double *c = b.h >= 8 ? RISE8 : RISE16;
    dd_t tb = dd_mul(b, dd_add_d(b, n - 1));
    dd_t d  = dd_mul_d(dd_add(dd_add_d(b, a), dd_add_d(b, n - 1)), a);
    dd_t ta = dd_add(tb, d);
    dd_t P  = tb, D = d;
    for (int i = 1; i < n / 2; i++) {
      D = dd_add(dd_mul(D, dd_add_d(ta, c[i])), dd_mul(P, d));
      P = dd_mul(P, dd_add_d(tb, c[i]));
    }
    return dd_sub(lgamma_diff(dd_add_d(b, n), a), dd_log1p(dd_div(D, P)));
  }
  dd_t s = dd_add_d(b, a);
  dd_t y = dd_mul(dd_add_d(b, -0.5), dd_log1p(dd_div(dd_set(a, 0), b)));
  y = dd_add(y, dd_mul_d(dd_add_d(dd_log(s), -1), a));
  return dd_add_d(y, mi_stirling_diff(b.h, a));
}

dd_t dd_lgamma_diff (double b, double a) {
  return lgamma_diff(dd_set(b, 0), a);
}

static double poly14 (const double *c, double x) {
  double t = c[13];
  for (int k = 12; k >= 0; k--) t = t * x + c[k];
  return t;
}

double mi_lgamma1p (double a) {
  if (fabs(a) <= 0.07)     return a * poly14(MI_LGAM1, a);
  if (fabs(a - 1) <= 0.07) return (a - 1) * poly14(MI_LGAM2, a - 1);
  return dd_lgamma(dd_sum2(1, a)).h;
}


//======================================================
// From an exponent to a number.
//======================================================

double mi_exp_dd (dd_t e, double f) {
  if (mi_isnan(e.h))  return e.h;
  if (e.h == INFINITY) return INFINITY;
  if (e.h < -5000)    return 0;
  int k = 0;
  // Away from exp()'s ends, and from subnormal products.
  if (e.h < -600)      k = -1024;
  else if (e.h > 600)  k = e.h > 5000 ? 0 : 1024;
  if (k) {
    e = dd_sub(e, dd_mul_d(LN2, k));
    if (e.h < -600) return 0;
    double r = exp(e.h) * f;
    return mi_isfinite(r) ? ldexp(r + r * e.l, k) : r;
  }
  double r = exp(e.h) * f;
  return mi_isfinite(r) ? r + r * e.l : r;
}

double mi_log_dd (dd_t e, double f) {
  if (!mi_isfinite(e.h)) return e.h;
  return e.h + (e.l + log(f));
}

double mi_tail_value (const mi_tails_t *t, int lower_tail, int log_p) {
  int    computed = t->upper ? !lower_tail : (lower_tail != 0);
  double p = computed ? t->tail : t->other, q = computed ? t->other : t->tail;
  if (!log_p) return p;
  if (p > 0.5) return log1p(-q);
  return computed ? mi_log_dd(t->e, t->f) : log(p);
}


//======================================================
// The probability a quantile is asked for.
//======================================================
int mi_prob (double p, int lower_tail, int log_p, mi_prob_t *pr, int *at) {
  *at = 0;
  if (mi_isnan(p) || p > (log_p ? 0 : 1) || (!log_p && p < 0)) return 0;
  if (p == MI_P0(log_p)) { *at = lower_tail ? -1 : 1; return 1; }
  if (p == MI_P1(log_p)) { *at = lower_tail ? 1 : -1; return 1; }
  int other;   // Is the smaller tail the other one?
  if (!log_p) {
    other    = p > 0.5;
    pr->p    = other ? 1 - p : p;       // Exact.
    pr->mid  = 1 - 2 * pr->p;           // Exact from 1/4 on.
    pr->lp   = dd_log(dd_set(pr->p, 0));
  } else {
    other    = p > -M_LN2;
    pr->p    = other ? -expm1(p) : exp(p);
    pr->mid  = p == -LN2.h ? 0 : fabs(expm1((p + LN2.h) + LN2.l));   // log(0.5) is meant.
    pr->lp   = other ? dd_set(log(pr->p), 0) : dd_set(p, 0);
  }
  pr->upper = other ? (lower_tail != 0) : !lower_tail;
  pr->rel   = DBL_EPSILON * (log_p ? 1 + fabs(p) / 8 : 1) * (other ? (1 - pr->p) / pr->p : 1);
  return 1;
}

// From the values themselves where they are close: the logarithm of a tail
// of 1e-300 is right to 1e-13 only.
double mi_tail_log_ratio (const mi_tails_t *t, const mi_prob_t *pr) {
  int    computed = t->upper == pr->upper;
  double F = computed ? t->tail : t->other;
  double d = (F - pr->p) / pr->p;
  if (pr->p > 1e-290 && fabs(d) < 0.25) return log1p(d);
  dd_t   e = computed ? dd_add_d(t->e, log(t->f)) : dd_set(log(F), 0);
  return dd_sub(e, pr->lp).h;
}
