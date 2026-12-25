// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The beta distribution, and those that are betas: Student's t and F.
//
// Written from the mathematics (no code was ported). With y = 1 - x, N =
// a + b and front = x^a y^b / B(a, b), the tails are, by region:
//   the smaller      the power series in x of the lower tail, x^a / (a B)
//   of a, b <= 1     (1 + a sum_{j >= 1} (1 - b) (2 - b) ... (j - b) x^j /
//                    (j! (a + j))) (A&S 26.5.4 with 15.1.1), where b x <=
//                    1 and x <= 0.7; the other tail is 1 less that by
//                    expm1(), so that it is right when it is small;
//   elsewhere        the tail on the side of the mean where x is: front
//                    times the continued fraction of Didonato and Morris
//                    (1992, "Significant digit computation of the
//                    incomplete beta function ratios", ACM TOMS
//                    18:360-373, equation 9: the paper's mathematics; its
//                    program, TOMS 708, was not consulted). It is written
//                    in a - N x, which is given to full precision, so
//                    nothing cancels where x is near the mean;
//   a, b both large  in the log odds log(x / y) - v the integral is front
//                    times that of exp(-g(v)) over v > 0, with g(v) = (a
//                    - N x) v + N (log(1 + x (e^-v - 1)) + x v), convex
//                    and without a singularity within pi of the axis: 32
//                    points of Gauss-Legendre are exact to rounding.
// x and y are both given, as sums of two doubles: for t and F they are
// ratios, and neither is 1 less the other. The front factor's exponent is
// a sum of two doubles too (dist_dd.h). The quantile is Halley's method
// on the logarithm of the smaller tail, in log(x).

#include "dist.h"
#include "dist_dd.h"

#define BETA_QUAD_AB 60   // The integral where both a and b are at least this.


// log(1 / B(a, b)).
dd_t dd_lbeta_inv (double a, double b) {
  if (a > b) { double t = a; a = b; b = t; }
  if (a < 16) return dd_sub(dd_lgamma_diff(b, a), dd_lgamma(dd_set(a, 0)));
  dd_t   N = dd_sum2(a, b);
  dd_t   r = dd_neg(dd_add(dd_mul_d(dd_log(dd_div(dd_set(a, 0), N)), a),
                           dd_mul_d(dd_log(dd_div(dd_set(b, 0), N)), b)));
  return dd_add_d(r, 0.5 * log(a * (b / N.h)) - MI_LN_SQRT_2PI +
                     (mi_stirling_error(N.h) - mi_stirling_error(a) - mi_stirling_error(b)));
}

dd_t mi_beta_front (double a, double b, dd_t x, dd_t y) {
  if (a > b) {
    double t = a; a = b; b = t;
    dd_t   u = x; x = y; y = u;
  }
  if (a < 16) {
    dd_t N = dd_sum2(a, b), r;
    if (b >= 16) {
      // By Stirling's series for lgamma(N) and lgamma(b): a (log(x N) - 1) +
      // (b - 1/2) log(y N / b) + log(y) / 2, where y N / b - 1 = (a y - b x) / b.
      dd_t d = dd_div(dd_sub(dd_mul_d(y, a), dd_mul_d(x, b)), dd_set(b, 0));
      r = dd_mul_d(dd_add_d(dd_log(dd_mul(x, N)), -1), a);
      r = dd_add(r, dd_mul(dd_log1p(d), dd_sum2(b, -0.5)));
      r = dd_add_d(r, 0.5 * log(y.h) + mi_stirling_diff(b, a));
    } else {
      r = dd_add(dd_mul_d(dd_log(x), a), dd_mul_d(dd_log(y), b));
      r = dd_add(r, dd_sub(dd_lgamma(N), dd_lgamma(dd_set(b, 0))));
    }
    return dd_sub(r, dd_lgamma(dd_set(a, 0)));
  }
  dd_t N = dd_sum2(a, b);
  dd_t r = dd_add(dd_mul_d(dd_log_dev(dd_mul(x, N), dd_set(a, 0)), a),
                  dd_mul_d(dd_log_dev(dd_mul(y, N), dd_set(b, 0)), b));
  return dd_add_d(r, 0.5 * log(a * (b / N.h)) - MI_LN_SQRT_2PI +
                     (mi_stirling_error(N.h) - mi_stirling_error(a) - mi_stirling_error(b)));
}

// Didonato and Morris's continued fraction for the lower tail, x at or
// below the mean; lam = a - (a + b) x. By Lentz's method.
static double beta_fraction (double a, double b, double x, double y, double lam) {
  double q = a / (a + 1) * (lam + 1);
  double C = q, D = 0, h = q;
  for (int n = 1; n < 10000; n++) {
    double s  = 1 / (a + 2. * n - 1);
    double nb = n * (b - n) * x * s;
    double an = nb * ((a + n - 1) * s) * ((a + n - 1 + b) * x);
    q = n + nb + (a + n) / (a + 2. * n + 1) * (lam + 1 + n * (1 + y));
    D = 1 / (q + an * D);
    C = q + an / C;
    double d = C * D;
    h *= d;
    if (fabs(d - 1) < 1e-16) break;
  }
  return 1 / h;
}

// The integral over v from 0 on of exp(-g(v)). log(1 + x (e^-v - 1)) + x v
// equals log(1 + y (e^v - 1)) - y v: the smaller of x and y keeps the most
// digits.
static double beta_integral (double N, double x, double y, double lam) {
  int    neg = x <= y;
  double p   = neg ? x : y, sg = neg ? -1 : 1, k = N * x * y;
  double v   = 80 / (lam + sqrt(lam * lam + 80 * k));
  if (!(v > 0)) v = 40 / lam;
  double e2 = mi_expm1mx(sg * v), e1 = sg * v + e2, em = -expm1(-v);
  double g  = lam * v + N * (p * e2 + mi_log1pmx(p * e1));
  v += (40 - g) / (lam + k * em / (1 - x * em));
  double sum = 0;
  for (int i = 0; i < 32; i++) {
    double u = v * MI_GL_NODE[i][0];
    e2 = mi_expm1mx(sg * u);
    sum += MI_GL_NODE[i][1] * exp(-(lam * u + N * (p * e2 + mi_log1pmx(p * (sg * u + e2)))));
  }
  return v * sum;
}

// `wanted`: the tail that is asked for (0 lower, 1 upper), where it is known
// to be asked for by itself and not as a logarithm; else -1.
static void beta_tails (double a, double b, dd_t x, dd_t y, int wanted, mi_tails_t *t) {
  int swap;
  if (a <= 1 && b <= 1) swap = x.h > y.h;
  else                  swap = b <= 1;

  if (a <= 1 || b <= 1) {
    if (swap) {
      double u = a; a = b; b = u;
      dd_t   v = x; x = y; y = v;
    }
    double X = x.h;
    if (X <= 0.7 && b * X <= 1) {
      double s = 0, c = 1;
      for (int j = 1; j < 500; j++) {
        c *= (j - b) / j * X;
        double d = c / (a + j);
        s += d;
        if (fabs(d) <= 1e-17 * fabs(s) && fabs(c) < 1e-17) break;
      }
      t->upper = swap;
      t->e     = dd_add(dd_mul_d(dd_log(x), a),
                        dd_add_d(dd_lgamma_diff(b, a), -mi_lgamma1p(a)));
      t->f     = 1 + a * s;
      t->tail  = mi_exp_dd(t->e, t->f);
      t->other = -expm1(t->e.h) - exp(t->e.h) * (t->e.l + a * s);
      t->slope = a * exp(b * dd_log(y).h) / t->f;
      return;
    }
    // The other tail, whose own variable is y.
    double u = a; a = b; b = u;
    dd_t   v = x; x = y; y = v;
    swap = !swap;
  }

  dd_t lam = dd_sub(dd_mul_d(y, a), dd_mul_d(x, b));   // a - (a + b) x
  if (a > 1 && b > 1) {
    swap = lam.h < 0;
    if (swap) {
      double u = a; a = b; b = u;
      dd_t   v = x; x = y; y = v;
      lam = dd_neg(lam);
    }
  }
  t->upper = swap;
  t->e     = mi_beta_front(a, b, x, y);
  if (wanted == !swap && a > 1 && b > 1 && t->e.h < -45) {
    // This tail is below 2 exp(-45) (at the mean f is at most (a + 1) / a),
    // so the other one is 1.
    t->f = t->tail = t->slope = 0;
    t->other = 1;
    return;
  }
  t->f     = a >= BETA_QUAD_AB && b >= BETA_QUAD_AB
           ? beta_integral(a + b, x.h, y.h, lam.h)
           : beta_fraction(a, b, x.h, y.h, lam.h);
  t->tail  = mi_exp_dd(t->e, t->f);
  t->other = 1 - t->tail;
  t->slope = 1 / t->f;
}

void mi_beta_tails (double a, double b, dd_t x, dd_t y, mi_tails_t *t) {
  beta_tails(a, b, x, y, -1, t);
}


//======================================================
// The quantile, as odds x / (1 - x).
//======================================================

// log(a B(a, b)), right for small a too.
static dd_t log_aB (double a, double b) {
  if (a <= 1) return dd_sub(dd_set(mi_lgamma1p(a), 0), dd_lgamma_diff(b, a));
  return dd_sub(dd_log(dd_set(a, 0)), dd_lbeta_inv(a, b));
}

// For a lower tail: (x / (1 - x))^power, power 1, -1, 1/2 or -1/2.
static double beta_odds_lower (const mi_prob_t *pr0, double a, double b, double power) {
  mi_prob_t lower = *pr0, *pr = &lower;
  lower.upper = 0;

  // The series' first term: x^a = p a B(a, b), about. Where the second is
  // below 1 in 1e17, that is the answer.
  dd_t   u = dd_div(dd_add(pr->lp, log_aB(a, b)), dd_set(a, 0));
  double r = 0;
  if (u.h + (b > 1 ? log(b) : 0) < -39.2) return mi_exp_dd(dd_mul_d(u, power), 1);

  if (a >= 1 && b >= 1) {
    // Abramowitz and Stegun 26.5.22, with x / (1 - x) = a / b exp(-2w).
    double z = mi_qnorm(pr->lp.h, 0, 1, 0, 1);
    double A = 1 / (2 * a - 1), B = 1 / (2 * b - 1);
    double l = (z * z - 3) / 6, h = 2 / (A + B);
    if (h + l > 0) {
      double w = z * sqrt(h + l) / h - (B - A) * (l + 5. / 6 - 2 / (3 * h));
      if (w < 300) r = a / b * exp(-2 * w);
    }
    // x^a = p a B is a lower bound.
    if (u.h < 0) { double r0 = exp(u.h) / -expm1(u.h); if (r0 > r) r = r0; }
  }
  else if (u.h < 0) {
    // With y^(b - 1) at the end point: x^a y^(b - 1) = p a B.
    double v = u.h;
    for (int i = 0; i < 3 && b < 1; i++) v = u.h + (1 - b) * log(-expm1(v)) / a;
    r = exp(v) / -expm1(v);
  }
  else {
    // From the other end: y^b = (1 - p) b B(a, b), about.
    dd_t v = dd_div(dd_add_d(log_aB(b, a), log1p(-pr->p)), dd_set(b, 0));
    if (v.h + (a > 1 ? log(a) : 0) < -39.2) return mi_exp_dd(dd_mul_d(v, -power), 1);
    if (v.h < 0) r = -expm1(v.h) / exp(v.h);
  }
  if (!(r > 0 && mi_isfinite(r))) r = a / b;

  for (int i = 0; i < 100; i++) {
    mi_tails_t t;
    dd_t N = dd_sum2(r, 1);
    mi_beta_tails(a, b, dd_div(dd_set(r, 0), N), dd_div(dd_set(1, 0), N), &t);
    double h = mi_tail_log_ratio(&t, pr);
    double s = t.upper ? t.slope * (t.tail / t.other) : t.slope;
    // The step in log(x), in which the logarithm of the tail is concave (b >=
    // 1) or nearly so; in the log odds if that led beyond x = 1.
    // Halley's method, by the second derivative.
    double q = h / s / (1 + r), c = (a - (b - 1) * r) / (s * (1 + r)) - 1;
    c = 1 - q * s * (1 + r) * c / 2;
    if (c > 0.5 && c < 2) q /= c;
    double m = -expm1(-q);
    if (1 + r * m > 0) r -= r * m * (1 + r) / (1 + r * m);
    else               r += r * expm1(-h / s);   // # nocov: no arguments known to need it
    MI_COUNT_ITER
    if (!(fabs(h) > 1e-6 - 1e-15 * pr->lp.h) || fabs(h / s) < 4e-16) break;
  }
  if (power == 1)  return r;
  if (power == -1) return 1 / r;
  return power > 0 ? sqrt(r) : 1 / sqrt(r);
}

double mi_beta_odds (const mi_prob_t *pr, double a, double b, double power) {
  return pr->upper ? beta_odds_lower(pr, b, a, -power) : beta_odds_lower(pr, a, b, power);
}


//======================================================
// The distributions, with R's arguments.
//======================================================

// Both tails at the odds r = x / y > 0, finite.
static void tails_at_odds (double a, double b, dd_t r, mi_tails_t *t) {
  dd_t N = dd_add_d(r, 1);
  mi_beta_tails(a, b, dd_div(r, N), dd_div(dd_set(1, 0), N), t);
}

double mi_pbeta (double x, double a, double b, int lower_tail, int log_p) {
  if (mi_isnan(x) || mi_isnan(a) || mi_isnan(b)) return x + a + b;
  if (a < 0 || b < 0) return NAN;
  if (x >= 1) return MI_PRIGHT(lower_tail, log_p);
  // All the mass at 0, at 1, at both, or at 1/2.
  if (a == 0 || b == 0 || !mi_isfinite(a) || !mi_isfinite(b)) {
    if (a == 0 && b == 0)       return log_p ? -M_LN2 : 0.5;
    if (a == 0 || a / b == 0)   return MI_PRIGHT(lower_tail, log_p);
    if (b == 0 || b / a == 0)   return MI_PLEFT(lower_tail, log_p);
    return x < 0.5 ? MI_PLEFT(lower_tail, log_p) : MI_PRIGHT(lower_tail, log_p);
  }
  if (x <= 0) return MI_PLEFT(lower_tail, log_p);
  if (a > MI_HUGE_SHAPE || b > MI_HUGE_SHAPE) {
    if (a <= MI_HUGE_SHAPE) return mi_pgamma(-log1p(-x) * b, a, 1, lower_tail, log_p);
    if (b <= MI_HUGE_SHAPE) return mi_pgamma(-log(x) * a, b, 1, !lower_tail, log_p);
    return x < 1 / (1 + b / a) ? MI_PLEFT(lower_tail, log_p) : MI_PRIGHT(lower_tail, log_p);
  }
  mi_tails_t t;
  beta_tails(a, b, dd_set(x, 0), dd_sum2(1, -x), log_p ? -1 : !lower_tail, &t);
  return mi_tail_value(&t, lower_tail, log_p);
}

double mi_qbeta (double p, double a, double b, int lower_tail, int log_p) {
  if (mi_isnan(p) || mi_isnan(a) || mi_isnan(b)) return p + a + b;
  mi_prob_t pr;
  int       at;
  if (a < 0 || b < 0 || !mi_prob(p, lower_tail, log_p, &pr, &at)) return NAN;
  if (at) return at < 0 ? 0 : 1;
  if (a == 0 || b == 0 || !mi_isfinite(a) || !mi_isfinite(b)) {
    if (a == 0 && b == 0) {
      return pr.mid == 0 ? 0.5 : (log_p ? p < -M_LN2 : p < 0.5) ? 0 : 1;   // As R, for either tail.
    }
    if (a == 0 || a / b == 0) return 0;
    if (b == 0 || b / a == 0) return 1;
    return 0.5;
  }
  if (a > MI_HUGE_SHAPE || b > MI_HUGE_SHAPE) {
    if (a <= MI_HUGE_SHAPE) return -expm1(-mi_gamma_quantile(&pr, a) / b);
    if (b > MI_HUGE_SHAPE)  return 1 / (1 + b / a);
    pr.upper = !pr.upper;
    return exp(-mi_gamma_quantile(&pr, b) / a);
  }
  double r = mi_beta_odds(&pr, a, b, 1);
  return r > 1 ? 1 / (1 + 1 / r) : r / (1 + r);
}

// P(|T| > |t|) is the lower tail of a beta(n / 2, 1 / 2) at n / (n + t^2).
double mi_pt (double x, double n, int lower_tail, int log_p) {
  if (mi_isnan(x) || mi_isnan(n)) return x + n;
  if (n <= 0) return NAN;
  if (!mi_isfinite(x)) return x < 0 ? MI_PLEFT(lower_tail, log_p) : MI_PRIGHT(lower_tail, log_p);
  if (n > MI_HUGE_SHAPE && (fabs(x) < 1e8 || !mi_isfinite(n))) return mi_pnorm(x, 0, 1, lower_tail, log_p);

  int    far  = x < 0 ? !lower_tail : (lower_tail != 0);   // The larger tail?
  double both, inner;                 // P(|T| > |x|), and 1 - that
  double lboth;                       // log(both)
  dd_t   r = dd_div(dd_prod2(x, x), dd_set(n, 0));
  if (!(r.h > 0)) return log_p ? -M_LN2 : 0.5;
  if (r.h > 1e18) {
    // The first term of the series: (n / t^2)^(n / 2) / (n / 2 B).
    dd_t e = dd_mul_d(dd_sub(dd_log(dd_set(n, 0)), dd_mul_d(dd_log(dd_set(fabs(x), 0)), 2)), n / 2);
    e     = dd_sub(dd_add(e, dd_lbeta_inv(n / 2, 0.5)), dd_log(dd_set(n / 2, 0)));
    both  = mi_exp_dd(e, 1);
    inner = both < 0.5 ? 1 - both : -expm1(e.h);
    lboth = both < 0.5 ? e.h : log1p(-inner);
  } else {
    mi_tails_t t;
    tails_at_odds(0.5, n / 2, r, &t);
    both  = mi_tail_value(&t, 0, 0);
    inner = mi_tail_value(&t, 1, 0);
    lboth = log_p && !far ? mi_tail_value(&t, 0, 1) : 0;
  }
  if (far) return log_p ? log1p(-both / 2) : 0.5 + inner / 2;
  return log_p ? lboth - M_LN2 : both / 2;
}

double mi_qt (double p, double n, int lower_tail, int log_p) {
  if (mi_isnan(p) || mi_isnan(n)) return p + n;
  mi_prob_t pr;
  int       at;
  if (!mi_prob(p, lower_tail, log_p, &pr, &at)) return NAN;
  if (at) return at < 0 ? -INFINITY : INFINITY;
  if (n <= 0) return NAN;
  if (n > MI_HUGE_SHAPE) return mi_qnorm(p, 0, 1, lower_tail, log_p);
  if (pr.mid == 0) return 0;
  double sign = pr.upper ? 1 : -1, t;
  pr.upper = 0;
  if (pr.lp.h < -2 * M_LN2) {            // P(|T| > t) = 2p < 1/2
    pr.lp = dd_add(pr.lp, dd_log(dd_set(2, 0)));
    pr.p *= 2;
    t = sqrt(n) * mi_beta_odds(&pr, n / 2, 0.5, -0.5);
  } else {                               // P(|T| < t) = 1 - 2p
    pr.p  = pr.mid;
    pr.lp = dd_log(dd_set(pr.mid, 0));
    t = sqrt(n) * mi_beta_odds(&pr, 0.5, n / 2, 0.5);
  }
  return sign * t;
}

// The odds of an F's beta(df1 / 2, df2 / 2): x df1 / df2.
dd_t mi_f_odds (double x, double df1, double df2) {
  dd_t u = dd_prod2(x, df1);
  if (u.h < 1e290 && u.h > 1e-270) return dd_div(u, dd_set(df2, 0));
  return dd_mul_d(dd_div(dd_set(x, 0), dd_set(df2, 0)), df1);
}

double mi_pf (double x, double df1, double df2, int lower_tail, int log_p) {
  if (mi_isnan(x) || mi_isnan(df1) || mi_isnan(df2)) return x + df1 + df2;
  if (df1 <= 0 || df2 <= 0) return NAN;
  if (x <= 0) return MI_PLEFT(lower_tail, log_p);
  if (x == INFINITY) return MI_PRIGHT(lower_tail, log_p);
  int        inf1 = df1 > MI_HUGE_SHAPE, inf2 = df2 > MI_HUGE_SHAPE;
  mi_tails_t t;
  if (inf1 && inf2) {
    if (x == 1) return log_p ? -M_LN2 : 0.5;
    return x < 1 ? MI_PLEFT(lower_tail, log_p) : MI_PRIGHT(lower_tail, log_p);
  }
  if (inf1 || inf2) {   // A chi-squared over its df, or 1 over that.
    double df = inf1 ? df2 : df1;
    dd_t   u  = inf1 ? dd_div(dd_set(df / 2, 0), dd_set(x, 0)) : dd_prod2(x, df / 2);
    int    lo = inf1 ? !lower_tail : lower_tail;
    if (!(u.h > 0))        return MI_PLEFT(lo, log_p);
    if (!mi_isfinite(u.h)) return MI_PRIGHT(lo, log_p);
    mi_gamma_tails(df / 2, u, &t);
    return mi_tail_value(&t, lo, log_p);
  }
  dd_t r = mi_f_odds(x, df1, df2);
  if (!(r.h > 0))        return MI_PLEFT(lower_tail, log_p);
  if (!mi_isfinite(r.h)) return MI_PRIGHT(lower_tail, log_p);
  tails_at_odds(df1 / 2, df2 / 2, r, &t);
  return mi_tail_value(&t, lower_tail, log_p);
}

double mi_qf (double p, double df1, double df2, int lower_tail, int log_p) {
  if (mi_isnan(p) || mi_isnan(df1) || mi_isnan(df2)) return p + df1 + df2;
  mi_prob_t pr;
  int       at;
  if (df1 <= 0 || df2 <= 0 || !mi_prob(p, lower_tail, log_p, &pr, &at)) return NAN;
  if (at) return at < 0 ? 0 : INFINITY;
  int inf1 = df1 > MI_HUGE_SHAPE, inf2 = df2 > MI_HUGE_SHAPE;
  if (inf1 && inf2) return 1;
  if (inf2) return mi_gamma_quantile(&pr, df1 / 2) / (df1 / 2);
  if (inf1) {
    pr.upper = !pr.upper;
    return df2 / 2 / mi_gamma_quantile(&pr, df2 / 2);
  }
  double r = mi_beta_odds(&pr, df1 / 2, df2 / 2, 1);
  return r == 0 ? 0 : r * (df2 / df1);
}

// x f(x) is the front factor of the F's beta.
double mi_df (double x, double df1, double df2, int give_log) {
  if (mi_isnan(x) || mi_isnan(df1) || mi_isnan(df2)) return x + df1 + df2;
  if (df1 <= 0 || df2 <= 0) return NAN;
  if (x < 0) return MI_P0(give_log);
  if (x == 0) return df1 > 2 ? MI_P0(give_log) : df1 == 2 ? MI_P1(give_log) : INFINITY;
  int  inf1 = df1 > MI_HUGE_SHAPE, inf2 = df2 > MI_HUGE_SHAPE;
  dd_t e;
  if (inf1 && inf2) return x == 1 ? INFINITY : MI_P0(give_log);
  if (x == INFINITY) return MI_P0(give_log);
  if (inf1)      e = mi_gamma_front(df2 / 2, dd_div(dd_set(df2 / 2, 0), dd_set(x, 0)));
  else if (inf2) e = mi_gamma_front(df1 / 2, dd_prod2(x, df1 / 2));
  else {
    dd_t r = mi_f_odds(x, df1, df2), N = dd_add_d(r, 1);
    e = mi_beta_front(df1 / 2, df2 / 2, dd_div(r, N), dd_div(dd_set(1, 0), N));
  }
  e = dd_sub(e, dd_log(dd_set(x, 0)));
  return give_log ? e.h : mi_exp_dd(e, 1);
}
