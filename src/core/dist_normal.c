// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The normal and the logistic distribution.
//
// Written from the mathematics and one paper's (no code was ported):
//   - the normal's upper tail Q(x), x >= 0, is exp(-x^2 / 2) times a
//     slowly varying factor, one Chebyshev series over all x >= 0 (the
//     approach of Shepherd and Laframboise 1981, Mathematics of
//     Computation 36:249-253; the coefficients are data-raw/dist_tables.py's
//     own); x^2 is kept as a sum of two doubles. Near 0, the power series
//     of 1/2 - Q(x);
//   - the quantile is Wichura's algorithm AS 241, PPND16 (1988, Applied
//     Statistics 37:477-484), with the coefficients the paper prints; for
//     tails below exp(-27^2), beyond its range, x = sqrt(2 (log(factor(x))
//     - log(p))), iterated.

#include "dist.h"
#include "dist_dd.h"


double mi_mills (double x) {
  double t = (x - 5) / (x + 5), b1 = 0, b2 = 0;
  if (!(x < 1e17)) t = 1;
  for (int k = 25; k >= 1; k--) {            // Clenshaw
    double b = 2 * t * b1 - b2 + MI_MILLS[k];
    b2 = b1; b1 = b;
  }
  return (t * b1 - b2 + MI_MILLS[0]) / (x + 1);
}

double mi_pnorm (double x, double mu, double sigma, int lower_tail, int log_p) {
  if (mi_isnan(x) || mi_isnan(mu) || mi_isnan(sigma)) return x + mu + sigma;
  if (!mi_isfinite(x) && mu == x) return NAN;
  if (sigma <= 0) {
    if (sigma < 0) return NAN;
    return x < mu ? MI_PLEFT(lower_tail, log_p) : MI_PRIGHT(lower_tail, log_p);
  }
  double z = (x - mu) / sigma, u = fabs(z);
  if (!mi_isfinite(z)) return x < mu ? MI_PLEFT(lower_tail, log_p) : MI_PRIGHT(lower_tail, log_p);
  int small = z < 0 ? (lower_tail != 0) : !lower_tail;   // The smaller tail?

  if (u < 0.6) {
    // 1/2 - Q(u) = phi(0) (u - u^3 / 6 + u^5 / 40 - ...).
    double h = -z * z / 2, s = 0;
    for (int k = 12; k >= 1; k--) s = (s + 1. / (2 * k + 1)) * h / k;
    double d = MI_1_SQRT_2PI * (u + u * s);
    if (small) return log_p ? log(0.5 - d) : 0.5 - d;
    return log_p ? log1p(d - 0.5) : 0.5 + d;
  }
  dd_t   e = dd_prod2(z, z);
  double f = mi_mills(u);
  e = dd_set(-e.h / 2, -e.l / 2);
  if (small) return log_p ? mi_log_dd(e, f) : mi_exp_dd(e, f);
  double q = mi_exp_dd(e, f);
  return log_p ? log1p(-q) : 1 - q;
}

double mi_qnorm (double p, double mu, double sigma, int lower_tail, int log_p) {
  if (mi_isnan(p) || mi_isnan(mu) || mi_isnan(sigma)) return p + mu + sigma;
  mi_prob_t pr;
  int       at;
  if (!mi_prob(p, lower_tail, log_p, &pr, &at)) return NAN;
  if (at) return at < 0 ? -INFINITY : INFINITY;
  if (sigma < 0) return NAN;
  if (sigma == 0) return mu;

  double z, q = pr.mid / 2;       // |p - 1/2|
  if (q <= 0.425) {
    double r = 0.180625 - q * q;
    z = q * (((((((r * 2509.0809287301226727 +
                   33430.575583588128105) * r + 67265.770927008700853) * r +
                 45921.953931549871457) * r + 13731.693765509461125) * r +
               1971.5909503065514427) * r + 133.14166789178437745) * r +
             3.387132872796366608) /
            (((((((r * 5226.495278852854561 +
                   28729.085735721942674) * r + 39307.89580009271061) * r +
                 21213.794301586595867) * r + 5394.1960214247511077) * r +
               687.1870074920579083) * r + 42.313330701600911252) * r + 1);
  }
  else {
    double r = sqrt(-pr.lp.h);
    if (r <= 5) {
      r -= 1.6;
      z = (((((((r * 7.7454501427834140764e-4 +
                 .0227238449892691845833) * r + .24178072517745061177) * r +
               1.27045825245236838258) * r + 3.64784832476320460504) * r +
             5.7694972214606914055) * r + 4.6303378461565452959) * r +
           1.42343711074968357734) /
          (((((((r * 1.05075007164441684324e-9 +
                 5.475938084995344946e-4) * r + .0151986665636164571966) * r +
               .14810397642748007459) * r + .68976733498510000455) * r +
             1.6763848301838038494) * r + 2.05319162663775882187) * r + 1);
    }
    else if (r <= 27) {
      r -= 5;
      z = (((((((r * 2.01033439929228813265e-7 +
                 2.71155556874348757815e-5) * r + .0012426609473880784386) * r +
               .026532189526576123093) * r + .29656057182850489123) * r +
             1.7848265399172913358) * r + 5.4637849111641143699) * r +
           6.6579046435011037772) /
          (((((((r * 2.04426310338993978564e-15 +
                 1.4215117583164458887e-7) * r + 1.8463183175100546818e-5) * r +
               7.868691311456132591e-4) * r + .0148753612908506148525) * r +
             .13692988092273580531) * r + .59983220655588793769) * r + 1);
    }
    else {
      z = r * M_SQRT2;
      for (int i = 0; i < 6; i++) z = sqrt(2 * (log(mi_mills(z)) - pr.lp.h));
    }
  }
  return mu + sigma * (pr.upper ? z : -z);
}

double mi_dnorm (double x, double mu, double sigma, int give_log) {
  if (mi_isnan(x) || mi_isnan(mu) || mi_isnan(sigma)) return x + mu + sigma;
  if (sigma < 0) return NAN;
  if (!mi_isfinite(sigma)) return MI_P0(give_log);
  if (!mi_isfinite(x) && mu == x) return NAN;
  if (sigma == 0) return x == mu ? INFINITY : MI_P0(give_log);
  double z = (x - mu) / sigma;
  if (!mi_isfinite(z)) return MI_P0(give_log);
  if (give_log) return -(MI_LN_SQRT_2PI + 0.5 * z * z + log(sigma));
  if (fabs(z) < 5) return MI_1_SQRT_2PI * exp(-0.5 * z * z) / sigma;
  dd_t e = dd_prod2(z, z);
  return mi_exp_dd(dd_set(-e.h / 2, -e.l / 2), MI_1_SQRT_2PI) / sigma;
}

double mi_plogis (double x, double location, double scale, int lower_tail, int log_p) {
  if (mi_isnan(x) || mi_isnan(location) || mi_isnan(scale)) return x + location + scale;
  if (scale <= 0) return NAN;
  double z = (x - location) / scale;
  if (mi_isnan(z)) return NAN;
  if (!mi_isfinite(z)) return z < 0 ? MI_PLEFT(lower_tail, log_p) : MI_PRIGHT(lower_tail, log_p);
  if (!lower_tail) z = -z;
  if (log_p) return z < 0 ? z - log1p(exp(z)) : -log1p(exp(-z));
  return z < -700 ? exp(z) : 1 / (1 + exp(-z));
}

// atan(1 / z) / pi beyond 1, so that a tail keeps its digits.
double mi_pcauchy (double x, double location, double scale, int lower_tail, int log_p) {
  if (mi_isnan(x) || mi_isnan(location) || mi_isnan(scale)) return x + location + scale;
  if (scale <= 0) return NAN;
  double z = (x - location) / scale;
  if (mi_isnan(z)) return NAN;
  if (!lower_tail) z = -z;
  double far = fabs(z) > 1 ? atan(1 / fabs(z)) / M_PI : 0.5 - atan(fabs(z)) / M_PI;
  if (z > 0) return log_p ? log1p(-far) : 1 - far;
  return log_p ? log(far) : far;
}
