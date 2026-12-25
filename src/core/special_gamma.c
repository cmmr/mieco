// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The gamma function's logarithm and its derivatives, and binomial
// coefficients.
//
// Written from the mathematics (no code was ported): log-gamma is
// dist_dd.c's, with its power series near 1 and 2 and the reflection
// formula below 0 (Abramowitz & Stegun 6.1.17); digamma and trigamma are
// the asymptotic series (A&S 6.3.18, 6.4.12) after the recurrence, with
// digamma's Taylor series about its positive root, near which the
// recurrence would leave few digits, and the reflection formulas (A&S
// 6.3.7, 6.4.7). special.h has the plain digamma and trigamma that
// kernels inline.

#include "dist.h"
#include "dist_dd.h"
#include "special.h"

static int is_whole (double x) {
  return floor(x) == x;
}

// As R has it for binomial coefficients: to a relative 1e-7.
static int is_nearly_whole (double x) {
  double a = fabs(x);
  return fabs(x - nearbyint(x)) <= 1e-7 * (a > 1 ? a : 1);
}

// sin(pi x), exact where x is whole.
static double sin_pi (double x) {
  double n = 2 * floor(x / 2 + 0.25);   // An even number, x - n in [-1/2, 3/2)
  double f = x - n;
  if (f > 0.5) f = 1 - f;
  return f == 0 ? 0 : sin(M_PI * f);
}

static double tan_pi (double x) {
  return tan(M_PI * (x - floor(x + 0.5)));
}


double mi_lgammafn (double x) {
  if (mi_isnan(x)) return x;
  if (!mi_isfinite(x) || (x <= 0 && is_whole(x))) return INFINITY;
  if (x > 0) {
    if (fabs(x - 1) <= 0.07 || fabs(x - 2) <= 0.07) return mi_lgamma1p(x - 1);
    if (x < 1e-250) return -log(x);
    return dd_lgamma(dd_set(x, 0)).h;
  }
  if (x > -1e-20) return -log(-x);
  // G(x) G(1 - x) = pi / sin(pi x)
  return dd_sub(dd_set(log(M_PI / fabs(sin_pi(x))), 0), dd_lgamma(dd_sum2(1, -x))).h;
}

static double psi_taylor (double x) {
  double e = (x - MI_PSI_ROOT[0]) - MI_PSI_ROOT[1], t = 0;
  for (int k = 31; k >= 0; k--) t = t * e + MI_PSI_TAYLOR[k];
  return e * t;
}

double mi_digamma (double x) {
  if (mi_isnan(x)) return x;
  if (x == INFINITY) return x;
  if (x <= 0) {
    if (!mi_isfinite(x) || is_whole(x)) return NAN;
    return mi_digamma(1 - x) - M_PI / tan_pi(x);
  }
  // The Taylor series serves from 1 to 1.87.
  if (x < 0.87)              return psi_taylor(x + 1) - 1 / x;
  if (x > 1.05 && x < 1.87)  return psi_taylor(x);
  if (x > 2.05 && x < 2.87)  return psi_taylor(x - 1) + 1 / (x - 1);
  return sp_digamma(x);
}

double mi_trigamma (double x) {
  if (mi_isnan(x)) return x;
  if (x == INFINITY) return 0;
  if (x <= 0) {
    if (!mi_isfinite(x) || is_whole(x)) return INFINITY;
    double s = M_PI / sin_pi(x);
    return s * s - mi_trigamma(1 - x);
  }
  return sp_trigamma(x);
}


//======================================================
// Binomial coefficients, k rounded to a whole number.
//======================================================

// n (n - 1) ... (n - k + 1) / k!, k >= 1 and small.
static dd_t choose_product (double n, double k) {
  dd_t r = dd_set(1, 0);
  for (double j = 1; j <= k; j++)
    r = dd_div(dd_mul(r, dd_sum2(n - j, 1)), dd_set(j, 0));
  return r;
}

double mi_choose (double n, double k) {
  if (mi_isnan(n) || mi_isnan(k)) return n + k;
  if (k == INFINITY) return n > -1 ? 0 : NAN;
  k = nearbyint(k);
  int whole = is_nearly_whole(n);
  if (whole) n = nearbyint(n);
  if (whole && n >= 0 && n - k < k) k = n - k;     // Symmetry; k < 0 where k > n.
  if (k < 0)  return 0;
  if (k == 0) return 1;
  if (!mi_isfinite(n)) return n > 0 || fmod(k, 2) == 0 ? INFINITY : -INFINITY;
  double r;
  if (k < 30) r = choose_product(n, k).h;
  else if (n < 0) {
    // (-1)^k choose(k - n - 1, k)
    r = mi_choose(k - n - 1, k);
    return fmod(k, 2) == 0 ? r : -r;
  }
  else if (n > k - 1)                              // 1 / ((n + 1) B(k + 1, n - k + 1))
    r = mi_exp_dd(dd_sub(dd_lbeta_inv(k + 1, n - k + 1), dd_log(dd_sum2(n, 1))), 1);
  else                                             // 1 / G(n - k + 1) by reflection
    r = mi_exp_dd(dd_sub(dd_add(dd_lgamma(dd_sum2(n, 1)), dd_lgamma(dd_sum2(k, -n))),
                         dd_lgamma(dd_sum2(k, 1))), 1) * (sin_pi(n - k + 1) / M_PI);
  return whole ? nearbyint(r) : r;
}

double mi_lchoose (double n, double k) {
  if (mi_isnan(n) || mi_isnan(k)) return n + k;
  if (k == INFINITY) return n > -1 ? -INFINITY : NAN;
  k = nearbyint(k);
  int whole = is_nearly_whole(n);
  if (whole) n = nearbyint(n);
  if (n < 0 && k >= 0) n = k - n - 1;              // |choose(n, k)| is that of k - n - 1.
  if (whole && n >= 0 && n - k < k) k = n - k;
  if (k < 0)  return -INFINITY;
  if (k == 0) return 0;
  if (!mi_isfinite(n)) return INFINITY;
  if (k < 30) {
    double r = fabs(choose_product(n, k).h);
    if (mi_isfinite(r) && r > 0) return log(r);
  }
  if (n > k - 1) return dd_sub(dd_lbeta_inv(k + 1, n - k + 1), dd_log(dd_sum2(n, 1))).h;
  return dd_sub(dd_add(dd_lgamma(dd_sum2(n, 1)), dd_lgamma(dd_sum2(k, -n))),
                dd_lgamma(dd_sum2(k, 1))).h + log(fabs(sin_pi(n - k + 1)) / M_PI);
}
