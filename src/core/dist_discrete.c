// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The negative binomial distribution, by size and probability and by size
// and mean, and Wilcoxon's signed rank distribution.
//
// Written from the mathematics (no code was ported). The negative
// binomial's lower tail at k is the beta(size, k + 1)'s at prob = size /
// (size + mean) (Abramowitz & Stegun 26.5.26), or the upper tail of a
// gamma(k + 1) at the mean where size is infinite (Poisson, A&S 26.4.21):
// dist_beta.c and dist_gamma.c. Its quantile is found among the whole
// numbers, from the normal approximation with a correction for skewness
// (Cornish and Fisher), by doubling steps and halving them. The signed
// rank distribution counts the subsets of 1 .. n with a given sum, by
// adding one member at a time (Wilcoxon's recursion).

#include "dist.h"
#include "dist_dd.h"


//======================================================
// The negative binomial, at its beta's odds prob / (1 -
// prob), or a Poisson if size is infinite (then `odds`
// is its mean).
//======================================================
static void nb_tails (double k, double size, dd_t odds, mi_tails_t *t) {
  if (size > MI_HUGE_SHAPE) {
    mi_gamma_tails(k + 1, odds, t);
    t->upper = !t->upper;           // P(X <= k) is the gamma's upper tail.
    return;
  }
  dd_t N = dd_add_d(odds, 1);
  mi_beta_tails(size, k + 1, dd_div(odds, N), dd_div(dd_set(1, 0), N), t);
}

static double nb_cdf (double x, double size, dd_t odds, int lower_tail, int log_p) {
  if (!(x >= 0))             return MI_PLEFT(lower_tail, log_p);
  if (!mi_isfinite(x))       return MI_PRIGHT(lower_tail, log_p);
  if (size == 0)             return MI_PRIGHT(lower_tail, log_p);
  if (!(odds.h > 0))         // No chance of an end (or a mean of 0).
    return size <= MI_HUGE_SHAPE ? MI_PLEFT(lower_tail, log_p) : MI_PRIGHT(lower_tail, log_p);
  if (!mi_isfinite(odds.h))  return MI_PRIGHT(lower_tail, log_p);
  mi_tails_t t;
  nb_tails(floor(x + 1e-7), size, odds, &t);
  return mi_tail_value(&t, lower_tail, log_p);
}

// Whether P(X <= k) >= p, for a p that may be such a probability with a
// rounding error: 8 units in the last place are forgiven (as in R from 4.2
// on, by its results), and a logarithm's own rounding, so that the quantile
// of P(X <= k) is k.
static int nb_reaches (const mi_prob_t *pr, double k, double size, dd_t odds) {
  mi_tails_t t;
  nb_tails(k, size, odds, &t);
  double r = mi_tail_log_ratio(&t, pr);
  double fuzz = log1p(8 * pr->rel);
  return pr->upper ? r <= fuzz : r >= -fuzz;
}

static double nb_quantile (const mi_prob_t *pr, double mean, double size, dd_t odds) {
  double var  = mean + mean * (mean / size);
  double sd   = sqrt(var);
  double skew = (2 * var / mean - 1) / sd;
  double z    = mi_qnorm(pr->lp.h, 0, 1, !pr->upper, 1);
  double k    = floor(mean + sd * (z + skew * (z * z - 1) / 6));
  if (!(k > 0))    k = 0;
  if (k > 1e300)   return INFINITY;

  // lo does not reach p, or is -1; hi does.
  double lo, hi, step = 1;
  if (nb_reaches(pr, k, size, odds)) {
    hi = k;
    for (lo = k - 1; lo >= 0 && nb_reaches(pr, lo, size, odds); lo = hi - step) {
      hi = lo;
      step *= 2;
    }
    if (lo < 0) lo = -1;
  } else {
    lo = k;
    for (hi = k + 1; mi_isfinite(hi) && !nb_reaches(pr, hi, size, odds); hi = lo + step) {
      lo = hi;
      step *= 2;
    }
  }
  for (;;) {
    double m = floor(lo + (hi - lo) / 2);
    if (!(m > lo && m < hi)) return hi;
    if (nb_reaches(pr, m, size, odds)) hi = m;
    else lo = m;
  }
}

static double nb_q (double p, double size, double mean, dd_t odds, int lower_tail, int log_p) {
  mi_prob_t pr;
  int       at;
  if (!mi_prob(p, lower_tail, log_p, &pr, &at)) return NAN;
  if (at) return at < 0 ? 0 : INFINITY;
  if (!mi_isfinite(mean)) return mean;
  return nb_quantile(&pr, mean, size, odds);
}

double mi_pnbinom (double x, double size, double prob, int lower_tail, int log_p) {
  if (mi_isnan(x) || mi_isnan(size) || mi_isnan(prob)) return x + size + prob;
  if (!mi_isfinite(size) || size < 0 || prob <= 0 || prob > 1) return NAN;
  if (size > MI_HUGE_SHAPE) {
    double mean = size * ((1 - prob) / prob);
    if (!mi_isfinite(mean)) return x < INFINITY ? MI_PLEFT(lower_tail, log_p) : MI_PRIGHT(lower_tail, log_p);
    return mi_pnbinom_mu(x, size, mean, lower_tail, log_p);
  }
  dd_t odds = prob < 1 ? dd_div(dd_set(prob, 0), dd_sum2(1, -prob)) : dd_set(INFINITY, 0);
  return nb_cdf(x, size, odds, lower_tail, log_p);
}

double mi_pnbinom_mu (double x, double size, double mu, int lower_tail, int log_p) {
  if (mi_isnan(x) || mi_isnan(size) || mi_isnan(mu)) return x + size + mu;
  if (!mi_isfinite(mu) || size < 0 || mu < 0) return NAN;
  dd_t odds = size <= MI_HUGE_SHAPE ? dd_div(dd_set(size, 0), dd_set(mu, 0)) : dd_set(mu, 0);
  return nb_cdf(x, size, odds, lower_tail, log_p);
}

double mi_qnbinom (double p, double size, double prob, int lower_tail, int log_p) {
  if (mi_isnan(p) || mi_isnan(size) || mi_isnan(prob)) return p + size + prob;
  if (prob == 0 && size == 0) return 0;
  if (prob <= 0 || prob > 1 || size < 0) return NAN;
  if (prob == 1 || size == 0) return 0;
  if (!mi_isfinite(size)) return nb_q(p, size, NAN, dd_set(NAN, 0), lower_tail, log_p);
  if (size > MI_HUGE_SHAPE) return mi_qnbinom_mu(p, size, size * (1 - prob) / prob, lower_tail, log_p);
  dd_t odds = dd_div(dd_set(prob, 0), dd_sum2(1, -prob));
  return nb_q(p, size, size / odds.h, odds, lower_tail, log_p);
}

double mi_qnbinom_mu (double p, double size, double mu, int lower_tail, int log_p) {
  if (mi_isnan(p) || mi_isnan(size) || mi_isnan(mu)) return p + size + mu;
  if (size == INFINITY) {              // Poisson
    if (!mi_isfinite(mu) || !(mu >= 0) || p > (log_p ? 0 : 1) || (!log_p && p < 0)) return NAN;
    if (mu == 0) return 0;
  }
  if (mu == 0 || size == 0) return 0;
  if (mu < 0 || size < 0) return NAN;
  if (!mi_isfinite(mu)) return nb_q(p, size, NAN, dd_set(NAN, 0), lower_tail, log_p);
  dd_t odds = size <= MI_HUGE_SHAPE ? dd_div(dd_set(size, 0), dd_set(mu, 0)) : dd_set(mu, 0);
  return nb_q(p, size, mu, odds, lower_tail, log_p);
}


//======================================================
// Wilcoxon's signed rank statistic.
//======================================================

size_t mi_psignrank_wlen (double n) {
  n = nearbyint(n);
  return n >= 1 && n <= MI_SIGNRANK_MAX ? (size_t) (n * (n + 1) / 4) + 1 : 1;
}

double mi_psignrank (double x, double n, int lower_tail, int log_p, double *work) {
  if (mi_isnan(x) || mi_isnan(n)) return x + n;
  n = nearbyint(n);
  if (!(n >= 1) || n > MI_SIGNRANK_MAX) return NAN;
  x = floor(x + 0.5 + 1e-7);
  double u = n * (n + 1) / 2;       // The largest sum.
  if (x < 0)  return MI_PLEFT(lower_tail, log_p);
  if (x >= u) return MI_PRIGHT(lower_tail, log_p);

  // The distribution is symmetric about u / 2: the shorter end, whose sums
  // are 0 .. m. work[j] is the chance that a random subset of 1 .. i has
  // the sum j.
  int  upper = x > u - x - 1;
  long m     = (long) (upper ? u - x - 1 : x), top = 0;
  work[0] = 1;
  for (long j = 1; j <= m; j++) work[j] = 0;
  for (long i = 1; i <= (long) n; i++) {
    top = top + i < m ? top + i : m;
    for (long j = top; j >= i; j--) work[j] = (work[j] + work[j - i]) / 2;
    for (long j = (i - 1 < m ? i - 1 : m); j >= 0; j--) work[j] /= 2;
  }
  double s = 0;
  for (long j = m; j >= 0; j--) s += work[j];
  if (upper ? !lower_tail : (lower_tail != 0)) return log_p ? log(s) : s;
  return log_p ? log1p(-s) : 1 - s;
}
