// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Distributions over finitely many values: the binomial, the
// hypergeometric, and the exact null distributions of Wilcoxon's rank sum,
// Kendall's and Spearman's statistics without ties.
//
// Written from the mathematics (no code was ported):
//   binomial        P(X <= k) is the upper tail of a beta(k + 1, n - k) at
//                   prob (Abramowitz & Stegun 26.5.24): dist_beta.c.
//   hypergeometric  the first term of the shorter tail from log-gammas in
//                   two doubles (dist_dd.c), the others by the ratio of one
//                   term to the next.
//   rank sum        the counts are the coefficients of the Gaussian binomial
//                   prod_{i = 1 .. m} (1 - q^(n + i)) / (1 - q^i) (Andrews
//                   1976, "The Theory of Partitions", theorem 3.1), a factor
//                   at a time, each scaled so that they are probabilities.
//                   (Within 2e-15 of exact counts for sides to 200.)
//   Kendall         the counts of the permutations of n by their inversions,
//                   from those of n - 1 (Kendall 1938, Biometrika 30:81-93).
//   Spearman        every assignment of the ranks, by which of them are used
//                   and the sum of squares so far.

#include "dist.h"
#include "dist_dd.h"


//======================================================
// The binomial.
//======================================================
double mi_pbinom (double x, double n, double prob, int lower_tail, int log_p) {
  if (mi_isnan(x) || mi_isnan(n) || mi_isnan(prob)) return x + n + prob;
  if (!mi_isfinite(n) || fabs(n - nearbyint(n)) > 1e-7 * (fabs(n) > 1 ? fabs(n) : 1)) return NAN;
  n = nearbyint(n);
  if (n < 0 || prob < 0 || prob > 1) return NAN;
  if (x < 0) return MI_PLEFT(lower_tail, log_p);
  x = floor(x + 1e-7);
  if (x >= n) return MI_PRIGHT(lower_tail, log_p);
  return mi_pbeta(prob, x + 1, n - x, !lower_tail, log_p);
}


//======================================================
// The hypergeometric: x white balls among k drawn from m
// white and n black.
//======================================================
static dd_t log_factorial (double x) {
  return dd_lgamma(dd_sum2(x, 1));
}

static dd_t log_choose (double n, double k) {
  return dd_sub(log_factorial(n), dd_add(log_factorial(k), log_factorial(n - k)));
}

// The logarithm of P(X = x), x possible.
static dd_t log_hyper (double x, double m, double n, double k) {
  return dd_sub(dd_add(log_choose(m, x), log_choose(n, k - x)), log_choose(m + n, k));
}

// 0 if they are not the numbers of anything.
static int hyper_numbers (double *m, double *n, double *k) {
  if (!mi_isfinite(*m) || !mi_isfinite(*n) || !mi_isfinite(*k)) return 0;
  *m = nearbyint(*m);
  *n = nearbyint(*n);
  *k = nearbyint(*k);
  return *m >= 0 && *n >= 0 && *k >= 0 && *k <= *m + *n;
}

double mi_dhyper (double x, double m, double n, double k, int give_log) {
  if (mi_isnan(x) || mi_isnan(m) || mi_isnan(n) || mi_isnan(k)) return x + m + n + k;
  if (!hyper_numbers(&m, &n, &k)) return NAN;
  if (x < 0 || fabs(x - nearbyint(x)) > 1e-7 * (x > 1 ? x : 1)) return MI_P0(give_log);
  x = nearbyint(x);
  if (x < k - n || x > k || x > m) return MI_P0(give_log);
  if (m == 0 || n == 0 || k == 0 || k == m + n) return MI_P1(give_log);
  dd_t e = log_hyper(x, m, n, k);
  return give_log ? e.h : mi_exp_dd(e, 1);
}

double mi_phyper (double x, double m, double n, double k, int lower_tail, int log_p) {
  if (mi_isnan(x) || mi_isnan(m) || mi_isnan(n) || mi_isnan(k)) return x + m + n + k;
  if (!hyper_numbers(&m, &n, &k)) return NAN;
  x = floor(x + 1e-7);
  if (x < 0 || x < k - n)  return MI_PLEFT(lower_tail, log_p);
  if (x >= k || x >= m)    return MI_PRIGHT(lower_tail, log_p);

  mi_tails_t t;
  double r = 1, s = 1;
  t.upper = x >= k * (m / (m + n));
  if (t.upper) {
    x++;
    t.e = log_hyper(x, m, n, k);
    for (double i = x; i < k && i < m && r > s * 1e-18; i++) {
      r *= (m - i) / (i + 1) * ((k - i) / (n - k + i + 1));
      s += r;
    }
  } else {
    t.e = log_hyper(x, m, n, k);
    for (double i = x; i > 0 && i > k - n && r > s * 1e-18; i--) {
      r *= i / (m - i + 1) * ((n - k + i) / (k - i + 1));
      s += r;
    }
  }
  t.f     = s;
  t.tail  = mi_exp_dd(t.e, s);
  t.other = 1 - t.tail;
  t.slope = 0;
  return mi_tail_value(&t, lower_tail, log_p);
}

// The two-sided p-value of Fisher's exact test: the chance of every x no
// likelier than this one (to a relative 1e-7, so that x that are as likely
// but for rounding count, as R's fisher.test() has it).
double mi_hyper_two_sided (double x, double m, double n, double k) {
  if (mi_isnan(x) || !hyper_numbers(&m, &n, &k)) return NAN;
  double lo = k > n ? k - n : 0, hi = k < m ? k : m;
  if (!(x >= lo && x <= hi)) return NAN;
  if (lo == hi) return 1;
  double bar  = log_hyper(x, m, n, k).h + 1e-7;
  double mode = floor((k + 1) * ((m + 1) / (m + n + 2)));
  if (mode < lo) mode = lo;
  if (mode > hi) mode = hi;
  if (log_hyper(mode, m, n, k).h <= bar) return 1;

  // The chances fall away on both sides of the mode: a is the last below it
  // that counts, or lo - 1; b the first above it, or hi + 1.
  double a = lo - 1, b = hi + 1;
  for (double top = mode; top - a > 1; ) {
    double i = floor((a + top) / 2);
    if (log_hyper(i, m, n, k).h <= bar) a = i; else top = i;
  }
  for (double low = mode; b - low > 1; ) {
    double i = floor((b + low) / 2);
    if (log_hyper(i, m, n, k).h <= bar) b = i; else low = i;
  }
  double p = 0;
  if (a >= lo) p += mi_phyper(a, m, n, k, 1, 0);
  if (b <= hi) p += mi_phyper(b - 1, m, n, k, 0, 0);
  return p < 1 ? p : 1;
}


//======================================================
// Counts of a symmetric statistic of 0 .. top: P(X <= x),
// or P(X > x), from the chances work[0 .. min(x, top - x
// - 1)] of its shorter end.
//======================================================
static double end_value (const double *work, double x, double top, int lower_tail, int log_p) {
  int    upper = x > top - x - 1;
  double s     = 0;
  for (long j = (long) (upper ? top - x - 1 : x); j >= 0; j--) s += work[j];
  if (upper ? !lower_tail : (lower_tail != 0)) return log_p ? log(s) : s;
  return log_p ? log1p(-s) : 1 - s;
}


size_t mi_pwilcox_wlen (double m, double n) {
  m = nearbyint(m);
  n = nearbyint(n);
  return m > 0 && n > 0 && m * n <= MI_WILCOX_MAX ? (size_t) (m * n / 2) + 1 : 1;
}

void mi_wilcox_chances (double m, double n, long u, double *work) {
  if (m > n) { double t = m; m = n; n = t; }
  work[0] = 1;
  for (long j = 1; j <= u; j++) work[j] = 0;
  for (long i = 1; i <= (long) m; i++) {
    long   ni = (long) n + i;
    double f  = (double) i / (double) ni;
    for (long j = u; j >= ni; j--) work[j] -= work[j - ni];
    for (long j = i; j <= u; j++)  work[j] += work[j - i];
    for (long j = 0; j <= u; j++)  work[j] *= f;
  }
}

double mi_wilcox_tail (const double *chances, double x, double m, double n, int lower_tail, int log_p) {
  double top = m * n;
  if (x < 0)    return MI_PLEFT(lower_tail, log_p);
  if (x >= top) return MI_PRIGHT(lower_tail, log_p);
  return end_value(chances, x, top, lower_tail, log_p);
}

double mi_pwilcox (double x, double m, double n, int lower_tail, int log_p, double *work) {
  if (mi_isnan(x) || mi_isnan(m) || mi_isnan(n)) return x + m + n;
  m = nearbyint(m);
  n = nearbyint(n);
  if (!(m > 0 && n > 0 && m * n <= MI_WILCOX_MAX)) return NAN;
  x = floor(x + 1e-7);
  double top = m * n;
  if (x >= 0 && x < top) mi_wilcox_chances(m, n, (long) (x > top - x - 1 ? top - x - 1 : x), work);
  return mi_wilcox_tail(work, x, m, n, lower_tail, log_p);
}


// `work`: two rows of the counts.
size_t mi_pkendall_wlen (int n) {
  return n > 1 ? (size_t) n * (size_t) (n - 1) / 2 + 2 : 2;
}

double mi_pkendall (double x, int n, int lower_tail, double *work) {
  if (mi_isnan(x) || n < 2) return NAN;
  double top = (double) n * (n - 1) / 2;
  x = floor(x + 1e-7);
  if (x < 0)    return MI_PLEFT(lower_tail, 0);
  if (x >= top) return MI_PRIGHT(lower_tail, 0);
  long u = (long) (x > top - x - 1 ? top - x - 1 : x);
  double *now = work, *next = work + u + 1;
  now[0] = 1;
  for (long j = 1; j <= u; j++) now[j] = 0;
  for (int i = 2; i <= n; i++) {
    // The i-th value adds 0 .. i - 1 inversions, each as likely.
    for (long j = 0; j <= u; j++) {
      double s = 0;
      for (long k = j < i ? 0 : j - i + 1; k <= j; k++) s += now[k];
      next[j] = s / i;
    }
    double *t = now; now = next; next = t;
  }
  return end_value(now, x, top, lower_tail, 0);
}


size_t mi_pspearman_wlen (int n) {
  return n < 2 || n > MI_SPEARMAN_MAX ? 1 : ((size_t) 1 << n) * (size_t) ((n * n * n - n) / 6 + 1);
}

double mi_pspearman (double s, int n, int lower_tail, double *work) {
  if (mi_isnan(s) || n < 2 || n > MI_SPEARMAN_MAX) return NAN;
  int top = (n * n * n - n) / 6, w = top + 1;
  s = floor(s / 2 + 1e-7);                      // The sum of squares is even.
  if (s < 0)    return MI_PLEFT(lower_tail, 0);
  if (s >= top) return MI_PRIGHT(lower_tail, 0);

  // Row `used`, a set of c ranks: how many ways the first c values can have
  // them, by the sum so far of (d^2 + d) / 2, d a value's difference of
  // ranks. These are whole numbers, none below 0, and as the differences add
  // up to 0, all n of them make half the sum of squares.
  int    full = 1 << n;
  double all  = 1;
  for (int k = 2; k <= n; k++) all *= k;
  for (size_t k = 0; k < (size_t) full * (size_t) w; k++) work[k] = 0;
  work[0] = 1;
  for (int used = 0; used < full - 1; used++) {
    int c = 0;
    for (int b = used; b; b &= b - 1) c++;
    const double *from = work + (size_t) used * (size_t) w;
    for (int r = 0; r < n; r++) {
      if (used >> r & 1) continue;
      int     d  = c - r, add = (d * d + d) / 2;
      double *to = work + (size_t) (used | 1 << r) * (size_t) w;
      for (int j = 0; j + add <= top; j++) to[j + add] += from[j];
    }
  }
  const double *counts = work + (size_t) (full - 1) * (size_t) w;
  double p = 0;
  if (lower_tail) for (int j = 0; j <= (int) s; j++) p += counts[j];
  else            for (int j = (int) s + 1; j <= top; j++) p += counts[j];
  return p / all;
}
