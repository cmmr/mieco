// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The classical tests with R's results: t.test(), wilcox.test(),
// kruskal.test(), cor.test() and fisher.test() (2 x 2, its p-value).
//
// Written from the tests' definitions; no code was ported, and R's source
// was not read, only its help pages and results:
//   t                 Student's; Welch (1947, Biometrika 34:28-35) with
//                     Satterthwaite's degrees of freedom.
//   Wilcoxon          Wilcoxon (1945), Mann & Whitney (1947). The variance
//                     given ties, the continuity correction and the exact
//                     p-values: Hollander & Wolfe (1973, "Nonparametric
//                     Statistical Methods", pages 27-33 and 68-75), which
//                     ?wilcox.test cites. Given ties, the exact p-value is
//                     from every choice of the ranks (or of their signs),
//                     counted as Streitberg & Roehmel do (1986, Statistical
//                     Software Newsletter 12:10-17). Differences of 0 are
//                     ranked: Pratt (1959, JASA 54:655-667); the normal
//                     approximation then: Cureton (1967, JASA 62:1068-1069).
//                     Which of R's definitions these are, and where they are
//                     none of them: plans/core_wilcoxon.md.
//   Kruskal-Wallis    Kruskal & Wallis (1952), with their correction for
//                     ties (Hollander & Wolfe, pages 115-120).
//   Correlations      Pearson's r: Student's t and Fisher's z. Spearman's
//                     rho: its exact distribution or Student's t. Kendall's
//                     tau-b: its exact distribution, or the normal with the
//                     variance given ties (Kendall 1970, "Rank Correlation
//                     Methods", chapters 3-5). Pairs in order are counted by
//                     mantel.c.
//   Fisher's          dist_finite.c.
//
// The p-values are from the core's own distributions (dist.h), which differ
// from R's in their last digits, as the statistics' sums do (sum.h).

#include "stats.h"
#include "dist_dd.h"


static int no_result (mi_test_t *out, int why) {
  out->statistic = out->df = out->p_value = out->std_err = NAN;
  out->estimate[0] = out->estimate[1] = out->conf[0] = out->conf[1] = out->ties = NAN;
  out->exact = out->tied = 0;
  return why;
}


//======================================================
// Student's t.
//======================================================

// out has the estimates, std_err and df; `diff` is the mean (or difference
// of means) that is tested against mu.
static void t_result (double diff, double mu, int alternative, double conf_level, mi_test_t *out) {
  double t = (diff - mu) / out->std_err, df = out->df;
  double lo = -INFINITY, hi = INFINITY;
  if (alternative == MI_LESS) {
    out->p_value = mi_pt(t, df, 1, 0);
    hi = t + mi_qt(conf_level, df, 1, 0);
  } else if (alternative == MI_GREATER) {
    out->p_value = mi_pt(t, df, 0, 0);
    lo = t - mi_qt(conf_level, df, 1, 0);
  } else {
    double q = mi_qt(1 - (1 - conf_level) / 2, df, 1, 0);
    out->p_value = 2 * mi_pt(-fabs(t), df, 1, 0);
    lo = t - q;
    hi = t + q;
  }
  out->statistic = t;
  out->conf[0]   = mu + lo * out->std_err;
  out->conf[1]   = mu + hi * out->std_err;
}

int mi_t_test1 (double n, double mean, double var, double mu, int alternative, double conf_level, mi_test_t *out) {
  no_result(out, 0);
  if (!(n >= 2)) return MI_TEST_FEW;
  double se = sqrt(var / n);
  if (se < 10 * DBL_EPSILON * fabs(mean)) return MI_TEST_CONSTANT;
  out->estimate[0] = mean;
  out->std_err     = se;
  out->df          = n - 1;
  t_result(mean, mu, alternative, conf_level, out);
  return MI_TEST_OK;
}

// x^4, rounded once, on every platform (C's pow() is not the same).
static double fourth (double x) {
  dd_t s = dd_prod2(x, x);
  return dd_mul(s, s).h;
}

int mi_t_test2 (double n1, double mean1, double var1, double n2, double mean2, double var2, double mu,
                int var_equal, int alternative, double conf_level, mi_test_t *out) {
  no_result(out, 0);
  double se, df;
  if (var_equal) {
    if (!(n1 >= 1 && n2 >= 1 && n1 + n2 >= 3)) return MI_TEST_FEW;
    df = n1 + n2 - 2;
    double v = 0;
    if (n1 > 1) v += (n1 - 1) * var1;
    if (n2 > 1) v += (n2 - 1) * var2;
    v /= df;
    se = sqrt(v * (1 / n1 + 1 / n2));
  } else {
    if (!(n1 >= 2 && n2 >= 2)) return MI_TEST_FEW;
    double s1 = sqrt(var1 / n1), s2 = sqrt(var2 / n2);
    se = sqrt(s1 * s1 + s2 * s2);
    df = fourth(se) / (fourth(s1) / (n1 - 1) + fourth(s2) / (n2 - 1));
  }
  if (se < 10 * DBL_EPSILON * fmax(fabs(mean1), fabs(mean2))) return MI_TEST_CONSTANT;
  out->estimate[0] = mean1;
  out->estimate[1] = mean2;
  out->std_err     = se;
  out->df          = df;
  t_result(mean1 - mean2, mu, alternative, conf_level, out);
  return MI_TEST_OK;
}

int mi_t_test (const double *x, int n, const double *y, int m, int paired, double mu, int var_equal,
               int alternative, double conf_level, double *work, mi_test_t *out) {
  if (y && !paired) {
    int k1 = 0, k2 = 0;
    for (int i = 0; i < n; i++) k1 += !mi_isnan(x[i]);
    for (int i = 0; i < m; i++) k2 += !mi_isnan(y[i]);
    return mi_t_test2(k1, mi_mean(x, (size_t) n, 1), mi_var(x, (size_t) n, 1),
                      k2, mi_mean(y, (size_t) m, 1), mi_var(y, (size_t) m, 1),
                      mu, var_equal, alternative, conf_level, out);
  }
  int k = 0;
  for (int i = 0; i < n; i++) {
    double d = y ? x[i] - y[i] : x[i];
    if (!mi_isnan(d)) work[k++] = d;
  }
  return mi_t_test1(k, mi_mean(work, (size_t) k, 0), mi_var(work, (size_t) k, 0), mu, alternative, conf_level, out);
}


//======================================================
// Wilcoxon's tests: what they are, for every binding and
// whatever R does (the owner's decisions,
// plans/core_wilcoxon.md).
//======================================================

// The p-value from a normal statistic of mean 0 before `se`, its distance
// from there shortened by 1/2 if `correct`.
static double normal_p (double z, double se, int correct, int alternative) {
  double c = !correct ? 0 : alternative == MI_GREATER ? 0.5 : alternative == MI_LESS ? -0.5
           : z > 0 ? 0.5 : (z < 0 ? -0.5 : 0);
  z = (z - c) / se;
  if (alternative == MI_LESS)    return mi_pnorm(z, 0, 1, 1, 0);
  if (alternative == MI_GREATER) return mi_pnorm(z, 0, 1, 0, 0);
  return 2 * fmin(mi_pnorm(z, 0, 1, 1, 0), mi_pnorm(z, 0, 1, 0, 0));
}

// From P(X <= x) and P(X >= x).
static double tails_p (double le, double ge, int alternative) {
  if (alternative == MI_LESS)    return le;
  if (alternative == MI_GREATER) return ge;
  return fmin(1, 2 * fmin(le, ge));
}

double mi_ranksum_p (double w, double n1, double n2, double ties, int correct, int alternative) {
  if (!(n1 >= 1 && n2 >= 1)) return NAN;
  double N = n1 + n2;
  return normal_p(w - n1 * n2 / 2, sqrt((n1 * n2 / 12) * ((N + 1) - ties / (N * (N - 1)))), correct, alternative);
}


// A value and whose it is: 1, x's; 2, y's. Of differences: the size, and 1
// above 0, 2 below.
typedef struct { double v; int side; } sided_t;

static int cmp_sided (const void *a, const void *b) {
  double x = ((const sided_t *) a)->v, y = ((const sided_t *) b)->v;
  return (x > y) - (x < y);
}

// How far apart two differences can be that are the same but for rounding,
// `top` being the largest value (in size) that went into one of them. Each
// value is within eps / 2 of itself of the number it stands for (a count's
// share of its sample's, say), and so is each subtraction's result, so a
// difference is off by up to 2 eps of `top`, two of them by 4 (and with mu, by
// a little more); 8 leaves room for values that took two or three roundings.
static double same_but_rounding (double top) { return 8 * DBL_EPSILON * top; }

static void largest (double x, double *top) {
  x = fabs(x);
  if (mi_isfinite(x) && x > *top) *top = x;
}

// Whether the sorted value v ties with `first`, the smallest of its run. A
// run is thus never wider than tol, however close together the values are
// (as it could be if each were compared with the one before it).
static int in_run (double v, double first, double tol) {
  return v == first || v - first <= tol;
}


// Of the ways to choose m of the N scores (above 0, increasing), all as
// likely: the chances of a sum of at most `sum`, and of at least that. The
// sums are counted a score at a time (the shift algorithm of Streitberg &
// Roehmel 1986), the scores less the smallest and over what divides them
// all. The scores are changed.
static int divisor (int a, int b) {
  while (b) { int t = a % b; a = b; b = t; }
  return a;
}

static size_t choice_wlen (int N, int m) {                    // Scores of at most 2 N.
  return ((size_t) m + 1) * ((size_t) m * 2 * (size_t) N + 1);
}

static void choice_tails (int *score, int N, int m, long sum, double *work, double *le, double *ge) {
  int  low = score[0], g = 0;
  long top = 0;
  for (int i = 0; i < N; i++) g = divisor(g, score[i] -= low);
  *le = *ge = 1;
  if (g == 0) return;                                         // One value: one sum.
  for (int i = 0; i < N; i++) score[i] /= g;
  sum = (sum - (long) m * low) / g;
  for (int i = N - m; i < N; i++) top += score[i];

  // Row k: how many of the ways to choose k of the scores so far have each sum.
  size_t w = (size_t) top + 1;
  for (size_t j = 0; j < ((size_t) m + 1) * w; j++) work[j] = 0;
  work[0] = 1;
  long reach = 0;                                             // No sum is larger yet.
  for (int i = 0; i < N; i++) {
    long c = score[i];
    reach = reach + c < top ? reach + c : top;
    for (int k = i + 1 < m ? i + 1 : m; k >= 1; k--) {
      const double *from = work + (size_t) (k - 1) * w;
      double       *to   = work + (size_t) k * w + c;
      for (long s = 0; s <= reach - c; s++) to[s] += from[s];
    }
  }
  const double *count = work + (size_t) m * w;
  mi_sum_t all = { 0, 0 }, lo = { 0, 0 }, hi = { 0, 0 };
  for (long s = 0; s <= top; s++) {
    mi_sum_add(&all, count[s]);
    if (s <= sum) mi_sum_add(&lo, count[s]);
    if (s >= sum) mi_sum_add(&hi, count[s]);
  }
  *le = mi_sum_div(lo, mi_sum_get(all));
  *ge = mi_sum_div(hi, mi_sum_get(all));
}

// The same for any number of the N scores (N < MI_EXACT_SIZE, so that the
// counts, up to 2^N, are exact): V's, each difference above or below 0.
static size_t signs_wlen (int N) { return (size_t) N * ((size_t) N + 1) + 1; }

static void signs_tails (const int *score, int N, long sum, double *work, double *le, double *ge) {
  long top = 0;
  work[0] = 1;
  for (int i = 0; i < N; i++) {
    long c = score[i];
    for (long s = top + 1; s <= top + c; s++) work[s] = 0;
    top += c;
    for (long s = top; s >= c; s--) work[s] += work[s - c];
  }
  double all = 0, lo = 0, hi = 0;
  for (long s = 0; s <= top; s++) {
    all += work[s];
    if (s <= sum) lo += work[s];
    if (s >= sum) hi += work[s];
  }
  *le = lo / all;
  *ge = hi / all;
}


// The same where zeros are ranked below the K others (K < MI_EXACT_SIZE)
// and there may be any number of them: a rank is 2 `zeros` and its place
// among the others (both doubled), so V is known from how many differences
// are above 0 and the sum of their places, whose counts together need a
// table of the size that K asks, whatever the number of pairs.
static size_t places_wlen (int K) { return ((size_t) K + 1) * ((size_t) K * ((size_t) K + 1) + 1); }

static void places_tails (const int *score, int K, long zeros, long sum, double *work, double *le, double *ge) {
  long   w = (long) K * (K + 1) + 1, top = 0;
  size_t len = places_wlen(K);
  for (size_t i = 0; i < len; i++) work[i] = 0;
  work[0] = 1;
  for (int i = 0; i < K; i++) {
    long c = score[i] - 2 * zeros;
    for (int u = i; u >= 0; u--) {
      const double *from = work + (size_t) u * (size_t) w;
      double       *to   = work + ((size_t) u + 1) * (size_t) w;
      for (long t = top; t >= 0; t--) to[t + c] += from[t];
    }
    top += c;
  }
  double all = 0, lo = 0, hi = 0;
  for (int u = 0; u <= K; u++) for (long t = 0; t <= top; t++) {
    double n = work[(size_t) u * (size_t) w + (size_t) t];
    long   v = 2 * zeros * u + t;
    all += n;
    if (v <= sum) lo += n;
    if (v >= sum) hi += n;
  }
  *le = lo / all;
  *ge = hi / all;
}


// P(W <= w) and P(W >= w) without ties. `keep` (MI_RANKSUM_KEEP): the sizes,
// and the chances of W's lower half for them.
static void untied_tails (double w, int n1, int n2, double *keep, double *le, double *ge) {
  if (keep[0] != n1 || keep[1] != n2) {
    keep[0] = n1;
    keep[1] = n2;
    mi_wilcox_chances(n1, n2, ((long) n1 * n2 - 1) / 2, keep + 2);
  }
  *le = mi_wilcox_tail(keep + 2, w,     n1, n2, 1, 0);
  *ge = mi_wilcox_tail(keep + 2, w - 1, n1, n2, 0, 0);
}

static int below_exact (int n) { return n < MI_EXACT_SIZE ? n : MI_EXACT_SIZE - 1; }

static size_t ints_wlen (size_t n) { return (n * sizeof(int) + sizeof(double) - 1) / sizeof(double); }

static size_t sided_wlen (size_t n) { return n * (sizeof(sided_t) / sizeof(double)) + ints_wlen(n); }

size_t mi_ranksum_wlen (int n1, int n2) {
  int    a = below_exact(n1), b = below_exact(n2);
  size_t e = choice_wlen(a + b, a < b ? a : b);
  return sided_wlen((size_t) n1 + (size_t) n2) + (e > MI_RANKSUM_KEEP ? e : MI_RANKSUM_KEEP);
}

int mi_ranksum_test (const double *x, int nx, const double *y, int ny, double mu, int exact, int correct,
                     int alternative, double *keep, double *work, mi_test_t *out) {
  no_result(out, 0);
  sided_t *v = (sided_t *) work;
  int      n1 = 0, N = 0;
  double   top = fabs(mu);
  for (int i = 0; i < nx; i++) if (!mi_isnan(x[i] - mu)) { v[N].v = x[i] - mu; v[N++].side = 1; largest(x[i], &top); }
  n1 = N;
  for (int i = 0; i < ny; i++) if (!mi_isnan(y[i]))      { v[N].v = y[i];      v[N++].side = 2; largest(y[i], &top); }
  int n2 = N - n1;
  if (n1 < 1 || n2 < 1) return MI_TEST_FEW;
  qsort(v, (size_t) N, sizeof(sided_t), cmp_sided);

  // The ranks, doubled (a tie's average can be a half). Values as they were
  // given tie if they are equal.
  int    *rank = (int *) (work + (size_t) N * (sizeof(sided_t) / sizeof(double)));
  double *rest = work + sided_wlen((size_t) N);
  double  tol  = mu != 0 ? same_but_rounding(top) : 0, ties = 0, r1 = 0;
  for (int i = 0; i < N; ) {
    int j = i + 1;
    while (j < N && in_run(v[j].v, v[i].v, tol)) j++;
    double t = j - i;
    ties += t * t * t - t;
    for (int k = i; k < j; k++) {
      rank[k] = i + 1 + j;
      if (v[k].side == 1) r1 += rank[k];
    }
    i = j;
  }
  double w = r1 / 2 - (double) n1 * ((double) n1 + 1) / 2;
  out->statistic = w;
  out->ties      = ties;
  out->tied      = ties > 0;
  out->exact     = exact && n1 < MI_EXACT_SIZE && n2 < MI_EXACT_SIZE;
  if (ties == (double) N * N * N - N) {                       // Every value the same: W is what it must be,
    out->p_value = 1;                                         // at any size (the approximation's variance is 0).
    return MI_TEST_OK;
  }
  if (!out->exact) {
    out->p_value = mi_ranksum_p(w, n1, n2, ties, correct, alternative);
    return MI_TEST_OK;
  }
  double le, ge;
  if (!out->tied) {
    if (!keep) { keep = rest; keep[0] = 0; }
    untied_tails(w, n1, n2, keep, &le, &ge);
  } else if (n1 <= n2) {
    choice_tails(rank, N, n1, (long) r1, rest, &le, &ge);
  } else {                                                    // y's ranks, the fewer: small where x's are large.
    choice_tails(rank, N, n2, (long) N * (N + 1) - (long) r1, rest, &ge, &le);
  }
  out->p_value = tails_p(le, ge, alternative);
  return MI_TEST_OK;
}


size_t mi_signrank_wlen (int n) {
  return sided_wlen((size_t) n) + (n < MI_EXACT_SIZE ? signs_wlen(n) : places_wlen(MI_EXACT_SIZE - 1));
}

int mi_signrank_test (const double *x, const double *y, int nx, double mu, int exact, int correct,
                      int alternative, double *work, mi_test_t *out) {
  no_result(out, 0);
  sided_t *v = (sided_t *) work;
  int      n = 0;
  double   top = fabs(mu);
  for (int i = 0; i < nx; i++) {
    double d = y ? x[i] - y[i] - mu : x[i] - mu;
    if (mi_isnan(d)) continue;
    v[n].v      = fabs(d);
    v[n++].side = d > 0 ? 1 : 2;
    largest(x[i], &top);
    if (y) largest(y[i], &top);
  }
  if (n < 1) return MI_TEST_FEW;
  qsort(v, (size_t) n, sizeof(sided_t), cmp_sided);

  // The ranks of the sizes, doubled. 0 is the first of the first run: a
  // difference that only rounding keeps from 0 is one. The zeros have their
  // ranks, as the others do, but are on neither side.
  int    *rank  = (int *) (work + (size_t) n * (sizeof(sided_t) / sizeof(double)));
  double *rest  = work + sided_wlen((size_t) n);
  double  tol   = y || mu != 0 ? same_but_rounding(top) : 0, v2 = 0, ties = 0, each = 0;
  int     zeros = 0;
  while (zeros < n && in_run(v[zeros].v, 0, tol)) zeros++;
  for (int i = zeros; i < n; ) {
    int    j  = i + 1;
    double up = 0;
    while (j < n && in_run(v[j].v, v[i].v, tol)) j++;
    for (int k = i; k < j; k++) {
      rank[k] = i + 1 + j;
      if (v[k].side == 1) { up++; v2 += rank[k]; }
    }
    double t = j - i, down = t - up;
    ties += t * t * t - t;
    each += (up * up * up - up) + (down * down * down - down);
    i = j;
  }
  double N = n, z = zeros;
  out->statistic = v2 / 2;
  out->tied      = zeros > 0 || ties > 0;
  out->ties      = each + (z * z * z - z);
  // Exact with fewer than MI_EXACT_SIZE differences other than 0, however
  // many the zeros: the normal approximation is of a sum of that few terms
  // (4 of 60 pairs differing, all one way: 0.046 by it, 0.125 exactly).
  out->exact     = exact && n - zeros < MI_EXACT_SIZE;
  if (zeros == n) {                                           // V is 0, whatever the signs.
    out->p_value = 1;
  } else if (out->exact) {
    double le, ge;
    if (n < MI_EXACT_SIZE) signs_tails(rank + zeros, n - zeros, (long) v2, rest, &le, &ge);
    else                   places_tails(rank + zeros, n - zeros, zeros, (long) v2, rest, &le, &ge);
    out->p_value = tails_p(le, ge, alternative);
  } else {
    // Each rank r left counts r or 0, as likely: V's mean is half their sum, its
    // variance a quarter of the sum of their squares (Pratt 1959; Cureton
    // 1967): 1 .. n's less 1 .. z's, and less (t^3 - t) / 12 for each tie of t.
    double mean = (N * (N + 1) - z * (z + 1)) / 4;
    double var  = (N * (N + 1) * (2 * N + 1) - z * (z + 1) * (2 * z + 1)) / 24 - ties / 48;
    out->p_value = normal_p(out->statistic - mean, sqrt(var), correct, alternative);
  }
  return MI_TEST_OK;
}


size_t mi_wilcox_test_wlen (int n, int m) {
  size_t a = mi_signrank_wlen(n), b = mi_ranksum_wlen(n, m);
  return a > b ? a : b;
}

int mi_wilcox_test (const double *x, int n, const double *y, int m, int paired, double mu, int exact, int correct,
                    int alternative, double *work, mi_test_t *out) {
  return y && !paired ? mi_ranksum_test(x, n, y, m, mu, exact, correct, alternative, NULL, work, out)
                      : mi_signrank_test(x, y, n, mu, exact, correct, alternative, work, out);
}


//======================================================
// Kruskal and Wallis's.
//======================================================
size_t mi_kruskal_test_wlen (int n, int k) {
  return 3 * (size_t) n + 2 * (size_t) k + 1;
}

int mi_kruskal_test (const double *x, const int *group, int n, int k, double *work, mi_test_t *out) {
  no_result(out, 0);
  double *value = work, *rank = value + n, *sum = rank + 2 * (size_t) n, *size = sum + k;
  int     N = 0, used = 0;
  for (int i = 0; i < n; i++)
    if (!mi_isnan(x[i]) && group[i] >= 0 && group[i] < k) value[N++] = x[i];
  double ties = mi_rank(value, N, MI_TIES_AVERAGE, rank, (int *) (rank + n));
  for (int g = 0; g < k; g++) sum[g] = size[g] = 0;
  for (int i = 0, j = 0; i < n; i++) {
    if (mi_isnan(x[i]) || group[i] < 0 || group[i] >= k) continue;
    sum[group[i]]  += rank[j++];
    size[group[i]] += 1;
  }
  for (int g = 0; g < k; g++) {
    if (size[g] == 0) continue;
    sum[used++] = sum[g] * sum[g] / size[g];
  }
  if (N < 2 || used < 2) return MI_TEST_FEW;
  double s = mi_sum(sum, (size_t) used, 0), m = N;
  out->statistic = (12 * s / (m * (m + 1)) - 3 * (m + 1)) / (1 - ties / (m * m * m - m));
  out->df        = used - 1;
  out->p_value   = mi_pchisq(out->statistic, out->df, 0, 0);
  return MI_TEST_OK;
}


//======================================================
// Correlations.
//======================================================
size_t mi_cor_test_wlen (int n, int method) {
  size_t e = method == MI_KENDALL && n < MI_EXACT_SIZE ? mi_pkendall_wlen(n)
           : method == MI_SPEARMAN ? mi_pspearman_wlen(n) : 1;
  return 6 * (size_t) n + 1 + e;
}

static void pearson_test (const double *x, const double *y, int n, int alternative, double conf_level, mi_test_t *out) {
  double r = mi_cor(x, y, (size_t) n), df = n - 2;
  double t = sqrt(df) * r / sqrt(1 - r * r);
  out->estimate[0] = r;
  out->statistic   = t;
  out->df          = df;
  out->p_value     = alternative == MI_LESS    ? mi_pt(t, df, 1, 0)
                   : alternative == MI_GREATER ? mi_pt(t, df, 0, 0)
                   : 2 * fmin(mi_pt(t, df, 1, 0), mi_pt(t, df, 0, 0));
  if (n < 4) return;
  double z  = atanh(r), se = 1 / sqrt((double) n - 3);
  double q  = se * mi_qnorm(alternative == MI_TWO_SIDED ? (1 + conf_level) / 2 : conf_level, 0, 1, 1, 0);
  out->conf[0] = alternative == MI_LESS    ? -1 : tanh(z - q);
  out->conf[1] = alternative == MI_GREATER ?  1 : tanh(z + q);
}

static void spearman_test (const double *rx, const double *ry, int n, int tied, int exact, int alternative,
                           double *work, mi_test_t *out) {
  double N = n, r = mi_cor(rx, ry, (size_t) n), all = N * N * N - N;
  double s = all * (1 - r) / 6;              // The sum of the squared differences, without ties.
  out->estimate[0] = r;
  out->statistic   = s;
  if (mi_isnan(r)) return;
  if (exact && !tied && n <= MI_SPEARMAN_MAX) {
    s = nearbyint(s);
    // A small sum is a large rho.
    double ge = mi_pspearman(s, n, 1, work), le = mi_pspearman(s - 1, n, 0, work);
    out->p_value = tails_p(le, ge, alternative);
    out->exact   = 1;
    return;
  }
  double t = r / sqrt((1 - r * r) / (N - 2));
  double le = mi_pt(t, N - 2, 1, 0), ge = mi_pt(t, N - 2, 0, 0);
  out->p_value = tails_p(le, ge, alternative);
}

static void kendall_test (const double *rx, const double *ry, int n, double tx, double ty, int exact, int alternative,
                          double *work, mi_test_t *out) {
  // y's ranks (doubled) in x's order, pairs that tie in both together.
  int     *o = (int *) work, *seq = o + n, *buf = seq + n;
  mi_key_t keys[2] = { { rx, NULL, 0 }, { ry, NULL, 0 } };
  double   N = n, pairs = N * (N - 1) / 2, in_x = 0, in_y = 0, both = 0;
  mi_order(keys, 2, n, o, seq);
  for (int i = 0; i < n; ) {
    int j = i + 1;
    for (; j < n && rx[o[j]] == rx[o[i]]; j++) { }
    in_x += (double) (j - i) * (j - i - 1) / 2;
    for (int k = i; k < j; k++) seq[k] = (int) (2 * ry[o[k]]);
    both += kendall_tied_sorted(seq + i, (size_t) (j - i));
    i = j;
  }
  double against = (double) kendall_sort_count(seq, buf, (size_t) n);
  in_y = kendall_tied_sorted(seq, (size_t) n);

  double score = pairs - in_x - in_y + both - 2 * against;    // Pairs in order, less those against it.
  double r = 2 * score / (sqrt(2 * (pairs - in_x)) * sqrt(2 * (pairs - in_y)));
  if (r > 1)  r = 1;
  if (r < -1) r = -1;
  out->estimate[0] = pairs > in_x && pairs > in_y ? r : MI_NA_REAL;
  if (mi_isnan(out->estimate[0])) return;
  if (exact && tx == 0 && ty == 0 && n < MI_EXACT_SIZE) {
    double c = pairs - against, *rest = work + 2 * (size_t) n;
    out->statistic = c;
    out->p_value   = tails_p(mi_pkendall(c, n, 1, rest), mi_pkendall(c - 1, n, 0, rest), alternative);
    out->exact     = 1;
    return;
  }

  // The variance of the score, given each side's ties (runs of t values).
  // Their sums of t (t - 1); of t (t - 1) (t - 2), which is t^3 - t less
  // 3 t (t - 1); and of t (t - 1) (2 t + 5), 2 (t^3 - t) + 3 t (t - 1).
  double x2 = 2 * in_x, y2 = 2 * in_y, x3 = tx - 3 * x2, y3 = ty - 3 * y2;
  double v = (N * (N - 1) * (2 * N + 5) - (2 * tx + 3 * x2) - (2 * ty + 3 * y2)) / 18 +
             x2 * y2 / (2 * N * (N - 1)) + (n > 2 ? x3 * y3 / (9 * N * (N - 1) * (N - 2)) : 0);
  out->statistic = score / sqrt(v);
  out->p_value   = normal_p(score, sqrt(v), 0, alternative);
}

int mi_cor_test (const double *x, const double *y, int n, int method, int exact, int alternative,
                 double conf_level, double *work, mi_test_t *out) {
  no_result(out, 0);
  double *a = work, *b = a + n, *rest = b + n;
  int     k = 0;
  for (int i = 0; i < n; i++) {
    if (mi_isnan(x[i]) || mi_isnan(y[i])) continue;
    a[k]   = x[i];
    b[k++] = y[i];
  }
  if (k < (method == MI_PEARSON ? 3 : 2)) return MI_TEST_FEW;
  if (method == MI_PEARSON) {
    pearson_test(a, b, k, alternative, conf_level, out);
    return MI_TEST_OK;
  }
  // Ranks in place of the values.
  double tx = mi_rank(a, k, MI_TIES_AVERAGE, rest, (int *) (rest + k));
  memcpy(a, rest, (size_t) k * sizeof(double));
  double ty = mi_rank(b, k, MI_TIES_AVERAGE, rest, (int *) (rest + k));
  memcpy(b, rest, (size_t) k * sizeof(double));
  if (method == MI_SPEARMAN) spearman_test(a, b, k, tx > 0 || ty > 0, exact, alternative, rest, out);
  else                       kendall_test(a, b, k, tx, ty, exact, alternative, rest, out);
  return MI_TEST_OK;
}


double mi_fisher_p (double a, double b, double c, double d, int alternative) {
  // a of the a + b in the first row, of the a + c in the first column.
  if (alternative == MI_LESS)    return mi_phyper(a, a + c, b + d, a + b, 1, 0);
  if (alternative == MI_GREATER) return mi_phyper(a - 1, a + c, b + d, a + b, 0, 0);
  return mi_hyper_two_sided(a, a + c, b + d, a + b);
}
