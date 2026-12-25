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
//                     ?wilcox.test cites. Given ties, the distribution over
//                     every choice of the ranks (or of their signs, zeros
//                     ranked too: Pratt 1959), as R has it from 4.6 on.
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
// from R's in their last digits; the statistics have R's bits where
// plans/core_stats.md says so.

#include "stats.h"
#include "dist_dd.h"


static int no_result (mi_test_t *out, int why) {
  out->statistic = out->df = out->p_value = out->std_err = NAN;
  out->estimate[0] = out->estimate[1] = out->conf[0] = out->conf[1] = NAN;
  out->exact = 0;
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
// Wilcoxon's tests.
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

double mi_ranksum_p (double w, double n1, double n2, double ties, int exact, int correct, int alternative, double *work) {
  if (!(n1 >= 1 && n2 >= 1)) return NAN;
  if (exact && ties == 0 && n1 < MI_EXACT_SIZE && n2 < MI_EXACT_SIZE)
    return tails_p(alternative == MI_GREATER ? 1 : mi_pwilcox(w, n1, n2, 1, 0, work),
                   alternative == MI_LESS    ? 1 : mi_pwilcox(w - 1, n1, n2, 0, 0, work), alternative);
  double N = n1 + n2;
  return normal_p(w - n1 * n2 / 2, sqrt((n1 * n2 / 12) * ((N + 1) - ties / (N * (N - 1)))), correct, alternative);
}

double mi_signrank_p (double v, double n, double ties, int exact, int correct, int alternative, double *work) {
  if (!(n >= 1)) return NAN;
  if (exact && ties == 0 && n < MI_EXACT_SIZE)
    return tails_p(alternative == MI_GREATER ? 1 : mi_psignrank(v, n, 1, 0, work),
                   alternative == MI_LESS    ? 1 : mi_psignrank(v - 1, n, 0, 0, work), alternative);
  return normal_p(v - n * (n + 1) / 4, sqrt(n * (n + 1) * (2 * n + 1) / 24 - ties / 48), correct, alternative);
}

// Of the subsets of the N scores (above 0, increasing) that have m members
// (any number, if m < 0), all as likely: the chances of a sum of at most
// `sum`, and of at least that.
static size_t subset_rows (int m) { return m < 0 ? 1 : (size_t) m + 1; }

static void subset_tails (const int *score, int N, int m, long sum, double *work, double *le, double *ge) {
  long top = 0;                              // The largest sum.
  for (int i = m < 0 ? 0 : N - m; i < N; i++) top += score[i];
  size_t w = (size_t) top + 1, rows = subset_rows(m);
  for (size_t k = 0; k < rows * w; k++) work[k] = 0;
  work[0] = 1;
  long so_far = 0;                           // No sum is larger yet.
  for (int i = 0; i < N; i++) {
    long c = score[i];
    so_far = so_far + c < top ? so_far + c : top;
    for (int k = m < 0 ? 0 : (i + 1 < m ? i + 1 : m); k >= (m < 0 ? 0 : 1); k--) {
      const double *from = work + (size_t) (m < 0 ? 0 : k - 1) * w;
      double       *to   = work + (size_t) k * w;
      for (long s = so_far; s >= c; s--) to[s] += from[s - c];
    }
  }
  const double *count = work + (rows - 1) * w;
  double below = 0, above = 0;
  for (long s = 0; s < sum && s <= top; s++) below += count[s];
  for (long s = top; s > sum; s--)           above += count[s];
  double at = sum >= 0 && sum <= top ? count[sum] : 0, all = below + at + above;
  *le = (below + at) / all;
  *ge = (above + at) / all;
}

// Scores are doubled ranks, at most 2 N.
static size_t subset_wlen (int N, int m) {
  return subset_rows(m) * ((size_t) (m < 0 ? N : m) * 2 * (size_t) N + 1);
}

size_t mi_wilcox_test_wlen (int n, int m, int exact) {
  size_t N = (size_t) n + (size_t) m, e = 1, s;
  if (exact) {
    int a = n < MI_EXACT_SIZE ? n : MI_EXACT_SIZE - 1, b = m < MI_EXACT_SIZE ? m : MI_EXACT_SIZE - 1;
    s = mi_pwilcox_wlen(a, b);
    if (s > e) e = s;
    s = mi_psignrank_wlen(a);
    if (s > e) e = s;
    if (exact == MI_EXACT_ANY) {
      s = subset_wlen(a + b, a < b ? a : b);
      if (s > e) e = s;
      s = subset_wlen(a, -1);
      if (s > e) e = s;
    }
  }
  return 4 * N + 4 + e;
}

static int signed_rank_test (double *d, int k, int exact, int correct, int alternative,
                             double *work, mi_test_t *out) {
  // Ranks of the sizes, zeros' first.
  double *size = work, *rank = size + k, *rest = rank + 2 * (size_t) k;
  int    *o = (int *) (rank + k), zeros = 0;
  for (int i = 0; i < k; i++) {
    size[i] = fabs(d[i]);
    zeros  += d[i] == 0;
  }
  if (k < 1) return MI_TEST_FEW;
  double ties = mi_rank(size, k, MI_TIES_AVERAGE, rank, o);
  double z    = zeros;
  ties -= z * z * z - z;

  if (exact == MI_EXACT_ANY && k < MI_EXACT_SIZE && (zeros || ties > 0)) {
    // V of the ranks with the zeros among them.
    int    *score = (int *) size, m = 0;
    double  v = 0, le, ge;
    long    s = 0;
    for (int i = 0; i < k; i++) if (d[i] > 0) { v += rank[i]; s += (long) (2 * rank[i]); }
    for (int i = zeros; i < k; i++) score[m++] = (int) (2 * rank[o[i]]);
    if (m > 0) subset_tails(score, m, -1, s, rest, &le, &ge);
    else       le = ge = 1;
    out->statistic = v;
    out->p_value   = tails_p(le, ge, alternative);
    out->exact     = 1;
    return MI_TEST_OK;
  }
  if (k == zeros) return MI_TEST_FEW;
  double v = 0;
  for (int i = 0; i < k; i++) if (d[i] > 0) v += rank[i] - zeros;
  int ex = exact && zeros == 0;
  out->statistic = v;
  out->p_value   = mi_signrank_p(v, k - zeros, ties, ex, correct, alternative, rest);
  out->exact     = ex && ties == 0 && k < MI_EXACT_SIZE;
  return MI_TEST_OK;
}

int mi_wilcox_test (const double *x, int n, const double *y, int m, int paired, double mu, int exact, int correct,
                    int alternative, double *work, mi_test_t *out) {
  no_result(out, 0);
  int k = 0;
  if (!y || paired) {
    for (int i = 0; i < n; i++) {
      double d = y ? x[i] - y[i] - mu : x[i] - mu;
      if (!mi_isnan(d)) work[k++] = d;
    }
    return signed_rank_test(work, k, exact, correct, alternative, work + k, out);
  }

  for (int i = 0; i < n; i++) if (!mi_isnan(x[i])) work[k++] = x[i] - mu;
  int n1 = k;
  for (int i = 0; i < m; i++) if (!mi_isnan(y[i])) work[k++] = y[i];
  int n2 = k - n1;
  if (n1 < 1 || n2 < 1) return MI_TEST_FEW;

  double *rank = work + k, *rest = rank + 2 * (size_t) k, r1 = 0;
  int    *o    = (int *) (rank + k);
  double  ties = mi_rank(work, k, MI_TIES_AVERAGE, rank, o);
  for (int i = 0; i < n1; i++) r1 += rank[i];
  out->statistic = r1 - (double) n1 * ((double) n1 + 1) / 2;

  int small = n1 < MI_EXACT_SIZE && n2 < MI_EXACT_SIZE;
  if (exact == MI_EXACT_ANY && small && ties > 0) {
    int   *score = (int *) work, first = n1 <= n2;
    double le, ge, r = first ? r1 : (double) k * (k + 1) / 2 - r1;
    for (int i = 0; i < k; i++) score[i] = (int) (2 * rank[o[i]]);
    subset_tails(score, k, first ? n1 : n2, (long) (2 * r), rest, &le, &ge);
    out->p_value = first ? tails_p(le, ge, alternative) : tails_p(ge, le, alternative);
    out->exact   = 1;
    return MI_TEST_OK;
  }
  out->p_value = mi_ranksum_p(out->statistic, n1, n2, ties, exact, correct, alternative, rest);
  out->exact   = exact && small && ties == 0;
  return MI_TEST_OK;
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
