// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The core's own versions of what mieco calls from R's `base` and `stats`
// beyond distributions (dist.h) and linear algebra: sums and means, medians
// and quantiles, ranks and orders, correlations, and the classical tests.
//
// Sums are compensated sums of doubles (sum.h): the same bits on every
// platform, and at least as accurate as R's, which adds in what precision
// the machine's long doubles have. What depends only on sums, products and
// square roots is the same bits on every platform too.
//
// None has state, allocates or raises an error: threads may call them all.
// Scratch is the caller's. A missing value is any NaN; where one is met and
// not to be left out, the result is the first of them (R's NA stays NA).
//
// plans/core_stats.md says what each was written from, how closely it
// agrees with R's, and which of mieco's functions call it.

#ifndef MIECO_STATS_H
#define MIECO_STATS_H

#include "mieco_core.h"

/* --- stats_sum.c --- */
double mi_sum(const double *x, size_t n, int na_rm);
double mi_mean(const double *x, size_t n, int na_rm);
double mi_var(const double *x, size_t n, int na_rm);   // NA for fewer than two values.
double mi_sd(const double *x, size_t n, int na_rm);
double mi_weighted_mean(const double *x, const double *w, size_t n, int na_rm);
double mi_cov(const double *x, const double *y, size_t n);
double mi_cor(const double *x, const double *y, size_t n);   // Pearson's; NA if either is constant.
void   mi_cumsum(const double *x, size_t n, double *out);

// Of an n x p matrix (by column): colSums(), rowSums(), and with `mean`,
// colMeans() and rowMeans().
void   mi_col_sums(const double *x, size_t n, size_t p, int mean, int na_rm, double *out);
void   mi_row_sums(const double *x, size_t n, size_t p, int mean, int na_rm, double *out);

// cov(x), cor(x) (p x p) of an n x p matrix's columns. `work`: 2 p.
// mi_cor_pairwise() is cor(x, use = "pairwise.complete.obs").
void   mi_cov_matrix(const double *x, size_t n, size_t p, double *out, double *work);
void   mi_cor_matrix(const double *x, size_t n, size_t p, double *out, double *work);
void   mi_cor_pairwise(const double *x, size_t n, size_t p, double *out);

// scale(x, center, scale), into out (which may be x). `centers` and `scales`
// (p each) are what was subtracted and divided by, where asked for (they may
// be NULL where not). Missing values are left out of both.
void   mi_scale(const double *x, size_t n, size_t p, int center, int scale,
                double *out, double *centers, double *scales);

/* --- stats_order.c --- */
// `work`: n doubles. None of these three takes missing values (NaN back),
// but where na_rm leaves them out.
double mi_median(const double *x, int n, int na_rm, double *work);
double mi_mean_trim(const double *x, int n, double trim, double *work);
void   mi_quantile(const double *x, int n, const double *probs, int np, double *out, double *work);  // type = 7
double mi_quantile_sorted(const double *x, int n, double p);   // The same, of n >= 1 sorted values; 0 <= p <= 1.
// The same in two steps, where the sorted values aren't all written out (a
// sparse table's zeros): which two of them it lies between, the k-th and the
// next (k returned, from 0; with *h = 0 only the k-th is read), and where.
int    mi_quantile_place(int n, double p, double *h);
double mi_quantile_between(double a, double b, double h);

double mi_mad(const double *x, int n, double *work);
double mi_bw_nrd0(const double *x, int n, double *work);   // NaN for fewer than two values.

// Makes values that are the same but for rounding the same, before they are
// ranked, tied or tested for being constant: normalized values that should be
// one number come out of exp() and log() a last bit apart, and whether they
// tie would be the maths library's. Of values nearer than 1e-13 of themselves,
// or of the largest where some are negative (logs), or than `within`, the
// smallest stands for all. Missing values stay. `work`: n.
void mi_snap(double *x, int n, double within, double *work);

#define MI_TIES_AVERAGE 0
#define MI_TIES_FIRST   1
// rank(x, ties.method), and NA for a missing value. `work`: 2 n. Returns
// the ties' sum of t^3 - t.
double mi_rank(const double *x, int n, int ties, double *out, int *work);

// order(key 1, key 2, ...), from 0: stable, missing values last. A key is
// numbers, or strings in the C locale's order (method = "radix"), NULL for
// a missing one. `work`: n.
typedef struct {
  const double      *d;
  const char *const *s;           // Read if d is NULL.
  int                decreasing;  // (Missing values are last even then.)
} mi_key_t;
void   mi_order(const mi_key_t *keys, int n_keys, int n, int *out, int *work);

// How many of the n codes are 1 .. n_bins (others are not counted).
void   mi_tabulate(const int *x, size_t n, int n_bins, int *out);

// rowsum(): each column's sums by group (codes from 0, all below
// n_groups), n_groups x p. In plain doubles, as R's.
void   mi_group_sums(const double *x, size_t n, size_t p, const int *group, int n_groups, double *out);

// findInterval(x, breaks): how many of the nb increasing breaks are <= x
// (or < x: left_open). `closed` is rightmost.closed; `inside`, all.inside.
int    mi_find_interval(double x, const double *breaks, int nb, int left_open, int closed, int inside);

/* --- stats_tests.c --- */
#define MI_TWO_SIDED 0
#define MI_LESS      1
#define MI_GREATER   2

typedef struct {
  double statistic;
  double df;             // NaN if the test has none.
  double p_value;
  double estimate[2];    // The mean (or both), the mean difference, or the correlation.
  double std_err;        // t tests: the standard error of the estimate.
  double conf[2];        // t tests and Pearson's r; NaN elsewhere.
  int    exact;          // The p-value is from the statistic's exact distribution.
  int    tied;           // Wilcoxon's: some values tie, or a difference is 0.
  double ties;           // Theirs: the sum of t^3 - t over the ties, of differences with their signs.
} mi_test_t;

// Each returns 0, or why there is no result (then everything is NaN):
// where R's stops.
#define MI_TEST_OK       0
#define MI_TEST_FEW      1   // Too few values.
#define MI_TEST_CONSTANT 2   // The values are constant, but for rounding.

// t.test(), from each side's number of values, mean and variance; and from
// the values, missing ones left out (y NULL: one sample; `paired`: n pairs).
// `work`: n.
int mi_t_test1(double n, double mean, double var, double mu, int alternative, double conf_level, mi_test_t *out);
int mi_t_test2(double n1, double mean1, double var1, double n2, double mean2, double var2, double mu,
               int var_equal, int alternative, double conf_level, mi_test_t *out);
int mi_t_test(const double *x, int n, const double *y, int m, int paired, double mu, int var_equal,
              int alternative, double conf_level, double *work, mi_test_t *out);

// Wilcoxon's tests, as mieco defines them on every platform, for every
// binding and whatever the user's R does (plans/core_wilcoxon.md, "Decided"):
//   - With fewer than MI_EXACT_SIZE values on every side (or differences
//     other than 0, however many the zeros) the p-value is exact, given the
//     ties and the zeros; else it is the normal approximation's, its
//     variance given them. Two samples whose values are all the same: 1.
//   - Values tie if they are equal. Differences (of pairs, or from a mu other
//     than 0) tie also if only rounding separates them: taken in increasing
//     order of their sizes, from 0 on, those within 8 eps of the largest
//     value, max(|x|, |y|, |mu|), of the first of their run. Those that tie
//     with 0 are zeros.
//   - Zeros are ranked with the other differences, whatever their number, and
//     then count on neither side (Pratt's test).
// `exact` 0 asks for the approximation at any size; `correct`, for its
// continuity correction. Missing values (or differences) are left out.
#define MI_EXACT_SIZE 50

// W: of x against y, x less mu. `keep`: NULL, or for many tests of the same
// sizes, MI_RANKSUM_KEEP doubles that one thread hands to each of them, the
// first 0 before the first test. `work`: mi_ranksum_wlen().
#define MI_RANKSUM_KEEP (2 + ((MI_EXACT_SIZE - 1) * (MI_EXACT_SIZE - 1) + 1) / 2)
size_t mi_ranksum_wlen(int n1, int n2);
int mi_ranksum_test(const double *x, int nx, const double *y, int ny, double mu, int exact, int correct,
                    int alternative, double *keep, double *work, mi_test_t *out);
// V: of the n differences x - y - mu (y NULL: x - mu). `work`: mi_signrank_wlen().
size_t mi_signrank_wlen(int n);
int mi_signrank_test(const double *x, const double *y, int n, double mu, int exact, int correct,
                     int alternative, double *work, mi_test_t *out);
// Either (`paired`, or y NULL: V). `work`: mi_wilcox_test_wlen().
size_t mi_wilcox_test_wlen(int n, int m);
int mi_wilcox_test(const double *x, int n, const double *y, int m, int paired, double mu, int exact, int correct,
                   int alternative, double *work, mi_test_t *out);
// The normal approximation's p-value from W, sides of n1 and n2 and the
// ties' sum of t^3 - t.
double mi_ranksum_p(double w, double n1, double n2, double ties, int correct, int alternative);

// kruskal.test(): groups 0 .. k - 1 (others, and missing values, are left
// out). `work`: mi_kruskal_test_wlen().
size_t mi_kruskal_test_wlen(int n, int k);
int mi_kruskal_test(const double *x, const int *group, int n, int k, double *work, mi_test_t *out);

// cor.test(), of the pairs without a missing value. The exact distribution
// (`exact`, without ties) is used for Kendall's tau below 50 pairs, as R
// does, and for Spearman's rho below 10; from there on to 1290 R has an
// Edgeworth series by default, for which there is only the t approximation
// here (R's exact = FALSE). `work`: mi_cor_test_wlen().
#define MI_PEARSON  0
#define MI_SPEARMAN 1
#define MI_KENDALL  2
size_t mi_cor_test_wlen(int n, int method);
int mi_cor_test(const double *x, const double *y, int n, int method, int exact, int alternative,
                double conf_level, double *work, mi_test_t *out);

// fisher.test()'s p-value for the 2 x 2 table (a, c; b, d by column: a, b
// the first row).
double mi_fisher_p(double a, double b, double c, double d, int alternative);

#endif
