// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The two-group tests of many columns at once, from the samples' sides to the
// numbers of a result's table: what R/alpha_tests.r and R/da_tests.r do around
// the kernels of da_tests.c and alpha_tests.c. For alpha_wilcoxon() and
// alpha_ttest() (call_alpha_tests.c), and for da_wilcoxon() and da_ttest().

#ifndef MIECO_TWO_SAMPLE_H
#define MIECO_TWO_SAMPLE_H

#include "mieco_core.h"

// m columns; each array of m values, NaN where there is none.
typedef struct {
  int     m;
  double *n1, *n2;                        // Values on each side,
  double *mean1, *mean2, *diff;           // t-tests;
  double *w, *auc, *median_diff;          // Wilcoxon's,
  double *shift;                          // with the Hodges-Lehmann estimate
  double *ci_lower, *ci_upper;            // and its interval, or that of the mean.
  double *stat, *dof, *sd;                // t (or z, of strata), its degrees of
                                          // freedom, and the standard deviation
  double *cohen_d;                        // that this is by.
  double *p_value;
  double *mean;                           // Of both sides' values.
} mi_two_sample_t;

// Every column of `tab` (da_table_set()) or `src` with each sample's `side` (1, 2; 0: left out). Paired:
// n1 is the number of pairs, whose samples are i1 and i2 (from 0). Of strata,
// `block` is each sample's (from 0), `method` 0 (coin's), 1 (ranks within) or 2
// (van Elteren's). `x` (n x m), the values by column, is for the interval of
// the rank tests; NULL: none is asked for.
void mi_t_unpaired(const da_table_t *tab, const int *side, int var_equal, double conf_level, int n_thr, mi_two_sample_t *r);
void mi_t_paired(const ysrc_t *src, const int *i1, const int *i2, int pairs, double conf_level, int n_thr, mi_two_sample_t *r);
void mi_rank_unpaired(const da_table_t *tab, const double *x, const int *side, double conf_level, int n_thr, mi_two_sample_t *r);
void mi_rank_paired(const ysrc_t *src, const double *x, const int *i1, const int *i2, int pairs, double conf_level, int n_thr, mi_two_sample_t *r);
void mi_rank_strata(const ysrc_t *src, const int *side, const int *block, int method, int n_thr, mi_two_sample_t *r);

// The rank of the lower end of the exact interval for the tail a2, among the
// differences of m and n values, or the Walsh averages of n; 0: none reaches it.
double mi_ranksum_ci_rank(double a2, int m, int n);
double mi_signrank_ci_rank(double a2, int n);

// p.adjust() within each family (`by`: a number each) of the p-values that are
// not missing.
void mi_adjust_by(const double *p, const int *by, int n, const char *method, double *out);

// Kruskal and Wallis' H of m columns, from alpha_ranks()'s counts and rank
// sums (m x G) and ties.
void mi_kruskal_h(int m, int G, const double *cnt, const double *sum, const double *ties, double *n, double *k, double *h, double *p);

#endif
