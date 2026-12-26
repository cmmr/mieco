// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What cross_assoc.c's kernel gives its bindings.

#ifndef MIECO_CROSS_ASSOC_H
#define MIECO_CROSS_ASSOC_H

#include "mieco_core.h"

#define CA_PEARSON  0
#define CA_SPEARMAN 1
#define CA_KENDALL  2

// x: n samples x p features, dense (column-major), or NULL and sparse by
// column: feature f's values are val[start[f]] .. val[start[f + 1] - 1], of
// the 0-based samples sample[...].
typedef struct {
  int           n, p;
  const double *dense;
  const int    *start, *sample;
  const double *val;
} ca_table_t;

// The columns of y with one set of samples present.
typedef struct {
  int           m;        // Samples.
  const int    *rows;     // Their 0-based samples in x.
  int           qp;       // Columns of y.
  const int    *cols;     // Their 0-based columns of y.
  const double *Y;        // m x qp, row-major (Pearson, Spearman), or NULL.
  const int    *codes;    // m x qp, row-major (Kendall), or NULL.
  const double *ystat;    // 3 x qp: ytie, y0, y1 (Kendall), or NULL.
  int           kq;       // Columns of Q (0: no covariates).
  const double *Q;        // m x kq, column-major, or NULL.
  const perm_source_t *ps;  // Permutations of the m samples, or NULL.
} ca_pattern_t;

// cross_patterns() (cross_patterns.c): the columns of `ym` (n_used x q, by
// column, NaN: missing), the samples `used` (from 0) of x, by which of them are
// missing, each ranked, centred and scaled, or coded, less its part along the
// covariates G (n_used x k; NULL: none). n[], df[] of each column; why[]: 0, or
// why it has no correlation.
#define CA_CONSTANT 1
#define CA_FEW      2
typedef struct {
  int           n_pat;
  ca_pattern_t *pats;
  int          *n;
  double       *df;
  char         *why;
} ca_columns_t;
void cross_patterns(const double *ym, int n_used, int q, const int *used, const double *G, int k, int method,
                    int min_samples, int n_perm, const int *perms, const int *strata, int seed, ca_columns_t *c);

// cross_correlate(): cross_patterns(), cross_assoc() and the p-values. Of every
// pair, feature by feature of x (or, `tri`, of x's features among themselves:
// `ym` is x, dense), the correlation r, NA where there is none; its statistic,
// Student's t or Kendall's z; and its two-sided p-value, or that of n_perm
// permutations. `stat` and `p` may be NULL.
void cross_correlate(const ca_table_t *x, const double *ym, int n_used, int q, const int *used, const double *G, int k,
                     int method, int min_samples, int n_perm, const int *perms, const int *strata, int seed, int tri,
                     int n_threads, ca_columns_t *c, double *r, double *stat, double *p);

void cross_assoc(const ca_table_t *x, const ca_pattern_t *pats, int n_pat, int method, int q,
                 int n_perm, int tri, int n_threads, double *r, double *z, int *hits);

#endif
