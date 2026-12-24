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

void cross_assoc(const ca_table_t *x, const ca_pattern_t *pats, int n_pat, int method, int q,
                 int n_perm, int tri, int n_threads, double *r, double *z, int *hits);

#endif
