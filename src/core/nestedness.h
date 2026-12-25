// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/nestedness.c gives its bindings (R's: src/r_nestedness.c).

#ifndef MIECO_NESTEDNESS_H
#define MIECO_NESTEDNESS_H

#include "mieco_core.h"

#define SHUF_FREE 0
#define SHUF_ROWS 1
#define SHUF_COLS 2

// The presences of a count table: n samples, D features, F presences.
typedef struct {
  int     n, D, F;
  int    *rpos, *ridx;   // presences by row (CSR), columns increasing
  double *rval;          // their values
  double *cval;          // the values by column (rows increasing)
  int    *cpos;
} nodf_table_t;

void nodf_table_set (const ecomatrix_t *em, nodf_table_t *t);

// Where nodf()'s results go: the caller's memory.
typedef struct {
  double *stat;                      // 3: nodf, of the samples, the features
  int    *row_fill, *col_fill;       // n, D
  double *row_total, *col_total;     // n, D
  int    *cell_row, *cell_col;       // F: the presences by row, 1-based
  double *cell_val;                  // F
} nodf_t;

void nodf (
    const nodf_table_t *t, int weighted, int given, int wbinary,
    const nodf_t *out );

// Where nodf_test()'s go: obs and null are the caller's memory.
typedef struct {
  double *obs;                       // 3
  double *null;                      // R x 3
  int     n_swaps, nested, n_failed, n_greedy;
} nodf_test_t;

void nodf_test (
    const nodf_table_t *t, int weighted, int given, int wbinary, int model,
    int shuffle, int R, int n_swaps, int seed, int n_thr,
    const double **tab_ptr, nodf_test_t *out );
int nodf_null_tables (
    const nodf_table_t *t, int weighted, int model, int shuffle, int R,
    int n_swaps, int seed, double stall, double **out );

#endif
