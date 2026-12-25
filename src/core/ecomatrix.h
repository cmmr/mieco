// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/ecomatrix.c gives its bindings (R's: src/r_ecomatrix.c): a count
// table (ecomatrix_t, mieco_core.h) from plain arrays, with every check of
// them. Samples are the rows (margin 1) or the columns (margin 2).
//
// The arrays are the caller's: the table may point into them, and copies
// what it changes. The table is safe_malloc()ed, so free_all() frees it.

#ifndef MIECO_ECOMATRIX_H
#define MIECO_ECOMATRIX_H

#include "mieco_core.h"

// A table's values: doubles, or integers (logicals) whose MI_NA_INT is a
// missing one. Both NULL when they are of no such type, which is an error.
typedef struct {
  const double *d;
  const int    *i;
} em_values_t;

// n indices or pointers; `v` is NULL when they are not integers.
typedef struct {
  const int *v;
  size_t     n;
} em_index_t;

// A dense matrix of `len` values, column by column.
ecomatrix_t* ecomatrix_from_dense(em_values_t x, int len, int n_rows, int n_cols, int margin);

// Compressed columns: column c's values are x[p[c]] .. x[p[c + 1] - 1], in
// the rows i[..], from 0 and increasing.
ecomatrix_t* ecomatrix_from_csc(em_index_t i, em_index_t p, em_values_t x, int nnz,
                                int n_rows, int n_cols, int margin);

// Triplets in any order: x[k] is in row i[k], column j[k], counted from
// `base`. Repeats of a cell are summed.
ecomatrix_t* ecomatrix_from_triplets(em_index_t i, em_index_t j, em_values_t x, int nnz, int base,
                                     int n_rows, int n_cols, int margin);

#endif
