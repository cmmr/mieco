// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/niche_breadth.c gives its bindings (R's: src/r_niche_breadth.c).

#ifndef MIECO_NICHE_BREADTH_H
#define MIECO_NICHE_BREADTH_H

#include "mieco_core.h"

#define NB_NONE      0
#define NB_PERCENT   1
#define NB_CHORD     2
#define NB_HELLINGER 3
#define NB_BINARY    4

#define NB_LEVINS     0
#define NB_LEVINS_STD 1
#define NB_SHANNON    2
#define NB_HURLBERT   3
#define NB_FEINSINGER 4
#define NB_OCCURRENCE 5
#define NB_N_INDEX    6

void niche_breadth (
    const da_table_t *tab, int norm, const int *state, int K,
    const double *q, int nt, double *total, double *vals );

// Where niche_breadth_test()'s results go: the caller's memory. n_ge and n_le
// count null values >= and <= the observed (within a relative 1e-12).
typedef struct {
  double *obs, *null_mean, *null_sd, *lower, *upper;   // D
  double *n_ge, *n_le, *n_used;                        // D
  double *null;                                        // R x D, or NULL
} niche_test_t;

int niche_breadth_test (
    const da_table_t *tab, int norm, const int *state, int K,
    const double *q, int index, int model, int R, int seed,
    const double **tab_ptr, const double *probs, double mem_lim, int n_thr,
    const niche_test_t *out );
void count_null_tables (const da_table_t *tab, int model, int R, int seed, int **out);
void niche_breadth_community (const da_table_t *tab, const double *b, int weighted, double *out);

#endif
