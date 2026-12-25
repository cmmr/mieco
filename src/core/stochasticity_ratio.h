// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/stochasticity_ratio.c gives its bindings (R's: src/r_stochasticity_ratio.c).

#ifndef MIECO_STOCHASTICITY_RATIO_H
#define MIECO_STOCHASTICITY_RATIO_H

#include "mieco_core.h"

// A table by sample, its features increasing: positive values only.
typedef struct {
  int     n, D;
  int    *pos, *idx;
  double *val;
} sr_csr_t;

void stochasticity_table_set (const ecomatrix_t *em, sr_csr_t *x);

int stochasticity_pairs (const int *grp, int n, int G);

// Where the results go: the caller's memory. P: stochasticity_pairs().
typedef struct {
  int    *i, *j;                   // P: each pair's samples, 1-based, by group,
                                   // then as in a dist
  double *sim, *mean, *st, *mst;   // P
  // Per (group, replicate), G x (n_boot + 1), replicate 0 the observed
  // samples:
  double *sw, *s_st, *s_mst, *s_xi, *s_xid, *mn;
} sr_out_t;

void stochasticity_ratio (
    const sr_csr_t *x, const int *grp, const int *opt, double seed_d,
    const sr_csr_t *supplied, const int *boot, double **tables,
    const sr_out_t *out );

#endif
