// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/batch_combat_seq.c gives its bindings (R's: src/r_batch_combat_seq.c).

#ifndef MIECO_BATCH_COMBAT_SEQ_H
#define MIECO_BATCH_COMBAT_SEQ_H

#include "mieco_core.h"

typedef struct {
  const da_table_t *tab;     // the counts (whole numbers) by feature
  const int    *batch;       // n: each sample's batch, 0-based
  const double *X;           // n x p: batch indicators, then covariates
  int           B, p;        // batches; columns of X
  const double **bdesigns;   // B designs, one per batch (its samples' rows, in
                             // order): cbind(1, covariates), or ones
  const int    *pb;          // B: their columns
  const int    *bfull;       // B: 1 to estimate genewise dispersions
  const double *grid;        // n_grid: the log2 grid of those
  int           n_grid;
  int           shrink, shrink_disp;
  int           n_sub;       // 0: every other feature
  int           seed;
} batch_combat_seq_in_t;

// Where the results go: the caller's memory.
typedef struct {
  double *adjusted;                   // n x D
  int    *keep;                       // D
  double *gamma_hat, *gamma_star;     // D x B
  double *delta_hat, *delta_star;     // D x B
  double *dispersion;                 // D
  double *common;                     // B
  int    *which;                      // 1: batch (1-based), or NA
  double *means_before, *means_after; // D x B
  double *overall;                    // D
  double *mu_hat;                     // n x D, or NULL; not set with status 1
                                      // or 2
} batch_combat_seq_t;

int batch_combat_seq (const batch_combat_seq_in_t *in, int n_thr, const batch_combat_seq_t *out);
void combat_seq_glm (
    const double *Y, int G, int n, const double *X, int p, const double *phi,
    const double *off, double *coef, double *fitted );

#endif
