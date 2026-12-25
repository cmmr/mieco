// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/batch_mmuphin.c gives its bindings (R's: src/r_batch_mmuphin.c).

#ifndef MIECO_BATCH_MMUPHIN_H
#define MIECO_BATCH_MMUPHIN_H

#include "mieco_core.h"

typedef struct {
  const da_table_t *tab;       // the table by feature (not normalized)
  const int    *batch;         // n: each sample's batch, 0-based
  const double *X;             // n x p: the batch indicators, then the
                               // covariates (no intercept)
  int           B, p;          // batches; columns of X
  int           zero_inflation;
  double        pseudocount;   // added to every value before TSS
  int           round;         // round the result (counts in, counts out)
  double        tol;           // it_sol()'s conv and maxit
  int           max_iters;
} batch_mmuphin_in_t;

// Where the results go: the caller's memory.
typedef struct {
  double *adjusted;                   // n x D
  int    *ind;                        // D x B
  double *gamma_hat, *gamma_star;     // D x B
  double *delta_hat, *delta_star;     // D x B
  int    *n_iters;                    // B
  int    *bad;                        // B
  int    *which;                      // 2: batch, feature (1-based), or NA
  double *means_before, *means_after; // D x B
  double *overall;                    // D
} batch_mmuphin_t;

int batch_mmuphin (const batch_mmuphin_in_t *in, int n_thr, const batch_mmuphin_t *out);

#endif
