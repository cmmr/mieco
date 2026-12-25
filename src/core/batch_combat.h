// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/batch_combat.c gives its bindings (R's: src/r_batch_combat.c).

#ifndef MIECO_BATCH_COMBAT_H
#define MIECO_BATCH_COMBAT_H

#include "mieco_core.h"

typedef struct {
  const da_table_t *tab;     // the table by feature, normalized
  const int    *batch;       // n: each sample's batch, 0-based
  const double *X;           // n x p: the batch indicators (the reference
                             // batch's column all ones), then the covariates
  int           B, p;        // batches; columns of X
  int           ref;         // the reference batch, 0-based, or -1
  int           parametric;  // 1: it.sol(); 0: int.eprior()
  int           mean_only;   // 1: no scale adjustment
  double        tol;         // it.sol()'s tolerance, and a cap on its
  int           max_iters;   // iterations
} batch_combat_in_t;

// Where the results go: the caller's memory.
typedef struct {
  double *adjusted;                   // n x D
  int    *keep;                       // D
  double *gamma_hat, *gamma_star;     // D x B
  double *delta_hat, *delta_star;     // D x B
  int    *n_iters;                    // B
  int    *which;                      // 2: batch, feature (1-based), or NA
  double *means_before, *means_after; // D x B
  double *overall;                    // D
} batch_combat_t;

int batch_combat (const batch_combat_in_t *in, int n_thr, const batch_combat_t *out);

#endif
