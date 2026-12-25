// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/dirmult.c gives its bindings (R's: src/r_dirmult.c).

#ifndef MIECO_DIRMULT_H
#define MIECO_DIRMULT_H

#include "mieco_core.h"

// Where dirmult_ttest()'s results go: the caller's memory.
typedef struct {
  double *t, *log2_fc, *ci_lower, *ci_upper, *p_value;   // D
  double *pooled_sd, *mean, *effect;                     // D
  double *shift;      // n_draws: each draw's scale shift
  double *draws[9];   // NULL, or each draw's difference, se, dof, t, tail
                      // probability, bounds, pooled sd and mean (n_draws x D,
                      // natural logs)
} dirmult_ttest_t;

void dirmult_ttest(
    int n, int D, const int *pos, const int *otu, const double *val,
    const int *side_all, double pc, int n_draws, double prob, double sc_sd,
    int seed, const double *given, int n_thr, const dirmult_ttest_t *out );

#endif
