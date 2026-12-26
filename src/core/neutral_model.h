// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/neutral_model.c gives its bindings (R's: src/r_neutral_model.c).

#ifndef MIECO_NEUTRAL_MODEL_H
#define MIECO_NEUTRAL_MODEL_H

#include "mieco_core.h"

void neutral_stats(
    const da_table_t *tab, const int *group, int G, int n_thr,
    double *total, int *occ );

// The least-squares fit: the curves and the band by feature (K; the caller's
// memory), and `partition`: 0 above, 1 within, 2 below the band.
typedef struct {
  double *predicted, *band_lower, *band_upper, *binomial, *poisson;
  int    *partition;
  double  m, lower, upper, se;   // m with its interval, and standard error
  double  gof[12];               // R squared, RMSE, AIC, BIC: neutral, binomial, Poisson
  int     several;               // Another m fits as well.
  int     edge;                  // m is at the lower (-1) or upper end of the search,
  int     exact, flat;           // fits exactly; every occurrence is the same
} neutral_fit_t;
void neutral_fit(const double *p, const double *occ, int K, double N, double n, double conf_level, neutral_fit_t *out);

#endif
