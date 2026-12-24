// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What distance_decay.c's kernel gives its bindings.

#ifndef MIECO_DISTANCE_DECAY_H
#define MIECO_DISTANCE_DECAY_H

#include "mieco_core.h"

#define DD_OLS 0
#define DD_GLM 1

void decay_fit(const double *x, const double *y, size_t N, int fit, double res[5]);
void decay_refit(int n, const double *x, const double *y, int fit, int mode,
                 const perm_source_t *ps, int n_tasks, int seed, int n_threads,
                 double *out);

#endif
