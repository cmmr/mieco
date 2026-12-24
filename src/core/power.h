// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What power.c's kernel gives its bindings.

#ifndef MIECO_POWER_H
#define MIECO_POWER_H

#include "mieco_core.h"

void power_draws(int n, const int *grp, int G, const int *size, int s, int n_draws,
                 int seed, int replace, int *out);
void permanova_power(int n, const double *dm, const int *grp, int G, int n_sizes, const int *sizes,
                     int n_draws, int n_perm, int seed, int replace, int n_threads,
                     double *p, double *F, double *r2, double *w2);

#endif
