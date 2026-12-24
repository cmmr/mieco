// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What composition_power.c's kernel gives its bindings.

#ifndef MIECO_COMPOSITION_POWER_H
#define MIECO_COMPOSITION_POWER_H

#include "mieco_core.h"

void   composition_power(int J, int G, const double *pi, const double *theta, const double *depth,
                         const int *doff, int n_sizes, const int *sizes, int n_draws, int seed,
                         int n_threads, double *out);
double composition_xmcupo(int n, int J, int G, const double *C, const int *grp, int replace,
                          double *pis, double *theta);

#endif
