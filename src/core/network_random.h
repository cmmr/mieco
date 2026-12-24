// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What network_random.c's kernel gives its bindings.

#ifndef MIECO_NETWORK_RANDOM_H
#define MIECO_NETWORK_RANDOM_H

#include "mieco_core.h"

void network_random(int n, int m, const int *from, const int *to, int model, int nrand, int swaps,
                    int connected, int seed, int cpus, double *props, int **edges);

#endif
