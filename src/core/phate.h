// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/phate.c gives its binding.

#ifndef MIECO_PHATE_H
#define MIECO_PHATE_H

#include "mieco_core.h"

// PHATE's potential distances, in two stages that share the core's state,
// so that the caller need not have the memory for the second's result
// (as large as `dist`) while the first runs.
//
// phate_diffuse(): dist, the packed distances of n >= 2 samples (no NA or
// < 0), which phate_potential() reads too; k: neighbours, 1 .. n - 1; alpha:
// the kernel's decay; h: (1 - gamma) / 2; t: the diffusion time, or 0 to
// choose one from 1 .. t_max (t_max >= 3), by their entropies, to `entropy`
// (t_max; not touched with t given). Returns the time, and gives each
// sample's connected component (membership, n). *vne_ok is 0 if the
// eigenvalues did not converge.
int phate_diffuse(
    const double *dist, int n, int k, double alpha, int t, int t_max, double h,
    int n_threads, int *membership, double *entropy, int *vne_ok );

double phate_potential(int t, int n_threads, double *out);

#endif
