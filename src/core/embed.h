// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What call_embed.c gives R's binding (src/r_phate.c).

#ifndef MIECO_EMBED_H
#define MIECO_EMBED_H

// The layout of phate()'s potential distances V, of n samples in k dimensions (1 ..
// n - 1), into `points` (n x k).
void phate_embed(const double *V, int n, int k, int cpus, double *points, double *stress, int *converged, int *iters);

#endif
