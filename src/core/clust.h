// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/clust.c gives its callers: the samples of a distance matrix in
// the order that `clust` asks for (R/dist_clust.r).

#ifndef MIECO_CLUST_H
#define MIECO_CLUST_H

#include "mieco_core.h"

// n >= 3 samples, their distances `d` in a `dist`'s order, and the order of
// the samples, from 1, into `ord`.
void clust_by_linkage(const double *d, int n, const char *method, int *ord);
void clust_by_pcoa(const double *d, int n, int n_threads, int *ord);

// The distances of the samples in the order `ord`, in place.
void clust_reorder(double *d, int n, const int *ord);

#endif
