// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/pcoa_biplot.c gives its binding.

#ifndef MIECO_PCOA_BIPLOT_H
#define MIECO_PCOA_BIPLOT_H

#include "mieco_core.h"

void pcoa_biplot_scores(ecomatrix_t *em, int norm, double pseudocount,
                        const double *P, int n, int k, const int *map,
                        int n_threads, double *out);

#endif
