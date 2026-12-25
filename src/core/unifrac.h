// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/unifrac.c gives its bindings (R's: src/r_unifrac.c).

#ifndef MIECO_UNIFRAC_H
#define MIECO_UNIFRAC_H

#include "mieco_core.h"

#define U_UNIFRAC 1
#define W_UNIFRAC 2
#define N_UNIFRAC 3
#define G_UNIFRAC 4
#define V_UNIFRAC 5

void unifrac(
    int algorithm, const ecomatrix_t *em, const ecotree_t *et, int *pairs,
    int n_pairs_, int n_threads, double alpha, double *out );

#endif
