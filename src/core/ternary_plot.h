// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/ternary_plot.c gives its bindings (R's: src/r_ternary_plot.c).

#ifndef MIECO_TERNARY_PLOT_H
#define MIECO_TERNARY_PLOT_H

#include "mieco_core.h"

void ternary_sums(const ecomatrix_t *em, const int *part, double *out);
void ternary_means(const ecomatrix_t *em, const int *group, double *means,
                   double *overall, double *totals, int *sizes);

#endif
