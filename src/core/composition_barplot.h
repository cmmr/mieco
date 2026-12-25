// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/composition_barplot.c gives its bindings (R's: src/r_composition_barplot.c).

#ifndef MIECO_COMPOSITION_BARPLOT_H
#define MIECO_COMPOSITION_BARPLOT_H

#include "mieco_core.h"

void comp_bar_means(const ecomatrix_t *em, int n_threads, double *totals, double *means);
void comp_bar_segments(
    const ecomatrix_t *em, int *seg, int n_seg, int other, int *samples, int m,
    int *row, int n_rows, double pc, int n_threads, double *prop, double *clr );

#endif
