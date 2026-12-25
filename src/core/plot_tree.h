// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/plot_tree.c gives its bindings (R's: src/r_plot_tree.c).

#ifndef MIECO_PLOT_TREE_H
#define MIECO_PLOT_TREE_H

#include "mieco_core.h"

typedef struct {
  int    *pre, *parent, *erow, *depth, *height, *first, *last;
  double *y, *lo, *hi;
  double *x;   // or NULL, without branch lengths
} tree_layout_t;

void tree_layout(const int *edge, int E, const double *len, int N, double root_len,
                 const tree_layout_t *out);

#endif
