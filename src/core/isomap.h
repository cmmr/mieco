// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/isomap.c gives its binding.

#ifndef MIECO_ISOMAP_H
#define MIECO_ISOMAP_H

#include "mieco_core.h"

typedef struct {
  int     components;  // Connected components, before joining.
  double  max;         // The largest geodesic.
  size_t  n_edges;     // If asked for, the final graph's edges, joining edges
  int    *edges;       //   included: n_edges x 2 samples (i < j, 1-based),
  double *weights;     //   and their weights. Else 0 and NULL.
} isomap_t;

void isomap_geodesics(const double *dist, int n, int K, double radius,
                      int n_threads, double join_bytes, double join_ratio,
                      double join_floor, int want_graph, double *geo, int *mem,
                      isomap_t *res);

#endif
