// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/root_midpoint.c gives its bindings (R's: src/r_root_midpoint.c).

#ifndef MIECO_ROOT_MIDPOINT_H
#define MIECO_ROOT_MIDPOINT_H

#include "mieco_core.h"

typedef struct {
  int     n_edges, n_int;  // edges, internal nodes
  int    *edge;            // n_edges x 2, as ape's phylo has them
  double *len;             // n_edges
  int    *node_src;        // n_int: the input node (1-based) whose label
                           //   internal node T + 1 + i takes, or 0 for none
  int     rm_case;         // 1: the root is an existing node; 2: a node was
                           //   inserted on a branch
} midpoint_tree_t;

void root_midpoint(const int *edge, int n_edges, const double *elen, int T, int by_edge,
                   midpoint_tree_t *out);
int  root_balance(const int *edge, int n_edges, const double *elen, int T, double *res);

#endif
