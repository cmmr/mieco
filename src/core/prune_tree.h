// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/prune_tree.c gives its bindings (R's: src/r_prune_tree.c).

#ifndef MIECO_PRUNE_TREE_H
#define MIECO_PRUNE_TREE_H

#include "mieco_core.h"

typedef struct {
  int     n_edges, n_tips, n_int;  // edges, tips and internal nodes
  int    *edge;                    // n_edges x 2, as ape's phylo has them
  double *len;                     // n_edges, or NULL without branch lengths
  int    *tips;                    // n_tips: the kept tips' input numbers
  int    *nodes;                   // n_int: the internal nodes' input numbers
} pruned_tree_t;

void prune_tree(const int *edge, int E, const double *elen, int T, const int *keep,
                int keep_root, pruned_tree_t *out);

#endif
