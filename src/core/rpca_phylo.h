// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/rpca_phylo.c gives its binding.

#ifndef MIECO_RPCA_PHYLO_H
#define MIECO_RPCA_PHYLO_H

#include "mieco_core.h"

// A checked tree: N nodes, tips 0 .. n_tips - 1, then the internal nodes, as
// in ape (1-based there).
typedef struct {
  int     N, n_tips, root;
  int    *par;           // N: each node's parent, or -1.
  double *blen;          // N: its branch length.
  int    *pre;           // N: the nodes in preorder.
  int    *stack, *spos;  // N: scratch.
} rpca_tree_t;

void rpca_phylo_tree(const int *edge, const double *elen, int n_edges,
                     int n_int, double root_len, rpca_tree_t *tree);

// The kept samples' table of nodes. CSR: row k's entries are pos[k] ..
// pos[k + 1] - 1, at 0-based columns.
typedef struct {
  int     n, K;         // Kept samples; nodes (columns).
  int     r;            // The rank asked for, or the most the table allows.
  int    *rpos, *ridx;  // The observed values (robust clr), as CSR.
  double *rval;
  int    *samples;      // n: the kept samples (0-based).
  int    *node_tip;     // K: for each column, its tip (1-based) or 0;
  int    *node_par;     // K: its parent column (1-based), or 0 for the root;
  double *node_len;     // K: its branch length.
  int    *phy_edge;     // (K - 1) x 2: the final tree's edge matrix in ape's
                        //   numbering (tips in preorder, then internal nodes
                        //   in preorder, root first), rows in preorder;
  int    *phy_col;      // K: for each ape node number, its column (1-based).
  int    *nc_pos;       // The node counts as CSR (if asked for, else NULL).
  int    *nc_idx;
  double *nc_val;
} rpca_nodes_t;

void rpca_phylo_table(ecomatrix_t *em, const rpca_tree_t *tree, int k_req,
                      double msc, double mfc, double mff, int min_depth,
                      int want_nc, int n_threads, rpca_nodes_t *tab);

#endif
