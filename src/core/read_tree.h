// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/read_tree.c gives its bindings (R's: src/r_read_tree.c).

#ifndef MIECO_READ_TREE_H
#define MIECO_READ_TREE_H

#include "mieco_core.h"

struct mi_source;   // text_out.h

// A label: the `len` bytes at text + beg (not NUL-terminated); len 0, none.
typedef struct {
  size_t beg;
  int    len;
} newick_label_t;

// A Newick string being read. newick_open() counts what is in it, so that
// the caller can size the output; newick_read() reads it.
typedef struct {
  size_t          n_nodes, n_leafs, n_edges;  // out: internal nodes, tips, edges
  char           *text;                       // out: the labels' bytes
  newick_label_t *node_label;                 // out: n_nodes, the root first
  newick_label_t *leaf_label;                 // out: n_leafs
  const char     *str;                        // the rest: newick_read()'s
  size_t          n, root_pos, max_depth, max_token, text_len;
  int             utf8;
  const struct mi_source *src;
} newick_t;

void newick_open(newick_t *nw, const char *str, size_t n, int utf8);
void newick_open_from(newick_t *nw, const char *str, size_t n, int utf8, const struct mi_source *src);
void newick_read(newick_t *nw, int underscores, int *edge_mtx, double *edge_length_vec);

#endif
