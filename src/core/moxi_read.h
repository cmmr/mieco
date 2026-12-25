// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What mieco takes from a moxi file, as nodes, for every binding: the counts of
// one matrix, the metadata of its samples, and the taxonomy and the tree of its
// features. The file is read with moxi's own library (moxi/moxi.h). Ported from
// mieco's R code: moxi_part() and what it calls (R/moxi_object.r), whose
// results these are, of what read_moxi() returns.

#ifndef MIECO_MOXI_READ_H
#define MIECO_MOXI_READ_H

#include "text_out.h"
#include "mieco_api.h"

enum { MI_MOXI_COUNTS = 1, MI_MOXI_DATA = 2, MI_MOXI_TREE = 4, MI_MOXI_TAXONOMY = 8 };

typedef struct {
  const char *matrix;     // The matrix's name.
  int         margin;     // Where its samples are: 1 (rows) or 2 (columns).
  mi_node    *counts;     // A matrix as it is stored, with names, and `margin`
                          // as its attribute `.margin`.
  mi_node    *data;       // A data frame (frame_data.h), a row per sample of the
                          // matrix; NULL: the file has no metadata of them.
  mi_node    *taxonomy;   // Text: the features of the matrix by the ranks. NULL:
                          // none.
  mi_node    *tree;       // Of class "phylo", numbered as read_tree()'s. NULL:
                          // none.
  const char *more_trees, *more_taxonomies;   // Why there is none, to be said as
                          // a warning by who wants it: several, with no usual
                          // name; else NULL.
} mi_moxi_t;

// Reads `want` of the matrix `matrix` (NULL: the one that the file names, or
// its only one) from the n bytes of a file, or, with `bytes` NULL, from the
// file `src->file`, whose name is UTF-8 on Windows. The whole file is checked
// first, with its hash. An input error, of `src`, when it breaks a rule of the
// format, when it has no such matrix, or when that is no table with samples on
// one side alone.
void mi_moxi_read(const char *bytes, size_t n, const char *matrix, int want, const mi_source_t *src, mi_moxi_t *out);

#endif
