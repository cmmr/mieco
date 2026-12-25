// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Tables of tab-separated text, and trees, as nodes, and results as tables:
// the rules are plans/cli.md's ("Tables of text"). Ported from
// cli_table_read(), cli_matrix(), cli_dist(), cli_table_text() and what they
// use (R/cli_files.r, R/as_data_frame.r). The same files give the same
// values and the same errors as they do there.

#ifndef MIECO_TEXT_TABLE_H
#define MIECO_TEXT_TABLE_H

#include "text_out.h"
#include "mieco_api.h"

typedef struct {
  int          n_rows, n_cols;
  const char **ids;       // Of the rows.
  const char **columns;   // Without the first, whose name is `corner`.
  const char  *corner;
  const char **types;     // By column, of a line #q2:types; NULL without one.
  const char **cells;     // By row: its cells, one after another, each ending
                          // in a NUL. (Of a BIOM table, perhaps one more.)
  int          biom;      // 1: a BIOM table as text, features in rows.
  int          pairs;     // 1: a row per pair of items.
} mi_text_table_t;

// The table that `text` holds (mi_text_check()'s, which is written over).
mi_text_table_t *mi_table_text_read(char *text, size_t n, const mi_source_t *src);

// Its numbers as a matrix: integers when every one is written as one and
// fits, else doubles. `turn`: 1 to make the table's columns the matrix's rows.
mi_node *mi_table_text_matrix(const mi_text_table_t *t, int turn, const mi_source_t *src);

// ... as distances: a square table, or a row per pair, whose values are in
// column `part` (NULL: the only one).
mi_node *mi_table_text_dist(const mi_text_table_t *t, const char *part, const mi_source_t *src);

// Whether `s` is a number as the tables have them (rule 5), and that number.
int    mi_is_number_text(const char *s);
double mi_number_of_text(const char *s);

// The first tree of Newick text as a node of class "phylo", as read_tree()
// makes it.
mi_node *mi_tree_text_read(const char *text, size_t n, int underscores, const mi_source_t *src);

// A result as tab-separated text, the table that as.data.frame() makes of
// it; with `square`, distances as a square table. Returns 0, with nothing
// written, for a kind of result that this has no table for.
int mi_out_result_table(const mi_out_t *out, const mi_node *x, int square);

#endif
