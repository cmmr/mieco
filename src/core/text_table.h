// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Tables of tab-separated text, and trees, as nodes, and results as tables:
// the rules are plans/cli.md's ("Tables of text"). Ported from
// cli_table_read(), cli_matrix(), cli_frame(), cli_values(), cli_dist(),
// cli_table_text() and what they use (R/cli_files.r, R/as_data_frame.r). The same files give the same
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
                          // in a NUL.
  int          pairs;     // 1: a row per pair of items.
} mi_text_table_t;

// The table that `text` holds (mi_text_check()'s, which is written over).
mi_text_table_t *mi_table_text_read(char *text, size_t n, const mi_source_t *src);

// 1 for the names that a last column of taxonomies has: "taxonomy", "Consensus
// Lineage", in any case.
int mi_is_taxonomy_name(const char *name);

// Its numbers as a matrix: integers when every one is written as one and
// fits, else doubles. `turn`: 1 to make the table's columns the matrix's rows.
mi_node *mi_table_text_matrix(const mi_text_table_t *t, int turn, const mi_source_t *src);

// Its numbers as counts, the samples in rows, which in the table are in its
// `columns` or in its rows: a last column that is a taxonomy, by its name, is
// left out in the first case, and in the second refused when it is text.
mi_node *mi_table_text_counts(const mi_text_table_t *t, int columns, const mi_source_t *src);

// What is said of the columns of a table of metadata (plans/cli.md, "Column
// types"); what isn't is worked out from their values.
typedef struct { const char *const *s; int n; } mi_strs_t;
typedef struct { const char *column; mi_strs_t levels; } mi_levels_t;
typedef struct {
  mi_strs_t          categorical, numeric;   // Names of columns.
  mi_strs_t          missing;                // None: "NA". (An empty field always is.)
  const mi_levels_t *levels;
  int                n_levels;
} mi_column_types_t;

// The table as metadata, a data frame (frame_data.h): numbers (integers where
// they all are), true and false, factors, and text. `say`: NULL for nothing.
mi_node *mi_table_text_data(const mi_text_table_t *t, const mi_column_types_t *say, const mi_source_t *src);

// ... as one value per row, with names: column `part` (NULL: the only one).
mi_node *mi_table_text_values(const mi_text_table_t *t, const char *part, const mi_source_t *src);

// ... as distances: a square table, or a row per pair, whose values are in
// column `part` (NULL: the only one).
mi_node *mi_table_text_dist(const mi_text_table_t *t, const char *part, const mi_source_t *src);

// Whether `s` is a number as the tables have them (rule 5), and that number.
int    mi_is_number_text(const char *s);
double mi_number_of_text(const char *s);

// The first tree of Newick text as a node of class "phylo", as read_tree()
// makes it. `src`: the file that it is of, for the errors, or NULL.
mi_node *mi_tree_text_read(const char *text, size_t n, int underscores, const mi_source_t *src);

// The table `part` of a result that has several (as.data.frame(part = )): the
// result itself for its own one, NULL, and "matrix". An input error for a part
// that it hasn't.
const mi_node *mi_result_part(const mi_node *x, const char *part);

// A result, or a part of one, as tab-separated text, the table that
// as.data.frame() makes of it; with the part "matrix", distances as a square
// table. Returns 0, with nothing written, for a kind of result that this has no
// table for.
int mi_out_result_table(const mi_out_t *out, const mi_node *x, const char *part);

#endif
