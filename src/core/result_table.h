// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Any result as a table: as.data.frame() of a mieco result, its parts
// (result_parts()), and either as tab-separated text, as the command-line
// programs write it. Ported from R/as_data_frame.r, the
// as_data_frame_mieco_*() beside each kind of result in R/, split_parts() and
// split_part() (R/split.r), and cli_table(), cli_table_text() and cli_newick()
// (R/cli_files.r).

#ifndef MIECO_RESULT_TABLE_H
#define MIECO_RESULT_TABLE_H

#include "mieco_api.h"
#include "text_out.h"

// The names of the parts that a result has, the default first: *n of them, 0
// for a result of one table.
const char *const *mi_result_parts(const mi_node *x, int *n);

// as.data.frame(x, part = ) as tab-separated text; `part` NULL: the first, and an
// input error for one that the result hasn't. A table of the input's kind (rarefied
// counts) has its samples in columns, or with `rows` in rows; the part "matrix" of
// distances is a square table. Returns 0, with nothing written, for a result that has
// no table.
int mi_out_result_table(const mi_out_t *out, const mi_node *x, const char *part, int rows);

// The table as a node of the result, a data frame with its rows numbered; NULL for a
// result that has none. A table of the input's kind has its rows' names as `name`.
mi_node *mi_result_frame(const mi_node *x, const char *part);

// A tree (class "phylo") in Newick format, on one line.
void mi_out_newick(const mi_out_t *out, const mi_node *tree);

#endif
