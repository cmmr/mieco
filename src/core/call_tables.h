// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What the functions that return a count table share (call_tables.c,
// call_log_ratio.c, frame_zeros.c; plans/core_call.md, "Family B1, as built").

#ifndef MIECO_CALL_TABLES_H
#define MIECO_CALL_TABLES_H

#include "frame_data.h"

// mieco_table() (R/mieco.r): `x`, a node of mi_result_pool()'s, with its record;
// that of an object, whose samples are in columns, is turned (object_rows()).
// `norm`: what was done to the counts, or NULL.
mi_node *mi_table_result(const mi_frame_t *f, mi_node *x, const char *norm);

// Refuses a table of no numbers, or with values that are not finite or are
// negative: which of these is said by `what`. SUMMED: of the cells given twice,
// the sum's.
enum { MI_V_NUMERIC = 1, MI_V_FINITE = 2, MI_V_NONNEG = 4, MI_V_SUMMED = 8 };
void mi_check_values(const mi_frame_t *f, int what);

// The features and the samples of `counts`.
int mi_n_features(const mi_frame_t *f);
int mi_n_samples(const mi_frame_t *f);

// What normalize() makes of the frame's `counts` by its `norm`, before it is a
// result.
mi_node *mi_normalize(mi_frame_t *f);

// `x`, a value for each, with these names; NULL: none.
mi_node *mi_named(mi_node *x, const mi_node *names);

// Dimnames of two (NULL: no names); of the samples, on `margin`, and the
// features, with the names of `was`'s own; and without what isn't there: of no
// names at all, NULL, or two NULLs (`part`).
mi_node *mi_two_names(const mi_node *rows, const mi_node *cols);
mi_node *mi_both_names(const mi_node *was, int margin, const mi_node *samples, const mi_node *features);
mi_node *mi_tidy_names(const mi_node *dn, int part);

// The argument `arg`, a value per sample of `counts`; `no_data` says that `data`
// is no table. The column that it names, or would, of one string. And the error
// for those that are missing: `what` ("`load`") has none, `why`.
const mi_node *mi_values_of(const mi_frame_t *f, const char *arg, const char *no_data);
const char    *mi_of_one(const mi_frame_t *f, const char *arg);
void           mi_none_missing(const mi_frame_t *f, const mi_node *v, const char *arg, const char *what, const char *column, const char *why);

// philr_run() (R/philr.r): the coordinates with their attributes. The weights
// are the arguments, or a string.
mi_node *mi_philr(mi_frame_t *f, const mi_node *part_weights, const mi_node *ilr_weights);

// log_ratio_input() (R/log_ratio_transforms.r), but for its pseudocount: the
// table, checked, for `what` ("proportionality"). `id`, `step`: of
// mi_step_gate(), or NULL. (call_log_ratio.c)
void mi_log_ratio_table(mi_frame_t *f, const char *id, const char *step, const char *what);
double mi_log_ratio_pseudocount(mi_frame_t *f, const char *what);   // ... and that, with a warning of a large result.
// ilr_basis(): `basis`, D - 1 x D by column, in the features' order; its names; and whether it is
// a sequential binary partition, whose signs it then has. mi_cut_tree()'s tree as a phylo, whose tip
// j + 1 is feature j, with a name for each balance; and what R warns of it. (call_log_ratio.c)
double  *mi_basis_read(const mi_node *x, int D, const char *const *features, const char *const **names, const char *const **columns, int *partition);
mi_node *mi_cut_tree_node(const mi_node *tree, const mi_cut_tree_t *tr, int D, const mi_node *features);
void     mi_cut_tree_warn(mi_frame_t *f, const mi_cut_tree_t *tr);
// .Call(C_rarefy, ...): the table with every sample of more than its `depth` (one,
// or one per sample) drawn down to it; `drop`: without those of less. The samples'
// totals; and say_auto_depth(), the depth chosen for them.
mi_node *mi_rarefied(const mi_frame_t *f, const int *depth, int n_depth, int seed, int drop);
double  *mi_sample_sums(const mi_frame_t *f);
int      mi_auto_depth(mi_frame_t *f, const double *sums, int n);

// qmp_load() (R/qmp.r): the argument `load`, a value above 0 for each sample.
const double *mi_load_read(const mi_frame_t *f);

#endif
