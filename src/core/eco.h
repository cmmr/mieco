// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What the functions of phylogeny and of community ecology share, as calls by
// name (plans/core_call.md, "Family B8, as built"). Ported from mieco's own R
// code (MIT, the owner's), whose functions are named here.

#ifndef MIECO_ECO_H
#define MIECO_ECO_H

#include "frame_data.h"
#include "ord.h"
#include "assembly.h"

// "`<name>` must be <what>.": the number (or `whole` number) from lo to hi that
// argument `name` must be. mi_draws_arg(): assembly_n_draws().
double mi_num_arg(const mi_frame_t *f, const char *name, int whole, double lo, double hi, const char *what);
int    mi_draws_arg(const mi_frame_t *f, int min);
// check_limits() (R/validate.r): the number that argument `name` must be, from lo to
// hi (INFINITY: no limit), or without one of these. NULL_OK, AUTO_OK: NaN for one of these.
enum { MI_LIM_WHOLE = 1, MI_LIM_ABOVE = 2, MI_LIM_BELOW = 4, MI_LIM_OPEN = 6, MI_LIM_NULL = 8, MI_LIM_AUTO = 16 };
double mi_limits(const mi_frame_t *f, const char *name, int flags, double lo, double hi);
mi_node *mi_kept_number(const mi_frame_t *f, const char *name);   // as.vector() of the argument, a number

// The argument `name` as it was given, for an attribute.
mi_node *mi_arg_node(const mi_frame_t *f, const char *name);

// "`counts` must be whole numbers<why>", for values that are finite and not.
void mi_check_whole(const mi_frame_t *f, const char *why);

// phylo_richness(): each sample's number of values above 0.
void mi_richness(const mi_frame_t *f, int n, int *out);

// niche_match(): which of the n `choices` the argument `name` is, or of the `all`,
// whose others are only accepted; in any case, with or without dots, spaces and
// underscores.
int mi_choice_arg(const mi_frame_t *f, const char *name, const char *const *choices, int n, int all);
const char *mi_choice_key(const char *s);
int mi_same_text(const char *s, const char *id);   // tolower(s) == id

// The stored values of `what` ("`counts`"), which must be numbers, finite, at
// least 0 and, with `whole` ("counts, not ..."), whole (niche_values()).
void mi_count_values(const mi_table_t *t, const char *what, const char *whole);

// 1000000 as "1,000,000"; and `.mieco`, last among the attributes again.
const char *mi_big_number(double x);
void mi_mieco_last(mi_node *x);

// `data`, a table, and each sample's row of it (NULL: none given).
typedef struct { mi_data_t d; int *at; } mi_rows_t;
void mi_rows_read(const mi_frame_t *f, const char *const *labels, int n, mi_rows_t *r);

// The samples (of those with a `code` of 0 or more, or NULL: of all) that have no
// counts, marked in *empty, with a warning that says so; an error when none has.
// `zeros`: in core_input()'s words.
int  mi_empty_samples_out(const mi_frame_t *f, int n, const char *const *labels, const int *code, int zeros, char **empty);

// The groups of the samples, one per sample or a column of `data`, but of those
// that `empty` marks; the levels that these leave unused are dropped.
void mi_groups_of(const mi_frame_t *f, const char *arg, const mi_rows_t *r, const char *const *labels, int n, const char *empty, mi_factor_t *g);

// The codes of the m samples `idx`, numbered again from 0, in their order.
const int *mi_ranks_of(const int *code, const int *idx, int m);

// The names, or "1", "2", ...
const char *const *mi_names_or_numbers(const mi_node *names, int n);

// The pairs that the argument `pairs` names (f->pairs), each once, in order; all
// of n samples' when it names none.
void mi_pairs_read(const mi_frame_t *f, int n, asm_pairs_t *pr);

// assembly_dist(): the distances of n samples, NA so far, with the class
// "dist" and what comes before it.
mi_node *mi_pairs_dist(int n, const mi_node *samples);

// The groups of the samples (test_group_values(), R/mieco_test.r), and the
// pairs of samples that are both of one, by their places from 1; an error when
// no group has two.
typedef struct {
  const mi_node *values;     // Without the levels that none has.
  const char   **label;      // as.character() of them.
  int            n_pairs;    // Of the pairs within groups:
  int           *pair;       // the place of each among all, from 1,
  int           *i, *j;      // and its samples, i < j, from 0.
  int            n_levels;   // The groups that have pairs,
  const char   **level;      // in order,
  int           *of;         // and that of each pair.
} mi_pair_groups_t;
void mi_pair_groups(const mi_frame_t *f, const mi_dims_t *d, mi_pair_groups_t *g);   // `groups` NULL: every pair

// as.data.frame(x, part = "fit") of a neutral_model() result, a row per group; NULL
// for another.
const mi_node *mi_neutral_table(const mi_node *x);
// And part = "optima" of a phylo_signal() result, from that attribute, `x`.
const mi_node *mi_optima_table(const mi_node *x);

// tree_check() (R/root_midpoint.r): a tree as ape has it, whose edges can be
// walked. `lengths`: it must have them; else tree.length may be NULL.
typedef struct {
  mi_tree_t      tree;
  const mi_node *tips, *nodes;   // The labels as they were given; nodes: or NULL
} mi_phylo_t;
void mi_tree_check(const mi_node *x, int lengths, mi_phylo_t *out);
// warn_unrooted() of such a tree.
void mi_warn_unrooted_tree(const mi_tree_t *t);

#endif
