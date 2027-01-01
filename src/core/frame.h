// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The frame of a call by name: what R's functions do around their .Call(),
// for mi_call()'s handlers (plans/core_call.md, "The frame, as built").
//
//   shannon <- function (counts, margin = 1L, cpus = n_cpus()) {
//     mieco_begin('shannon')                    mi_frame_begin(&f, "shannon", args);
//     norm <- 'percent'                         mi_frame_norm(&f, NORM_PERCENT);
//     validate_args()                           mi_validate_args(&f);
//     alpha_values_result(.Call(...), ...)      ... mi_new_mieco(&f, x, ...);
//   }

#ifndef MIECO_FRAME_H
#define MIECO_FRAME_H

#include "mieco_core.h"
#include "mieco_api.h"
#include "ecomatrix.h"
#include "philr.h"


//======================================================
// A function's arguments: a table in the R function's
// order, ending with MI_ARGS_END. A test of the R
// package compares each with the R function's.
//======================================================
enum {
  MI_DEF_NONE,      // No default: the argument is required.
  MI_DEF_NULL,
  MI_DEF_LOGICAL,
  MI_DEF_INTEGER,
  MI_DEF_DOUBLE,
  MI_DEF_STRING,
  MI_DEF_CHOICES,   // c("all", "level"): several, the first of them the default
  MI_DEF_OR_NA,     // c(NA, "id", "name"): NA, the default, or one of several
  MI_DEF_SEQ,       // seq(0.1, 0.9, 0.05)
  MI_DEF_NUMBERS,   // c(5, 10, 15)
  MI_DEF_TWO,       // c(0.05, 0.95)
  MI_DEF_FLAGS,     // c(FALSE, TRUE)
  MI_DEF_LIST,      // list()
  MI_DEF_CPUS,      // n_cpus()
  MI_DEF_FORMULA,   // ~ 1
  MI_DEF_OF,        // depth: another argument, that comes before
  MI_DEF_OF_FIRST   // attr(fit, "term"), of the function's first argument
};

typedef struct {
  const char *name;
  int         def;   // MI_DEF_*
  double      num;   // The default, of the first three types with one.
  const char *str;   // Of MI_DEF_STRING, MI_DEF_CHOICES ("all level"), MI_DEF_OR_NA ("id name"), MI_DEF_NUMBERS ("5 10 15"), MI_DEF_FORMULA, MI_DEF_OF and MI_DEF_OF_FIRST.
  double      to, by;   // Of MI_DEF_SEQ, whose first value is `num`; `to` of MI_DEF_TWO.
} mi_arg_t;

#define MI_ARG(name)          { name, MI_DEF_NONE,    0, NULL, 0, 0 }
#define MI_ARG_NULL(name)     { name, MI_DEF_NULL,    0, NULL, 0, 0 }
#define MI_ARG_LGL(name, x)   { name, MI_DEF_LOGICAL, x, NULL, 0, 0 }
#define MI_ARG_INT(name, x)   { name, MI_DEF_INTEGER, x, NULL, 0, 0 }
#define MI_ARG_DBL(name, x)   { name, MI_DEF_DOUBLE,  x, NULL, 0, 0 }
#define MI_ARG_STR(name, s)   { name, MI_DEF_STRING,  0, s, 0, 0 }
#define MI_ARG_CHOICES(name, s) { name, MI_DEF_CHOICES, 0, s, 0, 0 }
#define MI_ARG_OR_NA(name, s)   { name, MI_DEF_OR_NA, 0, s, 0, 0 }
#define MI_ARG_SEQ(name, from, to, by) { name, MI_DEF_SEQ, from, NULL, to, by }
#define MI_ARG_NUMBERS(name, s) { name, MI_DEF_NUMBERS, 0, s, 0, 0 }
#define MI_ARG_TWO(name, a, b) { name, MI_DEF_TWO, a, NULL, b, 0 }
#define MI_ARG_FLAGS(name)    { name, MI_DEF_FLAGS, 0, NULL, 1, 0 }
#define MI_ARG_LIST(name)     { name, MI_DEF_LIST,    0, NULL, 0, 0 }
#define MI_ARG_CPUS           { "cpus", MI_DEF_CPUS,  0, NULL, 0, 0 }
#define MI_ARG_FORMULA(name, s) { name, MI_DEF_FORMULA, 0, s, 0, 0 }
#define MI_ARG_OF(name, s)      { name, MI_DEF_OF, 0, s, 0, 0 }
#define MI_ARG_OF_FIRST(name, s) { name, MI_DEF_OF_FIRST, 0, s, 0, 0 }
#define MI_ARGS_END           { NULL, 0, 0, NULL, 0, 0 }

#define MI_MAX_ARGS 48

// The default of argument `a` as a node, or NULL if it has none, or none
// that is a value (`cpus`).
mi_node *mi_arg_default(const mi_arg_t *a);


//======================================================
// A count table from its node (frame_inputs.c).
//======================================================
enum { MI_TABLE_NONE, MI_TABLE_DENSE, MI_TABLE_CSC, MI_TABLE_TRIPLETS };

typedef struct {
  int            form;       // MI_TABLE_*; NONE: the node is no count table.
  const mi_node *values;     // The stored values.
  const mi_node *i, *p, *j;  // Indices, of a sparse one.
  int            base;       // What its indices count from.
  int            n_rows, n_cols;
  const mi_node *dimnames;   // A list of 2, or NULL.
  int            margin;     // Where its samples are when the table says so
                             // itself, and the argument `margin` does not
                             // matter; else 0.
} mi_table_t;

void           mi_table_read(const mi_node *node, mi_table_t *t);
ecomatrix_t   *mi_table_matrix(const mi_table_t *t, int margin);   // safe_malloc()ed
// The names of the samples (or of the features, with the other margin): a
// string node, or NULL.
const mi_node *mi_table_names(const mi_table_t *t, int margin);
// Its *n stored values, repeated cells summed (R's stored_values()), or NULL
// when they are no numbers.
const double  *mi_table_values(const mi_table_t *t, size_t *n);


// Values of a node: its strings, or as.character() of others; its numbers as
// integers, or as doubles (NULL when they are none), copied only if they are
// of the other type; and integer k, or NA.
const char  **mi_labels(const mi_node *x);
const int    *mi_integers(const mi_node *x);
const double *mi_doubles(const mi_node *x);
int           mi_int_of(const mi_node *x, size_t k);

// match(x, table): *match gets the first place (from 0) of each of the n names
// in `table`, or -1; a missing name (NULL) has none. Returns how many have none.
int mi_match_names(const char *const *x, int n, const char *const *table, int n_table, int **match);


//======================================================
// A tree from its node, a list of class "phylo" as ape
// has it, checked against the table whose features are
// its tips (frame_inputs.c).
//======================================================
typedef struct {
  const int     *edge;      // n_edges x 2: parent, child; from 1, tips first
  const double  *length;    // n_edges
  int            n_edges;
  int            n_nodes;   // Internal ones.
  int            n_tips;
  const char   **tips;      // Their labels.
} mi_tree_t;

// What is wrong with the tree, in the words of R's validate_tree(), or NULL.
const char  *mi_tree_read(const mi_node *node, const mi_table_t *t, int margin, mi_tree_t *tree);
ecotree_t   *mi_tree_nodes(const mi_tree_t *tree);   // safe_malloc()ed

// mi_table_matrix(), with the tips as its features, in their order: those
// that the table has no feature for are absent from every sample.
ecomatrix_t *mi_table_by_tip(const mi_table_t *t, int margin, const mi_tree_t *tree);


//======================================================
// The distances among a table's features, for the metrics
// that need them: a tree, or distances (frame_taxa.c).
//======================================================

// philr_tree(): the tree cut to the features, each node with two children.
typedef struct {
  philr_tree_t t;          // Its tips are the features, in the table's order.
  int         *col;        // By node of `t`: its place in the tree's numbering.
  mi_tree_t    whole;      // The tree as it was given; no lengths: NULL.
} mi_cut_tree_t;

// "a", "b", "c", "d", "e", and 2 more: those of the n names whose match[] is -1.
const char *mi_unmatched(const char *const *x, int n, const int *match);

// tree$<name>: the element, or the only one whose name begins so; NULL for none.
const mi_node *mi_element(const mi_node *tree, const char *name);

void mi_cut_tree(const mi_node *tree, const char *const *features, int n_features, mi_cut_tree_t *out);

// dist_vector(): distances from a node, whose error is of argument `arg`.
typedef struct {
  const double       *dm;       // The lower triangle, by column.
  double             *own;      // That, where it is this call's own memory, not the caller's: to be written to. Or NULL.
  double              n_dist;
  int                 n;
  const char *const  *labels;   // Or NULL.
  int                 n_labels;
} mi_distances_t;

void mi_dist_read(const mi_node *x, const char *arg, mi_distances_t *out);
int  mi_is_symmetric(const double *x, int n);   // isSymmetric(), of an n x n matrix
int  mi_is_transpose(const double *x, int n, double tol);   // all.equal(x, t(x), tolerance = tol)


//======================================================
// The frame: the call's record and its arguments.
//======================================================
typedef struct {
  const char     *fn;
  const char     *caller;   // `fn`, or the wrapper that runs it: beta_div()
  const mi_arg_t *table;
  int             n_args;
  const mi_node  *value[MI_MAX_ARGS];   // As given, else the default; NULL
                                        // for `cpus` or a required one that
                                        // was not given.
  char            given[MI_MAX_ARGS];
  const mi_node **more;         // Of a frame that a function makes itself, with more
                                // arguments than that: the values of the others; or NULL.
  mi_node        *dots;         // Of a function with `...` in its table: the
                                // others, by name or without; NULL: none.

  // mieco_begin()'s record: the step of the history that mi_new_mieco()
  // writes, each part NULL when it has none.
  mi_node        *kept;         // `args`: those given other than the default,
  int             kept_last;    // ... and what "auto" chose; 1: after the rest
  const char     *said;         // The argument that mi_say_auto() told of: once.
  mi_node        *omitted;      // The names of those too large to keep.
  mi_node        *inputs;       // The histories of further mieco results
  mi_node        *tables;       // The names of the tables of a list (mi_step_tables()).
  const mi_node  *prior;        // ... of the first among the arguments,
  const mi_node  *prior_norm;   // and its `norm`.
  mi_node        *levels;       // The order of a variable's levels (alpha_clme()).
  mi_node        *split;        // What mi_split_run() adds to the step.
  mi_node        *keys;         // Of the arguments that the study's keys gave, the keys' words
  const mi_node  *no_keys;      // ... and of those that it couldn't: mi_no_key().

  // What mi_validate_args() leaves: each argument that the function has, as
  // R's function has it after validate_args().
  mi_table_t counts;
  int        margin;
  int        has_norm, norm;    // A NORM_* code; has_norm: a fixed one.
  double     pseudocount;       // 0 for a norm without logs.
  int        cpus;
  double     alpha;
  int        bias_corrected;
  const char *clust;            // NULL, "none", or a method: mi_dist_clust()
  int        cutoff;
  int        digits;
  int       *pairs;             // From 1; NULL for every pair of samples.
  int        n_pairs;
  double     power;
  double     q;
  int        seed;
  double     theta;
  const mi_node *tree_node;     // `tree`, or the one that `counts` carries
  mi_tree_t  tree;
} mi_frame_t;

// mieco_begin(): the arguments of the call, and its record. An argument may
// have attributes by which a binding speaks to the core (plans/core_call.md,
// "Nodes"): `.given`, `.margin`, `.error`, `.lhs`. Those of `...` are
// recorded as mieco_begin() has them.
void mi_frame_begin(mi_frame_t *f, const char *fn, const mi_node *args);

// mieco_step_tables() (R/mieco.r): records the tables of the list that argument `arg`
// is: their names (`prefix` and a number for a list without), and their histories.
void mi_step_tables(mi_frame_t *f, const char *arg, const char *prefix);

// The check of one argument, as mi_validate_args() has it, for a function that
// checks its arguments in an order of its own.
void mi_check_arg(mi_frame_t *f, const char *name);

// norm <- '<norm>': for a function whose `norm` is fixed (whatever its
// argument `norm` says, if it has one: divergence()).
void mi_frame_norm(mi_frame_t *f, int norm);

// validate_args(): every argument, and a fixed `norm`, checked in R's order.
void mi_validate_args(mi_frame_t *f);

// assert_integer_counts()
void mi_assert_integer_counts(const mi_frame_t *f);

// "`counts` must be numeric.", for a function that takes true and false too.
void mi_assert_numeric_counts(const mi_frame_t *f);

// 1 if a stored value of `counts` is below 0.
int  mi_any_negative(const mi_frame_t *f);

// The names of norm code `norm` ("percent") and of the norm that the argument
// `norm` starts (its code, or -1).
const char *mi_norm_id(int norm);
int         mi_norm_starting(const mi_node *x);
int         mi_starts(const char *x, const char *id);   // `x`, in lower case, is `id` or its start.

// norm_gate() for a step that is no `norm`: `id` ("philr"), which the error
// calls `step` ("the PhILR transform").
void mi_step_gate(const mi_frame_t *f, const char *id, const char *step);

// log_pseudocount(): what the argument `pseudocount`, `x`, adds before the
// logs of `what` ("CLR normalization"), 0 for a table without zeros.
// `ok`: one value repeated is a table too; 0 may be given.
enum { MI_PC_CONSTANT = 1, MI_PC_ZERO = 2 };
void   mi_pseudocount_fits(const mi_frame_t *f, double pc);   // An error for one far beyond the counts.
double mi_log_pseudocount(mi_frame_t *f, const mi_node *x, const char *what, int ok);

// 1 for a `pseudocount` that is left to be chosen, and check_limits()'s check
// that a number above 0 was given for argument `name`.
int    mi_is_auto(const mi_node *x);
double mi_check_positive(const mi_node *x, const char *name);

// 1 if `x` is one number, not missing, which *out gets; is.numeric(); and
// anyNA().
int mi_one_number(const mi_node *x, double *out);
int mi_is_numeric(const mi_node *x);
int mi_any_missing(const mi_node *x);

// say_auto(): a message of what "auto" chose for `arg`, `shown` (and why),
// and the history's record of it, `value`.
void mi_say_auto(mi_frame_t *f, const char *arg, double shown, const char *why, double value);
// record_auto(): the record alone, of a choice that changes nothing.
void mi_record_auto(mi_frame_t *f, const char *arg, mi_node *value);
// The same of any value, in a line of the caller's.
void mi_say_chosen(mi_frame_t *f, const char *arg, const char *line, mi_node *value);

// warn_unrooted(tree)
void mi_warn_unrooted(const mi_frame_t *f);

// What the phylogenetic community metrics (mpd(), beta_mpd() and the like)
// read of their arguments `tree` and `taxa_dm`: the first is the edges of a
// binary tree over the features, the second their distances; the other is
// NULL. Both are for a table of one feature. mi_tree_or_dm() is the check that
// comes before all others, mi_taxa_read() after those of `counts` and `margin`.
// `all`: after the features, in their order, the tips (or labels) that the
// table lacks, for a null model that draws from every one.
typedef struct {
  int           n;             // D, the taxa
  const int    *epar, *echd;   // 2 D - 2 edges
  const double *elen;
  const double *dm;            // D (D - 1) / 2
} mi_taxa_t;

int  mi_first_repeat(const char *const *x, int n);   // anyDuplicated(x) - 1
void mi_tree_or_dm(const mi_frame_t *f);
void mi_taxa_read(const mi_frame_t *f, int all, mi_taxa_t *out);
void mi_taxa_of(const mi_frame_t *f, const char *const *features, int D, int all, mi_taxa_t *out);   // ... of these features

// The value of argument `name`; NULL when the function has none of that name,
// or it was not given and has no default (as `cpus` hasn't).
const mi_node *mi_frame_value(const mi_frame_t *f, const char *name);


//======================================================
// Results. Nodes are made in mi_result_pool().
//======================================================

// new_mieco(): `x` as a result of kinds `kind`, with the class "mieco" and
// then `base`, and `.mieco` last among its attributes. `norm`: what the
// function did to the counts, added to what its input recorded, or NULL.
// `kind` and `base` end with NULL.
void mi_new_mieco(const mi_frame_t *f, mi_node *x, const char *const *kind,
                  const char *title, const char *norm, const char *const *base);

// set_mieco(x, name = value): one more field of a result's `.mieco`.
void mi_set_mieco(mi_node *x, const char *name, mi_node *value);

// dist_clust(): the distance matrix `d`, a result that mi_new_mieco() has
// made, with its samples in the order that the argument `clust` asks for,
// and that recorded (call_clust.c).
void mi_dist_clust(const mi_frame_t *f, mi_node *d);
void mi_dist_clust_as(const mi_frame_t *f, mi_node *d, const mi_node *by);   // ... in the order that it gave to `by`.
void mi_dist_finite(const mi_node *d, int n);   // Of n samples: an error that names them where one is infinite or NaN.
void mi_dist_finite_of(const mi_node *d, int n, const char *arg);   // ... of this argument, and not of `clust`.

// An argument's node (or part of one) for the result: itself when both live
// as long as the call, else a copy in the result's pool.
mi_node *mi_result_node(const mi_node *node);

// Value k of a string node, or the label of value k of a factor's; NULL
// for a missing one, and for a node of another type.
const char *mi_label(const mi_node *x, size_t k);

// The metrics (metrics.c): the name of metric `id`, as METRICS has it; and
// match_metric(): the id of the metric of `div` ("alpha" or "beta") that the
// argument `metric`, `x`, names, or an error.
const char *mi_metric_name(const char *id);
const char *mi_metric_title(const char *id);   // NULL for what is no metric
const char *mi_match_metric(const mi_node *x, const char *div);
// ... that `metric` names, or NULL where that is an error.
const char *mi_metric_match(const char *metric, const char *div);

// A registry's rows, and R's old match_name(): those of `div` that `given`, which has
// letters, names, their ids into `hits` (n_rows): the one whose own id or name it is,
// digits and all; else, by its letters alone (mi_letters()), the one of which it is a
// whole name (id, name or alias), else all with a name that it begins. Returns how many.
typedef struct { const char *id, *div, *name, *alt_ids; } mi_registry_t;
int         mi_match_name(const mi_registry_t *reg, int n_rows, const char *given, const char *div, const char **hits);
// Its letters, of the first n bytes, in lower case, and nothing else.
const char *mi_letters(const char *s, size_t n);
// ... of the letters and the digits.
const char *mi_letters_digits(const char *s);
// Whether `needle` is a whole name of the row, or of any metric (exact_names()).
int         mi_is_name(const mi_registry_t *row, const char *needle);
int         mi_is_metric_name(const char *needle);


//======================================================
// Text, in the call's own memory.
//======================================================
const char *mi_text(const char *fmt, ...) MI_PRINTF(1, 2);

// format(x), as R writes one number with its default options, and
// as.character(x).
const char *mi_format(double x);
// format(x, trim = TRUE) of several, finite and not 0.
const char *const *mi_format_all(const double *x, int n);
const char *mi_format_to(double x, int digits);   // format(x, digits = digits)
const char *mi_as_character(double x);
const char *mi_date_text(double days);   // "2020-02-29", of days since 1970


//======================================================
// What the bindings' tests ask for (call.c).
//======================================================
mi_node *mi_frame_limits(void);    // The limits of the arguments
mi_node *mi_frame_metrics(void);   // The metrics (metrics.c)

#endif
