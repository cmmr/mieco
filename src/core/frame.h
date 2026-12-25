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
  MI_DEF_CPUS       // n_cpus()
};

typedef struct {
  const char *name;
  int         def;   // MI_DEF_*
  double      num;   // The default, of the first three types with one.
  const char *str;   // Of MI_DEF_STRING.
} mi_arg_t;

#define MI_ARG(name)          { name, MI_DEF_NONE,    0, NULL }
#define MI_ARG_NULL(name)     { name, MI_DEF_NULL,    0, NULL }
#define MI_ARG_LGL(name, x)   { name, MI_DEF_LOGICAL, x, NULL }
#define MI_ARG_INT(name, x)   { name, MI_DEF_INTEGER, x, NULL }
#define MI_ARG_DBL(name, x)   { name, MI_DEF_DOUBLE,  x, NULL }
#define MI_ARG_STR(name, s)   { name, MI_DEF_STRING,  0, s }
#define MI_ARG_CPUS           { "cpus", MI_DEF_CPUS,  0, NULL }
#define MI_ARGS_END           { NULL, 0, 0, NULL }

#define MI_MAX_ARGS 32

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
// The frame: the call's record and its arguments.
//======================================================
typedef struct {
  const char     *fn;
  const mi_arg_t *table;
  int             n_args;
  const mi_node  *value[MI_MAX_ARGS];   // As given, else the default; NULL
                                        // for `cpus` or a required one that
                                        // was not given.
  char            given[MI_MAX_ARGS];

  // mieco_begin()'s record: the step of the history that mi_new_mieco()
  // writes, each part NULL when it has none.
  mi_node        *kept;         // `args`: those given other than the default,
  int             kept_last;    // ... and what "auto" chose; 1: after the rest
  mi_node        *omitted;      // The names of those too large to keep.
  mi_node        *inputs;       // The histories of further mieco results
  const mi_node  *prior;        // ... of the first among the arguments,
  const mi_node  *prior_norm;   // and its `norm`.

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
  double     theta;
  const mi_node *tree_node;     // `tree`, or the one that `counts` carries
  mi_tree_t  tree;
} mi_frame_t;

// mieco_begin(): the arguments of the call, and its record. An argument may
// have attributes by which a binding speaks to the core (plans/core_call.md,
// "Nodes"): `.given`, `.margin`, `.error`.
void mi_frame_begin(mi_frame_t *f, const char *fn, const mi_node *args);

// norm <- '<norm>': for a function whose `norm` is fixed (whatever its
// argument `norm` says, if it has one: divergence()).
void mi_frame_norm(mi_frame_t *f, int norm);

// validate_args(): every argument, and a fixed `norm`, checked in R's order.
void mi_validate_args(mi_frame_t *f);

// assert_integer_counts()
void mi_assert_integer_counts(const mi_frame_t *f);

// 1 if a stored value of `counts` is below 0.
int  mi_any_negative(const mi_frame_t *f);

// The names of norm code `norm` ("percent") and of the norm that the argument
// `norm` starts (its code, or -1).
const char *mi_norm_id(int norm);
int         mi_norm_starting(const mi_node *x);

// 1 for a `pseudocount` that is left to be chosen, and check_limits()'s check
// that a number above 0 was given for argument `name`.
int    mi_is_auto(const mi_node *x);
double mi_check_positive(const mi_node *x, const char *name);

// 1 if `x` is one number, not missing, which *out gets.
int mi_one_number(const mi_node *x, double *out);

// say_auto(): a message of what "auto" chose for `arg`, `shown` (and why),
// and the history's record of it, `value`.
void mi_say_auto(mi_frame_t *f, const char *arg, double shown, const char *why, double value);

// warn_unrooted(tree)
void mi_warn_unrooted(const mi_frame_t *f);

// The value of argument `name`, or NULL.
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

// An argument's node (or part of one) for the result: itself when both live
// as long as the call, else a copy in the result's pool.
mi_node *mi_result_node(const mi_node *node);

// Value k of a string node, or the label of value k of a factor's; NULL
// for a missing one, and for a node of another type.
const char *mi_label(const mi_node *x, size_t k);

// The name of metric `id`, as METRICS has it.
const char *mi_metric_name(const char *id);


//======================================================
// Text, in the call's own memory.
//======================================================
const char *mi_text(const char *fmt, ...) MI_PRINTF(1, 2);

// format(x), as R writes one number with its default options.
const char *mi_format(double x);


//======================================================
// What the bindings' tests ask for (call.c).
//======================================================
mi_node *mi_frame_limits(void);    // The limits of the arguments
mi_node *mi_frame_metrics(void);   // The metrics' names

#endif
