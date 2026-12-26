// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What the associations and networks by name share (plans/core_call.md, "Family
// B7, as built"): call_assoc.c, call_cross.c, call_network.c. Ported from
// mieco's own R code (MIT, the owner's), whose functions are named here.

#ifndef MIECO_ASSOC_H
#define MIECO_ASSOC_H

#include "dist_tests.h"
#include "cross_assoc.h"

#define IS_NULL(x) (!(x) || (x)->type == MI_T_NULL)

//======================================================
// Arguments (call_assoc.c).
//======================================================

// The whole number that argument `name` must be, of at least `least`; `what`
// follows "must be" in the error.
int    mi_count_arg(const mi_frame_t *f, const char *name, double least, const char *what);
int    mi_whole(const mi_frame_t *f, const char *name, int least);   // "a single positive integer", or non-negative

// check_limits() (R/validate.r) of a number from `lo` to `hi` (infinite: no
// such limit), of which EXCLUSIVE ones aren't in it.
enum { MI_LO_X = 1, MI_HI_X = 2, MI_WHOLE = 4, MI_NULL_OK = 8 };
double mi_limits(const mi_frame_t *f, const char *name, double lo, double hi, int flags);

// `x` is one string, one of `words` ("a b c"): its place, or -1. With `fold`,
// in any case.
int    mi_one_of(const mi_node *x, const char *words, int fold);

// The argument is one of the words, or the start of just one, in any case (or it
// is all of them, a default, for the first): its place. The error's words have
// `quote`s.
int    mi_word_start(const mi_frame_t *f, const char *name, const char *words, char quote);

// sort(unique(x)), of n values, none missing; and each one's place among them.
double *mi_sort_unique(const double *x, int n, int *n_unique, int *at);

// The samples of a table, distances or a variable, and their rows of the argument
// `data`, which mi_samples_data() matches to them.
typedef struct {
  int                n;
  const char *const *labels;     // Or NULL.
  const char        *ref;        // "`x`"
  mi_data_t          data;
  const int         *rows;       // Each sample's row of `data`, or NULL.
} mi_samples_of_t;
int    mi_is_table(const mi_node *x);   // A data frame or a matrix.
void   mi_samples_data(const mi_frame_t *f, mi_samples_of_t *s);

static inline int *mi_int_alloc (size_t n) { return (int *) mi_alloc(n + 1, sizeof(int)); }

// Raises an error that no argument caused (stop_mieco()).
MI_NORET void mi_stop(const char *fmt, ...) MI_PRINTF(1, 2);

// The error that a call of mi_try()'s ended with, for its caller; and what it said.
MI_NORET void mi_outcome_raise(const mi_outcome_t *o);
void          mi_outcome_say(const mi_outcome_t *o);

//======================================================
// Associations among a table's features: a `dist` (call_assoc.c).
//======================================================

// FEATURE_ASSOCS (R/feature_assoc.r): what is said of method `id`, 0 for what
// is none of them.
enum { MI_ASSOC = 1, MI_SIMILARITY = 2, MI_FISHER_Z = 4, MI_SPARSE = 8, MI_STRICT = 16 };
int         mi_assoc_info(const char *id);
const char *mi_assoc_name(const char *id);   // "SparCC Correlation"

// The packed triangle of D features' associations, with the attributes of a
// `dist`; mi_set() then adds the method's, and mi_assoc_end() the class and the
// record, and what `clust` asks for. `from`: title_of()'s, or NULL.
mi_node *mi_assoc_new(const char *id, const double *r, int D, const mi_node *features, int n_samples);
void     mi_assoc_end(const mi_frame_t *f, mi_node *r, const char *id, const char *from, const char *norm, const char *const *plots);

// feature_set() (R/log_ratio.r): the features that `x` selects, from 0, in
// increasing order; returns how many.
int      mi_feature_set(const mi_node *x, const mi_node *features, int D, const char *arg, int **at);
// ... of another table than `counts`, called `src` ("the result").
int      mi_feature_set_of(const mi_node *x, const mi_node *features, int D, const char *arg, const char *src, int **at);

//======================================================
// The table of assoc_pairs() and assoc_network() (R/assoc_pairs.r).
//======================================================
typedef struct {
  int           n, whole;     // Features; of whole numbers (a matrix of the type integer).
  size_t        P;            // Pairs.
  const double *values;
  const char  **labels;
  const int    *position;     // Each feature's place in the input, from 1.
  const char   *method;       // Or NULL.
  const double *p_value, *stability;   // Or NULL.
} mi_pairs_in_t;
void     mi_pairs_input(const mi_node *x, mi_pairs_in_t *a);

// assoc_threshold(): the cutoff, and whether it is strict.
double   mi_pairs_threshold(mi_frame_t *f, const mi_node *x, const char *method, const mi_node *threshold, int *strict);

// assoc_select(): the k pairs that pass, strongest first.
typedef struct {
  int          k;
  int         *at;            // Of the packed pairs, from 0.
  const char **from, **to;
  int         *pos_from, *pos_to;
  double      *p_adjusted;    // Of every pair, or NULL.
} mi_selected_t;
void     mi_pairs_select(const mi_pairs_in_t *a, double threshold, double alpha, const char *p_adjust, int strict, mi_selected_t *s);
// `p_adjust`; and `alpha`, NaN for none.
const char *mi_pairs_p_adjust(const mi_frame_t *f);
double      mi_pairs_alpha(const mi_frame_t *f);
// ... as the table `pairs`.
mi_node *mi_pairs_table(const mi_pairs_in_t *a, const mi_selected_t *s);

//======================================================
// Correlations of two tables (cross_tables.c).
//======================================================

// cross_x(): argument `arg` of the frame, with its `margin`, `norm` and
// `pseudocount`: the normalized table, dense or by columns.
typedef struct {
  ca_table_t         x;
  const char *const *samples;    // Or NULL.
  const char       **features;   // Numbered, for a table without their names.
  const mi_node     *names;      // The features' own names, or NULL.
} mi_cross_x_t;
void mi_cross_x(mi_frame_t *f, const char *arg, mi_cross_x_t *x);

#endif
