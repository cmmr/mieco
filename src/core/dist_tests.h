// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What the tests of distances share, run by name (plans/core_call.md, "Family
// B4, as built"): dist_vector(), perm_matrix(), perm_p() and their kin, each
// named beside the R function that it follows. For call_dist_tests.c,
// call_mantel.c and call_mirkat.c.

#ifndef MIECO_DIST_TESTS_H
#define MIECO_DIST_TESTS_H

#include "frame_data.h"

// dist_vector(): distances in any form, a data frame too, of argument `arg`.
typedef struct {
  const double       *dm;       // The lower triangle, by column.
  int                 n;
  size_t              N;        // n (n - 1) / 2
  const char *const  *labels;   // Or NULL.
  const char         *title;    // mieco_title(), or NULL.
} dt_dist_t;
void        dt_dist(const mi_node *x, const char *arg, dt_dist_t *d);
// as.matrix() of a data frame, for its distances or coordinates (any other as it is).
const mi_node *dt_as_matrix(const mi_node *x);
int         dt_is_distances(const mi_node *m);   // mantel_is_dist()
// The place of the pair (a, b), a != b, from 0.
static inline size_t dt_pair (int n, int a, int b) { return a < b ? dist_col_start(a, n) + (size_t) (b - a - 1) : dist_col_start(b, n) + (size_t) (a - b - 1); }

// The frame's `dm`, read, and "at least <min> samples"; missing: R's words.
void        dt_dm(const mi_frame_t *f, int min, dt_dist_t *d);

// perm_matrix(): `permutations`, a number or a matrix of them.
typedef struct { int n_perm; const int *perms; } dt_perm_t;   // perms: n x n_perm, from 0, or NULL
void        dt_perms(const mi_frame_t *f, int n, const char *unit, dt_perm_t *pm);
#define     dt_perm_matrix(f, n, pm) dt_perms(f, n, "sample", pm)
void        dt_not_both(const dt_perm_t *pm, const int *strata);   // "Give `strata` or a `permutations` matrix, not both."
const char *dt_how(const dt_perm_t *pm, const int *strata);
perm_source_t dt_source(const dt_perm_t *pm, int n, const int *strata, int seed);

// changed_within(): the first plot whose samples differ in `x`, by the place of
// the first of its samples, or -1; *text: how. (call_dist_tests.c)
int         dt_changed_within(const mi_node *x, const mi_node *plots, const char **text);

// formula_variables()'s text and terms, one variable each; and term k's: its values
// by sample, a column of `data` as it is or what arithmetic made, and its *name;
// returns whether it is a column's. (call_mantel.c)
void        dt_formula_terms(const char *text, const mi_node *data, const int *rows, int n, const char *msg, const char *given, mi_terms_t *t, mi_model_frame_t *mf);
int         dt_variable_of(const mi_terms_t *t, const mi_model_frame_t *mf, int k, const mi_node *data, const int *rows, int n, const char **name, const mi_node **x);

// strata_codes(), of an argument's values by sample; NULL for none.
const int  *dt_strata_codes(const mi_node *values);
const int  *dt_strata(const mi_frame_t *f, const dt_dist_t *d);   // `strata`, by sample

// test_group_values(): `groups`, a factor, and the strata.
const int  *dt_groups(const mi_frame_t *f, const dt_dist_t *d, mi_factor_t *g);
// test_groups()'s `data`: a column per column of `data`, by sample, and the
// groups in the column *col (which this names).
mi_node    *dt_data(const mi_frame_t *f, const dt_dist_t *d, const mi_variable_t *v, const char **col);

// match.arg(x, choices) of argument `name`, whose choices are `words`: which
// one; the frame then has it in full. And pmatch() alone: -1 for none.
int         dt_choice(mi_frame_t *f, const char *name, const char *words);
int         dt_pmatch(const mi_node *x, const char *words);
// ... with mieco's own error (decay_choice()): "`fit` must be one of 'ols', 'glm'."
const char *dt_one_of(const mi_frame_t *f, const char *name, const char *words, const char *end);
// The frame's argument, assigned: it counts as given from then on.
void        dt_assign(mi_frame_t *f, const char *name, const mi_node *value);

// perm_p() and perm_z(), of one statistic.
enum { DT_GREATER, DT_LESS, DT_TWO_SIDED };
#define DT_TOL 1.4901161193847656e-08   // sqrt(.Machine$double.eps)
double      dt_perm_p(double stat, const double *perm, int n_perm, int alternative, double tol);
double      dt_perm_z(double stat, const double *perm, int n_perm);

double     *dt_doubles(size_t n);              // mi_alloc()'s
mi_node    *dt_nums(const double *x, size_t n);   // A node of them, NA and NaN as they are.
mi_node    *dt_named(const double *x, int n, const char *const *names);
mi_node    *dt_matrix(const double *x, int n, int p, const char *const *columns);   // columns NULL: no dimnames
void        dt_std(const double *v, size_t n, int ranks, double *out);   // mantel_std()

// One pair or more of the groups, each a test of its own (pairwise_table()).
// `stats`: "F R2", the names of the statistics, of which the first is the
// result's `statistic` and the second its element `second`. `strata`: by sample, given to
// the test's argument `strata_arg`. `more`: one more argument for each.
typedef struct { const char *stats, *second, *strata_arg, *more; const mi_node *value; } dt_pairs_t;
mi_node    *dt_pairwise(const mi_frame_t *f, const dt_dist_t *d, const mi_factor_t *g, const mi_node *strata,
                        const dt_perm_t *pm, const char *p_adjust, const dt_pairs_t *how);
// "Pair a-b" names, and p.adjust().
const char **dt_pair_names(const mi_factor_t *g);
void        dt_row_names(mi_node *df, const char *const *names);   // data.frame()'s error of two alike
void        dt_warning(const char *text);   // Of any length.
mi_node    *dt_p_adjust(const double *p, int n, const char *method);

// new_mieco_test(). `fields`: the method's own, a list with names.
typedef struct {
  const char *kind, *title, *from, *stat;
  double      value, p, z;
  int         n_perm, n;
  const double *perm;
  int         n_kept;                    // Values of `perm`.
  const char *permutation;               // or NULL
  const char *plots;                     // "null bar"; NULL: those of the kind
} dt_test_t;
mi_node    *dt_result(const mi_frame_t *f, const dt_test_t *t, const mi_node *fields);
// as.data.frame(fit, part = part) (R/as_data_frame.r) of what a test has beside
// its own row, `table`, `pairwise` and `kernels`, and of distance_decay()'s
// `pairs`; or NULL.
const mi_node *dt_table(const mi_node *fit, const char *part);

// A formula's node; and formula_dm() (R/ord_utils.r), `dm ~ a + b` in the
// frame's `dm` (call_dist_tests.c).
mi_node    *dt_formula(const char *text);
void        dt_formula_dm(mi_frame_t *f);

// The argument `strata` of model_design() (R/ord_utils.r), by the rows of `data`; NULL: none.
const mi_node *dt_row_strata(const mi_node *strata, const mi_data_t *data);

// default_columns() (R/design.r) for `cols`, columns of `data`: those that say
// something about the samples of `dm` (or `counts`, or `x`); the others in a message and in
// *left_out (by name, why; or NULL). Returns the columns kept, a string node.
// columns_informing() and say_left_out(): of p columns, among n rows of them, the
// names of those that can say something of the samples, or NULL for all.
mi_node    *dt_columns_informing(mi_frame_t *f, const char *const *names, const mi_node *const *x, int p, const int *rows, int n, mi_node **left_out);
mi_node    *dt_default_columns(mi_frame_t *f, const mi_node *cols, mi_node **left_out);

// What phylo_signal() (call_phylo.c) shares with bioenv() and
// mantel_correlogram() (call_mantel.c). The numeric columns of `data`, but for
// `g_col`, that say something about the samples: `data` becomes these (and
// g_col); `none`: the error when none is numeric, or NULL.
const mi_node *dt_numeric_columns(mi_frame_t *f, const mi_data_t *d, const char *g_col, const char *none, mi_node **left_out);
// bioenv_vars(): the variables of `formula` (NULL: every numeric column), n rows
// by name->n; `why` ends the error of one that isn't numeric.
double     *dt_env_vars(const mi_node *formula, const mi_data_t *d, const int *rows, int n, const char *g_col, const char *why, mi_names_t *name);
// correlogram_core(), without its class: of the pairs of n `unit`s (NULL: of
// samples) whose distances are x and y.
typedef struct { int method, alternative, cutoff, progressive; const char *p_adjust, *unit; const dt_perm_t *pm; const int *strata; } dt_classes_t;
enum { DT_PEARSON, DT_SPEARMAN, DT_KENDALL };
mi_node    *dt_correlogram(mi_frame_t *f, const double *x, const double *y, int n, const dt_classes_t *o);
const char *dt_correlogram_adjust(const mi_frame_t *f);   // correlogram_p_adjust()

#endif
