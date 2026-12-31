// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The frame of a call by name, for functions that take data about the samples
// and give tables (plans/core_call.md, "The frame for data, as built", which
// has the recipe). frame.h has the rest of the frame.
//
//   na_rule(env, 'x', c('groups', 'strata'))   mi_na_rule(&f, INPUT, VARS, 0);
//   var <- alpha_variable(groups, data, ...)   mi_variable_read(&f, "groups", &v);
//   g   <- alpha_factor(var$values)            mi_factor_read(v.values, "groups", &g);
//   data.frame(metric = ..., n = ...)          mi_df_new(n); mi_df_add(df, "metric", ...);
//   if (split_given(...)) return (split_run(environment()))
//                                              if (mi_split_given(&f)) return mi_split_run(&f, "x");
//
// Metadata is a data frame's node: a list of columns, each a vector of one
// value per row, with
//   names      the columns' names (a string node)
//   row.names  the rows' names (a string node), or integers: 1 .. n for rows
//              without names (R's short form of them, c(NA, -n), will do), any
//              others for names that are numbers
//   class      "data.frame"
// A column is a double, integer, logical or string node; a factor is an
// integer node (from 1) with `levels` and the class "factor", or "ordered" and
// "factor"; a date is a double (days since 1970) of the class "Date". A
// binding may also give a matrix (`dim`, `dimnames`), or a vector: its column
// is then named `group`.

#ifndef MIECO_FRAME_DATA_H
#define MIECO_FRAME_DATA_H

#include "frame.h"
#include "formula.h"


//======================================================
// Vectors (frame_vectors.c).
//======================================================

// is.atomic(), but not NULL.
int mi_is_atomic(const mi_node *x);

// x[at]: the n values at `at` (from 0; -1: missing), with their names, and of
// a factor its levels, of a date its class. mi_take_rows(): the rows (or with
// `margin` 2 the columns) of a matrix, x[at, , drop = FALSE].
mi_node *mi_take(const mi_node *x, const int *at, int n);
mi_node *mi_take_rows(const mi_node *x, const int *at, int n, int margin);
// The rows `at` of a data frame, numbered, or named `names`.
mi_node *mi_take_frame(const mi_node *x, const int *at, int n, const char *const *names);

// is.na(x[[k]]).
int mi_is_missing(const mi_node *x, size_t k);

// Nodes of n values: copies, in the result's pool.
mi_node *mi_strings(const char *const *s, int n);
mi_node *mi_ints(const int *v, int n);
mi_node *mi_dbls(const double *v, int n);     // NA becomes NaN, as alpha_nan() has it.
mi_node *mi_string(const char *s);
mi_node *mi_int(int v);
mi_node *mi_dbl(double v);
mi_node *mi_flag(int v);
mi_node *mi_matrix(const double *x, int n, int p, const mi_node *rows, const mi_node *cols);  // names: NULL for none; x NULL: zeros, to fill

// A list by names: mi_list(3, "x", x, "groups", g, "name", NULL): R's NULL
// for a NULL.
mi_node *mi_list(int n, ...);

// c(...) of a string: one that ends with NULL.
mi_node *mi_words(const char *const *s);


//======================================================
// Factors by the unified rules (alpha_factor(), R/alpha_tests.r;
// plans/core_formula.md): a factor's own levels, those that occur; FALSE
// before TRUE; numbers in their order; text by code point. A factor's level
// NA is a value like any other, called "NA".
//======================================================
typedef struct {
  int            n;
  int           *code;      // From 0; -1: missing.
  int            n_levels;
  const char   **levels;
  int            ordered;
  const mi_node *names;     // The values' names, or NULL.
  int            na_level;  // The level that is R's NA, from 0, or -1.
} mi_factor_t;

// Of the argument (or column) `what`, for a message: a class of values that
// the core has no order for (POSIXct) isn't native.
void     mi_factor_read(const mi_node *x, const char *what, mi_factor_t *g);
// ... as dirmult_contrast() and the other tests of features read `groups`
// (match(x, sort(unique(x)))): two numbers are two groups, though they have
// one text.
void     mi_groups_read(const mi_node *x, const char *what, mi_factor_t *g);
mi_node *mi_factor_node(const mi_factor_t *g);
// The same values without the levels that none has, those `keep` marks.
void     mi_factor_keep(const mi_factor_t *g, const char *keep, mi_factor_t *out);


//======================================================
// Metadata, and arguments with a value per sample
// (frame_data.c).
//======================================================

// `data` as the functions read it (alpha_data(), R/alpha_tests.r).
typedef struct {
  const mi_node      *node;    // The data frame, or NULL: none given.
  int                 n;       // Rows.
  const char *const  *rows;    // Their names, or NULL when they have none.
} mi_data_t;

int  mi_data_read(const mi_node *x, mi_data_t *d, mi_formula_err_t *err);   // MI_F_OK, or the error

// make.unique(): those that repeat an earlier one get ".1", ".2", ...
const char *const *mi_make_unique(const char *const *s, int n);

// as.matrix() of a data frame of numbers (true and false among them), or NULL
// for another.
const mi_node *mi_df_matrix(const mi_node *x);

// sample_data() (R/design.r): the samples in a column `.sample` as row names.
// mi_frame_begin() has done this with `data`.
const mi_node *mi_sample_data(const mi_node *x);
// A data frame whose columns all have a name, for whoever compares names: "NA" for a
// missing one, as R prints it; and V1, V2, ... when it has none at all, as a matrix's have.
// (R's users make such frames, with unname().) Anything else: as it is.
const mi_node *mi_columns_named(const mi_node *x);

// An argument's samples: a count table, distances, a table with a row per
// sample, or a vector (na_input_samples(), R/design.r).
enum { MI_S_VECTOR = 1, MI_S_ROWS, MI_S_DIST, MI_S_SQUARE, MI_S_TABLE, MI_S_LIST };
typedef struct mi_samples mi_samples_t;
struct mi_samples {
  const mi_node      *x;
  int                 kind;      // MI_S_*
  int                 n;
  const char *const  *labels;    // Their names, or NULL.
  int                 margin;    // Of a count table; else 0.
  mi_samples_t       *els;       // MI_S_LIST: of each element.
};

// 0 when `x` has none that can be read. `name`: "x", "dm", "counts" or "ord",
// what kind of input it is. `margin`: for a table of `x`, else 0.
int            mi_samples_read(const mi_frame_t *f, const mi_node *x, const char *name, int margin, mi_samples_t *s);
// The input with only the samples that `keep` marks (na_input_subset()).
const mi_node *mi_samples_keep(const mi_samples_t *s, const char *keep);

// per_sample() (R/design.r): the values of `v`, the argument `arg`, one per
// sample of `ref` ("`x`"): a column of `data`, or a vector matched to the n
// samples `labels` by name, else in order. `rows`: each sample's row of
// `data` (mi_match_rows()). *out gets the values.
int mi_per_sample(const mi_node *v, const char *arg, const mi_data_t *data, const int *rows,
                  const char *const *labels, int n, const char *ref, const mi_node **out, mi_formula_err_t *err);

// sample_values() (R/alpha_tests.r): the same with `data` as given, whose rows
// it matches; an error ends the call. NULL for an argument that is NULL.
const mi_node *mi_sample_values(const mi_frame_t *f, const char *arg, const char *const *labels, int n, const char *ref);

// cross_y() (R/cross_assoc.r) of names of columns of `data`: these, of numbers,
// for the n samples whose rows of `data` are `rows`. (call_ord_pairs.c)
mi_node *mi_named_columns(const mi_node *y, const mi_data_t *data, const int *rows, int n, const mi_node *samples);

// alpha_variable(): `groups` (or `arg`), which must be given.
typedef struct {
  const mi_node *values;
  const char    *column;   // Its name in `data`, or NULL.
} mi_variable_t;
void mi_variable_read(const mi_frame_t *f, const char *arg, const char *const *labels, int n, const char *ref, mi_variable_t *v);

// test_groups() (R/mieco_test.r), but for its `strata`: the same for the tests
// of distances and of features, whose `data` is a table and which refuse a
// missing value.
void mi_test_groups(const mi_frame_t *f, const char *const *labels, int n, const char *ref, mi_variable_t *v);


//======================================================
// The rule for missing metadata (?mieco_missing):
// sample_scan(), na_rule() and sample_subset().
//======================================================
#define MI_MAX_VARS 40

typedef struct {
  int                 n;
  const char *const  *labels;
  int                 n_inputs;
  const char         *input[MI_MAX_VARS];
  mi_samples_t        xs[MI_MAX_VARS];
  mi_data_t           data;
  const int          *rows;                  // Each sample's row of `data`.
  mi_names_t          columns;               // Those that the call uses.
  int                 n_values;              // Arguments given as values,
  const char        **value_of;
  const mi_node     **value;                 // ... one per sample;
  int                 n_tables;              // as tables,
  const char        **table_of;
  int               **table_rows;            // ... each sample's row;
  int                 n_dists;               // as distances.
  const char        **dist_of;
  char               *miss;                  // By sample: one is missing,
  const mi_node      *miss_names;            // (R's names of that vector)
  mi_names_t          na_columns, na_args;   // in these.
} mi_scan_t;

// `inputs` and `vars` end with NULL; `margin` is for an input `x` that is a
// table (0: none). Returns 0 when the arguments can't be read: the function's
// own checks then say why.
// `vars` can be of any number.
int mi_sample_scan(const mi_frame_t *f, const char *const *inputs, const char *const *vars, int margin, mi_scan_t *s);

// 1 for a count table that the binding turned (`.margin`), whose `margin` is
// the user's word for where its samples were; 0 for that of an object
// (`.object`), which says itself where they are, and whose `margin` becomes that.
int mi_table_turned(const mi_node *x);

// Replaces the inputs, `data` and the arguments of the scan with those of the
// samples kept: in the frame, whose values (mi_frame_value()) are then these.
void mi_sample_subset(mi_frame_t *f, const mi_scan_t *s, const char *keep);

// na_rule(): leaves out the samples with a missing value in a variable that
// the call uses, with one warning. Returns which were kept, or NULL when none
// was left out.
const char *mi_na_rule(mi_frame_t *f, const char *const *inputs, const char *const *vars, int margin);
// na_drop_warning(): that m of n samples were left out (`dropped`: their names, or numbers
// from 1; `shown`, as text) for a missing value in `where`, the n_cols columns or arguments `cols`.
void mi_na_dropped(mi_node *dropped, const char *const *shown, int m, int n, const char *where, const char *const *cols, int n_cols);

// The frame's argument `name`, replaced.
void mi_frame_replace(mi_frame_t *f, const char *name, const mi_node *value);


//======================================================
// Checks of arguments that several families have: each
// ends the call with R's error.
//======================================================
// at_most() (R/validate.r): the most that the argument `arg`, which sizes memory, may be. Returns `v`.
int         mi_at_most(double v, const char *arg, int most);
int         mi_flag_arg(const mi_frame_t *f, const char *name);          // alpha_flag(): TRUE or FALSE
double      mi_conf_level(const mi_frame_t *f);                          // alpha_conf_level()
const char *mi_pairwise_method(const mi_frame_t *f, int pairwise, int given);   // pairwise_method(): NULL without pairwise
int         mi_given(const mi_frame_t *f, const char *name);             // !missing(name)

// dirmult_contrast(): each sample's side of `contrast` (1, 2 or 0), and the
// groups' numbers (from 0; ref -1: all others). `contrast` NULL: groups
// `trt` and `ref`, as they come in.
void mi_contrast_sides(const mi_factor_t *g, const mi_node *contrast, int *trt, int *ref, int *side);

// message(): a line for the user that no class goes with.
void mi_note(const char *fmt, ...) MI_PRINTF(1, 2);

// name_list(): 'a', 'b', ... and 3 more (mi_name_list() is of formula.h).


//======================================================
// `zeros`, of the tests of features (da_zeros(),
// R/da_test.r; frame_zeros.c): when it is given, `counts`
// becomes the table that replace_zeros() makes of it.
//======================================================
void mi_zeros_arg(mi_frame_t *f);
const char *mi_zero_method(const char *name, int raise);   // match_zero_replacement(): the id, or an error (or NULL).

// name_list() of the samples or features `at` (from 0), by their names or, where
// these are NULL, by number.
const char *mi_whose(const int *at, int n, const mi_node *names);

// A record of what was done to a table, `norm` (or NULL), and then `step`.
mi_node *mi_norm_and(const mi_node *norm, const char *step);

// strcmp() of two strings, for qsort().
int mi_cmp_text(const void *a, const void *b);


//======================================================
// The taxonomy (R/taxonomy_tree.r, R/count_rollup.r).
//======================================================

// taxonomy_table(): a matrix of text, the features by the ranks, highest
// first. `features`: whose rows to take, in order, or NULL: all. TRUE stands
// for the taxonomy that `counts` carries, which its binding gives as the
// node's attribute `.taxonomy`.
typedef struct {
  int                 n, n_ranks;
  const char        **name;       // n x n_ranks by column; NULL: missing
  const char *const  *features;   // or NULL
  const char *const  *ranks;
} mi_taxonomy_t;
void mi_taxonomy_read(const mi_node *x, const mi_node *counts, const char *const *features, int n_features, mi_taxonomy_t *t);

// `feature_groups`: one value per feature, or the name of a rank of the
// taxonomy that `counts` carries (feature_groups_rank(), rollup_groups()).
typedef struct {
  int           *index;      // Each feature's group, from 0.
  int            n_groups;
  const char   **labels;     // In the output's order.
} mi_feature_groups_t;
// ... which feature_groups_rank() makes a vector of, before `counts` is checked.
const mi_node *mi_feature_rank(const mi_node *x, const mi_node *counts);
mi_node       *mi_feature_match(const mi_node *x, const char *const *features, int n_features);   // ... and those, in the features' order.
void mi_feature_groups(const mi_node *x, const mi_node *counts, const char *const *features, int n_features, mi_feature_groups_t *g);


//======================================================
// Results that are data frames (frame_vectors.c). Rows
// are numbered; attributes set later come after `names`,
// `row.names` and `class`, as in R.
//======================================================
mi_node       *mi_df_new(int n_rows);
void           mi_df_add(mi_node *df, const char *name, mi_node *column);
int            mi_df_rows(const mi_node *df);
void           mi_df_row_names(mi_node *df, const char *const *names);   // n_rows
// `row.names` after `class`: the order that data.frame(), cbind() and rbind()
// leave, where that of a table whose rows or columns were taken with [ (or
// renumbered with rownames<-) is the other. A test of parity says which a
// result has.
void           mi_df_built(mi_node *df);
// The columns after one another: cbind().
void           mi_df_bind(mi_node *df, const mi_node *more);
// da_term_covariate() (R/da_plots.r): of the covariates `covs` of a test of features
// by a model, that of the term of interest, or the first. (call_ratios.c)
const char    *mi_term_covariate(const mi_node *x, const mi_names_t *covs);
// The rows of `n` tables of the same columns, one under the other: rbind().
mi_node       *mi_df_stack(const mi_node *const *tables, int n);
// alpha_rows(): the same for tables with a row per metric, by metric.
mi_node       *mi_df_by_row(const mi_node *const *tables, int n);

// attr(x, name) <- value, unless it is NULL.
void           mi_set(mi_node *x, const char *name, mi_node *value);

// new_mieco() with all that it takes; mi_new_mieco() is this with a title and
// the plots of the kind.
typedef struct {
  const char *const *kind;         // Ends with NULL, as the others.
  const char *const *base;         // The class after "mieco".
  const char        *title;        // NULL: a default one, `auto_title`, or the
  const char        *auto_title;   // ... function's name (default_title()).
  const char *const *plots;        // NULL: those of the kind.
  const char        *norm;
} mi_stamp_t;
void           mi_stamp(const mi_frame_t *f, mi_node *x, const mi_stamp_t *s);

// title_of(): "<what> of <from>".
const char    *mi_title_of(const char *what, const char *from);
// alpha_metric_name(): "Shannon Diversity Index" for "shannon"; what is no
// metric as it is.
const char    *mi_value_title(const char *label);


//======================================================
// `split` (R/split.r, frame_split.c): the function once
// for each level of a column, and the results together.
//======================================================

// split_given(): 1 when `split` was given.
int      mi_split_given(const mi_frame_t *f);
// split_run(). What the function is to it is its row of MI_SPLIT_FNS.
mi_node *mi_split_run(mi_frame_t *f);

// `split` of a function that draws the levels itself, and doesn't run once for each
// (cb_split(), which plot_composition() and plot_abundance() had): each sample's level, and
// split_info() as a result has it. The samples with a missing value are left out of the
// frame's `counts`, `data` and the arguments `vars` (which end with NULL), with the warning.
typedef struct {
  const char  *by;         // The column, or NULL.
  int          n_levels, m;
  const char **levels;
  int         *level;      // Of each of the m samples kept, from 0,
  int         *kept;       // ... and its place among all of them, from 0.
  mi_node     *info;
} mi_split_samples_t;
void     mi_split_samples(mi_frame_t *f, const char *const *vars, mi_split_samples_t *out);
// split_why() (R/split_reasons.r), for a test: the text of an error as a
// reason. `labels` and `same`: string nodes with names.
const char *mi_split_why(const char *msg, const mi_node *labels, const mi_node *same, int n);

// The first match of a pattern in `text`: 1, with where its first group is in
// *from and *to (or the whole match), or 0. Of regular expressions it knows
// . [a-z] [^a-z] ( | ) * + ? ^ $ and \ (pattern.c).
int mi_pattern(const char *pattern, const char *text, int *from, int *to);


//======================================================
// The R package's registries (frame_tables.c, written by
// data-raw/frame_tables.r). Each ends with a NULL name.
// `words`: several, with spaces between.
//======================================================
typedef struct { const char *name; double min, max; } mi_limit_t;
typedef struct { const char *fn, *arg; double most; } mi_count_t;
typedef struct { const char *fn, *title; int values; } mi_title_t;   // values: of kind "alpha"
typedef struct { const char *name, *words; } mi_words_t;
typedef struct {
  const char *fn, *input, *vars, *main, *unit;
  const char *tables;      // "tests:metric,term pairwise:metric"; "means:*":
                           // by every column that sets a mean apart.
  const char *keep;
  int         p_always;
  int         absent;      // Features may be absent from a level (R/split_da.r).
  const char *draws;       // "n_bootstraps bootstrap samples": behind a p-value.
  const char *more;        // What else its row has, that the core's split
} mi_split_fn_t;           // doesn't know yet; NULL: nothing.

typedef struct { const char *id, *setting; int number, by_default; const char *values; } mi_da_setting_t;

extern const mi_limit_t    MI_LIMITS[];
extern const mi_count_t    MI_COUNT_LIMITS[];   // R's COUNT_LIMITS (R/validate.r, which has the rule)
extern const mi_title_t    MI_TITLES[];
extern const mi_words_t    MI_PLOTS[], MI_PARTS[], MI_SPLIT_PLOTS[];
extern const mi_split_fn_t MI_SPLIT_FNS[];
extern const mi_words_t    MI_DA_EFFECTS[];     // Of DA_TESTS: the column of each method's effect.
extern const mi_da_setting_t MI_DA_SETTINGS[];  // What da_sensitivity() varies (call_sensitivity.c).
// The methods of the wrappers (alpha_test() and the like), each registry's rows
// together: `div` is its name, "ALPHA_TESTS".
extern const mi_registry_t MI_METHODS[];
int         mi_is_method(const char *reg, const char *needle);   // (call_power.c)
int         mi_exact_method(const char *reg, const char *id);   // ... by its id
const char *mi_no_alpha_test(const char *needle);               // match_alpha_test()'s `other`
const char *mi_match_da_test(const mi_node *x);                 // match_da_test(): its id (call_wrappers.c)
const char *mi_match_dist_test(const mi_node *x, const mi_names_t *of);   // match_dist_test(), of the tests with these ids, or (NULL) of all
const char *mi_match_ord(const mi_node *x, int counts);         // match_count_ord(), or match_dist_ord()
const char *mi_match_metric_of(const mi_node *x, const mi_names_t *of);   // mi_match_metric(), of the metrics with these ids
// The method that dist_test(), alpha_test(), da_test() or da_sensitivity() runs for `test`.
const char *mi_wrapped_test(const char *fn, const mi_node *test);
int         mi_da_has_model(const char *id);                    // ... whose `design` is "model".
const char *mi_match_row(const mi_node *x, const char *arg, const char *reg, const char *(*other)(const char *needle));
const char *mi_match_row_of(const mi_node *x, const char *arg, const char *reg, const char *(*other)(const char *needle), const mi_names_t *of);
const char *mi_match_test(const mi_node *x, const char *reg, const char *(*other)(const char *needle));

const char *mi_words_of(const mi_words_t *table, const char *name);   // Or NULL.
// Word k of `words`, or NULL past the last.
const char *mi_word(const char *words, int k);

// The tables as a node, for the test that compares them with R's.
mi_node *mi_frame_registries(void);

#endif
