// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What the functions that learn groups from a table share, as calls by name
// (plans/core_call.md, "Family B10, as built"): call_discrim.c, call_diablo.c,
// call_forest.c. Ported from mieco's own R code (MIT, the owner's), whose
// functions are named here.

#ifndef MIECO_LEARN_H
#define MIECO_LEARN_H

#include "ord.h"
#include "ecomatrix.h"

//======================================================
// Arguments.
//======================================================

// splsda_whole(), as an int at most INT_MAX; the vector of splsda_n_features();
// and splsda_match(): which of `choices` (which ends with NULL).
int  mi_whole_least(const mi_frame_t *f, const char *arg, int lo);
int *mi_n_features_read(const mi_node *x, int *n);
int  mi_match_word(const mi_frame_t *f, const char *arg, const char *const *choices);
double mi_tol_above_0(const mi_frame_t *f);
void mi_check_local_norm(int norm);                          // splsda_local_norm()

// `groups` of the table's samples (test_groups()), as a factor; at_least_two:
// splsda_groups()'s error. mi_groups_node(): this factor, named by the samples.
void     mi_learn_groups(const mi_frame_t *f, const char *const *ids, int n, int at_least_two, mi_factor_t *g);
mi_node *mi_groups_node(const mi_factor_t *g, const mi_node *samples);

//======================================================
// Cross-validation.
//======================================================
int  mi_default_folds(mi_frame_t *f, int usual, const int *code, int n, int k, const char *what);   // default_folds(); code NULL: no classes
void mi_folds_new(const int *code, int n, int k, int n_folds, int seed, int *fold);   // rf_folds(); from 1
// splsda_tune()'s folds: n x *R, from 1, those of `folds` or new ones.
int *mi_tune_folds(mi_frame_t *f, const mi_factor_t *g, const char *const *ids, int n, int *R);

// A table's rows as triplets, and a table of some of these rows (splsda_rows()).
typedef struct { int n, p, *pos, *otu; double *val; } mi_rows_table_t;
void         mi_rows_table(const mi_table_t *t, int margin, mi_rows_table_t *out);
ecomatrix_t *mi_rows_of(const mi_rows_table_t *t, const int *rows, int m);

//======================================================
// Partial least squares.
//======================================================

// splsda_dummy(): n x g.
typedef struct { int n, g; double *y, *center, *scale; } mi_dummy_t;
void mi_dummy(const int *code, int n, int g, int scale, mi_dummy_t *d);
// splsda_classify(): of m samples with scores `tn` (m x h), each one's group from
// 0, or -1; from the training scores `tr` (n x h) and Y's loadings `q` (g x h).
// Returns 0 when `how` has no answer (a singular covariance).
enum { MI_BY_MAX, MI_BY_CENTROIDS, MI_BY_MAHALANOBIS };
extern const char *const MI_PREDICTIONS[], *const MI_MEASURES[];
int  mi_classify(const double *tn, int m, const double *tr, const double *q, int h, const int *code, const mi_dummy_t *ys, int how, int *out);
// splsda_class_error(), and splsda_error() by `measure` 0 "ber" or 1.
void   mi_class_errors(const int *pred, const int *code, int n, int g, double *out);
double mi_error_rate(const int *pred, const int *code, int n, int g, int measure);
int    mi_choose_axes(const double *err, int R, int H, double alpha);    // splsda_choose_axes(): from 1, or NA
void   mi_row_sd(const double *x, int n, int p, double *out);            // core_row_sds()

// A matrix's mean in each group (core_group_means()): g x k.
double *mi_group_means(const double *x, int n, int k, const int *code, int g);
// `selected`: each component's features by falling |weight|, by name or number.
mi_node *mi_selected(const double *w, int p, int k, const mi_node *features, const mi_node *axes);
double  *mi_shares(const double *eig, int m, double total);
mi_node *mi_int_matrix(const int *x, int n, int p, const mi_node *rows, const mi_node *cols);
// The warning of components that did not converge.
void     mi_not_converged(const int *converged, int k, int max_iters);
mi_node *mi_ints_named(const int *x, int n, const mi_node *names);

//======================================================
// New samples, of a fitted model (call_predict.c).
//======================================================

// The norm of a fit, by its name, or -1; a matrix of it (n x p), or NULL for what
// is none; and by feature of the new table, its place among the fit's p, or -1:
// NULL when one of the two has no names and they aren't as many. `what`: "fit".
int           mi_norm_code(const mi_node *x);
const double *mi_fit_matrix(const mi_node *x, int *n, int *p, const mi_node **rows, const mi_node **cols);
int          *mi_fit_columns(const mi_dims_t *d, const mi_node *feats, int p, const char *what);
// The new table with the fit's features (init_n_ptrs() is called; safe_malloc()ed).
ecomatrix_t  *mi_fit_table(const mi_frame_t *f, const int *col, int p);

// An splsda() result, or a block of diablo()'s; `ok`: it has every part.
typedef struct {
  int            ok, n, p, k, g, norm, *code;
  const double  *w, *load, *tr, *q, *mu, *sd;   // sd NULL: not scaled
  double         pseudocount;
  const mi_node *features, *axes, *levels;
} mi_projection_t;
void     mi_project_read(const mi_node *object, mi_projection_t *o);
int      mi_project_axes(const mi_frame_t *f, int k);                        // `n_axes`, of a fit of k
double  *mi_project(const mi_frame_t *f, const mi_projection_t *o, int h);   // diablo_project(): the samples' scores, n x h
mi_node *mi_dummy_predicted(const double *t, int n, int h, const mi_projection_t *o, const mi_dummy_t *ys, const mi_node *rows);   // splsda_dummy_pred()
mi_node *mi_classes_node(const int *cls, int n, const mi_node *levels, const mi_node *names);   // codes from 0
extern const char *const MI_SINGULAR;                                        // mi_classify()'s error

//======================================================
// How well a score tells two classes apart (R/random_forest.r).
//======================================================

// rf_pr_curve() (a: recall, b: precision) and rf_roc_curve() (a: the false
// positives' share, b: the true ones'), of n scores and their classes, 0 or 1.
typedef struct { int n; double *a, *b, *threshold; } mi_curve_t;
void     mi_pr_curve(const double *truth, const double *score, int n, mi_curve_t *c);
void     mi_roc_curve(const double *truth, const double *score, int n, mi_curve_t *c);
double   mi_average_precision(const mi_curve_t *c);                    // rf_ap()
double   mi_roc_area(const mi_curve_t *c);                             // rf_auc()
// The curves of k classes, one under the other: `class`, `one`, `other` and `threshold`.
mi_node *mi_curves_node(const mi_curve_t *c, const char *const *names, int k, const char *one, const char *other);

//======================================================
// Forests (call_forest.c).
//======================================================

// rf_run(): random_forest() of the frame's arguments, of which `f` has them all,
// checked by none. `opts` (NULL: none), for a function that grows one of its own
// training samples: these, of the table's n, in their order; rfe_step, above 0,
// for recursive feature elimination in rfe_folds folds first. It then gets the
// other samples and their predictions, and rf_rfe()'s table and ranking.
typedef struct {
  const int *train;
  int        n_train, rfe_folds;
  double     rfe_step;
  int        n_out, *out;
  double    *value;
  mi_node   *rfe;
} mi_forest_opts_t;
mi_node *mi_forest_run(mi_frame_t *f, mi_forest_opts_t *opts);
double   mi_r_squared(const double *obs, const double *pred, int n);                       // rf_r2()
double   mi_mean_square(const double *a, const double *b, int n);
void     mi_line_fit(const double *x, const double *y, int n, double *slope, double *intercept, double *r);   // rf_linregress()

mi_node *mi_named_numbers(const double *x, const char *const *names, int n);   // c(auc = ..., ...)

#endif
