// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What the differential-abundance models by name share (call_deseq2.c,
// call_edger.c, ...; plans/core_call.md, "Family B6, as built"): the design,
// its contrasts, and a result's rows. The input is da_input.h's, the formula
// lm_model.h's.

#ifndef MIECO_DA_MODEL_H
#define MIECO_DA_MODEL_H

#include "da_input.h"
#include "lm_model.h"

//======================================================
// The model: da_design() (R/da_design.r).
//======================================================
typedef struct {
  mi_lm_t             lm;
  int                 n, P;
  int                 intercept;   // Its column, from 0, or -1.
  const double       *X;           // n x P
  const char *const  *columns;
  mi_node            *node;        // What a result has as `design`.
} mi_da_model_t;

// The formula of the call, a random term of which is an error (no term of
// fixed effects); or with `random`, split from it (formula_random()).
void mi_da_formula(const mi_frame_t *f, int random, mi_da_model_t *m);
// `data`, `groups` and the design, of the samples of `in`. `what`: "DESeq2".
void mi_da_model(const mi_frame_t *f, const mi_da_input_t *in, const char *what, int warn, mi_da_model_t *m);

// The random intercept of the model (mi_da_formula() with `random`): each
// sample's group from 1, or NULL without one; a design of less than full rank is
// then the error `msg`.
int *mi_da_random(const mi_da_model_t *m, const char *msg);

// The rank of n x p columns, as la_rank() has it.
int  mi_da_rank(const double *x, int n, int p);
// For a model that is fitted by its likelihood, all coefficients at once: an input error
// about `arg` that names the columns that are combinations of others, if there are any.
// (The least squares models drop such a column, whose coefficient is then NaN, as lm()'s.)
void mi_da_full_rank(const mi_da_model_t *m, const char *arg);
// The design x (n x p) with the columns that are far from 0 for their spread (a date, a year) centred,
// where it has an intercept, whose coefficient alone it changes: without that the equations of such a
// fit are nearly singular. For a function that doesn't report the intercept's. x itself where there is
// no such column.
const double *mi_da_centred(const double *x, int n, int p);

// formula_matrix(): the design of another formula in the model's data. `arg`:
// the argument that errors name.
void mi_da_matrix(const char *text, const mi_node *data, const char *arg, mi_design_t *d);

// deseq2_contrast(): `contrast`, two levels of the term of interest, or of the
// first category with both. Returns 0 for none.
typedef struct {
  double     *vec;         // P: the weight of each column.
  const char *label;       // "status: sick vs healthy"
  const char *var, *trt, *ref;
} mi_da_contrast_t;
int  mi_da_contrast(const mi_frame_t *f, const mi_da_model_t *m, mi_da_contrast_t *ct);

// The two groups that a test without a model compares: `contrast`, or the two
// that `groups` has. pair: the reference and the treatment, of g's levels.
// *column: what the groups are called.
void     mi_da_pair(const mi_frame_t *f, const mi_da_input_t *in, mi_factor_t *g, int *pair, const char **column);
mi_node *mi_da_sides(const mi_factor_t *g, const int *pair);   // c(treatment = , reference = )

// edger_tests(): what is tested, a covariate each: the design's columns but
// the intercept, or the contrast; and together, the columns of the term of
// interest (`groups`, else the first term).
typedef struct {
  int           K;
  const char  **covs;          // K
  double       *w;             // P x K: the weights of the coefficients.
  int          *col;           // K: the column (from 0), or -1.
  int           q, *term;      // Of these K, the q (from 0) of the term.
} mi_da_tested_t;
void mi_da_tested(const mi_frame_t *f, const mi_da_model_t *m, mi_da_tested_t *t);
// The reduced designs of these tests, and with `joint`, where the term has
// several columns, of all of them; Returns how many.
int  mi_da_reduced(const mi_da_model_t *m, const mi_da_tested_t *t, const double ***X, int **p);

// ebayes_squeeze() (R/limma.r), with its warnings: of G variances.
typedef struct { double *post, *prior, df, *dfs, outlier; } mi_da_prior_t;   // prior: 1, or G with a covariate; dfs: G, robust
void mi_da_squeeze_warn(int flags);
void mi_da_squeeze(int G, const double *var, const double *df, const double *covariate, int method, mi_da_prior_t *e);


//======================================================
// Arguments.
//======================================================

// log_ratio_input() (R/log_ratio_transforms.r) after na_rule(), and the names:
// for logs of `counts`, of `what` ("fastANCOM"). In f->pseudocount, what is added,
// 0 where `zero_ok` lets it. Returns mi_na_rule()'s.
const char    *mi_da_log_input(mi_frame_t *f, const char *what, int zero_ok, mi_da_input_t *in);

// A number strictly between 0 and 1, or an error.
double         mi_da_fraction(const mi_frame_t *f, const char *arg);

// The features and samples of `counts`, for a function without da_input().
void           mi_da_names(const mi_frame_t *f, mi_da_input_t *in);

// One of the words `opts` ("wald lrt"), in any case, or the error `msg` (NULL: "`arg`
// must be 'wald', or 'lrt'."): which.
int            mi_da_word(const mi_frame_t *f, const char *arg, const char *opts, const char *msg);
// A number within limits that `ok` has checked, or the error `msg`.
#define MI_DA_NUMBER(f, arg, v, ok, ...) do { \
  if (!mi_one_number(mi_frame_value(f, arg), &(v)) || !(ok)) mi_input_error(arg, NULL, __VA_ARGS__); } while (0)

// The `norm` of edgeR's and voom's functions, one of the size factors or
// "none": in small letters from then on.
void mi_da_size_norm(mi_frame_t *f);
// "`counts` must not contain negative values.": what da_input() lets pass.
void mi_da_nonneg(const mi_frame_t *f);
// lim_prepare_table(), of the design X (n x P): the features that pass the filter.
void mi_da_prepare(const mi_frame_t *f, const mi_da_input_t *in, const double *X, int P, int filter, lim_prep_t *pp);

// size_factors(counts, norm), of a norm's code; with *nf, their norm_factors too.
double *mi_da_factors(const mi_frame_t *f, const mi_da_input_t *in, int norm, double **nf);

// c_sample_error(): run(arg), whose error of a sample by its number names it.
void mi_da_try(void (*run)(void *arg), void *arg, const mi_da_input_t *in);

//======================================================
// Results: K rows for each of the D features, one per
// covariate. A matrix here is D x K, by covariate.
//======================================================
typedef struct { mi_node *df; int D, K; } mi_da_rows_t;

// `feature` and, unless `covs` is NULL, `covariate`.
void     mi_da_rows(mi_da_rows_t *r, const mi_da_input_t *in, const char *const *covs, int K);
void     mi_da_add(const mi_da_rows_t *r, const char *name, const double *x);    // D x K; NaN for a missing one,
void     mi_da_add_na(const mi_da_rows_t *r, const char *name, const double *x); // or NA.
void     mi_da_add_as(const mi_da_rows_t *r, const char *name, const double *x); // As it is, NaN or NA.
void     mi_da_each(const mi_da_rows_t *r, const char *name, const double *x);   // D: one for the feature.
// `p_value`, `p_adjusted` (within each covariate) and `reject`: da_adjust().
void     mi_da_tests(const mi_da_rows_t *r, const double *p, const mi_da_input_t *in);

// The table of the joint tests: `stat`, `df` (and `df2`: their columns' names),
// `p_value` of all D, adjusted, and `reject`; with the covariates tested.
mi_node *mi_da_joint(const mi_da_input_t *in, const mi_da_tested_t *t, const char *stat, const double *x, const char *df, const char *df2, const double *dof, const double *p);

// x (G x k, of the features `keep` marks) as D x k, NaN for the others.
double  *mi_da_full(const double *x, const int *keep, int G, int D, int k);

// An array of D x P x P: each feature's covariances, by the columns' names.
mi_node *mi_da_covariances(const double *x, const mi_da_input_t *in, int P, const char *const *cols);

// Values with names: of the features (D) or the samples, if these have any.
mi_node *mi_da_by_feature(const double *x, const mi_da_input_t *in);
mi_node *mi_da_flags(const int *x, const mi_da_input_t *in);
mi_node *mi_da_by_sample(const double *x, const mi_da_input_t *in);
mi_node *mi_da_named(const double *x, int n, const char *const *names);   // names may be NULL
double  *mi_da_nan(double *x, int n);                                     // NaN for NA, in place

mi_node *mi_kept(const mi_frame_t *f, const char *arg);   // The argument as given.

// For a call of another function (or of this one again): the count table `x` as
// R's environment has it after reading it, without what a binding said of the
// object that it was; and a list with one more argument.
mi_node *mi_da_bare_table(const mi_node *x);
mi_node *mi_da_with(mi_node *args, const char *name, const mi_node *value);

// The attributes that these results have in one order: `method`, `formula`,
// `term`, `contrast`, `design`; `filtered`, `lib_size`, `norm_factors`; and
// `alpha`, `p_adjust`, `log_base` (NaN: NA), `n_samples`.
void     mi_da_set_model(const mi_frame_t *f, mi_node *x, const mi_da_model_t *m);
void     mi_da_set_library(mi_node *x, const mi_da_input_t *in, const lim_prep_t *pp);
void     mi_da_set_last(mi_node *x, const mi_da_input_t *in, double log_base);

// new_mieco() of kind c(kind, "da", "features"). `norm`: da_norm_record().
void     mi_da_end(const mi_frame_t *f, mi_node *x, const char *kind, const char *norm);

#endif
