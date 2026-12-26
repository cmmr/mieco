// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The models of alpha_lm(), da_lm(), backward_select() and alpha_clme(): a
// formula (or `groups`) over the metadata, and the tables of the fits
// (lm_model.c, lm_tables.c). For handlers of mi_call()'s.

#ifndef MIECO_LM_MODEL_H
#define MIECO_LM_MODEL_H

#include "frame_data.h"

//======================================================
// The model (lm_model.c): da_design() of R/da_design.r,
// and what alpha_lm() and alpha_clme() do before it.
//======================================================
typedef struct {
  const mi_node     *given;      // The argument `formula`; NULL: none.
  const char        *formula;    // Its text, "~a + b": without a left side, and
                                 // without its random term once that is read.
                                 // NULL: what was given is no formula.
  int                is_text;    // Given as text, in which the name of a column
                                 // stands for that column.
  mi_random_t        rnd;        // Its random term.
  const char        *groups;     // The term of interest, or NULL.
  int                n;
  const char *const *samples;    // Their names, or NULL.
  const char *const *rows;       // Those of `data`, or NULL.
  const mi_node     *data;       // The metadata, a row per sample, with a column
                                 // `group` of `groups`' values; from
                                 // mi_lm_design() on with its categories as
                                 // factors.
  mi_da_design_t     d;
  int                standardize;  // Before mi_lm_design(): numbers to mean 0 and sd 1.
} mi_lm_t;

// da_term(): `term` in place of `groups`.
void mi_lm_term(mi_frame_t *f);

// formula_random(): the formula of the argument `formula`.
void mi_lm_formula(const mi_frame_t *f, int slopes, mi_lm_t *lm);

// `data`, matched to the n samples of `ref` ("`x`"), and `groups`. `such`: the
// example of an error, "`formula = ~ treatment + age` or `groups =
// \"treatment\"`".
void mi_lm_data(const mi_frame_t *f, const char *const *samples, int n, const char *ref, const char *such, mi_lm_t *lm);

// da_design(), whose warning of a rank deficient design is given with `warn`.
// `what`: "A linear model".
void mi_lm_design(mi_lm_t *lm, const char *what, int warn);

// formula_with_random(): the formula with its random term, as a node.
mi_node    *mi_lm_formula_node(const mi_lm_t *lm);
const char *mi_lm_random_text(const mi_lm_t *lm);   // "(1 | subject)"

// A category of the model frame as a factor, or a column as it is; NULL for
// what is no column.
const mi_node *mi_lm_column(const mi_lm_t *lm, const char *name);
int            mi_lm_frame_factor(const mi_lm_t *lm, const char *name);   // Its place in the frame, or -1.
mi_node       *mi_lm_levels(const mi_lm_t *lm);                            // attr(X, "xlevels")

// The codes from 1, as sorted_factor() has them, of a column's text. Returns
// how many.
int mi_lm_codes(const mi_node *x, const char *name, int **codes);

// Names on a result's values: stats::setNames(). (The numbers as they are.)
mi_node *mi_named_dbls(const double *v, int n, const char *const *names);
mi_node *mi_named_ints(const int *v, int n, const char *const *names);

// p.adjust() of each run of `each` values, or of those `each` apart: family k
// has the values k * step + i * stride, i < size. (alpha_adjust(), da_adjust())
void mi_adjust_runs(const double *p, int families, int step, int size, int stride, const char *method, double *out);


//======================================================
// The fits and their tables (lm_tables.c): lm_models()
// and lm_grid() of R/alpha_tests.r and R/lm_grid.r.
//======================================================
enum { MI_BY_TERMS, MI_BY_MARGIN, MI_BY_JOINT, MI_BY_OVERALL, MI_BY_ONEDF, MI_BY_RANDOM };
enum { MI_LM_F, MI_LM_LRT, MI_LM_WALD };
extern const char *const MI_LM_BY[], *const MI_LM_STATISTICS[], *const MI_LM_SIDES[];

typedef struct {
  int            by, statistic, reml, pairwise;
  double         conf_level;
  const char    *p_method;      // Of the pairs of each metric, or "none".
  const mi_node *at;            // NULL: not given.
  const char    *trend;
  double         mu;
  int            side;          // `alternative`: of MI_LM_SIDES.
  const char    *unit;          // "metric" or "feature", for messages.
  int            cpus;
} mi_lm_opts_t;

// The arguments, checked: lm_by() ... lm_mu_check(). (alpha_lm() and da_lm()
// check them in different orders.)
int  mi_lm_by(const mi_frame_t *f);
int  mi_lm_statistic(const mi_frame_t *f);
void mi_lm_emm_args(const mi_frame_t *f, mi_lm_opts_t *o);
void mi_lm_by_mixed(const mi_lm_opts_t *o, int mixed);
void mi_lm_uses_check(const mi_lm_opts_t *o);

// What lm_models() checks of a random term before the first fit.
typedef struct {
  int           mixed;
  int          *code, J;        // The subjects, from 1.
  mi_design_t   z;              // Of random slopes; p 0: an intercept.
} mi_lm_random_t;
void mi_lm_random(const mi_lm_t *lm, const mi_lm_opts_t *o, mi_lm_random_t *r);

typedef struct {
  mi_node *out;                 // Its first column is called `unit`.
  mi_node *pairwise, *means;    // Or NULL.
  double  *r2, *adj_r2, *dfres; // Of linear models.
  double  *rss, *theta, *sigma, *mean;
  double  *log_lik, *aic, *bic;
  int     *n_params;
  mi_node *random_effects;      // Of random slopes.
} mi_lm_fits_t;

void mi_lm_models(const ysrc_t *y, const char *const *labels, const mi_lm_t *lm, const mi_lm_random_t *r,
                  const mi_lm_opts_t *o, mi_lm_fits_t *fits);

#endif
