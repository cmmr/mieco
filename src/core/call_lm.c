// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The linear and mixed models by name (plans/core_call.md): alpha_lm(),
// da_lm() and backward_select(). Ported from mieco's own R code (MIT, the
// owner's): alpha_lm_fit(), R/alpha_tests.r; da_lm_fit() and
// da_lm_emm_adjust(), R/da_tests.r; gam_smooth_calls(), R/alpha_gam.r; and
// R/backward_select.r. The models and their tables are lm_model.h's.

#include "lm_model.h"
#include "alpha_input.h"
#include "da_input.h"
#include "call.h"

static const char *const BASE[] = { "data.frame", NULL };

// An argument that the result keeps as it was given.
static mi_node *kept (const mi_frame_t *f, const char *name) { return mi_result_node(mi_frame_value(f, name)); }


//======================================================
// alpha_lm().
//======================================================

// gam_smooth_calls(): the first call of mgcv's s(), te(), ti() or t2().
static const mi_expr_t *smooth_in (const mi_expr_t *e) {
  static const char *const SMOOTHS[] = { "s", "te", "ti", "t2" };
  const mi_expr_t **spine, *found = NULL;
  int n;
  e = mi_expr_spine(e, &spine, &n);
  if (e->op == MI_E_CALL && (!e->pkg || strcmp(e->pkg, "mgcv") == 0)) for (int k = 0; k < 4; k++) if (strcmp(e->name, SMOOTHS[k]) == 0) return e;
  if (e->l) found = smooth_in(e->l);
  if (!found && e->r) found = smooth_in(e->r);
  for (int k = 0; k < e->n_args && !found; k++) found = smooth_in(e->args[k]);
  for (int k = 0; k < n && !found; k++) found = smooth_in(spine[k]->r);
  return found;
}

static void no_smooths (const mi_frame_t *f) {
  const mi_node   *x = mi_frame_value(f, "formula");
  mi_formula_t     fo;
  mi_formula_err_t err = { 0 };
  if (!x || (x->type != MI_T_STRING && x->type != MI_T_FORMULA) || x->n != 1 || !x->v.s[0]) return;
  if (mi_formula_parse(strchr(x->v.s[0], '~') ? x->v.s[0] : mi_text("~ %s", x->v.s[0]), &fo, &err)) return;
  const mi_expr_t *s = fo.lhs ? smooth_in(fo.lhs) : NULL;
  if (!s) s = smooth_in(fo.rhs);
  if (s)
    mi_input_error("formula", NULL, "`formula` has a smooth term (%s): smooth terms (s(), te(), ti(), t2()) are mgcv's, fitted by alpha_gam(), which "
                   "chooses the smoothness from the data. In alpha_lm(), use a natural spline, such as `splines::ns(day, 3)`, for a curve whose "
                   "flexibility you choose.", mi_expr_text(s, 1));
}

// The samples with a missing value in a variable that only the `.` of the
// formula names, which mi_na_rule() doesn't know: left out here (alpha_keep()).
static void complete_cases (mi_lm_t *lm, mi_alpha_x_t *x) {

  mi_formula_t      fo;
  mi_terms_t        t;
  mi_formula_opts_t own;
  mi_formula_err_t  err  = { 0 };
  mi_names_t        vars = { NULL, 0, 0 }, bad = vars;
  mi_formula_own(&own, NULL, 0);
  if (lm->formula && !mi_formula_read(lm->formula, lm->data, "", &fo, &err) && !mi_formula_terms(&fo, lm->data, &own, &t, &err)) mi_terms_names(&t, &vars);
  if (lm->rnd.found)  mi_names_add(&vars, lm->rnd.group);
  if (lm->rnd.slopes) mi_expr_names(lm->rnd.slopes, &vars);
  int *at = (int *) mi_alloc((size_t) x->n + 1, sizeof(int)), n = 0;
  for (int k = 0; k < vars.n; k++) {
    const mi_node *c = mi_lm_column(lm, vars.s[k]);
    if (c && c->n == (size_t) x->n && mi_any_missing(c)) mi_names_add(&bad, vars.s[k]);
  }
  if (!bad.n) return;
  for (int i = 0; i < x->n; i++) {
    int miss = 0;
    for (int k = 0; k < bad.n; k++) miss |= mi_is_missing(mi_lm_column(lm, bad.s[k]), (size_t) i);
    if (!miss) at[n++] = i;
  }
  int lost = x->n - n;
  mi_warning("%d sample%s with a missing value (NA) in `data` column%s %s %s left out.", lost, lost > 1 ? "s" : "", bad.n > 1 ? "s" : "",
             mi_name_list(bad.s, bad.n), lost > 1 ? "were" : "was");
  double      *y     = (double *) mi_alloc((size_t) n * (size_t) x->m + 1, sizeof(double));
  const char **names = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
  for (int j = 0; j < x->m; j++) for (int i = 0; i < n; i++) y[(size_t) j * (size_t) n + (size_t) i] = x->x[(size_t) j * (size_t) x->n + (size_t) at[i]];
  for (int i = 0; i < n && x->samples; i++) names[i] = x->samples[at[i]];
  lm->data = mi_take_frame(lm->data, at, n, NULL);
  lm->n    = x->n = n;
  x->x     = y;
  if (x->samples) x->samples = names;
}

static const mi_arg_t ARGS_ALPHA_LM[] = {
  MI_ARG("x"), MI_ARG_NULL("formula"), MI_ARG_NULL("data"), MI_ARG_NULL("groups"), MI_ARG_NULL("term"), MI_ARG_STR("by", "margin"),
  MI_ARG_LGL("pairwise", 0), MI_ARG_NULL("at"), MI_ARG_NULL("trend"), MI_ARG_STR("p_adjust", "holm"), MI_ARG_DBL("mu", 0),
  MI_ARG_STR("alternative", "two.sided"), MI_ARG_DBL("conf_level", 0.95), MI_ARG_CHOICES("statistic", "f lrt wald"), MI_ARG_LGL("reml", 1),
  MI_ARG_NULL("split"), MI_ARG_CHOICES("split_adjust", "all level"), MI_ARG_CPUS, MI_ARGS_END };

static mi_node *run_alpha_lm (const mi_node *args) {

  static const char *const X[] = { "x", NULL }, *const VARS[] = { "formula", "groups", NULL };
  mi_frame_t     f;
  mi_lm_opts_t   o;
  mi_lm_t        lm;
  mi_lm_random_t r;
  mi_lm_fits_t   fits;
  mi_alpha_x_t   x;
  mi_frame_begin(&f, "alpha_lm", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  mi_lm_term(&f);

  memset(&o, 0, sizeof(o));
  mi_check_arg(&f, "cpus");
  o.cpus       = f.cpus;
  o.unit       = "metric";
  o.conf_level = mi_conf_level(&f);
  o.pairwise   = mi_flag_arg(&f, "pairwise");
  o.p_method   = mi_pairwise_method(&f, o.pairwise, mi_given(&f, "p_adjust"));
  o.by         = mi_lm_by(&f);
  mi_lm_emm_args(&f, &o);
  o.reml       = mi_flag_arg(&f, "reml");
  o.statistic  = mi_lm_statistic(&f);
  mi_na_rule(&f, X, VARS, 0);
  mi_alpha_values(&f, &x);
  no_smooths(&f);
  mi_lm_formula(&f, 1, &lm);
  mi_lm_by_mixed(&o, lm.rnd.found);
  mi_lm_uses_check(&o);
  mi_lm_data(&f, x.samples, x.n, "`x`", "`formula = ~ treatment + age` or `groups = \"treatment\"`", &lm);
  complete_cases(&lm, &x);
  mi_lm_design(&lm, "A linear model", 1);
  mi_alpha_missing(&x);
  mi_lm_random(&lm, &o, &r);

  ysrc_t y;
  memset(&y, 0, sizeof(y));
  y.n = x.n; y.m = x.m; y.Y = x.x;
  mi_lm_models(&y, x.metrics, &lm, &r, &o, &fits);

  // What plots show: the term of interest, or else the first term if it is a
  // variable.
  const mi_terms_t *t  = &lm.d.terms;
  const char       *pv = lm.groups ? lm.groups : t->n_terms ? mi_label_column(t->terms[0].label) : NULL;
  const mi_node    *g  = pv ? mi_lm_column(&lm, pv) : NULL;
  int               m  = x.m, mixed = r.mixed;
#define NAMED(v)  ((v) ? mi_named_dbls(v, m, x.metrics) : NULL)
#define SET(name, value) mi_set(out, name, value)
  mi_node *out = fits.out;
  double  *sd  = NULL;
  if (mixed && fits.theta) {
    sd = (double *) mi_alloc((size_t) m + 1, sizeof(double));
    for (int j = 0; j < m; j++) sd[j] = fits.theta[j] * fits.sigma[j];
  }
  SET("method",         mi_string(f.fn));
  SET("n_samples",      mi_int(x.n));
  SET("formula",        mi_lm_formula_node(&lm));
  SET("term",           lm.groups ? mi_string(lm.groups) : NULL);
  SET("by",             kept(&f, "by"));
  SET("statistic",      o.statistic != MI_LM_F && o.by != MI_BY_RANDOM ? kept(&f, "statistic") : NULL);
  SET("conf_level",     mi_dbl(o.conf_level));
  SET("p_adjust",       o.p_method ? mi_string(o.p_method) : NULL);
  SET("mu",             o.mu != 0 ? mi_dbl(o.mu) : NULL);
  SET("alternative",    o.side ? kept(&f, "alternative") : NULL);
  SET("trend",          o.trend ? kept(&f, "trend") : NULL);
  SET("means",          fits.means);
  SET("pairwise",       fits.pairwise);
  SET("r_squared",      NAMED(fits.r2));
  SET("adj_r_squared",  NAMED(fits.adj_r2));
  SET("random",         mixed ? mi_string(lm.rnd.group) : NULL);
  SET("random_sd",      NAMED(sd));
  SET("random_effects", fits.random_effects);
  SET("resid_sd",       NAMED(fits.sigma));
  SET("reml",           mixed ? kept(&f, "reml") : NULL);
  SET("log_lik",        NAMED(fits.log_lik));
  SET("n_params",       mi_named_ints(fits.n_params, m, x.metrics));
  SET("aic",            NAMED(fits.aic));
  SET("bic",            NAMED(fits.bic));
  SET("values",         mi_list(3, "x", mi_matrix(x.x, x.n, m, NULL, mi_strings(x.metrics, m)), "groups", g ? mi_result_node(g) : NULL,
                                "name", g ? mi_string(pv) : NULL));
#undef NAMED
#undef SET

  // (alpha_plot_choices(): a forest of the first metric's pairs.)
  const char *kind[] = { f.fn, "alpha_test", NULL }, *plots[] = { NULL, NULL, NULL, NULL };
  int         n = 0, forest = 0;
  if (g && !mi_is_numeric(g)) plots[n++] = "box";
  const mi_node *e = fits.pairwise ? mi_node_get(fits.pairwise, "estimate") : NULL, *metric = fits.pairwise ? mi_node_get(fits.pairwise, "metric") : NULL;
  for (size_t k = 0; e && k < e->n; k++) forest |= mi_isfinite(e->v.d[k]) && strcmp(metric->v.s[k], x.metrics[0]) == 0;
  if (forest) plots[n++] = "forest";
  if (g && mi_is_numeric(g)) plots[n++] = "scatter";
  mi_stamp_t s = { kind, BASE, NULL, mi_alpha_title("Linear Model", x.metrics, m), n ? plots : NULL, NULL };   // (None: those of the kind.)
  mi_stamp(&f, out, &s);
  return out;
}


//======================================================
// da_lm().
//======================================================

// The rows of a table that has `each` rows for every feature, whose first
// column is now `feature`: without those of the term `but` (or NULL), and with
// the p-values of each row of the features adjusted over these.
static mi_node *by_feature (const mi_node *tab, int D, const mi_da_input_t *in, const char *but, const char *drop) {

  if (!tab) return NULL;
  const mi_node *term = but ? mi_node_get(tab, "term") : NULL;
  int  N = mi_df_rows(tab), n = 0, *at = (int *) mi_alloc((size_t) N + 1, sizeof(int));
  for (int i = 0; i < N; i++) if (!term || strcmp(term->v.s[i], but) != 0) at[n++] = i;
  mi_node *out = mi_df_new(n);
  for (size_t c = 0; c < tab->n; c++) {
    const char *nm = mi_data_name(tab, (int) c);
    if (strcmp(nm, "p_adjusted") != 0 && !(drop && strcmp(nm, drop) == 0)) mi_df_add(out, nm, mi_take(tab->v.list[c], at, n));
  }
  mi_node_attr(out, "names")->v.s[0] = mi_pool_string(mi_result_pool(), "feature");

  int      each = D ? n / D : 0;
  double  *q    = (double *) mi_alloc((size_t) n + 1, sizeof(double));
  mi_node *reject = mi_node_new(mi_result_pool(), MI_T_LOGICAL, (size_t) n);
  mi_adjust_runs(mi_node_get(out, "p_value")->v.d, each, 1, D, each, in->p_adjust, q);
  for (int i = 0; i < n; i++) reject->v.i[i] = !mi_isnan(q[i]) && q[i] <= in->alpha;
  mi_df_add(out, "p_adjusted", mi_dbls(q, n));
  mi_df_add(out, "reject", reject);
  return out;
}

static const mi_arg_t ARGS_DA_LM[] = {
  MI_ARG("counts"), MI_ARG_NULL("formula"), MI_ARG_NULL("data"), MI_ARG_NULL("groups"), MI_ARG_NULL("term"), MI_ARG_STR("by", "onedf"),
  MI_ARG_LGL("pairwise", 0), MI_ARG_NULL("at"), MI_ARG_NULL("trend"), MI_ARG_DBL("mu", 0), MI_ARG_STR("alternative", "two.sided"),
  MI_ARG_INT("margin", 1), MI_ARG_STR("norm", "clr"), MI_ARG_STR("pseudocount", "auto"), MI_ARG_NULL("zeros"), MI_ARG_DBL("conf_level", 0.95),
  MI_ARG_DBL("alpha", 0.05), MI_ARG_STR("p_adjust", "BH"), MI_ARG_CHOICES("statistic", "f lrt wald"), MI_ARG_LGL("reml", 1), MI_ARG_NULL("split"),
  MI_ARG_CHOICES("split_adjust", "all level"), MI_ARG_CPUS, MI_ARGS_END };

static mi_node *run_da_lm (const mi_node *args) {

  mi_frame_t     f;
  mi_lm_opts_t   o;
  mi_lm_t        lm;
  mi_lm_random_t r;
  mi_lm_fits_t   fits;
  mi_da_input_t  in;
  ysrc_t         y;
  mi_frame_begin(&f, "da_lm", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  mi_lm_term(&f);
  mi_zeros_arg(&f);

  memset(&o, 0, sizeof(o));
  o.unit      = "feature";
  o.p_method  = "none";
  o.by        = mi_lm_by(&f);
  o.reml      = mi_flag_arg(&f, "reml");
  o.statistic = mi_lm_statistic(&f);
  o.pairwise  = mi_flag_arg(&f, "pairwise");
  mi_lm_emm_args(&f, &o);
  mi_lm_uses_check(&o);
  mi_da_input(&f, &in);
  o.cpus       = f.cpus;
  o.conf_level = in.conf_level;
  mi_lm_formula(&f, 1, &lm);
  mi_lm_by_mixed(&o, lm.rnd.found);
  mi_lm_data(&f, in.samples ? in.samples->v.s : NULL, in.n, "`counts`", "`formula = ~ status + age` or `groups = \"status\"`", &lm);
  mi_lm_design(&lm, "A linear model", 1);
  mi_lm_random(&lm, &o, &r);
  mi_da_source(&f, &in, &y);
  mi_lm_models(&y, in.features, &lm, &r, &o, &fits);

  // The model's degrees of freedom are an attribute, unless they differ by
  // coefficient.
  int      D = in.D, mixed = r.mixed;
  mi_node *out = by_feature(fits.out, D, &in, o.by == MI_BY_TERMS && o.statistic != MI_LM_LRT ? "Residuals" : "<none>",
                            o.by == MI_BY_ONEDF && !mixed ? "dof" : NULL);
  mi_df_built(out);

  double *sd = (double *) mi_alloc((size_t) D + 1, sizeof(double)), *resid = (double *) mi_alloc((size_t) D + 1, sizeof(double));
  for (int j = 0; j < D; j++) {
    resid[j] = mixed ? fits.sigma[j] : sqrt(fits.rss[j] / fits.dfres[j]);
    if (fits.theta) sd[j] = fits.theta[j] * fits.sigma[j];
  }
  mi_pool *pool = mi_result_pool();
  mi_node *X    = mi_design_node(pool, &lm.d.x), *labels = mi_node_new(pool, MI_T_STRING, (size_t) lm.d.terms.n_terms);
  for (int k = 0; k < lm.d.terms.n_terms; k++) labels->v.s[k] = mi_pool_string(pool, lm.d.terms.terms[k].label);
  mi_node_attr(X, "dimnames")->v.list[0] = mi_strings(lm.rows, in.n);
  mi_set(X, "term.labels", labels);
  mi_set(X, "xlevels",     mi_lm_levels(&lm));

  int logs = f.norm == NORM_CLR || f.norm == NORM_RCLR || f.norm == NORM_LOG;
#define SET(name, value) mi_set(out, name, value)
#define NAMED(v)         mi_named_dbls(v, D, in.features)
  SET("method",      mi_string(f.fn));
  SET("formula",     mi_lm_formula_node(&lm));
  SET("term",        lm.groups ? mi_string(lm.groups) : NULL);
  SET("by",          kept(&f, "by"));
  SET("statistic",   o.statistic != MI_LM_F && o.by != MI_BY_RANDOM ? kept(&f, "statistic") : NULL);
  SET("norm",        mi_string(mi_norm_id(f.norm)));
  SET("pseudocount", mi_dbl(f.pseudocount));
  SET("conf_level",  mi_dbl(in.conf_level));
  SET("alpha",       mi_dbl(in.alpha));
  SET("p_adjust",    mi_string(in.p_adjust));
  SET("mu",          o.mu != 0 ? mi_dbl(o.mu) : NULL);
  SET("alternative", o.side ? kept(&f, "alternative") : NULL);
  SET("trend",       o.trend ? kept(&f, "trend") : NULL);
  SET("means",       by_feature(fits.means, D, &in, NULL, NULL));
  SET("pairwise",    by_feature(fits.pairwise, D, &in, NULL, NULL));
  SET("log_base",    mi_dbl(logs ? 2.71828182845904523536 : MI_NA_REAL));
  SET("design",      X);
  if (!mixed) SET("dof", NAMED(fits.dfres));
  SET("mean",        NAMED(fits.mean));
  SET("resid_sd",    NAMED(resid));
  if (mixed) {
    SET("reml",           kept(&f, "reml"));
    SET("random",         mi_string(lm.rnd.group));
    SET("random_sd",      fits.theta ? NAMED(sd) : NULL);
    SET("random_effects", fits.random_effects);
  }
  SET("log_lik",     NAMED(fits.log_lik));
  SET("n_params",    mi_named_ints(fits.n_params, D, in.features));
  SET("aic",         NAMED(fits.aic));
  SET("bic",         NAMED(fits.bic));
  SET("n_samples",   mi_int(in.n));
#undef SET
#undef NAMED

  static const char *const KIND[] = { "da_lm", "da", "features", NULL }, *const TESTS[] = { "volcano", "ma", NULL };
  mi_stamp_t s = { KIND, BASE, NULL, NULL, o.by != MI_BY_ONEDF ? TESTS : NULL, f.norm == NORM_NONE ? NULL : mi_norm_id(f.norm) };
  mi_stamp(&f, out, &s);
  return out;
}


//======================================================
// backward_select().
//======================================================
static const mi_arg_t ARGS_BACKWARD[] = {
  MI_ARG("x"), MI_ARG("formula"), MI_ARG("data"), MI_ARG_CHOICES("statistic", "f lrt wald"), MI_ARG_CHOICES("criterion", "p_value aic bic"),
  MI_ARG_DBL("alpha", 0.05), MI_ARG_DBL("alpha_random", 0.1), MI_ARG_NULL("keep"), MI_ARG_LGL("reml", 1), MI_ARG_CPUS, MI_ARGS_END };

// The columns that a round of tests may have, but for those of every one.
enum { C_F, C_DEN, C_CHISQ, C_LRT, C_CRIT, C_DELTA, C_P, N_COLS };
static const char *const COLUMNS[] = { "f", "den_df", "chisq", "lrt", "crit", "delta", "p_value" };

typedef struct {
  const char *metric, *term;
  int         step, df, dropped;
  double      v[N_COLS];
} row_t;

typedef struct { row_t *r; int n, cap; } rows_t;

// A model's parts: those of its terms that are left, and its random term, a
// step at a time.
typedef struct {
  const mi_frame_t *f;
  const mi_terms_t *t;
  char             *in;          // By term.
  const char       *group, *random;   // The random term's text, or NULL.
  int               slopes;
  mi_node          *x, *data;
} model_t;

// The index of the largest of `p` (a missing one the largest), those within a
// relative 1e-8 (of `scale`, if above 0) of it tying: the first (bsel_worst()).
static int worst (const double *p, int n, double scale) {
  double top = -INFINITY;
  for (int k = 0; k < n; k++) { double q = mi_isnan(p[k]) ? INFINITY : p[k]; if (q > top) top = q; }
  double tol = mi_isfinite(top) ? 1e-8 * (scale > 0 ? scale : fabs(top) > DBL_MIN ? fabs(top) : DBL_MIN) : 0;
  int    k   = 0;
  while (k < n - 1 && !(mi_isnan(p[k]) || p[k] >= top - tol)) k++;
  return k;
}

// bsel_make()
static const char *model_text (const model_t *m) {
  const char *s = "";
  int         n = 0;
  for (int k = 0; k < m->t->n_terms; k++) if (m->in[k]) s = mi_text("%s%s%s", s, n++ ? " + " : "", m->t->terms[k].label);
  if (!n) s = "1";
  return mi_text("~%s%s%s%s", s, m->random ? " + " : "", m->random ? m->random : "", m->t->intercept ? "" : " - 1");
}

static mi_node *formula_node (const char *text) {
  mi_node *x = mi_string(text);
  x->type = MI_T_FORMULA;
  mi_set(x, "class", mi_string("formula"));
  return x;
}

static mi_node *fit_model (const model_t *m, const char *by, const char *statistic) {
  mi_node *args = mi_list(7, "x", m->x, "formula", formula_node(model_text(m)), "data", m->data, "by", mi_string(by), "statistic", mi_string(statistic),
                          "reml", kept(m->f, "reml"), "cpus", mi_int(m->f->cpus));
  return mi_call("alpha_lm", args, mi_result_pool());
}

// A round of tests as rows; `none`: that of the whole model, if it has one.
static int read_tests (const mi_node *tab, const char *metric, int step, row_t *r, row_t *none, int *none_params, int *params, double *lik, double *none_lik) {
  const mi_node *term = mi_node_get(tab, "term"), *df = mi_node_get(tab, "df"), *np = mi_node_get(tab, "n_params"), *ll = mi_node_get(tab, "log_lik"), *col[N_COLS];
  int n = 0;
  for (int c = 0; c < N_COLS; c++) col[c] = mi_node_get(tab, COLUMNS[c]);
  for (size_t i = 0; i < term->n; i++) {
    row_t *to = strcmp(term->v.s[i], "<none>") == 0 ? none : &r[n];
    to->metric = metric; to->term = term->v.s[i]; to->step = step; to->df = df->v.i[i]; to->dropped = 0;
    for (int c = 0; c < N_COLS; c++) to->v[c] = col[c] ? col[c]->v.d[i] : MI_NA_REAL;
    if (to == none) { *none_params = np->v.i[i]; *none_lik = ll->v.d[i]; continue; }
    params[n] = np ? np->v.i[i] : 0;
    lik[n++]  = ll ? ll->v.d[i] : NAN;
  }
  return n;
}

static void add_row (rows_t *rows, const row_t *r, int dropped) {
  if (rows->n == rows->cap) {
    row_t *now = (row_t *) mi_alloc((size_t) (rows->cap = 2 * rows->cap + 16), sizeof(row_t));
    if (rows->n) memcpy(now, rows->r, (size_t) rows->n * sizeof(row_t));
    rows->r = now;
  }
  rows->r[rows->n]           = *r;
  rows->r[rows->n++].dropped = dropped;
}

// bsel_reduce(): the random term after its test was dropped.
static void reduce_random (model_t *m, const mi_random_t *r, const char *label) {
  if (!m->slopes) { m->random = NULL; return; }
  if (strncmp(label, "(1 |", 4) == 0)
    mi_input_error("formula", NULL, "The random intercept of `%s` is less significant than its slopes, so backward elimination would remove it and leave "
                   "the slopes alone, `(0 + ...)`, which alpha_lm() does not fit. Use `(%s | %s)` (correlated), or `alpha_random = NULL` to keep the "
                   "random term.", m->random, mi_expr_text(r->slopes, 1), r->group);
  m->slopes = 0;
  m->random = mi_text("(1 | %s)", mi_name_code(r->group));
}

static double fraction_arg (const mi_frame_t *f, const char *name, const char *or_null) {
  double v;
  if (!mi_one_number(mi_frame_value(f, name), &v) || v <= 0 || v > 1)
    mi_input_error(name, NULL, "`%s` must be a number greater than 0 and at most 1%s.", name, or_null);
  return v;
}

static mi_node *run_backward (const mi_node *args) {

  static const char *const X[] = { "x", NULL }, *const VARS[] = { "formula", NULL }, *const CRITERIA[] = { "p_value", "aic", "bic" };
  mi_frame_t f;
  mi_frame_begin(&f, "backward_select", args);
  mi_check_arg(&f, "cpus");
  int            statistic = mi_lm_statistic(&f), criterion = -1;
  const mi_node *cr = mi_frame_value(&f, "criterion"), *keep = mi_frame_value(&f, "keep"), *ar = mi_frame_value(&f, "alpha_random");
  if (cr->type == MI_T_STRING && cr->n == 3 && !cr->n_attr) {
    int k = 0;
    while (k < 3 && cr->v.s[k] && strcmp(cr->v.s[k], CRITERIA[k]) == 0) k++;
    if (k == 3) criterion = 0;
  }
  for (int k = 0; k < 3; k++) if (cr->type == MI_T_STRING && cr->n == 1 && cr->v.s[0] && strcmp(cr->v.s[0], CRITERIA[k]) == 0) criterion = k;
  if (criterion < 0) mi_input_error("criterion", NULL, "`criterion` must be 'p_value', 'aic', or 'bic'.");
  int reml = mi_flag_arg(&f, "reml");
  if (criterion && mi_given(&f, "statistic"))
    mi_input_error("statistic", NULL, "`statistic` chooses the tests of `criterion = 'p_value'`; with '%s', terms are eliminated by the %s of maximum "
                   "likelihood fits, without tests.", CRITERIA[criterion], criterion == 1 ? "AIC" : "BIC");
  double alpha = fraction_arg(&f, "alpha", ""), alpha_random = ar->type == MI_T_NULL ? NAN : fraction_arg(&f, "alpha_random", ", or NULL");
  if (keep->type == MI_T_NULL) keep = NULL;
  if (keep && (keep->type != MI_T_STRING || !keep->n || mi_any_missing(keep)))
    mi_input_error("keep", NULL, "`keep` must be the names of terms of `formula`, or NULL.");

  // The formula (bsel_formula()): one of the columns, by its name, too.
  const mi_node *fo = mi_frame_value(&f, "formula"), *data = mi_frame_value(&f, "data");
  if (!fo || fo->type == MI_T_NULL)
    mi_input_error("formula", NULL, "`formula` is required: the full model, such as `~ diet + age + (1 | subject)`.");
  if (!data || data->type == MI_T_NULL) mi_input_error("data", NULL, "`data` is required: a data.frame of the variables of `formula`.");
  mi_data_t        d;
  mi_formula_err_t err = { 0 };
  mi_formula_t     parsed;
  const mi_node   *dim = mi_node_attr(data, "dim"), *table = NULL;
  if ((mi_node_inherits(data, "data.frame") || (dim && dim->n == 2)) && !mi_data_read(data, &d, &err)) table = d.node;
  int         is_text = fo->type == MI_T_STRING && fo->n == 1 && fo->v.s[0], ok = is_text || (fo->type == MI_T_FORMULA && fo->n == 1);
  const char *text    = ok ? fo->v.s[0] : NULL, *full = text;
  if (is_text && !strchr(text, '~')) full = mi_text("~ %s", table && mi_data_column(table, text) ? mi_name_code(text) : text);
  int lhs = 0;
  if (ok) {
    if (!mi_formula_parse(full, &parsed, &err)) {
      lhs = parsed.lhs != NULL;
      if (is_text) full = mi_formula_text(&parsed);
    }
    else ok = !is_text;
  }
  if (!ok)
    mi_input_error("formula", NULL, "`formula` must be a formula, such as `~ diet + age + (1 | subject)`.%s", is_text ? mi_backtick_hint(text, table, "") : "");
  if (lhs) mi_input_error("formula", NULL, "`formula` must be one-sided (`~ diet + age`): the values are `x`.");
  mi_node *formula = formula_node(full);
  mi_frame_replace(&f, "formula", formula);

  // The samples: `data` aligned with `x`.
  mi_na_rule(&f, X, VARS, 0);
  mi_alpha_x_t x;
  int         *rows;
  mi_alpha_values(&f, &x);
  if (mi_data_read(mi_frame_value(&f, "data"), &d, &err)) mi_formula_raise(&err);
  if (mi_match_rows(x.samples, x.n, d.rows, d.n, "`x`", "`data`", "row", &rows, &err)) mi_formula_raise(&err);
  const char *const *samples = x.samples;
  if (!samples) {
    const char **s = (const char **) mi_alloc((size_t) x.n + 1, sizeof(char *));
    for (int i = 0; i < x.n; i++) s[i] = mi_text("%d", i + 1);
    samples = s;
  }
  const mi_node *al = mi_take_frame(d.node, rows, x.n, samples);
  mi_alpha_missing(&x);

  // The model's parts.
  mi_lm_t           lm;
  mi_terms_t        t;
  mi_formula_opts_t own;
  mi_lm_formula(&f, 1, &lm);
  mi_formula_own(&own, NULL, 0);
  if (mi_formula_read(lm.formula, al, "`formula` must be a formula, such as `~ a + b`.", &parsed, &err) || mi_formula_terms(&parsed, al, &own, &t, &err))
    mi_formula_raise(&err);
  const char *random = lm.rnd.found ? mi_lm_random_text(&lm) : NULL;
  int         T = t.n_terms;
  if (!T && !random) mi_input_error("formula", NULL, "`formula` has no terms to select from.");
  char *stay = (char *) mi_alloc((size_t) T + 1, 1);
  memset(stay, 0, (size_t) T + 1);
  if (keep) {
    const char **lost = (const char **) mi_alloc(keep->n, sizeof(char *)), *all = "";
    int n_lost = 0;
    for (size_t k = 0; k < keep->n; k++) {
      int at = mi_terms_find(&t, keep->v.s[k]);
      if (at < 0) lost[n_lost++] = keep->v.s[k]; else stay[at] = 1;
    }
    for (int k = 0; k < T; k++) all = mi_text("%s%s%s", all, k ? ", " : "", t.terms[k].label);
    if (n_lost) mi_input_error("keep", NULL, "`keep` must name fixed terms of `formula` (%s); not %s.", all, mi_name_list(lost, n_lost));
  }


  //--------------------------------------------------------
  // Each metric's selection.
  //--------------------------------------------------------
  int       m = x.m;
  mi_pool  *pool     = mi_result_pool();
  mi_node  *formulas = mi_node_new(pool, MI_T_LIST, (size_t) m), *finals = mi_node_new(pool, MI_T_LIST, (size_t) m), *stops = mi_node_new(pool, MI_T_STRING, (size_t) m);
  int      *n_used   = (int *) mi_alloc((size_t) m + 1, sizeof(int));
  rows_t    rows_out = { NULL, 0, 0 };
  row_t    *r        = (row_t *) mi_alloc((size_t) T + 4, sizeof(row_t)), none;
  int      *params   = (int *) mi_alloc((size_t) T + 4, sizeof(int)), none_params = 0;
  double   *lik      = (double *) mi_alloc((size_t) T + 4, sizeof(double)), *p = (double *) mi_alloc((size_t) T + 4, sizeof(double)), none_lik = 0;
  const char *fixed_test = MI_LM_STATISTICS[criterion ? MI_LM_LRT : statistic];

  for (int j = 0; j < m; j++) {

    int  n = 0, step = 0, *at = (int *) mi_alloc((size_t) x.n + 1, sizeof(int));
    for (int i = 0; i < x.n; i++) if (!mi_isnan(x.x[(size_t) j * (size_t) x.n + (size_t) i])) at[n++] = i;
    double      *y     = (double *) mi_alloc((size_t) n + 1, sizeof(double));
    const char **names = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
    for (int i = 0; i < n; i++) { y[i] = x.x[(size_t) j * (size_t) x.n + (size_t) at[i]]; names[i] = samples[at[i]]; }
    model_t mod = { &f, &t, (char *) mi_alloc((size_t) T + 1, 1), lm.rnd.group, random, lm.rnd.slopes != NULL,
                    mi_matrix(y, n, 1, mi_strings(names, n), mi_strings(&x.metrics[j], 1)), mi_take_frame(al, at, n, names) };
    memset(mod.in, 1, (size_t) T + 1);
    n_used[j] = n;

    // The random term: tested, and removed or reduced while not significant.
    while (mod.random) {
      int k = read_tests(fit_model(&mod, "random", "lrt"), x.metrics[j], ++step, r, &none, &none_params, params, lik, &none_lik), w;
      for (int i = 0; i < k; i++) p[i] = r[i].v[C_P];
      w = worst(p, k, 0);
      if (ar->type == MI_T_NULL || !(mi_isnan(p[w]) || p[w] > alpha_random)) {
        for (int i = 0; i < k; i++) add_row(&rows_out, &r[i], 0);
        break;
      }
      add_row(&rows_out, &r[w], 1);
      reduce_random(&mod, &lm.rnd, r[w].term);
    }
    int slopes = mod.random && mod.slopes;
    if (slopes && !reml && fixed_test == MI_LM_STATISTICS[MI_LM_F] && T)
      mi_input_error("reml", NULL, "The random slopes stayed, and with random slopes the F-tests use Kenward & Roger's degrees of freedom, which need a REML "
                     "fit: use `reml = TRUE`, or `statistic = 'lrt'` or 'wald', or `criterion = 'aic'` or 'bic'.");

    // The fixed terms.
    const char *reason = "no terms left";
    for (int left = T; left > 0; left--) {
      int    k     = read_tests(fit_model(&mod, "margin", fixed_test), x.metrics[j], ++step, r, &none, &none_params, params, lik, &none_lik), n_cand = 0, w, drop;
      double each  = criterion == 1 ? 2 : log((double) n), crit0 = -2 * none_lik + each * none_params;
      int   *cand  = (int *) mi_alloc((size_t) k + 1, sizeof(int));
      for (int i = 0; i < k; i++) {
        if (criterion) {
          r[i].v[C_CRIT]  = -2 * lik[i] + each * params[i];
          r[i].v[C_DELTA] = r[i].v[C_CRIT] - crit0;
        }
        if (!stay[mi_terms_find(&t, r[i].term)]) { p[n_cand] = criterion ? -r[i].v[C_DELTA] : r[i].v[C_P]; cand[n_cand++] = i; }
      }
      if (n_cand) {
        w    = cand[worst(p, n_cand, criterion ? (fabs(crit0) > 1 ? fabs(crit0) : 1) : 0)];
        drop = criterion ? !(r[w].v[C_DELTA] > 1e-7) : mi_isnan(r[w].v[C_P]) || r[w].v[C_P] > alpha;
        if (drop) {
          add_row(&rows_out, &r[w], 1);
          mod.in[mi_terms_find(&t, r[w].term)] = 0;
          continue;
        }
        reason = criterion ? "no term lowers the criterion" : "no term above alpha";
      }
      else reason = "only kept terms left";
      for (int i = 0; i < k; i++) add_row(&rows_out, &r[i], 0);
      break;
    }

    formulas->v.list[j] = formula_node(model_text(&mod));
    finals->v.list[j]   = fit_model(&mod, "onedf", statistic == MI_LM_WALD || (slopes && !reml) ? "wald" : "f");
    stops->v.s[j]       = mi_pool_string(pool, reason);
  }


  //--------------------------------------------------------
  // The table: the columns this call's tests have.
  //--------------------------------------------------------
  int      N = rows_out.n;
  mi_node *out = mi_df_new(N), *metric = mi_node_new(pool, MI_T_STRING, (size_t) N), *term = mi_node_new(pool, MI_T_STRING, (size_t) N);
  mi_node *steps = mi_node_new(pool, MI_T_INTEGER, (size_t) N), *df = mi_node_new(pool, MI_T_INTEGER, (size_t) N), *dropped = mi_node_new(pool, MI_T_LOGICAL, (size_t) N);
  for (int i = 0; i < N; i++) {
    const row_t *w = &rows_out.r[i];
    metric->v.s[i]  = mi_pool_string(pool, w->metric);
    term->v.s[i]    = mi_pool_string(pool, w->term);
    steps->v.i[i]   = w->step;
    df->v.i[i]      = w->df;
    dropped->v.i[i] = w->dropped;
  }
  mi_df_add(out, "metric", metric);
  mi_df_add(out, "step",   steps);
  mi_df_add(out, "term",   term);
  mi_df_add(out, "df",     df);
  const int has[N_COLS] = { !criterion && statistic == MI_LM_F, !criterion && statistic == MI_LM_F, !criterion && statistic == MI_LM_WALD,
                            random || criterion || statistic == MI_LM_LRT, criterion, criterion, 1 };
  for (int c = 0; c < N_COLS; c++) if (has[c]) {
    mi_node *v = mi_node_new(pool, MI_T_DOUBLE, (size_t) N);
    for (int i = 0; i < N; i++) v->v.d[i] = rows_out.r[i].v[c];
    mi_df_add(out, c == C_CRIT ? CRITERIA[criterion] : c == C_DELTA ? mi_text("delta_%s", CRITERIA[criterion]) : COLUMNS[c], v);
  }
  mi_df_add(out, "dropped", dropped);

  mi_set(formulas, "names", mi_strings(x.metrics, m));
  mi_set(finals,   "names", mi_strings(x.metrics, m));
  mi_set(stops,    "names", mi_strings(x.metrics, m));
  mi_set(out, "formula",       formula);
  mi_set(out, "final_formula", formulas);
  mi_set(out, "final",         finals);
  mi_set(out, "stop",          stops);
  mi_set(out, "n_samples",     mi_named_ints(n_used, m, x.metrics));
  mi_set(out, "criterion",     cr->n == 1 ? kept(&f, "criterion") : mi_string(CRITERIA[0]));
  mi_set(out, "statistic",     criterion ? NULL : mi_frame_value(&f, "statistic")->n == 1 ? kept(&f, "statistic") : mi_string("f"));
  mi_set(out, "alpha",         criterion ? NULL : kept(&f, "alpha"));
  mi_set(out, "alpha_random",  random && ar->type != MI_T_NULL ? kept(&f, "alpha_random") : NULL);
  mi_set(out, "keep",          keep ? kept(&f, "keep") : NULL);
  mi_set(out, "reml",          random ? kept(&f, "reml") : NULL);
  static const char *const KIND[] = { "backward_select", NULL };
  mi_stamp_t s = { KIND, BASE, NULL, mi_alpha_title("Backward Elimination", x.metrics, m), NULL, NULL };
  mi_stamp(&f, out, &s);
  return out;
}


const mi_fn_t FNS_LM[] = {
  { "alpha_lm",        run_alpha_lm, ARGS_ALPHA_LM },
  { "da_lm",           run_da_lm,    ARGS_DA_LM },
  { "backward_select", run_backward, ARGS_BACKWARD },
  { NULL, NULL, NULL }
};
