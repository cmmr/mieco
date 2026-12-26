// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The plots of tests of alpha diversity (figure.h, plot.h). Ported from mieco's own
// R code: R/plot_alpha.r, whose functions are named here.

#include "plot.h"
#include "stats.h"

//======================================================
// One metric of a test (alpha_plot()).
//======================================================
typedef struct {
  const char    *id, *metric, *label, *title, *sub;
  const mi_node *vals, *groups;     // attr(x, "values"), and the variable that was tested.
  const double  *y;                 // The metric's value of each sample.
  int            n;
} alpha_t;

static int is (const char *a, const char *b) { return a && strcmp(a, b) == 0; }

static const char *fmt (double v) { return pl_num(v, 3); }   // alpha_fmt()

// alpha_fmt_p(). `bound`: what a p-value of 0 is below (alpha_clme()'s bootstrap).
static const char *fmt_p (double p, double bound, fig_chart_t *c) {
  c->shows_p = 1;
  if (mi_isnan(p)) return "p = NA";
  if (p == 0 && bound > 0.001) return mi_text("p < %.2g", bound);
  return p < 0.001 ? "p < 0.001" : mi_text("p = %.2g", p);
}

// alpha_print_label_short(): the test's name.
static const char *test_name (const mi_node *x, const char *id) {
  const char *name = id, *cor = pl_text(x, "correlation");
  for (const mi_registry_t *m = MI_METHODS; m->id; m++) if (strcmp(m->div, "ALPHA_TESTS") == 0 && strcmp(m->id, id) == 0) name = m->name;
  if (is(id, "alpha_cor") && is(cor, "spearman")) return "Spearman's rank correlation";
  if (is(id, "alpha_cor") && is(cor, "pearson"))  return "Pearson's correlation";
  if (is(id, "alpha_ttest") && pl_true(x, "var_equal")) return "Student's t-test";
  if (is(id, "alpha_lm") && pl_attr(x, "random")) {
    const mi_node *reml = pl_attr(x, "reml");
    return reml && pl_flag(reml) == 0 ? "Linear Mixed Model (maximum likelihood)" : "Linear Mixed Model";
  }
  const char *colon = strchr(name, ':');
  return colon ? mi_text("%.*s", (int) (colon - name), name) : name;
}

// alpha_plot_sub(): the overall test of the metric. (A level of a split has p-values
// adjusted over the levels.)
static const char *statistic (const mi_node *x, int row) {
  double *v;
  if ((v = pl_maybe(x, "lrt", &row, 1)) != NULL)   return mi_text("LR = %s", fmt(v[0]));
  if ((v = pl_maybe(x, "chisq", &row, 1)) != NULL) return mi_text("Wald chi-sq = %s", fmt(v[0]));
  v = pl_maybe(x, "f", &row, 1);
  return mi_text("F = %s", fmt(v ? v[0] : NAN));
}

static const char *subtitle (const mi_node *x, const alpha_t *a, fig_chart_t *c) {
  const char *p_col = pl_column(x, "p_adjusted") ? "p_adjusted" : "p_value", *id = a->id;
  int        *row, n = pl_rows(x, "metric", a->metric, &row);
  if (!n) return NULL;
  #define NUM(name, i) (pl_column(x, name) ? pl_numbers(x, name, row + (i), 1)[0] : NAN)
  if (is(id, "alpha_kruskal")) return mi_text("H = %s, %s", fmt(NUM("h", 0)), fmt_p(NUM(p_col, 0), NAN, c));
  if (is(id, "alpha_cor"))
    return mi_text("%s = %s, %s", is(pl_text(x, "correlation"), "spearman") ? "rho" : "r", fmt(NUM("estimate", 0)), fmt_p(NUM(p_col, 0), NAN, c));
  if (is(id, "alpha_clme")) {
    int    lrt   = pl_column(x, "lrt") != NULL;
    double bound = pl_column(x, "p_adjusted_bound") ? NUM("p_adjusted_bound", 0) : pl_number(x, "p_value_bound");
    return mi_text("%s: %s = %s, %s", pl_strings(x, "pattern", row, 1)[0], lrt ? "LRT-type statistic" : "Williams' W", fmt(NUM(lrt ? "lrt" : "w", 0)), fmt_p(NUM(p_col, 0), bound, c));
  }
  if (is(id, "alpha_gam"))
    return mi_text("Deviance explained %s%%, adjusted R-squared %s", fmt(100 * pl_named(pl_attr(x, "dev_expl"), a->metric)), fmt(pl_named(pl_attr(x, "adj_r_squared"), a->metric)));
  if (is(id, "alpha_lm")) {
    const char  *g = pl_text(x, "term"), *by = pl_text(x, "by"), **term = pl_column(x, "term") ? pl_strings(x, "term", row, n) : NULL;
    int          at = g && term ? pl_find(term, n, mi_name_code(g)) : -1;
    if (at >= 0) return mi_text("%s: %s, %s", g, statistic(x, row[at]), fmt_p(NUM(p_col, at), NAN, c));
    if (is(by, "joint")) {
      for (at = 0; at < n && is(term[at], "<none>"); ) at++;
      return at < n ? mi_text("%s: %s, %s", pl_term(term[at]), statistic(x, row[at]), fmt_p(NUM(p_col, at), NAN, c)) : NULL;
    }
    if (is(by, "overall")) return mi_text("%s, %s", statistic(x, row[0]), fmt_p(NUM(p_col, 0), NAN, c));
  }
  #undef NUM
  return NULL;
}

// alpha_plot_pairs(): whether there are pairs of groups with an effect.
static const mi_node *pairs_of (const mi_node *x, const char *id) {
  const mi_node *df = is(id, "alpha_wilcoxon") || is(id, "alpha_ttest") ? x : pl_attr(x, "pairwise");
  return df && mi_node_inherits(df, "data.frame") && pl_height(df) ? df : NULL;
}

static int has_effects (const mi_node *x, const alpha_t *a) {
  const mi_node *df = pairs_of(x, a->id);
  int           *row, n = df ? pl_rows(df, "metric", a->metric, &row) : 0;
  const char    *of = is(a->id, "alpha_wilcoxon") ? pl_column(df, "location_shift") ? "location_shift" : pl_column(df, "pseudo_median") ? "pseudo_median" : "median_diff"
    : is(a->id, "alpha_ttest") ? "diff" : is(a->id, "alpha_kruskal") ? "z" : "estimate";
  double        *v = n ? pl_maybe(df, of, row, n) : NULL;
  for (int k = 0; v && k < n; k++) if (mi_isfinite(v[k])) return 1;
  return 0;
}

static int numeric_groups (const mi_node *g) { return g && mi_is_numeric(g) && !mi_node_inherits(g, "factor") && !mi_node_inherits(g, "Date"); }

static void read_alpha (const mi_node *x, pl_ctx_t *k, fig_chart_t *c, alpha_t *a) {

  const mi_node *arg = pl_given(k->args, "metric"), *v = pl_attr(x, "values"), *m = v ? mi_node_get(v, "x") : NULL;
  pl_matrix_t    y;
  double         at = 1;
  memset(a, 0, sizeof(*a));
  a->id = pl_text(x, "method");
  if (!a->id || !m || !pl_matrix(m, &y)) mi_input_error("x", NULL, "`x` has no `values` attribute (or `method`), which its plot needs: plot the result as returned.");
  const char *const *metrics = pl_columns(m);
  int j = !arg ? 0 : arg->type == MI_T_STRING && arg->n == 1 ? pl_find(metrics, y.p, arg->v.s[0]) : mi_one_number(arg, &at) && at == floor(at) && at >= 1 && at <= y.p ? (int) at - 1 : -1;
  if (j < 0) {
    const char *all = "";
    for (int i = 0; i < y.p; i++) all = mi_text("%s%s\"%s\"", all, i ? ", " : "", metrics[i]);
    mi_input_error("metric", NULL, "`metric` must be one of %s, or a number from 1 to %d.", all, y.p);
  }
  a->vals   = v;
  a->groups = pl_given(v, "groups");
  a->metric = metrics[j];
  a->y      = y.x + (size_t) j * y.n;
  a->n      = y.n;

  // alpha_plot_choices()
  static const char *const TYPES[] = { "curve", "box", "forest", "scatter" };
  const mi_node *cv = is(a->id, "alpha_gam") ? pl_attr(x, "curves") : NULL;
  int           *rows, num = numeric_groups(a->groups), has[4], n = 0, ok = 0;
  has[0] = cv && pl_rows(cv, "metric", a->metric, &rows) > 0;
  has[1] = a->groups && !num;
  has[2] = has_effects(x, a);
  has[3] = num;
  const char *all = "";
  for (int i = 0; i < 4; i++) if (has[i]) { all = mi_text("%s%s\"%s\"", all, n++ ? " or " : "", TYPES[i]); ok |= is(k->type, TYPES[i]); }
  if (!n)  mi_input_error(NULL, NULL, "This result has no variable to plot the values by.");
  if (!ok) mi_input_error("type", NULL, "`type` must be %s for this result.", all);

  a->label = mi_value_title(a->metric);
  a->title = mi_text("%s of %s", test_name(x, a->id), a->label);
  a->sub   = subtitle(x, a, c);
}

static void make_scatter (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {   // alpha_plot_scatter()
  alpha_t a;
  (void) pl_limit_arg(k->args, "p_max", 0, 1, 0.05);
  (void) pl_flag_arg(k->args, "letters", 0);
  read_alpha(x, k, c, &a);
  const mi_node *name = pl_given(a.vals, "name");
  const double  *g = mi_doubles(a.groups);
  double        *v = pl_doubles(2 * (size_t) a.n), *w = v + a.n;
  int            n = 0;
  for (int i = 0; i < a.n; i++) if (!mi_isnan(a.y[i])) { v[n] = g[i]; w[n++] = a.y[i]; }
  fig_limits_none(c->xlim);
  fig_limits_none(c->ylim);
  fig_limits(c->xlim, v, n);
  fig_limits(c->ylim, w, n);
  c->las            = 1;
  c->text[FIG_MAIN] = a.title;
  c->text[FIG_SUB]  = a.sub;
  c->text[FIG_XLAB] = name && name->type == MI_T_STRING && name->n ? name->v.s[0] : "groups";
  c->text[FIG_YLAB] = a.label;
  fig_style_t s = { mi_int(16), NULL, NULL, NULL, NULL };
  fig_points(c, k->a, v, w, n, s);
}


const pl_plot_t PLOTS_ALPHA[] = {
  { "alpha_test alpha_gam", "scatter", make_scatter, NULL },
  { NULL, NULL, NULL, NULL }
};
