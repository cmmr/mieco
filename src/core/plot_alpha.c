// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The plots of tests of alpha diversity (figure.h, plot.h). Ported from mieco's own
// R code: R/plot_alpha.r, whose functions are named here.

#include "plot.h"
#include "stats.h"
#include "two_sample.h"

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

static const char *effect_of (const mi_node *df, const char *id) {   // The pairs' column with their effect.
  return is(id, "alpha_wilcoxon") ? pl_column(df, "location_shift") ? "location_shift" : pl_column(df, "pseudo_median") ? "pseudo_median" : "median_diff"
    : is(id, "alpha_ttest") ? "diff" : is(id, "alpha_kruskal") ? "z" : "estimate";
}

static int has_effects (const mi_node *x, const alpha_t *a) {
  const mi_node *df = pairs_of(x, a->id);
  int           *row, n = df ? pl_rows(df, "metric", a->metric, &row) : 0;
  const char    *of = df ? effect_of(df, a->id) : NULL;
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
  if (!ok && k->type) mi_input_error("type", NULL, "`type` must be %s for this result.", all);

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


// alpha_gam_plot_curve(): the fitted smooths over the values.
static void make_smooth (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  alpha_t a;
  (void) pl_limit_arg(k->args, "p_max", 0, 1, 0.05);
  (void) pl_flag_arg(k->args, "letters", 0);
  read_alpha(x, k, c, &a);
  const mi_node *cv = pl_attr(x, "curves"), *along = pl_need(mi_node_get(a.vals, "along"), "values", 2), *user = k->a->col, *f = pl_attr(x, "formula");
  const char    *name = mi_labels(mi_node_get(along, "name"))[0], *form = f && f->n && f->v.s[0] ? f->v.s[0] : "", **lev = NULL;
  const double  *xs = mi_doubles(mi_node_get(along, "values"));
  int           *row, m = pl_rows(cv, "metric", a.metric, &row), grp = pl_column(cv, "group") != NULL, K = 1, n = 0, *of = NULL, *own = NULL;
  double        *gx = pl_numbers(cv, name, row, m), *est = pl_numbers(cv, "estimate", row, m), *lo = pl_numbers(cv, "ci_lower", row, m), *hi = pl_numbers(cv, "ci_upper", row, m);
  const char *const *keys = NULL;
  if (grp) {
    const char **g = pl_strings(cv, "group", row, m);
    int          n_lev = pl_unique(g, m, &lev);
    keys = pl_keys(k, lev, n_lev, &K);
    (void) mi_match_names(g, m, keys, K, &of);
    if (a.groups) (void) mi_match_names(mi_labels(a.groups), a.n, keys, K, &own);
  }
  const char **cols = pl_colors(user ? user : grp ? NULL : mi_string(FIG_MUTED), K), **color = pl_words(a.n);
  double      *v = pl_doubles(4 * (size_t) (a.n + m)), *w = v + a.n + m, *bl = w + a.n + m, *bh = bl + a.n + m;
  for (int i = 0; i < a.n; i++) if (!mi_isnan(a.y[i])) { v[n] = xs[i]; w[n] = a.y[i]; color[n++] = own ? own[i] >= 0 ? fig_fade(cols[own[i]], 0.6) : NULL : fig_fade("#000000", 0.45); }
  fig_limits_none(c->xlim);
  fig_limits_none(c->ylim);
  fig_limits(c->xlim, v, n);
  fig_limits(c->ylim, w, n);
  fig_limits(c->ylim, lo, m);
  fig_limits(c->ylim, hi, m);
  c->las               = 1;
  c->text[FIG_MAIN]    = a.title;
  c->text[FIG_SUB]     = a.sub;
  c->text[FIG_XLAB]    = name;
  c->text[FIG_YLAB]    = a.label;
  c->text[FIG_CAPTION] = mi_text("Bands: %g%% confidence intervals%s", 100 * pl_number(x, "conf_level"), strstr(form, "bs = \"re\"") || strstr(form, "bs = \"fs\"") ? "; random effects left out" : "");
  if (grp) {
    const char **dash = pl_words(K);
    for (int j = 0; j < K; j++) dash[j] = "solid";
    pl_legend(c, 1, keys, K, cols, pl_text(x, "term"));
    c->legend.dash  = dash;
    c->legend.width = 2;
  }
  mi_node *px = fig_vec(v, n), *py = fig_vec(w, n);
  for (int pass = 0; pass < 2; pass++) {
    for (int j = 0; j < K; j++) {
      int q = 0;
      for (int i = 0; i < m; i++) if ((!of || of[i] == j) && mi_isfinite(est[i])) { v[q] = gx[i]; w[q] = est[i]; bl[q] = lo[i]; bh[q++] = hi[i]; }
      if (q < 2) continue;
      if (pass) fig_line_of(c, "smooth", v, w, q, cols[j], 2, NULL);
      else      fig_band(c, "interval", v, bl, bh, q, fig_fade(cols[j], 0.2));
    }
    if (!pass) fig_add(c, 0, "points", "samples", 1, "x", px, "y", py, "shape", mi_int(16), "size", mi_dbl(0.6), "color", fig_strs(color, n), "width", mi_dbl(1), NULL);
  }
}


// alpha_plot_pairs(): the pairwise tests of the metric; 0 for none, or for those
// of slopes or at several values, which have no brackets.
static int read_pairs (const mi_node *x, const alpha_t *a, pl_pairs_t *out) {
  const mi_node *df = pairs_of(x, a->id);
  int           *row, n = df ? pl_rows(df, "metric", a->metric, &row) : 0;
  memset(out, 0, sizeof(*out));
  if (!df || !n) return 0;
  if (is(a->id, "alpha_lm") || is(a->id, "alpha_gam")) {
    const mi_node *names = mi_node_attr(df, "names");
    if (pl_attr(x, "trend")) return 0;
    for (size_t j = 0; j < names->n; j++)
      if (!pl_among(names->v.s[j], "metric group1 group2 estimate se dof t z ci_lower ci_upper cohen_d p_value p_adjusted")) return 0;
  }
  out->n      = n;
  out->group1 = pl_strings(df, "group1", row, n);
  out->group2 = pl_strings(df, "group2", row, n);
  out->p      = pl_numbers(df, pl_column(df, "p_adjusted") ? "p_adjusted" : "p_value", row, n);
  return 1;
}

//======================================================
// Forests: each pair's difference with its interval
// (alpha_plot_forest()); of a split result, one figure with
// the pairs of each level under its name, or a row per
// level where all compare the same two groups
// (plot_combined_mieco_alpha_test()).
//======================================================
typedef struct { int n, ci; double *effect, *lower, *upper, *p; const char **label, *trend; } effects_t;

static int read_effects (const mi_node *x, const alpha_t *a, effects_t *e) {
  const mi_node *df = pairs_of(x, a->id);
  int           *row, n = df ? pl_rows(df, "metric", a->metric, &row) : 0;
  memset(e, 0, sizeof(*e));
  if (!n) return 0;
  const char **g1 = pl_strings(df, "group1", row, n), **g2 = pl_strings(df, "group2", row, n), *trend = pl_text(x, "trend");
  e->n      = n;
  e->effect = pl_maybe(df, effect_of(df, a->id), row, n);
  e->lower  = pl_maybe(df, "ci_lower", row, n);
  e->upper  = pl_maybe(df, "ci_upper", row, n);
  e->p      = pl_numbers(df, pl_column(df, "p_adjusted") ? "p_adjusted" : "p_value", row, n);
  e->label  = pl_words(n);
  if (!e->effect) { e->effect = pl_doubles((size_t) n); for (int i = 0; i < n; i++) e->effect[i] = NAN; }
  for (int i = 0; i < n; i++) {
    e->label[i] = mi_text("%s - %s", g1[i] ? g1[i] : "NA", g2[i] ? g2[i] : "others");
    if (e->lower && e->upper) e->ci |= !mi_isnan(e->lower[i]);
  }
  if (is(a->id, "alpha_lm") || is(a->id, "alpha_gam")) {   // At the values that `at` set: "a - b (day 7)".
    const mi_node *names = mi_node_attr(df, "names");
    const char   **at = pl_words(n);
    int            any = 0;
    e->trend = trend;
    for (size_t j = 0; j < names->n; j++)
      if (!pl_among(names->v.s[j], "metric group1 group2 estimate se dof t z ci_lower ci_upper cohen_d p_value p_adjusted")) {
        const char **v = pl_strings(df, names->v.s[j], row, n);
        any = 1;
        for (int i = 0; i < n; i++) at[i] = mi_text("%s%s%s %s", at[i] ? at[i] : "", at[i] ? ", " : "", names->v.s[j], v[i] ? v[i] : "NA");
      }
    if (any) for (int i = 0; i < n; i++) e->label[i] = mi_text("%s (%s)", e->label[i], at[i]);
  }
  return 1;
}

static const char *forest_label (const effects_t *e, int ci, const char *name) {
  return e->trend ? mi_text("Difference in the slope of %s along %s", name, e->trend) : ci ? mi_text("Difference in %s", name) : "Dunn's z";
}

static void draw_effects (fig_chart_t *c, const pl_ctx_t *k, const double *v, const double *lo, const double *hi, const double *p, const double *y, int n) {
  int    *shape = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  double  lim[2] = { 0, 0 };
  fig_limits(lim, v, n);
  if (lo) { fig_limits(lim, lo, n); fig_limits(lim, hi, n); }
  memcpy(c->xlim, lim, sizeof(lim));
  for (int i = 0; i < n; i++) shape[i] = p[i] <= 0.05 ? 16 : 1;
  fig_vline(c, "guide", 0, FIG_MUTED, 1, "dashed");
  double *from = pl_doubles(2 * (size_t) n), *to = from + n;   // (An interval without an end isn't drawn.)
  for (int i = 0; lo && i < n; i++) { int ok = mi_isfinite(lo[i]) && mi_isfinite(hi[i]); from[i] = ok ? lo[i] : NAN; to[i] = ok ? hi[i] : NAN; }
  if (lo) fig_segments_of(c, "interval", from, y, to, y, n, k->a->plain, 1);
  if (n) fig_add(c, 0, "points", "pairs", 1, "x", fig_vec(v, n), "y", fig_vec(y, n), "shape", fig_ints(shape, n), "size", mi_dbl(1), "color", mi_string(k->a->plain), "width", mi_dbl(1), NULL);
}

static void make_forest (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  alpha_t   a;
  effects_t e;
  (void) pl_limit_arg(k->args, "p_max", 0, 1, 0.05);
  (void) pl_flag_arg(k->args, "letters", 0);
  read_alpha(x, k, c, &a);
  c->shows_p = 0;
  (void) read_effects(x, &a, &e);
  double     *y = pl_doubles((size_t) e.n);
  fig_cats_t *t = (fig_cats_t *) mi_alloc(1, sizeof(fig_cats_t)), w = { y, e.label, e.n, 0.8, 0, 0, NULL, 0 };
  for (int i = 0; i < e.n; i++) y[i] = e.n - i;
  *t = w;
  c->ycat    = t;
  c->framed  = 1;
  c->ylim[0] = 0.5;
  c->ylim[1] = e.n + 0.5;
  c->text[FIG_MAIN] = a.title;
  c->text[FIG_XLAB] = forest_label(&e, e.ci, a.label);
  c->text[FIG_YLAB] = "";
  draw_effects(c, k, e.effect, e.ci ? e.lower : NULL, e.upper, e.p, y, e.n);
}

typedef struct { int n, flat; const char *const *name, *const *why; const double *y; } heads_t;
static void paint_heads (fig_t *f, const void *ctx) {   // The levels' names over their pairs, and why one has none.
  const heads_t *s = (const heads_t *) ctx;
  double         r[4], *y = pl_doubles((size_t) s->n);
  fig_region(f, r);
  if (!s->flat) {
    double size = fig_fit_rows(f, (r[3] - r[2]) / (f->usr[3] - f->usr[2]), 0.8);
    for (int j = 0; j < s->n; j++) y[j] = fig_y(f, s->y[j]);
    fig_mark(f, "text", "y-axis", FIG_INCHES, 0, "x", mi_dbl(0.08), "y", fig_vec(y, s->n), "label", mi_strings(s->name, s->n), "size", mi_dbl(size), "font", mi_int(2), "color", mi_string(f->d->fg),
             "h", mi_dbl(0), "v", mi_dbl(0.5), "angle", mi_dbl(0), NULL);
  }
  for (int j = 0; j < s->n; j++) if (s->why[j])
    fig_mark(f, "text", "reason", FIG_DATA, 1, "x", mi_dbl(f->usr[0]), "y", mi_dbl(s->y[j] - (s->flat ? 0 : 1)), "label", mi_string(mi_text(" Not tested: %s", fig_ellipsize(f, s->why[j], 0.75 * (r[1] - r[0]), 0.75, 1))),
             "size", mi_dbl(0.75), "font", mi_int(1), "color", mi_string(fig_color("grey40")), "h", mi_dbl(0), "v", mi_dbl(0.5), "angle", mi_dbl(0), NULL);
}

static mi_node *draw_forest (const mi_node *x, const char *type, const mi_node *args, const mi_node *device) {
  if (!(pl_attr(x, "split") && pl_attr(x, "fits"))) return pl_figure(x, pl_is(x, "alpha_gam") ? "alpha_gam" : "alpha_test", type, args, device, make_forest);
  pl_split_t  s;
  fig_dev_t   d;
  fig_args_t  a;
  pl_ctx_t    k;
  fig_chart_t c;
  if (pl_given(args, "shared_axes")) mi_input_error("shared_axes", NULL, "`shared_axes` is for plots with a panel per level: plot_%s() draws one figure.", type);
  (void) pl_limit_arg(args, "p_max", 0, 1, 0.05);
  (void) pl_flag_arg(args, "letters", 0);
  fig_device(device, &d);
  fig_args_read(args, &d, &a);
  pl_split_read(x, args, &s);
  memset(&k, 0, sizeof(k));
  k.args = args;
  k.a    = &a;
  k.d    = &d;
  k.type = type;
  fig_chart_new(&c);
  int          n = s.lv.n_shown, first = -1, flat = 1, all = 0;
  alpha_t     *t = (alpha_t *) mi_alloc((size_t) n + 1, sizeof(alpha_t));
  effects_t   *e = (effects_t *) mi_alloc((size_t) n + 1, sizeof(effects_t));
  const char **names = pl_words(n), *same = NULL;
  char        *has = (char *) mi_alloc((size_t) n + 1, 1);
  memset(e, 0, ((size_t) n + 1) * sizeof(effects_t));
  for (int j = 0; j < n; j++) {
    const mi_node *fit = pl_split_fit(x, &s, s.lv.shown[j]);
    names[j] = s.lv.name[s.lv.shown[j]];
    has[j]   = fit != NULL;
    if (!fit) continue;
    k.type = NULL;   // (A level can have no pair with an effect.)
    read_alpha(fit, &k, &c, &t[j]);
    if (read_effects(fit, &t[j], &e[j]) && first < 0) first = j;
    for (int i = 0; i < e[j].n; i++) { if (!same) same = e[j].label[i]; else flat &= strcmp(same, e[j].label[i]) == 0; }
    all += e[j].n;
  }
  if (first < 0) mi_input_error("panels", NULL, "None of these levels could be tested: %s.", mi_name_list(names, n));

  // From the top: a level's name, then its pairs, and a gap; `flat`, a row per level. As many
  // levels as fit at a readable size.
  fig_t f;
  fig_open(&d, 0);
  fig_new(&f, &d, d.width, d.height, d.cex);
  double *top = pl_doubles((size_t) n + 1);
  top[0] = 0;
  for (int j = 0; j < n; j++) top[j + 1] = top[j] + (flat ? 1 : 1 + (e[j].n > 1 ? e[j].n : 1) + 0.5);
  while (n > 1 && !(top[n] <= 1 || (f.h - 1.8) / top[n] >= 0.95 * fig_line(&f, 0.5))) n--;
  double      *v = pl_doubles(5 * (size_t) all + 1), *lo = v + all, *hi = lo + all, *p = hi + all, *y = p + all, *hy = pl_doubles((size_t) n), *cut = pl_doubles((size_t) n);
  const char **label = pl_words(all + n), **why = pl_words(n), **none = pl_words(n);
  int          m = 0, ci = 0, sig = 0;
  for (int j = 0; j < n; j++) {
    hy[j] = top[n] - top[j] - 0.5;
    if (j) cut[j - 1] = top[n] - top[j] + 0.25;
    if (!has[j]) {
      const char *reason = s.reason && s.reason->type == MI_T_STRING && s.reason->v.s[s.lv.shown[j]] ? s.reason->v.s[s.lv.shown[j]] : "NA";
      mi_text_t   plain = { NULL, 0, 0 };
      for (const char *ch = reason; *ch; ch++) if (*ch != '`') mi_text_add(&plain, ch, 1);
      why[j] = mi_text_end(&plain);
    }
    for (int i = 0; i < e[j].n; i++) {
      v[m]     = e[j].effect[i];
      lo[m]    = e[j].lower ? e[j].lower[i] : NAN;
      hi[m]    = e[j].upper ? e[j].upper[i] : NAN;
      p[m]     = e[j].p[i];
      ci      |= !mi_isnan(lo[m]);
      sig     |= p[m] <= 0.05;
      label[m] = e[j].label[i];
      y[m]     = top[n] - top[j] - (flat ? 0.5 : i + 1.5);
      m++;
    }
  }
  // (The names of the levels are drawn after, in bold.)
  double *place = pl_doubles((size_t) (m + n));
  for (int i = 0; i < m; i++) place[i] = y[i];
  for (int j = 0; j < n; j++) { place[m + j] = hy[j]; label[m + j] = ""; none[j] = names[j]; }
  fig_cats_t cats = { flat ? hy : place, flat ? none : label, flat ? n : m + n, 0.8, 0, !flat, flat ? NULL : names, flat ? 0 : n };
  c.ycat     = &cats;
  c.framed   = 1;
  c.shows_p  = 0;
  c.ylim[0]  = 0;
  c.ylim[1]  = top[n];
  c.exact[1] = 1;
  const char *what = forest_label(&e[first], ci, t[first].label), *notes[3] = { sig ? "Filled: p <= 0.05" : NULL, s.lv.p_note, n < s.lv.of ? mi_text("the first %d of %d levels of %s", n, s.lv.of, s.lv.by ? s.lv.by : "split") : NULL };
  c.text[FIG_MAIN]    = pl_split_title(t[first].title, &s);
  c.text[FIG_XLAB]    = flat ? mi_text("%s (%s)", what, same) : what;
  c.text[FIG_YLAB]    = "";
  c.text[FIG_CAPTION] = fig_notes(notes, 3);
  draw_effects(&c, &k, v, ci ? lo : NULL, hi, p, y, m);
  heads_t h = { n, flat, names, why, hy };
  fig_paint(&c, 0, paint_heads, &h);
  if (!flat) for (int j = 0; j + 1 < n; j++) fig_hline(&c, "guide", cut[j], fig_color("grey85"), 1, NULL);
  return fig_chart_page(&c, &a, &d);
}


static void alpha_box (const mi_node *x, pl_ctx_t *k, fig_chart_t *c, alpha_t *a, const char *const **places, int *n_places) {
  pl_pairs_t  pairs;
  pl_groups_t g;
  pl_box_t    o;
  memset(&o, 0, sizeof(o));
  o.p_max   = pl_limit_arg(k->args, "p_max", 0, 1, 0.05);
  o.letters = pl_flag_arg(k->args, "letters", 0);
  o.points  = 1;
  read_alpha(x, k, c, a);
  int has = read_pairs(x, a, &pairs), n = 0;
  memset(&g, 0, sizeof(g));
  pl_categories(a->groups, "groups", &g);
  double      *y = pl_doubles((size_t) a->n);
  const char **s = pl_words(a->n);
  int          K = g.n_levels;
  for (int i = 0; i < a->n; i++) if (!mi_isnan(a->y[i])) { y[n] = a->y[i]; s[n++] = g.levels[g.code[i]]; }
  if (K && !g.levels[K - 1]) K--;   // (Those without a group are in no box.)
  o.title = a->title;
  o.label = a->label;
  o.sub   = a->sub;
  pl_box(k, c, y, s, n, g.levels, K, has ? &pairs : NULL, &o, places, n_places);
}

static void make_box (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  alpha_t a;
  alpha_box(x, k, c, &a, NULL, NULL);
}

// plot_mieco_alpha_clme(): and a line through the means under the constraints.
static void make_ordered (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  static const char *const RED = "#B2182B";
  alpha_t            a;
  const char *const *places;
  int                P, *row, *at;
  alpha_box(x, k, c, &a, &places, &P);
  const char    *pa = pl_text(x, "p_adjust");
  const mi_node *off = mi_node_get(a.vals, "offset"), *mn = pl_attr(x, "means"), *cs = pl_attr(x, "constraints");
  if (off && off->type == MI_T_NULL) off = NULL;
  c->text[FIG_CAPTION] = mi_text("Line: the constrained means%s; solid where the constraint between neighbouring levels has p <= 0.05%s, dashed where not", off ? " at the covariates' averages" : "",
                                 pa && !is(pa, "none") ? mi_text(" (%s)", pl_adjust_name(pa)) : "");
  int n = mn ? pl_rows(mn, "metric", a.metric, &row) : 0;
  if (!n) return;
  double      *est = pl_numbers(mn, "estimate", row, n), *px = pl_doubles((size_t) n);
  const char **lev = pl_strings(mn, "group", row, n);
  for (int i = 0; i < n; i++) if (!mi_isfinite(est[i])) return;
  if (off) {
    const mi_node *m = mi_node_get(a.vals, "x");
    int            j = pl_find(pl_columns(m), mi_int_of(mi_node_attr(m, "dim"), 1), a.metric);
    for (int i = 0; i < n; i++) est[i] += mi_doubles(off)[j];
  }
  (void) mi_match_names(lev, n, places, P, &at);
  for (int i = 0; i < n; i++) px[i] = at[i] < 0 ? NAN : at[i] + 1;

  // The constraints' p-values; one of 0 is known to be under a bound alone.
  int          m = pl_rows(cs, "metric", a.metric, &row);
  double      *p0 = pl_numbers(cs, "p_value", row, m), *p = pl_numbers(cs, "p_adjusted", row, m), *up = pl_maybe(cs, "p_adjusted_bound", row, m), B = pl_number(x, "n_bootstraps");
  const char **contrast = pl_strings(cs, "contrast", row, m);
  if (!up && B > 0 && m) {
    double *q  = pl_doubles((size_t) m);
    int    *by = (int *) mi_alloc((size_t) m + 1, sizeof(int));
    up = pl_doubles((size_t) m);
    for (int i = 0; i < m; i++) { by[i] = 0; q[i] = fmax(p0[i], 1 / B); if (mi_isnan(p0[i])) q[i] = p0[i]; }
    mi_adjust_by(q, by, m, pa ? pa : "none", up);
  }
  for (int i = 0; i + 1 < n; i++) {
    const char *fwd = mi_text("%s - %s", lev[i + 1], lev[i]), *back = mi_text("%s - %s", lev[i], lev[i + 1]);
    int         yes = 0;
    for (int j = 0; j < m; j++) if (is(contrast[j], fwd) || is(contrast[j], back)) { double v = p0[j] == 0 && up ? up[j] : p[j]; yes |= !mi_isnan(v) && v <= 0.05 + 1e-12; }
    fig_add(c, 0, "segments", "means", 1, "x", mi_dbl(px[i]), "y", mi_dbl(est[i]), "x1", mi_dbl(px[i + 1]), "y1", mi_dbl(est[i + 1]), "color", mi_string(RED), "width", mi_dbl(2),
            "dash", yes ? NULL : mi_string("dashed"), NULL);
  }
  fig_dots(c, "means", px, est, n, 18, 1.4, RED, 1);
}


const pl_plot_t PLOTS_ALPHA[] = {
  { "alpha_clme", "box", make_ordered, NULL },
  { "alpha_test alpha_gam", "box", make_box, NULL },
  { "alpha_test alpha_gam", "forest", NULL, draw_forest },
  { "alpha_gam", "curve", make_smooth, NULL },
  { "alpha_test alpha_gam", "scatter", make_scatter, NULL },
  { NULL, NULL, NULL, NULL }
};
