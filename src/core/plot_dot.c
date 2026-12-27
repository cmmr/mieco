// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Dot charts and forest plots (figure.h, plot.h): features ranked by a statistic,
// standardized effect sizes, pairs, coefficients; the tests of a split result, a row per
// level; TITAN's change points; the signature of a compositional lasso. Ported from
// mieco's own R code, whose functions are named here: plot_ranked() (R/plot_tables.r),
// plot_combined_mieco_test() (R/plot_tests.r) and the plot_mieco_*() functions. (The
// forests of differential abundance are in plot_da.c, those of alpha diversity in
// plot_alpha.c.)
//
// Where a dot chart has its names, and how wide its left margin is, was measured from
// the output of dotchart() (plans/core_plots.md); its source was not read.

#include "plot.h"
#include "ord.h"
#include "stats.h"
#include "dist.h"

static int is (const char *a, const char *b) { return a && b && strcmp(a, b) == 0; }
static const char *word_of (const mi_node *x) { return x && x->type == MI_T_STRING && x->n ? x->v.s[0] : NULL; }
static double number_of (const mi_node *x) { return x && x->n && mi_is_numeric(x) ? mi_doubles(x)[0] : NAN; }
static double item (const mi_node *x, const char *name) { return number_of(mi_node_get(x, name)); }
static const char *plain_number (double v) { return fig_format(&v, 1)[0]; }


//======================================================
// A dot chart: a row per value, from the bottom up, each
// with its name at the left; in groups, the first at the
// top, each under its name.
//======================================================
typedef struct {
  int                n;
  const double      *v;
  const char *const *name;           // Or NULL.
  const char *const *group, *const *levels;   // By row; and the groups' names (NULL: no groups),
  const char *const *heads;          // as they are written (NULL: as they are).
  int                n_levels;
  const int         *shape;
  const char *const *color;
} dots_t;

typedef struct { int n, n_heads; const double *y, *head_y; const char *const *name, *const *head, *const *color; double size; } names_t;

// Its names' width and its groups', which the left margin holds (dotchart()'s, from its output).
static double name_width (const fig_t *f, const names_t *s) { return s->name ? fig_widest(f, s->name, s->n, s->size, 1) : 0; }
static double head_width (const fig_t *f, const names_t *s) { return fig_widest(f, s->head, s->n_heads, s->size, 1); }
#define NAME_GAP 0.1       // Between the names and the plot,
#define HEAD_GAP 0.0625    // and the groups' and it;
#define INDENT   0.0875    // how much further left these begin.
static void dots_sides (fig_t *f, const void *ctx, double mai[4]) {
  const names_t *s = (const names_t *) ctx;
  double         w = name_width(f, s), g = head_width(f, s);
  f->text_left = mai[1];   // (The titles begin where they would without the names.)
  if (s->name || s->n_heads) mai[1] = fmax(mai[1], mai[3] + HEAD_GAP + fmax(s->n_heads ? w + 0.125 : w, g));
}

static void paint_names (fig_t *f, const void *ctx) {
  const names_t *s = (const names_t *) ctx;
  double         r[4], *y = pl_doubles((size_t) (s->n > s->n_heads ? s->n : s->n_heads) + 1);
  fig_region(f, r);
  double at = r[0] - NAME_GAP - name_width(f, s);
  if (s->name && s->n) {
    for (int j = 0; j < s->n; j++) y[j] = fig_y(f, s->y[j]);
    fig_mark(f, "text", "y-axis", FIG_INCHES, 0, "x", mi_dbl(at), "y", fig_vec(y, s->n), "label", mi_strings(s->name, s->n), "size", mi_dbl(s->size), "font", mi_int(1), "color", fig_strs(s->color, s->n),
             "h", mi_dbl(0), "v", mi_dbl(0.5), "angle", mi_dbl(0), NULL);
  }
  if (!s->n_heads) return;
  at = fmin(at - INDENT, r[0] - HEAD_GAP - head_width(f, s));
  for (int j = 0; j < s->n_heads; j++) y[j] = fig_y(f, s->head_y[j]);
  fig_mark(f, "text", "y-axis", FIG_INCHES, 0, "x", mi_dbl(at), "y", fig_vec(y, s->n_heads), "label", mi_strings(s->head, s->n_heads), "size", mi_dbl(s->size), "font", mi_int(1), "color", mi_string(f->d->fg),
           "h", mi_dbl(0), "v", mi_dbl(0.5), "angle", mi_dbl(0), NULL);
}

static void dot_chart (pl_ctx_t *k, fig_chart_t *c, const dots_t *d) {

  int     n = d->n, *row = (int *) mi_alloc((size_t) n + 1, sizeof(int)), m = 0, h = 0;
  double *y = pl_doubles((size_t) n), *hy = pl_doubles((size_t) d->n_levels), last = 0;
  if (!d->levels) for (; m < n; m++) { row[m] = m; y[m] = last = m + 1; }
  else for (int g = d->n_levels - 1; g >= 0; g--) {
    int from = m;
    for (int j = 0; j < n; j++) if (is(d->group[j], d->levels[g])) { row[m] = j; last += 1; if (m == from && h) last += 1; y[m++] = last; }
    hy[h++] = last += 1;
  }
  n = m;
  double         *v    = pl_doubles((size_t) n), cex = fig_user_number(k->a->cex, 1);
  int            *shape = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  const char    **name = pl_words(n), **color = pl_words(n), **head = pl_words(h);
  const mi_node  *user = fig_colors(k->a->col, "col");
  for (int j = 0; j < n; j++) {
    v[j]     = d->v[row[j]];
    name[j]  = d->name ? d->name[row[j]] : NULL;
    shape[j] = d->shape[row[j]];
    color[j] = user ? user->v.s[j % (int) user->n] : d->color[row[j]];
  }
  for (int j = 0; j < h; j++) head[j] = (d->heads ? d->heads : d->levels)[d->n_levels - 1 - j];

  names_t *s = (names_t *) mi_alloc(1, sizeof(names_t));
  names_t  w = { n, h, y, hy, d->name ? name : NULL, head, color, cex };
  *s = w;
  fig_limits_none(c->xlim);
  fig_limits(c->xlim, v, n);
  c->ylim[0]     = 0;
  c->ylim[1]     = last + 1;
  c->exact[1]    = 1;
  c->no_ticks[1] = 1;
  c->text[FIG_YLAB] = "";
  c->sides       = dots_sides;
  c->sides_ctx   = s;
  for (int j = 0; j < n; j++) fig_hline(c, "rows", y[j], "#BEBEBE", 1, "dotted");
  fig_args_t *a = (fig_args_t *) mi_alloc(1, sizeof(fig_args_t));
  *a = *k->a;
  a->col = NULL;
  if (k->a->draw_points) {
    fig_style_t t = { fig_ints(shape, n), NULL, fig_strs(color, n), NULL, NULL };
    fig_points(c, a, v, y, n, t);
    c->item[c->n - 1].under = 0;   // (Over the rows' lines.)
  }
  fig_paint(c, 0, paint_names, s);
}


//======================================================
// plot_ranked(): the features with the largest statistic,
// the largest at the top.
//======================================================
static double rows_arg (const pl_ctx_t *k, const char *name, double dflt) {
  double n = pl_count_arg(k->args, name, dflt);
  if (n < 1) mi_input_error(name, NULL, "`%s` must be at least 1.", name);
  return n;
}

// `cut`: a line across, or NaN. `unsure`: rejected ones to draw hollow, for the reason `why`.
static void ranked (pl_ctx_t *k, fig_chart_t *c, const double *stat, const char *const *name, const int *reject, const int *robust, const int *unsure, const char *why, int D, double cut) {
  double  want = rows_arg(k, "n_features", 30), *neg = pl_doubles((size_t) D);
  int     n = want < D ? (int) want : D, yes = 0, firm = 0, any = 0;
  for (int i = 0; i < D; i++) { neg[i] = -stat[i]; yes += reject[i] == 1; firm += robust && robust[i] == 1; }
  int    *o = pl_order(neg, D);
  dots_t  d;
  memset(&d, 0, sizeof(d));
  double      *v = pl_doubles((size_t) n);
  const char **s = pl_words(n), **color = pl_words(n);
  int         *shape = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  for (int j = 0; j < n; j++) {
    int i = o[n - 1 - j], hollow = reject[i] == 1 && unsure && unsure[i];
    any     |= hollow;
    v[j]     = stat[i];
    s[j]     = name[i] ? name[i] : "NA";
    shape[j] = hollow || (robust && reject[i] == 1 && robust[i] != 1) ? 1 : 19;
    color[j] = reject[i] == 1 ? FIG_HIGHLIGHT : FIG_MUTED;
  }
  d.n = n; d.v = v; d.name = s; d.shape = shape; d.color = color;
  dot_chart(k, c, &d);
  double lim[2] = { 0, 0 };
  fig_limits(lim, v, n);
  memcpy(c->xlim, lim, sizeof(lim));
  const char *sub = mi_text("%d of %d features differentially abundant", yes, D);
  c->text[FIG_SUB] = robust ? mi_text("%s, %d robust to the pseudocount", sub, firm) : sub;
  const char *notes[3] = { robust ? "filled: robust to the pseudocount" : NULL, any ? why : NULL, n < D ? mi_text("top %d shown", n) : NULL };
  c->text[FIG_CAPTION] = fig_notes(notes, 3);
  if (mi_isfinite(cut)) fig_vline(c, "cutoff", cut, fig_color("grey40"), 1, "dashed");
}

static void make_ancom (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  int            D = pl_height(x);
  double         cut = pl_number(x, "cutoff");
  const mi_node *g = pl_attr(x, "groups");
  const char    *vs = "", **s = g ? mi_labels(g) : NULL;
  for (size_t j = 0; g && j < g->n; j++) vs = mi_text("%s%s%s", vs, j ? " vs " : "", s[j]);
  ranked(k, c, pl_numbers(x, "W", NULL, D), pl_strings(x, "feature", NULL, D), pl_flags(x, "reject", NULL, D), NULL, NULL, NULL, D, cut * D);
  c->xlim[0] = 0;
  c->xlim[1] = fmax(D - 1, 1);
  c->text[FIG_MAIN] = pl_title(x, mi_text("ANCOM: %s", vs));
  c->text[FIG_XLAB] = mi_text("W (of %d log ratios)", D - 1);
}

static void make_fastancom (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  if (pl_given(k->args, "numerator") || pl_given(k->args, "denominator")) mi_input_error("numerator", NULL, "`numerator` and `denominator` are for `type = \"rank\"`.");
  const mi_node *given = pl_given(k->args, "covariate"), *cut = pl_attr(x, "cutoff");
  int           *at;
  const char    *g = pl_text(x, "term");
  if (!given && g && pl_rows(x, "covariate", g, &at)) given = mi_string(g);
  const char    *cov = pl_covariate(x, given);
  int            D   = pl_rows(x, "covariate", cov, &at);
  ranked(k, c, pl_numbers(x, "w", at, D), pl_strings(x, "feature", at, D), pl_flags(x, "reject", at, D), NULL, NULL, NULL, D, pl_named(cut, cov));
  c->xlim[0] = 0;
  c->xlim[1] = fmax(D - 1, 1);
  c->text[FIG_MAIN] = pl_title(x, mi_text("W of %s", pl_da_method(pl_text(x, "method"))));
  c->text[FIG_XLAB] = mi_text("W (of %d log ratios): %s", D - 1, cov);
}

static void make_posthoc (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {   // ancombc_global(), ancombc_trend()
  int            D = pl_height(x), trend = is(k->kind, "ancombc_trend"), *unsure = NULL;
  const char   **name = pl_strings(x, "feature", NULL, D), *why = NULL, *m = pl_text(x, "method"), *g = pl_text(x, "term");
  const mi_node *coef = pl_attr(x, "coef"), *dim = coef ? mi_node_attr(coef, "dim") : NULL;
  double         bound = pl_number(x, "p_value_bound");
  if (trend) {
    const char **p = pl_strings(x, "pattern", NULL, D);
    for (int i = 0; i < D; i++) name[i] = mi_text("%s (%s)", name[i], p[i]);
    // A p-value of 0 is below its bound: whether it is significant is known only if that,
    // adjusted, is (trend_p_bounds()).
    if (!mi_isnan(bound) && dim && mi_int_of(dim, 0) == D) {
      double *pv = pl_numbers(x, "p_value", NULL, D), *q = pl_doubles((size_t) D), alpha = pl_number(x, "alpha"), most = 0;
      int    *ok = (int *) mi_alloc((size_t) D + 1, sizeof(int)), n = 0, any = 0, how = mi_p_adjust_method(pl_text(x, "p_adjust") ? pl_text(x, "p_adjust") : "none");
      for (int i = 0; i < D; i++) if (!mi_isnan(pv[i])) { ok[n] = i; q[n++] = fmax(pv[i], bound); }
      if (how >= 0) mi_p_adjust(q, n, how, 0, q, pl_doubles(mi_p_adjust_wlen(n)));
      unsure = (int *) mi_alloc((size_t) D + 1, sizeof(int));
      memset(unsure, 0, ((size_t) D + 1) * sizeof(int));
      for (int j = 0; j < n; j++) if (pv[ok[j]] == 0 && q[j] > alpha) { unsure[ok[j]] = any = 1; most = fmax(most, q[j]); }
      if (any) why = mi_text("hollow: p < %s, but adjusted known only to be < %s (%s bootstrap samples are too few)", mi_format_to(bound, 2), mi_format_to(most, 2), mi_text("%.0f", pl_number(x, "n_bootstraps")));
    }
  }
  ranked(k, c, pl_numbers(x, "w", NULL, D), name, pl_flags(x, "reject", NULL, D), pl_column(x, "reject_robust") ? pl_flags(x, "reject_robust", NULL, D) : NULL, unsure, why, D, NAN);
  const char *of = is(m, "ancombc") ? "ANCOM-BC" : "ANCOM-BC2";
  c->text[FIG_MAIN] = pl_title(x, mi_text("%s %s test", of, trend ? "trend" : "global"));
  c->text[FIG_XLAB] = mi_text(trend ? "W, a trend over the levels of %s" : "W, any difference between the levels of %s", g ? g : "the groups");
}

static void make_vulnerable (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  const mi_node *want = mi_node_get(k->args, "n_features");
  double         n1 = 30;
  if (want && (!mi_one_number(want, &n1) || !(n1 >= 1))) mi_input_error("n_features", NULL, "`n_features` must be at least 1.");
  int          D = pl_height(x), n = 0;
  double      *v = pl_numbers(x, "vulnerability", NULL, D), *neg = pl_doubles((size_t) D);
  const char **s = pl_strings(x, "feature", NULL, D);
  for (int i = 0; i < D; i++) { neg[i] = -v[i]; n += !mi_isnan(v[i]); }
  if (!n) mi_input_error(NULL, NULL, "No feature has a vulnerability: the network has no edges.");
  int     *o = pl_order(neg, D);
  if (n1 < n) n = (int) n1;
  dots_t   d;
  double  *w = pl_doubles((size_t) n);
  const char **name = pl_words(n), **color = pl_words(n);
  int     *shape = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  memset(&d, 0, sizeof(d));
  for (int j = 0; j < n; j++) { int i = o[n - 1 - j]; w[j] = v[i]; name[j] = s[i]; color[j] = FIG_HIGHLIGHT; shape[j] = 19; }
  d.n = n; d.v = w; d.name = name; d.shape = shape; d.color = color;
  dot_chart(k, c, &d);
  c->text[FIG_MAIN] = pl_title(x, "Vulnerability");
  c->text[FIG_XLAB] = "Vulnerability";
  c->text[FIG_SUB]  = mi_text("Global efficiency %s", fig_num(pl_number(x, "efficiency")));
}

static void make_pairs (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {   // assoc_pairs()
  double       want = rows_arg(k, "n_pairs", 30);
  int          D = pl_height(x), all = 0;
  double      *v = pl_numbers(x, "association", NULL, D), *neg = pl_doubles((size_t) D);
  const char **from = pl_strings(x, "from", NULL, D), **to = pl_strings(x, "to", NULL, D);
  for (int i = 0; i < D; i++) { neg[i] = -fabs(v[i]); all += !mi_isnan(v[i]); }
  if (!all) mi_input_error(NULL, NULL, "There are no pairs to plot: give assoc_pairs() a lower `threshold` or a higher `alpha`.");
  int         *o = pl_order(neg, D), n = want < all ? (int) want : all, *shape = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  double      *w = pl_doubles((size_t) n), lim[2] = { 0, 0 };
  const char **name = pl_words(n), **color = pl_words(n);
  dots_t       d;
  memset(&d, 0, sizeof(d));
  for (int j = 0; j < n; j++) {
    int i = o[n - 1 - j];
    w[j]     = v[i];
    name[j]  = mi_text("%s - %s", from[i], to[i]);
    color[j] = pl_sign_color(v[i]);
    shape[j] = 19;
  }
  d.n = n; d.v = w; d.name = name; d.shape = shape; d.color = color;
  dot_chart(k, c, &d);
  fig_limits(lim, w, n);
  memcpy(c->xlim, lim, sizeof(lim));
  double thr = pl_number(x, "threshold"), alp = pl_number(x, "alpha");
  const char *notes[2] = { mi_isnan(thr) ? NULL : mi_text("|r| >= %s", plain_number(thr)), mi_isnan(alp) ? NULL : mi_text("%s-adjusted p <= %s", pl_text(x, "p_adjust") ? pl_text(x, "p_adjust") : "", plain_number(alp)) };
  c->text[FIG_MAIN]    = pl_title(x, "Associated Pairs");
  c->text[FIG_XLAB]    = "Association";
  c->text[FIG_SUB]     = mi_text("%s%s", pl_plural(all, "pair"), n < all ? mi_text(", the %d strongest shown", n) : "");
  c->text[FIG_CAPTION] = fig_notes(notes, 2);
  fig_vline(c, "guide", 0, FIG_MUTED, 1, "dashed");
}

static void make_regression (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {   // mantel_regression()
  double         alpha = pl_limit_arg(k->args, "alpha", 0, 1, 0.05), lim[2] = { 0, 0 };
  const mi_node *cf = mi_node_get(x, "coefficients");
  if (!cf || !mi_node_inherits(cf, "data.frame") || !pl_column(cf, "term") || !pl_column(cf, "std_estimate") || !pl_column(cf, "p_value")) mi_input_error("x", NULL, "`x` must be a mantel_regression() result.");
  int          D = pl_height(cf), n = 0, *shape = (int *) mi_alloc((size_t) D + 1, sizeof(int));
  const char **term = pl_strings(cf, "term", NULL, D), **name = pl_words(D), **color = pl_words(D);
  double      *est = pl_numbers(cf, "std_estimate", NULL, D), *p = pl_numbers(cf, "p_value", NULL, D), *v = pl_doubles((size_t) D);
  for (int i = D - 1; i >= 0; i--) if (!is(term[i], "(Intercept)")) { v[n] = est[i]; name[n] = term[i]; color[n] = "#000000"; shape[n++] = p[i] <= alpha ? 19 : 1; }
  if (!n) mi_input_error("x", NULL, "`x` has no terms to plot: backward elimination removed them all.");
  dots_t d;
  memset(&d, 0, sizeof(d));
  d.n = n; d.v = v; d.name = name; d.shape = shape; d.color = color;
  dot_chart(k, c, &d);
  fig_limits(lim, v, n);
  memcpy(c->xlim, lim, sizeof(lim));
  c->text[FIG_MAIN] = pl_title(x, "Multiple Regression on Distance Matrices");
  c->text[FIG_SUB]  = mi_text("R2 = %s%s", fig_num(item(x, "r_squared")), item(x, "n_perm") > 0 ? mi_text(", p = %s", fig_p(item(x, "p_value"))) : "");
  c->text[FIG_XLAB] = is(word_of(mi_node_get(x, "method")), "spearman") ? "Standardized coefficient (ranks)" : "Standardized coefficient";
  fig_vline(c, "guide", 0, FIG_MUTED, 1, "dashed");
}

static void make_ses (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {   // phylo_ses_plot()
  int            mpd = is(k->kind, "mpd_ses"), D = pl_height(x), n = 0;
  const char    *col = mpd ? "nri" : "nti", *model = pl_text(x, "null_model"), **own = pl_column(x, "sample") ? pl_strings(x, "sample", NULL, D) : NULL;
  const mi_node *groups = pl_given(k->args, "groups");
  if (!pl_column(x, col) || !D) mi_input_error("x", NULL, "`x` has no `%s` values to plot.", col);
  double        *v = pl_numbers(x, col, NULL, D), *p = pl_maybe(x, "p_value", NULL, D);
  pl_groups_t    g;
  memset(&g, 0, sizeof(g));
  if (groups) {
    if ((int) groups->n != D) mi_input_error("groups", NULL, "`groups` must have one value per row of `x`.");
    pl_categories(groups, "groups", &g);
  }
  int           *o = pl_order(v, D), *shape = (int *) mi_alloc((size_t) D + 1, sizeof(int));
  double        *w = pl_doubles((size_t) D), lim[2] = { -1.96, 1.96 };
  const char   **name = pl_words(D), **color = pl_words(D), **of = pl_words(D), **pal = groups ? fig_palette(g.n_levels) : NULL, **levels = pl_words(g.n_levels);
  int            K = 0;
  for (int j = 0; j < D; j++) {
    int i = o[j], sig = p && (p[i] < 0.05 || p[i] > 0.95);
    if (mi_isnan(v[i])) continue;
    w[n]     = v[i];
    name[n]  = own ? own[i] : mi_text("%d", i + 1);
    shape[n] = sig ? 19 : 1;
    color[n] = groups ? pal[g.code[i]] : sig ? FIG_HIGHLIGHT : FIG_MUTED;
    of[n++]  = groups ? g.levels[g.code[i]] ? g.levels[g.code[i]] : "NA" : NULL;
  }
  if (!n) mi_input_error("x", NULL, "`x` has no finite `%s` values to plot.", col);
  for (int l = 0; l < g.n_levels; l++) { const char *s = g.levels[l] ? g.levels[l] : "NA"; if (pl_find(of, n, s) >= 0) levels[K++] = s; }
  dots_t d;
  memset(&d, 0, sizeof(d));
  d.n = n; d.v = w; d.name = name; d.shape = shape; d.color = color;
  if (groups) { d.group = of; d.levels = levels; d.n_levels = K; }
  dot_chart(k, c, &d);
  fig_limits(lim, w, n);
  memcpy(c->xlim, lim, sizeof(lim));
  c->text[FIG_MAIN]    = pl_title(x, mpd ? "Net Relatedness Index (NRI)" : "Nearest Taxon Index (NTI)");
  c->text[FIG_XLAB]    = mpd ? "NRI (positive: clustered)" : "NTI (positive: clustered)";
  c->text[FIG_CAPTION] = !model ? NULL : is(model, "exact") ? "Null model: exact moments" : mi_text("Null model: %s, %s draws", model, pl_num(pl_number(x, "n_draws"), 6));
  fig_vline(c, "guide", -1.96, FIG_MUTED, 1, "dashed");
  fig_vline(c, "guide", 0, FIG_MUTED, 1, "dotted");
  fig_vline(c, "guide", 1.96, FIG_MUTED, 1, "dashed");
}


//======================================================
// simper(): each pair of groups' largest contributions.
//======================================================
static mi_node *draw_simper (const mi_node *x, const char *type, const mi_node *args, const mi_node *device) {
  fig_dev_t      d;
  fig_args_t     a;
  pl_ctx_t       k;
  fig_chart_t    c;
  (void) type;
  fig_device(device, &d);
  fig_args_read(args, &d, &a);
  memset(&k, 0, sizeof(k));
  k.args = args;
  k.a    = &a;
  k.d    = &d;
  int            D = pl_height(x), P, n_use = 0, m = 0, chosen = mi_node_get(args, "n_taxa") || pl_given(args, "pairs"), any_p = 0;
  double         most = rows_arg(&k, "n_taxa", 10), alpha = pl_limit_arg(args, "alpha", 0, 1, 0.05);
  if (alpha == 0 || alpha == 1) mi_input_error("alpha", NULL, "`alpha` must be a single number greater than 0 and less than 1.");
  const char   **pair = pl_strings(x, "pair", NULL, D), **all, **use, *shown = NULL;
  const mi_node *want = pl_given(args, "pairs"), *overall = pl_attr(x, "overall");
  P   = pl_unique(pair, D, &all);
  use = pl_words(P);
  if (want) {
    int ok = want->type == MI_T_STRING && want->n;
    for (size_t j = 0; ok && j < want->n; j++) ok = pl_find(all, P, want->v.s[j]) >= 0;
    if (!ok) mi_input_error("pairs", NULL, "`pairs` must be among %s.", mi_name_list(all, P));
  }
  for (int j = 0; j < P; j++) if (!want || pl_find(want->v.s, (int) want->n, all[j]) >= 0) use[n_use++] = all[j];
  double      *avg = pl_numbers(x, "average", NULL, D), *p = pl_maybe(x, "p_adjusted", NULL, D);
  const char **feature = pl_strings(x, "feature", NULL, D);
  int         *size = (int *) mi_alloc((size_t) n_use + 1, sizeof(int)), *row;
  for (int j = 0; j < n_use; j++) size[j] = pl_rows(x, "pair", use[j], &row);
  for (int i = 0; p && i < D; i++) any_p |= !mi_isnan(p[i]);

  fig_open(&d, 0);
  if (!chosen) {   // As many rows as the figure has room for: fewer per pair (down to 5), then fewer pairs.
    fig_t f;
    fig_new(&f, &d, d.width, d.height, d.cex);
    double cex  = fig_user_number(a.cex, 1), room = floor(fmax(f.h - 6 * fig_line(&f, 1), 0) / (0.95 * fig_line(&f, cex > 0 ? cex : 1)));
    int    n    = n_use, ok = 0;
    for (double q = most; !ok && q >= fmin(most, 5); q--) {
      if (q > 9 && q < most) q = 9;
      double rows = 2 * n_use;
      for (int j = 0; j < n_use; j++) rows += fmin(size[j], q);
      if (rows <= room) { most = q; ok = 1; }
    }
    if (!ok) {
      most = fmin(most, 5);
      for (; n > 1; n--) {
        double rows = 2 * n;
        for (int j = 0; j < n; j++) rows += fmin(size[j], most);
        if (rows <= room) break;
      }
      if (n < n_use) { shown = mi_text("first %d of %d pairs shown (choose with `pairs`)", n, n_use); n_use = n; }
    }
  }
  double      *v = pl_doubles((size_t) D), top = 0;
  const char **name = pl_words(D), **color = pl_words(D), **of = pl_words(D), **heads = pl_words(n_use);
  int         *shape = (int *) mi_alloc((size_t) D + 1, sizeof(int));
  for (int j = 0; j < n_use; j++) {   // (The largest of each at its top.)
    int n = pl_rows(x, "pair", use[j], &row);
    if (most < n) n = (int) most;
    heads[j] = mi_text("%s (%s)", use[j], fig_num(pl_named(overall, use[j])));
    for (int i = n - 1; i >= 0; i--) {
      int r = row[i];
      v[m]     = avg[r];
      top      = fmax(top, avg[r]);
      name[m]  = feature[r];
      of[m]    = use[j];
      color[m] = d.fg;
      shape[m++] = p && p[r] <= alpha ? 19 : 1;
    }
  }
  dots_t s;
  memset(&s, 0, sizeof(s));
  s.n = m; s.v = v; s.name = name; s.shape = shape; s.color = color; s.group = of; s.levels = use; s.heads = heads; s.n_levels = n_use;
  fig_chart_new(&c);
  dot_chart(&k, &c, &s);
  c.xlim[0] = 0;
  c.xlim[1] = top;
  const char *notes[2] = { any_p ? mi_text("filled: adjusted p <= %s", plain_number(alpha)) : NULL, shown };
  c.text[FIG_MAIN]    = pl_title(x, "SIMPER");
  c.text[FIG_XLAB]    = "Average contribution to Bray-Curtis dissimilarity";
  c.text[FIG_CAPTION] = fig_notes(notes, 2);
  return fig_chart_page(&c, &a, &d);
}


//======================================================
// The tests of a split result, a row per level: its effect
// size, the range of 95% of its permutations, its number of
// samples and its p-value.
//======================================================
typedef struct { double value, lo, hi, p; } point_t;

static int cmp_dbl (const void *a, const void *b) { double x = *(const double *) a, y = *(const double *) b; return (x > y) - (x < y); }

// split_test_point(). As effect sizes: PERMANOVA's R-squared and MRPP's A rather than the
// pseudo-F and delta, which depend on the number of samples and the distances' scale; of
// MiRKAT, which has none, the p-value.
static point_t point_of (const mi_node *fit, const char *id) {
  point_t        o = { NAN, NAN, NAN, NAN };
  double         padj = item(fit, "p_adjusted");
  if (is(id, "coinertia")) {
    const mi_node *t = mi_node_get(fit, "test");
    if (!t || t->type != MI_T_LIST) { o.value = item(fit, "rv"); return o; }
    fit = t;
  }
  const mi_node *st = pl_need(mi_node_get(fit, "statistic"), "statistic", 1), *nm = mi_node_attr(st, "names");
  mi_text_t      low = { NULL, 0, 0 };
  for (const char *s = nm && nm->type == MI_T_STRING && nm->v.s[0] ? nm->v.s[0] : ""; *s; s++) { char ch = *s >= 'A' && *s <= 'Z' ? (char) (*s - 'A' + 'a') : *s; mi_text_add(&low, &ch, 1); }
  const mi_node *perm = pl_attr(fit, mi_text("%s_perm", low.n ? mi_text_end(&low) : ""));
  o.p     = padj;
  o.value = number_of(st);
  if (is(id, "mirkat")) { o.value = -log10(fmax(o.p, 1e-300)); return o; }
  double *v = pl_doubles(perm ? perm->n : 1);
  int     n = 0;
  for (size_t i = 0; perm && mi_is_numeric(perm) && i < perm->n; i++) if (mi_isfinite(mi_doubles(perm)[i])) v[n++] = mi_doubles(perm)[i];
  if (is(id, "permanova")) {
    // F = (R2 / df) / ((1 - R2 - R2 of the conditions) / residual df)
    const mi_node *tab = mi_node_get(fit, "table"), *names = tab ? mi_node_attr(tab, "row.names") : NULL;
    double        *r2 = tab ? pl_maybe(tab, "R2", NULL, pl_height(tab)) : NULL, own = item(fit, "r2"), rest = NAN;
    for (size_t i = 0; r2 && names && names->type == MI_T_STRING && i < names->n; i++) if (is(names->v.s[i], "Residual")) rest = r2[i] + own;
    double q = own / (rest - own) / o.value;
    for (int i = 0; i < n; i++) v[i] = rest * q * v[i] / (1 + q * v[i]);
    o.value = own;
  }
  if (is(id, "mrpp")) {
    double e = item(fit, "expected_delta");
    for (int i = 0; i < n; i++) v[i] = 1 - v[i] / e;
    o.value = item(fit, "A");
  }
  if (!n) return o;
  const char *side = word_of(mi_node_get(fit, "alternative"));
  if (is(side, "two.sided")) for (int i = 0; i < n; i++) v[i] = fabs(v[i]);
  qsort(v, (size_t) n, sizeof(double), cmp_dbl);
  if (is(side, "less"))           { o.lo = mi_quantile_sorted(v, n, 0.05); o.hi = v[n - 1]; }
  else if (is(side, "two.sided")) { o.hi = mi_quantile_sorted(v, n, 0.95); o.lo = -o.hi; }
  else                            { o.lo = v[0]; o.hi = mi_quantile_sorted(v, n, 0.95); }
  return o;
}

// split_variable(): what was tested, where the call names it.
static const char *variable_of (const mi_node *x) {
  static const char *const NAMES[] = { "term", "groups", "y", "formula" };
  const mi_node *h = mi_node_get(mi_node_attr(x, ".mieco"), "history"), *a = h && h->type == MI_T_LIST && h->n ? mi_node_get(h->v.list[h->n - 1], "args") : NULL;
  const mi_node *f = a ? mi_node_get(a, "formula") : NULL;
  int            by_name = f && f->type == MI_T_STRING && f->n == 1 && f->v.s[0] && !strchr(f->v.s[0], '~');   // (permanova()'s second argument may name a variable.)
  for (int j = 0; a && j < 3; j++) {
    const mi_node *v = j == 1 && by_name ? f : mi_node_get(a, NAMES[j]);
    if (v && v->type == MI_T_STRING && v->n == 1) return v->v.s[0];
  }
  return NULL;
}

static const char *effect_of (const char *id, const char *g, int adjusted) {   // split_test_label()
  const char *of = g ? mi_text(" of %s", g) : "";
  if (is(id, "permanova"))       return mi_text("R-squared: share of the variation explained%s", g ? mi_text(" by %s", g) : "");
  if (is(id, "anosim"))          return mi_text("ANOSIM R%s", of);
  if (is(id, "mrpp"))            return mi_text("MRPP's A (agreement within groups, beyond chance)%s", of);
  if (is(id, "procrustes_test")) return "Procrustes correlation r of the two configurations";
  if (is(id, "coinertia"))       return "RV coefficient of the two tables";
  if (is(id, "permdisp"))        return mi_text("F: differences in dispersion between groups%s", of);
  if (is(id, "mirkat"))          return mi_text("-log10(%sp-value)%s", adjusted ? "adjusted " : "", of);
  if (is(id, "mantel"))          return mi_text("Mantel correlation r%s", g ? mi_text(" with %s", g) : "");
  if (is(id, "mantel_partial"))  return mi_text("Partial Mantel correlation r%s", g ? mi_text(" with %s", g) : "");
  return NULL;
}

typedef struct { int n; const double *y; const char *const *col[2], *head[2], *const *why; const int *sig; double w[2], size; } side_t;

static void paint_sides (fig_t *f, const void *ctx) {   // The columns at the right, and why a level has no dot.
  const side_t *s = (const side_t *) ctx;
  double        r[4], at, *y = pl_doubles((size_t) s->n), hy = fig_y(f, s->n + 0.8);
  int          *font = (int *) mi_alloc((size_t) s->n + 1, sizeof(int));
  fig_region(f, r);
  at = r[1];
  for (int i = 0; i < s->n; i++) y[i] = fig_y(f, s->y[i]);
  for (int j = 0; j < 2; j++) {
    at += s->w[j];
    for (int i = 0; i < s->n; i++) font[i] = j && s->sig[i] ? 2 : 1;
    fig_mark(f, "text", "values", FIG_INCHES, 0, "x", mi_dbl(at), "y", fig_vec(y, s->n), "label", mi_strings(s->col[j], s->n), "size", mi_dbl(s->size), "font", fig_ints(font, s->n), "color", mi_string(f->d->fg),
             "h", mi_dbl(1), "v", mi_dbl(0.5), "angle", mi_dbl(0), NULL);
    fig_mark(f, "text", "values", FIG_INCHES, 0, "x", mi_dbl(at), "y", mi_dbl(hy), "label", mi_string(s->head[j]), "size", mi_dbl(s->size), "font", mi_int(1), "color", mi_string(fig_color("grey30")),
             "h", mi_dbl(1), "v", mi_dbl(0.5), "angle", mi_dbl(0), NULL);
  }
  for (int i = 0; i < s->n; i++) if (s->why[i]) {
    double size = 0.8 * s->size / 0.9, x0 = r[0] + 0.01 * (r[1] - r[0]);
    fig_mark(f, "text", "reason", FIG_INCHES, 1, "x", mi_dbl(x0), "y", mi_dbl(y[i]), "label", mi_string(fig_ellipsize(f, s->why[i], 0.95 * (r[1] - r[0]), size, 1)), "size", mi_dbl(size), "font", mi_int(1),
             "color", mi_string(fig_color("grey40")), "h", mi_dbl(0), "v", mi_dbl(0.5), "angle", mi_dbl(0), NULL);
  }
}

typedef struct { int n; const double *y; } lines_t;
static void paint_rows (fig_t *f, const void *ctx) {
  const lines_t *s = (const lines_t *) ctx;
  fig_mark(f, "segments", "rows", FIG_DATA, 1, "x", mi_dbl(f->usr[0]), "y", fig_vec(s->y, s->n), "x1", mi_dbl(f->usr[1]), "y1", fig_vec(s->y, s->n), "color", mi_string(fig_color("grey92")), "width", mi_dbl(1), NULL);
}
typedef struct { int n; const double *lo, *hi, *y; } range_t;
static void paint_ranges (fig_t *f, const void *ctx) {
  const range_t *s = (const range_t *) ctx;
  double         h = fmin(0.3, 0.09 / (f->h - f->mai[0] - f->mai[2]) * (f->usr[3] - f->usr[2])), *y0 = pl_doubles(2 * (size_t) s->n), *y1 = y0 + s->n;
  for (int i = 0; i < s->n; i++) { y0[i] = s->y[i] - h; y1[i] = s->y[i] + h; }
  fig_mark(f, "rect", "null", FIG_DATA, 1, "x", fig_vec(s->lo, s->n), "y", fig_vec(y0, s->n), "x1", fig_vec(s->hi, s->n), "y1", fig_vec(y1, s->n), "fill", mi_string(fig_color("grey82")), "width", mi_dbl(1), NULL);
}

static double height_of (const fig_t *f, const char *s, double w, fig_type_t t) {
  return fig_has_text(s) ? fig_lines(fig_wrap(f, s, w, t.size, t.font)) * fig_line(f, t.size) : 0;
}

static mi_node *draw_tests (const mi_node *x, const char *type, const mi_node *args, const mi_node *device) {
  pl_split_t  s;
  fig_dev_t   d;
  fig_args_t  a;
  fig_chart_t c;
  fig_t       f;
  const char *id = pl_text(x, "method");
  if (pl_given(args, "shared_axes")) mi_input_error("shared_axes", NULL, "`shared_axes` is for plots with a panel per level: plot_%s() draws one figure.", type);
  fig_device(device, &d);
  fig_args_read(args, &d, &a);
  pl_split_rows_read(x, args, 50, &s);
  const mi_node *one = NULL, **fit = (const mi_node **) mi_alloc((size_t) s.lv.n_shown + 1, sizeof(mi_node *));
  const char   **all = pl_words(s.lv.n_shown);
  for (int j = 0; j < s.lv.n_shown; j++) { all[j] = s.lv.name[s.lv.shown[j]]; fit[j] = pl_split_fit(x, &s, s.lv.shown[j]); if (!one) one = fit[j]; }
  if (!one) mi_input_error("panels", NULL, "None of these levels could be tested: %s.", mi_name_list(all, s.lv.n_shown));

  // As many rows as fit at a readable size, and one for the columns' names, between the
  // title and the axis. (The text is smaller on a small page.)
  fig_open(&d, 0);
  fig_new(&f, &d, d.width, d.height, d.cex);
  double less = fmax(0.65, fmin(1, fmin(f.w / 5.5, f.h / 4)));
  if (!mi_node_get(args, "cex.main")) a.main.size *= less;
  if (!mi_node_get(args, "cex.lab"))  a.lab.size  *= less;
  if (!mi_node_get(args, "cex.axis")) a.axis.size *= less;
  const char *kind = word_of(mi_node_get(mi_node_attr(one, ".mieco"), "kind")), *adjust = word_of(pl_given(s.info, "p_adjust"));
  int         adjusted = !is(adjust, "none"), logp = is(id, "mirkat");
  const char *main = a.has[FIG_MAIN] ? a.text[FIG_MAIN] : pl_split_title(pl_title(one, kind ? kind : "Permutation test"), &s);
  const char *what = effect_of(id, variable_of(x), adjusted), *xlab = fig_wrap(&f, what ? what : "", 0.9 * f.w, a.lab.size, 1);
  double      rest = 1.1 + height_of(&f, main, 0.75 * f.w, a.main) + height_of(&f, xlab, 0.9 * f.w, a.lab);
  int         n = s.lv.n_shown;
  while (n > 1 && !((f.h - rest) / (n + 1) >= 0.95 * fig_line(&f, 0.55))) n--;

  double      *y = pl_doubles(6 * (size_t) n), *v = y + n, *py = v + n, *lo = py + n, *hi = lo + n, *ry = hi + n, xs[2] = { 0, 0 };
  int         *sig = (int *) mi_alloc(2 * (size_t) n + 1, sizeof(int)), *shape = sig + n, m = 0, r = 0, any_sig = 0, any_ok = 0;
  const char **why = pl_words(n), **count = pl_words(n), **pv = pl_words(n);
  for (int j = 0; j < n; j++) {
    int     l = s.lv.shown[j];
    point_t q = { NAN, NAN, NAN, NAN };
    if (fit[j]) q = point_of(fit[j], id);
    y[j]     = n - j;
    sig[j]   = q.p <= 0.05;
    any_sig |= sig[j];
    any_ok  |= fit[j] != NULL;
    count[j] = s.size ? mi_text("%d", mi_int_of(s.size, (size_t) l)) : "";
    // (Two digits; NA of a test without permutations.)
    const char *t = fit[j] ? fig_p_of(q.p, 2) : "";
    pv[j]    = t[0] == '<' && t[1] == ' ' ? mi_text("<%s", t + 2) : t;
    if (!fit[j]) {
      mi_text_t plain = { NULL, 0, 0 };
      const char *reason = s.reason && s.reason->type == MI_T_STRING && s.reason->v.s[l] ? s.reason->v.s[l] : "NA";
      for (const char *ch = reason; *ch; ch++) if (*ch != '`') mi_text_add(&plain, ch, 1);
      why[j] = mi_text("Not tested: %s", mi_text_end(&plain));
    }
    if (mi_isfinite(q.lo) && mi_isfinite(q.hi)) { lo[r] = q.lo; hi[r] = q.hi; ry[r++] = y[j]; }
    if (!mi_isnan(q.value)) { v[m] = q.value; py[m] = y[j]; shape[m++] = sig[j] ? 16 : 1; }
  }
  fig_limits(xs, v, m);
  fig_limits(xs, lo, r);
  fig_limits(xs, hi, r);
  double five = -log10(0.05);
  if (logp) fig_limits(xs, &five, 1);

  side_t *t = (side_t *) mi_alloc(1, sizeof(side_t));
  memset(t, 0, sizeof(*t));
  t->size    = fig_fit_rows(&f, (f.h - rest) / (n + 1), 0.9);
  t->n       = n;
  t->y       = y;
  t->col[0]  = count;
  t->col[1]  = pv;
  t->head[0] = "n";
  t->head[1] = adjusted ? "adjusted p" : "p";
  t->sig     = sig;
  t->why     = why;
  for (int j = 0; j < 2; j++) t->w[j] = fmax(fig_widest(&f, t->col[j], n, t->size, 1), fig_width(&f, t->head[j], t->size, 1)) + 0.15;

  fig_cats_t cats = { y, all, n, t->size, 1, 1, NULL, 0 };
  fig_chart_new(&c);
  memcpy(c.xlim, xs, sizeof(xs));
  c.ylim[0]  = 0.5;
  c.ylim[1]  = n + 1.1;
  c.exact[1] = 1;
  c.framed   = 1;
  c.ycat     = &cats;
  c.right_room = t->w[0] + t->w[1];
  const char *notes[5] = { any_sig || any_ok ? "Filled: p <= 0.05" : NULL, r ? "grey: 95% of the permutations" : NULL, logp ? "dashed: p = 0.05" : NULL, s.lv.p_note,
                           n < s.lv.of ? mi_text("the first %d of %d levels of %s", n, s.lv.of, s.lv.by ? s.lv.by : "split") : NULL };
  c.text[FIG_MAIN]    = main;
  c.text[FIG_CAPTION] = fig_notes(notes, 5);
  c.text[FIG_XLAB]    = xlab;
  c.text[FIG_YLAB]    = "";
  lines_t lines = { n, y };
  range_t range = { r, lo, hi, ry };
  fig_paint(&c, 0, paint_rows, &lines);
  fig_vline(&c, "guide", 0, fig_color("grey70"), 1, NULL);
  if (logp) fig_vline(&c, "guide", five, fig_color("grey40"), 1, "dashed");
  if (r) fig_paint(&c, 0, paint_ranges, &range);
  if (a.draw_points && m) {
    fig_style_t st = { fig_ints(shape, m), mi_dbl(1.2 * fmin(1, t->size / 0.8)), mi_string("#000000"), NULL, NULL };
    fig_args_t  own = a;
    own.lwd = own.bg = NULL;
    fig_points(&c, &own, v, py, m, st);
    c.item[c.n - 1].under = 0;
  }
  fig_paint(&c, 0, paint_sides, t);
  a.cex = a.pch = a.col = NULL;
  return fig_chart_page(&c, &a, &d);
}


//======================================================
// titan(): the features' change points
//======================================================
static void make_titan (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  static const char *const LABS[] = { "z- (decreasers)", "z+ (increasers)" };
  static const int         DOT[]  = { 16 };
  const mi_node *user = pl_given(k->args, "col"), *grp = pl_column(x, "group"), *lev = grp ? mi_node_attr(grp, "levels") : NULL, *grad = pl_attr(x, "gradient");
  int            D = pl_height(x), nb = pl_attr(x, "n_bootstraps") ? (int) pl_number(x, "n_bootstraps") : 0, all = 0, n;
  double         want = rows_arg(k, "n_features", 60), alpha = pl_attr(x, "alpha") ? pl_number(x, "alpha") : 0.05;
  const char   **cols = user ? pl_colors(user, 2) : pl_words(2);
  if (!user) { cols[0] = "#0072B2"; cols[1] = "#D55E00"; }
  if (!grp || !lev) mi_input_error("x", NULL, "`x` has lost its column `group`, which its plot needs: plot the result as returned.");
  int     *yes = nb > 0 ? pl_flags(x, "indicator", NULL, D) : NULL, *code = (int *) mi_alloc((size_t) D + 1, sizeof(int));
  double  *p = nb > 0 ? NULL : pl_numbers(x, "p_value", NULL, D), *z = pl_numbers(x, "z", NULL, D), *at = pl_numbers(x, "change_point", NULL, D), *neg = pl_doubles((size_t) D);
  double  *q[2] = { nb > 0 ? pl_numbers(x, "q05", NULL, D) : at, nb > 0 ? pl_numbers(x, "q95", NULL, D) : at };
  for (int i = 0; i < D; i++) {
    code[i] = grp->type == MI_T_INTEGER ? mi_int_of(grp, (size_t) i) : MI_NA_INT;
    int in  = yes ? yes[i] == 1 : p[i] <= alpha && code[i] != MI_NA_INT;
    neg[i]  = in ? mi_isnan(z[i]) ? INFINITY : -z[i] : NAN;
    all    += in;
  }
  int *o = pl_order(neg, D);
  n = want < all ? (int) want : all;
  // By group, then along the gradient; the first at the top.
  int *row = (int *) mi_alloc((size_t) n + 1, sizeof(int)), m = 0;
  double *key = pl_doubles((size_t) n);
  for (int i = 0; i < n; i++) key[i] = at[o[i]];
  int *by = pl_order(key, n);
  for (int g = 1; g <= (int) lev->n; g++) for (int i = 0; i < n; i++) if (code[o[by[i]]] == g) row[m++] = o[by[i]];
  for (int i = 0; i < n; i++) if (code[o[by[i]]] == MI_NA_INT) row[m++] = o[by[i]];
  double *y = pl_doubles(4 * (size_t) n), *v = y + n, *lo = v + n, *hi = lo + n;
  const char **name = pl_words(n), **ink = pl_words(n), **feature = pl_strings(x, "feature", NULL, D);
  fig_limits_none(c->xlim);
  for (int j = 0; j < n; j++) {
    int i = row[j];
    y[j]    = n - j;
    v[j]    = at[i];
    lo[j]   = q[0][i];
    hi[j]   = q[1][i];
    name[j] = feature[i];
    ink[j]  = code[i] == MI_NA_INT ? NULL : cols[(code[i] - 1) % 2];
  }
  fig_limits(c->xlim, v, n);
  fig_limits(c->xlim, lo, n);
  fig_limits(c->xlim, hi, n);
  if (!(c->xlim[1] >= c->xlim[0]) && grad && mi_is_numeric(grad)) fig_limits(c->xlim, mi_doubles(grad), (int) grad->n);
  c->ylim[0] = 0.5;
  c->ylim[1] = (n > 1 ? n : 1) + 0.5;
  c->text[FIG_MAIN] = pl_title(x, "Change points (TITAN)");
  c->text[FIG_SUB]  = mi_text("%d of %d features%s", all, D, nb > 0 ? " pure and reliable" : mi_text(" with p <= %s", plain_number(alpha)));
  c->text[FIG_XLAB] = "Change point";
  c->text[FIG_YLAB] = "";
  const char *cap = nb > 0 ? mi_text("Points: observed change points; lines: 5%%-95%% of %d bootstrap change points", nb) : "Observed change points; no bootstrap resamples";
  c->text[FIG_CAPTION] = n < all ? mi_text("%s; the %d with the largest z shown", cap, n) : cap;
  if (!n) {
    fig_add(c, 0, "text", "note", 1, "x", mi_dbl((c->xlim[0] + c->xlim[1]) / 2), "y", mi_dbl(1), "label", mi_string("No features found"), "size", mi_dbl(1), "font", mi_int(1), "color", mi_string(FIG_MUTED),
            "h", mi_dbl(0.5), "v", mi_dbl(MI_NA_REAL), "angle", mi_dbl(0), NULL);
    c->no_ticks[1] = 0;
    return;
  }
  fig_cats_t *t = (fig_cats_t *) mi_alloc(1, sizeof(fig_cats_t)), w = { y, name, n, 0.8, 0, 0, NULL, 0 };
  *t = w;
  c->ycat   = t;
  c->framed = 1;
  pl_legend(c, 1, LABS, 2, cols, NULL);
  c->legend.shape   = DOT;
  c->legend.n_shape = 1;
  if (nb > 0) fig_add(c, 0, "segments", "interval", 1, "x", fig_vec(lo, n), "y", fig_vec(y, n), "x1", fig_vec(hi, n), "y1", fig_vec(y, n), "color", fig_strs(ink, n), "width", mi_dbl(2), NULL);
  fig_add(c, 0, "points", "features", 1, "x", fig_vec(v, n), "y", fig_vec(y, n), "shape", mi_int(16), "size", mi_dbl(1), "color", fig_strs(ink, n), "width", mi_dbl(1), NULL);
}


//======================================================
// coda_lasso(), coda_lasso_pairwise(), elastic_net(): the
// coefficients, and the score that they make (a page
// divided 1 to 1.2)
//======================================================
static const char *three (double v) { return mi_text("%.3f", v); }

typedef struct { int n; const double *v, *y; const char *const *s; } values_t;
static void paint_values (fig_t *f, const void *ctx) {   // Each at its bar's end.
  const values_t *t = (const values_t *) ctx;
  const char    **ink = pl_words(t->n);
  for (int j = 0; j < t->n; j++) ink[j] = f->d->fg;
  for (int side = 0; side < 2; side++) {
    double      *v = pl_doubles(2 * (size_t) t->n), *y = v + t->n;
    const char **s = pl_words(t->n);
    int          m = 0;
    for (int j = 0; j < t->n; j++) if ((t->v[j] > 0) == side) { v[m] = t->v[j]; y[m] = t->y[j]; s[m++] = t->s[j]; }
    if (m) fig_beside_now(f, "values", v, y, s, m, side ? 4 : 2, 0.75, 1, ink, 0);
  }
}

static void bars_sides (fig_t *f, const void *ctx, double mai[4]) {
  const values_t *t = (const values_t *) ctx;
  mai[1] = fmin(fig_widest(f, t->s, t->n, 1, 1) + 0.2, 2.5);
  mai[3] = 0.2;
}

static mi_node *draw_signature (const mi_node *x, const char *type, const mi_node *args, const mi_node *device) {
  static const char *const NAMES[][2] = { { "coda_lasso", "Compositional Lasso" }, { "coda_lasso_pairwise", "Compositional Lasso (pairwise log ratios)" }, { "elastic_net", "Elastic Net" } };
  const mi_node *nf = mi_node_get(args, "n_features"), *fit = pl_need(pl_attr(x, "fitted"), "fitted", 2), *yy = pl_need(pl_attr(x, "y"), "y", 0), *perf = pl_attr(x, "performance");
  const char    *main = NULL, *id = pl_text(x, "method"), *cap = NULL;
  double         want = 30;
  (void) type;
  if (nf && (!mi_one_number(nf, &want) || !(want >= 1))) mi_input_error("n_features", NULL, "`n_features` must be a positive number.");
  for (int j = 0; j < 3; j++) if (is(id, NAMES[j][0])) main = NAMES[j][1];
  if (!main) mi_input_error("x", NULL, "`x` is not a whole coda_lasso() result.");
  fig_dev_t    d;
  fig_args_t   a, none;
  pl_ctx_t     k;
  fig_chart_t  bars, score;
  fig_device(device, &d);
  fig_args_read(args, &d, &a);
  fig_args_read(NULL, &d, &none);
  memset(&k, 0, sizeof(k));
  k.args = args;
  k.a    = &a;
  k.d    = &d;
  int          D = pl_height(x), all = 0, binomial = is(pl_text(x, "family"), "binomial");
  double      *b = pl_numbers(x, "coefficient", NULL, D), *neg = pl_doubles((size_t) D);
  const char **feature = pl_strings(x, "feature", NULL, D);
  for (int i = 0; i < D; i++) { neg[i] = b[i] != 0 && !mi_isnan(b[i]) ? -fabs(b[i]) : NAN; all += b[i] != 0 && !mi_isnan(b[i]); }

  // The selected features' coefficients, the most negative at the bottom.
  int          n = want < all ? (int) want : all, *o = pl_order(neg, D), *by;
  double      *v = pl_doubles(2 * (size_t) n), *w = v + n, lim[2] = { 0, 0 };
  const char **name = pl_words(n), **ink = pl_words(n), **said = pl_words(n);
  if (n < all) cap = mi_text("%d of %d selected features shown", n, all);
  for (int j = 0; j < n; j++) v[j] = b[o[j]];
  by = pl_order(v, n);
  for (int j = 0; j < n; j++) {
    w[j]    = v[by[j]];
    name[j] = feature[o[by[j]]];
    ink[j]  = w[j] > 0 ? FIG_HIGHLIGHT : "#3A5FCD";   // royalblue3
    said[j] = mi_text("%.2f", w[j]);
  }
  fig_limits(lim, w, n);
  double more = 0.15 * (lim[1] - lim[0]);
  pl_bars_t t;
  memset(&t, 0, sizeof(t));
  t.v       = w;
  t.n       = 1;
  t.K       = n;
  t.names   = name;
  t.color   = ink;
  t.n_color = n;
  t.horiz   = t.fitted = t.las = 1;
  fig_chart_new(&bars);
  a.has[FIG_XLAB] = a.has[FIG_YLAB] = 0;
  if (n) {
    pl_bars(&k, &bars, &t);
    bars.xlim[0] = lim[0] - more;
    bars.xlim[1] = lim[1] + more;
    bars.las     = 1;
    bars.text[FIG_XLAB]    = "Coefficient";
    bars.text[FIG_CAPTION] = cap;
    values_t *all_names = (values_t *) mi_alloc(1, sizeof(values_t)), wide = { n, NULL, NULL, name };
    *all_names     = wide;
    bars.sides     = bars_sides;
    bars.sides_ctx = all_names;
    fig_vline(&bars, "guide", 0, fig_color("grey40"), 1, NULL);
    double   *mid = pl_doubles((size_t) n);
    values_t *at  = (values_t *) mi_alloc(1, sizeof(values_t)), q = { n, w, mid, said };
    for (int j = 0; j < n; j++) mid[j] = 0.7 + 1.2 * j;
    *at = q;
    fig_paint(&bars, 0, paint_values, at);
  }
  else {
    bars.no_axes = bars.no_frame = 1;
    fig_add(&bars, 0, "text", "note", 1, "x", mi_dbl(0.5), "y", mi_dbl(0.5), "label", mi_string("No features are selected\nat the chosen lambda."), "size", mi_dbl(1), "font", mi_int(1), "color", mi_string(d.fg),
            "h", mi_dbl(0.5), "v", mi_dbl(MI_NA_REAL), "angle", mi_dbl(0), NULL);
  }
  bars.text[FIG_MAIN] = main;

  // The signature's score by outcome; its fit in the subtitle.
  fig_chart_new(&score);
  int     N = pl_height(fit), m = 0;
  double *link = pl_numbers(fit, "link", NULL, N), *px = pl_doubles(2 * (size_t) N), *py = px + N;
  if (n && binomial) {
    pl_groups_t g;
    int        *code = (int *) mi_alloc((size_t) N + 1, sizeof(int));
    memset(&g, 0, sizeof(g));
    pl_categories(yy, "y", &g);
    for (int i = 0; i < N && i < g.n; i++) if (!mi_isnan(link[i])) { py[m] = link[i]; code[m++] = g.code[i]; }
    int         K = g.n_levels;
    double     *place = pl_doubles((size_t) K);
    const char **lev = pl_words(K);
    pl_boxes_t  box;
    memset(&box, 0, sizeof(box));
    box.border = pl_words(K);
    box.wex    = 0.6;
    for (int j = 0; j < K; j++) { place[j] = j + 1; lev[j] = g.levels[j] ? g.levels[j] : "NA"; box.border[j] = fig_color("grey60"); }
    pl_spread(py, code, m, K, px);
    score.xlim[0]     = 0.5;
    score.xlim[1]     = K + 0.5;
    score.no_ticks[0] = 1;
    fig_limits_none(score.ylim);
    fig_limits(score.ylim, py, m);
    score.text[FIG_MAIN] = "Signature score by class";
    score.text[FIG_XLAB] = "";
    score.text[FIG_YLAB] = "Signature score (log odds)";
    score.text[FIG_SUB]  = mi_text("Apparent AUC %s; cross-validated AUC %s +/- %s, AUPRC %s +/- %s", three(pl_named(perf, "auc")), three(pl_named(perf, "cv_auc")), three(pl_named(perf, "cv_auc_se")),
                                   three(pl_named(perf, "cv_auprc")), three(pl_named(perf, "cv_auprc_se")));
    pl_boxes(&score, 0, py, code, m, K, &box);
    fig_axis_names(&score, 1, place, lev, K, 0, -1, 1);
    fig_dots(&score, "samples", px, py, m, 1, 1, FIG_MUTED, 1);
  }
  else if (n) {
    const double *obs = mi_is_numeric(yy) ? mi_doubles(yy) : NULL;
    if (!obs) (void) pl_need(NULL, "y", 1);
    for (int i = 0; i < N && i < (int) yy->n; i++) if (!mi_isnan(link[i])) { px[m] = link[i]; py[m++] = obs[i]; }
    fig_limits_none(score.xlim);
    fig_limits_none(score.ylim);
    fig_limits(score.xlim, px, m);
    fig_limits(score.ylim, py, m);
    score.text[FIG_MAIN] = "Observed by signature score";
    score.text[FIG_XLAB] = "Signature score";
    score.text[FIG_YLAB] = "Observed y";
    score.text[FIG_SUB]  = mi_text("Apparent R^2 %s; cross-validated MSE %s +/- %s", three(pl_named(perf, "r_squared")), fig_num(pl_named(perf, "cv_mse")), fig_num(pl_named(perf, "cv_mse_se")));
    fig_dots(&score, "samples", px, py, m, 1, 1, FIG_MUTED, 1);
  }
  score.las = 1;

  fig_open(&d, 1);
  fig_t    left, right, page;
  double   part = d.width / 2.2, cell[2][4] = { { 0, 0, part, d.height }, { part, 0, d.width, d.height } };
  mi_node *panel[2];
  fig_new(&left,  &d, part, d.height, 1);
  fig_new(&right, &d, d.width - part, d.height, 1);
  fig_chart_draw(&left, &bars, &a);
  panel[0] = fig_panel(&left, "coefficients", cell[0]);
  if (n) { fig_chart_draw(&right, &score, &none); panel[1] = fig_panel(&right, "score", cell[1]); }
  fig_new(&page, &d, d.width, d.height, 1);
  return fig_figure(&d, main, panel, n ? 2 : 1, &page);
}


const pl_plot_t PLOTS_DOT[] = {
  { "test mrpp permdisp procrustes_test coinertia mirkat", "dotchart", NULL, draw_tests },
  { "ancom",                        "dotchart",  make_ancom,      NULL },
  { "fastancom",                    "dotchart",  make_fastancom,  NULL },
  { "ancombc_global ancombc_trend", "dotchart",  make_posthoc,    NULL },
  { "network_vulnerability",        "dotchart",  make_vulnerable, NULL },
  { "assoc_pairs",                  "dotchart",  make_pairs,      NULL },
  { "mantel_regression",            "dotchart",  make_regression, NULL },
  { "mpd_ses mntd_ses",             "dotchart",  make_ses,        NULL },
  { "simper",                       "dotchart",  NULL,            draw_simper },
  { "titan",                        "forest",    make_titan,      NULL },
  { "coda_lasso coda_lasso_pairwise elastic_net", "signature", NULL, draw_signature },
  { NULL, NULL, NULL, NULL }
};
