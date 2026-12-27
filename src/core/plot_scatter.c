// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The scatters that are neither an ordination's nor a differential abundance
// test's (figure.h, plot.h): features by abundance and occurrence, pairs of
// samples, groups, corrections, and what is fitted to an ordination's axes. Ported
// from mieco's own R code: the plot_mieco_<kind>() named at each.

#include "plot.h"
#include "ord.h"
#include "stats.h"

static double value_or (double v, double dflt) { return mi_isnan(v) ? dflt : v; }

static fig_style_t style (mi_node *shape, double size, mi_node *color) {
  fig_style_t s = { shape, mi_dbl(size), color, NULL, NULL };
  return s;
}

static void lost (int bad, const char *what) {
  if (bad) mi_input_error("x", NULL, "`x` has lost the attributes its plots read (rows taken with `[` drop them): plot the whole %s result.", what);
}

static const char *left_out (const mi_node *x) {   // core_left_out()
  double m = pl_number(x, "n_left_out");
  return mi_isnan(m) || m == 0 ? NULL : mi_text("%s left out", pl_plural((int) m, "sample"));
}

static const char *pct (double p) { return mi_text("%.3g%%", 100 * p); }   // core_pct()

static int *all_named (int n) {
  int *at = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  for (int k = 0; k < n; k++) at[k] = k;
  return at;
}

// The rows of one group of the result, by the argument `group` (else the first),
// and which it is; all of them for a result without groups.
static int group_rows (const mi_node *x, const pl_ctx_t *k, const char *const *lev, int n_lev, int **at, int *which) {
  const mi_node *given = pl_given(k->args, "group");
  int            grouped = pl_column(x, "group") != NULL, n = pl_height(x);
  *which = 0;
  if (given && !grouped) mi_input_error("group", NULL, "`group` is only for a result made with `groups`.");
  if (given) *which = pl_which_arg(given, lev, n_lev, "group", mi_text("`group` must name one group of `x`: %s.", mi_name_list(lev, n_lev)));
  if (grouped) return pl_rows(x, "group", lev[*which], at);
  *at = all_named(n);
  return n;
}

static const char *const *names_of (const mi_node *x) {
  const mi_node *nm = x ? mi_node_attr(x, "names") : NULL;
  return nm && nm->type == MI_T_STRING ? nm->v.s : NULL;
}


//======================================================
// abundance_classes()
//======================================================
static const char *const AC_NAMES[]  = { "AAT", "ART", "MT", "CRT", "CAT", "CRAT", "abundant", "moderate", "rare" };
static const char *const AC_COLORS[] = { "#B2182B", "#2166AC", "#8C8C8C", "#67A9CF", "#EF8A62", "#9970AB", "#B2182B", "#8C8C8C", "#2166AC" };

typedef struct { double thr[2], zero; int both; } pct_ticks_t;

// 100 v% without an exponent, to three digits and no zeros at the end.
static const char *pct_label (double v) {
  v *= 100;
  int   more = v > 0 ? 2 - (int) floor(log10(v) + 1e-12) : 0;
  char *s    = (char *) mi_text("%.*f", more > 0 ? more : 0, v);
  if (strchr(s, '.')) {
    size_t n = strlen(s);
    while (s[n - 1] == '0') s[--n] = '\0';
    if (s[n - 1] == '.') s[--n] = '\0';
  }
  return mi_text("%s%%", s);
}

// ac_pct_ticks(): an axis of log10 relative abundances, labelled in percent: at
// each power of 10 (the thresholds when fewer than two fall within), with a tick
// marked 0 where the zeros are drawn.
static void pct_ticks (const void *ctx, int axis, const double *lim, fig_cats_t *out) {
  const pct_ticks_t *p = (const pct_ticks_t *) ctx;
  if (axis && !p->both) return;
  int     first = (int) ceil(lim[0] - 1e-9), last = (int) floor(lim[1] + 1e-9), n = last - first + 1, m = 0;
  if (n > 1000) n = 1000;
  double *at = pl_doubles((size_t) (n > 2 ? n : 2) + 1);
  double  zero = axis ? NAN : p->zero;
  const char **s = pl_words((n > 2 ? n : 2) + 1);
  if (!mi_isnan(zero)) { at[m] = zero; s[m++] = "0"; }
  for (int k = 0; k < (n >= 2 ? n : 2); k++) {
    double v = n >= 2 ? first + k : log10(p->thr[k]);
    if (!mi_isnan(zero) && !(v > zero + log10(2.5))) continue;
    at[m]  = v;
    s[m++] = pct_label(pow(10, v));
  }
  out->at     = at;
  out->labels = s;
  out->n      = m;
}

static void make_classes (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {

  const mi_node *ns = pl_attr(x, "n_samples");
  double         a = pl_number(x, "abundant"), r = pl_number(x, "rare"), zero = 0;
  int            side = pl_legend_arg(mi_node_get(k->args, "legend"));
  lost(!ns || mi_isnan(a) || mi_isnan(r) || !pl_column(x, "pooled") || !pl_column(x, "min") || !pl_column(x, "max") || !pl_column(x, "mean"), "abundance_classes()");
  const char *const *lev = names_of(ns);
  int               *row, g, all = group_rows(x, k, lev, lev ? (int) ns->n : 0, &row, &g), n = 0, by_class = pl_column(x, "class") != NULL, grouped = pl_column(x, "group") != NULL;
  const char       **cls = pl_strings(x, by_class ? "class" : "pooled", row, all);
  for (int i = 0; i < all; i++) if (cls[i]) { row[n] = row[i]; cls[n++] = cls[i]; }
  if (!n) mi_input_error("x", NULL, "`x` has no features to plot%s.", grouped ? mi_text(" in group %s", mi_name_list(&lev[g], 1)) : "");
  int     absent = all - n, ng = mi_int_of(ns, (size_t) g);
  double *mean = pl_numbers(x, "mean", row, n), *lo = pl_numbers(x, "min", row, n), *hi = pl_numbers(x, "max", row, n), *seen = pl_numbers(x, "n_present", row, n);

  const char *cap[5] = { NULL, grouped ? mi_text("group %s", lev[g]) : NULL, NULL, mi_text("dashed lines: %s and %s", pct(r), pct(a)), NULL };
  if (!k->one) {
    cap[0] = pl_plural(ng, "sample");
    cap[2] = left_out(x);
    if (absent) cap[4] = mi_text("%s not drawn", pl_plural(absent, "absent feature"));
  }
  c->text[FIG_CAPTION] = pl_capital(pl_join(cap, 5));
  c->text[FIG_MAIN]    = pl_title(x, "Abundance Classes");
  c->las    = 1;
  c->framed = 1;

  // The legend: of the classes that there are (in any panel), in their order.
  int          from = by_class ? 0 : 6, to = by_class ? 6 : 9, m = 0, n_keys;
  const char **own = pl_words(9), **labs = pl_words(9), **cols = pl_words(9);
  for (int j = from; j < to; j++) if (pl_find(cls, n, AC_NAMES[j]) >= 0) own[m++] = AC_NAMES[j];
  if (side) {
    const char *const *keys = pl_keys(k, own, m, &n_keys);
    m = 0;
    for (int j = from; j < to; j++) if (pl_find(keys, n_keys, AC_NAMES[j]) >= 0) {
      int count = 0;
      for (int i = 0; i < n; i++) count += strcmp(cls[i], AC_NAMES[j]) == 0;
      labs[m] = by_class ? AC_NAMES[j] : pl_capital(AC_NAMES[j]);
      if (!k->one) labs[m] = mi_text("%s (%d)", labs[m], count);
      cols[m++] = AC_COLORS[j];
    }
    static const int DOT[] = { 16 };
    pl_legend(c, side, labs, m, cols, NULL);
    c->legend.shape   = DOT;
    c->legend.n_shape = 1;
  }

  const char  **color = pl_words(n);
  double       *v = pl_doubles(2 * (size_t) n), *w = v + n, thr[2] = { log10(r), log10(a) };
  pct_ticks_t  *ticks = (pct_ticks_t *) mi_alloc(1, sizeof(pct_ticks_t));
  for (int i = 0; i < n; i++) color[i] = fig_fade(fig_color(AC_COLORS[pl_find(AC_NAMES, 9, cls[i])]), 0.75);
  ticks->thr[0] = r;
  ticks->thr[1] = a;
  ticks->zero   = NAN;
  ticks->both   = strcmp(k->type, "scatter") == 0;
  c->cats       = pct_ticks;
  c->cats_ctx   = ticks;

  if (!ticks->both) {
    for (int i = 0; i < n; i++) { v[i] = log10(mean[i]); w[i] = seen[i] / ng; }
    fig_limits_none(c->xlim);
    fig_limits(c->xlim, v, n);
    fig_limits(c->xlim, thr, 2);
    c->text[FIG_XLAB] = "Mean relative abundance";
    c->text[FIG_YLAB] = "Occurrence (share of samples)";
    fig_points(c, k->a, v, w, n, style(mi_int(16), 1, fig_strs(color, n)));
    for (int j = 0; j < 2; j++) fig_vline(c, "threshold", thr[j], FIG_MUTED, 1, "dashed");
    return;
  }

  // Zeros (the smallest value is often 0) sit at a floor below the smallest
  // positive value, marked 0.
  double least = r;
  for (int i = 0; i < n; i++) { if (lo[i] > 0) least = fmin(least, lo[i]); else if (lo[i] == 0) zero = 1; least = fmin(least, hi[i]); }
  double floor_at = pl_least(k, least / 4), top = fmax(r, a);
  for (int i = 0; i < n; i++) { v[i] = log10(lo[i] > 0 ? lo[i] : floor_at); w[i] = log10(hi[i]); top = fmax(top, fmax(lo[i], hi[i])); }
  c->xlim[0] = log10(fmin(floor_at, fmin(least, a)));
  c->xlim[1] = log10(top);
  c->ylim[0] = c->ylim[1] = thr[0];
  fig_limits(c->ylim, w, n);
  c->ylim[1] = c->xlim[1];
  if (zero || k->one) ticks->zero = log10(floor_at);
  c->text[FIG_XLAB] = "Smallest relative abundance";
  c->text[FIG_YLAB] = "Largest relative abundance";
  fig_points(c, k->a, v, w, n, style(mi_int(16), 1, fig_strs(color, n)));
  for (int j = 0; j < 2; j++) fig_hline(c, "threshold", thr[j], FIG_MUTED, 1, "dashed");
  for (int j = 0; j < 2; j++) fig_vline(c, "threshold", thr[j], FIG_MUTED, 1, "dashed");
  fig_abline(c, "guide", 0, 1, fig_color("grey80"), 1, NULL);
}


//======================================================
// neutral_model(), and the core over its fit
//======================================================
#define N_GRID 400
typedef struct { double x[N_GRID], y[N_GRID], lo[N_GRID], hi[N_GRID]; } curve_t;

// neutral_curve() and neutral_wilson(), at 400 abundances from `from` to 1.
static curve_t *neutral_curve (double from, double N, double m, double n, double conf_level) {
  curve_t *v = (curve_t *) mi_alloc(1, sizeof(curve_t));
  double   lo = log10(from), z = mi_qnorm(1 - (1 - conf_level) / 2, 0, 1, 1, 0), z2 = z * z, by = (0 - lo) / (N_GRID - 1);
  for (int k = 0; k < N_GRID; k++) {
    double p = v->x[k] = pow(10, k == N_GRID - 1 ? 0 : lo + k * by), q = v->y[k] = mi_pbeta(1 / N, N * m * p, N * m * (1 - p), 0, 0);
    for (int up = 0; up < 2; up++) {
      double at = q * n, x = up ? n - at : at;
      double w  = x * x / (n * (x + z2 / 2 + z * sqrt(fmax(0, x * (n - x) / n) + z2 / 4)));
      if (up) v->hi[k] = 1 - w; else v->lo[k] = w;
    }
  }
  return v;
}

static void draw_band (fig_chart_t *c, const curve_t *v, const char *fill) {
  fig_band(c, "band", v->x, v->lo, v->hi, N_GRID, fig_color(fill));
  fig_line_of(c, "band", v->x, v->lo, N_GRID, fig_color("grey40"), 1, "dashed");
  fig_line_of(c, "band", v->x, v->hi, N_GRID, fig_color("grey40"), 1, "dashed");
}

// The value of a fit's attribute for its group `g` (from 0).
static double of_group (const mi_node *x, const char *name, int g) {
  const mi_node *a = pl_attr(x, name);
  const double  *v = a ? mi_doubles(a) : NULL;
  return v && a->n ? v[(size_t) g < a->n ? (size_t) g : 0] : NAN;
}

// neutral_plot_one()
static void neutral_chart (const mi_node *x, pl_ctx_t *k, fig_chart_t *c, int g) {

  static const char *const SIDES[] = { "above", "neutral", "below" }, *const LABS[] = { "Above", "Neutral", "Below" };
  const mi_node     *m  = pl_attr(x, "m");
  const char *const *lev = pl_column(x, "group") ? names_of(m) : NULL;
  int               *row = NULL, n = pl_height(x), side = pl_legend_arg(mi_node_get(k->args, "legend")), binomial = strcmp(k->type, "binomial") == 0;
  if (lev) n = pl_rows(x, "group", lev[g], &row);
  double      *p = pl_numbers(x, "mean_abundance", row, n), *seen = pl_numbers(x, "occurrence", row, n), least = INFINITY, N = of_group(x, "n_individuals", g), rate = of_group(x, "m", g);
  const char **part = pl_strings(x, "partition", row, n), **color = pl_words(n), **labs = pl_words(5), **cols = pl_words(5), **dash = pl_words(5);
  for (int i = 0; i < n; i++) least = fmin(least, p[i]);
  curve_t     *v = neutral_curve(least / 10, N, rate, of_group(x, "n_samples", g), pl_number(x, "conf_level"));

  const char **two = fig_palette(2);
  int         *shape = (int *) mi_alloc(5, sizeof(int)), count[3] = { 0, 0, 0 };
  cols[0] = two[0]; cols[1] = FIG_MUTED; cols[2] = two[1]; cols[3] = "#000000"; cols[4] = FIG_HIGHLIGHT;
  for (int i = 0; i < n; i++) for (int j = 0; j < 3; j++) if (part[i] && strcmp(part[i], SIDES[j]) == 0) { count[j]++; color[i] = cols[j]; }
  for (int j = 0; j < 5; j++) {
    labs[j]  = j > 2 ? j == 3 ? "Neutral model" : "Binomial model" : k->one ? LABS[j] : mi_text("%s (%d)", LABS[j], count[j]);
    shape[j] = j < 3 ? 16 : MI_NA_INT;
    dash[j]  = j < 3 ? NULL : j == 3 ? "solid" : "dotted";
  }
  pl_legend(c, side, labs, 4 + binomial, cols, NULL);
  c->legend.shape   = shape;
  c->legend.n_shape = 5;
  c->legend.dash    = dash;
  c->legend.width   = 2;

  c->text[FIG_MAIN] = lev ? mi_text("Neutral Community Model: %s", lev[g]) : "Neutral Community Model";
  c->text[FIG_SUB]  = k->one ? mi_text("m = %s, R2 = %s", pl_num(rate, 3), pl_num(of_group(x, "r_squared", g), 3))
    : mi_text("m = %s, Nm = %s, R2 = %s", pl_num(rate, 3), pl_num(of_group(x, "nm", g), 3), pl_num(of_group(x, "r_squared", g), 3));
  c->text[FIG_XLAB] = "Mean relative abundance";
  c->text[FIG_YLAB] = "Occurrence frequency";
  c->log[0]  = 1;
  c->las     = 1;
  c->xlim[0] = v->x[0];
  c->xlim[1] = 1;
  draw_band(c, v, "grey90");
  mi_node *pch = fig_shapes(k->a->pch);
  const mi_node *cex = k->a->cex;
  fig_add(c, 0, "points", "features", 1, "x", fig_vec(p, n), "y", fig_vec(seen, n), "shape", pch ? pch : mi_int(16),
          "size", cex && mi_is_numeric(cex) ? fig_dbls(mi_doubles(cex), (int) cex->n) : mi_dbl(1), "color", fig_strs(color, n), "width", mi_dbl(1), NULL);
  fig_line_of(c, "curve", v->x, v->y, N_GRID, "#000000", 2, NULL);
  if (binomial) {
    double *b = pl_doubles(N_GRID);
    for (int j = 0; j < N_GRID; j++) b[j] = -expm1(N * log1p(-v->x[j]));
    fig_line_of(c, "binomial", v->x, b, N_GRID, FIG_HIGHLIGHT, 2, "dotted");
  }
}

// The groups that the argument `group` names, or all that have rows: how many.
static int neutral_groups (const mi_node *x, const mi_node *args, int **out) {
  const mi_node     *m = pl_attr(x, "m"), *given = pl_given(args, "group");
  const char *const *lev = pl_column(x, "group") ? names_of(m) : NULL;
  if (!m || !pl_attr(x, "n_individuals"))
    mi_input_error("x", NULL, "`x` has lost the attributes of its fit (rows taken with `[` drop them): plot the whole neutral_model() result.");
  int  n_lev = lev ? (int) m->n : 1, n = 0, *at = (int *) mi_alloc((size_t) n_lev + (given ? given->n : 0) + 1, sizeof(int)), *rows;
  if (given && !lev) mi_input_error("group", NULL, "`group` is only for a result made with `groups`.");
  if (given) {
    const char **s   = mi_labels(given);
    const char  *msg = mi_text("`group` must name groups of `x`: %s.", mi_name_list(lev, n_lev));
    int          num = mi_is_numeric(given) && !mi_node_inherits(given, "factor");
    if (!given->n) mi_input_error("group", NULL, "%s", msg);
    for (size_t j = 0; j < given->n; j++) {
      double v = num ? mi_doubles(given)[j] : 0;
      at[n] = num ? (v == floor(v) && v >= 1 && v <= n_lev ? (int) v - 1 : -1) : pl_find(lev, n_lev, s[j]);
      if (at[n++] < 0) mi_input_error("group", NULL, "%s", msg);
    }
  }
  else for (int g = 0; g < n_lev; g++) if (!lev || pl_rows(x, "group", lev[g], &rows)) at[n++] = g;
  if (!n || !pl_height(x)) mi_input_error("x", NULL, "`x` has no rows to plot.");
  *out = at;
  return n;
}

static void make_neutral (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  int *at;
  if (k->covariate) {   // The group that every panel shows (pl_split_group()).
    const mi_node *m = pl_attr(x, "m");
    neutral_chart(x, k, c, pl_find(names_of(m), (int) m->n, k->covariate));
    return;
  }
  (void) pl_legend_arg(mi_node_get(k->args, "legend"));
  (void) neutral_groups(x, k->args, &at);
  neutral_chart(x, k, c, at[0]);
}

// split_args_mieco_neutral_model(): each panel shows one group: the same, and none
// for a level that lacks it.
const char *pl_split_group (const mi_node *x, const pl_split_t *s, const mi_node *args, const char **skip) {
  const mi_node *g = pl_given(args, "group");
  mi_names_t     all = { NULL, 0, 0 };
  int            most = 0;
  (void) x;
  for (int l = 0; l < s->n; l++) {
    const mi_node *fit = pl_split_own(s, l), *m = fit && pl_column(fit, "group") ? pl_attr(fit, "m") : NULL;
    if (!m) continue;
    if ((int) m->n > most) most = (int) m->n;
    for (size_t j = 0; j < m->n; j++) mi_names_add(&all, names_of(m)[j]);
  }
  if (!all.n) return NULL;   // (A `group` is the plot's own error.)
  if (!g) {
    if (most < 2) return NULL;
    mi_input_error("group", NULL, "Each panel shows one group: choose it in `group`, one of %s.", mi_name_list(all.s, all.n));
  }
  double      v;
  const char *one = g->n != 1 ? NULL : mi_one_number(g, &v) ? (v >= 1 && v <= all.n && v == floor(v) ? all.s[(int) v - 1] : NULL) : mi_labels(g)[0];
  if (pl_find(all.s, all.n, one) < 0) mi_input_error("group", NULL, "Each panel shows one group: `group` must be one of %s.", mi_name_list(all.s, all.n));
  int          any = 0;
  const char **shown = pl_words(s->n);
  for (int l = 0; l < s->n; l++) {
    const mi_node *fit = pl_split_own(s, l), *m = fit && pl_column(fit, "group") ? pl_attr(fit, "m") : NULL;
    int            has = m && pl_find(names_of(m), (int) m->n, one) >= 0;
    skip[l] = fit && !has ? mi_text("Not drawn: it has no samples of the group '%s'.", one) : NULL;
    any    |= has && s->shown[l];
  }
  if (!any) {
    for (int j = 0; j < s->lv.n_shown; j++) shown[j] = s->lv.name[s->lv.shown[j]];
    mi_input_error("group", NULL, "None of these levels has the group '%s': %s.", one, mi_name_list(shown, s->lv.n_shown));
  }
  return one;
}

// Several groups: a plot for each, on a page divided into them.
static mi_node *draw_neutral (const mi_node *x, const char *type, const mi_node *args, const mi_node *device) {
  static const double NONE[4] = { 0, 0, 0, 0 };
  int                 *at, n;
  if (pl_attr(x, "split") || (n = neutral_groups(x, args, &at)) == 1) return pl_figure(x, "neutral_model", type, args, device, make_neutral);
  fig_dev_t    d;
  fig_args_t   a;
  pl_ctx_t     k;
  fig_grid_t   g;
  fig_device(device, &d);
  fig_args_read(args, &d, &a);
  memset(&k, 0, sizeof(k));
  k.args = args;
  k.a    = &a;
  k.d    = &d;
  k.type = type;
  fig_chart_t *c = (fig_chart_t *) mi_alloc((size_t) n, sizeof(fig_chart_t));
  for (int j = 0; j < n; j++) { fig_chart_new(&c[j]); neutral_chart(x, &k, &c[j], at[j]); }
  int nr, nc;
  fig_grid_shape(n, &nc, &nr);
  fig_open(&d, 1);
  fig_grid(&g, &d, nr, nc, NONE, NULL);
  mi_node **panel = (mi_node **) mi_alloc((size_t) n, sizeof(mi_node *));
  for (int j = 0; j < n; j++) {
    fig_t  f;
    double cell[4];
    fig_grid_cell(&g, j, &f, cell);
    fig_chart_draw(&f, &c[j], &a);
    panel[j] = fig_panel(&f, names_of(pl_attr(x, "m"))[at[j]], cell);
    memcpy(g.d.mai, f.grown, sizeof(f.grown));   // (Room for a title is kept for the next.)
  }
  return fig_figure(&g.d, "Neutral Community Model", panel, n, &g.page);
}

// co_plot_occurrence(): core_occupancy()'s features, the core in colour, or by how
// they lie to a neutral model's curve.
static void make_occupancy (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {

  const mi_node *ns = pl_attr(x, "n_samples"), *fit = pl_given(k->args, "neutral");
  int            side = pl_legend_arg(mi_node_get(k->args, "legend"));
  lost(!pl_attr(x, "curve") || !ns || !pl_column(x, "occupancy") || !pl_column(x, "mean_abundance") || !pl_column(x, "core"), "core_occupancy()");
  int           all = pl_height(x), n = 0, n_core = 0, *row = all_named(all), *core = pl_flags(x, "core", NULL, all), sum = 0, groups = 0;
  double       *mean = pl_numbers(x, "mean_abundance", NULL, all);
  for (int i = 0; i < all; i++) { n_core += core[i] == 1; if (mean[i] > 0) row[n++] = i; }
  for (size_t j = 0; j < ns->n; j++) { sum += mi_int_of(ns, j); groups += mi_int_of(ns, j) > 0; }
  if (!n) mi_input_error("x", NULL, "`x` has no features to plot."); // # nocov: empty tables are refused
  if (fit) {
    if (!pl_is(fit, "neutral_model") || !pl_attr(fit, "m")) mi_input_error("neutral", NULL, "`neutral` must be a neutral_model() result.");
    if (pl_column(fit, "group")) mi_input_error("neutral", NULL, "`neutral` must be a neutral_model() result made without `groups`.");
  }
  double      *p = pl_numbers(x, "mean_abundance", row, n), *y = pl_numbers(x, "occupancy", row, n);
  const char **feature = pl_strings(x, "feature", row, n), **ff = fit ? pl_strings(fit, "feature", NULL, pl_height(fit)) : NULL, **part = fit ? pl_strings(fit, "partition", NULL, pl_height(fit)) : NULL;
  int         *is_core = pl_flags(x, "core", row, n), *where = NULL, *cls = (int *) mi_alloc((size_t) n + 1, sizeof(int));

  // The classes: the core's by side of the curve, or as one; and the others.
  static const char *const SIDES[] = { "above", "neutral", "below" }, *const LABS[] = { "Core, above", "Core, neutral", "Core, below", "Core, not fitted", "Other", "Core" };
  const char **two = fig_palette(2), *cols[6] = { two[0], fig_color("grey25"), two[1], "#000000", fig_color("grey60"), FIG_HIGHLIGHT };
  int          count[6] = { 0, 0, 0, 0, 0, 0 };
  if (fit) (void) mi_match_names(feature, n, ff, pl_height(fit), &where);
  for (int i = 0; i < n; i++) {
    cls[i] = is_core[i] != 1 ? 4 : !fit ? 5 : 3;
    if (fit && is_core[i] == 1 && where[i] >= 0 && part[where[i]]) cls[i] = pl_find(SIDES, 3, part[where[i]]);
    count[cls[i]]++;
  }
  static const int ORDER[] = { 5, 0, 1, 2, 3, 4 };
  const char     **labs = pl_words(7), **col = pl_words(7), **dash = pl_words(7);
  int             *shape = (int *) mi_alloc(7, sizeof(int)), m = 0;
  for (int j = 0; j < 6; j++) if (count[ORDER[j]]) {
    labs[m]    = k->one ? LABS[ORDER[j]] : mi_text("%s (%d)", LABS[ORDER[j]], count[ORDER[j]]);
    col[m]     = cols[ORDER[j]];
    dash[m]    = NULL;
    shape[m++] = ORDER[j] == 4 ? 1 : 16;
  }
  if (fit) { labs[m] = "Neutral model"; col[m] = "#000000"; dash[m] = "solid"; shape[m++] = MI_NA_INT; }
  pl_legend(c, side, labs, m, col, NULL);
  c->legend.shape   = shape;
  c->legend.n_shape = m;
  if (fit) { c->legend.dash = dash; c->legend.width = 2; }

  const char *rule = pl_text(x, "rule"), *cap[3] = { pl_ranked_by(x, k), NULL, NULL };
  if (n < all && !k->one) cap[1] = mi_text("%s not drawn", pl_plural(all - n, "absent feature"));
  if (fit) cap[2] = mi_text("neutral model: m = %s, band at %s", pl_num(pl_number(fit, "m"), 3), pct(pl_number(fit, "conf_level")));
  c->text[FIG_MAIN]    = pl_title(x, "Abundance-Occupancy Core");
  c->text[FIG_SUB]     = mi_text("Core: %s (%s)", pl_plural(n_core, "feature"), rule && strcmp(rule, "elbow") == 0 ? "elbow" : mi_text("last %s increase", pct(pl_number(x, "increase") - 1)));
  c->text[FIG_CAPTION] = pl_capital(pl_join(cap, 3));
  c->text[FIG_XLAB]    = "Mean relative abundance";
  c->text[FIG_YLAB]    = "Occupancy (share of samples)";
  c->log[0] = 1;
  c->las    = 1;
  fig_limits_none(c->xlim);
  fig_limits(c->xlim, p, n);
  curve_t *v = NULL;
  if (fit) {
    double  least = c->xlim[0], *q = pl_numbers(fit, "mean_abundance", NULL, pl_height(fit));
    for (int i = 0; i < pl_height(fit); i++) least = fmin(least, q[i]);
    v = neutral_curve(least / 10, pl_number(fit, "n_individuals"), pl_number(fit, "m"), pl_number(fit, "n_samples"), pl_number(fit, "conf_level"));
    c->xlim[0] = v->x[0];
    c->xlim[1] = 1;
    draw_band(c, v, "grey92");
    fig_line_of(c, "curve", v->x, v->y, N_GRID, "#000000", 2, NULL);
  }
  // The core on top.
  double      *o = pl_doubles(2 * (size_t) n);
  const char **color = pl_words(n);
  int         *pch = (int *) mi_alloc((size_t) n + 1, sizeof(int)), j = 0;
  for (int top = 0; top < 2; top++) for (int i = 0; i < n; i++) if ((cls[i] != 4) == top) {
    o[j]     = p[i];
    o[n + j] = y[i];
    color[j] = cols[cls[i]];
    pch[j++] = top ? 16 : 1;
  }
  const mi_node *cex = k->a->cex;
  fig_add(c, 0, "points", "features", 1, "x", fig_vec(o, n), "y", fig_vec(o + n, n), "shape", fig_ints(pch, n),
          "size", cex && mi_is_numeric(cex) ? fig_dbls(mi_doubles(cex), (int) cex->n) : mi_dbl(1), "color", fig_strs(color, n), "width", mi_dbl(1), NULL);
  (void) sum; (void) groups;
}

const char *pl_ranked_by (const mi_node *x, const pl_ctx_t *k) {   // co_rank_text()
  const mi_node *ns = pl_attr(x, "n_samples");
  int            sum = 0, groups = 0, index = pl_column(x, "index") != NULL;
  for (size_t j = 0; ns && j < ns->n; j++) { int v = mi_int_of(ns, j); if (v != MI_NA_INT) { sum += v; groups += v > 0; } }
  // (A panel's number of samples isn't the other panels'.)
  if (k->one) return index ? "ranked by index over groups" : "ranked by occupancy";
  return index ? mi_text("ranked by index over %d groups of %d samples", groups, sum) : mi_text("ranked by occupancy in %d samples", sum);
}


//======================================================
// niche_breadth(), niche_breadth_test()
//======================================================
static const char *const NICHE[][2] = { { "levins", "Levins' B" }, { "levins_std", "Standardized Levins' B (B_A)" }, { "shannon", "Shannon breadth (H)" },
                                        { "hurlbert", "Hurlbert's B'" }, { "feinsinger", "Feinsinger's PS" }, { "occurrence", "Occurrence" } };
static const char *niche_name (const char *id) {
  for (int k = 0; k < 6; k++) if (id && strcmp(NICHE[k][0], id) == 0) return NICHE[k][1];
  return id;
}
static const char *niche_xlab (const mi_node *x) {   // niche_abundance_label()
  const char *norm = pl_text(x, "norm");
  if (norm && strcmp(norm, "percent") == 0) return "Mean relative abundance";
  return norm && strcmp(norm, "none") == 0 ? "Mean abundance" : mi_text("Mean abundance (%s)", norm ? norm : "");
}

// The features with a value and an abundance, on a logarithmic axis.
static int niche_points (const mi_node *x, const char *of, double K, int **row, double **px, double **py) {
  int     all = pl_height(x), n = 0;
  double *v = pl_numbers(x, of, NULL, all), *t = pl_numbers(x, "total", NULL, all);
  *row = all_named(all);
  *px  = pl_doubles(2 * (size_t) all);
  *py  = *px + all;
  for (int i = 0; i < all; i++) if (!mi_isnan(v[i]) && t[i] > 0) { (*row)[n] = i; (*px)[n] = t[i] / K; (*py)[n++] = v[i]; }
  if (!n) mi_input_error("x", NULL, "`x` has no features to plot.");
  return n;
}

static void make_breadth (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  const mi_node *given = pl_given(k->args, "index");
  double         K = pl_number(x, "n_states"), *px, *py;
  const char   **have = pl_words(6), *index = NULL;
  int            m = 0, *row;
  const mi_node *names = mi_node_attr(x, "names");
  for (size_t j = 0; j < x->n; j++) for (int i = 0; i < 6; i++) if (strcmp(names->v.s[j], NICHE[i][0]) == 0) have[m++] = NICHE[i][0];
  if (mi_isnan(K) || !m) mi_input_error("x", NULL, "`x` has lost its attributes (rows taken with `[` drop them): plot the whole niche_breadth() result.");
  if (given) {
    index = given->type == MI_T_STRING && given->n == 1 ? given->v.s[0] : NULL;
    if (pl_find(have, m, index) < 0) mi_input_error("index", NULL, "`index` must be one of the columns %s.", mi_name_list(have, m));
  }
  for (int j = 0; j < m && !index; j++) if (strcmp(have[j], "occurrence") != 0) index = have[j];
  if (!index) index = "occurrence";
  int n = niche_points(x, index, K, &row, &px, &py);
  fig_limits_none(c->xlim);
  fig_limits_none(c->ylim);
  fig_limits(c->xlim, px, n);
  fig_limits(c->ylim, py, n);
  c->log[0] = 1;
  c->las    = 1;
  c->text[FIG_MAIN] = "Niche Breadth";
  c->text[FIG_XLAB] = niche_xlab(x);
  c->text[FIG_YLAB] = niche_name(index);
  fig_points(c, k->a, px, py, n, style(mi_int(16), 1, mi_string(fig_fade("#000000", 0.6))));
}

static void make_niche_test (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  static const char *const CLASS[] = { "specialist", "neutral", "generalist" }, *const LABS[] = { "Specialist", "Neutral", "Generalist" };
  static const int         DOT[]   = { 16 };
  double         K = pl_number(x, "n_states"), *px, *py;
  const char    *ix = pl_text(x, "index");
  int            side = pl_legend_arg(mi_node_get(k->args, "legend")), occurrence = strcmp(k->type, "occurrence") == 0, *row, count[3] = { 0, 0, 0 };
  if (mi_isnan(K) || !ix) mi_input_error("x", NULL, "`x` has lost its attributes (rows taken with `[` drop them): plot the whole niche_breadth_test() result.");
  int          n = niche_points(x, "obs", K, &row, &px, &py);
  const char **cl = pl_strings(x, "class", row, n), **color = pl_words(n), **two = fig_palette(2), **cols = pl_words(3), **labs = pl_words(3);
  cols[0] = two[1];
  cols[1] = FIG_MUTED;
  cols[2] = two[0];
  if (occurrence) { double *o = pl_numbers(x, "occurrence", row, n); for (int i = 0; i < n; i++) py[i] = o[i] / K; }
  for (int i = 0; i < n; i++) {
    int j = pl_find(CLASS, 3, cl[i]);
    color[i] = j < 0 ? fig_color("grey80") : cols[j];
    if (j >= 0) count[j]++;
  }
  for (int j = 0; j < 3; j++) labs[j] = mi_text("%s (%d)", LABS[j], count[j]);
  pl_legend(c, side, labs, 3, cols, NULL);
  c->legend.shape   = DOT;
  c->legend.n_shape = 1;
  // The index (unless the y axis names it) and the null model.
  const char *cap = mi_text("%s null model, %d draws", pl_text(x, "null_model"), (int) pl_number(x, "n_draws"));
  c->text[FIG_CAPTION] = pl_capital(occurrence ? mi_text("%s; %s", niche_name(ix), cap) : cap);
  c->text[FIG_MAIN]    = "Generalists and Specialists";
  c->text[FIG_XLAB]    = niche_xlab(x);
  c->text[FIG_YLAB]    = occurrence ? "Occurrence (share of states)" : niche_name(ix);
  fig_limits_none(c->xlim);
  fig_limits_none(c->ylim);
  fig_limits(c->xlim, px, n);
  fig_limits(c->ylim, py, n);
  c->log[0] = 1;
  c->las    = 1;
  fig_points(c, k->a, px, py, n, style(mi_int(16), 1, fig_strs(color, n)));
}


//======================================================
// distance_decay()
//======================================================
typedef struct { const char **group, **stat; int n, one; } decay_t;

// decay_sub(): each fit's statistics, after its group's name. Where they don't fit
// one line, and in a panel, a line for each of up to four groups, whose names are cut
// short to keep it one.
static const char *decay_sub (fig_t *f, const fig_args_t *a, const void *ctx) {
  const decay_t *d = (const decay_t *) ctx;
  if (!d->group) return d->stat[0];
  // (The panels' shared margin, or before it is known, a wide one.)
  double      left = d->one ? f->facet && f->facet->mai ? f->facet->mai[1] : 1 : f->d->mai[1];
  double      wide = fmax(fmax(f->w - left - 0.08, 0.6 * f->w), 0.1);
  const char *all  = "";
  for (int k = 0; k < d->n; k++) all = mi_text("%s%s%s: %s", all, k ? "; " : "", d->group[k], d->stat[k]);
  if (d->n > 4 || (!d->one && fig_width(f, all, a->sub.size, a->sub.font) <= wide)) return all;
  all = "";
  for (int k = 0; k < d->n; k++) {
    // (The figure's caption says that they are slopes.)
    const char *s = d->one && strncmp(d->stat[k], "slope ", 6) == 0 ? d->stat[k] + 6 : d->stat[k];
    const char *g = fig_ellipsize(f, d->group[k], wide - fig_width(f, mi_text(": %s", s), a->sub.size, a->sub.font), a->sub.size, a->sub.font);
    all = mi_text("%s%s%s: %s", all, k ? "\n" : "", g, s);
  }
  return all;
}

// decay_density(): more than 50,000 pairs as a grid of grey cells, darker where
// there are more of them.
#define N_CELLS 100
static void decay_density (fig_chart_t *c, const double *x, const double *y, int n, int lgx) {
  double bx[N_CELLS + 1], by[N_CELLS + 1], lim[2][2];
  for (int j = 0; j < 2; j++) fig_limits_none(lim[j]);
  double *xs = pl_doubles((size_t) n);
  for (int i = 0; i < n; i++) xs[i] = lgx ? log10(x[i]) : x[i];
  fig_limits(lim[0], xs, n);
  fig_limits(lim[1], y, n);
  for (int j = 0; j < 2; j++) {
    double *b = j ? by : bx, lo = lim[j][0], hi = lim[j][1];
    if (lo == hi) { lo -= 0.5; hi += 0.5; }
    for (int k = 0; k <= N_CELLS; k++) b[k] = k == N_CELLS ? hi : lo + k * ((hi - lo) / N_CELLS);
  }
  int *count = (int *) mi_alloc(N_CELLS * N_CELLS, sizeof(int)), most = 0, m = 0;
  memset(count, 0, N_CELLS * N_CELLS * sizeof(int));
  for (int i = 0; i < n; i++) {
    int cx = mi_find_interval(xs[i], bx, N_CELLS + 1, 0, 1, 1), cy = mi_find_interval(y[i], by, N_CELLS + 1, 0, 1, 1);
    int at = (cy - 1) * N_CELLS + cx - 1;
    if (++count[at] > most) most = count[at];
  }
  for (int k = 0; k < N_CELLS * N_CELLS; k++) m += count[k] > 0;
  double      *v = pl_doubles(4 * (size_t) m);
  const char **fill = pl_words(m);
  for (int k = 0, j = 0; k < N_CELLS * N_CELLS; k++) if (count[k]) {
    int gx = k % N_CELLS, gy = k / N_CELLS, grey = (int) ((0.85 - 0.75 * (log1p(count[k]) / log1p(most))) * 255 + 0.5);
    v[j]         = lgx ? pow(10, bx[gx]) : bx[gx];
    v[m + j]     = by[gy];
    v[2 * m + j] = lgx ? pow(10, bx[gx + 1]) : bx[gx + 1];
    v[3 * m + j] = by[gy + 1];
    fill[j++]    = mi_text("#%02X%02X%02X", grey, grey, grey);
  }
  fig_add(c, 0, "rect", "density", 1, "x", fig_vec(v, m), "y", fig_vec(v + m, m), "x1", fig_vec(v + 2 * m, m), "y1", fig_vec(v + 3 * m, m), "fill", fig_strs(fill, m),
          "width", mi_dbl(1), NULL);
}

static void make_decay (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {

  int            points = pl_flag_arg(k->args, "points", 1), side = pl_legend_arg(mi_node_get(k->args, "legend")), K = pl_height(x), n = 0, n_keys = 1;
  const mi_node *pr = pl_attr(x, "pairs"), *lev = pr ? pl_given(pr, "levels") : NULL, *grp = pr ? pl_given(pr, "group") : NULL;
  if (!pr || pr->type != MI_T_LIST || !pl_column(x, "slope") || !pl_column(x, "intercept")) mi_input_error("x", NULL, "`x` must be a distance_decay() result.");
  const char  *mdl = pl_text(x, "model"), **group = lev ? pl_strings(x, "group", NULL, K) : NULL;
  int          sim = pl_true(x, "similarity"), lgx = pl_true(x, "log_space");
  double      *slope = pl_numbers(x, "slope", NULL, K), *icept = pl_numbers(x, "intercept", NULL, K), *p = pl_numbers(x, pl_column(x, "p_adjusted") ? "p_adjusted" : "p_value", NULL, K);
  const double *xv = mi_doubles(pl_need(mi_node_get(pr, "distance"), "pairs", 1)), *yv = mi_doubles(pl_need(mi_node_get(pr, "value"), "pairs", 1));
  size_t        all = mi_node_get(pr, "distance")->n;
  if (mi_node_get(pr, "value")->n < all || (grp && grp->n < all) || !mdl) mi_input_error("x", NULL, "`x` must be a distance_decay() result.");

  // The groups' colours: in panels, one for each group of any panel.
  const char *const *keys = lev ? pl_keys(k, group, K, &n_keys) : NULL;
  const mi_node     *user = pl_given(k->args, "col");
  const char       **kcol = lev || user ? pl_colors(user, n_keys) : pl_words(1), **col = pl_words(K);
  if (!lev && !user) kcol[0] = "#000000";
  for (int g = 0; g < K; g++) col[g] = lev ? kcol[pl_find(keys, n_keys, group[g])] : kcol[0];

  double      *v = pl_doubles(2 * all), *w = v + all;
  const char **color = (const char **) mi_alloc(all + 1, sizeof(char *)), **faded = pl_words(K);
  int         *of = (int *) mi_alloc(all + 1, sizeof(int));
  for (int g = 0; g < K; g++) faded[g] = fig_fade(col[g], 0.35);
  for (size_t i = 0; i < all; i++) {
    if (!mi_isfinite(xv[i]) || !mi_isfinite(yv[i]) || (lgx && xv[i] <= 0)) continue;
    of[n]    = grp ? mi_int_of(grp, i) - 1 : 0;
    v[n]     = xv[i];
    w[n]     = yv[i];
    color[n] = of[n] >= 0 && of[n] < K ? faded[of[n]] : NULL;
    n++;
  }
  if (!n) mi_input_error("x", NULL, "`x` has no pairs to plot.");
  int many = n > 50000;

  decay_t *d = (decay_t *) mi_alloc(1, sizeof(decay_t));
  int      low = 0;
  d->group = group;
  d->stat  = pl_words(K);
  d->n     = K;
  d->one   = k->one;
  for (int g = 0; g < K; g++) {
    d->stat[g] = mi_isnan(slope[g]) ? "slope NA" : mi_text("slope %.3g", slope[g]);
    if (!mi_isnan(p[g])) c->shows_p = 1;
    if (!mi_isnan(p[g]) && !mi_isnan(slope[g])) d->stat[g] = mi_text("%s, p = %s", d->stat[g], p[g] < DBL_EPSILON ? "<2e-16" : mi_format_to(p[g], 2));
    low += p[g] <= 0.05;
  }
  if (K > 4 && k->one) c->text[FIG_SUB] = mi_text("%d of %d slopes with p <= 0.05", low, K);
  else { c->sub = decay_sub; c->sub_ctx = d; }

  const char *s = sim ? "S" : "D", *fit = pl_text(x, "fit"), *u = pl_text(x, "units"), *eq, *cap;
  double      n_perm = pl_number(x, "n_perm");
  eq  = strcmp(mdl, "linear") == 0 ? mi_text("%s = a + b %s", s, lgx ? "log10(x)" : "x") : strcmp(mdl, "exponential") == 0 ? mi_text("ln %s = a + b x", s) : mi_text("ln %s = a + b ln(x)", s);
  cap = mi_text("Model: %s (%s), %s", eq, fit && strcmp(fit, "glm") == 0 ? "Gaussian GLM, log link" : "least squares", sim ? "S = 1 - d (similarity)" : "D = d (dissimilarity)");
  if (n_perm > 0) cap = mi_text("%s; p-values from %d permutations", cap, (int) n_perm);
  if (!k->one) cap = mi_text("%s; %s pairs of samples", cap, pl_thousands(n));
  if (many) cap = mi_text("%s, drawn as their density", cap);
  if (k->one && lev && K <= 4) cap = mi_text("%s; over each panel: each group's slope", cap);
  c->text[FIG_CAPTION] = cap;
  c->text[FIG_MAIN]    = pl_title(x, "Distance decay");
  c->text[FIG_XLAB]    = u || lgx ? mi_text("Distance (%s%s%s)", u ? u : "", u && lgx ? ", " : "", lgx ? "log scale" : "") : "Distance";
  c->text[FIG_YLAB]    = sim ? "Similarity (1 - d)" : "Dissimilarity";
  c->log[0] = lgx;
  fig_limits_none(c->xlim);
  fig_limits_none(c->ylim);
  fig_limits(c->xlim, v, n);
  fig_limits(c->ylim, w, n);
  if (lev) {
    static const char *const LINE[] = { "solid" };
    const char             **dash = pl_words(n_keys);
    for (int j = 0; j < n_keys; j++) dash[j] = LINE[0];
    pl_legend(c, side, keys, n_keys, kcol, NULL);
    c->legend.dash  = dash;
    c->legend.width = 2;
  }
  fig_args_t a = *k->a;
  a.col = NULL;
  if (points && !many) fig_points(c, &a, v, w, n, style(mi_int(16), 1, fig_strs(color, n)));
  if (points && many) decay_density(c, v, w, n, lgx);

  // The fitted curves, over each group's range of distances.
  for (int g = 0; g < K; g++) {
    if (mi_isnan(slope[g])) continue;
    double r[2], line[2][200];
    fig_limits_none(r);
    for (int i = 0; i < n; i++) if (of[i] == g) fig_limits(r, v + i, 1);
    if (lgx) { r[0] = log10(r[0]); r[1] = log10(r[1]); }
    for (int j = 0; j < 200; j++) {
      double q = j == 199 ? r[1] : r[0] + j * ((r[1] - r[0]) / 199), t = lgx ? pow(10, q) : q;
      line[0][j] = t;
      line[1][j] = strcmp(mdl, "linear") == 0 ? icept[g] + slope[g] * (lgx ? log10(t) : t) : strcmp(mdl, "exponential") == 0 ? exp(icept[g] + slope[g] * t) : exp(icept[g]) * pow(t, slope[g]);
    }
    fig_line_of(c, "fit", line[0], line[1], 200, col[g], 2, NULL);
  }
}


//======================================================
// beta_partition()
//======================================================
static const char *const PARTS[][6] = {
  { "sorensen", "Sorensen Dissimilarity", "Turnover", "Nestedness", "turnover", "nestedness" }, { "jaccard", "Jaccard Dissimilarity", "Turnover", "Nestedness", "turnover", "nestedness" },
  { "bray", "Bray-Curtis Dissimilarity", "Balanced variation", "Abundance gradient", "balanced", "gradient" }, { "ruzicka", "Ruzicka Dissimilarity", "Balanced variation", "Abundance gradient", "balanced", "gradient" } };

const char *const *pl_partition (const char *index) {
  for (int j = 0; j < 4; j++) if (index && strcmp(PARTS[j][0], index) == 0) return PARTS[j];
  return NULL;
}

static void make_partition (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {

  const char *index = pl_text(x, "index");
  int         fam = -1, side = pl_legend_arg(mi_node_get(k->args, "legend"));
  for (int j = 0; j < 4; j++) if (index && strcmp(PARTS[j][0], index) == 0) fam = j;
  if (fam < 0 || x->type != MI_T_LIST || x->n < 3) mi_input_error("index", NULL, "`index` must be one of \"sorensen\", \"jaccard\", \"bray\" or \"ruzicka\".");
  const double  *tu = mi_doubles(x->v.list[0]), *ne = mi_doubles(x->v.list[1]);
  const mi_node *tot = x->v.list[2], *lab = pl_attr(tot, "Labels"), *user = pl_given(k->args, "col"), *groups = pl_given(k->args, "groups"), *ord = pl_attr(tot, "order");
  size_t         all = x->v.list[0]->n, n_ok = 0;
  int            n = (int) pl_number(tot, "Size"), grouped = 0;
  pl_groups_t    g;
  memset(&g, 0, sizeof(g));

  // Each sample's group: of an x that `clust` put in another order, by the input's.
  if (k->groups) { g = *k->groups; grouped = 1; }
  else if (groups) {
    const char  **labels = lab ? mi_labels(lab) : NULL, **input = labels;
    int          *back = NULL;
    if (ord && mi_is_numeric(ord) && (int) ord->n == n) {
      int  ok = 1;
      char *had = (char *) mi_alloc((size_t) n + 1, 1);
      memset(had, 0, (size_t) n + 1);
      back = (int *) mi_alloc((size_t) n + 1, sizeof(int));
      for (int i = 0; i < n; i++) { int v = mi_int_of(ord, (size_t) i); if (v < 1 || v > n || had[v - 1]) ok = 0; else { had[v - 1] = 1; back[i] = v - 1; } }
      if (!ok) back = NULL;
      if (back && labels) {
        int numbers = 1;
        for (int i = 0; i < n; i++) numbers &= strcmp(labels[i], mi_text("%d", back[i] + 1)) == 0;
        input = numbers ? NULL : pl_words(n);
        for (int i = 0; i < n && input; i++) input[back[i]] = labels[i];
      }
    }
    mi_formula_err_t err = { 0 };
    if (pl_groups(NULL, input, n, groups, pl_given(k->args, "data"), &g, &err)) mi_formula_raise(&err);
    pl_as_categories(&g);
    if (back) {
      int *code = (int *) mi_alloc((size_t) n + 1, sizeof(int));
      for (int i = 0; i < n; i++) code[i] = g.code[back[i]];
      g.code = code;
    }
    grouped = 1;
  }

  const char **col = grouped ? pl_colors(user, g.n_levels) : NULL, *one = user ? pl_colors(user, 1)[0] : FIG_MUTED;
  double      *v = pl_doubles(2 * all), *w = v + all, lim = 1;
  const char **color = (const char **) mi_alloc(all + 1, sizeof(char *));
  size_t       at = 0;
  for (int j = 0; j < n; j++) for (int i = j + 1; i < n && at < all; i++, at++) {
    if (!mi_isfinite(tu[at]) || !mi_isfinite(ne[at])) continue;
    v[n_ok]       = tu[at];
    w[n_ok]       = ne[at];
    color[n_ok++] = !grouped ? one : g.code[i] == g.code[j] && g.levels[g.code[i]] ? col[g.code[i]] : FIG_MUTED;
    lim = fmax(lim, fmax(tu[at], ne[at]));
  }
  c->xlim[1] = c->ylim[1] = lim;
  c->asp               = 1;
  c->text[FIG_MAIN]    = mi_text("Partition of %s", PARTS[fam][1]);
  c->text[FIG_XLAB]    = PARTS[fam][2];
  c->text[FIG_YLAB]    = PARTS[fam][3];
  c->text[FIG_CAPTION] = k->one ? "Each point: a pair of samples; dashed: equal totals"
    : mi_text("%d pairs of samples%s", (int) n_ok, n_ok < all ? mi_text(" (%d undefined left out)", (int) (all - n_ok)) : "");
  if (grouped) {
    static const int DOT[] = { 19 };
    const char     **labs = pl_words(g.n_levels + 1), **cols = pl_words(g.n_levels + 1);
    for (int j = 0; j < g.n_levels; j++) { labs[j] = g.levels[j] ? g.levels[j] : "NA"; cols[j] = col[j]; }
    labs[g.n_levels] = "Between groups";
    cols[g.n_levels] = FIG_MUTED;
    pl_legend(c, side, labs, g.n_levels + 1, cols, NULL);
    c->legend.shape   = DOT;
    c->legend.n_shape = 1;
  }
  fig_args_t a = *k->a;
  a.col = NULL;
  fig_points(c, &a, v, w, (int) n_ok, style(mi_int(19), 1, fig_strs(color, (int) n_ok)));
  static const double T[] = { 0.25, 0.5, 0.75, 1 }, NIL[] = { 0, 0, 0, 0 };
  fig_add(c, 0, "segments", "totals", 1, "x", fig_vec(NIL, 1), "y", fig_vec(T, 4), "x1", fig_vec(T, 4), "y1", fig_vec(NIL, 1), "color", mi_string(fig_color("grey70")),
          "width", mi_dbl(1), "dash", mi_string("dashed"), NULL);
}


//======================================================
// assoc_cohesion(), assoc_network()'s roles
//======================================================
static void make_cohesion (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {

  int            n = pl_height(x), side = pl_legend_arg(mi_node_get(k->args, "legend")), m = 0, *row = all_named(n);
  const mi_node *groups = pl_given(k->args, "groups"), *data = pl_given(k->args, "data"), *conn = pl_attr(x, "connectedness");
  double        *a = pl_numbers(x, "positive", NULL, n), *b = pl_numbers(x, "negative", NULL, n);
  const char   **sample = pl_strings(x, "sample", NULL, n), **pal = NULL, **color = pl_words(n), **name = pl_words(n);
  pl_groups_t    g;
  memset(&g, 0, sizeof(g));
  if (k->groups) g = *k->groups;
  else if (groups) {
    if (!data) {
      if ((int) groups->n != n) mi_input_error("groups", NULL, "`groups` must have one value per sample.");
      pl_categories(groups, "groups", &g);
      if (g.n_levels && !g.levels[g.n_levels - 1]) g.n_levels--;   // (A missing one has no colour.)
    }
    else {
      mi_formula_err_t err = { 0 };
      if (pl_groups(NULL, sample, n, groups, data, &g, &err)) mi_formula_raise(&err);
      pl_as_categories(&g);
    }
  }
  if (g.code) {
    static const int DOT[] = { 19 };
    const char     **labs = pl_words(g.n_levels);
    pal = fig_palette(g.n_levels);
    for (int j = 0; j < g.n_levels; j++) labs[j] = g.levels[j] ? g.levels[j] : "NA";
    pl_legend(c, side, labs, g.n_levels, pal, NULL);
    c->legend.shape   = DOT;
    c->legend.n_shape = 1;
  }
  for (int i = 0; i < n; i++) if (!mi_isnan(a[i])) {
    color[m] = !g.code ? FIG_HIGHLIGHT : g.code[i] < g.n_levels ? pal[g.code[i]] : NULL;
    name[m]  = sample[i];
    row[m++] = i;
  }
  double *v = pl_numbers(x, "positive", row, m), *w = pl_numbers(x, "negative", row, m);
  fig_limits_none(c->xlim);
  fig_limits_none(c->ylim);
  fig_limits(c->xlim, v, m);
  fig_limits(c->ylim, w, m);
  (void) b;
  c->text[FIG_MAIN]    = pl_title(x, "Cohesion");
  c->text[FIG_XLAB]    = "Positive cohesion";
  c->text[FIG_YLAB]    = "Negative cohesion";
  c->text[FIG_CAPTION] = conn && !k->one ? mi_text("%d features", pl_height(conn)) : NULL;
  fig_points(c, k->a, v, w, m, style(mi_int(19), 1, fig_strs(color, m)));
  if (pl_flag(pl_given(k->args, "labels")) == 1) fig_beside_halo(c, "labels", v, w, name, m, 3, 0.75, "#000000");
}

// The quadrants' names, in the corners.
static void paint_quadrants (fig_t *f, const void *ctx) {
  static const char *const NAMES[] = { "Peripherals", "Connectors", "Module hubs", "Network hubs" };
  const double *u = f->usr;
  double        dx = 0.01 * (u[1] - u[0]), dy = 0.04 * (u[3] - u[2]);
  (void) ctx;
  for (int q = 0; q < 4; q++)
    fig_mark(f, "text", "quadrant", FIG_DATA, 1, "x", mi_dbl(q % 2 ? u[1] - dx : u[0] + dx), "y", mi_dbl(q > 1 ? u[3] - dy : u[2] + dy), "label", mi_string(NAMES[q]),
             "size", mi_dbl(0.8), "font", mi_int(1), "color", mi_string(fig_color("grey40")), "h", mi_dbl(q % 2), "v", mi_dbl(0.5), "angle", mi_dbl(0), NULL);
}

static const char *spaced (const char *s) {
  char *t = (char *) mi_text("%s", s);
  for (char *p = t; *p; p++) if (*p == '_') *p = ' ';
  return t;
}

static void make_roles (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {   // network_plot_roles()

  const mi_node *nodes = mi_node_get(x, "nodes"), *cut = pl_attr(x, "role_cutoffs"), *role = nodes ? pl_column(nodes, "role") : NULL, *lev = role ? mi_node_attr(role, "levels") : NULL;
  int            side = pl_legend_arg(mi_node_get(k->args, "legend")), labels = pl_flag(mi_node_get(k->args, "labels")), n = nodes ? pl_height(nodes) : 0, m = 0, h = 0, any = 0;
  double        *z = nodes ? pl_numbers(nodes, "within_module", NULL, n) : NULL;
  for (int i = 0; z && i < n; i++) any |= !mi_isnan(z[i]);
  if (!cut || !lev || !any) mi_input_error(NULL, NULL, "The network has no Zi-Pi roles: make it with assoc_network() and `clusters = \"greedy\"`.");
  const double *cv = mi_doubles(cut);
  double       *p = pl_numbers(nodes, "participation", NULL, n), *v = pl_doubles(4 * (size_t) n), *w = v + n, *hx = w + n, *hy = hx + n;
  const char  **feature = pl_strings(nodes, "feature", NULL, n), **pal = pl_words(4), **fill = pl_words(n), **labs = pl_words((int) lev->n), **name = pl_words(n), **line = pl_words((int) lev->n), *sub = "";
  int          *count = (int *) mi_alloc(lev->n + 1, sizeof(int));
  memset(count, 0, (lev->n + 1) * sizeof(int));
  pal[0] = FIG_MUTED;
  for (int j = 0; j < 3; j++) pal[j + 1] = fig_palette(3)[j];
  c->ylim[0] = c->ylim[1] = 0;
  fig_limits(c->ylim, cv, 1);
  for (int i = 0; i < n; i++) {
    int r = role->v.i[i];
    if (r == MI_NA_INT) continue;
    count[r - 1]++;
    fill[m] = pal[(r - 1) % 4];
    v[m]    = p[i];
    w[m]    = z[i];
    fig_limits(c->ylim, w + m++, 1);
    if (strcmp(lev->v.s[r - 1], "peripheral") != 0) { hx[h] = p[i]; hy[h] = z[i]; name[h++] = feature[i]; }
  }
  c->ylim[0] -= 0.3;
  c->ylim[1] += 0.3;
  for (size_t j = 0; j < lev->n; j++) {
    labs[j] = spaced(lev->v.s[j]);
    line[j] = fig_color("grey30");
    sub     = mi_text("%s%s%d %s", sub, j ? ", " : "", count[j], labs[j]);
  }
  static const int DOT[] = { 21 };
  if (m) {
    pl_legend(c, side, labs, (int) lev->n, line, NULL);
    c->legend.shape   = DOT;
    c->legend.n_shape = 1;
    c->legend.fill    = pal;
  }
  c->text[FIG_MAIN] = mi_text("%s (Zi-Pi roles)", pl_title(x, "Association Network"));
  c->text[FIG_SUB]  = sub;
  c->text[FIG_XLAB] = "Among-module connectivity (Pi)";
  c->text[FIG_YLAB] = "Within-module connectivity (Zi)";
  fig_style_t s = { mi_int(21), NULL, mi_string(fig_color("grey30")), fig_strs(fill, m), NULL };
  fig_points(c, k->a, v, w, m, s);
  fig_hline(c, "cutoff", cv[0], fig_color("grey40"), 1, "dashed");
  fig_vline(c, "cutoff", cv[1], fig_color("grey40"), 1, "dashed");
  fig_paint(c, 0, paint_quadrants, NULL);
  if (labels != 0) fig_beside_halo(c, "labels", hx, hy, name, h, 3, 0.75, "#000000");
}


//======================================================
// assembly_processes(), decontam(), random_forest()
//======================================================
static void make_assembly (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  static const char *const NAMES[]  = { "homogeneous selection", "heterogeneous selection", "homogenizing dispersal", "dispersal limitation", "undominated" };
  static const char *const COLORS[] = { "#2166AC", "#B2182B", "#67A9CF", "#EF8A62", "#B3B3B3" };
  static const int         DOT[]    = { 19 };
  int n = pl_height(x);
  if (!pl_column(x, "beta_nti") || !pl_column(x, "rc_bray") || !pl_column(x, "process") || !n) mi_input_error("x", NULL, "`x` has no pairs to plot.");
  const mi_node *pr = pl_column(x, "process"), *t[2] = { pl_attr(x, "nti_threshold"), pl_attr(x, "rc_threshold") };
  double        *v = pl_numbers(x, "rc_bray", NULL, n), *w = pl_numbers(x, "beta_nti", NULL, n);
  const char   **color = pl_words(n);
  for (int i = 0; i < n; i++) { int j = mi_int_of(pr, (size_t) i); color[i] = j >= 1 && j <= 5 ? COLORS[j - 1] : FIG_MUTED; }
  c->xlim[0] = -1;
  fig_limits_none(c->ylim);
  fig_limits(c->ylim, w, n);
  c->las            = 1;
  c->text[FIG_MAIN] = pl_title(x, "Community Assembly Processes");
  c->text[FIG_XLAB] = FIG_MARKUP "RC_{bray}";
  c->text[FIG_YLAB] = FIG_MARKUP "\xCE\xB2NTI";
  pl_legend(c, 1, NAMES, 5, COLORS, NULL);
  c->legend.shape   = DOT;
  c->legend.n_shape = 1;
  fig_points(c, k->a, v, w, n, style(mi_int(19), 1, fig_strs(color, n)));
  for (int j = 0; j < 2; j++) if (t[j] && mi_is_numeric(t[j])) for (int s = -1; s <= 1; s += 2)
    (j ? fig_vline : fig_hline)(c, "threshold", s * mi_doubles(t[j])[0], FIG_MUTED, 1, "dashed");
}

static void make_decontam (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {   // decontam_plot_prevalence()
  static const char *const COLORS[] = { FIG_HIGHLIGHT, FIG_MUTED };
  static const int         DOT[]    = { 16 };
  int            not = pl_is(x, "decontam_not"), n = pl_height(x), any = 0, side = pl_legend_arg(mi_node_get(k->args, "legend"));
  double         n_neg = pl_number(x, "n_neg"), n_pos = pl_number(x, "n_pos"), *w = pl_numbers(x, "prev_neg", NULL, n), *v = pl_numbers(x, "prev_pos", NULL, n);
  const char    *test = pl_text(x, "test"), **color = pl_words(n), **labs = pl_words(2);
  int           *call = pl_flags(x, not ? "not_contaminant" : "contaminant", NULL, n);
  for (int i = 0; w && i < n; i++) any |= !mi_isnan(w[i]);
  if (!any || !(n_neg > 0) || !(n_pos > 0))
    mi_input_error(NULL, NULL, "The prevalence plot needs negative controls and true samples: run decontam() with `neg`.");
  for (int i = 0; i < n; i++) { v[i] /= n_pos; w[i] /= n_neg; color[i] = call[i] < 0 ? NULL : COLORS[!call[i]]; }
  labs[0] = not ? "Not a contaminant" : "Contaminant";
  labs[1] = not ? "Contaminant" : "Not a contaminant";
  c->las            = 1;
  c->text[FIG_MAIN] = pl_title(x, mi_text("Prevalence in controls and samples (%s, %s)", not ? "decontam_not" : "decontam", test ? test : "prevalence"));
  c->text[FIG_XLAB] = mi_text("Prevalence in true samples (of %d)", (int) n_pos);
  c->text[FIG_YLAB] = mi_text("Prevalence in negative controls (of %d)", (int) n_neg);
  pl_legend(c, side, labs, 2, COLORS, NULL);
  c->legend.shape   = DOT;
  c->legend.n_shape = 1;
  fig_points(c, k->a, v, w, n, style(mi_int(16), 1, fig_strs(color, n)));
  fig_abline(c, "guide", 0, 1, fig_color("grey60"), 1, "dashed");
}

static void make_predictions (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {   // rf_plot_predictions()
  const char    *type = pl_text(x, "type");
  int            cv = pl_number(x, "n_folds") >= 2;
  if (type && strcmp(type, "classification") == 0)
    mi_input_error("type", NULL, "plot_scatter() is for regression forests; use plot_heatmap() or plot_roc().");
  const mi_node *pr = mi_node_get(x, "predictions"), *perf = mi_node_get(x, "performance");
  int            n = pl_height(pr);
  double        *v = pl_numbers(pr, "observed", NULL, n), *w = pl_numbers(pr, cv ? "predicted" : "oob_predicted", NULL, n);
  // The title says how the predictions were made.
  c->text[FIG_SUB]  = cv ? mi_text("R^2 = %s, MSE = %s", pl_num(pl_named(perf, "r_squared"), 3), pl_num(pl_named(perf, "mse"), 3)) : mi_text("R^2 = %s", pl_num(pl_named(perf, "oob_r_squared"), 3));
  c->text[FIG_MAIN] = mi_text("Random Forest Predictions (%s)", cv ? "cross-validated" : "out of bag");
  c->text[FIG_XLAB] = "Observed";
  c->text[FIG_YLAB] = "Predicted";
  fig_limits_none(c->xlim);
  fig_limits(c->xlim, v, n);
  fig_limits(c->xlim, w, n);
  memcpy(c->ylim, c->xlim, sizeof(c->ylim));
  fig_args_t a = *k->a;
  a.col = NULL;   // (`col` is the heat map's.)
  fig_points(c, &a, v, w, n, style(mi_int(19), 1, mi_string(FIG_HIGHLIGHT)));
  fig_abline(c, "guide", 0, 1, FIG_MUTED, 1, "dashed");
}


//======================================================
// batch_correct()
//======================================================
static const char *const BATCH[][3] = { { "mmuphin", "MMUPHin Batch Correction", "relative abundance" }, { "combat", "ComBat", "value" }, { "combat_seq", "ComBat-seq", "count" },
                                        { "conqur", "ConQuR", "count" }, { "percentile_norm", "Percentile Normalization", "percentile" } };

static void make_batch (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {

  const mi_node *eff = pl_attr(x, "batch_effects"), *ov = pl_attr(x, "overall_means"), *user = pl_given(k->args, "col");
  const char    *method = pl_text(x, "method"), *main = "Batch Correction", *what = "value";
  int            side;
  pl_matrix_t    m0, m1;
  static const int DOT[] = { 16 };
  if (!ov || !pl_matrix(pl_attr(x, "batch_means"), &m0) || !pl_matrix(pl_attr(x, "batch_means_adjusted"), &m1))
    mi_input_error("x", NULL, "`x` has lost the attributes of its correction (parts taken with `[` drop them): plot the whole result.");
  side = pl_legend_arg(mi_node_get(k->args, "legend"));
  for (int j = 0; j < 5; j++) if (method && strcmp(BATCH[j][0], method) == 0) { main = BATCH[j][1]; what = BATCH[j][2]; }
  c->text[FIG_MAIN] = pl_title(x, main);
  c->las = 1;
  fig_args_t a = *k->a;
  a.col = NULL;

  if (strcmp(k->type, "shrinkage") == 0) {
    if (!eff) mi_input_error(NULL, NULL, "This correction estimates no batch effects (ConQuR matches quantiles), so there is nothing to shrink: use type = \"means\".");
    const mi_node *batch = pl_need(pl_column(eff, "batch"), "batch_effects", 0), *lev = mi_node_attr(batch, "levels");
    int            all = pl_height(eff), n = 0, same = 1, n_lev = (int) pl_need(lev, "batch_effects", 0)->n;
    double        *v = pl_numbers(eff, "gamma_hat", NULL, all), *w = pl_numbers(eff, "gamma_star", NULL, all);
    const char   **col = pl_colors(user, n_lev), **color = pl_words(all);
    fig_limits_none(c->xlim);
    for (int i = 0; i < all; i++) if (!mi_isnan(v[i]) && !mi_isnan(w[i])) {
      same    &= v[i] == w[i];
      color[n] = batch->v.i[i] == MI_NA_INT ? NULL : col[batch->v.i[i] - 1];
      v[n]     = v[i];
      w[n++]   = w[i];
    }
    fig_limits(c->xlim, v, n);
    fig_limits(c->xlim, w, n);
    if (!(c->xlim[1] >= c->xlim[0])) { c->xlim[0] = -1; c->xlim[1] = 1; }
    memcpy(c->ylim, c->xlim, sizeof(c->ylim));
    c->text[FIG_CAPTION] = pl_true(x, "mean_only") ? "Locations only (mean_only)" : n && same ? "Not shrunk (shrink = FALSE)" : NULL;
    c->text[FIG_XLAB]    = "Batch location effect (gamma hat)";
    c->text[FIG_YLAB]    = "Shrunken (gamma star)";
    pl_legend(c, side, lev->v.s, n_lev, col, "Batch");
    c->legend.shape   = DOT;
    c->legend.n_shape = 1;
    fig_points(c, &a, v, w, n, style(mi_int(16), 1, fig_strs(color, n)));
    fig_abline(c, "guide", 0, 1, FIG_MUTED, 1, "dashed");
    return;
  }

  const char **col = user ? pl_colors(user, 2) : pl_words(2), **labs = pl_words(2);
  if (!user) { col[0] = "#000000"; col[1] = FIG_HIGHLIGHT; }
  labs[0] = "Original";
  labs[1] = "Adjusted";
  int           logx = a.log && strchr(a.log, 'x'), logy = a.log && strchr(a.log, 'y'), D = (int) ov->n, B = m0.p, n = 0, m = 0;
  const double *o = mi_doubles(ov);
  double        most = 0;
  for (int i = 0; i < D; i++) if (mi_isfinite(o[i])) most = fmax(most, fabs(o[i]));
  // MMUPHin draws the adjusted means 1% of the largest overall mean to the right, so
  // that the two sets don't overlap.
  double      *v = pl_doubles(2 * (size_t) D * B * 2 + 1), *w = v + 2 * (size_t) D * B, *s = pl_doubles(3 * 2 * (size_t) D + 1), *lo = s + 2 * D, *hi = lo + 2 * D;
  const char **color = pl_words(2 * D * B), **lines = pl_words(2 * D);
  #define AT(j, i) ((j) ? (logx ? o[i] * 1.02 : o[i] + 0.01 * most) : o[i])
  #define DRAWN(x, y) (mi_isfinite(x) && mi_isfinite(y) && (!logx || (x) > 0) && (!logy || (y) > 0))
  for (int j = 0; j < 2; j++) for (int b = 0; b < B; b++) for (int i = 0; i < D; i++) {
    double px = AT(j, i), py = (j ? m1 : m0).x[i + (size_t) b * D];
    if (DRAWN(px, py)) { v[n] = px; w[n] = py; color[n++] = col[j]; }
  }
  for (int i = 0; i < D; i++) for (int j = 0; j < 2; j++) {
    int    q = 0;
    double r[2] = { INFINITY, -INFINITY }, px = AT(j, i);
    for (int b = 0; b < B; b++) { double py = (j ? m1 : m0).x[i + (size_t) b * D]; if (DRAWN(px, py)) { q++; fig_limits(r, &py, 1); } }
    if (q > 1) { s[m] = px; lo[m] = r[0]; hi[m] = r[1]; lines[m++] = col[j]; }
  }
  #undef AT
  #undef DRAWN
  fig_limits_none(c->xlim);
  fig_limits_none(c->ylim);
  fig_limits(c->xlim, v, n);
  fig_limits(c->ylim, w, n);
  c->text[FIG_CAPTION] = method && strcmp(method, "percentile_norm") == 0 ? "Original: percentiles against the controls of every batch pooled; adjusted: against the batch's own" : NULL;
  c->text[FIG_XLAB]    = mi_text("Overall mean %s", what);
  c->text[FIG_YLAB]    = mi_text("Batch mean %s", what);
  pl_legend(c, side, labs, 2, col, NULL);
  c->legend.shape   = DOT;
  c->legend.n_shape = 1;
  fig_abline(c, "guide", 0, 1, FIG_MUTED, 1, "dashed");
  if (m) fig_add(c, 0, "segments", "spread", 1, "x", fig_vec(s, m), "y", fig_vec(lo, m), "x1", fig_vec(s, m), "y1", fig_vec(hi, m), "color", fig_strs(lines, m), "width", mi_dbl(1), NULL);
  mi_node       *pch = fig_shapes(a.pch);
  const mi_node *cex = a.cex;
  fig_add(c, 0, "points", "samples", 1, "x", fig_vec(v, n), "y", fig_vec(w, n), "shape", pch ? pch : mi_int(16),
          "size", cex && mi_is_numeric(cex) ? fig_dbls(mi_doubles(cex), (int) cex->n) : mi_dbl(0.7), "color", fig_strs(color, n), "width", mi_dbl(1), NULL);
}


//======================================================
// core_features(): each sample's share of core features
//======================================================
// core_plot_abundance(). `cab`: each group's values.
static void core_strips (const mi_node *x, pl_ctx_t *k, fig_chart_t *c, const mi_node *const *cab, const char *const *lev, int n_lev) {
  int                n = 0, m = 0, n_all = n_lev, *place = all_named(n_lev);
  const char *const *all = lev;
  for (int g = 0; g < n_lev; g++) n += cab[g] ? (int) cab[g]->n : 0;
  if (lev && k->one) {   // In panels, a place for the groups of every panel.
    all = pl_places(k, lev, n_lev, &n_all);
    for (int g = 0; g < n_lev; g++) place[g] = pl_find(all, n_all, lev[g]);
  }
  double      *v = pl_doubles(2 * (size_t) n), *w = v + n, top = 0.01, *at = pl_doubles((size_t) n_all);
  const char **pal = fig_palette(n_all), **color = pl_words(n);
  for (int g = 0; g < n_lev; g++) for (size_t i = 0; cab[g] && i < cab[g]->n; i++) {
    double y = mi_doubles(cab[g])[i];
    if (mi_isnan(y)) continue;
    v[m]     = place[g] + 1;
    w[m]     = y;
    color[m] = pal[place[g]];
    top      = fmax(top, w[m++]);
  }
  for (int g = 0; g < n_all; g++) at[g] = g + 1;
  c->xlim[0] = 0.5;
  c->xlim[1] = n_all + 0.5;
  c->ylim[1] = top;
  c->las     = 1;
  c->text[FIG_MAIN]    = pl_title(x, "Core features");
  c->text[FIG_CAPTION] = left_out(x);
  c->text[FIG_XLAB]    = "";
  c->text[FIG_YLAB]    = "Core abundance (share of each sample)";
  fig_points(c, k->a, v, w, m, style(mi_int(16), 1, fig_strs(color, m)));
  if (k->in_panel) {
    if (!lev) return;
    fig_cats_t *cats = (fig_cats_t *) mi_alloc(1, sizeof(fig_cats_t)), q = { at, all, n_all, 0, 0, 0, NULL, 0 };
    *cats   = q;
    c->xcat = cats;
    return;
  }
  c->no_ticks[0] = 1;
  if (lev) fig_axis_names(c, 1, at, lev, n_lev, 0, -1, 1);
}

void pl_core_check (const mi_node *x, const mi_node *args) {   // What every plot of core_features() needs.
  static const char *const NEED[] = { "n_samples", "detections", "prevalences", "n_present_grid", "core_sizes", "core_abundance" };
  int  bad = 0;
  for (int j = 0; j < 6; j++) bad |= !pl_attr(x, NEED[j]);
  lost(bad, "core_features()");
  if (pl_count_arg(args, "n_features", 30) < 1) mi_input_error("n_features", NULL, "`n_features` must be at least 1.");
  const mi_node     *g = pl_given(args, "group"), *ns = pl_attr(x, "n_samples");
  const char *const *lev = names_of(ns);
  if (!g) return;
  if (!pl_column(x, "group")) mi_input_error("group", NULL, "`group` is only for a result made with `groups`.");
  (void) pl_which_arg(g, lev, (int) ns->n, "group", mi_text("`group` must name one group of `x`: %s.", mi_name_list(lev, (int) ns->n)));
}

static void make_core_abundance (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  pl_core_check(x, k->args);
  const mi_node *cab = pl_attr(x, "core_abundance");
  int            grouped = pl_column(x, "group") != NULL, list = cab->type == MI_T_LIST, n = list ? (int) cab->n : 1;
  const mi_node **v = (const mi_node **) mi_alloc((size_t) n, sizeof(mi_node *));
  for (int j = 0; j < n; j++) v[j] = list ? cab->v.list[j] : cab;
  core_strips(x, k, c, v, grouped ? names_of(pl_attr(x, "n_samples")) : NULL, n);
}

// Of a split result without groups: a strip per level (split_merge_mieco_core_features()).
static mi_node *draw_core_abundance (const mi_node *x, const char *type, const mi_node *args, const mi_node *device) {
  const mi_node *fits = pl_attr(x, "fits"), *first = fits && fits->n ? fits->v.list[0] : NULL;
  pl_split_t     s;
  if (!pl_attr(x, "split") || !first || pl_column(first, "group") || pl_given(args, "shared_axes")) return pl_figure(x, "core_features", type, args, device, make_core_abundance);
  pl_split_read(x, args, &s);
  if (s.lv.n_shown < 2) return pl_figure(x, "core_features", type, args, device, make_core_abundance);
  fig_dev_t   d;
  fig_args_t  a;
  pl_ctx_t    k;
  fig_chart_t c;
  const char *note = pl_merged_note(x, args, &s, 50);
  fig_device(device, &d);
  fig_args_read(args, &d, &a);
  memset(&k, 0, sizeof(k));
  k.args     = args;
  k.a        = &a;
  k.d        = &d;
  k.type     = type;
  k.in_panel = 1;
  int             n = s.lv.n_shown, lost_samples = 0;
  const mi_node **v = (const mi_node **) mi_alloc((size_t) n, sizeof(mi_node *));
  const char    **lev = pl_words(n);
  for (int l = 0; l < s.n; l++) { const mi_node *fit = pl_split_own(&s, l); if (fit) { pl_core_check(fit, args); lost_samples += (int) value_or(pl_number(fit, "n_left_out"), 0); } }
  for (int j = 0; j < n; j++) {
    const mi_node *fit = pl_split_own(&s, s.lv.shown[j]);
    v[j]   = fit ? pl_attr(fit, "core_abundance") : NULL;
    lev[j] = s.lv.name[s.lv.shown[j]];
  }
  fig_chart_new(&c);
  core_strips(first, &k, &c, v, lev, n);
  c.text[FIG_CAPTION] = lost_samples ? mi_text("%s left out", pl_plural(lost_samples, "sample")) : NULL;
  return pl_plain(&c, &a, &d, pl_split_title("", &s), s.lv.p_note, note);
}


const pl_plot_t PLOTS_SCATTER[] = {
  { "abundance_classes",      "occurrence scatter", make_classes,     NULL },
  { "core_occupancy",         "occurrence",         make_occupancy,   NULL },
  { "neutral_model",          "neutral binomial",   NULL,             draw_neutral },
  { "niche_breadth",          "breadth",            make_breadth,     NULL },
  { "niche_breadth_test",     "occurrence breadth", make_niche_test,  NULL },
  { "distance_decay",         "scatter",            make_decay,       NULL },
  { "beta_partition",         "scatter",            make_partition,   NULL },
  { "cohesion",               "scatter",            make_cohesion,    NULL },
  { "network",                "scatter",            make_roles,       NULL },
  { "assembly",               "scatter",            make_assembly,    NULL },
  { "decontam decontam_not",  "scatter",            make_decontam,    NULL },
  { "random_forest",          "scatter",            make_predictions, NULL },
  { "batch",                  "shrinkage means",    make_batch,       NULL },
  { "core_features",          "scatter",            NULL,             draw_core_abundance },
  { NULL, NULL, NULL, NULL }
};
