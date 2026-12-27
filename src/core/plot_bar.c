// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Bars and histograms (figure.h, plot.h): permutation tests' groups and null
// distributions, assembly processes, sources, community types, importances, LDA
// scores and indicators. Ported from mieco's own R code: test_plot_null() and
// panel_bars() (R/plot_tests.r) and the plot_mieco_*() functions named here.
//
// Where bars lie, and the limits of the axis of their values, are as barplot() has
// them, from its help page and its output. A histogram's bins are those that ?hist,
// ?nclass.Sturges and ?pretty describe: Sturges (1926), Scott (1979), Freedman and
// Diaconis (1981). R's source was not read.

#include "plot.h"
#include "ord.h"
#include "stats.h"

static int is (const char *a, const char *b) { return a && b && strcmp(a, b) == 0; }
static const char *word_of (const mi_node *x) { return x && x->type == MI_T_STRING && x->n ? x->v.s[0] : NULL; }
static double number_of (const mi_node *x) { return x && x->n && mi_is_numeric(x) ? mi_doubles(x)[0] : NAN; }
static double item (const mi_node *x, const char *name) { return number_of(mi_node_get(x, name)); }
static const char *plain_number (double v) { return fig_format(&v, 1)[0]; }

// c->ycat or c->xcat of n names at `at`, without ticks.
static const fig_cats_t *categories (const double *at, const char *const *labels, int n, double size) {
  fig_cats_t *t = (fig_cats_t *) mi_alloc(1, sizeof(fig_cats_t));
  fig_cats_t  v = { at, labels, n, size, 0, 1, NULL, 0 };
  *t = v;
  return t;
}


//======================================================
// Bars.
//======================================================
// The limits of the values' axis: from 0, with a hundredth of the bars' length on its
// other side.
static void value_limits (double lim[2]) {
  if (!(lim[1] > lim[0])) { lim[0] = -1; lim[1] = 1; return; }
  double was = lim[0];
  if (lim[0] == 0) lim[0] = -0.01 * lim[1];
  if (lim[1] == 0) lim[1] = -0.01 * was;
}

void pl_bars (pl_ctx_t *k, fig_chart_t *c, const pl_bars_t *b) {

  int                n = b->n, K = b->K, m = K, *from = (int *) mi_alloc((size_t) K + 1, sizeof(int)), axis = b->horiz ? 1 : 0;
  const char *const *names = b->names;
  const mi_node     *user  = pl_given(k->args, "names.arg"), *size = mi_node_get(k->args, "cex.names"), *border = mi_node_get(k->args, "border"), *col = fig_colors(k->a->col, "col");
  for (int j = 0; j < K; j++) from[j] = j;
  if (k->in_panel && !b->own_places) {
    names = pl_places(k, b->names, K, &m);
    (void) mi_match_names(names, m, b->names, K, &from);
  }
  else if (user) {
    if ((int) user->n != K) mi_input_error("names.arg", NULL, "`names.arg` must have a name for each of the %d bars.", K);
    names = mi_labels(user);
  }

  double *at = pl_doubles((size_t) m), lim[2] = { 0, 0 };
  for (int j = 0; j < m; j++) at[j] = 0.7 + 1.2 * j;
  size_t       all = (size_t) n * (size_t) m, q = 0;
  double      *x0 = pl_doubles(4 * all), *y0 = x0 + all, *x1 = y0 + all, *y1 = x1 + all;
  const char **fill = pl_words((int) all), *line = b->border;
  if (border) line = border->type == MI_T_STRING && border->n && border->v.s[0] ? fig_colors(border, "border")->v.s[0] : border->type == MI_T_NULL ? k->a->plain : NULL;
  for (int j = 0; j < m; j++) {
    double sum = 0;
    for (int i = 0; i < n; i++) {
      double v = from[j] >= 0 ? b->v[i + (size_t) from[j] * n] : n > 1 ? 0 : NAN;
      if (mi_isnan(v)) { if (n == 1) continue; v = 0; }
      x0[q]     = at[j] - 0.5;
      x1[q]     = at[j] + 0.5;
      y0[q]     = sum;
      y1[q]     = sum += v;
      int of    = n > 1 ? i : j;
      fill[q++] = col ? col->v.s[of % (int) col->n] : b->color[of % b->n_color];
      fig_limits(lim, &sum, 1);
    }
  }
  fig_add(c, 1, "rect", "bars", 1, "x", fig_vec(b->horiz ? y0 : x0, (int) q), "y", fig_vec(b->horiz ? x0 : y0, (int) q), "x1", fig_vec(b->horiz ? y1 : x1, (int) q),
          "y1", fig_vec(b->horiz ? x1 : y1, (int) q), "fill", fig_strs(fill, (int) q), "color", line ? mi_string(line) : NULL, "width", mi_dbl(1), NULL);

  value_limits(lim);
  double *along = b->horiz ? c->ylim : c->xlim, *up = b->horiz ? c->xlim : c->ylim;
  along[0] = 0.2;
  along[1] = 1.2 * m;
  up[0]    = lim[0];
  up[1]    = lim[1];
  c->exact[1 - axis]    = 1;
  c->no_frame           = 1;
  c->no_ticks[axis]     = axis || b->fitted ? 1 : 2;
  if (k->in_panel) {
    c->no_ticks[axis] = 0;
    if (names) *(b->horiz ? &c->ycat : &c->xcat) = categories(at, names, m, b->own_places ? 0 : b->size);
    return;
  }
  int off = is(word_of(mi_node_get(k->args, b->horiz ? "yaxt" : "xaxt")), "n") || pl_flag(mi_node_get(k->args, "axisnames")) == 0 || (b->fitted && !(b->horiz ? k->a->y_axis : k->a->x_axis));
  if (!names || off) return;
  double big = size && mi_is_numeric(size) && size->n ? mi_doubles(size)[0] : b->size;
  if (b->fitted) fig_axis_names(c, axis + 1, at, names, m, big, b->las, 0);
  else           fig_axis_labels(c, axis + 1, at, names, m, big > 0 ? big : k->d->axis.size, -1);
}


//======================================================
// Histograms.
//======================================================
typedef struct { int n; double *at, *up; const char *what; } bins_t;

// pretty() of one value, whose range is nothing: the step that it lies in, of three
// quarters of its size.
static double *around (double v, int *n) {
  double *at = pl_doubles(2), c = 0.75 * fabs(v), s = 1;
  if (v != 0) {
    double p = pow(10, floor(log10(c))), m = c / p;
    s = (m < 1.4 ? 1 : m < 2.8 ? 2 : m < 7 ? 5 : 10) * p;
  }
  double up = ceil(v / s - 1e-9);
  at[0] = (up - 1) * s;
  at[1] = up * s;
  *n    = 2;
  return at;
}

static double *breaks_of (const mi_node *user, const double *v, int n, int *m) {
  static const char *const NAMES[] = { "sturges", "scott", "fd", "freedman-diaconis" };
  double      lo = INFINITY, hi = -INFINITY, k = NAN;
  const char *how = user ? NULL : "sturges", *said = word_of(user);
  for (int i = 0; i < n; i++) { lo = fmin(lo, v[i]); hi = fmax(hi, v[i]); }
  if (said) for (int j = 0; j < 4 && !how; j++) {
    size_t i = 0;
    while (said[i] && ((said[i] >= 'A' && said[i] <= 'Z') ? said[i] - 'A' + 'a' : said[i]) == NAMES[j][i]) i++;
    if (i && !said[i]) how = NAMES[j];
  }
  if (user && !said && mi_is_numeric(user) && user->n) {
    const double *b = mi_doubles(user);
    if (user->n == 1) { k = b[0]; if (!(k >= 1)) k = NAN; }
    else {
      int    *o  = pl_order(b, (int) user->n);
      double *at = pl_doubles(user->n);
      *m = (int) user->n;
      for (int j = 0; j < *m; j++) at[j] = b[o[j]];
      if (!mi_isfinite(at[0]) || !mi_isfinite(at[*m - 1])) mi_input_error("breaks", NULL, "`breaks` must be finite numbers.");
      if (at[0] > lo || at[*m - 1] < hi) mi_input_error("breaks", NULL, "`breaks` must span the values, from %s to %s.", fig_num(lo), fig_num(hi));
      return at;
    }
  }
  if (!how && mi_isnan(k)) mi_input_error("breaks", NULL, "`breaks` must be a number of bins of at least 1, where they begin and end, or \"Sturges\", \"Scott\" or \"FD\".");
  if (lo == hi) return around(lo, m);
  if (how) {
    double *w = pl_doubles((size_t) n), wide = 0;
    if (*how == 'f') {
      for (int i = 0; i < n; i++) w[i] = strtod(mi_text("%.5g", v[i]), NULL);
      double *s = pl_doubles((size_t) n);
      int    *o = pl_order(w, n);
      for (int i = 0; i < n; i++) s[i] = w[o[i]];
      // (Where the quartiles are the same, quantiles further out: 1/8, 1/16, ...)
      for (double p = 0.25; p > 1.0 / 1024 && !(wide > 0); p /= 2) wide = (mi_quantile_sorted(s, n, 1 - p) - mi_quantile_sorted(s, n, p)) / (1 - 2 * p) / 2;
      wide *= 2;
    }
    if (*how != 's' || how[1] == 'c') if (!(wide > 0)) wide = 3.49 * mi_sd(v, (size_t) n, 0);
    k = is(how, "sturges") ? ceil(log2(n) + 1) : wide > 0 ? ceil((hi - lo) / (wide * pow(n, -1.0 / 3))) : 1;
  }
  return fig_pretty(lo, hi, (int) fmin(floor(k), 1e5), m);
}

// The bins of v: their number, or with `freq` 0 the density in each; -1: density
// where they aren't of one width.
static void count_bins (const mi_node *user, const double *v, int n, int freq, bins_t *b) {
  int m;
  b->at = breaks_of(user, v, n, &m);
  b->n  = m - 1;
  b->up = pl_doubles((size_t) m);
  double *w = pl_doubles((size_t) m), least = INFINITY, most = 0;
  for (int j = 0; j < b->n; j++) { w[j] = b->at[j + 1] - b->at[j]; least = fmin(least, w[j]); most = fmax(most, w[j]); b->up[j] = 0; }
  // (A value that is on a break but for rounding belongs to the bin below it.)
  int    *o = pl_order(w, b->n);
  double  fuzz = 1e-7 * (w[o[(b->n - 1) / 2]] + w[o[b->n / 2]]) / 2;
  if (freq < 0) freq = most - least < 1e-7 * (w[o[(b->n - 1) / 2]] + w[o[b->n / 2]]) / 2;
  for (int i = 0; i < n; i++) {
    int lo = 0, hi = b->n - 1;
    while (lo < hi) { int mid = (lo + hi) / 2; if (v[i] <= b->at[mid + 1] + fuzz) hi = mid; else lo = mid + 1; }
    b->up[lo]++;
  }
  if (!freq) for (int j = 0; j < b->n; j++) b->up[j] /= n * w[j];
  b->what = freq ? "Frequency" : "Density";
}

static int freq_arg (const mi_node *args) {
  int f = pl_flag(mi_node_get(args, "freq")), p = pl_flag(mi_node_get(args, "probability"));
  return f >= 0 ? f : p >= 0 ? !p : -1;
}

static void draw_bins (pl_ctx_t *k, fig_chart_t *c, const bins_t *b, const char *fill, const char *border) {
  const mi_node *col = k ? fig_colors(k->a->col, "col") : NULL, *line = k ? mi_node_get(k->args, "border") : NULL;
  double        *zero = pl_doubles((size_t) b->n);
  for (int j = 0; j < b->n; j++) zero[j] = 0;
  if (line) border = line->type == MI_T_STRING && line->n && line->v.s[0] ? fig_colors(line, "border")->v.s[0] : NULL;
  fig_add(c, 1, "rect", "bins", 1, "x", fig_vec(b->at, b->n), "y", fig_vec(zero, b->n), "x1", fig_vec(b->at + 1, b->n), "y1", fig_vec(b->up, b->n),
          "fill", col ? (mi_node *) col : mi_string(fill), "color", border ? mi_string(border) : NULL, "width", mi_dbl(1), NULL);
}

// hist(v, col = "grey85", border = "grey45", las = 1), and the limits.
static void histogram (pl_ctx_t *k, fig_chart_t *c, const bins_t *b) {
  c->xlim[0]  = b->at[0];
  c->xlim[1]  = b->at[b->n];
  c->ylim[0]  = c->ylim[1] = 0;
  fig_limits(c->ylim, b->up, b->n);
  c->no_frame = 1;
  c->las      = 1;
  c->text[FIG_YLAB] = b->what;
  c->whole    = is(b->what, "Frequency");
  draw_bins(k, c, b, fig_color("grey85"), fig_color("grey45"));
}

static double *finite_of (const double *v, size_t n, int *m) {
  double *w = pl_doubles(n);
  *m = 0;
  for (size_t i = 0; i < n; i++) if (mi_isfinite(v[i])) w[(*m)++] = v[i];
  return w;
}


//======================================================
// Permutation tests: test_plot_null(), and the bars of
// plot_mieco_mrpp(), _permdisp() and _mirkat().
//======================================================
static const char *test_title (const mi_node *x) {
  const char *kind = word_of(mi_node_get(mi_node_attr(x, ".mieco"), "kind"));
  return pl_title(x, kind ? kind : "Permutation test");
}

static double test_p (const mi_node *x) {   // (A level of a split, adjusted over the levels.)
  double p = item(x, "p_adjusted");
  return mi_isnan(p) ? item(x, "p_value") : p;
}
static const char *p_is (double p) { const char *s = fig_p(p); return mi_text("p %s%s", *s == '<' ? "" : "= ", s); }

static const char *statistic_name (const mi_node *x) {
  const mi_node *s = pl_need(mi_node_get(x, "statistic"), "statistic", 1), *nm = mi_node_attr(s, "names");
  return nm && nm->type == MI_T_STRING && nm->v.s[0] ? nm->v.s[0] : "statistic";
}

// "F = 533, p = 0.005, z = 551", as print() gives it.
static const char *test_subtitle (const mi_node *x, fig_chart_t *c) {
  double      p = test_p(x), z = item(x, "z");
  int         perms = item(x, "n_perm") > 0;
  const char *s = mi_text("%s = %s", statistic_name(x), fig_num(item(x, "statistic")));
  if (perms || !mi_isnan(p)) { c->shows_p = 1; s = mi_text("%s, %s", s, p_is(p)); }
  if (perms && !mi_isnan(z)) s = mi_text("%s, z = %s", s, fig_num(z));
  return s;
}

static void make_null (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {

  if (is(k->kind, "coinertia")) {
    const mi_node *t = mi_node_get(x, "test"), *p = pl_given(x, "p_adjusted");
    if (!t || t->type != MI_T_LIST) mi_input_error("x", NULL, "There is no RV test to plot: run coinertia() with `permutations` above 0.");
    x = p ? pl_with(t, "p_adjusted", p) : t;
  }
  const char *nm = statistic_name(x);
  mi_text_t   low = { NULL, 0, 0 };
  for (const char *s = nm; *s; s++) { char ch = *s >= 'A' && *s <= 'Z' ? (char) (*s - 'A' + 'a') : *s; mi_text_add(&low, &ch, 1); }
  const mi_node *perm = pl_attr(x, mi_text("%s_perm", mi_text_end(&low)));
  int            m    = 0;
  double        *v    = perm && mi_is_numeric(perm) ? finite_of(mi_doubles(perm), perm->n, &m) : NULL, obs = item(x, "statistic");
  if (!m) mi_input_error(NULL, NULL, "There are no permutations to plot: run the test with `permutations` above 0.");

  bins_t b;
  count_bins(pl_given(k->args, "breaks"), v, m, freq_arg(k->args), &b);
  histogram(k, c, &b);
  fig_limits(c->xlim, &obs, 1);
  // (What the line is goes in the caption: beside it, over the plot, it would meet the subtitle.)
  const char *notes[2] = { mi_text("%d permutations, %s", (int) item(x, "n_perm"), word_of(mi_node_get(x, "permutation")) ? word_of(mi_node_get(x, "permutation")) : ""),
                           mi_isfinite(obs) ? "red line: observed" : NULL };
  if (k->one) { c->after = notes[1]; notes[1] = NULL; }
  c->text[FIG_MAIN]    = test_title(x);
  c->text[FIG_SUB]     = test_subtitle(x, c);
  c->text[FIG_XLAB]    = nm;
  c->text[FIG_CAPTION] = fig_notes(notes, 2);
  if (is(k->kind, "nodf_test")) {
    const char *w = pl_flag(mi_node_get(x, "weighted")) == 1 ? "WNODF" : "NODF", *null = word_of(mi_node_get(x, "null_model"));
    c->text[FIG_XLAB] = mi_text("%s in %d null tables (%s)", w, (int) item(x, "n_perm"), null ? null : "");
    c->text[FIG_SUB]  = mi_text("%s = %s, p = %s, z = %s", w, fig_num(obs), fig_p(item(x, "p_value")), fig_num(item(x, "z")));
  }
  if (mi_isfinite(obs)) fig_vline(c, "observed", obs, FIG_HIGHLIGHT, 2, NULL);
}

// One bar per group (or whatever the numbers `v` are named by), "grey85".
static void group_bars (const mi_node *x, pl_ctx_t *k, fig_chart_t *c, const double *v, const char *const *names, int K, const char *what) {
  static const char *GREY[] = { "#D9D9D9" };
  pl_bars_t b;
  memset(&b, 0, sizeof(b));
  b.v       = v;
  b.n       = 1;
  b.K       = K;
  b.names   = names;
  b.color   = GREY;
  b.n_color = 1;
  b.border  = k->d->fg;
  pl_bars(k, c, &b);
  c->las            = 1;
  c->ylim[0]        = 0;
  c->text[FIG_MAIN] = test_title(x);
  c->text[FIG_SUB]  = test_subtitle(x, c);
  c->text[FIG_YLAB] = what;
}

static const mi_node *named (const mi_node *x, const char *name) {
  const mi_node *v = pl_need(mi_node_get(x, name), name, 1), *nm = mi_node_attr(v, "names");
  if (!nm || nm->type != MI_T_STRING) mi_input_error("x", NULL, "`x` has lost its `%s`, which its plot needs: plot the result as returned.", name);
  return v;
}

static void make_mrpp (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  static const char *const LABS[] = { "Observed delta", "Expected delta" }, *const DASH[] = { "solid", "dashed" };
  const mi_node *d = named(x, "class_delta");
  double         expected = item(x, "expected_delta"), obs = item(x, "statistic"), lim[2];
  fig_limits_none(lim);
  fig_limits(lim, mi_doubles(d), (int) d->n);
  fig_limits(lim, &expected, 1);
  fig_limits(lim, &obs, 1);
  group_bars(x, k, c, mi_doubles(d), mi_node_attr(d, "names")->v.s, (int) d->n, "Mean within-group distance");
  c->ylim[1] = 1.5 * lim[1];
  const char **col = pl_words(2);
  col[0] = FIG_HIGHLIGHT;
  col[1] = k->a->plain;
  pl_legend(c, 1, LABS, 2, col, NULL);
  c->legend.dash  = DASH;
  c->legend.width = 2;
  fig_hline(c, "observed", obs, FIG_HIGHLIGHT, 2, NULL);
  fig_hline(c, "expected", expected, k->a->plain, 2, "dashed");
}

static void make_permdisp (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  const mi_node *d = named(x, "dispersions");
  double         lim[2] = { -INFINITY, -INFINITY };
  fig_limits(lim, mi_doubles(d), (int) d->n);
  group_bars(x, k, c, mi_doubles(d), mi_node_attr(d, "names")->v.s, (int) d->n, mi_text("Mean distance to group %s", is(word_of(mi_node_get(x, "type")), "median") ? "median" : "centroid"));
  c->ylim[1] = 1.1 * lim[1];
}

static void make_mirkat (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  static const char *const LABS[] = { "Omnibus p-value", "p = 0.05" }, *const DASH[] = { "solid", "dashed" };
  static const double      WIDE[] = { 2, 1 };
  const mi_node *tab = pl_need(mi_node_get(x, "kernels"), "kernels", 2);
  int            K   = pl_height(tab), adj = pl_given(x, "p_adjusted") != NULL;
  double        *p   = pl_numbers(tab, adj ? "p_adjusted" : "p_value", NULL, K), all = item(x, adj ? "p_adjusted" : "p_value"), five = -log10(0.05), lim[2] = { 0, 0 };
  double         om  = -log10(fmax(all, 1e-300));
  for (int j = 0; j < K; j++) p[j] = mi_isnan(p[j]) ? p[j] : -log10(fmax(p[j], 1e-300));
  int one = K > 1 && !mi_isnan(all);
  fig_limits(lim, p, K);
  fig_limits(lim, &five, 1);
  if (!mi_isnan(all)) fig_limits(lim, &om, 1);
  group_bars(x, k, c, p, pl_strings(tab, "metric", NULL, K), K, adj ? "-log10(adjusted p-value)" : "-log10(p-value)");
  c->ylim[1] = 1.15 * lim[1];
  if (one) {
    const char **col = pl_words(2);
    col[0] = FIG_HIGHLIGHT;
    col[1] = k->a->plain;
    pl_legend(c, 1, LABS, 2, col, NULL);
    c->legend.dash   = DASH;
    c->legend.widths = WIDE;
  }
  fig_hline(c, "guide", five, k->a->plain, 1, "dashed");
  if (one) fig_hline(c, "omnibus", om, FIG_HIGHLIGHT, 2, NULL);
}


//======================================================
// assoc_network_random(): each property's values in the
// random networks (plot_mieco_network_random())
//======================================================
static mi_node *draw_random (const mi_node *x, const char *type, const mi_node *args, const mi_node *device) {

  static const char *const PROPS[] = { "modularity", "clustering_coefficient", "transitivity", "average_path_length" };
  static const char *const LABS[]  = { "Modularity", "Clustering coefficient", "Transitivity", "Average path length" };
  const mi_node *want = mi_node_get(args, "which");
  int            use[4] = { 0, 1, 2, 3 }, K = 4, bad = want && (want->type != MI_T_STRING || !want->n), n = pl_height(x);
  fig_dev_t      d;
  fig_args_t     a, own;
  pl_ctx_t       k;
  pl_matrix_t    rand;
  if (want) for (size_t j = K = 0; j < want->n && !bad; j++) {
    int at = want->v.s[j] ? pl_find(PROPS, 4, want->v.s[j]) : -1, had = 0;
    bad = at < 0;
    for (int i = 0; i < K; i++) had |= use[i] == at;
    if (!bad && !had) use[K++] = at;
  }
  if (bad) mi_input_error("which", NULL, "`which` must name one or more of \"modularity\", \"clustering_coefficient\", \"transitivity\", \"average_path_length\".");
  const mi_node *all = pl_need(pl_attr(x, "random"), "random", 1);
  const char *const *cols = pl_columns(all);
  if (!pl_matrix(all, &rand) || !cols) mi_input_error("x", NULL, "`x` has lost its `random`, which its plot needs: plot the result as returned.");
  fig_device(device, &d);
  fig_args_read(args, &d, &a);
  int         nr = (int) pl_number(x, "n_random");
  const char *what = is(pl_text(x, "model"), "gnm") ? mi_text("%d Erdos-Renyi networks", nr)
                     : mi_text("%d rewired networks (%d swaps per edge%s)", nr, (int) pl_number(x, "n_swaps"), pl_true(x, "connected") ? ", kept connected" : "");
  const char *title = a.has[FIG_MAIN]    ? a.text[FIG_MAIN]    : pl_title(x, "Random Networks");
  const char *sub   = a.has[FIG_SUB]     ? a.text[FIG_SUB]     : mi_text("Small-world sigma = %s", fig_num(pl_number(x, "sigma")));
  const char *cap   = a.has[FIG_CAPTION] ? a.text[FIG_CAPTION] : mi_text("%s; red lines: the network (%d features, %d edges)", what, (int) pl_number(x, "n_nodes"), (int) pl_number(x, "n_edges"));
  own = a;
  own.has[FIG_MAIN] = own.has[FIG_SUB] = own.has[FIG_CAPTION] = 0;
  memset(&k, 0, sizeof(k));
  k.args = args;
  k.a    = &a;
  k.d    = &d;
  k.type = type;
  fig_chart_t *c = (fig_chart_t *) mi_alloc((size_t) K, sizeof(fig_chart_t));
  const char **prop = pl_strings(x, "property", NULL, n);
  double      *observed = pl_numbers(x, "observed", NULL, n), *z = pl_numbers(x, "z", NULL, n), *p = pl_numbers(x, "p_value", NULL, n);
  for (int j = 0; j < K; j++) {
    int     row = pl_find(prop, n, PROPS[use[j]]), at = pl_find(cols, rand.p, PROPS[use[j]]), m = 0;
    double *v   = at >= 0 ? finite_of(rand.x + (size_t) at * rand.n, (size_t) rand.n, &m) : NULL, obs = row >= 0 ? observed[row] : NAN;
    bins_t  b;
    if (!m) mi_input_error("which", NULL, "The random networks have no values of \"%s\" to plot.", PROPS[use[j]]);
    count_bins(pl_given(args, "breaks"), v, m, freq_arg(args), &b);
    fig_chart_new(&c[j]);
    histogram(&k, &c[j], &b);
    fig_limits(c[j].xlim, &obs, 1);
    c[j].text[FIG_MAIN]    = K > 1 ? mi_text("%s: z = %s, p = %s", LABS[use[j]], fig_num(row >= 0 ? z[row] : NAN), fig_p(row >= 0 ? p[row] : NAN)) : title;
    c[j].text[FIG_SUB]     = K > 1 ? NULL : sub;
    c[j].text[FIG_CAPTION] = K > 1 ? NULL : cap;
    c[j].text[FIG_XLAB]    = LABS[use[j]];
    if (mi_isfinite(obs)) fig_vline(&c[j], "observed", obs, FIG_HIGHLIGHT, 2, NULL);
  }
  if (K == 1) return fig_chart_figure(&c[0], &own, &d);

  fig_type_t tt = { 1.2, 2, d.fg }, tc = fig_caption_type();
  int        nc = 2;
  double     sh = a.ann && fig_has_text(sub) ? 1.2 * a.sub.size : 0, ch = a.ann && fig_has_text(cap) ? 0.5 + 1.1 * tc.size : 0, OMA[4] = { ch, 0, 2.5 + sh, 0 }, x0 = 0;
  fig_grid_t g;
  mi_node   *panel[4];
  fig_open(&d, 1);
  fig_grid(&g, &d, (K + nc - 1) / nc, nc, OMA, NULL);
  for (int j = 0; j < K; j++) {
    fig_t  f;
    double cell[4];
    fig_grid_cell(&g, j, &f, cell);
    fig_chart_draw(&f, &c[j], &own);
    panel[j] = fig_panel(&f, PROPS[use[j]], cell);
    if (!j) x0 = f.mai[1] / d.width;
    memcpy(g.d.mai, f.grown, sizeof(f.grown));
  }
  fig_grid_text(&g, 3, 0.5 + sh, x0, 0, title, tt);
  if (sh > 0) fig_grid_text(&g, 3, 0.3, x0, 0, sub, a.sub);
  if (ch > 0) fig_grid_text(&g, 1, 0.1, x0, 0, cap, tc);
  return fig_figure(&g.d, title, panel, K, &g.page);
}


//======================================================
// Other histograms: decontam()'s scores
// (decontam_plot_scores()), and the spacings of
// assoc_rmt() (rmt_plot_spacings()).
//======================================================
static mi_node *steps (double to, double by, int n) {   // seq(0, to, length.out = n), or by `by`
  double *v = pl_doubles((size_t) n);
  for (int j = 0; j < n; j++) v[j] = by > 0 ? j * by : j == n - 1 ? to : j * (to / (n - 1));
  return fig_vec(v, n);
}

static void make_scores (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  int            not = pl_is(x, "decontam_not"), side = pl_legend_arg(mi_node_get(k->args, "legend")), n = pl_height(x), any = 0;
  const char    *test = pl_text(x, "test") ? pl_text(x, "test") : "prevalence", *said = NULL;
  int            two  = is(test, "either") || is(test, "both"), *yes = pl_flags(x, not ? "not_contaminant" : "contaminant", NULL, n), called = 0, m[2];
  const mi_node *thr  = pl_need(pl_attr(x, "threshold"), "threshold", 1), *breaks = pl_given(k->args, "breaks");
  double        *v[2] = { pl_numbers(x, two ? "p_freq" : "p", NULL, n), two ? pl_numbers(x, "p_prev", NULL, n) : NULL };
  for (int j = 0; j <= two; j++) { v[j] = finite_of(v[j], (size_t) n, &m[j]); any |= m[j] > 0; }
  if (!any) mi_input_error(NULL, NULL, "There are no scores to plot: every score is NA.");
  for (int i = 0; i < n; i++) called += yes[i] == 1;

  c->text[FIG_MAIN] = pl_title(x, mi_text("%s scores (%s, %s)", not ? "Non-contaminant" : "Contaminant", not ? "decontam_not" : "decontam", test));
  c->text[FIG_SUB]  = mi_text("%d of %d features called %s", called, n, not ? "non-contaminants" : "contaminants");
  const double *t = mi_doubles(thr);
  int           K = (int) thr->n, once = 0;
  double       *u = pl_doubles(thr->n);
  for (int j = 0; j < K; j++) { int had = 0; for (int i = 0; i < once; i++) had |= u[i] == t[j]; if (!had) u[once++] = t[j]; }
  const char **s = fig_format(u, once);
  for (int j = 0; j < once; j++) said = said ? mi_text("%s and %s", said, s[j]) : s[j];
  c->text[FIG_CAPTION] = mi_text("Threshold %s", said);
  c->text[FIG_XLAB] = not ? "Non-contaminant score (1 - prevalence score)" : is(test, "frequency") ? "Frequency score" : is(test, "prevalence") ? "Prevalence score" :
                      is(test, "combined") ? "Combined score (Fisher's method)" : is(test, "minimum") ? "Lower of the frequency and prevalence scores" : "Score";
  const char *xlab = c->text[FIG_XLAB];
  bins_t      b[2];
  if (!breaks) breaks = steps(1, 0, 51);
  for (int j = 0; j <= two; j++) count_bins(breaks, v[j], m[j], freq_arg(k->args), &b[j]);
  if (!two) {
    histogram(k, c, &b[0]);
    for (int j = 0; j < K; j++) fig_vline(c, "threshold", t[j], FIG_HIGHLIGHT, 2, "dashed");
  }
  else {
    static const char *const LABS[]  = { "Frequency", "Prevalence" };
    static const int         SQUARE[] = { 15 };
    const char **pal = fig_palette(2);
    c->xlim[0]  = b[0].at[0];
    c->xlim[1]  = b[0].at[b[0].n];
    c->ylim[0]  = 0;
    c->ylim[1]  = 1;
    c->no_frame = 1;
    c->las      = 1;
    c->text[FIG_YLAB] = b[0].what;
    c->whole          = is(b[0].what, "Frequency");
    for (int j = 0; j < 2; j++) { fig_limits(c->ylim, b[j].up, b[j].n); draw_bins(j ? NULL : k, c, &b[j], fig_fade(pal[j], 0.5), pal[j]); }
    pl_legend(c, side, LABS, 2, pal, NULL);
    c->legend.shape   = SQUARE;
    c->legend.n_shape = 1;
    for (int j = 0; j < K; j++) fig_vline(c, "threshold", t[j], pal[j % 2], 2, "dashed");
  }
  c->text[FIG_XLAB] = xlab;
}

static void make_spacings (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  static const char *const LABS[] = { "Poisson", "GOE (Wigner)" }, *const DASH[] = { "solid", "solid" };
  const mi_node *s  = pl_attr(x, "spacings"), *breaks = pl_given(k->args, "breaks");
  double         at = pl_number(x, "spacings_threshold"), most = 0;
  if (!s || !s->n || !mi_is_numeric(s)) pl_rmt_nothing(x);
  int           n = (int) s->n, rows = pl_height(x), row = -1;
  const double *v = mi_doubles(s), wd = n >= 400 ? 0.1 : n >= 100 ? 0.2 : 0.25;
  double       *thr = pl_numbers(x, "threshold", NULL, rows);
  for (int i = rows - 1; i >= 0; i--) if (thr[i] == at) row = i;
  if (row < 0) mi_input_error("x", NULL, "`x` has lost its `spacings_threshold`, which its plot needs: plot the result as returned.");
  for (int i = 0; i < n; i++) most = fmax(most, v[i]);
  double top = fmax(4, ceil(most / wd) * wd);
  bins_t b;
  count_bins(breaks ? breaks : steps(top, wd, (int) floor(top / wd + 1e-6) + 1), v, n, 0, &b);
  histogram(k, c, &b);
  c->ylim[0] = 0;
  c->ylim[1] = 1;
  fig_limits(c->ylim, b.up, b.n);
  c->text[FIG_MAIN]    = pl_title(x, "RMT Threshold");
  c->text[FIG_SUB]     = mi_text("Cutoff %s: Poisson p = %s, GOE p = %s", plain_number(at), fig_p(pl_numbers(x, "p_poisson", &row, 1)[0]), fig_p(pl_numbers(x, "p_goe", &row, 1)[0]));
  c->text[FIG_CAPTION] = mi_text("%d spacings of %d features (%s unfolding)", n, (int) pl_numbers(x, "n_nodes", &row, 1)[0], pl_text(x, "unfold") ? pl_text(x, "unfold") : "");
  c->text[FIG_XLAB]    = "Unfolded eigenvalue spacing";
  c->text[FIG_YLAB]    = "Density";
  const char **pal = fig_palette(2);
  pl_legend(c, 1, LABS, 2, pal, NULL);
  c->legend.dash  = DASH;
  c->legend.width = 2;
  double *g = pl_doubles(3 * 201);
  for (int j = 0; j <= 200; j++) {
    double q = j == 200 ? top : j * (top / 200);
    g[j]       = q;
    g[201 + j] = exp(-q);
    g[402 + j] = M_PI * q / 2 * exp(-M_PI * q * q / 4);
  }
  for (int j = 0; j < 2; j++) fig_line_of(c, "expected", g, g + 201 * (j + 1), 201, pal[j], 2, NULL);
}


//======================================================
// Stacks of shares: assembly_processes(), icamp(),
// stochasticity_ratio(); a bar per group, or of a split
// result without groups per level (split_merge_*()).
//======================================================
static const char *const ASSEMBLY[]  = { "homogeneous_selection", "heterogeneous_selection", "homogenizing_dispersal", "dispersal_limitation", "undominated" };
static const char *const ICAMP[]     = { "homogeneous_selection", "heterogeneous_selection", "homogenizing_dispersal", "dispersal_limitation", "drift" };
static const char *const SHARE_COLORS[] = { "#2166AC", "#B2182B", "#67A9CF", "#EF8A62", "#B3B3B3" };   // ASSEMBLY_COLOURS

typedef struct { const mi_node *tab; const char *name; } share_t;

static const mi_node *shares_of (const mi_node *x, const char *kind) {
  return is(kind, "assembly") ? pl_attr(x, "proportions") : is(kind, "icamp") ? mi_node_get(x, "groups") : x;
}

// The bars of rows `row` of `tab` (NULL: none), named `name`.
static void share_bars (const mi_node *x, pl_ctx_t *k, fig_chart_t *c, const share_t *bar, const int *row, int K) {

  const char       **names = pl_words(K);
  pl_bars_t          b;
  int                icamp = is(k->kind, "icamp");
  const char *const *parts = icamp ? ICAMP : ASSEMBLY;
  memset(&b, 0, sizeof(b));
  for (int j = 0; j < K; j++) names[j] = bar[j].name;
  b.K      = K;
  b.names  = names;
  b.fitted = 1;
  b.las    = -1;
  c->las   = 1;
  c->text[FIG_MAIN] = pl_title(x, is(k->kind, "assembly") ? "Community Assembly Processes" : icamp ? "iCAMP" : "Stochasticity Ratios");

  if (is(k->kind, "stochasticity_ratio")) {
    static const char *GREY[] = { "#B3B3B3" };
    const char *index = pl_choice_arg(k->args, "index", "nst mst st", "nst");
    double     *v     = pl_doubles((size_t) K);
    for (int j = 0; j < K; j++) v[j] = bar[j].tab ? pl_numbers(bar[j].tab, index, &row[j], 1)[0] : MI_NA_REAL;
    b.v       = v;
    b.n       = 1;
    b.color   = GREY;
    b.n_color = 1;
    pl_bars(k, c, &b);
    c->ylim[0] = 0;
    c->ylim[1] = 1;
    fig_limits(c->ylim, v, K);
    const char *how = pl_similarity(x);
    c->text[FIG_YLAB]    = is(index, "nst") ? "Normalized stochasticity ratio" : is(index, "mst") ? "Modified stochasticity ratio" : "Stochasticity ratio";
    c->text[FIG_CAPTION] = mi_text("%s%s", how ? how : "", is(index, "st") ? "" : "; dashed line: 0.5");
    if (!is(index, "st")) fig_hline(c, "guide", 0.5, FIG_MUTED, 1, "dashed");
    return;
  }

  double *v = pl_doubles(5 * (size_t) K);
  for (int j = 0; j < K; j++) for (int i = 0; i < 5; i++) {
    double q = bar[j].tab ? pl_numbers(bar[j].tab, parts[i], &row[j], 1)[0] : 0;
    v[i + 5 * j] = mi_isnan(q) ? 0 : q;
  }
  b.v       = v;
  b.n       = 5;
  b.color   = SHARE_COLORS;
  b.n_color = 5;
  pl_bars(k, c, &b);
  c->ylim[0] = 0;
  c->ylim[1] = 1;
  const char   **labs = pl_words(5), **cols = pl_words(5);
  const mi_node *user = fig_colors(k->a->col, "col");
  for (int i = 0; i < 5; i++) {
    mi_text_t t = { NULL, 0, 0 };
    for (const char *s = parts[4 - i]; *s; s++) mi_text_add(&t, *s == '_' ? " " : s, 1);
    labs[i] = mi_text_end(&t);
    cols[i] = user ? user->v.s[(4 - i) % (int) user->n] : SHARE_COLORS[4 - i];
  }
  pl_legend(c, 1, labs, 5, cols, NULL);
  c->legend.box     = cols;
  c->text[FIG_YLAB] = icamp ? "Relative importance" : "Proportion of pairs";
  if (icamp) {   // icamp_index_note()
    const char    *how = is(pl_text(x, "index"), "ses_rc") ? mi_text("|betaNRI| > %s, |RC| > %s", plain_number(pl_number(x, "nti_threshold")), plain_number(pl_number(x, "rc_threshold")))
                         : mi_text("confidence > %s", plain_number(pl_number(x, "conf_threshold")));
    const mi_node *taxa = pl_given(x, "taxa");   // (The levels of a split have bins of their own.)
    if (taxa && !k->one && k->several != 2) {
      int     n = pl_height(taxa);
      double *bin = pl_numbers(taxa, "bin", NULL, n), most = 0;
      for (int i = 0; i < n; i++) if (bin[i] > most) most = bin[i];
      how = mi_text("%d bins; %s", (int) most, how);
    }
    c->text[FIG_CAPTION] = how;
  }
}

static void make_shares (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  const mi_node *tab = shares_of(x, k->kind);
  int            n   = pl_height(tab), first = 0, ratio = is(k->kind, "stochasticity_ratio"), named_any = 0;
  if (!tab || !n) mi_input_error("x", NULL, "`x` has no proportions to plot.");
  const char   **g = pl_strings(tab, "group", NULL, n);
  if (!ratio && n > 1) first = 1;   // (The first is of all the groups.)
  int            K = n - first, *row = (int *) mi_alloc((size_t) K + 1, sizeof(int));
  share_t       *bar = (share_t *) mi_alloc((size_t) K + 1, sizeof(share_t));
  for (int j = 0; j < n; j++) named_any |= g[j] != NULL;
  for (int j = 0; j < K; j++) {
    row[j]      = first + j;
    bar[j].tab  = tab;
    bar[j].name = ratio ? named_any ? g[j] ? g[j] : "NA" : "All samples" : K == 1 && !first && is(g[0], "all") ? "All pairs" : g[row[j]] ? g[row[j]] : "NA";
  }
  share_bars(x, k, c, bar, row, K);
}

static mi_node *draw_shares (const mi_node *x, const char *type, const mi_node *args, const mi_node *device) {
  const char    *kind = pl_is(x, "assembly") ? "assembly" : pl_is(x, "icamp") ? "icamp" : "stochasticity_ratio";
  const mi_node *fits = pl_attr(x, "fits"), *first = fits && fits->type == MI_T_LIST && fits->n ? fits->v.list[0] : NULL;
  int            ratio = is(kind, "stochasticity_ratio"), one = pl_attr(x, "split") && first && !pl_given(args, "shared_axes");
  // Levels of one group each: a bar for each, rather than a panel with one bar.
  if (one && ratio) {
    const char **g = pl_strings(x, "group", NULL, pl_height(x));
    for (int i = 0; i < pl_height(x); i++) one &= g[i] == NULL;
  }
  for (size_t j = 0; one && !ratio && j < fits->n; j++) one = pl_height(shares_of(fits->v.list[j], kind)) <= 1;
  pl_split_t s;
  if (one) { pl_split_read(x, args, &s); one = s.lv.n_shown > 1; }
  if (!one) return pl_figure(x, kind, type, args, device, make_shares);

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
  k.kind     = kind;
  k.in_panel = 1;
  k.several  = 2;
  int      n = s.lv.n_shown, *row = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  share_t *bar = (share_t *) mi_alloc((size_t) n + 1, sizeof(share_t));
  for (int j = 0; j < n; j++) {
    const mi_node *fit = pl_split_own(&s, s.lv.shown[j]);
    row[j]      = 0;
    bar[j].name = s.lv.name[s.lv.shown[j]];
    bar[j].tab  = fit ? shares_of(fit, kind) : NULL;
  }
  fig_chart_new(&c);
  share_bars(first, &k, &c, bar, row, n);
  return pl_plain(&c, &a, &d, pl_split_title("", &s), s.lv.p_note, note);
}


//======================================================
// Sources (plot_mieco_source())
//======================================================
static void make_source (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  int         horiz = pl_flag_arg(k->args, "horiz", 0), side = pl_legend_arg(mi_node_get(k->args, "legend"));
  pl_matrix_t m;
  if (!pl_matrix(x, &m) || !m.p) mi_input_error("x", NULL, "`x` has no proportions to plot.");
  const char *const *srcs = pl_columns(x);
  int                S = m.p;
  if (!srcs) { const char **w = pl_words(S); for (int j = 0; j < S; j++) w[j] = mi_text("Source %d", j + 1); srcs = w; }
  int unknown = is(srcs[S - 1], "Unknown"), *at = NULL, n = S;
  // In a panel of a split: the sources of every level.
  if (k->one) {
    const char **own = pl_words(S), **keys;
    int          q = 0, K;
    for (int j = 0; j < S; j++) if (!is(srcs[j], "Unknown")) own[q++] = srcs[j];
    const char *const *all = pl_keys(k, own, q, &K);
    keys = pl_words(K + 1);
    for (int j = 0; j < K; j++) keys[j] = all[j];
    keys[K] = "Unknown";
    n       = K + 1;
    unknown = 1;
    (void) mi_match_names(keys, n, srcs, S, &at);
    srcs = keys;
  }
  const char **pal = pl_words(n), **own = fig_palette(unknown ? n - 1 : n), **labs = pl_words(n), **rev = pl_words(n);
  const mi_node *user = fig_colors(k->a->col, "col");
  for (int j = 0; j < n; j++) pal[j] = user ? user->v.s[j % (int) user->n] : unknown && j == n - 1 ? "#CCCCCC" : own[j];
  double *v = pl_doubles((size_t) n * (size_t) m.n);
  for (int i = 0; i < m.n; i++) for (int j = 0; j < n; j++) { int s = at ? at[j] : j; v[j + (size_t) i * n] = s < 0 ? 0 : m.x[i + (size_t) s * m.n]; }
  pl_bars_t b;
  memset(&b, 0, sizeof(b));
  b.v          = v;
  b.n          = n;
  b.K          = m.n;
  b.names      = m.rows;
  b.color      = pal;
  b.n_color    = n;
  b.horiz      = horiz;
  b.own_places = 1;
  if (k->in_panel && !b.names) { const char **none = pl_words(m.n); for (int i = 0; i < m.n; i++) none[i] = ""; b.names = none; }
  pl_ctx_t plain = *k;
  if (!k->one) plain.in_panel = 0;   // (The one level is drawn as any plot, in a frame.)
  pl_bars(&plain, c, &b);
  (horiz ? c->xlim : c->ylim)[0] = 0;
  (horiz ? c->xlim : c->ylim)[1] = 1;
  c->las = 1;
  if (k->one) { c->narrow = m.n; c->own_names = 1; }
  const char *id = pl_text(x, "method"), *nm = is(id, "sourcetracker") ? "SourceTracker" : is(id, "feast") ? "FEAST" : NULL;
  c->text[FIG_MAIN] = pl_title(x, nm ? mi_text("Source contributions (%s)", nm) : "Source contributions");
  c->text[horiz ? FIG_XLAB : FIG_YLAB] = "Proportion";
  c->text[horiz ? FIG_YLAB : FIG_XLAB] = "";
  for (int j = 0; j < n; j++) { labs[j] = srcs[n - 1 - j]; rev[j] = pal[n - 1 - j]; }
  pl_legend(c, side, labs, n, rev, NULL);
  c->legend.box = rev;
}


//======================================================
// Community types: the mean proportions of each
// (plot_mieco_types())
//======================================================
static void paint_types_legend (fig_t *f, const void *ctx) {
  fig_legend_t l = *(const fig_legend_t *) ctx;
  double       r[4];
  fig_region(f, r);
  fig_legend_at(f, &l, r[1], r[3]);
}

static void make_types (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  static const char *const TYPES[][2] = { { "enterotype", "Enterotypes" }, { "valencia", "VALENCIA Community State Types" }, { "dmm", "Dirichlet-Multinomial Mixtures" } };
  const char    *id = pl_text(x, "method"), *name = "Community types";
  const mi_node *prof = pl_attr(x, "profiles"), *types = pl_attr(x, "types"), *own = pl_column(x, "type");
  pl_matrix_t    m;
  for (int j = 0; j < 3; j++) if (is(id, TYPES[j][0])) name = TYPES[j][1];
  if (!pl_matrix(prof, &m)) mi_input_error(NULL, NULL, "This result has no profiles: give enterotype() a count table, or `counts` along with distances.");
  double want = pl_count_arg(k->args, "n_features", 10);
  if (want < 1) mi_input_error("n_features", NULL, "`n_features` must be at least 1.");
  int                keep = want < m.p ? (int) want : m.p, K = m.n, other = 0;
  const char *const *cols = pl_columns(prof);
  double            *top = pl_doubles((size_t) m.p), *v = pl_doubles((size_t) (keep + 1) * (size_t) K), *rest = pl_doubles((size_t) K);
  for (int j = 0; j < m.p; j++) { top[j] = 0; for (int i = 0; i < K; i++) top[j] = fmin(top[j], -m.x[i + (size_t) j * m.n]); }
  int *o = pl_order(top, m.p);
  for (int i = 0; i < K; i++) {
    double sum = 0;
    for (int j = 0; j < keep; j++) sum += m.x[i + (size_t) o[j] * m.n];
    rest[i] = 1 - sum;
    other  |= rest[i] > 1e-12;
  }
  int          n = keep + other;
  const char **parts = pl_words(n), **pal = pl_words(n), **own_pal = fig_palette(keep), **labs = pl_words(n), **rev = pl_words(n), **names = pl_words(K);
  for (int i = 0; i < K; i++) {
    for (int j = 0; j < keep; j++) v[j + i * n] = m.x[i + (size_t) o[j] * m.n];
    if (other) v[keep + i * n] = fmax(rest[i], 0);
  }
  for (int j = 0; j < keep; j++) { parts[j] = cols ? cols[o[j]] : mi_text("%d", o[j] + 1); pal[j] = own_pal[j]; }
  if (other) { parts[keep] = "Other"; pal[keep] = "#D9D9D9"; }
  double *size = types && mi_node_inherits(types, "data.frame") ? pl_numbers(types, "n_samples", NULL, K) : pl_doubles((size_t) K);
  if (!(types && mi_node_inherits(types, "data.frame"))) {
    const char **t = own ? mi_labels(own) : NULL;
    for (int i = 0; i < K; i++) { size[i] = 0; for (size_t q = 0; t && q < own->n; q++) size[i] += m.rows && is(t[q], m.rows[i]); }
  }
  for (int i = 0; i < K; i++) names[i] = mi_text("%s\n(n = %d)", m.rows ? m.rows[i] : mi_text("%d", i + 1), mi_isnan(size[i]) ? 0 : (int) size[i]);
  pl_bars_t b;
  memset(&b, 0, sizeof(b));
  b.v       = v;
  b.n       = n;
  b.K       = K;
  b.names   = names;
  b.color   = pal;
  b.n_color = n;
  b.fitted  = 1;
  b.las     = -1;
  b.size    = K > 8 ? 0.7 : 1;
  pl_bars(k, c, &b);
  c->ylim[0] = 0;
  c->ylim[1] = 1;
  c->las     = 1;
  c->text[FIG_MAIN] = pl_title(x, name);
  c->text[FIG_XLAB] = "Type";
  c->text[FIG_YLAB] = "Mean proportion";
  // The legend, beside the plot.
  for (int j = 0; j < n; j++) { labs[j] = parts[n - 1 - j]; rev[j] = pal[n - 1 - j]; }
  fig_legend_t *l = (fig_legend_t *) mi_alloc(1, sizeof(fig_legend_t));
  memset(l, 0, sizeof(*l));
  l->right  = l->ncol = 1;
  l->size   = 0.8;
  l->labels = labs;
  l->n      = n;
  l->color  = l->box = rev;
  fig_paint(c, 0, paint_types_legend, l);
  c->right      = labs;
  c->n_right    = n;
  c->right_size = 0.8;
  c->right_font = 1;
  c->right_more = 0.45;
  c->right_lines = 1;
}


//======================================================
// dbmem(): each vector's Moran's I (plot_mieco_dbmem())
//======================================================
static void make_dbmem (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  const char    *arg = pl_given(k->args, "coords") ? "coords" : pl_given(k->args, "mems") ? "mems" : NULL;
  const mi_node *mi  = pl_attr(x, "moran_i");
  pl_matrix_t    m;
  if (arg) mi_input_error(arg, NULL, "`%s` is for plot_map(), which maps MEMs over the samples' coordinates: plot_map(x, coords), or plot(x, type = \"map\", coords = coords).", arg);
  if (!mi || !mi_is_numeric(mi)) mi_input_error("x", NULL, "`x` has lost its Moran's I (parts taken with `[` drop it): plot the whole result.");
  if (!pl_matrix(x, &m) || !m.p || !mi->n) mi_input_error("x", NULL, "`x` has no MEMs to plot.");
  int                K = (int) mi->n < m.p ? (int) mi->n : m.p;
  const char *const *cols = pl_columns(x);
  const char       **names = pl_words(K), **fill = pl_words(K);
  for (int j = 0; j < K; j++) { names[j] = cols ? cols[j] : mi_text("MEM%d", j + 1); fill[j] = mi_doubles(mi)[j] >= 0 ? "#666666" : "#CCCCCC"; }
  pl_bars_t b;
  memset(&b, 0, sizeof(b));
  b.v       = mi_doubles(mi);
  b.n       = 1;
  b.K       = K;
  b.names   = names;
  b.color   = fill;
  b.n_color = K;
  b.fitted  = 1;
  b.las     = 2;
  pl_bars(k, c, &b);
  c->las            = 2;
  c->text[FIG_MAIN] = "Moran's Eigenvector Maps";
  c->text[FIG_YLAB] = "Moran's I";
  fig_hline(c, "guide", 0, FIG_MUTED, 1, NULL);
}


//======================================================
// beta_partition_multi()
//======================================================
// The mark of what stats::density() has: a Gaussian kernel's estimate at 512 places,
// from 3 bandwidths (Silverman's rule of thumb) below the least value to 3 above the
// largest.
#define N_DENSITY 512
static void density (const double *v, int n, double *x, double *y) {
  double *w = pl_doubles((size_t) n), bw = mi_bw_nrd0(v, n, w), lo = INFINITY, hi = -INFINITY;
  for (int i = 0; i < n; i++) { lo = fmin(lo, v[i]); hi = fmax(hi, v[i]); }
  lo -= 3 * bw;
  hi += 3 * bw;
  for (int j = 0; j < N_DENSITY; j++) {
    double sum = 0;
    x[j] = j == N_DENSITY - 1 ? hi : lo + j * ((hi - lo) / (N_DENSITY - 1));
    for (int i = 0; i < n; i++) { double u = (x[j] - v[i]) / bw; sum += exp(-0.5 * u * u); }
    y[j] = sum / (n * bw * sqrt(2 * M_PI));
  }
}

static void partition_legend (fig_chart_t *c, const mi_node *args, const char *const *fam, const char *const *pal) {
  static const int SQUARE[] = { 15 };
  const char **labs = pl_words(2), **cols = pl_words(2);
  for (int j = 0; j < 2; j++) { labs[j] = fam[3 - j]; cols[j] = pal[1 - j]; }
  pl_legend(c, pl_legend_arg(mi_node_get(args, "legend")), labs, 2, cols, NULL);
  c->legend.shape   = SQUARE;
  c->legend.n_shape = 1;
}

static const char *const *family_of (const mi_node *x) {
  const char *const *fam = pl_partition(pl_text(x, "index"));
  if (!fam) mi_input_error("index", NULL, "`index` must be one of \"sorensen\", \"jaccard\", \"bray\" or \"ruzicka\".");
  return fam;
}

static void make_multi (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  const char *const *fam   = family_of(x);
  const mi_node     *val   = pl_need(mi_node_get(x, "value"), "value", 1), *draws = pl_given(x, "draws");
  const char       **pal   = pl_colors(pl_given(k->args, "col"), 3);
  fig_args_t        *a     = (fig_args_t *) mi_alloc(1, sizeof(fig_args_t));
  pl_ctx_t           own   = *k;
  *a     = *k->a;
  a->col = NULL;
  own.a  = a;
  c->text[FIG_MAIN] = mi_text("Multiple-site partition of %s", fam[1]);
  if (!draws) {
    pl_bars_t b;
    if (val->n < 3) (void) pl_need(NULL, "value", 1);
    memset(&b, 0, sizeof(b));
    b.v       = mi_doubles(val);
    b.n       = 2;
    b.K       = 1;
    b.color   = pal;
    b.n_color = 2;
    b.border  = k->d->fg;
    pl_bars(&own, c, &b);
    c->ylim[0] = 0;
    c->ylim[1] = fmax(1, mi_doubles(val)[2]);
    c->text[FIG_YLAB]    = "Dissimilarity";
    c->text[FIG_CAPTION] = mi_text("%d samples", (int) pl_number(x, "n_samples"));
    partition_legend(c, k->args, fam, pal);
    return;
  }

  // Each component's density over the draws; of one value, a vertical line.
  static const char *const DASH[] = { "solid", "solid", "solid" };
  pl_matrix_t  m;
  const char **labs = pl_words(3);
  if (!pl_matrix(draws, &m) || m.p < 3) (void) pl_need(NULL, "draws", 1);
  c->xlim[0] = 0;
  c->xlim[1] = c->ylim[1] = 1;
  for (int j = 0; j < 3; j++) {
    int     n;
    double *v = finite_of(m.x + (size_t) j * m.n, (size_t) m.n, &n), *x1 = pl_doubles(2 * N_DENSITY), *y1 = x1 + N_DENSITY;
    labs[j] = j < 2 ? fam[2 + j] : "Total";
    if (n < 2 || mi_sd(v, (size_t) n, 0) == 0) {
      if (!n) continue;
      fig_limits(c->xlim, v, 1);
      fig_vline(c, "density", v[0], pal[j], 2, NULL);
      continue;
    }
    density(v, n, x1, y1);
    fig_limits(c->xlim, x1, N_DENSITY);
    fig_limits(c->ylim, y1, N_DENSITY);
    fig_line_of(c, "density", x1, y1, N_DENSITY, pal[j], 2, NULL);
  }
  c->text[FIG_XLAB]    = "Dissimilarity";
  c->text[FIG_YLAB]    = "Density";
  c->text[FIG_CAPTION] = mi_text("%d draws of %d samples", (int) pl_number(x, "n_draws"), (int) pl_number(x, "n_sites"));
  pl_legend(c, pl_legend_arg(mi_node_get(k->args, "legend")), labs, 3, pal, NULL);
  c->legend.dash  = DASH;
  c->legend.width = 2;
}

// Of a split result: a bar per level (plot_combined_mieco_beta_partition_multi()).
static mi_node *draw_multi (const mi_node *x, const char *type, const mi_node *args, const mi_node *device) {
  if (!(pl_attr(x, "split") && pl_attr(x, "fits"))) return pl_figure(x, "beta_partition_multi", type, args, device, make_multi);
  if (pl_given(args, "shared_axes")) mi_input_error("shared_axes", NULL, "`shared_axes` is for plots with a panel per level: plot_%s() draws one figure.", type);
  pl_split_t         s;
  fig_dev_t          d;
  fig_args_t         a;
  pl_ctx_t           k;
  fig_chart_t        c;
  const char        *notes[3];
  (void) pl_merged_note(x, args, &s, 50);
  const char *const *fam = family_of(x);
  int                n = s.lv.n_shown, drawn = pl_attr(x, "n_sites") != NULL, m = 0;
  const char       **pal = pl_colors(pl_given(args, "col"), 3), **names = pl_words(n), **bad = pl_words(n);
  double            *v = pl_doubles(2 * (size_t) n), top = 1;
  fig_device(device, &d);
  fig_args_read(args, &d, &a);
  a.col = NULL;
  for (int j = 0; j < 2; j++) {
    const char *nm = fam[4 + j];
    double     *q  = pl_numbers(x, drawn ? mi_text("%s_mean", nm) : nm, s.lv.shown, n);
    for (int i = 0; i < n; i++) v[j + 2 * i] = q[i];
  }
  for (int i = 0; i < n; i++) {
    int l = s.lv.shown[i];
    if (mi_isnan(v[2 * i]) || mi_isnan(v[2 * i + 1])) v[2 * i] = v[2 * i + 1] = 0;
    top      = fmax(top, v[2 * i] + v[2 * i + 1]);
    names[i] = s.lv.name[l];
    if (s.tested[l] != 1) bad[m++] = names[i];
  }
  memset(&k, 0, sizeof(k));
  k.args     = args;
  k.a        = &a;
  k.d        = &d;
  k.type     = type;
  k.in_panel = 1;
  pl_bars_t b;
  memset(&b, 0, sizeof(b));
  b.v          = v;
  b.n          = 2;
  b.K          = n;
  b.names      = names;
  b.color      = pal;
  b.n_color    = 2;
  b.own_places = 1;
  fig_chart_new(&c);
  pl_bars(&k, &c, &b);
  c.framed  = 1;
  c.las     = 1;
  c.ylim[0] = 0;
  c.ylim[1] = top;
  c.text[FIG_MAIN] = pl_split_title(mi_text("Multiple-site partition of %s", fam[1]), &s);
  c.text[FIG_YLAB] = "Dissimilarity";
  notes[0] = drawn ? mi_text("means over %d draws of %d samples", (int) pl_number(x, "n_draws"), (int) pl_number(x, "n_sites")) : "of all the samples of each level: larger with more samples";
  notes[1] = m ? mi_text("No result: %s", mi_name_list(bad, m)) : NULL;
  notes[2] = n < s.lv.of ? mi_text("the first %d of %d levels of %s", n, s.lv.of, s.lv.by ? s.lv.by : "split") : NULL;
  c.text[FIG_CAPTION] = fig_notes(notes, 3);
  partition_legend(&c, args, fam, pal);
  return fig_chart_figure(&c, &a, &d);
}


//======================================================
// Rows of level bars, their names at the left: LDA
// scores, indicators, importances, partitions.
//======================================================
// The rows of `val` (NaN: not among them), the largest first: `most` of them.
static int *largest (const double *val, int n, double most, int *kept, int *n_out) {
  double *v = pl_doubles((size_t) n);
  int     m = 0;
  for (int i = 0; i < n; i++) { v[i] = -val[i]; m += !mi_isnan(val[i]); }
  *kept  = m;
  *n_out = most < m ? (int) most : m;
  return pl_order(v, n);
}

static void rows_of (fig_chart_t *c, const char *const *names, int n) {
  double *at = pl_doubles((size_t) n);
  for (int j = 0; j < n; j++) at[j] = j + 1;
  c->ylim[0]     = 0.5;
  c->ylim[1]     = (n > 1 ? n : 1) + 0.5;
  c->no_ticks[1] = 1;
  c->text[FIG_YLAB] = "";
  c->left_names  = names;
  c->n_left      = n;
  c->left_size   = 0.8;
  c->left_more   = 0.3;
  fig_axis_names(c, 2, at, names, n, 0.8, 1, 0);
}

static void level_bars (fig_chart_t *c, const char *role, const double *v, int n, double half, const char *const *color) {
  double *w = pl_doubles(3 * (size_t) n), *y0 = w + n, *y1 = y0 + n;
  for (int j = 0; j < n; j++) { w[j] = 0; y0[j] = j + 1 - half; y1[j] = j + 1 + half; }
  if (n) fig_add(c, 0, "rect", role, 1, "x", fig_vec(w, n), "y", fig_vec(y0, n), "x1", fig_vec(v, n), "y1", fig_vec(y1, n), "fill", fig_strs(color, n), "width", mi_dbl(1), NULL);
}

static void nothing_here (fig_chart_t *c, const char *said) {
  fig_add(c, 0, "text", "note", 1, "x", mi_dbl((c->xlim[0] + c->xlim[1]) / 2), "y", mi_dbl(1), "label", mi_string(said), "size", mi_dbl(1), "font", mi_int(1), "color", mi_string(FIG_MUTED),
          "h", mi_dbl(0.5), "v", mi_dbl(MI_NA_REAL), "angle", mi_dbl(0), NULL);
}

static double rows_arg (const pl_ctx_t *k, double dflt) {
  double n = pl_count_arg(k->args, "n_features", dflt);
  if (n < 1) mi_input_error("n_features", NULL, "`n_features` must be at least 1.");
  return n;
}

typedef struct { int cls, at; double v; } lda_t;
static int cmp_lda (const void *a, const void *b) {
  const lda_t *x = (const lda_t *) a, *y = (const lda_t *) b;
  if (x->cls != y->cls) return x->cls - y->cls;
  return x->v != y->v ? (x->v > y->v) - (x->v < y->v) : x->at - y->at;
}

static void make_lefse (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  if (pl_given(k->args, "layout")) mi_input_error("layout", NULL, "`layout` is for plot_tree().");
  double         want = rows_arg(k, INFINITY), th = pl_number(x, "lda_threshold"), lim = 0;
  const mi_node *grp  = pl_need(pl_attr(x, "groups"), "groups", 0);
  const char   **g    = mi_labels(grp);
  int            n = pl_height(x), G = (int) grp->n, two = G == 2, *yes = pl_flags(x, "reject", NULL, n), all, K, *o;
  double        *lda = pl_numbers(x, "lda_score", NULL, n), *in = pl_doubles((size_t) n);
  for (int i = 0; i < n; i++) in[i] = yes[i] == 1 && mi_isfinite(lda[i]) ? lda[i] : NAN;
  o = largest(in, n, want, &all, &K);
  const char **enriched = pl_strings(x, "enriched", NULL, n), **names = pl_words(K), **pal = fig_palette(G), **fill = pl_words(K), **said = pl_strings(x, "feature", NULL, n);
  lda_t       *row = (lda_t *) mi_alloc((size_t) K + 1, sizeof(lda_t));
  int         *cls = (int *) mi_alloc((size_t) K + 1, sizeof(int));
  double      *v   = pl_doubles((size_t) K);
  for (int j = 0; j < K; j++) {
    int q = pl_find(g, G, enriched[o[j]]);
    cls[j]     = q;
    row[j].at  = j;   // (Equal ones as they come.)
    row[j].cls = two ? 0 : q;
    row[j].v   = two && q == 0 ? -lda[o[j]] : lda[o[j]];
  }
  qsort(row, (size_t) K, sizeof(lda_t), cmp_lda);
  // Clades by their own names, unless two shown share one.
  if (pl_column(x, "clade")) {
    const char **clade = pl_strings(x, "clade", NULL, n), **u, **shown = pl_words(K);
    for (int j = 0; j < K; j++) shown[j] = clade[o[j]] ? clade[o[j]] : "";
    if (pl_unique(shown, K, &u) == K) said = clade;
  }
  for (int j = 0; j < K; j++) {
    v[j]     = row[j].v;
    names[j] = said[o[row[j].at]];
    fill[j]  = cls[row[j].at] >= 0 ? pal[cls[row[j].at]] : NULL;
    lim      = fmax(lim, fabs(v[j]));
  }
  if (!mi_isnan(th)) lim = fmax(lim, th);
  c->xlim[0] = two ? -lim : 0;
  c->xlim[1] = lim;
  rows_of(c, names, K);
  const char *vs = "";
  for (int j = 0; j < G; j++) vs = mi_text("%s%s%s", vs, j ? " vs " : "", g[j]);
  c->text[FIG_MAIN]    = pl_title(x, mi_text("LDA scores of %s", pl_da_method(pl_text(x, "method"))));
  c->text[FIG_XLAB]    = "LDA score (log 10)";
  c->text[FIG_SUB]     = mi_text("%s: %d of %d %s reported", vs, all, n, pl_column(x, "clade") ? "clades" : "features");
  c->text[FIG_CAPTION] = K < all ? mi_text("Top %d shown", K) : NULL;
  pl_legend(c, 1, g, G, pal, NULL);
  c->legend.box = pal;
  if (K) level_bars(c, "scores", v, K, 0.4, fill);
  else   nothing_here(c, "No features reported");
  fig_vline(c, "guide", 0, "#B3B3B3", 1, NULL);
  if (mi_isfinite(th) && th > 0) {
    if (two) fig_vline(c, "threshold", -th, FIG_MUTED, 1, "dashed");
    fig_vline(c, "threshold", th, FIG_MUTED, 1, "dashed");
  }
}

int *pl_indicators (const mi_node *x, const mi_node *args, fig_chart_t *c, int *K, const char ***combination, const char ***set, int *n_set) {
  double       want = pl_count_arg(args, "n_features", 30), alpha = pl_number(x, "alpha");
  if (want < 1) mi_input_error("n_features", NULL, "`n_features` must be at least 1.");
  int          n = pl_height(x), all, *yes = pl_flags(x, "reject", NULL, n);
  double      *stat = pl_numbers(x, "stat", NULL, n), *in = pl_doubles((size_t) n), *id = pl_numbers(x, "combination_id", NULL, n);
  const char **comb = pl_strings(x, "combination", NULL, n);
  for (int i = 0; i < n; i++) in[i] = yes[i] == 1 && mi_isfinite(stat[i]) ? fabs(stat[i]) : NAN;
  int   *o = largest(in, n, want, &all, K), *row = (int *) mi_alloc((size_t) *K + 1, sizeof(int));
  // By combination, the largest first in each.
  lda_t *r = (lda_t *) mi_alloc((size_t) *K + 1, sizeof(lda_t));
  for (int j = 0; j < *K; j++) { r[j].cls = mi_isnan(id[o[j]]) ? INT_MAX : (int) id[o[j]]; r[j].v = -in[o[j]]; r[j].at = j; }
  qsort(r, (size_t) *K, sizeof(lda_t), cmp_lda);
  *combination = pl_words(*K);
  for (int j = 0; j < *K; j++) { row[j] = o[r[j].at]; (*combination)[j] = comb[row[j]]; }
  *n_set = pl_unique(*combination, *K, set);
  const char *cap = mi_text("Alpha = %s", plain_number(alpha)), *index = pl_text(x, "index");
  const char *nm  = is(index, "indval") ? "IndVal" : is(index, "indval_g") ? "IndVal.g" : is(index, "r") ? "r" : is(index, "r_g") ? "r.g" : NULL;
  c->text[FIG_MAIN]    = pl_title(x, nm ? mi_text("Indicator species (%s)", nm) : "Indicator species");
  c->text[FIG_SUB]     = mi_text("%d of %d features", all, n);
  c->text[FIG_CAPTION] = *K < all ? mi_text("%s; top %d shown", cap, *K) : cap;
  c->text[FIG_XLAB]    = nm ? nm : "Indicator species";
  return row;
}

static void make_indicators (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  int          K, S;
  const char **comb, **set, **names, **fill;
  int         *row = pl_indicators(x, k->args, c, &K, &comb, &set, &S);
  const char **pal = fig_palette(S > 0 ? S : 1);
  double      *stat = pl_numbers(x, "stat", row, K), *v = pl_doubles((size_t) K);
  names = pl_words(K);
  fill  = pl_words(K);
  c->xlim[0] = 0;
  c->xlim[1] = 1e-9;
  const char **feature = pl_strings(x, "feature", row, K);
  for (int j = 0; j < K; j++) {   // (The first row at the top.)
    int i = K - 1 - j, q = pl_find(set, S, comb[i]);
    v[j]     = stat[i];
    names[j] = feature[i];
    fill[j]  = q >= 0 ? pal[q] : NULL;
  }
  fig_limits(c->xlim, v, K);
  rows_of(c, names, K);
  if (K) {
    pl_legend(c, 1, set, S, pal, NULL);
    c->legend.box = pal;
    level_bars(c, "indicators", v, K, 0.4, fill);
  }
  else { c->xlim[1] = 1; nothing_here(c, "No features found"); }
  fig_vline(c, "guide", 0, "#B3B3B3", 1, NULL);
}

static void make_importance (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {   // rf_plot_importance()
  double         want = rows_arg(k, 20), lim[2] = { 0, 0 };
  const mi_node *imp  = pl_need(mi_node_get(x, "importance"), "importance", 2);
  int            n = pl_height(imp), has = pl_column(imp, "permutation") != NULL, all, K, sorted = 1, m = 0;
  double        *perm = has ? pl_numbers(imp, "permutation", NULL, n) : NULL;
  for (int i = 1; has && i < n; i++) sorted &= perm[i] <= perm[i - 1];
  const char    *which = pl_given(k->args, "importance") ? pl_choice_arg(k->args, "importance", "impurity permutation", NULL) : has && sorted ? "permutation" : "impurity";
  int            by = is(which, "permutation");
  if (by && !has) mi_input_error(NULL, NULL, "The forest has no permutation importances: grow it with `importance = 'permutation'`.");
  double        *val = by ? perm : pl_numbers(imp, "impurity", NULL, n), *err = pl_maybe(imp, by ? "permutation_sd" : "impurity_cv_sd", NULL, n), scale = by ? 1 / sqrt(pl_number(x, "n_trees")) : 1;
  int           *o = largest(val, n, want < n ? want : n, &all, &K);
  if (K < n && want > K) K = want < n ? (int) want : n;   // (Missing ones last.)
  const char   **names = pl_words(K), **feature = pl_strings(imp, "feature", NULL, n), **fill = pl_words(K);
  double        *v = pl_doubles(5 * (size_t) K), *x0 = v + K, *x1 = x0 + K, *y = x1 + K;
  for (int j = 0; j < K; j++) {   // Bottom to top.
    int    i = o[K - 1 - j];
    double e = err && mi_isfinite(err[i] * scale) ? err[i] * scale : 0, ends[2] = { val[i] - e, val[i] + e };
    v[j]     = val[i];
    names[j] = feature[i];
    fill[j]  = FIG_HIGHLIGHT;
    fig_limits(lim, ends, 2);
    if (e > 0) { x0[m] = ends[0]; x1[m] = ends[1]; y[m++] = j + 1; }
  }
  const mi_node *col = fig_colors(k->a->col, "col");
  for (int j = 0; col && j < K; j++) fill[j] = col->v.s[j % (int) col->n];
  if (!(lim[1] > lim[0])) lim[1] = lim[0] + 1;
  memcpy(c->xlim, lim, sizeof(lim));
  rows_of(c, names, K);
  c->text[FIG_MAIN]    = "Random Forest Feature Importance";
  c->text[FIG_XLAB]    = by ? "Out-of-bag permutation importance" : "Mean decrease in impurity";
  c->text[FIG_CAPTION] = by ? "Whiskers: SE over trees" : "Whiskers: SD over CV folds";
  level_bars(c, "importance", v, K, 0.35, fill);
  if (m) fig_segments_of(c, "error", x0, y, x1, y, m, FIG_MUTED, 1);
  fig_vline(c, "guide", 0, FIG_MUTED, 1, NULL);
}

static void make_hierarchical (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {   // plot_mieco_varpart_hierarchical()
  int            adj = pl_true(x, "adjusted"), percent = pl_flag_arg(k->args, "percent", 0), n = pl_height(x);
  double         all = pl_number(x, "explained"), scale = percent ? 100 / all : 1, lim[2] = { 0, 0 };
  const char    *what = adj ? "Adjusted R-squared" : "R-squared", *lc = adj ? "adjusted R-squared" : "R-squared";
  const char   **set = pl_strings(x, "set", NULL, n), **labs = pl_words(n), **pal[2] = { pl_words(n), pl_words(n) };
  double        *ind = pl_numbers(x, "individual", NULL, n), *uni = pl_numbers(x, "unique", NULL, n), *p = pl_maybe(x, "p_value", NULL, n), *v[2] = { pl_doubles((size_t) n), pl_doubles((size_t) n) }, *at = pl_doubles((size_t) n);
  const mi_node *user = pl_given(k->args, "col");
  const char    *col  = user ? pl_colors(user, 1)[0] : FIG_MUTED;
  double        *neg  = pl_doubles((size_t) n);
  for (int i = 0; i < n; i++) neg[i] = -ind[i] * scale;
  int *o = pl_order(neg, n);
  for (int j = 0; j < n; j++) {
    int i = o[n - 1 - j];   // (The largest at the top.)
    v[0][j]   = ind[i] * scale;
    v[1][j]   = uni[i] * scale;
    labs[j]   = p ? mi_text("%s (p = %s)", set[i], fig_p(p[i])) : set[i];
    at[j]     = j + 1;
    pal[0][j] = col ? fig_fade(col, 0.45) : NULL;
    pal[1][j] = col;
  }
  fig_limits(lim, v[0], n);
  fig_limits(lim, v[1], n);
  if (!(lim[1] > lim[0])) lim[1] = lim[0] + 1;
  memcpy(c->xlim, lim, sizeof(lim));
  c->ylim[0] = 0.5;
  c->ylim[1] = n + 0.5;
  c->framed  = 1;
  c->ycat    = categories(at, labs, n, 0.8);
  c->text[FIG_MAIN]    = mi_text("Hierarchical partitioning by %s", pl_varpart_how(x));
  c->text[FIG_SUB]     = mi_text("%s of all sets: %s", what, fig_num(all));
  c->text[FIG_XLAB]    = percent ? mi_text("Individual importance (%% of the %s explained)", lc) : mi_text("Individual importance (%s)", lc);
  c->text[FIG_YLAB]    = "";
  c->text[FIG_CAPTION] = mi_text("Inner bars: unique fractions; %d samples%s", (int) pl_number(x, "n"),
                                 pl_attr(x, "n_perm_test") ? mi_text("; p-values from %d permutations", (int) pl_number(x, "n_perm_test")) : "");
  level_bars(c, "individual", v[0], n, 0.35, pal[0]);
  level_bars(c, "unique",     v[1], n, 0.15, pal[1]);
  fig_vline(c, "guide", 0, FIG_MUTED, 1, NULL);
}


const pl_plot_t PLOTS_BAR[] = {
  { "test mrpp permdisp procrustes_test coinertia mirkat nodf_test", "null", make_null, NULL },
  { "network_random",                    "null",      NULL,              draw_random },
  { "mrpp",                              "bar",       make_mrpp,         NULL },
  { "permdisp",                          "bar",       make_permdisp,     NULL },
  { "mirkat",                            "bar",       make_mirkat,       NULL },
  { "decontam decontam_not",             "histogram", make_scores,       NULL },
  { "assoc_rmt",                         "histogram", make_spacings,     NULL },
  { "assembly icamp stochasticity_ratio", "bar",      NULL,              draw_shares },
  { "source",                            "bar",       make_source,       NULL },
  { "types",                             "bar",       make_types,        NULL },
  { "dbmem",                             "bar",       make_dbmem,        NULL },
  { "beta_partition_multi",              "partition", NULL,              draw_multi },
  { "lefse",                             "bar",       make_lefse,        NULL },
  { "indicator_species",                 "bar",       make_indicators,   NULL },
  { "random_forest",                     "bar",       make_importance,   NULL },
  { "varpart_hierarchical",              "bar",       make_hierarchical, NULL },
  { NULL, NULL, NULL, NULL }
};
