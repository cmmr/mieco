// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The curves of results (figure.h, plot.h): rarefaction, extrapolation and
// accumulation; power; ROC and precision-recall; paths and tuning of models;
// responses in time and along gradients; correlograms. Ported from mieco's own R
// code: the plot_mieco_*() functions of the files that make the results, named
// here.

#include "plot.h"
#include "stats.h"
#include "text_table.h"

#define NAVY       "#000080"
#define ROYALBLUE3 "#3A5FCD"
#define LIGHTBLUE3 "#9AC0CD"

static int is (const char *a, const char *b) { return a && b && strcmp(a, b) == 0; }

static const char *const *names_of (const mi_node *x) {
  const mi_node *nm = x ? mi_node_attr(x, "names") : NULL;
  return nm && nm->type == MI_T_STRING ? nm->v.s : NULL;
}

static const char *const *levels_of (const mi_node *x, int *n) {
  const mi_node *l = x ? mi_node_attr(x, "levels") : NULL;
  *n = l && l->type == MI_T_STRING ? (int) l->n : 0;
  return *n ? l->v.s : NULL;
}

static const int *shapes (int shape) {
  int *s = (int *) mi_alloc(1, sizeof(int));
  *s = shape;
  return s;
}

// A legend of lines, all of one kind, and perhaps points on them.
static void line_legend (fig_chart_t *c, int side, const char *const *labels, int n, const char *const *color, const char *title, double width, int shape) {
  if (!n) return;
  const char **dash = pl_words(n);
  for (int j = 0; j < n; j++) dash[j] = "solid";
  pl_legend(c, side, labels, n, color, title);
  c->legend.dash  = dash;
  c->legend.width = width;
  if (shape != MI_NA_INT) { c->legend.shape = shapes(shape); c->legend.n_shape = 1; }
}

static const char *user_dash (const pl_ctx_t *k) { return fig_dash(k->a->lty, "solid"); }

static void draw_line (fig_chart_t *c, const pl_ctx_t *k, const char *role, const double *x, const double *y, int n, const char *color, double width) {
  const char *dash = user_dash(k);
  if (dash) fig_line_of(c, role, x, y, n, color, width, dash);
}

static const char *plain_number (double v) { return fig_format(&v, 1)[0]; }   // format(v)


//======================================================
// The x axis of a curve against depth (plot_curve_x()).
//======================================================
typedef struct { double *x; char *within; int root; } along_t;

static along_t curve_x (pl_ctx_t *k, fig_chart_t *c, const double *x, int n) {
  const char    *scale = pl_choice_arg(k->args, "x_scale", "linear log sqrt", "linear");
  const mi_node *most  = pl_given(k->args, "x_max");
  double         hi, lo = INFINITY, top = -INFINITY;
  if (most && (!mi_one_number(most, &hi) || !(hi > 0))) mi_input_error("x_max", NULL, "`x_max` must be NULL or a single number greater than 0.");
  int     lg = is(scale, "log");
  along_t a  = { pl_doubles((size_t) n), (char *) mi_alloc((size_t) n + 1, 1), is(scale, "sqrt") };
  for (int i = 0; i < n; i++) if (mi_isfinite(x[i]) && (!lg || x[i] > 0)) { lo = fmin(lo, x[i]); top = fmax(top, x[i]); }
  if (!(top >= lo)) mi_input_error("x_scale", NULL, "`x` has no values to draw on this axis.");
  if (!most) hi = top;
  if (!most && hi <= lo && k->one) hi = lo + 1;   // One point: the other panels' curves give the axis.
  if (hi <= lo) mi_input_error("x_max", NULL, "`x_max` must be above the smallest x value drawn (%s).", plain_number(lo));
  for (int i = 0; i < n; i++) {
    int ok = mi_isfinite(x[i]) && (!lg || x[i] > 0);
    double v = fmax(x[i], 0);
    a.within[i] = ok && x[i] <= hi;
    a.x[i]      = !ok ? NAN : a.root ? sqrt(v) : v;
  }
  c->xlim[0] = a.root ? sqrt(lo) : lo;
  c->xlim[1] = a.root ? sqrt(hi) : hi;
  c->log[0]  = lg;
  if (a.root) {
    int          m, j = 0;
    double      *t = fig_pretty(lo, hi, 5, &m), *at = pl_doubles((size_t) m);
    for (int i = 0; i < m; i++) if (t[i] >= lo && t[i] <= hi) t[j++] = t[i];
    for (int i = 0; i < j; i++) at[i] = sqrt(t[i]);
    c->no_ticks[0] = 1;
    fig_axis_at(c, 1, at, fig_format(t, j), j);
  }
  return a;
}


//======================================================
// rarefaction_curve()
//======================================================
typedef struct { double key, x, y; } at_key_t;
static int cmp_key (const void *a, const void *b) {
  double x = ((const at_key_t *) a)->key, y = ((const at_key_t *) b)->key;
  return (x > y) - (x < y);
}

// A label at the plot's top, to the right of x.
typedef struct { double x; const char *label, *color; } flag_t;
static void paint_flag (fig_t *f, const void *ctx) {
  const flag_t *l = (const flag_t *) ctx;
  double        y = f->usr[3] - 0.03 * (f->usr[3] - f->usr[2]);
  if (f->log[1]) y = pow(10, y);
  fig_beside_now(f, "labels", &l->x, &y, &l->label, 1, 4, 0.8, 1, &l->color, 1);
}

static void make_rarefaction (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {

  int            side = pl_legend_arg(mi_node_get(k->args, "legend")), all = pl_height(x);
  const char    *by = pl_choice_arg(k->args, "by", "depth coverage completeness", "depth"), *id, **have, **metric = pl_strings(x, "metric", NULL, all);
  const mi_node *want = pl_given(k->args, "metric"), *depth = pl_given(k->args, "depth"), *tot = pl_attr(x, "totals"), *user = pl_given(k->args, "col");
  int            n_have = pl_unique(metric, all, &have), cover = is(by, "coverage"), whole = is(by, "completeness"), n = tot ? (int) tot->n : 0;
  double         planned = NAN;
  if (!n_have) mi_input_error("x", NULL, "`x` has no rows: there is nothing to draw.");
  if (!want) id = have[0];
  else {
    id = mi_match_metric(want, "alpha");
    if (pl_find(have, n_have, id) < 0) {
      const char *said = "";
      for (int j = 0; j < n_have; j++) said = mi_text("%s%s\"%s\"", said, j ? ", " : "", have[j]);
      mi_input_error("metric", NULL, "`metric = \"%s\"` is not in `x`, which has %s.", mi_labels(want)[0], said);
    }
  }
  if (depth) {
    if (cover) mi_input_error("depth", NULL, "`depth` marks a depth on the x axis, which is coverage here; use by = \"depth\" or \"completeness\".");
    if (!mi_one_number(depth, &planned) || !(planned >= 0)) mi_input_error("depth", NULL, "`depth` must be a single number of at least 0, or NULL.");
  }

  const char *const *labs = names_of(tot);
  int           *row, m = pl_rows(x, "metric", id, &row), unnamed = labs != NULL;
  for (int i = 0; i < n && unnamed; i++) unnamed = is(labs[i], mi_text("%d", i + 1));
  const char   **sample = pl_strings(x, "sample", row, m);
  double        *deep = pl_numbers(x, "depth", row, m), *cov = pl_numbers(x, "coverage", row, m), *yv = whole ? cov : pl_numbers(x, "value", row, m);
  int           *sam;
  (void) mi_match_names(sample, m, labs, n, &sam);
  const char    *name = mi_metric_name(id), *average = pl_text(x, "average");
  const mi_node *analytic = pl_attr(x, "analytic");
  if (!name) name = id;
  int exact = analytic && analytic->type == MI_T_STRING && pl_find(analytic->v.s, (int) analytic->n, id) >= 0, times = (int) pl_number(x, "times");
  c->text[FIG_MAIN]    = whole ? "Sample Completeness Curves" : mi_text("Rarefaction Curves of %s", name);
  c->text[FIG_CAPTION] = whole || exact ? "Expected values" : mi_text("%s of %d rarefaction%s", pl_capital(average ? average : ""), times, times == 1 ? "" : "s");
  c->text[FIG_XLAB]    = cover ? "Sample Coverage" : "Depth";
  c->text[FIG_YLAB]    = whole ? "Sample Coverage" : name;
  along_t a = curve_x(k, c, cover ? cov : deep, m);
  fig_limits_none(c->ylim);
  for (int i = 0; i < m; i++) if (a.within[i]) fig_limits(c->ylim, yv + i, 1);

  // The samples' colours.
  pl_groups_t  g;
  pl_look_t    look;
  const char **color;
  memset(&g, 0, sizeof(g));
  if (k->groups) g = *k->groups;
  else {
    const mi_node   *data = pl_given(k->args, "data");
    mi_formula_err_t err = { 0 };
    if (pl_groups(NULL, unnamed ? NULL : labs, n, pl_given(k->args, "groups"), data, &g, &err)) mi_formula_raise(&err);
    if (g.values) pl_as_categories(&g);
    pl_used(&g, NULL, n);
  }
  memset(&look, 0, sizeof(look));
  if (g.code) { pl_look(&g, n, user, NULL, k->d, &look); color = look.color; }
  else color = pl_colors(user ? user : mi_string(FIG_MUTED), n);
  if (g.code) line_legend(c, side, look.legend, look.n_legend, look.legend_color, g.title, 3, MI_NA_INT);

  double       lwd = fig_user_number(k->a->lwd, 1), *v = pl_doubles(2 * (size_t) m), *w = v + m;
  int         *first, *next = (int *) mi_alloc((size_t) m + 1, sizeof(int)), *last = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  first = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  for (int s = 0; s < n; s++) first[s] = -1;
  char *begins = (char *) mi_alloc((size_t) m + 1, 1);
  for (int i = 0; i < m; i++) {
    int s = sam[i];
    next[i]   = -1;
    begins[i] = 0;
    if (s < 0) continue;
    if (first[s] < 0) { first[s] = i; begins[i] = 1; } else next[last[s]] = i;
    last[s] = i;
  }
  for (int i = 0; i < m; i++) if (begins[i]) {
    int q = 0;
    for (int j = i; j >= 0; j = next[j]) { v[q] = a.x[j]; w[q++] = yv[j]; }
    draw_line(c, k, "samples", v, w, q, color[sam[i]], lwd);
  }

  // Each group's median curve: at every depth that two of its samples have.
  if (g.code) {
    at_key_t *p = (at_key_t *) mi_alloc((size_t) m + 1, sizeof(at_key_t));
    double   *work = pl_doubles(3 * (size_t) m), *px = work + m, *py = px + m;
    for (int l = 0; l < g.n_levels; l++) {
      if (g.used && !g.used[l]) continue;
      int q = 0, ns = 0, z = 0;
      for (int s = 0; s < n; s++) ns += first[s] >= 0 && g.code[s] == l;
      for (int i = 0; i < m; i++) if (sam[i] >= 0 && g.code[sam[i]] == l && !mi_isnan(a.x[i])) { p[q].key = cover ? deep[i] : a.x[i]; p[q].x = a.x[i]; p[q++].y = yv[i]; }
      qsort(p, (size_t) q, sizeof(p[0]), cmp_key);
      for (int i = 0, j; i < q; i = j) {
        for (j = i; j < q && p[j].key == p[i].key; j++) { px[j - i] = p[j].x; py[j - i] = p[j].y; }
        if (ns > 1 && j - i < 2) continue;
        v[z]   = mi_median(px, j - i, 0, work);
        w[z++] = mi_median(py, j - i, 0, work);
      }
      if (z && look.pal) fig_line_of(c, "median", v, w, z, look.pal[l], 3 * lwd, NULL);
    }
  }

  // A planned depth, and the samples it keeps.
  if (depth) {
    int     kept = 0;
    double  at = a.root ? sqrt(planned) : planned, *total = pl_doubles((size_t) n);
    flag_t *l = (flag_t *) mi_alloc(1, sizeof(flag_t));
    for (int i = 0; i < n; i++) { total[i] = mi_is_numeric(tot) ? mi_doubles(tot)[i] : NAN; kept += total[i] >= planned; }
    l->x     = at;
    l->label = mi_text("%d of %d samples", kept, n);
    l->color = FIG_HIGHLIGHT;
    fig_vline(c, "depth", at, FIG_HIGHLIGHT, 1, "dashed");
    fig_paint(c, 0, paint_flag, l);
  }
}


//======================================================
// hill_extrapolation()
//======================================================
static void make_extrapolation (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {

  static const char *const DIVERSITY[] = { "Species richness", "Shannon diversity", "Simpson diversity" };
  int            side = pl_legend_arg(mi_node_get(k->args, "legend")), inc = pl_true(x, "incidence"), all;
  const char    *by = pl_choice_arg(k->args, "by", "depth size completeness coverage", "depth"), *who = inc ? "group" : "sample", *deep = inc ? "units" : "depth";
  const mi_node *size = mi_node_get(x, "size"), *info = mi_node_get(x, "info"), *want = pl_given(k->args, "samples"), *q_arg = pl_given(k->args, "q"), *user = pl_given(k->args, "col");
  if (is(by, "size")) by = "depth";
  int     cover = is(by, "coverage"), whole = is(by, "completeness");
  double *qs = pl_numbers(size, "q", NULL, all = pl_height(size)), q;
  if (!all) mi_input_error("x", NULL, "`x` has no rows: there is nothing to draw.");
  q = qs[0];
  if (q_arg) {
    int has = 0;
    if (mi_one_number(q_arg, &q)) for (int i = 0; i < all; i++) has |= qs[i] == q;
    if (!has) {
      const char *said = "";
      for (int i = 0; i < all; i++) {
        int new_one = 1;
        for (int j = 0; j < i && new_one; j++) new_one = qs[j] != qs[i];
        if (new_one) said = mi_text("%s%s%s", said, *said ? ", " : "", mi_as_character(qs[i]));
      }
      mi_input_error("q", NULL, "`q` must be one of %s, the orders in `x`.", said);
    }
  }
  int          n_lab = pl_height(info), n_keep = 0, K;
  const char **labs = pl_strings(info, who, NULL, n_lab), **keep = labs, **of_size = pl_strings(size, who, NULL, all);
  n_keep = n_lab;
  if (want) {
    int bad = 0;
    keep   = pl_words((int) want->n);
    n_keep = 0;
    for (size_t j = 0; j < want->n; j++) {
      double v = mi_is_numeric(want) ? mi_doubles(want)[j] : NAN;
      const char *s = mi_is_numeric(want) ? v >= 1 && v < n_lab + 1.0 ? labs[(int) v - 1] : NULL : mi_labels(want)[j];
      if (!s || pl_find(labs, n_lab, s) < 0) { bad = 1; break; }
      if (pl_find(keep, n_keep, s) < 0) keep[n_keep++] = s;
    }
    if (bad) mi_input_error("samples", NULL, "`samples` must name samples of `x`, or give their positions.");
  }
  const char **drawn = pl_words(n_keep);
  int         *has, m = 0;
  (void) mi_match_names(keep, n_keep, of_size, all, &has);
  for (int j = 0; j < n_keep; j++) if (has[j] >= 0) drawn[m++] = keep[j];
  if (!m) mi_input_error(NULL, NULL, "None of the samples has any rows to draw.");
  const char *const *keys = drawn;
  K = m;
  if (inc) keys = pl_keys(k, drawn, m, &K);
  const char **cols = pl_colors(user, K);

  const mi_node *tab = cover ? mi_node_get(x, "coverage") : size;
  int            rows = pl_height(tab), n = 0, *row = (int *) mi_alloc((size_t) rows + 1, sizeof(int)), *of;
  double        *tq = pl_numbers(tab, "q", NULL, rows), *td = pl_numbers(tab, deep, NULL, rows);
  const char   **ts = pl_strings(tab, who, NULL, rows);
  (void) mi_match_names(ts, rows, drawn, m, &of);
  for (int i = 0; i < rows; i++) if (tq[i] == q && of[i] >= 0 && mi_isfinite(td[i])) row[n++] = i;
  double *xv = pl_numbers(tab, cover ? "coverage" : deep, row, n), *yv = pl_numbers(tab, whole ? "coverage" : "estimate", row, n);
  double *lo = pl_numbers(tab, whole ? "coverage_lower" : "lower", row, n), *hi = pl_numbers(tab, whole ? "coverage_upper" : "upper", row, n);
  const char **how = pl_strings(tab, "method", row, n), **whose = pl_strings(tab, who, row, n);
  int    any_lo = 0, any_hi = 0;
  for (int i = 0; i < n; i++) { any_lo |= mi_isfinite(lo[i]); any_hi |= mi_isfinite(hi[i]); }
  int    bands = any_lo && any_hi;

  c->text[FIG_MAIN]    = whole ? "Sample Completeness Curves" : cover ? "Coverage-based Rarefaction and Extrapolation" : "Sample-size-based Rarefaction and Extrapolation";
  c->text[FIG_CAPTION] = bands ? mi_text("Bands: %g%% confidence intervals", 100 * pl_number(x, "conf_level")) : NULL;
  c->text[FIG_XLAB]    = cover ? "Sample Coverage" : inc ? "Number of sampling units" : "Depth";
  c->text[FIG_YLAB]    = whole ? "Sample Coverage" : q >= 0 && q < 3 ? DIVERSITY[(int) q] : NULL;
  along_t a = curve_x(k, c, xv, n);
  fig_limits_none(c->ylim);
  for (int i = 0; i < n; i++) if (a.within[i]) { fig_limits(c->ylim, yv + i, 1); if (bands) { fig_limits(c->ylim, lo + i, 1); fig_limits(c->ylim, hi + i, 1); } }
  if (K <= 10 && (inc || !k->one)) line_legend(c, side, keys, K, cols, NULL, 2, MI_NA_INT);

  double  lwd = fig_user_number(k->a->lwd, 2), *v = pl_doubles(6 * (size_t) n), *w = v + n, *bx = w + n, *bl = bx + n, *bh = bl + n, *sx = bh + n;
  int    *j = (int *) mi_alloc((size_t) n + 1, sizeof(int)), *key;
  (void) mi_match_names(whose, n, keys, K, &key);
  for (int g = 0; g < K; g++) {
    int nj = 0, nb = 0;
    for (int i = 0; i < n; i++) if (key[i] == g) { sx[nj] = a.x[i]; j[nj++] = i; }
    if (!nj) continue;
    int *o = pl_order(sx, nj);
    if (bands) {
      for (int i = 0; i < nj; i++) { int r = j[o[i]]; if (mi_isfinite(lo[r]) && mi_isfinite(hi[r])) { bx[nb] = a.x[r]; bl[nb] = lo[r]; bh[nb++] = hi[r]; } }
      if (nb > 1) fig_band(c, "interval", bx, bl, bh, nb, fig_fade(cols[g], 0.2));
    }
    for (int part = 0; part < 3; part++) {
      static const char *const NOT[] = { "extrapolation", "rarefaction" };
      int z = 0;
      for (int i = 0; i < nj; i++) {
        int r = j[o[i]], take = part < 2 ? !is(how[r], NOT[part]) : is(how[r], "observed");
        if (take) { v[z] = a.x[r]; w[z++] = yv[r]; }
      }
      if (part < 2 ? z > 1 : z > 0) {
        if (part < 2) fig_line_of(c, "samples", v, w, z, cols[g], lwd, part ? "dashed" : NULL);
        else          fig_dots(c, "observed", v, w, z, 19, 1, cols[g], 1);
      }
    }
  }
}


//======================================================
// species_accumulation(), species_pool_accumulation()
//======================================================
void pl_accumulation_text (const mi_node *x, fig_chart_t *c) {   // sa_plot_labels()
  const char *acc = pl_text(x, "accumulator");
  double      n   = pl_number(x, "n_perm");
  c->text[FIG_MAIN]    = "Species Accumulation Curve";
  c->text[FIG_XLAB]    = "Samples";
  c->text[FIG_YLAB]    = "Features";
  c->text[FIG_CAPTION] = is(acc, "exact") ? "Exact (expected over all orders)" : is(acc, "random") ? mi_text("Random (%d order%s)", (int) n, n == 1 ? "" : "s")
    : is(acc, "collector") ? "Collector" : is(acc, "coleman") ? "Coleman" : is(acc, "rarefaction") ? "Rarefaction of pooled reads" : NULL;
}

void pl_accumulation_check (const mi_node *x, const pl_ctx_t *k) {
  double         ci;
  const mi_node *a = mi_node_get(k->args, "ci");
  (void) pl_legend_arg(mi_node_get(k->args, "legend"));
  if (a && (!mi_one_number(a, &ci) || !(ci >= 0))) mi_input_error("ci", NULL, "`ci` must be a single number of at least 0.");
  if (!pl_height(x)) mi_input_error("x", NULL, "`x` has no rows: there is nothing to draw.");
}

static void make_accumulation (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  pl_accumulation_check(x, k);
  int            side = pl_legend_arg(mi_node_get(k->args, "legend")), n = pl_height(x), K = 1, n_lev;
  const mi_node *grp = pl_column(x, "group"), *user = pl_given(k->args, "col");
  double         ci = 2, *sites = pl_numbers(x, "sites", NULL, n), *y = pl_numbers(x, "richness", NULL, n), *sd = pl_maybe(x, "sd", NULL, n);
  const char    *const *lev = NULL;
  int           *of = NULL;
  if (mi_node_get(k->args, "ci")) (void) mi_one_number(mi_node_get(k->args, "ci"), &ci);
  if (grp) { lev = levels_of(grp, &n_lev); lev = pl_keys(k, lev, n_lev, &K); (void) mi_match_names(pl_strings(x, "group", NULL, n), n, lev, K, &of); }
  const char **cols = pl_colors(user, K);
  double      *v = pl_doubles(5 * (size_t) n), *w = v + n, *lo = w + n, *hi = lo + n;
  fig_limits_none(c->xlim);
  fig_limits_none(c->ylim);
  fig_limits(c->xlim, sites, n);
  fig_limits(c->ylim, y, n);
  for (int i = 0; i < n; i++) { if (!sd || !mi_isfinite(sd[i])) { if (!sd) sd = pl_doubles((size_t) n); sd[i] = 0; } }
  if (ci > 0) for (int i = 0; i < n; i++) { double a = y[i] - ci * sd[i], b = y[i] + ci * sd[i]; fig_limits(c->ylim, &a, 1); fig_limits(c->ylim, &b, 1); }
  pl_accumulation_text(x, c);
  if (grp) line_legend(c, side, lev, K, cols, NULL, 2, MI_NA_INT);
  double lwd = fig_user_number(k->a->lwd, 2);
  for (int g = 0; g < K; g++) {
    int m = 0, varies = 0;
    for (int i = 0; i < n; i++) if (!of || of[i] == g) { v[m] = sites[i]; w[m] = y[i]; lo[m] = y[i] - ci * sd[i]; hi[m++] = y[i] + ci * sd[i]; varies |= sd[i] > 0; }
    if (!m) continue;
    if (ci > 0 && m > 1 && varies) fig_band(c, "interval", v, lo, hi, m, fig_fade(cols[g], 0.2));
    if (m > 1) fig_line_of(c, "curve", v, w, m, cols[g], lwd, NULL);
    else       fig_dots(c, "curve", v, w, m, 19, 1, cols[g], 1);
  }
}

static void make_pool (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  int            side = pl_legend_arg(mi_node_get(k->args, "legend")), all = pl_height(x), n_have, n_lev, n = 0, *row = (int *) mi_alloc((size_t) all + 1, sizeof(int));
  const mi_node *grp = pl_column(x, "group"), *want = pl_given(k->args, "estimators"), *user = pl_given(k->args, "col");
  if (!all) mi_input_error("x", NULL, "`x` has no rows: there is nothing to draw.");
  const char *const *have = levels_of(pl_column(x, "estimator"), &n_have), **est = pl_strings(x, "estimator", NULL, all), **of = grp ? pl_strings(x, "group", NULL, all) : NULL;
  const char        *only = NULL;
  if (grp) { const char *const *lev = levels_of(grp, &n_lev); only = lev[pl_accumulation_group(k->args, lev, n_lev)]; }
  const char **use = pl_words(want ? (int) want->n : n_have);
  int          K = 0, bad = want && (want->type != MI_T_STRING || !want->n);
  for (int j = 0; j < (want ? (int) want->n : n_have) && !bad; j++) {
    const char *s = want ? want->v.s[j] : have[j];
    bad = !s || pl_find(have, n_have, s) < 0;
    if (!bad && pl_find(use, K, s) < 0) use[K++] = s;
  }
  if (bad) {
    const char *said = "";
    for (int j = 0; j < n_have; j++) said = mi_text("%s%s\"%s\"", said, j ? ", " : "", have[j]);
    mi_input_error("estimators", NULL, "`estimators` must be some of %s.", said);
  }
  for (int i = 0; i < all; i++) if ((!only || is(of[i], only)) && est[i] && pl_find(use, K, est[i]) >= 0) row[n++] = i;
  if (!n) mi_input_error(NULL, NULL, "There are no rows to draw."); // # nocov: every group with rows has every estimator
  double      *sites = pl_numbers(x, "sites", row, n), *y = pl_numbers(x, "mean", row, n), *lo = pl_numbers(x, "lower", row, n), *hi = pl_numbers(x, "upper", row, n);
  const char **cols = pl_colors(user, K);
  est = pl_strings(x, "estimator", row, n);
  fig_limits_none(c->xlim);
  fig_limits_none(c->ylim);
  fig_limits(c->xlim, sites, n);
  fig_limits(c->ylim, y, n);
  fig_limits(c->ylim, lo, n);
  fig_limits(c->ylim, hi, n);
  c->text[FIG_MAIN]    = "Accumulated Species Pool Estimates";
  c->text[FIG_CAPTION] = pl_attr(x, "n_perm") ? mi_text("Mean of %d orders; bands: %g%% of orders", (int) pl_number(x, "n_perm"), 100 * pl_number(x, "conf_level")) : NULL;
  c->text[FIG_XLAB]    = "Samples";
  c->text[FIG_YLAB]    = "Features";
  line_legend(c, side, use, K, cols, NULL, 2, MI_NA_INT);
  double lwd = fig_user_number(k->a->lwd, 2), *v = pl_doubles(3 * (size_t) n), *w = v + n, *u = w + n;
  for (int g = 0; g < K; g++) {
    int m = 0;
    for (int i = 0; i < n; i++) if (is(est[i], use[g]) && mi_isfinite(lo[i]) && mi_isfinite(hi[i])) { v[m] = sites[i]; w[m] = lo[i]; u[m++] = hi[i]; }
    if (m > 1) fig_band(c, "interval", v, w, u, m, fig_fade(cols[g], 0.15));
    m = 0;
    for (int i = 0; i < n; i++) if (is(est[i], use[g]) && mi_isfinite(y[i])) { v[m] = sites[i]; w[m++] = y[i]; }
    if (m > 1)  fig_line_of(c, "curve", v, w, m, cols[g], lwd, NULL);
    else if (m) fig_dots(c, "curve", v, w, m, 19, 1, cols[g], 1);
  }
}

int pl_accumulation_group (const mi_node *args, const char *const *lev, int n) {   // sa_plot_group()
  const mi_node *g = pl_given(args, "group");
  double         v;
  if (!g) return 0;
  int at = mi_one_number(g, &v) ? (int) v - 1 : g->n == 1 && mi_labels(g)[0] ? pl_find(lev, n, mi_labels(g)[0]) : -1;
  if (at < 0 || at >= n) {
    const char *said = "";
    for (int j = 0; j < n; j++) said = mi_text("%s%s\"%s\"", said, j ? ", " : "", lev[j]);
    mi_input_error("group", NULL, "`group` must be one of %s, or its position.", said);
  }
  return at;
}


//======================================================
// The power of a design (plot_mieco_power()).
//======================================================
static const char *effect_label (const mi_node *x) {   // power_effect_label()
  const mi_node *w2 = pl_attr(x, "omega_squared"), *es = pl_attr(x, "effect_size"), *phi = pl_attr(x, "phi");
  const char    *type = pl_text(x, "effect_type");
  if (w2 && mi_is_numeric(w2) && w2->n == 1) return mi_text("pilot omega^2 = %s", pl_num(mi_doubles(w2)[0], 3));
  if (es && mi_is_numeric(es) && es->n == 1 && type) return mi_text("%s = %s", is(type, "cohen_d") ? "d" : "f", pl_num(mi_doubles(es)[0], 3));
  if (phi && mi_is_numeric(phi) && phi->n == 1) return mi_text("pilot modified Cramer's phi = %s", pl_num(mi_doubles(phi)[0], 3));
  return NULL;
}

static void make_power (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  int            side = pl_legend_arg(mi_node_get(k->args, "legend")), n = pl_height(x), K = 1, n_lev = 1, sized = pl_column(x, "size") != NULL, *of = NULL;
  const mi_node *user = pl_given(k->args, "col"), *es = pl_attr(x, "effect_size"), *req = pl_attr(x, "size_required");
  if (!n) mi_input_error("x", NULL, "`x` has no rows: there is nothing to draw.");
  double      *xs = pl_numbers(x, sized ? "size" : "n_total", NULL, n), *y = pl_numbers(x, "power", NULL, n), *lo = pl_maybe(x, "lower", NULL, n), *hi = pl_maybe(x, "upper", NULL, n);
  double       alpha = pl_number(x, "alpha"), target = pl_number(x, "power_target");
  const char **metric = pl_column(x, "metric") ? pl_strings(x, "metric", NULL, n) : NULL, **lev = pl_words(1);
  lev[0] = "all";
  if (metric) n_lev = pl_unique(metric, n, &lev);
  const char *const *keys = pl_keys(k, lev, n_lev, &K);
  if (metric) (void) mi_match_names(metric, n, keys, K, &of);
  const char **cols = pl_colors(user, K);
  const char  *sub = effect_label(x);
  if (!sub && es && K > 1) {
    sub = is(pl_text(x, "effect_type"), "cohen_d") ? "d: " : "f: ";
    // (paste0() recycles the shorter of the two.)
    int m = K > (int) es->n ? K : (int) es->n;
    for (int j = 0; j < m && es->n; j++) sub = mi_text("%s%s%s %s", sub, j ? ", " : "", keys[j % K], pl_num(mi_doubles(es)[(size_t) j % es->n], 3));
  }
  fig_limits_none(c->xlim);
  fig_limits(c->xlim, xs, n);
  c->text[FIG_MAIN] = pl_title(x, "Power");
  c->text[FIG_SUB]  = sub;
  c->text[FIG_XLAB] = sized ? "Samples per group" : "Samples in all";
  c->text[FIG_YLAB] = "Power";
  if (K > 1) line_legend(c, side, keys, K, cols, NULL, 1, 19);
  if (!mi_isnan(alpha))  fig_hline(c, "alpha", alpha, FIG_MUTED, 1, "dashed");
  if (!mi_isnan(target)) fig_hline(c, "target", target, FIG_MUTED, 1, "dotted");
  double lwd = fig_user_number(k->a->lwd, 2), *v = pl_doubles(5 * (size_t) n), *w = v + n, *a = w + n, *b = a + n, *s = b + n;
  for (int g = 0; g < K; g++) {
    int m = 0, *j = (int *) mi_alloc((size_t) n + 1, sizeof(int)), any = 0;
    for (int i = 0; i < n; i++) if (!of || of[i] == g) { s[m] = xs[i]; j[m++] = i; }
    if (!m) continue;
    int *o = pl_order(s, m);
    for (int i = 0; i < m; i++) { int r = j[o[i]]; v[i] = xs[r]; w[i] = y[r]; a[i] = lo ? lo[r] : NAN; b[i] = hi ? hi[r] : NAN; any |= mi_isfinite(a[i]); }
    if (m > 1 && any) fig_band(c, "interval", v, a, b, m, fig_fade(cols[g], 0.2));
    fig_line_of(c, "curve", v, w, m, cols[g], lwd, NULL);
    fig_dots(c, "curve", v, w, m, 19, 1, cols[g], 1);
    if (!mi_isnan(target) && req && mi_is_numeric(req) && (int) req->n > g && sized) {
      double r = mi_doubles(req)[g];
      if (!mi_isfinite(r)) continue;
      fig_vline(c, "size", r, cols[g], 1, "dotted");
      fig_dots(c, "size", &r, &target, 1, 4, 1.5, cols[g], 2);
    }
  }
}


//======================================================
// random_forest(): ROC, precision-recall, tuning
//======================================================
static double curve_area (const double *x, const double *y, int n) {   // rf_auc()
  double s = 0;
  if (n < 2) return MI_NA_REAL;
  for (int i = 0; i < n; i++) if (mi_isnan(x[i]) || mi_isnan(y[i])) return MI_NA_REAL;
  for (int i = 1; i < n; i++) s += (x[i] - x[i - 1]) * (y[i] + y[i - 1]) / 2;
  return s;
}
static double average_precision (const double *r, const double *p, int n) {   // rf_ap()
  double s = 0;
  for (int i = 0; i < n; i++) if (mi_isnan(r[i])) return MI_NA_REAL;
  for (int i = n - 1; i > 0; i--) s += (r[i] - r[i - 1]) * p[i];
  return s > 0 ? s : 0;
}

typedef struct { int n; const char *name; double *x, *y, area; } roc_t;   // One curve.
static roc_t one_curve (const mi_node *tab, const char *name, int roc) {
  int  *row;
  roc_t c;
  c.n    = pl_rows(tab, "class", name, &row);
  c.name = name;
  c.x    = pl_numbers(tab, roc ? "fpr" : "recall", row, c.n);
  c.y    = pl_numbers(tab, roc ? "tpr" : "precision", row, c.n);
  c.area = roc ? curve_area(c.x, c.y, c.n) : average_precision(c.x, c.y, c.n);
  return c;
}
static int curve_names (const mi_node *tab, const char ***out) { int n = pl_height(tab); return pl_unique(pl_strings(tab, "class", NULL, n), n, out); }

static void unit_square (fig_chart_t *c, const char *xlab, const char *ylab) {
  c->xlim[0] = c->ylim[0] = 0;
  c->xlim[1] = c->ylim[1] = 1;
  c->text[FIG_XLAB] = xlab;
  c->text[FIG_YLAB] = ylab;
}

static void curve_legend (fig_chart_t *c, const char *const *labels, const char *const *color, const char *const *dash, int n, const char *title) {
  pl_legend(c, 1, labels, n, color, title);
  c->legend.dash  = dash;
  c->legend.width = 2;
}

// plot_pr_curves(), also of coda_lasso().
static void pr_curves (const mi_node *tab, const char *main, const char *sub, const char *caption, fig_chart_t *c) {
  const char   **name, **cols, **dash, **labs;
  int            n = curve_names(tab, &name), K = 0;
  const mi_node *prev = pl_attr(tab, "prevalence");
  for (int j = 0; j < n; j++) K += !is(name[j], "micro");
  const char   **pal = fig_palette(K > 0 ? K : 1);
  cols = pl_words(n);
  dash = pl_words(n);
  labs = pl_words(n);
  roc_t *cv = (roc_t *) mi_alloc((size_t) n + 1, sizeof(roc_t));
  for (int j = 0, q = 0; j < n; j++) {
    int micro = is(name[j], "micro");
    cv[j]   = one_curve(tab, name[j], 0);
    cols[j] = micro ? NAVY : K == 1 ? FIG_HIGHLIGHT : pal[q];
    dash[j] = micro ? "dotted" : "solid";
    labs[j] = mi_text("%s (AP = %s)", micro ? "micro-average" : name[j], pl_num(cv[j].area, 3));
    q += !micro;
  }
  unit_square(c, "Recall", "Precision");
  c->text[FIG_MAIN]    = main;
  c->text[FIG_SUB]     = sub;
  c->text[FIG_CAPTION] = mi_text("%s. Dashed: %s (a random classifier's precision)", caption, K == 1 ? "the prevalence" : "each class's prevalence");
  curve_legend(c, labs, cols, dash, n, NULL);
  for (int j = 0; j < n; j++) if (!is(name[j], "micro")) fig_hline(c, "chance", pl_named(prev, name[j]), K == 1 ? FIG_MUTED : cols[j], 1, "dashed");
  for (int j = 0; j < n; j++) fig_steps_of(c, "curve", cv[j].x, cv[j].y, cv[j].n, cols[j], 2, dash[j]);
}

static void make_forest (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {

  int            cls = is(pl_text(x, "type"), "classification"), folds = (int) pl_number(x, "n_folds"), cv = folds >= 2;
  const mi_node *tab = mi_node_get(x, k->type);
  if (!is(k->type, "curve") && !cls) mi_input_error("type", NULL, "plot_%s() is for classification forests.", k->type);
  if (is(k->type, "curve")) {   // rf_plot_tuning()
    const mi_node *tu = mi_node_get(x, "tuning");
    int            n = pl_height(tu), n_pts, n_sets;
    if (!n) mi_input_error("type", NULL, "plot_curve() needs a grid of `max_features` or `min_samples_leaf` values.");
    double      *a = pl_numbers(tu, "max_features", NULL, n), *b = pl_numbers(tu, "min_samples_leaf", NULL, n), *err = pl_numbers(tu, "oob_error", NULL, n), *xi = pl_doubles((size_t) n);
    const char **lab = pl_words(n), **pts, **set = pl_strings(tu, "training_set", NULL, n), **sets;
    int         *chosen = pl_flags(tu, "chosen", NULL, n), *at;
    for (int i = 0; i < n; i++) lab[i] = mi_text("%d / %d", (int) a[i], (int) b[i]);
    n_pts  = pl_unique(lab, n, &pts);
    n_sets = pl_unique(set, n, &sets);
    (void) mi_match_names(lab, n, pts, n_pts, &at);
    for (int i = 0; i < n; i++) xi[i] = at[i] + 1;
    double *place = pl_doubles((size_t) n_pts), *v = pl_doubles(2 * (size_t) n), *w = v + n;
    for (int i = 0; i < n_pts; i++) place[i] = i + 1;
    c->xlim[0] = 0.5;
    c->xlim[1] = n_pts + 0.5;
    fig_limits_none(c->ylim);
    fig_limits(c->ylim, err, n);
    c->text[FIG_MAIN]    = "Random Forest Tuning";
    c->text[FIG_XLAB]    = "max_features / min_samples_leaf";
    c->text[FIG_YLAB]    = "Out-of-bag error";
    c->text[FIG_CAPTION] = "Red: the full data; grey: each CV fold's training samples; filled: chosen";
    c->no_ticks[0] = 1;
    fig_axis_names(c, 1, place, pts, n_pts, 0.8, -1, 1);
    for (int s = n_sets - 1; s >= 0; s--) {
      int  m = 0, *shape = (int *) mi_alloc((size_t) n + 1, sizeof(int));
      const char *col = s ? FIG_MUTED : FIG_HIGHLIGHT;
      for (int i = 0; i < n; i++) if (is(set[i], sets[s])) { v[m] = xi[i]; w[m] = err[i]; shape[m++] = chosen[i] == 1 ? 19 : 1; }
      fig_joined(c, 0, "error", v, w, m, col, 1, NULL);
      fig_add(c, 0, "points", "error", 1, "x", fig_vec(v, m), "y", fig_vec(w, m), "shape", fig_ints(shape, m), "size", mi_dbl(1), "color", mi_string(col), "width", mi_dbl(1), NULL);
    }
    return;
  }

  const char **name;
  int          n = tab ? curve_names(tab, &name) : 0;
  if (is(k->type, "pr")) {   // rf_plot_pr()
    if (!n) mi_input_error(NULL, NULL, "No sample has an out-of-bag prediction to draw.");
    double sum = 0, micro = NAN, first = one_curve(tab, name[0], 0).area;
    int    m = 0;
    for (int j = 0; j < n; j++) { double a = one_curve(tab, name[j], 0).area; if (is(name[j], "micro")) micro = a; else { sum += a; m++; } }
    const char *sub = pl_find(name, n, "micro") >= 0 ? mi_text("AP: macro %s, micro %s", pl_num(sum / m, 3), pl_num(micro, 3)) : mi_text("AP = %s", pl_num(first, 3));
    pr_curves(tab, "Random Forest Precision-Recall", sub, cv ? mi_text("Cross-validated predictions, %d folds", folds) : "Out-of-bag predictions", c);
    return;
  }

  // rf_plot_roc()
  const mi_node     *obs = pl_column(mi_node_get(x, "predictions"), "observed");
  int                K;
  const char *const *cl = levels_of(obs, &K);
  const char       **cols = pl_words(n), **dash = pl_words(n), **labs = pl_words(n), **pal = fig_palette(K > 0 ? K : 1);
  roc_t             *r = (roc_t *) mi_alloc((size_t) n + 1, sizeof(roc_t));
  for (int j = 0; j < n; j++) {
    int micro = is(name[j], "micro"), macro = is(name[j], "macro"), at = pl_find(cl, K, name[j]);
    r[j]    = one_curve(tab, name[j], 1);
    cols[j] = K == 2 ? FIG_HIGHLIGHT : micro ? NAVY : macro ? LIGHTBLUE3 : at >= 0 ? pal[at] : NULL;
    dash[j] = K != 2 && (micro || macro) ? "dotted" : "solid";
    labs[j] = mi_text("%s%s (AUC = %s)", name[j], micro || macro ? "-average" : "", pl_num(r[j].area, 3));
  }
  unit_square(c, "False positive rate", "True positive rate");
  c->exact[0] = c->exact[1] = 1;
  c->text[FIG_MAIN] = mi_text("Random Forest ROC (%s)", cv ? "cross-validated" : "out of bag");
  curve_legend(c, labs, cols, dash, n, NULL);
  fig_abline(c, "chance", 0, 1, FIG_MUTED, 1, "dashed");
  for (int j = 0; j < n; j++) fig_line_of(c, "curve", r[j].x, r[j].y, r[j].n, cols[j], 2, dash[j]);
}

// Of a split result: one curve per level (plot_combined_mieco_random_forest()).
static mi_node *draw_forest (const mi_node *x, const char *type, const mi_node *args, const mi_node *device) {
  if (is(type, "curve") || !(pl_attr(x, "split") && pl_attr(x, "fits"))) return pl_figure(x, "random_forest", type, args, device, make_forest);
  if (pl_given(args, "shared_axes")) mi_input_error("shared_axes", NULL, "`shared_axes` is for plots with a panel per level: plot_%s() draws one figure.", type);
  pl_split_t  s;
  fig_dev_t   d;
  fig_args_t  a;
  fig_chart_t c;
  int         roc = is(type, "roc"), m = 0, bad = 0, cv = 1;
  pl_split_read(x, args, &s);
  fig_device(device, &d);
  fig_args_read(args, &d, &a);
  fig_chart_new(&c);
  int          n = s.lv.n_shown;
  const char **pal = fig_palette(n), **cols = pl_words(n), **labs = pl_words(n), **dash = pl_words(n), **none = pl_words(n), **all = pl_words(n), **of = pl_words(n), **kinds, *cap[5] = { NULL };
  roc_t       *r = (roc_t *) mi_alloc((size_t) n + 1, sizeof(roc_t));
  for (int j = 0; j < n; j++) {
    const mi_node *fit = pl_split_own(&s, s.lv.shown[j]), *tab = fit ? mi_node_get(fit, type) : NULL;
    const char   **name;
    all[j] = s.lv.name[s.lv.shown[j]];
    if (!fit) { none[bad++] = all[j]; continue; }
    int nc = curve_names(tab, &name);
    of[m]   = nc == 1 ? name[0] : roc ? "macro" : "micro";
    r[m]    = one_curve(tab, of[m], roc);
    cols[m] = pal[j];
    dash[m] = "solid";
    labs[m] = mi_text("%s (%s = %s)", all[j], roc ? "AUC" : "AP", pl_num(r[m].area, 3));
    cv     &= pl_number(fit, "n_folds") >= 2;
    m++;
  }
  if (!m) mi_input_error("panels", NULL, "None of these levels has a result to plot: %s.", mi_name_list(all, n));
  int n_kinds = pl_unique(of, m, &kinds);
  cap[0] = cv ? "cross-validated predictions" : "out-of-bag predictions";
  cap[1] = n_kinds > 1 ? "curves of the average of the classes, or of the second of two" : pl_among(kinds[0], "macro micro") ? mi_text("%s-average of the classes", kinds[0]) : mi_text("of the class '%s'", kinds[0]);
  cap[2] = roc ? "dashed: chance" : NULL;
  cap[3] = bad ? mi_text("No result: %s", mi_name_list(none, bad)) : NULL;
  cap[4] = n < s.lv.of ? mi_text("the first %d of %d levels of %s", n, s.lv.of, s.lv.by ? s.lv.by : "split") : NULL;
  unit_square(&c, roc ? "False positive rate" : "Recall", roc ? "True positive rate" : "Precision");
  c.exact[0] = c.exact[1] = 1;
  c.framed = 1;
  c.text[FIG_MAIN]    = pl_split_title(roc ? "Random Forest ROC" : "Random Forest Precision-Recall", &s);
  c.text[FIG_CAPTION] = pl_capital(pl_join(cap, 5));
  curve_legend(&c, labs, cols, dash, m, s.lv.by);
  if (roc) fig_abline(&c, "chance", 0, 1, FIG_MUTED, 1, "dashed");
  for (int j = 0; j < m; j++) {
    fig_line_of(&c, "curve", r[j].x, r[j].y, r[j].n, cols[j], 2, NULL);
    if (!roc) { c.n--; fig_steps_of(&c, "curve", r[j].x, r[j].y, r[j].n, cols[j], 2, NULL); }
  }
  return fig_chart_figure(&c, &a, &d);
}


//======================================================
// coda_lasso(), coda_lasso_pairwise()
//======================================================
static void reversed (fig_chart_t *c, const double *v, int n) {   // xlim = rev(range(v))
  double r[2];
  fig_limits_none(r);
  fig_limits(r, v, n);
  c->xlim[0] = r[1];
  c->xlim[1] = r[0];
}

static void make_lasso (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {

  static const char *const NAMES[][2] = { { "coda_lasso", "Compositional Lasso" }, { "coda_lasso_pairwise", "Compositional Lasso (pairwise log ratios)" }, { "elastic_net", "Elastic Net" } };
  const char    *main = NULL, *id = pl_text(x, "method");
  const mi_node *nf = mi_node_get(k->args, "n_features"), *path = pl_attr(x, "path");
  double         v1;
  if (nf && (!mi_one_number(nf, &v1) || !(v1 >= 1))) mi_input_error("n_features", NULL, "`n_features` must be a positive number.");
  for (int j = 0; j < 3; j++) if (is(id, NAMES[j][0])) main = NAMES[j][1];
  if (!main) mi_input_error("x", NULL, "`x` is not a whole coda_lasso() result.");

  if (is(k->type, "pr")) {   // cl_plot_pr()
    const mi_node *pr = pl_attr(x, "pr"), *perf = pl_attr(x, "performance"), *folds = pl_attr(x, "folds");
    const char   **name;
    int            most = 0;
    if (!pr) mi_input_error(NULL, NULL, "The fit has no cross-validated predictions of two classes to plot.");
    (void) curve_names(pr, &name);
    for (size_t i = 0; folds && i < folds->n; i++) { int f = mi_int_of(folds, i); if (f != MI_NA_INT && f > most) most = f; }
    pr_curves(pr, mi_text("%s Precision-Recall", main),
              mi_text("AP = %s (pooled); folds %s +/- %s", pl_num(one_curve(pr, name[0], 0).area, 3), pl_num(pl_named(perf, "cv_auprc"), 3), pl_num(pl_named(perf, "cv_auprc_se"), 3)),
              mi_text("Cross-validated linear predictors, %d folds", most), c);
    return;
  }

  int     L = pl_height(path);
  double *lam = pl_numbers(path, "lambda", NULL, L), *ll = pl_doubles((size_t) L), at = log(pl_number(x, "lambda"));
  for (int i = 0; i < L; i++) ll[i] = log(lam[i]);
  c->las            = 1;
  c->text[FIG_MAIN] = main;
  c->text[FIG_XLAB] = "log(lambda)";
  if (is(k->type, "path")) {   // cl_plot_path(): matplot()
    pl_matrix_t cp;
    if (L < 2) mi_input_error(NULL, NULL, "The fit has a single lambda: no path to plot.");
    if (!pl_matrix(pl_attr(x, "coef_path"), &cp) || cp.p != L) mi_input_error("x", NULL, "`x` is not a whole coda_lasso() result."); // # nocov
    double        *coef = pl_numbers(x, "coefficient", NULL, cp.n), *y = pl_doubles((size_t) L);
    const double  *widths = NULL;
    const mi_node *user = k->a->col, *lty = k->a->lty, *lwd = k->a->lwd && mi_is_numeric(k->a->lwd) && k->a->lwd->n ? k->a->lwd : NULL;
    int            q = 0;
    const char   **cols = user ? pl_colors(user, cp.n) : NULL;
    if (lwd) widths = mi_doubles(lwd);
    reversed(c, ll, L);
    fig_limits_none(c->ylim);
    c->text[FIG_YLAB] = "Coefficient";
    for (int j = 0; j < cp.n; j++) {
      int any = 0;
      for (int i = 0; i < L; i++) { y[i] = cp.x[j + (size_t) i * cp.n]; any |= y[i] != 0; }
      if (!any) continue;
      mi_node    *own  = lty && lty->n > 1 ? mi_node_wrap(NULL, lty->type, lty->type == MI_T_STRING ? (const void *) (lty->v.s + (size_t) q % lty->n) : lty->type == MI_T_DOUBLE ? (const void *) (lty->v.d + (size_t) q % lty->n) : (const void *) (lty->v.i + (size_t) q % lty->n), 1) : (mi_node *) lty;
      const char *dash = fig_dash(own, "solid"), *col = cols ? cols[q] : coef[j] > 0 ? FIG_HIGHLIGHT : coef[j] < 0 ? ROYALBLUE3 : FIG_MUTED;
      fig_limits(c->ylim, y, L);
      // (The first is drawn by plot(), under the axes; the others by lines().)
      if (dash) fig_add(c, !q, "lines", "path", 1, "x", fig_vec(ll, L), "y", fig_vec(y, L), "color", mi_string(col), "width", mi_dbl(widths ? widths[(size_t) q % lwd->n] : 1),
                        "dash", strcmp(dash, "solid") != 0 ? mi_string(dash) : NULL, NULL);
      q++;
    }
    fig_hline(c, "guide", 0, fig_color("grey70"), 1, NULL);
    fig_vline(c, "lambda", at, fig_color("grey40"), 1, "dashed");
    return;
  }

  // cl_plot_cv()
  double     *err = pl_numbers(path, "cv_error", NULL, L), *se = pl_numbers(path, "cv_se", NULL, L), *lo = pl_doubles(2 * (size_t) L), *hi = lo + L, *n_sel = pl_numbers(path, "n_selected", NULL, L);
  const char *how = pl_text(x, "cv_measure"), **labs = pl_words(L);
  int         any = 0;
  for (int i = 0; i < L; i++) { any |= !mi_isnan(err[i]); lo[i] = err[i] - se[i]; hi[i] = err[i] + se[i]; labs[i] = mi_as_character(n_sel[i]); }
  if (!any) mi_input_error(NULL, NULL, "The fit has no cross-validation to plot.");
  reversed(c, ll, L);
  fig_limits_none(c->ylim);
  fig_limits(c->ylim, lo, L);
  fig_limits(c->ylim, hi, L);
  c->text[FIG_YLAB] = is(how, "mse") ? "Mean squared error" : is(how, "deviance") ? "Binomial deviance" : "AUC";
  fig_style_t s = { mi_int(20), NULL, mi_string(FIG_HIGHLIGHT), NULL, NULL };
  fig_points(c, k->a, ll, err, L, s);
  fig_segments_of(c, "interval", ll, lo, ll, hi, L, fig_color("grey60"), 1);
  fig_vline(c, "lambda", at, fig_color("grey40"), 1, "dashed");
  fig_axis_above(c, ll, labs, L, 0.7, -0.8);
}


//======================================================
// principal_response_curves()
//======================================================
typedef struct { const double *w; int n; const char **label; double x0, span, lo, hi; const char *grey20; } weights_t;

static void paint_weights (fig_t *f, const void *ctx) {   // The features' weights, on an axis at the right.
  const weights_t *s = (const weights_t *) ctx;
  const char *title = "Weights", *grey = fig_color("grey40");
  double      top = f->usr[3], gap = 1.1 * f->d->cap * f->cex * 0.7 * (f->usr[3] - f->usr[2]) / (f->h - f->mai[0] - f->mai[2]), x0 = s->x0, span = s->span, was = 0, is_now = 0;
  int        *o = pl_order(s->w, s->n), n = s->n;
  double     *y = pl_doubles(3 * (size_t) n + 1), *end = y + n, *from = end + n;
  const char **color = pl_words(n);
  fig_beside_now(f, "weights", &x0, &top, &title, 1, 1, 0.7, 1, &grey, 0);
  if (!n) return;
  // prc_spread(): moved apart, about the same mean.
  double last = 0;
  for (int i = 0; i < n; i++) {
    double v = s->w[o[i]];
    was += v;
    if (i && v - last < gap) v = last + gap;
    last = y[o[i]] = v;
    is_now += v;
  }
  for (int i = 0; i < n; i++) { y[i] -= is_now / n - was / n; end[i] = x0 + 0.06 * span; from[i] = x0 + 0.03 * span; color[i] = s->grey20; }
  fig_mark(f, "segments", "weights", FIG_DATA, 1, "x", fig_vec(from, n), "y", fig_vec(s->w, n), "x1", fig_vec(end, n), "y1", fig_vec(y, n), "color", mi_string(fig_color("grey70")), "width", mi_dbl(1), NULL);
  fig_beside_now(f, "weights", end, y, s->label, n, 4, 0.7, 1, color, 1);
}

static void make_prc (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {

  const mi_node *one = mi_node_get(k->args, "axis"), *sp = mi_node_get(k->args, "species"), *cf = mi_node_get(x, "coefficients"), *user = pl_given(k->args, "col");
  pl_matrix_t    wm;
  double         ax = 1, x_lim[2], *w;
  int            n = pl_height(cf), nt, nw, ticks = !(sp && pl_flag(sp) == 0);
  if (!pl_matrix(mi_node_get(x, "weights"), &wm)) mi_input_error("x", NULL, "`x` has no weights to plot."); // # nocov
  if (one && (!mi_one_number(one, &ax) || !(ax >= 1 && ax <= wm.p) || ax != floor(ax))) mi_input_error("axis", NULL, "`axis` must be an axis number from 1 to %d.", wm.p);
  int                side = pl_legend_arg(mi_node_get(k->args, "legend"));
  double             most = pl_count_arg(k->args, "species", 10);
  const char        *nm = pl_columns(mi_node_get(x, "weights"))[(int) ax - 1], *control = NULL;
  const mi_node     *tr = pl_column(cf, "treatment"), *tm = pl_column(cf, "time"), *ctl = mi_node_get(x, "control"), *test = mi_node_get(x, "test");
  const char *const *tlev = levels_of(tr, &nt), *const *wlev = levels_of(tm, &nw);
  double            *xt = pl_doubles((size_t) nw), *y = pl_numbers(cf, nm, NULL, n), *v = pl_doubles(3 * (size_t) n), *u = v + n, *sx = u + n;
  int                numbers = 1, *t_of, *w_of;
  if (ctl && ctl->type == MI_T_STRING && ctl->n) control = ctl->v.s[0];
  for (int j = 0; j < nw; j++) { xt[j] = mi_number_of_text(wlev[j]); numbers &= !mi_isnan(xt[j]); }
  if (!numbers) for (int j = 0; j < nw; j++) xt[j] = j + 1;
  (void) mi_match_names(pl_strings(cf, "treatment", NULL, n), n, tlev, nt, &t_of);
  (void) mi_match_names(pl_strings(cf, "time", NULL, n), n, wlev, nw, &w_of);
  const char **cols;
  if (user) cols = pl_colors(user, nt);
  else {
    int others = 0;
    for (int j = 0; j < nt; j++) others += !is(tlev[j], control);
    const char **pal = fig_palette(others > 0 ? others : 1);
    cols = pl_words(nt);
    for (int j = 0, q = 0; j < nt; j++) cols[j] = is(tlev[j], control) ? FIG_MUTED : pal[q++];
  }
  w = pl_doubles((size_t) wm.n);
  for (int i = 0; i < wm.n; i++) w[i] = wm.x[i + (size_t) (ax - 1) * wm.n];
  fig_limits_none(x_lim);
  fig_limits(x_lim, xt, nw);
  double span = x_lim[1] > x_lim[0] ? x_lim[1] - x_lim[0] : 1;
  c->xlim[0] = x_lim[0];
  c->xlim[1] = x_lim[1] + (ticks ? 0.3 * span : 0);
  c->ylim[0] = c->ylim[1] = 0;
  fig_limits(c->ylim, y, n);
  if (ticks) fig_limits(c->ylim, w, wm.n);
  double      yr[2] = { c->ylim[0], c->ylim[1] };
  const char *sub = mi_text("%s explains %.1f%% of the variance within time points", nm, 100 * mi_doubles(pl_need(mi_node_get(x, "prop"), "prop", 1))[(int) ax - 1]);
  double      n_perm = 0;
  (void) mi_one_number(mi_node_get(x, "n_perm"), &n_perm);
  if (n_perm > 0 && ax == 1) sub = mi_text("%s; p = %s", sub, fig_p(pl_numbers(test, "p_value", NULL, pl_height(test))[0]));
  c->las            = 1;
  c->no_ticks[0]    = 1;
  c->text[FIG_MAIN] = "Principal Response Curves";
  c->text[FIG_SUB]  = sub;
  c->text[FIG_XLAB] = "Time";
  c->text[FIG_YLAB] = mi_text("Canonical coefficient (%s)", nm);
  line_legend(c, side, tlev, nt, cols, "Treatment", 1, 16);
  if (k->a->x_axis) fig_axis_names(c, 1, xt, wlev, nw, 0, -1, 1);
  fig_hline(c, "guide", 0, fig_color("grey85"), 1, NULL);
  double lwd = fig_user_number(k->a->lwd, 1.5);
  for (int t = 0; t < nt; t++) {
    int m = 0, *j = (int *) mi_alloc((size_t) n + 1, sizeof(int));
    for (int i = 0; i < n; i++) if (t_of[i] == t && w_of[i] >= 0) { sx[m] = xt[w_of[i]]; j[m++] = i; }
    int *o = pl_order(sx, m);
    for (int i = 0; i < m; i++) { v[i] = xt[w_of[j[o[i]]]]; u[i] = y[j[o[i]]]; }
    draw_line(c, k, "response", v, u, m, cols[t], lwd);
    if (m) fig_dots(c, "response", v, u, m, 16, 0.7, cols[t], 1);
  }
  if (!ticks || !wm.n) return;
  double     x0 = x_lim[1] + 0.06 * span, *tx = pl_doubles(4 * (size_t) wm.n), *neg = tx + 2 * wm.n;
  weights_t *s = (weights_t *) mi_alloc(1, sizeof(weights_t));
  for (int i = 0; i < wm.n; i++) { tx[i] = x0; tx[wm.n + i] = x0 + 0.03 * span; neg[i] = -fabs(w[i]); }
  fig_segments_of(c, "weights", tx, w, tx + wm.n, w, wm.n, FIG_MUTED, 1);
  fig_segments_of(c, "weights", &x0, &yr[0], &x0, &yr[1], 1, fig_color("grey85"), 1);
  int    *o = pl_order(neg, wm.n), m = most < wm.n ? (int) most : wm.n;
  double *top = pl_doubles((size_t) m);
  s->label = pl_words(m);
  for (int i = 0; i < m; i++) { top[i] = w[o[i]]; s->label[i] = wm.rows ? wm.rows[o[i]] : mi_text("%d", o[i] + 1); }
  s->w      = top;
  s->n      = m;
  s->x0     = x0;
  s->span   = span;
  s->grey20 = fig_color("grey20");
  fig_paint(c, 0, paint_weights, s);
}


//======================================================
// mantel_correlogram(), phylo_signal()
//======================================================
static void make_correlogram (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  const mi_node *al = mi_node_get(k->args, "alpha");
  double         alpha = 0.05;
  int            n = pl_height(x), m = 0, adj = 0, *shape = (int *) mi_alloc((size_t) n + 1, sizeof(int)), phylo = is(k->kind, "phylo_signal");
  if (al && (!mi_one_number(al, &alpha) || !(alpha >= 0 && alpha <= 1))) mi_input_error("alpha", NULL, "`alpha` must be a single number from 0 to 1.");
  if (!pl_column(x, "class_mid") || !pl_column(x, "r") || !pl_column(x, "p_value") || !pl_column(x, "p_adjusted")) mi_input_error("x", NULL, "`x` must be a mantel_correlogram() result.");
  double     *mid = pl_numbers(x, "class_mid", NULL, n), *r = pl_numbers(x, "r", NULL, n), *p = pl_numbers(x, "p_value", NULL, n), *q = pl_numbers(x, "p_adjusted", NULL, n);
  double     *v = pl_doubles(2 * (size_t) n), *w = v + n;
  const char *meth = pl_text(x, "method");
  for (int i = 0; i < n; i++) if (!mi_isnan(r[i])) adj |= !mi_isnan(q[i]);
  for (int i = 0; i < n; i++) if (!mi_isnan(r[i])) { double pv = adj ? q[i] : p[i]; v[m] = mid[i]; w[m] = r[i]; shape[m++] = !mi_isnan(pv) && pv <= alpha ? 15 : 0; }
  if (!m) mi_input_error("x", NULL, "`x` has no tested classes to plot.");
  if (k->one) { c->note = mi_text("filled: p <= %s", plain_number(alpha)); c->shows_p = 1; }
  fig_limits_none(c->xlim);
  fig_limits_none(c->ylim);
  fig_limits(c->xlim, v, m);
  fig_limits(c->ylim, w, m);
  c->text[FIG_MAIN] = pl_title(x, phylo ? "Phylogenetic Signal in Niche Preferences" : "Mantel correlogram");
  c->text[FIG_XLAB] = phylo ? "Phylogenetic distance" : "Distance class";
  c->text[FIG_YLAB] = meth ? mi_text("Mantel r (%s)", pl_capital(meth)) : "Mantel r";
  mi_node *col = k->a->col ? fig_colors(k->a->col, "col") : mi_string("#000000");
  fig_hline(c, "guide", 0, FIG_MUTED, 1, "dashed");
  if (col->n && col->v.s[0]) fig_line_of(c, "correlation", v, w, m, col->v.s[0], 1, NULL);
  fig_add(c, 0, "points", "correlation", 1, "x", fig_vec(v, m), "y", fig_vec(w, m), "shape", fig_ints(shape, m), "size", mi_dbl(1), "color", col, "width", mi_dbl(1), NULL);
}


//======================================================
// volatility(), feature_volatility()
//======================================================
typedef struct {
  int                n, n_tr, K;       // Means; the subjects' values; groups.
  const double      *state, *mean, *lower, *upper, *t_state, *t_value;
  const char       **group, **t_group, **t_subject;
  const char *const *lev;
  double             global[6];        // mean, sd, lower_3sd, lower_2sd, upper_2sd, upper_3sd
  const char        *title, *xlab, *ylab, *legend;
} volatility_t;

static const char *noted (const mi_node *x, const char *name) {   // get_mieco()
  const mi_node *v = mi_node_get(mi_node_attr(x, ".mieco"), name);
  return v && v->type == MI_T_STRING && v->n ? v->v.s[0] : NULL;
}

static void volatility_chart (const volatility_t *s, pl_ctx_t *k, fig_chart_t *c) {
  int            side = pl_legend_arg(mi_node_get(k->args, "legend")), n = s->n, K = s->K, *of, *t_of;
  const mi_node *sp = mi_node_get(k->args, "spaghetti"), *lm = mi_node_get(k->args, "limits");
  int            limits = !lm || pl_flag(lm) == 1, m_tr = !sp || pl_flag(sp) == 1 ? s->n_tr : 0;
  const char   **pal = pl_colors(pl_given(k->args, "col"), K);
  double         g3[2] = { s->global[2], s->global[5] };
  fig_limits_none(c->xlim);
  fig_limits_none(c->ylim);
  fig_limits(c->ylim, s->mean, n);
  fig_limits(c->ylim, s->lower, n);
  fig_limits(c->ylim, s->upper, n);
  fig_limits(c->ylim, s->t_value, m_tr);
  if (limits) fig_limits(c->ylim, g3, 2);
  if (!(c->ylim[1] >= c->ylim[0])) { c->ylim[0] = -1; c->ylim[1] = 1; }
  fig_limits(c->xlim, s->state, n);
  fig_limits(c->xlim, s->t_state, m_tr);
  c->text[FIG_MAIN] = s->title;
  c->text[FIG_XLAB] = s->xlab ? s->xlab : "State";
  c->text[FIG_YLAB] = s->ylab ? s->ylab : "Value";
  if (K > 1) line_legend(c, side, s->lev, K, pal, s->legend, 1, 19);
  if (limits && mi_isfinite(s->global[0])) {
    fig_hline(c, "limits", s->global[0], FIG_MUTED, 1, "dashed");
    for (int j = 2; j < 6; j++) fig_hline(c, "limits", s->global[j], FIG_MUTED, 1, "dotted");
  }
  double *v = pl_doubles(3 * (size_t) (n + m_tr)), *w = v + n + m_tr, *u = w + n + m_tr;
  if (m_tr) {   // A line for each subject of each group, in the order they come in.
    const char **key = pl_words(m_tr), **keys;
    int         *at, nk;
    (void) mi_match_names(s->t_group, m_tr, s->lev, K, &t_of);
    for (int i = 0; i < m_tr; i++) key[i] = mi_text("%d\r%s", t_of[i], s->t_subject[i] ? s->t_subject[i] : "NA");
    nk = pl_unique(key, m_tr, &keys);
    (void) mi_match_names(key, m_tr, keys, nk, &at);
    int *start = (int *) mi_alloc((size_t) nk + 1, sizeof(int)), *next = (int *) mi_alloc((size_t) m_tr + 1, sizeof(int)), *end = (int *) mi_alloc((size_t) nk + 1, sizeof(int));
    for (int j = 0; j < nk; j++) start[j] = -1;
    for (int i = 0; i < m_tr; i++) if (mi_isfinite(s->t_value[i])) { next[i] = -1; if (start[at[i]] < 0) start[at[i]] = i; else next[end[at[i]]] = i; end[at[i]] = i; }
    for (int j = 0; j < nk; j++) {
      int m = 0;
      for (int i = start[j]; i >= 0; i = next[i]) { v[m] = s->t_state[i]; w[m++] = s->t_value[i]; }
      if (m > 1 && t_of[start[j]] >= 0) fig_line_of(c, "subjects", v, w, m, fig_fade(pal[t_of[start[j]]], 0.3), 1, NULL);
    }
  }
  (void) mi_match_names(s->group, n, s->lev, K, &of);
  for (int g = 0; g < K; g++) {
    int m = 0, b = 0;
    for (int i = 0; i < n; i++) if (of[i] == g && mi_isfinite(s->mean[i])) { v[m] = s->state[i]; w[m++] = s->mean[i]; }
    if (!m) continue;
    fig_line_of(c, "means", v, w, m, pal[g], 2, NULL);
    fig_dots(c, "means", v, w, m, 19, 1, pal[g], 1);
    for (int i = 0; i < n; i++) if (of[i] == g && mi_isfinite(s->mean[i]) && mi_isfinite(s->lower[i]) && s->upper[i] > s->lower[i]) { v[b] = s->state[i]; w[b] = s->lower[i]; u[b++] = s->upper[i]; }
    if (b) pl_error_bars(c, "interval", v, w, u, b, pal[g]);
  }
}

// arrows(x, lo, x, hi, angle = 90, code = 3, length = 0.04)
void pl_error_bars (fig_chart_t *c, const char *role, const double *x, const double *lo, const double *hi, int n, const char *color) {
  fig_add(c, 0, "segments", role, 1, "x", fig_vec(x, n), "y", fig_vec(lo, n), "x1", fig_vec(x, n), "y1", fig_vec(hi, n), "color", mi_string(color), "width", mi_dbl(1),
          "head", mi_dbl(0.04), "head_angle", mi_dbl(90), "ends", mi_int(3), NULL);
}

static void make_volatility (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  static const char *const GLOBAL[] = { "mean", "sd", "lower_3sd", "lower_2sd", "upper_2sd", "upper_3sd" };
  const mi_node *m = mi_node_get(x, "means"), *tr = mi_node_get(x, "trajectories"), *gl = mi_node_get(x, "global");
  volatility_t   s;
  int            n_lev;
  memset(&s, 0, sizeof(s));
  s.n     = pl_height(m);
  s.state = pl_numbers(m, "state", NULL, s.n);
  s.mean  = pl_numbers(m, "mean",  NULL, s.n);
  s.lower = pl_numbers(m, "lower", NULL, s.n);
  s.upper = pl_numbers(m, "upper", NULL, s.n);
  s.group = pl_strings(m, "group", NULL, s.n);
  s.lev   = levels_of(pl_column(m, "group"), &n_lev);
  s.lev   = pl_keys(k, s.lev, n_lev, &s.K);
  for (int j = 0; j < 6; j++) s.global[j] = pl_named(gl, GLOBAL[j]);
  if (tr && tr->type == MI_T_LIST && tr->n) {
    s.n_tr      = pl_height(tr);
    s.t_state   = pl_numbers(tr, "state",   NULL, s.n_tr);
    s.t_value   = pl_numbers(tr, "value",   NULL, s.n_tr);
    s.t_group   = pl_strings(tr, "group",   NULL, s.n_tr);
    s.t_subject = pl_strings(tr, "subject", NULL, s.n_tr);
  }
  s.title  = pl_title(x, "Volatility");
  s.xlab   = noted(x, "xlab");
  s.ylab   = noted(x, "ylab");
  s.legend = noted(x, "legend");
  volatility_chart(&s, k, c);
}

typedef struct { int subject; double state; int at; } visit_t;
static int cmp_visit (const void *a, const void *b) {
  const visit_t *x = (const visit_t *) a, *y = (const visit_t *) b;
  if (x->subject != y->subject) return (x->subject > y->subject) - (x->subject < y->subject);
  int nx = mi_isnan(x->state), ny = mi_isnan(y->state);
  if (nx != ny) return nx - ny;
  if (!nx && x->state != y->state) return x->state > y->state ? 1 : -1;
  return (x->at > y->at) - (x->at < y->at);
}

static mi_node *draw_feature_volatility (const mi_node *x, const char *type, const mi_node *args, const mi_node *device) {

  const mi_node *ft = mi_node_get(x, "features"), *want = mi_node_get(args, "feature"), *means = mi_node_get(x, "means"), *smp = mi_node_get(x, "samples");
  int            n = pl_height(ft), f = 0, *row, n_lev;
  double         v = 1;
  if (!n) mi_input_error("x", NULL, "`x` has no features to draw."); // # nocov
  const char **names = pl_strings(ft, "feature", NULL, n);
  if (want) {
    f = want->type == MI_T_STRING && want->n == 1 && want->v.s[0] ? pl_find(names, n, want->v.s[0]) : mi_one_number(want, &v) && v >= 1 && v <= n && v == floor(v) ? (int) v - 1 : -1;
    if (f < 0) mi_input_error("feature", NULL, "`feature` must be the name of one of the features of `x` or its rank, from 1 to %d.", n);
  }
  double nb = pl_count_arg(args, "n_bars", 20);
  if (nb < 1) mi_input_error("n_bars", NULL, "`n_bars` must be at least 1.");
  fig_dev_t    d;
  fig_args_t   a, none;
  pl_ctx_t     k;
  volatility_t s;
  fig_chart_t  bars, vol;
  (void) type;
  fig_device(device, &d);
  fig_args_read(args, &d, &a);
  fig_args_read(NULL, &d, &none);
  memset(&k, 0, sizeof(k));
  memset(&s, 0, sizeof(s));
  k.args = args;
  k.a    = &a;
  k.d    = &d;
  s.n     = pl_rows(means, "feature", names[f], &row);
  s.state = pl_numbers(means, "state", row, s.n);
  s.mean  = pl_numbers(means, "mean",  row, s.n);
  s.lower = pl_numbers(means, "lower", row, s.n);
  s.upper = pl_numbers(means, "upper", row, s.n);
  s.group = pl_strings(means, "group", row, s.n);
  s.lev   = levels_of(pl_column(means, "group"), &n_lev);
  s.K     = n_lev;
  double gm = pl_numbers(ft, "global_mean", &f, 1)[0], gs = pl_numbers(ft, "global_sd", &f, 1)[0];
  s.global[0] = gm;
  s.global[1] = gs;
  s.global[2] = gm - 3 * gs;
  s.global[3] = gm - 2 * gs;
  s.global[4] = gm + 2 * gs;
  s.global[5] = gm + 3 * gs;
  const mi_node *sb = pl_column(smp, "subject");
  pl_matrix_t    ab;
  if (sb && pl_matrix(mi_node_get(x, "abundances"), &ab)) {
    int          ns = pl_height(smp), m;
    const char **who = pl_strings(smp, "subject", NULL, ns);
    pl_groups_t  g;
    double      *st = pl_numbers(smp, "state", NULL, ns), *val = pl_doubles((size_t) ns);
    visit_t     *o = (visit_t *) mi_alloc((size_t) ns + 1, sizeof(visit_t));
    int         *at = (int *) mi_alloc((size_t) ns + 1, sizeof(int));
    memset(&g, 0, sizeof(g));
    pl_categories(sb, "subject", &g);   // (In the order of their levels: long_levels().)
    for (int i = 0; i < ns; i++) { o[i].subject = g.code[i]; o[i].state = st[i]; o[i].at = i; }
    qsort(o, (size_t) ns, sizeof(o[0]), cmp_visit);
    for (int i = 0; i < ns; i++) { at[i] = o[i].at; val[i] = ab.x[at[i] + (size_t) f * ab.n]; }
    (void) who;
    m = ns;
    s.n_tr      = m;
    s.t_state   = pl_numbers(smp, "state",   at, m);
    s.t_group   = pl_strings(smp, "group",   at, m);
    s.t_subject = pl_strings(smp, "subject", at, m);
    s.t_value   = val;
  }
  s.title  = names[f];
  s.xlab   = noted(x, "xlab");
  s.ylab   = "Relative abundance";
  s.legend = noted(x, "legend");
  fig_chart_new(&vol);
  volatility_chart(&s, &k, &vol);

  // The features' importance in a third of the page, and the chart in the rest.
  int     K = nb < n ? (int) nb : n;
  double *imp = pl_numbers(ft, "importance", NULL, n), *y = pl_doubles(5 * (size_t) K), *x0 = y + K, *x1 = x0 + K, *y0 = x1 + K, *y1 = y0 + K, lim[2] = { 0, 0 };
  const char **labs = pl_words(K), **col = pl_words(K);
  fig_open(&d, 1);
  fig_t left, right;
  double third = d.width / 3, cell[2][4] = { { 0, 0, third, d.height }, { third, 0, d.width, d.height } };
  fig_new(&left, &d, third, d.height, 1);
  fig_new(&right, &d, d.width - third, d.height, 1);
  for (int i = 0; i < K; i++) {
    int r = K - 1 - i;
    y[i]  = i + 1;
    y0[i] = y[i] - 0.35;
    y1[i] = y[i] + 0.35;
    x0[i] = 0;
    x1[i] = imp[r];
    col[i]  = r == f ? FIG_HIGHLIGHT : FIG_MUTED;
    labs[i] = fig_ellipsize(&left, names[r], fmax(0.5 * third - 0.3, 0.3), 0.8, 1);
  }
  fig_limits(lim, x1, K);
  if (!(lim[1] > lim[0])) lim[1] = lim[0] + 1;
  fig_cats_t cats = { y, labs, K, 0.8, 0, 0, NULL, 0 };
  fig_chart_new(&bars);
  memcpy(bars.xlim, lim, sizeof(lim));
  bars.ylim[0] = 0.5;
  bars.ylim[1] = K + 0.5;
  bars.ycat    = &cats;
  bars.framed  = 1;
  bars.text[FIG_MAIN] = pl_title(x, "Feature Volatility");
  bars.text[FIG_XLAB] = "Importance";
  bars.text[FIG_YLAB] = "";
  fig_add(&bars, 0, "rect", "importance", 1, "x", fig_vec(x0, K), "y", fig_vec(y0, K), "x1", fig_vec(x1, K), "y1", fig_vec(y1, K), "fill", fig_strs(col, K), "width", mi_dbl(1), NULL);
  fig_vline(&bars, "guide", 0, FIG_MUTED, 1, NULL);
  mi_node *panel[2];
  fig_chart_draw(&left, &bars, &none);
  panel[0] = fig_panel(&left, "importance", cell[0]);
  fig_chart_draw(&right, &vol, &a);
  panel[1] = fig_panel(&right, names[f], cell[1]);
  fig_t page;
  fig_new(&page, &d, d.width, d.height, 1);
  return fig_figure(&d, bars.text[FIG_MAIN], panel, 2, &page);
}


//======================================================
// core_features(): how many are core, by prevalence
//======================================================
static double need_of (double p, double n) {   // fr_need()
  if (p == INFINITY) return n;
  if (p > 0 && p < 1) return fmax(1, ceil(p * n - 1e-9 * fmax(1, n)));
  return p;
}
static const char *trimmed (const char *fmt, double v) { return mi_text(fmt, v); }
static const char *detection_label (double d) { return d == 0 ? "0" : d < 1 ? trimmed("%.2g%%", 100 * d) : trimmed("%.3g", d); }
static const char *detection_text (double d) { return d == 0 ? "> 0" : d < 1 ? mi_text(">= %s%% of the sample", plain_number(100 * d)) : mi_text(">= %s", plain_number(d)); }

// Each line's label, counts by threshold (or NULL), and samples.
typedef struct { const char *label; double *y; double n; } core_line_t;
static void core_curves (const mi_node *x, pl_ctx_t *k, fig_chart_t *c, core_line_t *line, int n, int grouped, const char *title, const char *caption) {
  const mi_node *prev = pl_attr(x, "prevalences");
  int            P = (int) prev->n, K = n;
  const double  *pv = mi_doubles(prev);
  double         top = 1;
  const char   **labs = pl_words(n);
  const char *const *keys = labs;
  for (int j = 0; j < n; j++) labs[j] = line[j].label;
  if (grouped) keys = pl_keys(k, labs, n, &K);
  const char **pal = fig_palette(K);
  double     **xs = (double **) mi_alloc((size_t) n + 1, sizeof(double *));
  fig_limits_none(c->xlim);
  for (int j = 0; j < n; j++) {
    xs[j] = pl_doubles((size_t) P);
    for (int i = 0; i < P; i++) { xs[j][i] = line[j].n > 0 ? need_of(pv[i], line[j].n) / line[j].n : MI_NA_REAL; if (!mi_isnan(line[j].y[i])) top = fmax(top, line[j].y[i]); }
    fig_limits(c->xlim, xs[j], P);
  }
  if (!(c->xlim[1] >= c->xlim[0])) { c->xlim[0] = 0; c->xlim[1] = 1; }
  if (c->xlim[0] == c->xlim[1]) c->xlim[0] = fmax(0, c->xlim[0] - 0.5);   // One sample, so one threshold.
  c->ylim[0] = 0;
  c->ylim[1] = top;
  c->las     = 1;
  c->text[FIG_MAIN]    = pl_title(x, "Core features");
  c->text[FIG_CAPTION] = caption;
  c->text[FIG_XLAB]    = "Prevalence threshold (share of samples)";
  c->text[FIG_YLAB]    = "Number of core features";
  line_legend(c, 1, keys, K, pal, title, 1, 16);
  double *v = pl_doubles(2 * (size_t) P), *w = v + P;
  for (int j = 0; j < n; j++) {
    int        *o = pl_order(xs[j], P);
    const char *col = pal[grouped ? pl_find(keys, K, line[j].label) : j];
    for (int i = 0; i < P; i++) { v[i] = xs[j][o[i]]; w[i] = line[j].y[o[i]]; }
    fig_line_of(c, "size", v, w, P, col, 1.5, NULL);
    fig_dots(c, "size", v, w, P, 16, 1, col, 1.5);
  }
}

static double *matrix_row (const mi_node *m, int row, int n) {   // Of a matrix with n columns; missing for none.
  double     *v = pl_doubles((size_t) n);
  pl_matrix_t a;
  int         ok = m && row >= 0 && pl_matrix(m, &a) && row < a.n && a.p == n;
  for (int j = 0; j < n; j++) v[j] = ok ? a.x[row + (size_t) j * a.n] : MI_NA_REAL;
  return v;
}
static int detection_at (const mi_node *x, double d) {
  const mi_node *det = pl_attr(x, "detections");
  for (size_t i = 0; det && i < det->n; i++) if (mi_doubles(det)[i] == d) return (int) i;
  return -1;
}
static const char *core_left_out (double m) { return m > 0 ? mi_text("%s left out", pl_plural((int) m, "sample")) : NULL; }

static void make_core_size (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  pl_core_check(x, k->args);
  const mi_node *det = pl_attr(x, "detections"), *sizes = pl_attr(x, "core_sizes"), *ns = pl_attr(x, "n_samples");
  int            P = (int) pl_attr(x, "prevalences")->n, D = (int) det->n, t0 = detection_at(x, pl_number(x, "detection")), n = 0;
  if (pl_column(x, "group")) {
    core_line_t *l = (core_line_t *) mi_alloc(sizes->n + 1, sizeof(core_line_t));
    for (size_t j = 0; j < sizes->n; j++) { l[j].label = names_of(ns)[j]; l[j].y = matrix_row(sizes->v.list[j], t0, P); l[j].n = mi_doubles(ns)[j]; }
    core_curves(x, k, c, l, (int) sizes->n, 1, mi_text("Detected: %s", detection_text(mi_doubles(det)[t0 < 0 ? 0 : t0])), core_left_out(pl_number(x, "n_left_out")));
    return;
  }
  // Up to five detection limits, the result's own among them.
  int m = D < 5 ? D : 5, at[6];
  for (int j = 0; j < m; j++) {
    double v = m > 1 ? 1 + j * ((D - 1.0) / (m - 1)) : 1, r = floor(v + 0.5);
    if (v - floor(v) == 0.5 && fmod(r, 2) != 0) r -= 1;   // (To the even one.)
    if (!n || at[n - 1] != (int) r - 1) at[n++] = (int) r - 1;
  }
  int has = 0, near = 0;
  for (int j = 0; j < n; j++) { has |= at[j] == t0; if (abs(at[j] - t0) < abs(at[near] - t0)) near = j; }
  if (!has && t0 >= 0) at[near] = t0;
  core_line_t *l = (core_line_t *) mi_alloc((size_t) n + 1, sizeof(core_line_t));
  for (int j = 0; j < n; j++) {
    double d = mi_doubles(det)[at[j]];
    l[j].label = d == 0 ? "> 0" : mi_text(">= %s", detection_label(d));
    l[j].y     = matrix_row(sizes, at[j], P);
    l[j].n     = mi_doubles(ns)[0];
  }
  core_curves(x, k, c, l, n, 0, "Detection limit", core_left_out(pl_number(x, "n_left_out")));
}

// Of a split result without groups: a curve per level, at the first's `detection`.
static mi_node *draw_core_size (const mi_node *x, const char *type, const mi_node *args, const mi_node *device) {
  const mi_node *fits = pl_attr(x, "fits"), *first = fits && fits->n ? fits->v.list[0] : NULL;
  pl_split_t     s;
  if (!pl_attr(x, "split") || !first || pl_column(first, "group") || pl_given(args, "shared_axes")) return pl_figure(x, "core_features", type, args, device, make_core_size);
  pl_split_read(x, args, &s);
  if (s.lv.n_shown < 2) return pl_figure(x, "core_features", type, args, device, make_core_size);
  fig_dev_t   d;
  fig_args_t  a;
  pl_ctx_t    k;
  fig_chart_t c;
  const char *note = pl_merged_note(x, args, &s, 0);
  fig_device(device, &d);
  fig_args_read(args, &d, &a);
  memset(&k, 0, sizeof(k));
  k.args = args;
  k.a    = &a;
  k.d    = &d;
  k.type = type;
  k.in_panel = 1;
  int          n = s.lv.n_shown, P = (int) pl_attr(first, "prevalences")->n;
  double       lost = 0, own = pl_number(first, "detection");
  core_line_t *l = (core_line_t *) mi_alloc((size_t) n + 1, sizeof(core_line_t));
  for (int j = 0; j < s.n; j++) { const mi_node *fit = pl_split_own(&s, j); if (fit) { pl_core_check(fit, args); double m = pl_number(fit, "n_left_out"); if (m > 0) lost += m; } }
  for (int j = 0; j < n; j++) {
    const mi_node *fit = pl_split_own(&s, s.lv.shown[j]);
    l[j].label = s.lv.name[s.lv.shown[j]];
    l[j].n     = fit ? pl_number(fit, "n_samples") : NAN;
    l[j].y     = matrix_row(fit ? pl_attr(fit, "core_sizes") : NULL, fit ? detection_at(fit, own) : -1, P);
  }
  fig_chart_new(&c);
  core_curves(first, &k, &c, l, n, 1, mi_text("Detected: %s", detection_text(own)), core_left_out(lost));
  return pl_plain(&c, &a, &d, pl_split_title("", &s), s.lv.p_note, note);
}


//======================================================
// core_occupancy(): the share of dissimilarity explained
//======================================================
// The points and lines of plot(type = "b"), with the user's colour, width and dashes.
void pl_points_joined (fig_chart_t *c, const pl_ctx_t *k, const double *x, const double *y, int n, fig_style_t s) {
  mi_node    *col = k->a->col ? fig_colors(k->a->col, "col") : (mi_node *) s.color;
  const char *own = col && col->n ? col->v.s[0] : k->a->plain, *dash = user_dash(k);
  if (own && dash) fig_joined(c, 1, "samples", x, y, n, own, fig_user_number(k->a->lwd, 1), dash);
  fig_points(c, k->a, x, y, n, s);
}

static void make_occupancy_curve (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  static const char *const DASH[] = { "dashed", "dotted" };
  const mi_node *crv = pl_attr(x, "curve");
  int            side = pl_legend_arg(mi_node_get(k->args, "legend")), n = pl_height(crv), all = pl_height(x);
  if (!crv || !mi_node_inherits(crv, "data.frame") || !pl_attr(x, "n_samples") || !pl_column(x, "occupancy") || !pl_column(x, "mean_abundance") || !pl_column(x, "core"))
    mi_input_error("x", NULL, "`x` has lost the attributes its plots read (rows taken with `[` drop them): plot the whole core_occupancy() result.");
  double       last = pl_number(x, "last_increase"), elbow = pl_number(x, "elbow"), *rank = pl_numbers(crv, "rank", NULL, n), *share = pl_numbers(crv, "proportion_bc", NULL, n);
  const char **cols = pl_words(2), **labs = pl_words(2), *inc = mi_text("%.3g%%", 100 * (pl_number(x, "increase") - 1)), *cap = pl_capital(pl_ranked_by(x, k)), *rule = pl_text(x, "rule");
  int         *core = pl_flags(x, "core", NULL, all), n_core = 0;
  for (int i = 0; i < all; i++) n_core += core[i] == 1;
  cols[0] = FIG_HIGHLIGHT;
  cols[1] = fig_palette(4)[3];
  labs[0] = k->one ? mi_text("Last %s increase", inc) : mi_text("Last %s increase (%d)", inc, (int) last);
  labs[1] = k->one ? "Elbow" : mi_text("Elbow (%d)", (int) elbow);
  pl_legend(c, side, labs, 2, cols, NULL);
  c->legend.dash  = DASH;
  c->legend.width = 2;
  c->las          = 1;
  c->ylim[0]      = 0;
  c->ylim[1]      = 1;
  fig_limits_none(c->xlim);
  fig_limits(c->xlim, rank, n);
  fig_limits(c->ylim, share, n);
  c->ylim[0] = 0;
  c->text[FIG_MAIN]    = pl_title(x, "Abundance-Occupancy Core");
  c->text[FIG_SUB]     = mi_text("Core: %s (%s)", pl_plural(n_core, "feature"), is(rule, "elbow") ? "elbow" : mi_text("last %s increase", inc));
  c->text[FIG_CAPTION] = k->one ? cap : mi_text("%s; the top %d of %d features", cap, n, all);
  c->text[FIG_XLAB]    = "Features added, by rank";
  c->text[FIG_YLAB]    = "Share of Bray-Curtis dissimilarity";
  fig_style_t s = { mi_int(16), mi_dbl(0.7), NULL, NULL, NULL };
  if (n > 1) pl_points_joined(c, k, rank, share, n, s); else fig_points(c, k->a, rank, share, n, s);
  fig_vline(c, "last", last, cols[0], 2, "dashed");
  fig_vline(c, "elbow", elbow, cols[1], 2, "dotted");
}


//======================================================
// Association networks: thresholds, robustness
//======================================================
static double minus_log (double p) { return -log10(fmax(p, 1e-16)); }

MI_NORET void pl_rmt_nothing (const mi_node *x) {   // rmt_nothing()
  int     n = pl_height(x), lo = 0;
  double *thr = pl_numbers(x, "threshold", NULL, n), *nodes = pl_numbers(x, "n_nodes", NULL, n);
  for (int i = 1; i < n; i++) if (thr[i] < thr[lo]) lo = i;
  if (!n) mi_input_error("x", NULL, "There is nothing to plot: the scan has no cutoffs.");
  mi_input_error("x", NULL, "There is nothing to plot: No cutoff left 11 or more features with an association that strong, too few to test (the lowest, %s, left %d). Scan again with lower `thresholds`, or with more features.",
                 plain_number(thr[lo]), (int) nodes[lo]);
}

static void make_rmt (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {   // rmt_plot_curve()
  int          n = pl_height(x), m = 0, at = -1;
  double      *thr = pl_numbers(x, "threshold", NULL, n), *pp = pl_numbers(x, "p_poisson", NULL, n), *pg = pl_numbers(x, "p_goe", NULL, n), *nodes = pl_numbers(x, "n_nodes", NULL, n), *edges = pl_numbers(x, "n_edges", NULL, n);
  double       alpha = pl_number(x, "alpha"), cut = pl_number(x, "threshold"), goe = pl_number(x, "threshold_goe"), *v = pl_doubles(3 * (size_t) n), *a = v + n, *b = a + n;
  const char **cols = fig_palette(2);
  static const char *const LABS[] = { "Poisson", "GOE" };
  for (int i = 0; i < n; i++) if (!mi_isnan(pp[i])) { v[m] = thr[i]; a[m] = minus_log(pp[i]); b[m++] = minus_log(pg[i]); }
  if (!m) pl_rmt_nothing(x);
  for (int i = n - 1; i >= 0; i--) if (thr[i] == cut) at = i;
  double line = minus_log(alpha);
  c->ylim[0] = 0;
  c->ylim[1] = 1;
  fig_limits(c->ylim, a, m);
  fig_limits(c->ylim, b, m);
  fig_limits(c->ylim, &line, 1);
  c->ylim[0] = 0;
  fig_limits_none(c->xlim);
  fig_limits(c->xlim, v, m);
  c->las               = 1;
  c->text[FIG_MAIN]    = pl_title(x, "RMT Threshold");
  c->text[FIG_SUB]     = mi_isnan(cut) ? "No cutoff at which the spacings follow the Poisson distribution" : mi_text("Cutoff %s (Poisson p = %s)", plain_number(cut), fig_p(at < 0 ? NAN : pp[at]));
  c->text[FIG_CAPTION] = mi_text("Chi-square tests of the unfolded eigenvalue spacings (%s unfolding); dashed line: alpha = %s%s", pl_text(x, "unfold"), plain_number(alpha),
                                 at < 0 ? "" : mi_text("; %d features, %d edges at the cutoff", (int) nodes[at], (int) edges[at]));
  c->text[FIG_XLAB]    = "Cutoff (|r|)";
  c->text[FIG_YLAB]    = FIG_MARKUP "-log_{10} p";
  line_legend(c, 1, LABS, 2, cols, NULL, 2, 19);
  fig_hline(c, "alpha", line, FIG_MUTED, 1, "dashed");
  if (!mi_isnan(goe)) fig_vline(c, "cutoff", goe, FIG_MUTED, 1, "dotted");
  if (!mi_isnan(cut)) fig_vline(c, "cutoff", cut, FIG_HIGHLIGHT, 2, NULL);
  for (int j = 0; j < 2; j++) {
    fig_line_of(c, "p-values", v, j ? b : a, m, cols[j], 2, NULL);
    fig_dots(c, "p-values", v, j ? b : a, m, 19, 0.6, cols[j], 1);
  }
  (void) k;
}

static mi_node *draw_robustness (const mi_node *x, const char *type, const mi_node *args, const mi_node *device) {

  static const char *const COLS[] = { "surviving", "lcc_fraction", "natural_connectivity" }, *const LABS[] = { "Surviving fraction", "Largest component fraction", "Natural connectivity" };
  const mi_node *want = mi_node_get(args, "which");
  int            use[3] = { 0, 1, 2 }, K = 3, n = pl_height(x), bad = want && (want->type != MI_T_STRING || !want->n);
  fig_dev_t      d;
  fig_args_t     a, own;
  (void) type;
  if (want) for (size_t j = K = 0; j < want->n && !bad; j++) {
    int at = want->v.s[j] ? pl_find(COLS, 3, want->v.s[j]) : -1, had = 0;
    bad = at < 0;
    for (int i = 0; i < K; i++) had |= use[i] == at;
    if (!bad && !had) use[K++] = at;
  }
  if (bad) mi_input_error("which", NULL, "`which` must name one or more of \"surviving\", \"lcc_fraction\", \"natural_connectivity\".");
  fig_device(device, &d);
  fig_args_read(args, &d, &a);
  const char *title = a.has[FIG_MAIN] ? a.text[FIG_MAIN] : pl_title(x, "Robustness");
  const char *sub   = a.has[FIG_SUB]  ? a.text[FIG_SUB]  : mi_text("Robustness index %s", pl_num(pl_number(x, "robustness"), 3)), *cap = a.text[FIG_CAPTION];
  own = a;
  own.has[FIG_MAIN] = own.has[FIG_SUB] = own.has[FIG_CAPTION] = 0;
  fig_chart_t *c = (fig_chart_t *) mi_alloc((size_t) K, sizeof(fig_chart_t));
  double      *fr = pl_numbers(x, "fraction", NULL, n);
  mi_node     *user = a.col ? fig_colors(a.col, "col") : mi_string(FIG_HIGHLIGHT);
  for (int j = 0; j < K; j++) {
    double *m = pl_numbers(x, COLS[use[j]], NULL, n), *s = pl_maybe(x, mi_text("%s_sd", COLS[use[j]]), NULL, n), *v = pl_doubles(4 * (size_t) n), *w = v + n, *lo = w + n, *hi = lo + n;
    int     q = 0, any = 0;
    fig_chart_new(&c[j]);
    for (int i = 0; i < n; i++) if (!mi_isnan(m[i])) {
      double e = s && !mi_isnan(s[i]) ? s[i] : 0;
      any |= s && !mi_isnan(s[i]);
      v[q]    = fr[i];
      w[q]    = m[i];
      lo[q]   = m[i] - e;
      hi[q++] = m[i] + e;
    }
    c[j].ylim[1] = 0;
    fig_limits(c[j].ylim, lo, q);
    fig_limits(c[j].ylim, hi, q);
    c[j].text[FIG_MAIN]    = K > 1 ? LABS[use[j]] : title;
    c[j].text[FIG_SUB]     = K > 1 ? NULL : sub;
    c[j].text[FIG_CAPTION] = K > 1 ? NULL : cap;
    c[j].text[FIG_XLAB]    = "Fraction of features removed";
    c[j].text[FIG_YLAB]    = LABS[use[j]];
    if (any) fig_band(&c[j], "interval", v, lo, hi, q, fig_fade(FIG_MUTED, 0.3));
    if (user->n && user->v.s[0]) fig_line_of(&c[j], "curve", v, w, q, user->v.s[0], 2, NULL);
    fig_add(&c[j], 0, "points", "curve", 1, "x", fig_vec(v, q), "y", fig_vec(w, q), "shape", mi_int(19), "size", mi_dbl(0.6), "color", user, "width", mi_dbl(1), NULL);
  }
  if (K == 1) return fig_chart_figure(&c[0], &own, &d);
  fig_type_t tt = { 1.2, 2, d.fg }, tc = fig_caption_type();
  double     sh = a.ann && fig_has_text(sub) ? 1.2 * a.sub.size : 0, ch = a.ann && fig_has_text(cap) ? 0.5 + 1.1 * tc.size : 0, OMA[4] = { ch, 0, 2.5 + sh, 0 }, x0 = 0;
  fig_grid_t g;
  mi_node   *panel[3];
  fig_open(&d, 1);
  fig_grid(&g, &d, 1, K, OMA, NULL);
  for (int j = 0; j < K; j++) {
    fig_t  f;
    double cell[4];
    fig_grid_cell(&g, j, &f, cell);
    fig_chart_draw(&f, &c[j], &own);
    panel[j] = fig_panel(&f, COLS[use[j]], cell);
    if (!j) x0 = f.mai[1] / d.width;
    memcpy(g.d.mai, f.grown, sizeof(f.grown));
  }
  fig_grid_text(&g, 3, 0.5 + sh, x0, 0, title, tt);
  if (sh > 0) fig_grid_text(&g, 3, 0.3, x0, 0, sub, a.sub);
  if (ch > 0) fig_grid_text(&g, 1, 0.1, x0, 0, cap, tc);
  return fig_figure(&g.d, title, panel, K, &g.page);
}


//======================================================
// Choices along a number: bioenv(), forward_select(),
// community types, tuning
//======================================================
static void ringed (fig_chart_t *c, double x, double y) { fig_dots(c, "chosen", &x, &y, 1, 1, 2.5, FIG_HIGHLIGHT, 2); }

static void along (const pl_ctx_t *k, fig_chart_t *c, const double *x, const double *y, int n) {   // plot(x, y, type = "b", pch = 16, xaxt = "n", las = 1)
  fig_style_t s = { mi_int(16), NULL, NULL, NULL, NULL };
  fig_limits_none(c->xlim);
  fig_limits_none(c->ylim);
  fig_limits(c->xlim, x, n);
  fig_limits(c->ylim, y, n);
  c->las         = 1;
  c->no_ticks[0] = 1;
  pl_points_joined(c, k, x, y, n, s);
}

static void make_bioenv (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  int            n = pl_height(x), at = -1;
  double        *size = pl_numbers(x, "size", NULL, n), *r = pl_numbers(x, "correlation", NULL, n);
  const mi_node *best = pl_attr(x, "best");
  const char    *vars = "";
  for (size_t j = 0; best && j < best->n; j++) vars = mi_text("%s%s%s", vars, j ? ", " : "", best->v.s[j]);
  for (int i = n - 1; i >= 0; i--) if (best && size[i] == (double) best->n) at = i;
  along(k, c, size, r, n);
  c->text[FIG_MAIN] = pl_title(x, pl_true(x, "partial") ? "BIO-ENV (partial)" : "BIO-ENV");
  c->text[FIG_SUB]  = mi_text("Best: %s", vars);
  c->text[FIG_XLAB] = "Number of variables";
  c->text[FIG_YLAB] = mi_text("%s correlation with distances", pl_capital(pl_text(x, "method")));
  if (k->a->x_axis) fig_axis_at(c, 1, size, NULL, n);
  if (at >= 0) ringed(c, size[at], r[at]);
}

typedef struct { double y; } level_t;
static void paint_global (fig_t *f, const void *ctx) {   // text(usr[1], y, adj = c(-0.05, -0.4))
  const level_t *g = (const level_t *) ctx;
  static const char *const S[] = { "global model" };
  fig_mark(f, "text", "global", FIG_DATA, 1, "x", mi_dbl(f->usr[0]), "y", mi_dbl(g->y), "label", mi_string(S[0]), "size", mi_dbl(0.8), "font", mi_int(1),
           "color", mi_string(fig_color("grey40")), "h", mi_dbl(-0.05), "v", mi_dbl(-0.4), "angle", mi_dbl(0), NULL);
}

static void make_forward (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  const mi_node *g = pl_attr(x, "global"), *nb = pl_attr(x, "next_best");
  int            n = pl_height(x), more = nb && pl_height(nb) > 0, db = is(pl_text(x, "method"), "dbrda");
  double        *own = pl_numbers(x, "adj_r_squared_cum", NULL, n), *step = pl_doubles(2 * ((size_t) n + 3)), *y = step + n + 3, *ticks = pl_doubles((size_t) n + 3);
  double         next = more ? pl_numbers(nb, "adj_r_squared_cum", NULL, 1)[0] : NAN, all = g && pl_height(g) ? pl_numbers(g, "adj_r_squared", NULL, 1)[0] : NAN, wide = 0;
  const char   **labs = pl_words(n + 1), **var = pl_strings(x, "variable", NULL, n), **ink = pl_words(n + 1), *norm = pl_text(x, "norm");
  for (int i = 0; i <= n; i++) { ticks[i] = step[i] = i; y[i] = i ? own[i - 1] : 0; labs[i] = i ? var[i - 1] : "(none)"; ink[i] = k->a->plain; wide = fmax(wide, mi_isnan(y[i]) ? 0 : fabs(y[i])); }
  if (!mi_isnan(next)) wide = fmax(wide, fabs(next));
  if (!mi_isnan(all))  wide = fmax(wide, fabs(all));
  along(k, c, step, y, n + 1);
  fig_limits(c->ylim, &next, 1);
  fig_limits(c->ylim, &all, 1);
  c->ylim[0] -= 0.06 * wide;
  c->ylim[1] += 0.06 * wide;
  c->xlim[0]  = -0.3;
  c->xlim[1]  = n + (more ? 1.3 : 0.3);
  c->text[FIG_MAIN] = pl_title(x, mi_text("Forward selection by %s", db ? "db-RDA" : norm && !is(norm, "none") ? mi_text("RDA (%s)", norm) : "RDA"));
  c->text[FIG_SUB]  = mi_text("Stopped: %s", pl_text(x, "stop"));
  c->text[FIG_XLAB] = "Variables selected";
  c->text[FIG_YLAB] = FIG_MARKUP "Cumulative adjusted R^{2}";
  ticks[n + 1] = n + 1;
  if (k->a->x_axis) fig_axis_at(c, 1, ticks, NULL, n + 1 + more);
  fig_beside(c, "labels", step, y, labs, n + 1, 1, 0.8, 1, ink, 0);
  if (more && mi_isfinite(next)) {
    double       x0 = n, y0 = y[n], x1 = n + 1;
    const char **one = pl_words(1), **grey = pl_words(1);
    one[0]  = mi_text("%s\n(next best)", pl_strings(nb, "variable", NULL, 1)[0]);
    grey[0] = FIG_MUTED;
    fig_add(c, 0, "segments", "next", 1, "x", mi_dbl(x0), "y", mi_dbl(y0), "x1", mi_dbl(x1), "y1", mi_dbl(next), "color", mi_string(k->a->plain), "width", mi_dbl(1), "dash", mi_string("dotted"), NULL);
    fig_dots(c, "next", &x1, &next, 1, 1, 1, k->a->plain, 1);
    fig_beside(c, "labels", &x1, &next, one, 1, 1, 0.8, 1, grey, 0);
  }
  if (mi_isfinite(all)) {
    level_t *l = (level_t *) mi_alloc(1, sizeof(level_t));
    l->y = all;
    fig_hline(c, "global", all, fig_color("grey40"), 1, "dashed");
    fig_paint(c, 0, paint_global, l);
  }
}

static void make_types (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  static const char *const TYPES[][3] = { { "enterotype", "Enterotypes", "ch" }, { "valencia", "VALENCIA Community State Types", NULL }, { "dmm", "Dirichlet-Multinomial Mixtures", "laplace" } };
  static const char *const CRITERIA[][2] = { { "ch", "Calinski-Harabasz index" }, { "laplace", "Laplace approximation" }, { "aic", "AIC" }, { "bic", "BIC" } };
  const char    *id = pl_text(x, "method"), *own = pl_text(x, "criterion"), *crit = NULL, *name = "Community types", *said = NULL;
  const mi_node *sel = pl_attr(x, "selection");
  for (int j = 0; j < 3; j++) if (is(id, TYPES[j][0])) { name = TYPES[j][1]; crit = TYPES[j][2]; }
  for (int j = 0; j < 4; j++) if (is(own, CRITERIA[j][0])) crit = own;
  for (int j = 0; j < 4; j++) if (is(crit, CRITERIA[j][0])) said = CRITERIA[j][1];
  if (!crit || !sel || !mi_node_inherits(sel, "data.frame") || !pl_column(sel, crit)) mi_input_error(NULL, NULL, "This result has no criterion to plot.");
  int     n = pl_height(sel), *yes = pl_flags(sel, "selected", NULL, n), at = -1;
  double *v = pl_numbers(sel, crit, NULL, n), *types = pl_numbers(sel, "n_types", NULL, n);
  for (int i = n - 1; i >= 0; i--) if (yes[i] == 1) at = i;
  along(k, c, types, v, n);
  c->text[FIG_MAIN] = pl_title(x, name);
  c->text[FIG_SUB]  = at >= 0 ? mi_text("Chosen: %d types", (int) types[at]) : NULL;
  c->text[FIG_XLAB] = "Number of types";
  c->text[FIG_YLAB] = said;
  if (k->a->x_axis) fig_axis_at(c, 1, types, NULL, n);
  if (at >= 0) ringed(c, types[at], v[at]);
}

// The error by component, its bars, and what was chosen.
static void tuning (fig_chart_t *c, const double *x, const double *err, const double *sd, int n, int chosen, const char *col) {
  int     any = 0;
  double *v = pl_doubles(2 * (size_t) n), *w = v + n;
  for (int i = 0; i < n; i++) { any |= !mi_isnan(sd[i]); v[i] = err[i] - sd[i]; w[i] = err[i] + sd[i]; }
  fig_joined(c, 0, "error", x, err, n, col, 1, NULL);
  fig_dots(c, "error", x, err, n, 1, 1, col, 1);
  if (any) fig_segments_of(c, "error", x, v, x, w, n, col, 1);
  if (chosen >= 0) fig_dots(c, "chosen", &x[chosen], &err[chosen], 1, 19, 1, col, 1);
}

static void error_limits (fig_chart_t *c, const double *err, const double *sd, int n) {
  fig_limits_none(c->ylim);
  for (int i = 0; i < n; i++) { double e = mi_isnan(sd[i]) ? 0 : sd[i], v[2] = { err[i] - e, err[i] + e }; fig_limits(c->ylim, v, 2); }
}

static void make_splsda_tune (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  const mi_node *tab = mi_node_get(x, "error"), *best = pl_need(mi_node_get(x, "n_features"), "n_features", 0);
  int            n = pl_height(tab), H = (int) best->n, many = 0;
  double        *nf = pl_numbers(tab, "n_features", NULL, n), *err = pl_numbers(tab, "error", NULL, n), *sd = pl_numbers(tab, "error_sd", NULL, n), *comp = pl_numbers(tab, "component", NULL, n);
  const char   **pal = fig_palette(H);
  fig_limits_none(c->xlim);
  fig_limits(c->xlim, nf, n);
  error_limits(c, err, sd, n);
  for (int i = 1; i < n; i++) many |= nf[i] != nf[0];
  c->log[0]         = many && c->xlim[0] > 0;
  c->text[FIG_MAIN] = "sPLS-DA tuning";
  c->text[FIG_XLAB] = "Number of features";
  c->text[FIG_YLAB] = is(pl_text(x, "measure"), "ber") ? "Balanced error rate" : "Error rate";
  line_legend(c, 1, names_of(best), H, pal, NULL, 1, 19);
  for (int h = 0; h < H; h++) {
    double *v = pl_doubles(3 * (size_t) n), *w = v + n, *s = w + n;
    int     m = 0, at = -1;
    for (int i = 0; i < n; i++) if (comp[i] == h + 1) { if (at < 0 && nf[i] == mi_doubles(best)[h]) at = m; v[m] = nf[i]; w[m] = err[i]; s[m++] = sd[i]; }
    tuning(c, v, w, s, m, at, pal[h]);
  }
  (void) k;
}

static void make_diablo_tune (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  const mi_node     *tab = mi_node_get(x, "error"), *best = pl_need(mi_node_get(x, "n_features"), "n_features", 0), *rep = pl_need(mi_node_get(x, "error_repeats"), "error_repeats", 1);
  int                n = pl_height(tab), B = (int) best->n, H = mi_int_of(mi_node_attr(rep, "dim"), 1), most = 0, same = 1, n1 = 0;
  const char *const *bn = names_of(best);
  double            *err = pl_numbers(tab, "error", NULL, n), *sd = pl_numbers(tab, "error_sd", NULL, n), *comp = pl_numbers(tab, "component", NULL, n);
  const char       **lab = pl_words(n), **pal = fig_palette(H), **first = pl_words(n), *blocks = "";
  for (int i = 0; i < n; i++) lab[i] = "";
  for (int b = 0; b < B; b++) {
    double *v = pl_numbers(tab, bn[b], NULL, n);
    blocks = mi_text("%s%s%s", blocks, b ? "_" : "", bn[b]);
    for (int i = 0; i < n; i++) lab[i] = mi_text("%s%s%s", lab[i], b ? "_" : "", mi_as_character(v[i]));
  }
  for (int i = 0; i < n; i++) if (comp[i] == 1) first[n1++] = lab[i];
  for (int h = 0; h < H; h++) {
    int m = 0;
    for (int i = 0; i < n; i++) if (comp[i] == h + 1) { same &= m < n1 && is(lab[i], first[m]); m++; }
    same &= m == n1;
    if (m > most) most = m;
  }
  c->xlim[0] = 1;
  c->xlim[1] = most;
  error_limits(c, err, sd, n);
  c->text[FIG_MAIN] = "DIABLO tuning";
  c->text[FIG_XLAB] = mi_text("Features (%s)", blocks);
  c->text[FIG_YLAB] = is(pl_text(x, "measure"), "ber") ? "Balanced error rate" : "Error rate";
  c->no_ticks[0]    = same;
  line_legend(c, 1, pl_columns(rep), H, pal, NULL, 1, 19);
  double *place = pl_doubles((size_t) n);
  for (int i = 0; i < n; i++) place[i] = i + 1;
  if (same) fig_axis_names(c, 1, place, first, most, 0.7, 2, 1);
  for (int h = 0; h < H; h++) {
    double *w = pl_doubles(2 * (size_t) n), *s = w + n;
    int     m = 0, at = -1;
    for (int i = 0; i < n; i++) if (comp[i] == h + 1) {
      int ok = 1;
      for (int b = 0; b < B && ok; b++) ok = pl_numbers(tab, bn[b], &i, 1)[0] == mi_doubles(best->v.list[b])[h];
      if (at < 0 && ok) at = m;
      w[m]   = err[i];
      s[m++] = sd[i];
    }
    tuning(c, place, w, s, m, at, pal[h]);
  }
  (void) k;
}


//======================================================
// da_sensitivity(): the effects by a setting
//======================================================
typedef struct { int n; const double *y; const char **name, **color; const int *bold; } ends_t;
static void paint_ends (fig_t *f, const void *ctx) {   // The features' names, beside the last of their points.
  const ends_t *e = (const ends_t *) ctx;
  double        x = f->log[0] ? pow(10, f->usr[1]) : f->usr[1];
  for (int k = 0; k < e->n; k++) fig_beside_now(f, "labels", &x, &e->y[k], &e->name[k], 1, 4, 0.7, e->bold[k] ? 2 : 1, &e->color[k], 0);
}

static void make_sensitivity (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {

  const mi_node *runs = pl_attr(x, "runs"), *summ = pl_attr(x, "summary"), *want = pl_given(k->args, "covariate"), *par = pl_given(k->args, "parameter"), *settings = pl_attr(x, "settings");
  double         most = pl_count_arg(k->args, "n_features", 30);
  if (most < 1) mi_input_error("n_features", NULL, "`n_features` must be at least 1.");
  if (!runs || !summ) mi_input_error("x", NULL, "`x` has lost its `runs` or `summary` attribute.");
  int          n = pl_height(x), ns = pl_height(summ), nr = pl_height(runs), n_cov;
  const char **cov = pl_strings(x, "covariate", NULL, n), **scov = pl_strings(summ, "covariate", NULL, ns), **covs, *covariate = NULL;
  int         *passed = pl_flags(summ, "passed", NULL, ns);
  n_cov = pl_unique(cov, n, &covs);
  if (n_cov) {   // (Among the tested ones, unless asked for.)
    const char **tested = pl_words(n_cov);
    int          nt = 0, missing = 0;
    for (int i = 0; i < n; i++) missing |= !cov[i];
    for (int j = 0; j < n_cov; j++) for (int i = 0; i < ns; i++) if (passed[i] >= 0 && is(scov[i], covs[j])) { tested[nt++] = covs[j]; break; }
    covariate = want && want->type == MI_T_STRING && want->n == 1 ? want->v.s[0] : NULL;
    if (!want) {
      covariate = pl_text(x, "covariate");
      if (!covariate) covariate = covs[0];
      if (nt && pl_find(tested, nt, covariate) < 0) covariate = tested[0];
    }
    if (!covariate || pl_find(covs, n_cov, covariate) < 0) mi_input_error("covariate", NULL, "`covariate` must be one of %s.", mi_name_list(covs, n_cov));
    (void) missing;
  }
  #define IN_COV(v) (covariate ? is(v, covariate) : !(v))

  // The setting that varies, and the runs that differ in it alone.
  const char *eff_name = pl_text(x, "effect_name"), **varied = pl_words((int) runs->n), *parameter = NULL;
  int         nv = 0;
  if (!eff_name) mi_input_error(NULL, NULL, "plot_curve() draws effect sizes, and `%s` gives none: use plot_heatmap().", pl_text(x, "method"));
  for (size_t j = 0; j < runs->n; j++) if (!pl_among(names_of(runs)[j], "run parameter setting")) varied[nv++] = names_of(runs)[j];
  if (par) parameter = par->type == MI_T_STRING && par->n == 1 ? par->v.s[0] : "";
  else {
    for (int j = 0; j < nv && !parameter; j++) if (mi_is_numeric(pl_column(runs, varied[j]))) parameter = varied[j];
    if (!parameter) parameter = varied[0];
  }
  if (!parameter || pl_find(varied, nv, parameter) < 0) mi_input_error("parameter", NULL, "`parameter` must be one of %s.", mi_name_list(varied, nv));
  const mi_node *pc = pl_column(runs, parameter), *ps = mi_node_get(settings, parameter), *base = ps ? mi_node_get(ps, "base") : NULL, *vals = ps ? mi_node_get(ps, "values") : NULL;
  int            numeric = mi_is_numeric(pc) && !mi_node_inherits(pc, "factor"), first = -1, m = 0, *sel = (int *) mi_alloc((size_t) nr + 1, sizeof(int));
  const char   **pt = pl_strings(runs, parameter, NULL, nr), **key = pl_words(nr), *held = NULL;
  double        *pn = numeric ? pl_numbers(runs, parameter, NULL, nr) : NULL, base_v = NAN;
  int            has_base = base && base->type != MI_T_NULL && base->n > 0;
  if (numeric && has_base && !mi_one_number(base, &base_v)) has_base = 0;
  if (numeric && has_base && is(parameter, "pseudocount") && base_v <= 0) has_base = 0;
  #define SET(i) (numeric ? !mi_isnan(pn[i]) : pt[i] != NULL)
  for (int i = 0; i < nr; i++) key[i] = "";
  for (int j = 0; j < nv; j++) if (!is(varied[j], parameter)) {
    const char **v = pl_strings(runs, varied[j], NULL, nr);
    for (int i = 0; i < nr; i++) key[i] = mi_text("%s\r%s", key[i], v[i] ? v[i] : "NA");
  }
  for (int i = nr - 1; i >= 0; i--) if (SET(i)) first = i;
  for (int j = 0; j < nv; j++) if (!is(varied[j], parameter)) {
    const char *v = pl_strings(runs, varied[j], &first, 1)[0];
    if (v) held = mi_text("%s%s%s = %s", held ? held : "", held ? ", " : "", varied[j], v);
  }
  for (int i = 0; i < nr; i++) if (is(key[i], key[first]) && (SET(i) || !numeric || has_base)) sel[m++] = i;
  double      *xv = pl_doubles(2 * (size_t) m), *run = pl_numbers(runs, "run", sel, m);
  const char **labs = NULL;
  int          n_lab = 0;
  if (numeric) for (int i = 0; i < m; i++) xv[i] = mi_isnan(pn[sel[i]]) ? (has_base ? base_v : NAN) : pn[sel[i]];
  else {
    int          miss = 0, had = 0, nu;
    const char **u, **own = pl_words(nr + (vals ? (int) vals->n : 0) + 1), **t = pl_strings(runs, parameter, sel, m);
    for (int i = 0; i < m; i++) miss |= !t[i];
    if (vals && vals->type != MI_T_NULL && vals->n) { const char **s = mi_labels(vals); for (size_t j = 0; j < vals->n; j++) had |= !s[j]; if (miss && !had) own[n_lab++] = NULL; for (size_t j = 0; j < vals->n; j++) own[n_lab++] = s[j]; }
    else { nu = pl_unique(t, m, &u); if (miss) own[n_lab++] = NULL; for (int j = 0; j < nu; j++) own[n_lab++] = u[j]; }
    for (int i = 0; i < m; i++) { xv[i] = NAN; for (int j = n_lab - 1; j >= 0; j--) if (t[i] ? is(own[j], t[i]) : !own[j]) xv[i] = j + 1; }
    labs = pl_words(n_lab);
    for (int j = 0; j < n_lab; j++) labs[j] = own[j] ? own[j] : base && base->type == MI_T_STRING && base->n ? base->v.s[0] : "base";
  }
  int *o = pl_order(xv, m);
  double *at = pl_doubles(2 * (size_t) m), *at_run = at + m;
  for (int i = 0; i < m; i++) { at[i] = xv[o[i]]; at_run[i] = run[o[i]]; }

  // The features with the largest effects in the base run, of those rejected.
  double      *xrun = pl_numbers(x, "run", NULL, n), *eff = pl_numbers(x, "effect", NULL, n), *n_rej = pl_numbers(summ, "n_reject", NULL, ns);
  int         *rej = pl_flags(x, "reject", NULL, n), *sf = (int *) mi_alloc((size_t) ns + 1, sizeof(int)), nf = 0, any_base = 0, any_run = 0, *place, picked = 0, tested_any = 0;
  const char **feat = pl_strings(x, "feature", NULL, n), **sfeat = pl_strings(summ, "feature", NULL, ns);
  for (int i = 0; i < ns; i++) if (IN_COV(scov[i])) sf[nf++] = i;
  const char **name = pl_words(nf);
  for (int j = 0; j < nf; j++) name[j] = sfeat[sf[j]];
  (void) mi_match_names(feat, n, name, nf, &place);
  double *eff0 = pl_doubles(2 * (size_t) nf), *neg = eff0 + nf;
  char   *base_rej = (char *) mi_alloc((size_t) nf + 1, 1), *seen = (char *) mi_alloc((size_t) nf + 1, 1);
  memset(base_rej, 0, (size_t) nf + 1);
  memset(seen, 0, (size_t) nf + 1);
  for (int j = 0; j < nf; j++) eff0[j] = MI_NA_REAL;
  for (int i = 0; i < n; i++) if (IN_COV(cov[i]) && place[i] >= 0 && xrun[i] == 0) { int j = place[i]; if (!seen[j]) { eff0[j] = eff[i]; seen[j] = 1; } if (rej[i] == 1) base_rej[j] = 1; }
  for (int j = 0; j < nf; j++) { any_base |= base_rej[j]; any_run |= n_rej[sf[j]] > 0; neg[j] = mi_isnan(eff0[j]) ? NAN : -fabs(eff0[j]); tested_any |= passed[sf[j]] >= 0; }
  int *by = pl_order(neg, nf), F = 0, *feats = (int *) mi_alloc((size_t) nf + 1, sizeof(int)), *slot = (int *) mi_alloc((size_t) nf + 1, sizeof(int));
  for (int j = 0; j < nf; j++) slot[j] = -1;
  for (int j = 0; j < nf; j++) {
    int f = by[j], ok = any_base ? base_rej[f] : any_run ? n_rej[sf[f]] > 0 : 1;
    if (!ok) continue;
    picked++;
    if (F < most) { slot[f] = F; feats[F++] = f; }
  }
  double *y = pl_doubles((size_t) F * m + 1), *line = pl_doubles((size_t) m);
  int    *solid = (int *) mi_alloc((size_t) F * (size_t) m + 1, sizeof(int));
  for (int j = 0; j < F * m; j++) { y[j] = MI_NA_REAL; solid[j] = 1; }
  c->ylim[0] = c->ylim[1] = 0;
  for (int i = 0; i < n; i++) if (IN_COV(cov[i]) && place[i] >= 0 && slot[place[i]] >= 0) for (int r = 0; r < m; r++) if (at_run[r] == xrun[i]) {
    y[slot[place[i]] * m + r]     = eff[i];
    solid[slot[place[i]] * m + r] = rej[i] == 1 ? 19 : 1;
    fig_limits(c->ylim, &eff[i], 1);
    break;
  }
  double      lb = pl_number(x, "log_base");
  const char *units = mi_isnan(lb) ? "" : fabs(lb - exp(1)) <= 1.5e-8 * lb ? " (natural log)" : mi_text(" (log%s)", pl_num(lb, 3));
  c->text[FIG_MAIN]    = pl_title(x, mi_text("Sensitivity of %s", pl_da_method(pl_text(x, "method"))));
  c->text[FIG_YLAB]    = mi_text("%s%s%s%s", eff_name, units, covariate ? ", " : "", covariate ? covariate : "");
  c->text[FIG_XLAB]    = is(parameter, "pseudocount") ? "Pseudocount" : is(parameter, "zeros") ? "Zero replacement" : is(parameter, "scale_sd") ? "scale_sd (gamma)" : is(parameter, "norm") ? "Normalization" : parameter;
  c->text[FIG_CAPTION] = mi_text("%s%s%s%s", tested_any ? "Filled: rejected; bold: the same decision in every run" : "Not tested: estimates only", held ? "; with " : "", held ? held : "",
                                 F < picked ? mi_text("; top %d of %d shown", F, picked) : "");
  if (numeric) { fig_limits_none(c->xlim); fig_limits(c->xlim, at, m); }
  else { c->xlim[0] = 1; c->xlim[1] = n_lab; }
  c->log[0] = is(parameter, "pseudocount");
  const char **pal = fig_palette(F > 0 ? F : 1), **said = pl_words(F);
  for (int j = 0; j < F; j++) said[j] = name[feats[j]];
  c->right      = said;
  c->n_right    = F;
  c->right_font = 2;
  c->right_size = 0.7;
  if (!numeric) {
    double *tick = pl_doubles((size_t) n_lab);
    for (int j = 0; j < n_lab; j++) tick[j] = j + 1;
    c->no_ticks[0] = 1;
    fig_axis_names(c, 1, tick, labs, n_lab, 0, -1, 1);
  }
  fig_hline(c, "guide", 0, k->a->plain, 1, "dotted");
  ends_t *e = (ends_t *) mi_alloc(1, sizeof(ends_t));
  double *ey = pl_doubles((size_t) F + 1);
  int    *bold = (int *) mi_alloc((size_t) F + 1, sizeof(int));
  e->name  = pl_words(F);
  e->color = pl_words(F);
  e->n     = 0;
  for (int j = 0; j < F; j++) {
    memcpy(line, y + (size_t) j * m, (size_t) m * sizeof(double));
    fig_line_of(c, "effect", at, line, m, pal[j], 1, NULL);
    fig_add(c, 0, "points", "effect", 1, "x", fig_vec(at, m), "y", fig_vec(line, m), "shape", fig_ints(solid + (size_t) j * m, m), "size", mi_dbl(1), "color", mi_string(pal[j]), "width", mi_dbl(1), NULL);
    if (m && mi_isfinite(line[m - 1])) { ey[e->n] = line[m - 1]; e->name[e->n] = said[j]; e->color[e->n] = pal[j]; bold[e->n++] = passed[sf[feats[j]]] == 1; }
  }
  e->y    = ey;
  e->bold = bold;
  fig_paint(c, 0, paint_ends, e);
  #undef SET
  #undef IN_COV
}


//======================================================
// titan(): the sums of z along the gradient
//======================================================
static double cell_of (const mi_node *df, const char *row, const char *col) {
  const mi_node *rn = mi_node_attr(df, "row.names");
  int            n = pl_height(df), at = rn && rn->type == MI_T_STRING ? pl_find(rn->v.s, n, row) : -1;
  double        *v = at >= 0 ? pl_maybe(df, col, &at, 1) : NULL;
  return v ? v[0] : NAN;
}

static void make_titan (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  static const char *const LABS[] = { "z- (decreasers)", "z+ (increasers)" };
  static const int         SHAPE[] = { 16, 1 };
  const mi_node *sz = pl_attr(x, "sumz"), *cm = pl_attr(x, "community"), *user = pl_given(k->args, "col"), *fl = mi_node_get(k->args, "filter");
  int            filter = pl_flag_arg(k->args, "filter", 0), nb = pl_attr(x, "n_bootstraps") ? (int) pl_number(x, "n_bootstraps") : 0, any = 0;
  if (!sz || !cm) mi_input_error(NULL, NULL, "This TITAN result has lost its sums of z (subsetting drops them).");
  (void) fl;
  int          n = pl_height(sz);
  double      *at = pl_numbers(sz, "split", NULL, n), *y[2] = { pl_numbers(sz, filter ? "fsumz_minus" : "sumz_minus", NULL, n), pl_numbers(sz, filter ? "fsumz_plus" : "sumz_plus", NULL, n) }, yr[2] = { 0, 0 };
  const char  *rows[2] = { filter ? "fsumz-" : "sumz-", filter ? "fsumz+" : "sumz+" }, **cols = user ? pl_colors(user, 2) : pl_words(2);
  if (!user) { cols[0] = "#0072B2"; cols[1] = "#D55E00"; }
  int has[2] = { 0, 0 };
  for (int j = 0; j < 2; j++) { for (int i = 0; i < n; i++) has[j] |= !mi_isnan(y[j][i]); any |= has[j]; fig_limits(yr, y[j], n); }
  if (filter && !any) mi_input_error("filter", NULL, "There are no filtered sums: they need bootstrap resamples and indicator features.");
  double top = yr[1] + 0.12 * (yr[1] - yr[0]) + 1e-9;
  fig_limits_none(c->xlim);
  fig_limits(c->xlim, at, n);
  for (int j = 0; j < 2; j++) { double q[2] = { cell_of(cm, rows[j], "q05"), cell_of(cm, rows[j], "q95") }; fig_limits(c->xlim, q, 2); }
  c->ylim[0] = fmin(yr[0], 0);
  c->ylim[1] = top;
  c->las     = 1;
  c->framed  = 1;
  c->text[FIG_MAIN]    = pl_title(x, "Community change (TITAN)");
  c->text[FIG_SUB]     = mi_text("Change points: z- %s, z+ %s", pl_num(cell_of(cm, rows[0], "change_point"), 3), pl_num(cell_of(cm, rows[1], "change_point"), 3));
  c->text[FIG_CAPTION] = mi_text("Sum of the z scores of the %s features that are z- or z+ at each split%s", filter ? "indicator" : "analysed", nb > 0 ? mi_text("; bars: 5%%-95%% of %d bootstrap maxima", nb) : "");
  c->text[FIG_XLAB]    = "Gradient";
  c->text[FIG_YLAB]    = filter ? "Filtered sum(z)" : "sum(z)";
  line_legend(c, 1, LABS, 2, cols, NULL, 1, 16);
  c->legend.shape   = SHAPE;
  c->legend.n_shape = 2;
  for (int j = 0; j < 2; j++) if (has[j]) {
    fig_line_of(c, "sum", at, y[j], n, cols[j], 1, NULL);
    fig_dots(c, "sum", at, y[j], n, SHAPE[j], 0.7, cols[j], 1);
  }
  for (int j = 0; j < 2; j++) {
    double cp = cell_of(cm, rows[j], "change_point"), lo = cell_of(cm, rows[j], "q05"), hi = cell_of(cm, rows[j], "q95"), yy = top - j * 0.05 * (yr[1] - yr[0]);
    if (mi_isnan(cp)) continue;
    fig_vline(c, "change", cp, cols[j], 1, "dashed");
    if (!mi_isnan(lo)) fig_segments_of(c, "change", &lo, &yy, &hi, &yy, 1, cols[j], 3);
    fig_dots(c, "change", &cp, &yy, 1, 16, 1, cols[j], 1);
  }
}



//======================================================
// spiec_easi_*(): the path of the instability
//======================================================
static void make_stability (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  const mi_node *lam = pl_attr(x, "lambda"), *inst = pl_attr(x, "instability");
  double         sel = pl_number(x, "lambda_selected"), cap = pl_number(x, "max_instability"), at = NAN;
  if (!lam || !inst || !pl_attr(x, "lambda_selected") || !pl_attr(x, "max_instability")) mi_input_error("x", NULL, "plot_curve() needs the StARS path of a spiec_easi_mb() or spiec_easi_glasso() result.");
  int           n = (int) lam->n;
  const double *l = mi_doubles(lam), *y = mi_doubles(inst);
  double       *ll = pl_doubles((size_t) n);
  for (int i = n - 1; i >= 0; i--) {
    if (l[i] <= 0) mi_input_error("x", NULL, "plot_curve() needs positive lambdas (a log scale).");
    ll[i] = log(l[i]);
    if (l[i] == sel) at = y[i];
  }
  reversed(c, ll, n);
  if (n == 1) { c->xlim[0] = ll[0] + 0.5; c->xlim[1] = ll[0] - 0.5; }
  c->ylim[0] = c->ylim[1] = 0;
  fig_limits(c->ylim, y, n);
  fig_limits(c->ylim, &cap, 1);
  c->las            = 1;
  c->text[FIG_MAIN] = pl_title(x, "SPIEC-EASI");
  c->text[FIG_SUB]  = mi_text("lambda = %s selected", pl_num(sel, 3));
  c->text[FIG_XLAB] = "log(lambda)";
  c->text[FIG_YLAB] = "Instability";
  fig_style_t s = { mi_int(20), NULL, mi_string(FIG_MUTED), NULL, NULL };
  fig_args_t a   = *k->a;
  pl_ctx_t   own = *k;
  a.col = NULL;   // (`col` is the heat map's.)
  own.a = &a;
  pl_points_joined(c, &own, ll, y, n, s);
  double lx = log(sel);
  fig_hline(c, "cap", cap, fig_color("grey40"), 1, "dashed");
  fig_vline(c, "lambda", lx, FIG_HIGHLIGHT, 1, "dashed");
  if (!mi_isnan(at)) fig_dots(c, "lambda", &lx, &at, 1, 19, 1, FIG_HIGHLIGHT, 1);
}


const pl_plot_t PLOTS_CURVE[] = {
  { "ord",                       "curve",       plot_ord_curve,       NULL },
  { "dist",                      "curve",       make_stability,       NULL },
  { "rarefaction_curve",         "curve",       make_rarefaction,     NULL },
  { "hill_extrapolation",        "curve",       make_extrapolation,   NULL },
  { "species_accumulation",      "curve",       make_accumulation,    NULL },
  { "species_pool_accumulation", "curve",       make_pool,            NULL },
  { "power",                     "curve",       make_power,           NULL },
  { "random_forest",             "roc pr curve", NULL,                draw_forest },
  { "coda_lasso coda_lasso_pairwise elastic_net", "path cv pr", make_lasso, NULL },
  { "prc",                       "prc",         make_prc,             NULL },
  { "mantel_correlogram phylo_signal", "correlogram", make_correlogram, NULL },
  { "volatility",                "volatility",  make_volatility,      NULL },
  { "feature_volatility",        "volatility",  NULL,                 draw_feature_volatility },
  { "core_features",             "curve",       NULL,                 draw_core_size },
  { "core_occupancy",            "curve",       make_occupancy_curve, NULL },
  { "assoc_rmt",                 "curve",       make_rmt,             NULL },
  { "network_robustness",        "curve",       NULL,                 draw_robustness },
  { "bioenv",                    "curve",       make_bioenv,          NULL },
  { "forward_select",            "curve",       make_forward,         NULL },
  { "types",                     "curve",       make_types,           NULL },
  { "splsda_tune",               "curve",       make_splsda_tune,     NULL },
  { "diablo_tune",               "curve",       make_diablo_tune,     NULL },
  { "da_sensitivity",            "curve",       make_sensitivity,     NULL },
  { "titan",                     "curve",       make_titan,           NULL },
  { NULL, NULL, NULL, NULL }
};
