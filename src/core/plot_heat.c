// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Heat maps (figure.h, plot.h): distances, tables of associations and of log fold
// changes, the confusion matrix of a random forest, prevalences, patterns of zeros, runs
// of a sensitivity analysis. Ported from mieco's own R code, whose functions are named
// here (plot_mieco_dist(), R/plot_dist.r; ancombc_plot_heatmap(), R/plot_ancombc.r; and
// so on). That of plot_abundance() is in plot_table.c.

#include "plot.h"
#include "assoc.h"
#include "call.h"
#include "clust.h"
#include "frame.h"
#include "hclust.h"
#include "stats.h"

static int    is      (const char *a, const char *b) { return a && b && strcmp(a, b) == 0; }
static double larger  (double a, double b) { return a > b ? a : b; }
static double smaller (double a, double b) { return a < b ? a : b; }
static const char *plain_number (double v) { return fig_format(&v, 1)[0]; }
static const char *const *names_of (const mi_node *x) { const mi_node *nm = x ? mi_node_attr(x, "names") : NULL; return nm && nm->type == MI_T_STRING ? nm->v.s : NULL; }
static double csi (const fig_t *f) { return fig_line(f, 1); }

static void lost (const char *what) { mi_input_error("x", NULL, "`x` has lost the attributes its plots read (rows taken with `[` drop them): plot the whole result of %s.", what); }


//======================================================
// The parts that they share.
//======================================================
// nx by ny cells about 1, 2, ...; z: the colour of each, the lowest row first.
static void grid (fig_chart_t *c, const int *z, int nx, int ny, const char *const *pal, int k, const char *border) {
  fig_add_mark(c, 1, fig_image_node("cells", FIG_DATA, 1, fig_edges(0.5, nx), nx, fig_edges(0.5, ny), ny, z, pal, k, border, 1));
}

static void field (fig_chart_t *c, int nx, int ny) {   // image()'s window; its axes are names.
  c->xlim[0]  = c->ylim[0] = 0.5;
  c->xlim[1]  = nx + 0.5;
  c->ylim[1]  = ny + 0.5;
  c->exact[0] = c->exact[1] = c->no_ticks[0] = c->no_ticks[1] = 1;
}

static const char *const *upward (const char *const *s, int n) {   // Names from the top, as they are from the bottom.
  const char **v = pl_words(n);
  for (int j = 0; j < n; j++) v[j] = s[n - 1 - j] ? s[n - 1 - j] : "NA";
  return v;
}
static double *places (int n) { double *v = pl_doubles((size_t) n); for (int j = 0; j < n; j++) v[j] = j + 1; return v; }

typedef struct { const char *const *pal, *title; int k, n_marks, inside; double lo, hi; const double *marks; } colorkey_t;
static void paint_key (fig_t *f, const void *ctx) {   // dist_plot_key(), beside the plot; `inside`: its title within the plot's height.
  const colorkey_t *k = (const colorkey_t *) ctx;
  double       r[4];
  fig_region(f, r);
  double w = r[1] - r[0], box[4] = { r[1] + 0.04 * w, r[2], r[1] + 0.08 * w, k->inside ? r[3] - fig_key_title(f) : r[3] };
  fig_key(f, k->pal, k->k, k->lo, k->hi, k->title, box, k->marks, k->n_marks);
}
static void add_key (fig_chart_t *c, const char *const *pal, int k, double lo, double hi, const char *title, const double *marks, int n_marks, int inside) {
  colorkey_t *s = (colorkey_t *) mi_alloc(1, sizeof(colorkey_t)), v = { pal, title, k, n_marks, inside, lo, hi, marks };
  *s = v;
  fig_paint(c, 0, paint_key, s);
}

// The values written in the cells, as large as they fit, up to `size` (plot_cell_cex()).
typedef struct { int n, nx, ny, fitted; const double *x, *y; const char *const *label, *const *color; const int *font; double size; } values_t;
static void paint_values (fig_t *f, const void *ctx) {
  const values_t *v = (const values_t *) ctx;
  double          r[4], size = v->size;
  fig_region(f, r);
  if (v->fitted) {
    double w = fig_widest(f, v->label, v->n, 1, 2), fit = 0.9 * (r[3] - r[2]) / v->ny / fig_line(f, 1);
    if (w > 0) fit = smaller(fit, 0.9 * (r[1] - r[0]) / v->nx / w);
    size = larger(0.3, smaller(size, fit));
  }
  fig_mark(f, "text", "values", FIG_DATA, 1, "x", fig_vec(v->x, v->n), "y", fig_vec(v->y, v->n), "label", mi_strings(v->label, v->n), "size", mi_dbl(size),
           "font", v->font ? fig_ints(v->font, v->n) : mi_int(1), "color", fig_strs(v->color, v->n), "h", mi_dbl(0.5), "v", mi_dbl(MI_NA_REAL), "angle", mi_dbl(0), NULL);
}
static void add_values (fig_chart_t *c, values_t v) {
  if (!v.n) return;
  values_t *s = (values_t *) mi_alloc(1, sizeof(values_t));
  *s = v;
  fig_paint(c, 0, paint_values, s);
}

static const char *decimals (double v, int digits) {   // formatC(round(v, digits), format = "f"), without a "-0.00"
  // (A value that is exactly halfway between two of that many decimals, such as
  // 0.125 at two: the C library of Linux gives the even one and that of Windows the
  // larger. So the even one is chosen here, and the libraries agree on the rest.)
  if (mi_isfinite(v) && fabs(v) < 1e15) {
    double p = pow(10, digits), t = v * p, low = floor(t);
    if (t - low == 0.5 && fma(v, p, -t) == 0) v = (fmod(low, 2) == 0 ? low : low + 1) / p;
  }
  const char *s = mi_text("%.*f", digits, v);
  return *s == '-' && strspn(s + 1, "0.") == strlen(s + 1) ? s + 1 : s;
}
static int digits_arg (const mi_node *args) {
  const mi_node *x = mi_node_get(args, "digits");
  double         d = 2;
  if (x && (!mi_one_number(x, &d) || !(d >= 0))) mi_input_error("digits", NULL, "`digits` must be a number of at least 0.");
  return (int) smaller(d, 15);
}
static double count_arg (const mi_node *args, const char *name, double dflt) {
  double n = pl_count_arg(args, name, dflt);
  if (n < 1) mi_input_error(name, NULL, "`%s` must be at least 1.", name);
  return n;
}

// The margins that hold the names of the rows and columns, the names across and turned,
// and the caption under those (plot_axis(), plot_draw_caption()).
typedef struct { const char *const *row, *const *col; int nr, nc, bold, key, title; double size, left; } room_t;
static void sides (fig_t *f, const void *ctx, double mai[4]) {
  const room_t *s = (const room_t *) ctx;
  mai[1] = larger(mai[1], fig_widest(f, s->row, s->nr, s->size, s->bold ? 2 : 1) + s->left);
  if (!s->col) return;
  mai[0] = larger(mai[0], fig_widest(f, s->col, s->nc, s->size, 1) + 0.6);
  if (s->title) {   // An axis title under the names: core_heatmap().
    double line = larger(mai[0] / csi(f) - 1.5, 2);
    mai[3]       = larger(mai[3], 1);
    f->foot_from = larger(mai[0], (line + 1) * csi(f));
    f->foot      = (line + 1) * csi(f) + 0.3 * fig_lu(f);
    return;
  }
  // (The key is 4% to 8% of the plot's width right of it, its labels after that.)
  if (s->key) mai[3] = larger(mai[3], (0.1 * (f->w - mai[1]) + 0.55) / 1.1);
  f->foot      = mai[0] - 0.25;
  f->foot_from = mai[0];
}
static void add_sides (fig_chart_t *c, room_t v) {
  room_t *s = (room_t *) mi_alloc(1, sizeof(room_t));
  *s = v;
  c->sides     = sides;
  c->sides_ctx = s;
}

// Names of rows of which some are in bold.
typedef struct { const char *const *label; const int *font; int n; double size, off; } rows_t;
static void paint_rows (fig_t *f, const void *ctx) {
  const rows_t *s = (const rows_t *) ctx;
  double        r[4], *y = pl_doubles((size_t) s->n), size;
  fig_region(f, r);
  for (int j = 0; j < s->n; j++) y[j] = fig_y(f, j + 1);
  size = larger(0.3, smaller(s->size, (r[3] - r[2]) / s->n / (1.05 * fig_line(f, 1))));
  fig_mark(f, "text", "y-axis", FIG_INCHES, 0, "x", mi_dbl(r[0] - s->off * fig_lu(f)), "y", fig_vec(y, s->n), "label", mi_strings(s->label, s->n), "size", mi_dbl(size), "font", fig_ints(s->font, s->n),
           "color", mi_string(f->d->axis.color), "h", mi_dbl(1), "v", mi_dbl(0.5), "angle", mi_dbl(0), NULL);
}
void pl_row_names (fig_chart_t *c, const char *const *label, const int *font, int n, double size, double off) {
  rows_t *s = (rows_t *) mi_alloc(1, sizeof(rows_t)), v = { label, font, n, size, off };
  *s = v;
  if (n) fig_paint(c, 0, paint_rows, s);
}

static const fig_cats_t *names (const double *at, const char *const *labels, int n, double size) {   // Without ticks.
  fig_cats_t *t = (fig_cats_t *) mi_alloc(1, sizeof(fig_cats_t)), v = { at, labels, n, size, 1, 1, NULL, 0 };
  *t = v;
  return t;
}


//======================================================
// The order of clustered samples: dist_clust_order(), of
// n (n - 1) / 2 distances; and how it is called.
//======================================================
static int *order_of (const double *d, int n, const char *clust) {
  int *o = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  for (int i = 0; i < n; i++) o[i] = i;
  if (n < 3 || is(clust, "none")) return o;
  size_t m = (size_t) n * (size_t) (n - 1) / 2, bad = 0;
  for (size_t j = 0; j < m; j++) bad += !mi_isfinite(d[j]);
  if (bad) mi_input_error("x", NULL, "The samples can't be clustered: %d distance%s not finite (NaN or infinite).", (int) bad, bad == 1 ? " is" : "s are");
  if (is(clust, "pcoa")) clust_by_pcoa(d, n, 1, o);
  else clust_by_linkage(d, n, clust, o);
  for (int i = 0; i < n; i++) o[i]--;
  return o;
}
static const char *how_ordered (const char *clust) {   // dist_plot_order_name()
  return !clust || is(clust, "none") ? NULL : is(clust, "pcoa") ? "ordered by PCoA axis 1" : mi_text("clustered (%s linkage)", clust);
}
static const char *clust_of (const mi_node *x) {   // dist_clust_of()
  const mi_node *c = mi_node_get(mi_node_attr(x, ".mieco"), "clust");
  return c && c->type == MI_T_STRING && c->n == 1 ? c->v.s[0] : NULL;
}


//======================================================
// plot_mieco_dist()
//======================================================
static const struct { const char *id, *key; int diverging, n; double lim, marks[2]; } ASSEMBLY[] = {   // ASSEMBLY_DISTS
  { "beta_nti",        "betaNTI",    1, 2, 0, { -2, 2 } },
  { "raup_crick_bray", "RC (Bray)",  1, 2, 1, { -0.95, 0.95 } },
  { "raup_crick_null", "Raup-Crick", 0, 0, 1, { 0, 0 } }
};

static mi_node *draw_dist (const mi_node *x, const char *type, const mi_node *args, const mi_node *device) {
  fig_dev_t   d;
  fig_args_t  a;
  fig_chart_t c;
  fig_t       f;
  (void) type;
  fig_device(device, &d);
  fig_args_read(args, &d, &a);
  int            key = pl_flag_arg(args, "key", 1), n = 0;
  const mi_node *size = pl_attr(x, "Size"), *lab = pl_attr(x, "Labels"), *order = pl_attr(x, "order"), *who = pl_given(args, "groups");
  double         sz = NAN;
  if (size) (void) mi_one_number(size, &sz);
  if (!(sz >= 2) || sz > INT_MAX) mi_input_error("x", NULL, "`x` must have at least 2 samples to plot.");
  n = (int) sz;
  size_t m = (size_t) n * (size_t) (n - 1) / 2;
  if (!mi_is_numeric(x) || x->n != m) (void) pl_need(NULL, "Size", 1);
  const double *v = mi_doubles(x);
  const char  **labels = lab && (int) lab->n == n ? mi_labels(lab) : NULL, **name = pl_words(n), *id = pl_text(x, "method") ? pl_text(x, "method") : "", *cl = clust_of(x);
  int           info = mi_assoc_info(id), sim = (info & MI_SIMILARITY) != 0, asm_ = -1, missing = 0, neg = sim;
  for (int j = 0; j < 3; j++) if (is(id, ASSEMBLY[j].id)) asm_ = j;
  for (int i = 0; i < n; i++) name[i] = labels ? labels[i] ? labels[i] : "NA" : mi_text("%d", i + 1);
  for (size_t j = 0; j < m; j++) missing |= mi_isnan(v[j]);

  // The samples as `clust` has them (clustered here when it isn't set), then by group.
  int *base = NULL;
  if (!cl && !missing) {
    const double *from = v;
    if (n > 2 && x->type == MI_T_DOUBLE) mi_dist_finite(x, n);
    if (sim) { double *less = pl_doubles(m); for (size_t j = 0; j < m; j++) less[j] = 1 - v[j]; from = less; }
    base = order_of(from, n, "average");
    cl   = "average";
  }
  else { base = (int *) mi_alloc((size_t) n + 1, sizeof(int)); for (int i = 0; i < n; i++) base[i] = i; }
  // (Metadata is in the order that the samples had before `clust`: dist_plot_groups().)
  int *was = NULL, own = labels != NULL;
  if (order && mi_is_numeric(order) && (int) order->n == n) {
    char *seen = (char *) mi_alloc((size_t) n + 1, 1);
    memset(seen, 0, (size_t) n + 1);
    was = (int *) mi_alloc((size_t) n + 1, sizeof(int));
    for (int i = 0; was && i < n; i++) {
      int at = mi_int_of(order, (size_t) i);
      if (at < 1 || at > n || seen[at - 1]) was = NULL;
      else { seen[at - 1] = 1; was[i] = at - 1; }
    }
    if (was && labels) { own = 0; for (int i = 0; i < n; i++) own |= !is(labels[i], mi_text("%d", was[i] + 1)); }
  }
  const char **input = own ? pl_words(n) : NULL;
  for (int i = 0; own && i < n; i++) input[was ? was[i] : i] = labels[i];
  pl_groups_t      g;
  mi_formula_err_t err = { 0 };
  memset(&g, 0, sizeof(g));
  if (who && pl_groups(NULL, input, n, who, pl_given(args, "data"), &g, &err)) mi_formula_raise(&err);
  int    *ord = base, blocks = 0;
  double *by  = pl_doubles((size_t) n), *mid = pl_doubles(2 * (size_t) n), *cut = mid + n;
  const char **block = pl_words(n);
  if (g.code || g.values) {
    for (int i = 0; i < n; i++) { int at = was ? was[base[i]] : base[i]; by[i] = g.code ? g.code[at] : g.values[at]; }
    int *o = pl_order(by, n);
    ord = (int *) mi_alloc((size_t) n + 1, sizeof(int));
    for (int i = 0; i < n; i++) ord[i] = base[o[i]];
    if (g.code) for (int i = 0, from = 0; i < n; i++) {
      int l = (int) by[o[i]];
      if (i + 1 < n && (int) by[o[i + 1]] == l) continue;
      cut[blocks]     = i + 1.5;
      mid[blocks]     = (from + i) / 2.0 + 1;
      block[blocks++] = g.levels[l] ? g.levels[l] : "NA";
      from = i + 1;
    }
  }

  // The scale: about 0 where there are values below it, or the metric's own is.
  double top = 0, far = 0;
  for (size_t j = 0; j < m; j++) if (mi_isfinite(v[j])) { far = larger(far, fabs(v[j])); neg |= v[j] < 0; }
  top = far;
  if (sim) top = larger(top, 1);
  if (asm_ >= 0) { neg |= ASSEMBLY[asm_].diverging; top = larger(top, ASSEMBLY[asm_].lim); if (ASSEMBLY[asm_].n) top = larger(top, ASSEMBLY[asm_].marks[1]); }
  if (top == 0) top = 1;
  int          k;
  const char **pal  = fig_scale(pl_given(args, "col"), neg ? 65 : 64, neg ? "bluered" : "ylorrd", &k);
  double       lo   = neg ? -top : 0;
  int         *in   = fig_cells(v, m, lo, top, k), *z = (int *) mi_alloc((size_t) n * (size_t) n + 1, sizeof(int));
  double       one  = 1;
  int          self = sim ? fig_cells(&one, 1, lo, top, k)[0] : -1;
  for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) {   // (Row i from the top.)
    size_t p = (size_t) smaller(ord[i], ord[j]), q = (size_t) larger(ord[i], ord[j]);
    z[(size_t) j + (size_t) (n - 1 - i) * (size_t) n] = i == j ? self : in[p * (size_t) n - p * (p + 1) / 2 + q - p - 1];
  }

  // Too many rows to name legibly (hundreds of features): no names, as the caption says.
  fig_chart_new(&c);
  fig_open(&d, 0);
  fig_new(&f, &d, d.width, d.height, d.cex);
  int    named = blocks || n <= 1 || (d.height - 1.4) / n >= 0.95 * fig_line(&f, 0.5);
  double *at = places(n);
  const char **row = pl_words(n);
  for (int i = 0; i < n; i++) row[i] = name[ord[n - 1 - i]];
  field(&c, n, n);
  c.framed = 1;
  if (blocks) {
    double *y = pl_doubles((size_t) blocks);
    for (int j = 0; j < blocks; j++) y[j] = n - mid[j] + 1;
    c.xcat = names(mid, block, blocks, 0.7);
    c.ycat = names(y, block, blocks, 0.7);
    c.no_ticks[0] = 0;
  }
  else if (named) c.ycat = names(at, row, n, 0.7);
  c.no_ticks[1] = !c.ycat;
  c.right_room  = key ? 0.8 : 0;
  const char *unit = info ? "features" : is(id, "nmit") ? "subjects" : "samples", *how = how_ordered(cl);
  c.text[FIG_MAIN]    = pl_title(x, *id ? id : "Distances");
  c.text[FIG_XLAB]    = c.text[FIG_YLAB] = "";
  c.text[FIG_CAPTION] = mi_text("%d %s%s%s%s%s%s", n, unit, g.title ? mi_text(", by %s", g.title) : who ? ", by group" : "", how ? ", " : "", how ? how : "", named ? "" : ", too many to name", "");
  grid(&c, z, n, n, pal, k, NULL);
  for (int j = 0; j + 1 < blocks; j++) { fig_vline(&c, "blocks", cut[j], "#FFFFFF", 2, NULL); fig_hline(&c, "blocks", n + 1 - cut[j], "#FFFFFF", 2, NULL); }
  if (key) add_key(&c, pal, k, lo, top, info ? id : asm_ >= 0 ? ASSEMBLY[asm_].key : "Distance", asm_ >= 0 ? ASSEMBLY[asm_].marks : NULL, asm_ >= 0 ? ASSEMBLY[asm_].n : 0, 1);
  a.col = NULL;
  return fig_chart_page(&c, &a, &d);
}


//======================================================
// ancombc_plot_heatmap(): log fold changes, a row per
// feature and a column per comparison
//======================================================
static void make_comparisons (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  double         want = count_arg(k->args, "n_features", 30), top = 0;
  int            digits = digits_arg(k->args), n = pl_height(x), F, C, K, *fi, *ci, sens = pl_column(x, "reject_robust") != NULL, n_rej = 0;
  const char   **feature = pl_strings(x, "feature", NULL, n), **comp = pl_strings(x, "comparison", NULL, n), **feats, **comps;
  double        *lfc = pl_numbers(x, "log_fc", NULL, n), *p = pl_numbers(x, "p_adjusted", NULL, n);
  int           *rej = pl_flags(x, "reject", NULL, n), *rob = sens ? pl_flags(x, "reject_robust", NULL, n) : rej;
  F = pl_unique(feature, n, &feats);
  C = pl_unique(comp, n, &comps);
  if (!F || !C) mi_input_error("x", NULL, "`x` has no comparisons to plot.");
  (void) mi_match_names(feature, n, feats, F, &fi);
  (void) mi_match_names(comp, n, comps, C, &ci);
  double *best = pl_doubles((size_t) F);
  char   *hit  = (char *) mi_alloc((size_t) F + 1, 1);
  memset(hit, 0, (size_t) F + 1);
  for (int j = 0; j < F; j++) best[j] = INFINITY;
  for (int i = 0; i < n; i++) if (fi[i] >= 0) { if (!mi_isnan(p[i])) best[fi[i]] = smaller(best[fi[i]], p[i]); if (rej[i] == 1) hit[fi[i]] = 1; }
  for (int j = 0; j < F; j++) n_rej += hit[j];
  int *o = pl_order(best, F), *row = (int *) mi_alloc((size_t) F + 1, sizeof(int));
  K = want < F ? (int) want : F;
  for (int j = 0; j < F; j++) row[o[j]] = j < K ? K - 1 - j : -1;   // (From the bottom.)
  size_t  N = (size_t) K * (size_t) C;
  double *v = pl_doubles(N);
  int    *yes = (int *) mi_alloc(2 * N + 1, sizeof(int)), *firm = yes + N, k1, m = 0;
  for (size_t j = 0; j < N; j++) { v[j] = NAN; yes[j] = firm[j] = 0; }
  for (int i = 0; i < n; i++) if (fi[i] >= 0 && ci[i] >= 0 && row[fi[i]] >= 0) {
    size_t at = (size_t) ci[i] + (size_t) row[fi[i]] * (size_t) C;
    v[at] = lfc[i]; yes[at] = rej[i] == 1; firm[at] = rob[i] == 1;
    if (mi_isfinite(lfc[i])) top = larger(top, fabs(lfc[i]));
  }
  if (top == 0) top = 1;
  const char **pal = fig_scale(pl_given(k->args, "col"), 21, "bluered", &k1), **names_ = pl_words(K), **label = pl_words((int) N), **ink = pl_words((int) N);
  double      *px = pl_doubles(2 * N), *py = px + N;
  int         *font = (int *) mi_alloc(N + 1, sizeof(int));
  for (int j = 0; j < K; j++) names_[K - 1 - j] = feats[o[j]];
  for (size_t j = 0; j < N; j++) if (mi_isfinite(v[j])) {
    px[m]     = (double) (j % (size_t) C) + 1;
    py[m]     = (double) (j / (size_t) C) + 1;
    label[m]  = decimals(v[j], digits);
    font[m]   = yes[j] ? firm[j] ? 2 : 3 : 1;
    ink[m++]  = fabs(v[j]) > 0.55 * top ? "#FFFFFF" : yes[j] ? "#000000" : fig_color("grey30");
  }
  field(c, C, K);
  c->no_ticks[0] = c->no_ticks[1] = 0;
  c->framed = 1;
  c->xcat   = names(places(C), comps, C, 0.8);
  c->ycat   = names(places(K), names_, K, 0.8);
  const char *method = pl_text(x, "method"), *g = pl_text(x, "term"), *notes[4] = { mi_text("%ss", pl_lfc_label(x)), "bold: differentially abundant", sens ? "italic: not robust to the pseudocount" : NULL,
                                                                                     K < F ? mi_text("top %d shown", K) : NULL };
  c->text[FIG_MAIN]    = pl_title(x, mi_text("%s %s of %s", is(method, "ancombc") ? "ANCOM-BC" : is(method, "ancombc2") ? "ANCOM-BC2" : method ? method : "", is(k->kind, "ancombc_dunnett") ? "Dunnett's comparisons" : "pairwise comparisons", g ? g : "the groups"));
  c->text[FIG_SUB]     = mi_text("%d of %d features differentially abundant", n_rej, F);
  c->text[FIG_CAPTION] = fig_notes(notes, 4);
  c->text[FIG_XLAB]    = c->text[FIG_YLAB] = "";
  grid(c, fig_cells(v, N, -top, top, k1), C, K, pal, k1, NULL);
  values_t t = { m, C, K, 1, px, py, label, ink, font, 0.75 };
  add_values(c, t);
}


//======================================================
// rf_plot_confusion()
//======================================================
static void make_confusion (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  static const char *const WHITE_RED[] = { "#FFFFFF", FIG_HIGHLIGHT };
  if (!is(pl_text(x, "type"), "classification")) mi_input_error("type", NULL, "plot_heatmap() is for classification forests.");
  const mi_node *cm = pl_need(mi_node_get(x, "confusion"), "confusion", 1), *perf = mi_node_get(x, "performance"), *user = pl_given(k->args, "col");
  pl_matrix_t    m;
  int            cv = pl_number(x, "n_folds") >= 2, k1 = 101;
  if (!pl_matrix(cm, &m) || !m.rows || !pl_columns(cm) || m.n != m.p || !m.n) (void) pl_need(NULL, "confusion", 1);
  int          K = m.n;
  size_t       N = (size_t) K * (size_t) K;
  double       acc = pl_named(perf, cv ? "accuracy" : "oob_accuracy"), none = pl_named(perf, "baseline_accuracy"), *v = pl_doubles(3 * N), *px = v + N, *py = px + N;
  const char **label = pl_words((int) N), **ink = pl_words((int) N), **pal = user ? fig_scale(user, 101, "ylorrd", &k1) : fig_gradient(WHITE_RED, 2, 101);
  for (int r = 0; r < K; r++) {   // (Observed classes from the top.)
    int    i = K - 1 - r;
    double sum = 0;
    for (int j = 0; j < K; j++) sum += m.x[i + j * K];
    for (int j = 0; j < K; j++) {
      size_t at = (size_t) j + (size_t) r * (size_t) K;
      v[at]     = m.x[i + j * K] / (sum == 0 ? 1 : sum);
      px[at]    = j + 1;
      py[at]    = r + 1;
      label[at] = mi_as_character(m.x[i + j * K]);
      ink[at]   = v[at] > 0.6 ? "#FFFFFF" : "#000000";
    }
  }
  field(c, K, K);
  c->no_ticks[0] = c->no_ticks[1] = 0;
  c->framed = 1;
  c->xcat   = names(places(K), pl_columns(cm), K, 0.8);
  c->ycat   = names(places(K), upward(m.rows, K), K, 0.8);
  c->text[FIG_MAIN]    = "Random Forest Confusion Matrix";
  c->text[FIG_SUB]     = mi_text("Accuracy %s; baseline %s; ratio %s", fig_num(acc), fig_num(none), fig_num(acc / none));
  c->text[FIG_CAPTION] = cv ? "Cross-validated predictions" : "Out of bag predictions";
  c->text[FIG_XLAB]    = "Predicted";
  c->text[FIG_YLAB]    = "Observed";
  grid(c, fig_cells(v, N, 0, 1, k1), K, K, pal, k1, NULL);
  values_t t = { (int) N, K, K, 1, px, py, label, ink, NULL, 0.9 };
  add_values(c, t);
}


//======================================================
// core_features(): prevalence by detection limit, or by
// group
//======================================================
static const char *exact (double v) { return mi_as_character(v); }   // fr_num()

static const char *rule_text (double detection, double prevalence, int n) {   // fr_text(); n: samples, or 0.
  const char *det = detection == 0 ? "> 0" : detection < 1 ? mi_text(">= %s%% of the sample", exact(100 * detection)) : mi_text(">= %s", exact(detection)), *where;
  if (prevalence == 0) return "none (prevalence = 0)";
  if (prevalence == INFINITY) where = mi_text("every sample%s", n ? mi_text(" (%d of %d)", n, n) : "");
  else if (prevalence < 1)    where = mi_text(">= %s%% of samples%s", exact(100 * prevalence), n ? mi_text(" (%d of %d)", (int) larger(1, ceil(prevalence * n - 1e-9 * larger(1, n))), n) : "");
  else                        where = mi_text(">= %s %s", exact(prevalence), prevalence == 1 ? "sample" : "samples");
  return mi_text("%s in %s", det, where);
}

typedef struct { const char *s; } title_t;
static void paint_under (fig_t *f, const void *ctx) {   // The axis title, below the names.
  double     r[4];
  fig_type_t t = f->d->lab;
  fig_region(f, r);
  t.size = 0.8 / f->cex;
  t.font = 1;
  if (!f->args->ann) return;
  fig_anchor_t a = { 0.5, 0, 0 };
  fig_text(f, "x-title", (r[0] + r[1]) / 2, r[2] - ((f->foot - 0.3 * fig_lu(f)) / csi(f) - 1 + 0.8) * fig_lu(f), ((const title_t *) ctx)->s, t, a);
}

static void core_heat (const mi_node *x, pl_ctx_t *k, fig_chart_t *c, const double *z, int R, int C, const char *const *row, const int *font, const char *const *col, const char *xlab) {
  int          k1;
  const char **pal = fig_scale(pl_given(k->args, "col"), 64, "ylgnbu", &k1);
  title_t     *t   = (title_t *) mi_alloc(1, sizeof(title_t));
  room_t       s   = { row, col, R, C, 1, 1, 1, 0.7, 0.25 };
  field(c, C, R);
  add_sides(c, s);
  c->text[FIG_MAIN] = pl_title(x, "Core features");
  c->text[FIG_XLAB] = c->text[FIG_YLAB] = "";
  grid(c, fig_cells(z, (size_t) R * (size_t) C, 0, 1, k1), C, R, pal, k1, NULL);
  pl_row_names(c, row, font, R, 0.7, 0.3);
  fig_axis_names(c, 1, places(C), col, C, 0.7, 2, 0);
  t->s = k->a->has[FIG_XLAB] ? k->a->text[FIG_XLAB] : xlab;
  if (fig_has_text(t->s)) fig_paint(c, 0, paint_under, t);
  add_key(c, pal, k1, 0, 1, "Prevalence", NULL, 0, 0);
}

static const char *left_out (const mi_node *x) {   // core_left_out()
  double m = pl_number(x, "n_left_out");
  return mi_isnan(m) || m == 0 ? NULL : mi_text("%s left out", pl_plural((int) m, "sample"));
}

static void make_detection (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  pl_core_check(x, k->args);
  const mi_node *ns = pl_need(pl_attr(x, "n_samples"), "n_samples", 1), *det = pl_need(pl_attr(x, "detections"), "detections", 1), *g = pl_given(k->args, "group");
  int            grouped = pl_column(x, "group") != NULL, n = pl_height(x), at = 0, *row = NULL, R = n, C = (int) det->n, any = 0, hit = -1;
  const char *const *lev = names_of(ns);
  pl_matrix_t    P;
  if (!pl_matrix(pl_attr(x, "n_present_grid"), &P) || P.n != n || P.p != C) lost("core_features()");
  if (grouped && g) at = pl_which_arg(g, lev, (int) ns->n, "group", "`group` must name one group of `x`.");
  const char *group = grouped && lev ? lev[at] : NULL;
  if (group) R = pl_rows(x, "group", group, &row);
  else { row = (int *) mi_alloc((size_t) n + 1, sizeof(int)); for (int i = 0; i < n; i++) row[i] = i; }
  if (!R) mi_input_error("x", NULL, "`x` has no features to plot%s.", group ? mi_text(" in group '%s'", group) : "");
  double         want = pl_count_arg(k->args, "n_features", 30), N = mi_doubles(ns)[at], *sum = pl_doubles((size_t) R), detection = pl_number(x, "detection"), prevalence = pl_number(x, "prevalence");
  for (int i = 0; i < R; i++) { sum[i] = 0; for (int j = 0; j < C; j++) sum[i] += P.x[row[i] + j * (size_t) n] / N; }
  // The largest sums at the top; of ties, the later (as microbiome's plot_core() has them).
  int           *o = pl_order(sum, R), F = want < R ? (int) want : R, *yes = pl_flags(x, "core", NULL, n), *font = (int *) mi_alloc((size_t) F + 1, sizeof(int));
  double        *z = pl_doubles((size_t) F * (size_t) C);
  const char   **feature = pl_strings(x, "feature", NULL, n), **name = pl_words(F), **limit = pl_words(C);
  for (int r = 0; r < F; r++) {
    int i = row[o[R - F + r]];
    name[r] = feature[i] ? feature[i] : "NA";
    font[r] = yes[i] == 1 ? 2 : 1;
    for (int j = 0; j < C; j++) z[j + r * (size_t) C] = P.x[i + j * (size_t) n] / N;
  }
  for (int j = 0; j < C; j++) {   // fr_det_label()
    double v = mi_doubles(det)[j];
    limit[j] = v == 0 ? "0" : v < 1 ? mi_text("%.2g%%", 100 * v) : mi_text("%.3g", v);
    any |= v > 0 && v < 1;
    if (hit < 0 && v == detection) hit = j;
  }
  core_heat(x, k, c, z, F, C, name, font, limit, any ? "Detection limit (share of the sample)" : "Detection limit");
  const char *notes[4] = { pl_plural((int) N, "sample"), group ? mi_text("group %s", group) : NULL, left_out(x), mi_text("core (bold): %s", rule_text(detection, prevalence, (int) N)) };
  c->text[FIG_CAPTION] = pl_capital(pl_join(notes, 4));
  if (hit >= 0) fig_add(c, 0, "rect", "limit", 0, "x", mi_dbl(hit + 0.5), "y", mi_dbl(0.5), "x1", mi_dbl(hit + 1.5), "y1", mi_dbl(F + 0.5), "color", mi_string(FIG_HIGHLIGHT), "width", mi_dbl(2), NULL);
}

static void make_core_groups (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  pl_core_check(x, k->args);
  if (!pl_column(x, "group")) mi_input_error("type", NULL, "plot_groups() is only for a result made with `groups`.");
  const mi_node     *ns = pl_need(pl_attr(x, "n_samples"), "n_samples", 1);
  const char *const *lev = names_of(ns);
  int                n = pl_height(x), G = (int) ns->n, F, *fi, *gi, *yes = pl_flags(x, "core", NULL, n), m = 0;
  if (!lev) lost("core_features()");
  const char  **feature = pl_strings(x, "feature", NULL, n), **group = pl_strings(x, "group", NULL, n), **in = pl_words(n), **feats;
  for (int i = 0; i < n; i++) if (yes[i] == 1) in[m++] = feature[i];
  F = pl_unique(in, m, &feats);
  if (!F) mi_input_error("x", NULL, "`x` has no core features in any group to plot.");
  (void) mi_match_names(feature, n, feats, F, &fi);
  (void) mi_match_names(group, n, lev, G, &gi);
  double *P = pl_doubles((size_t) F * (size_t) G), *best = pl_doubles((size_t) F), *prev = pl_numbers(x, "prevalence", NULL, n), want = pl_count_arg(k->args, "n_features", 30);
  char   *C = (char *) mi_alloc((size_t) F * (size_t) G + 1, 1);
  for (size_t j = 0; j < (size_t) F * (size_t) G; j++) { P[j] = 0; C[j] = 0; }
  for (int i = 0; i < n; i++) if (fi[i] >= 0 && gi[i] >= 0) { P[fi[i] + gi[i] * (size_t) F] = prev[i]; C[fi[i] + gi[i] * (size_t) F] = yes[i] == 1; }
  for (int j = 0; j < F; j++) { best[j] = 0; for (int g = 0; g < G; g++) best[j] = smaller(best[j], -P[j + g * (size_t) F]); }
  int          *o = pl_order(best, F), R = want < F ? (int) want : F, *font = (int *) mi_alloc((size_t) R + 1, sizeof(int)), d = 0;
  double       *z = pl_doubles((size_t) R * (size_t) G), *px = pl_doubles(2 * (size_t) R * (size_t) G), *py = px + (size_t) R * (size_t) G;
  const char  **name = pl_words(R);
  for (int j = 0; j < R; j++) {
    int r = R - 1 - j;
    name[r] = feats[o[j]];
    font[r] = 1;
    for (int g = 0; g < G; g++) { z[g + r * (size_t) G] = P[o[j] + g * (size_t) F]; if (C[o[j] + g * (size_t) F]) { px[d] = g + 1; py[d++] = r + 1; } }
  }
  core_heat(x, k, c, z, R, G, name, font, lev, "Group");
  const char *notes[2] = { mi_text("core (dots): %s", rule_text(pl_number(x, "detection"), pl_number(x, "prevalence"), 0)), left_out(x) };
  c->text[FIG_CAPTION] = pl_capital(pl_join(notes, 2));
  if (d) fig_dots(c, "core", px, py, d, 16, 0.6, FIG_HIGHLIGHT, 1);
}


//======================================================
// Associations of two tables: cross_assoc(), halla()
//======================================================
typedef struct { int P, Q; const char *const *x, *const *y; double *r, *p; int *reject; } assoc_t;   // By row of x, then column of y.

static void read_assoc (const mi_node *t, assoc_t *a) {   // as.matrix(), of three of its columns.
  int            n = pl_height(t), *xi, *yi;
  const mi_node *xf = pl_attr(t, "x_features"), *yf = pl_attr(t, "y_features");
  const char   **x = pl_strings(t, "x", NULL, n), **y = pl_strings(t, "y", NULL, n), **u;
  if (xf && xf->type == MI_T_STRING) { a->x = xf->v.s; a->P = (int) xf->n; } else { a->P = pl_unique(x, n, &u); a->x = u; }
  if (yf && yf->type == MI_T_STRING) { a->y = yf->v.s; a->Q = (int) yf->n; } else { a->Q = pl_unique(y, n, &u); a->y = u; }
  size_t  N = (size_t) a->P * (size_t) a->Q;
  double *r = pl_numbers(t, "association", NULL, n), *p = pl_numbers(t, "p_adjusted", NULL, n);
  int    *f = pl_flags(t, "reject", NULL, n);
  a->r      = pl_doubles(2 * N);
  a->p      = a->r + N;
  a->reject = (int *) mi_alloc(N + 1, sizeof(int));
  for (size_t j = 0; j < N; j++) { a->r[j] = a->p[j] = NAN; a->reject[j] = -1; }
  (void) mi_match_names(x, n, a->x, a->P, &xi);
  (void) mi_match_names(y, n, a->y, a->Q, &yi);
  for (int i = 0; i < n; i++) if (xi[i] >= 0 && yi[i] >= 0) { size_t at = (size_t) xi[i] + (size_t) yi[i] * (size_t) a->P; a->r[at] = r[i]; a->p[at] = p[i]; a->reject[at] = f[i]; }
}

static assoc_t part_of (const assoc_t *a, const int *row, int p, const int *col, int q) {
  size_t       N = (size_t) p * (size_t) q;
  assoc_t      o = { p, q, NULL, NULL, pl_doubles(2 * N), NULL, (int *) mi_alloc(N + 1, sizeof(int)) };
  const char **x = pl_words(p), **y = pl_words(q);
  o.p = o.r + N;
  for (int i = 0; i < p; i++) x[i] = a->x[row[i]] ? a->x[row[i]] : "NA";
  for (int j = 0; j < q; j++) y[j] = a->y[col[j]] ? a->y[col[j]] : "NA";
  for (int j = 0; j < q; j++) for (int i = 0; i < p; i++) {
    size_t to = (size_t) i + (size_t) j * (size_t) p, from = (size_t) row[i] + (size_t) col[j] * (size_t) a->P;
    o.r[to] = a->r[from]; o.p[to] = a->p[from]; o.reject[to] = a->reject[from];
  }
  o.x = x;
  o.y = y;
  return o;
}

static int cmp_int (const void *a, const void *b) { int x = *(const int *) a, y = *(const int *) b; return (x > y) - (x < y); }

// The `want` rows (or columns) with the smallest p-value, and of ties the strongest association, in their order.
static int *pick (const assoc_t *a, int cols, const int *row, int p, double want, int *n) {
  int     N = cols ? a->Q : a->P, M = cols ? p : a->Q, *o1, *o2, *out = (int *) mi_alloc((size_t) N + 1, sizeof(int));
  double *pmin = pl_doubles(3 * (size_t) N), *neg = pmin + N, *key = neg + N;
  for (int i = 0; i < N; i++) {
    pmin[i] = neg[i] = INFINITY;
    for (int j = 0; j < M; j++) {
      size_t at = cols ? (size_t) row[j] + (size_t) i * (size_t) a->P : (size_t) i + (size_t) j * (size_t) a->P;
      if (!mi_isnan(a->p[at])) pmin[i] = smaller(pmin[i], a->p[at]);
      if (!mi_isnan(a->r[at])) neg[i]  = smaller(neg[i], -fabs(a->r[at]));
    }
  }
  o1 = pl_order(neg, N);
  for (int i = 0; i < N; i++) key[i] = pmin[o1[i]];
  o2 = pl_order(key, N);
  *n = want < N ? (int) want : N;
  for (int i = 0; i < *n; i++) out[i] = o1[o2[i]];
  qsort(out, (size_t) *n, sizeof(int), cmp_int);
  return out;
}

static int *clustered (const double *r, int p, int q, int cols, const char *clust) {   // ca_clust_order(): by 1 - correlation of the rows, or columns.
  int     n = cols ? q : p, m = cols ? p : q;
  if (n < 3) return order_of(NULL, n, "none");
  double *v = pl_doubles((size_t) p * (size_t) q), *cor = pl_doubles((size_t) n * (size_t) n), *d = pl_doubles((size_t) n * (size_t) (n - 1) / 2);
  size_t  k = 0;
  for (int i = 0; i < n; i++) for (int j = 0; j < m; j++) v[j + i * (size_t) m] = cols ? r[j + i * (size_t) p] : r[i + j * (size_t) p];
  mi_cor_pairwise(v, (size_t) m, (size_t) n, cor);
  for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) { double t = 1 - cor[j + i * (size_t) n]; d[k++] = mi_isfinite(t) ? t : 1; }
  return order_of(d, n, clust);
}

static const char *clust_arg (const mi_node *args) {   // validate_clust()
  static const char *const CLUST[] = { "average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa", "none" };
  const mi_node *x = mi_node_get(args, "clust");
  const char    *all = "";
  if (!x) return "average";
  if (x->type == MI_T_NULL || pl_flag(x) == 0) return "none";
  for (int j = 0; j < 10; j++) { if (x->type == MI_T_STRING && x->n == 1 && is(x->v.s[0], CLUST[j])) return CLUST[j]; all = mi_text("%s%s\"%s\"", all, j ? ", " : "", CLUST[j]); }
  mi_input_error("clust", NULL, "`clust` must be NULL, FALSE, or one of %s.", all);
  return NULL; // # nocov
}

static const char *correlation (const char *m) { return is(m, "spearman") ? "Spearman Correlation" : is(m, "pearson") ? "Pearson Correlation" : is(m, "kendall") ? "Kendall's tau-b" : "Correlation"; }

// The cells of a part, their names and margins, and the key.
static void assoc_cells (pl_ctx_t *k, fig_chart_t *c, const assoc_t *a, const double *r, int key) {
  int          k1, p = a->P, q = a->Q;
  const char **pal = fig_scale(pl_given(k->args, "col"), 65, "bluered", &k1);
  double      *z   = pl_doubles((size_t) p * (size_t) q);
  const char *const *row = upward(a->x, p);
  room_t       s   = { row, a->y, p, q, 0, key, 0, 0.7, 0.25 };
  for (int i = 0; i < p; i++) for (int j = 0; j < q; j++) { double v = r[i + j * (size_t) p]; z[j + (p - 1 - i) * (size_t) q] = mi_isnan(v) ? v : larger(-1, smaller(1, v)); }
  field(c, q, p);
  add_sides(c, s);
  c->text[FIG_XLAB] = c->text[FIG_YLAB] = "";
  grid(c, fig_cells(z, (size_t) p * (size_t) q, -1, 1, k1), q, p, pal, k1, NULL);
  fig_axis_names(c, 2, places(p), row, p, 0.7, 1, 0);
  fig_axis_names(c, 1, places(q), a->y, q, 0.7, 2, 0);
  if (key) add_key(c, pal, k1, -1, 1, "r", NULL, 0, 0);
}

static int cmp_down (const void *a, const void *b) { double x = *(const double *) a, y = *(const double *) b; return (x < y) - (x > y); }

static void make_cross (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  int            key = pl_flag_arg(k->args, "key", 1), p, q;
  double         most[2] = { 30, 30 }, *star = pl_doubles(3);
  const char    *N[2] = { "n_x", "n_y" }, *clust;
  const mi_node *st = mi_node_get(k->args, "stars");
  int            n_star = 3;
  for (int j = 0; j < 2; j++) { const mi_node *v = mi_node_get(k->args, N[j]); if (v && (!mi_one_number(v, &most[j]) || !(most[j] >= 1))) mi_input_error(N[j], NULL, "`%s` must be a number of at least 1.", N[j]); }
  clust = clust_arg(k->args);
  star[0] = 0.05; star[1] = 0.01; star[2] = 0.001;
  if (st) {
    int ok = st->type == MI_T_NULL || mi_is_numeric(st);
    n_star = st->type == MI_T_NULL ? 0 : (int) st->n;
    star   = pl_doubles((size_t) n_star);
    for (int j = 0; ok && j < n_star; j++) { star[j] = mi_doubles(st)[j]; ok = star[j] > 0 && star[j] <= 1; }
    if (!ok) mi_input_error("stars", NULL, "`stars` must be NULL or p-value thresholds between 0 and 1.");
    qsort(star, (size_t) n_star, sizeof(double), cmp_down);
  }
  int     dots = st && st->type == MI_T_NULL;
  assoc_t a, b;
  read_assoc(x, &a);
  if (!a.P || !a.Q) mi_input_error("x", NULL, "`x` has no pairs to plot.");
  int *row = pick(&a, 0, NULL, 0, most[0], &p), *col = pick(&a, 1, row, p, most[1], &q);
  b = part_of(&a, row, p, col, q);
  if (!is(clust, "none")) { int *ro = clustered(b.r, p, q, 0, clust), *co = clustered(b.r, p, q, 1, clust); b = part_of(&b, ro, p, co, q); }
  assoc_cells(k, c, &b, b.r, key);
  const char *how = pl_text(x, "p_adjust") ? pl_text(x, "p_adjust") : "adjusted", *all = "", *nm = correlation(pl_text(x, "method"));
  double      alpha = pl_attr(x, "alpha") ? pl_number(x, "alpha") : 0.05;
  for (int j = 0; j < n_star; j++) all = mi_text("%s%s%s", all, j ? ", " : "", plain_number(star[j]));
  const char *notes[3] = { a.P > p ? mi_text("%d of %d features shown", p, a.P) : NULL, a.Q > q ? mi_text("%d of %d variables shown", q, a.Q) : NULL,
                           dots ? mi_text("dots: %s-adjusted p <= %s", how, plain_number(alpha)) : mi_text("stars: %s-adjusted p < %s", how, all) };
  c->text[FIG_MAIN]    = pl_attr(x, "given") ? mi_text("Partial %s", nm) : nm;
  c->text[FIG_CAPTION] = pl_capital(pl_join(notes, 3));
  int          m = 0;
  double      *px = pl_doubles(2 * (size_t) p * (size_t) q), *py = px + (size_t) p * (size_t) q;
  const char **s  = pl_words(p * q), **ink = pl_words(p * q);
  for (int j = 0; j < q; j++) for (int i = 0; i < p; i++) {
    size_t at = (size_t) i + (size_t) j * (size_t) p;
    int    lev = 0;
    for (int l = 0; l < n_star; l++) lev += b.p[at] < star[l];
    if (dots ? b.reject[at] != 1 : !lev) continue;
    const char *t = "";
    for (int l = 0; l < lev; l++) t = mi_text("%s*", t);
    px[m]  = j + 1;
    py[m]  = p - i;
    s[m]   = t;
    ink[m++] = k->d->fg;
  }
  if (!m) return;
  if (dots) fig_dots(c, "significant", px, py, m, 20, 0.8, k->a->plain, 1);
  else fig_add(c, 0, "text", "significant", 0, "x", fig_vec(px, m), "y", fig_vec(py, m), "label", mi_strings(s, m), "size", mi_dbl(0.8), "font", mi_int(1), "color", mi_string(ink[0]),
               "h", mi_dbl(0.5), "v", mi_dbl(MI_NA_REAL), "angle", mi_dbl(0), NULL);
}

// The number of a block, white with a black edge (plot_halo_text()).
typedef struct { double x, y, size; const char *s; } halo_t;
static void paint_halo (fig_t *f, const void *ctx) {
  const halo_t *h = (const halo_t *) ctx;
  fig_mark(f, "text", "blocks", FIG_DATA, 1, "x", mi_dbl(h->x), "y", mi_dbl(h->y), "label", mi_string(h->s), "size", mi_dbl(h->size), "font", mi_int(2), "color", mi_string("#FFFFFF"),
           "h", mi_dbl(0.5), "v", mi_dbl(MI_NA_REAL), "angle", mi_dbl(0), "halo", mi_string("#000000"), "halo_width", mi_dbl(0.06 * fig_width(f, "M", h->size, 1)), NULL);
}

// Where the features `s` are among those shown: from 0 first to last, and whether all of them are; 0 when they aren't side by side.
static int span (const mi_node *s, const char *const *shown, int n, int at[3]) {
  int lo = n, hi = -1, m = 0;
  if (!s || s->type != MI_T_STRING) return 0;
  for (size_t j = 0; j < s->n; j++) { int i = pl_find(shown, n, s->v.s[j]); if (i < 0) continue; m++; if (i < lo) lo = i; if (i > hi) hi = i; }
  at[0] = lo;
  at[1] = hi;
  at[2] = m == (int) s->n;
  return m && hi - lo + 1 == m;
}

static const char *const *tree_order (const mi_node *tree, const char *const *own, int n, int *m) {   // Its labels from left to right, or the names as they are.
  const mi_node *l = tree ? mi_node_get(tree, "labels") : NULL, *o = tree ? mi_node_get(tree, "order") : NULL;
  if (!l || !o || l->type != MI_T_STRING) { *m = n; return own; }
  const char **s = pl_words((int) o->n);
  *m = 0;
  for (size_t j = 0; j < o->n; j++) { int i = mi_int_of(o, j); if (i >= 1 && i <= (int) l->n) s[(*m)++] = l->v.s[i - 1]; }
  return s;
}

static int *shown_in (const char *const *order, int m, const mi_node *lists, int top, const char *const *own, int P, int *n) {   // Those of the first blocks, in the tree's order.
  int *out = (int *) mi_alloc((size_t) m + 1, sizeof(int));
  *n = 0;
  for (int i = 0; i < m; i++) {
    int in = 0, at = pl_find(own, P, order[i]);
    for (int k = 0; k < top && !in; k++) { const mi_node *s = lists->v.list[k]; in = s && s->type == MI_T_STRING && pl_find(s->v.s, (int) s->n, order[i]) >= 0; }
    if (in && at >= 0) out[(*n)++] = at;
  }
  return out;
}

static void make_halla (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  const mi_node *nb = mi_node_get(k->args, "n_blocks"), *t = pl_attr(x, "associations"), *xf = pl_column(x, "x_features"), *yf = pl_column(x, "y_features");
  double         want = 50;
  if (nb && (!mi_one_number(nb, &want) || !(want >= 1))) mi_input_error("n_blocks", NULL, "`n_blocks` must be a number of at least 1.");
  int            mask = pl_flag_arg(k->args, "mask", 0), dots = pl_flag_arg(k->args, "dots", 1), key = pl_flag_arg(k->args, "key", 1), B = pl_height(x), top = want < B ? (int) want : B, mx, my, p, q;
  c->text[FIG_MAIN] = mi_text("HAllA: %s", correlation(pl_text(x, "method") ? pl_text(x, "method") : "spearman"));
  if (!B) {
    c->xlim[0] = c->ylim[0] = 0;
    c->xlim[1] = c->ylim[1] = 1;
    c->no_ticks[0] = c->no_ticks[1] = 1;
    c->text[FIG_XLAB] = c->text[FIG_YLAB] = "";
    fig_add(c, 0, "text", "note", 1, "x", mi_dbl(0.5), "y", mi_dbl(0.5), "label", mi_string("No densely associated blocks"), "size", mi_dbl(1), "font", mi_int(1), "color", mi_string(k->d->fg),
            "h", mi_dbl(0.5), "v", mi_dbl(MI_NA_REAL), "angle", mi_dbl(0), NULL);
    return;
  }
  if (!t || !xf || !yf || xf->type != MI_T_LIST || yf->type != MI_T_LIST || (int) xf->n < B || (int) yf->n < B) lost("halla()");
  assoc_t a, b;
  read_assoc(t, &a);
  const char *const *xo = tree_order(pl_attr(x, "x_tree"), a.x, a.P, &mx), *const *yo = tree_order(pl_attr(x, "y_tree"), a.y, a.Q, &my);
  int *row = shown_in(xo, mx, xf, top, a.x, a.P, &p), *col = shown_in(yo, my, yf, top, a.y, a.Q, &q);
  if (!p || !q) lost("halla()");
  b = part_of(&a, row, p, col, q);
  if (mask) {
    char *in = (char *) mi_alloc((size_t) p * (size_t) q + 1, 1);
    memset(in, 0, (size_t) p * (size_t) q + 1);
    for (int l = 0; l < top; l++) {
      const mi_node *u = xf->v.list[l], *v = yf->v.list[l];
      if (!u || !v || u->type != MI_T_STRING || v->type != MI_T_STRING) continue;
      for (size_t i = 0; i < u->n; i++) for (size_t j = 0; j < v->n; j++) { int r = pl_find(b.x, p, u->v.s[i]), s = pl_find(b.y, q, v->v.s[j]); if (r >= 0 && s >= 0) in[r + s * (size_t) p] = 1; }
    }
    for (size_t j = 0; j < (size_t) p * (size_t) q; j++) if (!in[j]) b.r[j] = NAN;
  }
  assoc_cells(k, c, &b, b.r, key);
  const char *linkage = pl_text(x, "linkage"), *how = pl_text(x, "p_adjust") ? pl_text(x, "p_adjust") : "adjusted";
  const char *notes[5] = { mi_text("blocks 1 to %d of %d outlined, by rank", top, B), B > top ? "lower-ranked blocks in grey" : NULL, mi_text("features in tree order (%s linkage)", linkage ? linkage : "average"),
                           dots ? mi_text("dots: %s-adjusted p <= %s", how, plain_number(pl_attr(x, "alpha") ? pl_number(x, "alpha") : 0.05)) : NULL, mask ? "cells outside the blocks left blank" : NULL };
  c->text[FIG_CAPTION] = pl_capital(pl_join(notes, 5));
  int     m = 0;
  double *px = pl_doubles(2 * (size_t) p * (size_t) q), *py = px + (size_t) p * (size_t) q;
  for (int j = 0; dots && j < q; j++) for (int i = 0; i < p; i++) if (b.reject[i + j * (size_t) p] == 1) { px[m] = j + 1; py[m++] = p - i; }
  if (m) fig_add(c, 0, "points", "significant", 1, "x", fig_vec(px, m), "y", fig_vec(py, m), "shape", mi_int(21), "size", mi_dbl(0.7), "color", mi_string("#000000"), "fill", mi_string("#FFFFFF"), "width", mi_dbl(1), NULL);
  for (int l = B - 1; l >= 0; l--) {   // The blocks, the lowest rank first.
    int u[3], v[3];
    if (!span(xf->v.list[l], b.x, p, u) || !span(yf->v.list[l], b.y, q, v)) continue;
    double x0 = v[0] + 0.5, x1 = v[1] + 1.5, y0 = p - u[1] - 0.5, y1 = p - u[0] + 0.5;
    fig_add(c, 0, "rect", "blocks", 1, "x", mi_dbl(x0), "y", mi_dbl(y0), "x1", mi_dbl(x1), "y1", mi_dbl(y1), "color", mi_string(l < top ? "#000000" : fig_color("grey50")), "width", mi_dbl(l < top ? 2 : 1.5),
            "dash", l >= top && !(u[2] && v[2]) ? mi_string("dotted") : NULL, NULL);
    if (l >= top) continue;
    halo_t *h = (halo_t *) mi_alloc(1, sizeof(halo_t)), w = { (x0 + x1) / 2, (y0 + y1) / 2, larger(0.8, smaller(2, 0.55 + 0.3 * smaller(u[1] - u[0] + 1, v[1] - v[0] + 1))), mi_text("%d", l + 1) };
    *h = w;
    fig_paint(c, 0, paint_halo, h);
  }
}


//======================================================
// Rows of features or bins by groups or processes, one
// or some of each row outlined: indicator_species(), icamp()
//======================================================
static void outlined (fig_chart_t *c, const int *z, int nx, int ny, const char *const *pal, int k, const char *const *row, const char *const *col, const char *in) {
  double *x0 = pl_doubles(4 * (size_t) nx * (size_t) ny), *y0 = x0 + (size_t) nx * (size_t) ny, *x1 = y0 + (size_t) nx * (size_t) ny, *y1 = x1 + (size_t) nx * (size_t) ny;
  int     m = 0;
  room_t  s = { row, NULL, ny, 0, 0, 0, 0, 0.8, 0.3 };
  c->xlim[0]     = c->ylim[0] = 0.5;
  c->xlim[1]     = nx + 0.5;
  c->ylim[1]     = (ny > 1 ? ny : 1) + 0.5;
  c->no_ticks[0] = c->no_ticks[1] = c->no_frame = 1;
  c->text[FIG_XLAB] = c->text[FIG_YLAB] = "";
  add_sides(c, s);
  if (!ny) return;
  fig_add_mark(c, 0, fig_image_node("cells", FIG_DATA, 1, fig_edges(0.5, nx), nx, fig_edges(0.5, ny), ny, z, pal, k, "#FFFFFF", 1));
  for (int i = 0; i < ny; i++) for (int j = 0; j < nx; j++) if (in[j + i * nx]) { x0[m] = j + 0.55; x1[m] = j + 1.45; y0[m] = i + 0.55; y1[m++] = i + 1.45; }
  if (m) fig_add(c, 0, "rect", "outline", 1, "x", fig_vec(x0, m), "y", fig_vec(y0, m), "x1", fig_vec(x1, m), "y1", fig_vec(y1, m), "color", mi_string(FIG_HIGHLIGHT), "width", mi_dbl(2), NULL);
  fig_axis_names(c, 2, places(ny), row, ny, 0.8, 1, 0);
  (void) col;
}

static int parse_set (const char *s, const char *const *lev, int n, char *in) {   // indsp_parse(): the groups of "a+b".
  for (int k = 0; k < n; k++) if (!in[k] && is(lev[k], s)) { in[k] = 1; return 1; }
  for (int k = 0; k < n; k++) {
    size_t w = lev[k] ? strlen(lev[k]) : 0;
    if (in[k] || !lev[k] || strncmp(s, lev[k], w) != 0 || s[w] != '+' || !s[w + 1]) continue;
    in[k] = 1;
    if (parse_set(s + w + 1, lev, n, in)) return 1;
    in[k] = 0;
  }
  return 0;
}

static void make_indicator_heat (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  int            R, S, G, k1;
  const char   **comb, **set;
  int           *row = pl_indicators(x, k->args, c, &R, &comb, &set, &S);
  const mi_node *grp = pl_need(pl_attr(x, "groups"), "groups", 0), *mm = pl_attr(x, "means");
  const char   **lev = mi_labels(grp), **pal = fig_scale(pl_given(k->args, "col"), 65, "blues", &k1), **feature = pl_strings(x, "feature", row, R);
  pl_matrix_t    m;
  G = (int) grp->n;
  if (R && (!pl_matrix(mm, &m) || m.n != G || !pl_columns(mm))) lost("indicator_species()");
  int  *z  = (int *) mi_alloc((size_t) R * (size_t) G + 1, sizeof(int));
  char *in = (char *) mi_alloc((size_t) R * (size_t) G + 1, 1);
  memset(in, 0, (size_t) R * (size_t) G + 1);
  for (int j = 0; j < R; j++) {
    int           r = R - 1 - j, at = pl_find(pl_columns(mm), m.p, feature[j]);
    double        top = 0;
    if (at < 0) lost("indicator_species()");
    const double *v = m.x + (size_t) at * (size_t) G;
    for (int g = 0; g < G; g++) if (v[g] > top) top = v[g];
    for (int g = 0; g < G; g++) { double t = rint(v[g] / (top > 0 ? top : 1) * (k1 - 1)); z[g + r * (size_t) G] = t >= 0 && t < k1 ? (int) t : -1; }
    if (comb[j]) (void) parse_set(comb[j], lev, G, in + r * (size_t) G);
  }
  const char *const *name = upward(feature, R);
  outlined(c, z, G, R, pal, k1, name, NULL, in);
  if (R) fig_axis_names(c, 1, places(G), lev, G, 0.8, -1, 0);
  else fig_add(c, 0, "text", "note", 1, "x", mi_dbl((G + 1) / 2.0), "y", mi_dbl(1), "label", mi_string("No features found"), "size", mi_dbl(1), "font", mi_int(1), "color", mi_string(FIG_MUTED),
               "h", mi_dbl(0.5), "v", mi_dbl(MI_NA_REAL), "angle", mi_dbl(0), NULL);
}

static void make_icamp_heat (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  static const char *const PROCESS[] = { "homogeneous_selection", "heterogeneous_selection", "homogenizing_dispersal", "dispersal_limitation", "drift" };
  static const char *const LABEL[]   = { "homogeneous selection", "heterogeneous selection", "homogenizing dispersal", "dispersal limitation", "drift" };
  const mi_node *b = pl_need(mi_node_get(x, "bins"), "bins", 0), *g = mi_node_get(k->args, "group");
  int            n = pl_height(b), U, *at, m, all = 0, k1;
  const char   **group = pl_strings(b, "group", NULL, n), **u, *want = g ? g->type == MI_T_STRING && g->n == 1 ? g->v.s[0] : NULL : "all", *list = "";
  U = pl_unique(group, n, &u);
  if (pl_find(u, U, want) < 0) {
    for (int j = 0; j < U; j++) list = mi_text("%s%s\"%s\"", list, j ? ", " : "", u[j]);
    mi_input_error("group", NULL, "`group` must be one of %s.", list);
  }
  double most = count_arg(k->args, "n_bins", 30);
  m = pl_rows(b, "group", want, &at);
  double *share = pl_numbers(b, "abundance", at, m), *bin = pl_numbers(b, "bin", at, m), *key = pl_doubles((size_t) m);
  int    *o1 = pl_order(bin, m), *o2;
  for (int i = 0; i < m; i++) { double v = share[o1[i]]; key[i] = v > 0 ? -v : NAN; all += v > 0; }
  o2 = pl_order(key, m);
  int          R = most < all ? (int) most : all;
  const char **pal = fig_scale(pl_given(k->args, "col"), 65, "blues", &k1), **shade = pl_words(k1 + 1), **name = pl_words(R), **process = pl_strings(b, "process", at, m);
  double      *taxa = pl_numbers(b, "n_taxa", at, m), *v[5];
  int         *z = (int *) mi_alloc(5 * (size_t) R + 1, sizeof(int));
  char        *in = (char *) mi_alloc(5 * (size_t) R + 1, 1);
  for (int j = 0; j < 5; j++) v[j] = pl_numbers(b, PROCESS[j], at, m);
  for (int j = 0; j < k1; j++) shade[j] = pal[j];
  shade[k1] = "#FFFFFF";   // (Of an importance that isn't known.)
  for (int j = 0; j < R; j++) {
    int i = o1[o2[j]], r = R - 1 - j;
    name[r] = mi_text("Bin %.0f (%.0f, %.1f%%)", bin[i], taxa[i], 100 * share[i]);
    for (int l = 0; l < 5; l++) {
      z[l + 5 * r]  = mi_isnan(v[l][i]) ? k1 : (int) rint(larger(0, smaller(1, v[l][i])) * (k1 - 1));
      in[l + 5 * r] = is(process[i], PROCESS[l]);
    }
  }
  outlined(c, z, 5, R, shade, k1 + 1, name, NULL, in);
  fig_axis_names(c, 1, places(5), LABEL, 5, 0.8, -1, 0);
  c->text[FIG_MAIN]    = pl_title(x, "iCAMP");
  c->text[FIG_CAPTION] = mi_text("%sShade: relative importance in the bin; outline: the dominant process. %s", is(want, "all") ? "" : mi_text("Pairs within group %s. ", want),
                                 R < all ? mi_text("The %d most abundant of %d bins (taxa, abundance).", R, all) : "(Taxa, abundance.)");
}


//======================================================
// variation_array(): variances of log ratios above the
// diagonal and their means below it, with each feature's
// share of the variance at the right
//======================================================
typedef struct { int D, numbers; const double *pct; const char **label; double top; int key; const char **up, **low; int ku, kl; double hi_u, hi_l; } beside_t;
static void paint_shares (fig_t *f, const void *ctx) {
  const beside_t *b = (const beside_t *) ctx;
  double          r[4];
  fig_region(f, r);
  if (b->pct) {
    double x0 = r[1] + 0.1, half = smaller(0.4, 0.4 * 15 / larger(b->D, 15)), *y = pl_doubles(5 * (size_t) b->D), *y0 = y + b->D, *y1 = y0 + b->D, *x1 = y1 + b->D, *at = x1 + b->D;
    for (int j = 0; j < b->D; j++) {
      double mid = b->D - j;
      y[j]  = fig_y(f, mid);
      y0[j] = fig_y(f, mid - half);
      y1[j] = fig_y(f, mid + half);
      x1[j] = x0 + 0.65 * larger(b->pct[j], 0) / larger(b->top, 1e-300);
      at[j] = x1[j] + 0.03;
    }
    fig_mark(f, "rect", "shares", FIG_INCHES, 0, "x", mi_dbl(x0), "y", fig_vec(y0, b->D), "x1", fig_vec(x1, b->D), "y1", fig_vec(y1, b->D), "fill", mi_string(fig_color("grey60")), "width", mi_dbl(1), NULL);
    fig_mark(f, "segments", "shares", FIG_INCHES, 0, "x", mi_dbl(x0), "y", mi_dbl(r[2]), "x1", mi_dbl(x0), "y1", mi_dbl(r[3]), "color", mi_string(fig_color("grey30")), "width", mi_dbl(1), NULL);
    if (b->D <= 40) fig_mark(f, "text", "shares", FIG_INCHES, 0, "x", fig_vec(at, b->D), "y", fig_vec(y, b->D), "label", mi_strings(b->label, b->D), "size", mi_dbl(0.55), "font", mi_int(1),
                             "color", mi_string(f->d->fg), "h", mi_dbl(0), "v", mi_dbl(0.5), "angle", mi_dbl(0), NULL);
    fig_mark(f, "text", "shares", FIG_INCHES, 0, "x", mi_dbl(x0), "y", mi_dbl(r[3]), "label", mi_string("% clr var"), "size", mi_dbl(0.75), "font", mi_int(1), "color", mi_string(f->d->fg),
             "h", mi_dbl(0), "v", mi_dbl(-0.6), "angle", mi_dbl(0), NULL);
  }
  if (!b->key) return;
  double H = r[3] - r[2], one[4] = { r[1] + 1.2, r[2] + 0.55 * H, r[1] + 1.35, r[3] }, two[4] = { r[1] + 1.2, r[2], r[1] + 1.35, r[2] + 0.4 * H };
  fig_key(f, b->up,  b->ku, 0, b->hi_u, "var(log ratio)", one, NULL, 0);
  fig_key(f, b->low, b->kl, -b->hi_l, b->hi_l, "mean log ratio", two, NULL, 0);
}
static void sides_array (fig_t *f, const void *ctx, double mai[4]) {
  const room_t *s = (const room_t *) ctx;
  mai[1] = larger(mai[1], fig_widest(f, s->row, s->nr, 0.7, 1) + 0.25);
  mai[3] = larger(mai[3], s->key ? 2.1 : 1.1);
}

static void make_array (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  pl_matrix_t m;
  int         key = pl_flag_arg(k->args, "key", 1), digits = digits_arg(k->args), D, finite = 1;
  if (!pl_matrix(x, &m) || m.n < 2 || m.p != m.n) mi_input_error("x", NULL, "`x` must be a variation array of at least 2 features.");
  D = m.n;
  size_t      N = (size_t) D * (size_t) D, w = 0;
  #define TAU(i, j) (m.x[(i) < (j) ? (size_t) (i) + (size_t) (j) * (size_t) D : (size_t) (j) + (size_t) (i) * (size_t) D])
  #define XI(i, j) ((i) > (j) ? m.x[(size_t) (i) + (size_t) (j) * (size_t) D] : -m.x[(size_t) (j) + (size_t) (i) * (size_t) D])
  const char *cl = clust_of(x);
  double     *d = pl_doubles(N / 2 + 1);
  for (int i = 0; i < D; i++) for (int j = i + 1; j < D; j++) { finite &= mi_isfinite(TAU(i, j)); d[w++] = sqrt(larger(TAU(i, j), 0)); }
  int *o = order_of(d, D, cl || !finite ? "none" : "average");
  if (!cl && finite) cl = "average";
  double *up = pl_doubles(2 * N), *low = up + N, hu = 0, hl = 0;
  for (int i = 0; i < D; i++) for (int j = 0; j < D; j++) {   // (Row i from the top.)
    size_t at = (size_t) j + (size_t) (D - 1 - i) * (size_t) D;
    up[at] = low[at] = NAN;
    if (i < j) { up[at] = TAU(o[i], o[j]); if (mi_isfinite(up[at])) hu = larger(hu, up[at]); }
    if (i > j) { low[at] = XI(o[i], o[j]); if (mi_isfinite(low[at])) hl = larger(hl, fabs(low[at])); }
  }
  if (!(hu > 0)) hu = 1;
  if (!(hl > 0)) hl = 1;
  int          ku, kl;
  const char **pu = fig_scale(NULL, 64, "ylorrd", &ku), **pl = fig_scale(NULL, 65, "bluered", &kl), **row = pl_words(D);
  for (int i = 0; i < D; i++) row[D - 1 - i] = m.rows ? m.rows[o[i]] : mi_text("%d", o[i] + 1);
  field(c, D, D);
  room_t *s = (room_t *) mi_alloc(1, sizeof(room_t)), v = { row, NULL, D, 0, 0, key, 0, 0.7, 0.25 };
  *s = v;
  c->sides     = sides_array;
  c->sides_ctx = s;
  c->text[FIG_XLAB] = c->text[FIG_YLAB] = "";
  grid(c, fig_cells(up,  N, 0, hu, ku),   D, D, pu, ku, NULL);
  grid(c, fig_cells(low, N, -hl, hl, kl), D, D, pl, kl, NULL);
  fig_axis_names(c, 2, places(D), row, D, 0.7, 1, 0);
  const mi_node *tv = pl_attr(x, "total_var"), *n = pl_attr(x, "n"), *cv = pl_attr(x, "clr_var");
  double         total = tv && tv->n == 1 ? pl_number(x, "total_var") : NAN;
  const char    *how = how_ordered(cl);
  c->text[FIG_MAIN]    = pl_title(x, "Variation Array");
  c->text[FIG_SUB]     = tv && tv->n == 1 ? mi_text("Total variance %s", fig_num(total)) : NULL;
  c->text[FIG_CAPTION] = mi_text("%d features%s%s%s; upper: var(log ratio); lower: mean log(row / column)", D, n && n->n == 1 ? mi_text(", %s samples", mi_as_character(pl_number(x, "n"))) : "", how ? ", " : "", how ? how : "");
  if (D <= 15) {   // Each cell's value, white on the darkest cells.
    double      *px = pl_doubles(2 * N), *py = px + N;
    const char **t = pl_words((int) N), **ink = pl_words((int) N);
    int          q = 0;
    for (size_t at = 0; at < N; at++) {
      double a = mi_isnan(up[at]) ? low[at] : up[at];
      if (!mi_isfinite(a)) continue;
      px[q]    = (double) (at % (size_t) D) + 1;
      py[q]    = (double) (at / (size_t) D) + 1;
      t[q]     = decimals(a, digits);
      ink[q++] = (mi_isnan(up[at]) ? fabs(a) > 0.55 * hl : a > 0.55 * hu) ? "#FFFFFF" : "#000000";
    }
    values_t z = { q, D, D, 0, px, py, t, ink, NULL, D <= 8 ? 0.7 : 0.55 };
    add_values(c, z);
  }
  beside_t *b = (beside_t *) mi_alloc(1, sizeof(beside_t)), z = { D, 0, NULL, NULL, 0, key, pu, pl, ku, kl, hu, hl };
  if (cv && mi_is_numeric(cv) && (int) cv->n == D && total > 0) {
    double *pct = pl_doubles((size_t) D);
    z.label = pl_words(D);
    for (int i = 0; i < D; i++) { pct[i] = 100 * mi_doubles(cv)[o[i]] / total; if (!mi_isfinite(pct[i])) pct[i] = 0; z.top = larger(z.top, pct[i]); z.label[i] = mi_text("%.1f", pct[i]); }
    z.pct = pct;
  }
  *b = z;
  fig_paint(c, 0, paint_shares, b);
  #undef TAU
  #undef XI
}


//======================================================
// nodf(): the packed table
//======================================================
static void make_nodf (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  static const char *const GREY20[] = { "#333333" };
  const mi_node *cells = pl_attr(x, "cells"), *smp = pl_attr(x, "samples"), *fts = pl_attr(x, "features");
  int            weighted = is(pl_text(x, "method"), "weighted_nodf"), k1 = 1;
  pl_matrix_t    m;
  double         v[3];
  if (!cells || !smp || !fts || !pl_matrix(cells, &m) || !pl_columns(cells)) mi_input_error("x", NULL, "`x` has no table to plot: make it with nodf() or weighted_nodf().");
  for (int j = 0; j < 3; j++) v[j] = (size_t) j >= x->n ? NAN : x->type == MI_T_LIST ? fig_user_number(x->v.list[j], NAN) : mi_is_numeric(x) ? mi_doubles(x)[j] : NAN;
  int     n = (int) smp->n, D = (int) fts->n, cs = pl_find(pl_columns(cells), m.p, "sample"), cf = pl_find(pl_columns(cells), m.p, "feature"), cv = pl_find(pl_columns(cells), m.p, "value");
  size_t  N = (size_t) n * (size_t) D;
  if (cs < 0 || cf < 0 || (weighted && cv < 0) || !n || !D) mi_input_error("x", NULL, "`x` has no table to plot: make it with nodf() or weighted_nodf().");
  double *z = pl_doubles(N), lim[2] = { INFINITY, -INFINITY };
  const char **pal = (const char **) GREY20;
  for (size_t j = 0; j < N; j++) z[j] = NAN;
  for (int i = 0; i < m.n; i++) {
    double f = m.x[i + cf * (size_t) m.n], s = m.x[i + cs * (size_t) m.n], a = weighted ? log1p(m.x[i + cv * (size_t) m.n]) : 1;
    if (!(f >= 1 && f <= D && s >= 1 && s <= n)) continue;
    z[(size_t) (f - 1) + (size_t) (n - s) * (size_t) D] = a;
    fig_limits(lim, &a, 1);
  }
  if (weighted) {   // grey.colors(32, 0.75, 0.05)
    k1  = 32;
    pal = pl_words(k1);
    for (int j = 0; j < k1; j++) { int g = (int) (255 * pow(pow(0.75, 2.2) + j / 31.0 * (pow(0.05, 2.2) - pow(0.75, 2.2)), 1 / 2.2) + 0.5); pal[j] = mi_text("#%02X%02X%02X", g, g, g); }
  }
  const mi_node *user = pl_given(k->args, "col");
  if (user) pal = fig_scale(user, k1, "blues", &k1);
  int *in = (int *) mi_alloc(N + 1, sizeof(int)), flat = !(lim[1] > lim[0]);
  if (flat) for (size_t j = 0; j < N; j++) in[j] = mi_isnan(z[j]) ? -1 : k1 / 2;
  else in = fig_cells(z, N, lim[0], lim[1], k1);
  field(c, D, n);
  c->text[FIG_MAIN] = weighted ? "Weighted Nestedness (WNODF)" : is(pl_text(x, "method"), "nodf") ? "Nestedness (NODF)" : "Nestedness";
  c->text[FIG_SUB]  = mi_text("%s = %s (samples %s, features %s)", weighted ? "WNODF" : "NODF", fig_num(v[0]), fig_num(v[1]), fig_num(v[2]));
  c->text[FIG_XLAB] = "Features";
  c->text[FIG_YLAB] = "Samples";
  grid(c, in, D, n, pal, k1, NULL);
}


//======================================================
// zero_pattern(): which features are zero together, with
// bars of each feature's zeros above and of each pattern's
// samples at the right (a page divided 4 to 1 both ways)
//======================================================
typedef struct { const char *s; int side; double line, size; } margin_t;
static void paint_margin (fig_t *f, const void *ctx) {   // mtext()
  const margin_t *m = (const margin_t *) ctx;
  double          r[4], lu = fig_lu(f);
  fig_type_t      t = { m->size / f->cex, 1, f->d->fg };
  fig_anchor_t    a = { 0.5, 0, m->side == 2 ? 90 : 0 };
  fig_region(f, r);
  if (m->side == 3) fig_text(f, "x-title", (r[0] + r[1]) / 2, r[3] + (m->line + 0.2) * lu, m->s, t, a);
  else if (m->side == 2) fig_text(f, "y-title", r[0] - (m->line + 0.2) * lu, (r[2] + r[3]) / 2, m->s, t, a);
  else fig_text(f, "x-title", (r[0] + r[1]) / 2, r[2] - (m->line + 0.8) * lu, m->s, t, a);
}
void pl_margin_text (fig_chart_t *c, const char *s, int side, double line, double size) {
  margin_t *m = (margin_t *) mi_alloc(1, sizeof(margin_t)), v = { s, side, line, size };
  *m = v;
  fig_paint(c, 0, paint_margin, m);
}
static void own_margins (fig_t *f, const fig_args_t *a, void *ctx, double mai[4]) { (void) f; (void) a; memcpy(mai, ctx, 4 * sizeof(double)); }
void pl_own_margins (fig_chart_t *c, double mai[4]) { c->margins = own_margins; c->own_ctx = mai; }

static mi_node *draw_zeros (const mi_node *x, const char *type, const mi_node *args, const mi_node *device) {
  static const char *const SHADE[2] = { "#F2F2F2", "#333333" };
  fig_dev_t   d, e, small;
  fig_args_t  a, none;
  fig_chart_t c[3];
  fig_t       f[3], page;
  pl_matrix_t P;
  (void) type;
  fig_device(device, &d);
  fig_args_read(args, &d, &a);
  fig_args_read(NULL, &d, &none);
  double         most_p = count_arg(args, "n_patterns", 30), most_f = count_arg(args, "n_features", 50), n = pl_number(x, "n");
  const mi_node *pat = pl_attr(x, "patterns"), *ns = pl_attr(x, "n_samples"), *zero = pl_attr(x, "zeros");
  int            D = (int) (pl_number(x, "D") > 0 ? pl_number(x, "D") : 0);
  if (!pat || !ns || !zero || !mi_is_numeric(ns) || !mi_is_numeric(zero) || !mi_node_attr(pat, "dim") || (int) zero->n != D || mi_int_of(mi_node_attr(pat, "dim"), 1) != D || mi_int_of(mi_node_attr(pat, "dim"), 0) != (int) ns->n)
    mi_input_error("x", NULL, "`x` must be a result of zero_pattern().");
  P.n = (int) ns->n;
  P.p = D;
  const double *z = mi_doubles(zero), *count = mi_doubles(ns);

  // The features that are zero in some samples but not all, those nearest to half of them.
  int     never = 0, always = 0, V = 0, *vary = (int *) mi_alloc((size_t) D + 1, sizeof(int)), k, np = most_p < P.n ? (int) most_p : P.n;
  double *key = pl_doubles((size_t) D);
  for (int j = 0; j < D; j++) { never += z[j] == 0; always += z[j] == 1; if (z[j] > 0 && z[j] < 1) vary[V++] = j; }
  k = most_f < V ? (int) most_f : V;
  if (k < V) {
    for (int j = 0; j < V; j++) key[j] = fabs(z[vary[j]] - 0.5);
    int *o = pl_order(key, V), *in = (int *) mi_alloc((size_t) k + 1, sizeof(int));
    for (int j = 0; j < k; j++) in[j] = vary[o[j]];
    qsort(in, (size_t) k, sizeof(int), cmp_int);
    vary = in;
  }
  for (int j = 0; j < k; j++) key[j] = z[vary[j]];
  int         *o = pl_order(key, k), *feat = (int *) mi_alloc((size_t) k + 1, sizeof(int)), hidden = D - k;
  double       shown = 0, most_zero = 0, *share = pl_doubles((size_t) np), *part = pl_doubles((size_t) k), top = 0;
  const char  *parts[3], **flab = pl_words(k), **plab = pl_words(np), *why = "";
  const char *const *cols = pl_columns(pat);
  int          n_parts = 0;
  for (int j = 0; j < k; j++) { feat[j] = vary[o[j]]; flab[j] = cols ? cols[feat[j]] : mi_text("%d", feat[j] + 1); part[j] = 100 * z[feat[j]]; most_zero = larger(most_zero, part[j]); }
  for (int j = 0; j < np; j++) { shown += count[j]; plab[np - 1 - j] = mi_text("%d", j + 1); share[np - 1 - j] = 100 * count[j] / n; top = larger(top, 100 * count[j] / n); }
  if (never)  parts[n_parts++] = mi_text("%d never zero", never);
  if (always) parts[n_parts++] = mi_text("%d always zero", always);
  if (V > k)  parts[n_parts++] = mi_text("%d beyond `n_features`", V - k);
  for (int j = 0; j < n_parts; j++) why = mi_text("%s%s%s", why, j ? ", " : "", parts[j]);
  const char *main = a.has[FIG_MAIN] ? a.text[FIG_MAIN] : pl_title(x, "Zero patterns"), *sub = a.has[FIG_SUB] ? a.text[FIG_SUB] : NULL;
  const char *cap  = a.has[FIG_CAPTION] ? a.text[FIG_CAPTION] : mi_text("%d of %d patterns shown (%s%% of samples)%s", np, P.n, fig_num(100 * shown / n), hidden ? mi_text("; %s hidden (%s)", pl_plural(hidden, "feature"), why) : "");
  if (!a.ann) main = sub = cap = NULL;

  // The page: the titles and the caption in its margins.
  fig_open(&d, 1);
  e        = d;
  e.cex    = 0.9 * d.cex;
  e.mgp[0] = 2;
  e.mgp[1] = 0.5;
  e.mgp[2] = 0;
  small    = e;
  small.axis.size = 0.6;
  double     lu = d.line * e.cex * d.mex, W = d.width, wide = 0.95 * W;
  fig_type_t tc = fig_caption_type(), tm = { 1.1, 2, d.main.color }, ts = { 0.9, 1, d.fg };
  fig_new(&page, &d, W, d.height, 1);
  main = fig_wrap(&page, fig_has_text(main) ? main : NULL, wide, 1.1, 2);
  sub  = fig_wrap(&page, fig_has_text(sub) ? sub : NULL, wide, 0.9, 1);
  cap  = fig_wrap(&page, fig_has_text(cap) ? cap : NULL, wide, tc.size, tc.font);
  int    lm = main ? fig_lines(main) : 0, l2 = sub ? fig_lines(sub) : 0, lc = cap ? fig_lines(cap) : 0;
  double foot = (0.5 + 0.9 * lc) * lu, head = (0.8 + 1.4 * lm + 1.1 * l2) * lu, H = larger(d.height - foot - head, 0.1), x1 = 0.8 * W, y1 = foot + 0.8 * H;
  double cell[3][4] = { { 0, foot, x1, y1 }, { 0, y1, x1, foot + H }, { x1, foot, W, y1 } };
  for (int j = 0; j < 3; j++) { fig_new(&f[j], j ? &small : &e, cell[j][2] - cell[j][0], cell[j][3] - cell[j][1], e.cex); fig_chart_new(&c[j]); }
  double fs   = larger(0.35, k ? smaller(0.7, 0.85 * 30 / larger(k, 30) * 1.4) : 0.7);
  double bot  = k ? fig_widest(&f[0], flab, k, fs, 1) + 0.2 : 0.3, left = fig_widest(&f[0], plab, np, 0.7, 1) + 0.45;
  double mai[3][4] = { { bot, left, 0.05, 0.05 }, { 0.05, left, 0.1, 0.05 }, { bot, 0.05, 0.05, 0.25 } };
  for (int j = 0; j < 3; j++) {
    fig_squash(mai[j], f[j].w, f[j].h);
    pl_own_margins(&c[j], mai[j]);
    c[j].exact[0] = c[j].exact[1] = 1;
    c[j].text[FIG_XLAB] = c[j].text[FIG_YLAB] = "";
  }

  field(&c[0], k ? k : 1, np);
  if (k) {
    int *in = (int *) mi_alloc((size_t) k * (size_t) np + 1, sizeof(int));
    for (int i = 0; i < np; i++) for (int j = 0; j < k; j++) in[j + (np - 1 - i) * (size_t) k] = pat->type == MI_T_LOGICAL ? pat->v.i[i + feat[j] * (size_t) P.n] == 1 : mi_int_of(pat, (size_t) i + (size_t) feat[j] * (size_t) P.n) == 1;
    grid(&c[0], in, k, np, SHADE, 2, NULL);
    if (k <= 80 && np <= 80) {
      for (int j = 1; j < k; j++)  fig_vline(&c[0], "grid", j + 0.5, "#FFFFFF", 0.5, NULL);
      for (int j = 1; j < np; j++) fig_hline(&c[0], "grid", j + 0.5, "#FFFFFF", 0.5, NULL);
    }
    fig_axis_names(&c[0], 1, places(k), flab, k, fs, 2, 0);
  }
  else fig_add(&c[0], 0, "text", "note", 1, "x", mi_dbl(1), "y", mi_dbl((np + 1) / 2.0), "label", mi_string("No feature is zero in some samples but not in others."), "size", mi_dbl(0.8), "font", mi_int(1),
               "color", mi_string(d.fg), "h", mi_dbl(0.5), "v", mi_dbl(MI_NA_REAL), "angle", mi_dbl(0), NULL);
  fig_axis_names(&c[0], 2, places(np), plab, np, np <= 40 ? 0.7 : 0.5, 1, 0);
  pl_margin_text(&c[0], "pattern", 2, left / csi(&f[0]) - 1, 0.7);

  // Above: the share of samples where each feature is zero.
  int     m;
  double *tick = fig_pretty(0, k ? most_zero : 100, 3, &m), ztop = k ? tick[m - 1] : 100;
  double *x0 = pl_doubles(2 * (size_t) (k > np ? k : np)), *xe = x0 + (k > np ? k : np), nil = 0;
  c[1].xlim[0] = 0.5;
  c[1].xlim[1] = (k > 1 ? k : 1) + 0.5;
  c[1].ylim[1] = ztop;
  c[1].no_frame = c[1].no_ticks[0] = c[1].no_ticks[1] = 1;
  for (int j = 0; j < k; j++) { x0[j] = j + 0.6; xe[j] = j + 1.4; }
  if (k) fig_add(&c[1], 0, "rect", "zeros", 1, "x", fig_vec(x0, k), "y", mi_dbl(nil), "x1", fig_vec(xe, k), "y1", fig_vec(part, k), "fill", mi_string(fig_color("grey45")), "width", mi_dbl(1), NULL);
  tick = fig_pretty(0, ztop, 3, &m);
  small.las = 1;
  fig_axis_at(&c[1], 2, tick, NULL, m);
  pl_margin_text(&c[1], "% zero", 2, 2, 0.7);

  // At the right: the share of samples with each pattern.
  c[2].xlim[1] = larger(top, 1e-300) * 1.05;
  c[2].ylim[0] = 0.5;
  c[2].ylim[1] = np + 0.5;
  c[2].no_frame = c[2].no_ticks[1] = 1;
  for (int j = 0; j < np; j++) { x0[j] = j + 0.6; xe[j] = j + 1.4; }
  fig_add(&c[2], 0, "rect", "samples", 1, "x", mi_dbl(0), "y", fig_vec(x0, np), "x1", fig_vec(share, np), "y1", fig_vec(xe, np), "fill", mi_string(fig_color("grey45")), "width", mi_dbl(1), NULL);
  pl_margin_text(&c[2], "% samples", 1, 1.6, 0.7);
  none.axis.size = 0.6;
  a.has[FIG_XLAB] = a.has[FIG_YLAB] = 0;

  static const char *const NAME[] = { "patterns", "zeros", "samples" };
  mi_node *panel[3];
  for (int j = 0; j < 3; j++) { fig_chart_draw(&f[j], &c[j], j ? &none : &a); panel[j] = fig_panel(&f[j], NAME[j], cell[j]); }
  fig_anchor_t up = { 0, 0, 0 };
  if (main) fig_text(&page, "title", 0, d.height - head + (0.4 + 1.1 * l2 + 0.2) * lu, main, tm, up);
  if (sub)  fig_text(&page, "subtitle", 0, d.height - head + 0.6 * lu, sub, ts, up);
  if (cap)  fig_text(&page, "caption", 0, foot - 0.9 * lu - (lc - 1) * fig_line(&page, tc.size), cap, tc, up);
  return fig_figure(&d, main, panel, 3, &page);
}


//======================================================
// da_sensitivity(): what each run decided of each feature
//======================================================
typedef struct { const char *const *row, *const *col, *const *group; int nr, nc, ng; const double *at; } runs_t;
static void sides_runs (fig_t *f, const void *ctx, double mai[4]) {
  const runs_t *s = (const runs_t *) ctx;
  double        under = fig_widest(f, s->col, s->nc, 0.8, 1), c = csi(f);
  mai[1] = larger(mai[1], fig_widest(f, s->row, s->nr, 0.8, 2) + 0.3);
  mai[0] = larger(mai[0], under + 2.4 * c);
  mai[2] = larger(mai[2], 3.2 * c);
  f->foot      = under + 1.2 * c;
  f->foot_from = f->foot + 0.1;
  f->head      = 1.2 * fig_lu(f);
}
static void paint_runs (fig_t *f, const void *ctx) {   // The settings' names, over their columns.
  const runs_t *s = (const runs_t *) ctx;
  double        r[4], *x = pl_doubles((size_t) s->ng);
  fig_region(f, r);
  for (int j = 0; j < s->ng; j++) x[j] = fig_x(f, s->at[j]);
  fig_mark(f, "text", "settings", FIG_INCHES, 0, "x", fig_vec(x, s->ng), "y", mi_dbl(r[3] + 0.4 * fig_lu(f)), "label", mi_strings(s->group, s->ng), "size", mi_dbl(0.8 / f->cex), "font", mi_int(1),
           "color", mi_string(f->d->fg), "h", mi_dbl(0.5), "v", mi_dbl(0), "angle", mi_dbl(0), NULL);
}

static void make_runs (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  double         most = count_arg(k->args, "n_features", 30);
  const mi_node *runs = pl_attr(x, "runs"), *summ = pl_attr(x, "summary"), *want = pl_given(k->args, "covariate"), *par = pl_given(k->args, "parameter");
  if (!runs || !summ) mi_input_error("x", NULL, "`x` has lost its `runs` or `summary` attribute.");
  int            n = pl_height(x), ns = pl_height(summ), nr = pl_height(runs), n_cov, nt = 0, nv = 0, R = 0;
  const char   **cov = pl_strings(x, "covariate", NULL, n), **scov = pl_strings(summ, "covariate", NULL, ns), **covs, *covariate = NULL, **varied = pl_words((int) runs->n), **par_of = pl_strings(runs, "parameter", NULL, nr);
  int           *passed = pl_flags(summ, "passed", NULL, ns), *run_row = (int *) mi_alloc((size_t) nr + 1, sizeof(int));
  n_cov = pl_unique(cov, n, &covs);
  if (n_cov) {   // By default the term of interest's; if only others were tested, the first of those.
    const char **tested = pl_words(n_cov);
    for (int j = 0; j < n_cov; j++) for (int i = 0; i < ns; i++) if (passed[i] >= 0 && is(scov[i], covs[j])) { tested[nt++] = covs[j]; break; }
    covariate = want && want->type == MI_T_STRING && want->n == 1 ? want->v.s[0] : NULL;
    if (!want) {
      covariate = pl_text(x, "covariate");
      if (!covariate) covariate = covs[0];
      if (nt && pl_find(tested, nt, covariate) < 0) covariate = tested[0];
    }
    if (!covariate || pl_find(covs, n_cov, covariate) < 0) mi_input_error("covariate", NULL, "`covariate` must be one of %s.", mi_name_list(covs, n_cov));
    if (pl_find(tested, nt, covariate) < 0)
      mi_input_error("covariate", NULL, "`covariate` \"%s\" was not tested, so no run has a decision to show%s. To test it, run `da_sensitivity()` with \"%s\" in `score_tests`, or without `score_tests`. "
                     "Its estimates alone are in the curves.", covariate, nt ? mi_text("; `score_tests` asked for %s only", mi_name_list(tested, nt)) : "", covariate);
  }
  #define IN_COV(v) (covariate ? is(v, covariate) : !(v))
  for (size_t j = 0; j < runs->n; j++) if (!pl_among(names_of(runs)[j], "run parameter setting")) varied[nv++] = names_of(runs)[j];
  const char *parameter = par && par->type == MI_T_STRING && par->n == 1 ? par->v.s[0] : NULL;
  if (par && pl_find(varied, nv, parameter) < 0) mi_input_error("parameter", NULL, "`parameter` must be one of %s.", mi_name_list(varied, nv));
  const char **set = parameter ? pl_strings(runs, parameter, NULL, nr) : NULL;
  for (int i = 0; i < nr; i++) if (!set || is(par_of[i], "base") || set[i]) run_row[R++] = i;

  // The features rejected in any run: the most often first, then by their effect in the base run.
  // (Those that `score_tests` left out have no decisions.)
  int          *sf = (int *) mi_alloc((size_t) ns + 1, sizeof(int)), nf = 0, some = 0, *place, *rej = pl_flags(x, "reject", NULL, n), n_any = 0, n_pass = 0, F = 0;
  double       *prop = pl_numbers(summ, "prop_reject", NULL, ns), *n_rej = pl_numbers(summ, "n_reject", NULL, ns), *run = pl_numbers(x, "run", NULL, n), *eff = pl_numbers(x, "effect", NULL, n);
  const char  **feat = pl_strings(x, "feature", NULL, n), **sfeat = pl_strings(summ, "feature", NULL, ns), **name = pl_words(ns);
  for (int i = 0; i < ns; i++) if (IN_COV(scov[i])) { if (passed[i] < 0) some = 1; else { name[nf] = sfeat[i]; sf[nf++] = i; } }
  (void) mi_match_names(feat, n, name, nf, &place);
  double *neg = pl_doubles(3 * (size_t) nf), *key = neg + nf, *key2 = key + nf;
  char   *seen = (char *) mi_alloc((size_t) nf + 1, 1);
  memset(seen, 0, (size_t) nf + 1);
  for (int j = 0; j < nf; j++) { neg[j] = NAN; n_any += n_rej[sf[j]] > 0; n_pass += n_rej[sf[j]] > 0 && passed[sf[j]] == 1; }
  for (int i = 0; i < n; i++) if (IN_COV(cov[i]) && place[i] >= 0 && run[i] == 0 && !seen[place[i]]) { seen[place[i]] = 1; neg[place[i]] = -fabs(eff[i]); }
  int *o1 = pl_order(neg, nf), *o2 = o1, *pick_ = (int *) mi_alloc((size_t) nf + 1, sizeof(int)), *slot = (int *) mi_alloc((size_t) nf + 1, sizeof(int));
  if (n_any) {
    for (int j = 0; j < nf; j++) key[j] = -prop[sf[o1[j]]];
    int *o = pl_order(key, nf);
    o2 = (int *) mi_alloc((size_t) nf + 1, sizeof(int));
    for (int j = 0; j < nf; j++) o2[j] = o1[o[j]];
  }
  (void) key2;
  for (int j = 0; j < nf; j++) slot[j] = -1;
  for (int j = 0; j < nf && F < most; j++) if (!n_any || n_rej[sf[o2[j]]] > 0) { slot[o2[j]] = F; pick_[F++] = o2[j]; }
  if (!F || !R) mi_input_error("x", NULL, "`x` has no features to plot.");

  // The cells: rejected with an effect below 0, not rejected, rejected with one above 0, rejected without an effect.
  const char **scale = fig_gradient((const char *const[]) { "bluered" }, 1, 11), **row = pl_words(F), **lab = pl_words(R), **group = pl_words(R), **setting = pl_strings(runs, "setting", NULL, nr);
  const char  *cols[4] = { scale[0], fig_color("grey90"), scale[10], fig_color("grey35") };
  double      *id = pl_numbers(runs, "run", run_row, R), *mid = pl_doubles((size_t) R);
  int         *z = (int *) mi_alloc((size_t) F * (size_t) R + 1, sizeof(int)), *font = (int *) mi_alloc((size_t) F + 1, sizeof(int)), ng = 0, from = 0;
  for (size_t j = 0; j < (size_t) F * (size_t) R; j++) z[j] = -1;
  for (int i = 0; i < n; i++) if (IN_COV(cov[i]) && place[i] >= 0 && slot[place[i]] >= 0)
    for (int r = 0; r < R; r++) if (id[r] == run[i]) { z[r + (F - 1 - slot[place[i]]) * (size_t) R] = rej[i] != 1 ? 1 : eff[i] < 0 && mi_isfinite(eff[i]) ? 0 : eff[i] > 0 && mi_isfinite(eff[i]) ? 2 : 3; break; }
  for (int j = 0; j < F; j++) { row[F - 1 - j] = name[pick_[j]]; font[F - 1 - j] = passed[sf[pick_[j]]] == 1 ? 2 : 1; }
  field(c, R, F);
  c->text[FIG_XLAB] = c->text[FIG_YLAB] = "";
  grid(c, z, R, F, cols, 4, NULL);
  for (int j = 1; j < R; j++) fig_vline(c, "grid", j + 0.5, "#FFFFFF", 1, NULL);
  for (int j = 1; j < F; j++) fig_hline(c, "grid", j + 0.5, "#FFFFFF", 1, NULL);
  for (int r = 0; r < R; r++) {
    int         i = run_row[r];
    const char *p = par_of[i], *own = p && !is(p, "base") && !is(p, "crossed") && pl_column(runs, p) ? pl_strings(runs, p, &i, 1)[0] : setting[i];
    lab[r] = own ? own : "NA";
    if (r + 1 < R && is(par_of[run_row[r + 1]], p)) continue;
    group[ng] = p ? p : "NA";
    mid[ng++] = (from + r) / 2.0 + 1;
    from      = r + 1;
    if (from < R) fig_vline(c, "settings", from + 0.5, k->a->plain, 1.5, NULL);
  }
  pl_row_names(c, row, font, F, 0.8, larger(k->d->mgp[1], 0.5) * 0.7);
  fig_axis_names(c, 1, places(R), lab, R, 0.8, 2, 0);
  runs_t *s = (runs_t *) mi_alloc(1, sizeof(runs_t)), v = { row, lab, group, F, R, ng, mid };
  *s = v;
  c->sides     = sides_runs;
  c->sides_ctx = s;
  fig_paint(c, 0, paint_runs, s);
  const char *eff_name = pl_text(x, "effect_name"), *cap;
  cap = mi_text("%s; bold: the same decision in every run%s%s", eff_name ? "Red / blue: rejected, positive / negative effect" : "Dark: rejected", covariate ? mi_text("; covariate %s", covariate) : "",
                n_any && F < n_any ? mi_text("; top %d of %d shown", F, n_any) : "");
  if (eff_name && pl_attr(x, "alpha")) cap = mi_text("%s; alpha = %s", cap, fig_num(pl_number(x, "alpha")));
  c->text[FIG_MAIN]    = pl_title(x, mi_text("Sensitivity of %s", pl_da_method(pl_text(x, "method"))));
  c->text[FIG_SUB]     = !n_any ? mi_text("No %sfeature rejected in any run", some ? "tested " : "") : mi_text("%d of the %d rejected in any run: the same decision in every run", n_pass, n_any);
  c->text[FIG_CAPTION] = cap;
  #undef IN_COV
}


const pl_plot_t PLOTS_HEAT[] = {
  { "dist",                             "heatmap",   NULL,                draw_dist },
  { "ancombc_pairwise ancombc_dunnett", "heatmap",   make_comparisons,    NULL },
  { "random_forest",                    "heatmap",   make_confusion,      NULL },
  { "core_features",                    "detection", make_detection,      NULL },
  { "core_features",                    "groups",    make_core_groups,    NULL },
  { "cross_assoc",                      "heatmap",   make_cross,          NULL },
  { "halla",                            "heatmap",   make_halla,          NULL },
  { "indicator_species",                "heatmap",   make_indicator_heat, NULL },
  { "icamp",                            "heatmap",   make_icamp_heat,     NULL },
  { "variation_array",                  "heatmap",   make_array,          NULL },
  { "nodf",                             "heatmap",   make_nodf,           NULL },
  { "zero_pattern",                     "heatmap",   NULL,                draw_zeros },
  { "da_sensitivity",                   "heatmap",   make_runs,           NULL },
  { NULL, NULL, NULL, NULL }
};
