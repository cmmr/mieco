// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Plots of compositions that a function draws from a table, without a result (figure.h,
// plot.h): plot_ternary()'s triangle, and coda_dendrogram()'s balances. The points and the
// statistics are worked out by those functions (call_ternary.c, call_dendrogram.c), which
// hand them over as objects that only the drawing knows ("ternary", "balances"). Ported
// from mieco's own R code (R/ternary_plot.r, R/coda_dendrogram.r).

#include "plot.h"

static double larger  (double a, double b) { return a > b ? a : b; }
static double smaller (double a, double b) { return a < b ? a : b; }
// Elements of an object: a number (NaN without one), a string (or NULL), whether it is TRUE.
static double      number_in (const mi_node *x, const char *name) { const mi_node *v = mi_node_get(x, name); return v && v->n && mi_is_numeric(v) ? mi_doubles(v)[0] : NAN; }
static const char *text_in   (const mi_node *x, const char *name) { const mi_node *v = mi_node_get(x, name); return v && v->n && v->type == MI_T_STRING ? v->v.s[0] : NULL; }
static int         true_in   (const mi_node *x, const char *name) { return pl_flag(mi_node_get(x, name)) == 1; }
static const double HIGH = 0.86602540378443864676;   // Of the triangle: sqrt(3) / 2.


//======================================================
// The triangle's lines at 0.2 to 0.8 of each part, divided
// by the `center` (NULL: none), and its corners' names. A
// line's label that would be over another, or over a
// corner's name, is left out.
//======================================================
typedef struct { const char *const *vertex; const double *center; int grid; } triangle_t;

static void corner_places (const fig_t *f, const char *const *vertex, double x[3], double y[3], double w[3], double *h) {   // Their centres and sizes, data.
  double ux = fig_ux(f, 1) - fig_ux(f, 0), uy = fig_uy(f, 1) - fig_uy(f, 0);
  fig_widths(f, vertex, 3, 0.9, 2, w);
  for (int i = 0; i < 3; i++) w[i] *= ux;
  *h   = f->d->cap * f->cex * 0.9 * uy;
  x[0] = -w[0] / 4;
  x[1] = 1 + w[1] / 4;
  x[2] = 0.5;
  y[0] = y[1] = -1.7 * *h;
  y[2] = HIGH + 1.5 * *h;
}

static void paint_grid (fig_t *f, const void *ctx) {
  static const double      OUT[3][2] = { { -0.86602540378443864676, 0.5 }, { 0, -1 }, { 0.86602540378443864676, 0.5 } };   // From the left, bottom and right edges.
  static const char *const SAY[]     = { "0.2", "0.4", "0.6", "0.8" };
  const triangle_t *t = (const triangle_t *) ctx;
  double x[3], y[3], w[3], h, ux = fig_ux(f, 1) - fig_ux(f, 0), uy = fig_uy(f, 1) - fig_uy(f, 0), box[15][4], tick[4][12], at[2][12], sw = fig_width(f, "0.2", 0.65, 1) * ux, sh = f->d->cap * f->cex * 0.65 * uy;
  const char *said[12];
  int    n = 3, m = 0, k = 0;
  corner_places(f, t->vertex, x, y, w, &h);
  for (int i = 0; i < 3; i++) { box[i][0] = x[i] - w[i] / 2; box[i][1] = x[i] + w[i] / 2; box[i][2] = y[i] - 0.8 * h; box[i][3] = y[i] + 0.8 * h; }
  for (int part = 0; part < 3; part++) for (int j = 0; j < 4; j++, k++) {
    double lx[101], ly[101], v = 0.2 * (j + 1), nx = OUT[part][0], ny = OUT[part][1];
    int    a = (part + 1) % 3, b = (part + 2) % 3;
    for (int i = 0; i <= 100; i++) {
      double p[3], sum = 0;
      p[part] = v; p[a] = (1 - v) * (1 - i / 100.0); p[b] = (1 - v) * (i / 100.0);
      if (t->center) for (int q = 0; q < 3; q++) p[q] /= t->center[q];
      for (int q = 0; q < 3; q++) sum += p[q];
      lx[i] = (p[1] + p[2] / 2) / sum;
      ly[i] = HIGH * p[2] / sum;
    }
    fig_mark(f, "lines", "grid", FIG_DATA, 1, "x", fig_vec(lx, 101), "y", fig_vec(ly, 101), "color", mi_string(fig_color("grey85")), "width", mi_dbl(1), NULL);
    tick[0][k] = lx[100]; tick[1][k] = ly[100]; tick[2][k] = lx[100] + 0.012 * nx; tick[3][k] = ly[100] + 0.012 * ny;
    // Beyond the tick by half the label's size, so that a large one clears the edge too.
    double off = 0.02 + 0.55 * larger(fabs(nx) * sw, fabs(ny) * sh * 1.4), px = lx[100] + off * nx, py = ly[100] + off * ny, own[4] = { px - 0.6 * sw, px + 0.6 * sw, py - 0.7 * sh, py + 0.7 * sh };
    int    over = 0;
    for (int i = 0; i < n; i++) over |= box[i][0] < own[1] && own[0] < box[i][1] && box[i][2] < own[3] && own[2] < box[i][3];
    if (over) continue;
    memcpy(box[n++], own, sizeof(own));
    at[0][m] = px; at[1][m] = py; said[m++] = SAY[j];
  }
  fig_mark(f, "segments", "grid", FIG_DATA, 1, "x", fig_vec(tick[0], 12), "y", fig_vec(tick[1], 12), "x1", fig_vec(tick[2], 12), "y1", fig_vec(tick[3], 12), "color", mi_string(fig_color("grey50")), "width", mi_dbl(1), NULL);
  if (m) fig_mark(f, "text", "grid", FIG_DATA, 0, "x", fig_vec(at[0], m), "y", fig_vec(at[1], m), "label", mi_strings(said, m), "size", mi_dbl(0.65), "font", mi_int(1), "color", mi_string(fig_color("grey40")),
                  "h", mi_dbl(0.5), "v", mi_dbl(MI_NA_REAL), "angle", mi_dbl(0), NULL);
}

static void paint_corners (fig_t *f, const void *ctx) {
  const triangle_t *t = (const triangle_t *) ctx;
  double            x[3], y[3], w[3], h;
  const char       *ink[3] = { f->d->fg, f->d->fg, f->d->fg };
  corner_places(f, t->vertex, x, y, w, &h);
  fig_label(f, "parts", x, y, t->vertex, 3, ink, 0.9, 2);
}

static void outline (fig_chart_t *c, int under, const char *role, const mi_node *p, const char *color, double width, const char *fill) {
  const mi_node *x = pl_need(mi_node_get(p, "x"), "regions", 1), *y = pl_need(mi_node_get(p, "y"), "regions", 1);
  fig_add(c, under, "polygon", role, 1, "x", fig_vec(mi_doubles(x), (int) x->n), "y", fig_vec(mi_doubles(y), (int) x->n), "fill", fill ? mi_string(fill) : NULL, "color", color ? mi_string(color) : NULL, "width", mi_dbl(width), NULL);
}

static void make_ternary (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  static const char *const KIND[] = { "spider", "hull", "ellipse" };
  static const double      TX[] = { 0, 1, 0.5 };
  const double             TY[] = { 0, 0, HIGH };
  const mi_node *px = pl_need(mi_node_get(x, "x"), "x", 1), *py = pl_need(mi_node_get(x, "y"), "y", 1), *vertex = pl_need(mi_node_get(x, "vertex"), "vertex", 0), *center = mi_node_get(x, "center");
  const mi_node *notes = mi_node_get(x, "caption"), *reg = mi_node_get(x, "regions"), *lab = mi_node_get(x, "labels"), *leg = mi_node_get(x, "legend");
  triangle_t    *t = (triangle_t *) mi_alloc(1, sizeof(triangle_t));
  double         fill = number_in(x, "fill");
  t->vertex = mi_labels(vertex);
  t->center = center && mi_is_numeric(center) && center->n == 3 ? mi_doubles(center) : NULL;
  if (vertex->n != 3 || py->n != px->n) (void) pl_need(NULL, "vertex", 0);
  c->xlim[0] = -0.1;
  c->xlim[1] = 1.1;
  c->ylim[0] = -0.11;
  c->ylim[1] = HIGH + 0.07;
  c->asp     = 1;
  c->no_axes = 1;
  c->text[FIG_MAIN]    = text_in(x, "main");
  c->text[FIG_CAPTION] = notes && notes->type == MI_T_STRING ? fig_notes(mi_labels(notes), (int) notes->n) : NULL;
  c->text[FIG_XLAB]    = c->text[FIG_YLAB] = "";
  // (All that is under the points, which a chart draws first.)
  if (true_in(x, "grid")) fig_paint(c, 1, paint_grid, t);
  fig_add(c, 1, "polygon", "triangle", 1, "x", fig_vec(TX, 3), "y", fig_vec(TY, 3), "color", mi_string(k->d->fg), "width", mi_dbl(1), NULL);
  fig_paint(c, 1, paint_corners, t);

  // Spiders, hulls and ellipses: filled under the points, their outlines over them.
  int            R = reg && reg->type == MI_T_LIST ? (int) reg->n : 0;
  const char   **kind = pl_words(R), **color = pl_words(R);
  for (int i = 0; i < R; i++) { kind[i] = text_in(reg->v.list[i], "kind"); color[i] = text_in(reg->v.list[i], "color"); if (!kind[i]) (void) pl_need(NULL, "regions", 2); if (!color[i]) color[i] = k->d->fg; }
  for (int j = 1; fill > 0 && j < 3; j++) for (int i = 0; i < R; i++) if (strcmp(kind[i], KIND[j]) == 0 && true_in(reg->v.list[i], "closed")) outline(c, 1, "regions", reg->v.list[i], NULL, 1, fig_fade(color[i], fill));
  const mi_node *ink = mi_node_get(x, "color");   // (None: the device's own.)
  fig_style_t    s = { mi_node_get(x, "shape"), mi_node_get(x, "size"), ink && ink->type == MI_T_STRING ? ink : mi_string(k->d->fg), NULL, NULL };
  fig_points(c, k->a, mi_doubles(px), mi_doubles(py), (int) px->n, s);
  for (int j = 0; j < 3; j++) for (int i = 0; i < R; i++) if (strcmp(kind[i], KIND[j]) == 0) {
    const mi_node *p = reg->v.list[i];
    if (true_in(p, "closed")) { outline(c, 0, j == 1 ? "hulls" : "ellipses", p, color[i], j == 2 ? 1.5 : 1, NULL); continue; }
    const mi_node *lx = pl_need(mi_node_get(p, "x"), "regions", 1), *ly = pl_need(mi_node_get(p, "y"), "regions", 1);
    fig_line_of(c, j ? "hulls" : "spiders", mi_doubles(lx), mi_doubles(ly), (int) smaller((double) lx->n, (double) ly->n), color[i], 1, NULL);
  }

  // The features' names, over them.
  if (lab && lab->type == MI_T_LIST) {
    const mi_node *lx = pl_need(mi_node_get(lab, "x"), "labels", 1), *ly = pl_need(mi_node_get(lab, "y"), "labels", 1), *what = pl_need(mi_node_get(lab, "label"), "labels", 0), *ink = pl_need(mi_node_get(lab, "color"), "labels", 0);
    const char   **s1 = mi_labels(what), **s2 = mi_labels(ink);
    for (size_t i = 0; i < lx->n && i < ly->n && i < what->n && i < ink->n; i++) fig_beside_halo(c, "features", mi_doubles(lx) + i, mi_doubles(ly) + i, s1 + i, 1, 3, 0.7, s2[i]);
  }
  if (leg && leg->type == MI_T_LIST) {
    const mi_node *what = pl_need(mi_node_get(leg, "labels"), "legend", 0), *ink = pl_need(mi_node_get(leg, "color"), "legend", 0);
    int            n = (int) what->n, *shape = pl_need(mi_node_get(leg, "shape"), "legend", 0)->v.i;
    pl_legend(c, pl_legend_arg(mi_node_get(k->args, "legend")), mi_labels(what), n, mi_labels(ink), text_in(leg, "title"));
    c->legend.shape   = shape;
    c->legend.n_shape = n;
  }
}


//======================================================
// The balances of a partition as a tree: each an axis from
// its denominator to its numerator, as far from its
// parent's as its variance is large; the mean where the
// tree goes on. By group, the box plots side by side.
//======================================================
#define BESIDE 0.07                // Inches from one box to the next.
typedef struct { int n; const double *mean, *var, *q; const char *color; double total; } level_t;
typedef struct {
  int           nb, D, K, on, n_lab, n_box, across, *lab, *box;   // `on`: the group that places the axes; across: the variances go along x.
  const double *leaf, *lo, *hi, *h;
  const double *under;             // Each leaf's axis, from 1.
  double        limit, top, W, cex, room;
  const char  **name;
  level_t      *g;
  double        per_inch;          // Of the variance, once it is laid out.
} balances_t;

static int place_of (double v, int n) { return v >= 1 && v <= n ? (int) v - 1 : -1; }   // From 0; -1 for none.
static double on_axis (const balances_t *b, int r, double v) { return b->lo[r] + (smaller(larger(v, -b->limit), b->limit) + b->limit) / (2 * b->limit) * (b->hi[r] - b->lo[r]); }

static void balance_window (fig_t *f, const void *ctx, double *xlim, double *ylim) {   // tree_window()
  balances_t *b = (balances_t *) ctx;
  double w = f->w - f->mai[1] - f->mai[3], h = f->h - f->mai[0] - f->mai[2], span = b->across ? h : w, deep = b->across ? w : h, off = b->n_box * BESIDE / 2 + 0.05;
  const char **shown = pl_words(b->n_lab);
  b->cex = smaller(0.8, 0.8 * span / b->D / larger(f->d->cap * f->cex, 1e-3));
  for (int i = 0; i < b->n_lab; i++) shown[i] = b->name[b->lab[i]];
  double text = b->n_lab ? fig_widest(f, shown, b->n_lab, b->cex, 1) + 0.05 : 0, part = smaller(0.75, (text + off) / deep), long_ = 1.02 * b->top, all = long_ / (1 - part);
  b->per_inch = all / deep;
  double v0 = -(text + off) * b->per_inch, v1 = v0 + larger(all, long_ + (text + off) * b->per_inch);
  // (Upright the names are below: any room to spare is there, as at the right when level.)
  double *v = b->across ? xlim : ylim, *p = b->across ? ylim : xlim;
  int     given = b->across ? f->args && f->args->has_xlim : f->args && f->args->has_ylim, also = b->across ? f->args && f->args->has_ylim : f->args && f->args->has_xlim;
  if (!given) { v[0] = b->across ? v0 : long_ - (v1 - v0); v[1] = b->across ? v1 : long_; }
  if (!also)  { p[0] = 0.5; p[1] = b->D + 0.5; }
}

static void lines (fig_t *f, const balances_t *b, const char *role, const double *h0, const double *p0, const double *h1, const double *p1, int n, const char *color, double width, int butt) {
  fig_mark(f, "segments", role, FIG_DATA, 1, "x", fig_vec(b->across ? h0 : p0, n), "y", fig_vec(b->across ? p0 : h0, n), "x1", fig_vec(b->across ? h1 : p1, n), "y1", fig_vec(b->across ? p1 : h1, n),
           "color", mi_string(color), "width", mi_dbl(width), "cap", butt ? mi_string("butt") : NULL, NULL);
}
static void dots (fig_t *f, const balances_t *b, const char *role, const double *h, const double *p, int n, const int *shape, double size, const char *color) {
  if (n) fig_mark(f, "points", role, FIG_DATA, 1, "x", fig_vec(b->across ? h : p, n), "y", fig_vec(b->across ? p : h, n), "shape", fig_ints(shape, n), "size", mi_dbl(size), "color", mi_string(color), "width", mi_dbl(1), NULL);
}

static void paint_balances (fig_t *f, const void *ctx) {
  const balances_t *b = (const balances_t *) ctx;
  int               nb = b->nb, N = larger(nb, b->D);
  double           *v = pl_doubles(12 * (size_t) N);
  int              *shape = (int *) mi_alloc((size_t) N + 1, sizeof(int));
  #define V(j) (v + (j) * (size_t) N)
  for (int i = 0; i < b->D; i++) { V(0)[i] = 0; V(1)[i] = b->h[(int) b->under[i] - 1]; }
  lines(f, b, "leaves", V(0), b->leaf, V(1), b->leaf, b->D, fig_color("grey60"), 1, 0);
  lines(f, b, "axes", b->h, b->lo, b->h, b->hi, nb, f->d->fg, 1, 0);

  // Each group's variances, the layout's first, its box plots and its means.
  for (int j = -1; j < b->K; j++) {
    int            k = j < 0 ? b->on : j;
    const level_t *g = &b->g[k];
    if (j == b->on || g->n < 2) continue;
    for (int r = 0; r < nb; r++) { V(0)[r] = on_axis(b, r, g->mean[r]); V(1)[r] = b->h[r] + g->var[r]; }
    lines(f, b, "variances", b->h, V(0), V(1), V(0), nb, g->color, 3, 1);
  }
  double bw = BESIDE * b->per_inch;
  for (int j = 0; j < b->n_box; j++) {
    const level_t *g = &b->g[b->box[j]];
    int            m = 0;
    for (int r = 0; r < nb; r++) {
      const double *q = g->q + 5 * (size_t) r;
      for (int i = 0; i < 5; i++) V(i)[r] = on_axis(b, r, q[i]);
      V(5)[r] = b->h[r] + (j + 1 - (b->n_box + 1) / 2.0) * bw;
      V(6)[r] = V(5)[r] - 0.4 * bw;
      V(7)[r] = V(5)[r] + 0.4 * bw;
      if (q[0] < -b->limit || q[4] > b->limit) { V(8)[m] = V(5)[r]; V(9)[m] = q[0] < -b->limit ? b->lo[r] : b->hi[r]; shape[m++] = 1; }
    }
    lines(f, b, "boxes", V(5), V(0), V(5), V(1), nb, g->color, 1, 0);
    lines(f, b, "boxes", V(5), V(3), V(5), V(4), nb, g->color, 1, 0);
    lines(f, b, "boxes", V(6), V(1), V(7), V(1), nb, g->color, 1, 0);
    lines(f, b, "boxes", V(6), V(3), V(7), V(3), nb, g->color, 1, 0);
    lines(f, b, "boxes", V(6), V(1), V(6), V(3), nb, g->color, 1, 0);
    lines(f, b, "boxes", V(7), V(1), V(7), V(3), nb, g->color, 1, 0);
    lines(f, b, "boxes", V(6), V(2), V(7), V(2), nb, g->color, 2, 1);
    dots(f, b, "beyond", V(8), V(9), m, shape, 0.5, g->color);
  }
  for (int j = -1; j < b->K; j++) {
    int            k = j < 0 ? b->on : j;
    const level_t *g = &b->g[k];
    if (j == b->on) continue;
    for (int r = 0; r < nb; r++) { V(0)[r] = on_axis(b, r, g->mean[r]); shape[r] = fabs(g->mean[r]) > b->limit ? 1 : 16; }
    dots(f, b, "means", b->h, V(0), nb, shape, 0.6, g->color);
  }

  if (!b->n_lab) return;
  const char **shown = pl_words(b->n_lab);
  double       off = -(b->n_box * BESIDE / 2 + 0.05) * b->per_inch;
  for (int i = 0; i < b->n_lab; i++) { shown[i] = b->name[b->lab[i]]; V(0)[i] = off; V(1)[i] = b->leaf[b->lab[i]]; }
  fig_mark(f, "text", "features", FIG_DATA, 0, "x", fig_vec(V(b->across ? 0 : 1), b->n_lab), "y", fig_vec(V(b->across ? 1 : 0), b->n_lab), "label", mi_strings(shown, b->n_lab), "size", mi_dbl(b->cex), "font", mi_int(1),
           "color", mi_string(f->d->fg), "h", mi_dbl(1), "v", mi_dbl(0.5), "angle", mi_dbl(b->across ? 0 : 90), NULL);
  #undef V
}

static void make_balances (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  static const char *const SOLID = "solid";
  const mi_node *leaf = pl_need(mi_node_get(x, "leaf"), "leaf", 1), *h = pl_need(mi_node_get(x, "h"), "h", 1), *lo = pl_need(mi_node_get(x, "lo"), "lo", 1), *hi = pl_need(mi_node_get(x, "hi"), "hi", 1);
  const mi_node *under = pl_need(mi_node_get(x, "under"), "under", 1), *names = pl_need(mi_node_get(x, "features"), "features", 0), *lev = pl_need(mi_node_get(x, "levels"), "levels", 2);
  const char    *by = text_in(x, "by"), *how = text_in(x, "how");
  balances_t    *b = (balances_t *) mi_alloc(1, sizeof(balances_t));
  int            boxes = true_in(x, "boxes"), grouped = true_in(x, "grouped");
  memset(b, 0, sizeof(*b));
  b->nb     = (int) h->n;
  b->D      = (int) leaf->n;
  b->K      = (int) lev->n;
  b->across = true_in(x, "horiz");
  b->on     = place_of(number_in(x, "on"), (int) lev->n);
  b->limit  = number_in(x, "limit");
  b->W      = number_in(x, "total");
  b->leaf   = mi_doubles(leaf);
  b->lo     = mi_doubles(lo);
  b->hi     = mi_doubles(hi);
  b->h      = mi_doubles(h);
  b->under  = mi_doubles(under);
  b->name   = mi_labels(names);
  if (b->D != b->nb + 1 || (int) lo->n != b->nb || (int) hi->n != b->nb || (int) under->n != b->D || (int) names->n != b->D || b->on < 0 || !(b->limit > 0)) (void) pl_need(NULL, "leaf", 1);
  for (int i = 0; i < b->D; i++) if (place_of(b->under[i], b->nb) < 0) (void) pl_need(NULL, "under", 1);
  b->g   = (level_t *) mi_alloc((size_t) b->K, sizeof(level_t));
  b->box = (int *) mi_alloc((size_t) b->K, sizeof(int));
  b->top = b->W > 0 ? b->W : 1;
  const char **label = pl_words(b->K), **color = pl_words(b->K), **dash = pl_words(b->K);
  for (int j = 0; j < b->K; j++) {
    const mi_node *g = lev->v.list[j], *mean = pl_need(mi_node_get(g, "mean"), "mean", 1), *var = pl_need(mi_node_get(g, "var"), "var", 0), *q = pl_need(mi_node_get(g, "q"), "q", 0);
    level_t       *l = &b->g[j];
    if ((int) mean->n != b->nb || (int) var->n != b->nb || q->n != 5 * (size_t) b->nb) (void) pl_need(NULL, "mean", 1);
    l->n     = number_in(g, "n") > 1 ? 2 : 1;   // (Whether there are more than one.)
    l->total = 0;
    l->mean  = mi_doubles(mean);
    l->var   = mi_doubles(var);
    l->q     = mi_doubles(q);
    l->color = color[j] = text_in(g, "color") ? text_in(g, "color") : k->d->fg;
    dash[j]  = SOLID;
    for (int r = 0; r < b->nb; r++) { l->total += l->var[r]; if (b->h[r] + l->var[r] > b->top) b->top = b->h[r] + l->var[r]; }
    label[j] = text_in(g, "name") ? text_in(g, "name") : "";
    if (boxes && l->n > 1) b->box[b->n_box++] = j;
  }

  // The features to name: from the first of the partition's order.
  double most = number_in(x, "labels"), *key = pl_doubles((size_t) b->D);
  for (int i = 0; i < b->D; i++) key[i] = -b->leaf[i];
  b->lab   = pl_order(key, b->D);
  b->n_lab = most > 0 ? (int) smaller(b->D, most) : 0;

  const char *along = mi_text("Variance (total = %s%s)", fig_num(b->g[b->on].total), grouped ? mi_text(" in %s", label[b->on]) : "");
  c->exact[0]    = c->exact[1] = 1;
  c->no_ticks[0] = c->no_ticks[1] = c->no_frame = 1;
  c->xlim[0]     = c->ylim[0] = 0;
  c->xlim[1]     = c->ylim[1] = 1;
  c->window      = balance_window;
  c->window_ctx  = b;
  c->text[FIG_MAIN]    = "CoDa-dendrogram";
  c->text[FIG_CAPTION] = mi_text("Partition: %s; axes (%s, %s)", how ? how : "", fig_num(-b->limit), fig_num(b->limit));
  c->text[FIG_XLAB]    = b->across ? along : "";
  c->text[FIG_YLAB]    = b->across ? "" : along;

  // The variances, from the root's end.
  int          n, m = 0;
  double      *tick = fig_pretty(0, b->W, 5, &n), *at = pl_doubles((size_t) n);
  const char **say = fig_format(tick, n);
  while (m < n && tick[m] <= b->W * (1 + 1e-9)) { at[m] = b->W - tick[m]; m++; }
  say = fig_format(tick, m);
  // (An axis begins at its lowest tick.)
  for (int i = 0; i < m / 2; i++) { double a = at[i]; const char *s = say[i]; at[i] = at[m - 1 - i]; at[m - 1 - i] = a; say[i] = say[m - 1 - i]; say[m - 1 - i] = s; }
  if (b->across ? k->a->x_axis : k->a->y_axis) fig_axis_at(c, b->across ? 1 : 2, at, say, m);
  fig_paint(c, 0, paint_balances, b);
  if (grouped) {
    for (int j = 0; j < b->K; j++) if (b->g[j].n > 1) label[j] = mi_text("%s (%s)", label[j], fig_num(b->g[j].total));
    pl_legend(c, pl_legend_arg(mi_node_get(k->args, "legend")), label, b->K, color, by);
    c->legend.dash  = dash;
    c->legend.shape = NULL;
    c->legend.width = 1;
  }
}


const pl_plot_t PLOTS_CODA[] = {
  { "ternary",  "ternary",    make_ternary,  NULL },
  { "balances", "dendrogram", make_balances, NULL },
  { NULL, NULL, NULL, NULL }
};
