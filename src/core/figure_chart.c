// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// A chart: a plot of one region, described before it is laid out (figure.h).
// Ported from mieco's own R code (plot_do(), R/plot.r; plot_axis(),
// R/plot_layout.r). Where base graphics put a text beside a point, the gaps of
// type = "b" and an axis's labels is from their drawn output
// (plans/core_plots.md); their source was not read.

#include "figure.h"
#include "call.h"

static double larger (double a, double b) { return a > b ? a : b; }

void fig_limits_none (double lim[2]) { lim[0] = INFINITY; lim[1] = -INFINITY; }

void fig_limits (double lim[2], const double *v, int n) {
  for (int k = 0; v && k < n; k++) if (mi_isfinite(v[k])) { lim[0] = fmin(lim[0], v[k]); lim[1] = fmax(lim[1], v[k]); }
}

void fig_chart_new (fig_chart_t *c) {
  memset(c, 0, sizeof(*c));
  c->asp     = NAN;
  c->las     = -1;
  c->xlim[1] = c->ylim[1] = 1;
}


//======================================================
// What it draws.
//======================================================
static void add_item (fig_chart_t *c, fig_item_t x) {
  if (c->n == c->cap) {
    c->cap = c->cap ? 2 * c->cap : 16;
    fig_item_t *more = (fig_item_t *) mi_alloc((size_t) c->cap, sizeof(fig_item_t));
    if (c->n) memcpy(more, c->item, (size_t) c->n * sizeof(fig_item_t));
    c->item = more;
  }
  c->item[c->n++] = x;
}

void fig_paint (fig_chart_t *c, int under, fig_paint_t paint, const void *ctx) {
  fig_item_t x = { NULL, paint, ctx, under };
  add_item(c, x);
}

void fig_add_mark (fig_chart_t *c, int under, mi_node *mark) {
  fig_item_t x = { mark, NULL, NULL, under };
  add_item(c, x);
}

void fig_add (fig_chart_t *c, int under, const char *type, const char *role, int clip, ...) {
  va_list ap;
  va_start(ap, clip);
  fig_item_t x = { fig_mark_node(type, role, FIG_DATA, clip, ap), NULL, NULL, under };
  va_end(ap);
  add_item(c, x);
}

static mi_node *dashed (const char *dash) { return dash && strcmp(dash, "solid") != 0 ? mi_string(dash) : NULL; }

void fig_line_of (fig_chart_t *c, const char *role, const double *x, const double *y, int n, const char *color, double width, const char *dash) {
  fig_add(c, 0, "lines", role, 1, "x", fig_vec(x, n), "y", fig_vec(y, n), "color", mi_string(color), "width", mi_dbl(width), "dash", dashed(dash), NULL);
}

void fig_steps_of (fig_chart_t *c, const char *role, const double *x, const double *y, int n, const char *color, double width, const char *dash) {
  if (n < 1) return;
  double *v = (double *) mi_alloc(4 * (size_t) n, sizeof(double)), *w = v + 2 * n;
  int     m = 0;
  for (int k = 0; k < n; k++) {
    if (k) { v[m] = x[k - 1]; w[m++] = y[k]; }
    v[m] = x[k];
    w[m++] = y[k];
  }
  fig_line_of(c, role, v, w, m, color, width, dash);
}

void fig_band (fig_chart_t *c, const char *role, const double *x, const double *lo, const double *hi, int n, const char *fill) {
  double *v = (double *) mi_alloc(4 * (size_t) n + 1, sizeof(double)), *w = v + 2 * n;
  for (int k = 0; k < n; k++) { v[k] = x[k]; v[2 * n - 1 - k] = x[k]; w[k] = lo[k]; w[2 * n - 1 - k] = hi[k]; }
  fig_add(c, 0, "polygon", role, 1, "x", fig_vec(v, 2 * n), "y", fig_vec(w, 2 * n), "fill", mi_string(fill), "width", mi_dbl(1), NULL);
}

void fig_dots (fig_chart_t *c, const char *role, const double *x, const double *y, int n, int shape, double size, const char *color, double width) {
  fig_add(c, 0, "points", role, 1, "x", fig_vec(x, n), "y", fig_vec(y, n), "shape", mi_int(shape), "size", mi_dbl(size), "color", mi_string(color),
          "width", mi_dbl(width), NULL);
}

void fig_segments_of (fig_chart_t *c, const char *role, const double *x0, const double *y0, const double *x1, const double *y1, int n, const char *color, double width) {
  fig_add(c, 0, "segments", role, 1, "x", fig_vec(x0, n), "y", fig_vec(y0, n), "x1", fig_vec(x1, n), "y1", fig_vec(y1, n),
          "color", mi_string(color), "width", mi_dbl(width), NULL);
}


//======================================================
// Lines across the region.
//======================================================
typedef struct { const char *role, *color, *dash; double a, b, width; int kind; } across_t;

static void paint_across (fig_t *f, const void *ctx) {
  const across_t *l = (const across_t *) ctx;
  const double   *u = f->usr;
  double x0 = u[0], x1 = u[1], y0, y1;
  if (l->kind == 0) { y0 = y1 = f->log[1] ? log10(l->a) : l->a; }
  else if (l->kind == 1) { x0 = x1 = f->log[0] ? log10(l->a) : l->a; y0 = u[2]; y1 = u[3]; }
  else { y0 = l->a + l->b * x0; y1 = l->a + l->b * x1; }
  if (!mi_isfinite(x0 + x1 + y0 + y1)) return;
  if (f->log[0]) { x0 = pow(10, x0); x1 = pow(10, x1); }
  if (f->log[1]) { y0 = pow(10, y0); y1 = pow(10, y1); }
  fig_mark(f, "segments", l->role, FIG_DATA, 1, "x", mi_dbl(x0), "y", mi_dbl(y0), "x1", mi_dbl(x1), "y1", mi_dbl(y1),
           "color", mi_string(l->color), "width", mi_dbl(l->width), "dash", dashed(l->dash), NULL);
}

static void across (fig_chart_t *c, int kind, const char *role, double a, double b, const char *color, double width, const char *dash) {
  if (!mi_isfinite(a) || !mi_isfinite(b)) return;
  across_t *l = (across_t *) mi_alloc(1, sizeof(across_t));
  across_t  v = { role, color, dash, a, b, width, kind };
  *l = v;
  fig_paint(c, 0, paint_across, l);
}
void fig_hline  (fig_chart_t *c, const char *role, double y, const char *color, double width, const char *dash) { across(c, 0, role, y, 0, color, width, dash); }
void fig_vline  (fig_chart_t *c, const char *role, double x, const char *color, double width, const char *dash) { across(c, 1, role, x, 0, color, width, dash); }
void fig_abline (fig_chart_t *c, const char *role, double a, double b, const char *color, double width, const char *dash) { across(c, 2, role, a, b, color, width, dash); }


//======================================================
// Lines that stop short of the points they join, by half
// a line of text; none between points closer than twice
// that.
//======================================================
typedef struct { const char *role, *color, *dash; const double *x, *y; int n; double width; } joined_t;

static void paint_joined (fig_t *f, const void *ctx) {
  const joined_t *l = (const joined_t *) ctx;
  double *v = (double *) mi_alloc(4 * (size_t) l->n + 1, sizeof(double)), gap = 0.5 * fig_line(f, 1);
  int     n = l->n, m = 0;
  for (int k = 1; k < n; k++) {
    double x0 = fig_x(f, l->x[k - 1]), y0 = fig_y(f, l->y[k - 1]), x1 = fig_x(f, l->x[k]), y1 = fig_y(f, l->y[k]);
    double len = sqrt((x1 - x0) * (x1 - x0) + (y1 - y0) * (y1 - y0)), s = gap / len;
    if (!mi_isfinite(len) || !(len > 2 * gap)) continue;
    v[m]           = fig_ux(f, x0 + s * (x1 - x0));
    v[n + m]       = fig_uy(f, y0 + s * (y1 - y0));
    v[2 * n + m]   = fig_ux(f, x1 - s * (x1 - x0));
    v[3 * n + m++] = fig_uy(f, y1 - s * (y1 - y0));
  }
  if (m) fig_mark(f, "segments", l->role, FIG_DATA, 1, "x", fig_vec(v, m), "y", fig_vec(v + n, m), "x1", fig_vec(v + 2 * n, m), "y1", fig_vec(v + 3 * n, m),
                  "color", mi_string(l->color), "width", mi_dbl(l->width), "dash", dashed(l->dash), NULL);
}

static double *kept (const double *x, int n) {
  double *v = (double *) mi_alloc((size_t) n + 1, sizeof(double));
  if (n > 0) memcpy(v, x, (size_t) n * sizeof(double));
  return v;
}

void fig_joined (fig_chart_t *c, int under, const char *role, const double *x, const double *y, int n, const char *color, double width, const char *dash) {
  joined_t *l = (joined_t *) mi_alloc(1, sizeof(joined_t));
  joined_t  v = { role, color, dash, kept(x, n), kept(y, n), n, width };
  *l = v;
  fig_paint(c, under, paint_joined, l);
}


//======================================================
// Text beside points: half a line of text off, below by
// five sixths of its height and level by a third.
//======================================================
typedef struct { const char *role; const double *x, *y; const char *const *label, *const *color; int n, pos, font, clip, halo; double size; } beside_t;

static void paint_beside (fig_t *f, const void *ctx);
void fig_beside_now (fig_t *f, const char *role, const double *x, const double *y, const char *const *label, int n, int pos, double size, int font,
                     const char *const *color, int halo) {
  beside_t v = { role, x, y, label, color, n, pos, font, 0, halo, size };
  if (n > 0) paint_beside(f, &v);
}

static void paint_beside (fig_t *f, const void *ctx) {
  static const double H[] = { 0.5, 1, 0.5, 0 }, V[] = { 1 - (0.5 - 1.0 / 3), 1.0 / 3, 0, 1.0 / 3 };
  const beside_t *l = (const beside_t *) ctx;
  double *v = (double *) mi_alloc(2 * (size_t) l->n + 1, sizeof(double)), off = 0.5 * fig_line(f, 1);
  double  halo[2] = { fig_width(f, "x", l->size, 1) * 0.15, f->d->cap * f->cex * l->size * 0.15 };
  int     p = l->pos - 1, n = l->n;
  for (int k = 0; k < n; k++) {
    v[k]     = p == 1 || p == 3 ? fig_ux(f, fig_x(f, l->x[k]) + (p == 3 ? off : -off)) : l->x[k];
    v[n + k] = p == 0 || p == 2 ? fig_uy(f, fig_y(f, l->y[k]) + (p == 2 ? off : -off)) : l->y[k];
  }
  fig_mark(f, "text", l->role, FIG_DATA, l->clip, "x", fig_vec(v, n), "y", fig_vec(v + n, n), "label", mi_strings(l->label, n), "size", mi_dbl(l->size),
           "font", mi_int(l->font), "color", fig_strs(l->color, n), "h", mi_dbl(H[p]), "v", mi_dbl(V[p]), "angle", mi_dbl(0),
           "halo", l->halo ? mi_string(f->d->bg ? f->d->bg : "#FFFFFF") : NULL, "halo_width", l->halo ? fig_vec(halo, 2) : NULL, NULL);
}

void fig_beside (fig_chart_t *c, const char *role, const double *x, const double *y, const char *const *label, int n, int pos, double size, int font,
                 const char *const *color, int clip) {
  if (n < 1) return;
  beside_t *l = (beside_t *) mi_alloc(1, sizeof(beside_t));
  beside_t  v = { role, kept(x, n), kept(y, n), label, color, n, pos, font, clip, 0, size };
  *l = v;
  fig_paint(c, 0, paint_beside, l);
}

void fig_beside_halo (fig_chart_t *c, const char *role, const double *x, const double *y, const char *const *label, int n, int pos, double size, const char *color) {
  if (n < 1) return;
  beside_t    *l = (beside_t *) mi_alloc(1, sizeof(beside_t));
  const char **s = (const char **) mi_alloc((size_t) n, sizeof(char *));
  for (int k = 0; k < n; k++) s[k] = color;
  beside_t     v = { role, kept(x, n), kept(y, n), label, s, n, pos, 1, 0, 1, size };
  *l = v;
  fig_paint(c, 0, paint_beside, l);
}


//======================================================
// Axes of given ticks.
//======================================================
typedef struct { int side, n, las, tick, names; const double *at; const char *const *label; double size, line; } ticks_t;

// axis(3, tick = FALSE, line = ): labels above, those that would touch left out.
static void paint_above (fig_t *f, const ticks_t *t, double *at, const char **s, int m) {
  double r[4], lu = fig_lu(f), least = fig_width(f, "m", t->size, 1), last = -INFINITY;
  int    n = 0;
  fig_region(f, r);
  // (From left to right, whichever way they are given.)
  int back = m > 1 && fig_x(f, at[0]) > fig_x(f, at[m - 1]);
  for (int j = 0; j < m; j++) {
    int    k = back ? m - 1 - j : j;
    double x = fig_x(f, at[k]), w = fig_width(f, s[k], t->size, 1);
    if (x - w / 2 < last + least) { s[k] = NULL; continue; }
    last = x + w / 2;
  }
  for (int k = 0; k < m; k++) if (s[k]) { at[n] = fig_x(f, at[k]); s[n++] = s[k]; }
  fig_mark(f, "text", "x-axis", FIG_INCHES, 0, "x", fig_vec(at, n), "y", mi_dbl(r[3] + (f->d->mgp[1] + t->line + 0.2) * lu), "label", mi_strings(s, n), "size", mi_dbl(t->size),
           "font", mi_int(1), "color", mi_string(f->d->axis.color), "h", mi_dbl(0.5), "v", mi_dbl(0), "angle", mi_dbl(0), NULL);
}

static void paint_axis (fig_t *f, const void *ctx) {
  const ticks_t *t  = (const ticks_t *) ctx;
  const fig_args_t *a = f->args;
  int          n = t->n, m = 0, low = t->side != 2;
  double       lu = fig_lu(f), r[4], *at = (double *) mi_alloc(3 * (size_t) n + 1, sizeof(double)), *slot = at + n, *in = slot + n;
  const char **s  = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
  if (t->label ? 0 : !(low ? a->x_axis : a->y_axis)) return;
  if (f->x_item && t->side == 1 && f->facet && !f->facet->plain && !f->facet->x_ticks) return;
  // (Those in the window, but for rounding.)
  const double *u = f->usr + (low ? 0 : 2);
  double lo = fmin(u[0], u[1]), hi = fmax(u[0], u[1]), more = 1e-7 * (hi - lo);
  for (int k = 0; k < n; k++) {
    double v = f->log[!low] ? log10(t->at[k]) : t->at[k];
    if (v >= lo - more && v <= hi + more) { at[m] = t->at[k]; s[m++] = t->label ? t->label[k] : NULL; }
  }
  if (!t->label) { const char **w = fig_format(t->at, n); int j = 0; for (int k = 0; k < n; k++) if (j < m && t->at[k] == at[j]) s[j++] = w[k]; }
  fig_frame_t fr;
  memset(&fr, 0, sizeof(fr));
  fr.axis = f->d->axis;   // (axis() has the device's settings, whatever the plot was given.)
  fr.las  = t->las >= 0 ? t->las : f->d->las;
  if (f->x_item && t->side == 1) { fr.axis = a->axis; fr.las = a->las; }   // (But for boxplot()'s, which is of the plot itself.)
  if (t->names == 2) {
    fr.no_line    = 1;
    fr.axis.font  = a->axis.font;
    fr.axis.color = a->axis.color;
    fr.las        = a->las;
    if (t->size > 0) fr.axis.size = t->size;
  }
  int all = t->names == 1 || (t->names == 2 && fig_ticks_apart(f, &fr, t->side, at, s, m, (const char **) mi_alloc((size_t) m + 1, sizeof(char *))) > 0);
  fig_region(f, r);
  if (t->side == 3) { paint_above(f, t, at, s, m); return; }
  if (!all) { fig_ticks_draw(f, &fr, t->side, at, s, m); return; }

  // plot_axis()
  if (t->tick) fig_ticks_draw(f, &fr, t->side, at, NULL, m);
  double    size = t->size > 0 ? t->size : fr.axis.size, off = larger(f->d->mgp[1], 0.5) * lu * (t->tick ? 1 : 0.7);
  double    lim[2] = { u[0], u[1] }, least = INFINITY;
  fig_fit_t fit;
  for (int k = 0; k < m; k++) in[k] = low ? fig_x(f, at[k]) : fig_y(f, at[k]);
  fig_slots(at, m, lim, low ? r[1] - r[0] : r[3] - r[2], slot);
  for (int k = 0; k < m; k++) least = fmin(least, slot[k]);
  if (low && fr.las < 2) fig_fit_labels(f, s, slot, m, size, 1, larger(f->mai[0] - off - 0.05, fig_line(f, size)), &fit);
  else {
    memset(&fit, 0, sizeof(fit));
    fit.labels = s;
    fit.angle  = low ? 90 : 0;
    fit.size   = low ? larger(0.3, fmin(size, size * least / (0.9 * fig_line(f, size)))) : larger(0.3, fmin(size, mi_isfinite(least) ? size * least / (1.05 * fig_line(f, size)) : size));
  }
  double edge = low ? r[2] - off : r[0] - off;
  fig_mark(f, "text", low ? "x-axis" : "y-axis", FIG_INCHES, 0, "x", low ? fig_vec(in, m) : mi_dbl(edge), "y", low ? mi_dbl(edge) : fig_vec(in, m),
           "label", mi_strings(fit.labels, m), "size", mi_dbl(fit.size), "font", mi_int(1), "color", mi_string(f->d->axis.color),
           "h", mi_dbl(low && !fit.angle ? 0.5 : 1), "v", mi_dbl(!low || fit.angle == 90 ? 0.5 : 1), "angle", mi_dbl(fit.angle), NULL);
}

static void axis_item (fig_chart_t *c, int side, const double *at, const char *const *labels, int n, double size, int las, int tick, int names) {
  if (n < 1) return;
  ticks_t *t = (ticks_t *) mi_alloc(1, sizeof(ticks_t));
  ticks_t  v = { side, n, las, tick, names, kept(at, n), labels, size, 0 };
  *t = v;
  fig_paint(c, 0, paint_axis, t);
}
void fig_axis_at (fig_chart_t *c, int side, const double *at, const char *const *labels, int n) { axis_item(c, side, at, labels, n, 0, -1, 1, 0); }
void fig_axis_names (fig_chart_t *c, int side, const double *at, const char *const *labels, int n, double size, int las, int tick) {
  axis_item(c, side, at, labels, n, size, las, tick, 1);
}

void fig_axis_labels (fig_chart_t *c, int side, const double *at, const char *const *labels, int n, double size, int las) {
  axis_item(c, side, at, labels, n, size, las, 0, 2);
}

void fig_axis_above (fig_chart_t *c, const double *at, const char *const *labels, int n, double size, double line) {
  if (n < 1) return;
  ticks_t *t = (ticks_t *) mi_alloc(1, sizeof(ticks_t));
  ticks_t  v = { 3, n, -1, 0, 0, kept(at, n), labels, size, line };
  *t = v;
  fig_paint(c, 0, paint_axis, t);
}


//======================================================
// The user's styles.
//======================================================
mi_node *fig_colors (const mi_node *col, const char *arg) {
  if (!col || !col->n || col->type != MI_T_STRING) return NULL;
  const char **s = (const char **) mi_alloc(col->n, sizeof(char *));
  for (size_t k = 0; k < col->n; k++) {
    s[k] = fig_color(col->v.s[k]);
    if (col->v.s[k] && !s[k]) mi_input_error(arg, NULL, "`%s` must be colours: \"%s\" is none.", arg, col->v.s[k]);
  }
  return fig_strs(s, (int) col->n);
}

mi_node *fig_shapes (const mi_node *pch) {
  if (!pch || !pch->n) return NULL;
  int *v = (int *) mi_alloc(pch->n, sizeof(int));
  for (size_t k = 0; k < pch->n; k++) {
    double d = pch->type == MI_T_STRING ? (pch->v.s[k] && *pch->v.s[k] ? fig_code(pch->v.s[k]) : NAN) : mi_doubles(pch) ? mi_doubles(pch)[k] : NAN;
    v[k] = d > -1 && d < 0x110000 ? (int) d : MI_NA_INT;
  }
  return fig_ints(v, (int) pch->n);
}

const char *fig_user_color (const fig_args_t *a, const char *dflt) {
  const mi_node *c = fig_colors(a->col, "col");
  return c ? c->v.s[0] : dflt;
}

double fig_user_number (const mi_node *x, double dflt) {
  const double *v = x && x->n && mi_is_numeric(x) ? mi_doubles(x) : NULL;
  return v && !mi_isnan(v[0]) ? v[0] : dflt;
}

const char *fig_dash (const mi_node *lty, const char *dflt) {
  static const char *const NAMES[] = { NULL, "solid", "dashed", "dotted", "dotdash", "longdash", "twodash" };
  if (!lty || !lty->n) return dflt;
  if (lty->type == MI_T_STRING) {
    for (int k = 1; k < 7; k++) if (lty->v.s[0] && strcmp(lty->v.s[0], NAMES[k]) == 0) return NAMES[k];
    return lty->v.s[0] && strcmp(lty->v.s[0], "blank") == 0 ? NULL : dflt;
  }
  double v = mi_is_numeric(lty) ? mi_doubles(lty)[0] : NAN;
  return v >= 0 ? NAMES[v < 1 ? 0 : ((int) v - 1) % 6 + 1] : dflt;
}

static mi_node *numbers (const mi_node *x) { return x && x->n && mi_is_numeric(x) ? fig_dbls(mi_doubles(x), (int) x->n) : NULL; }

void fig_points (fig_chart_t *c, const fig_args_t *a, const double *x, const double *y, int n, fig_style_t s) {
  mi_node *shape = fig_shapes(a->pch), *size = numbers(a->cex), *color = fig_colors(a->col, "col"), *fill = fig_colors(a->bg, "bg"), *width = numbers(a->lwd);
  if (!shape) shape = (mi_node *) s.shape;
  if (!size)  size  = (mi_node *) s.size;
  if (!color) color = (mi_node *) s.color;
  if (!fill)  fill  = (mi_node *) s.fill;
  if (!width) width = (mi_node *) s.width;
  fig_add(c, 1, "points", "samples", 1, "x", fig_vec(x, n), "y", fig_vec(y, n), "shape", shape ? shape : mi_int(1), "size", size ? size : mi_dbl(1),
          "color", color ? color : mi_string(a->plain), "fill", fill, "width", width ? width : mi_dbl(1), NULL);
}


//======================================================
// Laying it out.
//======================================================
void fig_chart_draw (fig_t *f, const fig_chart_t *c, const fig_args_t *user) {

  fig_args_t   a = *user;
  const char  *text[FIG_N_TEXTS];
  double       xlim[2], ylim[2];
  fig_frame_t  fr;
  fig_legend_t legend;
  int          has_legend = 0, framed = c->framed || (f->facet && !(c->margins && f->facet->plain));
  double       own_mai[4];

  for (int k = 0; k < FIG_N_TEXTS; k++) text[k] = a.has[k] ? a.text[k] : c->text[k];
  if (!a.has_las && c->las >= 0) a.las = c->las;
  if (c->margins) for (int k = FIG_MAIN; k <= FIG_CAPTION; k++) { a.has[k] = 0; text[k] = NULL; }   // (An item draws them.)
  if (c->no_axes) a.x_axis = a.y_axis = a.frame = 0;
  if (c->no_frame) a.frame = 0;
  f->args   = &a;
  f->whole  = c->whole;
  f->log[0] = c->log[0];
  f->log[1] = c->log[1];
  if (a.log) for (int k = 0; k < 2; k++) f->log[k] = strchr(a.log, "xy"[k]) != NULL;
  for (int k = 0; k < 2; k++) if (c->exact[k]) f->pad[k] = 0;
  memcpy(xlim, a.has_xlim ? a.xlim : c->xlim, sizeof(xlim));
  memcpy(ylim, a.has_ylim ? a.ylim : c->ylim, sizeof(ylim));
  if (!mi_isfinite(xlim[0]) || !mi_isfinite(xlim[1]) || !mi_isfinite(ylim[0]) || !mi_isfinite(ylim[1])) mi_input_error("x", NULL, "`x` has no values to draw.");
  if (f->seen) {
    if (c->shows_p) f->seen->seen_p = 1;
    f->seen->seen_about = c->about;
    f->seen->seen_note  = c->note;
    f->seen->seen_after = c->after;
    f->seen->seen_names = c->own_names;
    f->seen->exact      = c->exact[1];
  }

  if (c->has_legend && c->legend.n) {
    legend     = c->legend;
    has_legend = fig_legend_layout(f, c->legend_right, c->legend.labels, c->legend.n, c->legend.title, c->legend.size > 0 ? c->legend.size : 0.8, c->legend.dash != NULL, &legend);
    fig_legend_keys(&legend, &c->legend);
    if (f->seen && !f->seen->plain) { f->seen->has_legend = has_legend; f->seen->legend = legend; has_legend = 0; }
  }

  fig_cats_t cats[2];
  const fig_cats_t *cat[2] = { c->xcat, c->ycat };
  if (c->cats) for (int k = 0; k < 2; k++) {
    memset(&cats[k], 0, sizeof(cats[k]));
    c->cats(c->cats_ctx, k, k ? ylim : xlim, &cats[k]);
    if (cats[k].n) cat[k] = &cats[k];
  }
  if (c->narrow && cat[0] && c->narrow * fig_line(f, 0.4) > f->w) {
    cats[0] = *cat[0];
    const char **none = (const char **) mi_alloc((size_t) cats[0].n + 1, sizeof(char *));
    for (int k = 0; k < cats[0].n; k++) none[k] = "";
    cats[0].labels = none;
    cat[0] = &cats[0];
  }
  // (Of the user's: the charts' own are of what is above 0.)
  for (int k = 0; a.log && k < 2; k++) if (f->log[k]) {
    const double *lim = k ? ylim : xlim;
    if (cat[k] || c->no_ticks[k]) mi_input_error("log", NULL, "`log`: the %s axis has names, not numbers.", k ? "y" : "x");
    if (lim[0] <= 0 || lim[1] <= 0)
      mi_input_error("log", NULL, "`log`: the %s axis reaches 0 or below, which a logarithmic axis doesn't have. (`%slim` can begin it above 0.)", k ? "y" : "x", k ? "y" : "x");
  }
  if (c->sub && !a.has[FIG_SUB]) text[FIG_SUB] = c->sub(f, &a, c->sub_ctx);

  // (An axis whose ticks an item draws has none of its own.)
  fig_args_t   b = a;
  if (c->no_ticks[0] == 1) b.x_axis = 0;
  if (c->no_ticks[1]) b.y_axis = 0;
  if (framed) {
    double right = has_legend && legend.right ? legend.w : 0, bottom = has_legend && !legend.right ? legend.h : 0;
    right += c->right_room;
    if (c->foot) bottom += c->foot(f, &a, c->own_ctx);
    fig_frame(f, &b, text, xlim, ylim, cat[0], cat[1], right, bottom, &fr);
  }
  else {
    if (c->margins) { memcpy(own_mai, f->d->mai, sizeof(own_mai)); c->margins(f, &a, c->own_ctx, own_mai); f->given = own_mai; }
    if (c->sides) { memcpy(own_mai, f->d->mai, sizeof(own_mai)); c->sides(f, c->sides_ctx, own_mai); f->given = own_mai; }
    double right = c->n_right ? fig_widest(f, c->right, c->n_right, c->right_size, c->right_font) + (c->right_more > 0 ? c->right_more : 0.2) + (c->right_lines ? fig_line(f, 1) : 0) : 0;
    double left  = c->n_left ? larger(c->left, (fig_widest(f, c->left_names, c->n_left, c->left_size, 1) + c->left_more) / fig_lu(f)) : c->left;
    fig_plain(f, &b, text, left, right, has_legend ? &legend : NULL, &fr);
    f->given = NULL;
  }
  fr.centered = c->centered;
  fr.x_item   = c->no_ticks[0] == 2;
  f->x_item   = fr.x_item;
  if (c->room) {
    double lim[2] = { ylim[0], ylim[1] }, inches = c->room(f, &fr, &a, c->room_ctx, lim);
    if (!a.has_ylim) memcpy(ylim, lim, sizeof(ylim));
    if (f->seen) { f->seen->above = inches; f->seen->top = c->top; }
  }
  fig_window(f, xlim, ylim, a.has_asp ? a.asp : c->asp);

  for (int pass = 0; pass < 2; pass++) {
    for (int k = 0; k < c->n; k++) {
      const fig_item_t *i = &c->item[k];
      if (i->under == pass || (i->under && !a.draw_points)) continue;
      if (i->mark) fig_mark_add(f, i->mark);
      else i->paint(f, i->ctx);
    }
    if (pass) break;
    fig_axes(f, &b, &fr);
    fig_annotate(f, &fr);
    if (has_legend) fig_legend_draw(f, &legend);
  }
  f->args = NULL;
}

mi_node *fig_chart_figure (const fig_chart_t *c, const fig_args_t *a, fig_dev_t *d) {
  fig_t f;
  if (c->over) {
    if (!d->has_plot) mi_input_error("add", NULL, "`add = TRUE` draws over a plot, and there is none.");
    fig_args_t b = *a;
    fig_open(d, 2);
    fig_new(&f, d, d->width, d->height, d->cex);
    memcpy(f.mai, d->mai, sizeof(f.mai));
    memcpy(f.usr, d->usr, sizeof(f.usr));
    for (int k = 0; k < 2; k++) { f.xlim[k] = f.usr[k]; f.ylim[k] = f.usr[2 + k]; }
    f.args = &b;
    for (int k = 0; k < c->n; k++) { if (c->item[k].mark) fig_mark_add(&f, c->item[k].mark); else c->item[k].paint(&f, c->item[k].ctx); }
    double   page[4] = { 0, 0, d->width, d->height };
    mi_node *over    = fig_panel(&f, "", page), *out = fig_figure(d, NULL, &over, 1, NULL), *more = mi_node_new(mi_result_pool(), MI_T_LIST, out->n + 1);
    const mi_node *names = mi_node_attr(out, "names");
    for (size_t k = 0; k < out->n; k++) mi_node_set(mi_result_pool(), more, k, names->v.s[k], out->v.list[k]);
    mi_node_set(mi_result_pool(), more, out->n, "over", mi_flag(1));
    mi_set(more, "class", mi_string("mieco_figure"));
    return more;
  }
  fig_open(d, 0);
  return fig_chart_page(c, a, d);
}

mi_node *fig_chart_page (const fig_chart_t *c, const fig_args_t *a, fig_dev_t *d) {
  fig_t f;
  fig_new(&f, d, d->width, d->height, d->cex);
  fig_chart_draw(&f, c, a);
  double   cell[4] = { 0, 0, d->width, d->height };
  mi_node *panel   = fig_panel(&f, "", cell);
  return fig_figure(d, f.title, &panel, 1, NULL);
}


//======================================================
// A page of several.
//======================================================
void fig_grid_shape (int n, int *nr, int *nc) {
  if (n <= 12) *nc = n <= 3 ? 1 : n <= 6 ? 2 : 3;
  else {
    int r = (int) ceil(sqrt(n));
    *nc = (n + r - 1) / r;
  }
  *nr = (n + *nc - 1) / *nc;
}

// (Type is 0.83 as large in 2 by 2 cells, and 0.66 in 3 or more rows or columns.)
void fig_grid (fig_grid_t *g, const fig_dev_t *d, int nr, int nc, const double oma[4], const double *mar) {
  double was = d->line * d->cex * d->mex, lu;
  memset(g, 0, sizeof(*g));
  g->d     = *d;
  g->d.cex = nr > 2 || nc > 2 ? 0.66 : nr == 2 && nc == 2 ? 0.83 : 1;
  g->nr    = nr;
  g->nc    = nc;
  lu       = d->line * g->d.cex * d->mex;
  for (int k = 0; k < 4; k++) { g->omi[k] = oma[k] * lu; g->d.mai[k] = mar ? mar[k] * lu : d->mai[k] / was * lu; }
  fig_new(&g->page, &g->d, d->width, d->height, 1);
}

void fig_grid_cell (fig_grid_t *g, int k, fig_t *f, double cell[4]) {
  g->w = (g->d.width  - g->omi[1] - g->omi[3]) / g->nc;
  g->h = (g->d.height - g->omi[0] - g->omi[2]) / g->nr;
  int r = k / g->nc, c = k % g->nc;
  cell[0] = g->omi[1] + c * g->w;
  cell[1] = g->omi[0] + (g->nr - 1 - r) * g->h;
  cell[2] = cell[0] + g->w;
  cell[3] = cell[1] + g->h;
  fig_new(f, &g->d, g->w, g->h, g->d.cex);
}

void fig_grid_text (fig_grid_t *g, int side, double line, double at, double h, const char *s, fig_type_t t) {
  double       lu = g->d.line * g->d.cex * g->d.mex, x = g->omi[1] + at * (g->d.width - g->omi[1] - g->omi[3]);
  fig_anchor_t a  = { h, 0, 0 };
  if (!fig_has_text(s)) return;
  fig_text(&g->page, side == 3 ? "title" : "caption", x, side == 3 ? g->d.height - g->omi[2] + (line + 0.2) * lu : g->omi[0] - (line + 0.8) * lu, s, t, a);
}
