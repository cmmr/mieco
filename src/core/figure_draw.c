// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// A figure's display list drawn (figure.h; plans/core_plots.md has the node),
// by a pen that writes SVG (figure_svg.c), PDF or PNG (figure_file.h): where each mark
// lies is worked out here, once for all of them. Where a symbol's lines and a
// text's baseline lie is as R draws them, from its drawn output.

#include "figure.h"

typedef struct {
  const fig_pen_t *pen;
  void     *ctx;
  double    points;          // Type of size 1.
  double    w, h;            // The page, in inches.
  double    x0, y0;          // The cell's lower left corner,
  double    rx, ry, rw, rh;  // the plot region, in the page,
  double    usr[4], scale;   // its window (of a logarithmic axis, log10 of it), and
  int       log[2];          // the size of its type.
  int       in_panel;
  // The path that is made.
  char     *op;
  double   *at;
  size_t    n_op, n_at, cap;
} draw_t;


//======================================================
// A mark's fields: one for all, or one each.
//======================================================
static double field (const mi_node *m, const char *name, size_t k, double dflt) {
  const mi_node *x = mi_node_get(m, name);
  if (!x || !x->n) return dflt;
  k %= x->n;
  double v = x->type == MI_T_DOUBLE ? x->v.d[k] : x->type != MI_T_INTEGER && x->type != MI_T_LOGICAL ? NAN : x->v.i[k] == MI_NA_INT ? NAN : x->v.i[k];
  return v;
}
static const char *word (const mi_node *m, const char *name, size_t k) {
  const mi_node *x = mi_node_get(m, name);
  return x && x->type == MI_T_STRING && x->n ? x->v.s[k % x->n] : NULL;
}
static size_t count (const mi_node *m, const char *name) {
  const mi_node *x = mi_node_get(m, name);
  return x ? x->n : 0;
}

// How many items the mark has: its longest place.
static size_t items (const mi_node *m) {
  static const char *const PLACES[] = { "x", "y", "x1", "y1" };
  size_t n = 0;
  for (int k = 0; k < 4; k++) if (count(m, PLACES[k]) > n) n = count(m, PLACES[k]);
  return n;
}

// A place of the mark's, in points from the page's upper left corner.
static int in_data (const mi_node *m) { const char *u = word(m, "units", 0); return u && strcmp(u, "data") == 0; }
static double at_x (const draw_t *s, int data, double x) {
  if (data && s->log[0]) x = log10(x);
  return 72 * (data ? s->rx + (x - s->usr[0]) / (s->usr[1] - s->usr[0]) * s->rw : s->x0 + x);
}
static double at_y (const draw_t *s, int data, double y) {
  if (data && s->log[1]) y = log10(y);
  return 72 * (s->h - (data ? s->ry + (y - s->usr[2]) / (s->usr[3] - s->usr[2]) * s->rh : s->y0 + y));
}

// A line of a mark, and what is filled.
static fig_ink_t ink_of (const mi_node *m, size_t k, const char *fill, const char *color) {
  static const char *const DASH[][2] = { { "dashed", "44" }, { "dotted", "13" }, { "dotdash", "1343" }, { "longdash", "73" }, { "twodash", "2262" } };
  double    w   = field(m, "width", k, 1);
  fig_ink_t ink = { fill, w > 0 ? color : NULL, 0.75 * w, { 0, 0, 0, 0 }, 0, word(m, "cap", 0) != NULL, 0 };
  if (!ink.stroke) return ink;
  const char *dash = word(m, "dash", k);
  for (int j = 0; dash && j < 5; j++) if (strcmp(dash, DASH[j][0]) == 0) dash = DASH[j][1];
  if (dash && dash[0] >= '1' && dash[0] <= '9') {
    // (Round ends add a line's width to a dash.)
    double u = 0.75 * (w > 1 ? w : 1), e = ink.butt ? 0 : 1;
    for (int j = 0; dash[j] && j < 4; j++) ink.dash[ink.n_dash++] = u * (dash[j] - '0' + (j % 2 ? e : -e)) + (j % 2 ? 0 : 0.01);
  }
  return ink;
}

// The path: begun by the first step after it was drawn.
static void step (draw_t *s, char op, double x, double y) {
  if (s->n_op + 2 > s->cap) {
    size_t  cap = s->cap ? 2 * s->cap : 64;
    char   *o = (char *) mi_alloc(cap, 1);
    double *a = (double *) mi_alloc(4 * cap, sizeof(double));
    if (s->n_op) { memcpy(o, s->op, s->n_op); memcpy(a, s->at, s->n_at * sizeof(double)); }
    s->op  = o;
    s->at  = a;
    s->cap = cap;
  }
  s->op[s->n_op++] = op;
  if (op != 'Z') { s->at[s->n_at++] = x; s->at[s->n_at++] = y; }
}
static void circle (draw_t *s, double x, double y, double r) {
  step(s, 'O', x, y);
  s->at[s->n_at++] = r;
  s->at[s->n_at++] = 0;
}
static void ink_path (draw_t *s, const fig_ink_t *ink) {
  fig_path_t p = { s->op, s->at };
  if (s->n_op) { s->op[s->n_op] = 0; s->pen->path(s->ctx, &p, ink); }
  s->n_op = s->n_at = 0;
}


//======================================================
// Symbols: 0 to 25, as R's `pch` has them. Each is made of
// parts, in units of the radius of its circle.
//======================================================
static const char *const SHAPES[26] = {
  "s", "c", "u", "P", "x", "D", "v", "sx", "xP", "PD", "cp", "nm", "ps", "cx", "ts",   // Outlines
  "s", "c", "u", "d",                                                                 // Filled
  "c", "o",                                                                           // Filled, with a line round
  "c", "q", "e", "u", "v"                                                             // With a fill of their own
};

static void symbol_path (draw_t *s, const char *parts, double x, double y, double r) {
  static const struct { char part; const char *move; double at[4][2]; } PARTS[] = {
    { 's', "MLLLZ", { { -1, -1 }, { 1, -1 }, { 1, 1 }, { -1, 1 } } },
    { 'q', "MLLLZ", { { -0.8862, -0.8862 }, { 0.8862, -0.8862 }, { 0.8862, 0.8862 }, { -0.8862, 0.8862 } } },
    { 'd', "MLLLZ", { { -1, 0 }, { 0, 1 }, { 1, 0 }, { 0, -1 } } },
    { 'D', "MLLLZ", { { -1.4142, 0 }, { 0, 1.4142 }, { 1.4142, 0 }, { 0, -1.4142 } } },
    { 'e', "MLLLZ", { { -1.2533, 0 }, { 0, 1.2533 }, { 1.2533, 0 }, { 0, -1.2533 } } },
    { 'u', "MLLZ",  { { 0, 1.5551 }, { 1.3468, -0.7776 }, { -1.3468, -0.7776 } } },
    { 'v', "MLLZ",  { { 0, -1.5551 }, { 1.3468, 0.7776 }, { -1.3468, 0.7776 } } },
    { 'n', "MLLZ",  { { 0, -1.5551 }, { 1.3468, 1.1664 }, { -1.3468, 1.1664 } } },
    { 'm', "MLLZ",  { { 0, 1.5551 }, { 1.3468, -1.1664 }, { -1.3468, -1.1664 } } },
    { 't', "MLLZ",  { { 0, 1 }, { 1, -1 }, { -1, -1 } } },
    { 'x', "MLML",  { { -1, -1 }, { 1, 1 }, { -1, 1 }, { 1, -1 } } },
    { 'p', "MLML",  { { -1, 0 }, { 1, 0 }, { 0, -1 }, { 0, 1 } } },
    { 'P', "MLML",  { { -1.4142, 0 }, { 1.4142, 0 }, { 0, -1.4142 }, { 0, 1.4142 } } },
  };
  for (; *parts; parts++) {
    if (*parts == 'c' || *parts == 'o') {
      circle(s, x, y, *parts == 'o' ? r * 2 / 3 : r);
      continue;
    }
    for (size_t k = 0; k < sizeof(PARTS) / sizeof(PARTS[0]); k++) if (PARTS[k].part == *parts)
      for (int j = 0; PARTS[k].move[j]; j++) {
        int z = PARTS[k].move[j] == 'Z';
        step(s, PARTS[k].move[j], z ? 0 : x + r * PARTS[k].at[j][0], z ? 0 : y - r * PARTS[k].at[j][1]);
      }
  }
}

static const char *utf8_of (int c) {
  char b[5] = { 0 };
  if (c < 0x80) b[0] = (char) c;
  else if (c < 0x800)   { b[0] = (char) (0xC0 | c >> 6);  b[1] = (char) (0x80 | (c & 0x3F)); }
  else if (c < 0x10000) { b[0] = (char) (0xE0 | c >> 12); b[1] = (char) (0x80 | (c >> 6 & 0x3F)); b[2] = (char) (0x80 | (c & 0x3F)); }
  else { b[0] = (char) (0xF0 | c >> 18); b[1] = (char) (0x80 | (c >> 12 & 0x3F)); b[2] = (char) (0x80 | (c >> 6 & 0x3F)); b[3] = (char) (0x80 | (c & 0x3F)); }
  return mi_text("%s", b);
}

static void draw_points (draw_t *s, const mi_node *m) {
  int data = in_data(m);
  for (size_t k = 0, n = items(m); k < n; k++) {
    double x = at_x(s, data, field(m, "x", k, NAN)), y = at_y(s, data, field(m, "y", k, NAN));
    double shape = field(m, "shape", k, 1), size = field(m, "size", k, 1) * s->scale * s->points;
    const char *color = word(m, "color", k);
    if (!mi_isfinite(x) || !mi_isfinite(y) || !mi_isfinite(shape) || !mi_isfinite(size) || shape < 0) continue;
    int p = (int) shape;
    if (p >= 32) {
      fig_string_t t = { utf8_of(p), 1, 0, 1, 0, 0, 0, x, y + 0.344 * size, 0, size, 0.5, color, 0, 0 };
      if (color) s->pen->text(s->ctx, &t);
      continue;
    }
    if (p > 25) continue;
    symbol_path(s, SHAPES[p], x, y, 0.225 * size);
    fig_ink_t ink = ink_of(m, k, p < 15 ? NULL : p < 21 ? color : word(m, "fill", k), p >= 15 && p <= 18 ? NULL : color);
    ink_path(s, &ink);
  }
}


//======================================================
// Lines and shapes.
//======================================================
static void draw_path (draw_t *s, const mi_node *m, int closed) {
  int    data = in_data(m), pen = 0;
  size_t n = count(m, "x");
  for (size_t k = 0; k <= n; k++) {
    double x = k < n ? at_x(s, data, field(m, "x", k, NAN)) : NAN, y = k < n ? at_y(s, data, field(m, "y", k, NAN)) : NAN;
    if (!mi_isfinite(x) || !mi_isfinite(y)) { if (pen && closed) step(s, 'Z', 0, 0); pen = 0; continue; }
    step(s, pen ? 'L' : 'M', x, y);
    pen = 1;
  }
  fig_ink_t ink = ink_of(m, 0, closed ? word(m, "fill", 0) : NULL, word(m, "color", 0));
  ink_path(s, &ink);
}

static void draw_rects (draw_t *s, const mi_node *m) {
  int data = in_data(m);
  for (size_t k = 0, n = items(m); k < n; k++) {
    double x0 = at_x(s, data, field(m, "x", k, NAN)), x1 = at_x(s, data, field(m, "x1", k, NAN));
    double y0 = at_y(s, data, field(m, "y", k, NAN)), y1 = at_y(s, data, field(m, "y1", k, NAN));
    if (!mi_isfinite(x0 + x1 + y0 + y1)) continue;
    fig_ink_t ink = ink_of(m, k, word(m, "fill", k), word(m, "color", k));
    s->pen->rect(s->ctx, fmin(x0, x1), fmin(y0, y1), fabs(x1 - x0), fabs(y1 - y0), &ink);
  }
}

// Whether the cell q has a colour.
static int colored (int q, const mi_node *pal) { return q != MI_NA_INT && q >= 1 && (size_t) q <= pal->n && pal->v.s[q - 1]; }

// A grid of cells: rectangles, one for neighbours of a colour; of more than 4,000 of one
// size, a picture.
static void draw_image (draw_t *s, const mi_node *m) {
  const mi_node *c = mi_node_get(m, "cells"), *pal = mi_node_get(m, "colors");
  size_t         nx = count(m, "x") - 1, ny = count(m, "y") - 1;
  int            data = in_data(m), even = 1;
  const char    *border = word(m, "border", 0);
  if (!c || !pal || c->type != MI_T_INTEGER || pal->type != MI_T_STRING || count(m, "x") < 2 || count(m, "y") < 2 || c->n != nx * ny) return;
  double *x = (double *) mi_alloc(nx + ny + 2, sizeof(double)), *y = x + nx + 1;
  for (size_t i = 0; i <= nx; i++) x[i] = at_x(s, data, field(m, "x", i, NAN));
  for (size_t j = 0; j <= ny; j++) y[j] = at_y(s, data, field(m, "y", j, NAN));
  for (size_t i = 1; i <= nx && even; i++) even = fabs(x[i] - x[i - 1] - (x[nx] - x[0]) / (double) nx) < 1e-6 * fabs(x[nx] - x[0]);
  for (size_t j = 1; j <= ny && even; j++) even = fabs(y[j] - y[j - 1] - (y[ny] - y[0]) / (double) ny) < 1e-6 * fabs(y[ny] - y[0]);
  if (c->n > 4000 && even && !border && pal->n < 256 && x[nx] > x[0] && y[0] > y[ny]) {
    fig_cells_t g = { x[0], y[ny], x[nx] - x[0], y[0] - y[ny], c->v.i, nx, ny, pal->v.s, (int) pal->n };
    s->pen->image(s->ctx, &g);
    return;
  }
  for (size_t j = 0; j < ny; j++) for (size_t i = 0; i < nx; ) {
    int    q  = c->v.i[i + nx * j];
    size_t to = i + 1;
    while (to < nx && !border && c->v.i[to + nx * j] == q) to++;
    if (colored(q, pal)) {
      fig_ink_t ink = ink_of(m, 0, pal->v.s[q - 1], border);
      if (!border) {
        int above = j + 1 < ny;
        for (size_t u = i; u < to && above; u++) above = colored(c->v.i[u + nx * (j + 1)], pal);
        ink.crisp = 1 + 2 * (to < nx && colored(c->v.i[to + nx * j], pal)) + 4 * above;
      }
      s->pen->rect(s->ctx, fmin(x[i], x[to]), fmin(y[j], y[j + 1]), fabs(x[to] - x[i]), fabs(y[j + 1] - y[j]), &ink);
    }
    i = to;
  }
}

static void line (draw_t *s, double x0, double y0, double x1, double y1) {
  step(s, 'M', x0, y0);
  step(s, 'L', x1, y1);
}

// An arrow's head at (x1, y1).
static void head (draw_t *s, double x0, double y0, double x1, double y1, double len, double angle) {
  double a = atan2(y0 - y1, x0 - x1), b = angle * M_PI / 180;
  step(s, 'M', x1 + len * cos(a + b), y1 + len * sin(a + b));
  step(s, 'L', x1, y1);
  step(s, 'L', x1 + len * cos(a - b), y1 + len * sin(a - b));
}

static void draw_segments (draw_t *s, const mi_node *m) {
  int    data = in_data(m), ends = (int) field(m, "ends", 0, 2);
  double len = 72 * field(m, "head", 0, 0), angle = field(m, "head_angle", 0, 30);
  size_t n = items(m);
  for (size_t k = 0; k < n; k++) {
    double x0 = at_x(s, data, field(m, "x", k, NAN)), x1 = at_x(s, data, field(m, "x1", k, NAN));
    double y0 = at_y(s, data, field(m, "y", k, NAN)), y1 = at_y(s, data, field(m, "y1", k, NAN));
    if (!mi_isfinite(x0 + x1 + y0 + y1)) continue;
    fig_ink_t ink = ink_of(m, k, NULL, word(m, "color", k));
    line(s, x0, y0, x1, y1);
    ink_path(s, &ink);
    if (len > 0) {
      ink.n_dash = ink.butt = 0;
      if (ends & 1) head(s, x1, y1, x0, y0, len, angle);
      if (ends & 2) head(s, x0, y0, x1, y1, len, angle);
      ink_path(s, &ink);
    }
  }
}


//======================================================
// Text. `v` is of the block from the first line's
// capitals to the last line's baseline.
//======================================================
#define CAP (1409.0 / 2048)

static void draw_string (draw_t *s, const char *t, double x, double y, double size, int font, const char *color,
                         double h, double v, double angle, double halo_w, int markup) {
  if (!t || !*t || !color) return;
  double em = size * s->scale * s->points, leading = 1.2 * em;
  int    n  = fig_lines(t), turned = angle != 0;
  if (mi_isnan(v)) v = 0.5;
  fig_string_t o = { t, n, turned, font, turned ? x : 0, turned ? y : 0, angle, turned ? 0 : x,
                     (turned ? 0 : y) + v * (CAP * em + (n - 1) * leading) - (n - 1) * leading, leading, em, h, color, halo_w > 0 ? 2 * halo_w : 0, markup };
  s->pen->text(s->ctx, &o);
}

static void draw_text (draw_t *s, const mi_node *m) {
  int data = in_data(m);
  size_t n = items(m);
  if (count(m, "label") > n) n = count(m, "label");
  for (size_t k = 0; k < n; k++) {
    double x = at_x(s, data, field(m, "x", k, NAN)), y = at_y(s, data, field(m, "y", k, NAN));
    if (!mi_isfinite(x) || !mi_isfinite(y)) continue;
    // (A halo is the text drawn first with a thick line: not every program that
    // reads SVG knows `paint-order`.)
    for (int halo = word(m, "halo", 0) != NULL; halo >= 0; halo--)
      draw_string(s, word(m, "label", k), x, y, field(m, "size", k, 1), (int) field(m, "font", k, 1), word(m, halo ? "halo" : "color", halo ? 0 : k),
                  field(m, "h", k, 0.5), field(m, "v", k, NAN), field(m, "angle", k, 0), halo ? 72 * field(m, "halo_width", 0, 0) : 0, field(m, "markup", 0, 0) == 1);
  }
}

static void draw_axis (draw_t *s, const mi_node *m) {
  int         side = (int) field(m, "side", 0, 1), across = field(m, "perpendicular", 0, 0) == 1, low = side == 1 || side == 3;
  double      tick = 72 * field(m, "tick", 0, 0), gap = 72 * field(m, "gap", 0, 0), size = field(m, "size", 0, 1);
  double      out  = side == 1 || side == 4 ? 1 : -1;   // Which way is out, in points.
  double      edge = low ? 72 * (s->h - s->ry - (side == 3 ? s->rh : 0)) : 72 * (s->rx + (side == 4 ? s->rw : 0));
  double      lead = 1.2 * s->points * s->scale;
  size_t      n = count(m, "at");
  const char *color = word(m, "line_color", 0);
  if (!n) return;
  if (field(m, "bare", 0, 0) == 1) { tick = 0; color = NULL; }
  // (A tick out of the window is none, but the line goes there as far as the window does.)
  double p0 = 0, p1 = 0, e0 = low ? 72 * s->rx : 72 * (s->h - s->ry - s->rh), e1 = e0 + 72 * (low ? s->rw : s->rh);
  for (size_t k = 0; k < n; k++) {
    double v = field(m, "at", k, NAN), p = low ? at_x(s, 1, v) : at_y(s, 1, v), q = fmin(fmax(p, e0), e1);
    if (!k) p0 = q;
    p1 = q;
    if (fabs(p - q) > 0.01) continue;
    if (low) line(s, p, edge, p, edge + out * tick); else line(s, edge, p, edge + out * tick, p);
  }
  if (low) line(s, p0, edge, p1, edge); else line(s, edge, p0, edge, p1);
  fig_ink_t ink = ink_of(m, 0, NULL, color);
  ink_path(s, &ink);
  for (size_t k = 0; k < n; k++) {
    double v = field(m, "at", k, NAN), p = low ? at_x(s, 1, v) : at_y(s, 1, v);
    double angle = across == low ? 90 : 0, h = 0.5, vj = 0, q;
    if (across) { h = side == 1 || side == 2 ? 1 : 0; vj = 0.5; q = edge + out * gap; }
    else        q = edge + out * gap + (side == 1 || side == 4 ? 0.8 : -0.2) * lead;
    draw_string(s, word(m, "labels", k), low ? p : q, low ? q : p, size, (int) field(m, "font", 0, 1), word(m, "color", 0), h, vj, angle, 0, 0);
  }
}


//======================================================
// The figure.
//======================================================
static void draw_marks (draw_t *s, const mi_node *marks) {
  for (size_t k = 0; marks && marks->type == MI_T_LIST && k < marks->n; k++) {
    const mi_node *m    = marks->v.list[k];
    const char    *type = word(m, "type", 0);
    if (!type) continue;
    s->pen->group(s->ctx, word(m, "role", 0), field(m, "clip", 0, 0) == 1 && s->in_panel);
    if      (strcmp(type, "points")   == 0) draw_points(s, m);
    else if (strcmp(type, "lines")    == 0) draw_path(s, m, 0);
    else if (strcmp(type, "polygon")  == 0) draw_path(s, m, 1);
    else if (strcmp(type, "rect")     == 0) draw_rects(s, m);
    else if (strcmp(type, "image")    == 0) draw_image(s, m);
    else if (strcmp(type, "segments") == 0) draw_segments(s, m);
    else if (strcmp(type, "text")     == 0) draw_text(s, m);
    else if (strcmp(type, "axis")     == 0) draw_axis(s, m);
    else if (strcmp(type, "frame")    == 0) {
      fig_ink_t ink = ink_of(m, 0, NULL, word(m, "color", 0));
      s->pen->rect(s->ctx, 72 * s->rx, 72 * (s->h - s->ry - s->rh), 72 * s->rw, 72 * s->rh, &ink);
    }
    s->pen->group_end(s->ctx);
  }
}

void fig_draw (const mi_node *fig, const fig_pen_t *pen, void *ctx) {
  draw_t s;
  memset(&s, 0, sizeof(s));
  if (!fig || fig->type != MI_T_LIST || !mi_node_get(fig, "panels") || !(field(fig, "width", 0, 0) > 0) || !(field(fig, "height", 0, 0) > 0))
    mi_input_error("figure", NULL, "`figure` must be a figure that mieco's core has laid out.");
  s.pen    = pen;
  s.ctx    = ctx;
  s.w      = field(fig, "width", 0, 7);
  s.h      = field(fig, "height", 0, 7);
  s.points = field(fig, "pointsize", 0, 12);
  s.scale  = 1;
  pen->page(ctx, 72 * s.w, 72 * s.h, word(fig, "title", 0), word(fig, "background", 0));
  draw_marks(&s, mi_node_get(fig, "marks"));
  const mi_node *panels = mi_node_get(fig, "panels");
  s.in_panel = 1;
  for (size_t k = 0; k < panels->n; k++) {
    const mi_node *p = panels->v.list[k];
    double x1 = s.w * field(p, "cell", 2, 1), y1 = s.h * field(p, "cell", 3, 1);
    s.x0 = s.w * field(p, "cell", 0, 0);
    s.y0 = s.h * field(p, "cell", 1, 0);
    s.rx = s.x0 + field(p, "margins", 1, 0);
    s.ry = s.y0 + field(p, "margins", 0, 0);
    s.rw = x1 - field(p, "margins", 3, 0) - s.rx;
    s.rh = y1 - field(p, "margins", 2, 0) - s.ry;
    for (int j = 0; j < 2; j++) s.log[j] = word(p, "log", 0) && strchr(word(p, "log", 0), "xy"[j]);
    for (int j = 0; j < 4; j++) { s.usr[j] = field(p, "window", (size_t) j, j % 2); if (s.log[j / 2]) s.usr[j] = log10(s.usr[j]); }
    s.scale = field(p, "text_size", 0, 1);
    double region[4] = { 72 * s.rx, 72 * (s.h - s.ry - s.rh), 72 * s.rw, 72 * s.rh };
    pen->panel(ctx, region);
    draw_marks(&s, mi_node_get(p, "marks"));
    pen->panel(ctx, NULL);
  }
  pen->end(ctx);
}
