// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// A figure's display list as SVG 1.1 (figure.h; plans/core_plots.md has the
// node). In points, 72 to the inch, y downwards. Where a symbol's lines and a
// text's baseline lie is as R draws them, from its drawn output.

#include "figure.h"
#include <stdio.h>

typedef struct {
  mi_text_t out;
  double    points;          // Type of size 1.
  double    w, h;            // The page, in inches.
  double    x0, y0;          // The cell's lower left corner,
  double    rx, ry, rw, rh;  // the plot region, in the page,
  double    usr[4], scale;   // its window (of a logarithmic axis, log10 of it), and
  int       log[2];          // the size of its type.
  int       clip;            // Its number.
} svg_t;

static void put (svg_t *s, const char *fmt, ...) MI_PRINTF(2, 3);
static void put (svg_t *s, const char *fmt, ...) {
  char    buf[512];
  va_list ap;
  va_start(ap, fmt);
  int n = mi_vsnprintf(buf, sizeof(buf), fmt, ap);
  va_end(ap);
  mi_text_add(&s->out, buf, (size_t) (n < 0 ? 0 : n < (int) sizeof(buf) ? n : (int) sizeof(buf) - 1));
}

// A number of points, to a hundredth.
static void num (svg_t *s, double x) {
  char buf[32];
  x = fabs(x) < 1e9 ? floor(x * 100 + 0.5) / 100 : x > 0 ? 1e9 : -1e9;
  int n = snprintf(buf, sizeof(buf), "%.2f", x == 0 ? 0 : x);
  while (buf[n - 1] == '0') n--;
  if (buf[n - 1] == '.') n--;
  mi_text_add(&s->out, buf, (size_t) n);
}
static void attr (svg_t *s, const char *name, double x) { put(s, " %s=\"", name); num(s, x); put(s, "\""); }
static void pair (svg_t *s, double x, double y) { num(s, x); put(s, ","); num(s, y); }

static void escaped (svg_t *s, const char *t, size_t n) {
  for (size_t k = 0; k < n && t[k]; k++) {
    unsigned char c = (unsigned char) t[k];
    if (c == '&') put(s, "&amp;");
    else if (c == '<') put(s, "&lt;");
    else if (c == '>') put(s, "&gt;");
    else if (c == '"') put(s, "&quot;");
    else if (c >= 0x20) mi_text_add(&s->out, t + k, 1);
    else put(s, " ");
  }
}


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
static double at_x (const svg_t *s, int data, double x) {
  if (data && s->log[0]) x = log10(x);
  return 72 * (data ? s->rx + (x - s->usr[0]) / (s->usr[1] - s->usr[0]) * s->rw : s->x0 + x);
}
static double at_y (const svg_t *s, int data, double y) {
  if (data && s->log[1]) y = log10(y);
  return 72 * (s->h - (data ? s->ry + (y - s->usr[2]) / (s->usr[3] - s->usr[2]) * s->rh : s->y0 + y));
}

static void paint (svg_t *s, const char *what, const char *color) {
  if (!color) { put(s, " %s=\"none\"", what); return; }
  put(s, " %s=\"%.7s\"", what, color);
  if (strlen(color) == 9) {
    double a = (double) strtol(color + 7, NULL, 16) / 255;
    put(s, " %s-opacity=\"%.3g\"", what, a);
  }
}

static void stroke (svg_t *s, const mi_node *m, size_t k, const char *color) {
  static const char *const DASH[][2] = { { "dashed", "44" }, { "dotted", "13" }, { "dotdash", "1343" }, { "longdash", "73" }, { "twodash", "2262" } };
  double w = field(m, "width", k, 1);
  paint(s, "stroke", w > 0 ? color : NULL);
  if (!color || !(w > 0)) return;
  attr(s, "stroke-width", 0.75 * w);
  const char *dash = word(m, "dash", k);
  for (int j = 0; dash && j < 5; j++) if (strcmp(dash, DASH[j][0]) == 0) dash = DASH[j][1];
  if (dash && dash[0] >= '1' && dash[0] <= '9') {
    // (Round ends add a line's width to a dash.)
    double u = 0.75 * (w > 1 ? w : 1), e = word(m, "cap", 0) ? 0 : 1;
    put(s, " stroke-dasharray=\"");
    for (int j = 0; dash[j]; j++) { if (j) put(s, " "); num(s, u * (dash[j] - '0' + (j % 2 ? e : -e)) + (j % 2 ? 0 : 0.01)); }
    put(s, "\"");
  }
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

static void symbol_path (svg_t *s, const char *parts, double x, double y, double r) {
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
      double a = *parts == 'o' ? r * 2 / 3 : r;
      put(s, "M"); pair(s, x - a, y);
      for (int k = 0; k < 2; k++) { put(s, "A"); pair(s, a, a); put(s, " 0 1 0 "); pair(s, k ? x - a : x + a, y); }
      put(s, "Z");
      continue;
    }
    for (size_t k = 0; k < sizeof(PARTS) / sizeof(PARTS[0]); k++) if (PARTS[k].part == *parts)
      for (int j = 0; PARTS[k].move[j]; j++) {
        put(s, "%c", PARTS[k].move[j]);
        if (PARTS[k].move[j] != 'Z') pair(s, x + r * PARTS[k].at[j][0], y - r * PARTS[k].at[j][1]);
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

static void draw_points (svg_t *s, const mi_node *m) {
  int data = in_data(m);
  for (size_t k = 0, n = items(m); k < n; k++) {
    double x = at_x(s, data, field(m, "x", k, NAN)), y = at_y(s, data, field(m, "y", k, NAN));
    double shape = field(m, "shape", k, 1), size = field(m, "size", k, 1) * s->scale * s->points;
    const char *color = word(m, "color", k);
    if (!mi_isfinite(x) || !mi_isfinite(y) || !mi_isfinite(shape) || !mi_isfinite(size) || shape < 0) continue;
    int p = (int) shape;
    if (p >= 32) {
      const char *t = utf8_of(p);
      put(s, "<text"); attr(s, "x", x); attr(s, "y", y + 0.344 * size); attr(s, "font-size", size);
      put(s, " text-anchor=\"middle\""); paint(s, "fill", color); put(s, ">"); escaped(s, t, strlen(t)); put(s, "</text>\n");
      continue;
    }
    if (p > 25) continue;
    put(s, "<path d=\"");
    symbol_path(s, SHAPES[p], x, y, 0.225 * size);
    put(s, "\"");
    paint(s, "fill", p < 15 ? NULL : p < 21 ? color : word(m, "fill", k));
    if (p >= 15 && p <= 18) put(s, " stroke=\"none\"");
    else stroke(s, m, k, color);
    put(s, "/>\n");
  }
}


//======================================================
// Lines and shapes.
//======================================================
static void draw_path (svg_t *s, const mi_node *m, int closed) {
  int    data = in_data(m), pen = 0;
  size_t n = count(m, "x");
  put(s, "<path d=\"");
  for (size_t k = 0; k <= n; k++) {
    double x = k < n ? at_x(s, data, field(m, "x", k, NAN)) : NAN, y = k < n ? at_y(s, data, field(m, "y", k, NAN)) : NAN;
    if (!mi_isfinite(x) || !mi_isfinite(y)) { if (pen && closed) put(s, "Z"); pen = 0; continue; }
    put(s, pen ? "L" : "M");
    pair(s, x, y);
    pen = 1;
  }
  put(s, "\"");
  paint(s, "fill", closed ? word(m, "fill", 0) : NULL);
  stroke(s, m, 0, word(m, "color", 0));
  put(s, "/>\n");
}

static void draw_rects (svg_t *s, const mi_node *m) {
  int data = in_data(m);
  for (size_t k = 0, n = items(m); k < n; k++) {
    double x0 = at_x(s, data, field(m, "x", k, NAN)), x1 = at_x(s, data, field(m, "x1", k, NAN));
    double y0 = at_y(s, data, field(m, "y", k, NAN)), y1 = at_y(s, data, field(m, "y1", k, NAN));
    if (!mi_isfinite(x0 + x1 + y0 + y1)) continue;
    put(s, "<rect"); attr(s, "x", fmin(x0, x1)); attr(s, "y", fmin(y0, y1)); attr(s, "width", fabs(x1 - x0)); attr(s, "height", fabs(y1 - y0));
    paint(s, "fill", word(m, "fill", k));
    stroke(s, m, k, word(m, "color", k));
    put(s, "/>\n");
  }
}

//======================================================
// A grid of cells: rectangles, one for neighbours of a
// colour; of more than 4,000 of one size, a picture (PNG:
// ISO/IEC 15948, with a palette, its data not compressed).
//======================================================
typedef struct { unsigned char *b; size_t n, cap; } bytes_t;
static void byte (bytes_t *o, unsigned v) {
  if (o->n == o->cap) {
    o->cap = o->cap ? 2 * o->cap : 1024;
    unsigned char *more = (unsigned char *) mi_alloc(o->cap, 1);
    if (o->n) memcpy(more, o->b, o->n);
    o->b = more;
  }
  o->b[o->n++] = (unsigned char) v;
}
static void word32 (bytes_t *o, uint32_t v) { for (int k = 3; k >= 0; k--) byte(o, v >> (8 * k) & 255); }

// A chunk begins at `from`, its length still to be written there.
static size_t chunk (bytes_t *o, const char *type) {
  size_t from = o->n;
  word32(o, 0);
  for (int k = 0; k < 4; k++) byte(o, (unsigned char) type[k]);
  return from;
}
static void chunk_end (bytes_t *o, size_t from) {
  uint32_t n = (uint32_t) (o->n - from - 8), crc = 0xFFFFFFFFu;
  for (int k = 0; k < 4; k++) o->b[from + (size_t) k] = (unsigned char) (n >> (24 - 8 * k) & 255);
  for (size_t i = from + 4; i < o->n; i++) {
    crc ^= o->b[i];
    for (int k = 0; k < 8; k++) crc = crc & 1 ? 0xEDB88320u ^ crc >> 1 : crc >> 1;
  }
  word32(o, ~crc);
}

static void png (svg_t *s, const int *cell, size_t nx, size_t ny, const mi_node *pal) {
  static const unsigned char SIGNATURE[] = { 137, 80, 78, 71, 13, 10, 26, 10 };
  static const char          B64[] = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
  bytes_t  o = { NULL, 0, 0 };
  size_t   row = nx + 1, all = row * ny, at, left = all;
  uint32_t a = 1, b = 0;
  int      k = (int) pal->n;
  for (int j = 0; j < 8; j++) byte(&o, SIGNATURE[j]);
  at = chunk(&o, "IHDR");
  word32(&o, (uint32_t) nx);
  word32(&o, (uint32_t) ny);
  byte(&o, 8); byte(&o, 3); byte(&o, 0); byte(&o, 0); byte(&o, 0);
  chunk_end(&o, at);
  // (Colour 0 is none.)
  at = chunk(&o, "PLTE");
  for (int j = 0; j < 3; j++) byte(&o, 255);
  for (int j = 0; j < k; j++) { long v = pal->v.s[j] ? strtol(mi_text("%.6s", pal->v.s[j] + 1), NULL, 16) : 0xFFFFFF; byte(&o, (unsigned) (v >> 16)); byte(&o, (unsigned) (v >> 8 & 255)); byte(&o, (unsigned) (v & 255)); }
  chunk_end(&o, at);
  at = chunk(&o, "tRNS");
  byte(&o, 0);
  for (int j = 0; j < k; j++) byte(&o, !pal->v.s[j] ? 0 : strlen(pal->v.s[j]) == 9 ? (unsigned) strtol(pal->v.s[j] + 7, NULL, 16) : 255);
  chunk_end(&o, at);
  at = chunk(&o, "IDAT");
  byte(&o, 0x78); byte(&o, 1);
  // (From the top row down, each with a filter of 0 before it; in blocks of 65,535 at the most.)
  for (size_t i = 0; i < all; i++) {
    if (i % 65535 == 0) { size_t m = left < 65535 ? left : 65535; byte(&o, left <= 65535); byte(&o, m & 255); byte(&o, m >> 8); byte(&o, ~m & 255); byte(&o, ~m >> 8 & 255); left -= m; }
    size_t   r = i / row, c = i % row;
    int      q = c ? cell[c - 1 + nx * (ny - 1 - r)] : 0;
    unsigned v = c && q != MI_NA_INT && q >= 1 && q <= k ? (unsigned) q : 0;
    byte(&o, v);
    a = (a + v) % 65521;
    b = (b + a) % 65521;
  }
  word32(&o, b << 16 | a);
  chunk_end(&o, at);
  chunk_end(&o, chunk(&o, "IEND"));
  char *t = (char *) mi_alloc(4 * ((o.n + 2) / 3) + 1, 1), *p = t;
  for (size_t i = 0; i < o.n; i += 3) {
    uint32_t v = (uint32_t) o.b[i] << 16 | (i + 1 < o.n ? (uint32_t) o.b[i + 1] << 8 : 0) | (i + 2 < o.n ? o.b[i + 2] : 0);
    *p++ = B64[v >> 18];
    *p++ = B64[v >> 12 & 63];
    *p++ = i + 1 < o.n ? B64[v >> 6 & 63] : '=';
    *p++ = i + 2 < o.n ? B64[v & 63] : '=';
  }
  *p = 0;
  mi_text_adds(&s->out, t);
}

static void draw_image (svg_t *s, const mi_node *m) {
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
    put(s, "<image");
    attr(s, "x", x[0]); attr(s, "y", y[ny]); attr(s, "width", x[nx] - x[0]); attr(s, "height", y[0] - y[ny]);
    put(s, " preserveAspectRatio=\"none\" image-rendering=\"pixelated\" href=\"data:image/png;base64,");
    png(s, c->v.i, nx, ny, pal);
    put(s, "\"/>\n");
    return;
  }
  for (size_t j = 0; j < ny; j++) for (size_t i = 0; i < nx; ) {
    int    q  = c->v.i[i + nx * j];
    size_t to = i + 1;
    while (to < nx && !border && c->v.i[to + nx * j] == q) to++;
    if (q != MI_NA_INT && q >= 1 && (size_t) q <= pal->n && pal->v.s[q - 1]) {
      put(s, "<rect"); attr(s, "x", fmin(x[i], x[to])); attr(s, "y", fmin(y[j], y[j + 1])); attr(s, "width", fabs(x[to] - x[i])); attr(s, "height", fabs(y[j + 1] - y[j]));
      paint(s, "fill", pal->v.s[q - 1]);
      if (border) stroke(s, m, 0, border); else put(s, " stroke=\"none\" shape-rendering=\"crispEdges\"");
      put(s, "/>\n");
    }
    i = to;
  }
}

static void line (svg_t *s, double x0, double y0, double x1, double y1) {
  put(s, "M"); pair(s, x0, y0); put(s, "L"); pair(s, x1, y1);
}

// An arrow's head at (x1, y1).
static void head (svg_t *s, double x0, double y0, double x1, double y1, double len, double angle) {
  double a = atan2(y0 - y1, x0 - x1), b = angle * M_PI / 180;
  put(s, "M"); pair(s, x1 + len * cos(a + b), y1 + len * sin(a + b));
  put(s, "L"); pair(s, x1, y1);
  put(s, "L"); pair(s, x1 + len * cos(a - b), y1 + len * sin(a - b));
}

static void draw_segments (svg_t *s, const mi_node *m) {
  int    data = in_data(m), ends = (int) field(m, "ends", 0, 2);
  double len = 72 * field(m, "head", 0, 0), angle = field(m, "head_angle", 0, 30);
  size_t n = items(m);
  for (size_t k = 0; k < n; k++) {
    double x0 = at_x(s, data, field(m, "x", k, NAN)), x1 = at_x(s, data, field(m, "x1", k, NAN));
    double y0 = at_y(s, data, field(m, "y", k, NAN)), y1 = at_y(s, data, field(m, "y1", k, NAN));
    if (!mi_isfinite(x0 + x1 + y0 + y1)) continue;
    put(s, "<path d=\"");
    line(s, x0, y0, x1, y1);
    put(s, "\" fill=\"none\"");
    stroke(s, m, k, word(m, "color", k));
    if (word(m, "cap", 0)) put(s, " stroke-linecap=\"butt\"");
    put(s, "/>\n");
    if (len > 0) {
      put(s, "<path d=\"");
      if (ends & 1) head(s, x1, y1, x0, y0, len, angle);
      if (ends & 2) head(s, x0, y0, x1, y1, len, angle);
      put(s, "\" fill=\"none\"");
      paint(s, "stroke", word(m, "color", k));
      attr(s, "stroke-width", 0.75 * field(m, "width", k, 1));
      put(s, "/>\n");
    }
  }
}


//======================================================
// Text. `v` is of the block from the first line's
// capitals to the last line's baseline.
//======================================================
#define CAP (1409.0 / 2048)

// One line of text, whose parts written _{below}, ^{above} and *slanted* are drawn
// so (FIG_MARKUP).
static void marked_up (svg_t *s, const char *t) {
  int slant = 0, off = 0;
  for (; *t; t++) {
    int down = t[0] == '_' && t[1] == '{', up = t[0] == '^' && t[1] == '{';
    if (*t == '*') { put(s, slant ? "</tspan>" : "<tspan font-style=\"italic\">"); slant = !slant; }
    else if (down || up) {
      const char *end = strchr(t, '}');
      if (!end) return;
      off = down ? 1 : -1;
      put(s, "<tspan font-size=\"70%%\" dy=\"%s\">", down ? "0.25em" : "-0.5em");
      escaped(s, t + 2, (size_t) (end - t - 2));
      put(s, "</tspan><tspan dy=\"%s\">", off > 0 ? "-0.175em" : "0.35em");
      t = end + 1;
      size_t rest = strcspn(t, "*_^");
      escaped(s, t, rest);
      put(s, "</tspan>");
      t += rest;
      t--;
    }
    else escaped(s, t, 1);
  }
  if (slant) put(s, "</tspan>");
}

static void draw_string (svg_t *s, const char *t, double x, double y, double size, int font, const char *color,
                         double h, double v, double angle, double halo_w, int markup) {
  if (!t || !*t || !color) return;
  double em = size * s->scale * s->points, leading = 1.2 * em;
  int    n  = fig_lines(t);
  if (mi_isnan(v)) v = 0.5;
  put(s, "<text");
  if (angle != 0) { put(s, " transform=\"translate("); pair(s, x, y); put(s, ") rotate("); num(s, -angle); put(s, ")\""); }
  double ox = angle != 0 ? 0 : x, oy = (angle != 0 ? 0 : y) + v * (CAP * em + (n - 1) * leading) - (n - 1) * leading;
  if (n == 1) { attr(s, "x", ox); attr(s, "y", oy); }
  attr(s, "font-size", em);
  if (font == 2 || font == 4) put(s, " font-weight=\"bold\"");
  if (font >= 3) put(s, " font-style=\"italic\"");
  if (h > 0) put(s, " text-anchor=\"%s\"", h > 0.75 ? "end" : "middle");
  paint(s, "fill", color);
  if (halo_w > 0) { paint(s, "stroke", color); attr(s, "stroke-width", 2 * halo_w); }
  put(s, ">");
  for (int k = 0; k < n; k++) {
    size_t len = strcspn(t, "\n");
    if (n > 1) { put(s, "<tspan"); attr(s, "x", ox); attr(s, "y", oy + k * leading); put(s, ">"); }
    if (markup) marked_up(s, mi_text("%.*s", (int) len, t)); else escaped(s, t, len);
    if (n > 1) put(s, "</tspan>");
    t += len + (t[len] != 0);
  }
  put(s, "</text>\n");
}

static void draw_text (svg_t *s, const mi_node *m) {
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
                  field(m, "h", k, 0.5), field(m, "v", 0, NAN), field(m, "angle", k, 0), halo ? 72 * field(m, "halo_width", 0, 0) : 0, field(m, "markup", 0, 0) == 1);
  }
}

static void draw_axis (svg_t *s, const mi_node *m) {
  int         side = (int) field(m, "side", 0, 1), across = field(m, "perpendicular", 0, 0) == 1, low = side == 1 || side == 3;
  double      tick = 72 * field(m, "tick", 0, 0), gap = 72 * field(m, "gap", 0, 0), size = field(m, "size", 0, 1);
  double      out  = side == 1 || side == 4 ? 1 : -1;   // Which way is out, in points.
  double      edge = low ? 72 * (s->h - s->ry - (side == 3 ? s->rh : 0)) : 72 * (s->rx + (side == 4 ? s->rw : 0));
  double      lead = 1.2 * s->points * s->scale;
  size_t      n = count(m, "at");
  const char *color = word(m, "line_color", 0);
  if (!n) return;
  if (field(m, "bare", 0, 0) == 1) { tick = 0; color = NULL; }
  put(s, "<path d=\"");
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
  put(s, "\" fill=\"none\"");
  stroke(s, m, 0, color);
  put(s, "/>\n");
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
static void draw_marks (svg_t *s, const mi_node *marks) {
  for (size_t k = 0; marks && marks->type == MI_T_LIST && k < marks->n; k++) {
    const mi_node *m    = marks->v.list[k];
    const char    *type = word(m, "type", 0), *role = word(m, "role", 0);
    if (!type) continue;
    put(s, "<g class=\"");
    if (role) escaped(s, role, strlen(role));
    put(s, "\"");
    if (field(m, "clip", 0, 0) == 1 && s->clip >= 0) put(s, " clip-path=\"url(#region%d)\"", s->clip);
    put(s, ">\n");
    if      (strcmp(type, "points")   == 0) draw_points(s, m);
    else if (strcmp(type, "lines")    == 0) draw_path(s, m, 0);
    else if (strcmp(type, "polygon")  == 0) draw_path(s, m, 1);
    else if (strcmp(type, "rect")     == 0) draw_rects(s, m);
    else if (strcmp(type, "image")    == 0) draw_image(s, m);
    else if (strcmp(type, "segments") == 0) draw_segments(s, m);
    else if (strcmp(type, "text")     == 0) draw_text(s, m);
    else if (strcmp(type, "axis")     == 0) draw_axis(s, m);
    else if (strcmp(type, "frame")    == 0) {
      put(s, "<rect"); attr(s, "x", 72 * s->rx); attr(s, "y", 72 * (s->h - s->ry - s->rh)); attr(s, "width", 72 * s->rw); attr(s, "height", 72 * s->rh);
      put(s, " fill=\"none\"");
      stroke(s, m, 0, word(m, "color", 0));
      put(s, "/>\n");
    }
    put(s, "</g>\n");
  }
}

const char *fig_svg (const mi_node *fig) {
  svg_t s;
  memset(&s, 0, sizeof(s));
  if (!fig || fig->type != MI_T_LIST || !mi_node_get(fig, "panels") || !(field(fig, "width", 0, 0) > 0) || !(field(fig, "height", 0, 0) > 0))
    mi_input_error("figure", NULL, "`figure` must be a figure that mieco's core has laid out.");
  s.w      = field(fig, "width", 0, 7);
  s.h      = field(fig, "height", 0, 7);
  s.points = field(fig, "pointsize", 0, 12);
  s.scale  = 1;
  s.clip   = -1;
  put(&s, "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"");
  num(&s, 72 * s.w); put(&s, "pt\" height=\""); num(&s, 72 * s.h); put(&s, "pt\" viewBox=\"0 0 ");
  num(&s, 72 * s.w); put(&s, " "); num(&s, 72 * s.h);
  // (Fonts whose characters are as wide as those that were measured.)
  put(&s, "\" role=\"img\" font-family=\"Arimo, 'Liberation Sans', Arial, Helvetica, sans-serif\" stroke-linecap=\"round\" stroke-linejoin=\"round\">\n<title>");
  const char *title = word(fig, "title", 0);
  if (title) escaped(&s, title, strlen(title));
  put(&s, "</title>\n");
  if (word(fig, "background", 0)) {
    put(&s, "<rect width=\"100%%\" height=\"100%%\"");
    paint(&s, "fill", word(fig, "background", 0));
    put(&s, "/>\n");
  }
  draw_marks(&s, mi_node_get(fig, "marks"));
  const mi_node *panels = mi_node_get(fig, "panels");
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
    s.clip  = (int) k;
    put(&s, "<clipPath id=\"region%d\"><rect", s.clip);
    attr(&s, "x", 72 * s.rx); attr(&s, "y", 72 * (s.h - s.ry - s.rh)); attr(&s, "width", 72 * s.rw); attr(&s, "height", 72 * s.rh);
    put(&s, "/></clipPath>\n<g class=\"panel\">\n");
    draw_marks(&s, mi_node_get(p, "marks"));
    put(&s, "</g>\n");
  }
  put(&s, "</svg>\n");
  return mi_text_end(&s.out);
}
