// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// A figure as SVG 1.1: the pen of fig_draw() (figure_draw.c) that writes it. In
// points, 72 to the inch, y downwards.

#include "figure.h"
#include <stdio.h>

typedef struct {
  mi_text_t out;
  int       clip;            // The number of the panel's region.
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


static void paint (svg_t *s, const char *what, const char *color) {
  if (!color) { put(s, " %s=\"none\"", what); return; }
  put(s, " %s=\"%.7s\"", what, color);
  if (strlen(color) == 9) {
    double a = (double) strtol(color + 7, NULL, 16) / 255;
    put(s, " %s-opacity=\"%.3g\"", what, a);
  }
}

// How a path or a rectangle is drawn: the end of its element.
static void inked (svg_t *s, const fig_ink_t *ink) {
  paint(s, "fill", ink->fill);
  paint(s, "stroke", ink->stroke);
  if (ink->stroke) {
    attr(s, "stroke-width", ink->width);
    if (ink->n_dash) {
      put(s, " stroke-dasharray=\"");
      for (int j = 0; j < ink->n_dash; j++) { if (j) put(s, " "); num(s, ink->dash[j]); }
      put(s, "\"");
    }
  }
  if (ink->butt)  put(s, " stroke-linecap=\"butt\"");
  if (ink->crisp) put(s, " shape-rendering=\"crispEdges\"");
  put(s, "/>\n");
}

static void svg_path (void *ctx, const fig_path_t *p, const fig_ink_t *ink) {
  svg_t        *s  = (svg_t *) ctx;
  const double *at = p->at;
  put(s, "<path d=\"");
  for (const char *o = p->op; *o; o++) {
    if (*o == 'O') {
      double x = at[0], y = at[1], a = at[2];
      put(s, "M"); pair(s, x - a, y);
      for (int k = 0; k < 2; k++) { put(s, "A"); pair(s, a, a); put(s, " 0 1 0 "); pair(s, k ? x - a : x + a, y); }
      put(s, "Z");
      at += 4;
      continue;
    }
    put(s, "%c", *o);
    if (*o != 'Z') { pair(s, at[0], at[1]); at += 2; }
  }
  put(s, "\"");
  inked(s, ink);
}

static void svg_rect (void *ctx, double x, double y, double w, double h, const fig_ink_t *ink) {
  svg_t *s = (svg_t *) ctx;
  put(s, "<rect"); attr(s, "x", x); attr(s, "y", y); attr(s, "width", w); attr(s, "height", h);
  inked(s, ink);
}


//======================================================
// Many cells: a picture (PNG: ISO/IEC 15948, with a
// palette, its data not compressed).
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

static void png (svg_t *s, const fig_cells_t *c) {
  static const unsigned char SIGNATURE[] = { 137, 80, 78, 71, 13, 10, 26, 10 };
  static const char          B64[] = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
  const int         *cell = c->cell;
  const char *const *pal  = c->color;
  size_t   nx = c->nx, ny = c->ny;
  bytes_t  o = { NULL, 0, 0 };
  size_t   row = nx + 1, all = row * ny, at, left = all;
  uint32_t a = 1, b = 0;
  int      k = c->k;
  for (int j = 0; j < 8; j++) byte(&o, SIGNATURE[j]);
  at = chunk(&o, "IHDR");
  word32(&o, (uint32_t) nx);
  word32(&o, (uint32_t) ny);
  byte(&o, 8); byte(&o, 3); byte(&o, 0); byte(&o, 0); byte(&o, 0);
  chunk_end(&o, at);
  // (Colour 0 is none.)
  at = chunk(&o, "PLTE");
  for (int j = 0; j < 3; j++) byte(&o, 255);
  for (int j = 0; j < k; j++) { long v = pal[j] ? strtol(mi_text("%.6s", pal[j] + 1), NULL, 16) : 0xFFFFFF; byte(&o, (unsigned) (v >> 16)); byte(&o, (unsigned) (v >> 8 & 255)); byte(&o, (unsigned) (v & 255)); }
  chunk_end(&o, at);
  at = chunk(&o, "tRNS");
  byte(&o, 0);
  for (int j = 0; j < k; j++) byte(&o, !pal[j] ? 0 : strlen(pal[j]) == 9 ? (unsigned) strtol(pal[j] + 7, NULL, 16) : 255);
  chunk_end(&o, at);
  at = chunk(&o, "IDAT");
  byte(&o, 0x78); byte(&o, 1);
  // (From the top row down, each with a filter of 0 before it; in blocks of 65,535 at the most.)
  for (size_t i = 0; i < all; i++) {
    if (i % 65535 == 0) { size_t m = left < 65535 ? left : 65535; byte(&o, left <= 65535); byte(&o, m & 255); byte(&o, m >> 8); byte(&o, ~m & 255); byte(&o, ~m >> 8 & 255); left -= m; }
    size_t   r = i / row, q0 = i % row;
    int      q = q0 ? cell[q0 - 1 + nx * (ny - 1 - r)] : 0;
    unsigned v = q0 && q != MI_NA_INT && q >= 1 && q <= k ? (unsigned) q : 0;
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

static void svg_image (void *ctx, const fig_cells_t *c) {
  svg_t *s = (svg_t *) ctx;
  put(s, "<image");
  attr(s, "x", c->x); attr(s, "y", c->y); attr(s, "width", c->w); attr(s, "height", c->h);
  put(s, " preserveAspectRatio=\"none\" image-rendering=\"pixelated\" href=\"data:image/png;base64,");
  png(s, c);
  put(s, "\"/>\n");
}


//======================================================
// Text.
//======================================================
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

// How far a line that starts, ends or has its middle at a place must move, when `h` is none
// of these: by its width in the tables. (The three hold in any font.)
static double shift_of (const fig_string_t *o, const char *t, size_t n) {
  double at = o->h > 0.75 ? 1 : o->h > 0.25 ? 0.5 : 0, w = 0;
  if (at == o->h || o->markup) return 0;
  for (size_t k = 0; k < n; k++) if (((unsigned char) t[k] & 0xC0) != 0x80) w += fig_char_width(fig_code(t + k), o->font == 2 || o->font == 4);
  return (at - o->h) * w / 2048 * o->size;
}

static void svg_text (void *ctx, const fig_string_t *o) {
  svg_t      *s = (svg_t *) ctx;
  const char *t = o->text;
  put(s, "<text");
  if (o->turned) { put(s, " transform=\"translate("); pair(s, o->x0, o->y0); put(s, ") rotate("); num(s, -o->angle); put(s, ")\""); }
  if (o->n == 1) { attr(s, "x", o->x + shift_of(o, t, strlen(t))); attr(s, "y", o->y); }
  attr(s, "font-size", o->size);
  if (o->font == 2 || o->font == 4) put(s, " font-weight=\"bold\"");
  if (o->font >= 3) put(s, " font-style=\"italic\"");
  if (o->h > 0.25) put(s, " text-anchor=\"%s\"", o->h > 0.75 ? "end" : "middle");
  paint(s, "fill", o->color);
  if (o->halo > 0) { paint(s, "stroke", o->color); attr(s, "stroke-width", o->halo); }
  put(s, ">");
  for (int k = 0; k < o->n; k++) {
    size_t len = strcspn(t, "\n");
    if (o->n > 1) { put(s, "<tspan"); attr(s, "x", o->x + shift_of(o, t, len)); attr(s, "y", o->y + k * o->leading); put(s, ">"); }
    if (o->markup) marked_up(s, mi_text("%.*s", (int) len, t)); else escaped(s, t, len);
    if (o->n > 1) put(s, "</tspan>");
    t += len + (t[len] != 0);
  }
  put(s, "</text>\n");
}


//======================================================
// The figure.
//======================================================
static void svg_page (void *ctx, double w, double h, const char *title, const char *background) {
  svg_t *s = (svg_t *) ctx;
  put(s, "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"");
  num(s, w); put(s, "pt\" height=\""); num(s, h); put(s, "pt\" viewBox=\"0 0 ");
  num(s, w); put(s, " "); num(s, h);
  // (Fonts whose characters are as wide as those that were measured.)
  put(s, "\" role=\"img\" font-family=\"Arimo, 'Liberation Sans', Arial, Helvetica, sans-serif\" stroke-linecap=\"round\" stroke-linejoin=\"round\">\n<title>");
  if (title) escaped(s, title, strlen(title));
  put(s, "</title>\n");
  if (background) {
    put(s, "<rect width=\"100%%\" height=\"100%%\"");
    paint(s, "fill", background);
    put(s, "/>\n");
  }
}

static void svg_panel (void *ctx, const double *region) {
  svg_t *s = (svg_t *) ctx;
  if (!region) { put(s, "</g>\n"); return; }
  put(s, "<clipPath id=\"region%d\"><rect", ++s->clip);
  attr(s, "x", region[0]); attr(s, "y", region[1]); attr(s, "width", region[2]); attr(s, "height", region[3]);
  put(s, "/></clipPath>\n<g class=\"panel\">\n");
}

static void svg_group (void *ctx, const char *role, int clip) {
  svg_t *s = (svg_t *) ctx;
  put(s, "<g class=\"");
  if (role) escaped(s, role, strlen(role));
  put(s, "\"");
  if (clip) put(s, " clip-path=\"url(#region%d)\"", s->clip);
  put(s, ">\n");
}
static void svg_group_end (void *ctx) { put((svg_t *) ctx, "</g>\n"); }
static void svg_end (void *ctx) { put((svg_t *) ctx, "</svg>\n"); }

const char *fig_svg (const mi_node *fig) {
  static const fig_pen_t PEN = { svg_page, svg_panel, svg_group, svg_group_end, svg_path, svg_rect, svg_text, svg_image, svg_end };
  svg_t s;
  memset(&s, 0, sizeof(s));
  s.clip = -1;
  fig_draw(fig, &PEN, &s);
  return mi_text_end(&s.out);
}
