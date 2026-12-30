// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Text in a figure: its widths, and what follows from them (figure.h).
// Ported from mieco's own R code (R/plot_layout.r, R/plot.r).

#include "figure.h"
#include "stats.h"
#include <stdio.h>

//======================================================
// Widths.
//======================================================

// The next character of UTF-8 text, a byte that is none as itself.
static int next_char (const char **s) {
  const unsigned char *u = (const unsigned char *) *s;
  int more = u[0] >= 0xF0 ? 3 : u[0] >= 0xE0 ? 2 : u[0] >= 0xC0 ? 1 : 0;
  int c    = more == 3 ? u[0] & 0x07 : more == 2 ? u[0] & 0x0F : more == 1 ? u[0] & 0x1F : u[0];
  for (int k = 1; k <= more; k++) {
    if ((u[k] & 0xC0) != 0x80) { *s += k; return 0xFFFD; }
    c = (c << 6) | (u[k] & 0x3F);
  }
  *s += more + 1;
  return c;
}

int fig_code (const char *s) { return next_char(&s); }

// In units of 1/2048 of the type's size. What the font lacks: nothing for a
// mark over the letter before, a square for East Asian writing and pictures,
// else a letter's.
int fig_char_width (int c, int bold) {
  int at = 0;
  for (const fig_range_t *r = FIG_RANGES; r->hi; r++) {
    if (c >= r->lo && c <= r->hi && FIG_WIDTHS[bold][at + c - r->lo]) return FIG_WIDTHS[bold][at + c - r->lo];
    at += r->hi - r->lo + 1;
  }
  if ((c >= 0x0300 && c <= 0x036F) || c < 0x20) return 0;
  if ((c >= 0x1100 && c <= 0x115F) || (c >= 0x2E80 && c <= 0xA4CF) || (c >= 0xAC00 && c <= 0xD7A3) ||
      (c >= 0xF900 && c <= 0xFAFF) || (c >= 0xFE30 && c <= 0xFE6F) || (c >= 0xFF00 && c <= 0xFF60) || c >= 0x1F300) return 2048;
  return 1139;
}

void fig_widths (const fig_t *f, const char *const *s, int n, double size, int font, double *out) {
  if (n <= 0) return;
  size *= f->cex;
  const char **t = (const char **) mi_alloc((size_t) n, sizeof(char *));
  for (int k = 0; k < n; k++) t[k] = s[k] ? s[k] : "NA";
  if (fig_hooked_widths(f->d, t, n, size, font, out)) return;
  int bold = font == 2 || font == 4;
  for (int k = 0; k < n; k++) {
    int widest = 0, w = 0;
    for (const char *p = t[k]; *p; ) {
      int c = next_char(&p);
      if (c == '\n') w = 0;
      else w += fig_char_width(c, bold);
      if (w > widest) widest = w;
    }
    out[k] = widest / 2048.0 * size * f->d->points / 72;
  }
}

double fig_width (const fig_t *f, const char *s, double size, int font) {
  double w = 0;
  if (s) fig_widths(f, &s, 1, size, font, &w);
  return w;
}

double fig_widest (const fig_t *f, const char *const *s, int n, double size, int font) {
  double *w = (double *) mi_alloc((size_t) (n > 0 ? n : 1), sizeof(double)), most = 0;
  fig_widths(f, s, n, size, font, w);
  for (int k = 0; k < n; k++) if (w[k] > most) most = w[k];
  return most;
}

int fig_lines (const char *s) {
  int n = 1;
  for (; s && *s; s++) n += *s == '\n';
  return n;
}

int fig_has_text (const char *s) { return s && *s; }


//======================================================
// Numbers and notes.
//======================================================
const char *fig_num (double x) {
  return mi_isnan(x) ? "NA" : mi_isfinite(x) ? mi_text("%.3g", x) : x > 0 ? "Inf" : "-Inf";
}

const char *fig_p_of (double p, int digits) { return mi_isnan(p) ? "NA" : p < DBL_EPSILON ? "<2e-16" : mi_format_to(p, digits); }
const char *fig_p (double p) { return fig_p_of(p, 3); }

// The significant digits of x, to seven, and the exponent of the first.
static int digits_of (double x, int *expo) {
  char buf[32];
  snprintf(buf, sizeof(buf), "%.6e", x);
  char *e = strchr(buf, 'e');
  int   n = 7;
  *expo = atoi(e + 1);
  for (char *c = e - 1; *c == '0'; c--) n--;
  return n < 1 ? 1 : n;
}

const char **fig_format (const double *x, int n) {
  int right = 0, left = 1, sig = 1, wide = 2, minus = 0;
  for (int k = 0; k < n; k++) {
    int e = 0, s = x[k] == 0 || !mi_isfinite(x[k]) ? 1 : digits_of(x[k], &e);
    if (s - e - 1 > right) right = s - e - 1;
    if ((e > 0 ? e + 1 : 1) + (x[k] < 0) > left) left = (e > 0 ? e + 1 : 1) + (x[k] < 0);
    if (s > sig) sig = s;
    if (abs(e) >= 100) wide = 3;
    if (x[k] < 0) minus = 1;
  }
  int fixed = left + (right ? right + 1 : 0) <= minus + (sig > 1 ? sig + 1 : 1) + 2 + wide;
  const char **out = (const char **) mi_alloc((size_t) (n > 0 ? n : 1), sizeof(char *));
  for (int k = 0; k < n; k++)
    out[k] = !mi_isfinite(x[k]) ? mi_format(x[k]) : fixed ? mi_text("%.*f", right, x[k]) : mi_text("%.*e", sig - 1, x[k]);
  return out;
}

const char *fig_notes (const char *const *parts, int n) {
  mi_text_t t = { NULL, 0, 0 };
  for (int k = 0; k < n; k++) if (fig_has_text(parts[k])) {
    if (t.n) mi_text_adds(&t, "; ");
    mi_text_adds(&t, parts[k]);
  }
  if (!t.n) return NULL;
  mi_text_end(&t);
  if (t.s[0] >= 'a' && t.s[0] <= 'z') t.s[0] = (char) (t.s[0] - 'a' + 'A');
  return t.s;
}


//======================================================
// Wrapping.
//======================================================
static const char *slice (const char *s, size_t n) {
  char *t = (char *) mi_alloc(n + 1, 1);
  memcpy(t, s, n);
  t[n] = '\0';
  return t;
}

static int is_digit (char c) { return c >= '0' && c <= '9'; }

// Whether the space at s[at] parts words: a statistic, "p = 0.01", "adj.
// R-squared = 0.14" or "KL: 0.3", is one word (level 0); where that is too wide,
// "adj." can be left on the line before (1); and then any space parts (2).
static int parts_here (const char *s, size_t at, int level) {
  if (level == 2) return 1;
  char was = at ? s[at - 1] : 0, next = s[at + 1];
  if (was == '=' || was == '<' || was == '>' || next == '=' || next == '<' || next == '>') return 0;
  if (was == ':' && (next == '-' || next == '+' || next == '.' || is_digit(next))) return 0;
  if (level == 0 && at >= 4 && strncmp(s + at - 4, "adj.", 4) == 0) return 0;
  return 1;
}

// plot_words(): the words of `p`, for lines `width` wide. *n of them.
static const char **words_of (const fig_t *f, const char *p, double width, double size, int font, int *n) {
  const char **w = (const char **) mi_alloc(1, sizeof(char *));
  w[0] = p;
  *n   = 1;
  for (int level = 0; level < 3; level++) {
    double *wide = (double *) mi_alloc((size_t) *n + 1, sizeof(double));
    fig_widths(f, w, *n, size, font, wide);
    size_t room = (size_t) *n;
    for (int k = 0; k < *n; k++) for (const char *c = w[k]; *c; c++) room += *c == ' ';
    const char **more = (const char **) mi_alloc(room + 1, sizeof(char *));
    int m = 0;
    for (int k = 0; k < *n; k++) {
      if (!(wide[k] > width)) { more[m++] = w[k]; continue; }
      size_t from = 0, at = 0;
      for (;; at++) if (!w[k][at] || (w[k][at] == ' ' && parts_here(w[k], at, level))) {
        if (at > from) more[m++] = slice(w[k] + from, at - from);
        from = at + 1;
        if (!w[k][at]) break;
      }
    }
    w  = more;
    *n = m;
  }
  return w;
}

// The words on lines no wider than `lim` where they can be: how many lines, and
// in *out (or NULL) the text.
static int lines_of (const fig_t *f, const char *const *w, int n, double lim, double size, int font, mi_text_t *out) {
  int         lines = 1;
  const char *cur   = w[0];
  for (int k = 1; k <= n; k++) {
    const char *next = k < n ? mi_text("%s %s", cur, w[k]) : NULL;
    if (next && fig_width(f, next, size, font) <= lim) { cur = next; continue; }
    if (out) { mi_text_adds(out, cur); if (k < n) mi_text_adds(out, "\n"); }
    if (k < n) { cur = w[k]; lines++; }
  }
  return lines;
}

const char *fig_wrap (const fig_t *f, const char *s, double width, double size, int font) {
  if (!fig_has_text(s) || !(width > 0) || fig_width(f, s, size, font) <= width) return s;
  mi_text_t t = { NULL, 0, 0 };
  for (const char *p = s; ; ) {
    size_t      len  = strcspn(p, "\n");
    const char *para = slice(p, len);
    int         n    = 0;
    const char **w   = fig_width(f, para, size, font) <= width ? NULL : words_of(f, para, width, size, font, &n);
    if (n < 2) mi_text_adds(&t, para);
    else {
      // Filling each line gives the number of lines; then the narrowest width
      // that keeps that number balances them.
      int    k  = lines_of(f, w, n, width, size, font, NULL);
      double lo = fig_widest(f, w, n, size, font), hi = width;
      for (int i = 0; i < 12; i++) {
        double mid = (lo + hi) / 2;
        if (lines_of(f, w, n, mid, size, font, NULL) <= k) hi = mid; else lo = mid;
      }
      lines_of(f, w, n, lines_of(f, w, n, hi, size, font, NULL) <= k ? hi : width, size, font, &t);
    }
    if (!p[len]) break;
    mi_text_adds(&t, "\n");
    p += len + 1;
  }
  return mi_text_end(&t);
}

const char *fig_ellipsize (const fig_t *f, const char *s, double width, double size, int font) {
  if (fig_width(f, s, size, font) <= width) return s;
  size_t      n   = strlen(s);
  const char *out = s;
  // (Whole characters: one byte that begins one is left at the least.)
  for (;;) {
    out = mi_text("%.*s...", (int) n, s);
    if (fig_width(f, out, size, font) <= width) return out;
    size_t m = n;
    do m--; while (m > 0 && ((unsigned char) s[m] & 0xC0) == 0x80);
    if (m == 0) return out;
    n = m;
  }
}

// plot_split2(): the label on two lines, parted at the space that makes them
// narrowest, or NULL without one.
static const char *on_two_lines (const fig_t *f, const char *s, double size, int font) {
  const char *best = NULL;
  double      least = INFINITY;
  for (const char *c = s; *c; c++) if (*c == ' ') {
    const char *two = mi_text("%.*s\n%s", (int) (c - s), s, c + 1);
    double      w   = fig_width(f, two, size, font);
    if (w < least) { least = w; best = two; }
  }
  return best;
}


//======================================================
// Category labels along an axis.
//======================================================
static int try_labels (const fig_t *f, const char *const *labels, const double *slot, int n, double size, int font,
                       double max_h, fig_fit_t *out) {
  const double s45 = sqrt(0.5);
  double  lh = fig_line(f, size), gap = 0.6 * lh, widest = 0;
  double *w  = (double *) mi_alloc((size_t) n, sizeof(double));
  int     level = 1, room45 = 1, room90 = 1;
  fig_widths(f, labels, n, size, font, w);
  for (int k = 0; k < n; k++) {
    if (!(w[k] + gap <= slot[k])) level = 0;
    if (!(slot[k] * s45 >= 1.25 * lh)) room45 = 0;
    if (!(slot[k] >= 1.25 * lh)) room90 = 0;
    if (w[k] > widest) widest = w[k];
  }
  const char **lab = (const char **) mi_alloc((size_t) n, sizeof(char *));
  for (int k = 0; k < n; k++) lab[k] = labels[k];
  out->labels = lab;
  out->size   = size;
  out->angle  = 0;

  if (!level || lh > max_h) {
    // Those too wide on two lines.
    int two = 2 * lh <= max_h, lines = 1;
    for (int k = 0; k < n && two; k++) if (w[k] + gap > slot[k]) {
      lab[k] = on_two_lines(f, labels[k], size, font);
      two    = lab[k] && fig_width(f, lab[k], size, font) + gap <= slot[k];
    }
    if (two) {
      fig_widths(f, lab, n, size, font, w);
      for (int k = 0; k < n; k++) if (fig_lines(lab[k]) > lines) lines = fig_lines(lab[k]);
      out->height = lines * lh;
    }
    else {
      double h45 = widest * s45 + lh * s45;
      for (int k = 0; k < n; k++) lab[k] = labels[k];
      if (room45 && h45 <= max_h)         { out->angle = 45; out->height = h45; }
      else if (room90 && widest <= max_h) { out->angle = 90; out->height = widest; }
      else return 0;
    }
  }
  else out->height = lh;

  for (int k = 0; k < n; k++) {
    out->left[k]  = out->angle == 0 ? w[k] / 2 : out->angle == 45 ? w[k] * s45 + lh * s45 / 2 : lh / 2;
    out->right[k] = out->angle == 0 ? w[k] / 2 : out->angle == 45 ? lh * s45 / 2 : lh / 2;
  }
  return 1;
}

void fig_fit_labels (const fig_t *f, const char *const *labels, const double *slot, int n, double size, int font,
                     double max_h, fig_fit_t *out) {
  const double least = 0.5;
  memset(out, 0, sizeof(*out));
  out->size = size;
  if (!n) return;
  out->left  = (double *) mi_alloc((size_t) n, sizeof(double));
  out->right = (double *) mi_alloc((size_t) n, sizeof(double));
  for (double s = size; ; s = s * 0.9 > least ? s * 0.9 : least) {
    if (try_labels(f, labels, slot, n, s, font, max_h, out)) return;
    if (s <= least) break;
  }
  // None fits: small and upright, so that none is left out.
  out->size   = least;
  out->angle  = 90;
  out->height = fig_widest(f, labels, n, least, font);
  for (int k = 0; k < n; k++) out->left[k] = out->right[k] = fig_line(f, least) / 2;
}

double fig_fit_rows (const fig_t *f, double slot, double size) {
  double s = mi_isfinite(slot) ? size * slot / (1.05 * fig_line(f, size)) : size;
  if (s > size) s = size;
  return s < 0.5 ? 0.5 : s;
}

void fig_slots (const double *at, int n, const double lim[2], double len, double *slot) {
  double per = len / fabs(lim[1] - lim[0]);
  for (int k = 0; k < n; k++) {
    slot[k] = n < 2 ? len : INFINITY;
    for (int j = 0; j < n; j++) if (j != k && fabs(at[j] - at[k]) * per < slot[k]) slot[k] = fabs(at[j] - at[k]) * per;
  }
}


//======================================================
// Labels of points, each clear of the others.
//======================================================
void fig_boxes_add (fig_boxes_t *b, fig_box_t x) {
  if (b->n == b->cap) {
    b->cap = b->cap ? 2 * b->cap : 32;
    fig_box_t *more = (fig_box_t *) mi_alloc((size_t) b->cap, sizeof(fig_box_t));
    if (b->n) memcpy(more, b->b, (size_t) b->n * sizeof(fig_box_t));
    b->b = more;
  }
  b->b[b->n++] = x;
}

static double covered (const fig_boxes_t *b, fig_box_t x) {
  double sum = 0;
  for (int k = 0; k < b->n; k++) {
    double w = fmin(x.x1, b->b[k].x1) - fmax(x.x0, b->b[k].x0), h = fmin(x.y1, b->b[k].y1) - fmax(x.y0, b->b[k].y0);
    if (w > 0 && h > 0) sum += w * h;
  }
  return sum;
}

// plot_fit_names(): labels for a plot region `room` wide: on two lines, or
// all smaller, and what is still too wide cut short. Returns their size.
static double fit_names (const fig_t *f, const char *const *labels, int n, double room, double size, int font, const char **out) {
  double  least = size < 0.6 ? size : 0.6;
  double *w     = (double *) mi_alloc((size_t) n + 1, sizeof(double));
  for (;;) {
    int fit = 1;
    fig_widths(f, labels, n, size, font, w);
    for (int k = 0; k < n; k++) {
      const char *two = w[k] > room ? on_two_lines(f, labels[k], size, font) : NULL;
      out[k] = two ? two : labels[k];
      if (w[k] > room && !(fig_width(f, out[k], size, font) <= room)) fit = 0;
    }
    if (size <= least || fit) break;
    size = size * 0.9 > least ? size * 0.9 : least;
  }
  for (int k = 0; k < n; k++) if (fig_width(f, out[k], size, font) > room) {
    mi_text_t t = { NULL, 0, 0 };
    for (const char *p = out[k]; ; ) {
      size_t len = strcspn(p, "\n");
      mi_text_adds(&t, fig_ellipsize(f, slice(p, len), room, size, font));
      if (!p[len]) break;
      mi_text_adds(&t, "\n");
      p += len + 1;
    }
    out[k] = mi_text_end(&t);
  }
  return size;
}

// Inside lo to hi, as near v as a label of half-width m can be.
static double inside (double v, double lo, double hi, double m) {
  return 2 * m >= hi - lo ? (lo + hi) / 2 : fmin(fmax(v, lo + m), hi - m);
}

typedef struct { double dx, dy; } step_t;

// Where a label may go, the nearest first: above, below, right, left, then
// further off; before these, beyond the tip of an arrow from the origin.
#define N_PLACES 41
static int places (double w, double h, int tips, double dx, double dy, step_t *to) {
  const double gap = 0.06, up = h / 2 + gap, side = w / 2 + gap;
  int n = 0;
  if (tips) {
    double fx = side / fmax(fabs(dx), 1e-6), fy = up / fmax(fabs(dy), 1e-6), by = fx < fy ? fx : fy;
    to[n++] = (step_t) { dx * by, dy * by };
  }
  to[n++] = (step_t) { 0, up };
  to[n++] = (step_t) { 0, -up };
  to[n++] = (step_t) { side, 0 };
  to[n++] = (step_t) { -side, 0 };
  for (int k = 1; k <= 6; k++) {
    double s = k * h;
    to[n++] = (step_t) { 0, s + up };
    to[n++] = (step_t) { 0, -s - up };
    to[n++] = (step_t) { side, s };
    to[n++] = (step_t) { side, -s };
    to[n++] = (step_t) { -side, s };
    to[n++] = (step_t) { -side, -s };
  }
  return n;
}

void fig_place (const fig_t *f, const double *x, const double *y, const char *const *labels, int n, double size, int font,
                int tips, const fig_boxes_t *taken, fig_placed_t *out) {
  double r[4];
  fig_region(f, r);
  double rx0 = r[0] + 0.03, rx1 = r[1] - 0.03, ry0 = r[2] + 0.03, ry1 = r[3] - 0.03;
  size_t m = (size_t) (n > 0 ? n : 1);
  memset(out, 0, sizeof(*out));
  out->n      = n;
  out->font   = font;
  out->labels = (const char **) mi_alloc(m, sizeof(char *));
  double *v = (double *) mi_alloc(7 * m, sizeof(double)), *ix = v + 4 * m, *iy = v + 5 * m, *w = v + 6 * m;
  out->px = v;
  out->py = v + m;
  out->x  = v + 2 * m;
  out->y  = v + 3 * m;
  out->far   = (char *) mi_alloc(2 * m, 1);
  out->clear = out->far + m;
  memset(out->far, 0, 2 * m);
  out->box   = (fig_box_t *) mi_alloc(m, sizeof(fig_box_t));
  out->size  = fit_names(f, labels, n, 0.55 * (rx1 - rx0), size, font, out->labels);
  fig_widths(f, out->labels, n, out->size, font, w);

  mi_key_t key;
  int     *order = (int *) mi_alloc(2 * m, sizeof(int));
  for (int k = 0; k < n; k++) {
    out->px[k] = x[k];
    out->py[k] = y[k];
    ix[k]      = fig_x(f, x[k]);
    iy[k]      = -fig_y(f, y[k]);
    order[k]   = k;
  }
  memset(&key, 0, sizeof(key));
  key.d = iy;
  if (!tips && n > 1) mi_order(&key, 1, n, order, order + m);
  for (int k = 0; k < n; k++) iy[k] = -iy[k];

  fig_boxes_t placed = { NULL, 0, 0 };
  for (int k = 0; taken && k < taken->n; k++) fig_boxes_add(&placed, taken->b[k]);
  double line = fig_line(f, out->size);
  for (int j = 0; j < n; j++) {
    int       i = order[j];
    fig_box_t none = { 0, 0, 0, 0 };
    out->box[i] = none;
    if (!mi_isfinite(ix[i]) || !mi_isfinite(iy[i])) { out->x[i] = out->y[i] = MI_NA_REAL; out->clear[i] = 1; continue; }
    double wi = w[i] + 0.04, hi = fig_lines(out->labels[i]) * line * 0.9 + 0.02;
    step_t to[N_PLACES];
    int    n_to = places(wi, hi, tips, ix[i] - fig_x(f, 0), iy[i] - fig_y(f, 0), to);
    double best = INFINITY, over = 0, bx = 0, by = 0;
    for (int k = 0; k < n_to && best != 0; k++) {
      double    px = inside(ix[i] + to[k].dx, rx0, rx1, wi / 2), py = inside(iy[i] + to[k].dy, ry0, ry1, hi / 2);
      fig_box_t b  = { px - wi / 2, px + wi / 2, py - hi / 2, py + hi / 2 };
      double    o  = covered(&placed, b);
      // (Moved in from the edge, a label could cover its own point.)
      int       on = ix[i] > b.x0 && ix[i] < b.x1 && iy[i] > b.y0 && iy[i] < b.y1;
      double    p  = o + on * wi * hi / 2;
      if (p < best) { best = p; over = o; bx = px; by = py; out->box[i] = b; }
    }
    out->x[i] = fig_ux(f, bx);
    out->y[i] = fig_uy(f, by);
    fig_box_t b   = out->box[i];
    double    ox  = fmax(fmax(b.x0 - ix[i], ix[i] - b.x1), 0), oy = fmax(fmax(b.y0 - iy[i], iy[i] - b.y1), 0);
    out->far[i]   = sqrt(ox * ox + oy * oy) > line;
    out->clear[i] = over == 0;
    fig_boxes_add(&placed, b);
  }
}

void fig_label (fig_t *f, const char *role, const double *x, const double *y, const char *const *labels, int n,
                const char *const *color, double size, int font) {
  if (n <= 0) return;
  double halo[2] = { fig_width(f, "x", size, 1) * 0.15, f->d->cap * f->cex * size * 0.15 };
  fig_mark(f, "text", role, FIG_DATA, 0, "x", fig_vec(x, n), "y", fig_vec(y, n), "label", mi_strings(labels, n),
           "size", mi_dbl(size), "font", mi_int(font), "color", fig_strs(color, n),
           "h", mi_dbl(0.5), "v", mi_dbl(MI_NA_REAL), "angle", mi_dbl(0),
           "halo", mi_string(f->d->bg ? f->d->bg : "#FFFFFF"), "halo_width", fig_vec(halo, 2), NULL);
}

void fig_draw_placed (fig_t *f, const char *role, const fig_placed_t *p, const char *const *color) {
  int     m = 0;
  size_t  n = (size_t) (p->n > 0 ? p->n : 1);
  double *v = (double *) mi_alloc(4 * n, sizeof(double));
  for (int k = 0; k < p->n; k++) if (p->far[k]) {
    v[m] = p->px[k]; v[n + m] = p->py[k]; v[2 * n + m] = p->x[k]; v[3 * n + m] = p->y[k];
    m++;
  }
  // A thin line to a point whose label had to move far from it.
  if (m) fig_mark(f, "segments", role, FIG_DATA, 0, "x", fig_vec(v, m), "y", fig_vec(v + n, m),
                  "x1", fig_vec(v + 2 * n, m), "y1", fig_vec(v + 3 * n, m),
                  "color", mi_string(FIG_MUTED), "width", mi_dbl(0.7), NULL);
  fig_label(f, role, p->x, p->y, p->labels, p->n, color, p->size, p->font);
}
