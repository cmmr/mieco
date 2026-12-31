// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// A figure as PNG (figure_file.h; ISO/IEC 15948): its shapes drawn with smooth edges.
// Every shape, a line's or a letter's too, becomes polygons, and a pixel takes as
// much of its colour as it covers of it: exactly along 16 lines in each row.
// The usual way to fill polygons by lines, written for this.

#include "figure_file.h"

typedef struct { double x0, y0, x1, y1; int up; } edge_t;   // y0 < y1; `up`: it ran the other way.

typedef struct {
  double         scale;              // Pixels to the point.
  int            w, h;
  unsigned char *rgb;                // Rows from the top.
  const char    *title;
  double         region[4], clip[4]; // x0, y0, x1, y1, in pixels: the panel's, and what is drawn in.
  // The shape: its edges, and where its outline is.
  edge_t        *edge;
  size_t         n, cap;
  double         x, y;
  // For each row the first of its edges, for each edge the next, and those that cross the line at hand.
  int           *row, *next, *live;
  double        *at, *cover;
  size_t         live_cap;
  // Corners of the outline that a line follows, and where its parts end.
  double        *pt;
  size_t         n_pt, pt_cap;
  // How the letters are placed.
  const fig_string_t *string;
  const fig_letters_t *letters;
  double         pen_x;
  int            outline;
  fig_fonts_t    fonts;
} png_t;

#define LINES 16


//======================================================
// Shapes: edges, then the pixels that they enclose.
//======================================================
static void *grown (void *old, size_t n, size_t *cap, size_t size) {
  if (n < *cap) return old;
  size_t more = *cap ? 2 * *cap : 256;
  void  *p    = mi_alloc(more, size);
  if (n) memcpy(p, old, n * size);
  *cap = more;
  return p;
}

static void add_edge (png_t *p, double x0, double y0, double x1, double y1) {
  if (y0 == y1 || !mi_isfinite(x0 + x1 + y0 + y1)) return;
  p->edge = (edge_t *) grown(p->edge, p->n, &p->cap, sizeof(edge_t));
  edge_t e = { x0, y0, x1, y1, 1 };
  if (y0 > y1) { e.x0 = x1; e.y0 = y1; e.x1 = x0; e.y1 = y0; e.up = -1; }
  p->edge[p->n++] = e;
}

// Colours the pixels where the edges wind round (not 0 times), and forgets the edges.
static void fill (png_t *p, const char *color) {
  size_t n = p->n;
  int    c[4];
  p->n = 0;
  if (!n || !color) return;
  fig_rgba(color, c);

  // The rows that it is in, and which edges begin in each.
  double top = INFINITY, foot = -INFINITY;
  for (size_t k = 0; k < n; k++) { top = fmin(top, p->edge[k].y0); foot = fmax(foot, p->edge[k].y1); }
  top  = fmax(top,  p->clip[1]);
  foot = fmin(foot, p->clip[3]);
  if (!(top < foot)) return;
  int from = (int) floor(top), to = (int) ceil(foot);
  if (to > p->h) to = p->h;
  if (n > p->live_cap) {
    p->live_cap = 2 * n;
    p->next = (int *) mi_alloc(2 * p->live_cap, sizeof(int));
    p->live = p->next + p->live_cap;
    p->at   = (double *) mi_alloc(p->live_cap, sizeof(double));
  }
  for (int r = from; r < to; r++) p->row[r] = -1;
  for (size_t k = 0; k < n; k++) {
    const edge_t *e = &p->edge[k];
    if (e->y1 <= from || e->y0 >= to) continue;
    int r = e->y0 <= from ? from : (int) e->y0;
    p->next[k] = p->row[r];
    p->row[r]  = (int) k;
  }

  // `cover`: of the row, two numbers a pixel: what of it is covered by an end of a stretch, and
  // where stretches of whole pixels begin (+) and end (-).
  int     m = 0;
  double *cover = p->cover, x0 = fmax(p->clip[0], 0), x1 = fmin(p->clip[2], p->w);
  if (!(x0 < x1)) return;
  for (int r = from; r < to; r++) {
    for (int k = p->row[r]; k >= 0; k = p->next[k]) p->live[m++] = k;
    int lo = p->w, hi = -1;
    for (int j = 0; j < LINES; j++) {
      double y = r + (j + 0.5) / LINES;
      if (y < p->clip[1] || y >= p->clip[3]) continue;
      // Where the edges cross the line, in order (which is nearly that of the line above).
      for (int i = 0; i < m; i++) {
        const edge_t *e = &p->edge[p->live[i]];
        int    k = p->live[i], q = i;
        double x = y < e->y0 || y >= e->y1 ? INFINITY : e->x0 + (y - e->y0) * ((e->x1 - e->x0) / (e->y1 - e->y0));
        for (; q > 0 && p->at[q - 1] > x; q--) { p->at[q] = p->at[q - 1]; p->live[q] = p->live[q - 1]; }
        p->at[q]   = x;
        p->live[q] = k;
      }
      int turns = 0;
      for (int i = 0; i + 1 < m && p->at[i] < INFINITY; i++) {
        turns += p->edge[p->live[i]].up;
        if (!turns) continue;
        double a = fmax(p->at[i], x0), b = fmin(p->at[i + 1], x1);
        if (!(a < b)) continue;
        int ia = (int) a, ib = (int) b;
        if (ia < lo) lo = ia;
        if (ib > hi) hi = ib;
        if (ia == ib) { cover[2 * ia] += b - a; continue; }
        cover[2 * ia] += ia + 1 - a;
        cover[2 * ib] += b - ib;
        cover[2 * (ia + 1) + 1] += 1;
        cover[2 * ib + 1]       -= 1;
      }
    }
    // The colours. (The place after the last pixel has only an end.)
    double whole = 0;
    for (int i = lo; i <= hi; i++) {
      whole += cover[2 * i + 1];
      double a = (whole + cover[2 * i]) / LINES * c[3] / 255;
      cover[2 * i] = cover[2 * i + 1] = 0;
      if (i >= p->w || !(a > 0)) continue;
      if (a > 1) a = 1;
      unsigned char *px = p->rgb + 3 * ((size_t) r * (size_t) p->w + (size_t) i);
      for (int k = 0; k < 3; k++) px[k] = (unsigned char) (px[k] + a * (c[k] - px[k]) + 0.5);
    }
    // Edges that end in this row are done.
    int left = 0;
    for (int i = 0; i < m; i++) if (p->edge[p->live[i]].y1 > r + 1) p->live[left++] = p->live[i];
    m = left;
  }
}


//======================================================
// Lines: a rectangle for each piece, and a circle at each
// corner and each end. All turn the same way, so where
// they overlap is filled too.
//======================================================
static int steps_of (double r) {   // Corners of a circle that are at most 0.03 pixels off it.
  double a = r > 0.05 ? acos(1 - 0.03 / r) : 1;
  int    n = (int) ceil(M_PI / a);
  return n < 6 ? 6 : n > 400 ? 400 : n;
}
static void add_circle (png_t *p, double x, double y, double r) {
  int    n  = steps_of(r);
  double x0 = x + r, y0 = y;
  for (int k = 1; k <= n; k++) {
    double a = 2 * M_PI * k / n, x1 = k < n ? x + r * cos(a) : x + r, y1 = k < n ? y - r * sin(a) : y;
    add_edge(p, x0, y0, x1, y1);
    x0 = x1;
    y0 = y1;
  }
}
static void add_piece (png_t *p, const double *a, const double *b, double r) {
  double dx = b[0] - a[0], dy = b[1] - a[1], len = sqrt(dx * dx + dy * dy);
  if (!(len > 0)) return;
  double nx = -dy / len * r, ny = dx / len * r;
  add_edge(p, a[0] + nx, a[1] + ny, b[0] + nx, b[1] + ny);
  add_edge(p, b[0] + nx, b[1] + ny, b[0] - nx, b[1] - ny);
  add_edge(p, b[0] - nx, b[1] - ny, a[0] - nx, a[1] - ny);
  add_edge(p, a[0] - nx, a[1] - ny, a[0] + nx, a[1] + ny);
}

// The line along the m points of p->pt, which goes back to the first if `closed`.
static void add_line (png_t *p, const fig_ink_t *ink, int closed) {
  size_t        m  = p->n_pt;
  const double *pt = p->pt;
  double        r  = ink->width * p->scale / 2;
  p->n_pt = 0;
  if (m < 2) return;
  size_t pieces = closed ? m : m - 1;
#define POINT(k) (pt + 2 * ((k) % m))
  if (!ink->n_dash) {
    for (size_t k = 0; k < pieces; k++) add_piece(p, POINT(k), POINT(k + 1), r);
    for (size_t k = 0; k < m; k++) if (closed || (k > 0 && k + 1 < m) || !ink->butt) add_circle(p, pt[2 * k], pt[2 * k + 1], r);
    return;
  }
  double total = 0, left = ink->dash[0] * p->scale;
  int    d = 0;
  for (int k = 0; k < ink->n_dash; k++) total += ink->dash[k] * p->scale;
  if (!(total > 0)) return; // # nocov
  double from[2] = { pt[0], pt[1] };
  if (!ink->butt) add_circle(p, pt[0], pt[1], r);
  for (size_t k = 0; k < pieces; k++) {
    const double *b = POINT(k + 1);
    for (;;) {
      double dx = b[0] - from[0], dy = b[1] - from[1], len = sqrt(dx * dx + dy * dy);
      int    on = d % 2 == 0;
      if (len > 1e5) {
        // (Far out of the picture: not worth its dashes.)
        add_piece(p, from, b, r);
        from[0] = b[0];
        from[1] = b[1];
        break;
      }
      if (len < left) {
        // (The corner is in the dash, or the line ends in it.)
        if (on) add_piece(p, from, b, r);
        if (on && (k + 1 < pieces || !ink->butt)) add_circle(p, b[0], b[1], r);
        left -= len;
        from[0] = b[0];
        from[1] = b[1];
        break;
      }
      double f = len > 0 ? left / len : 1, to[2] = { from[0] + f * dx, from[1] + f * dy };
      if (on) add_piece(p, from, to, r);
      if (!ink->butt) add_circle(p, to[0], to[1], r);
      from[0] = to[0];
      from[1] = to[1];
      d       = (d + 1) % ink->n_dash;
      left    = ink->dash[d] * p->scale;
    }
  }
#undef POINT
}

static void add_point (png_t *p, double x, double y) {
  if (p->n_pt && p->pt[2 * p->n_pt - 2] == x && p->pt[2 * p->n_pt - 1] == y && p->n_pt > 1) return;
  p->pt = (double *) grown(p->pt, p->n_pt, &p->pt_cap, 2 * sizeof(double));
  p->pt[2 * p->n_pt]     = x;
  p->pt[2 * p->n_pt + 1] = y;
  p->n_pt++;
}


//======================================================
// The pen.
//======================================================
int fig_png_size (double w, double h, double scale, double pixels[2]) {
  // (2.5 inches of 101 pixels are 253, though w * scale is a little less than 252.5.)
  double x = pixels[0] = fmax(floor(w * scale + 0.500001), 1), y = pixels[1] = fmax(floor(h * scale + 0.500001), 1);
  return x <= 32767 && y <= 32767 && x * y <= (1 << 28);
}

static void png_page (void *ctx, double w, double h, const char *title, const char *background) {
  png_t *p = (png_t *) ctx;
  double size[2];
  if (!fig_png_size(w, h, p->scale, size))
    mi_input_error("dpi", NULL, "A figure of %.0f by %.0f pixels is too large for a PNG file: " FIG_PNG_LIMITS ". Give a smaller `dpi`, `width` or `height`.", size[0], size[1]);
  p->w     = (int) size[0];
  p->h     = (int) size[1];
  p->title = title ? title : "";
  size_t n = 3 * (size_t) p->w * (size_t) p->h;
  p->rgb   = (unsigned char *) mi_alloc(n, 1);
  p->row   = (int *) mi_alloc((size_t) p->h, sizeof(int));
  p->cover = (double *) mi_alloc(2 * (size_t) p->w + 4, sizeof(double));
  memset(p->rgb, 255, n);
  for (int k = 0; k < 2 * p->w + 4; k++) p->cover[k] = 0;
  p->clip[2] = p->w;
  p->clip[3] = p->h;
  if (!background) return;
  add_edge(p, 0, 0, 0, p->h);
  add_edge(p, p->w, p->h, p->w, 0);
  fill(p, background);
}

static void png_panel (void *ctx, const double *region) {
  png_t *p = (png_t *) ctx;
  if (!region) return;
  p->region[0] = region[0] * p->scale;
  p->region[1] = region[1] * p->scale;
  p->region[2] = (region[0] + region[2]) * p->scale;
  p->region[3] = (region[1] + region[3]) * p->scale;
}
static void png_group (void *ctx, const char *role, int clip) {
  png_t *p = (png_t *) ctx;
  (void) role;
  p->clip[0] = clip ? fmax(p->region[0], 0) : 0;
  p->clip[1] = clip ? fmax(p->region[1], 0) : 0;
  p->clip[2] = clip ? fmin(p->region[2], p->w) : p->w;
  p->clip[3] = clip ? fmin(p->region[3], p->h) : p->h;
}
static void png_group_end (void *ctx) { png_group(ctx, NULL, 0); }

// The path's parts, one after the other: their edges, or the lines along them.
static void trace (png_t *p, const fig_path_t *path, const fig_ink_t *line) {
  const double *at = path->at;
  double        z  = p->scale;
  p->n_pt = 0;
  for (const char *o = path->op; ; o++) {
    int closed = *o == 'Z';
    if (closed || *o == 'M' || *o == 'O' || !*o) {
      if (line) add_line(p, line, closed);
      else for (size_t k = 0; k < p->n_pt && p->n_pt > 1; k++) {
        size_t j = (k + 1) % p->n_pt;
        add_edge(p, p->pt[2 * k], p->pt[2 * k + 1], p->pt[2 * j], p->pt[2 * j + 1]);
      }
      p->n_pt = 0;
    }
    if (!*o) return;
    if (closed) continue;
    if (*o == 'O') {
      double x = z * at[0], y = z * at[1], r = z * at[2];
      int    n = steps_of(r + (line ? line->width * z / 2 : 0));
      at += 4;
      for (int k = 0; k < n; k++) add_point(p, x - r * cos(2 * M_PI * k / n), y - r * sin(2 * M_PI * k / n));
      if (line) add_line(p, line, 1);
      else for (int k = 0; k < n; k++) add_edge(p, p->pt[2 * k], p->pt[2 * k + 1], p->pt[2 * ((k + 1) % n)], p->pt[2 * ((k + 1) % n) + 1]);
      p->n_pt = 0;
      continue;
    }
    add_point(p, z * at[0], z * at[1]);
    at += 2;
  }
}

static void png_path (void *ctx, const fig_path_t *path, const fig_ink_t *ink) {
  png_t *p = (png_t *) ctx;
  if (ink->fill)   { trace(p, path, NULL); fill(p, ink->fill); }
  if (ink->stroke) { trace(p, path, ink);  fill(p, ink->stroke); }
}

static void png_rect (void *ctx, double x, double y, double w, double h, const fig_ink_t *ink) {
  png_t *p = (png_t *) ctx;
  double at[8] = { x, y, x + w, y, x + w, y + h, x, y + h };
  if (ink->crisp) for (int k = 0; k < 8; k++) at[k] = floor(at[k] * p->scale + 0.5) / p->scale;   // (So that no seam is seen.)
  fig_path_t path = { "MLLLZ", at };
  png_path(ctx, &path, ink);
}

// Cells: each pixel is the mean of what of them it covers.
static void png_image (void *ctx, const fig_cells_t *c) {
  png_t *p  = (png_t *) ctx;
  double x0 = c->x * p->scale, y0 = c->y * p->scale, w = c->w * p->scale / (double) c->nx, h = c->h * p->scale / (double) c->ny;
  double cx = x0 + w * (double) c->nx, cy = y0 + h * (double) c->ny;
  int   *rgba = (int *) mi_alloc(4 * (size_t) (c->k + 1), sizeof(int));
  for (int k = 0; k <= c->k; k++) {
    if (k && c->color[k - 1]) fig_rgba(c->color[k - 1], rgba + 4 * k);
    else rgba[4 * k] = rgba[4 * k + 1] = rgba[4 * k + 2] = rgba[4 * k + 3] = 0;
  }
  double left = fmax(x0, p->clip[0]), right = fmin(cx, p->clip[2]), top = fmax(y0, p->clip[1]), foot = fmin(cy, p->clip[3]);
  for (int r = (int) top; r < foot; r++) for (int i = (int) left; i < right; i++) {
    double a = fmax(i, left), b = fmin(i + 1, right), t = fmax(r, top), f = fmin(r + 1, foot), sum[4] = { 0, 0, 0, 0 };
    for (size_t v = (size_t) ((t - y0) / h); v < c->ny && y0 + (double) v * h < f; v++) {
      double high = fmin(f, y0 + (double) (v + 1) * h) - fmax(t, y0 + (double) v * h);
      if (!(high > 0)) continue;
      for (size_t u = (size_t) ((a - x0) / w); u < c->nx && x0 + (double) u * w < b; u++) {
        double wide = fmin(b, x0 + (double) (u + 1) * w) - fmax(a, x0 + (double) u * w);
        int    q    = c->cell[u + c->nx * (c->ny - 1 - v)];
        if (!(wide > 0) || q == MI_NA_INT || q < 1 || q > c->k) continue;
        double part = high * wide * rgba[4 * q + 3] / 255;
        for (int k = 0; k < 3; k++) sum[k] += part * rgba[4 * q + k];
        sum[3] += part;
      }
    }
    unsigned char *px = p->rgb + 3 * ((size_t) r * (size_t) p->w + (size_t) i);
    double         on = fmin(sum[3], 1);
    for (int k = 0; k < 3; k++) px[k] = (unsigned char) fmin(255, px[k] * (1 - on) + sum[k] + 0.5);
  }
}


//======================================================
// Letters.
//======================================================
// From a letter's own units to pixels.
static void place (const png_t *p, double u, double v, double *x, double *y) {
  const fig_string_t  *t = p->string;
  const fig_letters_t *l = p->letters;
  double e = l->size / FIG_EM, lx = l->x + e * (p->pen_x + l->stretch * u + (l->slanted ? FIG_SLANT * v : 0)), ly = l->y - e * v;
  double a = t->turned ? t->angle * M_PI / 180 : 0, c = cos(a), s = sin(a);
  *x = p->scale * (t->x0 + lx * c + ly * s);
  *y = p->scale * (t->y0 - lx * s + ly * c);
}
static void end_outline (png_t *p) {
  fig_ink_t ink = { NULL, NULL, p->string->halo, { 0, 0, 0, 0 }, 0, 0, 0 };
  if (p->outline) { add_line(p, &ink, 1); return; }
  for (size_t k = 0; k < p->n_pt; k++) {
    size_t j = (k + 1) % p->n_pt;
    add_edge(p, p->pt[2 * k], p->pt[2 * k + 1], p->pt[2 * j], p->pt[2 * j + 1]);
  }
  p->n_pt = 0;
}
static void letter_move (void *ctx, double x, double y) {
  png_t *p = (png_t *) ctx;
  end_outline(p);
  place(p, x, y, &p->x, &p->y);
  add_point(p, p->x, p->y);
}
static void letter_line (void *ctx, const double *c, double x, double y) {
  png_t *p = (png_t *) ctx;
  double x2, y2, cx, cy;
  place(p, x, y, &x2, &y2);
  if (c) {
    // (A parabola in n pieces is at most a quarter of |a - 2 c + b| / n^2 off.)
    place(p, c[0], c[1], &cx, &cy);
    double ax = p->x - 2 * cx + x2, ay = p->y - 2 * cy + y2;
    int    n  = (int) ceil(sqrt(sqrt(ax * ax + ay * ay) / (4 * 0.03)));
    if (n > 100) n = 100;
    for (int k = 1; k < n; k++) {
      double t = (double) k / n, s = 1 - t;
      add_point(p, s * s * p->x + 2 * s * t * cx + t * t * x2, s * s * p->y + 2 * s * t * cy + t * t * y2);
    }
  }
  add_point(p, x2, y2);
  p->x = x2;
  p->y = y2;
}

static void put_letters (void *ctx, const fig_letters_t *l) {
  static const fig_outline_t TO = { letter_move, letter_line };
  png_t            *p = (png_t *) ctx;
  const fig_font_t *f = &p->fonts.font[l->bold];
  p->letters = l;
  // (Outlines of letters turn the other way than lines do, so a halo is drawn beside what it is round.)
  for (p->outline = 0; p->outline <= (p->string->halo > 0); p->outline++) {
    p->pen_x = 0;
    for (int k = 0; k < l->n; k++) {
      fig_glyph_outline(f, l->glyph[k], &TO, p);
      end_outline(p);
      fill(p, p->string->color);
      p->pen_x += fig_advance(f, l->glyph[k]);
    }
  }
}
static void png_text (void *ctx, const fig_string_t *t) {
  png_t *p  = (png_t *) ctx;
  p->string = t;
  p->n_pt   = 0;
  fig_letters(&p->fonts, t, put_letters, p);
}


//======================================================
// The file.
//======================================================
static void be32 (mi_text_t *t, uint32_t v) {
  char b[4] = { (char) (v >> 24), (char) (v >> 16 & 255), (char) (v >> 8 & 255), (char) (v & 255) };
  mi_text_add(t, b, 4);
}
static void chunk (mi_text_t *out, const char *type, const char *s, size_t n) {
  uint32_t crc = 0xFFFFFFFFu;
  be32(out, (uint32_t) n);
  size_t from = out->n;
  mi_text_add(out, type, 4);
  mi_text_add(out, s, n);
  for (size_t k = from; k < out->n; k++) {
    crc ^= (unsigned char) out->s[k];
    for (int j = 0; j < 8; j++) crc = crc & 1 ? 0xEDB88320u ^ crc >> 1 : crc >> 1;
  }
  be32(out, ~crc);
}

// The colours of the picture as a list, sorted, when there are at most 256: how many; else 0.
static int palette_of (const png_t *p, uint32_t *list) {
  size_t   n = (size_t) p->w * (size_t) p->h;
  uint32_t last = 0xFFFFFFFFu;
  int      m = 0;
  for (size_t k = 0; k < n; k++) {
    const unsigned char *px = p->rgb + 3 * k;
    uint32_t v = (uint32_t) px[0] << 16 | (uint32_t) px[1] << 8 | px[2];
    if (v == last) continue;
    last = v;
    int lo = 0, hi = m;
    while (lo < hi) { int mid = (lo + hi) / 2; if (list[mid] < v) lo = mid + 1; else hi = mid; }
    if (lo < m && list[lo] == v) continue;
    if (m == 256) return 0;
    memmove(list + lo + 1, list + lo, (size_t) (m - lo) * sizeof *list);
    list[lo] = v;
    m++;
  }
  return m;
}

static void png_end (void *ctx) { (void) ctx; }

const char *fig_png (const mi_node *figure, double dpi, size_t *n, const char **lacks) {
  static const fig_pen_t PEN = { png_page, png_panel, png_group, png_group_end, png_path, png_rect, png_text, png_image, png_end };
  png_t *p = (png_t *) mi_alloc(1, sizeof(png_t));
  memset(p, 0, sizeof *p);
  p->scale = dpi / 72;
  fig_fonts(&p->fonts);
  fig_draw(figure, &PEN, p);
  *lacks = fig_lacks(&p->fonts);

  mi_text_t out = { NULL, 0, 0 }, t = { NULL, 0, 0 };
  mi_text_add(&out, "\x89PNG\r\n\x1A\n", 8);
  uint32_t list[256];
  int      m = palette_of(p, list);
  be32(&t, (uint32_t) p->w);
  be32(&t, (uint32_t) p->h);
  char how[5] = { 8, m ? 3 : 2, 0, 0, 0 };
  mi_text_add(&t, how, 5);
  chunk(&out, "IHDR", t.s, t.n);
  if (m) {
    t.n = 0;
    for (int k = 0; k < m; k++) { char c[3] = { (char) (list[k] >> 16), (char) (list[k] >> 8 & 255), (char) (list[k] & 255) }; mi_text_add(&t, c, 3); }
    chunk(&out, "PLTE", t.s, t.n);
  }
  // Pixels to the metre, and the title.
  t.n = 0;
  uint32_t metre = (uint32_t) fmin(dpi / 0.0254 + 0.5, 2147483647);
  be32(&t, metre);
  be32(&t, metre);
  mi_text_add(&t, "\1", 1);
  chunk(&out, "pHYs", t.s, t.n);
  if (*p->title) {
    t.n = 0;
    mi_text_add(&t, "Title\0\0\0\0\0", 10);
    mi_text_adds(&t, p->title);
    chunk(&out, "iTXt", t.s, t.n);
  }

  // Each row as what it adds to the pixel at its left or to the row above, whichever has the
  // smaller numbers; one of numbers of a list, as it is.
  size_t wide = (size_t) p->w * (m ? 1 : 3), rows = (wide + 1) * (size_t) p->h;
  char  *data = (char *) mi_alloc(rows, 1);
  for (int r = 0; r < p->h; r++) {
    const unsigned char *px = p->rgb + 3 * (size_t) p->w * (size_t) r;
    unsigned char       *to = (unsigned char *) data + (wide + 1) * (size_t) r;
    if (m) {
      int at = 0;
      *to++  = 0;
      for (int i = 0; i < p->w; i++, px += 3) {
        uint32_t v = (uint32_t) px[0] << 16 | (uint32_t) px[1] << 8 | px[2];
        if (list[at] != v) {
          int lo = 0, hi = m - 1;
          while (lo < hi) { int mid = (lo + hi) / 2; if (list[mid] < v) lo = mid + 1; else hi = mid; }
          at = lo;
        }
        *to++ = (unsigned char) at;
      }
      continue;
    }
    const unsigned char *above  = r ? px - wide : NULL;
    size_t               sum[2] = { 0, 0 };
    for (size_t k = 0; k < wide; k++) for (int up1 = 0; up1 < 2; up1++) {
      int d = (signed char) (unsigned char) (px[k] - (up1 ? (above ? above[k] : 0) : k >= 3 ? px[k - 3] : 0));
      sum[up1] += (size_t) (d < 0 ? -d : d);
    }
    int up = above && sum[1] <= sum[0];
    *to++  = up ? 2 : 1;
    for (size_t k = 0; k < wide; k++) to[k] = (unsigned char) (px[k] - (up ? above[k] : k >= 3 ? px[k - 3] : 0));
  }
  t.n = 0;
  fig_zlib(data, rows, &t);
  chunk(&out, "IDAT", t.s, t.n);
  chunk(&out, "IEND", "", 0);
  *n = out.n;
  return out.s;
}
