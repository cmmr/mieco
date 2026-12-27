// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Sets and what they share (figure.h, plot.h): Venn diagrams of 2 to 5 sets, in a fixed
// layout or with areas in proportion to the values (Euler diagrams), and UpSet plots; of
// shared_features(), varpart() and varpart_hierarchical(). Ported from mieco's own R code,
// whose functions are named here.
//
// The fit of an Euler diagram is euler.c's, which follows eunoia 1.12.1 (MIT; its license is
// there). How the figure is turned and its parts are set side by side follows eunoia's
// src/fitter/normalize.rs and packing.rs.
//
// A region is an integer mask: bit i is on when it is inside set i. The values of the
// 2^k - 1 regions of k sets are vectors by mask, the region 1 first.

#include "plot.h"
#include "call.h"
#include "euler.h"
#include "ord.h"

#define MOST 5                    // Sets, and
#define REGIONS 31                // their regions.
static int    is      (const char *a, const char *b) { return a && b && strcmp(a, b) == 0; }
static double larger  (double a, double b) { return a > b ? a : b; }
static double smaller (double a, double b) { return a < b ? a : b; }

typedef struct { double x, y, a, b, angle; } ellipse_t;   // Its angle in degrees, or radians, as each function says.


//======================================================
// The fixed layouts (venn_layout()): circles for two and
// three sets; for four, ellipses placed so that each of
// the 15 regions has room for its label; for five, five
// congruent ellipses turned by 72 degrees about the
// middle, whose size, offset and tilt give the smallest
// of the 31 regions as wide a circle inside as can be
// (plans/shared_features.md). Labels are by mask.
//======================================================
typedef struct { ellipse_t shape[MOST]; double label[REGIONS][2], name[MOST][2], name_v, xlim[2], ylim[2]; } venn_t;
static const venn_t VENN[4] = {
  { { { -0.55, 0, 1, 1, 0 }, { 0.55, 0, 1, 1, 0 } },
    { { -1, 0 }, { 1, 0 }, { 0, 0 } },
    { { -0.55, 1.12 }, { 0.55, 1.12 } }, 0, { -1.6, 1.6 }, { -1.3, 1.35 } },
  { { { -0.55, 0.32, 1, 1, 0 }, { 0.55, 0.32, 1, 1, 0 }, { 0, -0.63, 1, 1, 0 } },
    { { -0.96, 0.56 }, { 0.96, 0.56 }, { 0, 0.7 }, { 0, -1.1 }, { -0.6, -0.35 }, { 0.6, -0.35 }, { 0, 0 } },
    { { -0.55, 1.44 }, { 0.55, 1.44 }, { 0, -1.75 } }, 0.5, { -1.6, 1.6 }, { -1.95, 1.55 } },
  { { { -0.28, 0.03, 1, 0.41, 46 }, { 0, -0.2, 1, 0.41, 46 }, { 0, -0.2, 1, 0.41, -46 }, { 0.28, 0.03, 1, 0.41, -46 } },
    { { -0.79, -0.20 }, { -0.30, -0.77 }, { -0.55, -0.52 }, { 0.30, -0.77 }, { -0.55, 0.12 }, { 0, -0.56 }, { -0.33, -0.23 }, { 0.79, -0.20 }, { 0, 0.59 }, { 0.55, 0.12 },
      { 0.29, 0.37 }, { 0.55, -0.52 }, { -0.29, 0.37 }, { 0.33, -0.23 }, { 0, 0.06 } },
    { { -1.05, 0.12 }, { -0.65, -1.12 }, { 0.65, -1.12 }, { 1.05, 0.12 } }, 0.5, { -1.45, 1.45 }, { -1.3, 0.95 } },
  { { { 0, 0.277, 1, 0.545, -73.3 }, { 0.263, 0.086, 1, 0.545, 34.7 }, { 0.163, -0.224, 1, 0.545, -37.3 }, { -0.163, -0.224, 1, 0.545, 70.7 }, { -0.263, 0.086, 1, 0.545, -1.3 } },
    { { -0.214, 0.956 }, { 0.851, 0.492 }, { 0.365, 0.654 }, { 0.736, -0.654 }, { 0.365, -0.562 }, { 0.747, -0.133 }, { 0.423, -0.388 }, { -0.400, -0.898 }, { 0.041, 0.666 }, { -0.434, -0.515 },
      { 0.226, 0.620 }, { 0.098, -0.747 }, { 0.180, -0.631 }, { -0.237, -0.527 }, { 0.017, -0.527 }, { -0.979, 0.098 }, { -0.515, 0.550 }, { 0.643, 0.180 }, { 0.492, 0.319 }, { -0.631, 0.226 },
      { -0.515, 0.411 }, { 0.654, -0.017 }, { 0.504, -0.168 }, { -0.678, -0.330 }, { -0.110, 0.562 }, { -0.550, -0.353 }, { 0.307, 0.434 }, { -0.573, 0.064 }, { -0.307, 0.434 }, { -0.504, -0.168 },
      { 0.006, -0.006 } },
    { { -0.315, 1.351 }, { 1.188, 0.717 }, { 1.049, -0.908 }, { -0.539, -1.279 }, { -1.383, 0.118 } }, 0.5, { -1.5, 1.5 }, { -1.4, 1.45 } }
};

static void outlines (fig_t *f, const ellipse_t *e, int k, const char *const *color) {   // plot_venn_outlines(), degrees.
  for (int i = 0; i < k; i++) {
    double x[181], y[181], r = e[i].angle * M_PI / 180;
    for (int j = 0; j < 181; j++) {
      double t = 2 * M_PI * j / 180, u = e[i].a * cos(t), v = e[i].b * sin(t);
      x[j] = e[i].x + u * cos(r) - v * sin(r);
      y[j] = e[i].y + u * sin(r) + v * cos(r);
    }
    fig_mark(f, "polygon", "sets", FIG_DATA, 1, "x", fig_vec(x, 181), "y", fig_vec(y, 181), "fill", mi_string(fig_fade(color[i], 0.15)), "color", mi_string(color[i]), "width", mi_dbl(2), NULL);
  }
}

typedef struct {
  const venn_t      *v;
  int                k;
  const char *const *names, *const *color, *const *label, *const *sub, *corner;   // Labels by mask; `sub` or one of either NULL: none.
  double             size, corner_size;
} fixed_t;
static void paint_fixed (fig_t *f, const void *ctx) {
  const fixed_t *s = (const fixed_t *) ctx;
  const venn_t  *v = s->v;
  int            k = s->k, m = 0, R = (1 << k) - 1;
  double         x[REGIONS], y[REGIONS], nx[MOST], ny[MOST];
  const char    *t[REGIONS], *u[REGIONS];
  outlines(f, v->shape, k, s->color);
  for (int i = 0; i < k; i++) { nx[i] = v->name[i][0]; ny[i] = v->name[i][1]; }
  fig_mark(f, "text", "names", FIG_DATA, 0, "x", fig_vec(nx, k), "y", fig_vec(ny, k), "label", mi_strings(s->names, k), "size", mi_dbl(1), "font", mi_int(2), "color", fig_strs(s->color, k),
           "h", mi_dbl(0.5), "v", mi_dbl(v->name_v), "angle", mi_dbl(0), NULL);
  for (int j = 0; j < R; j++) if (s->label[j]) { x[m] = v->label[j][0]; y[m] = v->label[j][1]; u[m] = s->sub ? s->sub[j] : NULL; t[m++] = s->label[j]; }
  if (m) fig_mark(f, "text", "values", FIG_DATA, 1, "x", fig_vec(x, m), "y", fig_vec(y, m), "label", mi_strings(t, m), "size", mi_dbl(s->size), "font", mi_int(1), "color", mi_string(f->d->fg),
                  "h", mi_dbl(0.5), "v", mi_dbl(s->sub ? -0.05 : MI_NA_REAL), "angle", mi_dbl(0), NULL);
  if (m && s->sub) fig_mark(f, "text", "shares", FIG_DATA, 1, "x", fig_vec(x, m), "y", fig_vec(y, m), "label", mi_strings(u, m), "size", mi_dbl(0.75 * s->size), "font", mi_int(1), "color", mi_string(fig_color("grey35")),
                            "h", mi_dbl(0.5), "v", mi_dbl(1.15), "angle", mi_dbl(0), NULL);
  fig_mark(f, "text", "corner", FIG_DATA, 0, "x", mi_dbl(v->xlim[1]), "y", mi_dbl(v->ylim[0]), "label", mi_string(s->corner), "size", mi_dbl(s->corner_size), "font", mi_int(1), "color", mi_string(f->d->fg),
           "h", mi_dbl(1), "v", mi_dbl(0), "angle", mi_dbl(0), NULL);
}


//======================================================
// The words of an argument, whole or as they begin, in
// any case (plot_choice()); the first without one.
//======================================================
static const char *const LOSSES[] = { "sum_squared", "sum_absolute", "sum_squared_region_error", "sum_absolute_region_error", "stress", "log_sum_absolute" };
static int lower_starts (const char *s, const char *with, int whole) {
  for (; *with; s++, with++) { char a = *s, b = *with; if (a >= 'A' && a <= 'Z') a = (char) (a + 32); if (b >= 'A' && b <= 'Z') b = (char) (b + 32); if (a != b) return 0; }
  return !whole || !*s;
}
static int choice (const mi_node *args, const char *name, const char *const *of, int n) {
  const mi_node *x = mi_node_get(args, name);
  const char    *all = "", *s = x && x->type == MI_T_STRING && x->n == 1 ? x->v.s[0] : NULL;
  int            hit = -1, hits = 0, same = x && x->type == MI_T_STRING && (int) x->n == n;
  if (!x) return 0;
  for (int j = 0; same && j < n; j++) same = is(x->v.s[j], of[j]);   // (All of them, as R's functions have them: the first.)
  if (same) return 0;
  for (int j = 0; s && *s && j < n; j++) if (lower_starts(of[j], s, 1)) return j;
  for (int j = 0; s && *s && j < n; j++) if (lower_starts(of[j], s, 0)) { hit = j; hits++; }
  if (hits == 1) return hit;
  for (int j = 0; j < n; j++) all = mi_text("%s%s\"%s\"", all, j ? ", " : "", of[j]);
  mi_input_error(name, NULL, "`%s` must be one of %s.", name, all);
  return 0; // # nocov
}
typedef struct { int proportional, ellipse, loss; } how_t;
static how_t how_of (const mi_node *args) {   // venn_args()
  static const char *const LAYOUT[] = { "fixed", "proportional" }, *const SHAPE[] = { "circle", "ellipse" };
  how_t h;
  h.proportional = choice(args, "layout", LAYOUT, 2);
  h.ellipse      = choice(args, "shape", SHAPE, 2);
  h.loss         = choice(args, "loss", LOSSES, 6);
  return h;
}

static const char *percent (double share) {   // shared_pct(): two significant digits
  double v = 100 * share, e;
  if (!mi_isfinite(v)) return mi_isnan(v) ? "NaN%" : "Inf%";
  if (v == 0) return "0%";
  e = floor(log10(fabs(v)));
  if (fabs(v) * pow(10, 1 - e) >= 99.5) e++;
  int         d = e >= 1 ? 0 : (int) (1 - e);
  const char *s = mi_text("%.*f", d, e >= 1 ? v : v);
  if (d) { size_t n = strlen(s); while (n && s[n - 1] == '0') n--; if (n && s[n - 1] == '.') n--; s = mi_text("%.*s", (int) n, s); }
  return mi_text("%s%%", s);
}

static const char *listed (const char *const *name, const char *const *value, int n) {   // euler_list(): "A & B (12), C (3)", at most four
  const char *all = "";
  int         m = n > 4 ? 3 : n;
  for (int j = 0; j < m; j++) all = mi_text("%s%s%s%s", all, j ? ", " : "", name[j], value ? mi_text(" (%s)", value[j] ? value[j] : "NA") : "");
  return n > 4 ? mi_text("%s, and %d more", all, n - m) : all;
}
static const char *region_name (int mask, const char *const *names, int k) {
  const char *s = "";
  for (int i = 0; i < k; i++) if (mask >> i & 1) s = mi_text("%s%s%s", s, *s ? " & " : "", names[i]);
  return s;
}


//======================================================
// An Euler diagram's ellipses on the page. (Angles are in
// radians here.)
//======================================================
static void areas_of (const ellipse_t *e, int k, double *area) {
  double m[5 * MOST];
  for (int i = 0; i < k; i++) { m[i] = e[i].x; m[i + k] = e[i].y; m[i + 2 * k] = e[i].a; m[i + 3 * k] = e[i].b; m[i + 4 * k] = e[i].angle; }
  euler_shape_areas(m, k, area);
}

static void turn (ellipse_t *e, const int *in, int n, double angle, int flip) {   // About the origin; mirrored across the x axis.
  for (int j = 0; j < n; j++) {
    ellipse_t *s = &e[in[j]];
    double     x = s->x * cos(angle) - s->y * sin(angle), y = s->x * sin(angle) + s->y * cos(angle);
    s->x      = x;
    s->y      = flip ? -y : y;
    s->angle += angle;
    if (flip) s->angle = -s->angle;
  }
}

static void box_of (const ellipse_t *e, const int *in, int n, double b[4]) {   // Around them all: x0, x1, y0, y1.
  b[0] = b[2] = INFINITY;
  b[1] = b[3] = -INFINITY;
  for (int j = 0; j < n; j++) {
    const ellipse_t *s = &e[in ? in[j] : j];
    double c = cos(s->angle), d = sin(s->angle), ex = sqrt(s->a * c * s->a * c + s->b * d * s->b * d), ey = sqrt(s->a * d * s->a * d + s->b * c * s->b * c);
    b[0] = smaller(b[0], s->x - ex); b[1] = larger(b[1], s->x + ex); b[2] = smaller(b[2], s->y - ey); b[3] = larger(b[3], s->y + ey);
  }
}

// euler_offset(): ellipse i, with those inside it, moved half of the way from the middle of
// p, which it is inside, to its edge, on the side where it is; or left where that would
// change an area.
typedef struct { const ellipse_t *e; const int *own; int k, i, n, p; const double *area; double ux, uy; } offset_t;
static void moved (const offset_t *o, double d, ellipse_t *to) {
  memcpy(to, o->e, (size_t) o->k * sizeof(ellipse_t));
  double bx = o->e[o->p].x + d * o->ux - o->e[o->i].x, by = o->e[o->p].y + d * o->uy - o->e[o->i].y;
  to[o->i].x += bx;
  to[o->i].y += by;
  for (int j = 0; j < o->n; j++) { to[o->own[j]].x += bx; to[o->own[j]].y += by; }
}
static int same_areas (const offset_t *o, double d) {
  ellipse_t e[MOST];
  double    a[REGIONS];
  moved(o, d, e);
  areas_of(e, o->k, a);
  for (int j = 0; j < (1 << o->k) - 1; j++) if (!(fabs(a[j] - o->area[j]) < 1e-9)) return 0;
  return 1;
}
static void offset (ellipse_t *e, int k, int i, const int *own, int n, int p, const double *area) {
  double    dx = e[i].x - e[p].x, dy = e[i].y - e[p].y, d = sqrt(dx * dx + dy * dy), lo = 0, hi = 2 * e[p].a;
  int       off = d > 1e-6 * e[p].a;
  offset_t  o = { e, own, k, i, n, p, area, off ? dx / d : 1, off ? dy / d : 0 };
  ellipse_t to[MOST];
  if (!same_areas(&o, 0)) return;
  for (int it = 0; it < 40; it++) { double mid = (lo + hi) / 2; if (same_areas(&o, mid)) lo = mid; else hi = mid; }
  if (!same_areas(&o, lo / 2)) return;
  moved(&o, lo / 2, to);
  memcpy(e, to, (size_t) k * sizeof(ellipse_t));
}

// euler_arrange(): a set alone inside another is moved off its middle, for room beside it;
// each group of sets that meet is turned so that its first two are level, the first at the
// left, and the rest below them; and the groups are set side by side.
static void arrange (ellipse_t *e, int k) {
  int    R = (1 << k) - 1, meet[MOST][MOST], within[MOST][MOST], parent[MOST], order[MOST], group[MOST];
  double area[REGIONS], size[MOST];
  areas_of(e, k, area);
  for (int i = 0; i < k; i++) { size[i] = 0; for (int r = 1; r <= R; r++) if (r >> i & 1) size[i] += larger(area[r - 1], 0); }
  for (int i = 0; i < k; i++) for (int j = 0; j < k; j++) {
    int together = 0, apart = 0;
    for (int r = 1; r <= R; r++) if (area[r - 1] > 1e-10 && r >> i & 1) { if (r >> j & 1) together = 1; else apart = 1; }
    meet[i][j]   = i != j && together;
    within[i][j] = meet[i][j] && !apart && size[i] < size[j] * (1 - 1e-6);
  }
  for (int i = 0; i < k; i++) {
    parent[i] = -1;
    for (int j = 0; j < k; j++) if (within[i][j] && (parent[i] < 0 || size[j] < size[parent[i]])) parent[i] = j;
  }
  double neg[MOST];
  for (int i = 0; i < k; i++) neg[i] = -size[i];
  memcpy(order, pl_order(neg, k), (size_t) k * sizeof(int));
  for (int q = 0; q < k; q++) {
    int i = order[q], p = parent[i], own[MOST], n = 0, sharing = 0, other = 0;
    if (p < 0) continue;
    for (int j = 0; j < k; j++) { sharing += parent[j] == p; other |= meet[i][j] && !within[i][j] && !within[j][i]; if (within[j][i]) own[n++] = j; }
    if (sharing == 1 && !other) offset(e, k, i, own, n, p, area);
  }

  // The groups of sets that meet, directly or through others.
  for (int i = 0; i < k; i++) group[i] = i;
  for (int i = 0; i < k; i++) for (int j = 0; j < k; j++) if (meet[i][j]) { int a = group[j], b = group[i]; for (int l = 0; l < k; l++) if (group[l] == a) group[l] = b; }
  int    in[MOST][MOST], n_in[MOST], n = 0, seen[MOST];
  double box[MOST][4], w[MOST], h[MOST], wide = 0;
  for (int i = 0; i < k; i++) {
    int g = -1;
    for (int l = 0; l < n; l++) if (seen[l] == group[i]) g = l;
    if (g < 0) { g = n++; seen[g] = group[i]; n_in[g] = 0; }
    in[g][n_in[g]++] = i;
  }
  for (int g = 0; g < n; g++) {
    double ox = e[in[g][0]].x, oy = e[in[g][0]].y, most = 0, low = 0;
    int    far = -1;
    for (int j = 0; j < n_in[g]; j++) { ellipse_t *s = &e[in[g][j]]; s->x -= ox; s->y -= oy; most = larger(most, s->a); }
    for (int j = 0; j < n_in[g] && far < 0; j++) { ellipse_t *s = &e[in[g][j]]; if (sqrt(s->x * s->x + s->y * s->y) > 1e-6 * most) far = in[g][j]; }
    if (far >= 0) {
      turn(e, in[g], n_in[g], -atan2(e[far].y, e[far].x), 0);
      for (int j = 0; j < n_in[g]; j++) low += e[in[g][j]].y;
      if (low > 1e-9 * most) turn(e, in[g], n_in[g], 0, 1);
    }
    box_of(e, in[g], n_in[g], box[g]);
    w[g] = box[g][1] - box[g][0];
    h[g] = box[g][3] - box[g][2];
    wide = larger(wide, w[g]);
  }

  // Side by side: rows of a page as wide as the golden ratio, each in the middle of its cell.
  int    cols = n == 1 ? 1 : (int) ceil(sqrt(n * 1.618));
  double pad = 0.12 * wide, cw[MOST + 1], rh[MOST + 1], b[4];
  for (int g = 0; g <= MOST; g++) cw[g] = rh[g] = 0;
  for (int g = 0; g < n; g++) { cw[g % cols] = larger(cw[g % cols], w[g]); rh[g / cols] = larger(rh[g / cols], h[g]); }
  for (int g = 0; g < n; g++) {
    double x = (cw[g % cols] + pad) / 2, y = (rh[g / cols] + pad) / 2;
    for (int l = 0; l < g % cols; l++) x += cw[l] + pad;
    for (int l = 0; l < g / cols; l++) y += rh[l] + pad;
    for (int j = 0; j < n_in[g]; j++) { e[in[g][j]].x += x - (box[g][0] + box[g][1]) / 2; e[in[g][j]].y -= y + (box[g][2] + box[g][3]) / 2; }
  }
  box_of(e, NULL, k, b);
  for (int i = 0; i < k; i++) { e[i].x -= (b[0] + b[1]) / 2; e[i].y -= (b[2] + b[3]) / 2; }
}


//======================================================
// Where the labels go (euler_labels()): each region's
// inside it, where it has the most room, smaller or
// without its second line when need be; else outside, with
// a line to the region. A set's name is outside its shape,
// touching nothing else; or, for a set inside others,
// further out, with a line to its edge.
//======================================================
#define AROUND 180                 // Points on an outline.
#define ALONG 40                   // And on a line.
#define N_BOXES (REGIONS + MOST)
typedef struct { double x, y, x0, y0, x1, y1, w, h, cex; int two; } label_t;   // In the diagram's units, but w and h: inches. x0: NaN without a line.
typedef struct { double at[2], from[2], end[2]; } reach_t;

typedef struct {
  const ellipse_t *e;              // Radians.
  int              k, n;           // Sets, and labelled regions.
  double           out[MOST][AROUND][4], scale;
  double           pt[MOST * AROUND][2], line[N_BOXES * ALONG][2], box[N_BOXES][4];
  int              n_pt, n_line, n_box;
  label_t          region[REGIONS], name[MOST];
} place_t;

static int inside (const place_t *p, double x, double y) {
  for (int i = 0; i < p->k; i++) {
    const ellipse_t *e = &p->e[i];
    double dx = x - e->x, dy = y - e->y, c = cos(e->angle), s = sin(e->angle), u = (c * dx + s * dy) / e->a, v = (c * dy - s * dx) / e->b;
    if (u * u + v * v < 1) return 1;
  }
  return 0;
}
static int in_box (const double p[2], const double b[4]) { return p[0] > b[0] && p[0] < b[1] && p[1] > b[2] && p[1] < b[3]; }
static int hits (const place_t *p, const double b[4]) {   // Whether a box touches a shape, a label or a line.
  for (int j = 0; j < p->n_pt; j++)   if (in_box(p->pt[j], b)) return 1;
  for (int j = 0; j < p->n_line; j++) if (in_box(p->line[j], b)) return 1;
  for (int j = 0; j < p->n_box; j++)  if (p->box[j][0] < b[1] && p->box[j][1] > b[0] && p->box[j][2] < b[3] && p->box[j][3] > b[2]) return 1;
  return inside(p, (b[0] + b[1]) / 2 / p->scale, (b[2] + b[3]) / 2 / p->scale);
}
static void add_box (place_t *p, double x, double y, double w, double h) { double *b = p->box[p->n_box++]; b[0] = x - w; b[1] = x + w; b[2] = y - h; b[3] = y + h; }

typedef struct { double from, to; } stretch_t;
static int cmp_stretch (const void *a, const void *b) { double x = ((const stretch_t *) a)->from, y = ((const stretch_t *) b)->from; return (x > y) - (x < y); }

// How far along u from a a box first clears everything: at least d0.
static double clear_at (const place_t *p, const double a[2], const double u0[2], double w, double h, double d0) {
  stretch_t *s = (stretch_t *) mi_alloc((size_t) (p->n_pt + p->n_line + p->n_box) + 1, sizeof(stretch_t));
  double     u[2] = { fabs(u0[0]) < 1e-9 ? 1e-9 : u0[0], fabs(u0[1]) < 1e-9 ? 1e-9 : u0[1] }, end = d0;
  int        m = 0, all = p->n_pt + p->n_line + p->n_box;
  for (int j = 0; j < all; j++) {
    const double *q = j < p->n_pt ? p->pt[j] : j < p->n_pt + p->n_line ? p->line[j - p->n_pt] : NULL, *b = q ? NULL : p->box[j - p->n_pt - p->n_line];
    double lo = ((q ? q[0] : b[0]) - a[0] - w) / u[0], hi = ((q ? q[0] : b[1]) - a[0] + w) / u[0], lw = ((q ? q[1] : b[2]) - a[1] - h) / u[1], up = ((q ? q[1] : b[3]) - a[1] + h) / u[1];
    double i0 = larger(smaller(lo, hi), smaller(lw, up)), i1 = smaller(larger(lo, hi), larger(lw, up));   // (Where it touches this, on both axes at once.)
    if (i0 < i1 && i1 > d0) { s[m].from = i0; s[m++].to = i1; }
  }
  qsort(s, (size_t) m, sizeof(stretch_t), cmp_stretch);
  for (int j = 0; ; j++) {
    if ((j == m || s[j].from >= end) && !inside(p, (a[0] + end * u[0]) / p->scale, (a[1] + end * u[1]) / p->scale)) return end;
    if (j == m) return end;
    end = larger(end, s[j].to);
  }
}

// The nearest place outside for a box, with a line from one of `from` (points and
// directions, in inches) that crosses as few labels and lines as can be.
static reach_t reach (place_t *p, const double (*from)[4], int n, double w, double h) {
  reach_t best;
  double  cost = INFINITY, line[ALONG][2], keep[ALONG][2];
  memset(&best, 0, sizeof(best));
  memset(keep, 0, sizeof(keep));
  for (int i = 0; i < n; i++) {
    const double *a = from[i], *u = from[i] + 2;
    double d = clear_at(p, a, u, w + 0.02, h + 0.02, 0.12 + fabs(u[0]) * w + fabs(u[1]) * h), end[2], back, c, near = INFINITY;
    if (d >= cost) continue;
    back   = smaller(w / larger(fabs(u[0]), 1e-9), h / larger(fabs(u[1]), 1e-9));   // (The line stops at the label's edge.)
    end[0] = a[0] + u[0] * (d - back);
    end[1] = a[1] + u[1] * (d - back);
    for (int j = 0; j < ALONG; j++) for (int l = 0; l < 2; l++) line[j][l] = a[l] + (end[l] - a[l]) * j / (ALONG - 1);
    c = d;
    for (int j = 0; j < p->n_box; j++) { int over = 0; for (int l = 0; l < ALONG && !over; l++) over = in_box(line[l], p->box[j]); c += over; }
    for (int j = 0; j < p->n_line; j++) for (int l = 0; l < ALONG; l++) { double dx = line[l][0] - p->line[j][0], dy = line[l][1] - p->line[j][1]; near = smaller(near, dx * dx + dy * dy); }
    c += near < 0.03 * 0.03;
    if (!(c < cost - 1e-6)) continue;
    cost = c;
    for (int l = 0; l < 2; l++) { best.at[l] = a[l] + d * u[l]; best.end[l] = end[l]; best.from[l] = a[l]; }
    memcpy(keep, line, sizeof(keep));
  }
  memcpy(p->line[p->n_line], keep, sizeof(keep));
  p->n_line += ALONG;
  add_box(p, best.at[0], best.at[1], w, h);
  return best;
}
static void put_line (label_t *l, const reach_t *r, double scale) {
  l->x  = r->at[0] / scale;   l->y  = r->at[1] / scale;
  l->x0 = r->from[0] / scale; l->y0 = r->from[1] / scale;
  l->x1 = r->end[0] / scale;  l->y1 = r->end[1] / scale;
}

#define WAYS 5
typedef struct { double cex[REGIONS], w[REGIONS], h[REGIONS], at[3 * REGIONS]; int two[REGIONS]; } way_t;

static void place_all (place_t *p, const way_t *way, const double *nw, double nh, double scale) {   // euler_place_all()
  int k = p->k, n = p->n, out[REGIONS], late[MOST], n_late = 0;
  p->scale  = scale;
  p->n_box  = p->n_line = 0;
  p->n_pt   = k * AROUND;
  for (int i = 0; i < k; i++) for (int j = 0; j < AROUND; j++) { p->pt[i * AROUND + j][0] = p->out[i][j][0] * scale; p->pt[i * AROUND + j][1] = p->out[i][j][1] * scale; }
  for (int j = 0; j < n; j++) {
    int use = -1;
    for (int w = 0; w < WAYS && use < 0; w++) if (way[w].at[j + 2 * n] * scale >= 1) use = w;
    out[j] = use < 0;
    if (use < 0) use = WAYS - 2;
    label_t t = { way[use].at[j], way[use].at[j + n], NAN, NAN, NAN, NAN, way[use].w[j], way[use].h[j], way[use].cex[j], way[use].two[j] };
    p->region[j] = t;
    if (!out[j]) add_box(p, t.x * scale, t.y * scale, t.w, t.h);
  }

  // The names: beside the shape, away from the others, above it, or below it when it is among the lowest.
  double mx = 0, my = 0, lo = INFINITY, hi = -INFINITY;
  for (int i = 0; i < k; i++) { mx += p->e[i].x / k; my += p->e[i].y / k; lo = smaller(lo, p->e[i].y); hi = larger(hi, p->e[i].y); }
  for (int i = 0; i < k; i++) {
    double ax = p->e[i].x - mx, ay = p->e[i].y - my, r = ax * ax + ay * ay, cost[AROUND], gap[AROUND];
    int    done = 0, open = 0;
    label_t t = { NAN, NAN, NAN, NAN, NAN, NAN, nw[i], nh, 1, 0 };
    p->name[i] = t;
    if (r > 1e-6) { ax /= sqrt(r); ay /= sqrt(r); } else ax = ay = 0;
    double up = ay < 0 && my - p->e[i].y > 0.25 * (hi - lo) ? -1 : 1;
    for (int j = 0; j < AROUND; j++) {
      const double *o = p->out[i][j];
      cost[j] = -o[3] * up - 0.6 * (o[2] * ax + o[3] * ay);
      gap[j]  = INFINITY;
      for (int l = 0; l < k; l++) if (l != i) for (int q = 0; q < AROUND; q++) { double dx = o[0] - p->out[l][q][0], dy = o[1] - p->out[l][q][1]; gap[j] = smaller(gap[j], dx * dx + dy * dy); }
      if (k > 1) { gap[j] = sqrt(gap[j]) * scale; cost[j] += larger(0, 1 - gap[j] / 0.5); }   // (Not where another shape is as near: whose name would it be?)
      open |= gap[j] > 0.06;
      cost[j] = floor(cost[j] * 1e6 + 0.5) / 1e6;
    }
    int *o = pl_order(cost, AROUND);
    for (int q = 0; q < AROUND && !done; q++) {
      int           j = o[q];
      const double *s = p->out[i][j];
      if (k > 1 && gap[j] < 0.06 && open) continue;
      double d = 0.05 + fabs(s[2]) * nw[i] + fabs(s[3]) * nh, x = s[0] * scale + d * s[2], y = s[1] * scale + d * s[3], b[4] = { x - nw[i], x + nw[i], y - nh, y + nh };
      if (hits(p, b)) continue;
      p->name[i].x = x / scale;
      p->name[i].y = y / scale;
      add_box(p, x, y, nw[i], nh);
      done = 1;
    }
    if (!done) late[n_late++] = i;
  }

  // Then what needs a line: the regions, and the sets inside others.
  double from[AROUND][4];
  for (int j = 0; j < n; j++) if (out[j]) {
    label_t *t = &p->region[j];
    for (int l = 0; l < 32; l++) { double a = 2 * M_PI * l / 32; from[l][0] = t->x * scale; from[l][1] = t->y * scale; from[l][2] = cos(a); from[l][3] = sin(a); }
    reach_t r = reach(p, (const double (*)[4]) from, 32, t->w, t->h);
    put_line(t, &r, scale);
  }
  for (int q = 0; q < n_late; q++) {
    int i = late[q], m = 0;
    for (int j = 0; j < AROUND; j += 4, m++) { const double *s = p->out[i][j]; from[m][0] = s[0] * scale; from[m][1] = s[1] * scale; from[m][2] = s[2]; from[m][3] = s[3]; }
    reach_t r = reach(p, (const double (*)[4]) from, m, nw[i], nh);
    put_line(&p->name[i], &r, scale);
  }
}

typedef struct {
  ellipse_t          e[MOST];                    // Degrees.
  int                k, n, mask[REGIONS];
  const char        *names[MOST], *color[MOST], *label[REGIONS], *sub[REGIONS], *corner;
  int                has_sub;
  // Once it is laid out:
  place_t           *p;
  double             scale, at[2], name_size, corner_size;
} euler_plot_t;

static void lay_labels (fig_t *f, const void *ctx, double *xlim, double *ylim) {
  static const double SHRINK[] = { 1, 0.85, 0.7, 0.55 }, WAY[WAYS][2] = { { 1, 1 }, { 0.85, 1 }, { 1, 0 }, { 0.85, 0 }, { 0.7, 0 } };
  euler_plot_t *s = (euler_plot_t *) ctx;
  int           k = s->k, n = s->n;
  ellipse_t     e[MOST];
  double        full[2] = { f->w - f->mai[1] - f->mai[3], f->h - f->mai[0] - f->mai[2] }, pin[2] = { full[0] - 0.05, full[1] - 0.05 }, b[4], m[5 * MOST];   // (Less for the outlines' width.)
  for (int i = 0; i < k; i++) { e[i] = s->e[i]; e[i].angle *= M_PI / 180; }
  for (int i = 0; i < k; i++) { m[i] = e[i].x; m[i + k] = e[i].y; m[i + 2 * k] = e[i].a; m[i + 3 * k] = e[i].b; m[i + 4 * k] = e[i].angle; }
  box_of(e, NULL, k, b);
  double   W = b[1] - b[0], H = b[3] - b[2];
  place_t *p = (place_t *) mi_alloc(1, sizeof(place_t)), *best = NULL;
  way_t   *way = (way_t *) mi_alloc(WAYS, sizeof(way_t));
  memset(p, 0, sizeof(*p));
  p->e = (ellipse_t *) memcpy(mi_alloc((size_t) k, sizeof(ellipse_t)), e, (size_t) k * sizeof(ellipse_t));
  p->k = k;
  p->n = n;
  for (int i = 0; i < k; i++) for (int j = 0; j < AROUND; j++) {
    double t = 2 * M_PI * j / AROUND, u = e[i].a * cos(t), v = e[i].b * sin(t), c = cos(e[i].angle), d = sin(e[i].angle), nx = cos(t) / e[i].a, ny = sin(t) / e[i].b, r = sqrt(nx * nx + ny * ny);
    p->out[i][j][0] = e[i].x + u * c - v * d;
    p->out[i][j][1] = e[i].y + u * d + v * c;
    p->out[i][j][2] = (nx * c - ny * d) / r;
    p->out[i][j][3] = (nx * d + ny * c) / r;
  }

  // (In a small figure, smaller text leaves more of it to the diagram.)
  for (int q = 0; q < 4; q++) {
    double nw[MOST], w1[REGIONS + 1], w2[REGIONS + 1];
    for (int w = 0; w < WAYS; w++) {   // The ways to write a region's label; the first that fits is used.
      double cex = WAY[w][0] * (k > 3 ? 0.9 : 1) * SHRINK[q];
      fig_widths(f, s->label, n, cex, 1, w1);
      fig_widths(f, s->sub, n, 0.75 * cex, 1, w2);
      for (int j = 0; j < n; j++) {
        int two = WAY[w][1] == 1 && s->has_sub && s->sub[j] && *s->sub[j];
        way[w].cex[j] = cex;
        way[w].two[j] = two;
        way[w].w[j]   = larger(w1[j], two ? w2[j] : 0) / 2 + 0.03;
        way[w].h[j]   = (1 + 0.75 * two) * fig_line(f, cex) * 0.42 + 0.02;
      }
      if (n) euler_place(m, k, s->mask, n, way[w].w, way[w].h, way[w].at);
    }
    fig_widths(f, s->names, k, SHRINK[q], 2, nw);
    for (int i = 0; i < k; i++) nw[i] = nw[i] / 2 + 0.03;
    double nh = fig_line(f, SHRINK[q]) * 0.42 + 0.02, ch = fig_line(f, 0.85 * SHRINK[q]), ph = pin[1] - ch, scale = smaller(pin[0] / W, ph / H), all[4];
    for (int it = 0; ; it++) {
      place_all(p, way, nw, nh, scale);
      for (int j = 0; j < 4; j++) all[j] = b[j] * scale;
      for (int j = 0; j < p->n_box; j++) { all[0] = smaller(all[0], p->box[j][0]); all[1] = larger(all[1], p->box[j][1]); all[2] = smaller(all[2], p->box[j][2]); all[3] = larger(all[3], p->box[j][3]); }
      double o1 = all[1] - all[0] - pin[0], o2 = all[3] - all[2] - ph;
      if ((o1 <= 1e-6 && o2 <= 1e-6) || it == 11) break;
      scale *= smaller(0.97, larger(0.75, 1 - 1.02 * larger(larger(o1 / (W * scale), o2 / (H * scale)), 0)));
    }
    if (!best || scale > 1.15 * s->scale) {
      if (!best) best = (place_t *) mi_alloc(1, sizeof(place_t));
      *best          = *p;
      s->scale       = scale;
      s->name_size   = SHRINK[q];
      s->corner_size = 0.85 * SHRINK[q];
      s->at[0]       = (all[0] + all[1]) / 2 / scale;
      s->at[1]       = (all[2] + all[3] - ch) / 2 / scale;
    }
    if (s->scale > 0.6 * smaller(pin[0] / W, ph / H)) break;
  }
  s->p = best;
  for (int j = 0; j < 2; j++) { double side = j ? 0.5 : -0.5; xlim[j] = s->at[0] + side * full[0] / s->scale; ylim[j] = s->at[1] + side * full[1] / s->scale; }
}

static void lines_to (fig_t *f, const char *role, const label_t *l, int n, const char *const *color, int dots) {
  double       v[4][REGIONS];
  const char  *ink[REGIONS];
  int          m = 0;
  for (int j = 0; j < n; j++) if (!mi_isnan(l[j].x0)) { v[0][m] = l[j].x0; v[1][m] = l[j].y0; v[2][m] = l[j].x1; v[3][m] = l[j].y1; ink[m++] = color ? color[j] : FIG_MUTED; }
  if (!m) return;
  fig_mark(f, "segments", role, FIG_DATA, 0, "x", fig_vec(v[0], m), "y", fig_vec(v[1], m), "x1", fig_vec(v[2], m), "y1", fig_vec(v[3], m), "color", fig_strs(ink, m), "width", mi_dbl(0.8), NULL);
  if (dots) fig_mark(f, "points", role, FIG_DATA, 0, "x", fig_vec(v[0], m), "y", fig_vec(v[1], m), "shape", mi_int(16), "size", mi_dbl(0.35), "color", mi_string(FIG_MUTED), "width", mi_dbl(1), NULL);
}

static void paint_euler (fig_t *f, const void *ctx) {
  const euler_plot_t *s = (const euler_plot_t *) ctx;
  const label_t      *r = s->p->region, *a = s->p->name;
  outlines(f, s->e, s->k, s->color);
  lines_to(f, "values", r, s->n, NULL, 1);
  lines_to(f, "names", a, s->k, s->color, 0);
  double      x[REGIONS], y[REGIONS], size[REGIONS];
  const char *t[REGIONS], *u[REGIONS];
  for (int two = 0; two < 2; two++) {
    int m = 0;
    for (int j = 0; j < s->n; j++) if (r[j].two == two) { x[m] = r[j].x; y[m] = r[j].y; size[m] = r[j].cex; t[m] = s->label[j]; u[m++] = s->sub[j]; }
    if (!m) continue;
    fig_mark(f, "text", "values", FIG_DATA, 0, "x", fig_vec(x, m), "y", fig_vec(y, m), "label", mi_strings(t, m), "size", fig_dbls(size, m), "font", mi_int(1), "color", mi_string(f->d->fg),
             "h", mi_dbl(0.5), "v", mi_dbl(two ? -0.05 : 0.4), "angle", mi_dbl(0), NULL);
    if (!two) continue;
    for (int j = 0; j < m; j++) size[j] *= 0.75;
    fig_mark(f, "text", "shares", FIG_DATA, 0, "x", fig_vec(x, m), "y", fig_vec(y, m), "label", mi_strings(u, m), "size", fig_dbls(size, m), "font", mi_int(1), "color", mi_string(fig_color("grey35")),
             "h", mi_dbl(0.5), "v", mi_dbl(1.15), "angle", mi_dbl(0), NULL);
  }
  for (int i = 0; i < s->k; i++) { x[i] = a[i].x; y[i] = a[i].y; }
  fig_mark(f, "text", "names", FIG_DATA, 0, "x", fig_vec(x, s->k), "y", fig_vec(y, s->k), "label", mi_strings(s->names, s->k), "size", mi_dbl(s->name_size), "font", mi_int(2), "color", fig_strs(s->color, s->k),
           "h", mi_dbl(0.5), "v", mi_dbl(0.4), "angle", mi_dbl(0), NULL);
  fig_mark(f, "text", "corner", FIG_DATA, 0, "x", mi_dbl(f->usr[1]), "y", mi_dbl(f->usr[2]), "label", mi_string(s->corner), "size", mi_dbl(s->corner_size), "font", mi_int(1), "color", mi_string(f->d->fg),
           "h", mi_dbl(1), "v", mi_dbl(0), "angle", mi_dbl(0), NULL);
}


//======================================================
// The regions of the sets with areas in proportion to
// their values (plot_venn_proportional()), and a table of
// them. `value`, `label`, `sub`: by mask; a NULL label is of
// a region that isn't in the data.
//======================================================
typedef struct { const char *const *names; int k; const char *main, *caption, *corner, *of; const char *const *color; } sets_t;

static mi_node *draw_euler (const sets_t *o, const double *value, const char *const *label, const char *const *sub, how_t how, const fig_args_t *a, fig_dev_t *d) {
  int    k = o->k, R = (1 << k) - 1, keep[MOST], K = 0, sub_of[REGIONS + 1], in_x[REGIONS], show[REGIONS], extra[REGIONS], zero[REGIONS], worst = 0;
  double want[REGIONS], sum = 0, w2[REGIONS], area[REGIONS], err[REGIONS], got[REGIONS], share[REGIONS], total = 0, most = 0, top = 0, stress = 0;
  for (int j = 0; j < R; j++) { want[j] = mi_isnan(value[j]) || value[j] < 0 ? 0 : value[j]; sum += want[j]; }
  for (int j = 0; j < R; j++) { if (want[j] < 1e-9 * sum) want[j] = 0; total += want[j]; }   // (Too small to have a shape.)
  if (!(total > 0) || !mi_isfinite(total)) mi_input_error("layout", NULL, "layout = \"proportional\" needs a region whose value is above 0. Use layout = \"fixed\".");

  // A set without a region of its own to draw has no shape.
  for (int i = 0; i < k; i++) { double has = 0; for (int j = 0; j < R; j++) if ((j + 1) >> i & 1) has += want[j]; if (has > 0) keep[K++] = i; }
  int r2 = (1 << K) - 1;
  for (int j = 1; j <= R; j++) {
    int m = 0, rest = j;
    for (int i = 0; i < K; i++) if (j >> keep[i] & 1) { m |= 1 << i; rest &= ~(1 << keep[i]); }
    sub_of[j] = rest ? 0 : m;
    if (!rest) w2[m - 1] = want[j - 1];
  }

  // euler_layout()
  euler_plot_t *s = (euler_plot_t *) mi_alloc(1, sizeof(euler_plot_t));
  double        fit[5 * MOST], venn[5 * MOST], *start = NULL, all = 0, dot = 0, sq = 0, own = 0;
  int           meet = K > 1;
  memset(s, 0, sizeof(*s));
  for (int i = 0; i < K; i++) for (int j = 0; j < K; j++) { double v = 0; for (int m = 1; m <= r2; m++) if ((m >> i & 1) && (m >> j & 1)) v += w2[m - 1]; meet &= v > 0; }
  if (meet) {   // A Venn diagram is one of the starts, when every two sets meet.
    const ellipse_t *v = VENN[K - 2].shape;
    for (int i = 0; i < K; i++) { venn[i] = v[i].x; venn[i + K] = v[i].y; venn[i + 2 * K] = v[i].a; venn[i + 3 * K] = v[i].b; venn[i + 4 * K] = v[i].angle * M_PI / 180; }
    start = venn;
  }
  (void) euler_fit(w2, r2, how.ellipse, start, 60, how.loss + 1, fit);   // (60: after this many starts, more hardly ever find a better one.)
  for (int i = 0; i < K; i++) { ellipse_t e = { fit[i], fit[i + K], fit[i + 2 * K], fit[i + 3 * K], fit[i + 4 * K] }; s->e[i] = e; }
  arrange(s->e, K);
  areas_of(s->e, K, got);
  for (int m = 0; m < r2; m++) { got[m] = larger(got[m], 0); share[m] = w2[m] / total; all += got[m]; dot += got[m] * share[m]; sq += share[m] * share[m]; own += got[m] * got[m]; }
  for (int m = 0; m < r2; m++) { double x = got[m] - dot / sq * share[m]; stress += x * x / own; }
  for (int i = 0; i < K; i++) { double g = fmod(s->e[i].angle * 180 / M_PI, 180); s->e[i].angle = s->e[i].a - s->e[i].b < 1e-9 * s->e[i].a ? 0 : g < 0 ? g + 180 : g; }
  for (int j = 0; j < R; j++) {
    int m = sub_of[j + 1];
    area[j] = m ? got[m - 1] * total : 0;
    err[j]  = m ? fabs(got[m - 1] / all - share[m - 1]) : 0;
    most    = larger(most, err[j]);
  }
  for (int j = 0; j < R; j++) { double e = floor(err[j] * 1e9 + 0.5) / 1e9; if (e > top) { top = e; worst = j; } }

  // The caption says how well it fits, and what isn't drawn.
  const char *lost[2][REGIONS], *lost_label[2][REGIONS], *empty[REGIONS], *gone[MOST], *notes[7], *cap;
  int         n_lost[2] = { 0, 0 }, n_empty = 0, n_gone = 0, n_notes = 0;
  for (int j = 0; j < R; j++) {
    const char *nm = region_name(j + 1, o->names, k);
    in_x[j]  = label[j] != NULL;
    show[j]  = area[j] > larger(1e-6 * total, 0.01 * want[j]);
    extra[j] = !in_x[j] && area[j] > 1e-4 * total;   // Overlaps that the shapes can't help but have: "0", or
    zero[j]  = extra[j] && area[j] > 0.005 * total;  // in the caption when there is hardly anything to see.
    if (in_x[j] && !show[j]) { int l = !(want[j] > 0); lost_label[l][n_lost[l]] = label[j]; lost[l][n_lost[l]++] = nm; }
    if (extra[j] && !zero[j]) empty[n_empty++] = nm;
  }
  for (int i = 0, l = 0; i < k; i++) { if (l < K && keep[l] == i) l++; else gone[n_gone++] = o->names[i]; }
  notes[n_notes++] = o->caption;
  notes[n_notes++] = most < 5e-4 ? mi_text("areas in proportion to %s", o->of)
    : mi_text("areas in proportion to %s, as nearly as %ss can be%s: largest error %s of the total (%s), stress %s", o->of, how.ellipse ? "ellipse" : "circle",
              how.loss ? mi_text(" (by %s)", LOSSES[how.loss]) : "", percent(most), region_name(worst + 1, o->names, k), fig_num(stress));
  if (n_lost[0]) notes[n_notes++] = mi_text("no room to draw: %s", listed(lost[0], lost_label[0], n_lost[0]));
  if (n_lost[1]) notes[n_notes++] = mi_text("not above 0, so not drawn: %s", listed(lost[1], lost_label[1], n_lost[1]));
  if (n_gone)    notes[n_notes++] = mi_text("sets with nothing to draw: %s", listed(gone, NULL, n_gone));
  if (n_empty)   notes[n_notes++] = mi_text("drawn though empty: %s", listed(empty, NULL, n_empty));
  cap = pl_join(notes, n_notes);

  s->k       = K;
  s->corner  = o->corner;
  s->has_sub = sub != NULL;
  for (int i = 0; i < K; i++) { s->names[i] = o->names[keep[i]]; s->color[i] = o->color[keep[i]]; }
  for (int j = 0; j < R; j++) {
    const char *t = zero[j] ? "0" : label[j];
    if (!show[j] || !t) continue;
    s->mask[s->n]    = sub_of[j + 1];
    s->label[s->n]   = t;
    s->sub[s->n++]   = sub && in_x[j] && sub[j] ? sub[j] : "";
  }
  fig_chart_t c;
  fig_chart_new(&c);
  c.framed     = 1;
  c.no_axes    = 1;
  c.exact[0]   = c.exact[1] = 1;
  c.window     = lay_labels;
  c.window_ctx = s;
  c.text[FIG_MAIN]    = o->main;
  c.text[FIG_CAPTION] = cap;
  c.text[FIG_XLAB]    = c.text[FIG_YLAB] = "";
  fig_paint(&c, 0, paint_euler, s);

  // The table.
  int      n = 0, at[REGIONS];
  for (int j = 0; j < R; j++) if (in_x[j] || area[j] > 1e-6 * total) at[n++] = j;
  mi_node *df = mi_df_new(n), *drawn = mi_node_new(mi_result_pool(), MI_T_LOGICAL, (size_t) n), *shapes = mi_df_new(K);
  const char **names = pl_words(n);
  double  *v = pl_doubles(4 * (size_t) n), *z = pl_doubles(5 * (size_t) K);
  for (int j = 0; j < n; j++) {
    names[j]       = region_name(at[j] + 1, o->names, k);
    v[j]           = value[at[j]];
    v[n + j]       = area[at[j]];
    v[2 * n + j]   = want[at[j]] - area[at[j]];
    v[3 * n + j]   = err[at[j]];
    drawn->v.i[j]  = show[at[j]];
  }
  for (int i = 0; i < K; i++) { z[i] = s->e[i].x; z[K + i] = s->e[i].y; z[2 * K + i] = s->e[i].a; z[3 * K + i] = s->e[i].b; z[4 * K + i] = s->e[i].angle; }
  mi_df_add(df, "region", mi_strings(names, n));
  mi_df_add(df, "size", fig_vec(v, n));
  mi_df_add(df, "area", fig_vec(v + n, n));
  mi_df_add(df, "residual", fig_vec(v + 2 * n, n));
  mi_df_add(df, "region_error", fig_vec(v + 3 * n, n));
  mi_df_add(df, "drawn", drawn);
  mi_df_built(df);
  mi_df_add(shapes, "set", mi_strings(s->names, K));
  static const char *const PART[] = { "x", "y", "a", "b", "angle" };
  for (int l = 0; l < 5; l++) mi_df_add(shapes, PART[l], fig_vec(z + l * K, K));
  mi_df_built(shapes);
  mi_set(df, "stress",     mi_dbl(stress));
  mi_set(df, "diag_error", mi_dbl(most));
  mi_set(df, "shape",      mi_string(how.ellipse ? "ellipse" : "circle"));
  mi_set(df, "loss",       mi_string(LOSSES[how.loss]));
  mi_set(df, "shapes",     shapes);
  return fig_extend(fig_chart_figure(&c, a, d), "value", df);
}


//======================================================
// varpart(), varpart_hierarchical(): the fraction of each
// region (plot_venn_fractions())
//======================================================
static const char *decimals (double v, int digits) {
  if (mi_isnan(v)) return "NA";
  const char *s = mi_text("%.*f", digits, v);
  return *s == '-' && strspn(s + 1, "0.") == strlen(s + 1) ? s + 1 : s;   // (Not "-0.00".)
}

static mi_node *venn_figure (const sets_t *o, const char *const *label, const char *const *sub, double size, double corner, const fig_args_t *a, fig_dev_t *d) {
  fixed_t    *s = (fixed_t *) mi_alloc(1, sizeof(fixed_t)), v = { &VENN[o->k - 2], o->k, o->names, o->color, label, sub, o->corner, size, corner };
  fig_chart_t c;
  *s = v;
  fig_chart_new(&c);
  memcpy(c.xlim, v.v->xlim, sizeof(c.xlim));
  memcpy(c.ylim, v.v->ylim, sizeof(c.ylim));
  c.asp     = 1;
  c.no_axes = 1;
  c.text[FIG_MAIN]    = o->main;
  c.text[FIG_CAPTION] = o->caption;
  c.text[FIG_XLAB]    = c.text[FIG_YLAB] = "";
  fig_paint(&c, 0, paint_fixed, s);
  return fig_chart_figure(&c, a, d);
}

static mi_node *draw_fractions (const mi_node *x, const char *type, const mi_node *args, const mi_node *device) {
  static const int ORDER[3][15] = { { 1, 2, 3 }, { 1, 2, 4, 3, 6, 5, 7 }, { 1, 2, 4, 8, 3, 6, 5, 9, 10, 12, 11, 7, 14, 13, 15 } };   // varpart_regions(), as masks
  const mi_node *digits = mi_node_get(args, "digits"), *n = pl_attr(x, "n");
  int            hier = pl_is(x, "varpart_hierarchical"), k, R;
  double         v[REGIONS], rest, dg = 2;
  const char   **names;
  fig_dev_t      d;
  fig_args_t     a;
  sets_t         o;
  (void) type;
  fig_device(device, &d);
  fig_args_read(args, &d, &a);
  memset(&o, 0, sizeof(o));
  if (hier) {
    k     = pl_height(x);
    names = pl_strings(x, "set", NULL, k);
    if (k > 4) mi_input_error("x", NULL, "plot_venn() draws two to four sets; `x` has %d. Use plot_bar().", k);
  }
  else {
    const mi_node *set = pl_attr(x, "set_labels"), *nm = set ? mi_node_attr(set, "names") : NULL;
    k     = nm && nm->type == MI_T_STRING ? (int) nm->n : 0;
    names = pl_words(k);
    for (int i = 0; i < k; i++) names[i] = nm->v.s[i];
  }
  if (digits && (!mi_one_number(digits, &dg) || !(dg >= 0))) mi_input_error("digits", NULL, "`digits` must be a number of at least 0.");
  if (k < 2 || k > 4) mi_input_error("x", NULL, "`x` must partition 2, 3 or 4 sets.");
  R = (1 << k) - 1;
  if (hier) {   // (A combination by its sets' names, in the order of `x`.)
    const mi_node *comm = pl_need(pl_attr(x, "commonalities"), "commonalities", 0);
    int            m = pl_height(comm);
    const char   **sets = pl_strings(comm, "sets", NULL, m);
    double        *f = pl_numbers(comm, "fraction", NULL, m);
    for (int j = 0; j < R; j++) { int at = pl_find(sets, m, region_name(j + 1, names, k)); v[j] = at < 0 ? NAN : f[at]; }
    rest = 1 - pl_number(x, "explained");
  }
  else {
    double *f = pl_numbers(x, "adj_r_squared", NULL, pl_height(x));
    if (pl_height(x) != R + 1) (void) pl_need(NULL, "adj_r_squared", 1);
    for (int j = 0; j < R; j++) v[ORDER[k - 2][j] - 1] = f[j];
    rest = f[R];
  }
  how_t        how = how_of(args);
  const char  *label[REGIONS];
  for (int j = 0; j < R; j++) label[j] = decimals(v[j], (int) smaller(dg, 15));
  o.names   = names;
  o.k       = k;
  o.main    = mi_text("Variation partitioning by %s", pl_varpart_how(x));
  o.caption = mi_text("%s, %d samples", hier ? pl_true(x, "adjusted") ? "Adjusted R-squared of each fraction (commonality)" : "R-squared of each fraction (commonality)" : "Adjusted R-squared of each fraction", n ? (int) pl_number(x, "n") : 0);
  o.corner  = mi_text("Residuals = %s", decimals(rest, (int) smaller(dg, 15)));
  o.of      = "the fractions";
  o.color   = pl_colors(pl_given(args, "col"), k);
  a.col     = NULL;
  if (how.proportional) return draw_euler(&o, v, label, NULL, how, &a, &d);
  return venn_figure(&o, (const char *const *) memcpy(pl_words(R), label, (size_t) R * sizeof(char *)), NULL, k == 4 ? 0.8 : 0.9, 0.9, &a, &d);
}


//======================================================
// shared_features()
//======================================================
static const char *exact (double v) { return mi_as_character(v); }
static const char *shared_caption (const mi_node *x, const char *what) {   // The rule, what the percentages are of, and the samples left out.
  double      det = pl_number(x, "detection"), prev = pl_number(x, "prevalence"), lost = pl_number(x, "n_left_out");
  const char *d = det == 0 ? "> 0" : det < 1 ? mi_text(">= %s%% of the sample", exact(100 * det)) : mi_text(">= %s", exact(det));
  const char *w = prev == INFINITY ? "every sample" : prev < 1 ? mi_text(">= %s%% of samples", exact(100 * prev)) : mi_text(">= %s %s", exact(prev), prev == 1 ? "sample" : "samples");
  const char *parts[3] = { mi_text("Present in a group: %s", prev == 0 ? "none (prevalence = 0)" : mi_text("%s in %s", d, w)), what, mi_isnan(lost) || lost == 0 ? NULL : mi_text("%s left out", pl_plural((int) lost, "sample")) };
  return pl_join(parts, 3);
}

typedef struct { int n, G, *mask, weighted, degree_first; double most, *count, *share, *degree; const char *const *names; const double *size; double all; } shared_t;

static void read_shared (const mi_node *x, const mi_node *args, shared_t *s) {
  static const char *const BY[] = { "size", "degree" };
  const mi_node *by = mi_node_get(args, "order_by");
  const mi_node *pat = pl_attr(x, "patterns"), *ss = pl_attr(x, "set_sizes"), *dim = pat ? mi_node_attr(pat, "dim") : NULL, *nm = ss ? mi_node_attr(ss, "names") : NULL;
  memset(s, 0, sizeof(*s));
  s->n = pl_height(x);
  if (!ss || !dim || dim->n != 2 || mi_int_of(dim, 0) != s->n || !pl_attr(x, "n_absent") || pat->type != MI_T_LOGICAL || !mi_is_numeric(ss) || (int) ss->n != mi_int_of(dim, 1) || !nm || nm->type != MI_T_STRING)
    mi_input_error("x", NULL, "`x` must be a whole shared_features() result: its rows must match its `patterns` attribute, which rows taken with `[` do not.");
  if (!s->n) mi_input_error("x", NULL, "`x` has no features in any group to plot: lower `detection` or `prevalence` in shared_features().");
  s->G        = (int) ss->n;
  s->weighted = pl_flag_arg(args, "weighted", 0);
  s->names    = nm->v.s;
  s->size     = mi_doubles(ss);
  s->count    = pl_numbers(x, "n_features", NULL, s->n);
  s->share    = pl_numbers(x, s->weighted ? "share_abundance" : "share_features", NULL, s->n);
  s->degree   = pl_numbers(x, "degree", NULL, s->n);
  s->mask     = (int *) mi_alloc((size_t) s->n + 1, sizeof(int));
  if (by && !(by->type == MI_T_STRING && by->n == 2 && is(by->v.s[0], BY[0]) && is(by->v.s[1], BY[1]))) {
    if (by->type != MI_T_STRING || by->n != 1 || !(is(by->v.s[0], BY[0]) || is(by->v.s[0], BY[1]))) mi_input_error("order_by", NULL, "`order_by` must be \"size\" or \"degree\".");
    s->degree_first = is(by->v.s[0], BY[1]);
  }
  s->most = pl_count_arg(args, "n_intersections", 40);
  if (s->most < 1) mi_input_error("n_intersections", NULL, "`n_intersections` must be at least 1.");
  for (int i = 0; i < s->n; i++) { s->all += s->count[i]; s->mask[i] = 0; for (int j = 0; j < s->G && j < 30; j++) if (pat->v.i[i + (size_t) j * s->n] == 1) s->mask[i] |= 1 << j; }
}

static mi_node *draw_shared (const mi_node *x, const char *type, const mi_node *args, const mi_node *device) {
  shared_t    s;
  sets_t      o;
  fig_dev_t   d;
  fig_args_t  a;
  (void) type;
  fig_device(device, &d);
  fig_args_read(args, &d, &a);
  read_shared(x, args, &s);
  if (s.G > 5) mi_input_error(NULL, NULL, "A Venn diagram draws 2 to 5 groups, and `x` has %d: use type = \"upset\".", s.G);
  if (s.G < 2) (void) pl_need(NULL, "set_sizes", 1);
  how_t        how = how_of(args);
  int          R = (1 << s.G) - 1;
  double       value[REGIONS];
  const char **label = pl_words(R), **sub = pl_words(R), *of = s.weighted ? "% of mean abundance" : mi_text("%% of %.0f features", s.all);
  for (int j = 0; j < R; j++) { value[j] = 0; label[j] = how.proportional ? NULL : "0"; sub[j] = how.proportional ? NULL : "0%"; }
  for (int i = 0; i < s.n; i++) if (s.mask[i]) {
    int j = s.mask[i] - 1;
    value[j] = s.weighted ? s.share[i] : s.count[i];
    label[j] = mi_text("%.0f", s.count[i]);
    sub[j]   = percent(s.share[i]);
  }
  memset(&o, 0, sizeof(o));
  o.names   = s.names;
  o.k       = s.G;
  o.main    = pl_title(x, "Shared features");
  o.corner  = mi_text("In no group: %s", exact(pl_number(x, "n_absent")));
  o.of      = s.weighted ? "the mean abundances" : "the numbers of features";
  o.caption = shared_caption(x, s.G == 5 && !how.proportional ? NULL : of);
  o.color   = pl_colors(pl_given(args, "col"), s.G);
  a.col     = NULL;
  if (how.proportional) return draw_euler(&o, value, label, sub, how, &a, &d);
  static const double SIZE[] = { 1, 0.95, 0.8, 0.7 };
  return venn_figure(&o, label, s.G == 5 ? NULL : sub, SIZE[s.G - 2], 0.8, &a, &d);
}


//======================================================
// An UpSet plot (shared_plot_upset()): the intersections'
// sizes as bars, over a matrix of the groups in each; the
// groups' own sizes at the left
//======================================================
typedef struct { const char *role, *const *label; const double *x, *y; int n; double size; } left_t;
static void paint_left (fig_t *f, const void *ctx) {   // text(pos = 2, offset = 0.2)
  const left_t *t = (const left_t *) ctx;
  double       *v = pl_doubles(2 * (size_t) t->n);
  for (int j = 0; j < t->n; j++) { v[j] = fig_x(f, t->x[j]) - 0.2 * fig_line(f, 1); v[t->n + j] = fig_y(f, t->y[j]); }
  fig_mark(f, "text", t->role, FIG_INCHES, 0, "x", fig_vec(v, t->n), "y", fig_vec(v + t->n, t->n), "label", mi_strings(t->label, t->n), "size", mi_dbl(t->size), "font", mi_int(1), "color", mi_string(f->d->fg),
           "h", mi_dbl(1), "v", mi_dbl(1.0 / 3), "angle", mi_dbl(0), NULL);
}

typedef struct { const char *const *label; const double *x, *y; int n; double size; } tops_t;
static void paint_tops (fig_t *f, const void *ctx) {   // The bars' values, above them.
  const tops_t *t = (const tops_t *) ctx;
  double       *v = pl_doubles(2 * (size_t) t->n);
  for (int j = 0; j < t->n; j++) { v[j] = fig_x(f, t->x[j]); v[t->n + j] = fig_y(f, t->y[j]) + 0.2 * fig_line(f, 1); }
  fig_mark(f, "text", "values", FIG_INCHES, 0, "x", fig_vec(v, t->n), "y", fig_vec(v + t->n, t->n), "label", mi_strings(t->label, t->n), "size", mi_dbl(t->size), "font", mi_int(1), "color", mi_string(f->d->fg),
           "h", mi_dbl(0.5), "v", mi_dbl(0), "angle", mi_dbl(0), NULL);
}

static mi_node *draw_upset (const mi_node *x, const char *type, const mi_node *args, const mi_node *device) {
  shared_t       s;
  fig_dev_t      d;
  fig_args_t     a;
  const mi_node *user = pl_given(args, "col"), *pat = pl_attr(x, "patterns");
  (void) type;
  fig_device(device, &d);
  fig_args_read(args, &d, &a);
  read_shared(x, args, &s);

  // The largest intersections, by size or by how many groups share them.
  int          R = s.most < s.n ? (int) s.most : s.n, G = s.G, *row = (int *) mi_alloc((size_t) s.n + 1, sizeof(int));
  double      *key = pl_doubles((size_t) s.n), *val = pl_doubles((size_t) R), most = 0, big = 0;
  const char **lab = pl_words(R);
  for (int i = 0; i < s.n; i++) key[i] = -(s.weighted ? 100 * s.share[i] : s.count[i]);
  int *o1 = pl_order(key, s.n);
  memcpy(row, o1, (size_t) R * sizeof(int));
  if (s.degree_first) {
    double *g = pl_doubles((size_t) R);
    for (int j = 0; j < R; j++) g[j] = s.degree[row[j]];
    int *o2 = pl_order(g, R), *r = (int *) mi_alloc((size_t) R + 1, sizeof(int));
    for (int j = 0; j < R; j++) r[j] = row[o2[j]];
    row = r;
  }
  for (int j = 0; j < R; j++) { val[j] = -key[row[j]]; most = larger(most, val[j]); lab[j] = s.weighted ? percent(val[j] / 100) : mi_text("%.0f", val[j]); }
  for (int g = 0; g < G; g++) big = larger(big, s.size[g]);
  const char *main = a.has[FIG_MAIN] ? a.text[FIG_MAIN] : pl_title(x, "Shared features"), *sub = a.has[FIG_SUB] ? a.text[FIG_SUB] : NULL;
  const char *cap  = a.has[FIG_CAPTION] ? a.text[FIG_CAPTION] : shared_caption(x, R < s.n ? mi_text("the %d largest of %d intersections", R, s.n) : NULL);
  const char *grey = fig_color("grey25"), **bar = user ? pl_colors(user, G) : pl_words(G);
  for (int g = 0; !user && g < G; g++) bar[g] = grey;
  if (!a.ann) main = sub = cap = NULL;

  // The page: the titles and the caption in its margins.
  fig_open(&d, 1);
  fig_t       page, f[3];
  fig_dev_t   small[3];
  fig_chart_t c[3];
  fig_args_t  none;
  fig_type_t  tc = fig_caption_type(), ts = { 0.9, 1, d.fg };
  double      lu = d.line * d.cex * d.mex, wide = 0.95 * d.width;
  fig_args_read(NULL, &d, &none);
  fig_new(&page, &d, d.width, d.height, 1);
  main = fig_wrap(&page, fig_has_text(main) ? main : NULL, wide, a.main.size, a.main.font);
  sub  = fig_wrap(&page, fig_has_text(sub) ? sub : NULL, wide, 0.9, 1);
  cap  = fig_wrap(&page, fig_has_text(cap) ? cap : NULL, wide, tc.size, tc.font);
  int    l1 = main ? fig_lines(main) : 0, l2 = sub ? fig_lines(sub) : 0, l3 = cap ? fig_lines(cap) : 0;
  double foot = l3 ? (0.4 + 0.9 * l3) * lu : 0, head = ((l1 ? 2.5 + (l1 - 1) * 1.2 * a.main.size : 0.5) + 1.1 * l2) * lu, H = larger(d.height - foot - head, 0.1);
  double low = smaller(0.55, larger(0.3, 0.05 * G)), y1 = foot + low * H, x1 = 0.25 * d.width;
  double cell[3][4] = { { x1, y1, d.width, foot + H }, { x1, foot, d.width, y1 }, { 0, foot, x1, y1 } };
  for (int j = 0; j < 3; j++) { small[j] = d; fig_new(&f[j], &small[j], cell[j][2] - cell[j][0], cell[j][3] - cell[j][1], 1); fig_chart_new(&c[j]); }
  small[0].axis.size = 0.75;
  small[0].las       = 1;
  double left = larger(fig_widest(&f[1], s.names, G, 0.8, 1) + 0.15, 0.75);
  double mai[3][4] = { { 0.05, left, 0.1, 0.15 }, { 0.1, left, 0.05, 0.15 }, { 0.1, 0.1, 0.05, 0.05 } };
  for (int j = 0; j < 3; j++) {
    fig_squash(mai[j], f[j].w, f[j].h);
    pl_own_margins(&c[j], mai[j]);
    c[j].exact[0] = c[j].exact[1] = c[j].no_frame = c[j].no_ticks[0] = c[j].no_ticks[1] = 1;
    c[j].text[FIG_XLAB] = c[j].text[FIG_YLAB] = "";
    c[j].xlim[0] = c[j].ylim[0] = 0.5;
    c[j].xlim[1] = R + 0.5;
    c[j].ylim[1] = G + 0.5;
  }

  // The bars.
  double *x0 = pl_doubles(3 * (size_t) R), *xe = x0 + R, *mid = xe + R, *tick, *whole;
  int     n_tick, m = 0;
  for (int j = 0; j < R; j++) { mid[j] = j + 1; x0[j] = j + 0.65; xe[j] = j + 1.35; }
  c[0].ylim[0] = 0;
  c[0].ylim[1] = most > 0 ? 1.15 * most : 1;
  fig_add(&c[0], 0, "rect", "bars", 1, "x", fig_vec(x0, R), "y", mi_dbl(0), "x1", fig_vec(xe, R), "y1", fig_vec(val, R), "fill", mi_string(grey), "width", mi_dbl(1), NULL);
  double wl = fig_widest(&f[0], lab, R, 1, 1), bw = (f[0].w - mai[0][1] - mai[0][3]) / R;
  tops_t tops = { lab, mid, val, R, larger(0.4, smaller(0.75, wl > 0 ? 0.95 * bw / wl : 0.75)) };
  fig_paint(&c[0], 0, paint_tops, &tops);
  tick  = fig_pretty(0, most, 5, &n_tick);
  whole = pl_doubles((size_t) n_tick);
  for (int j = 0; j < n_tick; j++) if (s.weighted || tick[j] == floor(tick[j])) whole[m++] = tick[j];
  fig_axis_at(&c[0], 2, whole, NULL, m);
  pl_margin_text(&c[0], s.weighted ? "Share of mean abundance (%)" : "Features in exactly these groups", 2, 2.6, 0.75);

  // The matrix: a row per group, the first at the top.
  double pw = f[1].w - mai[1][1] - mai[1][3], ph = f[1].h - mai[1][0] - mai[1][2], dot = larger(0.3, smaller(1.6, 0.6 * smaller(pw / R, ph / G) / (0.6 * d.char_h)));
  double name = larger(0.4, smaller(0.8, 0.9 * ph / G / fig_line(&f[1], 1)));
  size_t N = (size_t) R * (size_t) G;
  double *px = pl_doubles(2 * N), *py = px + N, *v = pl_doubles(4 * (size_t) (R + G)), *w = v + R + G, *t = w + R + G, *u = t + R + G;
  int     n = 0;
  m = 0;
  for (int g = 1; g < G; g += 2) { v[m] = 0.5; w[m] = G - g - 0.5; t[m] = R + 0.5; u[m++] = G - g + 0.5; }
  if (m) fig_add(&c[1], 0, "rect", "rows", 1, "x", fig_vec(v, m), "y", fig_vec(w, m), "x1", fig_vec(t, m), "y1", fig_vec(u, m), "fill", mi_string(fig_color("grey95")), "width", mi_dbl(1), NULL);
  for (int j = 0; j < R; j++) for (int g = 0; g < G; g++) { px[j * (size_t) G + g] = j + 1; py[j * (size_t) G + g] = G - g; }
  fig_dots(&c[1], "dots", px, py, (int) N, 16, dot, fig_color("grey85"), 1);
  m = 0;
  for (int j = 0; j < R; j++) {
    int first = -1, last = -1;
    for (int g = 0; g < G; g++) if (pat->v.i[row[j] + (size_t) g * s.n] == 1) { if (first < 0) first = g; last = g; px[n] = j + 1; py[n++] = G - g; }
    if (last > first) { v[m] = t[m] = j + 1; w[m] = G - last; u[m++] = G - first; }
  }
  if (m) fig_segments_of(&c[1], "groups", v, w, t, u, m, grey, larger(1, 2 * dot));
  fig_dots(&c[1], "groups", px, py, n, 16, dot, grey, 1);
  int         *font = (int *) mi_alloc((size_t) G + 1, sizeof(int));
  const char **up = pl_words(G);
  for (int g = 0; g < G; g++) { font[g] = 1; up[g] = s.names[G - 1 - g]; }
  pl_row_names(&c[1], up, font, G, name, 0.3);

  // The groups' own sizes, growing to the left.
  const char **size = pl_words(G);
  double      *top = pl_doubles(4 * (size_t) G), *lo = top + G, *hi = lo + G, *y = hi + G;
  for (int g = 0; g < G; g++) { size[g] = mi_text("%.0f", s.size[g]); top[g] = s.size[g]; y[g] = G - g; lo[g] = y[g] - 0.3; hi[g] = y[g] + 0.3; }
  c[2].xlim[0] = 1.1 * larger(big, 1);
  c[2].xlim[1] = 0;
  fig_add(&c[2], 0, "rect", "sizes", 1, "x", fig_vec(top, G), "y", fig_vec(lo, G), "x1", mi_dbl(0), "y1", fig_vec(hi, G), "fill", fig_strs(bar, G), "width", mi_dbl(1), NULL);
  pl_margin_text(&c[2], "Set size", 3, 0.1, 0.7);
  left_t beside = { "sizes", size, top, y, G, smaller(0.7, name) };
  if (big > 0) fig_paint(&c[2], 0, paint_left, &beside);

  static const char *const NAME[] = { "intersections", "groups", "sizes" };
  mi_node *panel[3];
  a.col = NULL;
  a.has[FIG_XLAB] = a.has[FIG_YLAB] = 0;
  for (int j = 0; j < 3; j++) { fig_chart_draw(&f[j], &c[j], j ? &none : &a); panel[j] = fig_panel(&f[j], NAME[j], cell[j]); }
  fig_anchor_t foot_of = { 0, 0, 0 };
  if (main) fig_text(&page, "title", 0, d.height - head + (0.5 + 1.1 * l2) * lu, main, a.main, foot_of);
  if (sub)  fig_text(&page, "subtitle", 0, d.height - head + 0.5 * lu, sub, ts, foot_of);
  if (cap)  fig_text(&page, "caption", 0, foot - 0.9 * lu - (l3 - 1) * fig_line(&page, tc.size), cap, tc, foot_of);
  return fig_figure(&d, main, panel, 3, &page);
}


const pl_plot_t PLOTS_SETS[] = {
  { "varpart varpart_hierarchical", "venn",  NULL, draw_fractions },
  { "shared_features",              "venn",  NULL, draw_shared },
  { "shared_features",              "upset", NULL, draw_upset },
  { NULL, NULL, NULL, NULL }
};
