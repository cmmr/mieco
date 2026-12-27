// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Box plots (figure.h, plot.h): alpha diversity by group, with points, brackets
// or letters of the pairwise tests; scores, ratios and changes in time. Ported from
// mieco's own R code: alpha_plot_box() and alpha_bracket_layout() (R/plot_alpha.r),
// and the plot_mieco_*() functions named here.
//
// A box is Tukey's (1977): the hinges are the medians of each half of the sorted
// values, the median in both; the whiskers go to the furthest values within 1.5
// times the hinges' distance. What boxplot() draws of it, in which order and how
// wide, is from its help page and its output, not from its source.

#include "plot.h"
#include "ord.h"
#include "stats.h"
#include "two_sample.h"

static int is (const char *a, const char *b) { return a && b && strcmp(a, b) == 0; }

//======================================================
// Boxes.
//======================================================
static int cmp_value (const void *a, const void *b) {
  double x = *(const double *) a, y = *(const double *) b;
  return (x > y) - (x < y);
}

// boxplot.stats(): the whiskers' ends, hinges and median of v, which is sorted here;
// how many values are inside, from *from.
static int box_of (double *v, int n, double s[5], int *from) {
  qsort(v, (size_t) n, sizeof(double), cmp_value);
  double half = floor((n + 3) / 2.0) / 2, at[5] = { 1, half, (n + 1) / 2.0, n + 1 - half, n };
  for (int j = 0; j < 5; j++) s[j] = 0.5 * (v[(int) floor(at[j]) - 1] + v[(int) ceil(at[j]) - 1]);
  double far = 1.5 * (s[3] - s[1]);
  int    a = 0, b = n - 1;
  while (a < n && v[a] < s[1] - far) a++;
  while (b > a && v[b] > s[3] + far) b--;
  s[0]  = v[a];
  s[4]  = v[b];
  *from = a;
  return b - a + 1;
}

void pl_spread (const double *y, const int *box, int n, int K, double *x) {   // log_ratio_spread()
  double *own = pl_doubles((size_t) n);
  int    *in  = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  for (int j = 0; j < K; j++) {
    int m = 0;
    for (int i = 0; i < n; i++) if (box[i] == j) { own[m] = y[i]; in[m++] = i; }
    int *o = pl_order(own, m);
    for (int i = 0; i < m; i++) { double s = (i + 1) * 0.618034; x[in[o[i]]] = j + 1 + 0.6 * (s - floor(s) - 0.5); }
  }
}

// (Each part is a mark, in the order in which boxplot() draws them.)
void pl_boxes (fig_chart_t *c, int under, const double *y, const int *code, int n, int K, const pl_boxes_t *o) {
  double      *v = pl_doubles((size_t) n), wide = o->wex * (K > 1 ? 0.5 : 0.25), lwd = o->width > 0 ? o->width : 1;
  const char  *dash = o->dash && strcmp(o->dash, "solid") != 0 ? o->dash : NULL, *whisker = o->dash ? dash : "dashed";
  for (int g = 0; g < K; g++) {
    int    m = 0, from;
    double s[5], at = o->at ? o->at[g] : g + 1, x0 = at - wide, x1 = at + wide, in0 = at - wide / 2, in1 = at + wide / 2;
    for (int i = 0; i < n; i++) if (code[i] == g && !mi_isnan(y[i])) v[m++] = y[i];
    if (!m) continue;
    int         inside = box_of(v, m, s, &from);
    double      bx[4] = { x0, x1, x1, x0 }, by[4] = { s[1], s[1], s[3], s[3] };
    const char *line = o->border[g];
    #define SEGMENT(X0, Y0, X1, Y1, W, D, CAP) \
      fig_add(c, under, "segments", "box", 1, "x", mi_dbl(X0), "y", mi_dbl(Y0), "x1", mi_dbl(X1), "y1", mi_dbl(Y1), "color", mi_string(line), "width", mi_dbl(W), "dash", (D) ? mi_string(D) : NULL, "cap", (CAP) ? mi_string("butt") : NULL, NULL)
    if (o->fill && o->fill[g]) fig_add(c, under, "polygon", "box", 1, "x", fig_vec(bx, 4), "y", fig_vec(by, 4), "fill", mi_string(o->fill[g]), "width", mi_dbl(1), NULL);
    SEGMENT(x0, s[2], x1, s[2], 3 * lwd, dash, 1);   // (Within the box's sides.)
    SEGMENT(at, s[0], at, s[1], lwd, whisker, 0);
    SEGMENT(at, s[3], at, s[4], lwd, whisker, 0);
    SEGMENT(in0, s[0], in1, s[0], lwd, dash, 0);
    SEGMENT(in0, s[4], in1, s[4], lwd, dash, 0);
    #undef SEGMENT
    fig_add(c, under, "polygon", "box", 1, "x", fig_vec(bx, 4), "y", fig_vec(by, 4), "color", mi_string(line), "width", mi_dbl(lwd), "dash", dash ? mi_string(dash) : NULL, NULL);
    if (!o->shape || inside == m) continue;
    double *ox = pl_doubles(2 * (size_t) (m - inside)), *oy = ox + m - inside;
    int     q = 0;
    for (int i = 0; i < m; i++) if (i < from || i >= from + inside) { ox[q] = at; oy[q++] = v[i]; }
    fig_add(c, under, "points", "outliers", 1, "x", fig_vec(ox, q), "y", fig_vec(oy, q), "shape", mi_int(o->shape[g % o->n_shapes]), "size", mi_dbl(o->size[g % o->n_sizes]), "color", mi_string(line), "width", mi_dbl(lwd), NULL);
  }
}

// The user's `border`, `boxwex`, `lwd` and `lty` for boxplot(); and `pch` and `cex`, of
// the values outside the whiskers.
static void outliers (pl_boxes_t *o, const mi_node *shape, const mi_node *size, int dflt_shape, double dflt_size) {
  int     *s = (int *) mi_alloc((shape ? shape->n : 0) + 1, sizeof(int));
  double  *z = pl_doubles((size ? size->n : 0) + 1);
  mi_node *own = shape ? fig_shapes(shape) : NULL;
  o->n_shapes = own && own->n ? (int) own->n : 1;
  o->n_sizes  = size && mi_is_numeric(size) && size->n ? (int) size->n : 1;
  s[0] = dflt_shape;
  z[0] = dflt_size;
  if (own && own->n) for (int j = 0; j < o->n_shapes; j++) s[j] = mi_int_of(own, (size_t) j);
  if (size && mi_is_numeric(size) && size->n) for (int j = 0; j < o->n_sizes; j++) z[j] = mi_doubles(size)[j];
  o->shape = s;
  o->size  = z;
}

void pl_box_style (const pl_ctx_t *k, int K, const char *fill, double wex, pl_boxes_t *o) {
  const mi_node *b = pl_given(k->args, "border"), *w = pl_given(k->args, "boxwex");
  memset(o, 0, sizeof(*o));
  o->fill   = k->a->col ? pl_colors(k->a->col, K) : pl_words(K);
  o->border = b ? pl_colors(b, K) : pl_words(K);
  o->wex    = w ? fig_user_number(w, wex) : wex;
  o->width  = fig_user_number(k->a->lwd, 1);
  o->dash   = k->a->lty ? fig_dash(k->a->lty, "solid") : NULL;
  for (int j = 0; j < K; j++) { if (!k->a->col) o->fill[j] = fill; if (!b) o->border[j] = k->a->plain; }
}


//======================================================
// Brackets between groups, or letters over them.
//======================================================
typedef struct {
  int           n_all, K, n, letters;      // Pairs, places, and pairs that are drawn now.
  const double *p;
  const int    *lo, *hi;                   // From 1.
  double        top, bottom;               // The values' range.
  const char  **letter;
  int          *use, *level;               // As laid out: the pairs in order, and the level of each.
  const char  **label;
  double        cex, step, gap, height;
  int           squeezed;
} brackets_t;

static const char *p_text (double p) { return mi_isnan(p) ? "p = NA" : p < 0.001 ? "p < 0.001" : mi_text("p = %.2g", p); }   // alpha_fmt_p()

// alpha_bracket_layout(): the shortest first, each on the lowest level where it
// touches no other; smaller type when they take more than 60% of the height.
static void lay_brackets (const fig_t *f, brackets_t *b) {
  static const double SIZES[] = { 0.75, 0.65, 0.55, 0.5 };
  double r[4];
  int    n = b->n;
  b->squeezed = 0;
  b->height   = 0;
  if (!n) return;
  fig_region(f, r);
  double       w = r[1] - r[0], h = r[3] - r[2], per = 1.08 * b->K / w, *lw = pl_doubles(3 * (size_t) n), *a = lw + n, *z = a + n;
  const char **s = pl_words(n);
  int          most = 0;
  for (int i = 1; i < n; i++) {   // (By their length, then their left end.)
    int u = b->use[i], j = i;
    for (; j > 0; j--) {
      int v = b->use[j - 1], du = b->hi[u] - b->lo[u], dv = b->hi[v] - b->lo[v];
      if (dv < du || (dv == du && b->lo[v] <= b->lo[u])) break;
      b->use[j] = v;
    }
    b->use[j] = u;
  }
  for (int i = 0; i < n; i++) s[i] = b->label[b->use[i]] = p_text(b->p[b->use[i]]);
  for (int size = 0; size < 4; size++) {
    b->cex = SIZES[size];
    fig_widths(f, s, n, b->cex, 1, lw);
    most = 0;
    for (int i = 0; i < n; i++) {
      double lo = b->lo[b->use[i]], hi = b->hi[b->use[i]], mid = (lo + hi) / 2;
      a[i] = fmin(lo, mid - lw[i] * per / 2) - 0.08;
      z[i] = fmax(hi, mid + lw[i] * per / 2) + 0.08;
      int L = 0, clash = 1;
      while (clash) {
        L++;
        clash = 0;
        for (int j = 0; j < i && !clash; j++) clash = b->level[j] == L && a[i] < z[j] && a[j] < z[i];
      }
      b->level[i] = L;
      if (L > most) most = L;
    }
    b->step   = fig_line(f, b->cex) * 1.1 + 0.06;
    b->gap    = 0.06;
    b->height = b->gap + most * b->step;
    if (b->height <= 0.6 * h) return;
  }
  b->squeezed = 1;
  b->step     = fmax((0.6 * h - b->gap) / most, 0.02);
  b->height   = b->gap + most * b->step;
}

static double box_room (fig_t *f, fig_frame_t *fr, const fig_args_t *a, const void *ctx, double *ylim) {
  brackets_t *b = *(brackets_t *const *) ctx;
  double      r[4], span = b->top - b->bottom;
  b->n = 0;
  for (int i = 0; i < b->n_all; i++) b->use[b->n++] = i;
  lay_brackets(f, b);
  if (b->letters) b->height = 0.08 + fig_line(f, 0.85) * 1.2;
  int over = 0;
  for (int i = 0; i < b->n; i++) over |= b->p[b->use[i]] > 0.05;
  if (b->squeezed && over && !a->has[FIG_CAPTION]) {   // Too many: those of p <= 0.05, and a note.
    static const char *const NOTE = "Brackets for p <= 0.05 only";
    b->n = 0;
    for (int i = 0; i < b->n_all; i++) if (b->p[i] <= 0.05) b->use[b->n++] = i;
    if (f->facet) { if (f->seen) f->seen->seen_note = NOTE; }
    else {
      fig_type_t  tc = fig_caption_type();
      const char *s  = fig_wrap(f, NOTE, fig_title_width(f), tc.size, tc.font);
      fr->text[FIG_CAPTION] = s;
      f->mai[0] = fmin(f->mai[0] + fig_lines(s) * fig_line(f, tc.size) + 0.3 * fig_lu(f), 0.85 * f->h - f->mai[2]);
    }
    lay_brackets(f, b);
  }
  if (!(span > 0)) span = fmax(1, fabs(b->bottom));
  fig_region(f, r);
  double up = b->height, h = r[3] - r[2];
  ylim[0] = b->bottom;
  ylim[1] = b->top + (up > 0 ? 1.08 * up * span / (h - 1.08 * up) : 0);
  return up;
}

static void paint_brackets (fig_t *f, const void *ctx) {
  const brackets_t *b = *(const brackets_t *const *) ctx;
  double            y0 = fig_y(f, b->top);
  if (b->letters) {
    double *x = pl_doubles((size_t) b->K), y = fig_uy(f, y0 + 0.08);
    for (int j = 0; j < b->K; j++) x[j] = j + 1;
    fig_mark(f, "text", "letters", FIG_DATA, 0, "x", fig_vec(x, b->K), "y", mi_dbl(y), "label", mi_strings(b->letter, b->K), "size", mi_dbl(0.85), "font", mi_int(1),
             "color", mi_string(f->d->fg), "h", mi_dbl(0.5), "v", mi_dbl(0), "angle", mi_dbl(0), NULL);
  }
  for (int i = 0; i < b->n; i++) {
    int    q = b->use[i];
    double x1 = b->lo[q], x2 = b->hi[q], base = y0 + b->gap + (b->level[i] - 1) * b->step, foot = fig_uy(f, base), top = fig_uy(f, base + 0.04);
    double a[3] = { x1, x1, x2 }, u[3] = { foot, top, top }, z[3] = { x1, x2, x2 }, v[3] = { top, top, foot };
    fig_mark(f, "segments", "brackets", FIG_DATA, 0, "x", fig_vec(a, 3), "y", fig_vec(u, 3), "x1", fig_vec(z, 3), "y1", fig_vec(v, 3), "color", mi_string(f->d->fg), "width", mi_dbl(1), NULL);
    fig_mark(f, "text", "brackets", FIG_DATA, 0, "x", mi_dbl((x1 + x2) / 2), "y", mi_dbl(fig_uy(f, base + 0.07)), "label", mi_string(b->label[q]), "size", mi_dbl(b->cex), "font", mi_int(1),
             "color", mi_string(f->d->fg), "h", mi_dbl(0.5), "v", mi_dbl(0), "angle", mi_dbl(0), NULL);
  }
}

// alpha_plot_box()
int pl_box (pl_ctx_t *k, fig_chart_t *c, const double *y, const char *const *g, int n, const char *const *lev, int n_lev, const pl_pairs_t *pairs, const pl_box_t *o,
            const char *const **places, int *n_places) {

  // The groups that have values; with one pair, those two of them.
  const char **own = pl_words(n_lev + 1), **of = pl_words(n), *rest = NULL, *note = NULL;
  double      *v = pl_doubles((size_t) n);
  int          K = 0, m = 0, P, *code, np = pairs ? pairs->n : 0;
  char        *used = (char *) mi_alloc((size_t) n_lev + 1, 1);
  memset(used, 0, (size_t) n_lev + 1);
  (void) mi_match_names(g, n, lev, n_lev, &code);
  for (int i = 0; i < n; i++) if (code[i] >= 0) used[code[i]] = 1;
  for (int j = 0; j < n_lev; j++) if (used[j]) own[K++] = lev[j];
  const char **g1 = pl_words(np), **g2 = pl_words(np);
  for (int i = 0; i < np; i++) { g1[i] = pairs->group1[i]; g2[i] = pairs->group2[i]; }
  if (np == 1 && !g2[0]) {   // One against the others.
    rest = "others";
    for (int j = 1; pl_find(own, K, rest) >= 0; j++) rest = mi_text("others.%d", j);
    for (int i = 0; i < n; i++) { v[m] = y[i]; of[m++] = !g[i] ? NULL : is(g[i], g1[0]) ? g1[0] : rest; }
    own[0] = g1[0];
    own[1] = rest;
    K      = 2;
    g2[0]  = rest;
  }
  else if (np == 1) {
    for (int i = 0; i < n; i++) if (is(g[i], g1[0]) || is(g[i], g2[0])) { v[m] = y[i]; of[m++] = g[i]; }
    int q = 0;
    for (int j = 0; j < K; j++) if (is(own[j], g1[0]) || is(own[j], g2[0])) own[q++] = own[j];
    K = q;
  }
  else for (int i = 0; i < n; i++) { v[m] = y[i]; of[m++] = g[i]; }
  if (np) c->shows_p = 1;
  const char *const *at = pl_places(k, own, K, &P);   // Those of every panel.
  (void) mi_match_names(of, m, at, P, &code);

  brackets_t *b = (brackets_t *) mi_alloc(1, sizeof(brackets_t)), **ctx = (brackets_t **) mi_alloc(1, sizeof(brackets_t *));
  double     *p = pl_doubles((size_t) np), r[2];
  int        *lo = (int *) mi_alloc((size_t) np + 1, sizeof(int)), *hi = (int *) mi_alloc((size_t) np + 1, sizeof(int)), any = 0;
  memset(b, 0, sizeof(*b));
  *ctx = b;
  if (o->letters) {   // box_letters()
    int          q = 0, *differs = (int *) mi_alloc((size_t) np + 1, sizeof(int));
    const char **a1 = pl_words(np), **a2 = pl_words(np);
    for (int i = 0; i < np; i++) if (pl_find(own, K, g1[i]) >= 0 && g2[i] && pl_find(own, K, g2[i]) >= 0) {
      a1[q] = g1[i];
      a2[q] = g2[i];
      differs[q++] = mi_isnan(pairs->p[i]) ? MI_NA_INT : pairs->p[i] <= o->p_max;
    }
    if (!q) mi_input_error("letters", NULL, "`letters = TRUE` needs pairwise comparisons of the boxes: run the test with `pairwise = TRUE`.");
    const char **l = mi_pair_letters(a1, a2, differs, q, own, K);
    b->letters = 1;
    b->letter  = pl_words(P);
    for (int j = 0; j < P; j++) b->letter[j] = "";
    for (int j = 0; j < K; j++) b->letter[pl_find(at, P, own[j])] = l[j];
    note = mi_text("Groups differ (p <= %s) when they share no letter", mi_as_character(o->p_max));
  }
  else for (int i = 0; i < np; i++) {
    int i1 = pl_find(at, P, g1[i]), i2 = g2[i] ? pl_find(at, P, g2[i]) : -1;
    if (mi_isnan(pairs->p[i]) || i1 < 0 || i2 < 0) continue;
    if (pairs->p[i] > o->p_max) { any = 1; continue; }
    p[b->n_all]    = pairs->p[i];
    lo[b->n_all]   = (i1 < i2 ? i1 : i2) + 1;
    hi[b->n_all++] = (i1 < i2 ? i2 : i1) + 1;
  }
  if (any) note = mi_text("Brackets for p <= %s only", mi_as_character(o->p_max));
  b->K     = P;
  b->p     = p;
  b->lo    = lo;
  b->hi    = hi;
  b->use   = (int *) mi_alloc((size_t) np + 1, sizeof(int));
  b->level = (int *) mi_alloc((size_t) np + 1, sizeof(int));
  b->label = pl_words(np);
  fig_limits_none(r);
  fig_limits(r, v, m);
  b->bottom = r[0];
  b->top    = r[1];

  double     *place = pl_doubles((size_t) P);
  fig_cats_t *cats  = (fig_cats_t *) mi_alloc(1, sizeof(fig_cats_t)), q = { place, at, P, 0, 0, 0, NULL, 0 };
  for (int j = 0; j < P; j++) place[j] = j + 1;
  *cats = q;
  c->xcat     = cats;
  c->framed   = 1;
  c->las      = 1;
  c->xlim[0]  = 0.5;
  c->xlim[1]  = P + 0.5;
  c->ylim[0]  = r[0];
  c->ylim[1]  = r[1];
  c->room     = box_room;
  c->room_ctx = ctx;
  c->top      = r[1];
  c->text[FIG_MAIN]    = o->title;
  c->text[FIG_SUB]     = o->sub;
  c->text[FIG_XLAB]    = "";
  c->text[FIG_YLAB]    = o->label;
  c->text[FIG_CAPTION] = note;

  pl_boxes_t s;
  pl_box_style(k, P, fig_color("grey90"), 0.8, &s);
  pl_boxes(c, 1, v, code, m, P, &s);
  if (o->points) for (int j = 0; j < P; j++) {   // In a row, by their rank.
    int     q2 = 0;
    double *x = pl_doubles(2 * (size_t) m), *own_y = x + m;
    for (int i = 0; i < m; i++) if (code[i] == j) own_y[q2++] = v[i];
    if (!q2) continue;
    int *row = pl_order(own_y, q2);
    for (int i = 0; i < q2; i++) x[row[i]] = j + 1 + (q2 > 1 ? -0.15 + i * (0.3 / (q2 - 1)) : 0);
    fig_dots(c, "samples", x, own_y, q2, 16, 0.6, "#00000099", 1);
  }
  fig_paint(c, 0, paint_brackets, ctx);
  if (places) { *places = at; *n_places = P; }
  return 1;
}


//======================================================
// dysbiosis_score(), stochasticity_ratio()
//======================================================
static void make_dysbiosis (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  const mi_node *grp = pl_need(pl_attr(x, "groups"), "groups", 0), *dys = pl_attr(x, "dysbiotic"), *ctl = pl_attr(x, "control"), *q = pl_attr(x, "quantile");
  int            n = (int) x->n, m = 0, n_yes = 0;
  const double  *y = mi_doubles(x);
  double         cutoff = pl_number(x, "cutoff"), *v = pl_doubles((size_t) n);
  const char   **g = pl_words(n), **lev, *control = ctl && ctl->n ? mi_labels(ctl)[0] : NULL;
  pl_groups_t    all;
  pl_box_t       o;
  for (int i = 0; i < n; i++) m += !mi_isnan(y[i]);
  if (!m) mi_input_error("x", NULL, "`x` has no scores to draw: every score is NA.");
  memset(&all, 0, sizeof(all));
  pl_categories(grp, "groups", &all);
  // The controls first.
  int K = 0;
  lev = pl_words(all.n_levels + 1);
  if (control) lev[K++] = control;
  for (int j = 0; j < all.n_levels; j++) if (all.levels[j] && !is(all.levels[j], control)) lev[K++] = all.levels[j];
  m = 0;
  for (int i = 0; i < n; i++) if (!mi_isnan(y[i])) { v[m] = y[i]; g[m++] = all.levels[all.code[i]]; }
  for (size_t i = 0; dys && i < dys->n; i++) n_yes += dys->v.i[i] == 1;
  memset(&o, 0, sizeof(o));
  o.title  = pl_title(x, "Dysbiosis Score");
  o.label  = "Dysbiosis score";
  o.sub    = mi_text("Dysbiotic: %d of %d samples", n_yes, m);
  o.p_max  = 0.05;
  o.points = 1;
  pl_box(k, c, v, g, m, lev, K, NULL, &o, NULL, NULL);
  if (mi_isnan(cutoff)) return;
  c->text[FIG_CAPTION] = mi_text("Dashed line: the cut-off, the %s quantile of the controls' scores", q ? fig_format(mi_doubles(q), 1)[0] : "");
  fig_hline(c, "cutoff", cutoff, FIG_MUTED, 1, "dashed");
}

const char *pl_similarity (const mi_node *x) {   // sr_method_line()
  static const char *const NAMES[][2] = { { "ruzicka", "Ruzicka" }, { "jaccard", "Jaccard" }, { "bray", "1 - Bray-Curtis" }, { "sorensen", "Sorensen" } };
  const char *m = pl_text(x, "metric"), *nm = pl_text(x, "null_model"), *sim = "";
  char        up[64];
  if (!m || !nm) return NULL;
  for (int j = 0; j < 4; j++) if (is(m, NAMES[j][0])) sim = NAMES[j][1];
  size_t n = strlen(nm) < sizeof(up) - 1 ? strlen(nm) : sizeof(up) - 1;
  for (size_t i = 0; i < n; i++) up[i] = nm[i] >= 'a' && nm[i] <= 'z' ? (char) (nm[i] - 'a' + 'A') : nm[i];
  up[n] = 0;
  return mi_text("Similarity: %s; null model %s; %s null tables", sim, up, pl_thousands((int) pl_number(x, "n_draws")));
}

// `bv`: each group's bootstrap values, or NULL.
typedef struct { const char *name; const double *v; int n; } boot_t;
static void ratio_boxes (const mi_node *x, pl_ctx_t *k, fig_chart_t *c, const boot_t *bv, int K, const char *index) {
  const mi_node *comp = pl_attr(x, "comparisons");
  const mi_node *pm = mi_node_get(k->args, "p_max");
  double         p_max = 0.05;
  if (pm && (!mi_one_number(pm, &p_max) || !(p_max >= 0 && p_max <= 1))) mi_input_error("p_max", NULL, "`p_max` must be a number from 0 to 1.");
  int n = 0, m = 0;
  for (int j = 0; j < K; j++) n += bv[j].n;
  double      *v = pl_doubles((size_t) n);
  const char **g = pl_words(n), **lev = pl_words(K);
  for (int j = 0; j < K; j++) { lev[j] = bv[j].name; for (int i = 0; i < bv[j].n; i++) if (bv[j].v && !mi_isnan(bv[j].v[i])) { v[m] = bv[j].v[i]; g[m++] = lev[j]; } }
  if (!m) mi_input_error("x", NULL, "`x` has no bootstrap values to draw: every value is NA.");
  pl_pairs_t pairs = { 0, NULL, NULL, NULL };
  if (comp && mi_node_inherits(comp, "data.frame")) {
    int *row;
    pairs.n      = pl_rows(comp, "index", index, &row);
    pairs.group1 = pl_strings(comp, "group1", row, pairs.n);
    pairs.group2 = pl_strings(comp, "group2", row, pairs.n);
    pairs.p      = pl_numbers(comp, "p_adjusted", row, pairs.n);
  }
  pl_box_t    o;
  const char *how = pl_similarity(x);
  fig_args_t  a   = *k->a;
  pl_ctx_t    own = *k;
  memset(&o, 0, sizeof(o));
  a.col   = NULL;   // (`col` is the bars'.)
  own.a   = &a;
  o.title = pl_title(x, "Stochasticity Ratios");
  o.label = is(index, "nst") ? "Normalized stochasticity ratio" : is(index, "mst") ? "Modified stochasticity ratio" : "Stochasticity ratio";
  o.p_max = p_max;
  pl_box(&own, c, v, g, m, lev, K, &pairs, &o, NULL, NULL);
  k->own_places = own.own_places;
  c->text[FIG_CAPTION] = mi_text("%s%s; %d bootstrap resamples", how ? how : "", is(index, "st") ? "" : "; dashed line: 0.5", (int) pl_number(x, "n_bootstraps"));
  if (!is(index, "st")) fig_hline(c, "guide", 0.5, FIG_MUTED, 1, "dashed");
}

static const char *ratio_index (const mi_node *x, const mi_node *args) {
  const mi_node *bv = pl_attr(x, "bootstrap_values");
  const char    *index = pl_choice_arg(args, "index", "nst mst st", "nst");
  if (!bv || bv->type != MI_T_LIST) mi_input_error("x", NULL, "`x` has no bootstrap values: use `compare = TRUE`.");
  return index;
}

static void make_ratio (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  const char    *index = ratio_index(x, k->args);
  int            K = pl_height(x), named = 0;
  const char   **g = pl_strings(x, "group", NULL, K);
  boot_t        *b = (boot_t *) mi_alloc((size_t) K + 1, sizeof(boot_t));
  pl_matrix_t    m;
  for (int j = 0; j < K; j++) named |= g[j] != NULL;
  if (!pl_matrix(mi_node_get(pl_attr(x, "bootstrap_values"), index), &m) || m.p < K) mi_input_error("x", NULL, "`x` has no bootstrap values: use `compare = TRUE`."); // # nocov
  for (int j = 0; j < K; j++) { b[j].name = named ? g[j] : "All samples"; b[j].v = m.x + (size_t) j * m.n; b[j].n = m.n; }
  ratio_boxes(x, k, c, b, K, index);
}

// Of a split result without groups: a box per level (split_merge_mieco_stochasticity_ratio()).
static mi_node *draw_ratio (const mi_node *x, const char *type, const mi_node *args, const mi_node *device) {
  const mi_node *fits = pl_attr(x, "fits"), *first = fits && fits->n ? fits->v.list[0] : NULL;
  int            n_all = pl_height(x), named = 0;
  const char   **g = pl_strings(x, "group", NULL, n_all);
  for (int i = 0; g && i < n_all; i++) named |= g[i] != NULL;
  pl_split_t s;
  if (!pl_attr(x, "split") || !first || named || pl_given(args, "shared_axes")) return pl_figure(x, "stochasticity_ratio", type, args, device, make_ratio);
  pl_split_read(x, args, &s);
  if (s.lv.n_shown < 2) return pl_figure(x, "stochasticity_ratio", type, args, device, make_ratio);
  fig_dev_t   d;
  fig_args_t  a;
  pl_ctx_t    k;
  fig_chart_t c;
  const char *note = pl_merged_note(x, args, &s, 50), *index = ratio_index(first, args);
  fig_device(device, &d);
  fig_args_read(args, &d, &a);
  memset(&k, 0, sizeof(k));
  k.args     = args;
  k.a        = &a;
  k.d        = &d;
  k.type     = type;
  k.in_panel = 1;
  int     n = s.lv.n_shown;
  boot_t *b = (boot_t *) mi_alloc((size_t) n + 1, sizeof(boot_t));
  for (int j = 0; j < n; j++) {
    const mi_node *fit = pl_split_own(&s, s.lv.shown[j]);
    pl_matrix_t    m;
    memset(&b[j], 0, sizeof(b[j]));
    b[j].name = s.lv.name[s.lv.shown[j]];
    if (fit && pl_matrix(mi_node_get(pl_attr(fit, "bootstrap_values"), index), &m)) { b[j].v = m.x; b[j].n = m.n; }
  }
  fig_chart_new(&c);
  ratio_boxes(first, &k, &c, b, n, index);
  return pl_plain(&c, &a, &d, pl_split_title("", &s), s.lv.p_note, note);
}


//======================================================
// first_differences(), first_distances(): changes of
// each subject, with a box for each state
// (long_plot_pairs())
//======================================================
static void changes (const mi_node *x, fig_chart_t *c, const double *v, int zero, const char *main, const char *note, const char *ylab) {
  int          n = pl_height(x), K = 0, *code = (int *) mi_alloc((size_t) n + 1, sizeof(int)), *at;
  double      *st = pl_numbers(x, "state", NULL, n), *u = pl_doubles((size_t) n), wide = INFINITY, *a = pl_doubles(2 * (size_t) n), *b = a + n;
  const char **subject = pl_strings(x, "subject", NULL, n), **who;
  if (!n) mi_input_error("x", NULL, "`x` has no rows: there is nothing to draw.");
  for (int i = 0; i < n; i++) if (!mi_isnan(st[i])) u[K++] = st[i];
  qsort(u, (size_t) K, sizeof(double), cmp_value);
  int q = 0;
  for (int i = 0; i < K; i++) if (!i || u[i] != u[q - 1]) u[q++] = u[i];
  K = q;
  for (int j = 1; j < K; j++) wide = fmin(wide, u[j] - u[j - 1]);
  wide = K > 1 ? 0.5 * wide : 1;
  fig_limits_none(c->ylim);
  fig_limits(c->ylim, v, n);
  if (zero) { double z = 0; fig_limits(c->ylim, &z, 1); }
  if (!(c->ylim[1] >= c->ylim[0])) { c->ylim[0] = -1; c->ylim[1] = 1; }
  c->xlim[0] = u[0] - wide;
  c->xlim[1] = u[K - 1] + wide;
  c->text[FIG_MAIN]    = main;
  c->text[FIG_CAPTION] = note;
  c->text[FIG_XLAB]    = "State";
  c->text[FIG_YLAB]    = ylab;
  if (zero) fig_hline(c, "guide", 0, FIG_MUTED, 1, "dashed");
  int S = pl_unique(subject, n, &who);
  (void) mi_match_names(subject, n, who, S, &at);
  int *first = (int *) mi_alloc((size_t) S + 1, sizeof(int)), *last = (int *) mi_alloc((size_t) S + 1, sizeof(int)), *next = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  for (int s = 0; s < S; s++) first[s] = -1;
  for (int i = 0; i < n; i++) if (at[i] >= 0 && mi_isfinite(v[i])) { next[i] = -1; if (first[at[i]] < 0) first[at[i]] = i; else next[last[at[i]]] = i; last[at[i]] = i; }
  for (int s = 0; s < S; s++) {
    int m = 0;
    for (int i = first[s]; i >= 0; i = next[i]) {   // (In order of state, ties as they come.)
      int j = m++;
      for (; j > 0 && a[j - 1] > st[i]; j--) { a[j] = a[j - 1]; b[j] = b[j - 1]; }
      a[j] = st[i];
      b[j] = v[i];
    }
    if (m > 1) fig_line_of(c, "subjects", a, b, m, fig_fade(FIG_MUTED, 0.4), 1, NULL);
  }
  for (int i = 0; i < n; i++) { code[i] = -1; for (int j = 0; j < K && mi_isfinite(v[i]); j++) if (st[i] == u[j]) { code[i] = j; break; } }
  pl_boxes_t o;
  memset(&o, 0, sizeof(o));
  o.border = pl_words(K);
  for (int j = 0; j < K; j++) o.border[j] = "#000000";
  o.at    = u;
  o.wex   = wide;
  outliers(&o, NULL, NULL, 20, 0.6);
  pl_boxes(c, 0, v, code, n, K, &o);
}

static const char *from_state (const mi_node *x, const char *what) {
  const mi_node *b = pl_attr(x, "baseline");
  if (!b || b->type == MI_T_NULL || !b->n) return "Consecutive states";
  return mi_text("%s from state %s", what, mi_is_numeric(b) ? fig_format(mi_doubles(b), 1)[0] : mi_labels(b)[0]);
}

static void make_differences (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  const mi_node *want = pl_given(k->args, "feature"), *names = mi_node_attr(x, "names");
  const char   **cols = pl_words((int) x->n), *col;
  int            m = 0;
  for (size_t j = 0; j < x->n; j++) if (!pl_among(names->v.s[j], "sample subject state_from state")) cols[m++] = names->v.s[j];
  if (!m) mi_input_error("x", NULL, "`x` has no values to draw.");
  col = cols[0];
  if (want) {
    col = want->type == MI_T_STRING && want->n == 1 ? want->v.s[0] : NULL;
    if (!col || pl_find(cols, m, col) < 0) mi_input_error("feature", NULL, "`feature` must be the name of one of the value columns of `x`: %s.", mi_name_list(cols, m));
  }
  changes(x, c, pl_numbers(x, col, NULL, pl_height(x)), 1, "First Differences", from_state(x, "Differences"), is(col, "difference") ? "Difference" : mi_text("Difference in %s", col));
}

static void make_distances (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  (void) k;
  changes(x, c, pl_numbers(x, "distance", NULL, pl_height(x)), 0, pl_title(x, "First Distances"), from_state(x, "Distances"), "Distance");
}


//======================================================
// log_ratio(), balance()
//======================================================
static const char *side_text (const mi_node *f, int paren) {
  const char *s = "";
  int         n = f ? (int) f->n : 0;
  if (n > 3) return mi_text("%d features", n);
  for (int j = 0; j < n; j++) s = mi_text("%s%s%s", s, j ? " + " : "", mi_labels(f)[j]);
  return paren && n > 1 ? mi_text("(%s)", s) : s;
}

static void make_ratio_plot (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {

  const mi_node *num = pl_attr(x, "numerator"), *den = pl_attr(x, "denominator"), *names = mi_node_attr(x, "names"), *u_col = pl_given(k->args, "col"), *u_pch = pl_given(k->args, "pch");
  int            side = pl_legend_arg(mi_node_get(k->args, "legend")), n = (int) x->n, balance = is(pl_text(x, "method"), "balance"), n_ok = 0;
  const double  *v = mi_doubles(x);
  if (!n) mi_input_error("x", NULL, "`x` has no samples to plot.");
  (void) pl_need(num, "numerator", 0);
  (void) pl_need(den, "denominator", 0);
  pl_groups_t      g;
  pl_look_t        look;
  mi_formula_err_t err = { 0 };
  if (pl_groups(NULL, names && names->type == MI_T_STRING ? names->v.s : NULL, n, pl_given(k->args, "groups"), pl_given(k->args, "data"), &g, &err)) mi_formula_raise(&err);
  pl_used(&g, NULL, n);
  int *ok = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  for (int i = 0; i < n; i++) if (mi_isfinite(v[i])) ok[n_ok++] = i;
  if (!n_ok) mi_input_error("x", NULL, "`x` has no defined values to plot.");
  const char *notes[2] = { NULL, NULL };
  if ((num && num->n > 3) || (den && den->n > 3)) notes[0] = mi_text("Numerator: %s; denominator: %s", mi_name_list(mi_labels(num), (int) num->n), mi_name_list(mi_labels(den), (int) den->n));
  if (n_ok < n) notes[1] = mi_text("%s with an undefined %s not shown", pl_plural(n - n_ok, "sample"), balance ? "balance" : "log ratio");
  c->las               = 1;
  c->text[FIG_MAIN]    = pl_title(x, balance ? "Balance" : "Log ratio");
  c->text[FIG_CAPTION] = fig_notes(notes, 2);
  c->text[FIG_XLAB]    = g.title ? g.title : "";
  c->text[FIG_YLAB]    = balance ? mi_text("Balance of %s vs %s", side_text(num, 0), side_text(den, 0)) : mi_text("log(%s / %s)", side_text(num, 1), side_text(den, 1));
  double *y = pl_doubles(2 * (size_t) n), *px = y + n;
  for (int i = 0; i < n_ok; i++) y[i] = v[ok[i]];
  fig_limits_none(c->ylim);
  fig_limits(c->ylim, y, n_ok);

  if (g.values) {   // Against a number.
    for (int i = 0; i < n_ok; i++) px[i] = g.values[ok[i]];
    fig_limits_none(c->xlim);
    fig_limits(c->xlim, px, n_ok);
    fig_args_t a   = *k->a;
    mi_node   *col = u_col ? fig_colors(u_col, "col") : NULL, *pch = u_pch ? fig_shapes(u_pch) : NULL;
    a.col = a.pch = NULL;
    if (col && (int) col->n == n) { const char **s = pl_words(n_ok); for (int i = 0; i < n_ok; i++) s[i] = col->v.s[ok[i]]; col = fig_strs(s, n_ok); }
    if (pch && (int) pch->n == n) { int *s = (int *) mi_alloc((size_t) n_ok, sizeof(int)); for (int i = 0; i < n_ok; i++) s[i] = mi_int_of(pch, (size_t) ok[i]); pch = fig_ints(s, n_ok); }
    fig_style_t s = { pch ? pch : mi_int(1), NULL, col, NULL, NULL };
    fig_points(c, &a, px, y, n_ok, s);
    return;
  }

  // By group: a box, and the samples spread over it.
  int          K = 1, *box = (int *) mi_alloc((size_t) n + 1, sizeof(int)), *use = NULL;
  const char **labs = pl_words(g.code ? g.n_levels : 1), **color = pl_words(n), **ink;
  int         *shape = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  if (!g.code) {
    mi_node *pch = u_pch ? fig_shapes(u_pch) : NULL;
    labs[0] = "All samples";
    ink     = pl_colors(u_col ? u_col : mi_string(FIG_MUTED), n);
    for (int i = 0; i < n_ok; i++) { box[i] = 0; color[i] = ink[ok[i]]; shape[i] = pch && pch->n ? mi_int_of(pch, (size_t) ok[i] % pch->n) : 1; }
  }
  else {
    int *to = (int *) mi_alloc((size_t) g.n_levels + 1, sizeof(int));
    use = (int *) mi_alloc((size_t) g.n_levels + 1, sizeof(int));
    for (int l = 0; l < g.n_levels; l++) to[l] = -1;
    for (int i = 0; i < n_ok; i++) to[g.code[ok[i]]] = 0;
    K = 0;
    for (int l = 0; l < g.n_levels; l++) if (!to[l]) { labs[K] = g.levels[l] ? g.levels[l] : "NA"; use[K] = l; to[l] = K++; }
    pl_look(&g, n, u_col, u_pch, k->d, &look);
    for (int i = 0; i < n_ok; i++) { box[i] = to[g.code[ok[i]]]; color[i] = look.color[ok[i]]; shape[i] = look.shape[ok[i]]; }
    const char **pal = pl_words(K);
    int         *key = (int *) mi_alloc((size_t) K + 1, sizeof(int)), per = u_pch && (int) u_pch->n == g.n_levels;
    mi_node     *pch = u_pch ? fig_shapes(u_pch) : NULL;
    for (int j = 0; j < K; j++) { pal[j] = look.pal[use[j]]; key[j] = per ? mi_int_of(pch, (size_t) use[j]) : look.shape[0]; }
    pl_legend(c, side, labs, K, pal, g.title);
    c->legend.shape   = key;
    c->legend.n_shape = K;
  }
  double *place = pl_doubles((size_t) K);
  c->xlim[0]     = 0.5;
  c->xlim[1]     = K + 0.5;
  c->no_ticks[0] = 1;
  pl_boxes_t o;
  memset(&o, 0, sizeof(o));
  o.border = pl_words(K);
  o.wex    = 0.6;
  for (int j = 0; j < K; j++) { place[j] = j + 1; o.border[j] = fig_color("grey60"); }
  pl_spread(y, box, n_ok, K, px);
  pl_boxes(c, 0, y, box, n_ok, K, &o);
  if (k->a->x_axis) fig_axis_names(c, 1, place, labs, K, 0, -1, 1);
  fig_add(c, 0, "points", "samples", 1, "x", fig_vec(px, n_ok), "y", fig_vec(y, n_ok), "shape", fig_ints(shape, n_ok), "size", mi_dbl(1), "color", fig_strs(color, n_ok), "width", mi_dbl(1), NULL);
}


//======================================================
// species_accumulation() in random orders
//======================================================
static void make_orders (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  const mi_node *grp = pl_column(x, "group"), *perm = pl_attr(x, "richness_perm"), *lev = grp ? mi_node_attr(grp, "levels") : NULL;
  pl_matrix_t    m;
  static const char *const ALL[] = { "all" };
  pl_accumulation_check(x, k);
  if (!is(pl_text(x, "accumulator"), "random")) mi_input_error("type", NULL, "`type = \"box\"` needs `method = \"random\"`.");
  int g = pl_accumulation_group(k->args, lev ? lev->v.s : ALL, lev ? (int) lev->n : 1);
  if (perm && perm->type == MI_T_LIST && g < (int) perm->n) perm = perm->v.list[g];
  if (!pl_matrix(perm, &m)) mi_input_error("x", NULL, "`x` has no orders to draw."); // # nocov
  int         *code = (int *) mi_alloc((size_t) m.n * m.p + 1, sizeof(int));
  double      *at = pl_doubles((size_t) m.p);
  const char **name = pl_words(m.p);
  for (int j = 0; j < m.p; j++) { at[j] = j + 1; name[j] = mi_text("%d", j + 1); for (int i = 0; i < m.n; i++) code[i + (size_t) j * m.n] = j; }
  c->xlim[0] = 0.5;
  c->xlim[1] = m.p + 0.5;
  fig_limits_none(c->ylim);
  fig_limits(c->ylim, m.x, m.n * m.p);
  pl_accumulation_text(x, c);
  pl_boxes_t s;
  fig_args_t a   = *k->a;
  pl_ctx_t   own = *k;
  const mi_node *col = pl_given(k->args, "col");
  a.col = col ? mi_string(pl_colors(col, 1)[0]) : NULL;   // (The first one only.)
  own.a = &a;
  pl_box_style(&own, m.p, fig_color("grey90"), 0.8, &s);
  outliers(&s, k->a->pch, k->a->cex, 1, 1);
  pl_boxes(c, 1, m.x, code, m.n * m.p, m.p, &s);
  c->no_ticks[0] = 2;
  if (k->a->x_axis) fig_axis_at(c, 1, at, name, m.p);
}


//======================================================
// valencia(): the samples' scores
//======================================================
static void make_scores (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {

  // The colours of the VALENCIA article's figures, by sub-CST.
  static const char *const SUB[][2] = { { "I-A", "#FF6868" }, { "I-B", "#FFD4DA" }, { "II", "#B4FF68" }, { "III-A", "#FFBC6B" }, { "III-B", "#E4A67B" }, { "IV-A", "#C1ADEC" },
    { "IV-B", "#91A8ED" }, { "IV-C0", "#989898" }, { "IV-C1", "#FFC0CB" }, { "IV-C2", "#A8E5E5" }, { "IV-C3", "#9ACC9A" }, { "IV-C4", "#800080" }, { "V", "#FFFF71" } };
  static const char *const LABS[] = { "These samples", "VALENCIA reference: mean +/- sd" };
  static const int         SHAPE[] = { 22, 23 };
  static const double      SIZE[] = { 2, 1.2 };
  const mi_node *types = pl_attr(x, "types");
  if (!pl_attr(x, "scores") || !types || !mi_node_inherits(types, "data.frame") || !pl_column(x, "score")) mi_input_error(NULL, NULL, "Only valencia() results have scores to plot.");
  int          T = pl_height(types), n = pl_height(x), K = 0, others = 0, *code, any = 0;
  double      *size = pl_numbers(types, "n_samples", NULL, T), *mean = pl_maybe(types, "reference_score_mean", NULL, T), *sd = pl_maybe(types, "reference_score_sd", NULL, T);
  const char **name = pl_strings(types, "type", NULL, T), **lev = pl_words(T), **col = pl_words(T);
  double      *at = pl_doubles(7 * (size_t) T + 7), *left = at + T, *rm = left + T, *lo = rm + T, *hi = lo + T, *rx = hi + T;
  for (int j = 0; j < T; j++) if (size[j] > 0) { rm[K] = mean ? mean[j] : NAN; lo[K] = sd ? sd[j] : NAN; at[K] = K + 1; left[K] = K + 1 - 0.15; any |= !mi_isnan(rm[K]); lev[K++] = name[j]; }
  if (!K) mi_input_error(NULL, NULL, "No sample was assigned a type, so there are no scores to plot.");
  for (int j = 0; j < K; j++) { for (int s = 0; s < 13; s++) if (is(lev[j], SUB[s][0])) col[j] = SUB[s][1]; others += !col[j]; }
  const char **pal = fig_palette(others > 0 ? others : 1);
  for (int j = 0, q = 0; j < K; j++) if (!col[j]) col[j] = pal[q++];
  (void) mi_match_names(pl_strings(x, "type", NULL, n), n, lev, K, &code);
  pl_boxes_t s;
  pl_box_style(k, K, NULL, 0.4, &s);
  if (!k->a->col) s.fill = col;
  s.at = left;
  outliers(&s, k->a->pch, k->a->cex, 1, 1);
  c->xlim[0]        = 0.5;
  c->xlim[1]        = K + 0.5;
  c->las            = 1;
  c->no_ticks[0]    = 1;
  c->text[FIG_MAIN] = pl_title(x, "VALENCIA Community State Types");
  c->text[FIG_XLAB] = "Sub-CST";
  c->text[FIG_YLAB] = "Similarity to assigned sub-CST";
  pl_boxes(c, 1, pl_numbers(x, "score", NULL, n), code, n, K, &s);
  if (k->a->x_axis) fig_axis_names(c, 1, at, lev, K, 0, -1, 1);
  if (!any) return;
  const char **dash = pl_words(2), **ink = pl_words(2), **grey = pl_words(2);
  dash[1] = "solid";
  ink[0]  = ink[1]  = k->a->plain;
  grey[0] = grey[1] = fig_color("grey85");
  pl_legend(c, 1, LABS, 2, ink, NULL);
  c->legend.dash       = dash;
  c->legend.width      = 1;
  c->legend.shape      = SHAPE;
  c->legend.n_shape    = 2;
  c->legend.fill       = grey;
  c->legend.point_size = SIZE;
  const char **fill = pl_words(K);
  int          m = 0;
  for (int j = 0; j < K; j++) if (!mi_isnan(rm[j])) { double r = rm[j], e = lo[j]; rx[m] = j + 1.25; hi[m] = r + e; lo[m] = r - e; rm[m] = r; fill[m++] = col[j]; }
  fig_segments_of(c, "reference", rx, lo, rx, hi, m, k->a->plain, 1.5);
  fig_add(c, 0, "points", "reference", 1, "x", fig_vec(rx, m), "y", fig_vec(rm, m), "shape", mi_int(23), "size", mi_dbl(1.2), "color", mi_string(k->a->plain), "fill", fig_strs(fill, m), "width", mi_dbl(1), NULL);
}


const pl_plot_t PLOTS_BOX[] = {
  { "dysbiosis_score",      "box",       make_dysbiosis,   NULL },
  { "stochasticity_ratio",  "box",       NULL,             draw_ratio },
  { "first_differences",    "box",       make_differences, NULL },
  { "first_distances",      "box",       make_distances,   NULL },
  { "log_ratio",            "log_ratio", make_ratio_plot,  NULL },
  { "species_accumulation", "box",       make_orders,      NULL },
  { "types",                "box",       make_scores,      NULL },
  { NULL, NULL, NULL, NULL }
};
