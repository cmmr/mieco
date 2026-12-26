// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Plots of a count table (figure.h, plot.h): plot_composition()'s stacked bars, one per
// sample, and plot_abundance()'s heat map. Both work out what to draw in R
// (R/composition_barplot.r, R/abundance_heatmap.r), which hands it over as an object
// that only the drawing knows:
//
//   composition  proportions (segments x samples, named), col, entries (the legend's:
//                text, fill, font), runs (the groups along the bars: starts, ends,
//                labels) or NULL, clr (features x samples) or NULL, title, title_all,
//                caption; and of a split (attributes `split` and `fits`, one of these
//                per level) what the fullest level has, `full`: most, wide, label, span, of
//   abundance    z (rows from the top x columns, named), cells (their text) or NULL,
//                scale (range, col, at, labels, zero, title), runs (lengths, labels) or
//                NULL, strips and fstrip (col, title, labels, legend_col), tree_samples
//                and tree_features (merge, height, leaf) or NULL, title, caption
//
// Ported from mieco's own R code: cb_draw(), cb_draw_panel() and ah_draw() of those
// files.

#include "plot.h"
#include "call.h"

static double larger  (double a, double b) { return a > b ? a : b; }
static double smaller (double a, double b) { return a < b ? a : b; }
static const char *word_of (const mi_node *x) { return x && x->type == MI_T_STRING && x->n ? x->v.s[0] : NULL; }

static void words (fig_t *f, const char *role, int units, const double *x, int nx, const double *y, int ny, const char *const *s, int n, double size, int font, const char *color, double h, double v, double angle) {
  if (n > 0) fig_mark(f, "text", role, units, 0, "x", fig_vec(x, nx), "y", fig_vec(y, ny), "label", mi_strings(s, n), "size", mi_dbl(size), "font", mi_int(font), "color", mi_string(color),
                      "h", mi_dbl(h), "v", mi_dbl(v), "angle", mi_dbl(angle), NULL);
}


//======================================================
// The bars' places: 0.1 apart (none above 60 samples), and
// one more bar's width before each group but the first
// (cb_bars()).
//======================================================
typedef struct {
  int                m, n;           // Samples, and groups along them.
  double            *left, *right, *mids, lim[2], pitch;
  const char *const *label;          // By group: its name,
  double            *centre, *span;  // its middle, and the room its name has, in bars' widths.
} places_t;

static void place_bars (int m, const mi_node *runs, places_t *p) {
  double *v = pl_doubles(3 * (size_t) m), at = 0;
  memset(p, 0, sizeof(*p));
  p->m     = m;
  p->left  = v;
  p->right = v + m;
  p->mids  = v + 2 * m;
  p->pitch = m > 1 ? INFINITY : 1.1;
  const mi_node *st = runs ? mi_node_get(runs, "starts") : NULL, *en = runs ? mi_node_get(runs, "ends") : NULL, *lab = runs ? mi_node_get(runs, "labels") : NULL;
  if (runs && (!st || !en || !lab || st->n != en->n || lab->n != st->n || lab->type != MI_T_STRING)) mi_error("Internal error: the groups along the bars."); // # nocov
  p->n     = runs ? (int) st->n : 0;
  p->label = runs ? lab->v.s : NULL;
  for (int k = 0; k < m; k++) {
    double gap = m > 60 ? 0 : 0.1;
    for (int j = 1; j < p->n; j++) if (mi_int_of(st, (size_t) j) == k + 1) gap += 1;
    if (k) p->pitch = smaller(p->pitch, 1 + gap);
    p->left[k]  = at + gap;
    p->right[k] = at = p->left[k] + 1;
    p->mids[k]  = p->left[k] + 0.5;
  }
  p->lim[0] = m ? p->left[0] : 0;
  p->lim[1] = m ? p->right[m - 1] : 1;
  p->centre = pl_doubles(2 * (size_t) p->n);
  p->span   = p->centre + p->n;
  for (int j = 0; j < p->n; j++) {
    double a = p->left[mi_int_of(st, (size_t) j) - 1], b = p->right[mi_int_of(en, (size_t) j) - 1];
    p->centre[j] = (a + b) / 2;
    p->span[j]   = b - a + 1;
  }
}

// The size of the names of m samples, at 90 degrees, by the bars' spacing (`pitch` widths
// of `per` inches), up to 0.6; none above 60 samples (cb_names_cex()).
static double names_size (const fig_t *f, int m, double pitch, double per) { return m > 60 ? 0 : smaller(0.6, per * pitch / (1.05 * fig_line(f, 1))); }

// What goes under the bars: the samples' names, unless too small to read, and the groups'
// (cb_fit_names()). `slot`: the room that each of the n_all names `all` has, NULL: its own.
typedef struct { int on; double size, names, groups; fig_fit_t fit; } under_t;
static void fit_under (const fig_t *f, const places_t *p, const char *const *names, double per, const char *const *all, const double *slot, int n_all, under_t *u) {
  memset(u, 0, sizeof(*u));
  u->size  = names_size(f, p->m, p->pitch, per);
  u->on    = u->size >= 0.35;
  u->names = u->on ? larger(fig_widest(f, names, p->m, u->size, 1), 0) + 0.1 : 0;
  if (!p->n) return;
  double *own = pl_doubles((size_t) p->n);
  for (int j = 0; j < p->n; j++) own[j] = p->span[j] * per;
  fig_fit_labels(f, all ? all : p->label, slot ? slot : own, all ? n_all : p->n, 0.8, 2, 0.25 * f->h, &u->fit);
  u->groups = u->fit.height + 0.1;
  if (!all) return;
  const char **s = pl_words(p->n);
  for (int j = 0; j < p->n; j++) { int at = pl_find(all, n_all, p->label[j]); s[j] = at >= 0 ? u->fit.labels[at] : p->label[j]; }
  u->fit.labels = s;
}

static void draw_under (fig_t *f, const places_t *p, const char *const *names, const under_t *u) {
  if (u->on) {
    fig_fit_t t;
    memset(&t, 0, sizeof(t));
    t.labels = (const char **) names;
    t.angle  = 90;
    t.size   = u->size;
    fig_labels_under(f, "x-axis", p->mids, &t, p->m, 0.05, 1, f->d->axis.color);
  }
  if (p->n) fig_labels_under(f, "groups", p->centre, &u->fit, p->n, u->names + 0.1, 2, f->d->fg);
}


//======================================================
// plot_composition()
//======================================================
typedef struct {
  const pl_ctx_t    *k;
  places_t           p;
  const char *const *names;                  // The samples'.
  fig_legend_t       legend;                 // Its entries; .n is 0 without one.
  int                side;
  const char        *title, *sub, *caption;
  const mi_node     *full;                   // Of a split: what the fullest level has.
  // Worked out as the figure is laid out.
  under_t            u;
  const char        *main, *under;
  double             top, bottom, legend_h;
  int                heat;                   // A heat map goes below the bars.
  double             heat_left;
  const double      *fixed;                  // Its margins, once they are known.
} comp_t;

static void legend_entries (const mi_node *x, comp_t *c) {
  const mi_node *e = mi_node_get(x, "entries"), *text = mi_node_get(e, "text"), *fill = mi_node_get(e, "fill"), *font = mi_node_get(e, "font");
  fig_legend_t  *l = &c->legend;
  memset(l, 0, sizeof(*l));
  if (!c->side || !text || !fill || !font) return;
  int          n = (int) text->n, *face = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  const char **line = pl_words(n), **box = pl_words(n);
  for (int j = 0; j < n; j++) {
    box[j]  = fill->v.s[j] ? fig_color(fill->v.s[j]) : NULL;
    line[j] = box[j] ? fig_color("grey40") : NULL;
    face[j] = mi_int_of(font, (size_t) j);
  }
  l->labels     = text->v.s;
  l->n          = n;
  l->ncol       = 1;
  l->size       = 0.7;
  l->color      = l->box = box;
  l->box_border = line;
  l->font       = face;
}

// cb_draw()'s margins: room for the names, the groups' and the legend.
static void comp_margins (fig_t *f, const fig_args_t *a, void *ctx, double mai[4]) {
  comp_t      *c   = (comp_t *) ctx;
  const char  *text[FIG_N_TEXTS] = { c->title, c->sub, c->caption, NULL, NULL };
  fig_type_t   tc  = fig_caption_type();
  double       wide = 0;
  if (c->fixed) { memcpy(mai, c->fixed, 4 * sizeof(double)); return; }
  if (f->facet) fig_panel_texts(f, text);
  if (!a->ann) memset(text, 0, sizeof(text));
  for (int j = 0; j < c->legend.n; j++) wide = larger(wide, fig_width(f, c->legend.labels[j], 0.7, 2));
  wide += 0.6;
  if (c->heat) mai[1] = larger(mai[1], c->heat_left);
  if (c->side == 1) mai[3] = larger(mai[3], wide);
  // (The heat map's key is 4% to 8% of the plot's width right of it, its labels after that.)
  if (c->heat) mai[3] = larger(mai[3], (0.1 * (f->w - mai[1]) + 0.55) / 1.1);
  double pw = larger(f->w - mai[1] - mai[3], 0.2), lu = fig_lu(f);
  fit_under(f, &c->p, c->names, pw / (c->p.lim[1] - c->p.lim[0]) / 1.08, NULL, NULL, 0, &c->u);

  // The title, above the plot and clear of the top y label.
  double tw = larger(larger(f->w - mai[1] - 0.08, 0.6 * f->w), 0.1);
  c->main   = fig_wrap(f, fig_has_text(text[FIG_MAIN]) ? text[FIG_MAIN] : NULL, tw, a->main.size, a->main.font);
  c->sub    = fig_wrap(f, fig_has_text(text[FIG_SUB]) ? text[FIG_SUB] : NULL, tw, a->sub.size, a->sub.font);
  c->under  = fig_wrap(f, fig_has_text(text[FIG_CAPTION]) ? text[FIG_CAPTION] : NULL, tw, tc.size, tc.font);
  c->top    = 0.5 * fig_line(f, mi_node_get(c->k->args, "cex.axis") ? a->axis.size : 1) + 0.08;
  mai[2]    = fig_heads_h(f, c->main, c->sub, a->main, a->sub) + c->top + 0.15;
  f->title  = c->main;
  c->legend_h = 0;
  if (c->side == 2 && c->legend.n) {
    c->legend.ncol = (int) larger(1, floor((f->w - mai[1] - mai[3]) / wide));
    c->legend_h    = (c->legend.n + c->legend.ncol - 1) / c->legend.ncol * fig_line(f, 1) * 0.7 * 1.2 + 0.2;
  }
  c->bottom = c->u.names + c->u.groups + 0.25;
  double low = c->bottom + c->legend_h + (c->under ? 0.3 * lu + fig_lines(c->under) * fig_line(f, tc.size) : 0);
  mai[0] = c->heat ? larger(0.3, low) : larger(mai[0], low);
  if (!c->heat) fig_squash(mai, f->w, f->h);
}

// The groups' names, a legend below, and the caption: under the last of the plots.
static void comp_foot (fig_t *f, const comp_t *c) {
  double r[4];
  fig_region(f, r);
  draw_under(f, &c->p, c->names, &c->u);
  if (c->side == 2 && c->legend.n) {
    fig_legend_t l = c->legend;
    l.hang = 1;
    fig_legend_at(f, &l, (r[0] + r[1]) / 2, r[2] - (c->u.names + c->u.groups + 0.15));
  }
  fig_draw_caption(f, c->under, r[2] - (c->bottom - 0.15) - c->legend_h);
}

static void comp_paint (fig_t *f, const void *ctx) {
  const comp_t *c = (const comp_t *) ctx;
  double        r[4];
  fig_region(f, r);
  fig_draw_heads(f, c->main, c->sub, f->args->main, f->args->sub, r[3] + c->top);
  if (c->side == 1 && c->legend.n) {
    fig_legend_t l = c->legend;
    l.right = 1;
    fig_legend_at(f, &l, r[1] + 0.1, r[3]);
  }
  if (!c->heat) comp_foot(f, c);
}

// A panel of a split: what is under the axis, sized alike in every panel (cb_draw_panel()).
static double comp_under (fig_t *f, const fig_args_t *a, void *ctx) {
  comp_t       *c = (comp_t *) ctx;
  const double *m = f->facet ? f->facet->mai : NULL, *most = mi_doubles(mi_node_get(c->full, "most")), *wide = mi_doubles(mi_node_get(c->full, "wide"));
  double        pw = larger(f->w - (m ? m[1] + m[3] : 0.8), 0.2), of = a->has_xlim ? a->xlim[1] - a->xlim[0] : c->p.lim[1] - c->p.lim[0];
  const mi_node *lab = pl_given(c->full, "label"), *span = pl_given(c->full, "span"), *each = pl_given(c->full, "of");
  const char   **all = NULL;
  double        *slot = NULL;
  int            n = 0;
  if (lab && span && each) {
    n    = pl_unique(lab->v.s, (int) lab->n, &all);
    slot = pl_doubles((size_t) n);
    for (int j = 0; j < n; j++) slot[j] = INFINITY;
    for (size_t i = 0; i < lab->n; i++) {
      int at = pl_find(all, n, lab->v.s[i]);
      if (at >= 0) slot[at] = smaller(slot[at], mi_doubles(span)[i] * pw / (a->has_xlim ? of : mi_doubles(each)[i]) / 1.08);
    }
  }
  fit_under(f, &c->p, c->names, pw / of / 1.08, all, slot, n, &c->u);
  if (c->u.on && !(names_size(f, (int) most[0], 1.1, pw / larger(wide[0], of) / 1.08) >= 0.35)) { c->u.on = 0; c->u.names = 0; }
  if (f->seen) f->seen->seen_names = c->u.on || c->p.n;
  return c->u.names + c->u.groups;
}
static void comp_paint_under (fig_t *f, const void *ctx) { const comp_t *c = (const comp_t *) ctx; draw_under(f, &c->p, c->names, &c->u); }

static comp_t *make_bars (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  const mi_node *P = pl_need(mi_node_get(x, "proportions"), "proportions", 1), *col = pl_need(mi_node_get(x, "col"), "col", 0);
  comp_t        *s = (comp_t *) mi_alloc(1, sizeof(comp_t));
  pl_matrix_t    m;
  memset(s, 0, sizeof(*s));
  if (!pl_matrix(P, &m) || col->type != MI_T_STRING || (int) col->n < m.n || !pl_columns(P)) (void) pl_need(NULL, "proportions", 1);
  s->k       = k;
  s->names   = pl_columns(P);
  s->side    = pl_legend_arg(mi_node_get(k->args, "legend"));
  s->title   = k->a->has[FIG_MAIN]    ? k->a->text[FIG_MAIN]    : word_of(mi_node_get(x, k->one ? "title_all" : "title"));
  s->sub     = k->a->text[FIG_SUB];
  s->caption = k->a->has[FIG_CAPTION] ? k->a->text[FIG_CAPTION] : word_of(mi_node_get(x, "caption"));
  s->full    = pl_given(x, "full");
  place_bars(m.p, pl_given(x, "runs"), &s->p);
  legend_entries(x, s);

  size_t       all = (size_t) m.n * (size_t) m.p;
  double      *x0 = pl_doubles(4 * all), *y0 = x0 + all, *x1 = y0 + all, *y1 = x1 + all;
  const char **fill = pl_words((int) all);
  for (int j = 0; j < m.p; j++) {
    double sum = 0;
    for (int i = 0; i < m.n; i++) {
      size_t at = (size_t) i + (size_t) j * m.n;
      x0[at] = s->p.left[j];
      x1[at] = s->p.right[j];
      y0[at] = sum;
      y1[at] = sum += m.x[at];
      fill[at] = fig_color(col->v.s[i]);
      if (!fill[at] && col->v.s[i]) mi_input_error("col", NULL, "`col` must be colours: \"%s\" is none.", col->v.s[i]);
    }
  }
  fig_add(c, 1, "rect", "bars", 1, "x", fig_vec(x0, (int) all), "y", fig_vec(y0, (int) all), "x1", fig_vec(x1, (int) all), "y1", fig_vec(y1, (int) all), "fill", fig_strs(fill, (int) all),
          "width", mi_dbl(1), NULL);
  memcpy(c->xlim, s->p.lim, sizeof(c->xlim));
  c->exact[1]    = 1;
  c->no_frame    = 1;
  c->no_ticks[0] = 1;
  c->las         = 1;
  c->text[FIG_YLAB] = "Proportion";
  c->own_ctx     = s;
  return s;
}

static void make_composition (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  comp_t *s = make_bars(x, k, c);
  if (k->one) {
    c->text[FIG_MAIN]    = s->title;
    c->text[FIG_CAPTION] = s->caption;
    c->foot = comp_under;
    if (s->legend.n) { c->has_legend = 1; c->legend_right = s->side == 1; c->legend = s->legend; }
    fig_paint(c, 0, comp_paint_under, s);
    return;
  }
  c->margins = comp_margins;
  fig_paint(c, 0, comp_paint, s);
}

// With a heat map of centred log ratios below the bars, a cell per bar.
static mi_node *draw_composition (const mi_node *x, const char *type, const mi_node *args, const mi_node *device) {
  const mi_node *clr = pl_given(x, "clr");
  if (!clr) return pl_figure(x, "composition", type, args, device, make_composition);
  fig_dev_t   d;
  fig_args_t  a;
  pl_ctx_t    k;
  fig_chart_t c;
  pl_matrix_t m;
  fig_device(device, &d);
  fig_args_read(args, &d, &a);
  memset(&k, 0, sizeof(k));
  k.args = args;
  k.a    = &a;
  k.d    = &d;
  k.type = type;
  k.kind = "composition";
  fig_chart_new(&c);
  comp_t *s = make_bars(x, &k, &c);
  fig_paint(&c, 0, comp_paint, s);
  if (!pl_matrix(clr, &m) || !m.rows) (void) pl_need(NULL, "clr", 1);
  fig_open(&d, 1);
  fig_t   f[2], page;
  double  low = d.height * 1.4 / 3.4, cell[2][4] = { { 0, low, d.width, d.height }, { 0, 0, d.width, low } }, mai[4], r[4], top = 0;
  fig_new(&page, &d, d.width, d.height, 1);
  for (int j = 0; j < 2; j++) fig_new(&f[j], &d, d.width, cell[j][3] - cell[j][1], 1);
  s->heat      = 1;
  s->heat_left = larger(fig_widest(&f[0], m.rows, m.n, 0.7, 1), 0) + 0.25;
  memcpy(mai, d.mai, sizeof(mai));
  comp_margins(&f[0], &a, s, mai);
  const char *title = f[0].title;
  // (The margins of both, but for the bottom of the first and the top of the second.)
  double first[4] = { 0.15, mai[1], mai[2], mai[3] }, second[4] = { mai[0], mai[1], 0.1, mai[3] };
  fig_squash(first, f[0].w, f[0].h);
  fig_squash(second, f[1].w, f[1].h);
  s->fixed  = first;
  c.margins = comp_margins;
  fig_chart_draw(&f[0], &c, &a);

  fig_t *g = &f[1];
  double ylim[2] = { 0.5, m.n + 0.5 };
  memcpy(g->mai, second, sizeof(second));
  g->pad[1] = 0;
  fig_window(g, a.has_xlim ? a.xlim : c.xlim, ylim, NAN);
  fig_region(g, r);
  // Each bar's own cell, and one without a colour in each gap.
  double *edge = pl_doubles(2 * (size_t) m.p + 1);
  int    *of   = (int *) mi_alloc(2 * (size_t) m.p + 1, sizeof(int)), nx = 0, k1;
  edge[0] = s->p.left[0];
  for (int j = 0; j < m.p; j++) {
    if (j && s->p.left[j] > s->p.right[j - 1] + 1e-9) { of[nx++] = -1; edge[nx] = s->p.left[j]; }
    of[nx++] = j;
    edge[nx] = s->p.right[j];
  }
  size_t  all = (size_t) m.n * (size_t) m.p;
  for (size_t i = 0; i < all; i++) if (mi_isfinite(m.x[i])) top = larger(top, fabs(m.x[i]));
  if (!(top > 0)) top = 1;
  const char **pal  = fig_scale(NULL, 65, "bluered", &k1), **names = pl_words(m.n);
  int         *in   = fig_cells(m.x, all, -top, top, k1, 0), *z = (int *) mi_alloc((size_t) nx * (size_t) m.n + 1, sizeof(int));
  double      *at   = pl_doubles((size_t) m.n), *y = fig_edges(0.5, m.n);
  for (int i = 0; i < m.n; i++) {   // (The first row at the top.)
    int row = m.n - 1 - i;
    at[i]    = i + 1;
    names[i] = m.rows[row];
    for (int j = 0; j < nx; j++) z[j + i * nx] = of[j] < 0 ? -1 : in[row + of[j] * m.n];
  }
  fig_mark_add(g, fig_image_node("cells", FIG_DATA, 1, edge, nx, y, m.n, z, pal, k1, NULL, 1));
  fig_axis_bare(g, 2, at, names, m.n, smaller(0.7, 0.9 * (r[3] - r[2]) / m.n / fig_line(g, 1)), 1);
  double w = r[1] - r[0], box[4] = { r[1] + 0.04 * w, r[2], r[1] + 0.08 * w, r[3] };
  fig_key(g, pal, k1, -top, top, "clr", box, NULL, 0);
  comp_foot(g, s);
  mi_node *panel[2] = { fig_panel(&f[0], "proportions", cell[0]), fig_panel(g, "clr", cell[1]) };
  return fig_figure(&d, title, panel, 2, &page);
}


//======================================================
// plot_abundance()
//======================================================
typedef struct { const char *title, *const *labels, *const *color, *const *cells; int n; double w, h; } strip_t;

static const char *const *colors_of (const mi_node *x) {
  if (!x || x->type != MI_T_STRING) return NULL;
  const char **s = pl_words((int) x->n);
  for (size_t j = 0; j < x->n; j++) s[j] = x->v.s[j] ? fig_color(x->v.s[j]) : NULL;
  return s;
}
static void strip_of (const mi_node *x, strip_t *s) {
  const mi_node *lab = mi_node_get(x, "labels");
  memset(s, 0, sizeof(*s));
  s->title  = word_of(mi_node_get(x, "title"));
  s->n      = lab && lab->type == MI_T_STRING ? (int) lab->n : 0;
  s->labels = s->n ? lab->v.s : NULL;
  s->color  = colors_of(mi_node_get(x, "legend_col"));
  s->cells  = colors_of(mi_node_get(x, "col"));
  if (!s->title || (s->n && !s->color) || !s->cells) mi_error("Internal error: a bar of annotations."); // # nocov
}

#define SMALL 0.7
#define HEADS (SMALL * 1.07)   // The size of a legend's title.
#define STRIP 0.15             // A bar of annotations' height, and the gap after it.
#define SGAP  0.04

// A legend's block: its title, then a box and a label per entry (ah_draw_block()).
static void draw_block (fig_t *f, const strip_t *b, double x, double top, double lh) {
  double *v = pl_doubles(3 * (size_t) b->n), mid = top - lh / 2, x1 = x + 0.12, at = x + 0.2;
  words(f, "legend", FIG_INCHES, &x, 1, &mid, 1, &b->title, 1, HEADS, 2, f->d->fg, 0, 0.5, 0);
  if (!b->n) return;
  for (int j = 0; j < b->n; j++) { v[j] = top - lh * (j + 1.5); v[b->n + j] = v[j] - 0.06; v[2 * b->n + j] = v[j] + 0.06; }
  fig_mark(f, "rect", "legend", FIG_INCHES, 0, "x", mi_dbl(x), "y", fig_vec(v + b->n, b->n), "x1", mi_dbl(x1), "y1", fig_vec(v + 2 * b->n, b->n), "fill", fig_strs(b->color, b->n),
           "color", mi_string(fig_color("grey40")), "width", mi_dbl(1), NULL);
  words(f, "legend", FIG_INCHES, &at, 1, v, b->n, b->labels, b->n, SMALL, 1, f->d->fg, 0, 0.5, 0);
}

typedef struct { const char *title, *const *col, *const *labels; int k, n, zero; double lo, hi; const double *at; } scale_t;

// The key, with a box of its own for 0 on a logarithmic scale (ah_draw_key()).
static void draw_scale (fig_t *f, const scale_t *s, double x, double top, double high, double lh) {
  double mid = top - lh / 2, y1 = top - lh - 0.05, y0 = y1 - high, *y = pl_doubles((size_t) s->k + 1), xs[2] = { x, x + 0.15 }, *v = pl_doubles((size_t) s->n), at = x + 0.23;
  int   *c   = (int *) mi_alloc((size_t) s->k + 1, sizeof(int));
  words(f, "key", FIG_INCHES, &x, 1, &mid, 1, &s->title, 1, HEADS, 2, f->d->fg, 0, 0.5, 0);
  for (int j = 0; j <= s->k; j++) { y[j] = y0 + j * high / s->k; c[j] = j; }
  fig_mark_add(f, fig_image_node("key", FIG_INCHES, 0, xs, 1, y, s->k, c, s->col, s->k, NULL, 1));
  fig_mark(f, "rect", "key", FIG_INCHES, 0, "x", mi_dbl(xs[0]), "y", mi_dbl(y0), "x1", mi_dbl(xs[1]), "y1", mi_dbl(y1), "color", mi_string(f->d->fg), "width", mi_dbl(1), NULL);
  for (int j = 0; j < s->n; j++) v[j] = y0 + (s->at[j] - s->lo) / (s->hi - s->lo) * high;
  if (s->n) {
    fig_mark(f, "segments", "key", FIG_INCHES, 0, "x", mi_dbl(xs[1]), "y", fig_vec(v, s->n), "x1", mi_dbl(x + 0.2), "y1", fig_vec(v, s->n), "color", mi_string(f->d->fg), "width", mi_dbl(1), NULL);
    words(f, "key", FIG_INCHES, &at, 1, v, s->n, s->labels, s->n, SMALL, 1, f->d->fg, 0, 0.5, 0);
  }
  if (s->zero) {
    static const char *const ZERO[] = { "0" };
    double zb = y0 - 0.3, zm = zb + 0.075;
    fig_mark(f, "rect", "key", FIG_INCHES, 0, "x", mi_dbl(xs[0]), "y", mi_dbl(zb), "x1", mi_dbl(xs[1]), "y1", mi_dbl(zb + 0.15), "fill", mi_string(f->d->bg ? f->d->bg : "#FFFFFF"),
             "color", mi_string(f->d->fg), "width", mi_dbl(1), NULL);
    words(f, "key", FIG_INCHES, &at, 1, &zm, 1, ZERO, 1, SMALL, 1, f->d->fg, 0, 0.5, 0);
  }
}

// `leaf`: each observation's column (or row), from 1.
typedef struct { int m; const int *merge; const double *height; double *leaf; } tree_t;
static int tree_of (const mi_node *x, tree_t *t) {
  const mi_node *m = x ? mi_node_get(x, "merge") : NULL, *h = x ? mi_node_get(x, "height") : NULL, *l = x ? mi_node_get(x, "leaf") : NULL;
  memset(t, 0, sizeof(*t));
  if (!m || !h || !l || m->n != 2 * h->n || l->n != h->n + 1) return 0;
  int *v = (int *) mi_alloc(m->n + 1, sizeof(int));
  for (size_t j = 0; j < m->n; j++) v[j] = mi_int_of(m, j);
  t->m      = (int) l->n;
  t->merge  = v;
  t->height = mi_doubles(h);
  t->leaf   = pl_doubles(l->n);
  memcpy(t->leaf, mi_doubles(l), l->n * sizeof(double));
  return 1;
}

static mi_node *draw_abundance (const mi_node *x, const char *type, const mi_node *args, const mi_node *device) {

  fig_dev_t      d;
  fig_args_t     a;
  fig_t          fig, *f = &fig;
  pl_matrix_t    z;
  const mi_node *Z = pl_need(mi_node_get(x, "z"), "z", 1), *sc = pl_need(mi_node_get(x, "scale"), "scale", 2), *cells = pl_given(x, "cells"), *runs = pl_given(x, "runs"), *bars = pl_given(x, "strips");
  int            key = pl_flag_arg(args, "key", 1), side = pl_legend_arg(mi_node_get(args, "legend"));
  scale_t        s;
  tree_t         ts, tf;
  (void) type;
  fig_device(device, &d);
  fig_args_read(args, &d, &a);
  if (!pl_matrix(Z, &z) || !z.rows || !pl_columns(Z)) (void) pl_need(NULL, "z", 1);
  const char *const *cols = pl_columns(Z);
  const mi_node *lim = pl_need(mi_node_get(sc, "range"), "range", 1), *at = mi_node_get(sc, "at"), *lab = mi_node_get(sc, "labels"), *pal = pl_need(mi_node_get(sc, "col"), "col", 0);
  s.title  = word_of(mi_node_get(sc, "title"));
  s.col    = colors_of(pal);
  s.k      = (int) pal->n;
  s.lo     = mi_doubles(lim)[0];
  s.hi     = mi_doubles(lim)[1];
  s.n      = at && lab && at->n == lab->n && at->n ? (int) at->n : 0;
  s.at     = s.n ? mi_doubles(at) : NULL;
  s.labels = s.n ? lab->v.s : NULL;
  s.zero   = pl_flag(mi_node_get(sc, "zero")) == 1;

  // The columns' places: a gap between the groups.
  int     R = z.n, m = z.p, n_run = runs ? (int) pl_need(mi_node_get(runs, "lengths"), "lengths", 1)->n : 0;
  double *xs = pl_doubles((size_t) m), W, *size = pl_doubles((size_t) n_run + 1);
  const char *const *group = runs ? pl_need(mi_node_get(runs, "labels"), "labels", 0)->v.s : NULL;
  for (int g = 0, j = 0; g < (n_run ? n_run : 1); g++) {
    int len = n_run ? mi_int_of(mi_node_get(runs, "lengths"), (size_t) g) : m;
    size[g] = len;
    for (int i = 0; i < len && j < m; i++, j++) xs[j] = j + 1 + g;
  }
  W = xs[m - 1];
  int     nS = bars ? (int) bars->n : 0, has_f = pl_given(x, "fstrip") != NULL, nB = nS + has_f;
  strip_t *strip = (strip_t *) mi_alloc((size_t) nB + 1, sizeof(strip_t));
  for (int j = 0; j < nS; j++) strip_of(bars->v.list[j], &strip[j]);
  if (has_f) strip_of(mi_node_get(x, "fstrip"), &strip[nS]);
  int has_s = tree_of(pl_given(x, "tree_samples"), &ts), has_t = tree_of(pl_given(x, "tree_features"), &tf);

  fig_open(&d, 0);
  fig_new(f, &d, d.width, d.height, d.cex);
  double lh = fig_line(f, 1) * SMALL * 1.25, line = fig_line(f, 1), lu = fig_lu(f);
  double stripH = nS * (STRIP + SGAP), treeS = has_s ? 0.6 : 0, treeF = has_t ? 0.6 : 0, fsw = has_f ? STRIP + SGAP : 0;
  int    names_on = m <= 60;
  double namew = names_on ? larger(fig_widest(f, cols, m, SMALL, 1), 0) + 0.1 : 0.05, grph = 0, alw = 0;
  fig_fit_t gfit;
  double *slot = pl_doubles((size_t) n_run + 1);
  // The groups' names under the samples', sized for a first guess at the plot's width, and
  // again below for its true width.
  #define FIT_GROUPS(pw) do { for (int g = 0; g < n_run; g++) slot[g] = (size[g] + 1) * (pw) / W; \
    if (n_run) { fig_fit_labels(f, group, slot, n_run, 0.8, 2, 0.25 * f->h, &gfit); grph = gfit.height + 0.1; } } while (0)
  FIT_GROUPS(f->w * 0.6);
  for (int j = 0; j < nS; j++) alw = larger(alw, fig_width(f, strip[j].title, SMALL, 1) + 0.1);
  double left = larger(larger(treeF + fsw + 0.05, alw), 0.1) + 0.1;

  const char *main = a.has[FIG_MAIN] ? a.text[FIG_MAIN] : word_of(mi_node_get(x, "title")), *sub = a.text[FIG_SUB], *note = a.has[FIG_CAPTION] ? a.text[FIG_CAPTION] : word_of(mi_node_get(x, "caption"));
  if (!a.ann) main = sub = note = NULL;
  double      tw   = larger(larger(f->w - left - 0.08, 0.6 * f->w), 0.1);
  fig_type_t  tc   = fig_caption_type();
  main = fig_wrap(f, fig_has_text(main) ? main : NULL, tw, a.main.size, a.main.font);
  sub  = fig_wrap(f, fig_has_text(sub) ? sub : NULL, tw, a.sub.size, a.sub.font);
  if (!fig_has_text(note)) note = NULL;
  #define NOTE_H(s) ((s) ? 0.3 * lu + fig_lines(s) * fig_line(f, tc.size) : 0)
  const char *cap = fig_wrap(f, note, tw, tc.size, tc.font);
  double      top = 0.1 + fig_heads_h(f, main, sub, a.main, a.sub) + 0.1 + treeS + stripH + 0.05;

  int n_block = side ? nB : 0;
  for (int j = 0; j < n_block; j++) {
    strip[j].w = 0.2 + larger(fig_widest(f, strip[j].labels, strip[j].n, SMALL, 1), fig_width(f, strip[j].title, HEADS, 2) - 0.2) + 0.15;
    strip[j].h = lh * (1 + strip[j].n) + 0.1;
  }
  // Legends at the bottom: in rows across the figure.
  int    *row = (int *) mi_alloc((size_t) nB + 1, sizeof(int)), n_row = 0;
  double *tall = pl_doubles((size_t) nB + 1), legh = 0;
  if (side == 2 && n_block) {
    double avail = f->w - left - 0.1, used = 0;
    for (int j = 0; j < n_block; j++) {
      if (used > 0 && used + strip[j].w > avail) { n_row++; used = 0; }
      if (used == 0) tall[n_row] = 0;
      row[j]      = n_row;
      tall[n_row] = larger(tall[n_row], strip[j].h);
      used       += strip[j].w;
    }
    n_row++;
    for (int j = 0; j < n_row; j++) legh += tall[j];
    legh += 0.1;
  }
  double bottom = namew + grph + legh + 0.15 + NOTE_H(cap);

  // (At least 15% of the figure: a small one has its margins shrunk.)
  double pinH = larger(f->h - top - bottom, 0.15 * f->h), rsize = smaller(SMALL, 0.9 * pinH / R / line), rlw = larger(fig_widest(f, z.rows, R, rsize, 1), 0) + 0.15;

  // The key and the legends at the right: in columns, from the top of the bars down.
  int     n_right = (key ? 1 : 0) + (side == 1 ? n_block : 0), *in = (int *) mi_alloc((size_t) n_right + 1, sizeof(int)), n_col = 0;
  double *wide = pl_doubles((size_t) n_right + 2), *high = pl_doubles((size_t) n_right + 1), key_h = smaller(1.6, larger(0.6, 0.5 * pinH)), y_top = pinH + bottom + treeS + stripH, right = rlw + 0.1;
  static const char *const ZERO[] = { "0" };
  if (n_right) {
    double avail = y_top - 0.1, used = 0;
    wide[0] = 0;
    for (int j = 0; j < n_right; j++) {
      const strip_t *b = key ? j ? &strip[j - 1] : NULL : &strip[j];
      double w = b ? b->w : larger(0.23 + larger(fig_widest(f, s.labels, s.n, SMALL, 1), fig_widest(f, ZERO, 1, SMALL, 1)) + 0.2, fig_width(f, s.title, HEADS, 2) + 0.1);
      high[j]  = b ? b->h : lh + 0.05 + key_h + (s.zero ? 0.3 : 0) + 0.15;
      if (used > 0 && used + high[j] > avail) { wide[++n_col] = 0; used = 0; }
      in[j]       = n_col;
      wide[n_col] = larger(wide[n_col], w);
      used       += high[j];
    }
    n_col++;
    for (int j = 0; j < n_col; j++) right += wide[j];
  }

  // The samples' names, as large as the columns' width allows, or none; and the groups' and
  // the caption again, clear of what is at the right.
  double pw = larger(f->w - left - right, 0.2), nsize = smaller(SMALL, 0.9 * pw / W / line);
  names_on  = names_on && nsize >= 0.35;
  bottom   -= namew + grph + NOTE_H(cap);
  namew     = names_on ? larger(fig_widest(f, cols, m, nsize, 1), 0) + 0.1 : 0.05;
  FIT_GROUPS(pw);
  cap       = fig_wrap(f, note, pw + rlw - 0.05, tc.size, tc.font);
  bottom   += namew + grph + NOTE_H(cap);

  double mai[4] = { bottom, left, top, right }, xlim[2] = { 0.5, W + 0.5 }, ylim[2] = { 0.5, R + 0.5 }, r[4];
  fig_squash(mai, f->w, f->h);
  memcpy(f->mai, mai, sizeof(mai));
  f->pad[0] = f->pad[1] = 0;
  fig_window(f, xlim, ylim, NAN);
  fig_region(f, r);
  double px0 = r[0], px1 = r[1], py0 = r[2], py1 = r[3];

  // The cells, and their values.
  int  nx = (int) W, *c = fig_cells(z.x, (size_t) R * (size_t) m, s.lo, s.hi, s.k, 0), *grid = (int *) mi_alloc((size_t) nx * (size_t) R + 1, sizeof(int));
  for (int i = 0; i < nx * R; i++) grid[i] = -1;
  for (int j = 0; j < m; j++) for (int i = 0; i < R; i++) grid[(int) xs[j] - 1 + (R - 1 - i) * nx] = c[i + j * R];
  fig_mark_add(f, fig_image_node("cells", FIG_DATA, 1, fig_edges(0.5, nx), nx, fig_edges(0.5, R), R, grid, s.col, s.k, NULL, 1));
  if (cells && cells->type == MI_T_STRING && (int) cells->n == R * m) {
    double w1 = larger(fig_widest(f, cells->v.s, R * m, 1, 1), 1e-9), v = smaller(smaller(SMALL, 0.9 * (px1 - px0) / W / w1), 0.8 * (py1 - py0) / R / line);
    if (v < 0.4) mi_warning("The cells are too small to print their values: enlarge the plot, or draw fewer cells.");
    else {
      double      *tx = pl_doubles(2 * (size_t) (R * m)), *ty = tx + R * m;
      const char **ink = pl_words(R * m);
      for (int j = 0; j < m; j++) for (int i = 0; i < R; i++) {
        int q = i + j * R;
        tx[q]  = xs[j];
        ty[q]  = R - i;
        ink[q] = fig_dark(c[q] >= 0 ? s.col[c[q]] : d.bg ? d.bg : "#FFFFFF") ? "#FFFFFF" : "#000000";
      }
      fig_mark(f, "text", "values", FIG_DATA, 0, "x", fig_vec(tx, R * m), "y", fig_vec(ty, R * m), "label", mi_strings(cells->v.s, R * m), "size", mi_dbl(v), "font", mi_int(1), "color", fig_strs(ink, R * m),
               "h", mi_dbl(0.5), "v", mi_dbl(MI_NA_REAL), "angle", mi_dbl(0), NULL);
    }
  }

  // Names: features at the right, samples and groups beneath.
  double *in_y = pl_doubles((size_t) R), *in_x = pl_doubles((size_t) m), at_x = px1 + 0.05, at_y = py0 - 0.05;
  for (int i = 0; i < R; i++) in_y[i] = fig_y(f, R - i);
  for (int j = 0; j < m; j++) in_x[j] = fig_x(f, xs[j]);
  words(f, "features", FIG_INCHES, &at_x, 1, in_y, R, z.rows, R, rsize, 1, d.fg, 0, 0.5, 0);
  if (names_on) words(f, "x-axis", FIG_INCHES, in_x, m, &at_y, 1, cols, m, nsize, 1, d.fg, 1, 0.5, 90);
  if (n_run) {
    double *mid = pl_doubles((size_t) n_run);
    for (int g = 0, j = 0; g < n_run; g++) { j += (int) size[g]; mid[g] = xs[j - 1] - (size[g] - 1) / 2; }
    fig_labels_under(f, "groups", mid, &gfit, n_run, namew + 0.1, 2, d.fg);
  }

  // The bars and the trees.
  double *e0 = pl_doubles(2 * (size_t) m), *e1 = e0 + m;
  for (int j = 0; j < m; j++) { e0[j] = fig_x(f, xs[j] - 0.5); e1[j] = fig_x(f, xs[j] + 0.5); }
  for (int j = 0; j < nS; j++) {
    double yb = py1 + 0.05 + (nS - 1 - j) * (STRIP + SGAP), ym = yb + STRIP / 2, xt = px0 - 0.05;
    fig_mark(f, "rect", "annotations", FIG_INCHES, 0, "x", fig_vec(e0, m), "y", mi_dbl(yb), "x1", fig_vec(e1, m), "y1", mi_dbl(yb + STRIP), "fill", fig_strs(strip[j].cells, m), "width", mi_dbl(1), NULL);
    words(f, "annotations", FIG_INCHES, &xt, 1, &ym, 1, &strip[j].title, 1, SMALL, 1, d.fg, 1, 0.5, 0);
  }
  if (has_f) {
    double *b0 = pl_doubles(2 * (size_t) R), *b1 = b0 + R;
    for (int i = 0; i < R; i++) { b0[i] = fig_y(f, R - i - 0.5); b1[i] = fig_y(f, R - i + 0.5); }
    fig_mark(f, "rect", "annotations", FIG_INCHES, 0, "x", mi_dbl(px0 - SGAP - STRIP), "y", fig_vec(b0, R), "x1", mi_dbl(px0 - SGAP), "y1", fig_vec(b1, R), "fill", fig_strs(strip[nS].cells, R), "width", mi_dbl(1), NULL);
  }
  if (has_s) {
    for (int j = 0; j < ts.m; j++) ts.leaf[j] = xs[(int) ts.leaf[j] - 1];
    fig_tree(f, "dendrogram", ts.merge, ts.height, ts.m, ts.leaf, py1 + 0.05 + stripH, treeS - 0.1, 0);
  }
  if (has_t) {
    for (int j = 0; j < tf.m; j++) tf.leaf[j] = R + 1 - tf.leaf[j];
    fig_tree(f, "dendrogram", tf.merge, tf.height, tf.m, tf.leaf, px0 - fsw - 0.05, -(treeF - 0.1), 1);
  }

  // The title, the key and the legends.
  f->title = main;
  fig_draw_heads(f, main, sub, a.main, a.sub, py1 + 0.05 + stripH + treeS + 0.1);
  fig_draw_caption(f, cap, py0 - namew - grph - legh - 0.05);
  double *used = pl_doubles((size_t) n_col + 1);
  for (int j = 0; j < n_col; j++) used[j] = 0;
  for (int j = 0; j < n_right; j++) {
    const strip_t *b = key ? j ? &strip[j - 1] : NULL : &strip[j];
    double x0 = px1 + rlw;
    for (int i = 0; i < in[j]; i++) x0 += wide[i];
    if (b) draw_block(f, b, x0, y_top - used[in[j]], lh); else draw_scale(f, &s, x0, y_top - used[in[j]], key_h, lh);
    used[in[j]] += high[j];
  }
  double y = py0 - namew - grph - 0.1, xb = px0;
  for (int j = 0; side == 2 && j < n_block; j++) {
    if (j && row[j] != row[j - 1]) { y -= tall[row[j - 1]]; xb = px0; }
    draw_block(f, &strip[j], xb, y, lh);
    xb += strip[j].w;
  }
  double   cell[4] = { 0, 0, d.width, d.height };
  mi_node *panel   = fig_panel(f, "", cell);
  return fig_figure(&d, main, &panel, 1, NULL);
  #undef FIT_GROUPS
  #undef NOTE_H
}


const pl_plot_t PLOTS_TABLE[] = {
  { "composition", "composition", NULL, draw_composition },
  { "abundance",   "abundance",   NULL, draw_abundance },
  { NULL, NULL, NULL, NULL }
};
