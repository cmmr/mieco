// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Networks (figure.h, plot.h): assoc_network(), two of them side by side
// (assoc_network_compare()), and the pairs that differ (assoc_network_diff()). Ported from
// mieco's own R code, whose functions are named here. The curved edges are
// X-splines, from their authors' paper (Blanc & Schlick 1995, SIGGRAPH '95, 377-386).

#include "plot.h"
#include "ord.h"

static double larger  (double a, double b) { return a > b ? a : b; }
static double smaller (double a, double b) { return a < b ? a : b; }
static const char *plain_number (double v) { return fig_format(&v, 1)[0]; }


//======================================================
// An X-spline through three points, open: it begins and
// ends at the first and last, and is drawn towards the
// middle one (shapes 0, 1, 0); n points of it.
//======================================================
static double blend (double u, double p) { return u * u * u * (10 - p + (2 * p - 15) * u + (6 - p) * u * u); }

void pl_curve_between (const double *px, const double *py, int n, double *x, double *y) {
  static const double S[3] = { 0, 1, 0 };
  for (int k = 0; k < n; k++) {
    double at = 2.0 * k / (n - 1);
    int    j  = at >= 1 && k < n ? 1 : 0;
    double t  = at - j, s1 = S[j], s2 = S[j + 1], A[4], sum = 0, sx = 0, sy = 0;
    int    P[4] = { j ? 0 : 0, j, j + 1, 2 };
    A[0] = t < s1 ? blend((t - s1) / (-1 - s1), 2 * (1 + s1) * (1 + s1)) : 0;
    A[1] = blend((t - 1 - s2) / (-1 - s2), 2 * (1 + s2) * (1 + s2));
    A[2] = blend((t + s1) / (1 + s1), 2 * (1 + s1) * (1 + s1));
    A[3] = t > 1 - s2 ? blend((t - 1 + s2) / (1 + s2), 2 * (1 + s2) * (1 + s2)) : 0;
    for (int i = 0; i < 4; i++) { sum += A[i]; sx += A[i] * px[P[i]]; sy += A[i] * py[P[i]]; }
    x[k] = sx / sum;
    y[k] = sy / sum;
  }
}


//======================================================
// Where the nodes are (network_plot_layout()): on a circle,
// the largest clusters first, in each the nodes with the
// most edges first, then those without any; or the user's.
//======================================================
typedef struct {
  int          n, lost;              // Nodes drawn; those left out for having no edges.
  int         *node;                 // Each one's place among all the features.
  double      *x, *y;
  const char **name;
} spots_t;

static void place_nodes (const mi_node *args, const char *const *feature, int N, const int *cluster, const double *degree, const char *linked, spots_t *s) {
  int            all = pl_flag_arg(args, "isolated", 0), any = 0;
  const mi_node *layout = pl_given(args, "layout");
  memset(s, 0, sizeof(*s));
  for (int i = 0; i < N; i++) any |= linked[i];
  s->node = (int *) mi_alloc((size_t) N + 1, sizeof(int));
  s->x    = pl_doubles(2 * (size_t) N);
  s->y    = s->x + N;
  s->name = pl_words(N);
  #define KEPT(i) (all || !any || linked[i])
  for (int i = 0; i < N; i++) s->lost += !KEPT(i);
  if (layout) {
    pl_matrix_t m;
    int         ok = pl_matrix(layout, &m) && m.p == 2 && m.rows;
    for (int i = 0; ok && i < N; i++) if (KEPT(i)) {
      int r = pl_find(m.rows, m.n, feature[i]);
      if (r < 0) { ok = 0; break; }
      s->node[s->n] = i;
      s->name[s->n] = feature[i];
      s->x[s->n]    = m.x[r];
      s->y[s->n++]  = m.x[r + m.n];
    }
    if (!ok) mi_input_error("layout", NULL, "`layout` must be a numeric matrix with two columns and the features' names as row names.");
    return;
  }
  int     most = 0, *size, *o = (int *) mi_alloc((size_t) N + 1, sizeof(int));
  double *key = pl_doubles((size_t) N);
  for (int i = 0; i < N; i++) if (cluster && cluster[i] > most) most = cluster[i];
  size = (int *) mi_alloc((size_t) most + 2, sizeof(int));
  memset(size, 0, ((size_t) most + 2) * sizeof(int));
  #define CLUSTER(i) (cluster && cluster[i] > 0 ? cluster[i] : 0)
  for (int i = 0; i < N; i++) { o[i] = i; if (linked[i]) size[CLUSTER(i)]++; }
  for (int pass = 0; pass < 4; pass++) {   // (The least of the keys first.)
    for (int j = 0; j < N; j++) { int i = o[j]; key[j] = pass == 0 ? -(degree ? degree[i] : 0) : pass == 1 ? (linked[i] ? CLUSTER(i) : most + 1) : pass == 2 ? -(linked[i] ? size[CLUSTER(i)] : 0) : !linked[i]; }
    int *b = pl_order(key, N), *next = (int *) mi_alloc((size_t) N + 1, sizeof(int));
    for (int j = 0; j < N; j++) next[j] = o[b[j]];
    o = next;
  }
  for (int j = 0; j < N; j++) if (KEPT(o[j])) s->node[s->n++] = o[j];
  for (int j = 0; j < s->n; j++) {
    double a = M_PI / 2 - 2 * M_PI * j / s->n;
    s->x[j]    = cos(a);
    s->y[j]    = sin(a);
    s->name[j] = feature[s->node[j]];
  }
  #undef KEPT
  #undef CLUSTER
}

static const char *lost_note (const spots_t *s) { return s->lost > 0 ? mi_text("%d %s without edges not shown", s->lost, s->lost == 1 ? "feature" : "features") : NULL; }

static char *linked_of (const char *const *feature, int N, const char *const *const *end, const int *n, int k) {
  char *in = (char *) mi_alloc((size_t) N + 1, 1);
  memset(in, 0, (size_t) N + 1);
  for (int e = 0; e < k; e++) { int *at; (void) mi_match_names(end[e], n[e], feature, N, &at); for (int i = 0; i < n[e]; i++) if (at[i] >= 0) in[at[i]] = 1; }
  return in;
}


//======================================================
// The nodes and edges (network_plot_draw()).
//======================================================
typedef struct {
  const char *const *feature;                      // All N of them, and what is known of each:
  int                N;
  const int         *cluster, *hub;                // NULL: none.
  const double      *size;                         // Or NULL.
  const char *const *from, *const *to;             // The edges.
  const char       **color;
  const double      *width;
  int                E;
} net_t;

typedef struct { const spots_t *s; const double *cex; const int *font; } names_t;
static void paint_names (fig_t *f, const void *ctx) {   // Just outside each node, away from the middle of all.
  const names_t *t = (const names_t *) ctx;
  const spots_t *s = t->s;
  int            n = s->n;
  double         mx = 0, my = 0, *v = pl_doubles(4 * (size_t) n), cap = f->d->cap * f->cex * 0.75;
  for (int i = 0; i < n; i++) { mx += s->x[i] / n; my += s->y[i] / n; }
  for (int i = 0; i < n; i++) {
    double a = atan2(s->y[i] - my, s->x[i] - mx), off = cap * (0.6 + t->cex[i] / 2.5);
    v[i]         = fig_x(f, s->x[i]) + off * cos(a);
    v[n + i]     = fig_y(f, s->y[i]) + off * sin(a);
    v[2 * n + i] = (1 - cos(a)) / 2;
    v[3 * n + i] = (1 - sin(a)) / 2;
  }
  fig_mark(f, "text", "labels", FIG_INCHES, 0, "x", fig_vec(v, n), "y", fig_vec(v + n, n), "label", mi_strings(s->name, n), "size", mi_dbl(0.75), "font", fig_ints(t->font, n), "color", mi_string(f->d->fg),
           "h", fig_dbls(v + 2 * n, n), "v", fig_dbls(v + 3 * n, n), "angle", mi_dbl(0), NULL);
}

static void net_chart (const pl_ctx_t *k, fig_chart_t *c, const net_t *g, const spots_t *s) {
  static const double UNIT[2] = { -1.15, 1.15 };
  int     curved = pl_flag(mi_node_get(k->args, "curved")) == 1, labels = !mi_node_get(k->args, "labels") || pl_flag(mi_node_get(k->args, "labels")) == 1, n = s->n, m = 0, *a, *b;
  double *key = pl_doubles((size_t) g->E), *v = pl_doubles(5 * (size_t) g->E + 1);
  fig_limits_none(c->xlim);
  fig_limits_none(c->ylim);
  fig_limits(c->xlim, s->x, n); fig_limits(c->xlim, UNIT, 2);
  fig_limits(c->ylim, s->y, n); fig_limits(c->ylim, UNIT, 2);
  c->asp            = 1;
  c->no_axes        = 1;
  c->text[FIG_XLAB] = c->text[FIG_YLAB] = "";

  // The edges, the thinnest first.
  (void) mi_match_names(g->from, g->E, s->name, n, &a);
  (void) mi_match_names(g->to,   g->E, s->name, n, &b);
  for (int e = 0; e < g->E; e++) key[e] = a[e] >= 0 && b[e] >= 0 ? g->width[e] : NAN;
  int         *o = pl_order(key, g->E);
  const char **ink = pl_words(g->E);
  #define V(j) (v + (j) * (size_t) g->E)
  for (; m < g->E && !mi_isnan(key[o[m]]); m++) {
    int e = o[m];
    V(0)[m] = s->x[a[e]]; V(1)[m] = s->y[a[e]]; V(2)[m] = s->x[b[e]]; V(3)[m] = s->y[b[e]]; V(4)[m] = g->width[e];
    ink[m]  = g->color[e];
    if (!curved) continue;
    double px[3] = { V(0)[m], (V(0)[m] + V(2)[m]) / 4, V(2)[m] }, py[3] = { V(1)[m], (V(1)[m] + V(3)[m]) / 4, V(3)[m] }, cx[41], cy[41];
    pl_curve_between(px, py, 41, cx, cy);
    fig_line_of(c, "edges", cx, cy, 41, ink[m], g->width[e], NULL);
  }
  if (m && !curved) fig_add(c, 0, "segments", "edges", 1, "x", fig_vec(V(0), m), "y", fig_vec(V(1), m), "x1", fig_vec(V(2), m), "y1", fig_vec(V(3), m), "color", fig_strs(ink, m), "width", fig_dbls(V(4), m), NULL);
  #undef V
  if (!n) return;

  int          most = 0, *font = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  double      *cex = pl_doubles(2 * (size_t) n), *lwd = cex + n, top = -INFINITY;
  const char **fill = pl_words(n), **edge = pl_words(n);
  for (int j = 0; j < n; j++) { int i = s->node[j]; if (g->cluster && g->cluster[i] > most) most = g->cluster[i]; if (g->size && !mi_isnan(g->size[i])) top = larger(top, g->size[i]); }
  const char **pal = fig_palette(most > 0 ? most : 1);
  for (int j = 0; j < n; j++) {
    int i = s->node[j], hub = g->hub && g->hub[i] == 1;
    fill[j] = g->cluster && g->cluster[i] > 0 ? pal[g->cluster[i] - 1] : fig_color("grey80");
    edge[j] = hub ? "#000000" : fig_color("grey40");
    font[j] = hub ? 2 : 1;
    lwd[j]  = hub ? 2.5 : 1;
    cex[j]  = !g->size ? 1.6 : !mi_isfinite(top) || top <= 0 ? 1.2 : 1 + 1.6 * g->size[i] / top;
  }
  fig_add(c, 0, "points", "nodes", 1, "x", fig_vec(s->x, n), "y", fig_vec(s->y, n), "shape", mi_int(21), "size", fig_dbls(cex, n), "color", fig_strs(edge, n), "fill", fig_strs(fill, n), "width", fig_dbls(lwd, n), NULL);
  if (!labels) return;
  names_t *t = (names_t *) mi_alloc(1, sizeof(names_t)), w = { s, cex, font };
  *t = w;
  fig_paint(c, 0, paint_names, t);
}

static const char *const *signs (void) {   // Of a legend: positive, negative.
  const char **s = pl_words(2);
  s[0] = pl_sign_color(1);
  s[1] = pl_sign_color(-1);
  return s;
}
static void sign_legend (fig_chart_t *c, int side, const char *const *labels, double width) {
  static const char *const SOLID[] = { "solid", "solid" };
  pl_legend(c, side, labels, 2, signs(), NULL);
  c->legend.dash  = SOLID;
  c->legend.shape = NULL;
  c->legend.width = width;
}
static const char *const POSITIVE[] = { "positive", "negative" };

static void read_edges (const mi_node *e, net_t *g) {
  int     E = pl_height(e);
  double *r = pl_numbers(e, "association", NULL, E), *s = pl_numbers(e, "sign", NULL, E), *w = pl_doubles((size_t) E);
  g->E     = E;
  g->from  = pl_strings(e, "from", NULL, E);
  g->to    = pl_strings(e, "to", NULL, E);
  g->color = pl_words(E);
  g->width = w;
  for (int i = 0; i < E; i++) { w[i] = 0.5 + 3 * fabs(r[i]); g->color[i] = pl_sign_color(s[i]); }
}

static int *codes (const double *v, int n) {
  int *o = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  for (int i = 0; i < n; i++) o[i] = v[i] >= 1 && v[i] < 1e6 ? (int) v[i] : 0;
  return o;
}

static void make_network (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  const mi_node *nodes = pl_need(mi_node_get(x, "nodes"), "nodes", 0), *edges = pl_need(mi_node_get(x, "edges"), "edges", 0), *by = pl_attr(x, "hubs");
  net_t          g;
  int            side = pl_legend_arg(mi_node_get(k->args, "legend"));
  memset(&g, 0, sizeof(g));
  g.N       = pl_height(nodes);
  g.feature = pl_strings(nodes, "feature", NULL, g.N);
  g.cluster = codes(pl_numbers(nodes, "cluster", NULL, g.N), g.N);
  g.hub     = pl_flags(nodes, "hub", NULL, g.N);
  g.size    = pl_numbers(nodes, by && by->type == MI_T_STRING && by->n && by->v.s[0] ? by->v.s[0] : "degree", NULL, g.N);
  read_edges(edges, &g);
  const char *const *ends[2] = { g.from, g.to };
  int         m[2] = { g.E, g.E };
  spots_t    *s = (spots_t *) mi_alloc(1, sizeof(spots_t));
  place_nodes(k->args, g.feature, g.N, g.cluster, pl_numbers(nodes, "degree", NULL, g.N), linked_of(g.feature, g.N, ends, m, 2), s);
  net_chart(k, c, &g, s);
  const char *notes[2] = { mi_text("|r| >= %s", plain_number(pl_number(x, "threshold"))), lost_note(s) };
  c->text[FIG_MAIN]    = pl_title(x, "Association Network");
  c->text[FIG_SUB]     = pl_plural(g.E, "edge");
  c->text[FIG_CAPTION] = fig_notes(notes, 2);
  if (g.E) sign_legend(c, side, POSITIVE, 2.5);
}

static void make_diff (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  static const char *const LABELS[] = { "larger in x", "larger in y" };
  int          n = pl_height(x), side = pl_legend_arg(mi_node_get(k->args, "legend")), *yes = pl_flags(x, "reject", NULL, n), *row = (int *) mi_alloc((size_t) n + 1, sizeof(int)), E = 0;
  const char **a = pl_strings(x, "feature1", NULL, n), **b = pl_strings(x, "feature2", NULL, n), **both = pl_words(2 * n), **u;
  for (int i = 0; i < n; i++) { both[i] = a[i]; both[n + i] = b[i]; if (yes[i] == 1) row[E++] = i; }
  net_t        g;
  memset(&g, 0, sizeof(g));
  g.N       = pl_unique(both, 2 * n, &u);
  g.feature = u;
  g.E       = E;
  g.from    = pl_strings(x, "feature1", row, E);
  g.to      = pl_strings(x, "feature2", row, E);
  g.color   = pl_words(E);
  double *rx = pl_numbers(x, "association_x", row, E), *ry = pl_numbers(x, "association_y", row, E), *z = pl_numbers(x, "z", row, E), *w = pl_doubles((size_t) E);
  for (int i = 0; i < E; i++) { g.color[i] = pl_sign_color(rx[i] > ry[i] ? 1 : -1); w[i] = 0.5 + 0.5 * smaller(fabs(z[i]), 8); }
  g.width = w;
  const char *const *ends[2] = { g.from, g.to };
  int         m[2] = { E, E };
  spots_t    *s = (spots_t *) mi_alloc(1, sizeof(spots_t));
  place_nodes(k->args, g.feature, g.N, NULL, NULL, linked_of(g.feature, g.N, ends, m, 2), s);
  net_chart(k, c, &g, s);
  const char *notes[2] = { mi_text("pairs with %s-adjusted p <= %s", pl_text(x, "p_adjust") ? pl_text(x, "p_adjust") : "", plain_number(pl_number(x, "alpha"))), lost_note(s) };
  c->text[FIG_MAIN]    = pl_title(x, "Differential Associations");
  c->text[FIG_SUB]     = pl_plural(E, "pair");
  c->text[FIG_CAPTION] = fig_notes(notes, 2);
  if (E) sign_legend(c, side, LABELS, 2.5);
}

static mi_node *draw_compare (const mi_node *x, const char *type, const mi_node *args, const mi_node *device) {   // The two side by side, each node in one place.
  static const double      OMA[4]  = { 0, 0, 2.5, 0 };
  static const char *const SOLID[] = { "solid", "solid" }, *const SIDE[2] = { "x", "y" };
  fig_dev_t   d;
  fig_args_t  a;
  pl_ctx_t    k;
  fig_chart_t c[2];
  net_t       g[2];
  spots_t     s;
  fig_grid_t  page;
  fig_legend_t l;
  (void) type;
  fig_device(device, &d);
  fig_args_read(args, &d, &a);
  memset(&k, 0, sizeof(k));
  k.args = args;
  k.a    = &a;
  k.d    = &d;
  int            side = pl_legend_arg(mi_node_get(args, "legend"));
  const mi_node *cl = pl_need(mi_node_get(x, "clusters"), "clusters", 0), *nodes = pl_need(mi_node_get(x, "nodes"), "nodes", 0), *grp = pl_attr(x, "groups");
  int           *row, *at, D = pl_rows(nodes, "centrality", "degree", &row), N = pl_height(cl);
  const char   **feature = pl_strings(cl, "feature", NULL, N), **own = pl_strings(nodes, "feature", row, D);
  const char *const *ends[4];
  int            m[4];
  (void) mi_match_names(feature, N, own, D, &at);
  for (int j = 0; j < 2; j++) {
    double *all = pl_numbers(nodes, SIDE[j], row, D), *deg = pl_doubles((size_t) N);
    memset(&g[j], 0, sizeof(g[j]));
    for (int i = 0; i < N; i++) deg[i] = at[i] >= 0 ? all[at[i]] : NAN;
    g[j].N       = N;
    g[j].feature = feature;
    g[j].cluster = codes(pl_numbers(cl, j ? "cluster_y" : "cluster_x", NULL, N), N);
    g[j].hub     = pl_flags(cl, j ? "hub_y" : "hub_x", NULL, N);
    g[j].size    = deg;
    read_edges(pl_need(mi_node_get(x, j ? "edges_y" : "edges_x"), "edges", 0), &g[j]);
    ends[2 * j] = g[j].from; ends[2 * j + 1] = g[j].to; m[2 * j] = m[2 * j + 1] = g[j].E;
  }
  place_nodes(args, feature, N, g[0].cluster, g[0].size, linked_of(feature, N, ends, m, 4), &s);
  const char *title = a.has[FIG_MAIN] ? a.text[FIG_MAIN] : pl_title(x, "Comparison of Association Networks"), **who = grp && grp->n >= 2 ? mi_labels(grp) : NULL;
  a.has[FIG_MAIN] = 0;
  for (int j = 0; j < 2; j++) {
    fig_chart_new(&c[j]);
    net_chart(&k, &c[j], &g[j], &s);
    c[j].text[FIG_MAIN]    = who ? who[j] : SIDE[j];
    c[j].text[FIG_SUB]     = pl_plural(g[j].E, "edge");
    c[j].text[FIG_CAPTION] = j ? NULL : lost_note(&s) ? pl_capital(lost_note(&s)) : NULL;
  }
  fig_open(&d, 1);
  fig_grid(&page, &d, 1, 2, OMA, NULL);
  int has = pl_page_legend(&page, side, POSITIVE, 2, signs(), NULL, SOLID, &l);
  l.width = 2.5;
  mi_node *panel[2];
  double   left = 0;
  a.col = NULL;
  for (int j = 0; j < 2; j++) {
    fig_t  f;
    double cell[4];
    fig_grid_cell(&page, j, &f, cell);
    fig_chart_draw(&f, &c[j], &a);
    if (!j) { left = f.mai[1] / (d.width - page.omi[1] - page.omi[3]); memcpy(page.d.mai, f.mai, sizeof(f.mai)); }   // (Both have the same margins.)
    panel[j] = fig_panel(&f, c[j].text[FIG_MAIN], cell);
  }
  fig_type_t t = { 1.2, 2, d.fg };
  if (a.ann) fig_grid_text(&page, 3, 0.5, left, 0, title, t);
  if (has) pl_outer_legend(&page, &l);
  return fig_figure(&page.d, title, panel, 2, &page.page);
}


const pl_plot_t PLOTS_NET[] = {
  { "network",         "network", make_network, NULL },
  { "network_diff",    "network", make_diff,    NULL },
  { "network_compare", "network", NULL,         draw_compare },
  { NULL, NULL, NULL, NULL }
};
