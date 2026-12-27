// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Trees (figure.h, plot.h): plot_tree()'s layouts of a rooted tree, with values on its
// nodes, and LEfSe's overlays (the reported clades in their class's colour, the sizes of
// the points, shaded and labelled clades). Ported from mieco's own R code, tree_draw()
// and the functions that it called (R/plot_tree.r); plot_tree.c walks the tree.
//
// A lefse() result has its tree in its attributes. Any other is handed over by R's
// plot_tree() as an object that only the drawing knows, "tree": a list of
//   tree      (class phylo), values (by node: numbers or a factor; NULL: none), lefse (a
//             lefse() result whose features are nodes of it, or NULL), name (of each
//             node, for the clades' labels, or NULL), title, sub, caption and key
//
// The layouts are the textbook constructions, from first principles: the circular ones
// map the rectangular ones onto a circle; the unrooted one is the equal-angle algorithm
// (each clade a share of the circle in proportion to its tips; Felsenstein 2004). ape,
// ggtree, phytools, philr and metacoder were not read. The overlay's geometry (each rank a
// ring, the radii of the shaded wedges and their label bands, the abbreviated labels and
// their codes, the sizes of the points) is ported from LEfSe 1.1.2's
// lefse_plot_cladogram.py, under this license:
//
//   Copyright (c) 2012, Nicola Segata and Curtis Huttenhower
//
//   Permission is hereby granted, free of charge, to any person obtaining a
//   copy of this software and associated documentation files (the
//   "Software"), to deal in the Software without restriction, including
//   without limitation the rights to use, copy, modify, merge, publish,
//   distribute, sublicense, and/or sell copies of the Software, and to
//   permit persons to whom the Software is furnished to do so, subject to
//   the following conditions:
//
//   The above copyright notice and this permission notice shall be included
//   in all copies or substantial portions of the Software.
//
//   THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS
//   OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
//   MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT.
//   IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY
//   CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT,
//   TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE
//   SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.

#include "plot.h"
#include "plot_tree.h"
#include "ord.h"
#include "call.h"

#define PI M_PI
static int    is      (const char *a, const char *b) { return a && b && strcmp(a, b) == 0; }
static double larger  (double a, double b) { return a > b ? a : b; }
static double smaller (double a, double b) { return a < b ? a : b; }
static int   *ints    (int n) { return (int *) mi_alloc((size_t) (n > 0 ? n : 0) + 1, sizeof(int)); }
static const char *word_of (const mi_node *x) { return x && x->type == MI_T_STRING && x->n ? x->v.s[0] : NULL; }

enum { PHYLOGRAM, CLADOGRAM, SLANTED, DENDROGRAM, CIRCULAR, RADIAL, UNROOTED };
static const char *const TYPES[] = { "phylogram", "cladogram", "slanted", "dendrogram", "circular", "radial", "unrooted" };
#define IS_RECT(t) ((t) <= SLANTED)
#define IS_RING(t) ((t) == CIRCULAR || (t) == RADIAL)


//======================================================
// The tree, and what is known of its nodes.
//======================================================
typedef struct {
  int           N, tips, E, type, root;
  const int    *edge;                    // E x 2: parent, child; from 1.
  const char  **label;                   // By node; "" for none.
  tree_layout_t w;
  double       *x, *len, xmax, root_len;
  int           no_len;                  // No branch lengths, and drawn as if there were.
  // Values: numbers, or codes of `levels` (-1: none).
  const double *v;
  const int    *code;
  int           n_levels;
  const char *const *levels;
  const double *size, *score;            // LEfSe's.
  const char  **name;                    // For the clades' labels; NULL: the end of `label`.
  const char   *title, *sub, *caption, *key;
  mi_node      *value;                   // The values as they are returned.
  // How they are drawn.
  const char  **fill;                    // NULL: no value.
  char         *show;
  double       *cex, *lwd, *X, *Y, *theta, *r, ext;
  const char *const *pal;                // Of the levels, or of the key: k of them, from -m to m.
  int           k;
  double        m;
  // The user's.
  double        labels, node_labels;
  int           legend, automatic, n_depths, *depths;
} phylo_t;

static MI_NORET void bad_tree (void) { mi_input_error("tree", NULL, "`tree` is not a valid rooted tree."); }

static void read_tree_node (const mi_node *t, phylo_t *p) {
  const mi_node *edge = t ? mi_node_get(t, "edge") : NULL, *tip = t ? mi_node_get(t, "tip.label") : NULL, *node = t ? mi_node_get(t, "node.label") : NULL;
  const mi_node *len = t ? mi_node_get(t, "edge.length") : NULL, *stem = t ? mi_node_get(t, "root.edge") : NULL, *dim = edge ? mi_node_attr(edge, "dim") : NULL;
  double         inner = 0;
  if (!edge || !tip || !mi_is_numeric(edge) || !dim || dim->n != 2 || mi_int_of(dim, 1) != 2 || !mi_one_number(mi_node_get(t, "Nnode"), &inner) || !(inner >= 1 && inner < INT_MAX / 2)) bad_tree();
  p->E    = mi_int_of(dim, 0);
  p->tips = (int) tip->n;
  p->N    = p->tips + (int) inner;
  if (p->tips < 1 || p->E != p->N - 1) bad_tree();
  int  *e = ints(2 * p->E);
  char *child = (char *) mi_alloc((size_t) p->N + 1, 1);
  memset(child, 0, (size_t) p->N + 1);
  for (int i = 0; i < 2 * p->E; i++) { e[i] = mi_int_of(edge, (size_t) i); if (e[i] < 1 || e[i] > p->N || (i < p->E && e[i] <= p->tips)) bad_tree(); }
  for (int i = 0; i < p->E; i++) { if (child[e[p->E + i]]) bad_tree(); child[e[p->E + i]] = 1; }
  p->edge = e;
  int            aligned = p->type == CLADOGRAM || p->type == RADIAL, below = 0, zero = 1;
  const double  *l = len && mi_is_numeric(len) && (int) len->n == p->E ? mi_doubles(len) : NULL;
  for (int i = 0; l && i < p->E; i++) { below |= l[i] < 0; zero &= l[i] == 0; if (!mi_isfinite(l[i])) bad_tree(); }
  p->no_len = !l || zero;
  if (!aligned && !p->no_len && below) mi_input_error("tree", NULL, "`tree` has negative branch lengths, which this type cannot draw: use type = 'cladogram' or 'radial'.");

  tree_layout_t *w = &p->w;
  int            N = p->N;
  w->pre = ints(N); w->parent = ints(N); w->erow = ints(N); w->depth = ints(N); w->height = ints(N); w->first = ints(N); w->last = ints(N);
  w->y = pl_doubles((size_t) N); w->lo = pl_doubles((size_t) N); w->hi = pl_doubles((size_t) N); w->x = pl_doubles((size_t) N);
  double r = NAN;
  if (stem) (void) mi_one_number(stem, &r);
  tree_layout(p->edge, p->E, l, N, mi_isfinite(r) ? r : 0, w);
  p->root = w->pre[0] - 1;
  p->x    = pl_doubles(2 * (size_t) N);
  p->len  = p->x + N;
  for (int i = 0; i < N; i++) { p->x[i] = aligned || p->no_len ? w->height[p->root] - w->height[i] : w->x[i]; p->len[i] = 0; p->xmax = larger(p->xmax, p->x[i]); }
  for (int i = 0; i < p->E; i++) p->len[p->edge[p->E + i] - 1] = p->no_len ? 1 : l[i];
  if (!(p->xmax > 0)) p->xmax = 1;
  p->root_len = p->no_len ? 0 : p->x[p->root];
  if (aligned) p->no_len = 0;
  p->label = pl_words(N);
  const char **a = mi_labels(tip), **b = node && (int) node->n == N - p->tips ? mi_labels(node) : NULL;
  for (int i = 0; i < N; i++) { const char *s = i < p->tips ? a[i] : b ? b[i - p->tips] : ""; p->label[i] = s ? s : "NA"; }
}

static void levels_of (phylo_t *p, const char *const *lev, int k, int *code) {
  mi_factor_t g;
  memset(&g, 0, sizeof(g));
  p->levels   = lev;
  p->n_levels = k;
  p->code     = code;
  mi_node *v = mi_node_new(mi_result_pool(), MI_T_INTEGER, (size_t) p->N);
  for (int i = 0; i < p->N; i++) v->v.i[i] = code[i] < 0 ? MI_NA_INT : code[i] + 1;
  mi_set(v, "levels", mi_strings(lev, k));
  mi_set(v, "class", mi_string("factor"));
  p->value = v;
}

// tree_lefse_values(): the reported features' classes, and every feature's size and name.
static void read_lefse (phylo_t *p, const mi_node *x, int own) {
  int            n = pl_height(x), *at, *code = ints(p->N), *rej = pl_flags(x, "reject", NULL, n), hit = 0, yes = 0;
  const mi_node *grp = pl_need(pl_attr(x, "groups"), "groups", 0);
  const char   **feature = pl_strings(x, "feature", NULL, n), **lev = mi_labels(grp), **enriched = pl_strings(x, "enriched", NULL, n), **clade = pl_column(x, "clade") ? pl_strings(x, "clade", NULL, n) : NULL;
  double        *top = pl_numbers(x, "log_max_mean", NULL, n), *lda = pl_numbers(x, "lda_score", NULL, n), *size = pl_doubles(2 * (size_t) p->N), *score = size + p->N;
  const char    *vs = "", *what = clade ? "clades" : "features";
  (void) mi_match_names(p->label, p->N, feature, n, &at);
  if (clade) p->name = pl_words(p->N);
  for (int i = 0; i < p->N; i++) {
    int j = at[i];
    code[i] = -1;
    size[i] = score[i] = NAN;
    if (j < 0) continue;
    hit++;
    yes     += rej[j] == 1;
    size[i]  = top[j];
    score[i] = lda[j];
    if (rej[j] == 1) code[i] = pl_find(lev, (int) grp->n, enriched[j]);
    if (clade) p->name[i] = clade[j];
  }
  if (!hit) mi_input_error(NULL, NULL, "None of the lefse() result's features are tip or node labels of `tree`.");
  levels_of(p, lev, (int) grp->n, code);
  p->size  = size;
  p->score = score;
  for (size_t j = 0; j < grp->n; j++) vs = mi_text("%s%s%s", vs, j ? " vs " : "", lev[j]);
  if (!p->title) p->title = own ? "LEfSe cladogram" : mi_text("LEfSe: %s reported", what);
  vs     = mi_text("%s: %d of %d %s reported", vs, yes, hit, what);
  p->sub = p->sub ? mi_text("%s; %s", p->sub, vs) : vs;
}


//======================================================
// The user's arguments.
//======================================================
static void read_args (phylo_t *p, const mi_node *args, int own) {
  const mi_node *l = pl_given(args, "labels"), *c = pl_given(args, "clade_labels");
  p->labels      = l ? pl_count_arg(args, "labels", 0) : own || p->tips > 60 ? 0 : INFINITY;
  p->node_labels = pl_count_arg(args, "node_labels", 5);
  p->automatic   = own && !c;
  p->depths      = ints(c ? (int) c->n : 4);
  if (p->automatic) { for (int k = 0; k < 4; k++) p->depths[k] = k + 2; p->n_depths = 4; return; }
  if (!c || pl_flag(c) == 0) return;
  int ok = mi_is_numeric(c) && c->n >= 1;
  for (size_t j = 0; ok && j < c->n; j++) { double v = mi_doubles(c)[j]; ok = v >= 1 && v <= INT_MAX && v == floor(v); }
  if (!ok) mi_input_error("clade_labels", NULL, "`clade_labels` must be depths (whole numbers of at least 1), or NULL.");
  int *o = pl_order(mi_doubles(c), (int) c->n);
  for (size_t j = 0; j < c->n; j++) { int v = (int) mi_doubles(c)[o[j]]; if (!p->n_depths || p->depths[p->n_depths - 1] != v) p->depths[p->n_depths++] = v; }
}


//======================================================
// Colours, sizes and the nodes that get points
// (tree_style()).
//======================================================
static void style (phylo_t *p, const mi_node *col) {
  int N = p->N;
  p->fill = pl_words(N);
  p->show = (char *) mi_alloc((size_t) N + 1, 1);
  p->cex  = pl_doubles(2 * (size_t) N);
  p->lwd  = p->cex + N;
  for (int i = 0; i < N; i++) { p->fill[i] = NULL; p->show[i] = 0; p->cex[i] = p->code ? 1.2 : 1; p->lwd[i] = 1; }
  if (p->code) {
    int          k = p->n_levels;
    const char **pal = fig_palette(k);
    if (col) {
      const mi_node *nm = mi_node_attr(col, "names"), *use = fig_colors(col, "col");
      int            named = nm && nm->type == MI_T_STRING;
      for (int j = 0; named && j < k; j++) named = pl_find(nm->v.s, (int) nm->n, p->levels[j]) >= 0;
      if (!use || (!named && (int) col->n < k)) mi_input_error("col", NULL, "`col` must have a colour per level of `values` (%d), or be named by level.", k);
      for (int j = 0; j < k; j++) pal[j] = use->v.s[(named ? pl_find(nm->v.s, (int) nm->n, p->levels[j]) : j) % (int) use->n];
    }
    p->pal = pal;
    p->k   = k;
    for (int i = 0; i < N; i++) if (p->code[i] >= 0) { p->fill[i] = pal[p->code[i]]; p->show[i] = 1; }
  }
  else if (p->v) {
    static const char *const RAMP[] = { "bluered" };
    const char *const *of = RAMP;
    int                n_of = 1;
    if (col) {
      int name = col->type == MI_T_STRING && col->n == 1 && fig_is_gradient(col->v.s[0]);
      if (!name && col->n < 2) mi_input_error("col", NULL, "`col` must be two or more colours for numeric values, or a gradient's name (list_gradients()).");
      if (!name) (void) fig_colors(col, "col");
      if (col->type != MI_T_STRING) mi_input_error("col", NULL, "`col` must be colours.");
      of   = col->v.s;
      n_of = (int) col->n;
    }
    p->k   = 65;
    p->pal = fig_gradient(of, n_of, 65);
    if (!p->pal) mi_input_error("col", NULL, "`col` must be two or more colours for numeric values, or a gradient's name (list_gradients()).");
    for (int i = 0; i < N; i++) if (mi_isfinite(p->v[i])) p->m = larger(p->m, fabs(p->v[i]));
    if (p->m == 0) p->m = 1;
    double by = 2 * p->m / 65;
    for (int i = 0; i < N; i++) if (mi_isfinite(p->v[i])) {
      int j = (int) floor((p->v[i] + p->m) / by);
      while (j > 0 && p->v[i] < -p->m + j * by) j--;
      while (j < 64 && p->v[i] >= -p->m + (j + 1) * by) j++;
      p->fill[i] = p->pal[j < 0 ? 0 : j > 64 ? 64 : j];
      p->cex[i]  = 0.6 + 1.9 * sqrt(fabs(p->v[i]) / p->m);
      p->show[i] = 1;
    }
  }
  if (!p->size) return;
  // LEfSe: every feature a point, as large as its mean; those not reported white, with a thinner edge.
  double lo = INFINITY, hi = -INFINITY;
  for (int i = 0; i < N; i++) if (!mi_isnan(p->size[i])) { lo = smaller(lo, p->size[i]); hi = larger(hi, p->size[i]); }
  for (int i = 0; i < N; i++) {
    p->lwd[i] = p->show[i] ? 1.5 : 0.5;
    if (mi_isnan(p->size[i])) continue;
    p->cex[i] = hi > lo ? 0.5 + 1.5 * (p->size[i] - lo) / (hi - lo) : 1.25;
    if (!p->show[i]) p->fill[i] = "#FFFFFF";
    p->show[i] = 1;
  }
}

static const char *dark (const char *color) {   // LEfSe's dark_colors
  unsigned v = (unsigned) strtoul(color + 1, NULL, 16);
  if (strlen(color) > 7) v >>= 8;
  #define DARK(s) ((int) (((v >> (s)) & 255) * 0.55))
  return mi_text("#%02X%02X%02X", DARK(16), DARK(8), DARK(0));
  #undef DARK
}


//======================================================
// Where the nodes are (tree_geometry()): X and Y; of the
// circular and unrooted types, each one's angle, clockwise
// from 12 o'clock, and its distance from the root.
//======================================================
static void geometry (phylo_t *p) {
  int                  N = p->N, tips = p->tips;
  const tree_layout_t *w = &p->w;
  p->X     = pl_doubles(4 * (size_t) N);
  p->Y     = p->X + N;
  p->theta = p->Y + N;
  p->r     = p->theta + N;
  p->ext   = IS_RING(p->type) ? 1 : p->xmax;
  for (int i = 0; i < N; i++) {
    if (IS_RECT(p->type)) { p->X[i] = p->x[i]; p->Y[i] = w->y[i]; }
    else if (p->type == DENDROGRAM) { p->X[i] = tips + 1 - w->y[i]; p->Y[i] = p->xmax - p->x[i]; }
    else if (IS_RING(p->type)) {
      p->r[i]     = p->x[i] / p->xmax;
      p->theta[i] = 2 * PI * (tips - w->y[i]) / tips;
      p->X[i]     = p->r[i] * sin(p->theta[i]);
      p->Y[i]     = p->r[i] * cos(p->theta[i]);
    }
  }
  if (p->type != UNROOTED) return;
  // Each node's share of the circle is its tips' span, and its branch points to the middle.
  double far = 0;
  for (int k = 0; k < N; k++) {
    int i = w->pre[k] - 1, up = w->parent[i] - 1;
    p->theta[i] = PI * (2 * tips - w->hi[i] - w->lo[i] + 1) / tips;
    p->X[i] = i == p->root ? 0 : p->X[up] + p->len[i] * sin(p->theta[i]);
    p->Y[i] = i == p->root ? 0 : p->Y[up] + p->len[i] * cos(p->theta[i]);
    p->r[i] = sqrt(p->X[i] * p->X[i] + p->Y[i] * p->Y[i]);
    far     = larger(far, p->r[i]);
  }
  for (int i = 0; i < N; i++) p->r[i] /= far;
  p->ext = far;
}

typedef struct { double *x, *y; int n, cap; } trace_t;
static void put (trace_t *t, double x, double y) {
  if (t->n == t->cap) {
    t->cap = t->cap ? 2 * t->cap : 256;
    double *a = pl_doubles(2 * (size_t) t->cap), *b = a + t->cap;
    if (t->n) { memcpy(a, t->x, (size_t) t->n * sizeof(double)); memcpy(b, t->y, (size_t) t->n * sizeof(double)); }
    t->x = a;
    t->y = b;
  }
  t->x[t->n]   = x;
  t->y[t->n++] = y;
}
static void arc (trace_t *t, double ox, double oy, double t0, double t1, double r) {   // A point at least every degree.
  int k = (int) ceil(fabs(t1 - t0) / (PI / 180)) + 1;
  if (k < 2) k = 2;
  for (int j = 0; j < k; j++) { double a = t0 + (t1 - t0) * j / (k - 1); put(t, ox + r * sin(a), oy + r * cos(a)); }
}

// The branches into the nodes k, each with the piece of its parent's connector that joins it.
static void branches (fig_chart_t *c, const phylo_t *p, const int *row, int n, const char *color, double width) {
  const int *up = p->edge, *down = up + p->E;
  int        two = IS_RECT(p->type) ? p->type != SLANTED : p->type == DENDROGRAM, m = 0;
  double    *a = pl_doubles(8 * (size_t) n + 1), *b = a + 2 * n, *a1 = b + 2 * n, *b1 = a1 + 2 * n;
  trace_t    t = { NULL, NULL, 0, 0 };
  for (int pass = 0; pass <= two; pass++) for (int j = 0; j < n; j++, m++) {
    int    P = up[row[j]] - 1, k = down[row[j]] - 1;
    double xp = p->X[P], yp = p->Y[P], xk = p->X[k], yk = p->Y[k];
    if (IS_RING(p->type)) { a[m] = p->r[P] * sin(p->theta[k]); b[m] = p->r[P] * cos(p->theta[k]); a1[m] = xk; b1[m] = yk; arc(&t, 0, 0, p->theta[P], p->theta[k], p->r[P]); put(&t, NAN, NAN); }
    else if (!two)                   { a[m] = xp; b[m] = yp; a1[m] = xk; b1[m] = yk; }
    else if (p->type == DENDROGRAM) { a[m] = pass ? xp : xk; b[m] = yp; a1[m] = xk; b1[m] = pass ? yp : yk; }
    else                             { a[m] = xp; b[m] = pass ? yp : yk; a1[m] = pass ? xp : xk; b1[m] = yk; }
  }
  if (m) fig_segments_of(c, "branches", a, b, a1, b1, m, color, width);
  if (t.n) fig_line_of(c, "branches", t.x, t.y, t.n, color, width, NULL);
}


//======================================================
// The labelled clades (tree_clades()): the highlighted
// nodes at the depths, in the order in which LEfSe assigns
// their codes; the shallowest have their names in the plot,
// the deeper ones a code, which the key explains.
//======================================================
typedef struct { int n, *node, *depth, *full, *coded; const char **text, **name; } clades_t;

static const char *code_of (int j) {   // LEfSe's uniqueid(): a to z, a0 to z9, then 0, 1, ...
  return j < 26 ? mi_text("%c", 'a' + j) : j < 286 ? mi_text("%c%d", 'a' + (j - 26) / 10, (j - 26) % 10) : mi_text("%d", j - 286);
}
static int member (const int *v, int n, int x) { for (int j = 0; j < n; j++) if (v[j] == x) return 1; return 0; }

// `keep`: of those with codes, only these nodes have one (NULL: all); `code`: these have one at the shallowest depth too.
static int clades (const phylo_t *p, int n_depths, const int *keep, int n_keep, const int *code, int n_code, clades_t *c) {
  int     N = p->N, *in = ints(N), n = 0, m = 0;
  double *key = pl_doubles((size_t) N);
  memset(c, 0, sizeof(*c));
  if (!p->code || !n_depths) return 0;
  for (int i = 0; i < N; i++) if (p->code[i] >= 0 && member(p->depths, n_depths, p->w.depth[i])) in[n++] = i;
  if (!n) return 0;
  for (int j = 0; j < n; j++) key[j] = -p->w.depth[in[j]];
  int *o1 = pl_order(key, n);
  for (int j = 0; j < n; j++) key[j] = -p->w.lo[in[o1[j]]];
  int *o2 = pl_order(key, n);
  c->n     = n;
  c->node  = ints(n); c->depth = ints(n); c->full = ints(n); c->coded = ints(n);
  c->text  = pl_words(n); c->name = pl_words(n);
  for (int j = 0; j < n; j++) {
    int         i = in[o1[o2[j]]];
    const char *s = p->name ? p->name[i] : strrchr(p->label[i], '|') ? strrchr(p->label[i], '|') + 1 : p->label[i];
    c->node[j]  = i;
    c->depth[j] = p->w.depth[i];
    c->name[j]  = s && *s ? s : p->label[i];
    c->full[j]  = c->depth[j] == p->depths[0] && !member(code, n_code, i);
    c->coded[j] = !c->full[j] && (!keep || member(keep, n_keep, i));
    c->text[j]  = c->full[j] ? c->name[j] : c->coded[j] ? code_of(m++) : NULL;
  }
  return n;
}

// Their shading, a polygon each, and where their labels are (tree_regions()): in bands
// beyond the tree, a rank wide (LEfSe's clto), the shallower clades farther out.
typedef struct { int n; trace_t *shape; double *x, *y, *angle, *room, outer; } regions_t;
static void regions (const phylo_t *p, const clades_t *c, int n_depths, regions_t *o) {
  int            n = c->n, deepest = 0, last = p->depths[n_depths - 1], first = INT_MAX, tips = p->tips;
  const double  *lo = p->w.lo, *hi = p->w.hi;
  double         edge = p->type == DENDROGRAM ? INFINITY : -INFINITY;
  for (int i = 0; i < p->N; i++) { if (p->w.depth[i] > deepest) deepest = p->w.depth[i]; edge = p->type == DENDROGRAM ? smaller(edge, p->Y[i]) : larger(edge, p->X[i]); }
  double w = (1.0 / deepest > 0.1 ? 0.65 : 1) / deepest * p->ext;
  for (int j = 0; j < n; j++) if (c->depth[j] < first) first = c->depth[j];
  o->n     = n;
  o->shape = (trace_t *) mi_alloc((size_t) n + 1, sizeof(trace_t));
  o->x     = pl_doubles(4 * (size_t) n);
  o->y     = o->x + n;
  o->angle = o->y + n;
  o->room  = o->angle + n;
  o->outer = p->type == UNROOTED ? 0 : (p->type == DENDROGRAM ? edge - w * (last - first + 1) : (IS_RING(p->type) ? 1 : edge) + w * (last - first + 1));
  memset(o->shape, 0, ((size_t) n + 1) * sizeof(trace_t));
  for (int j = 0; j < n; j++) {
    int      i = c->node[j];
    double   out = w * (last - c->depth[j] + 1), mid = w * (last - c->depth[j] + 0.5);
    trace_t *t = &o->shape[j];
    if (IS_RECT(p->type)) {
      double y0 = lo[i] - 0.5, y1 = hi[i] + 0.5;
      put(t, p->X[i], y0); put(t, edge + out, y0); put(t, edge + out, y1); put(t, p->X[i], y1);
      o->x[j] = edge + mid; o->y[j] = (y0 + y1) / 2; o->angle[j] = 90; o->room[j] = y1 - y0;
      continue;
    }
    if (p->type == DENDROGRAM) {
      double x0 = tips + 1 - hi[i] - 0.5, x1 = tips + 1 - lo[i] + 0.5;
      put(t, x0, p->Y[i]); put(t, x1, p->Y[i]); put(t, x1, edge - out); put(t, x0, edge - out);
      o->x[j] = (x0 + x1) / 2; o->y[j] = edge - mid; o->angle[j] = 0; o->room[j] = x1 - x0;
      continue;
    }
    double half = p->type == UNROOTED ? 0 : PI / tips, t0 = 2 * PI * (tips - hi[i]) / tips - half, t1 = 2 * PI * (tips - lo[i] + 1) / tips - half, ox = 0, oy = 0, at = 1 + mid;
    if (IS_RING(p->type)) { arc(t, 0, 0, t0, t1, 1 + out); arc(t, 0, 0, t1, t0, p->r[i]); }
    else {   // A wedge from the clade's parent over its share of the circle, past its farthest node.
      int    a = p->w.parent[i] ? p->w.parent[i] - 1 : i;
      double far = 0;
      ox = p->X[a];
      oy = p->Y[a];
      for (int s = 0; s < p->N; s++) if (lo[s] >= lo[i] && hi[s] <= hi[i] && p->w.depth[s] >= c->depth[j]) far = larger(far, sqrt((p->X[s] - ox) * (p->X[s] - ox) + (p->Y[s] - oy) * (p->Y[s] - oy)));
      put(t, ox, oy);
      arc(t, ox, oy, t0, t1, far + out);
      o->outer = larger(o->outer, far + out);
      at = far + mid;
    }
    double turn = (t0 + t1) / 2, deg = turn * 180 / PI;
    o->x[j]     = ox + at * sin(turn);
    o->y[j]     = oy + at * cos(turn);
    o->angle[j] = deg > 90 && deg < 270 ? 180 - deg : -deg;
    o->room[j]  = at * (t1 - t0);
  }
}


//======================================================
// The column at the right (tree_key_plan()): the legend of
// the levels with the clades' key below it, or a key of
// colours. It is sized to the figure as its margins stand,
// and its columns to the width that the tree can spare.
// When it can't hold every clade's code, it holds those with
// the largest scores; of LEfSe's own depths the deepest are
// left out first, down to two.
//======================================================
#define KEY_SIZE 0.7
#define KEY_GAP  0.15   // Between its columns, and between the plot and it.
#define KEY_PAD  0.12
typedef struct { int n, more, rows, cols, *keep, n_keep; const char **line; double *wide, w; } fit_t;
typedef struct { double w, head, row; int n_depths; clades_t c; int has_fit; fit_t fit; } plan_t;

static void fit_key (const fig_t *f, const char *const *name, const double *score, const int *node, int n, double rows, double most, fit_t *best) {   // tree_key_fit()
  int R = rows > 0 ? (int) rows : 0, have = 0;
  memset(best, 0, sizeof(*best));
  best->rows = R;
  best->more = n;
  if (!n || R < 1) return;
  double *neg = pl_doubles((size_t) n);
  for (int j = 0; j < n; j++) neg[j] = -score[j];
  int    *by = pl_order(neg, n);
  for (int cols = 1; cols <= (n + R - 1) / R; cols++) {
    fit_t t;
    int   k = cols * R < n ? cols * R - 1 : n, m = 0;   // (The last row says how many more.)
    char *in = (char *) mi_alloc((size_t) n + 1, 1);
    memset(in, 0, (size_t) n + 1);
    for (int j = 0; j < k; j++) in[by[j]] = 1;
    memset(&t, 0, sizeof(t));
    t.keep = ints(k);
    t.line = pl_words(k + 1);
    for (int j = 0; j < n; j++) if (in[j]) { t.line[m] = mi_text("%s: %s", code_of(m), name[j]); t.keep[m++] = node[j]; }
    t.n_keep = k;
    if (k < n) t.line[m++] = mi_text("... and %d more", n - k);
    t.n    = m;
    t.rows = R;
    t.more = n - k;
    t.cols = (m + R - 1) / R;
    t.wide = pl_doubles((size_t) t.cols);
    t.w    = KEY_GAP * (t.cols - 1);
    for (int j = 0; j < t.cols; j++) t.w += t.wide[j] = fig_widest(f, t.line + j * R, j == t.cols - 1 ? m - j * R : R, KEY_SIZE, 1);
    if (t.w > most && have) break;
    *best = t;
    have  = 1;
    if (t.w > most) break;
  }
  if (best->w <= most) return;
  // One column, still too wide: the longest names are cut short.
  for (int j = 0; j < best->n; j++) best->line[j] = fig_ellipsize(f, best->line[j], most, KEY_SIZE, 1);
  best->w = best->wide[0] = fig_widest(f, best->line, best->n, KEY_SIZE, 1);
}

static void plan_key (const fig_t *f, const phylo_t *p, double spare, const int *code, int n_code, plan_t *o) {
  double ch = f->d->char_h;
  memset(o, 0, sizeof(*o));
  o->row      = ch * KEY_SIZE * f->cex;
  o->n_depths = p->n_depths;
  if (!p->legend) { (void) clades(p, p->n_depths, NULL, 0, code, n_code, &o->c); return; }
  if (p->v) o->w = larger(1, fig_width(f, p->key, 0.75, 1) + 0.3);
  if (!p->code) return;
  o->w    = fig_widest(f, p->levels, p->n_levels, 0.8, 1) + 0.45;
  o->head = (p->n_levels + 1) * ch * 0.8 * f->cex;
  double rows = floor((f->h - f->mai[0] - f->mai[2] - o->head - 0.05) / o->row);
  for (int nd = p->n_depths; nd >= 0; nd--) {
    int m = 0, full = 1;
    o->n_depths = nd;
    o->has_fit  = 0;
    if (!clades(p, nd, NULL, 0, code, n_code, &o->c)) break;
    const char **name  = pl_words(o->c.n);
    double      *score = pl_doubles((size_t) o->c.n);
    int         *node  = ints(o->c.n);
    for (int j = 0; j < o->c.n; j++) if (!o->c.full[j]) { full = 0; name[m] = o->c.name[j]; node[m] = o->c.node[j]; score[m++] = p->score ? p->score[o->c.node[j]] : NAN; }
    if (full) break;
    o->has_fit = 1;
    fit_key(f, name, score, node, m, rows, spare - 0.05, &o->fit);
    if (!o->fit.more || !p->automatic || nd <= 2) break;
  }
  if (!o->has_fit) return;
  (void) clades(p, o->n_depths, o->fit.keep, o->fit.n_keep, code, n_code, &o->c);
  o->w = larger(o->w, o->fit.w + 0.05);
}

typedef struct { const phylo_t *p; const plan_t *k; } column_t;
static void paint_column (fig_t *f, const void *ctx) {   // tree_key_draw()
  const column_t *s = (const column_t *) ctx;
  const phylo_t  *p = s->p;
  const fit_t    *k = &s->k->fit;
  double          r[4], x;
  fig_region(f, r);
  x = r[1] + KEY_PAD;
  if (p->v) {
    double h = r[3] - r[2], box[4] = { x + 0.1, r[2] + 0.2 * h, x + 0.3, r[2] + 0.75 * h };
    fig_key(f, p->pal, p->k, -p->m, p->m, p->key, box, NULL, 0);
  }
  if (!p->code) return;
  static const int    DOT[] = { 21 };
  const char        **edge = pl_words(p->n_levels);
  double             *size = pl_doubles((size_t) p->n_levels);
  fig_legend_t        l;
  memset(&l, 0, sizeof(l));
  for (int j = 0; j < p->n_levels; j++) { edge[j] = fig_color("grey40"); size[j] = 1.4; }
  l.right      = 1;
  l.n          = p->n_levels;
  l.ncol       = 1;
  l.size       = 0.8;
  l.labels     = p->levels;
  l.color      = edge;
  l.fill       = p->pal;
  l.shape      = DOT;
  l.n_shape    = 1;
  l.point_size = size;
  if (l.n) fig_legend_at(f, &l, x, r[3]);
  if (!s->k->has_fit || !k->n) return;
  double      *at = pl_doubles(2 * (size_t) k->n), *y = at + k->n, x0 = x + 0.05;
  const char **ink = pl_words(k->n);
  for (int j = 0, col = 0; j < k->n; j++) {
    if (j / k->rows > col) x0 += k->wide[col++] + KEY_GAP;
    at[j]  = x0;
    y[j]   = r[3] - s->k->head - 0.05 - (j % k->rows + 0.5) * s->k->row;
    ink[j] = k->more && j == k->n - 1 ? fig_color("grey30") : "#000000";
  }
  fig_mark(f, "text", "key", FIG_INCHES, 0, "x", fig_vec(at, k->n), "y", fig_vec(y, k->n), "label", mi_strings(k->line, k->n), "size", mi_dbl(KEY_SIZE), "font", mi_int(1), "color", fig_strs(ink, k->n),
           "h", mi_dbl(0), "v", mi_dbl(0.5), "angle", mi_dbl(0), NULL);
}


//======================================================
// Names.
//======================================================
static int *named_tips (const phylo_t *p, int *n) {   // tree_label_tips()
  int    *tip = ints(p->tips), m = p->tips;
  double *key = pl_doubles((size_t) p->tips);
  *n = 0;
  if (p->labels <= 0) return tip;
  for (int i = 0; i < p->tips; i++) key[i] = -p->w.y[i];
  int *o = pl_order(key, p->tips);
  if (p->labels < p->tips) {
    m = (int) p->labels;
    for (int j = 0; j < p->tips; j++) key[j] = p->code ? p->code[o[j]] < 0 : p->v ? mi_isnan(p->v[o[j]]) ? INFINITY : -fabs(p->v[o[j]]) : 0;
    int *b = pl_order(key, p->tips);
    for (int j = 0; j < m; j++) tip[j] = o[b[j]];
  }
  else memcpy(tip, o, (size_t) p->tips * sizeof(int));
  *n = m;
  return tip;
}

typedef struct { const phylo_t *p; const int *tip; int n, banded; double outer; } tips_t;
static void paint_tips (fig_t *f, const void *ctx) {
  const tips_t  *s = (const tips_t *) ctx;
  const phylo_t *p = s->p;
  int            n = s->n;
  double        *x = pl_doubles(4 * (size_t) n), *y = x + n, *angle = y + n, *h = angle + n, v = 0.5;
  const char   **label = pl_words(n);
  for (int j = 0; j < n; j++) {
    int    i = s->tip[j];
    double X = p->X[i], Y = p->Y[i], gap = 0.06;
    label[j] = p->label[i];
    angle[j] = h[j] = 0;
    if (IS_RECT(p->type))            { x[j] = fig_x(f, s->banded ? s->outer : X) + 0.3 * fig_line(f, 1); y[j] = fig_y(f, Y); v = 1.0 / 3; }
    else if (p->type == DENDROGRAM) { x[j] = fig_x(f, X); y[j] = fig_y(f, s->banded ? s->outer : Y) - 0.08; angle[j] = 90; h[j] = 1; }
    else {
      double th = p->theta[i], deg = fmod(th * 180 / PI, 360);
      if (IS_RING(p->type)) { double at = s->banded ? s->outer : p->r[i]; X = at * sin(th); Y = at * cos(th); }
      x[j]     = fig_x(f, X) + gap * sin(th);
      y[j]     = fig_y(f, Y) + gap * cos(th);
      angle[j] = deg > 180 ? 270 - deg : 90 - deg;
      h[j]     = deg > 180;
    }
  }
  fig_mark(f, "text", "tips", FIG_INCHES, 0, "x", fig_vec(x, n), "y", fig_vec(y, n), "label", mi_strings(label, n), "size", mi_dbl(0.7), "font", mi_int(1), "color", mi_string(f->d->fg),
           "h", fig_dbls(h, n), "v", mi_dbl(v), "angle", fig_dbls(angle, n), NULL);
}

static void name_nodes (fig_chart_t *c, const phylo_t *p) {   // Those of the internal nodes with the largest values.
  int     m = 0, *at = ints(p->N);
  double *key = pl_doubles((size_t) p->N), *x, *y;
  if (p->code || !p->v || p->node_labels <= 0) return;
  for (int i = p->tips; i < p->N; i++) if (mi_isfinite(p->v[i]) && *p->label[i]) { key[m] = -fabs(p->v[i]); at[m++] = i; }
  int  *o = pl_order(key, m), n = p->node_labels < m ? (int) p->node_labels : m;
  const char **s = pl_words(n);
  x = pl_doubles(2 * (size_t) n);
  y = x + n;
  for (int j = 0; j < n; j++) { int i = at[o[j]]; x[j] = p->X[i]; y[j] = p->Y[i]; s[j] = p->label[i]; }
  fig_beside_halo(c, "labels", x, y, s, n, 3, 0.7, "#000000");
}


//======================================================
// The figure (tree_draw()).
//======================================================
static double wide_of (const double *v, int n) { double l[2] = { INFINITY, -INFINITY }; fig_limits(l, v, n); return l[1] - l[0]; }

// The limits that hold the box b (left, right, bottom, top) with room for labels outside it
// (inches, in that order); `asp`: one scale for both axes. Room to spare is at the right and
// the bottom. (tree_window())
static void window_of (const fig_t *f, const double b[4], const double lab[4], int asp, double xlim[2], double ylim[2], double scale[2]) {
  double pw = f->w - f->mai[1] - f->mai[3], ph = f->h - f->mai[0] - f->mai[2], fx = smaller(0.75, (lab[0] + lab[1]) / pw), fy = smaller(0.75, (lab[2] + lab[3]) / ph);
  double dx = larger(b[1] - b[0], 1e-8), dy = larger(b[3] - b[2], 1e-8), W, H;
  if (!asp) { W = dx / (1 - fx); H = dy / (1 - fy); scale[0] = W / pw; scale[1] = H / ph; }
  else {
    double s = larger(dx / pw, dy / ph);
    for (int i = 0; i < 30; i++) s = larger((dx + fx * pw * s) / pw, (dy + fy * ph * s) / ph);
    W = s * pw;
    H = s * ph;
    scale[0] = scale[1] = s;
  }
  xlim[0] = b[0] - lab[0] * scale[0];
  xlim[1] = xlim[0] + larger(W, dx + (lab[0] + lab[1]) * scale[0]);
  ylim[1] = b[3] + lab[3] * scale[1];
  ylim[0] = ylim[1] - larger(H, dy + (lab[2] + lab[3]) * scale[1]);
}

static void own_margins (fig_t *f, const void *ctx, double mai[4]) { (void) f; memcpy(mai, ctx, 4 * sizeof(double)); }

static mi_node *table_of (const phylo_t *p, const clades_t *c) {   // What plot_tree() returns.
  int      N = p->N, ring = p->type >= CIRCULAR;
  mi_node *df = mi_df_new(N), *node = mi_node_new(mi_result_pool(), MI_T_INTEGER, (size_t) N), *up = mi_node_new(mi_result_pool(), MI_T_INTEGER, (size_t) N);
  mi_node *tip = mi_node_new(mi_result_pool(), MI_T_LOGICAL, (size_t) N), *in = mi_node_new(mi_result_pool(), MI_T_LOGICAL, (size_t) N), *none = p->value;
  for (int i = 0; i < N; i++) { node->v.i[i] = i + 1; up->v.i[i] = p->w.parent[i] ? p->w.parent[i] : MI_NA_INT; tip->v.i[i] = i < p->tips; in->v.i[i] = 0; }
  for (int j = 0; j < c->n; j++) in->v.i[c->node[j]] = 1;
  if (!none) { none = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) N); for (int i = 0; i < N; i++) none->v.d[i] = MI_NA_REAL; }
  mi_df_add(df, "node",   node);
  mi_df_add(df, "label",  mi_strings(p->label, N));
  mi_df_add(df, "parent", up);
  mi_df_add(df, "is_tip", tip);
  mi_df_add(df, "x",      fig_vec(p->X, N));
  mi_df_add(df, "y",      fig_vec(p->Y, N));
  mi_df_add(df, "value",  none);
  mi_df_add(df, "shaded", in);
  if (ring) { mi_df_add(df, "theta", fig_vec(p->theta, N)); mi_df_add(df, "r", fig_vec(p->r, N)); }
  mi_df_built(df);
  return df;
}

static mi_node *draw_tree (const mi_node *x, const char *kind, const mi_node *args, const mi_node *device) {
  phylo_t     p;
  fig_dev_t   d;
  fig_args_t  a;
  fig_chart_t c;
  int         own = pl_is(x, "lefse");
  (void) kind;
  memset(&p, 0, sizeof(p));
  if (own && (pl_given(args, "groups") || pl_given(args, "data"))) mi_input_error("groups", NULL, "`groups` and `data` are only used with a philr() result.");
  if (own && pl_given(args, "values")) mi_input_error("values", NULL, "`values` can't be given with a lefse() result, which has its own.");
  p.legend = pl_flag_arg(args, "legend", 1);
  const char *layout = pl_choice_arg(args, "layout", "circular phylogram cladogram slanted dendrogram radial unrooted", "circular");
  for (int j = 0; j < 7; j++) if (is(layout, TYPES[j])) p.type = j;
  const mi_node *t = own ? pl_attr(x, "tree") : mi_node_get(x, "tree"), *lefse = own ? x : pl_given(x, "lefse"), *v = own ? NULL : pl_given(x, "values");
  if (own && !t) mi_input_error(NULL, NULL, "A lefse() result has no tree to draw: run lefse() with `taxonomy` for its clade tree, or give it as `values` with a tree whose labels are its features.");
  read_tree_node(t, &p);
  read_args(&p, args, own);
  if (!own) {
    const mi_node *nm = pl_given(x, "name");
    p.title   = word_of(mi_node_get(x, "title"));
    p.sub     = word_of(mi_node_get(x, "sub"));
    p.caption = word_of(mi_node_get(x, "caption"));
    p.key     = word_of(mi_node_get(x, "key"));
    if (nm && nm->type == MI_T_STRING && (int) nm->n == p.N) p.name = (const char **) nm->v.s;
  }
  if (!p.key) p.key = "Value";
  if (lefse) read_lefse(&p, lefse, own);
  else if (v && (int) v->n == p.N) {
    const mi_node *lev = mi_node_attr(v, "levels");
    if (lev && v->type == MI_T_INTEGER) {
      int *code = ints(p.N);
      for (int i = 0; i < p.N; i++) code[i] = v->v.i[i] == MI_NA_INT || v->v.i[i] < 1 || v->v.i[i] > (int) lev->n ? -1 : v->v.i[i] - 1;
      levels_of(&p, mi_labels(lev), (int) lev->n, code);
    }
    else if (mi_is_numeric(v)) p.v = mi_doubles(v);
    p.value = mi_result_node(v);
  }
  style(&p, pl_given(args, "col"));
  geometry(&p);
  const char *notes[2] = { p.caption, !p.no_len ? NULL : p.type == UNROOTED ? "no branch lengths: all of length 1" : "no branch lengths: tips aligned" };
  fig_device(device, &d);
  fig_args_read(args, &d, &a);
  fig_chart_new(&c);
  c.text[FIG_MAIN]    = p.title;
  c.text[FIG_SUB]     = p.sub;
  c.text[FIG_CAPTION] = fig_notes(notes, 2);
  c.text[FIG_XLAB]    = c.text[FIG_YLAB] = "";

  // The margins: narrow, then the titles' room, then the key's at the right. The tree keeps
  // the plot region's full height, and as much width as that needs (a circle as wide as it is
  // high), or 60% of the figure's width when it can stretch; the key has what is left.
  fig_t       f;
  fig_frame_t fr;
  int         rect = IS_RECT(p.type), circ = IS_RING(p.type), asp = circ || p.type == UNROOTED, n_tip, *tip = named_tips(&p, &n_tip);
  const char *text[FIG_N_TEXTS], **label = pl_words(n_tip);
  double      narrow[4] = { 0.3, 0.3, 0.3, 0.3 }, *mai = pl_doubles(4), grown[4], b[4], lab[4], scale[2];
  fig_open(&d, 0);
  fig_new(&f, &d, d.width, d.height, d.cex);
  fig_squash(narrow, f.w, f.h);
  for (int k = 0; k < FIG_N_TEXTS; k++) text[k] = a.has[k] ? a.text[k] : k == FIG_XLAB ? NULL : c.text[k];   // (With the room of an axis's title.)
  f.given = narrow;
  fig_plain(&f, &a, text, 0, 0, NULL, &fr);
  memcpy(grown, f.mai, sizeof(grown));
  for (int j = 0; j < n_tip; j++) label[j] = p.label[tip[j]];
  double lab_in = n_tip ? fig_widest(&f, label, n_tip, 0.7, 1) + 0.08 : 0, ph = f.h - grown[0] - grown[2], need = 0.6 * f.w - grown[1];
  if (asp) need = larger(0.5 * f.w - grown[1], (ph - 2 * lab_in) * (circ ? 1 : wide_of(p.X, p.N) / larger(wide_of(p.Y, p.N), 1e-8)) + 2 * lab_in);
  double     spare = larger(1, f.w - grown[1] - KEY_PAD - 0.1 - need), right = grown[3];
  plan_t    *plan = (plan_t *) mi_alloc(1, sizeof(plan_t));
  regions_t  reg;
  int       *code = NULL, n_code = 0;

  // (Twice when a name at the shallowest labelled depth is too long for its band: then it gets a code too.)
  for (int pass = 0; ; pass++) {
    plan_key(&f, &p, spare, code, n_code, plan);
    const clades_t *cl = &plan->c;
    grown[3] = plan->w > 0 ? plan->w + KEY_PAD + 0.1 : right;
    memcpy(f.mai, grown, sizeof(grown));
    fig_squash(f.mai, f.w, f.h);
    if (cl->n) regions(&p, cl, plan->n_depths, &reg);
    // The tree's box, with its shading.
    double lx[2] = { INFINITY, -INFINITY }, ly[2] = { INFINITY, -INFINITY };
    fig_limits(lx, p.X, p.N);
    fig_limits(ly, p.Y, p.N);
    memset(lab, 0, sizeof(lab));
    if (rect) { b[0] = 0; b[1] = larger(lx[1], cl->n ? reg.outer : lx[1]); b[2] = 0.5; b[3] = p.tips + 0.5; lab[1] = lab_in; }
    else if (p.type == DENDROGRAM) { b[0] = 0.5; b[1] = p.tips + 0.5; b[2] = smaller(ly[0], cl->n ? reg.outer : ly[0]); b[3] = ly[1] + p.root_len; lab[2] = lab_in; }
    else {
      for (int j = 0; j < cl->n; j++) { fig_limits(lx, reg.shape[j].x, reg.shape[j].n); fig_limits(ly, reg.shape[j].y, reg.shape[j].n); }
      b[0] = lx[0]; b[1] = lx[1]; b[2] = ly[0]; b[3] = ly[1];
      if (circ) { double far = 0; for (int j = 0; j < 4; j++) far = larger(far, fabs(b[j])); for (int j = 0; j < 4; j++) b[j] = j % 2 ? far : -far; }
      for (int j = 0; j < 4; j++) lab[j] = lab_in;
    }
    if (asp) {   // No wider than it is at full height, so that the key is beside it.
      double tw = (ph - lab[2] - lab[3]) * (b[1] - b[0]) / larger(b[3] - b[2], 1e-8) + lab[0] + lab[1];
      if (f.w - grown[1] - grown[3] > tw) { grown[3] = f.w - grown[1] - tw; memcpy(f.mai, grown, sizeof(grown)); fig_squash(f.mai, f.w, f.h); }
    }
    window_of(&f, b, lab, asp, c.xlim, c.ylim, scale);
    if (pass || !cl->n || !p.legend) break;
    code = ints(cl->n);
    for (int j = 0; j < cl->n; j++) if (cl->full[j] && fig_width(&f, cl->text[j], 0.6, 1) > reg.room[j] / scale[rect]) code[n_code++] = cl->node[j];
    if (!n_code) break;
  }
  memcpy(mai, f.mai, sizeof(f.mai));
  const clades_t *cl = &plan->c;
  c.sides     = own_margins;
  c.sides_ctx = mai;
  c.exact[0]  = c.exact[1] = c.no_axes = 1;
  if (asp) c.asp = 1;

  // Shading, behind the branches; then these, and the root's own.
  const char *grey = fig_color("grey40");
  for (int j = 0; j < cl->n; j++)
    fig_add(&c, 0, "polygon", "clades", 0, "x", fig_vec(reg.shape[j].x, reg.shape[j].n), "y", fig_vec(reg.shape[j].y, reg.shape[j].n), "fill", mi_string(fig_fade(p.fill[cl->node[j]], 0.2)),
            "color", mi_string(p.fill[cl->node[j]]), "width", mi_dbl(1), NULL);
  int *row = ints(p.E);
  for (int e = 0; e < p.E; e++) row[e] = e;
  branches(&c, &p, row, p.E, grey, 1);
  if (p.root_len > 0 && p.type != UNROOTED) {
    double X = p.X[p.root], Y = p.Y[p.root], x0 = p.type == DENDROGRAM ? X : 0, y0 = p.type == DENDROGRAM ? Y + p.root_len : circ ? 0 : Y;
    fig_segments_of(&c, "branches", &x0, &y0, &X, &Y, 1, grey, 1);
  }
  for (int l = 0; p.code && l < p.n_levels; l++) {   // An edge whose ends share a level, in its colour.
    int m = 0;
    for (int e = 0; e < p.E; e++) if (p.code[p.edge[e] - 1] == l && p.code[p.edge[p.E + e] - 1] == l) row[m++] = e;
    if (m) branches(&c, &p, row, m, p.pal[l], 2);
  }

  // Points, the small ones on top.
  double      *neg = pl_doubles((size_t) p.N), *px = pl_doubles(4 * (size_t) p.N), *py = px + p.N, *cex = py + p.N, *lwd = cex + p.N;
  const char **fill = pl_words(p.N);
  int          m = 0;
  for (int i = 0; i < p.N; i++) neg[i] = p.show[i] ? -p.cex[i] : NAN;
  int *o = pl_order(neg, p.N);
  for (int j = 0; j < p.N && !mi_isnan(neg[o[j]]); j++, m++) { px[m] = p.X[o[j]]; py[m] = p.Y[o[j]]; cex[m] = p.cex[o[j]]; lwd[m] = p.lwd[o[j]]; fill[m] = p.fill[o[j]]; }
  if (m) fig_add(&c, 0, "points", "nodes", 0, "x", fig_vec(px, m), "y", fig_vec(py, m), "shape", mi_int(21), "size", fig_dbls(cex, m), "color", mi_string(fig_color("grey20")), "fill", fig_strs(fill, m),
                 "width", fig_dbls(lwd, m), NULL);

  tips_t names = { &p, tip, n_tip, cl->n > 0, cl->n ? reg.outer : 0 };
  if (n_tip) fig_paint(&c, 0, paint_tips, &names);
  name_nodes(&c, &p);
  double      *sx = pl_doubles(3 * (size_t) cl->n), *sy = sx + cl->n, *turn = sy + cl->n;
  const char **said = pl_words(cl->n), **ink = pl_words(cl->n);
  m = 0;
  for (int j = 0; j < cl->n; j++) if (cl->text[j]) { sx[m] = reg.x[j]; sy[m] = reg.y[j]; turn[m] = reg.angle[j]; said[m] = cl->text[j]; ink[m++] = dark(p.fill[cl->node[j]]); }
  if (m) fig_add(&c, 0, "text", "clades", 0, "x", fig_vec(sx, m), "y", fig_vec(sy, m), "label", mi_strings(said, m), "size", mi_dbl(0.6), "font", mi_int(1), "color", fig_strs(ink, m),
                 "h", mi_dbl(0.5), "v", mi_dbl(MI_NA_REAL), "angle", fig_dbls(turn, m), NULL);
  column_t col = { &p, plan };
  if (p.legend) fig_paint(&c, 0, paint_column, &col);
  a.col = NULL;
  return fig_extend(fig_chart_page(&c, &a, &d), "value", table_of(&p, cl));
}


const pl_plot_t PLOTS_PHYLO[] = {
  { "tree lefse", "tree", NULL, draw_tree },
  { NULL, NULL, NULL, NULL }
};
