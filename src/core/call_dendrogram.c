// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// coda_dendrogram() by name: the balances of a partition of the features, their
// statistics by group, and where each is drawn (call_drawn.h; the figure is
// plot_coda.c's). Ported from mieco's own R code (MIT, the owner's),
// R/coda_dendrogram.r, which was written from Egozcue & Pawlowsky-Glahn (2005) and
// Pawlowsky-Glahn & Egozcue (2011), and checked against the outputs of
// compositions::CoDaDendrogram() (GPL), whose code was not read.

#include "call_drawn.h"
#include "call.h"
#include "hclust.h"
#include "log_ratio_transforms.h"
#include "plot_tree.h"
#include "stats.h"

static const double PROBS[5] = { 0.05, 0.25, 0.5, 0.75, 0.95 };


//======================================================
// The partition: nb x D, by column, a row per balance: 1 for
// its numerator's features, -1 for its denominator's.
//======================================================
typedef struct {
  int           nb, D;
  double       *sbp;
  const char  **balance;                 // By row,
  const char  **feature;                 // and by column.
  const char   *how;
  tree_layout_t w;                       // Of its tree: tip j + 1 is feature j, node D + 1 + r row r.
} partition_t;
#define S(p, r, j) (p)->sbp[(r) + (size_t) (j) * (size_t) (p)->nb]

static tree_layout_t new_layout (int N) {
  tree_layout_t w;
  size_t n = (size_t) N;
  w.pre  = mi_int_alloc(n); w.parent = mi_int_alloc(n); w.erow = mi_int_alloc(n); w.depth = mi_int_alloc(n); w.height = mi_int_alloc(n); w.first = mi_int_alloc(n); w.last = mi_int_alloc(n);
  w.y    = dt_doubles(n);   w.lo     = dt_doubles(n);   w.hi   = dt_doubles(n);   w.x     = NULL;
  return w;
}

// tree_walk(): `child` has each row's numerator and denominator, as node numbers.
static void walk (partition_t *p, const int *child) {
  int E = 2 * p->nb, N = p->D + p->nb, *edge = mi_int_alloc(2 * (size_t) E);
  for (int e = 0; e < E; e++) { edge[e] = p->D + 1 + e / 2; edge[E + e] = child[e]; }
  p->w = new_layout(N);
  tree_layout(edge, E, NULL, N, 0, &p->w);
}

MI_NORET static void no_partition (const char *why) { mi_input_error("basis", NULL, "`basis` is not a sequential binary partition: %s", why); }

// sbp_tree(): each row's two groups of features, as the row that splits it, or its one
// feature. In a nested partition a row is known by its first feature and its size.
static int *children (const partition_t *p) {
  int nb = p->nb, D = p->D, roots = 0, *child = mi_int_alloc(2 * (size_t) nb), *size = mi_int_alloc((size_t) nb), *first = mi_int_alloc((size_t) nb), *at = mi_int_alloc((size_t) nb);
  for (int r = 0; r < nb; r++) {
    size[r] = 0;
    for (int j = D - 1; j >= 0; j--) if (S(p, r, j) != 0) { size[r]++; first[r] = j; }
    roots += size[r] == D;
  }
  if (roots != 1) no_partition(roots ? "more than one row splits every feature." : "no row splits every feature.");
  for (int r = 0; r < nb; r++) for (int q = 0; q < r; q++) if (first[q] == first[r] && size[q] == size[r]) no_partition(mi_text("rows %d and %d overlap.", q + 1, r + 1));

  for (int side = 0; side < 2; side++) {
    double sign = side ? -1 : 1;
    int    lost = -1;
    for (int r = 0; r < nb; r++) {
      int m = 0, f = 0;
      for (int j = D - 1; j >= 0; j--) if (S(p, r, j) == sign) { m++; f = j; }
      at[r] = -1;
      if (m == 1) { child[2 * r + side] = f + 1; at[r] = -2; continue; }
      for (int q = 0; q < nb && at[r] < 0; q++) if (first[q] == f && size[q] == m) at[r] = q;
      child[2 * r + side] = D + 1 + at[r];
      if (at[r] < 0 && lost < 0) lost = r;
    }
    for (int r = 0; r < nb && lost < 0; r++) for (int j = 0; j < D && at[r] >= 0 && lost < 0; j++) if ((S(p, at[r], j) != 0) != (S(p, r, j) == sign)) lost = r;
    if (lost >= 0) no_partition(mi_text("no row splits the %s of row %d.", side ? "denominator" : "numerator", lost + 1));
  }
  return child;
}

// cd_renumber(): the rows in preorder, numerator first, and their tree.
static void in_preorder (partition_t *p) {
  int     nb = p->nb, D = p->D, k = 0, *child = children(p), *own = mi_int_alloc(2 * (size_t) nb), *to = mi_int_alloc((size_t) nb), *from = mi_int_alloc((size_t) nb);
  double *old = p->sbp;
  const char **name = pl_words(nb);
  walk(p, child);
  for (int i = 0; i < D + nb; i++) if (p->w.pre[i] > D) { from[k] = p->w.pre[i] - D - 1; to[from[k]] = k; k++; }
  p->sbp = dt_doubles((size_t) nb * (size_t) D);
  for (int r = 0; r < nb; r++) {
    name[r] = p->balance[from[r]];
    for (int j = 0; j < D; j++) S(p, r, j) = old[from[r] + (size_t) j * nb];
  }
  // (Its edges stay as they were, by the rows of before: only the nodes' numbers change.)
  for (int e = 0; e < 2 * nb; e++) own[2 * to[e / 2] + e % 2] = child[e] > D ? D + 1 + to[child[e] - D - 1] : child[e];
  p->balance = name;
  walk(p, own);
}

// sbp_from_phylo(): of a tree of binary nodes, D + 1 + r for row r, whose first child is the
// numerator.
static void from_tree (partition_t *p, const int *child) {
  walk(p, child);
  p->sbp = dt_doubles((size_t) p->nb * (size_t) p->D);
  for (int r = 0; r < p->nb; r++) {
    int v = p->D + r, f = p->w.first[v] - 1;
    for (int j = 0; j < p->D; j++) {
      double y = p->w.y[j];
      S(p, r, j) = y >= p->w.lo[f] && y <= p->w.hi[f] ? 1 : y >= p->w.lo[v] && y <= p->w.hi[v] ? -1 : 0;
    }
  }
}

static const char **numbered (const char *prefix, int n) {
  const char **s = pl_words(n);
  for (int k = 0; k < n; k++) s[k] = mi_text("%s%d", prefix, k + 1);
  return s;
}

// Ward's clustering of the features by their log-ratio variances (sbp_from_hclust()): each
// merge's second branch is the numerator.
static void by_clustering (const mi_frame_t *f, partition_t *p, double pc) {
  int            D = p->D, nb = p->nb, *merge = mi_int_alloc(2 * (size_t) nb), *order = mi_int_alloc((size_t) D), *child = mi_int_alloc(2 * (size_t) nb), status;
  double        *height = dt_doubles((size_t) nb);
  const mi_node *v = mi_call("vlr", mi_list(4, "counts", mi_frame_value(f, "counts"), "margin", mi_int(f->margin), "pseudocount", pc > 0 ? mi_dbl(pc) : NULL, "cpus", mi_int(f->cpus)), NULL);
  double        *d = dt_doubles(v->n);
  for (size_t k = 0; k < v->n; k++) d[k] = sqrt(v->v.d[k]);
  if ((status = hclust_tree(d, D, HCLUST_WARD_D2, NULL, merge, height, order)) != HCLUST_OK) mi_error("%s", hclust_problem(status)); // # nocov
  for (int r = 0; r < nb; r++) for (int side = 0; side < 2; side++) { int m = merge[r + (size_t) (1 - side) * nb]; child[2 * r + side] = m < 0 ? -m : D + m; }
  p->balance = numbered("b", nb);
  from_tree(p, child);
  in_preorder(p);
  p->balance = numbered("b", nb);   // (By their places in preorder.)
}


//======================================================
// The balances of a group of samples (cd_stats()), and the
// layout (cd_layout()).
//======================================================
typedef struct { int n; const char *name, *color; double *mean, *var, *q, total; } stats_t;

static void group_stats (const double *B, int n, int nb, const int *at, int m, stats_t *g) {
  double *v = dt_doubles((size_t) m), *work = dt_doubles((size_t) m);
  g->n    = m;
  g->mean = dt_doubles((size_t) nb);
  g->var  = dt_doubles((size_t) nb);
  g->q    = dt_doubles(5 * (size_t) nb);
  for (int r = 0; r < nb; r++) {
    for (int k = 0; k < m; k++) v[k] = B[at[k] + (size_t) r * n];
    g->mean[r] = mi_mean(v, (size_t) m, 0);
    g->var[r]  = m > 1 ? mi_var(v, (size_t) m, 0) : MI_NA_REAL;
    mi_quantile(v, m, PROBS, 5, g->q + 5 * (size_t) r, work);
  }
  g->total = m > 1 ? mi_sum(g->var, (size_t) nb, 0) : MI_NA_REAL;
}

// How far along its axis a value is, from 0 to 1.
static double along (double v, double u) { return ((v < -u ? -u : v > u ? u : v) + u) / (2 * u); }

typedef struct { double *leaf, *lo, *hi, *h, *under, total; } layout_t;

// By the features (leaves at 1 to D, each balance on its axis between its two groups) and by
// the variances (the root's bar ends at the total).
static void lay_out (const partition_t *p, const stats_t *g, double u, layout_t *l) {
  int     D = p->D, nb = p->nb, N = D + nb;
  double *at = dt_doubles((size_t) N), *sum = dt_doubles((size_t) nb);
  l->leaf = dt_doubles((size_t) D); l->under = dt_doubles((size_t) D);
  l->lo   = dt_doubles((size_t) nb); l->hi = dt_doubles((size_t) nb); l->h = dt_doubles((size_t) nb);
  for (int j = 0; j < D; j++) { at[j] = l->leaf[j] = p->w.y[j]; l->under[j] = p->w.parent[j] - D; }
  for (int i = N - 1; i >= 0; i--) {
    int v = p->w.pre[i] - 1, r = v - D;
    if (r < 0) continue;
    l->lo[r] = at[p->w.last[v] - 1];
    l->hi[r] = at[p->w.first[v] - 1];
    at[v]    = l->lo[r] + along(g->mean[r], u) * (l->hi[r] - l->lo[r]);
  }
  l->total = -INFINITY;
  for (int i = 0; i < N; i++) {
    int r = p->w.pre[i] - 1 - D, up;
    if (r < 0) continue;
    up       = p->w.parent[D + r] - 1 - D;
    sum[r]   = g->var[r] + (up >= 0 ? sum[up] : 0);
    l->total = fmax(l->total, sum[r]);
  }
  for (int r = 0; r < nb; r++) l->h[r] = l->total - sum[r];
}

// The names of a row's features of one sign.
static const char *names_of (const partition_t *p, int r, double sign) {
  mi_text_t t = { NULL, 0, 0 };
  int       n = 0;
  for (int j = 0; j < p->D; j++) if (S(p, r, j) == sign) { if (n++) mi_text_adds(&t, ", "); mi_text_adds(&t, p->feature[j]); }
  return n ? mi_text_end(&t) : "";
}


static mi_node *run_coda_dendrogram (const mi_node *args) {

  static const char *const WHAT = "a CoDa-dendrogram";
  mi_frame_t      f;
  mi_samples_of_t s;
  partition_t     p;
  mi_frame_begin(&f, "coda_dendrogram", args);
  int            boxes  = dt_choice(&f, "type", "boxplot mean") == 0, horiz = mi_flag_arg(&f, "horiz");
  double         labels = dw_count(&f, "labels"), u = 0;
  (void) dw_legend(&f);
  const mi_node *lim = mi_frame_value(&f, "limits"), *basis = mi_frame_value(&f, "basis"), *tree = mi_frame_value(&f, "tree");
  if (IS_NULL(lim)) lim = NULL;
  else {
    const double *v = mi_is_numeric(lim) && lim->n == 2 ? mi_doubles(lim) : NULL;
    if (!v || !mi_isfinite(v[0]) || !mi_isfinite(v[1]) || !(v[1] > 0) || v[0] != -v[1]) mi_input_error("limits", NULL, "`limits` must be NULL or c(-u, u), with u > 0.");
    u = v[1];
  }
  if (!IS_NULL(basis) && !IS_NULL(tree) && pl_flag(tree) != 0) mi_input_error(NULL, NULL, "Give `basis` or `tree`, not both.");

  // The table, and the tree's partition, whose errors come before the pseudocount's message.
  mi_cut_tree_t cut;
  mi_log_ratio_table(&f, "log_ratio", "a log ratio", WHAT);
  tree = f.tree_node;
  int            by_tree  = IS_NULL(basis) && !IS_NULL(tree) && pl_flag(tree) != 0, D = mi_n_features(&f), nb = D - 1, n = mi_n_samples(&f);
  const mi_node *features = mi_table_names(&f.counts, 3 - f.margin);
  const char *const *own  = features ? features->v.s : NULL;
  if (by_tree) mi_cut_tree(tree, own, D, &cut);
  double pc = mi_log_ratio_pseudocount(&f, WHAT);

  memset(&p, 0, sizeof(p));
  p.D       = D;
  p.nb      = nb;
  p.feature = numbered("", D);
  if (!IS_NULL(basis)) {
    const char *const *rows, *const *cols = NULL;
    int     partition;
    double *b = mi_basis_read(basis, D, own, &rows, &cols, &partition);
    if (!partition) mi_input_error("basis", NULL, "`basis` must be a sequential binary partition (a matrix of 1, -1 and 0): an orthonormal basis has no tree to draw.");
    for (size_t k = 0; k < (size_t) nb * (size_t) D; k++) b[k] = b[k] > 0 ? 1 : b[k] < 0 ? -1 : 0;
    p.sbp     = b;
    p.how     = "given";
    p.balance = numbered("b", nb);
    for (int r = 0; rows && r < nb; r++) p.balance[r] = rows[r];
    if (cols) own = cols;
  }
  else if (by_tree) {
    mi_cut_tree_warn(&f, &cut);
    const mi_node *phylo = mi_cut_tree_node(tree, &cut, D, features), *edge = mi_node_get(phylo, "edge");
    int           *child = mi_int_alloc(2 * (size_t) nb), *seen = mi_int_alloc((size_t) nb), E = 2 * nb;
    memset(seen, 0, (size_t) nb * sizeof(int));
    for (int e = 0; e < E; e++) { int r = edge->v.i[e] - D - 1; child[2 * r + seen[r]++] = edge->v.i[E + e]; }
    p.how     = "from the tree";
    p.balance = mi_labels(mi_node_get(phylo, "node.label"));
    from_tree(&p, child);
  }
  else {
    p.how = "Ward clustering of log-ratio variances";
    by_clustering(&f, &p, pc);
  }
  for (int j = 0; own && j < D; j++) p.feature[j] = own[j] ? own[j] : "NA";
  in_preorder(&p);

  // The balances, as ilr()'s of this partition: a row per sample.
  int    *bp = mi_int_alloc((size_t) nb), *bi = mi_int_alloc((size_t) nb * (size_t) D), m = 0;
  double *bx = dt_doubles((size_t) nb * (size_t) D), *B = dt_doubles((size_t) n * (size_t) nb);
  for (int r = 0; r < nb; r++) {
    double pos = 0, neg = 0;
    bp[r] = m;
    for (int j = 0; j < D; j++) { pos += S(&p, r, j) == 1; neg += S(&p, r, j) == -1; }
    for (int j = 0; j < D; j++) if (S(&p, r, j) != 0) { bi[m] = j; bx[m++] = S(&p, r, j) * sqrt(pow(neg / pos, S(&p, r, j)) / (pos + neg)); }
  }
  bp[nb] = m;
  init_n_ptrs(10);
  log_ratio_coords(mi_table_matrix(&f.counts, f.margin), f.margin, -1, bp, bi, bx, nb, pc, f.cpus, B);
  free_all();
  if (f.margin == 2) {
    double *t = dt_doubles((size_t) n * (size_t) nb);
    for (int i = 0; i < n; i++) for (int r = 0; r < nb; r++) t[i + (size_t) r * n] = B[r + (size_t) i * nb];
    B = t;
  }

  // Their statistics by group; the one of the largest variance places the axes.
  pl_groups_t g;
  pl_look_t   look;
  fig_dev_t   dev;
  dw_samples(&f, &s);
  const mi_node *col = dw_colors(&f);
  int            grouped = dw_groups(&f, &s, 1, &g, NULL), K = 0, on = -1, n_one = 0, *at = mi_int_alloc((size_t) n);
  memset(&dev, 0, sizeof(dev));
  if (grouped) { pl_used(&g, NULL, n); pl_look(&g, n, col, NULL, &dev, &look); }
  stats_t     *st  = (stats_t *) mi_alloc((size_t) (grouped ? g.n_levels : 1) + 1, sizeof(stats_t));
  const char **one = pl_words(grouped ? g.n_levels : 1);
  for (int k = 0; k < (grouped ? g.n_levels : 1); k++) {
    int c = 0;
    for (int i = 0; i < n; i++) if (!grouped || g.code[i] == k) at[c++] = i;
    if (!c) continue;
    group_stats(B, n, nb, at, c, &st[K]);
    st[K].name  = grouped ? (g.levels[k] ? g.levels[k] : "NA") : NULL;
    st[K].color = grouped ? look.pal[k] : col ? fig_colors(mi_take(col, (const int[]) { 0 }, 1), "col")->v.s[0] : NULL;
    if (c < 2) one[n_one++] = mi_text("\"%s\"", st[K].name ? st[K].name : "NA");
    else if (on < 0 || st[K].total > st[on].total) on = K;
    K++;
  }
  if (on < 0) mi_input_error(NULL, NULL, grouped ? "A CoDa-dendrogram needs a group of at least 2 samples." : "A CoDa-dendrogram needs at least 2 samples.");
  if (n_one) {
    const char *all = one[0];
    for (int k = 1; k < n_one; k++) all = mi_text("%s, %s", all, one[k]);
    mi_warning("%s %s one sample: no variance or box plot is drawn for %s.", all, n_one == 1 ? "has" : "have", n_one == 1 ? "it" : "them");
  }
  if (!lim) {
    double most = 0;
    for (int k = 0; k < K; k++) for (int r = 0; r < nb; r++) most = fmax(most, fmax(fabs(st[k].q[5 * r]), fabs(st[k].q[5 * r + 4])));
    int     ticks;
    double *tick = most > 0 ? fig_pretty(0, most, 5, &ticks) : NULL;
    u = tick ? tick[ticks - 1] : 1;
  }
  layout_t l;
  lay_out(&p, &st[on], u, &l);

  // The table: a row per balance and group.
  size_t   R    = (size_t) nb * (size_t) K;
  mi_pool *pool = mi_result_pool();
  static const char *const QS[] = { "q05", "q25", "q50", "q75", "q95" };
  mi_node *text[4], *size = mi_node_new(pool, MI_T_INTEGER, R), *v[10];
  for (int k = 0; k < 4; k++)  text[k] = mi_node_new(pool, MI_T_STRING, R);
  for (int k = 0; k < 10; k++) v[k]    = mi_node_new(pool, MI_T_DOUBLE, R);
  for (int r = 0; r < nb; r++) {
    const char *name[3] = { mi_pool_string(pool, p.balance[r]), mi_pool_string(pool, names_of(&p, r, 1)), mi_pool_string(pool, names_of(&p, r, -1)) };
    for (int k = 0; k < K; k++) {
      size_t i  = (size_t) r * (size_t) K + (size_t) k;
      double on_axis = l.lo[r] + along(st[k].mean[r], u) * (l.hi[r] - l.lo[r]);
      for (int c = 0; c < 3; c++) text[c]->v.s[i] = name[c];
      text[3]->v.s[i] = mi_pool_string(pool, st[k].name);
      size->v.i[i]    = st[k].n;
      v[0]->v.d[i]    = st[k].mean[r];
      v[1]->v.d[i]    = st[k].var[r];
      v[2]->v.d[i]    = st[k].n > 1 ? st[k].var[r] / st[k].total : MI_NA_REAL;
      for (int c = 0; c < 5; c++) v[3 + c]->v.d[i] = st[k].q[5 * r + c];
      v[8]->v.d[i]    = horiz ? l.h[r] : on_axis;
      v[9]->v.d[i]    = horiz ? on_axis : l.h[r];
    }
  }
  mi_node *out = mi_df_new((int) R);
  mi_df_add(out, "balance",     text[0]);
  mi_df_add(out, "numerator",   text[1]);
  mi_df_add(out, "denominator", text[2]);
  mi_df_add(out, "group",       text[3]);
  mi_df_add(out, "n",           size);
  mi_df_add(out, "mean",        v[0]);
  mi_df_add(out, "var",         v[1]);
  mi_df_add(out, "var_prop",    v[2]);
  for (int c = 0; c < 5; c++) mi_df_add(out, QS[c], v[3 + c]);
  mi_df_add(out, "x",           v[8]);
  mi_df_add(out, "y",           v[9]);
  const double limits[2] = { -u, u };
  mi_set(out, "sbp",          mi_matrix(p.sbp, nb, D, mi_strings(p.balance, nb), mi_strings(p.feature, D)));
  mi_set(out, "limits",       dt_nums(limits, 2));
  mi_set(out, "layout_group", mi_string(st[on].name));
  mi_set(out, "pseudocount",  mi_dbl(pc));

  // What is drawn.
  mi_node *levels = mi_node_new(pool, MI_T_LIST, (size_t) K);
  for (int k = 0; k < K; k++)
    levels->v.list[k] = mi_list(6, "n", mi_int(st[k].n), "mean", dt_nums(st[k].mean, (size_t) nb), "var", dt_nums(st[k].var, (size_t) nb), "q", mi_matrix(st[k].q, 5, nb, NULL, NULL),
                                "name", mi_string(st[k].name), "color", mi_string(st[k].color));
  mi_node *drawn = mi_list(16, "leaf", dt_nums(l.leaf, (size_t) D), "lo", dt_nums(l.lo, (size_t) nb), "hi", dt_nums(l.hi, (size_t) nb), "h", dt_nums(l.h, (size_t) nb), "under", dt_nums(l.under, (size_t) D),
    "total", mi_dbl(l.total), "features", mi_strings(p.feature, D), "labels", mi_dbl(labels), "horiz", mi_flag(horiz), "boxes", mi_flag(boxes), "limit", mi_dbl(u), "how", mi_string(p.how),
    "on", mi_int(on + 1), "grouped", mi_flag(grouped), "by", grouped && g.title ? mi_string(g.title) : NULL, "levels", levels);
  return dw_figure(out, drawn, "balances", "dendrogram", dw_args(&f, "legend"));
}

static const mi_arg_t ARGS_DENDROGRAM[] = {
  MI_ARG("counts"), MI_ARG_NULL("basis"), MI_ARG_NULL("tree"), MI_ARG_NULL("groups"), MI_ARG_NULL("data"), MI_ARG_INT("margin", 1), MI_ARG_STR("pseudocount", "auto"), MI_ARG_NULL("limits"),
  MI_ARG_CHOICES("type", "boxplot mean"), MI_ARG_LGL("horiz", 1), MI_ARG_LGL("labels", 1), MI_ARG_STR("legend", "right"), MI_ARG_NULL("col"), MI_ARG_CPUS, MI_ARG("..."), MI_ARGS_END };

const mi_fn_t FNS_DENDROGRAM[] = {
  { "coda_dendrogram", run_coda_dendrogram, ARGS_DENDROGRAM },
  { NULL, NULL, NULL }
};
