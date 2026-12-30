// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Robust Aitchison PCA by name (plans/core_call.md, "Family B11, as built"):
// rpca(), rpca_phylo(), rpca_joint() and ctf(). Ported from mieco's own R code
// (MIT, the owner's), R/rpca.r, R/rpca_phylo.r, R/rpca_joint.r and R/ctf.r,
// whose functions are named here. They follow gemelli 0.0.13, Copyright (c) 2019,
// Cameron Martino, under the BSD-3 license that rpca.c, rpca_joint.c,
// rpca_phylo.c and ctf.c, whose numbers these are, give.

#include "ord.h"
#include "assoc.h"
#include "call.h"
#include "call_tables.h"
#include "stats.h"
#include "eco.h"
#include "rpca.h"
#include "rpca_joint.h"
#include "rpca_phylo.h"
#include "ctf.h"
#include "study_keys.h"

#define SQRT_EPS  1.4901161193847656e-08   // sqrt(.Machine$double.eps)
#define STEP_SIZE 1e4                      // OptSpace's, as gemelli has it.

static double *doubles (size_t n) { return (double *) mi_alloc(n + 1, sizeof(double)); }
static int    *ints    (size_t n) { return (int *) mi_alloc(n + 1, sizeof(int)); }
static double *cells   (int n, int p) { return doubles((size_t) n * (size_t) p); }
static const char **strings (size_t n) { return (const char **) mi_alloc(n + 1, sizeof(char *)); }
static const char *text_or_na (const char *s) { return s ? s : "NA"; }


//======================================================
// What they share.
//======================================================

// The arguments that all four have, in the order that all check them in.
typedef struct { int k, max_iters, more; double tol, msc, mfc, mff; } settings_t;

static int whole_million (const mi_frame_t *f, const char *arg) {
  return (int) mi_ord_arg(f, arg, mi_text("`%s` must be a whole number from 1 to 1000000.", arg), 1, 1, 1e6);
}

static void read_filters (const mi_frame_t *f, settings_t *s) {
  s->msc = mi_ord_arg(f, "min_sample_count",      "`min_sample_count` must be a number of at least 0.",           0, 0, INFINITY);
  s->mfc = mi_ord_arg(f, "min_feature_count",     "`min_feature_count` must be a number of at least 0.",          0, 0, INFINITY);
  s->mff = mi_ord_arg(f, "min_feature_frequency", "`min_feature_frequency` must be a number from 0 to 100.", 0, 0, 100);
}

static double read_tol (const mi_frame_t *f) { return mi_ord_arg(f, "tol", "`tol` must be a number of at least 0.", 0, 0, INFINITY); }

static int read_k (const mi_frame_t *f) { return (int) mi_ord_arg(f, "n_axes", "`n_axes` must be a whole number from 1 to 10.", 1, 1, 10); }

// rpca_list(): "a, b, c, d, e, ... (n more)".
static const char *some_of (const char *const *x, int n) {
  const char *s = "";
  for (int k = 0; k < n && k < 5; k++) s = mi_text("%s%s%s", s, k ? ", " : "", text_or_na(x[k]));
  return n > 5 ? mi_text("%s, ... (%d more)", s, n - 5) : s;
}

static const char *const *names_at (const char *const *names, const int *at, int n) {
  const char **s = strings((size_t) n);
  for (int k = 0; k < n; k++) s[k] = names[at[k]];
  return s;
}

static void say_single (const char *table, const char *const *names, const int *at, int n) {
  if (n) mi_warning("%s%d sample(s) with a single non-zero feature removed (their robust clr is 0, which carries no information): %s", table, n, some_of(names_at(names, at, n), n));
}

// rpca_keep_axes(): how many of the k axes, whose variances these are, are above
// the rounding errors, and which.
static int keep_axes (const double *s2, int k, double ss, char *keep) {
  double low = SQRT_EPS * (s2[0] > ss ? s2[0] : ss);
  int    m   = 0;
  for (int j = 0; j < k; j++) m += keep[j] = s2[j] > low;
  if (!m) mi_input_error(NULL, NULL, "There is no variation to ordinate: after the robust clr transform, all samples are the same (to within rounding error).");
  if (m < k) mi_axes_warning(m, k);
  return m;
}

// Euclidean distances of n samples (values `v`), as an attribute of the result.
static mi_node *distances (const mi_frame_t *f, const double *U, int n, int r, const mi_node *labels, const char *method, const char *title) {
  static const char *const KIND[] = { "dist", NULL };
  mi_node *d = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) n * (size_t) (n - 1) / 2);
  rpca_dists(U, n, r, f->cpus, d->v.d);
  mi_set(d, "Size",   mi_int(n));
  mi_set(d, "Labels", mi_result_node(labels));
  mi_set(d, "Diag",   mi_flag(0));
  mi_set(d, "Upper",  mi_flag(0));
  mi_set(d, "method", mi_string(method));
  mi_stamp_t s = { KIND, KIND, title, NULL, NULL, NULL };
  mi_stamp(f, d, &s);
  return d;
}

// The ordination: its scores (n x k) and loadings (p x k), of which the axes in
// `keep` stay, with eig = s^2 / denom.
static mi_node *ordination (const char *method, const char *prefix, double *scores, int n, const mi_node *samples, double *load, int p, const mi_node *features,
                            const double *s2, int k, const char *keep, int m, double denom, mi_node **loadings) {
  double         total = mi_sum(s2, (size_t) k, 0), *eig = doubles((size_t) k), *prop = doubles((size_t) k);
  const mi_node *axes  = mi_axis_names(prefix, m);
  for (int j = 0; j < k; j++) { eig[j] = s2[j] / denom; prop[j] = s2[j] / total; }
  mi_keep_columns(scores, n, keep, k);
  mi_keep_columns(load,   p, keep, k);
  mi_keep_columns(eig,    1, keep, k);
  mi_keep_columns(prop,   1, keep, k);
  mi_node *x = mi_ord_new(method, scores, n, m, samples, axes, eig, prop);
  mi_set(x, "trace",    mi_dbl(total / denom));
  *loadings = mi_named_matrix(load, p, m, features, axes);
  mi_set(x, "loadings", *loadings);
  return x;
}

// A plot more than its kind has: `m$plots <- c(m$plots, 'curve')`.
static void add_curve (mi_node *x) {
  mi_node       *info  = mi_node_attr(x, ".mieco");
  const mi_node *names = mi_node_attr(info, "names");
  for (size_t k = 0; k < info->n; k++) if (names->v.s[k] && strcmp(names->v.s[k], "plots") == 0) {
    const mi_node *was = info->v.list[k];
    const char   **s   = strings(was->n + 2);
    for (size_t j = 0; j < was->n; j++) s[j] = was->v.s[j];
    s[was->n]        = "curve";
    info->v.list[k] = mi_strings(s, (int) was->n + 1);
  }
}


//======================================================
// rpca() (R/rpca.r).
//======================================================

// rpca_finish(): from the filtered table of n samples and p features, the fit's
// result. mi_ord_end() is the caller's.
static mi_node *finish (const mi_frame_t *f, const rpca_fit_t *fit, int k, const char *method, const mi_node *samples, const mi_node *features, const char *what, int want_dm) {

  int n = fit->n, p = fit->m, r = fit->r;
  if (!fit->lz_conv) mi_warning("OptSpace's initial SVD did not converge; results may differ from gemelli's."); // # nocov
  if (r < k) mi_warning("`n_axes` reduced to %d: at most one less than the number of samples and of %s (%d and %d after filtering).", r, what, n, p);
  char    *keep = (char *) mi_alloc((size_t) r + 1, 1);
  int      m    = keep_axes(fit->eig, r, fit->ss, keep), phylo = strcmp(method, "rpca_phylo") == 0;
  mi_node *dm   = want_dm ? distances(f, fit->u, n, r, samples, method, phylo ? "Phylogenetic Robust Aitchison Distance" : "Robust Aitchison Distance (RPCA)") : NULL, *load;
  mi_node *x    = ordination(method, "RPCA", fit->scores, n, samples, fit->loadings, p, features, fit->eig, r, keep, m, n - 1, &load);
  mi_set(x, "cost",    mi_numbers(fit->cost, fit->n_iters + 1, NULL));
  mi_set(x, "n_iters", mi_int(fit->n_iters));
  mi_set(x, "dm",      dm);
  return x;
}

static mi_node *run_rpca (const mi_node *args) {

  mi_frame_t   f;
  mi_dims_t    d;
  settings_t   s;
  rpca_table_t tab;
  rpca_fit_t   fit;
  mi_frame_begin(&f, "rpca", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  mi_check_arg(&f, "counts");
  mi_check_arg(&f, "margin");
  mi_check_arg(&f, "cpus");
  s.k         = read_k(&f);
  s.max_iters = whole_million(&f, "max_iters");
  s.tol       = read_tol(&f);
  read_filters(&f, &s);
  int want_dm = mi_flag_arg(&f, "distances");
  mi_dims_read(&f, &d);
  const char *const *sams = mi_names_or_numbers(d.samples, d.n), *const *feats = mi_names_or_numbers(d.features, d.p);

  init_n_ptrs(10);
  rpca_table(mi_table_matrix(&f.counts, f.margin), s.k, s.msc, s.mfc, s.mff, f.cpus, &tab);   // (Frees the table.)
  rpca_fit(tab.n, tab.m, tab.rpos, tab.ridx, tab.rval, tab.r, s.max_iters, s.tol, 0, STEP_SIZE, f.cpus,
           "There is no variation to ordinate: every sample's non-zero counts are equal.", &fit);
  say_single("", sams, tab.single, tab.n_single);

  mi_node *x = finish(&f, &fit, s.k, "rpca", mi_strings(names_at(sams, tab.samples, tab.n), tab.n), mi_strings(names_at(feats, tab.features, tab.m), tab.m), "features", want_dm);
  mi_ord_end(&f, x, NULL, NULL);
  return x;
}


//======================================================
// rpca_phylo() (R/rpca_phylo.r).
//======================================================

// rpca_node_counts(): samples by nodes, a dgCMatrix.
static mi_node *node_counts (const rpca_nodes_t *t, const mi_node *samples, const mi_node *nodes) {
  int      n = t->n, K = t->K, nnz = t->nc_pos[n], dims[2] = { n, K }, *to = ints((size_t) K + 1);
  mi_node *i = mi_node_new(mi_result_pool(), MI_T_INTEGER, (size_t) nnz), *p = mi_node_new(mi_result_pool(), MI_T_INTEGER, (size_t) K + 1), *x = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) nnz);
  memset(p->v.i, 0, ((size_t) K + 1) * sizeof(int));
  for (int e = 0; e < nnz; e++) p->v.i[t->nc_idx[e] + 1]++;
  for (int c = 0; c < K; c++) { p->v.i[c + 1] += p->v.i[c]; to[c] = p->v.i[c]; }
  for (int k = 0; k < n; k++) for (int e = t->nc_pos[k]; e < t->nc_pos[k + 1]; e++) { int at = to[t->nc_idx[e]]++; i->v.i[at] = k; x->v.d[at] = t->nc_val[e]; }
  mi_node *out = mi_list(5, "i", i, "p", p, "x", x, "Dim", mi_ints(dims, 2), "Dimnames", mi_two_names(samples, nodes));
  mi_set(out, "class", mi_string("dgCMatrix"));
  return out;
}

// rpca_tree()
static mi_node *tree_used (const rpca_nodes_t *t, const char *const *nodes) {

  int          K = t->K, tips = 0, E = K - 1, dim[2] = { K - 1, 2 };
  const char **label = strings((size_t) K);
  for (int c = 0; c < K; c++) { tips += t->node_tip[c] > 0; label[c] = nodes[t->phy_col[c] - 1]; }
  mi_node *edge = mi_ints(t->phy_edge, 2 * E), *len = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) E);
  mi_set(edge, "dim", mi_ints(dim, 2));
  for (int e = 0; e < E; e++) len->v.d[e] = t->node_len[t->phy_col[t->phy_edge[e + E] - 1] - 1];
  double   root = t->node_len[K - 1];   // The root is the last column.
  mi_node *phy  = root > 0
    ? mi_list(6, "edge", edge, "edge.length", len, "Nnode", mi_int(K - tips), "tip.label", mi_strings(label, tips), "node.label", mi_strings(label + tips, K - tips), "root.edge", mi_dbl(root))
    : mi_list(5, "edge", edge, "edge.length", len, "Nnode", mi_int(K - tips), "tip.label", mi_strings(label, tips), "node.label", mi_strings(label + tips, K - tips));
  mi_set(phy, "class", mi_string("phylo"));
  mi_set(phy, "order", mi_string("cladewise"));
  return phy;
}

static mi_node *run_rpca_phylo (const mi_node *args) {

  static const char *const ORDER[] = { "counts", "margin", "tree", "cpus" };
  mi_frame_t   f;
  mi_dims_t    d;
  settings_t   s;
  rpca_tree_t  tree;
  rpca_nodes_t tab;
  rpca_fit_t   fit;
  mi_frame_begin(&f, "rpca_phylo", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  for (int a = 0; a < 4; a++) mi_check_arg(&f, ORDER[a]);
  mi_warn_unrooted(&f);
  s.k         = read_k(&f);
  s.max_iters = whole_million(&f, "max_iters");
  s.tol       = read_tol(&f);
  read_filters(&f, &s);
  int min_depth = (int) mi_ord_arg(&f, "min_depth", "`min_depth` must be a whole number of at least 0.", 1, 0, INFINITY);
  int want_dm   = mi_flag_arg(&f, "distances"), want_nc = mi_flag_arg(&f, "node_counts");
  mi_dims_read(&f, &d);
  const char *const *sams = mi_names_or_numbers(d.samples, d.n);

  const mi_node *re   = mi_node_get(f.tree_node, "root.edge");
  double         root = !re || re->type == MI_T_NULL ? 0 : !re->n || !mi_doubles(re) ? MI_NA_REAL : mi_doubles(re)[0];
  rpca_phylo_tree(f.tree.edge, f.tree.length, f.tree.n_edges, f.tree.n_nodes, root, &tree);
  init_n_ptrs(10);
  rpca_phylo_table(mi_table_by_tip(&f.counts, f.margin, &f.tree), &tree, s.k, s.msc, s.mfc, s.mff, min_depth, want_nc, f.cpus, &tab);
  rpca_fit(tab.n, tab.K, tab.rpos, tab.ridx, tab.rval, tab.r, s.max_iters, s.tol, 0, STEP_SIZE, f.cpus,
           "There is no variation to ordinate: within each sample, every node's count times branch length is the same.", &fit);

  // The nodes' names: the tips' labels, and n<id> (from 0) for the others.
  const char **node = strings((size_t) tab.K);
  for (int c = 0; c < tab.K; c++) node[c] = tab.node_tip[c] > 0 ? f.tree.tips[tab.node_tip[c] - 1] : mi_text("n%d", c);
  const mi_node *samples = mi_strings(names_at(sams, tab.samples, tab.n), tab.n), *nodes = mi_strings(node, tab.K);
  mi_node       *nc = want_nc ? node_counts(&tab, samples, nodes) : NULL;
  mi_node       *x  = finish(&f, &fit, s.k, "rpca_phylo", samples, nodes, "tree nodes", want_dm);
  mi_set(x, "tree",        tree_used(&tab, node));
  mi_set(x, "node_counts", nc);
  mi_ord_end(&f, x, NULL, NULL);
  return x;
}


//======================================================
// rpca_joint() (R/rpca_joint.r): its tables
// (rpca_joint_tables()).
//======================================================
typedef struct {
  mi_table_t         table;
  int                margin, n, p;
  const char *const *samples;    // Or NULL.
  const char       **features;
  double            *x;          // With `norm` "none": the values, n x p.
  // rpca_joint_read()'s and the first filter's arguments.
  const mi_node     *counts, *margin_arg;
  const char        *name;
  int                none, cpus;
  const settings_t  *s;
  rj_table_t         pass[2];
  int               *single, n_single;
} block_t;

typedef struct {
  int                Q, n, m;
  const char *const *samples;     // The n samples used, all samples', and those
  const char       **features;    // of the first table.
  int               *table;       // Each feature's.
  const char       **names;
  rj_in_t           *in;
  const char *const *all, *const *first;
  int                n_all, n0_first;
} tables_t;

// `run`, whose error says which table it is of.
static void of_table (void (*run)(void *arg), block_t *b) {
  mi_outcome_t o;
  int status = mi_try(run, b, &o);
  mi_outcome_say(&o);
  if (status == MI_OK) return;
  const char *text = mi_text("Table \"%s\": %s", b->name, o.error.text);
  if (status != MI_INPUT_ERROR) mi_input_error("counts", NULL, "%s", text);
  o.error.text = text;
  o.error.arg  = "counts";
  mi_raise(&o.error);
}

// as.matrix() of the table as numbers, its samples in rows.
static double *all_values (const block_t *b) {

  const mi_table_t *t = &b->table;
  const mi_node    *v = t->values;
  if (!mi_is_numeric(v)) mi_input_error("counts", NULL, "`counts` must be numeric.");
  int     nr = t->n_rows, nc = t->n_cols, by_row = b->margin == 1;
  size_t  n  = (size_t) b->n;
  double *x  = cells(b->n, b->p);
  const double *y = mi_doubles(v);
  #define CELL(r, c) x[by_row ? (size_t) (r) + n * (size_t) (c) : (size_t) (c) + n * (size_t) (r)]
  if (t->form == MI_TABLE_DENSE) { for (int c = 0; c < nc; c++) for (int r = 0; r < nr; r++) CELL(r, c) = y[(size_t) r + (size_t) nr * (size_t) c]; }
  else {
    memset(x, 0, n * (size_t) b->p * sizeof(double));
    if (t->form == MI_TABLE_CSC) { for (int c = 0; c < nc; c++) for (int e = t->p->v.i[c]; e < t->p->v.i[c + 1]; e++) CELL(t->i->v.i[e], c) = y[e]; }
    else for (size_t e = 0; e < v->n; e++) CELL(t->i->v.i[e] - t->base, t->j->v.i[e] - t->base) += y[e];
  }
  #undef CELL
  for (size_t e = 0; e < n * (size_t) b->p; e++) if (x[e] == INFINITY || x[e] == -INFINITY)
    mi_input_error("counts", NULL, "`counts` must not contain infinite values (NA marks a missing value).");
  return x;
}

// rpca_joint_read()
static void read_table (void *arg) {
  static const char *const NAMES[] = { "counts", "margin" };
  block_t   *b = (block_t *) arg;
  mi_frame_t f;
  mi_dims_t  d;
  mi_node   *args = mi_node_new(NULL, MI_T_LIST, 2);
  args->v.list[0] = (mi_node *) b->counts;
  args->v.list[1] = (mi_node *) b->margin_arg;
  mi_node_set_attr(NULL, args, "names", mi_node_wrap(NULL, MI_T_STRING, NAMES, 2));
  mi_frame_begin(&f, "rpca_joint", args);
  mi_check_arg(&f, "counts");
  mi_check_arg(&f, "margin");
  mi_dims_read(&f, &d);
  b->table    = f.counts;
  b->margin   = f.margin;
  b->n        = d.n;
  b->p        = d.p;
  b->samples  = d.samples ? d.samples->v.s : NULL;
  b->features = strings((size_t) d.p);
  for (int j = 0; j < d.p; j++) b->features[j] = d.features ? d.features->v.s[j] : mi_text("%s:%d", b->name, j + 1);
  if (b->none) b->x = all_values(b);
}

static void first_filter (void *arg) {
  block_t *b    = (block_t *) arg;
  int     *rows = ints((size_t) b->n);
  for (int i = 0; i < b->n; i++) rows[i] = i;
  init_n_ptrs(10);
  rpca_joint_table(mi_table_matrix(&b->table, b->margin), rows, b->n, NULL, b->s->msc, b->s->mfc, b->s->mff, 0, b->cpus, &b->pass[0]);
}

// Names as match() has them, for which one that is missing is a value too.
static const char *const NO_NAME = "\001";
static const char *const *with_missing (const char *const *x, int n) {
  const char **s = strings((size_t) n);
  for (int k = 0; k < n; k++) s[k] = x[k] ? x[k] : NO_NAME;
  return s;
}
static const char *name_list (const char *const *x, int n) {
  const char **s = strings((size_t) n);
  for (int k = 0; k < n; k++) s[k] = x[k] == NO_NAME ? "NA" : x[k];
  return mi_name_list(s, n);
}

typedef struct { int n; const char **s; } set_t;

// unique(x), and unique(x[duplicated(x)]).
static set_t once (const char *const *x, int n, int repeated) {
  set_t u = { 0, strings((size_t) n) };
  int  *at, *seen = ints((size_t) n);
  mi_match_names(x, n, x, n, &at);
  memset(seen, 0, ((size_t) n + 1) * sizeof(int));
  for (int k = 0; k < n; k++) if (repeated ? at[k] != k && !seen[at[k]]++ : at[k] == k) u.s[u.n++] = x[k];
  return u;
}

static set_t joined (const set_t *x, int Q) {
  set_t u = { 0, NULL };
  int   n = 0;
  for (int q = 0; q < Q; q++) n += x[q].n;
  u.s = strings((size_t) n);
  for (int q = 0; q < Q; q++) for (int k = 0; k < x[q].n; k++) u.s[u.n++] = x[q].s[k];
  return u;
}

// The samples in every set, in the first's order; and the warning of the others.
static set_t shared (const set_t *x, int Q) {
  set_t s = { x[0].n, strings((size_t) x[0].n) };
  if (s.n) memcpy(s.s, x[0].s, (size_t) s.n * sizeof(char *));
  for (int q = 1; q < Q; q++) {
    int *at, m = 0;
    mi_match_names(s.s, s.n, x[q].s, x[q].n, &at);
    for (int k = 0; k < s.n; k++) if (at[k] >= 0) s.s[m++] = s.s[k];
    s.n = m;
  }
  return s;
}

static void say_dropped (const set_t *x, int Q, const set_t *s, const char *when) {
  set_t all = joined(x, Q), u = once(all.s, all.n, 0);
  int  *at, m = 0;
  mi_match_names(u.s, u.n, s->s, s->n, &at);
  for (int k = 0; k < u.n; k++) if (at[k] < 0) u.s[m++] = u.s[k] == NO_NAME ? "NA" : u.s[k];
  if (m) mi_warning("%d sample(s) not in every table removed%s: %s", m, when, some_of(u.s, m));
}

static void read_tables (mi_frame_t *f, const settings_t *s, int none, int suffix, tables_t *out) {

  const mi_node *x = mi_frame_value(f, "counts"), *names;
  if (!x || x->type != MI_T_LIST || !x->n || mi_node_inherits(x, "data.frame") || mi_node_attr(x, "dim") || mi_node_inherits(x, "simple_triplet_matrix") ||
      mi_node_inherits(x, "dgCMatrix") || mi_node_inherits(x, "dgTMatrix") || mi_node_inherits(x, "dgeMatrix"))
    mi_input_error("counts", NULL, "`counts` must be a list of count tables of the same samples.");
  int          Q  = out->Q = (int) x->n, named = 0;
  const char **tn = out->names = strings((size_t) Q);
  names = mi_node_attr(x, "names");
  for (int q = 0; q < Q; q++) {
    tn[q] = names ? names->v.s[q] : mi_text("table%d", q + 1);
    if (!tn[q] || !*tn[q]) mi_input_error("counts", NULL, "Every table in `counts` must be named (or none).");
  }
  set_t twice = once(tn, Q, 1);
  if (twice.n) mi_input_error("counts", NULL, "Table names must be unique; %s is repeated.", mi_name_list(twice.s, twice.n));

  // Each table, as the other count methods read it.
  block_t *b = (block_t *) mi_alloc((size_t) Q, sizeof(block_t));
  for (int q = 0; q < Q; q++) {
    memset(b + q, 0, sizeof(block_t));
    b[q].counts     = x->v.list[q];
    b[q].margin_arg = mi_frame_value(f, "margin");
    b[q].name       = tn[q];
    b[q].none       = none;
    b[q].cpus       = f->cpus;
    b[q].s          = s;
    of_table(read_table, b + q);
    named += b[q].samples != NULL;
  }

  // Samples are matched by name, or else by position.
  if (named && named < Q) mi_input_error("counts", NULL, "Some tables in `counts` have sample names and some don't; give every table sample names, to match them.");
  if (!named) {
    const char *all = "";
    int         differ = 0;
    for (int q = 0; q < Q; q++) { differ |= b[q].n != b[0].n; all = mi_text("%s%s%d", all, q ? ", " : "", b[q].n); }
    if (differ) mi_input_error("counts", NULL, "The tables have different numbers of samples (%s); without sample names, they must have the same samples in the same order.", all);
    for (int q = 0; q < Q; q++) b[q].samples = mi_names_or_numbers(NULL, b[q].n);
  }
  set_t *sams = (set_t *) mi_alloc((size_t) Q, sizeof(set_t)), *own = (set_t *) mi_alloc((size_t) Q, sizeof(set_t)), all, dup, bad;
  for (int q = 0; q < Q; q++) {
    b[q].samples = with_missing(b[q].samples, b[q].n);
    twice = once(b[q].samples, b[q].n, 1);
    if (twice.n) mi_input_error("counts", NULL, "Table \"%s\" has repeated sample names: %s.", tn[q], name_list(twice.s, twice.n));
    sams[q].n = b[q].n;
    sams[q].s = (const char **) b[q].samples;
  }

  // Feature names, unique over all the tables: those that several have take
  // their table's name with `shared_names = "suffix"`.
  for (int q = 0; q < Q; q++) {
    b[q].features = (const char **) with_missing(b[q].features, b[q].p);
    own[q] = once(b[q].features, b[q].p, 0);
  }
  all = joined(own, Q);
  dup = once(all.s, all.n, 1);
  for (int q = 0; q < Q; q++) {
    int *at;
    own[q].n = b[q].p;
    own[q].s = b[q].features;
    if (!dup.n || !suffix) continue;
    mi_match_names(b[q].features, b[q].p, dup.s, dup.n, &at);
    for (int j = 0; j < b[q].p; j++) if (at[j] >= 0) b[q].features[j] = mi_text("%s:%s", b[q].features[j] == NO_NAME ? "NA" : b[q].features[j], tn[q]);
  }
  all = joined(own, Q);
  bad = once(all.s, all.n, 1);
  if (bad.n) {
    int *at, others = mi_match_names(bad.s, bad.n, dup.s, dup.n, &at);
    mi_input_error("counts", NULL, "Feature names must be unique across the tables in `counts`; %s%s repeated%s.", name_list(bad.s, bad.n), bad.n == 1 ? " is" : " are",
                   others ? "" : ": with `shared_names` \"suffix\", each takes its table's name");
  }

  set_t every = joined(sams, Q);
  every         = once(every.s, every.n, 0);
  out->all      = every.s;
  out->n_all    = every.n;
  out->first    = b[0].samples;
  out->n0_first = b[0].n;
  out->in       = (rj_in_t *) mi_alloc((size_t) Q, sizeof(rj_in_t));
  int **picked  = (int **) mi_alloc((size_t) Q, sizeof(int *));
  set_t use;

  if (none) {
    use = shared(sams, Q);
    if (!use.n) mi_input_error("counts", NULL, "No sample is in every table of `counts`.");
    say_dropped(sams, Q, &use, "");
    for (int q = 0; q < Q; q++) {
      int    *row, p = b[q].p, *rpos = ints((size_t) use.n), *ridx;
      double *val, nnz = 0;
      size_t  n = (size_t) b[q].n, e = 0;
      mi_match_names(use.s, use.n, b[q].samples, b[q].n, &row);
      for (int k = 0; k < use.n; k++) for (int j = 0; j < p; j++) nnz += !mi_isnan(b[q].x[(size_t) row[k] + n * (size_t) j]);
      if (nnz > INT_MAX) mi_error("The tables have too many values."); // # nocov
      ridx = ints((size_t) nnz);
      val  = doubles((size_t) nnz);
      rpos[0] = 0;
      for (int k = 0; k < use.n; k++) {
        for (int j = 0; j < p; j++) { double v = b[q].x[(size_t) row[k] + n * (size_t) j]; if (!mi_isnan(v)) { ridx[e] = j; val[e++] = v; } }
        rpos[k + 1] = (int) e;
      }
      rj_in_t t = { use.n, p, rpos, ridx, val };
      out->in[q] = t;
      picked[q]  = ints((size_t) p);
      for (int j = 0; j < p; j++) picked[q][j] = j;
    }
  }
  else {
    // Robust clr: filter each table, keep the samples in all, and filter those
    // tables again (as gemelli, the features dropped the first time stay dropped).
    set_t *kept = (set_t *) mi_alloc((size_t) Q, sizeof(set_t)), first;
    for (int q = 0; q < Q; q++) of_table(first_filter, b + q);
    for (int q = 0; q < Q; q++) {
      kept[q].n = b[q].pass[0].n;
      kept[q].s = (const char **) names_at(b[q].samples, b[q].pass[0].samples, kept[q].n);
      b[q].single = ints(2 * (size_t) b[q].n);
      for (int k = 0; k < b[q].pass[0].n_single; k++) b[q].single[b[q].n_single++] = b[q].pass[0].single[k];
    }
    first = shared(kept, Q);
    if (!first.n) mi_input_error("counts", NULL, "No sample is in every table of `counts` after filtering.");
    say_dropped(kept, Q, &first, " (after filtering)");
    for (int q = 0; q < Q; q++) {
      int *rows, *cols = ints((size_t) b[q].p);
      memset(cols, 0, ((size_t) b[q].p + 1) * sizeof(int));
      for (int j = 0; j < b[q].pass[0].m; j++) cols[b[q].pass[0].features[j]] = 1;
      mi_match_names(first.s, first.n, b[q].samples, b[q].n, &rows);
      init_n_ptrs(10);
      rpca_joint_table(mi_table_matrix(&b[q].table, b[q].margin), rows, first.n, cols, s->msc, s->mfc, s->mff, 1, f->cpus, &b[q].pass[1]);
      kept[q].n = b[q].pass[1].n;
      kept[q].s = (const char **) names_at(first.s, b[q].pass[1].samples, kept[q].n);
      for (int k = 0; k < b[q].pass[1].n_single; k++) {
        int at = rows[b[q].pass[1].single[k]], seen = 0;
        for (int j = 0; j < b[q].pass[0].n_single; j++) seen |= b[q].single[j] == at;
        if (!seen) b[q].single[b[q].n_single++] = at;
      }
    }
    use = shared(kept, Q);
    for (int q = 0; q < Q; q++) {
      const char **who = strings((size_t) b[q].n);
      for (int i = 0; i < b[q].n; i++) who[i] = b[q].samples[i] == NO_NAME ? "NA" : b[q].samples[i];
      say_single(mi_text("Table \"%s\": ", tn[q]), who, b[q].single, b[q].n_single);
    }
    if (!use.n) mi_input_error("counts", NULL, "No sample is in every table of `counts` after filtering.");
    for (int q = 0; q < Q; q++) {
      const rj_table_t *t = &b[q].pass[1];
      int              *row, *rpos = ints((size_t) use.n), *ridx = ints((size_t) t->rpos[t->n]), e = 0;
      double           *val = doubles((size_t) t->rpos[t->n]);
      mi_match_names(use.s, use.n, kept[q].s, kept[q].n, &row);
      rpos[0] = 0;
      for (int k = 0; k < use.n; k++) {
        for (int c = t->rpos[row[k]]; c < t->rpos[row[k] + 1]; c++) { ridx[e] = t->ridx[c]; val[e++] = t->rval[c]; }
        rpos[k + 1] = e;
      }
      rj_in_t in = { use.n, t->m, rpos, ridx, val };
      out->in[q] = in;
      picked[q]  = t->features;
    }
  }

  double total = 0;
  for (int q = 0; q < Q; q++) total += out->in[q].m;
  if (total > INT_MAX) mi_error("The tables have too many features."); // # nocov
  out->n        = use.n;
  out->samples  = use.s;
  out->m        = 0;
  out->features = strings((size_t) total);
  out->table    = ints((size_t) total);
  for (int q = 0; q < Q; q++) for (int j = 0; j < out->in[q].m; j++) { const char *s1 = b[q].features[picked[q][j]]; out->features[out->m] = s1 == NO_NAME ? NULL : s1; out->table[out->m++] = q; }
}

// rpca_joint_test(): which of the samples used are test samples.
static int *test_of (const mi_frame_t *f, const tables_t *t, int n_test, int k) {

  const mi_node *x = mi_frame_value(f, "test_samples"), *data = mi_frame_value(f, "data");
  int            n = t->n, *test = ints((size_t) n);
  memset(test, 0, ((size_t) n + 1) * sizeof(int));

  if (IS_NULL(x)) {
    if (n_test >= n) mi_input_error("n_test_samples", NULL, "`n_test_samples` (%d) must be less than the number of samples used (%d).", n_test, n);
    if (!n_test) return test;
    // gemelli's rule: rpca() of the first table, its samples sorted by the first
    // axis, and those at round(linspace(0, n - 1, n_test)).
    const rj_in_t *t1 = &t->in[0];
    int            kk = k < n - 1 ? k : n - 1, *all = ints((size_t) n), *rpos, *ridx, *o = ints((size_t) n);
    double        *rval;
    rpca_fit_t     fit;
    if (kk > t1->m - 1) kk = t1->m - 1;
    if (kk < 1) mi_input_error("n_test_samples", NULL, "The first table has too few features to choose test samples by.");
    for (int i = 0; i < n; i++) all[i] = i;
    rj_rows(t1, all, n, 0, &rpos, &ridx, &rval);
    rpca_fit(n, t1->m, rpos, ridx, rval, kk, 5, 1e-5, 0, STEP_SIZE, f->cpus,
             "There is no variation in the first table to choose test samples by: every sample's non-zero counts are equal.", &fit);
    // (Samples at one place on it but for rounding are in the input's order.)
    double *at = (double *) mi_alloc(2 * (size_t) n, sizeof(double)), top = 0;
    for (int i = 0; i < n; i++) { at[i] = fit.scores[i]; top = fmax(top, fabs(at[i])); }
    mi_snap(at, n, 1e-9 * top, at + n);
    mi_key_t key = { at, NULL, 0 };
    mi_order(&key, 1, n, o, ints((size_t) n));
    double by = n_test > 1 ? (double) (n - 1) / (n_test - 1) : 0;
    for (int i = 0; i < n_test; i++) test[o[n_test == 1 ? 0 : i == n_test - 1 ? n - 1 : (int) rint(i * by)]] = 1;
    return test;
  }

  // A column of `data`.
  int text = x->type == MI_T_STRING && !mi_node_inherits(x, "factor");
  if (text && x->n == 1 && x->v.s[0] && !IS_NULL(data) && data->type == MI_T_LIST && !mi_node_attr(data, "dim") && mi_node_get(data, x->v.s[0])) {
    mi_data_t        d;
    mi_formula_err_t err = { 0 };
    int             *at, m = 0;
    if (mi_data_read(data, &d, &err)) mi_formula_raise(&err);
    if (mi_node_attr(d.node, "row.names") && mi_node_attr(d.node, "row.names")->type == MI_T_STRING) {
      if (mi_match_rows(t->samples, n, d.rows, d.n, "`counts`", "`data`", "row", &at, &err)) mi_formula_raise(&err);
    }
    else {
      int *of, *row;
      if (mi_match_rows(NULL, t->n0_first, NULL, d.n, "the first table of `counts`", "`data`", "row", &row, &err)) mi_formula_raise(&err);
      mi_match_names(t->samples, n, t->first, t->n0_first, &of);
      at = ints((size_t) n);
      for (int i = 0; i < n; i++) at[i] = row[of[i]];
    }
    const char **v = mi_labels(mi_take(mi_data_column(d.node, x->v.s[0]), at, n)), **bad = strings((size_t) n);
    for (int i = 0; i < n; i++) {
      test[i] = v[i] && strcmp(v[i], "test") == 0;
      if (!test[i] && !(v[i] && strcmp(v[i], "train") == 0)) bad[m++] = t->samples[i];
    }
    if (m) mi_input_error("test_samples", NULL, "Column \"%s\" of `data` must hold \"train\" or \"test\" for every sample; %s %s.", x->v.s[0], name_list(bad, m),
                          m == 1 ? "has another value" : "have other values");
    return test;
  }

  if (x->type == MI_T_LOGICAL) {
    int ok = x->n == (size_t) n;
    for (int i = 0; ok && i < n; i++) { test[i] = x->v.i[i]; ok = test[i] != MI_NA_INT; }
    if (!ok) mi_input_error("test_samples", NULL, "A logical `test_samples` must have one value (TRUE or FALSE) for each of the %d samples used.", n);
    return test;
  }

  if (text || mi_node_inherits(x, "factor")) {
    const char **v = mi_labels(x);
    int         *at, m = 0;
    for (size_t j = 0; j < x->n; j++) if (!v[j]) mi_input_error("test_samples", NULL, "`test_samples` must not contain NA.");
    set_t u = once(v, (int) x->n, 0);
    const char **gone = strings((size_t) u.n);
    if (mi_match_names(u.s, u.n, t->all, t->n_all, &at)) {
      for (int j = 0; j < u.n; j++) if (at[j] < 0) gone[m++] = u.s[j];
      mi_condition_t c = { mi_text("`test_samples` names %s, which %s of `counts`%s.", mi_name_list(gone, m), m == 1 ? "is not a sample" : "are not samples",
                                   x->n == 1 && IS_NULL(data) ? " (or a column of `data`, which is not given)" : ""), NULL, "test_samples", mi_strings(gone, m), NULL, 0, 0 };
      mi_raise(&c);
    }
    if (mi_match_names(u.s, u.n, t->samples, n, &at)) {
      for (int j = 0; j < u.n; j++) if (at[j] < 0) gone[m++] = u.s[j];
      mi_warning("%d of `test_samples` not among the samples used (removed by the filters or not in every table): %s", m, some_of(gone, m));
    }
    mi_match_names(t->samples, n, v, (int) x->n, &at);
    for (int i = 0; i < n; i++) test[i] = at[i] >= 0;
    return test;
  }
  mi_input_error("test_samples", NULL, "`test_samples` must be sample names, a logical vector over the samples, or the name of a column of `data`.");
}

static int one_word (const mi_frame_t *f, const char *arg, const char *a, const char *b, const char *msg) {
  const mi_node *x = mi_frame_value(f, arg);
  const char    *s = x && x->type == MI_T_STRING && !mi_node_inherits(x, "factor") && x->n == 1 ? x->v.s[0] : NULL;
  if (!s || (strcmp(s, a) != 0 && strcmp(s, b) != 0)) mi_input_error(arg, NULL, "%s", msg);
  return strcmp(s, b) == 0;
}

static mi_node *run_rpca_joint (const mi_node *args) {

  mi_frame_t f;
  settings_t s;
  tables_t   t;
  mi_frame_begin(&f, "rpca_joint", args);
  mi_step_tables(&f, "counts", "table");
  mi_check_arg(&f, "margin");
  mi_check_arg(&f, "cpus");
  s.k         = read_k(&f);
  s.max_iters = whole_million(&f, "max_iters");
  int n_test  = (int) mi_ord_arg(&f, "n_test_samples", "`n_test_samples` must be a whole number of at least 0.", 1, 0, INFINITY);
  read_filters(&f, &s);
  int none    = one_word(&f, "norm", "rclr", "none", "`norm` must be \"rclr\" or \"none\"."), suffix = one_word(&f, "shared_names", "error", "suffix", "`shared_names` must be \"error\" or \"suffix\".");
  int want_dm = mi_flag_arg(&f, "distances");
  read_tables(&f, &s, none, suffix, &t);

  int  n = t.n, m = t.m, tr = 0, least = t.in[0].m, *test = test_of(&f, &t, n_test, s.k);
  for (int i = 0; i < n; i++) tr += !test[i];
  if (tr < 2)
    mi_input_error(IS_NULL(mi_frame_value(&f, "test_samples")) ? "n_test_samples" : "test_samples", NULL, "There must be at least 2 training samples; %d of the %d samples are test samples.", n - tr, n);
  for (int q = 1; q < t.Q; q++) if (t.in[q].m < least) least = t.in[q].m;
  int r = s.k;
  if (r > tr - 1)    r = tr - 1;
  if (r > least - 1) r = least - 1;
  if (r < 1) mi_input_error("counts", NULL, "Every table in `counts` must have at least 2 features (after filtering).");
  if (r < s.k) mi_warning("`n_axes` reduced to %d: at most one less than the number of training samples (%d) and of features in the smallest table (%d).", r, tr, least);

  rj_fit_t fit;
  memset(&fit, 0, sizeof(fit));
  fit.scores    = cells(n, r);
  fit.loadings  = cells(m, r);
  fit.eig       = doubles((size_t) r);
  fit.cv        = doubles((size_t) s.max_iters);
  fit.cv_sd     = doubles((size_t) s.max_iters);
  fit.cv_tables = cells(t.Q, s.max_iters);
  rpca_joint_fit(t.in, t.Q, test, n, r, s.max_iters, STEP_SIZE, 0, f.cpus, &fit);
  if (!fit.lz_conv) mi_warning("OptSpace's initial SVD did not converge; results may differ from gemelli's."); // # nocov

  // The model's scale is not the data's (gemelli normalizes S at every iteration),
  // so rounding-error axes are judged against the first alone.
  char           *keep = (char *) mi_alloc((size_t) r + 1, 1);
  int             kept = keep_axes(fit.eig, r, 0, keep);
  const char    **sams = strings((size_t) n);
  for (int i = 0; i < n; i++) sams[i] = t.samples[i] == NO_NAME ? NULL : t.samples[i];
  const mi_node *samples = mi_strings(sams, n);
  mi_node       *dm = want_dm ? distances(&f, fit.gemelli, n, r, samples, "rpca_joint", "Joint Robust Aitchison Distance (Joint-RPCA)") : NULL, *load, *is, *cv, *it, *col[2];
  mi_node       *x  = ordination("rpca_joint", "RPCA", fit.scores, n, samples, fit.loadings, m, mi_strings(t.features, m), fit.eig, r, keep, kept, tr - 1, &load);
  mi_factor_t    g  = { m, t.table, t.Q, t.names, 0, NULL, -1 };
  mi_set(load, "table", mi_factor_node(&g));
  is = mi_node_new(mi_result_pool(), MI_T_LOGICAL, (size_t) n);
  for (int i = 0; i < n; i++) is->v.i[i] = test[i];
  mi_set(x, "test", is);
  cv = mi_df_new(s.max_iters);
  it = mi_node_new(mi_result_pool(), MI_T_INTEGER, (size_t) s.max_iters);
  for (int e = 0; e < 2; e++) col[e] = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) s.max_iters);
  for (int i = 0; i < s.max_iters; i++) {
    it->v.i[i]     = i + 1;
    col[0]->v.d[i] = mi_isfinite(fit.cv[i])    ? fit.cv[i]    : MI_NA_REAL;
    col[1]->v.d[i] = mi_isfinite(fit.cv_sd[i]) ? fit.cv_sd[i] : MI_NA_REAL;
  }
  mi_df_add(cv, "iteration", it);
  mi_df_add(cv, "mean", col[0]);
  mi_df_add(cv, "sd",   col[1]);
  mi_set(x, "cv_error", cv);
  mi_set(x, "n_iters",  mi_int(s.max_iters));
  mi_set(x, "dm",       dm);
  mi_ord_end(&f, x, NULL, NULL);
  add_curve(x);   // Its cross-validation error is a plot too.
  return x;
}


//======================================================
// ctf() (R/ctf.r).
//======================================================

// ctf_var(): the values of `subjects` or `states`, one per sample.
static const mi_node *variable (const mi_frame_t *f, const char *arg, const mi_data_t *d, const int *rows, const char *const *labels, int n) {
  const mi_node   *v = mi_frame_value(f, arg), *out;
  mi_formula_err_t err = { 0 };
  if (IS_NULL(v)) mi_input_error(arg, NULL, "`%s` is required: one value per sample, or a column name of `data`.", arg);
  if (mi_per_sample(v, arg, d, rows, labels, n, "`counts`", &out, &err)) mi_formula_raise(&err);
  if (!mi_is_atomic(out) || out->n != (size_t) n) mi_input_error(arg, NULL, "`%s` must have one value per sample.", arg);
  if (mi_node_inherits(out, "factor")) {   // droplevels()
    mi_factor_t g;
    mi_factor_read(out, arg, &g);
    out = mi_factor_node(&g);
  }
  return out;
}

// long_levels() of the values, as text, and each one's place among them: values of
// one text are the first of these.
static int levels_of (const mi_node *v, const char *arg, const char *what, int **code, const char ***levels, int *first) {
  mi_factor_t g;
  mi_groups_read(v, arg, &g);
  int K = g.n_levels, *to;
  if (K < 2) mi_input_error(arg, NULL, "CTF needs at least two %s (after filtering), but there is only one: %s.", what, mi_name_list(g.levels, K));
  mi_match_names(g.levels, K, g.levels, K, &to);
  for (int l = 0; l < K; l++) first[l] = -1;
  *code   = ints((size_t) g.n);
  *levels = g.levels;
  for (int i = 0; i < g.n; i++) {
    int l = (*code)[i] = to[g.code[i]] < 0 ? g.code[i] : to[g.code[i]];
    if (first[l] < 0) first[l] = i;
  }
  for (int l = 0; l < K; l++) if (first[l] < 0) first[l] = first[to[l]];
  return K;
}

// The places, from 0, of n totals from the smallest (or largest, then by name).
static int *places (const double *total, int n, const char *const *names) {
  double  *t = doubles((size_t) n);
  int     *o = ints((size_t) n), *p = ints((size_t) n);
  for (int j = 0; j < n; j++) t[j] = names ? -total[j] : total[j];
  mi_key_t keys[2] = { { t, NULL, 0 }, { NULL, names, 0 } };
  mi_order(keys, names ? 2 : 1, n, o, ints((size_t) n));
  for (int j = 0; j < n; j++) p[o[j]] = j;
  return p;
}

// ctf_tensor()
typedef struct {
  int          I, J, K, n, nnz, *ei, *ej, *ek, *ipos, *jpos, *kpos, *si, *ti, *state;   // state: a sample of each state
  double      *ev;
  const char **subjects, **states;
} tensor_t;

static void make_tensor (const rj_table_t *t, const mi_node *subj, const mi_node *st, const char *const *features, tensor_t *o) {

  int n = o->n = t->n, J = o->J = t->m, *first = ints((size_t) n);
  o->state = ints((size_t) n);
  int      I = o->I = levels_of(subj, "subjects", "subjects", &o->si, &o->subjects, first), K = o->K = levels_of(st, "states", "states", &o->ti, &o->states, o->state);
  // (Samples of a cell are together in `s`, in their order.)
  int     *s = ints((size_t) n), nd = 0;
  double  *cell = doubles((size_t) n);
  for (int k = 0; k < n; k++) cell[k] = (double) o->si[k] * K + o->ti[k];
  mi_key_t key = { cell, NULL, 0 };
  mi_order(&key, 1, n, s, ints((size_t) n));
  char *dup = (char *) mi_alloc((size_t) n + 1, 1);
  memset(dup, 0, (size_t) n + 1);
  for (int k = 1; k < n; k++) if (cell[s[k]] == cell[s[k - 1]]) dup[s[k]] = dup[s[k - 1]] = 1;
  const char **pairs = strings((size_t) n);
  for (int k = 0; k < n; k++) if (dup[k]) pairs[nd++] = mi_text("%s at %s", o->subjects[o->si[k]], o->states[o->ti[k]]);
  if (nd) {
    set_t u = once(pairs, nd, 0);
    mi_warning("%d samples share a subject and state with another sample; their counts are averaged (%s).", nd, some_of(u.s, u.n));
  }

  // The counts of each cell, those of its samples averaged, by subject, state and
  // feature; their robust clr; and the totals.
  int     nnz = t->rpos[n], e = 0, *at = ints((size_t) nnz), *cs = ints((size_t) nnz), *ck = ints((size_t) nnz);
  double *sum = doubles((size_t) J), *v = doubles((size_t) nnz), *lv = doubles((size_t) nnz), *ti = doubles((size_t) I), *tj = doubles((size_t) J), *tk = doubles((size_t) K), top = 0;
  char   *has = (char *) mi_alloc((size_t) J + 1, 1);
  memset(has, 0, (size_t) J + 1);
  for (int j = 0; j < J; j++) sum[j] = tj[j] = 0;
  for (int i = 0; i < I; i++) ti[i] = 0;
  for (int k = 0; k < K; k++) tk[k] = 0;
  for (int k = 0, to; k < n; k = to) {
    int m = 0, from = e;
    for (to = k; to < n && cell[s[to]] == cell[s[k]]; to++) for (int c = t->rpos[s[to]]; c < t->rpos[s[to] + 1]; c++) { sum[t->ridx[c]] += t->rval[c]; has[t->ridx[c]] = 1; }
    double mean = 0;
    for (int j = 0; j < J; j++) if (has[j]) {
      at[e] = j;
      cs[e] = o->si[s[k]];
      ck[e] = o->ti[s[k]];
      v[e]  = sum[j] / (to - k);
      lv[e] = log(v[e]);
      mean += lv[e++];
      sum[j] = 0;
      has[j] = 0;
      m++;
    }
    mean /= m;
    for (int c = from; c < e; c++) lv[c] -= mean;
  }
  for (int c = 0; c < e; c++) { ti[cs[c]] += v[c]; tj[at[c]] += v[c]; tk[ck[c]] += v[c]; if (fabs(lv[c]) > top) top = fabs(lv[c]); }
  if (top < SQRT_EPS) mi_input_error("counts", NULL, "There is no variation to ordinate: every sample's non-zero counts are equal, so their robust clr is 0.");

  // gemelli's orders: features by decreasing total (ties by name), subjects and
  // states by increasing total (ties in the results' order); and the entries.
  o->ipos = places(ti, I, NULL);
  o->jpos = places(tj, J, features);
  o->kpos = places(tk, K, NULL);
  double *a = doubles((size_t) e), *b = doubles((size_t) e), *c = doubles((size_t) e);
  int    *by = ints((size_t) e);
  for (int q = 0; q < e; q++) { a[q] = o->ipos[cs[q]]; b[q] = o->kpos[ck[q]]; c[q] = o->jpos[at[q]]; }
  mi_key_t keys[3] = { { a, NULL, 0 }, { b, NULL, 0 }, { c, NULL, 0 } };
  mi_order(keys, 3, e, by, ints((size_t) e));
  if (e == (double) I * J * K)
    mi_input_error("counts", NULL, "CTF needs missing values, and this tensor has none: every subject has a sample at every state, and no count is 0 (gemelli refuses such data, "
                   "as other methods suit it better, such as rpca() or pca() of the clr values).");
  o->nnz = e;
  o->ei  = ints((size_t) e);
  o->ej  = ints((size_t) e);
  o->ek  = ints((size_t) e);
  o->ev  = doubles((size_t) e);
  for (int q = 0; q < e; q++) { o->ei[q] = (int) a[by[q]]; o->ek[q] = (int) b[by[q]]; o->ej[q] = (int) c[by[q]]; o->ev[q] = lv[by[q]]; }
}

// A factor (row-major, n x R), its columns by falling eigenvalue and its rows in
// the results' order.
static double *factor_of (const double *M, int n, int R, const int *ord, const int *pos) {
  double *x = cells(n, R);
  for (int q = 0; q < R; q++) for (int i = 0; i < n; i++) x[i + (size_t) q * n] = M[(size_t) pos[i] * R + ord[q]];
  return x;
}

// The columns less their means, over the rows that `of` marks (NULL: all).
static void centre (double *x, int n, int R, const char *of) {
  double *y = cells(n, R), *mean = doubles((size_t) R);
  int     m = 0;
  for (int i = 0; i < n; i++) m += !of || of[i];
  for (int q = 0; q < R; q++) for (int i = 0, k = 0; i < n; i++) if (!of || of[i]) y[k++ + (size_t) q * m] = x[i + (size_t) q * n];
  mi_col_sums(y, (size_t) m, (size_t) R, 1, 0, mean);
  for (int q = 0; q < R; q++) for (int i = 0; i < n; i++) x[i + (size_t) q * n] -= mean[q];
}

static mi_node *without_names (const mi_node *x) {
  mi_node *y = mi_node_copy(mi_result_pool(), x);
  mi_node_set_attr(mi_result_pool(), y, "names", NULL);
  return y;
}

// The names of the values `x` as those of a table's rows, as data.frame() has it.
static int rows_named (mi_node *df, const mi_node *x) {
  const mi_node *names = mi_node_attr(x, "names");
  int           *at, some = 0;
  if (!names || !names->n) return 0;
  for (size_t k = 0; k < names->n; k++) { if (!names->v.s[k]) return 0; some |= *names->v.s[k] != 0; }
  if (!some) return 0;
  mi_match_names(names->v.s, (int) names->n, names->v.s, (int) names->n, &at);
  for (size_t k = 0; k < names->n; k++) if (at[k] != (int) k) return 0;
  mi_df_row_names(df, names->v.s);
  return 1;
}

static void add_components (mi_node *df, const double *x, int n, int R, const mi_node *comp) {
  for (int q = 0; q < R; q++) mi_df_add(df, comp->v.s[q], mi_numbers(x + (size_t) q * n, n, NULL));
  mi_df_built(df);
}

static mi_node *run_ctf (const mi_node *args) {

  static const char *const COUNTS[] = { "counts", NULL }, *const VARS[] = { "subjects", "states", NULL };
  mi_frame_t       f;
  mi_dims_t        d;
  settings_t       s;
  mi_data_t        data;
  mi_formula_err_t err  = { 0 };
  int             *rows = NULL;
  mi_frame_begin(&f, "ctf", args);
  const mi_node *subjects = mi_frame_value(&f, "subjects"), *states = mi_frame_value(&f, "states"), *given;
  if (!subjects) mi_input_error("subjects", NULL, "`subjects` is required: one value per sample, or a column name of `data`.%s", mi_no_key(&f, "subjects"));
  if (!states)   mi_input_error("states", NULL, "`states` is required: one value per sample, or a column name of `data`.%s", mi_no_key(&f, "states"));
  if (subjects->type == MI_T_STRING && states->type == MI_T_STRING && subjects->n == 1 && states->n == 1 && mi_node_identical(subjects, states))
    mi_input_error("states", NULL, "`subjects` and `states` must be different columns.");
  mi_check_arg(&f, "counts");
  mi_check_arg(&f, "margin");
  mi_check_arg(&f, "cpus");
  mi_na_rule(&f, COUNTS, VARS, 0);
  mi_check_arg(&f, "counts");
  mi_check_arg(&f, "margin");
  s.k          = read_k(&f);
  s.max_iters  = whole_million(&f, "max_iters");
  int max_pit  = whole_million(&f, "max_power_iters"), n_starts = whole_million(&f, "n_starts");
  s.tol        = read_tol(&f);
  read_filters(&f, &s);

  // The samples' subjects and states.
  mi_dims_read(&f, &d);
  const char *const *labels = d.samples && d.samples->n ? d.samples->v.s : NULL, *const *sams = mi_names_or_numbers(d.samples, d.n), *const *feats = mi_names_or_numbers(d.features, d.p);
  memset(&data, 0, sizeof(data));
  given = mi_frame_value(&f, "data");
  if (!IS_NULL(given)) {
    if (!mi_is_table(given)) mi_input_error("data", NULL, "`data` must be a data frame of sample metadata.");
    if (mi_data_read(given, &data, &err)) mi_formula_raise(&err);
    if (mi_match_rows(labels, d.n, data.rows, data.n, "`counts`", "`data`", "row", &rows, &err)) mi_formula_raise(&err);
  }
  const mi_node *subj = variable(&f, "subjects", &data, rows, labels, d.n), *st = variable(&f, "states", &data, rows, labels, d.n);

  // rpca()'s filters, keeping the counts.
  rj_table_t t;
  tensor_t   te;
  int       *all = ints((size_t) d.n), n, J, R = s.k;
  for (int i = 0; i < d.n; i++) all[i] = i;
  init_n_ptrs(10);
  rpca_joint_table(mi_table_matrix(&f.counts, f.margin), all, d.n, NULL, s.msc, s.mfc, s.mff, 2, f.cpus, &t);
  n = t.n; J = t.m;
  say_single("", sams, t.single, t.n_single);
  if (!n) mi_input_error("counts", NULL, "No samples are left after filtering.");
  subj = mi_take(subj, t.samples, n);
  st   = mi_take(st,   t.samples, n);
  const char *const *feat = names_at(feats, t.features, J);
  make_tensor(&t, subj, st, feat, &te);
  int I = te.I, K = te.K;
  if (R > I && R > J && R > K)
    mi_input_error("n_axes", NULL, "`n_axes` (%d) must be at most the largest of the numbers of subjects (%d), features (%d) and states (%d).", R, I, J, K);
  ctf_fit_t fit;
  ctf_fit(te.ei, te.ej, te.ek, te.ev, te.nnz, I, J, K, R, s.max_iters, max_pit, n_starts, s.tol, 0, f.cpus, &fit);

  // ctf_finish(): the factors, rows in the results' orders.
  double        *lambda = doubles((size_t) R), *A = factor_of(fit.A, I, R, fit.ord, te.ipos), *B = factor_of(fit.B, J, R, fit.ord, te.jpos), *C = factor_of(fit.C, K, R, fit.ord, te.kpos);
  const mi_node *comp = mi_axis_names("PC", R), *subs = mi_strings(te.subjects, I), *sts = mi_strings(te.states, K), *fts = mi_strings(feat, J);
  for (int q = 0; q < R; q++) lambda[q] = fit.lambda[fit.ord[q]];

  // Trajectories: a_i c_k for every sample, centred over the cells with samples.
  if ((double) J * K > INT_MAX) mi_error("The table of the features' trajectories would have more than 2^31 - 1 rows."); // # nocov
  int         JK = J * K, *at = ints((size_t) JK);
  double     *tr = cells(n, R), *ft = cells(JK, R), *U = cells(n, R), *cell = doubles((size_t) n);
  char       *uc = (char *) mi_alloc((size_t) n + 1, 1);
  int        *o  = ints((size_t) n);
  for (int i = 0; i < n; i++) cell[i] = (double) te.si[i] * K + te.ti[i];
  mi_key_t    key = { cell, NULL, 0 };
  mi_order(&key, 1, n, o, ints((size_t) n));
  for (int i = 0; i < n; i++) uc[o[i]] = !i || cell[o[i]] != cell[o[i - 1]];
  for (int q = 0; q < R; q++) for (int i = 0; i < n; i++) tr[i + (size_t) q * n] = A[te.si[i] + (size_t) q * I] * C[te.ti[i] + (size_t) q * K];
  centre(tr, n, R, uc);
  for (int i = 0; i < n; i++) for (int q = 0; q < R; q++) U[(size_t) i * R + q] = tr[i + (size_t) q * n];
  mi_node *traj = mi_df_new(n);
  const char **who = (const char **) names_at(sams, t.samples, n);
  if (!rows_named(traj, subj)) rows_named(traj, st);
  mi_df_add(traj, "sample",  mi_strings(who, n));
  mi_df_add(traj, "subject", without_names(subj));
  mi_df_add(traj, "state",   without_names(st));
  add_components(traj, tr, n, R, comp);

  for (int q = 0; q < R; q++) for (int j = 0; j < J; j++) for (int k = 0; k < K; k++) ft[(size_t) j * K + k + (size_t) q * JK] = B[j + (size_t) q * J] * C[k + (size_t) q * K];
  centre(ft, JK, R, NULL);
  const char **fn = strings((size_t) JK);
  for (int j = 0; j < J; j++) for (int k = 0; k < K; k++) { fn[j * K + k] = feat[j]; at[j * K + k] = te.state[k]; }
  mi_node *ftab = mi_df_new(JK);
  mi_df_add(ftab, "feature", mi_strings(fn, JK));
  mi_node *each = without_names(mi_take(st, at, JK));
  if (mi_node_inherits(each, "factor")) {   // (rep() of a factor sets its class first.)
    mi_node *levels = mi_node_attr(each, "levels");
    mi_node_set_attr(mi_result_pool(), each, "levels", NULL);
    mi_set(each, "levels", levels);
  }
  mi_df_add(ftab, "state",   each);
  add_components(ftab, ft, JK, R, comp);
  mi_node *dm = distances(&f, U, n, R, mi_strings(who, n), "ctf", "CTF Trajectory Distance");

  // The subject biplot.
  char    *keep = (char *) mi_alloc((size_t) R + 1, 1);
  int      m    = keep_axes(fit.eig, R, 0, keep);
  double  *scores = cells(I, R), *load = cells(J, R);
  for (int q = 0; q < R; q++) {
    for (int i = 0; i < I; i++) scores[i + (size_t) q * I] = fit.scores[te.ipos[i] + (size_t) q * I];
    for (int j = 0; j < J; j++) load[j + (size_t) q * J]   = fit.loadings[te.jpos[j] + (size_t) q * J];
  }
  mi_node *lo, *x = ordination("ctf", "PC", scores, I, subs, load, J, fts, fit.eig, R, keep, m, I - 1, &lo);
  mi_set(x, "state_loadings",       mi_named_matrix(C, K, R, sts, comp));
  mi_set(x, "trajectories",         traj);
  mi_set(x, "feature_trajectories", ftab);
  mi_set(x, "dm",                   dm);
  mi_set(x, "factors", mi_list(4, "lambda", mi_numbers(lambda, R, NULL), "subjects", mi_named_matrix(A, I, R, subs, comp), "features", mi_named_matrix(B, J, R, fts, comp),
                               "states", mi_named_matrix(C, K, R, sts, comp)));
  mi_set(x, "cost",    mi_numbers(fit.cost, fit.n_iters, NULL));
  mi_set(x, "n_iters", mi_int(fit.n_iters));
  mi_ord_end(&f, x, NULL, NULL);
  add_curve(x);   // The trajectories are a plot too.
  return x;
}


//======================================================
// The functions.
//======================================================
static const mi_arg_t ARGS_RPCA[] = {
  MI_ARG("counts"), MI_ARG_INT("margin", 1), MI_ARG_INT("n_axes", 3), MI_ARG_INT("max_iters", 5), MI_ARG_DBL("tol", 1e-5), MI_ARG_DBL("min_sample_count", 0), MI_ARG_DBL("min_feature_count", 0),
  MI_ARG_DBL("min_feature_frequency", 0), MI_ARG_LGL("distances", 0), MI_ARG_NULL("data"), MI_ARG_NULL("split"), MI_ARG_CPUS, MI_ARGS_END };
static const mi_arg_t ARGS_RPCA_PHYLO[] = {
  MI_ARG("counts"), MI_ARG_NULL("tree"), MI_ARG_INT("margin", 1), MI_ARG_INT("n_axes", 3), MI_ARG_INT("max_iters", 5), MI_ARG_DBL("tol", 1e-5), MI_ARG_DBL("min_sample_count", 0),
  MI_ARG_DBL("min_feature_count", 0), MI_ARG_DBL("min_feature_frequency", 0), MI_ARG_INT("min_depth", 0), MI_ARG_LGL("distances", 0), MI_ARG_LGL("node_counts", 0), MI_ARG_NULL("data"),
  MI_ARG_NULL("split"), MI_ARG_CPUS, MI_ARGS_END };
static const mi_arg_t ARGS_RPCA_JOINT[] = {
  MI_ARG("counts"), MI_ARG_INT("margin", 1), MI_ARG_INT("n_axes", 3), MI_ARG_INT("max_iters", 5), MI_ARG_INT("n_test_samples", 10), MI_ARG_NULL("test_samples"), MI_ARG_NULL("data"),
  MI_ARG_STR("norm", "rclr"), MI_ARG_DBL("min_sample_count", 0), MI_ARG_DBL("min_feature_count", 0), MI_ARG_DBL("min_feature_frequency", 0), MI_ARG_STR("shared_names", "error"),
  MI_ARG_LGL("distances", 0), MI_ARG_CPUS, MI_ARGS_END };
static const mi_arg_t ARGS_CTF[] = {
  MI_ARG("counts"), MI_ARG("subjects"), MI_ARG("states"), MI_ARG_NULL("data"), MI_ARG_INT("margin", 1), MI_ARG_INT("n_axes", 3), MI_ARG_INT("max_iters", 25), MI_ARG_INT("max_power_iters", 25),
  MI_ARG_INT("n_starts", 25), MI_ARG_DBL("tol", 1e-7), MI_ARG_DBL("min_sample_count", 0), MI_ARG_DBL("min_feature_count", 0), MI_ARG_DBL("min_feature_frequency", 0), MI_ARG_CPUS, MI_ARGS_END };

const mi_fn_t FNS_RPCA[] = {
  { "rpca",       run_rpca,       ARGS_RPCA },
  { "rpca_phylo", run_rpca_phylo, ARGS_RPCA_PHYLO },
  { "rpca_joint", run_rpca_joint, ARGS_RPCA_JOINT },
  { "ctf",        run_ctf,        ARGS_CTF },
  { NULL, NULL, NULL } };
