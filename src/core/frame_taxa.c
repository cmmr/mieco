// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The distances among a table's features that a call's arguments give: a
// tree, cut to the features, or distances in any form. mieco's own
// philr_tree() (R/philr.r), dist_vector() (R/ord_utils.r), and what
// phylo_core() and phylo_taxa_dm() (R/phylo_structure.r) and
// bphylo_inputs() (R/assembly_processes.r) do with them: the same checks, in
// the same order, with the same messages.

#include "frame.h"
#include "philr.h"


//======================================================
// Names.
//======================================================

// match(x, table), where a missing name is one like others. Returns how many
// have no match.
static int match_all (const char *const *x, int n, const char *const *table, int n_table, int **match) {
  int none = mi_match_names(x, n, table, n_table, match), na = 0;
  while (na < n_table && table[na]) na++;
  if (none && na < n_table)
    for (int k = 0; k < n; k++) if (!x[k]) { (*match)[k] = na; none--; }
  return none;
}

// anyDuplicated(x): the first that is like one before it, from 0, or -1.
int mi_first_repeat (const char *const *x, int n) {
  int *at;
  match_all(x, n, x, n, &at);
  for (int k = 0; k < n; k++) if (at[k] < k) return k;
  return -1;
}

static const char *quoted (const char *name) {
  return mi_text("\"%s\"", name ? name : "NA");
}

// "a", "b", "c", "d", "e", and 2 more: those of the n names without a match.
const char *mi_unmatched (const char *const *x, int n, const int *match) {
  const char *text = "";
  int         m    = 0;
  for (int k = 0; k < n; k++) {
    if (match[k] >= 0) continue;
    if (m < 5) text = mi_text("%s%s%s", text, m ? ", " : "", quoted(x[k]));
    m++;
  }
  return m > 5 ? mi_text("%s, and %d more", text, m - 5) : text;
}


//======================================================
// philr_tree().
//======================================================

// tree$<name>: the element, or the only one whose name begins so.
const mi_node *mi_element (const mi_node *x, const char *name) {
  if (x->type != MI_T_LIST) mi_error("$ operator is invalid for atomic vectors");
  const mi_node *hit = mi_node_get(x, name), *names = mi_node_attr(x, "names");
  if (!hit && names && names->type == MI_T_STRING) {
    int n = 0;
    for (size_t k = 0; k < x->n && k < names->n; k++)
      if (names->v.s[k] && strncmp(names->v.s[k], name, strlen(name)) == 0) { hit = x->v.list[k]; n++; }
    if (n != 1) hit = NULL;
  }
  return hit && hit->type != MI_T_NULL ? hit : NULL;
}

void mi_cut_tree (const mi_node *tree, const char *const *features, int D, mi_cut_tree_t *out) {

  memset(out, 0, sizeof(*out));
  if (tree->type == MI_T_NULL)
    mi_input_error(
      "tree", NULL, "`tree` is required: a phylo object whose tips are the features of `counts` (or a phyloseq, rbiom, "
      "TreeSummarizedExperiment or moxi object that holds one)." );

  static const char *const NO_PHYLO = "`tree` is not a valid phylo object.";
  if (!mi_node_inherits(tree, "phylo")) mi_input_error("tree", NULL, "%s", NO_PHYLO);
  const mi_node *edge = mi_element(tree, "edge"), *dim = mi_node_attr(edge, "dim");
  const mi_node *tip  = mi_element(tree, "tip.label");
  if (!dim || dim->n != 2 || mi_int_of(dim, 1) != 2 || !tip || mi_int_of(dim, 0) < 1)
    mi_input_error("tree", NULL, "%s", NO_PHYLO);

  if (!features)
    mi_input_error("counts", NULL, "`counts` must have feature names, to match them to the tips of `tree`.");

  const char *const *tips   = mi_labels(tip);
  int                n_tips = (int) tip->n, k;
  if ((k = mi_first_repeat(features, D)) >= 0)
    mi_input_error("counts", NULL, "`counts` has duplicated feature names: %s.", quoted(features[k]));
  if ((k = mi_first_repeat(tips, n_tips)) >= 0)
    mi_input_error("tree", NULL, "`tree` has duplicated tip labels: %s.", quoted(tips[k]));

  int *at, missing = match_all(features, D, tips, n_tips, &at);
  if (missing)
    mi_input_error(NULL, NULL, "%d feature%s of `counts` %s not in `tree`: %s.", missing, missing > 1 ? "s" : "",
                   missing > 1 ? "are" : "is", mi_unmatched(features, D, at));

  // Whole numbers; one that no integer holds is NA, as as.integer() says.
  int E = mi_int_of(dim, 0), whole = mi_is_numeric(edge) && edge->n == 2 * (size_t) E, large = 0;
  if (whole && edge->type == MI_T_DOUBLE)
    for (size_t e = 0; e < edge->n; e++) {
      double v = edge->v.d[e];
      if (mi_isfinite(v) && floor(v) != v)      whole = 0;
      if (!mi_isnan(v) && !(fabs(v) <= INT_MAX)) large = 1;
    }
  if (!whole) mi_input_error("tree", NULL, "`tree` is not a valid phylo object: malformed edge matrix.");
  if (large)  mi_warning("NAs introduced by coercion to integer range");

  const mi_node *len = mi_element(tree, "edge.length");
  if (len && !mi_is_numeric(len)) mi_input_error("tree", NULL, "`tree`'s branch lengths must be numbers.");
  if (len && len->n != (size_t) E)
    mi_error("`tree` is not a valid phylo object: it has %d edges but %d edge lengths.", E, (int) len->n);

  out->whole.edge    = mi_integers(edge);
  out->whole.length  = len ? mi_doubles(len) : NULL;
  out->whole.n_edges = E;
  out->whole.n_tips  = n_tips;

  int *feature;
  match_all(tips, n_tips, features, D, &feature);
  philr_tree(out->whole.edge, E, out->whole.length, n_tips, feature, &out->t);

  // The columns: in the order of the tree's own numbers, unless it changed.
  int ni = out->t.ni;
  out->col = (int *) mi_alloc((size_t) ni + 1, sizeof(int));
  if (out->t.modified) {
    for (int j = 0; j < ni; j++) out->col[j] = j;
    return;
  }
  int *of = (int *) mi_alloc((size_t) E + 2, sizeof(int)), c = 0;
  for (int v = 0; v <= E + 1; v++) of[v] = -1;
  for (int j = 0; j < ni; j++) of[out->t.orig[j]] = j;
  for (int v = 0; v <= E + 1; v++) if (of[v] >= 0) out->col[of[v]] = c++;
}


//======================================================
// dist_vector().
//======================================================

// Whether differing numbers a and b, n of them whose |a - b| add up to `diff`
// and whose |a| to `size`, are the same to within `tol`: all.equal()'s mean
// relative difference, or absolute one when the numbers are tiny or infinite.
static int all_equal (double n, double diff, double size, double tol) {
  if (n == 0) return 1;
  double by = size / n, d = diff / n;
  if (mi_isfinite(by) && by > tol) d /= by;
  return d <= tol;   // (No, for NaN.)
}

// isSymmetric(x) of an n x n matrix, as R's documents it: the whole is held
// to its transpose with a tolerance of 100 eps, and before that the first
// two and the last two rows, each to its column, with 800 eps. (Written from
// what its author knew of the documented behaviour of isSymmetric() and
// all.equal(), without the help pages open, and held to R's answers for
// 60,000 matrices near those limits; R's source was not read.)
int mi_is_symmetric (const double *x, int n) {

  const double tol = 100 * 2.220446049250313e-16;
  size_t       N   = (size_t) n;

  for (size_t pass = 0; pass < 4 && n > 0; pass++) {
    size_t i = pass == 0 ? 0 : pass == 1 ? (n > 1) : pass == 2 ? (n > 1 ? N - 2 : 0) : N - 1;
    double m = 0, diff = 0, size = 0;
    for (size_t j = 0; j < N; j++) {
      double a = x[i + j * N], b = x[j + i * N];
      if (mi_isnan(a) != mi_isnan(b)) return 0;
      if (mi_isnan(a) || a == b) continue;
      m++; diff += fabs(a - b); size += fabs(a);
    }
    if (!all_equal(m, diff, size, 8 * tol)) return 0;
  }
  return mi_is_transpose(x, n, tol);
}

// all.equal(x, t(x), tolerance = tol), without their names.
int mi_is_transpose (const double *x, int n, double tol) {
  size_t N = (size_t) n;
  double m = 0, diff = 0, size = 0;
  for (size_t j = 0; j < N; j++)
    for (size_t i = j + 1; i < N; i++) {
      double a = x[i + j * N], b = x[j + i * N];
      if (mi_isnan(a) != mi_isnan(b)) return 0;
      if (mi_isnan(a) || a == b) continue;
      m += 2; diff += 2 * fabs(a - b); size += fabs(a) + fabs(b);
    }
  return all_equal(m, diff, size, tol);
}

// The place of element (a, b), a != b, from 0, of n samples' distances.
static double place (double n, double a, double b) {
  double lo = a < b ? a : b, hi = a < b ? b : a;
  return lo * n - lo * (lo + 1) / 2 + hi - lo - 1;
}

// A result that `clust` put in another order: `order` has each sample's place
// in the input, to which it goes back. The labels that clustering gave samples
// without any (those places) go too.
static void unorder (mi_distances_t *d, const mi_node *order, const mi_node *labels) {

  int n = d->n, own = labels && labels->type == MI_T_STRING && !labels->n_attr && d->n_labels == n;
  if (!order || !mi_is_numeric(order) || order->n != (size_t) n || n < 1) return;
  const double *o   = mi_doubles(order);
  int          *ord = (int *) mi_alloc((size_t) n, sizeof(int));   // order(o), from 0
  for (int k = 0; k < n; k++) ord[k] = -1;
  for (int k = 0; k < n; k++) {
    if (!(o[k] >= 1 && o[k] <= n) || floor(o[k]) != o[k] || ord[(int) o[k] - 1] >= 0) return;
    ord[(int) o[k] - 1] = k;
  }

  double *v = (double *) mi_alloc(d->n_dist > 0 ? (size_t) d->n_dist : 1, sizeof(double));
  size_t  p = 0;
  for (int c = 0; c < n; c++)
    for (int r = c + 1; r < n; r++) v[p++] = d->dm[(size_t) place(n, ord[c], ord[r])];

  const char **moved = (const char **) mi_alloc((size_t) n, sizeof(const char *));
  for (int k = 0; k < n; k++) {
    if (own && (!d->labels[k] || strcmp(d->labels[k], mi_as_character(o[k])) != 0)) own = 0;
    moved[k] = !d->labels ? mi_as_character(ord[k] + 1) : ord[k] < d->n_labels ? d->labels[ord[k]] : NULL;
  }
  d->dm       = d->own = v;
  d->labels   = own ? NULL : moved;
  d->n_labels = own ? 0 : n;
}

// A matrix, sparse or not, as its lower triangle.
static void pack (const mi_node *x, const char *arg, mi_distances_t *d) {

  mi_table_t     t;
  const double  *a   = NULL;
  const mi_node *dim = mi_node_attr(x, "dim");
  mi_table_read(x, &t);

  if (dim && dim->n == 2 && mi_int_of(dim, 0) == 0 && mi_int_of(dim, 1) == 0) {
    static const double none = 0;
    if (mi_is_numeric(x)) a = &none;
  }
  else if (t.form != MI_TABLE_NONE && t.n_rows == t.n_cols && mi_is_numeric(t.values)) {
    d->n = t.n_rows;
    if (t.form == MI_TABLE_DENSE) a = mi_doubles(t.values);
    else {
      size_t  n  = (size_t) d->n;
      double *m  = (double *) mi_alloc(n * n, sizeof(double));
      memset(m, 0, n * n * sizeof(double));
      init_n_ptrs(10);
      ecomatrix_t *em = mi_table_matrix(&t, 2);
      for (size_t c = 0; c < n; c++)
        for (int e = em->pos_vec[c]; e < em->pos_vec[c + 1]; e++) m[(size_t) em->otu_vec[e] + c * n] = em->val_vec[e];
      free_all();
      a = m;
    }
  }
  if (!a || !mi_is_symmetric(a, d->n))
    mi_input_error(arg, NULL, "`%s` must be a dist object or a symmetric numeric matrix.", arg);

  size_t  n = (size_t) d->n, p = 0;
  double *v = (double *) mi_alloc(n * n / 2 + 1, sizeof(double));
  for (size_t c = 0; c < n; c++) for (size_t r = c + 1; r < n; r++) v[p++] = a[r + c * n];
  d->dm     = d->own = v;
  d->n_dist = (double) p;
  const mi_node *ids = n ? mi_table_names(&t, 1) : NULL;
  if (n && !ids) ids = mi_table_names(&t, 2);
  if (ids) { d->labels = ids->v.s; d->n_labels = d->n; }
}

void mi_dist_read (const mi_node *x, const char *arg, mi_distances_t *d) {

  memset(d, 0, sizeof(*d));

  if (x->type == MI_T_FORMULA)
    mi_input_error(
      arg, NULL, "`%s` must be a dist object or a symmetric matrix, not a formula. Give the formula separately, "
      "e.g. permanova(dm, ~ group, meta).", arg );

  if (mi_node_inherits(x, "dist")) {
    const mi_node *size = mi_node_attr(x, "Size"), *labels = mi_node_attr(x, "Labels");
    d->n      = size && size->n == 1 ? mi_int_of(size, 0) : -1;
    d->n_dist = (double) d->n * ((double) d->n - 1) / 2;
    if (d->n < 0 || (double) x->n != d->n_dist) mi_input_error(arg, NULL, "`%s` is not a valid dist object.", arg);
    if (!mi_is_numeric(x)) mi_input_error(arg, NULL, "`%s` must be numeric.", arg);
    d->dm = mi_doubles(x);
    if (labels && labels->type != MI_T_NULL) { d->labels = mi_labels(labels); d->n_labels = (int) labels->n; }
    unorder(d, mi_node_attr(x, "order"), labels);
  }
  else pack(x, arg, d);

  size_t n   = (size_t) d->n_dist;
  double top = -INFINITY, low = INFINITY;
  for (size_t k = 0; k < n; k++) {
    if (!mi_isfinite(d->dm[k])) mi_input_error(arg, NULL, "`%s` must not contain NA, NaN, or infinite values.", arg);
    if (d->dm[k] > top) top = d->dm[k];
    if (d->dm[k] < low) low = d->dm[k];
  }
  if (!n) return;
  if (top > 1e150)
    mi_input_error(arg, NULL, "`%s` has distances too large to square (over 1e150); rescale them.", arg);
  if (low < 0) {
    if (low < -1e-12 * (top > 0 ? top : 0)) mi_input_error(arg, NULL, "`%s` must not contain negative distances.", arg);
    double *v = (double *) mi_alloc(n, sizeof(double));   // Rounding error.
    for (size_t k = 0; k < n; k++) v[k] = d->dm[k] < 0 ? 0 : d->dm[k];
    d->dm = d->own = v;
  }
}


//======================================================
// `tree` and `taxa_dm`.
//======================================================
void mi_tree_or_dm (const mi_frame_t *f) {
  if (mi_frame_value(f, "tree")->type != MI_T_NULL && mi_frame_value(f, "taxa_dm")->type != MI_T_NULL)
    mi_input_error(NULL, NULL, "Give either `tree` or `taxa_dm`, not both.");
}

// c(x, setdiff(y, x)): of *n names, n_y more.
static const char *const *and_others (const char *const *x, int *n, const char *const *y, int n_y) {
  const char **out = (const char **) mi_alloc((size_t) *n + (size_t) n_y + 1, sizeof(char *));
  int *at, *once, m = *n;
  match_all(y, n_y, x, m, &at);
  match_all(y, n_y, y, n_y, &once);
  if (m) memcpy(out, x, (size_t) m * sizeof(char *));
  for (int k = 0; k < n_y; k++) if (at[k] < 0 && once[k] == k) out[m++] = y[k];
  *n = m;
  return out;
}

// phylo_taxa_dm(): the distances in the order of the *n features, and with `all`
// of the other labels.
static const double *taxa_dm (const mi_node *x, const char *const *features, int *n_taxa, int all) {

  mi_distances_t d;
  int            D = *n_taxa;
  mi_dist_read(x, "taxa_dm", &d);

  if (!d.labels || !features) {
    if (d.n != D)
      mi_input_error("taxa_dm", NULL, "`taxa_dm` must have one row per taxon of `counts` (%d), or labels to match them by.", D);
    return d.dm;
  }

  int k;
  if ((k = mi_first_repeat(d.labels, d.n_labels)) >= 0)
    mi_input_error("taxa_dm", NULL, "`taxa_dm` has duplicated labels: %s.", quoted(d.labels[k]));
  if ((k = mi_first_repeat(features, D)) >= 0)
    mi_input_error("counts", NULL, "`counts` has duplicated taxa names: %s.", quoted(features[k]));

  int *at, missing = match_all(features, D, d.labels, d.n_labels, &at);
  if (missing)
    mi_input_error(NULL, NULL, "%d tax%s of `counts` %s not in `taxa_dm`: %s.", missing, missing > 1 ? "a" : "on",
                   missing > 1 ? "are" : "is", mi_unmatched(features, D, at));

  if (all) {
    features = and_others(features, n_taxa, d.labels, d.n_labels);
    match_all(features, D = *n_taxa, d.labels, d.n_labels, &at);
  }
  int same = d.n == D;
  for (k = 0; k < D && same; k++) same = at[k] == k;
  if (same) return d.dm;

  size_t  n = (size_t) D, p = 0;
  double *v = (double *) mi_alloc(n * (n - 1) / 2 + 1, sizeof(double));
  for (size_t c = 0; c < n; c++)
    for (size_t r = c + 1; r < n; r++) {
      // (More labels than samples: some have no distances.)
      double q = place(d.n, at[c], at[r]);
      v[p++]   = q >= 0 && q < d.n_dist ? d.dm[(size_t) q] : MI_NA_REAL;
    }
  return v;
}

void mi_taxa_read (const mi_frame_t *f, int all, mi_taxa_t *out) {
  const mi_node *names = mi_table_names(&f->counts, 3 - f->margin);
  mi_taxa_of(f, names ? names->v.s : NULL, f->margin == 1 ? f->counts.n_cols : f->counts.n_rows, all, out);
}

void mi_taxa_of (const mi_frame_t *f, const char *const *features, int D, int all, mi_taxa_t *out) {

  static const double none = 0;
  const mi_node      *dm   = mi_frame_value(f, "taxa_dm");
  memset(out, 0, sizeof(*out));
  out->n = D;
  if (dm->type != MI_T_NULL) { out->dm = taxa_dm(dm, features, &out->n, all); return; }

  const mi_node *tree = f->tree_node;
  if (tree == NULL || tree->type == MI_T_NULL)
    mi_input_error(
      "tree", NULL, "`tree` or `taxa_dm` is required: a phylo object whose tips are the taxa of `counts` (or a phyloseq, "
      "rbiom, TreeSummarizedExperiment or moxi object that holds one), or the dissimilarities among the taxa." );
  const mi_node *tips = mi_node_inherits(tree, "phylo") ? mi_element(tree, "tip.label") : NULL;
  if (!tips)
    mi_input_error("tree", NULL, "`tree` is not a valid phylo object.");
  if (!features)
    mi_input_error("counts", NULL, "`counts` must have taxa names, to match them to the tips of `tree`.");
  const mi_node *len = mi_element(tree, "edge.length");
  if (!len || mi_any_missing(len))
    mi_input_error("tree", NULL, "`tree` must have branch lengths, with none missing.");
  int negative = !mi_is_numeric(len);
  const double *v = negative ? NULL : mi_doubles(len);
  for (size_t k = 0; k < len->n && !negative; k++) negative = v[k] < 0;
  if (negative)
    mi_input_error("tree", NULL, "`tree` must not have negative branch lengths.");

  // One feature has no distances: only that it is in the tree matters.
  int *at;
  if (all) features = and_others(features, &out->n, mi_labels(tips), (int) tips->n);
  D = out->n;
  if (D >= 2 || match_all(features, D, mi_labels(tips), (int) tips->n, &at)) {
    mi_cut_tree_t tr;
    mi_cut_tree(tree, features, D, &tr);
    out->epar = tr.t.edge_par;
    out->echd = tr.t.edge_chd;
    out->elen = tr.t.edge_len;
  }
  else out->dm = &none;
}
