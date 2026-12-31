// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The data among a call's arguments, from their nodes: count tables, in
// each form that plans/core_call.md ("Nodes") lists, and trees.

#include "frame.h"
#include "ecotree.h"


//======================================================
// Count tables.
//======================================================

// The values of a node as the core's import takes them: none when they are
// not numbers. An empty array may be NULL in its node, but not here.
static em_values_t values_of (const mi_node *x) {
  static const double no_d = 0;
  static const int    no_i = 0;
  em_values_t v = { NULL, NULL };
  if (x->type == MI_T_DOUBLE)
    v.d = x->n ? x->v.d : &no_d;
  else if (x->type == MI_T_LOGICAL || (x->type == MI_T_INTEGER && !mi_node_inherits(x, "factor")))
    v.i = x->n ? x->v.i : &no_i;
  return v;
}

static em_index_t index_of (const mi_node *x) {
  static const int none = 0;
  em_index_t v = { NULL, x ? x->n : 0 };
  if (x && x->type == MI_T_INTEGER) v.v = x->n ? x->v.i : &none;
  return v;
}

// One integer of a node, or NA.
int mi_int_of (const mi_node *x, size_t k) {
  if (x && x->type == MI_T_INTEGER && x->n > k) return x->v.i[k];
  if (x && x->type == MI_T_DOUBLE  && x->n > k && fabs(x->v.d[k]) <= INT_MAX) return (int) x->v.d[k];
  return MI_NA_INT; // # nocov: a damaged node
}

static const mi_node *names_of (const mi_node *dimnames) {
  return dimnames && dimnames->type == MI_T_LIST && dimnames->n == 2 ? dimnames : NULL;
}

// 1 for a vector without attributes but names (R's is.vector()), and those
// by which a binding speaks to the core.
static int is_vector (const mi_node *x) {
  for (int k = 0; k < x->n_attr; k++)
    if (strcmp(x->attr_name[k], "names")   != 0 &&
        strcmp(x->attr_name[k], ".margin") != 0 &&
        strcmp(x->attr_name[k], ".given")  != 0) return 0;
  return x->type >= MI_T_LOGICAL && x->type <= MI_T_LIST;
}

void mi_table_read (const mi_node *x, mi_table_t *t) {

  memset(t, 0, sizeof(*t));
  if (!x) return;
  const mi_node *dim = mi_node_attr(x, "dim");
  
  // A base matrix.
  if (dim) {
    if (dim->n != 2 || x->type == MI_T_NULL) return;
    t->form     = MI_TABLE_DENSE;
    t->values   = x;
    t->n_rows   = mi_int_of(dim, 0);
    t->n_cols   = mi_int_of(dim, 1);
    t->dimnames = names_of(mi_node_attr(x, "dimnames"));
    if ((double) t->n_rows * t->n_cols != (double) x->n) t->form = MI_TABLE_NONE;
  }

  // The Matrix package's, a list of the object's slots.
  else if (mi_node_inherits(x, "dgCMatrix") || mi_node_inherits(x, "dgTMatrix") || mi_node_inherits(x, "dgeMatrix")) {
    t->form     = mi_node_inherits(x, "dgCMatrix") ? MI_TABLE_CSC
                : mi_node_inherits(x, "dgTMatrix") ? MI_TABLE_TRIPLETS : MI_TABLE_DENSE;
    t->values   = mi_node_get(x, "x");
    t->i        = mi_node_get(x, "i");
    t->p        = mi_node_get(x, "p");
    t->j        = mi_node_get(x, "j");
    t->n_rows   = mi_int_of(mi_node_get(x, "Dim"), 0);
    t->n_cols   = mi_int_of(mi_node_get(x, "Dim"), 1);
    t->dimnames = names_of(mi_node_get(x, "Dimnames"));
    if (t->form == MI_TABLE_DENSE && t->values &&
        (double) t->n_rows * t->n_cols != (double) t->values->n) t->form = MI_TABLE_NONE;
  }

  // slam's, a list as it is.
  else if (mi_node_inherits(x, "simple_triplet_matrix")) {
    t->form     = MI_TABLE_TRIPLETS;
    t->values   = mi_node_get(x, "v");
    t->i        = mi_node_get(x, "i");
    t->j        = mi_node_get(x, "j");
    t->base     = 1;
    t->n_rows   = mi_int_of(mi_node_get(x, "nrow"), 0);
    t->n_cols   = mi_int_of(mi_node_get(x, "ncol"), 0);
    t->dimnames = names_of(mi_node_get(x, "dimnames"));
  }

  // One sample's values.
  else if (is_vector(x)) {
    t->form   = MI_TABLE_DENSE;
    t->values = x;
    t->n_rows = x->n <= INT_MAX ? (int) x->n : MI_NA_INT;
    t->n_cols = 1;
    t->margin = 2;
  }

  // The binding knows where the samples are (plans/core_call.md, "Nodes").
  const mi_node *m = mi_node_attr(x, ".margin");
  if (m) t->margin = mi_int_of(m, 0) == 2 ? 2 : 1;

  // At least one sample and one feature, and values to read.
  if (!t->values || t->values->n > INT_MAX || t->n_rows < 1 || t->n_cols < 1)
    t->form = MI_TABLE_NONE;
}

const mi_node *mi_table_names (const mi_table_t *t, int margin) {
  if (!t->dimnames) return NULL;
  const mi_node *nm = t->dimnames->v.list[margin - 1];
  size_t         n  = (size_t) (margin == 1 ? t->n_rows : t->n_cols);
  return nm->type == MI_T_STRING && nm->n == n ? nm : NULL;
}

// A cell of a table of triplets, and where its value is.
typedef struct { double cell; int at; } cell_t;

static int cmp_cell (const void *a, const void *b) {
  const cell_t *x = (const cell_t *) a, *y = (const cell_t *) b;
  if (x->cell != y->cell) return x->cell < y->cell ? -1 : 1;
  return (x->at > y->at) - (x->at < y->at);
}

const double *mi_table_values (const mi_table_t *t, size_t *n) {

  const mi_node *x = t->values;
  double        *v = NULL;
  *n = x->n;

  if (x->type == MI_T_DOUBLE) v = x->v.d;
  else if (x->type == MI_T_LOGICAL || x->type == MI_T_INTEGER) {
    v = (double *) mi_alloc(x->n + 1, sizeof(double));
    for (size_t k = 0; k < x->n; k++) v[k] = x->v.i[k] == MI_NA_INT ? MI_NA_REAL : x->v.i[k];
  }
  // A matrix of lists of one number.
  else if (x->type == MI_T_LIST) {
    v = (double *) mi_alloc(x->n + 1, sizeof(double));
    for (size_t k = 0; k < x->n; k++) if (!mi_one_number(x->v.list[k], &v[k])) return NULL;
  }
  else return NULL;

  if (t->form != MI_TABLE_TRIPLETS || !t->i || !t->j || t->i->type != MI_T_INTEGER ||
      t->j->type != MI_T_INTEGER || t->i->n != x->n || t->j->n != x->n || !x->n) return v;

  // None are repeated of cells that increase, as Matrix's and slam's do, column by column.
  size_t up = 1;
  while (up < x->n && (t->j->v.i[up - 1] < t->j->v.i[up] || (t->j->v.i[up - 1] == t->j->v.i[up] && t->i->v.i[up - 1] < t->i->v.i[up]))) up++;
  if (up == x->n) return v;

  // Repeats: sorted by cell, each in the order given.
  cell_t *c = (cell_t *) mi_alloc(x->n, sizeof(cell_t));
  for (size_t k = 0; k < x->n; k++) {
    c[k].cell = t->i->v.i[k] + (double) t->j->v.i[k] * t->n_rows;
    c[k].at   = (int) k;
  }
  qsort(c, x->n, sizeof(cell_t), cmp_cell);
  double *sum = (double *) mi_alloc(x->n, sizeof(double));
  size_t  m   = 0;
  for (size_t k = 0; k < x->n; m++) {
    mi_sum_t s = { v[c[k].at], 0 };
    double      cell = c[k].cell;
    for (k++; k < x->n && c[k].cell == cell; k++) mi_sum_add(&s, v[c[k].at]);
    sum[m] = mi_sum_get(s);
  }
  *n = m;
  return sum;
}

ecomatrix_t *mi_table_matrix (const mi_table_t *t, int margin) {

  em_values_t  x  = values_of(t->values);
  int          n  = (int) t->values->n;
  ecomatrix_t *em =
      t->form == MI_TABLE_DENSE ? ecomatrix_from_dense(x, n, t->n_rows, t->n_cols, margin)
    : t->form == MI_TABLE_CSC   ? ecomatrix_from_csc(index_of(t->i), index_of(t->p), x, n, t->n_rows, t->n_cols, margin)
    : ecomatrix_from_triplets(index_of(t->i), index_of(t->j), x, n, t->base, t->n_rows, t->n_cols, margin);

  const mi_node *ids = mi_table_names(t, margin);
  if (ids) em->sample_ids = ids->v.s;
  return em;
}


//======================================================
// Trees. The checks are validate_tree()'s (R/validate.r),
// each with the text of R's own error for it.
//======================================================

// A vector of labels as text (as.character()).
const char **mi_labels (const mi_node *x) {
  if (x->type == MI_T_STRING) return x->v.s;
  const char **s = (const char **) mi_alloc(x->n + 1, sizeof(const char *));
  if (mi_node_inherits(x, "Date")) {
    const double *d = mi_doubles(x);
    for (size_t k = 0; k < x->n; k++) s[k] = mi_isnan(d[k]) ? NULL : mi_date_text(d[k]);
    return s;
  }
  for (size_t k = 0; k < x->n; k++) {
    s[k] = mi_label(x, k);
    if (!s[k] && x->type == MI_T_INTEGER && !mi_node_inherits(x, "factor")) s[k] = x->v.i[k] == MI_NA_INT ? NULL : mi_text("%d", x->v.i[k]);
    if (x->type == MI_T_DOUBLE)  s[k] = mi_is_na(x->v.d[k]) ? NULL : mi_as_character(x->v.d[k]);
    if (x->type == MI_T_LOGICAL) s[k] = x->v.i[k] == MI_NA_INT ? NULL : x->v.i[k] ? "TRUE" : "FALSE";
  }
  return s;
}

// The numbers of a node as integers, or as doubles, copied only when they
// are of the other type; NULL when they are no numbers.
const int *mi_integers (const mi_node *x) {
  if (x->type == MI_T_INTEGER) return x->v.i;
  if (x->type != MI_T_DOUBLE)  return NULL;
  int *v = (int *) mi_alloc(x->n + 1, sizeof(int));
  for (size_t k = 0; k < x->n; k++) v[k] = fabs(x->v.d[k]) <= INT_MAX ? (int) x->v.d[k] : MI_NA_INT;
  return v;
}

const double *mi_doubles (const mi_node *x) {
  if (x->type == MI_T_DOUBLE)  return x->v.d;
  if (x->type != MI_T_INTEGER) return NULL;
  double *v = (double *) mi_alloc(x->n + 1, sizeof(double));
  for (size_t k = 0; k < x->n; k++) v[k] = x->v.i[k] == MI_NA_INT ? MI_NA_REAL : x->v.i[k];
  return v;
}

// A name and where it was, sorted by both.
typedef struct { const char *name; int at; } name_t;

static int cmp_name (const void *a, const void *b) {
  const name_t *x = (const name_t *) a, *y = (const name_t *) b;
  int c = strcmp(x->name, y->name);
  return c ? c : (x->at > y->at) - (x->at < y->at);
}

// match(x, table) (frame.h).
int mi_match_names (const char *const *x, int n, const char *const *table, int n_table, int **match) {
  name_t *srt = (name_t *) mi_alloc((size_t) n_table + 1, sizeof(name_t));
  int     m   = 0, missing = 0;
  for (int k = 0; k < n_table; k++) if (table[k]) { srt[m].name = table[k]; srt[m++].at = k; }
  qsort(srt, (size_t) m, sizeof(name_t), cmp_name);
  *match = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  for (int k = 0; k < n; k++) {
    int lo = 0, hi = m;   // The first that is not before x[k].
    while (x[k] && lo < hi) {
      int mid = lo + (hi - lo) / 2;
      if (strcmp(srt[mid].name, x[k]) < 0) lo = mid + 1; else hi = mid;
    }
    (*match)[k] = x[k] && lo < m && strcmp(srt[lo].name, x[k]) == 0 ? srt[lo].at : -1;
    missing    += (*match)[k] < 0;
  }
  return missing;
}

const char *mi_tree_read (const mi_node *x, const mi_table_t *t, int margin, mi_tree_t *tree) {

  memset(tree, 0, sizeof(*tree));
  if (!mi_node_inherits(x, "phylo")) return "inherits(tree, \"phylo\") is not TRUE";

  const mi_node *edge = mi_node_get(x, "edge");
  const mi_node *dim  = mi_node_attr(edge, "dim");
  if (!edge)                 return "hasName(tree, \"edge\") is not TRUE";
  if (!dim || dim->n != 2)   return "is.matrix(tree$edge) is not TRUE";
  if (mi_int_of(dim, 1) != 2)   return "ncol(tree$edge) == 2 is not TRUE";
  const mi_node *len  = mi_node_get(x, "edge.length");
  if (!len)                  return "hasName(tree, \"edge.length\") is not TRUE";
  const mi_node *tips = mi_node_get(x, "tip.label");
  if (!tips)                 return "hasName(tree, \"tip.label\") is not TRUE";

  const mi_node *features = mi_table_names(t, 3 - margin);
  if (!features)
    return margin == 1 ? "!is.null(colnames(counts)) is not TRUE" : "!is.null(rownames(counts)) is not TRUE";
  tree->tips   = mi_labels(tips);
  tree->n_tips = (int) tips->n;
  int *at;
  if (mi_match_names(features->v.s, (int) features->n, tree->tips, tree->n_tips, &at))
    return margin == 1 ? "all(colnames(counts) %in% tree$tip.label) is not TRUE"
                       : "all(rownames(counts) %in% tree$tip.label) is not TRUE";

  tree->edge    = mi_integers(edge);
  tree->length  = mi_doubles(len);
  tree->n_edges = mi_int_of(dim, 0);
  tree->n_nodes = mi_int_of(mi_node_get(x, "Nnode"), 0);

  // What the kernels take on trust, and R's functions do not check: a tree
  // whose edges reach each node but the root once.
  static const char *const NO_TREE = "its edges, their lengths and its tips do not make a tree";
  int  n  = tree->n_edges;
  if (n < 1) return NO_TREE;
  if (len->n != (size_t) n) return mi_text("it has %d edges but %d edge lengths", n, (int) len->n);
  int  ok = tree->edge && edge->n == 2 * (size_t) n && tree->length && len->n == (size_t) n && tree->n_nodes >= 1 &&
            tree->n_tips >= 1 && (double) tree->n_tips + tree->n_nodes == (double) n + 1;
  char *seen = (char *) mi_alloc((size_t) n + 2, 1);
  memset(seen, 0, (size_t) n + 2);
  for (int e = 0; e < n && ok; e++) {
    int parent = tree->edge[e], child = tree->edge[n + e];
    ok = parent > tree->n_tips && parent <= n + 1 && child >= 1 && child <= n + 1 &&
         child != tree->n_tips + 1 && !seen[child];
    if (ok) seen[child] = 1;
  }
  return ok ? NULL : NO_TREE;
}

ecotree_t *mi_tree_nodes (const mi_tree_t *tree) {
  return ecotree_build(tree->edge, tree->n_edges, (double *) tree->length, tree->n_nodes);
}


// An entry of one sample: its tip and its value.
typedef struct { int tip; double value; } entry_t;

static int cmp_entry (const void *a, const void *b) {
  return ((const entry_t *) a)->tip - ((const entry_t *) b)->tip;
}

ecomatrix_t *mi_table_by_tip (const mi_table_t *t, int margin, const mi_tree_t *tree) {

  ecomatrix_t   *em       = mi_table_matrix(t, margin);
  const mi_node *features = mi_table_names(t, 3 - margin);
  int            n        = em->n_samples;

  // The tips of each feature: one, but for labels given twice. (Of two
  // features of one name, the first.)
  int *of, *head = (int *) mi_alloc((size_t) em->n_otus, sizeof(int));
  int *next = (int *) mi_alloc((size_t) tree->n_tips, sizeof(int));
  mi_match_names(tree->tips, tree->n_tips, features->v.s, em->n_otus, &of);
  for (int o = 0; o < em->n_otus; o++) head[o] = -1;
  for (int k = tree->n_tips - 1; k >= 0; k--)
    if (of[k] >= 0) { next[k] = head[of[k]]; head[of[k]] = k; }

  size_t nnz = 0;
  for (int e = 0; e < em->nnz; e++)
    for (int k = head[em->otu_vec[e]]; k >= 0; k = next[k]) nnz++;
  if (nnz > INT_MAX) mi_error("The table has too many values."); // # nocov

  int     *pos = (int *)     safe_malloc(((size_t) n + 1) * sizeof(int));
  int     *otu = (int *)     safe_malloc((nnz + 1) * sizeof(int));
  double  *val = (double *)  safe_malloc((nnz + 1) * sizeof(double));
  entry_t *row = (entry_t *) mi_alloc((size_t) tree->n_tips, sizeof(entry_t));

  int at = 0;
  for (int s = 0; s < n; s++) {
    int m = 0;
    for (int e = em->pos_vec[s]; e < em->pos_vec[s + 1]; e++)
      for (int k = head[em->otu_vec[e]]; k >= 0; k = next[k]) {
        row[m].tip     = k;
        row[m++].value = em->val_vec[e];
      }
    qsort(row, (size_t) m, sizeof(entry_t), cmp_entry);
    pos[s] = at;
    for (int k = 0; k < m; k++) { otu[at] = row[k].tip; val[at++] = row[k].value; }
  }
  pos[n] = at;

  if (is_safe_ptr(em->pos_vec)) free_one(em->pos_vec);
  if (is_safe_ptr(em->otu_vec)) free_one(em->otu_vec);
  if (is_safe_ptr(em->val_vec)) free_one(em->val_vec);
  em->pos_vec = pos;
  em->otu_vec = otu;
  em->val_vec = val;
  em->nnz     = (int) nnz;
  em->n_otus  = tree->n_tips;
  return em;
}
