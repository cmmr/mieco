// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The functions of a tree by name (plans/core_call.md): read_tree(),
// root_midpoint() and prune_tree(), whose result is a tree. Ported from mieco's
// own R code (MIT, the owner's): R/read_tree.r, R/root_midpoint.r and
// R/prune_tree.r. The work is read_tree.c's, root_midpoint.c's and
// prune_tree.c's.

#include "eco.h"
#include "call.h"
#include "prune_tree.h"
#include "root_midpoint.h"
#include "text_table.h"


//======================================================
// tree_check(), and warn_unrooted().
//======================================================
#define BAD(...) mi_input_error("tree", NULL, __VA_ARGS__)

void mi_tree_check (const mi_node *x, int lengths, mi_phylo_t *out) {

  memset(out, 0, sizeof(*out));
  if (!x || x->type != MI_T_LIST || !mi_node_inherits(x, "phylo")) BAD("`tree` must be a phylo object, e.g. from read_tree().");
  const mi_node *edge = mi_element(x, "edge"), *dim = mi_node_attr(edge, "dim"), *tips = mi_element(x, "tip.label"), *nn = mi_element(x, "Nnode");
  if (!dim || dim->n != 2 || mi_int_of(dim, 1) != 2 || !mi_is_numeric(edge) || mi_any_missing(edge))
    BAD("`tree` must have an `edge` matrix of two columns of node numbers.");
  if (!tips || tips->n < 2) BAD("`tree` must have at least two tips.");
  double n_node;
  if (!nn || !mi_one_number(nn, &n_node) || n_node < 1) BAD("`tree` must have `Nnode`, the number of internal nodes.");

  const double *e = mi_doubles(edge);
  int           E = mi_int_of(dim, 0), T = (int) tips->n, N = T + (int) n_node, n_child = 0;
  for (size_t k = 0; k < edge->n; k++)
    if (!(e[k] >= 1 && e[k] <= N) || floor(e[k]) != e[k]) BAD("`tree` has node numbers outside 1 to Ntip + Nnode (%d).", N);
  char *child = (char *) mi_alloc((size_t) N + 1, 1), *parent = (char *) mi_alloc((size_t) N + 1, 1);
  int   twice = 0, of_tip = 0;
  memset(child,  0, (size_t) N + 1);
  memset(parent, 0, (size_t) N + 1);
  for (int k = 0; k < E; k++) {
    int p = (int) e[k], c = (int) e[k + E];
    twice   |= child[c];
    n_child += !child[c];
    of_tip  |= p <= T;
    child[c] = parent[p] = 1;
  }
  if (twice)            BAD("`tree` has a node with more than one parent.");
  if (N - n_child != 1) BAD("`tree` must have one root; it has %d.", N - n_child);
  for (int v = 1; v <= T; v++) if (!child[v]) BAD("`tree` has a tip with no parent.");
  if (of_tip)           BAD("`tree` has a tip (node 1 to Ntip) with children.");
  for (int v = T + 1; v <= N; v++) if (!parent[v]) BAD("`tree` has an internal node without children.");

  const mi_node *len = mi_element(x, "edge.length"), *nodes = mi_element(x, "node.label");
  if (!len || !len->n) {
    if (lengths) BAD("`tree` needs branch lengths (`edge.length`) for midpoint rooting.");
  }
  else {
    int bad = 0;
    if (!mi_is_numeric(len) || len->n != (size_t) E) BAD("`tree` must have one branch length per row of `edge`.");
    out->tree.length = mi_doubles(len);
    for (int k = 0; k < E; k++) bad += !mi_isfinite(out->tree.length[k]);
    if (bad) BAD("`tree` has %d missing or infinite branch lengths.", bad);
  }
  if (nodes && (double) nodes->n != n_node) BAD("`tree` must have one node label per internal node, or none.");

  out->tips         = tips;
  out->nodes        = nodes;
  out->tree.edge    = mi_integers(edge);
  out->tree.n_edges = E;
  out->tree.n_nodes = N - T;
  out->tree.n_tips  = T;
  out->tree.tips    = mi_labels(tips);
}
#undef BAD

void mi_warn_unrooted_tree (const mi_tree_t *t) {
  mi_frame_t f;
  f.tree = *t;
  mi_warn_unrooted(&f);
}

// A tree as ape has it. The elements of `more` follow, by name, those not NULL.
static mi_node *as_phylo (mi_node *tree) {
  size_t m = 0;
  for (size_t k = 0; k < tree->n; k++) if (tree->v.list[k]->type != MI_T_NULL) m++;
  mi_node *out = mi_node_new(mi_result_pool(), MI_T_LIST, m);
  m = 0;
  for (size_t k = 0; k < tree->n; k++) if (tree->v.list[k]->type != MI_T_NULL) mi_node_set(mi_result_pool(), out, m++, mi_data_name(tree, (int) k), tree->v.list[k]);
  mi_set(out, "class", mi_string("phylo"));
  mi_set(out, "order", mi_string("cladewise"));
  return out;
}

static mi_node *edge_matrix (const int *edge, int E) {
  const int dim[] = { E, 2 };
  mi_node  *x     = mi_ints(edge, 2 * E);
  mi_set(x, "dim", mi_ints(dim, 2));
  return x;
}


//======================================================
// root_midpoint()
//======================================================
static mi_node *run_root_midpoint (const mi_node *args) {

  mi_frame_t      f;
  mi_phylo_t      t;
  midpoint_tree_t r;
  mi_node        *labels = NULL;
  mi_frame_begin(&f, "root_midpoint", args);
  const mi_node *by = mi_frame_value(&f, "edge_labels");
  if (by->type != MI_T_LOGICAL || by->n != 1 || by->n_attr || by->v.i[0] == MI_NA_INT)
    mi_input_error("edge_labels", NULL, "`edge_labels` must be TRUE or FALSE.");
  mi_tree_check(mi_frame_value(&f, "tree"), 1, &t);
  root_midpoint(t.tree.edge, t.tree.n_edges, t.tree.length, t.tree.n_tips, by->v.i[0], &r);
  if (t.nodes) {
    // (A factor's are its codes.)
    mi_node      codes = *t.nodes;
    codes.n_attr       = 0;
    const char **s     = mi_labels(&codes), **own = (const char **) mi_alloc((size_t) r.n_int + 1, sizeof(char *));
    for (int k = 0; k < r.n_int; k++) own[k] = r.node_src[k] > 0 ? s[r.node_src[k] - t.tree.n_tips - 1] : "";
    labels = mi_strings(own, r.n_int);
  }
  return as_phylo(mi_list(
    5, "edge", edge_matrix(r.edge, r.n_edges), "edge.length", mi_numbers(r.len, r.n_edges, NULL), "Nnode", mi_int(r.n_int),
    "tip.label", mi_result_node(t.tips), "node.label", labels ));
}


//======================================================
// prune_tree()
//======================================================

// prune_tips(): the labels that `tips` names, each once: labels, or a count
// table's features.
static const mi_node *tips_of (const mi_frame_t *f) {
  static const char *const WHAT = "`tips` must be tip labels (a character vector) or a count table with feature names.";
  const mi_node *x = mi_frame_value(f, "tips");
  mi_table_t     t;
  double         margin;
  if (mi_node_inherits(x, "factor")) x = mi_strings(mi_labels(x), (int) x->n);
  if (x->type == MI_T_STRING && !mi_node_attr(x, "dim")) {
    if (mi_any_missing(x)) mi_input_error("tips", NULL, "`tips` has missing (NA) labels.");
    return x;
  }
  if (x->type == MI_T_NULL || (mi_is_atomic(x) && !mi_node_attr(x, "dim"))) mi_input_error("tips", NULL, "%s", WHAT);
  if (!mi_one_number(mi_frame_value(f, "margin"), &margin) || (margin != 1 && margin != 2)) mi_input_error("margin", NULL, "`margin` must be 1 or 2.");
  if (mi_node_inherits(x, "data.frame") && mi_df_matrix(x)) x = mi_df_matrix(x);
  mi_table_read(x, &t);
  if (t.form == MI_TABLE_NONE) mi_input_error("tips", NULL, "%s", WHAT);
  x = mi_table_names(&t, 3 - (t.margin ? t.margin : (int) margin));
  if (!x || !x->n) mi_input_error("tips", NULL, "`tips` is a count table without feature names.");
  return x;
}

static mi_node *run_prune_tree (const mi_node *args) {

  mi_frame_t    f;
  mi_phylo_t    t;
  pruned_tree_t r;
  mi_frame_begin(&f, "prune_tree", args);
  const mi_node *root = mi_frame_value(&f, "root");
  int            both = root->type == MI_T_STRING && root->n == 2 && !root->n_attr && mi_given(&f, "root");
  if (both) both = root->v.s[0] && root->v.s[1] && strcmp(root->v.s[0], "mrca") == 0 && strcmp(root->v.s[1], "keep") == 0;
  int mrca = !mi_given(&f, "root") || both;
  if (!mrca && (root->type != MI_T_STRING || root->n != 1 || !root->v.s[0] || (strcmp(root->v.s[0], "mrca") != 0 && strcmp(root->v.s[0], "keep") != 0)))
    mi_input_error("root", NULL, "`root` must be \"mrca\" or \"keep\".");
  mi_tree_check(mi_frame_value(&f, "tree"), 0, &t);

  const mi_node *tips = tips_of(&f);
  int            T = t.tree.n_tips, n = (int) tips->n, m = 0, *at, *once, *in, *keep = (int *) mi_alloc((size_t) T + 1, sizeof(int));
  const char   **who = (const char **) mi_alloc((size_t) n + (size_t) T + 1, sizeof(char *));
  if (!n) mi_input_error("tips", NULL, "`tips` must name at least one tip of `tree`.");
  mi_match_names(tips->v.s, n, t.tree.tips, T, &at);
  mi_match_names(tips->v.s, n, tips->v.s, n, &once);
  for (int k = 0; k < n; k++) if (at[k] < 0 && (once[k] == k || !tips->v.s[k])) who[m++] = tips->v.s[k];
  if (m) mi_input_error("tips", NULL, "%d of `tips` %s not in `tree`: %s.", m, m > 1 ? "are" : "is", mi_name_list(who, m));
  mi_match_names(t.tree.tips, T, tips->v.s, n, &in);
  mi_match_names(t.tree.tips, T, t.tree.tips, T, &once);
  char *told = (char *) mi_alloc((size_t) T + 1, 1);
  memset(told, 0, (size_t) T + 1);
  for (int k = 0; k < T; k++) {
    keep[k] = in[k] >= 0;
    if (keep[k] && once[k] != k && !told[once[k]]) { told[once[k]] = 1; who[m++] = t.tree.tips[k]; }
  }
  if (m) mi_input_error("tree", NULL, "`tree` has duplicated tip labels: %s.", mi_name_list(who, m));

  prune_tree(t.tree.edge, t.tree.n_edges, t.tree.length, T, keep, !mrca && !root->n_attr && strcmp(root->v.s[0], "keep") == 0, &r);
  for (int k = 0; k < r.n_tips; k++) r.tips[k]--;
  for (int k = 0; k < r.n_int; k++)  r.nodes[k] -= T + 1;
  return as_phylo(mi_list(
    5, "edge", edge_matrix(r.edge, r.n_edges), "Nnode", mi_int(r.n_int), "tip.label", mi_take(t.tips, r.tips, r.n_tips),
    "edge.length", r.len ? mi_numbers(r.len, r.n_edges, NULL) : NULL, "node.label", t.nodes ? mi_take(t.nodes, r.nodes, r.n_int) : NULL ));
}


//======================================================
// read_tree(). A file is the binding's to read: it gives
// the text, with the attribute `.file`.
//======================================================
static mi_node *run_read_tree (const mi_node *args) {

  static const char *const YES[] = { "TRUE", "true", "T", "True", NULL }, *const NO[] = { "FALSE", "false", "F", "False", NULL };
  mi_frame_t f;
  mi_frame_begin(&f, "read_tree", args);
  const mi_node *x = mi_frame_value(&f, "newick"), *u = mi_frame_value(&f, "underscores");
  const char    *s = x && x->type == MI_T_STRING && x->n == 1 ? x->v.s[0] : NULL;
  int            file = mi_node_attr(x, ".file") != NULL, under = -1;
  if (s && !file) s += strspn(s, " \t\r\n");
  if (!s || (!file && !*s)) mi_input_error("newick", NULL, "`newick` must be a character string.");
  if (u->type == MI_T_LIST && u->n == 1) u = u->v.list[0];
  if (u->n == 1) {
    if (u->type == MI_T_LOGICAL || (u->type == MI_T_INTEGER && !mi_node_attr(u, "levels"))) under = u->v.i[0] == MI_NA_INT ? -1 : u->v.i[0] != 0;
    else if (u->type == MI_T_DOUBLE) under = mi_isnan(u->v.d[0]) ? -1 : u->v.d[0] != 0;
    else for (int k = 0; k < 4 && mi_label(u, 0); k++) under = strcmp(mi_label(u, 0), YES[k]) == 0 ? 1 : strcmp(mi_label(u, 0), NO[k]) == 0 ? 0 : under;
  }
  if (under < 0) mi_input_error("underscores", NULL, "`underscores` must be TRUE or FALSE.");
  if (!file && *s != '(' && *s != '[')
    mi_not_native("newick", "mieco's core reads a tree from its text, and not from a file: give the file's text.");
  size_t n = strlen(s);
  while (!file && n && strchr(" \t\r\n", s[n - 1])) n--;
  return mi_result_node(mi_tree_text_read(mi_text("%.*s", (int) n, s), n, under, NULL));
}


static const mi_arg_t ARGS_READ[] = { MI_ARG("newick"), MI_ARG_LGL("underscores", 0), MI_ARGS_END };
static const mi_arg_t ARGS_ROOT[] = { MI_ARG("tree"), MI_ARG_LGL("edge_labels", 0), MI_ARGS_END };
static const mi_arg_t ARGS_PRUNE[] = {
  MI_ARG("tree"), MI_ARG("tips"), MI_ARG_CHOICES("root", "mrca keep"), MI_ARG_INT("margin", 1), MI_ARGS_END };

const mi_fn_t FNS_TREES[] = {
  { "read_tree",     run_read_tree,     ARGS_READ },
  { "root_midpoint", run_root_midpoint, ARGS_ROOT },
  { "prune_tree",    run_prune_tree,    ARGS_PRUNE },
  { NULL, NULL, NULL }
};
