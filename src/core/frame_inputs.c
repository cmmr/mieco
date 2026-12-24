// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The data among a call's arguments, from their nodes: count tables, in
// each form that plans/core_call.md ("Nodes") lists.

#include "frame.h"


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
static int int_of (const mi_node *x, size_t k) {
  if (x && x->type == MI_T_INTEGER && x->n > k) return x->v.i[k];
  if (x && x->type == MI_T_DOUBLE  && x->n > k && fabs(x->v.d[k]) <= INT_MAX) return (int) x->v.d[k];
  return MI_NA_INT;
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
    t->n_rows   = int_of(dim, 0);
    t->n_cols   = int_of(dim, 1);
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
    t->n_rows   = int_of(mi_node_get(x, "Dim"), 0);
    t->n_cols   = int_of(mi_node_get(x, "Dim"), 1);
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
    t->n_rows   = int_of(mi_node_get(x, "nrow"), 0);
    t->n_cols   = int_of(mi_node_get(x, "ncol"), 0);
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
  if (m) t->margin = int_of(m, 0) == 2 ? 2 : 1;

  // At least one sample and one feature, and values to read.
  if (!t->values || t->values->n > INT_MAX || t->n_rows < 1 || t->n_cols < 1)
    t->form = MI_TABLE_NONE;
}

const mi_node *mi_table_names (const mi_table_t *t, int margin) {
  if (!t->dimnames) return NULL;
  const mi_node *nm = t->dimnames->v.list[margin - 1];
  return nm->type == MI_T_STRING ? nm : NULL;
}

ecomatrix_t *mi_table_matrix (const mi_table_t *t, int margin) {

  em_values_t  x  = values_of(t->values);
  int          n  = (int) t->values->n;
  ecomatrix_t *em =
      t->form == MI_TABLE_DENSE ? ecomatrix_from_dense(x, n, t->n_rows, t->n_cols, margin)
    : t->form == MI_TABLE_CSC   ? ecomatrix_from_csc(index_of(t->i), index_of(t->p), x, n, t->n_rows, t->n_cols, margin)
    : ecomatrix_from_triplets(index_of(t->i), index_of(t->j), x, n, t->base, t->n_rows, t->n_cols, margin);

  const mi_node *ids = mi_table_names(t, margin);
  if (ids && ids->n == (size_t) em->n_samples) em->sample_ids = ids->v.s;
  return em;
}
