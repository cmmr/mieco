// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Studies that a binding holds (dataset.h). What a function takes from one is
// what R's functions take from a "moxi" object: ported from native_counts(),
// native_data() (R/native_call.r) and data_from_counts() (R/design.r).

#include "dataset.h"
#include "call.h"
#include "frame_data.h"
#include "moxi_write.h"


//======================================================
// One, made and let go.
//======================================================

// The cells of a dense matrix where they lie, or copied: moxi's rows are the
// node's columns. Integers when the file has them, and they fit.
static mi_node *dense_cells (mi_dataset_t *d, uint32_t number, const moxi_matrix *m) {

  static const int na_int = MI_NA_INT;
  const double     na     = MI_NA_REAL;
  int              real   = m->elem_type == MOXI_FLOAT64 || m->elem_type == MOXI_FLOAT32;
  size_t           cells  = (size_t) m->n_rows * (size_t) m->n_cols;
  if (moxi_read_matrix_array(d->f, number, real ? MOXI_FLOAT64 : MOXI_INT32, &d->cells) == MOXI_OK && d->cells.data && !d->cells.validity) {
    // (An integer that is mieco's missing one is none: then as below.)
    int ok = real;
    if (!real) { ok = 1; for (size_t k = 0; k < cells && ok; k++) ok = ((const int32_t *) d->cells.data)[k] != MI_NA_INT; }
    if (ok) return mi_node_wrap(d->pool, real ? MI_T_DOUBLE : MI_T_INTEGER, d->cells.data, cells);
  }
  moxi_free_array(d->f, &d->cells);
  memset(&d->cells, 0, sizeof d->cells);
  for (;;) {
    mi_node   *x = mi_node_new(d->pool, real ? MI_T_DOUBLE : MI_T_INTEGER, cells);
    moxi_dense out;
    memset(&out, 0, sizeof out);
    out.type    = real ? MOXI_FLOAT64 : MOXI_INT32;
    out.missing = real ? (const void *) &na : (const void *) &na_int;
    out.data    = x->v.any;
    int rc = moxi_read_matrix_dense(d->f, number, 0, MOXI_ALL, &out);
    if (rc == MOXI_OK) return x;
    if (rc != MOXI_E_RANGE || real) mi_error("moxi: %s.", moxi_errmsg(d->f)); // # nocov
    real = 1;
  }
}

// Those of a sparse one, moxi's compressed rows, as the compressed columns of
// the Matrix package. (What isn't listed there is zero: of a matrix whose cells that
// aren't stored are missing, dense_cells() makes a table.)
static mi_node *sparse_cells (mi_dataset_t *d, uint32_t number) {
  const double na = MI_NA_REAL;
  moxi_sparse  s;
  memset(&s, 0, sizeof s);
  s.type    = MOXI_FLOAT64;
  s.missing = &na;
  if (moxi_read_matrix_sparse(d->f, number, 0, MOXI_ALL, &s) != MOXI_OK) mi_error("moxi: %s.", moxi_errmsg(d->f)); // # nocov
  mi_node *x = NULL;
  if (s.n_entries <= INT_MAX) {
    size_t   n = (size_t) s.n_entries, rows = (size_t) s.n_rows;
    mi_node *i = mi_node_new(d->pool, MI_T_INTEGER, n), *p = mi_node_new(d->pool, MI_T_INTEGER, rows + 1), *v = mi_node_new(d->pool, MI_T_DOUBLE, n);
    for (size_t k = 0; k < n; k++)     i->v.i[k] = (int) s.indices[k];
    for (size_t k = 0; k <= rows; k++) p->v.i[k] = (int) s.offsets[k];
    if (n) memcpy(v->v.d, s.values, n * sizeof(double));
    x = mi_node_new(d->pool, MI_T_LIST, 5);
    mi_node_set(d->pool, x, 0, "i", i);
    mi_node_set(d->pool, x, 1, "p", p);
    mi_node_set(d->pool, x, 2, "x", v);
    mi_node_set_attr(d->pool, x, "class", mi_node_string(d->pool, "dgCMatrix"));
  }
  moxi_free_sparse(d->f, &s);
  return x;
}

// One that is being made, until its call can't fail any more: an error frees it.
static mi_dataset_t *making = NULL;

void mi_dataset_made (void) {
  making = NULL;
  mi_moxi_outlive();
}

void mi_dataset_let_go (void) {
  mi_dataset_t *d = making;
  making = NULL;
  mieco_dataset_free(d);
}

mi_dataset_t *mi_dataset_new (moxi_file *f, const char *matrix, int sparse, const mi_source_t *src) {

  // The parts first: what is wrong with the file is said before anything is kept.
  mi_moxi_t part;
  mi_moxi_parts(f, matrix, MI_MOXI_DATA | MI_MOXI_TREE | MI_MOXI_TAXONOMY, src, &part);
  uint32_t    number = moxi_find_matrix(f, part.matrix, strlen(part.matrix));
  moxi_matrix m;
  moxi_get_matrix(f, number, &m);
  int zeros = (m.flags & MOXI_MATRIX_SPARSE) && !(m.flags & MOXI_MATRIX_IMPLICIT_MISSING);   // What it leaves out.
  if ((double) m.n_rows * (double) m.n_cols > INT_MAX && !(sparse && zeros))
    mi_input_error(src->arg, NULL, "%s: the matrix \"%s\" has more cells than a dense table can%s", src->label, part.matrix, zeros ? ": give `sparse`." : ".");

  mi_dataset_t *d = (mi_dataset_t *) calloc(1, sizeof(mi_dataset_t));
  if (!d) mi_no_memory("Insufficient memory."); // # nocov
  making  = d;
  d->f    = mi_moxi_take(f);
  d->pool = mi_pool_new();
  if (!d->pool) mi_no_memory("Insufficient memory."); // # nocov

  mi_node *x = sparse && zeros ? sparse_cells(d, number) : NULL;
  sparse = x != NULL;
  if (!x) x = dense_cells(d, number, &m);
  mi_node *dim = mi_node_new(d->pool, MI_T_INTEGER, 2), *dn = mi_node_new(d->pool, MI_T_LIST, 2);
  dim->v.i[0] = (int) m.n_cols;
  dim->v.i[1] = (int) m.n_rows;
  // (moxi's rows are the samples when `margin` is 1.)
  if (m.n_cols) dn->v.list[0] = mi_node_copy(d->pool, part.margin == 1 ? part.features : part.samples);
  if (m.n_rows) dn->v.list[1] = mi_node_copy(d->pool, part.margin == 1 ? part.samples : part.features);
  if (sparse) {
    mi_node_set(d->pool, x, 3, "Dim",      dim);
    mi_node_set(d->pool, x, 4, "Dimnames", dn);
  }
  else {
    mi_node_set_attr(d->pool, x, "dim",      dim);
    mi_node_set_attr(d->pool, x, "dimnames", dn);
  }
  mi_node_set_attr(d->pool, x, ".margin", mi_node_integer(d->pool, 3 - part.margin));
  mi_node_set_attr(d->pool, x, ".object", mi_node_logical(d->pool, 1));

#define KEEP(s) (part.s ? mi_node_copy(d->pool, part.s) : NULL)
  d->part.matrix          = mi_pool_string(d->pool, part.matrix);
  d->part.margin          = part.margin;
  d->part.counts          = x;
  d->part.samples         = KEEP(samples);
  d->part.features        = KEEP(features);
  d->part.data            = KEEP(data);
  d->part.taxonomy        = KEEP(taxonomy);
  d->part.tree            = KEEP(tree);
  for (int k = 0; k <= MI_KEY_CONTROLS; k++) d->part.key[k] = mi_pool_string(d->pool, part.key[k]);
  d->part.more_trees      = mi_pool_string(d->pool, part.more_trees);
  d->part.more_taxonomies = mi_pool_string(d->pool, part.more_taxonomies);
#undef KEEP
  return d;
}

void mieco_dataset_free (mi_dataset_t *d) {
  if (!d) return;
  if (d->cells.data) moxi_free_array(d->f, &d->cells);
  moxi_close(d->f);
  mi_pool_free(d->pool);
  free(d);
}

const mi_dataset_t *mi_dataset_in (const mi_node *x) {
  return x && x->type == MI_T_DATASET && x->n == 1 ? (const mi_dataset_t *) x->v.any : NULL;
}


//======================================================
// In the place of an argument.
//======================================================

// The functions whose call without `data` means something, for which the
// metadata of the counts is not taken: FROM_COUNTS_SKIP.
static const char *const SKIP[] = { "envfit", "forward_select", "bioenv" };

static int is_one_of (const char *s, const char *const *words, int n) {
  for (int k = 0; k < n; k++) if (strcmp(words[k], s) == 0) return 1;
  return 0;
}

static int has_arg (const mi_arg_t *table, const char *name) {
  for (const mi_arg_t *a = table; a && a->name; a++) if (strcmp(a->name, name) == 0) return 1;
  return 0;
}

// The node with the same values and attributes, to which others can be given.
static mi_node *own_node (const mi_node *x) {
  mi_node *out = mi_node_wrap(NULL, x->type, x->v.any, x->n);
  for (int k = 0; k < x->n_attr; k++) mi_node_set_attr(NULL, out, x->attr_name[k], x->attr[k]);
  return out;
}

static int is_column (const mi_node *data, const char *s) {
  const mi_node *names = mi_node_attr(data, "names");
  for (size_t k = 0; s && names && k < names->n; k++) if (strcmp(names->v.s[k], s) == 0) return 1;
  return 0;
}

// Whether an argument names columns of `data`: text that is all names of them,
// or a formula with one.
static int names_columns (const mi_node *x, const mi_node *data) {
  if (x->type == MI_T_FORMULA || (x->type == MI_T_STRING && x->n == 1 && x->v.s[0] && strchr(x->v.s[0], '~'))) {
    mi_formula_t     f;
    mi_formula_err_t err;
    mi_names_t       vars = { NULL, 0, 0 };
    if (mi_formula_parse(x->v.s[0], &f, &err)) return 0;   // (The function says what is wrong.)
    if (f.lhs) mi_expr_names(f.lhs, &vars);
    if (f.rhs) mi_expr_names(f.rhs, &vars);
    for (int k = 0; k < vars.n; k++) if (is_column(data, vars.s[k])) return 1;
    return 0;
  }
  if (x->type != MI_T_STRING || !x->n) return 0;
  for (size_t k = 0; k < x->n; k++) if (!is_column(data, x->v.s[k])) return 0;
  return 1;
}

// The arguments that take columns of `data`, one or `given`'s several, or a
// formula of them: text there can mean nothing else. (names_none() of R's;
// not `test_samples`, which may name a sample. test-native_data.r holds the
// list to the schema.)
static const char *const COLUMN_ARGS[] = {
  "batch", "conc", "folds", "given", "gradient", "groups", "load", "load_sd", "neg", "plots", "sources", "split", "states",
  "strata", "subgroups", "subjects", "time", "treatment", "trend", "y", "formula", "phi_formula", "reduced"
};
#define N_COLUMN_ARGS ((int) (sizeof(COLUMN_ARGS) / sizeof(COLUMN_ARGS[0])))

// Whether an argument names a column that `data` hasn't, which the function
// is to say, and not that `data` is missing.
static int names_none (const char *name, const mi_node *x, const mi_node *data) {
  const mi_node *rows = mi_node_attr(data, "row.names");
  if (!is_one_of(name, COLUMN_ARGS, N_COLUMN_ARGS)) return 0;
  if (x->type == MI_T_FORMULA) return 1;
  if (x->type != MI_T_STRING || !x->n) return 0;
  return strcmp(name, "given") == 0 || (x->n == 1 && !(rows && rows->n == 1));
}

// The arguments that a study's own keys can stand for, and which.
static const struct { const char *arg; int key; } KEY_ARGS[] = {
  { "subjects", MI_KEY_SUBJECT }, { "states", MI_KEY_TIME }, { "time", MI_KEY_TIME }, { "neg", MI_KEY_CONTROLS } };
#define N_KEY_ARGS ((int) (sizeof(KEY_ARGS) / sizeof(KEY_ARGS[0])))

int mi_key_arg (int k, const char *fn, const char *measure, const char **arg) {
  if (k >= N_KEY_ARGS) return -1;
  *arg = KEY_ARGS[k].arg;
  const mi_arg_t *a = mi_fn_args(fn);
  while (a && a->name && strcmp(a->name, *arg) != 0) a++;
  if (!a || !a->name) return MI_KEY_NONE;
  // (An argument that a call can be without is no default's to give: with `subjects`, a
  // test is another one. But for what else needs it: a summary over time; and controls.)
  int needs = a->def == MI_DEF_NONE || KEY_ARGS[k].key == MI_KEY_CONTROLS ||
              (strcmp(fn, "subject_summary") == 0 && measure && strncmp("mean", measure, strlen(measure)) != 0);   // (Or the start of a word.)
  return needs ? KEY_ARGS[k].key : MI_KEY_NONE;
}

// The arguments with those that the study's keys stand for, by the name of a column, as
// if the caller had named it: the study of `data`, or, without it, of `counts`. An
// argument that was given, NULL too, stays.
static const mi_node *with_keys (const char *fn, const mi_arg_t *table, const mi_node *args) {
  const mi_node      *data = mi_node_get(args, "data"), *measure = mi_node_get(args, "measure"), *names = mi_node_attr(args, "names");
  const mi_dataset_t *d    = mi_dataset_in(data && data->type != MI_T_NULL ? data : mi_node_get(args, "counts"));
  const char         *arg;
  if (!d || !has_arg(table, "data")) return args;
  mi_node *out = NULL;
  size_t   n   = args->n;
  for (int k = 0, key; (key = mi_key_arg(k, fn, measure && measure->type == MI_T_STRING && measure->n == 1 ? measure->v.s[0] : NULL, &arg)) >= 0; k++) {
    if (key == MI_KEY_NONE || !d->part.key[key] || mi_node_get(args, arg)) continue;
    if (!out) {
      out = mi_node_new(NULL, MI_T_LIST, args->n + (size_t) N_KEY_ARGS);
      for (size_t j = 0; j < args->n; j++) mi_node_set(NULL, out, j, names->v.s[j], args->v.list[j]);
    }
    mi_node_set(NULL, out, n++, arg, mi_node_string(NULL, d->part.key[key]));
  }
  if (!out) return args;
  out->n = n;
  mi_node_attr(out, "names")->n = n;
  return out;
}

const mi_node *mi_dataset_args (const char *fn, const mi_arg_t *table, const mi_node *args) {

  int found = 0;
  for (size_t k = 0; args && args->type == MI_T_LIST && k < args->n; k++) found |= args->v.list[k]->type == MI_T_DATASET;
  const mi_node *names = found ? mi_node_attr(args, "names") : NULL;
  if (!names || *fn == '.') return args;   // (Those of the bindings take one as it is.)
  args  = with_keys(fn, table, args);
  names = mi_node_attr(args, "names");

  const mi_dataset_t *counts = mi_dataset_in(mi_node_get(args, "counts"));
  const mi_node      *tree = mi_node_get(args, "tree"), *data = mi_node_get(args, "data");
  mi_node *out = mi_node_new(NULL, MI_T_LIST, args->n + 1);
  size_t   n   = 0;
  for (size_t k = 0; k < args->n; k++) {
    const char         *name = names->v.s[k];
    const mi_node      *x    = args->v.list[k];
    const mi_dataset_t *d    = mi_dataset_in(x);
    if (d && strcmp(name, "tree") == 0) {
      if (d->part.more_trees) mi_warning("%s", d->part.more_trees);
      if (!d->part.tree) mi_input_error("tree", NULL, "`tree`: the dataset has no tree of its features to use.");
      x = d->part.tree;
    }
    else if (d && strcmp(name, "data") == 0) x = d->part.data ? d->part.data : mi_node_null(NULL);
    else if (d) {
      mi_node *own = own_node(d->part.counts);
      if (d == counts && has_arg(table, "tree") && (!tree || tree->type == MI_T_NULL)) {
        if (d->part.more_trees) mi_warning("%s", d->part.more_trees);
        if (d->part.tree) mi_node_set_attr(NULL, own, "tree", d->part.tree);
      }
      static const char *const ROLLS[] = { "count_rollup", "lefse", "da_test", "da_sensitivity" };
      if (is_one_of(fn, ROLLS, 4)) mi_node_set_attr(NULL, own, ".taxonomy", d->part.taxonomy ? d->part.taxonomy : mi_node_logical(NULL, MI_NA_INT));
      x = own;
    }
    mi_node_set(NULL, out, n++, name, (mi_node *) x);
  }

  // The metadata of the counts, when an argument names a column of it, or
  // one that it hasn't. (da_sensitivity() passes both on.)
  if (strcmp(fn, "da_sensitivity") == 0) table = mi_fn_args("da_test");
  if (counts && counts->part.data && (!data || data->type == MI_T_NULL) && has_arg(table, "data") && !is_one_of(fn, SKIP, 3)) {
    int take = strcmp(fn, "phylo_signal") == 0;
    for (size_t k = 0; k < args->n && !take; k++) {
      const mi_arg_t *a = table;
      while (a->name && strcmp(a->name, names->v.s[k]) != 0) a++;
      if (a->name && (a->def == MI_DEF_STRING || a->def == MI_DEF_CHOICES)) continue;   // (The name of a method.)
      take = strcmp(names->v.s[k], "counts") != 0 && strcmp(names->v.s[k], "data") != 0 && names_columns(args->v.list[k], counts->part.data);
    }
    for (size_t k = 0; k < args->n && !take; k++) {
      const mi_arg_t *a = table;
      while (a->name && strcmp(a->name, names->v.s[k]) != 0) a++;
      if (a->name && a->def != MI_DEF_STRING && a->def != MI_DEF_CHOICES) take = names_none(a->name, args->v.list[k], counts->part.data);
    }
    if (take) {
      mi_node *own = own_node(counts->part.data);
      mi_node_set_attr(NULL, own, ".found", mi_node_logical(NULL, 1));
      size_t at = n;
      for (size_t k = 0; k < args->n; k++) if (strcmp(names->v.s[k], "data") == 0) at = k;   // (A NULL.)
      mi_node_set(NULL, out, at, "data", own);
      if (at == n) n++;
    }
  }
  out->n = n;
  mi_node_attr(out, "names")->n = n;
  return out;
}
