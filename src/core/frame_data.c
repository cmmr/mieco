// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Sample metadata in a call by name (frame_data.h): `data`, the arguments with
// a value per sample, and the rule for missing values. Ported from mieco's own
// R code (MIT, the owner's), whose functions are named at each part:
// R/design.r, R/alpha_tests.r, R/pairwise.r.

#include "eco.h"
#include "frame_data.h"
#include "call.h"

#include <stdarg.h>


//======================================================
// `data` (alpha_data(), R/alpha_tests.r; the row names,
// .row_names_info()).
//======================================================
// The rows' names, when they have names of their own: text, or numbers that
// are not 1 .. n in order.
static void read_rows (const mi_node *x, mi_data_t *d) {
  const mi_node *rn = mi_node_attr(x, "row.names");
  d->rows = NULL;
  if (!rn) { int p; mi_data_dim(x, &d->n, &p); return; }
  if (rn->type == MI_T_INTEGER) {
    // R's short forms: c(NA, -n), and c(NA, n) for numbers that count as names.
    if (rn->n == 2 && rn->v.i[0] == MI_NA_INT) {
      d->n = abs(rn->v.i[1]);
      if (rn->v.i[1] <= 0) return;
    }
    else {
      size_t k = 0;
      while (k < rn->n && rn->v.i[k] == (int) k + 1) k++;
      d->n = (int) rn->n;
      if (k == rn->n) return;
    }
    const char **s = (const char **) mi_alloc((size_t) d->n + 1, sizeof(char *));
    for (int i = 0; i < d->n; i++) s[i] = mi_text("%d", rn->n == (size_t) d->n && rn->v.i[0] != MI_NA_INT ? rn->v.i[i] : i + 1);
    d->rows = s;
    return;
  }
  d->n    = (int) rn->n;
  d->rows = mi_labels(rn);
}

static int all_different (const char *const *s, int n) {
  int *at;
  if (mi_match_names(s, n, s, n, &at)) return 0;   // (A missing one.)
  for (int k = 0; k < n; k++) if (at[k] != k) return 0;
  return 1;
}

const char *const *mi_make_unique (const char *const *s, int n) {
  if (all_different(s, n)) return s;
  mi_names_t   own = { NULL, 0, 0 };
  const char **out = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
  for (int k = 0; k < n; k++) mi_names_add(&own, s[k] ? s[k] : "NA");
  int *at;
  mi_match_names(s, n, s, n, &at);
  for (int k = 0; k < n; k++) {
    out[k] = s[k] ? s[k] : "NA";
    for (int j = 1; at[k] >= 0 && at[k] != k; j++) {
      const char *t = mi_text("%s.%d", s[k], j);
      int         m = own.n;
      mi_names_add(&own, t);
      if (own.n > m) { out[k] = t; break; }
    }
  }
  return out;
}

const mi_node *mi_columns_named (const mi_node *x) {
  if (!x || x->type != MI_T_LIST || !mi_node_inherits(x, "data.frame")) return x;
  const mi_node *names = mi_node_attr(x, "names");
  int            all   = names && names->type == MI_T_STRING && names->n == x->n, lost = !all;
  for (size_t j = 0; all && j < x->n; j++) lost |= !names->v.s[j];
  if (!lost || !x->n) return x;
  mi_pool *pool = mi_result_pool();
  mi_node *out  = mi_node_new(pool, MI_T_NULL, 0), *own = mi_node_new(pool, MI_T_STRING, x->n);
  for (size_t j = 0; j < x->n; j++) own->v.s[j] = !all ? mi_pool_string(pool, mi_text("V%d", (int) j + 1)) : names->v.s[j] ? names->v.s[j] : "NA";
  *out = *x;
  out->n_attr = 0;
  mi_node_set_attr(pool, out, "names", own);
  for (int a = 0; a < x->n_attr; a++) if (strcmp(x->attr_name[a], "names") != 0) mi_node_set_attr(pool, out, x->attr_name[a], x->attr[a]);
  return out;
}

int mi_data_read (const mi_node *x, mi_data_t *d, mi_formula_err_t *err) {

  static const char *const NO_DATA = "`data` must be a data.frame, matrix, vector, or factor.";
  memset(d, 0, sizeof(*d));
  memset(err, 0, sizeof(*err));
  if (!x || x->type == MI_T_NULL) return MI_F_OK;
  const mi_node *dim = mi_node_attr(x, "dim");

  if (x->type == MI_T_LIST && mi_node_inherits(x, "data.frame")) d->node = mi_columns_named(x);

  // A vector is its one column, `group`.
  else if (!dim && mi_is_atomic(x)) {
    mi_node       *df    = mi_df_new((int) x->n);
    const mi_node *names = mi_node_attr(x, "names");
    int           *all   = (int *) mi_alloc(x->n + 1, sizeof(int));
    for (size_t k = 0; k < x->n; k++) all[k] = (int) k;
    mi_node *col = mi_take(x, all, (int) x->n);
    mi_node_set_attr(mi_result_pool(), col, "names", NULL);
    mi_df_add(df, "group", col);
    if (names && names->type == MI_T_STRING && all_different(names->v.s, (int) names->n)) mi_df_row_names(df, names->v.s);
    d->node = df;
  }

  // A matrix, column by column, as as.data.frame() has it.
  else if (dim && dim->n == 2 && x->type >= MI_T_LOGICAL && x->type <= MI_T_LIST) {
    int            n  = mi_int_of(dim, 0), p = mi_int_of(dim, 1);
    const mi_node *dn = mi_node_attr(x, "dimnames");
    const mi_node *rn = dn && dn->type == MI_T_LIST && dn->n == 2 ? dn->v.list[0] : NULL, *cn = rn ? dn->v.list[1] : NULL;
    mi_node       *df = mi_df_new(n), *names = mi_node_new(mi_result_pool(), MI_T_STRING, (size_t) p);
    int           *at = (int *) mi_alloc((size_t) n + 1, sizeof(int));
    mi_node       *cols = mi_node_new(mi_result_pool(), MI_T_LIST, (size_t) p);
    mi_node        bare = *x;
    bare.n_attr = 0;
    for (int j = 0; j < p; j++) {
      for (int i = 0; i < n; i++) at[i] = i + j * n;
      cols->v.list[j] = mi_take(&bare, at, n);
      names->v.s[j]   = cn && cn->type == MI_T_STRING ? cn->v.s[j] : mi_pool_string(mi_result_pool(), mi_text("V%d", j + 1));
    }
    df->v.list = cols->v.list;
    df->n      = (size_t) p;
    mi_node_set_attr(mi_result_pool(), df, "names", names);
    if (rn && rn->type == MI_T_STRING) mi_df_row_names(df, mi_make_unique(rn->v.s, n));
    d->node = df;
  }
  else {
    mi_formula_fail(err, MI_F_DATA, "data", NO_DATA);
    return MI_F_DATA;
  }
  read_rows(d->node, d);
  return MI_F_OK;
}

const mi_node *mi_df_matrix (const mi_node *x) {
  mi_data_t        d;
  mi_formula_err_t err;
  int              dbl = 0;
  if (mi_data_read(x, &d, &err)) return NULL; // # nocov: a data frame can be read
  for (size_t j = 0; j < x->n; j++) {
    const mi_node *c = x->v.list[j];
    if (!(mi_is_numeric(c) || c->type == MI_T_LOGICAL) || mi_node_attr(c, "dim") || c->n != (size_t) d.n) return NULL;
    dbl |= c->type == MI_T_DOUBLE;
  }
  int      n = d.n, p = (int) x->n;
  mi_node *m = mi_node_new(mi_result_pool(), dbl ? MI_T_DOUBLE : MI_T_INTEGER, (size_t) n * (size_t) p), *dn = mi_node_new(mi_result_pool(), MI_T_LIST, 2);
  const int dim[] = { n, p };
  for (int j = 0; j < p && n; j++) {
    const mi_node *c = x->v.list[j];
    if (!dbl) memcpy(m->v.i + (size_t) j * (size_t) n, c->v.i, (size_t) n * sizeof(int));
    else for (int i = 0; i < n; i++)
      m->v.d[i + (size_t) j * (size_t) n] = c->type == MI_T_DOUBLE ? c->v.d[i] : c->v.i[i] == MI_NA_INT ? MI_NA_REAL : c->v.i[i];
  }
  if (d.rows) dn->v.list[0] = mi_strings(d.rows, n);
  if (mi_node_attr(x, "names")) dn->v.list[1] = mi_result_node(mi_node_attr(x, "names"));
  mi_set(m, "dim",      mi_ints(dim, 2));
  mi_set(m, "dimnames", dn);
  return m;
}

const mi_node *mi_sample_data (const mi_node *x) {

  if (!x || x->type != MI_T_LIST || !mi_node_inherits(x, "data.frame")) return x;
  x = mi_columns_named(x);
  const mi_node *rn = mi_node_attr(x, "row.names"), *s = mi_node_get(x, ".sample");
  if (rn && rn->type == MI_T_STRING) return x;
  if (!s || (s->type != MI_T_STRING && !mi_node_inherits(s, "factor"))) return x;
  const char **id = mi_labels(s);
  if (!s->n || !all_different(id, (int) s->n)) return x;
  for (size_t k = 0; k < s->n; k++) if (!*id[k]) return x;

  mi_node *df = mi_df_new((int) s->n);
  for (size_t k = 0; k < x->n; k++)
    if (strcmp(mi_data_name(x, (int) k), ".sample") != 0 && x->v.list[k]->n == s->n)
      mi_df_add(df, mi_data_name(x, (int) k), x->v.list[k]);
  mi_df_row_names(df, id);
  return df;
}


//======================================================
// The samples of an input (na_input_samples()).
//======================================================
static const char *const *labels_of (const mi_node *names, int n) {
  if (!names || names->type == MI_T_NULL || names->n != (size_t) n) return NULL;
  return mi_labels(names);
}

// Those of DIST_PARALLEL (R/dist_clust.r): attributes with a value per
// distance.
static int is_parallel (const mi_node *x, int a) {
  static const char *const PER_PAIR[] = { "p_value", "stability", "n_pairs", "beta_mntd", "null_mean", "null_sd", "bray", "shared" };
  for (size_t k = 0; k < sizeof(PER_PAIR) / sizeof(PER_PAIR[0]); k++)
    if (strcmp(x->attr_name[a], PER_PAIR[k]) == 0) return x->attr[a]->n == x->n;
  return 0;
}

// Distances among the m samples `at` (from 0) of the n of a `dist`, in this
// order, with its attributes.
static mi_node *take_dist (const mi_node *x, int n, const int *at, int m) {
  mi_pool *pool = mi_result_pool();
  size_t   len  = (size_t) m * (size_t) (m > 0 ? m - 1 : 0) / 2, p = 0;
  int     *cell = (int *) mi_alloc(len + 1, sizeof(int));
  for (int j = 0; j < m; j++)
    for (int i = j + 1; i < m; i++) {
      double lo = at[i] < at[j] ? at[i] : at[j], hi = at[i] < at[j] ? at[j] : at[i];
      cell[p++] = (int) (lo * (n - (lo + 1) / 2) + (hi - lo) - 1);
    }
  mi_node bare = *x;
  bare.n_attr  = 0;
  mi_node *out = mi_take(&bare, cell, (int) len);
  for (int a = 0; a < x->n_attr; a++) {
    const mi_node *v = x->attr[a];
    mi_node       *w;
    if      (strcmp(x->attr_name[a], "Size")   == 0) w = mi_int(m);
    else if (strcmp(x->attr_name[a], "Labels") == 0 && v->n == (size_t) n) w = mi_take(v, at, m);
    else if (is_parallel(x, a)) w = mi_take(v, cell, (int) len);
    else w = mi_result_node(v);
    mi_node_set_attr(pool, out, x->attr_name[a], w);
  }
  return out;
}

// A clustered dist goes back to the order of its input.
static const mi_node *input_order (const mi_node *x, int n) {
  const mi_node *o = mi_node_attr(x, "order"), *lab = mi_node_attr(x, "Labels");
  if (!mi_is_numeric(o) || o->n != (size_t) n) return x;
  const int *ord = mi_integers(o);
  int *back = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  for (int k = 0; k < n; k++) back[k] = -1;
  for (int k = 0; k < n; k++) {
    if (ord[k] < 1 || ord[k] > n || back[ord[k] - 1] >= 0) return x;
    back[ord[k] - 1] = k;
  }
  int own = lab && lab->type == MI_T_STRING && lab->n == (size_t) n;   // Labels that only number the samples.
  for (int k = 0; k < n && own; k++) own = lab->v.s[k] && strcmp(lab->v.s[k], mi_text("%d", ord[k])) == 0;
  mi_node *out = take_dist(x, n, back, n);
  if (own) mi_node_set_attr(mi_result_pool(), out, "Labels", NULL);
  mi_node_set_attr(mi_result_pool(), out, "order", NULL);
  return out;
}

int mi_samples_read (const mi_frame_t *f, const mi_node *x, const char *name, int margin, mi_samples_t *s) {

  memset(s, 0, sizeof(*s));
  if (!x || x->type == MI_T_NULL) return 0;
  // (Distances as a data frame.)
  if (strcmp(name, "dm") == 0 && mi_node_inherits(x, "data.frame") && mi_df_matrix(x)) x = mi_df_matrix(x);
  s->x = x;
  const mi_node *dim = mi_node_attr(x, "dim"), *names = mi_node_attr(x, "dimnames");
  int is_dm = strcmp(name, "dm") == 0, is_counts = strcmp(name, "counts") == 0;
  int plain = x->type == MI_T_LIST && !mi_node_inherits(x, "data.frame") && !dim;
  if (!margin && is_counts) {
    double m;
    const mi_node *v = mi_frame_value(f, "margin");
    margin = v && mi_one_number(v, &m) && (m == 1 || m == 2) ? (int) m : 0;
  }

  // Several matrices of distances, or tables, of the first one's samples.
  if (plain && x->n && (is_dm || is_counts) && !mi_node_inherits(x, "dist") && !mi_node_inherits(x, "simple_triplet_matrix") &&
      !mi_node_inherits(x, "dgCMatrix") && !mi_node_inherits(x, "dgTMatrix") && !mi_node_inherits(x, "dgeMatrix")) {
    if (is_counts && !margin) return 0;   // (`margin` by table)
    s->kind = MI_S_LIST;
    s->els  = (mi_samples_t *) mi_alloc(x->n, sizeof(mi_samples_t));
    for (size_t k = 0; k < x->n; k++) if (!mi_samples_read(f, x->v.list[k], is_dm ? "dm" : "x", is_dm ? 0 : margin, &s->els[k])) return 0;
    s->n      = s->els[0].n;
    s->labels = s->els[0].labels;
    return 1;
  }

  if (mi_node_inherits(x, "dist")) {
    s->kind = MI_S_DIST;
    s->n    = mi_int_of(mi_node_attr(x, "Size"), 0);
    if (s->n == MI_NA_INT || mi_node_attr(x, "Size")->n != 1 || (double) x->n != (double) s->n * (s->n - 1) / 2) return 0;
    s->x      = input_order(x, s->n);
    s->labels = labels_of(mi_node_attr(s->x, "Labels"), s->n);
    return 1;
  }
  if (is_dm && dim && dim->n == 2) {
    s->kind = MI_S_SQUARE;
    s->n    = mi_int_of(dim, 0);
    if (s->n != mi_int_of(dim, 1)) return 0;
    if (names && names->type == MI_T_LIST && names->n == 2)
      s->labels = labels_of(names->v.list[names->v.list[0]->type == MI_T_NULL], s->n);
    return 1;
  }

  if (is_counts || (margin && strcmp(name, "x") == 0)) {
    mi_table_t t;
    mi_table_read(x, &t);
    // (A matrix without rows or columns, which the function will refuse, has
    // samples all the same.)
    if (t.form == MI_TABLE_NONE && !(dim && dim->n == 2)) return 0;
    s->kind   = MI_S_TABLE;
    s->margin = t.margin ? t.margin : margin;
    if (!s->margin) return 0;
    s->n = s->margin == 1 ? t.n_rows : t.n_cols;
    const mi_node *ids = mi_table_names(&t, s->margin);
    if (ids) s->labels = ids->v.s;
    return 1;
  }

  if (mi_node_inherits(x, "data.frame")) {
    mi_data_t        d;
    mi_formula_err_t err;
    if (mi_data_read(x, &d, &err)) return 0; // # nocov: a data frame can be read
    s->kind   = MI_S_ROWS;
    s->n      = d.n;
    s->labels = d.rows;
    return 1;
  }
  if (dim && dim->n == 2 && x->type != MI_T_NULL) {
    s->kind = MI_S_ROWS;
    s->n    = mi_int_of(dim, 0);
    if (names && names->type == MI_T_LIST && names->n == 2) s->labels = labels_of(names->v.list[0], s->n);
    return 1;
  }
  if (mi_is_atomic(x) && !dim) {
    s->kind   = MI_S_VECTOR;
    s->n      = (int) x->n;
    s->labels = labels_of(mi_node_attr(x, "names"), s->n);
    return 1;
  }
  return 0;
}


//======================================================
// Some of them (na_input_subset()).
//======================================================

// (With its other attributes.)
mi_node *mi_take_frame (const mi_node *x, const int *at, int n, const char *const *names) {
  mi_node *df = mi_df_new(n), *cols = mi_node_new(mi_result_pool(), MI_T_LIST, x->n);
  for (size_t k = 0; k < x->n; k++) {
    const mi_node *v = x->v.list[k], *dim = mi_node_attr(v, "dim");
    cols->v.list[k] = dim && dim->n == 2 ? mi_take_rows(v, at, n, 1) : mi_take(v, at, n);
  }
  df->v.list = cols->v.list;
  df->n      = x->n;
  if (mi_node_attr(x, "names")) mi_node_set_attr(mi_result_pool(), df, "names", mi_result_node(mi_node_attr(x, "names")));
  if (names) mi_df_row_names(df, names);
  return df;
}

// The kept cells of a sparse table: `m` marks which margin is cut.
static mi_node *take_sparse (const mi_samples_t *s, const char *keep) {

  mi_pool *pool = mi_result_pool();
  const mi_node *x = s->x;
  int slam = mi_node_inherits(x, "simple_triplet_matrix"), csc = mi_node_inherits(x, "dgCMatrix"), base = slam;
  mi_table_t t;
  mi_table_read(x, &t);
  int *to = (int *) mi_alloc((size_t) s->n + 1, sizeof(int)), m = 0;
  for (int i = 0; i < s->n; i++) to[i] = keep[i] ? m++ : -1;

  // Which stored values stay, and their new places.
  size_t   nnz = t.values->n, q = 0;
  int     *at  = (int *) mi_alloc(nnz + 1, sizeof(int)), *cut = (int *) mi_alloc(nnz + 1, sizeof(int));
  int      cols_cut = s->margin == 2;
  mi_node *p = NULL;
  if (csc) {
    int nc = cols_cut ? m : t.n_cols, c = 0;
    p = mi_node_new(pool, MI_T_INTEGER, (size_t) nc + 1);
    for (int j = 0; j < t.n_cols; j++) {
      if (cols_cut && !keep[j]) continue;
      for (int e = t.p->v.i[j]; e < t.p->v.i[j + 1]; e++) {
        int r = t.i->v.i[e];
        if (!cols_cut && to[r] < 0) continue;
        at[q]    = e;
        cut[q++] = cols_cut ? r : to[r];
      }
      p->v.i[++c] = (int) q;
    }
  }
  else {
    const mi_node *ix = cols_cut ? t.j : t.i;
    for (size_t e = 0; e < nnz; e++) if (to[ix->v.i[e] - base] >= 0) { at[q] = (int) e; cut[q++] = to[ix->v.i[e] - base] + base; }
  }

  mi_node *out = mi_node_new(pool, MI_T_LIST, x->n);
  for (size_t k = 0; k < x->n; k++) {
    const char    *nm = mi_data_name(x, (int) k);
    const mi_node *v  = x->v.list[k];
    mi_node       *w;
    if      (v == t.values)            w = mi_take(v, at, (int) q);
    else if (v == t.p)                 w = p;
    else if (csc && v == t.i)          w = mi_ints(cut, (int) q);
    else if (v == (cols_cut ? t.j : t.i)) w = mi_ints(cut, (int) q);
    else if (v == t.i || v == t.j)     w = mi_take(v, at, (int) q);
    else if (strcmp(nm, "Dim") == 0) {
      w = mi_ints(v->v.i, 2);
      w->v.i[s->margin - 1] = m;
    }
    else if (strcmp(nm, s->margin == 1 ? "nrow" : "ncol") == 0) w = mi_int(m);
    else if (strcmp(nm, "Dimnames") == 0 || strcmp(nm, "dimnames") == 0) {
      w = v->type == MI_T_LIST ? mi_node_new(pool, MI_T_LIST, v->n) : mi_result_node(v);
      int *who = (int *) mi_alloc((size_t) m + 1, sizeof(int));
      for (int i = 0; i < s->n; i++) if (keep[i]) who[to[i]] = i;
      for (size_t d = 0; w->type == MI_T_LIST && d < v->n; d++)
        w->v.list[d] = (int) d == s->margin - 1 && v->v.list[d]->type != MI_T_NULL ? mi_take(v->v.list[d], who, m) : mi_result_node(v->v.list[d]);
    }
    else w = mi_result_node(v);
    mi_node_set(pool, out, k, nm, w);
  }
  mi_node_set_attr(pool, out, "class", mi_result_node(mi_node_attr(x, "class")));
  if (slam) for (int a = 0; a < x->n_attr; a++)   // (Of a list, R keeps the others.)
    if (!mi_node_attr(out, x->attr_name[a])) mi_node_set_attr(pool, out, x->attr_name[a], mi_result_node(x->attr[a]));
  return out;
}

const mi_node *mi_samples_keep (const mi_samples_t *s, const char *keep) {

  const mi_node *x  = s->x;
  int           *at = (int *) mi_alloc((size_t) s->n + 1, sizeof(int)), m = 0;
  mi_node       *out;
  for (int i = 0; i < s->n; i++) if (keep[i]) at[m++] = i;

  switch (s->kind) {

    // Each element's samples: by name, when they and the first's have names.
    case MI_S_LIST: {
      out = mi_node_new(mi_result_pool(), MI_T_LIST, x->n);
      const char **gone = (const char **) mi_alloc((size_t) s->n + 1, sizeof(char *));
      int g = 0;
      for (int i = 0; i < s->n && s->labels; i++) if (!keep[i]) gone[g++] = s->labels[i];
      for (size_t k = 0; k < x->n; k++) {
        const mi_samples_t *e = &s->els[k];
        const char *own = keep;
        if (k && s->labels && e->labels) {
          int  *hit;
          char *mine = (char *) mi_alloc((size_t) e->n + 1, 1);
          mi_match_names(e->labels, e->n, gone, g, &hit);
          for (int i = 0; i < e->n; i++) mine[i] = hit[i] < 0;
          own = mine;
        }
        out->v.list[k] = (mi_node *) mi_samples_keep(e, own);
      }
      for (int a = 0; a < x->n_attr; a++) mi_node_set_attr(mi_result_pool(), out, x->attr_name[a], mi_result_node(x->attr[a]));
      return out;
    }

    case MI_S_DIST: return take_dist(x, s->n, at, m);

    case MI_S_SQUARE: return mi_take_rows(mi_take_rows(x, at, m, 1), at, m, 2);

    case MI_S_TABLE:
      if (mi_node_attr(x, "dim")) {
        out = mi_take_rows(x, at, m, s->margin);
        // (What the binding says of the table it made.)
        if (mi_node_attr(x, ".margin")) mi_node_set_attr(mi_result_pool(), out, ".margin", mi_int(s->margin));
        return out;
      }
      if (mi_node_inherits(x, "dgeMatrix")) {
        mi_node whole = *mi_node_get(x, "x");
        whole.n_attr  = 0;
        mi_node *v = mi_node_copy(mi_result_pool(), &whole);
        mi_node_set_attr(mi_result_pool(), v, "dim",      mi_node_get(x, "Dim"));
        mi_node_set_attr(mi_result_pool(), v, "dimnames", mi_node_get(x, "Dimnames"));
        mi_node *part = mi_take_rows(v, at, m, s->margin), *dn = mi_node_attr(part, "dimnames"), *bare = mi_node_new(mi_result_pool(), MI_T_LIST, 3);
        mi_node_set(mi_result_pool(), bare, 0, "x",        mi_node_wrap(mi_result_pool(), MI_T_DOUBLE, part->v.any, part->n));
        mi_node_set(mi_result_pool(), bare, 1, "Dim",      mi_node_attr(part, "dim"));
        mi_node_set(mi_result_pool(), bare, 2, "Dimnames", dn ? dn : mi_node_new(mi_result_pool(), MI_T_LIST, 2));
        mi_node_set_attr(mi_result_pool(), bare, "class", mi_string("dgeMatrix"));
        return bare;
      }
      // (One sample's values: it is kept, or the caller has stopped.)
      if (mi_is_atomic(x)) return x;
      return take_sparse(s, keep);

    case MI_S_ROWS: {
      if (!mi_node_inherits(x, "data.frame")) return mi_take_rows(x, at, m, 1);
      const char **names = NULL;
      if (s->labels) {
        names = (const char **) mi_alloc((size_t) m + 1, sizeof(char *));
        for (int k = 0; k < m; k++) names[k] = s->labels[at[k]];
      }
      out = mi_take_frame(x, at, m, names);
      // (Rows without names keep their numbers, which then count as names.)
      if (!names && m) {
        mi_node *rows = mi_node_new(mi_result_pool(), MI_T_INTEGER, (size_t) (at[m - 1] == m - 1 ? 2 : m));
        for (int k = 0; k < (int) rows->n; k++) rows->v.i[k] = at[k] + 1;
        if (at[m - 1] == m - 1) { rows->v.i[0] = MI_NA_INT; rows->v.i[1] = m; }
        mi_node_set_attr(mi_result_pool(), out, "row.names", rows);
      }
      break;
    }

    default: out = mi_take(x, at, m);
  }

  // The others that a vector or a data frame has: its record, among them.
  static const char *const OWN[] = { "names", "dim", "dimnames", "class", "levels", "row.names", NULL };
  for (int a = 0; a < x->n_attr; a++) {
    int k = 0;
    while (OWN[k] && strcmp(OWN[k], x->attr_name[a]) != 0) k++;
    if (!OWN[k] && !mi_node_attr(out, x->attr_name[a])) mi_node_set_attr(mi_result_pool(), out, x->attr_name[a], mi_result_node(x->attr[a]));
  }
  return out;
}


//======================================================
// A value per sample (per_sample(), sample_values(),
// alpha_variable()).
//======================================================
static int wrong (mi_formula_err_t *err, const char *arg, const char *cls, const char *text) {
  mi_formula_fail(err, MI_F_DATA, arg, text);
  err->cls = cls;
  return MI_F_DATA;
}

int mi_per_sample (const mi_node *v, const char *arg, const mi_data_t *data, const int *rows,
                   const char *const *labels, int n, const char *ref, const mi_node **out, mi_formula_err_t *err) {

  static const char MATCH[] = "mieco_match_error";
  int has = data && data->node;
  *out = NULL;
  memset(err, 0, sizeof(*err));
  if (!v || v->type == MI_T_NULL) return MI_F_OK;

  if (!mi_is_atomic(v) || mi_node_attr(v, "dim"))
    return wrong(err, arg, NULL, mi_text("`%s` must be a vector with one value per sample%s.", arg, has ? ", or the name of a column of `data`" : ""));

  int            one   = v->type == MI_T_STRING && v->n == 1;
  const mi_node *nms   = mi_node_attr(v, "names");
  const char *const *names = nms && nms->type == MI_T_STRING && nms->n == v->n ? nms->v.s : NULL;

  if (has) {
    const mi_node *col = one && v->v.s[0] ? mi_data_column(data->node, v->v.s[0]) : NULL;
    if (col) { *out = mi_take(col, rows, n); return MI_F_OK; }
    if (one && data->n != 1) {
      const char *name = v->v.s[0] ? v->v.s[0] : "NA";
      return wrong(err, arg, NULL, mi_text("`%s` must be the name of a column of `data`, but %s is not one.", arg, mi_name_list(&name, 1)));
    }
    // Values named by every sample are matched to them by name, whatever the
    // rows of `data`.
    int *at;
    if (labels && names && all_different(names, (int) v->n) && !mi_match_names(labels, n, names, (int) v->n, &at)) {
      *out = mi_take(v, at, n);
      return MI_F_OK;
    }
    if (v->n != (size_t) data->n)
      return wrong(err, arg, MATCH, mi_text("With `data`, `%s` must be the name of a column of `data`, or have one value per row of `data` (%d).", arg, data->n));
    *out = mi_take(v, rows, n);
    return MI_F_OK;
  }

  if (one && n != 1)
    return wrong(err, arg, NULL, mi_text(
      "`%s` names a column, but `data` is not given. Give the sample metadata as `data` (for a table made from an rbiom, phyloseq or moxi "
      "object, such as count_rollup()'s, the object itself: `data = biom`).", arg));

  int *at;
  if (names && !all_different(names, (int) v->n)) names = NULL;
  int status = mi_match_rows(labels, n, names, (int) v->n, ref, mi_text("`%s`", arg), "value", &at, err);
  if (!status) *out = mi_take(v, at, n);
  return status;
}

// `data` and its rows for the samples; an error ends the call.
static void read_data (const mi_frame_t *f, const char *const *labels, int n, const char *ref, mi_data_t *d, int **rows) {
  mi_formula_err_t err;
  *rows = NULL;
  if (mi_data_read(mi_frame_value(f, "data"), d, &err)) mi_formula_raise(&err);
  if (d->node && mi_match_rows(labels, n, d->rows, d->n, ref, "`data`", "row", rows, &err)) mi_formula_raise(&err);
}

const mi_node *mi_sample_values (const mi_frame_t *f, const char *arg, const char *const *labels, int n, const char *ref) {
  const mi_node *v = mi_frame_value(f, arg), *out;
  if (!v || v->type == MI_T_NULL) return NULL;
  mi_data_t        d;
  mi_formula_err_t err;
  int             *rows;
  read_data(f, labels, n, ref, &d, &rows);
  if (mi_per_sample(v, arg, &d, rows, labels, n, ref, &out, &err)) mi_formula_raise(&err);
  return out;
}

void mi_variable_read (const mi_frame_t *f, const char *arg, const char *const *labels, int n, const char *ref, mi_variable_t *out) {

  const mi_node *v = mi_frame_value(f, arg);
  if (!v || v->type == MI_T_NULL)
    mi_input_error(arg, NULL, "`%s` is required: one value per sample, or a column name of `data`.", arg);
  if (!mi_is_atomic(v) || mi_node_attr(v, "dim"))
    mi_input_error(arg, NULL, "`%s` must be a vector or factor with one value per sample, or the name of a column of `data`.", arg);
  out->values = mi_sample_values(f, arg, labels, n, ref);
  const mi_node *data = mi_frame_value(f, "data");
  mi_data_t        d;
  mi_formula_err_t err;
  out->column = NULL;
  if (v->type == MI_T_STRING && v->n == 1 && v->v.s[0] && !mi_data_read(data, &d, &err) && d.node && mi_data_column(d.node, v->v.s[0]))
    out->column = v->v.s[0];
}

void mi_test_groups (const mi_frame_t *f, const char *const *labels, int n, const char *ref, mi_variable_t *out) {

  const mi_node *v = mi_frame_value(f, "groups"), *data = mi_frame_value(f, "data"), *dim = mi_node_attr(data, "dim");
  if (v && v->type != MI_T_NULL && mi_is_atomic(v) && !mi_node_attr(v, "dim") &&
      data && data->type != MI_T_NULL && !mi_node_inherits(data, "data.frame") && !(dim && dim->n == 2))
    mi_input_error("data", NULL, "`data` must be a data.frame.");
  mi_variable_read(f, "groups", labels, n, ref, out);
  if (!mi_any_missing(out->values)) return;
  mi_condition_t c = { "`groups` must not contain NAs.", "mieco_na_error", "groups", NULL, NULL, 0, 0 };
  if (out->column) {
    c.text    = mi_text("Missing values (NA) in `data` column %s.", mi_name_list(&out->column, 1));
    c.arg     = "data";
    c.columns = mi_node_string(NULL, out->column);
  }
  mi_raise(&c);
}


//======================================================
// sample_scan(): what the call uses of its samples.
//======================================================
int mi_at_most (double v, const char *arg, int most) {
  if (v > most) mi_input_error(arg, NULL, "`%s` must be at most %s.", arg, mi_big_number(most));
  return (int) v;
}

void mi_frame_replace (mi_frame_t *f, const char *name, const mi_node *value) {
  for (int a = 0; a < f->n_args; a++) if (strcmp(f->table[a].name, name) == 0) { if (a < MI_MAX_ARGS) f->value[a] = value; else f->more[a - MI_MAX_ARGS] = value; }
}

static void mark (mi_scan_t *s, const char *arg, const char *miss, const mi_node *names) {
  int any = 0;
  for (int i = 0; i < s->n; i++) if (miss[i]) { s->miss[i] = 1; any = 1; }
  if (any && arg) mi_names_add(&s->na_args, arg);
  // (`|` of R keeps the names of the first that has any.)
  if (any && names && !s->miss_names) s->miss_names = names;
}

static int is_distances (const mi_node *v, int n) {
  const mi_node *dim = mi_node_attr(v, "dim");
  return mi_node_inherits(v, "dist") ||
    (dim && dim->n == 2 && mi_is_numeric(v) && mi_int_of(dim, 0) == n && mi_int_of(dim, 1) == n && n > 1);
}

// The columns of `data` that a formula uses (formula_columns()): those that it
// names, and with a `.` every other but its left side's.
static void formula_columns (mi_scan_t *s, const char *text) {
  mi_formula_t     fo;
  mi_formula_err_t err;
  mi_names_t       names = { NULL, 0, 0 };
  if (!s->data.node || mi_formula_parse(text, &fo, &err)) return;
  if (fo.lhs) mi_expr_names(fo.lhs, &names);
  mi_names_t right = { NULL, 0, 0 };
  mi_expr_names(fo.rhs, &right);
  for (int k = 0; k < right.n; k++) mi_names_add(&names, right.s[k]);
  if (mi_names_find(&right, ".") >= 0) for (size_t c = 0; c < s->data.node->n; c++) {
    const char *nm = mi_data_name(s->data.node, (int) c);
    if (nm) mi_names_add(&names, nm);
  }
  for (int k = 0; k < names.n; k++) if (mi_data_column(s->data.node, names.s[k])) mi_names_add(&s->columns, names.s[k]);
}

int mi_sample_scan (const mi_frame_t *f, const char *const *inputs, const char *const *vars, int margin, mi_scan_t *s) {

  mi_formula_err_t err;
  size_t           most = 0;
  memset(s, 0, sizeof(*s));
  while (vars[most]) most++;
  s->value_of   = (const char **)    mi_alloc(most + 1, sizeof(char *));
  s->value      = (const mi_node **) mi_alloc(most + 1, sizeof(mi_node *));
  s->table_of   = (const char **)    mi_alloc(most + 1, sizeof(char *));
  s->table_rows = (int **)           mi_alloc(most + 1, sizeof(int *));
  s->dist_of    = (const char **)    mi_alloc(most + 1, sizeof(char *));
  for (int k = 0; inputs[k]; k++) {
    s->input[k] = inputs[k];
    if (!mi_samples_read(f, mi_frame_value(f, inputs[k]), inputs[k], margin, &s->xs[k])) return 0;
    if (s->xs[k].n != s->xs[0].n) return 0;
    s->n_inputs++;
  }
  int n = s->n = s->xs[0].n;
  s->labels = s->xs[0].labels;
  if (n < 1) return 0;
  const char *ref = mi_text("`%s`", inputs[0]);

  int *rows = NULL;
  if (mi_data_read(mi_frame_value(f, "data"), &s->data, &err)) return 0;
  if (s->data.node && mi_match_rows(s->labels, n, s->data.rows, s->data.n, ref, "`data`", "row", &rows, &err)) return 0;
  s->rows = rows;

  s->miss = (char *) mi_alloc((size_t) n + 1, 1);
  memset(s->miss, 0, (size_t) n + 1);
  char *miss = (char *) mi_alloc((size_t) n + 1, 1);

  for (int k = 0; vars[k]; k++) {

    const char    *var = vars[k];
    const mi_node *v   = mi_frame_value(f, var), *dim = mi_node_attr(v, "dim");
    if (!v || v->type == MI_T_NULL || mi_node_attr(v, ".object")) continue;

    if (v->type == MI_T_FORMULA || (v->type == MI_T_STRING && v->n == 1 && v->v.s[0] && strchr(v->v.s[0], '~'))) {
      formula_columns(s, v->v.s[0]);
      continue;
    }
    if (is_distances(v, n)) {
      if (mi_node_inherits(v, "dist") && mi_int_of(mi_node_attr(v, "Size"), 0) != n) return 0;
      s->dist_of[s->n_dists++] = var;
      continue;
    }

    // A table with a row per sample (coordinates).
    int is_df = mi_node_inherits(v, "data.frame");
    if (is_df || (dim && dim->n == 2)) {
      mi_samples_t t;
      if (!mi_samples_read(f, v, "ord", 0, &t)) return 0;
      if (t.n == n) {
        int *at, same = !t.labels || !s->labels, m;
        const char *const *own = t.labels;
        // (R's rownames() of a data frame are numbers when it has none.)
        if (is_df && !own) {
          const char **num = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
          for (int i = 0; i < n; i++) num[i] = mi_text("%d", i + 1);
          own  = num;
          same = !s->labels;
        }
        if (!same) {
          m = mi_match_names(s->labels, n, own, n, &at);
          if (m || !all_different(own, n)) return 0;
        }
        else {
          at = (int *) mi_alloc((size_t) n + 1, sizeof(int));
          for (int i = 0; i < n; i++) at[i] = i;
        }
        memset(miss, 0, (size_t) n);
        int p = is_df ? (int) v->n : mi_int_of(dim, 1);
        for (int j = 0; j < p; j++) for (int i = 0; i < n; i++) {
          const mi_node *c = is_df ? v->v.list[j] : v;
          miss[i] |= (char) mi_is_missing(c, (size_t) at[i] + (is_df ? 0 : (size_t) j * (size_t) n));
        }
        s->table_of[s->n_tables]     = var;
        s->table_rows[s->n_tables++] = at;
        mark(s, var, miss, NULL);
        continue;
      }
    }
    if (!mi_is_atomic(v) || dim) continue;

    // Column names of `data` (several: coordinates, or columns to adjust for).
    if (v->type == MI_T_STRING && v->n && s->data.node) {
      size_t j = 0;
      while (j < v->n && v->v.s[j] && mi_data_column(s->data.node, v->v.s[j])) j++;
      if (j == v->n) {
        for (j = 0; j < v->n; j++) mi_names_add(&s->columns, v->v.s[j]);
        continue;
      }
    }

    const mi_node *val;
    if (mi_per_sample(v, var, &s->data, rows, s->labels, n, ref, &val, &err)) return 0;
    s->value_of[s->n_values] = var;
    s->value[s->n_values++]  = val;
    for (int i = 0; i < n; i++) miss[i] = (char) mi_is_missing(val, (size_t) i);
    mark(s, var, miss, mi_node_attr(val, "names"));
  }

  for (int k = 0; k < s->columns.n; k++) {
    const mi_node *c = mi_data_column(s->data.node, s->columns.s[k]);
    int any = 0;
    for (int i = 0; i < n; i++) any |= miss[i] = (char) ((size_t) rows[i] < c->n && mi_is_missing(c, (size_t) rows[i]));
    if (any) mi_names_add(&s->na_columns, s->columns.s[k]);
    mark(s, NULL, miss, NULL);
  }
  return 1;
}


//======================================================
// sample_subset() and na_rule().
//======================================================
int mi_table_turned (const mi_node *x) { return mi_node_attr(x, ".margin") && !mi_node_attr(x, ".object"); }

void mi_sample_subset (mi_frame_t *f, const mi_scan_t *s, const char *keep) {

  int  n  = s->n, m = 0;
  int *at = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  for (int i = 0; i < n; i++) if (keep[i]) at[m++] = i;

  for (int k = 0; k < s->n_inputs; k++) {
    mi_frame_replace(f, s->input[k], mi_samples_keep(&s->xs[k], keep));
    // (What the user calls `margin`, of a table that the binding turned, stays.)
    if (s->xs[k].margin && !mi_table_turned(s->xs[k].x)) mi_frame_replace(f, "margin", mi_int(s->xs[k].margin));
  }

  const char **labels = NULL;
  if (s->labels && all_different(s->labels, n)) {
    labels = (const char **) mi_alloc((size_t) m + 1, sizeof(char *));
    for (int k = 0; k < m; k++) labels[k] = s->labels[at[k]];
  }

  if (s->data.node) {
    const mi_node *given = mi_frame_value(f, "data");
    int *rows = (int *) mi_alloc((size_t) m + 1, sizeof(int));
    for (int k = 0; k < m; k++) rows[k] = s->rows[at[k]];
    if (mi_is_atomic(given) && !mi_node_attr(given, "dim")) {
      mi_node *v = mi_take(given, rows, m);
      mi_node_set_attr(mi_result_pool(), v, "names", labels ? mi_strings(labels, m) : NULL);
      mi_frame_replace(f, "data", v);
    }
    // (NULL: `data` that isn't passed on.)
    else if (given->type != MI_T_NULL) mi_frame_replace(f, "data", mi_take_frame(s->data.node, rows, m, labels));
  }

  for (int k = 0; k < s->n_values; k++) {
    mi_node *v = mi_take(s->value[k], at, m);
    mi_node_set_attr(mi_result_pool(), v, "names", labels && !s->data.node ? mi_strings(labels, m) : NULL);
    mi_frame_replace(f, s->value_of[k], v);
  }

  for (int k = 0; k < s->n_tables; k++) {
    mi_samples_t t;
    mi_samples_read(f, mi_frame_value(f, s->table_of[k]), "ord", 0, &t);
    char *own = (char *) mi_alloc((size_t) t.n + 1, 1);
    memset(own, 1, (size_t) t.n);
    for (int i = 0; i < n; i++) if (!keep[i]) own[s->table_rows[k][i]] = 0;
    mi_frame_replace(f, s->table_of[k], mi_samples_keep(&t, own));
  }

  // Distances are matched to the samples by name, when both have names.
  for (int k = 0; k < s->n_dists; k++) {
    mi_samples_t t;
    mi_samples_read(f, mi_frame_value(f, s->dist_of[k]), "dm", 0, &t);
    const char *own = keep;
    if (s->labels && t.labels) {
      char *mine = (char *) mi_alloc((size_t) t.n + 1, 1);
      const char **gone = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
      int  *hit, g = 0;
      for (int i = 0; i < n; i++) if (!keep[i]) gone[g++] = s->labels[i];
      mi_match_names(t.labels, t.n, gone, g, &hit);
      for (int i = 0; i < t.n; i++) mine[i] = hit[i] < 0;
      own = mine;
    }
    mi_frame_replace(f, s->dist_of[k], mi_samples_keep(&t, own));
  }
}

// na_drop_warning(): m of n samples were left out, `dropped` (their names, or numbers from
// 1), which are `shown`; `where` says in what, `cols`.
void mi_na_dropped (mi_node *dropped, const char *const *shown, int m, int n, const char *where, const char *const *cols, int n_cols) {
  int            left = n - m;
  mi_condition_t c    = { NULL, "mieco_na_dropped", NULL, dropped, mi_node_wrap(NULL, MI_T_STRING, cols, (size_t) n_cols), m, left };
  c.text = mi_text("%d sample%s with a missing value (NA) in %s %s left out: %s. %d sample%s remain%s.", m, m > 1 ? "s" : "", where,
                   m > 1 ? "were" : "was", mi_name_list(shown, m), left, left != 1 ? "s" : "", left == 1 ? "s" : "");
  mi_warn(&c);
}

const char *mi_na_rule (mi_frame_t *f, const char *const *inputs, const char *const *vars, int margin) {

  mi_scan_t s;
  if (!mi_sample_scan(f, inputs, vars, margin, &s)) return NULL;
  int n = s.n, m = 0;
  for (int i = 0; i < n; i++) m += s.miss[i];
  if (!m) return NULL;

  // Where the missing values are, and whose they are.
  const char *where = "";
  if (s.na_columns.n) where = mi_text("`data` column%s %s", s.na_columns.n > 1 ? "s" : "", mi_name_list(s.na_columns.s, s.na_columns.n));
  for (int k = 0; k < s.na_args.n; k++) where = mi_text("%s%s`%s`", where, *where ? " and " : "", s.na_args.s[k]);
  const char **cols = (const char **) mi_alloc((size_t) (s.na_columns.n + s.na_args.n) + 1, sizeof(char *));
  int n_cols = 0;
  for (int k = 0; k < s.na_columns.n; k++) cols[n_cols++] = s.na_columns.s[k];
  for (int k = 0; k < s.na_args.n; k++)    cols[n_cols++] = s.na_args.s[k];

  // The samples: by name, or by position (then with the names, if any, that
  // the values have).
  int         *at    = (int *) mi_alloc((size_t) n + 1, sizeof(int)), k = 0;
  const char **shown = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
  for (int i = 0; i < n; i++) if (s.miss[i]) {
    at[k]      = i;
    shown[k++] = s.labels ? (s.labels[i] ? s.labels[i] : "NA") : mi_text("%d", i + 1);
  }
  mi_node *dropped;
  if (s.labels) {
    dropped = mi_node_new(NULL, MI_T_STRING, (size_t) m);
    for (k = 0; k < m; k++) dropped->v.s[k] = s.labels[at[k]];
  }
  else {
    dropped = mi_node_new(NULL, MI_T_INTEGER, (size_t) m);
    for (k = 0; k < m; k++) dropped->v.i[k] = at[k] + 1;
    if (s.miss_names) {
      mi_node *nm = mi_node_new(NULL, MI_T_STRING, (size_t) m);
      for (k = 0; k < m; k++) nm->v.s[k] = s.miss_names->v.s[at[k]];
      mi_node_set_attr(NULL, dropped, "names", nm);
    }
  }
  mi_condition_t c = { NULL, "mieco_na_error", NULL, dropped, mi_node_wrap(NULL, MI_T_STRING, cols, (size_t) n_cols), 0, 0 };

  // A matrix of permutations permutes every sample, so can't follow.
  const mi_node *perms = mi_frame_value(f, "permutations"), *dim = mi_node_attr(perms, "dim");
  if (dim && dim->n == 2) {
    c.arg  = "permutations";
    c.text = mi_text(
      "`permutations` is a matrix for all %d samples, but %d %s a missing value (NA) in %s and must be left out. Remove %s first, "
      "or give `permutations` as a number.", n, m, m > 1 ? "have" : "has", where, m > 1 ? "those samples" : "that sample");
    mi_raise(&c);
  }
  if (m == n) {
    c.arg  = s.na_columns.n ? "data" : s.na_args.s[0];
    c.text = mi_text("Every sample has a missing value (NA) in %s, so none are left to analyse. Fill in the missing values, or choose another variable.", where);
    mi_raise(&c);
  }

  mi_na_dropped(dropped, shown, m, n, where, cols, n_cols);

  char *kept = (char *) mi_alloc((size_t) n + 1, 1);
  for (int i = 0; i < n; i++) kept[i] = !s.miss[i];
  mi_sample_subset(f, &s, kept);
  return kept;
}


//======================================================
// Checks of arguments.
//======================================================
int mi_given (const mi_frame_t *f, const char *name) {
  for (int a = 0; a < f->n_args; a++) if (strcmp(f->table[a].name, name) == 0) return f->given[a];
  return 0;
}

int mi_flag_arg (const mi_frame_t *f, const char *name) {
  const mi_node *x = mi_frame_value(f, name);
  if (!x || x->type != MI_T_LOGICAL || x->n != 1 || x->v.i[0] == MI_NA_INT)
    mi_input_error(name, NULL, "`%s` must be TRUE or FALSE.", name);
  return x->v.i[0];
}

double mi_conf_level (const mi_frame_t *f) {
  double v;
  if (!mi_one_number(mi_frame_value(f, "conf_level"), &v) || !(v > 0 && v < 1))
    mi_input_error("conf_level", NULL, "`conf_level` must be a single number strictly between 0 and 1.");
  return v;
}

const char *mi_pairwise_method (const mi_frame_t *f, int pairwise, int given) {

  static const char *const METHODS[] = { "holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none" };
  if (!pairwise) {
    if (given) mi_input_error("p_adjust", NULL, "`p_adjust` is only used with `pairwise = TRUE`.");
    return NULL;
  }
  // By its name, or by the start of one alone.
  const mi_node *x = mi_frame_value(f, "p_adjust");
  int hit = -1, hits = 0;
  if (x && x->type == MI_T_STRING && x->n == 1 && x->v.s[0] && *x->v.s[0])
    for (int k = 0; k < 8; k++) {
      if (strcmp(x->v.s[0], METHODS[k]) == 0) return METHODS[k];
      if (strncmp(x->v.s[0], METHODS[k], strlen(x->v.s[0])) == 0) { hit = k; hits++; }
    }
  if (hits == 1) return METHODS[hit];
  const char *all = "";
  for (int k = 0; k < 8; k++) all = mi_text("%s%s'%s'", all, k ? ", " : "", METHODS[k]);
  mi_input_error("p_adjust", NULL, "`p_adjust` must be one of %s (see stats::p.adjust()).", all);
}

void mi_note (const char *fmt, ...) {
  char    buf[2048];
  va_list ap;
  va_start(ap, fmt);
  mi_vsnprintf(buf, sizeof(buf), fmt, ap);
  va_end(ap);
  mi_message_t m = { buf, NULL, NULL, NULL, NULL, 0 };
  mi_message(&m);
}
