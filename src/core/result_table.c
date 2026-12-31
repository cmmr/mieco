// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Any result as a table (result_table.h, which says what this is ported from).

#include "result_table.h"
#include "call.h"
#include "dist.h"
#include "frame_data.h"
#include "text_table.h"   // mi_number_of_text()


//======================================================
// A table being made: its columns, whose names may
// repeat, as cbind() leaves them.
//======================================================
typedef struct {
  size_t          rows;
  int             n, cap;
  const char    **name;
  const mi_node **col;
} tab_t;

static tab_t *tab_new (size_t rows) {
  tab_t *t = (tab_t *) mi_alloc(1, sizeof(tab_t));
  memset(t, 0, sizeof *t);
  t->rows = rows;
  return t;
}

static void tab_add (tab_t *t, const char *name, const mi_node *col) {
  if (t->n == t->cap) {
    int             cap = t->cap ? 2 * t->cap : 16;
    const char    **nms = (const char **)    mi_alloc((size_t) cap, sizeof(char *));
    const mi_node **all = (const mi_node **) mi_alloc((size_t) cap, sizeof(mi_node *));
    if (t->n) {
      memcpy(nms, t->name, (size_t) t->n * sizeof(char *));
      memcpy(all, t->col,  (size_t) t->n * sizeof(mi_node *));
    }
    t->name = nms;
    t->col  = all;
    t->cap  = cap;
  }
  t->name[t->n]  = name;
  t->col[t->n++] = col;
}

static int tab_has (const tab_t *t, const char *name) {
  for (int k = 0; k < t->n; k++) if (t->name[k] && strcmp(t->name[k], name) == 0) return 1;
  return 0;
}

static mi_node *numbers (size_t n) { return mi_node_new(NULL, MI_T_DOUBLE, n); }
static mi_node *texts   (size_t n) { return mi_node_new(NULL, MI_T_STRING, n); }
static mi_node *wholes  (size_t n) { return mi_node_new(NULL, MI_T_INTEGER, n); }

// "1", "2", ...
static const mi_node *positions (size_t n) {
  mi_node *x = texts(n);
  for (size_t k = 0; k < n; k++) x->v.s[k] = mi_text("%.0f", (double) k + 1);
  return x;
}


//======================================================
// What results are made of.
//======================================================
static int is_frame (const mi_node *x) {
  return x && x->type == MI_T_LIST && mi_node_inherits(x, "data.frame");
}

static int is_matrix (const mi_node *x) {
  const mi_node *dim = x ? mi_node_attr(x, "dim") : NULL;
  return dim && dim->n == 2 && mi_is_atomic(x);
}

static size_t n_rows (const mi_node *m) { return (size_t) mi_int_of(mi_node_attr(m, "dim"), 0); }
static size_t n_cols (const mi_node *m) { return (size_t) mi_int_of(mi_node_attr(m, "dim"), 1); }

// The names of the rows (0) or the columns (1) of a matrix, or NULL.
static const mi_node *names_of (const mi_node *m, int which) {
  const mi_node *dn = mi_node_attr(m, "dimnames");
  if (!dn || dn->type != MI_T_LIST || dn->n != 2) return NULL;
  return dn->v.list[which]->type == MI_T_STRING ? dn->v.list[which] : NULL;
}

static const mi_node *names_or (const mi_node *names, size_t n) {
  return names && names->type == MI_T_STRING && names->n == n ? names : positions(n);
}

// Values `at` to `at` + n - 1 of a vector, without attributes, not copied.
static const mi_node *slice (const mi_node *x, size_t at, size_t n) {
  const void *v = x->type == MI_T_DOUBLE ? (const void *) (x->v.d + at) : x->type == MI_T_STRING ? (const void *) (x->v.s + at) :
                  x->type == MI_T_LIST   ? (const void *) (x->v.list + at) : (const void *) (x->v.i + at);
  return mi_node_wrap(NULL, x->type, v, n);
}

// One value of `x`, for each of n rows (data.frame()'s recycling).
static const mi_node *repeated (const mi_node *x, size_t n) {
  if (x->n == n) return x;
  int *at = (int *) mi_alloc(n + 1, sizeof(int));
  for (size_t k = 0; k < n; k++) at[k] = x->n ? (int) (k % x->n) : -1;
  return mi_take(x, at, (int) n);
}

static const mi_node *attr_of (const mi_node *x, const char *name) {
  const mi_node *a = mi_node_attr(x, name);
  return a && a->type != MI_T_NULL ? a : NULL;
}

static const mi_node *part_of (const mi_node *x, const char *name) {
  const mi_node *a = x->type == MI_T_LIST ? mi_node_get(x, name) : NULL;
  return a && a->type != MI_T_NULL ? a : NULL;
}

// A string that `x` is, or `other`.
static const char *text_of (const mi_node *x, const char *other) {
  return x && x->type == MI_T_STRING && x->n == 1 && x->v.s[0] ? x->v.s[0] : other;
}

static const char *kind_of (const mi_node *x, size_t k) {
  const mi_node *kind = mi_node_get(mi_node_attr(x, ".mieco"), "kind");
  return kind && kind->type == MI_T_STRING && k < kind->n ? kind->v.s[k] : NULL;
}

static int has_kind (const mi_node *x, const char *name) {
  for (size_t k = 0; kind_of(x, k); k++) if (strcmp(kind_of(x, k), name) == 0) return 1;
  return 0;
}


//======================================================
// The helpers of R/as_data_frame.r.
//======================================================

// The columns of a data frame, without the names of its rows.
static tab_t *own_columns (const mi_node *df) {
  tab_t *t = tab_new((size_t) mi_df_rows(df));
  for (size_t j = 0; j < df->n; j++) tab_add(t, mi_data_name(df, (int) j), df->v.list[j]);
  return t;
}

// id_frame()
static tab_t *id_frame (const mi_node *m, const char *id) {
  if (is_frame(m)) {
    const mi_node *rows = mi_node_attr(m, "row.names");
    tab_t         *t    = tab_new((size_t) mi_df_rows(m));
    tab_add(t, id, rows->type == MI_T_STRING ? rows : positions(t->rows));
    for (size_t j = 0; j < m->n; j++) if (!tab_has(t, mi_data_name(m, (int) j))) tab_add(t, mi_data_name(m, (int) j), m->v.list[j]);
    return t;
  }
  size_t         n    = n_rows(m), p = n_cols(m);
  const mi_node *cols = names_of(m, 1);
  tab_t         *t    = tab_new(n);
  tab_add(t, id, names_or(names_of(m, 0), n));
  for (size_t j = 0; j < p; j++) {
    const char *name = cols ? cols->v.s[j] : mi_text("V%.0f", (double) j + 1);
    if (name && strcmp(name, id) == 0) continue;
    tab_add(t, name, slice(m, j * n, n));
  }
  return t;
}

// plain_rows()
static tab_t *plain_rows (const mi_node *df, const char *id) {
  tab_t         *own  = own_columns(df), *t;
  const mi_node *rows = mi_node_attr(df, "row.names");
  if (rows->type != MI_T_STRING || tab_has(own, id)) return own;
  t = tab_new(own->rows);
  tab_add(t, id, rows);
  for (int k = 0; k < own->n; k++) tab_add(t, own->name[k], own->col[k]);
  return t;
}

// tidy_rows(): names of rows that no column has.
static tab_t *tidy_rows (const mi_node *x, const mi_node *df) {
  static const char *const NAMES[][2] = { { "varpart", "fraction" }, { "envfit", NULL }, { "lefse", NULL } };   // ROW_NAME_COLUMNS
  const mi_node *rows = mi_node_attr(df, "row.names");
  tab_t         *own  = own_columns(df);
  if (rows->type != MI_T_STRING) return own;
  const char *id = "name";
  for (size_t k = 0, hit = 0; !hit && kind_of(x, k); k++)
    for (int j = 0; j < 3 && !hit; j++) if (strcmp(kind_of(x, k), NAMES[j][0]) == 0) { id = NAMES[j][1]; hit = 1; }
  if (!id || tab_has(own, id)) return own;
  for (int j = 0; j < own->n; j++) {
    const mi_node *c = own->col[j];
    if (!mi_is_atomic(c)) continue;
    const char **s = mi_labels(c);
    size_t       i = 0;
    while (i < rows->n && s[i] && rows->v.s[i] && strcmp(s[i], rows->v.s[i]) == 0) i++;
    if (i == rows->n) return own;
  }
  return plain_rows(df, id);
}

// one_row(), of the elements of a list or the values of a vector.
static tab_t *one_row (const mi_node *v) {
  tab_t         *t     = tab_new(1);
  const mi_node *names = mi_node_attr(v, "names");
  for (size_t k = 0; k < v->n; k++) {
    const mi_node *e = v->type == MI_T_LIST ? v->v.list[k] : slice(v, k, 1);
    if (e->n != 1 || e->type == MI_T_NULL) {
      const char *all = "";
      if (mi_is_atomic(e)) {
        const char **s = mi_labels(e);
        for (size_t j = 0; j < e->n; j++) all = mi_text("%s%s%s", all, j ? ", " : "", s[j] ? s[j] : "NA");
      }
      e = mi_node_string(NULL, all);
    }
    tab_add(t, names && names->type == MI_T_STRING ? names->v.s[k] : mi_text("V%.0f", (double) k + 1), e);
  }
  return t;
}

// cell_frame()
static tab_t *cell_frame (const mi_node *m, const char *row, const char *col, const char *value) {
  size_t         n = n_rows(m), p = n_cols(m);
  const mi_node *rn = names_or(names_of(m, 0), n), *cn = names_or(names_of(m, 1), p);
  mi_node       *r = texts(n * p), *c = texts(n * p);
  for (size_t j = 0, k = 0; j < p; j++) for (size_t i = 0; i < n; i++, k++) { r->v.s[k] = rn->v.s[i]; c->v.s[k] = cn->v.s[j]; }
  tab_t *t = tab_new(n * p);
  tab_add(t, row, r);
  tab_add(t, col, c);
  tab_add(t, value, slice(m, 0, m->n));
  return t;
}

// list_part()
static tab_t *list_part (const mi_node *x, const char *part, const char *id) {
  const mi_node *v = part_of(x, part);
  if (!v) mi_input_error("part", NULL, "This result has no part \"%s\".", part); // # nocov: has_parts() has seen to it
  return is_frame(v) ? plain_rows(v, id) : is_matrix(v) ? id_frame(v, id) : one_row(v);
}

static int has_list_part (const mi_node *x, const char *part) {
  const mi_node *v = part_of(x, part);
  return v && !(is_frame(v) && !mi_df_rows(v));
}

// sample_frame()
static tab_t *sample_frame (const mi_node *v, const char *name) {
  tab_t *t = tab_new(v->n);
  tab_add(t, "sample", names_or(mi_node_attr(v, "names"), v->n));
  tab_add(t, name, slice(v, 0, v->n));
  return t;
}

// pairs_frame(), without what else the result has by pair.
static tab_t *pairs_frame (const mi_node *d, const char *name) {
  size_t         n   = (size_t) mi_int_of(mi_node_attr(d, "Size"), 0);
  const mi_node *lab = names_or(mi_node_attr(d, "Labels"), n);
  mi_node       *a = texts(d->n), *b = texts(d->n);
  if ((double) n * ((double) n - 1) / 2 != (double) d->n) mi_error("These distances have %.0f values for %.0f items.", (double) d->n, (double) n); // # nocov
  for (size_t j = 0, k = 0; j < n; j++) for (size_t i = j + 1; i < n; i++, k++) { a->v.s[k] = lab->v.s[j]; b->v.s[k] = lab->v.s[i]; }
  tab_t *t = tab_new(d->n);
  tab_add(t, "item1", a);
  tab_add(t, "item2", b);
  tab_add(t, name, slice(d, 0, d->n));
  return t;
}


//======================================================
// The table `part` of a result of each kind:
// as_data_frame_mieco_<kind>(). `part` is one that it
// has, the first by default.
//======================================================
static tab_t *of_alpha (const mi_node *x, const char *part) {
  (void) part;
  return sample_frame(x, text_of(attr_of(x, "method"), "value"));
}

static tab_t *of_log_ratio (const mi_node *x, const char *part) {
  (void) part;
  return sample_frame(x, text_of(attr_of(x, "method"), "log_ratio"));
}

static tab_t *of_zero_pattern (const mi_node *x, const char *part) {
  if (strcmp(part, "samples") == 0) {
    mi_node *v = wholes(x->n);
    for (size_t k = 0; k < x->n; k++) v->v.i[k] = mi_int_of(x, k);
    mi_node_set_attr(NULL, v, "names", mi_node_attr(x, "names"));
    return sample_frame(v, "pattern");
  }
  if (strcmp(part, "patterns") == 0) {
    const mi_node *pat = attr_of(x, "patterns"), *names = names_of(pat, 1), *n = attr_of(x, "n_samples");
    size_t         m = n_rows(pat), p = n_cols(pat);
    mi_node       *at = wholes(m), *ns = wholes(m), *zeros = wholes(m), *which = texts(m);
    for (size_t i = 0; i < m; i++) {
      at->v.i[i]    = (int) i + 1;
      ns->v.i[i]    = mi_int_of(n, i);
      which->v.s[i] = "";
      for (size_t j = 0; j < p; j++) if (pat->v.i[j * m + i] == 1)
        which->v.s[i] = mi_text("%s%s%s", which->v.s[i], zeros->v.i[i]++ ? ", " : "", names && names->v.s[j] ? names->v.s[j] : "");
    }
    tab_t *t = tab_new(m);
    tab_add(t, "pattern", at);
    tab_add(t, "n_samples", ns);
    tab_add(t, "n_zeros", zeros);
    tab_add(t, "zero_features", which);
    return t;
  }
  const mi_node *z = attr_of(x, "zeros");
  tab_t         *t = tab_new(z->n);
  if (mi_node_attr(z, "names")) tab_add(t, "feature", mi_node_attr(z, "names"));
  tab_add(t, "zero_fraction", slice(z, 0, z->n));
  return t;
}

// (`order` is of the items, of which three have as many as they have pairs.)
static tab_t *of_dist (const mi_node *x, const char *part) {
  static const char *const OTHER = "Size Labels Diag Upper method call order class .mieco";
  (void) part;
  const char *name = text_of(attr_of(x, "method"), "distance");
  if (strcmp(name, "item1") == 0 || strcmp(name, "item2") == 0) name = "distance";
  tab_t *t = pairs_frame(x, name);
  for (int a = 0; a < x->n_attr && mi_int_of(mi_node_attr(x, "Size"), 0) >= 2; a++) {
    const mi_node *v   = x->attr[a];
    int            own = strcmp(x->attr_name[a], name) == 0;
    for (int k = 0; mi_word(OTHER, k) && !own; k++) own = strcmp(x->attr_name[a], mi_word(OTHER, k)) == 0;
    if (!own && mi_is_numeric(v) && !mi_node_attr(v, "dim") && v->n == x->n) tab_add(t, x->attr_name[a], v);
  }
  return t;
}

static tab_t *of_beta_partition (const mi_node *x, const char *part) {
  (void) part;
  tab_t *t = pairs_frame(x->v.list[0], mi_data_name(x, 0));
  for (size_t k = 1; k < x->n; k++) tab_add(t, mi_data_name(x, (int) k), slice(x->v.list[k], 0, x->v.list[k]->n));
  return t;
}

static tab_t *of_variation_array (const mi_node *x, const char *part) {
  if (strcmp(part, "features") == 0) {
    const mi_node *v     = attr_of(x, "clr_var");
    const double  *d     = mi_doubles(v), total = mi_doubles(attr_of(x, "total_var"))[0];
    mi_node       *share = numbers(v->n);
    for (size_t k = 0; k < v->n; k++) share->v.d[k] = d[k] / total;
    tab_t *t = tab_new(v->n);
    tab_add(t, "feature", names_or(mi_node_attr(v, "names"), v->n));
    tab_add(t, "clr_variance", slice(v, 0, v->n));
    tab_add(t, "share", share);
    return t;
  }
  size_t         n = n_rows(x), m = n * (n - 1) / 2;
  const mi_node *lab = names_or(names_of(x, 0), n);
  const double  *d = mi_doubles(x);
  mi_node       *a = texts(m), *b = texts(m), *v = numbers(m), *u = numbers(m);
  for (size_t j = 0, k = 0; j < n; j++) for (size_t i = j + 1; i < n; i++, k++) {
    a->v.s[k] = lab->v.s[j];
    b->v.s[k] = lab->v.s[i];
    v->v.d[k] = d[i * n + j];
    u->v.d[k] = -d[j * n + i];
  }
  tab_t *t = tab_new(m);
  tab_add(t, "feature1", a);
  tab_add(t, "feature2", b);
  tab_add(t, "log_ratio_variance", v);
  tab_add(t, "log_ratio_mean", u);
  return t;
}

static tab_t *of_nodf (const mi_node *x, const char *part) {
  (void) part;
  return one_row(x);
}

static tab_t *of_beta_partition_multi (const mi_node *x, const char *part) {
  if (strcmp(part, "draws") == 0) {
    const mi_node *d = part_of(x, "draws");
    tab_t         *f = is_frame(d) ? own_columns(d) : id_frame(d, ""), *t = tab_new(f->rows);
    mi_node       *k = wholes(f->rows);
    for (size_t i = 0; i < f->rows; i++) k->v.i[i] = (int) i + 1;
    tab_add(t, "draw", k);
    for (int j = is_frame(d) ? 0 : 1; j < f->n; j++) tab_add(t, f->name[j], f->col[j]);
    return t;
  }
  tab_t         *t    = one_row(part_of(x, "value"));
  const mi_node *mean = part_of(x, "mean"), *sd = part_of(x, "sd"), *names = mean ? mi_node_attr(mean, "names") : NULL;
  for (size_t k = 0; names && k < names->n; k++) {
    const mi_node *sds = mi_node_attr(sd, "names");
    size_t         at  = 0;
    while (sds && at < sds->n && strcmp(sds->v.s[at], names->v.s[k]) != 0) at++;
    tab_add(t, mi_text("%s_mean", names->v.s[k]), mean->type == MI_T_LIST ? mean->v.list[k] : slice(mean, k, 1));
    tab_add(t, mi_text("%s_sd",   names->v.s[k]), sd->type   == MI_T_LIST ? sd->v.list[at]  : slice(sd, at, 1));
  }
  return t;
}
static int has_beta_partition_multi (const mi_node *x, const char *part) {
  return strcmp(part, "value") == 0 || has_list_part(x, part);
}


//======================================================
// Ordinations, and what else is a matrix.
//======================================================
static const char *const ORD_FIT = "stress kl_divergence r_squared adj_r_squared r2x r2y ss rv trace_stat p_value n_perm";

// The single number `name` that says how well an ordination fits, or NULL:
// ord_fit_names().
static const mi_node *ord_fit (const mi_node *x, const char *name) {
  const mi_node *v = attr_of(x, name), *eig = mi_node_attr(x, "constrained_eig");
  // (Without constraints, rda() and cca() explain nothing by them.)
  if (eig && eig->type != MI_T_NULL && !eig->n && (strcmp(name, "r_squared") == 0 || strcmp(name, "adj_r_squared") == 0)) return NULL;
  return v && mi_is_numeric(v) && v->n == 1 ? v : NULL;
}

// The first k values of `v`, NA where it has fewer.
static const mi_node *first_of (const mi_node *v, size_t k) {
  if (v && v->n >= k) return slice(v, 0, k);
  mi_node *out = numbers(k);
  for (size_t i = 0; i < k; i++) out->v.d[i] = MI_NA_REAL;
  return out;
}

static tab_t *of_ord (const mi_node *x, const char *part) {

  if (strcmp(part, "scores") == 0) {
    const mi_node *test = attr_of(x, "test");
    tab_t         *own  = id_frame(x, "sample"), *t;
    if (!test || test->type != MI_T_LOGICAL || test->n != own->rows) return own;
    t = tab_new(own->rows);
    for (int k = 0; k < own->n; k++) { tab_add(t, own->name[k], own->col[k]); if (!k) tab_add(t, "test", test); }
    return t;
  }
  if (strcmp(part, "axes") == 0) {
    size_t         k   = n_cols(x);
    tab_t         *t   = tab_new(k);
    const mi_node *len = attr_of(x, "axis_lengths");
    tab_add(t, "axis",       names_or(names_of(x, 1), k));
    tab_add(t, "eigenvalue", first_of(attr_of(x, "eig"), k));
    tab_add(t, "proportion", first_of(attr_of(x, "prop"), k));
    if (len) {
      if (attr_of(x, "dispersion")) tab_add(t, "dispersion", attr_of(x, "dispersion"));
      tab_add(t, "length", len);
    }
    return t;
  }
  if (strcmp(part, "loadings") == 0) {
    const mi_node *ld = attr_of(x, "loadings"), *tab = attr_of(ld, "table");
    tab_t         *own = id_frame(ld, "feature"), *t;
    if (!tab || !mi_node_inherits(tab, "factor") || tab->n != own->rows) return own;
    t = tab_new(own->rows);
    for (int k = 0; k < own->n; k++) { tab_add(t, own->name[k], own->col[k]); if (!k) tab_add(t, "table", tab); }
    return t;
  }
  if (strcmp(part, "biplot") == 0) return id_frame(attr_of(x, "biplot"), "variable");
  if (strcmp(part, "fit") == 0) {
    tab_t *t = tab_new(1);
    for (int k = 0; mi_word(ORD_FIT, k); k++) if (ord_fit(x, mi_word(ORD_FIT, k))) tab_add(t, mi_word(ORD_FIT, k), ord_fit(x, mi_word(ORD_FIT, k)));
    return t;
  }
  if (strcmp(part, "state_loadings") == 0) {   // ctf_state_frame()
    tab_t         *t  = id_frame(attr_of(x, "state_loadings"), "state");
    const mi_node *ft = attr_of(x, "feature_trajectories"), *state = ft && is_frame(ft) ? mi_node_get(ft, "state") : NULL;
    if (!state) return t;
    const char **s  = mi_labels(state);
    int         *at = (int *) mi_alloc(state->n + 1, sizeof(int)), n = 0;
    for (size_t k = 0; k < state->n; k++) {
      int j = 0;
      while (j < n && strcmp(s[at[j]], s[k]) != 0) j++;
      if (j == n) at[n++] = (int) k;
    }
    if ((size_t) n == t->rows) t->col[0] = mi_take(state, at, n);
    return t;
  }
  return own_columns(attr_of(x, part));
}
static int has_ord (const mi_node *x, const char *part) {
  if (strcmp(part, "scores") == 0 || strcmp(part, "axes") == 0) return 1;
  if (strcmp(part, "fit") == 0) {
    for (int k = 0; mi_word(ORD_FIT, k); k++) if (ord_fit(x, mi_word(ORD_FIT, k))) return 1;
    return 0;
  }
  const mi_node *m = attr_of(x, part);
  if (strcmp(part, "cv_error") == 0 || strcmp(part, "trajectories") == 0 || strcmp(part, "feature_trajectories") == 0) return is_frame(m);
  return is_matrix(m) && n_rows(m) > 0;
}

static tab_t *of_dbmem (const mi_node *x, const char *part) {
  (void) part;
  return id_frame(x, "sample");
}

static tab_t *of_source (const mi_node *x, const char *part) {
  if (strcmp(part, "sd") == 0) return id_frame(attr_of(x, "sd"), "sample");
  if (strcmp(part, "fit") != 0) return id_frame(x, "sample");
  static const char *const NAMES[] = { "n_iters", "converged", "log_lik" };
  tab_t *t = tab_new(n_rows(x));
  tab_add(t, "sample", names_or(names_of(x, 0), t->rows));
  for (int k = 0; k < 3; k++) if (attr_of(x, NAMES[k])) tab_add(t, NAMES[k], repeated(attr_of(x, NAMES[k]), t->rows));
  return t;
}
static int has_source (const mi_node *x, const char *part) {
  return strcmp(part, "sd") == 0 ? is_matrix(attr_of(x, "sd")) : strcmp(part, "fit") == 0 ? attr_of(x, "log_lik") != NULL : 1;
}

static tab_t *of_hill_standardize (const mi_node *x, const char *part) {
  static const char *const LIMITS[] = { "lower", "upper" }, *const MORE[] = { "depth", "coverage", "method" };
  (void) part;
  size_t   n = n_rows(x);
  tab_t   *t = cell_frame(x, "sample", "q", "estimate");
  mi_node *q = numbers(t->rows);
  for (size_t k = 0; k < t->rows; k++) {
    const char *s = t->col[1]->v.s[k];
    q->v.d[k] = mi_number_of_text(*s == 'q' ? s + 1 : s);
  }
  t->col[1] = q;
  for (int k = 0; k < 2; k++) {
    const mi_node *v = attr_of(x, LIMITS[k]);
    tab_add(t, LIMITS[k], v ? slice(v, 0, v->n) : first_of(NULL, t->rows));
  }
  int *at = (int *) mi_alloc(t->rows + 1, sizeof(int));
  for (size_t k = 0; k < t->rows; k++) at[k] = names_of(x, 0) ? (int) (k % n) : -1;
  for (int k = 0; k < 3; k++) {
    const mi_node *v = attr_of(x, MORE[k]);
    if (v && v->n == n) tab_add(t, MORE[k], mi_take(slice(v, 0, n), at, (int) t->rows));
  }
  return t;
}


//======================================================
// Results of several tables.
//======================================================

// make.unique(gsub('[^a-z0-9_]+', '_', tolower(name)))
static const char *plain_name (const char *s) {
  char  *out = (char *) mi_alloc(strlen(s) + 2, 1);
  size_t n   = 0;
  for (int gap = 0; *s; s++) {
    char c = *s >= 'A' && *s <= 'Z' ? (char) (*s + 32) : *s;
    int  ok = (c >= 'a' && c <= 'z') || (c >= '0' && c <= '9') || c == '_';
    if (ok) out[n++] = c; else if (!gap) out[n++] = '_';
    gap = !ok;
  }
  out[n] = '\0';
  return out;
}

static tab_t *of_test (const mi_node *x, const char *part) {

  if (strcmp(part, "pairwise") == 0) return plain_rows(part_of(x, "pairwise"), "pair");
  if (strcmp(part, "kernels") == 0)  return plain_rows(part_of(x, "kernels"), "metric");
  if (strcmp(part, "table") == 0) {
    static const char *const PLAIN[][2] = {
      { "Df", "df" }, { "SumOfSqs", "sum_sq" }, { "Sum Sq", "sum_sq" }, { "Mean Sq", "mean_sq" }, { "MeanSqs", "mean_sq" }, { "R2", "r_squared" },
      { "F", "f" }, { "F.Model", "f" }, { "Pr(>F)", "p_value" }, { "N.Perm", "n_perm" }, { "Variance", "variance" }, { "Pr(>Chi)", "p_value" } };
    tab_t *t = plain_rows(part_of(x, "table"), "term");
    for (int k = 0; k < t->n; k++) {
      const char *name = t->name[k];
      for (int j = 0; j < 12; j++) if (strcmp(t->name[k], PLAIN[j][0]) == 0) name = PLAIN[j][1];
      t->name[k] = plain_name(name);
    }
    const char *const *own = mi_make_unique(t->name, t->n);
    for (int k = 0; k < t->n; k++) {
      t->name[k] = own[k];
      if (strcmp(own[k], "term") != 0) continue;
      const char **s   = mi_labels(t->col[k]);
      mi_node     *out = texts(t->rows);
      for (size_t i = 0; i < t->rows; i++) {
        if (!s[i]) continue;
        char *c = (char *) mi_alloc(strlen(s[i]) + 1, 1), *to = c;
        for (const char *from = s[i]; *from; from++) if (*from != '`') *to++ = *from;
        *to = '\0';
        out->v.s[i] = c;
      }
      t->col[k] = out;
    }
    return t;
  }

  static const char *const REST[] = { "p_value", "z", "n_perm" };
  const mi_node *stat = part_of(x, "statistic"), *n = part_of(x, "n_samples");
  tab_t         *t    = tab_new(stat ? stat->n : 1);
  const mi_node *partial = part_of(x, "partial");
  const char    *what    = kind_of(x, 0);
  if (has_kind(x, "mantel") && partial && partial->type == MI_T_LOGICAL && partial->n == 1 && partial->v.i[0] == 1) what = "mantel_partial";
  tab_add(t, "test", repeated(mi_node_string(NULL, what), t->rows));
  if (stat && mi_node_attr(stat, "names")) tab_add(t, "stat_name", mi_node_attr(stat, "names"));
  if (stat) tab_add(t, "statistic", stat);
  for (int k = 0; k < 3; k++) if (part_of(x, REST[k])) tab_add(t, REST[k], repeated(part_of(x, REST[k]), t->rows));
  tab_add(t, "n_samples", repeated(n ? n : mi_node_integer(NULL, MI_NA_INT), t->rows));
  return t;
}
static int has_test (const mi_node *x, const char *part) {
  return strcmp(part, "test") == 0 || is_frame(part_of(x, part));
}

static tab_t *of_parts   (const mi_node *x, const char *part) { return list_part(x, part, "name"); }
static tab_t *of_network (const mi_node *x, const char *part) { return list_part(x, part, "feature"); }
static tab_t *of_hill    (const mi_node *x, const char *part) { return list_part(x, part, "sample"); }

static tab_t *of_forest (const mi_node *x, const char *part) {
  return strcmp(part, "confusion") == 0 ? cell_frame(part_of(x, "confusion"), "observed", "predicted", "n") : list_part(x, part, "feature");
}

static tab_t *of_prc (const mi_node *x, const char *part) {
  if (strcmp(part, "axes") == 0) {
    const mi_node *eig = part_of(x, "eig"), *prop = part_of(x, "prop");
    tab_t         *t   = tab_new(eig->n);
    if (mi_node_attr(eig, "names")) tab_add(t, "axis", mi_node_attr(eig, "names"));
    tab_add(t, "eigenvalue", eig);
    tab_add(t, "proportion", first_of(prop, eig->n));
    return t;
  }
  return strcmp(part, "weights") == 0 ? id_frame(part_of(x, "weights"), "feature") : list_part(x, part, "term");
}
static int has_prc (const mi_node *x, const char *part) {
  return strcmp(part, "axes") == 0 || has_list_part(x, part);
}

static tab_t *of_tune (const mi_node *x, const char *part) {
  if (strcmp(part, "error_class") == 0) return cell_frame(part_of(x, "error_class"), "class", "component", "error");
  if (strcmp(part, "n_features") != 0)  return list_part(x, part, "name");
  const mi_node *nf = part_of(x, "n_features");
  int            by = nf->type == MI_T_LIST;
  size_t         m  = 0;
  for (size_t b = 0; b < (by ? nf->n : 1); b++) m += by ? nf->v.list[b]->n : nf->n;
  mi_node *block = texts(m), *comp = texts(m), *n = numbers(m);
  for (size_t b = 0, at = 0; b < (by ? nf->n : 1); b++) {
    const mi_node *v = by ? nf->v.list[b] : nf, *names = names_or(mi_node_attr(v, "names"), v->n);
    for (size_t k = 0; k < v->n; k++, at++) {
      if (by) block->v.s[at] = mi_data_name(nf, (int) b);
      comp->v.s[at] = names->v.s[k];
      n->v.d[at]    = mi_doubles(v)[k];
    }
  }
  tab_t *t = tab_new(m);
  if (by) tab_add(t, "block", block);
  tab_add(t, "component", comp);
  tab_add(t, "n_features", n);
  return t;
}

// The result's own table, and those beside it, among its attributes.
static tab_t *of_own (const mi_node *x, const char *part) {
  const mi_node *beside = part ? attr_of(x, part) : NULL;
  return tidy_rows(x, is_frame(beside) ? beside : x);
}
static int has_beside (const mi_node *x, const char *part) {
  return is_frame(attr_of(x, part));   // (The first part is always there: result_parts().)
}

static tab_t *of_neutral (const mi_node *x, const char *part) {
  static const char *const FIT =   // NEUTRAL_FIT
    "n_samples m m_lower m_upper m_se nm n_individuals detection "
    "r_squared rmse aic bic r_squared_binomial rmse_binomial aic_binomial bic_binomial "
    "r_squared_poisson rmse_poisson aic_poisson bic_poisson";
  if (strcmp(part, "features") == 0) return tidy_rows(x, x);
  const mi_node *m = attr_of(x, "m");
  tab_t         *t = tab_new(m->n);
  if (mi_node_attr(m, "names")) tab_add(t, "group", mi_node_attr(m, "names"));
  for (int k = 0; mi_word(FIT, k); k++) {
    const mi_node *v = attr_of(x, mi_word(FIT, k));
    if (v) tab_add(t, mi_word(FIT, k), repeated(slice(v, 0, v->n), t->rows));
  }
  return t;
}
static int has_neutral (const mi_node *x, const char *part) {
  return strcmp(part, "features") == 0 || attr_of(x, "m");
}

static tab_t *of_coinertia (const mi_node *x, const char *part) {
  const mi_node *v = part_of(x, part);
  if (strcmp(part, "axes") == 0) return own_columns(v);
  if (strcmp(part, "test") == 0) return mi_node_attr(v, ".mieco") ? of_test(v, "test") : one_row(v);
  return id_frame(v, strstr(part, "scores") ? "sample" : "feature");
}
static int has_coinertia (const mi_node *x, const char *part) {
  return strcmp(part, "test") != 0 || part_of(x, "test");
}

static tab_t *of_diablo (const mi_node *x, const char *part) {
  (void) part;
  const mi_node *scores = part_of(x, "scores");
  size_t         m      = 0;
  for (int pass = 0; ; pass++) {
    mi_node *block = texts(m), *comp = texts(m), *feature = texts(m), *weight = numbers(m);
    m = 0;
    for (size_t b = 0; b < scores->n; b++) {
      const mi_node *s = scores->v.list[b], *w = attr_of(s, "weights"), *sel = attr_of(s, "selected");
      const mi_node *rows = names_of(w, 0), *cols = names_or(names_of(w, 1), n_cols(w));
      for (size_t h = 0; h < n_cols(w); h++) {
        const mi_node *of = sel->v.list[h];
        const char   **ls = mi_labels(of);
        for (size_t k = 0; k < of->n; k++, m++) {
          if (!pass) continue;
          size_t i = 0;
          if (of->type == MI_T_STRING) while (rows && i < rows->n && strcmp(rows->v.s[i], ls[k]) != 0) i++;
          else i = (size_t) mi_int_of(of, k) - 1;
          block->v.s[m]   = mi_data_name(scores, (int) b);
          comp->v.s[m]    = cols->v.s[h];
          feature->v.s[m] = ls[k];
          weight->v.d[m]  = i < n_rows(w) ? mi_doubles(w)[h * n_rows(w) + i] : MI_NA_REAL;
        }
      }
    }
    if (!pass) continue;
    tab_t *t = tab_new(m);
    tab_add(t, "block", block);
    tab_add(t, "component", comp);
    tab_add(t, "feature", feature);
    tab_add(t, "weight", weight);
    return t;
  }
}

static tab_t *of_distance_decay (const mi_node *x, const char *part) {
  if (strcmp(part, "pairs") != 0) return of_own(x, part);
  const mi_node *pr = attr_of(x, "pairs"), *lab = part_of(pr, "labels"), *lev = part_of(pr, "levels"), *grp = part_of(pr, "group");
  const mi_node *at[2] = { part_of(pr, "item1"), part_of(pr, "item2") }, *like = attr_of(x, "similarity");
  size_t         n = at[0]->n;
  tab_t         *t = tab_new(n);
  for (int j = 0; j < 2; j++) {
    mi_node *s = texts(n);
    for (size_t k = 0; k < n; k++) {
      int i = mi_int_of(at[j], k);
      s->v.s[k] = lab ? lab->v.s[i - 1] : mi_text("%d", i);
    }
    tab_add(t, j ? "item2" : "item1", s);
  }
  mi_node *g = texts(n);
  for (size_t k = 0; lev && k < n; k++) { int i = mi_int_of(grp, k); g->v.s[k] = i == MI_NA_INT ? NULL : lev->v.s[i - 1]; }
  tab_add(t, "group", g);
  tab_add(t, "distance", part_of(pr, "distance"));
  tab_add(t, like && like->type == MI_T_LOGICAL && like->v.i[0] == 1 ? "similarity" : "dissimilarity", part_of(pr, "value"));
  return t;
}
static int has_distance_decay (const mi_node *x, const char *part) {
  const mi_node *v = attr_of(x, part);
  return strcmp(part, "comparisons") == 0 ? is_frame(v) : strcmp(part, "pairs") == 0 ? v && v->type == MI_T_LIST : 1;
}

static tab_t *of_dysbiosis_score (const mi_node *x, const char *part) {
  (void) part;
  tab_t         *own = sample_frame(x, "dysbiosis_score"), *t = tab_new(own->rows);
  const mi_node *grp = attr_of(x, "groups");
  const char   **g = mi_labels(grp), **c = mi_labels(attr_of(x, "control"));
  mi_node       *is = mi_node_new(NULL, MI_T_LOGICAL, t->rows);
  for (size_t k = 0; k < t->rows; k++) is->v.i[k] = g[k] && c[0] ? strcmp(g[k], c[0]) == 0 : MI_NA_INT;
  tab_add(t, "sample", own->col[0]);
  tab_add(t, "group", grp);
  tab_add(t, "control", is);
  tab_add(t, "dysbiosis_score", own->col[1]);
  if (attr_of(x, "dysbiotic")) tab_add(t, "dysbiotic", attr_of(x, "dysbiotic"));
  return t;
}

static tab_t *of_halla (const mi_node *x, const char *part) {

  static const char *const LISTS[] = { "x_features", "y_features" };
  if (strcmp(part, "associations") == 0) return own_columns(attr_of(x, "associations"));
  if (strcmp(part, "members") == 0) {
    const mi_node *f[2] = { part_of(x, LISTS[0]), part_of(x, LISTS[1]) }, *id = part_of(x, "block");
    size_t         m = 0, rows = (size_t) mi_df_rows(x);
    for (size_t i = 0; i < rows; i++) m += f[0]->v.list[i]->n + f[1]->v.list[i]->n;
    int     *at = (int *) mi_alloc(m + 1, sizeof(int));
    mi_node *tb = texts(m), *ft = texts(m);
    m = 0;
    for (size_t i = 0; i < rows; i++) for (int j = 0; j < 2; j++) {
      const char **s = mi_labels(f[j]->v.list[i]);
      for (size_t k = 0; k < f[j]->v.list[i]->n; k++, m++) { at[m] = (int) i; tb->v.s[m] = j ? "y" : "x"; ft->v.s[m] = s[k]; }
    }
    tab_t *t = tab_new(m);
    tab_add(t, "block", mi_take(id, at, (int) m));
    tab_add(t, "table", tb);
    tab_add(t, "feature", ft);
    return t;
  }
  tab_t *t = own_columns(x);
  for (int c = 0; c < t->n; c++) {
    if (t->col[c]->type != MI_T_LIST) continue;
    mi_node *s = texts(t->rows);
    for (size_t i = 0; i < t->rows; i++) {
      const mi_node *v = t->col[c]->v.list[i];
      const char   **l = mi_labels(v);
      s->v.s[i] = "";
      for (size_t k = 0; k < v->n; k++) s->v.s[i] = mi_text("%s%s%s", s->v.s[i], k ? "; " : "", l[k]);
    }
    t->col[c] = s;
  }
  return t;
}

static tab_t *of_mantel_regression (const mi_node *x, const char *part) {
  (void) part;
  return tidy_rows(x, part_of(x, "coefficients"));
}

static tab_t *of_phylo_signal (const mi_node *x, const char *part) {
  return strcmp(part, "optima") == 0 ? id_frame(attr_of(x, "optima"), "feature") : own_columns(x);
}


static tab_t *of_methods_text (const mi_node *x, const char *part) {
  (void) part;
  tab_t *t = tab_new(x->n);
  tab_add(t, "key",  names_or(mi_node_attr(x, "names"), x->n));
  tab_add(t, "text", slice(x, 0, x->n));
  return t;
}


//======================================================
// Bounds of p-values that are 0: clme_p_bounds(),
// trend_p_bounds().
//======================================================

// p.adjust() of pmax(p, least) within each of the families `by` (NULL: all are one).
static mi_node *adjusted (const double *p, size_t n, double least, const int *by, const char *method) {
  mi_node *out = numbers(n);
  double  *q   = (double *) mi_alloc(n + 1, sizeof(double)), *w = (double *) mi_alloc(mi_p_adjust_wlen((int) n), sizeof(double));
  int      top = 0;
  for (size_t k = 0; k < n; k++) { out->v.d[k] = p[k]; if (by && by[k] > top) top = by[k]; }
  for (int f = 0; f <= top; f++) {
    int m = 0;
    for (size_t k = 0; k < n; k++) if ((!by || by[k] == f) && !mi_isnan(p[k])) q[m++] = p[k] > least ? p[k] : least;
    mi_p_adjust(q, m, mi_p_adjust_method(method), 0, q, w);
    m = 0;
    for (size_t k = 0; k < n; k++) if ((!by || by[k] == f) && !mi_isnan(p[k])) out->v.d[k] = q[m++];
  }
  return out;
}

static const mi_node *tab_get (const tab_t *t, const char *name) {
  for (int k = 0; k < t->n; k++) if (strcmp(t->name[k], name) == 0) return t->col[k];
  return NULL;
}

// The families of the rows of `t`: those whose columns `a` and `b` (or NULL) are the
// same. split_families()
static int *families (const tab_t *t, const char *a, const char *b) {
  const mi_node *cols[2] = { a ? tab_get(t, a) : NULL, b ? tab_get(t, b) : NULL };
  int           *by = (int *) mi_alloc(t->rows + 1, sizeof(int)), n = 0;
  size_t        *first = (size_t *) mi_alloc(t->rows + 1, sizeof(size_t));
  const char   **s[2] = { cols[0] ? mi_labels(cols[0]) : NULL, cols[1] ? mi_labels(cols[1]) : NULL };
  for (size_t i = 0; i < t->rows; i++) {
    int f = 0;
    for (; f < n; f++) {
      int same = 1;
      for (int c = 0; c < 2 && same; c++) if (s[c]) {
        const char *x = s[c][i], *y = s[c][first[f]];
        same = x && y ? strcmp(x, y) == 0 : x == y;
      }
      if (same) break;
    }
    if (f == n) first[n++] = i;
    by[i] = f;
  }
  return by;
}

// Adds clme_p_bounds() to the table `t` of `x`: at its end, or of a split result
// before its last column, `reason`.
static tab_t *with_clme_bounds (const mi_node *x, tab_t *t, int split) {

  const mi_node *B = attr_of(x, "n_bootstraps"), *p = tab_get(t, "p_value"), *own = tab_get(t, "p_adjusted_bound"), *q = NULL;
  if (strcmp(text_of(attr_of(x, "method"), ""), "alpha_clme") != 0 || !B || !p) return t;
  double b = 1 / mi_doubles(B)[0];
  if (own) q = own;
  else if (split) {
    const mi_node *info = mi_node_attr(x, "split");
    const char    *column = strcmp(text_of(mi_node_get(info, "adjust"), ""), "level") == 0 ? text_of(mi_node_get(info, "column"), NULL) : NULL;
    q = adjusted(mi_doubles(p), t->rows, b, families(t, "metric", column), text_of(mi_node_get(info, "p_adjust"), "none"));
  }
  else if (tab_get(t, "p_adjusted")) q = adjusted(mi_doubles(p), t->rows, b, families(t, "metric", NULL), text_of(attr_of(x, "p_adjust"), "none"));

  const double *has  = mi_doubles(p);
  mi_node      *each = numbers(t->rows), *each_q = q ? numbers(t->rows) : NULL;
  for (size_t k = 0; k < t->rows; k++) {
    int none = split && mi_isnan(has[k]);
    each->v.d[k] = none ? MI_NA_REAL : b;
    if (q) each_q->v.d[k] = none ? MI_NA_REAL : mi_doubles(q)[k];
  }
  tab_t *out = tab_new(t->rows);
  for (int k = 0; k < t->n; k++) {
    int here = split && k == t->n - 1;
    if (here) { tab_add(out, "p_value_bound", each); if (q) tab_add(out, "p_adjusted_bound", each_q); }
    if (!own || strcmp(t->name[k], "p_adjusted_bound") != 0 || split) tab_add(out, t->name[k], t->col[k]);
    else tab_add(out, t->name[k], each_q);
  }
  if (!split) { tab_add(out, "p_value_bound", each); if (q && !own) tab_add(out, "p_adjusted_bound", each_q); }
  return out;
}

static tab_t *of_alpha_clme (const mi_node *x, const char *part) {
  tab_t *t = of_own(x, part);
  return strcmp(part, "means") == 0 || strcmp(part, "coef") == 0 ? t : with_clme_bounds(x, t, 0);
}

static tab_t *of_ancombc_trend (const mi_node *x, const char *part) {
  (void) part;
  tab_t         *t = tidy_rows(x, x);
  const mi_node *b = attr_of(x, "p_value_bound"), *coef = attr_of(x, "coef"), *p = tab_get(t, "p_value");
  if (!b || !coef || !p || t->rows != (is_matrix(coef) ? n_rows(coef) : is_frame(coef) ? (size_t) mi_df_rows(coef) : coef->n)) return t;
  mi_node *each = numbers(t->rows), *q;
  for (size_t k = 0; k < t->rows; k++) each->v.d[k] = mi_doubles(b)[0];
  q = adjusted(mi_doubles(p), t->rows, mi_doubles(b)[0], NULL, text_of(attr_of(x, "p_adjust"), "none"));
  for (size_t k = 0; k < t->rows; k++) if (mi_isnan(q->v.d[k])) q->v.d[k] = 1;
  tab_add(t, "p_value_bound", each);
  tab_add(t, "p_adjusted_bound", q);
  return t;
}


//======================================================
// Which of these a kind of result has. The first of its
// kinds that is here is taken, for each of the two.
//======================================================
typedef struct {
  const char *kind;
  tab_t    *(*frame)(const mi_node *x, const char *part);   // as_data_frame_mieco_<kind>()
  int       (*has)(const mi_node *x, const char *part);     // has_parts_mieco_<kind>()
} kind_t;

static const kind_t KINDS[] = {
  { "alpha",                of_alpha,                NULL },
  { "alpha_clme",           of_alpha_clme,           has_beside },
  { "alpha_test",           of_own,                  has_beside },
  { "ancombc_trend",        of_ancombc_trend,        NULL },
  { "assembly",             of_own,                  has_beside },
  { "beta_partition",       of_beta_partition,       NULL },
  { "beta_partition_multi", of_beta_partition_multi, has_beta_partition_multi },
  { "cohesion",             of_own,                  has_beside },
  { "coinertia",            of_coinertia,            has_coinertia },
  { "core_occupancy",       of_own,                  has_beside },
  { "da",                   of_own,                  has_beside },
  { "dbmem",                of_dbmem,                NULL },
  { "diablo",               of_diablo,               NULL },
  { "diablo_tune",          of_tune,                 has_list_part },
  { "dist",                 of_dist,                 NULL },
  { "distance_decay",       of_distance_decay,       has_distance_decay },
  { "dysbiosis_score",      of_dysbiosis_score,      NULL },
  { "feature_volatility",   of_network,              has_list_part },
  { "halla",                of_halla,                NULL },
  { "hill_extrapolation",   of_hill,                 has_list_part },
  { "hill_standardize",     of_hill_standardize,     NULL },
  { "icamp",                of_parts,                has_list_part },
  { "log_ratio",            of_log_ratio,            NULL },
  { "mantel_regression",    of_mantel_regression,    NULL },
  { "network",              of_network,              has_list_part },
  { "network_compare",      of_parts,                has_list_part },
  { "methods_text",         of_methods_text,         NULL },
  { "neutral_model",        of_neutral,              has_neutral },
  { "nodf",                 of_nodf,                 NULL },
  { "ord",                  of_ord,                  has_ord },
  { "phylo_signal",         of_phylo_signal,         NULL },
  { "prc",                  of_prc,                  has_prc },
  { "random_forest",        of_forest,               has_list_part },
  { "source",               of_source,               has_source },
  { "splsda_tune",          of_tune,                 has_list_part },
  { "stochasticity_ratio",  of_own,                  has_beside },
  { "test",                 of_test,                 has_test },
  { "variation_array",      of_variation_array,      NULL },
  { "varpart_hierarchical", of_own,                  NULL },
  { "volatility",           of_parts,                has_list_part },
  { "zero_pattern",         of_zero_pattern,         NULL },
};

static const kind_t *kind_row (const mi_node *x, int parts) {
  for (size_t k = 0; kind_of(x, k); k++)
    for (size_t j = 0; j < sizeof(KINDS) / sizeof(KINDS[0]); j++)
      if ((!parts || KINDS[j].has) && strcmp(KINDS[j].kind, kind_of(x, k)) == 0) return &KINDS[j];
  return NULL;
}

// What a split result's own table is, of the function that made it (its row of
// MI_SPLIT_FNS), or NULL for a result of no split.
static const mi_split_fn_t *split_row (const mi_node *x) {
  const mi_node *fn = mi_node_get(mi_node_attr(x, ".mieco"), "fn");
  const mi_node *split = mi_node_attr(x, "split");
  if (!has_kind(x, "split") || !split || split->type != MI_T_LIST || !fn || fn->type != MI_T_STRING) return NULL;
  for (size_t k = 0; MI_SPLIT_FNS[k].fn; k++) if (strcmp(MI_SPLIT_FNS[k].fn, fn->v.s[0]) == 0) return &MI_SPLIT_FNS[k];
  return NULL; // # nocov
}

const char *const *mi_result_parts (const mi_node *x, int *n) {

  const char *can = NULL;
  for (size_t k = 0; kind_of(x, k) && !can; k++) can = mi_words_of(MI_PARTS, kind_of(x, k));
  int          most = 0;
  while (can && mi_word(can, most)) most++;
  const char         **out = (const char **) mi_alloc((size_t) most + 2, sizeof(char *));
  const mi_split_fn_t *sp  = split_row(x);
  const kind_t        *row = kind_row(x, 1);
  *n = 0;
  if (sp) out[(*n)++] = sp->main;
  for (int k = 0; k < most; k++) {
    const char *name = mi_word(can, k);
    if (sp ? strcmp(name, sp->main) != 0 && mi_node_attr(x, name) != NULL : !row || (row->has == has_beside && !k) || row->has(x, name)) out[(*n)++] = name;
  }
  if (sp) out[(*n)++] = "levels";
  return out;
}

// A list of vectors as `name` and `value`; and several such lists, as list_metrics(val =
// "list") gives, under one another, each beside its own name (or its number). NULL for any
// other list.
static tab_t *listed (const mi_node *x) {
  int                   several = x->n && x->v.list[0]->type == MI_T_LIST, text = 0, real = 0;
  size_t                n = several ? x->n : 1, m = 0, at = 0;
  const mi_node *const *each = several ? (const mi_node *const *) x->v.list : &x, *own = mi_node_attr(x, "names");
  if (several && !own) own = positions(n);
  for (size_t j = 0; j < n; j++) {
    if (each[j]->type != MI_T_LIST || (each[j]->n && !mi_node_attr(each[j], "names")) || (several && mi_node_attr(each[j], "class"))) return NULL;
    for (size_t k = 0; k < each[j]->n; k++) {
      const mi_node *v = each[j]->v.list[k];
      if (!mi_is_atomic(v)) return NULL;
      m    += v->n;
      text |= v->type == MI_T_STRING;   // (unlist(): text where one of them is, else numbers.)
      real |= v->type == MI_T_DOUBLE;
    }
  }
  mi_node *of = texts(several ? m : 0), *name = texts(m), *value = mi_node_new(NULL, text ? MI_T_STRING : real ? MI_T_DOUBLE : MI_T_INTEGER, m);
  for (size_t j = 0; j < n; j++) {
    const mi_node *names = mi_node_attr(each[j], "names");
    for (size_t k = 0; k < each[j]->n; k++) {
      const mi_node *v = each[j]->v.list[k];
      const char   **s = text ? mi_labels(v) : NULL;
      for (size_t i = 0; i < v->n; i++, at++) {
        if (several)   of->v.s[at] = own->v.s[j];
        name->v.s[at] = names->v.s[k];
        if (text)      value->v.s[at] = s[i];
        else if (real) value->v.d[at] = v->type == MI_T_DOUBLE ? v->v.d[i] : v->v.i[i] == MI_NA_INT ? MI_NA_REAL : v->v.i[i];
        else           value->v.i[at] = v->v.i[i];
      }
    }
  }
  tab_t *t = tab_new(m);
  if (several) tab_add(t, "method", of);
  tab_add(t, "name", name);
  tab_add(t, "value", value);
  return t;
}

// The table of a result; NULL for none.
static tab_t *table_of (const mi_node *x, const char *part) {

  int                n;
  const char *const *parts = mi_result_parts(x, &n);
  if (part) {
    int k = 0;
    while (k < n && strcmp(parts[k], part) != 0) k++;
    if (k == n) {
      const char *all = "";
      for (k = 0; k < n; k++) all = mi_text("%s%s\"%s\"", all, k ? ", " : "", parts[k]);
      if (n > 1) mi_input_error("part", NULL, "This result has no part \"%s\". Its parts: %s.", part, all);
      mi_input_error("part", NULL, "This result has one table, so it has no part \"%s\": leave `part` out.", part);
    }
  }
  if (!part && n) part = parts[0];

  const mi_split_fn_t *sp = split_row(x);
  if (sp) {
    if (strcmp(part, "levels") == 0) return tidy_rows(x, mi_node_get(mi_node_attr(x, "split"), "levels"));
    tab_t *t = tidy_rows(x, strcmp(part, sp->main) == 0 ? x : mi_node_attr(x, part));
    // (The parts with p-values of their own.)
    int here = 0;
    for (int k = 0; sp->tables && mi_word(sp->tables, k); k++) {
      const char *w = mi_word(sp->tables, k);
      here |= strncmp(w, part, strlen(part)) == 0 && w[strlen(part)] == ':';
    }
    return here ? with_clme_bounds(x, t, 1) : t;
  }

  const kind_t *row = kind_row(x, 0);
  if (row) return row->frame(x, part);
  if (is_frame(x)) return tidy_rows(x, x);
  if (is_matrix(x)) return id_frame(x, "name");
  const mi_node *names = mi_node_attr(x, "names");
  // (What plot_composition() and plot_abundance() drew, beside the rest: a row per sample and
  // segment, and a row per feature.)
  if (x->type == MI_T_LIST && names && is_frame(mi_node_get(x, "table"))) return tidy_rows(x, mi_node_get(x, "table"));
  if (x->type == MI_T_LIST && names && is_matrix(mi_node_get(x, "values"))) return id_frame(mi_node_get(x, "values"), "feature");
  if (x->type == MI_T_LIST) return listed(x);
  if (!mi_is_atomic(x) || mi_node_attr(x, "dim")) return NULL;
  tab_t *t = tab_new(x->n);
  if (names) tab_add(t, "name", names);
  tab_add(t, "value", mi_node_inherits(x, "factor") ? x : slice(x, 0, x->n));
  return t;
}

// A table of the input's kind: rarefied counts, corrected ones.
static int is_table (const mi_node *x) {
  return (has_kind(x, "table") || has_kind(x, "batch")) && is_matrix(x);
}


//======================================================
// As text: cli_table_text().
//======================================================

// Text without a tab or a line's end; NA for a missing one.
static void out_plain (const mi_out_t *out, const char *s) {
  if (!s) { mi_out(out, "NA"); return; }
  for (;;) {
    size_t n = strcspn(s, "\t\r\n");
    if (n) out->put(out->ctx, s, n);
    s += n;
    if (!*s++) return;
    mi_out(out, " ");
  }
}

// Name k of `names`, or `before` and its number where there are none.
static void out_name (const mi_out_t *out, const mi_node *names, const char *before, size_t k) {
  if (names) out_plain(out, names->v.s[k]); else { mi_out(out, before); mi_out_number(out, (double) k + 1); }
}

static void out_value (const mi_out_t *out, const mi_node *x, size_t k) {
  if (x->type == MI_T_DOUBLE)            mi_out_number(out, x->v.d[k]);
  else if (x->v.i[k] == MI_NA_INT)       mi_out(out, "NA");
  else if (x->type == MI_T_LOGICAL)      mi_out(out, x->v.i[k] ? "TRUE" : "FALSE");
  else                                   mi_out_number(out, x->v.i[k]);
}

static int numeric_column (const mi_node *x) {
  return mi_is_numeric(x) && !mi_node_inherits(x, "factor") && !mi_node_inherits(x, "Date");
}

static void out_table (const mi_out_t *out, const tab_t *t) {
  const char ***text = (const char ***) mi_alloc((size_t) t->n + 1, sizeof(char **));
  for (int j = 0; j < t->n; j++) {
    const mi_node *c = t->col[j];
    if (c->n != t->rows) mi_error("Internal error: the column `%s` has %.0f values for %.0f rows.", t->name[j], (double) c->n, (double) t->rows); // # nocov
    text[j] = numeric_column(c) || c->type == MI_T_LIST ? NULL : mi_labels(c);
    if (j) mi_out(out, "\t");
    out_plain(out, t->name[j]);
  }
  mi_out(out, "\n");
  for (size_t i = 0; i < t->rows; i++) {
    for (int j = 0; j < t->n; j++) {
      const mi_node *c = t->col[j];
      if (j) mi_out(out, "\t");
      if (text[j]) out_plain(out, text[j][i]);
      else if (c->type != MI_T_LIST) out_value(out, c, i);
      else {
        // (Several values in one cell.)
        const mi_node *v = c->v.list[i];
        const char   **s = mi_is_atomic(v) && !numeric_column(v) ? mi_labels(v) : NULL;
        for (size_t k = 0; mi_is_atomic(v) && k < v->n; k++) {
          if (k) mi_out(out, ";");
          if (s) out_plain(out, s[k]); else out_value(out, v, k);
        }
      }
    }
    mi_out(out, "\n");
  }
}

// A matrix, turned or not, its samples' or its features' names first, as `id`.
static void out_matrix (const mi_out_t *out, const mi_node *m, const char *id, int turn) {
  size_t         n = n_rows(m), p = n_cols(m), rows = turn ? p : n, cols = turn ? n : p;
  const mi_node *rn = names_of(m, turn), *cn = names_of(m, !turn);
  mi_out(out, id);
  for (size_t j = 0; j < cols; j++) { mi_out(out, "\t"); out_name(out, cn, "V", j); }
  mi_out(out, "\n");
  for (size_t i = 0; i < rows; i++) {
    out_name(out, rn, "", i);
    for (size_t j = 0; j < cols; j++) {
      mi_out(out, "\t");
      out_value(out, m, turn ? i * n + j : j * n + i);
    }
    mi_out(out, "\n");
  }
}

// Distances as a square table, whose first field is empty, as QIIME 2's are.
static int out_square (const mi_out_t *out, const mi_node *x) {
  int size = mi_int_of(mi_node_attr(x, "Size"), 0);
  if (!numeric_column(x) || size < 0 || (double) size * (size - 1.0) / 2 != (double) x->n) return 0;
  size_t         n      = (size_t) size;
  const mi_node *labels = mi_node_attr(x, "Labels");
  if (labels && (labels->type != MI_T_STRING || labels->n != n)) labels = NULL;
  for (size_t j = 0; j < n; j++) { mi_out(out, "\t"); out_name(out, labels, "", j); }
  mi_out(out, "\n");
  for (size_t i = 0; i < n; i++) {
    out_name(out, labels, "", i);
    for (size_t j = 0; j < n; j++) {
      mi_out(out, "\t");
      size_t a = i > j ? i : j, b = i > j ? j : i;   // (The lower triangle, column by column.)
      if (i == j) mi_out(out, "0"); else out_value(out, x, n * b - b * (b + 1) / 2 + a - b - 1);
    }
    mi_out(out, "\n");
  }
  return 1;
}

int mi_out_result_table (const mi_out_t *out, const mi_node *x, const char *part, int rows) {
  if (part && strcmp(part, "matrix") == 0) return out_square(out, x);
  if (is_table(x) && !part) {
    out_matrix(out, x, rows ? "sample" : "feature", !rows);
    return 1;
  }
  tab_t *t = table_of(x, part);
  if (!t) return 0;
  out_table(out, t);
  return 1;
}

// The same as a node, for a binding that has tables of its own: the values as
// they are, not as text.
mi_node *mi_result_frame (const mi_node *x, const char *part) {
  const tab_t *t = is_table(x) && !part ? id_frame(x, "name") : table_of(x, part);
  if (!t) return NULL;
  mi_pool *pool = mi_result_pool();
  mi_node *res  = mi_node_new(pool, MI_T_LIST, (size_t) t->n), *rows = mi_node_new(pool, MI_T_INTEGER, t->rows);
  for (int k = 0; k < t->n; k++) mi_node_set(pool, res, (size_t) k, t->name[k], mi_node_copy(pool, t->col[k]));
  for (size_t k = 0; k < t->rows; k++) rows->v.i[k] = (int) k + 1;
  mi_node_set_attr(pool, res, "class", mi_node_string(pool, "data.frame"));
  mi_node_set_attr(pool, res, "row.names", rows);
  return res;
}

static mi_node *run_result_table (const mi_node *args) {
  const mi_node *x = mi_node_get(args, "x"), *part = mi_node_get(args, "part");
  if (!x) mi_input_error("x", NULL, "`x` is missing.");
  if (part && part->type != MI_T_NULL && (part->type != MI_T_STRING || part->n != 1 || !part->v.s[0])) mi_input_error("part", NULL, "`part` must be a string.");
  mi_node *res = mi_result_frame(x, part && part->type == MI_T_STRING ? part->v.s[0] : NULL);
  if (!res) mi_not_native("x", "The core has no table for this kind of result.");
  return res;
}

// The core's own functions for bindings begin with a dot, as those of call_text.c.
const mi_fn_t FNS_RESULT[] = {
  { ".result_table", run_result_table, NULL },
  { NULL, NULL, NULL }
};


//======================================================
// Newick: cli_newick().
//======================================================
static void out_label (const mi_out_t *out, const char *s) {
  int quote = 0;
  if (!s) s = "NA"; // # nocov
  for (const char *c = s; *c; c++)
    quote |= !((*c >= 'A' && *c <= 'Z') || (*c >= 'a' && *c <= 'z') || (*c >= '0' && *c <= '9') || *c == '.' || *c == '-');
  if (!quote) { mi_out(out, s); return; }
  mi_out(out, "'");
  for (; *s; s++) { if (*s == '\'') mi_out(out, "'"); out->put(out->ctx, s, 1); }
  mi_out(out, "'");
}

void mi_out_newick (const mi_out_t *out, const mi_node *tree) {

  const mi_node *edges = part_of(tree, "edge"), *tips = part_of(tree, "tip.label"), *nodes = part_of(tree, "node.label"), *len = part_of(tree, "edge.length");
  size_t         m = n_rows(edges), n = tips->n, all = n + 1;
  const int     *from = mi_integers(edges), *to = from + m;
  for (size_t e = 0; e < m; e++) { if ((size_t) from[e] > all) all = (size_t) from[e]; if ((size_t) to[e] > all) all = (size_t) to[e]; }

  // Each node's first edge, and each edge's next from the same node, in the
  // tree's order.
  size_t *first = (size_t *) mi_alloc(all + 1, sizeof(size_t)), *last = (size_t *) mi_alloc(all + 1, sizeof(size_t)), *next = (size_t *) mi_alloc(m + 1, sizeof(size_t));
  char   *child = (char *) mi_alloc(all + 1, 1);
  memset(first, 0, (all + 1) * sizeof(size_t));
  memset(last,  0, (all + 1) * sizeof(size_t));
  memset(next,  0, (m + 1) * sizeof(size_t));
  memset(child, 0, all + 1);
  for (size_t e = 1; e <= m; e++) {   // (Edges from 1; 0: none.)
    size_t a = (size_t) from[e - 1];
    if (last[a]) next[last[a]] = e; else first[a] = e;
    last[a] = e;
    child[to[e - 1]] = 1;
  }
  size_t root = 0;
  for (size_t e = 0; e < m && !root; e++) if (!child[from[e]]) root = (size_t) from[e];

  // A walk that needs no stack of its own calls: the edges open now.
  size_t *open = (size_t *) mi_alloc(m + 2, sizeof(size_t)), depth = 0;
  mi_out(out, "(");
  size_t e = root ? first[root] : 0;
  while (e || depth) {
    if (e) {
      size_t node = (size_t) to[e - 1];
      if (node > n) { open[depth++] = e; mi_out(out, "("); e = first[node]; continue; }
      out_label(out, tips->v.s[node - 1]);
    }
    else {
      e = open[--depth];
      mi_out(out, ")");
      size_t k = (size_t) to[e - 1] - n - 1;
      if (nodes && k < nodes->n) out_label(out, nodes->v.s[k]);
    }
    if (len) { mi_out(out, ":"); out_value(out, len, e - 1); }
    if (next[e]) mi_out(out, ",");
    e = next[e];
  }
  mi_out(out, ")");
  if (nodes && root > n && root - n - 1 < nodes->n) out_label(out, nodes->v.s[root - n - 1]);
  mi_out(out, ";\n");
}
