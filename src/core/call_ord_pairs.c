// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The comparisons of two ordinations or tables of the same samples by name
// (plans/core_call.md): procrustes(), procrustes_test() and coinertia(). Ported
// from mieco's own R code (MIT, the owner's): R/procrustes.r (whose rotation
// follows SciPy's orthogonal_procrustes(), BSD-3-Clause: procrustes.c),
// R/coinertia.r and cross_y() of R/cross_assoc.r, whose functions are named at
// each part.

#include "ord.h"
#include "call.h"
#include "linalg.h"
#include "stats.h"
#include "procrustes.h"
#include "coinertia.h"

#define SQRT_EPS 1.4901161193847656e-08

static double *doubles (size_t n) { return (double *) mi_alloc(n + 1, sizeof(double)); }

static double *transposed (const double *x, int n, int p) {
  double *t = doubles((size_t) n * (size_t) p);
  for (int j = 0; j < p; j++) for (int i = 0; i < n; i++) t[j + (size_t) i * p] = x[i + (size_t) j * n];
  return t;
}

// Whether any of the n names is like another, a missing one too.
static int repeats (const char *const *s, int n) {
  int *at, na = 0;
  mi_match_names(s, n, s, n, &at);
  for (int k = 0; k < n; k++) if (s[k] ? at[k] != k : na++) return 1;
  return 0;
}

// Both have names, and the same: `*rows` gets the row of `y` for each of x's
// samples. An error says which lacks which: `a` and `b` are their arguments,
// `arg` whether the error names one.
static void match_samples (const mi_node *x, const mi_node *y, const char *a, const char *b, int arg, int **rows) {
  const char *who[2] = { a, b };
  const mi_node *of[2] = { x, y };
  for (int s = 0; s < 2; s++) if (repeats(of[s]->v.s, (int) of[s]->n)) mi_input_error(who[s], NULL, "`%s` has duplicate sample names.", who[s]);
  for (int s = 1; s >= 0; s--) {   // First the names of x that y lacks.
    const mi_node *has = of[1 - s], *lacks = of[s];
    int *at, lost = mi_match_names(has->v.s, (int) has->n, lacks->v.s, (int) lacks->n, &at), m = 0, na = 0;
    const char *all = "";
    for (size_t k = 0; k < lacks->n; k++) na |= !lacks->v.s[k];
    if (s) *rows = at;
    for (size_t k = 0; lost && k < has->n; k++) if (at[k] < 0) {
      if (!has->v.s[k] && na) {   // (A missing name is one like others.)
        while (lacks->v.s[++at[k]]);
        lost--;
      }
      else if (m++ < 5) all = mi_text("%s%s\"%s\"", all, m > 1 ? ", " : "", has->v.s[k] ? has->v.s[k] : "NA");
    }
    if (m) mi_input_error(arg ? who[s] : NULL, NULL, "`%s` has no samples named %s%s, which `%s` has. Both must have the same samples.",
                          who[s], all, m > 5 ? mi_text(", and %d more", m - 5) : "", who[1 - s]);
  }
}


//======================================================
// procrustes_inputs(): `ord` (y) and `target` (x), n x k
// each, in the order of ord's samples.
//======================================================
typedef struct { int n, k; double *x, *y; const mi_node *labels, *cols; } pair_t;

// The PCoA of distances, whose errors name no argument.
typedef struct { const mi_frame_t *f; const char *arg; mi_pcoa_t p; } pcoa_call_t;
static void run_pcoa_call (void *arg) {
  pcoa_call_t *c = (pcoa_call_t *) arg;
  mi_pcoa_read(c->f, c->arg, mi_ord_axes(c->f), 0, &c->p);
}
static mi_pcoa_t pcoa_of (const mi_frame_t *f, const char *arg) {
  pcoa_call_t  c;
  mi_outcome_t o;
  c.f   = f;
  c.arg = arg;
  int status = mi_try(run_pcoa_call, &c, &o);
  for (mi_said_t *w = o.said; w; w = w->next) mi_warn(&w->warning);
  if (status != MI_OK) mi_input_error(NULL, NULL, "%s", o.error.text);
  return c.p;
}

// procrustes_coords(): an ordination, a matrix or a data frame; distances by
// their PCoA.
static void coordinates (const mi_frame_t *f, const char *arg, mi_coords_t *c) {

  const mi_node *v = mi_frame_value(f, arg);
  if (!v) mi_error("argument \"%s\" is missing, with no default", arg);
  if (mi_node_inherits(v, "dist")) {
    const mi_node *size = mi_node_attr(v, "Size");
    if (size && size->n == 1 && mi_int_of(size, 0) == 1) mi_input_error(arg, NULL, "`ord` and `target` must have at least 2 samples.");
    mi_pcoa_t p = pcoa_of(f, arg);
    memset(c, 0, sizeof(*c));
    c->n    = p.n;
    c->k    = p.m;
    c->x    = p.points;
    c->rows = p.labels;
    c->cols = (const char **) mi_alloc((size_t) p.m + 1, sizeof(char *));
    for (int j = 0; j < p.m; j++) c->cols[j] = mi_text("PCoA%d", j + 1);
  }
  else {
    if (mi_node_inherits(v, "data.frame")) for (size_t j = 0; j < v->n; j++)
      if (!mi_is_numeric(v->v.list[j])) mi_input_error(arg, NULL, "`%s` must be a numeric matrix or data frame of coordinates, or a dist object.", arg);
    (void) mi_coords_read(v, c);
  }
  if (c->n < 1 || c->k < 1) mi_input_error(arg, NULL, "`%s` must be a numeric matrix of coordinates, one row per sample, or a dist object.", arg);
  for (size_t e = 0; e < (size_t) c->n * (size_t) c->k; e++)
    if (!mi_isfinite(c->x[e])) mi_input_error(arg, NULL, "`%s` must not contain NA, NaN, or infinite values.", arg);
}

static void read_pair (const mi_frame_t *f, pair_t *p) {

  mi_coords_t y, x;
  int        *rows = NULL;
  coordinates(f, "ord",    &y);
  coordinates(f, "target", &x);
  if (y.rows && x.rows) match_samples(y.rows, x.rows, "ord", "target", 0, &rows);
  else if (x.n != y.n)  mi_input_error("ord", NULL, "`ord` has %d samples, but `target` has %d.", y.n, x.n);
  int n = p->n = y.n;
  p->labels = y.rows ? y.rows : x.rows;
  if (n < 2) mi_input_error("ord", NULL, "`ord` and `target` must have at least 2 samples.");

  // Axes: the first of both, or those asked for, with columns of 0 where one
  // has too few.
  const mi_node *axes = mi_frame_value(f, "axes");
  int            most = y.k > x.k ? y.k : x.k, k = y.k < x.k ? y.k : x.k, given = axes->type != MI_T_NULL, *at;
  if (given) {
    const double *v = mi_is_numeric(axes) ? mi_doubles(axes) : NULL;
    int ok = v && axes->n >= 1;
    k  = (int) axes->n;
    at = (int *) mi_alloc((size_t) k + 1, sizeof(int));
    for (int j = 0; ok && j < k; j++) {
      ok = v[j] >= 1 && v[j] <= most && floor(v[j]) == v[j];
      for (int i = 0; ok && i < j; i++) ok = v[i] != v[j];
      if (ok) at[j] = (int) v[j] - 1;
    }
    if (!ok) mi_input_error("axes", NULL, "`axes` must be distinct whole numbers between 1 and %d (the number of columns of `ord` or `target`, whichever is more).", most);
  }
  else {
    at = (int *) mi_alloc((size_t) k + 1, sizeof(int));
    for (int j = 0; j < k; j++) at[j] = j;
  }
  p->k = k;
  p->x = doubles((size_t) n * (size_t) k);
  p->y = doubles((size_t) n * (size_t) k);
  mi_node *cols = mi_node_new(NULL, MI_T_STRING, (size_t) k);
  for (int j = 0; j < k; j++) {
    for (int i = 0; i < n; i++) {
      p->y[i + (size_t) j * n] = at[j] < y.k ? y.x[i + (size_t) at[j] * n] : 0;
      p->x[i + (size_t) j * n] = at[j] < x.k ? x.x[(rows ? rows[i] : i) + (size_t) at[j] * n] : 0;
    }
    cols->v.s[j] = at[j] < x.k ? x.cols[at[j]] : y.cols[at[j]];
  }
  p->cols = cols;
}


//======================================================
// procrustes() and procrustes_test().
//======================================================

// Each column less its mean, in place; and x / by.
static void centre (double *x, int n, int k, double *mean) {
  mi_col_sums(x, (size_t) n, (size_t) k, 1, 0, mean);
  for (int j = 0; j < k; j++) for (int i = 0; i < n; i++) x[i + (size_t) j * n] -= mean[j];
}
static void divide (double *x, size_t len, double by) { for (size_t e = 0; e < len; e++) x[e] /= by; }

// procrustes_fit(): `ord` onto `target`. *ss gets the sum of squares left.
static mi_node *fit_pair (const mi_frame_t *f, const pair_t *p, const mi_node *symmetric, int sym, int dilate, double *ss) {

  int     n = p->n, k = p->k;
  size_t  len = (size_t) n * (size_t) k, kk = (size_t) k * (size_t) k;
  double *x = doubles(len), *y = doubles(len), *mx = doubles((size_t) k), *my = doubles((size_t) k);
  memcpy(x, p->x, len * sizeof(double));
  memcpy(y, p->y, len * sizeof(double));
  centre(x, n, k, mx);
  centre(y, n, k, my);
  double ssx = mi_dot(x, x, len), ssy = mi_dot(y, y, len);
  if (!(ssx > 0)) mi_input_error("target", NULL, "`target` has no variation: every sample is at the same point.");
  if (!(ssy > 0)) mi_input_error("ord", NULL, "`ord` has no variation: every sample is at the same point.");
  if (sym) {
    divide(x, len, sqrt(ssx));
    divide(y, len, sqrt(ssy));
    ssy = mi_dot(y, y, len);
  }

  // SciPy's orthogonal_procrustes(): X'Y = U S V', rotation V U'.
  double *c = doubles(kk), *d = doubles((size_t) k), *u = doubles(kk), *v = doubles(kk), *rot = doubles(kk), *yrot = doubles(len), *res = doubles((size_t) n);
  la_crossprod(x, n, k, y, k, c);
  la_svd(c, k, k, d, u, v);
  la_tcrossprod(v, k, k, u, k, rot);
  double dil = dilate ? mi_sum(d, (size_t) k, 0) / ssy : 1;
  la_matmul(y, n, k, rot, k, yrot);
  double *sq = doubles(len), *trans = doubles((size_t) k);
  for (size_t e = 0; e < len; e++) { yrot[e] = dil * yrot[e]; double r = x[e] - yrot[e]; sq[e] = r * r; }
  *ss = mi_sum(sq, len, 0);
  la_matmul(my, 1, k, rot, k, trans);
  for (int j = 0; j < k; j++) trans[j] = sym ? 0 : mx[j] - dil * trans[j];
  mi_row_sums(sq, (size_t) n, (size_t) k, 0, 0, res);
  for (int i = 0; i < n; i++) res[i] = sqrt(res[i]);

  mi_node *out = mi_ord_new("procrustes", yrot, n, k, p->labels, p->cols, NULL, NULL);
  mi_set(out, "ss",          mi_dbl(*ss));
  mi_set(out, "rotation",    mi_named_matrix(rot, k, k, p->cols, p->cols));
  mi_set(out, "translation", mi_numbers(trans, k, p->cols));
  mi_set(out, "dilation",    mi_dbl(dil));
  mi_set(out, "residuals",   mi_numbers(res, n, p->labels));
  mi_set(out, "symmetric",   symmetric ? mi_result_node(symmetric) : mi_flag(sym));
  mi_set(out, "target",      mi_named_matrix(x, n, k, p->labels, p->cols));
  mi_ord_end(f, out, NULL, NULL);
  return out;
}

static mi_node *run_procrustes (const mi_node *args) {
  mi_frame_t f;
  pair_t     p;
  double     ss;
  mi_frame_begin(&f, "procrustes", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  mi_check_arg(&f, "cpus");
  int sym = mi_flag_arg(&f, "symmetric"), dilate = mi_flag_arg(&f, "dilate");
  read_pair(&f, &p);
  return fit_pair(&f, &p, mi_frame_value(&f, "symmetric"), sym, dilate, &ss);
}

// Centred and scaled to a unit sum of squares, one sample per column.
static double *standard (const double *x, int n, int k) {
  double *z = doubles((size_t) n * (size_t) k);
  memcpy(z, x, (size_t) n * (size_t) k * sizeof(double));
  centre(z, n, k, doubles((size_t) k));
  divide(z, (size_t) n * (size_t) k, sqrt(mi_dot(z, z, (size_t) n * (size_t) k)));
  return transposed(z, n, k);
}

static mi_node *run_procrustes_test (const mi_node *args) {

  mi_frame_t    f;
  pair_t        p;
  mi_perms_t    pm;
  perm_source_t ps;
  double        ss;
  const mi_node *strata;
  mi_formula_err_t err = { 0 };
  mi_frame_begin(&f, "procrustes_test", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  mi_only_with_split(&f);
  mi_check_arg(&f, "seed");
  mi_check_arg(&f, "cpus");
  read_pair(&f, &p);
  int n = p.n;
  memset(&pm, 0, sizeof(pm));
  if (mi_per_sample(mi_frame_value(&f, "strata"), "strata", NULL, NULL, p.labels ? p.labels->v.s : NULL, n, "`ord`", &strata, &err)) mi_formula_raise(&err);
  mi_perms_strata(&pm, strata);
  mi_perms_read(&f, n, &pm);
  mi_perms_source(&f, &pm, n, &ps);

  mi_node *fit = fit_pair(&f, &p, NULL, 1, 1, &ss);
  double   r   = 1 - ss > 0 ? sqrt(1 - ss) : 0, *all = doubles((size_t) pm.n + 1);
  procrustes_protest(standard(p.x, n, p.k), standard(p.y, n, p.k), p.k, n, &ps, pm.n, f.cpus, all);
  mi_perm_test_t t = {
    "procrustes_test", "Procrustes randomization test (PROTEST)", NULL, "r", r, pm.n, n, all + 1,
    pm.given ? "supplied matrix" : pm.strata ? "within strata" : "free",
    mi_list(4, "ss", mi_dbl(ss), "n", mi_int(n), "n_axes", mi_int(p.k), "procrustes", fit) };
  return mi_test_new(&f, &t);
}


//======================================================
// coinertia(): its two tables (coin_input()).
//======================================================
enum { PCA, PCA_SCALED, CA, PCOA };
static const char *const METHODS[] = { "pca", "pca_scaled", "ca", "pcoa" };

typedef struct {
  const char    *arg, *title;
  int            method, n, p;
  const mi_node *labels, *cols;   // cols: of a table
  const double  *m;               // n x p, or the n x n squared distances
} side_t;

// coin_table(): a table of any type as an n x p matrix, its samples in rows.
static void read_table (const mi_node *v, const char *arg, side_t *s) {

  // A vector: one value per sample, a table of one column.
  if (mi_is_atomic(v) && !mi_node_attr(v, "dim") && (mi_is_numeric(v) || v->type == MI_T_LOGICAL)) {
    mi_node *bare = mi_node_new(NULL, MI_T_NULL, 0), *one = mi_df_new((int) v->n);
    const mi_node *names = mi_node_attr(v, "names");
    *bare = *v;
    bare->n_attr = 0;
    mi_df_add(one, arg, bare);
    if (names && names->type == MI_T_STRING) s->labels = names;
    v = one;
  }
  if (mi_node_inherits(v, "data.frame")) {
    mi_names_t bad = { NULL, 0, 0 };
    for (size_t j = 0; j < v->n; j++) {
      const mi_node *c = v->v.list[j];
      if (!(mi_is_numeric(c) || c->type == MI_T_LOGICAL) || mi_node_attr(c, "dim")) mi_names_add(&bad, mi_data_name(v, (int) j));
    }
    if (bad.n) mi_input_error(arg, NULL, "`%s` column %s is not numeric.", arg, mi_name_list(bad.s, bad.n));
    v = mi_df_matrix(v);
  }
  mi_table_t t;
  mi_table_read(v, &t);
  if (mi_node_inherits(v, "factor")) mi_input_error(arg, NULL, "`%s` must be numeric.", arg);
  if (t.form != MI_TABLE_NONE) {
    if (t.values == v && !mi_is_numeric(v) && v->type != MI_T_LOGICAL) mi_input_error(arg, NULL, "`%s` must be numeric.", arg);
    size_t        n;
    const double *x = mi_table_values(&t, &n);
    for (size_t e = 0; x && e < n; e++) if (!mi_isfinite(x[e])) mi_input_error(arg, NULL, "`%s` must not contain NA, NaN, or infinite values.", arg);
    int margin = t.margin ? t.margin : 1;
    s->n = margin == 1 ? t.n_rows : t.n_cols;
    s->p = margin == 1 ? t.n_cols : t.n_rows;
    double *m = doubles((size_t) s->n * (size_t) s->p);
    memset(m, 0, (size_t) s->n * (size_t) s->p * sizeof(double));
    init_n_ptrs(10);
    ecomatrix_t *em = mi_table_matrix(&t, margin);
    for (int i = 0; i < s->n; i++) for (int e = em->pos_vec[i]; e < em->pos_vec[i + 1]; e++) m[i + (size_t) em->otu_vec[e] * s->n] = em->val_vec[e];
    free_all();
    s->m = m;
    if (!s->labels) s->labels = mi_table_names(&t, margin);
    s->cols = mi_table_names(&t, 3 - margin);
  }
  if (s->n < 1 || s->p < 1) mi_input_error(arg, NULL, "`%s` must be a valid numeric matrix, with at least one sample and one feature.", arg);
  if (!s->cols) s->cols = mi_axis_names("", s->p);
}

static void read_side (const mi_frame_t *f, const char *arg, side_t *s) {

  const mi_node *v = mi_frame_value(f, arg), *kind = mi_node_get(mi_node_attr(v, ".mieco"), "kind"), *how;
  int dist = mi_node_inherits(v, "dist"), ord = 0;
  memset(s, 0, sizeof(*s));
  s->arg = arg;
  for (size_t k = 0; !dist && kind && k < kind->n; k++) ord |= strcmp(kind->v.s[k], "ord") == 0;
  const char *name = mi_text("%s_method", arg);
  how       = mi_frame_value(f, name);
  s->method = dist ? PCOA : PCA;
  if (how->type != MI_T_NULL) {
    int k = 0;
    while (k < 4 && !(how->type == MI_T_STRING && how->n == 1 && how->v.s[0] && strcmp(METHODS[k], how->v.s[0]) == 0)) k++;
    if (k == 4) mi_input_error(name, NULL, "`%s` must be 'pca', 'pca_scaled', 'ca' or 'pcoa'.", name);
    s->method = k;
  }
  if (dist && s->method != PCOA) mi_input_error(name, NULL, "`%s` is a distance matrix, so `%s` must be 'pcoa' (or NULL).", arg, name);
  if (!dist && s->method == PCOA) mi_input_error(name, NULL, "`%s = 'pcoa'` needs distances: give `%s` as a dist object, such as from beta_div().", name, arg);
  if (ord && s->method == CA) mi_input_error(name, NULL, "`%s` is an ordination, so `%s` must be 'pca' or 'pca_scaled'.", arg, name);
  if (dist || ord) s->title = mi_own_title(v);

  if (dist) {
    mi_distances_t d;
    mi_dist_read(v, arg, &d);
    size_t  n  = (size_t) d.n, e = 0;
    double *d2 = doubles(n * n);
    for (size_t j = 0; j < n; j++) {
      d2[j + j * n] = 0;
      for (size_t i = j + 1; i < n; i++, e++) d2[i + j * n] = d2[j + i * n] = d.dm[e] * d.dm[e];
    }
    s->n      = s->p = d.n;
    s->m      = d2;
    s->labels = mi_dist_labels(&d);
  }
  else if (ord) {
    mi_coords_t c;
    if (!mi_coords_read(v, &c)) mi_input_error(arg, NULL, "`%s` has no axes.", arg);
    for (size_t e = 0; e < (size_t) c.n * (size_t) c.k; e++)
      if (!mi_isfinite(c.x[e])) mi_input_error(arg, NULL, "`%s` must not contain NA, NaN, or infinite values.", arg);
    const mi_node *dn = mi_node_attr(v, "dimnames");
    s->n      = c.n;
    s->p      = c.k;
    s->m      = c.x;
    s->labels = c.rows;
    s->cols   = dn && dn->v.list[1]->type == MI_T_STRING ? dn->v.list[1] : mi_node_wrap(NULL, MI_T_STRING, c.cols, (size_t) c.k);
  }
  else read_table(v, arg, s);
}

// cross_y() (R/cross_assoc.r): `y` as names of columns of `data`: their table,
// for x's samples, whose rows of `data` are `rows`.
static void named_columns (mi_frame_t *f, const mi_data_t *data, const int *rows, const side_t *x) {
  const mi_node *y = mi_frame_value(f, "y");
  if (!data->node) mi_input_error("y", NULL, "`y` names columns, but `data` is not given.");
  mi_names_t miss = { NULL, 0, 0 }, used = { NULL, 0, 0 };
  int        p = (int) y->n, n = x->n;
  for (int j = 0; j < p; j++) if (!y->v.s[j] || !mi_data_column(data->node, y->v.s[j])) mi_names_add(&miss, y->v.s[j] ? y->v.s[j] : "NA");
  if (miss.n) mi_input_error("y", NULL, "`y` names %s, not column%s of `data`.", mi_name_list(miss.s, miss.n), miss.n > 1 ? "s" : "");
  if (!p) mi_input_error("y", NULL, "`y` has no columns.");
  // (A column named twice has a name of its own each time, as `[` gives it.)
  mi_node *cols = mi_node_new(NULL, MI_T_STRING, (size_t) p), *out;
  for (int j = 0; j < p; j++) mi_names_add(&used, y->v.s[j]);
  for (int j = 0; j < p; j++) {
    int again = 0;
    for (int i = 0; i < j; i++) again |= strcmp(y->v.s[i], y->v.s[j]) == 0;
    cols->v.s[j] = y->v.s[j];
    for (int k = 1; again; k++) {
      int had = used.n;
      cols->v.s[j] = mi_text("%s.%d", y->v.s[j], k);
      mi_names_add(&used, cols->v.s[j]);
      again = used.n == had;
    }
  }
  double *m = doubles((size_t) n * (size_t) p);
  for (int j = 0; j < p; j++) {
    const mi_node *c = mi_data_column(data->node, y->v.s[j]);
    if (!(mi_is_numeric(c) || c->type == MI_T_LOGICAL) || mi_node_attr(c, "dim"))
      mi_input_error("y", NULL, "`y` column '%s' is not numeric; use da_test() for groups.", cols->v.s[j]);
    for (int i = 0; i < n; i++) m[i + (size_t) j * n] = c->type == MI_T_DOUBLE ? c->v.d[rows[i]] : c->v.i[rows[i]] == MI_NA_INT ? NAN : c->v.i[rows[i]];
  }
  for (size_t e = 0; e < (size_t) n * (size_t) p; e++) if (!mi_isnan(m[e]) && !mi_isfinite(m[e])) mi_input_error("y", NULL, "`y` must not contain infinite values.");
  out = mi_named_matrix(m, n, p, x->labels, cols);
  mi_frame_replace(f, "y", out);
}


//======================================================
// Each table's analysis (coin_ca_weights(),
// coin_factor()).
//======================================================
typedef struct {
  int            r;          // Its rank:
  double        *f, *d;      // n x r, the factor U d; the singular values.
  const double  *v;          // p x r, and what each row is multiplied by:
  double        *isq;        // the axes in the table's columns; NULL: in its own axes
  int            p;
  const mi_node *cols;
} factor_t;

static double *ca_weights (const side_t *s) {
  size_t len = (size_t) s->n * (size_t) s->p;
  for (size_t e = 0; e < len; e++) if (s->m[e] < 0)
    mi_input_error(s->arg, NULL, "`%s` has negative values, which correspondence analysis (`%s_method = 'ca'`) cannot take.", s->arg, s->arg);
  double *r = doubles((size_t) s->n);
  mi_row_sums(s->m, (size_t) s->n, (size_t) s->p, 0, 0, r);
  const char **none = (const char **) mi_alloc((size_t) s->n, sizeof(char *));
  int m = 0;
  for (int i = 0; i < s->n; i++) if (r[i] == 0) none[m++] = s->labels ? (s->labels->v.s[i] ? s->labels->v.s[i] : "NA") : mi_text("%d", i + 1);
  if (m) mi_input_error(s->arg, NULL, "`%s` has %d sample%s with no observations (all zero), which correspondence analysis cannot place: %s. Remove %s first.",
                        s->arg, m, m > 1 ? "s" : "", mi_name_list(none, m), m > 1 ? "them" : "it");
  divide(r, (size_t) s->n, mi_sum(r, (size_t) s->n, 0));
  return r;
}

MI_NORET static void no_variation (const char *arg) { mi_input_error(arg, NULL, "`%s` has no variation: every sample is the same.", arg); }

static void read_factor (const side_t *s, const double *w, factor_t *f) {

  int     n = s->n, p = s->p;
  size_t  N = (size_t) n;
  double *sw = doubles(N);
  memset(f, 0, sizeof(*f));
  for (int i = 0; i < n; i++) sw[i] = sqrt(w[i]);

  if (s->method == PCOA) {
    // Gower's centring, weighted: G = -1/2 (I - 1 w') D2 (I - w 1').
    double *rw = doubles(N), *g = doubles(N * N), *vec = doubles(N * N), *work = doubles(N);
    f->d = doubles(N);
    la_matmul(s->m, n, n, w, 1, rw);
    for (int i = 0; i < n; i++) work[i] = w[i] * rw[i];
    double tot = mi_sum(work, N, 0);
    for (size_t j = 0; j < N; j++) for (size_t i = 0; i < N; i++) g[i + j * N] = sw[i] * (-0.5 * (s->m[i + j * N] - (rw[i] + rw[j]) + tot)) * sw[j];
    la_eigen(g, n, f->d, vec, doubles(N * N + 2 * N));
    if (!(f->d[0] > 0)) no_variation(s->arg);
    double top = f->d[0];
    while (f->r < n && f->d[f->r] > SQRT_EPS * top) f->r++;
    for (int a = 0; a < f->r; a++) f->d[a] = sqrt(f->d[a]);
    mi_ord_flip(vec, n, f->r);
    f->f    = vec;
    f->p    = f->r;
    f->cols = mi_axis_names("PCo", f->r);
  }
  else {
    double     *a = doubles(N * (size_t) p), *cw = doubles((size_t) p), *work = doubles(N);
    const char **cols = (const char **) mi_alloc((size_t) p, sizeof(char *));
    int         q = 0;
    f->isq = doubles((size_t) p);
    if (s->method == CA) {
      double tot = mi_sum(s->m, N * (size_t) p, 0);
      for (int j = 0; j < p; j++) {
        for (int i = 0; i < n; i++) work[i] = s->m[i + j * N] / tot;
        cw[q] = mi_sum(work, N, 0);
        if (!(cw[q] > 0)) continue;
        for (int i = 0; i < n; i++) a[i + q * N] = (work[i] - w[i] * cw[q]) / (sw[i] * sqrt(cw[q]));
        f->isq[q] = 1 / sqrt(cw[q]);
        cols[q++] = s->cols->v.s[j];
      }
    }
    else for (q = 0; q < p; q++) {
      const double *x = s->m + q * N;
      double       *y = a + q * N;
      int same = 1;
      for (int i = 0; i < n; i++) { same &= x[i] == x[0]; work[i] = w[i] * x[i]; }
      double mean = mi_sum(work, N, 0);
      for (int i = 0; i < n; i++) { y[i] = same ? 0 : x[i] - mean; work[i] = w[i] * (y[i] * y[i]); }
      if (s->method == PCA_SCALED) {
        double sd = same ? 1 : sqrt(mi_sum(work, N, 0));
        for (int i = 0; i < n; i++) y[i] /= sd;
      }
      for (int i = 0; i < n; i++) y[i] = sw[i] * y[i];
      f->isq[q] = 1;
      cols[q]   = s->cols->v.s[q];
    }
    int     m = n < q ? n : q;
    double *u = doubles(N * (size_t) m), *v = doubles((size_t) q * (size_t) m);
    f->d = doubles((size_t) m);
    if (m) la_svd(a, n, q, f->d, u, v);
    if (!m || !(f->d[0] > 0)) no_variation(s->arg);
    while (f->r < m && f->d[f->r] * f->d[f->r] > SQRT_EPS * (f->d[0] * f->d[0])) f->r++;
    f->f    = u;
    f->v    = v;
    f->p    = q;
    f->cols = mi_node_wrap(NULL, MI_T_STRING, cols, (size_t) q);
  }
  for (int j = 0; j < f->r; j++) for (int i = 0; i < n; i++) f->f[i + j * N] = f->f[i + j * N] * f->d[j];
}

// Of k axes R in the factor's basis: the samples' scores, f R / sqrt(w), and
// the loadings, named.
static double *scores_of (const factor_t *f, int n, const double *w, const double *R, int k) {
  double *l = doubles((size_t) n * (size_t) k);
  la_matmul(f->f, n, f->r, R, k, l);
  for (int j = 0; j < k; j++) for (int i = 0; i < n; i++) l[i + (size_t) j * n] /= sqrt(w[i]);
  return l;
}

static mi_node *loadings_of (const factor_t *f, const double *R, int k, const mi_node *axes) {
  double *l = doubles((size_t) f->p * (size_t) k);
  if (f->v) {
    la_matmul(f->v, f->p, f->r, R, k, l);
    for (int j = 0; j < k; j++) for (int i = 0; i < f->p; i++) l[i + (size_t) j * f->p] = f->isq[i] * l[i + (size_t) j * f->p];
  }
  else memcpy(l, R, (size_t) f->p * (size_t) k * sizeof(double));
  return mi_named_matrix(l, f->p, k, f->cols, axes);
}


//======================================================
// coinertia().
//======================================================

// coin_split_table(): a table to be divided by sample: a sparse one, or an
// object's, as a matrix with a row per sample.
static void split_table (mi_frame_t *f, const char *arg) {
  const mi_node *v = mi_frame_value(f, arg);
  if (!v || v->type == MI_T_NULL || mi_node_inherits(v, "dist") || mi_node_inherits(v, "data.frame") ||
      (!mi_node_attr(v, ".margin") && (mi_node_attr(v, "dim") || mi_is_atomic(v)))) return;
  side_t s;
  memset(&s, 0, sizeof(s));
  read_table(v, arg, &s);
  mi_frame_replace(f, arg, mi_named_matrix(s.m, s.n, s.p, s.labels, s.cols));
}

static mi_node *run_coinertia (const mi_node *args) {

  mi_frame_t f;
  mi_frame_begin(&f, "coinertia", args);
  if (mi_split_given(&f)) {
    split_table(&f, "x");
    split_table(&f, "y");
    return mi_split_run(&f);
  }
  mi_only_with_split(&f);
  mi_check_arg(&f, "seed");
  mi_check_arg(&f, "cpus");
  int            k    = mi_ord_axes(&f);
  const mi_node *data = mi_frame_value(&f, "data"), *y;
  if (data->type != MI_T_NULL && !mi_node_inherits(data, "data.frame")) mi_input_error("data", NULL, "`data` must be a data frame.");

  // The two tables, on x's samples.
  side_t           sx, sy;
  mi_data_t        d;
  mi_formula_err_t err = { 0 };
  int             *rows = NULL;
  if (!mi_frame_value(&f, "x")) mi_error("argument \"x\" is missing, with no default");
  read_side(&f, "x", &sx);
  int n = sx.n;
  if (mi_data_read(data, &d, &err)) mi_formula_raise(&err); // # nocov: a data frame
  if (d.node && mi_match_rows(sx.labels ? sx.labels->v.s : NULL, n, d.rows, d.n, "`x`", "`data`", "row", &rows, &err)) mi_formula_raise(&err);
  y = mi_frame_value(&f, "y");
  if (!y) mi_error("argument \"y\" is missing, with no default");
  if (y->type == MI_T_STRING && !mi_node_attr(y, "dim")) named_columns(&f, &d, rows, &sx);
  read_side(&f, "y", &sy);
  if (sx.method == CA && sy.method == CA)
    mi_input_error("y_method", NULL, "Only one of `x_method` and `y_method` can be 'ca': co-inertia needs one set of sample weights, and each CA has its own. "
                   "Analyse the other table by 'pca' (it then takes the CA's weights), or give it as distances (such as chisq_distance()) with 'pcoa'.");

  if (sx.labels && sy.labels) {
    int *at, square = sy.method == PCOA, p = square ? n : sy.p;
    match_samples(sx.labels, sy.labels, "x", "y", 1, &at);
    double *m = doubles((size_t) n * (size_t) p);
    for (int j = 0; j < p; j++) for (int i = 0; i < n; i++) m[i + (size_t) j * n] = sy.m[at[i] + (size_t) (square ? at[j] : j) * n];
    sy.m      = m;
    sy.labels = sx.labels;
  }
  else if (sx.n != sy.n) mi_input_error("y", NULL, "`x` has %d samples, but `y` has %d.", sx.n, sy.n);
  const mi_node *labels = sx.labels ? sx.labels : sy.labels;
  if (n < 2) mi_input_error("x", NULL, "`x` and `y` must have at least 2 samples.");
  mi_perms_t    pm;
  perm_source_t ps;
  memset(&pm, 0, sizeof(pm));
  mi_perms_read(&f, n, &pm);
  mi_perms_source(&f, &pm, n, &ps);

  // The samples' weights: a CA's, or uniform.
  int     weighted = sx.method == CA || sy.method == CA;
  double *w = weighted ? ca_weights(sx.method == CA ? &sx : &sy) : doubles((size_t) n);
  for (int i = 0; i < n && !weighted; i++) w[i] = 1.0 / n;
  factor_t fx, fy;
  read_factor(&sx, w, &fx);
  read_factor(&sy, w, &fy);

  // The co-inertia axes: the SVD of the two factors' cross-product.
  int     q = fx.r < fy.r ? fx.r : fy.r, rank = 0;
  double *c = doubles((size_t) fx.r * (size_t) fy.r), *cov = doubles((size_t) q), *ry = doubles((size_t) fy.r * (size_t) q), *rx = doubles((size_t) fx.r * (size_t) q);
  double *eig = doubles((size_t) q), *prop = doubles((size_t) q);
  la_crossprod(fy.f, n, fy.r, fx.f, fx.r, c);
  la_svd(c, fy.r, fx.r, cov, ry, rx);
  for (int a = 0; a < q; a++) { eig[a] = cov[a] * cov[a]; rank += eig[a] > SQRT_EPS * eig[0]; }
  if (!rank) mi_input_error("y", NULL, "`x` and `y` share no structure: every co-inertia is zero, so there are no axes.");
  if (k > rank) k = rank;
  double total = mi_sum(eig, (size_t) rank, 0);
  for (int a = 0; a < rank; a++) prop[a] = eig[a] / total;

  // Signs: each axis's largest score from x is positive.
  double *lx = scores_of(&fx, n, w, rx, k);
  for (int a = 0; a < k; a++) {
    double s = la_sign(lx + (size_t) a * n, n) < 0 ? -1 : 1;
    for (int i = 0; i < fx.r; i++) rx[i + (size_t) a * fx.r] *= s;
    for (int i = 0; i < fy.r; i++) ry[i + (size_t) a * fy.r] *= s;
    for (int i = 0; i < n; i++)    lx[i + (size_t) a * n]    *= s;
  }
  double        *ly   = scores_of(&fy, n, w, ry, k);
  const mi_node *axes = mi_axis_names("CoIA", k), *every = mi_axis_names("CoIA", rank);
  mi_node       *load[2] = { loadings_of(&fx, rx, k, axes), loadings_of(&fy, ry, k, axes) };

  // Each axis: covariance, standard deviations, correlation, and the inertia
  // kept of each table's own analysis.
  const factor_t *ff[2] = { &fx, &fy };
  double *sd[2], *ratio[2], *cor = doubles((size_t) k), *work = doubles((size_t) (n > q ? n : q) + (size_t) k), fourth[2];
  for (int s = 0; s < 2; s++) {
    const double *l = s ? ly : lx;
    double *kept = doubles((size_t) k), *own = doubles((size_t) k), *mine = doubles((size_t) ff[s]->r);
    sd[s]    = doubles((size_t) k);
    ratio[s] = doubles((size_t) k);
    for (int a = 0; a < k; a++) {
      for (int i = 0; i < n; i++) { double v = l[i + (size_t) a * n]; work[i] = w[i] * (v * v); }
      sd[s][a] = sqrt(mi_sum(work, (size_t) n, 0));
      kept[a]  = sd[s][a] * sd[s][a];
      own[a]   = a < ff[s]->r ? ff[s]->d[a] * ff[s]->d[a] : 0;
    }
    mi_cumsum(kept, (size_t) k, kept);
    mi_cumsum(own,  (size_t) k, own);
    for (int a = 0; a < k; a++) ratio[s][a] = kept[a] / own[a];
    for (int a = 0; a < ff[s]->r; a++) { double v = ff[s]->d[a] * ff[s]->d[a]; mine[a] = v * v; }
    fourth[s] = mi_sum(mine, (size_t) ff[s]->r, 0);
  }
  for (int a = 0; a < k; a++) cor[a] = cov[a] / (sd[0][a] * sd[1][a]);
  mi_node *tab = mi_df_new(k);
  mi_df_add(tab, "axis", mi_result_node(axes));
  const struct { const char *name; const double *x; } COLS[] = {
    { "eigenvalue", eig }, { "proportion", prop }, { "covariance", cov }, { "sd_x", sd[0] }, { "sd_y", sd[1] }, { "correlation", cor },
    { "x_inertia_ratio", ratio[0] }, { "y_inertia_ratio", ratio[1] } };
  for (size_t j = 0; j < sizeof(COLS) / sizeof(COLS[0]); j++) mi_df_add(tab, COLS[j].name, mi_numbers(COLS[j].x, k, NULL));
  mi_df_built(tab);

  // The RV coefficient and its test (coin_rv_num()): by the factors'
  // cross-product, when that is cheaper, else by the n x n matrices.
  double *num = doubles((size_t) pm.n + 1), by = sqrt(fourth[0] * fourth[1]);
  if ((double) fx.r * fy.r <= n / 2.0)
    coinertia_rv(transposed(fx.f, n, fx.r), transposed(fy.f, n, fy.r), fx.r, fy.r, NULL, NULL, n, &ps, pm.n, f.cpus, num);
  else {
    double *ga = doubles((size_t) n * (size_t) n), *gb = doubles((size_t) n * (size_t) n);
    la_tcrossprod(fx.f, n, fx.r, fx.f, n, ga);
    la_tcrossprod(fy.f, n, fy.r, fy.f, n, gb);
    coinertia_rv(NULL, NULL, 0, 0, ga, gb, n, &ps, pm.n, f.cpus, num);
  }
  divide(num, (size_t) pm.n + 1, by);
  const char *both = sx.title && sy.title ? mi_text("%s and %s", sx.title, sy.title) : NULL;
  mi_node    *test = NULL;
  if (pm.n) {
    mi_perm_test_t t = { "rv_test", "RV Test", both, "RV", num[0], pm.n, n, num + 1, pm.given ? "supplied matrix" : "free", NULL };
    test = mi_test_new(&f, &t);
  }

  mi_node *scores[2];
  for (int s = 0; s < 2; s++) {
    scores[s] = mi_ord_new("coinertia", s ? ly : lx, n, k, labels, axes, eig, prop);
    mi_set(scores[s], "loadings", mi_node_copy(mi_result_pool(), load[s]));
    mi_set(scores[s], "rv",       mi_dbl(num[0]));
    mi_set(scores[s], "analysis", mi_string(METHODS[s ? sy.method : sx.method]));
    if (weighted) mi_set(scores[s], "weights", mi_numbers(w, n, labels));
    mi_ord_end(&f, scores[s], s ? sy.title : sx.title, NULL);
  }
  mi_node *out = mi_list(12, "x_scores", scores[0], "y_scores", scores[1], "x_loadings", load[0], "y_loadings", load[1], "axes", tab,
    "eig", mi_numbers(eig, rank, every), "prop", mi_numbers(prop, rank, every), "rv", mi_dbl(num[0]), "test", test,
    "x_method", mi_string(METHODS[sx.method]), "y_method", mi_string(METHODS[sy.method]), "n", mi_int(n));
  static const char *const KIND[] = { "coinertia", NULL }, *const BASE[] = { NULL };
  const char *plots[] = { "scatter", test ? "null" : NULL, NULL };
  mi_stamp_t  s = { KIND, BASE, mi_title_of("Co-inertia Analysis", both), NULL, plots, NULL };
  mi_stamp(&f, out, &s);
  return out;
}


//======================================================
// The functions.
//======================================================
static const mi_arg_t ARGS_PROCRUSTES[] = {
  MI_ARG("ord"), MI_ARG("target"), MI_ARG_NULL("axes"), MI_ARG_LGL("symmetric", 0), MI_ARG_LGL("dilate", 1), MI_ARG_INT("n_axes", 3),
  MI_ARG_NULL("data"), MI_ARG_NULL("split"), MI_ARG_CPUS, MI_ARGS_END };
#define TEST_ARGS MI_ARG_INT("seed", 0), MI_ARG_STR("p_adjust", "holm")
static const mi_arg_t ARGS_PROCRUSTES_TEST[] = {
  MI_ARG("ord"), MI_ARG("target"), MI_ARG_NULL("axes"), MI_ARG_INT("n_axes", 3), MI_ARG_INT("permutations", 999), MI_ARG_NULL("strata"), TEST_ARGS,
  MI_ARG_NULL("data"), MI_ARG_NULL("split"), MI_ARG_CHOICES("split_adjust", "all level"), MI_ARG_CPUS, MI_ARGS_END };
static const mi_arg_t ARGS_COINERTIA[] = {
  MI_ARG("x"), MI_ARG("y"), MI_ARG_NULL("data"), MI_ARG_NULL("x_method"), MI_ARG_NULL("y_method"), MI_ARG_INT("n_axes", 3),
  MI_ARG_INT("permutations", 999), TEST_ARGS, MI_ARG_NULL("split"), MI_ARG_CHOICES("split_adjust", "all level"), MI_ARG_CPUS, MI_ARGS_END };

const mi_fn_t FNS_ORD_PAIRS[] = {
  { "coinertia",       run_coinertia,       ARGS_COINERTIA },
  { "procrustes",      run_procrustes,      ARGS_PROCRUSTES },
  { "procrustes_test", run_procrustes_test, ARGS_PROCRUSTES_TEST },
  { NULL, NULL, NULL }
};
