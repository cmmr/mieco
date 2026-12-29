// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Correlations of the features of one table or of two, by name
// (plans/core_call.md, "Family B7, as built"): assoc_spearman(),
// assoc_pearson(), cross_assoc() and halla(). Ported from mieco's own R code
// (MIT, the owner's), R/assoc_correlation.r, R/cross_assoc.r and R/halla.r; the
// last follows HAllA 0.8.40 (MIT) and SciPy's hierarchical clustering (BSD-3),
// whose notices are in halla.c. The numbers are the kernels'.

#include "assoc.h"
#include "call.h"
#include "call_tables.h"
#include "halla.h"
#include "normalize.h"
#include "ord.h"
#include "select.h"
#include "stats.h"

static const char *const FRAME[] = { "data.frame", NULL };
static const char METHODS[] = "pearson spearman kendall";   // By CA_*


//======================================================
// cross_x(): a count table, normalized.
//======================================================

// A frame of its own for a table and what is done to it, which records and says
// what "auto" chose as `f`'s.
static const mi_arg_t ARGS_TABLE[] = { MI_ARG("counts"), MI_ARG("margin"), MI_ARG("norm"), MI_ARG("pseudocount"), MI_ARG_CPUS, MI_ARGS_END };
static mi_frame_t table_frame (const mi_frame_t *f, const mi_node *counts, const mi_node *margin, const mi_node *norm) {
  mi_frame_t     g = *f;
  const mi_node *value[] = { counts, margin, norm, mi_frame_value(f, "pseudocount"), mi_frame_value(f, "cpus") };
  g.table  = ARGS_TABLE;
  g.n_args = 5;
  for (int a = 0; a < 5; a++) { g.value[a] = value[a]; g.given[a] = 1; }
  return g;
}
static void table_said (mi_frame_t *f, const mi_frame_t *g) { f->kept = g->kept; f->kept_last = g->kept_last; f->said = g->said; }

// The check of an argument of `g`, whose errors call its `counts` `arg`
// (restate_error()).
typedef struct { mi_frame_t *g; const char *name; } check_t;
static void run_check (void *arg) { check_t *c = (check_t *) arg; mi_check_arg(c->g, c->name); }
static void check_as (mi_frame_t *g, const char *name, const char *arg) {
  check_t      c = { g, name };
  mi_outcome_t o;
  if (strcmp(arg, "counts") == 0) { run_check(&c); return; }
  if (mi_try(run_check, &c, &o) != MI_OK) {
    const char *at = strstr(o.error.text, "`counts`");
    if (at) o.error.text = mi_text("%.*s`%s`%s", (int) (at - o.error.text), o.error.text, arg, at + 8);
    if (o.error.arg && strcmp(o.error.arg, "counts") == 0) o.error.arg = arg;
    mi_outcome_raise(&o);
  }
  mi_outcome_say(&o);
}

void mi_cross_x (mi_frame_t *f, const char *arg, mi_cross_x_t *x) {

  const mi_node *counts = mi_frame_value(f, arg), *own;
  if (!counts) mi_error("argument \"%s\" is missing, with no default", arg);   // (R's own words.)
  if (mi_node_inherits(counts, "data.frame")) {
    mi_names_t bad = { NULL, 0, 0 };
    const mi_node *names = mi_node_attr(counts, "names");
    for (size_t j = 0; j < counts->n; j++)
      if (!mi_is_numeric(counts->v.list[j]) && counts->v.list[j]->type != MI_T_LOGICAL) mi_names_add(&bad, names->v.s[j] ? names->v.s[j] : "NA");
    if (bad.n) mi_input_error(arg, NULL, "`%s` column %s is not numeric.", arg, mi_name_list(bad.s, bad.n));
    if ((own = mi_df_matrix(counts)) != NULL) counts = own;
  }

  mi_frame_t g = table_frame(f, counts, mi_frame_value(f, "margin"), mi_frame_value(f, "norm"));
  check_as(&g, "counts", arg);
  const mi_node *v = g.counts.values;
  if (g.counts.form == MI_TABLE_DENSE && !mi_is_numeric(v) && v->type != MI_T_LOGICAL) mi_input_error(arg, NULL, "`%s` must be numeric.", arg);
  for (size_t k = 0; k < v->n; k++)
    if (v->type == MI_T_DOUBLE ? !mi_isfinite(v->v.d[k]) : v->v.i[k] == MI_NA_INT) mi_input_error(arg, NULL, "`%s` must not contain NA, NaN, or infinite values.", arg);
  mi_check_arg(&g, "margin");
  mi_check_arg(&g, "norm");
  check_as(&g, "pseudocount", arg);
  table_said(f, &g);
  f->norm = g.norm;

  int  logs = g.norm == NORM_CLR || g.norm == NORM_LOG, n = mi_n_samples(&g), p = mi_n_features(&g);
  memset(x, 0, sizeof(*x));
  x->x.n = n; x->x.p = p;
  init_n_ptrs(10);
  ecomatrix_t *em = mi_table_matrix(&g.counts, g.margin);
  if (g.norm) normalize(em, g.norm, f->cpus, g.pseudocount, NULL);
  double *work = dt_doubles((size_t) n);
  if (logs || g.counts.form == MI_TABLE_DENSE) {
    double *d = dt_doubles((size_t) n * (size_t) p);
    ecomatrix_dense(em, 1, logs ? em->clr_vec : NULL, d);
    if (g.norm) for (int j = 0; j < p; j++) mi_snap(d + (size_t) j * (size_t) n, n, 0, work);
    x->x.dense = d;
  }
  else {   // By feature, the samples in their order.
    int    *start = mi_int_alloc((size_t) p + 1), *sample = mi_int_alloc((size_t) em->nnz);
    double *val   = dt_doubles((size_t) em->nnz);
    memset(start, 0, ((size_t) p + 2) * sizeof(int));
    for (int e = 0; e < em->nnz; e++) if (em->val_vec[e] != 0) start[em->otu_vec[e] + 2]++;
    for (int j = 2; j <= p; j++) start[j] += start[j - 1];
    for (int s = 0; s < n; s++) for (int e = em->pos_vec[s]; e < em->pos_vec[s + 1]; e++) if (em->val_vec[e] != 0) {
      int at = start[em->otu_vec[e] + 1]++;
      sample[at] = s;
      val[at]    = em->val_vec[e];
    }
    if (g.norm) for (int j = 0; j < p; j++) mi_snap(val + start[j], start[j + 1] - start[j], 0, work);
    x->x.start = start; x->x.sample = sample; x->x.val = val;
  }
  free_all();

  const mi_node *samples = mi_table_names(&g.counts, g.margin);
  x->names    = mi_table_names(&g.counts, 3 - g.margin);
  x->samples  = samples ? samples->v.s : NULL;
  x->features = (const char **) mi_alloc((size_t) p + 1, sizeof(char *));
  for (int j = 0; j < p; j++) x->features[j] = x->names ? x->names->v.s[j] : mi_text("%d", j + 1);
}

// assoc_cor_dense()
static const double *dense_of (const mi_cross_x_t *x) {
  if (x->x.dense) return x->x.dense;
  size_t  N = (size_t) x->x.n;
  double *d = dt_doubles(N * (size_t) x->x.p);
  memset(d, 0, N * (size_t) x->x.p * sizeof(double));
  for (int j = 0; j < x->x.p; j++) for (int e = x->x.start[j]; e < x->x.start[j + 1]; e++) d[x->x.sample[e] + (size_t) j * N] = x->x.val[e];
  return d;
}


//======================================================
// The second table, and the covariates.
//======================================================

// The names of a table's rows, or NULL when there are none, one is missing or
// is given twice.
static const char *const *row_names (const char *const *s, int n) {
  int *at;
  if (!s) return NULL;
  for (int i = 0; i < n; i++) if (!s[i]) return NULL;
  mi_match_names(s, n, s, n, &at);
  for (int i = 0; i < n; i++) if (at[i] != i) return NULL;
  return s;
}

static void match_rows (const mi_cross_x_t *x, const char *const *names, int n_rows, const char *what, int **rows) {
  mi_formula_err_t err = { 0 };
  if (mi_match_rows(x->samples, x->x.n, names, n_rows, "`x`", what, "row", rows, &err)) mi_formula_raise(&err);
}

// cross_y() and cross_numeric(): n x q, by column, NaN where missing.
typedef struct { int q; const double *y; const char **names; } cross_y_t;
static void read_y (const mi_frame_t *f, const mi_data_t *data, const int *idx, const mi_cross_x_t *x, cross_y_t *out) {

  const mi_node *y = mi_frame_value(f, "y"), *dim, *dn;
  int n = x->x.n, *rows;
  if (!y) mi_error("argument \"y\" is missing, with no default");   // (R's own words.)
  if (y->type == MI_T_STRING && !mi_node_attr(y, "dim")) {
    const mi_node *m = mi_named_columns(y, data, idx, n, NULL);
    out->q     = (int) y->n;
    out->y     = m->v.d;
    out->names = mi_labels(mi_node_attr(m, "dimnames")->v.list[1]);
    return;
  }
  if (IS_NULL(y)) mi_input_error("y", NULL, "`y` is required.");

  // A sparse table, or that of an object, turned to have its samples in rows.
  mi_table_t t;
  mi_node   *own = NULL;
  mi_table_read(y, &t);
  int frame = mi_node_inherits(y, "data.frame"), from = t.margin ? t.margin : 1;
  if (!frame && (dim = mi_node_attr(y, "dim")) == NULL && (t.form == MI_TABLE_CSC || t.form == MI_TABLE_TRIPLETS || mi_node_inherits(y, "dgeMatrix"))) from |= 4;
  if (!frame && (from & 4 || mi_node_attr(y, ".margin"))) {
    from &= 3;
    if (t.form == MI_TABLE_NONE) mi_input_error("y", NULL, "`y` must be a valid numeric matrix, with at least one sample and one feature.");
    int nr = from == 1 ? t.n_rows : t.n_cols, nc = from == 1 ? t.n_cols : t.n_rows;
    own = mi_matrix(NULL, nr, nc, mi_table_names(&t, from), mi_table_names(&t, 3 - from));
    init_n_ptrs(10);
    ecomatrix_dense(mi_table_matrix(&t, from), 1, NULL, own->v.d);
    free_all();
    y = own;
  }

  int                nr, nc = 0;
  const char *const *rn = NULL, *const *cn = NULL;
  dim = mi_node_attr(y, "dim");
  if (frame) {
    mi_data_t        d;
    mi_formula_err_t err = { 0 };
    if (mi_data_read(y, &d, &err)) mi_formula_raise(&err); // # nocov
    nr = d.n; nc = (int) y->n; rn = d.rows; cn = nc && mi_node_attr(y, "names") ? mi_node_attr(y, "names")->v.s : NULL;   // (unname() leaves none.)
  }
  else if (dim && dim->n == 2) {
    nr = mi_int_of(dim, 0); nc = mi_int_of(dim, 1);
    dn = mi_node_attr(y, "dimnames");
    if (dn && dn->v.list[0]->type != MI_T_NULL) rn = mi_labels(dn->v.list[0]);
    if (dn && dn->v.list[1]->type != MI_T_NULL) cn = mi_labels(dn->v.list[1]);
  }
  else if (mi_is_atomic(y) && !dim) {
    static const char *const Y[] = { "y" };
    if (!mi_is_numeric(y) && y->type != MI_T_LOGICAL) mi_input_error("y", NULL, "`y` is not numeric; use da_test() for groups.");
    nr = (int) y->n; nc = 1; cn = Y;
    if (mi_node_attr(y, "names")) rn = mi_labels(mi_node_attr(y, "names"));
  }
  else mi_input_error("y", NULL, "`y` must be a numeric matrix or data frame, a numeric vector, a count table, or the names of columns of `data`.");

  if (!nc) mi_input_error("y", NULL, "`y` has no columns.");
  out->q     = nc;
  out->names = (const char **) mi_alloc((size_t) nc, sizeof(char *));
  double *m  = dt_doubles((size_t) nr * (size_t) nc), *res = dt_doubles((size_t) n * (size_t) nc);
  if (!frame && !mi_is_numeric(y) && y->type != MI_T_LOGICAL) mi_input_error("y", NULL, "`y` is not numeric; use da_test() for groups.");
  for (int j = 0; j < nc; j++) {
    const mi_node *c = frame ? y->v.list[j] : y;
    size_t         k = frame ? 0 : (size_t) j * (size_t) nr;
    out->names[j] = cn ? cn[j] : mi_text("%d", j + 1);
    if (frame && ((!mi_is_numeric(c) && c->type != MI_T_LOGICAL) || mi_node_attr(c, "dim")))
      mi_input_error("y", NULL, "`y` column '%s' is not numeric; use da_test() for groups.", out->names[j]);
    for (int i = 0; i < nr; i++, k++) m[i + (size_t) j * (size_t) nr] = c->type == MI_T_DOUBLE ? c->v.d[k] : c->v.i[k] == MI_NA_INT ? NAN : c->v.i[k];
  }
  for (size_t k = 0; k < (size_t) nr * (size_t) nc; k++) if (isinf(m[k])) mi_input_error("y", NULL, "`y` must not contain infinite values.");
  match_rows(x, row_names(rn, nr), nr, "`y`", &rows);
  for (int j = 0; j < nc; j++) for (int i = 0; i < n; i++) res[i + (size_t) j * (size_t) n] = m[rows[i] + (size_t) j * (size_t) nr];
  out->y = res;
}

// ... normalized by `y_norm`.
static void normalize_y (mi_frame_t *f, int n, cross_y_t *y) {
  const mi_node *norm = mi_frame_value(f, "y_norm");
  if (norm->type == MI_T_STRING && norm->n == 1 && !mi_node_attr(norm, "names") && mi_one_of(norm, "none", 1) == 0) return;
  for (size_t k = 0; k < (size_t) n * (size_t) y->q; k++) if (mi_isnan(y->y[k])) mi_input_error("y", NULL, "`y` must not contain NAs when `y_norm` is not \"none\".");
  mi_frame_t g = table_frame(f, mi_matrix(y->y, n, y->q, NULL, mi_strings(y->names, y->q)), mi_int(1), norm);
  double *v = mi_normalize(&g)->v.d, *work = dt_doubles((size_t) n);
  for (int j = 0; j < y->q; j++) mi_snap(v + (size_t) j * (size_t) n, n, 0, work);
  y->y = v;
  table_said(f, &g);
}

// cross_given(): the covariates' design, without its intercept; its rows with a
// missing value have one in every column. 0 columns: none given.
typedef struct { int k; const double *x; const char **names; } given_t;
static void read_given (const mi_frame_t *f, const mi_data_t *data, const int *idx, const mi_cross_x_t *x, given_t *out) {

  const mi_node   *given = mi_frame_value(f, "given"), *of = data->node;
  const int       *rows  = idx;
  int              n     = x->x.n, *own;
  mi_formula_err_t err   = { 0 };
  mi_given_t       g;
  const char      *text  = NULL;
  memset(out, 0, sizeof(*out));
  if (IS_NULL(given)) return;
  if (given->type == MI_T_FORMULA) {
    if (!of) mi_input_error("given", NULL, "`given` is a formula, but `data` is not given.");
    text = given->v.s[0];
    while (*text == ' ') text++;
    if (*text != '~') mi_input_error("given", NULL, "`given` must be a one-sided formula, such as ~ age + sex.");
  }
  else if (given->type == MI_T_STRING && !mi_node_attr(given, "dim")) {
    if (!of) mi_input_error("given", NULL, "`given` names columns, but `data` is not given.");
    mi_names_t miss = { NULL, 0, 0 };
    for (size_t j = 0; j < given->n; j++) if (!given->v.s[j] || !mi_data_column(of, given->v.s[j])) mi_names_add(&miss, given->v.s[j] ? given->v.s[j] : "NA");
    if (miss.n) mi_input_error("given", NULL, "`given` names %s, not column%s of `data`.", mi_name_list(miss.s, miss.n), miss.n > 1 ? "s" : "");
    mi_node *df = mi_df_new(data->n);
    const char *const *names = mi_make_unique(given->v.s, (int) given->n);
    for (size_t j = 0; j < given->n; j++) mi_df_add(df, names[j], (mi_node *) mi_data_column(of, given->v.s[j]));
    of = df;
  }
  else {
    mi_data_t d;
    if (mi_is_atomic(given) && !mi_node_attr(given, "dim")) {
      mi_node *df = mi_df_new((int) given->n);
      mi_df_add(df, "given", (mi_node *) given);
      if (mi_node_attr(given, "names")) d.rows = mi_labels(mi_node_attr(given, "names")); else d.rows = NULL;
      d.node = df;
      d.n    = (int) given->n;
    }
    else {
      const mi_node *dim = mi_node_attr(given, "dim");
      if (!mi_node_inherits(given, "data.frame") && !(dim && dim->n == 2 && mi_is_atomic(given)))
        mi_input_error("given", NULL, "`given` must be a formula, column names of `data`, or a data frame or matrix with one row per sample.");
      if (mi_data_read(given, &d, &err)) mi_formula_raise(&err);
    }
    match_rows(x, row_names(d.rows, d.n), d.n, "`given`", &own);
    of   = d.node;
    rows = own;
  }
  if (mi_given_design(text, of, NULL, rows, n, NULL, &g, &err)) { mi_formula_say(&err, "`given`", "given"); mi_formula_raise(&err); }
  if (!g.x.p) mi_input_error("given", NULL, "`given` has no covariates.");
  out->k     = g.x.p;
  out->x     = g.x.x;
  out->names = g.x.columns;
}

// na_drop_warning(), and the error when none is left; returns how many are.
static int left_out (const char *miss, int n, const char *const *samples, const char *where, const char *const *columns, const char *arg, const char *verb) {
  int          m = 0;
  mi_node     *who = mi_node_new(NULL, samples ? MI_T_STRING : MI_T_INTEGER, (size_t) n);
  const char **shown = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
  for (int i = 0; i < n; i++) if (miss[i]) {
    if (samples) who->v.s[m] = samples[i]; else who->v.i[m] = i + 1;
    shown[m++] = samples ? samples[i] : mi_text("%d", i + 1);
  }
  int left = n - m;
  who->n = (size_t) m;
  if (!m) return n;
  if (!left) {
    mi_condition_t c = { mi_text("Every sample has a missing value (NA) in %s, so none are left to analyse. Fill in the missing values.", verb), "mieco_na_error", arg, NULL, NULL, 0, 0 };
    mi_raise(&c);
  }
  mi_condition_t c = { mi_text("%d sample%s with a missing value (NA) in %s %s left out: %s. %d sample%s remain%s.", m, m > 1 ? "s" : "", where, m > 1 ? "were" : "was",
    mi_name_list(shown, m), left, left != 1 ? "s" : "", left == 1 ? "s" : ""), "mieco_na_dropped", NULL, who, mi_words(columns), m, left };
  mi_warn(&c);
  return left;
}

// `strata`, by x's sample, or NULL.
static const mi_node *read_strata (const mi_frame_t *f, const mi_data_t *data, const int *idx, const mi_cross_x_t *x, const char *ref) {
  const mi_node   *v = mi_frame_value(f, "strata"), *out;
  mi_formula_err_t err = { 0 };
  if (IS_NULL(v)) return NULL;
  if (mi_per_sample(v, "strata", data, idx, x->samples, x->x.n, ref, &out, &err)) mi_formula_raise(&err);
  return out;
}

static double *some_rows (const double *x, int n, int p, const int *at, int m) {
  double *y = dt_doubles((size_t) m * (size_t) p);
  for (int j = 0; j < p; j++) for (int i = 0; i < m; i++) y[i + (size_t) j * (size_t) m] = x[at[i] + (size_t) j * (size_t) n];
  return y;
}


//======================================================
// assoc_spearman() and assoc_pearson() (assoc_cor_fit())
//======================================================
static mi_node *correlations (const mi_node *args, const char *id, int method) {

  static const char *const STRATA[] = { "strata", NULL };
  mi_frame_t   f;
  mi_cross_x_t x;
  mi_frame_begin(&f, id, args);
  mi_check_arg(&f, "cpus");
  mi_check_arg(&f, "seed");
  mi_check_arg(&f, "clust");
  const mi_node *counts = mi_frame_value(&f, "counts");
  const char    *from   = counts ? mi_own_title(counts) : NULL;
  mi_cross_x(&f, "counts", &x);
  int n = x.x.n, p = x.x.p, m = 0, *used = mi_int_alloc((size_t) n), n_const = 0;
  if (p < 2) mi_input_error("counts", NULL, "`counts` must have at least 2 features to correlate.");

  mi_data_t none;
  memset(&none, 0, sizeof(none));
  const mi_node *sv   = read_strata(&f, &none, NULL, &x, "`counts`");
  char          *miss = (char *) mi_alloc((size_t) n + 1, 1);
  for (int i = 0; i < n; i++) { miss[i] = sv && mi_is_missing(sv, (size_t) i); if (!miss[i]) used[m++] = i; }
  left_out(miss, n, x.samples, "`strata`", STRATA, "strata", "`strata`");
  if (m < 3) mi_input_error("counts", NULL, "`counts` must have at least 3 samples%s to correlate its features.", m < n ? " with a stratum" : "");
  const int *strata = sv ? dt_strata_codes(mi_take(sv, used, m)) : NULL;
  dt_perm_t  pm;
  dt_perm_matrix(&f, m, &pm);

  size_t       P  = (size_t) p * (size_t) (p - 1) / 2;
  double      *r  = dt_doubles(P), *stat = dt_doubles(P), *pv = dt_doubles(P);
  ca_columns_t c;
  cross_correlate(&x.x, some_rows(dense_of(&x), n, p, used, m), m, p, used, NULL, 0, method, 3, pm.n_perm, pm.perms, strata, f.seed, 1, f.cpus, &c, r, stat, pv);
  for (int j = 0; j < p; j++) n_const += c.why[j] == CA_CONSTANT;
  if (n_const) mi_warning("The correlations of %d feature%s are NA: constant over the samples (the standard deviation is zero).", n_const, n_const == 1 ? "" : "s");

  mi_node *out = mi_assoc_new(id, r, p, mi_strings(x.features, p), m);
  mi_set(out, "p_value", dt_nums(pv, P));
  mi_set(out, "n_perm",  pm.n_perm ? mi_int(pm.n_perm) : NULL);
  mi_assoc_end(&f, out, id, from, f.norm == NORM_NONE ? NULL : mi_norm_id(f.norm), NULL);
  return out;
}

static mi_node *run_spearman (const mi_node *args) { return correlations(args, "assoc_spearman", CA_SPEARMAN); }
static mi_node *run_pearson  (const mi_node *args) { return correlations(args, "assoc_pearson",  CA_PEARSON); }

#define ARGS_COR(norm) { \
  MI_ARG("counts"), MI_ARG_INT("margin", 1), MI_ARG_STR("norm", norm), MI_ARG_STR("pseudocount", "auto"), MI_ARG_INT("permutations", 0), MI_ARG_NULL("strata"), \
  MI_ARG_NULL("clust"), MI_ARG_INT("seed", 0), MI_ARG_CPUS, MI_ARGS_END }
static const mi_arg_t ARGS_SPEARMAN[] = ARGS_COR("percent"), ARGS_PEARSON[] = ARGS_COR("clr");


//======================================================
// cross_assoc()
//======================================================

// The table of every pair of x's p features and y's q columns.
typedef struct { const char *const *x, *const *y; int p, q; const double *r, *stat, *pv, *adj; const ca_columns_t *c; double alpha; } pairs_t;
static mi_node *pair_table (const pairs_t *t) {
  int      n = t->p * t->q, sizes = 0;
  mi_node *out = mi_df_new(n), *x = mi_node_new(mi_result_pool(), MI_T_STRING, (size_t) n), *y = mi_node_new(mi_result_pool(), MI_T_STRING, (size_t) n),
          *reject = mi_node_new(mi_result_pool(), MI_T_LOGICAL, (size_t) n), *size = mi_node_new(mi_result_pool(), MI_T_INTEGER, (size_t) n);
  const char **xs = (const char **) mi_alloc((size_t) t->p + 1, sizeof(char *)), **ys = (const char **) mi_alloc((size_t) t->q + 1, sizeof(char *));
  for (int j = 0; j < t->p; j++) xs[j] = mi_pool_string(mi_result_pool(), t->x[j]);
  for (int j = 0; j < t->q; j++) { ys[j] = mi_pool_string(mi_result_pool(), t->y[j]); sizes |= t->c->n[j] != t->c->n[0]; }
  for (int k = 0; k < n; k++) {
    x->v.s[k]      = xs[k / t->q];
    y->v.s[k]      = ys[k % t->q];
    size->v.i[k]   = t->c->n[k % t->q];
    reject->v.i[k] = mi_isnan(t->adj[k]) ? MI_NA_INT : t->adj[k] <= t->alpha;
  }
  mi_df_add(out, "x", x);
  mi_df_add(out, "y", y);
  mi_df_add(out, "association", dt_nums(t->r,    (size_t) n));
  mi_df_add(out, "statistic",   dt_nums(t->stat, (size_t) n));
  mi_df_add(out, "p_value",     dt_nums(t->pv,   (size_t) n));
  mi_df_add(out, "p_adjusted",  dt_nums(t->adj,  (size_t) n));
  mi_df_add(out, "reject", reject);
  if (sizes) mi_df_add(out, "n", size); else mi_df_built(out);
  return out;
}

static double *adjusted (const double *p, size_t n, const char *method) {
  double *q = dt_doubles(n);
  mi_p_adjust(p, (int) n, mi_p_adjust_method(method), 0, q, dt_doubles(mi_p_adjust_wlen((int) n)));
  return q;
}

// The text that the function made of its argument `name`, with the names that this had.
static mi_node *worded (const mi_frame_t *f, const char *name, const char *text) {
  mi_node       *x = mi_string(text);
  const mi_node *names = mi_node_attr(mi_frame_value(f, name), "names");
  mi_set(x, "names", names ? mi_result_node(names) : NULL);
  return x;
}

static void stamp (const mi_frame_t *f, mi_node *out, const char *kind) {
  const char *const KIND[] = { kind, NULL };
  mi_stamp_t s = { KIND, FRAME, NULL, NULL, NULL, f->norm == NORM_NONE ? NULL : mi_norm_id(f->norm) };
  mi_stamp(f, out, &s);
}

// `data`, a data frame or none, and each sample's row of it.
static void read_data (const mi_frame_t *f, mi_data_t *d) {
  const mi_node   *data = mi_frame_value(f, "data");
  mi_formula_err_t err  = { 0 };
  memset(d, 0, sizeof(*d));
  if (IS_NULL(data)) return;
  if (!mi_node_inherits(data, "data.frame")) mi_input_error("data", NULL, "`data` must be a data frame.");
  if (mi_data_read(data, d, &err)) mi_formula_raise(&err); // # nocov
}

static mi_node *run_cross (const mi_node *args) {

  mi_frame_t   f;
  mi_cross_x_t x;
  cross_y_t    y;
  given_t      G;
  mi_data_t    data;
  double       least;
  int         *idx = NULL;
  mi_frame_begin(&f, "cross_assoc", args);
  int method = mi_one_of(mi_frame_value(&f, "method"), METHODS, 1);
  if (method < 0) mi_input_error("method", NULL, "`method` must be 'spearman', 'pearson', or 'kendall'.");
  double alpha = mi_limits(&f, "alpha", 0, 1, MI_LO_X | MI_HI_X);
  mi_check_arg(&f, "seed");
  mi_check_arg(&f, "cpus");
  const char *adjust = mi_pairwise_method(&f, 1, 1);
  int one = mi_one_number(mi_frame_value(&f, "min_samples"), &least);
  if (one && isinf(least) && least > 0) mi_error("missing value where TRUE/FALSE needed");   // (R's own words.)
  if (!one || least < 3 || floor(least) != least) mi_input_error("min_samples", NULL, "`min_samples` must be a whole number of at least 3.");
  read_data(&f, &data);
  if (!IS_NULL(mi_frame_value(&f, "given")) && method == CA_KENDALL)
    mi_input_error("given", NULL, "`given` (partial correlation) is not available for Kendall; use method = 'spearman' or 'pearson'.");

  mi_cross_x(&f, "x", &x);
  int n = x.x.n, p = x.x.p;
  if (data.node) match_rows(&x, data.rows, data.n, "`data`", &idx);
  read_y(&f, &data, idx, &x, &y);
  normalize_y(&f, n, &y);
  read_given(&f, &data, idx, &x, &G);

  // The samples without a missing value in `given` or `strata`.
  const mi_node *sv   = read_strata(&f, &data, idx, &x, "`x`");
  char          *miss = (char *) mi_alloc((size_t) n + 1, 1);
  int            m = 0, in_g = 0, in_s = 0, *used = mi_int_alloc((size_t) n), q = y.q;
  for (int i = 0; i < n; i++) {
    int a = 0, b = sv && mi_is_missing(sv, (size_t) i);
    for (int j = 0; j < G.k; j++) a |= mi_isnan(G.x[i + (size_t) j * (size_t) n]);
    in_g |= a; in_s |= b;
    if (!(miss[i] = (char) (a || b))) used[m++] = i;
  }
  const char *columns[3] = { in_g ? "given" : "strata", in_g && in_s ? "strata" : NULL, NULL };
  left_out(miss, n, x.samples, in_g && in_s ? "`given` and `strata`" : in_g ? "`given`" : "`strata`", columns, columns[0], "`given` or `strata`");
  const int *strata = sv ? dt_strata_codes(mi_take(sv, used, m)) : NULL;
  dt_perm_t  pm;
  dt_perm_matrix(&f, m, &pm);

  size_t       N = (size_t) p * (size_t) q;
  double      *r = dt_doubles(N), *stat = dt_doubles(N), *pv = dt_doubles(N);
  ca_columns_t c;
  cross_correlate(&x.x, some_rows(y.y, n, q, used, m), m, q, used, G.k ? some_rows(G.x, n, G.k, used, m) : NULL, G.k, method, least > INT_MAX ? INT_MAX : (int) least,
                  pm.n_perm, pm.perms, strata, f.seed, 0, f.cpus, &c, r, stat, pv);
  int flat_x = 0, flat_y = 0;
  for (int j = 0; j < q; j++) flat_y += c.why[j] == CA_CONSTANT;
  for (int j = 0; j < p; j++) {
    int ok = 0, any = 0;
    for (int k = 0; k < q; k++) if (!c.why[k]) { ok = 1; any |= !mi_isnan(r[(size_t) j * (size_t) q + (size_t) k]); }
    flat_x += ok && !any;
  }
  if (flat_x || flat_y)
    mi_warning("The correlations of %s%s%s are NA: constant over their samples (the standard deviation is zero).",
               flat_x ? mi_text("%d feature%s of `x`", flat_x, flat_x == 1 ? "" : "s") : "", flat_x && flat_y ? " and " : "",
               flat_y ? mi_text("%d column%s of `y`", flat_y, flat_y == 1 ? "" : "s") : "");

  pairs_t  t   = { x.features, y.names, p, q, r, stat, pv, adjusted(pv, N, adjust), &c, alpha };
  mi_node *out = pair_table(&t);
  mi_set(out, "method",     worded(&f, "method", mi_word(METHODS, method)));
  mi_set(out, "alpha",      mi_result_node(mi_frame_value(&f, "alpha")));
  mi_set(out, "p_adjust",   mi_string(adjust));
  mi_set(out, "n_samples",  mi_int(m));
  mi_set(out, "given",      G.k ? mi_strings(G.names, G.k) : NULL);
  mi_set(out, "n_perm",     pm.n_perm ? mi_int(pm.n_perm) : NULL);
  mi_set(out, "x_features", mi_strings(x.features, p));
  mi_set(out, "y_features", mi_strings(y.names, q));
  stamp(&f, out, "cross_assoc");
  return out;
}

static const mi_arg_t ARGS_CROSS[] = {
  MI_ARG("x"), MI_ARG("y"), MI_ARG_NULL("data"), MI_ARG_STR("method", "spearman"), MI_ARG_INT("margin", 1), MI_ARG_STR("norm", "percent"), MI_ARG_STR("y_norm", "none"),
  MI_ARG_STR("pseudocount", "auto"), MI_ARG_NULL("given"), MI_ARG_INT("permutations", 0), MI_ARG_NULL("strata"), MI_ARG_DBL("alpha", 0.05), MI_ARG_STR("p_adjust", "BH"),
  MI_ARG_INT("min_samples", 3), MI_ARG_INT("seed", 0), MI_ARG_CPUS, MI_ARGS_END };


//======================================================
// halla()
//======================================================

// One of the two tables: its columns with fewer than `max_freq` of the samples
// alike (halla_keep()), the names of those and of the others, and its tree
// (halla_tree()).
typedef struct {
  int          n, k, n_lost, *order;    // `order`: the leaves from left to right, from 0
  const double *m;
  const char  **names, **lost;
  halla_tree_t t;
  mi_node     *hclust;
} side_t;

static void keep_columns (side_t *s, const double *m, const char *const *names, int n, int k, double max_freq) {
  double *v = dt_doubles((size_t) n), *out = dt_doubles((size_t) n * (size_t) k);
  memset(s, 0, sizeof(*s));
  s->n     = n;
  s->names = (const char **) mi_alloc((size_t) k + 1, sizeof(char *));
  s->lost  = (const char **) mi_alloc((size_t) k + 1, sizeof(char *));
  for (int j = 0; j < k; j++) {
    const double *of = m + (size_t) j * (size_t) n;
    int most = 0, run = 0;
    memcpy(v, of, (size_t) n * sizeof(double));
    sort_values(v, n);
    for (int i = 0; i < n; i++) {
      run = i && (v[i] == v[i - 1] || (mi_isnan(v[i]) && mi_isnan(v[i - 1]))) ? run + 1 : 1;
      if (run > most) most = run;
    }
    if (!((double) most / n < max_freq)) { s->lost[s->n_lost++] = names[j]; continue; }
    memcpy(out + (size_t) s->k * (size_t) n, of, (size_t) n * sizeof(double));
    s->names[s->k++] = names[j];
  }
  s->m = out;
}

// halla_dist()
static double *distances (const side_t *s, int method, int cpus) {
  size_t  P  = (size_t) s->k * (size_t) (s->k - 1) / 2;
  double *d  = dt_doubles(P);
  int     na = 0, *all = mi_int_alloc((size_t) s->n);
  for (int i = 0; i < s->n; i++) all[i] = i;
  for (size_t e = 0; e < (size_t) s->n * (size_t) s->k; e++) na |= mi_isnan(s->m[e]);
  if (s->k < 2) return d;
  if (na) halla_pairwise(s->n, s->k, s->m, method, 3, cpus, d);
  else {
    ca_table_t   x = { s->n, s->k, s->m, NULL, NULL, NULL };
    ca_columns_t c;
    cross_correlate(&x, s->m, s->n, s->k, all, NULL, 0, method, 3, 0, NULL, NULL, 0, 1, cpus, &c, d, NULL, NULL);
  }
  for (size_t e = 0; e < P; e++) { d[e] = 1 - (mi_isnan(d[e]) ? 0 : fabs(d[e])); if (d[e] < 0) d[e] = 0; }
  return d;
}

static void grow_tree (side_t *s, const double *Z, const mi_node *linkage, int method) {

  int m = s->k, nn = 2 * m - 1, top = 1, k = 0, *left = mi_int_alloc((size_t) nn), *right = mi_int_alloc((size_t) nn), *lo = mi_int_alloc((size_t) nn),
      *hi = mi_int_alloc((size_t) nn), *stack = mi_int_alloc(2 * (size_t) m);
  s->order = mi_int_alloc((size_t) m);
  for (int j = 0; j < m; j++) left[j] = right[j] = -1;
  for (int j = 0; j < m - 1; j++) { left[m + j] = (int) Z[j]; right[m + j] = (int) Z[j + m - 1]; }
  stack[0] = nn - 1;
  while (top > 0) {
    int nd = stack[--top];
    if (nd < m) { lo[nd] = k; hi[nd] = k + 1; s->order[k++] = nd; }
    else { stack[top++] = right[nd]; stack[top++] = left[nd]; }
  }
  for (int j = m; j < nn; j++) { lo[j] = lo[left[j]]; hi[j] = hi[right[j]]; }
  s->t.left = left; s->t.right = right; s->t.lo = lo; s->t.hi = hi; s->t.root = nn - 1;
  if (m == 1) return;

  static const char *const CLS[] = { "hclust", NULL }, *const NAMES[] = { "Spearman Correlation", "Pearson Correlation" };
  const int dim[] = { m - 1, 2 };
  mi_node *merge = mi_node_new(mi_result_pool(), MI_T_INTEGER, 2 * (size_t) (m - 1)), *order = mi_node_new(mi_result_pool(), MI_T_INTEGER, (size_t) m);
  for (int j = 0; j < 2 * (m - 1); j++) { int v = (int) Z[j]; merge->v.i[j] = v < m ? -(v + 1) : v - m + 1; }
  for (int j = 0; j < m; j++) order->v.i[j] = s->order[j] + 1;
  mi_set(merge, "dim", mi_ints(dim, 2));
  s->hclust = mi_list(7, "merge", merge, "height", dt_nums(Z + 2 * (m - 1), (size_t) (m - 1)), "order", order, "labels", mi_strings(s->names, m), "method", mi_result_node(linkage),
                      "call", NULL, "dist.method", mi_string(mi_text("1 - |%s|", NAMES[method == CA_PEARSON])));
  mi_set(s->hclust, "class", mi_words(CLS));
}

typedef struct { double key; int k; } ranked_t;
static int by_key (const void *a, const void *b) {
  const ranked_t *x = (const ranked_t *) a, *y = (const ranked_t *) b;
  return x->key != y->key ? (x->key < y->key ? -1 : 1) : x->k - y->k;
}

// The names of the leaves lo .. hi - 1 of a tree.
static mi_node *leaves (const side_t *s, int node) {
  int      n = s->t.hi[node] - s->t.lo[node];
  mi_node *x = mi_node_new(mi_result_pool(), MI_T_STRING, (size_t) n);
  for (int i = 0; i < n; i++) x->v.s[i] = mi_pool_string(mi_result_pool(), s->names[s->order[s->t.lo[node] + i]]);
  return x;
}

static mi_node *run_halla (const mi_node *args) {

  static const char LINKAGES[] = "average complete single weighted";
  static const int  CODES[]    = { HL_AVERAGE, HL_COMPLETE, HL_SINGLE, HL_WEIGHTED };
  mi_frame_t   f;
  mi_cross_x_t x;
  cross_y_t    y;
  mi_data_t    data;
  side_t       s[2];
  int         *idx = NULL;
  mi_frame_begin(&f, "halla", args);
  int method = mi_one_of(mi_frame_value(&f, "method"), "pearson spearman", 1);
  if (method < 0) mi_input_error("method", NULL, "`method` must be 'spearman' or 'pearson'.");
  double alpha = mi_limits(&f, "alpha", 0, 1, MI_LO_X | MI_HI_X), fnr = mi_limits(&f, "fnr", 0, 1, MI_HI_X), gini = mi_limits(&f, "gini_tolerance", 0, INFINITY, 0),
         max_freq = mi_limits(&f, "max_freq", 0, 1, MI_LO_X);
  mi_check_arg(&f, "cpus");
  const char *adjust = mi_pairwise_method(&f, 1, 1);
  int best = mi_one_of(mi_frame_value(&f, "rank_by"), "average best", 0), linkage = mi_one_of(mi_frame_value(&f, "linkage"), LINKAGES, 0);
  if (best < 0)    mi_input_error("rank_by", NULL, "`rank_by` must be 'best' or 'average'.");
  if (linkage < 0) mi_input_error("linkage", NULL, "`linkage` must be 'average', 'complete', 'single', or 'weighted'.");
  read_data(&f, &data);

  mi_cross_x(&f, "x", &x);
  int n = x.x.n;
  if (n < 3) mi_input_error("x", NULL, "`x` must have at least 3 samples.");
  if (data.node) match_rows(&x, data.rows, data.n, "`data`", &idx);
  read_y(&f, &data, idx, &x, &y);
  normalize_y(&f, n, &y);
  keep_columns(&s[0], dense_of(&x), x.features, n, x.x.p, max_freq);
  keep_columns(&s[1], y.y,          y.names,    n, y.q,   max_freq);
  for (int k = 0; k < 2; k++) if (!s[k].k)
    mi_input_error(k ? "y" : "x", NULL, "No feature of `%s` is left: %s", k ? "y" : "x", max_freq == 1 ? "each is constant."
                   : mi_text("each has one value in at least %s%% of the samples (`max_freq`).", mi_format(100 * max_freq)));

  // Every pair, with 0 and p = 1 where there is no correlation.
  int          p = s[0].k, q = s[1].k, *all = mi_int_alloc((size_t) n);
  size_t       N = (size_t) p * (size_t) q;
  double      *r = dt_doubles(N), *stat = dt_doubles(N), *pv = dt_doubles(N), *Z[2];
  ca_table_t   xt = { n, p, s[0].m, NULL, NULL, NULL };
  ca_columns_t c;
  for (int i = 0; i < n; i++) all[i] = i;
  cross_correlate(&xt, s[1].m, n, q, all, NULL, 0, method, 3, 0, NULL, NULL, 0, 0, f.cpus, &c, r, stat, pv);
  for (size_t e = 0; e < N; e++) if (mi_isnan(r[e])) { r[e] = stat[e] = 0; pv[e] = 1; }
  double  *adj   = adjusted(pv, N, adjust);
  pairs_t  t     = { s[0].names, s[1].names, p, q, r, stat, pv, adj, &c, alpha };
  mi_node *assoc = pair_table(&t);
  mi_set(assoc, "method",     worded(&f, "method", mi_word(METHODS, method)));
  mi_set(assoc, "alpha",      mi_result_node(mi_frame_value(&f, "alpha")));
  mi_set(assoc, "p_adjust",   mi_string(adjust));
  mi_set(assoc, "n_samples",  mi_int(n));
  mi_set(assoc, "x_features", mi_strings(s[0].names, p));
  mi_set(assoc, "y_features", mi_strings(s[1].names, q));
  stamp(&f, assoc, "cross_assoc");

  // The trees, and the blocks.
  const double *d[2] = { distances(&s[0], method, f.cpus), distances(&s[1], method, f.cpus) };
  const int     size[2] = { p, q };
  for (int k = 0; k < 2; k++) Z[k] = dt_doubles(4 * (size_t) size[k]);
  halla_linkage(CODES[linkage], 2, size, d, Z, f.cpus);
  for (int k = 0; k < 2; k++) grow_tree(&s[k], Z[k], mi_frame_value(&f, "linkage"), method);
  int *R = mi_int_alloc(N), *found;
#define AT(i, j) ((size_t) s[0].order[i] * (size_t) q + (size_t) s[1].order[j])
  for (int j = 0; j < q; j++) for (int i = 0; i < p; i++) R[i + (size_t) j * (size_t) p] = adj[AT(i, j)] <= alpha;
  int       nb = halla_blocks(p, q, R, &s[0].t, &s[1].t, fnr, gini, &found);
  ranked_t *rank = (ranked_t *) mi_alloc((size_t) nb + 1, sizeof(ranked_t));
  double   *part[2] = { dt_doubles((size_t) nb), dt_doubles((size_t) nb) }, *v[3];
  for (int k = 0; k < 3; k++) v[k] = dt_doubles(N);
  for (int b = 0; b < nb; b++) {
    int    a = found[2 * b], o = found[2 * b + 1];
    size_t m = 0;
    double least = INFINITY;
    for (int j = s[1].t.lo[o]; j < s[1].t.hi[o]; j++) for (int i = s[0].t.lo[a]; i < s[0].t.hi[a]; i++, m++) {
      size_t e = AT(i, j);
      v[0][m] = adj[e]; v[1][m] = adj[e] <= alpha; v[2][m] = r[e];
      if (adj[e] < least) least = adj[e];
    }
    rank[b].key = best ? least : mi_mean(v[0], m, 0);
    rank[b].k   = b;
    part[0][b]  = mi_mean(v[1], m, 0);
    part[1][b]  = mi_mean(v[2], m, 0);
  }
#undef AT
  qsort(rank, (size_t) nb, sizeof(ranked_t), by_key);

  mi_pool *pool = mi_result_pool();
  mi_node *out = mi_df_new(nb), *id = mi_node_new(pool, MI_T_INTEGER, (size_t) nb), *who[2], *count[2], *key = mi_node_new(pool, MI_T_DOUBLE, (size_t) nb), *mean[2];
  for (int k = 0; k < 2; k++) { who[k] = mi_node_new(pool, MI_T_LIST, (size_t) nb); count[k] = mi_node_new(pool, MI_T_INTEGER, (size_t) nb); mean[k] = mi_node_new(pool, MI_T_DOUBLE, (size_t) nb); }
  for (int b = 0; b < nb; b++) {
    int at = rank[b].k;
    id->v.i[b]  = b + 1;
    key->v.d[b] = rank[b].key;
    for (int k = 0; k < 2; k++) {
      who[k]->v.list[b] = leaves(&s[k], found[2 * at + k]);
      count[k]->v.i[b]  = (int) who[k]->v.list[b]->n;
      mean[k]->v.d[b]   = part[k][at];
    }
  }
  mi_df_add(out, "block",      id);
  mi_df_add(out, "x_features", who[0]);
  mi_df_add(out, "y_features", who[1]);
  mi_df_add(out, "n_x",        count[0]);
  mi_df_add(out, "n_y",        count[1]);
  mi_df_add(out, best ? "best_q" : "mean_q",  key);
  mi_df_add(out, "fraction_significant", mean[0]);
  mi_df_add(out, "mean_association",     mean[1]);
  mi_set(out, "associations", assoc);
  mi_set(out, "x_tree",       s[0].hclust);
  mi_set(out, "y_tree",       s[1].hclust);
  mi_set(out, "method",       worded(&f, "method", mi_word(METHODS, method)));
  mi_set(out, "alpha",        mi_result_node(mi_frame_value(&f, "alpha")));
  mi_set(out, "p_adjust",     mi_string(adjust));
  mi_set(out, "fnr",          mi_result_node(mi_frame_value(&f, "fnr")));
  mi_set(out, "rank_by",      mi_result_node(mi_frame_value(&f, "rank_by")));
  mi_set(out, "linkage",      mi_result_node(mi_frame_value(&f, "linkage")));
  mi_set(out, "n_samples",    mi_int(n));
  mi_set(out, "x_features",   mi_strings(s[0].names, p));
  mi_set(out, "y_features",   mi_strings(s[1].names, q));
  mi_set(out, "x_dropped",    mi_strings(s[0].lost, s[0].n_lost));
  mi_set(out, "y_dropped",    mi_strings(s[1].lost, s[1].n_lost));
  stamp(&f, out, "halla");
  return out;
}

static const mi_arg_t ARGS_HALLA[] = {
  MI_ARG("x"), MI_ARG("y"), MI_ARG_NULL("data"), MI_ARG_STR("method", "spearman"), MI_ARG_INT("margin", 1), MI_ARG_STR("norm", "percent"), MI_ARG_STR("y_norm", "none"),
  MI_ARG_STR("pseudocount", "auto"), MI_ARG_DBL("alpha", 0.05), MI_ARG_STR("p_adjust", "BH"), MI_ARG_DBL("fnr", 0.2), MI_ARG_STR("rank_by", "best"),
  MI_ARG_DBL("gini_tolerance", 0.02), MI_ARG_STR("linkage", "average"), MI_ARG_DBL("max_freq", 1), MI_ARG_CPUS, MI_ARGS_END };

const mi_fn_t FNS_CROSS[] = {
  { "assoc_spearman", run_spearman, ARGS_SPEARMAN },
  { "assoc_pearson",  run_pearson,  ARGS_PEARSON },
  { "cross_assoc",    run_cross,    ARGS_CROSS },
  { "halla",          run_halla,    ARGS_HALLA },
  { NULL, NULL, NULL }
};
