// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// envfit() by name (plans/core_call.md, "Family B7, as built"). Ported from
// mieco's own R code (MIT, the owner's), R/envfit.r. The r2 of the variables and
// of their permutations are the kernel's.

#include "assoc.h"
#include "call.h"
#include "envfit.h"
#include "linalg.h"
#include "normalize.h"
#include "ord.h"
#include "stats.h"

#define EPS 2.220446049250313e-16   // .Machine$double.eps

// The metadata that is fitted, by sample of `ord` (envfit_env()).
typedef struct {
  int             p;          // 0: none.
  const char    **names;
  const mi_node **x;
  const mi_node  *strata;     // Or NULL.
  mi_node        *left_out;
} env_t;

// The rows of the result, as the parts add them.
typedef struct {
  int            n, room, n_vars, B, k;
  const char   **variable, **level, **row;
  double        *num;         // n x (k + 3), by row: the axes, r2, p_value, z
  const char   **vars;        // Each variable's name,
  const double **perm;        // and its r2 of the permutations.
} rows_t;

static int is_auto_or (const mi_node *x) { return IS_NULL(x) || mi_is_auto(x); }

// Whether `x` is one number that is 1 (identical(as.numeric(x), 1)).
static int is_one (const mi_node *x) {
  if (x->n != 1) return 0;
  if (x->type == MI_T_STRING) return x->v.s[0] && strcmp(x->v.s[0], "1") == 0;
  return x->type == MI_T_LOGICAL || x->type == MI_T_INTEGER ? x->v.i[0] == 1 : x->type == MI_T_DOUBLE && x->v.d[0] == 1;
}

static const mi_node *by_sample (const mi_node *v, const char *arg, const mi_samples_of_t *s) {
  const mi_node   *out;
  mi_formula_err_t err = { 0 };
  if (IS_NULL(v)) return NULL;
  if (mi_per_sample(v, arg, &s->data, s->rows, s->labels, s->n, s->ref, &out, &err)) mi_formula_raise(&err);
  return out;
}

static void read_env (mi_frame_t *f, const mi_axes_t *a, int has_counts, env_t *env) {

  const mi_node   *data = mi_frame_value(f, "data"), *strata = mi_frame_value(f, "strata"), *formula = mi_frame_value(f, "formula"), *dim = mi_node_attr(data, "dim");
  mi_samples_of_t  s = { a->c.n, a->c.rows ? a->c.rows->v.s : NULL, "`ord`", { 0 }, NULL };
  mi_formula_err_t err = { 0 };
  int              n = s.n, one = !dim && !mi_node_inherits(data, "data.frame"), *rows, m = 0;

  if ((one && !mi_is_atomic(data)) || (dim && (dim->n != 2 || !mi_is_atomic(data)))) mi_input_error("data", NULL, "`data` must be a data frame, matrix, vector, or factor.");
  if (one) {   // One variable, which is what to fit.
    const mi_node *names = mi_node_attr(data, "names");
    mi_node       *df = mi_df_new((int) data->n), *x = mi_node_copy(mi_result_pool(), data);
    int           *at, own = names != NULL;
    mi_node_set_attr(mi_result_pool(), x, "names", NULL);
    mi_df_add(df, "group", x);
    if (own) { mi_match_names(names->v.s, (int) names->n, names->v.s, (int) names->n, &at); for (size_t i = 0; i < names->n && own; i++) own = at[i] == (int) i; }
    if (own) mi_df_row_names(df, names->v.s);
    data = df;
  }
  if (mi_data_read(data, &s.data, &err) || mi_match_rows(s.labels, n, s.data.rows, s.data.n, s.ref, "`data`", "row", &rows, &err)) mi_formula_raise(&err);
  s.rows = rows;
  env->strata = by_sample(strata, "strata", &s);

  // A strata column is a blocking factor, not a variable to fit.
  const char    *col = strata->type == MI_T_STRING && strata->n == 1 && strata->v.s[0] && mi_data_column(s.data.node, strata->v.s[0]) ? strata->v.s[0] : NULL;
  size_t         all = s.data.node->n;
  const mi_node **x = (const mi_node **) mi_alloc(all + 1, sizeof(mi_node *));
  const char   **names = (const char **) mi_alloc(all + 1, sizeof(char *));
  int            p = 0;
  for (size_t j = 0; j < all; j++) {
    const char *nm = mi_data_name(s.data.node, (int) j);
    if (col && nm && strcmp(nm, col) == 0) { col = NULL; continue; }
    names[p] = nm;
    x[p++]   = s.data.node->v.list[j];
  }
  if (!p && !has_counts) mi_input_error("data", NULL, "`data` has no variables to fit.");
  // Without a name for each, they are numbered.
  int blank = 0;
  for (int j = 0; j < p; j++) blank |= !names[j] || !*names[j];
  for (int j = 0; blank && j < p; j++) names[j] = mi_text("V%d", j + 1);

  if (!IS_NULL(formula)) {
    const char *text = formula->type == MI_T_FORMULA || (formula->type == MI_T_STRING && formula->n == 1) ? formula->v.s[0] : NULL;
    // columns_formula(): columns by name.
    int columns = formula->type == MI_T_STRING && formula->n > 0;
    for (size_t j = 0; columns && j < formula->n; j++) {
      int found = 0;
      for (int i = 0; formula->v.s[j] && i < p; i++) found |= names[i] && strcmp(names[i], formula->v.s[j]) == 0;
      columns = found && !strchr(formula->v.s[j], '~');
    }
    if (columns) { text = "~"; for (size_t j = 0; j < formula->n; j++) text = mi_text("%s%s`%s`", text, j ? " + " : "", formula->v.s[j]); }
    mi_node *own = mi_df_new(s.data.n);
    for (int j = 0; j < p; j++) mi_df_add(own, names[j], (mi_node *) x[j]);
    if (mi_node_attr(s.data.node, "row.names")) mi_node_set_attr(mi_result_pool(), own, "row.names", mi_node_attr(s.data.node, "row.names"));
    mi_terms_t       t;
    mi_model_frame_t mf;
    dt_formula_terms(text, own, rows, n, "`formula` must be a formula, such as `~ N + P + pH`.", "", &t, &mf);
    x     = (const mi_node **) mi_alloc((size_t) t.n_terms + 1, sizeof(mi_node *));
    names = (const char **) mi_alloc((size_t) t.n_terms + 1, sizeof(char *));
    for (p = 0; p < t.n_terms; p++) dt_variable_of(&t, &mf, p, own, rows, n, &names[p], &x[p]);
  }
  else {
    if (!one && p) {   // Among the samples that `ord` and `strata` leave.
      int *use = mi_int_alloc((size_t) n);
      for (int i = 0; i < n; i++) if (a->keep[i] && !(env->strata && mi_is_missing(env->strata, (size_t) i))) use[m++] = rows[i];
      mi_node *kept = m > 1 ? dt_columns_informing(f, names, x, p, use, m, &env->left_out) : NULL;
      if (kept) {
        int q = 0;
        for (int j = 0; j < p; j++) for (size_t i = 0; i < kept->n; i++) if (strcmp(kept->v.s[i], names[j]) == 0) { names[q] = names[j]; x[q++] = x[j]; break; }
        p = q;
      }
      if (kept && !p && !has_counts) {
        const mi_node *lost = mi_node_attr(env->left_out, "names");
        mi_names_t     why  = { NULL, 0, 0 };
        const char    *text = "";
        for (size_t j = 0; j < env->left_out->n; j++) mi_names_add(&why, env->left_out->v.s[j]);
        for (int j = 0; j < why.n; j++) text = mi_text("%s%s%s", text, j ? " or " : "", why.s[j]);
        const char *shown = "";
        for (size_t j = 0; j < lost->n && j < 5; j++) shown = mi_text("%s%s'%s'", shown, j ? ", " : "", lost->v.s[j]);
        if (lost->n > 5) shown = mi_text("%s, and %d more", shown, (int) lost->n - 5);
        mi_condition_t c = { mi_text("`data` has no variables to fit: %s%s%s. Name one in `formula` to fit it anyway.", shown, lost->n == 1 ? " has " : " have ", text),
                             NULL, "data", NULL, mi_result_node(lost), 0, 0 };
        mi_raise(&c);
      }
    }
    for (int j = 0; j < p; j++) x[j] = mi_node_attr(x[j], "dim") ? x[j] : mi_take(x[j], rows, n);
  }

  mi_names_t bad = { NULL, 0, 0 }, inf = { NULL, 0, 0 };
  for (int j = 0; j < p; j++) {
    int num = mi_is_numeric(x[j]);
    if (mi_node_attr(x[j], "dim") || !(num || mi_node_inherits(x[j], "factor") || x[j]->type == MI_T_STRING || x[j]->type == MI_T_LOGICAL)) { mi_names_add(&bad, names[j]); continue; }
    const double *v = num ? mi_doubles(x[j]) : NULL;
    for (int i = 0; num && i < n; i++) if (!mi_isnan(v[i]) && !mi_isfinite(v[i])) { mi_names_add(&inf, names[j]); break; }
  }
  if (bad.n) mi_input_error(NULL, NULL, "Columns of `data` must be numeric, factor, character, or logical: %s", mi_name_list(bad.s, bad.n));
  if (inf.n) mi_input_error("data", NULL, "Infinite values in `data` column%s: %s", inf.n > 1 ? "s" : "", mi_name_list(inf.s, inf.n));
  env->p = p; env->names = names; env->x = x;
}

// The samples left out, for a missing value in the coordinates, a variable or the
// strata: the error, or the warning.
static void missing (const mi_axes_t *a, const env_t *env, const char *keep, int na_strata, int na_rm, int has_data) {

  int          n = a->c.n, m = 0, ord = 0, *at = mi_int_alloc((size_t) n);
  const char **who = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
  mi_names_t   cols = { NULL, 0, 0 }, from = { NULL, 0, 0 };
  for (int i = 0; i < n; i++) { ord |= !a->keep[i]; if (!keep[i]) { at[m] = i + 1; who[m++] = a->c.rows ? (a->c.rows->v.s[i] ? a->c.rows->v.s[i] : "NA") : mi_text("%d", i + 1); } }
  if (!m) return;
  mi_condition_t c = { NULL, "mieco_na_error", has_data ? "data" : "ord", a->c.rows ? mi_strings(who, m) : mi_ints(at, m), NULL, 0, 0 };
  if (!na_rm) {
    c.text = mi_text("Missing values (NA) in `ord`%s; use na.rm = TRUE to leave out those samples.", has_data ? " or `data`" : "");
    mi_raise(&c);
  }
  for (int j = 0; j < env->p; j++) for (int i = 0; i < n; i++) if (mi_is_missing(env->x[j], (size_t) i)) { mi_names_add(&cols, env->names[j]); break; }
  const char *where = cols.n ? mi_text("`data` column%s %s", cols.n > 1 ? "s" : "", mi_name_list(cols.s, cols.n)) : "";
  for (int j = 0; j < cols.n; j++) mi_names_add(&from, cols.s[j]);
  if (ord)       { where = mi_text("%s%s`ord`",    where, *where ? " and " : ""); mi_names_add(&from, "ord"); }
  if (na_strata) { where = mi_text("%s%s`strata`", where, *where ? " and " : ""); mi_names_add(&from, "strata"); }
  c.columns = mi_strings(from.s, from.n);
  if (m == n) {
    c.arg  = cols.n ? "data" : from.s[0];
    c.text = mi_text("Every sample has a missing value (NA) in %s, so none are left to analyse. Fill in the missing values, or choose another variable.", where);
    mi_raise(&c);
  }
  int r = n - m;
  mi_condition_t w = { mi_text("%d sample%s with a missing value (NA) in %s %s left out: %s. %d sample%s remain%s.", m, m > 1 ? "s" : "", where, m > 1 ? "were" : "was",
                               mi_name_list(who, m), r, r != 1 ? "s" : "", r == 1 ? "s" : ""), "mieco_na_dropped", NULL, c.samples, c.columns, m, r };
  mi_warn(&w);
}

// The coordinates, their basis, and the permutations: envfit_fit()'s `fit`.
typedef struct { int n, k, rk, B, cpus; const double *x, *xc, *Q; const la_qr_t *q; perm_source_t ps; } fit_t;

static double *add_row (rows_t *r, const char *variable, const char *level, const char *row) {
  if (r->n == r->room) {
    int     room = 2 * r->room + 16, w = r->k + 3;
    const char **s = (const char **) mi_alloc(3 * (size_t) room, sizeof(char *));
    double  *num = dt_doubles((size_t) room * (size_t) w);
    for (int i = 0; i < r->n; i++) { s[i] = r->variable[i]; s[room + i] = r->level[i]; s[2 * room + i] = r->row[i]; }
    if (r->n) memcpy(num, r->num, (size_t) r->n * (size_t) w * sizeof(double));
    r->variable = s; r->level = s + room; r->row = s + 2 * room; r->num = num; r->room = room;
  }
  r->variable[r->n] = variable; r->level[r->n] = level; r->row[r->n] = row;
  return r->num + (size_t) r->n++ * (size_t) (r->k + 3);
}

// One set of variables: `em`, a table of m vectors (NULL: none); factors `g`; and
// `order`: of each variable, its vector (from 0), or -1 less its factor.
static void fit_part (const fit_t *f, ecomatrix_t *em, int m, int norm, double pc, const int *map, const mi_factor_t *g, int n_fac,
                      const int *order, const char *const *names, int p, rows_t *out) {

  int      n = f->n, k = f->k, B1 = f->B + 1, zero, *constant = mi_int_alloc((size_t) m), *nlev = mi_int_alloc((size_t) n_fac), *grp = mi_int_alloc((size_t) n * (size_t) n_fac);
  double  *r2v = dt_doubles((size_t) B1 * (size_t) m), *r2f = dt_doubles((size_t) B1 * (size_t) n_fac), *qtv = dt_doubles((size_t) f->rk * (size_t) m);
  // Codes by first appearance, so that sums over levels run in an order that the level order cannot change.
  for (int j = 0; j < n_fac; j++) {
    int *seen = mi_int_alloc((size_t) g[j].n_levels), next = 0;
    nlev[j] = g[j].n_levels;
    for (int l = 0; l < g[j].n_levels; l++) seen[l] = -1;
    for (int i = 0; i < n; i++) { if (seen[g[j].code[i]] < 0) seen[g[j].code[i]] = next++; grp[i + (size_t) j * (size_t) n] = seen[g[j].code[i]]; }
  }
  envfit_stats(f->xc, n, k, em ? f->Q : NULL, em ? f->rk : 0, em, norm, pc, map, n_fac ? grp : NULL, n_fac, nlev, &f->ps, f->B, f->cpus, r2v, r2f, qtv,
               dt_doubles((size_t) m), dt_doubles((size_t) m), constant);
  if (em) la_backsolve(f->q->qr, n, f->rk, qtv, f->rk, m, 1, 0, &zero);

  double *sq = dt_doubles((size_t) k), *part = dt_doubles((size_t) n);
  for (int v = 0; v < p; v++) {
    int           vec = order[v] >= 0, j = vec ? order[v] : -1 - order[v];
    const double *r = (vec ? r2v : r2f) + (size_t) j * (size_t) B1;
    int           none = vec ? constant[j] : nlev[j] < 2;
    const double  last[3] = { none ? 0 : r[0], none || !f->B ? MI_NA_REAL : dt_perm_p(r[0], r + 1, f->B, DT_GREATER, DT_TOL), none ? MI_NA_REAL : dt_perm_z(r[0], r + 1, f->B) };
    out->vars[out->n_vars]   = names[v];
    out->perm[out->n_vars++] = r + 1;
    if (vec) {   // A unit arrow, from the regression coefficients.
      double *to = add_row(out, names[v], NULL, names[v]), len;
      for (int a = 0; a < k; a++) to[a] = 0;
      if (!constant[j]) for (int a = 0; a < f->rk; a++) to[f->q->pivot[a]] = qtv[a + (size_t) j * (size_t) f->rk];
      for (int a = 0; a < k; a++) sq[a] = to[a] * to[a];
      len = sqrt(mi_sum(sq, (size_t) k, 0));
      if (!(len > EPS)) len = EPS;
      for (int a = 0; a < k; a++) to[a] /= len;
      memcpy(to + k, last, sizeof(last));
    }
    else for (int l = 0; l < nlev[j]; l++) {   // The levels' centroids, of the coordinates themselves.
      double *to = add_row(out, names[v], g[j].levels[l], mi_text("%s%s", mi_name_code(names[v]), g[j].levels[l]));
      for (int a = 0; a < k; a++) {
        int c = 0;
        for (int i = 0; i < n; i++) if (g[j].code[i] == l) part[c++] = f->x[i + (size_t) a * (size_t) n];
        mi_col_sums(part, (size_t) c, 1, 1, 0, &to[a]);
      }
      memcpy(to + k, last, sizeof(last));
    }
  }
}

static mi_node *run_envfit (const mi_node *args) {

  mi_frame_t f;
  mi_frame_begin(&f, "envfit", args);
  const mi_node *ord = mi_frame_value(&f, "ord"), *data = mi_frame_value(&f, "data"), *counts = mi_frame_value(&f, "counts"), *rm = mi_frame_value(&f, "na.rm");
  if (!ord) mi_error("argument \"ord\" is missing, with no default");   // (R's own words.)
  const mi_node *kind = mi_node_get(mi_node_attr(ord, ".mieco"), "kind"), *how = mi_frame_value(&f, "split_adjust");
  for (size_t j = 0; kind && j < kind->n; j++) if (strcmp(kind->v.s[j], "split") == 0) return mi_split_run(&f);
  static const char *const HOW[] = { "all", "level", NULL };
  const char *only = mi_given(&f, "p_adjust") ? "p_adjust" : !mi_node_identical(how, mi_words(HOW)) ? "split_adjust" : NULL;
  if (only) mi_input_error(only, NULL, "`%s` is only used with an `ord` made with `split`.", only);
  mi_check_arg(&f, "seed");
  mi_check_arg(&f, "cpus");
  if (rm->type != MI_T_LOGICAL || rm->n != 1 || rm->v.i[0] == MI_NA_INT) mi_input_error("na.rm", NULL, "`na.rm` must be TRUE or FALSE.");
  int na_rm = rm->v.i[0] != 0, has_data = !IS_NULL(data), has_counts = !IS_NULL(counts);
  if (!has_data && !has_counts) mi_input_error(NULL, NULL, "Give `data` (sample metadata), `counts` (a feature table), or both.");
  if (!has_counts && (!mi_node_identical(mi_frame_value(&f, "norm"), mi_string("none")) || !is_one(mi_frame_value(&f, "margin")) || !is_auto_or(mi_frame_value(&f, "pseudocount"))))
    mi_input_error("margin", NULL, "`margin`, `norm`, and `pseudocount` only apply to `counts`.");
  if (!has_data && !IS_NULL(mi_frame_value(&f, "formula"))) mi_input_error("formula", NULL, "`formula` names columns of `data`, which is not given.");

  // The ordination's coordinates, and the metadata aligned with its rows.
  mi_axes_t a;
  env_t     env = { 0, NULL, NULL, NULL, NULL };
  mi_axes_read(&f, ord, &a);
  int   n0 = a.c.n, k = a.k, n = 0, na_strata = 0;
  char *keep = (char *) mi_alloc((size_t) n0 + 1, 1);
  if (has_data) read_env(&f, &a, has_counts, &env);
  else {
    const mi_samples_of_t s = { n0, a.c.rows ? a.c.rows->v.s : NULL, "`ord`", { 0 }, NULL };
    env.strata = by_sample(mi_frame_value(&f, "strata"), "strata", &s);
  }
  for (int i = 0; i < n0; i++) {
    keep[i] = a.keep[i];
    for (int j = 0; j < env.p; j++) if (mi_is_missing(env.x[j], (size_t) i)) keep[i] = 0;
    if (env.strata && na_rm && mi_is_missing(env.strata, (size_t) i)) { keep[i] = 0; na_strata = 1; }
  }
  missing(&a, &env, keep, na_strata, na_rm, has_data);
  int *at = mi_int_alloc((size_t) n0);
  for (int i = 0; i < n0; i++) if (keep[i]) at[n++] = i;
  if (n < 2) mi_input_error(NULL, NULL, "At least 2 samples are needed.");
  double *x = dt_doubles((size_t) n * (size_t) k);
  for (int j = 0; j < k; j++) for (int i = 0; i < n; i++) x[i + (size_t) j * (size_t) n] = a.x[at[i] + (size_t) j * (size_t) n0];
  const int *strata = env.strata ? dt_strata_codes(mi_take(env.strata, at, n)) : NULL;
  dt_perm_t  pm;
  dt_perm_matrix(&f, n, &pm);
  if (pm.perms && strata) mi_input_error(NULL, NULL, "Give `strata` or a `permutations` matrix, not both.");

  // An orthonormal basis of the centred coordinates.
  la_qr_t q;
  fit_t   fit = { n, k, 0, pm.n_perm, f.cpus, x, mi_centred(x, n, k), NULL, &q, { 0 } };
  la_qr_new(&q, fit.xc, n, k, 1e-7);
  fit.rk = q.rank;
  if (!q.rank) mi_input_error(NULL, NULL, "All samples have the same coordinates in `ord`.");
  double *Q = dt_doubles((size_t) n * (size_t) q.rank);
  la_qr_q(&q, q.rank, Q);
  fit.Q = Q;
  perm_source_set(&fit.ps, n, pm.perms, strata, f.seed);

  // Metadata rows, then feature rows, with the same permutations.
  mi_dims_t d;
  rows_t    rows;
  memset(&rows, 0, sizeof(rows));
  rows.k = k; rows.B = pm.n_perm;
  if (has_counts) {   // (Only so many variables: read again below.)
    mi_table_t t;
    mi_table_read(counts, &t);
    n0 = t.form == MI_TABLE_NONE ? 0 : t.n_rows + t.n_cols;
  }
  else n0 = 0;
  rows.vars = (const char **) mi_alloc((size_t) (env.p + n0) + 1, sizeof(char *));
  rows.perm = (const double **) mi_alloc((size_t) (env.p + n0) + 1, sizeof(double *));
  if (env.p) {
    int          m = 0, n_fac = 0, *order = mi_int_alloc((size_t) env.p), *map = mi_int_alloc((size_t) n);
    double      *v = dt_doubles((size_t) n * (size_t) env.p);
    mi_factor_t *g = (mi_factor_t *) mi_alloc((size_t) env.p + 1, sizeof(mi_factor_t));
    const char **names = (const char **) mi_alloc((size_t) env.p + 1, sizeof(char *));
    for (int j = 0; j < env.p; j++) {
      const mi_node *y = mi_take(env.x[j], at, n);
      names[j] = env.names[j];
      if (mi_is_numeric(y)) { memcpy(v + (size_t) m * (size_t) n, mi_doubles(y), (size_t) n * sizeof(double)); order[j] = m++; }
      else                  { mi_factor_read(y, "data", &g[n_fac]); order[j] = -1 - n_fac++; }
    }
    for (int i = 0; i < n; i++) map[i] = i;
    em_values_t values = { v, NULL };
    init_n_ptrs(10);
    fit_part(&fit, m ? ecomatrix_from_dense(values, n * m, n, m, 1) : NULL, m, NORM_NONE, 0, map, g, n_fac, order, names, env.p, &rows);
  }
  if (has_counts) {
    mi_check_arg(&f, "counts");
    mi_check_arg(&f, "margin");
    mi_check_arg(&f, "norm");
    mi_check_arg(&f, "pseudocount");
    mi_dims_read(&f, &d);
    int           *map = mi_sample_map(&a.c, keep, &d), *order = mi_int_alloc((size_t) d.p);
    const mi_node *features = d.features ? d.features : mi_axis_names("V", d.p);
    for (int j = 0; j < d.p; j++) order[j] = j;
    init_n_ptrs(10);
    fit_part(&fit, mi_table_matrix(&f.counts, f.margin), d.p, f.norm, f.pseudocount, map, NULL, 0, order, features->v.s, d.p, &rows);
  }

  int      R = rows.n;
  mi_node *out = mi_df_new(R), *perm = mi_matrix(NULL, rows.B, rows.n_vars, NULL, mi_strings(rows.vars, rows.n_vars));
  mi_df_add(out, "variable", mi_strings(rows.variable, R));
  mi_df_add(out, "level",    mi_strings(rows.level, R));
  for (int j = 0; j < k + 3; j++) {
    static const char *const LAST[] = { "r2", "p_value", "z" };
    mi_node *c = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) R);
    for (int i = 0; i < R; i++) c->v.d[i] = rows.num[j + (size_t) i * (size_t) (k + 3)];
    mi_df_add(out, j < k ? a.names[j] : LAST[j - k], c);
  }
  for (int i = 0; i < R; i++) if (!rows.row[i]) mi_error("missing values in 'row.names' are not allowed");   // (R's own words, of a feature without a name.)
  mi_df_row_names(out, mi_make_unique(rows.row, R));
  for (int j = 0; j < rows.n_vars && rows.B; j++) memcpy(perm->v.d + (size_t) j * (size_t) rows.B, rows.perm[j], (size_t) rows.B * sizeof(double));
  mi_set(out, "r2_perm",  perm);
  mi_set(out, "n_perm",   mi_int(rows.B));
  mi_set(out, "left_out", env.left_out);
  static const char *const KIND[] = { "envfit", NULL }, *const BASE[] = { "data.frame", NULL };
  const char *on = mi_own_title(ord);
  mi_stamp_t  st = { KIND, BASE, on ? mi_text("Fitted variables on %s", on) : "Fitted variables", NULL, NULL, has_counts && f.norm != NORM_NONE ? mi_norm_id(f.norm) : NULL };
  mi_stamp(&f, out, &st);
  return out;
}

static const mi_arg_t ARGS_ENVFIT[] = {
  MI_ARG("ord"), MI_ARG_NULL("data"), MI_ARG_NULL("counts"), MI_ARG_INT("margin", 1), MI_ARG_STR("norm", "none"), MI_ARG_STR("pseudocount", "auto"), MI_ARG_NULL("axes"),
  MI_ARG_NULL("formula"), MI_ARG_LGL("na.rm", 1), MI_ARG_INT("permutations", 999), MI_ARG_NULL("strata"), MI_ARG_INT("seed", 0), MI_ARG_STR("p_adjust", "holm"),
  MI_ARG_CHOICES("split_adjust", "all level"), MI_ARG_CPUS, MI_ARGS_END };

const mi_fn_t FNS_ENVFIT[] = { { "envfit", run_envfit, ARGS_ENVFIT }, { NULL, NULL, NULL } };
