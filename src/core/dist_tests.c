// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What the tests of distances share (dist_tests.h). Ported from mieco's own R
// code (MIT, the owner's): R/mieco_test.r, R/pairwise.r, R/design.r and
// R/ord_utils.r, whose functions are named at each part.

#include "dist_tests.h"
#include "call.h"
#include "stats.h"


//======================================================
// Small things.
//======================================================
double *dt_doubles (size_t n) { return (double *) mi_alloc(n + 1, sizeof(double)); }

mi_node *dt_nums (const double *x, size_t n) {
  mi_node *v = mi_node_new(mi_result_pool(), MI_T_DOUBLE, n);
  if (n) memcpy(v->v.d, x, n * sizeof(double));
  return v;
}

mi_node *dt_named (const double *x, int n, const char *const *names) {
  mi_node *v = dt_nums(x, (size_t) n);
  if (names) mi_set(v, "names", mi_strings(names, n));
  return v;
}

mi_node *dt_matrix (const double *x, int n, int p, const char *const *columns) {
  mi_node *v = dt_nums(x, (size_t) n * (size_t) p), *dn = mi_node_new(mi_result_pool(), MI_T_LIST, 2);
  const int dim[] = { n, p };
  mi_set(v, "dim", mi_ints(dim, 2));
  dn->v.list[0] = mi_node_null(mi_result_pool());
  if (columns) dn->v.list[1] = p ? mi_strings(columns, p) : mi_node_null(mi_result_pool());
  if (columns) mi_set(v, "dimnames", dn);
  return v;
}

mi_node *dt_formula (const char *text) {
  mi_node *x = mi_string(text);
  x->type = MI_T_FORMULA;
  return x;
}

void dt_assign (mi_frame_t *f, const char *name, const mi_node *value) {
  mi_frame_replace(f, name, value);
  for (int a = 0; a < f->n_args; a++) if (strcmp(f->table[a].name, name) == 0) f->given[a] = 1;
}

int dt_pmatch (const mi_node *x, const char *words) {
  const char *s = x && x->type == MI_T_STRING && x->n == 1 ? x->v.s[0] : NULL, *w;
  int hit = -1, hits = 0;
  if (!s || !*s) return -1;
  for (int k = 0; (w = mi_word(words, k)) != NULL; k++) {
    if (strcmp(w, s) == 0) return k;
    if (strncmp(w, s, strlen(s)) == 0) { hit = k; hits++; }
  }
  return hits == 1 ? hit : -1;
}

const char *dt_one_of (const mi_frame_t *f, const char *name, const char *words, const char *end) {
  int         k   = dt_pmatch(mi_frame_value(f, name), words);
  const char *all = "", *w;
  if (k >= 0) return mi_word(words, k);
  for (k = 0; (w = mi_word(words, k)) != NULL; k++) all = mi_text("%s%s'%s'", all, k ? ", " : "", w);
  mi_input_error(name, NULL, "`%s` must be one of %s%s.", name, all, end);
}

int dt_choice (mi_frame_t *f, const char *name, const char *words) {
  const mi_node *x = mi_frame_value(f, name);
  int            k = 0;
  if (x->type != MI_T_NULL) {
    if (x->type != MI_T_STRING || mi_node_inherits(x, "factor")) mi_error("'arg' must be NULL or a character vector");   // (R's own words.)
    size_t same = 0;
    const char *w;
    while (!x->n_attr && same < x->n && (w = mi_word(words, (int) same)) != NULL && x->v.s[same] && strcmp(w, x->v.s[same]) == 0) same++;
    if (x->n < 2 || same < x->n || mi_word(words, (int) x->n)) {
      if (x->n != 1) mi_error("'arg' must be of length 1");
      k = dt_pmatch(x, words);
      if (k < 0) dt_one_of(f, name, words, "");
    }
  }
  dt_assign(f, name, mi_string(mi_word(words, k)));
  return k;
}

void dt_row_names (mi_node *df, const char *const *names) {
  int        *at, n = mi_df_rows(df);
  mi_names_t  twice = { NULL, 0, 0 };
  const char *all   = "";
  mi_match_names(names, n, names, n, &at);
  for (int i = 0; i < n; i++) if (at[i] >= 0 && at[i] < i) mi_names_add(&twice, names[i]);
  for (int k = 0; k < twice.n; k++) all = mi_text("%s%s%s", all, k ? ", " : "", twice.s[k]);
  if (twice.n) mi_error("duplicate row.names: %s", all);   // (data.frame()'s own words.)
  mi_df_row_names(df, names);
}

void dt_warning (const char *text) {
  mi_condition_t c = { text, NULL, NULL, NULL, NULL, 0, 0 };
  mi_warn(&c);
}

mi_node *dt_p_adjust (const double *p, int n, const char *method) {
  mi_node *q = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) n);
  mi_p_adjust(p, n, mi_p_adjust_method(method), 0, q->v.d, dt_doubles(mi_p_adjust_wlen(n)));
  return q;
}

void dt_std (const double *v, size_t n, int ranks, double *x) {
  if (ranks) mi_rank(v, (int) n, MI_TIES_AVERAGE, x, (int *) mi_alloc(2 * n + 1, sizeof(int)));
  else memcpy(x, v, n * sizeof(double));
  double m = mi_mean(x, n, 0), top = 0, ss;
  for (size_t k = 0; k < n; k++) { x[k] -= m; if (fabs(x[k]) > top) top = fabs(x[k]); }
  ss = mi_dot(x, x, n);
  // Very small or large values: scaled first, so that the sum of squares
  // neither underflows nor overflows.
  if (!(mi_isfinite(ss) && ss >= 1e-290) && top > 0) {
    for (size_t k = 0; k < n; k++) x[k] /= top;
    ss = mi_dot(x, x, n);
  }
  ss = sqrt(ss);
  for (size_t k = 0; k < n; k++) x[k] /= ss;
}


//======================================================
// Distances: dist_vector() (R/ord_utils.r), and
// mieco_title() (R/mieco.r).
//======================================================
static const char *title_of (const mi_node *x) {
  const mi_node *info = mi_node_attr(x, ".mieco"), *title = info && info->type == MI_T_LIST ? mi_node_get(info, "title") : NULL;
  if (!title || title->type != MI_T_STRING || title->n != 1 || !title->v.s[0] || !*title->v.s[0]) return NULL;
  const mi_node *own = mi_node_get(info, "auto_title");
  return own && mi_node_identical(title, own) ? NULL : title->v.s[0];
}

const mi_node *dt_as_matrix (const mi_node *x) {
  mi_data_t        d;
  mi_formula_err_t err;
  if (!x || !mi_node_inherits(x, "data.frame") || mi_data_read(x, &d, &err)) return x;
  int  numbers = 0, n = d.n, p = (int) x->n;
  for (int j = 0; j < p; j++) {
    const mi_node *c = x->v.list[j];
    if (mi_is_numeric(c)) numbers = 1;
    if (c->n != (size_t) n || (!mi_is_numeric(c) && !(c->type == MI_T_LOGICAL && !mi_node_attr(c, "class")))) return x;
  }
  if (!numbers) return x;
  const mi_node *m = mi_df_matrix(x);
  return m ? m : x;
}

int dt_is_distances (const mi_node *m) {
  const mi_node *dim = mi_node_attr(m, "dim");
  int n = mi_int_of(dim, 0);
  if (!mi_is_numeric(m) || n != mi_int_of(dim, 1)) return 0;
  const double *x = mi_doubles(m);
  for (int i = 0; i < n; i++) if (!(x[(size_t) i * ((size_t) n + 1)] == 0)) return 0;
  return mi_is_symmetric(x, n);
}

void dt_dist (const mi_node *x, const char *arg, dt_dist_t *d) {
  mi_distances_t v;
  mi_dist_read(dt_as_matrix(x), arg, &v);
  d->dm     = v.dm;
  d->n      = v.n;
  d->N      = (size_t) v.n_dist;
  d->labels = v.n_labels == v.n ? v.labels : NULL;
  d->title  = title_of(x);
}

void dt_dm (const mi_frame_t *f, int min, dt_dist_t *d) {
  const mi_node *x = mi_frame_value(f, "dm");
  if (!x) mi_error("argument \"dm\" is missing, with no default");   // (R's own words.)
  dt_dist(x, "dm", d);
  if (d->n < min) mi_input_error("dm", NULL, "`dm` must have at least %d samples.", min);
}


//======================================================
// Permutations: perm_matrix() (R/design.r).
//======================================================
void dt_perms (const mi_frame_t *f, int n, const char *unit, dt_perm_t *pm) {

  const mi_node *x = mi_frame_value(f, "permutations"), *dim = mi_node_attr(x, "dim");
  pm->perms = NULL;
  if (dim && dim->n == 2) {
    int           B = mi_int_of(dim, 0), ok = mi_is_numeric(x) && mi_int_of(dim, 1) == n;
    const double *v = ok ? mi_doubles(x) : NULL;
    for (size_t k = 0; ok && k < x->n; k++) ok = v[k] >= 1 && v[k] <= n && floor(v[k]) == v[k];
    if (!ok)
      mi_input_error(NULL, NULL, "A `permutations` matrix must have %d columns (one per %s) of whole numbers, with one permutation of 1 to %d per row.", n, unit, n);
    int *p = (int *) mi_alloc((size_t) B * (size_t) n + 1, sizeof(int)), *seen = (int *) mi_alloc((size_t) n + 1, sizeof(int));
    for (int i = 0; i < n; i++) seen[i] = -1;
    for (int b = 0; b < B; b++) for (int i = 0; i < n; i++) {
      int to = (int) v[(size_t) b + (size_t) i * (size_t) B] - 1;
      if (seen[to] == b) mi_input_error(NULL, NULL, "Row %d of `permutations` is not a permutation of 1 to %d.", b + 1, n);
      seen[to] = b;
      p[(size_t) b * (size_t) n + (size_t) i] = to;
    }
    pm->n_perm = B;
    pm->perms  = p;
    return;
  }
  double v;
  if (!mi_one_number(x, &v) || !mi_isfinite(v) || v < 0 || floor(v) != v)
    mi_input_error("permutations", NULL, "`permutations` must be a whole number of at least 0, or a matrix with one permutation per row.");
  if (v > 1e8) mi_input_error("permutations", NULL, "`permutations` must be at most 1e8 (100 million).");
  pm->n_perm = (int) v;
}

void dt_not_both (const dt_perm_t *pm, const int *strata) {
  if (pm->perms && strata) mi_input_error(NULL, NULL, "Give `strata` or a `permutations` matrix, not both.");
}

const char *dt_how (const dt_perm_t *pm, const int *strata) { return pm->perms ? "supplied matrix" : strata ? "within strata" : "free"; }

perm_source_t dt_source (const dt_perm_t *pm, int n, const int *strata, int seed) {
  perm_source_t ps;
  perm_source_set(&ps, n, pm->perms, strata, seed);
  return ps;
}


//======================================================
// Groups and strata: test_groups(), test_group_values()
// and strata_codes() (R/mieco_test.r).
//======================================================
const int *dt_strata_codes (const mi_node *x) {
  if (!x) return NULL;
  for (size_t k = 0; k < x->n; k++) if (mi_is_missing(x, k)) {
    mi_condition_t c = { "`strata` must not contain missing values (NA): give every sample a stratum.", "mieco_na_error", "strata", NULL, NULL, 0, 0 };
    mi_raise(&c);
  }
  mi_factor_t g;
  mi_factor_read(x, "strata", &g);
  return g.code;
}

const int *dt_strata (const mi_frame_t *f, const dt_dist_t *d) { return dt_strata_codes(mi_sample_values(f, "strata", d->labels, d->n, "`dm`")); }

const int *dt_groups (const mi_frame_t *f, const dt_dist_t *d, mi_factor_t *g) {
  mi_variable_t  v;
  mi_test_groups(f, d->labels, d->n, "`dm`", &v);
  const int *strata = dt_strata(f, d);
  mi_factor_read(v.values, "groups", g);
  return strata;
}

mi_node *dt_data (const mi_frame_t *f, const dt_dist_t *d, const mi_variable_t *v, const char **col) {

  mi_data_t        data;
  mi_formula_err_t err;
  int             *rows, at = -1, p;
  mi_data_read(mi_frame_value(f, "data"), &data, &err);
  if (data.node) mi_match_rows(d->labels, d->n, data.rows, data.n, "`dm`", "`data`", "row", &rows, &err);   // (mi_test_groups() has done this.)
  p = data.node ? (int) data.node->n : 0;

  const char **names = (const char **) mi_alloc((size_t) p + 1, sizeof(char *));
  for (int j = 0; j < p; j++) {
    names[j] = mi_data_name(data.node, j);
    if (v->column && at < 0 && names[j] && strcmp(names[j], v->column) == 0) at = j;
  }
  if (at < 0) { names[p] = "group"; names = (const char **) mi_make_unique(names, p + 1); at = p++; }
  *col = v->column ? v->column : names[at];

  mi_node *df = mi_df_new(d->n), *cols = mi_node_new(mi_result_pool(), MI_T_LIST, (size_t) p);
  for (int j = 0; j < p; j++) {
    const mi_node *x = j == at ? v->values : data.node->v.list[j], *lev = mi_node_attr(x, "levels");
    mi_node       *own = j == at ? (mi_node *) x : mi_node_attr(x, "dim") ? mi_take_rows(x, rows, d->n, 1) : mi_take(x, rows, d->n);
    // (A factor's level NA is a group like any other, called "NA".)
    if (j == at && lev && mi_any_missing(lev)) {
      mi_factor_t g;
      mi_factor_read(x, "groups", &g);
      own = mi_factor_node(&g);
    }
    cols->v.list[j] = own;
  }
  df->v.list = cols->v.list;
  df->n      = (size_t) p;
  mi_node_set_attr(mi_result_pool(), df, "names", mi_strings(names, p));
  return df;
}


//======================================================
// p-values and z-scores: perm_p(), perm_z()
// (R/mieco_test.r).
//======================================================
double dt_perm_p (double stat, const double *perm, int n_perm, int alternative, double tol) {
  double lim = alternative == DT_LESS ? stat + tol : alternative == DT_GREATER ? stat - tol : fabs(stat) - tol, hits = 0;
  if (!n_perm || mi_isnan(stat)) return MI_NA_REAL;
  for (int k = 0; k < n_perm; k++) hits += alternative == DT_LESS ? perm[k] <= lim : alternative == DT_GREATER ? perm[k] >= lim : fabs(perm[k]) >= lim;
  return (hits + 1) / ((double) n_perm + 1);
}

double dt_perm_z (double stat, const double *perm, int n_perm) {
  if (n_perm < 2) return MI_NA_REAL;
  double s = mi_sd(perm, (size_t) n_perm, 0), top = 0;
  for (int k = 0; k < n_perm; k++) if (fabs(perm[k]) > top) top = fabs(perm[k]);
  if (mi_isnan(stat) || !mi_isfinite(s) || s <= 1e-12 * top) return MI_NA_REAL;
  double z = (stat - mi_mean(perm, (size_t) n_perm, 0)) / s;
  return mi_isfinite(z) ? z : MI_NA_REAL;
}


//======================================================
// Pairs of groups: pairwise_table(), dist_subset(),
// induced_perms() (R/pairwise.r).
//======================================================
const char **dt_pair_names (const mi_factor_t *g) {
  int K = g->n_levels, k = 0;
  const char **s = (const char **) mi_alloc((size_t) K * (size_t) K / 2 + 1, sizeof(char *));
  for (int a = 0; a < K; a++) for (int b = a + 1; b < K; b++) s[k++] = mi_text("%s-%s", g->levels[a], g->levels[b]);

  // Two may come out alike, of groups with a "-" in their names (pair_names()).
  int *first;
  if (mi_match_names(s, k, s, k, &first)) return s; // # nocov: no name is missing
  for (int b = 0; b < k; b++) if (first[b] != b) {
    const char *who[2];
    for (int side = 0; side < 2; side++) {
      int at = side ? b : first[b], a = 0;
      while (at >= K - 1 - a) { at -= K - 1 - a; a++; }
      who[side] = mi_text("'%s' with '%s'", g->levels[a], g->levels[a + 1 + at]);
    }
    mi_input_error("groups", NULL, "Two pairs of groups have the same name, \"%s\": %s, and %s. Give a group another name.", s[b], who[0], who[1]);
  }
  return s;
}

// The permutations of the samples `at` that those of all the n induce: each
// goes where the cycle through it first meets another of them.
static mi_node *induced (const dt_perm_t *pm, int n, const int *at, int m) {
  mi_node *x   = mi_node_new(NULL, MI_T_INTEGER, (size_t) pm->n_perm * (size_t) m), *dim = mi_node_new(NULL, MI_T_INTEGER, 2);
  int     *pos = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  dim->v.i[0] = pm->n_perm;
  dim->v.i[1] = m;
  for (int i = 0; i < n; i++) pos[i] = -1;
  for (int j = 0; j < m; j++) pos[at[j]] = j;
  for (int b = 0; b < pm->n_perm; b++) {
    const int *p = pm->perms + (size_t) b * (size_t) n;
    for (int j = 0; j < m; j++) {
      int to = p[at[j]];
      while (pos[to] < 0) to = p[to];
      x->v.i[(size_t) b + (size_t) j * (size_t) pm->n_perm] = pos[to] + 1;
    }
  }
  mi_node_set_attr(NULL, x, "dim", dim);
  return x;
}

mi_node *dt_pairwise (const mi_frame_t *f, const dt_dist_t *d, const mi_factor_t *g, const mi_node *strata,
                      const dt_perm_t *pm, const char *p_adjust, const dt_pairs_t *how) {

  int K = g->n_levels, n = d->n, P = K * (K - 1) / 2, k = 0, two = how->second != NULL;
  if (K < 2) return NULL;
  const char **labs = dt_pair_names(g);
  double      *v[4];   // The statistics, z and the p-value.
  int         *n_of = (int *) mi_alloc((size_t) P, sizeof(int)), *n_perm = (int *) mi_alloc((size_t) P, sizeof(int)), *at = (int *) mi_alloc((size_t) n, sizeof(int));
  for (int j = 0; j < 4; j++) v[j] = dt_doubles((size_t) P);
  mi_factor_t all = *g;

  for (int a = 0; a < K; a++) for (int b = a + 1; b < K; b++, k++) {

    void *mark = mi_mark();
    int   m    = 0;
    for (int i = 0; i < n; i++) if (g->code[i] == a || g->code[i] == b) at[m++] = i;

    // Its samples' distances, groups, strata and permutations.
    static const char *const DIST[] = { "dist", NULL };
    mi_node *dm = mi_node_new(NULL, MI_T_DOUBLE, (size_t) m * (size_t) (m - 1) / 2);
    size_t   q  = 0;
    for (int c = 0; c < m; c++) for (int r = c + 1; r < m; r++) dm->v.d[q++] = d->dm[dt_pair(n, at[c], at[r])];
    mi_node_set_attr(NULL, dm, "Size", mi_node_integer(NULL, m));
    if (d->labels) {
      mi_node *lab = mi_node_new(NULL, MI_T_STRING, (size_t) m);
      for (int c = 0; c < m; c++) lab->v.s[c] = d->labels[at[c]];
      mi_node_set_attr(NULL, dm, "Labels", lab);
    }
    mi_node_set_attr(NULL, dm, "class", mi_words(DIST));

    const char *const names[] = { "dm", "groups", "permutations", "seed", "cpus", how->strata_arg, how->more };
    const mi_node    *value[] = {
      dm, mi_take(mi_factor_node(&all), at, m), pm->perms ? induced(pm, n, at, m) : mi_node_integer(NULL, pm->n_perm),
      mi_node_integer(NULL, pair_seed(f->seed, k + 1)), mi_node_integer(NULL, f->cpus), strata ? mi_take(strata, at, m) : mi_node_null(NULL), how->value };
    int      n_args = how->more ? 7 : 6;
    mi_node *args   = mi_node_new(NULL, MI_T_LIST, (size_t) n_args), *res;
    for (int j = 0; j < n_args; j++) mi_node_set(NULL, args, (size_t) j, names[j], (mi_node *) value[j]);

    mi_outcome_t o;
    int          status = mi_call_apart(f->fn, args, &res, &o);
    for (const mi_said_t *w = o.said; w; w = w->next) if (!w->is_message) dt_warning(mi_text("Pair %s: %s", labs[k], w->warning.text));
    n_of[k] = m;
    if (status != MI_OK) {
      dt_warning(mi_text("Pair %s could not be tested: %s", labs[k], o.error.text));
      for (int j = 0; j < 4; j++) v[j][k] = MI_NA_REAL;
      n_perm[k] = pm->n_perm;
      continue;
    }
    v[0][k]   = mi_node_get(res, "statistic")->v.d[0];
    v[1][k]   = two ? mi_node_get(res, how->second)->v.d[0] : 0;
    v[2][k]   = mi_node_get(res, "z")->v.d[0];
    v[3][k]   = mi_node_get(res, "p_value")->v.d[0];
    n_perm[k] = mi_node_get(res, "n_perm")->v.i[0];
    // (What the pair said may be kept, for a level of a `split`, in this memory.)
    if (!o.said) mi_release(mark);
  }

  mi_node *out = mi_df_new(P);
  for (int j = 0; j <= two; j++) mi_df_add(out, mi_word(how->stats, j), dt_nums(v[j], (size_t) P));
  mi_df_add(out, "z",          dt_nums(v[2], (size_t) P));
  mi_df_add(out, "n",          mi_ints(n_of, P));
  mi_df_add(out, "n_perm",     mi_ints(n_perm, P));
  mi_df_add(out, "p_value",    dt_nums(v[3], (size_t) P));
  mi_df_add(out, "p_adjusted", dt_p_adjust(v[3], P, p_adjust));
  int *twice;
  mi_match_names(labs, P, labs, P, &twice);
  for (k = 0; k < P; k++) if (twice[k] != k) mi_error("duplicate 'row.names' are not allowed");   // (R's own words, but for a warning's.)
  mi_df_row_names(out, labs);
  return out;
}


//======================================================
// The result: new_mieco_test() (R/mieco_test.r).
//======================================================
mi_node *dt_result (const mi_frame_t *f, const dt_test_t *t, const mi_node *fields) {

  mi_pool *pool = mi_result_pool();
  mi_node *x    = mi_node_new(pool, MI_T_LIST, fields->n + 6);
  size_t   k    = 0;
  mi_node_set(pool, x, k++, "statistic", dt_named(&t->value, 1, &t->stat));
  mi_node_set(pool, x, k++, "p_value",   mi_dbl(t->p));
  mi_node_set(pool, x, k++, "z",         mi_dbl(t->z));
  mi_node_set(pool, x, k++, "n_perm",    mi_int(t->n_perm));
  mi_node_set(pool, x, k++, "n_samples", mi_int(t->n));
  for (size_t j = 0; j < fields->n; j++) mi_node_set(pool, x, k++, mi_data_name(fields, (int) j), fields->v.list[j]);
  mi_node_set(pool, x, k++, "permutation", t->permutation ? mi_string(t->permutation) : mi_node_null(pool));

  char *stat = (char *) mi_text("%s_perm", t->stat);
  for (char *c = stat; *c; c++) if (*c >= 'A' && *c <= 'Z') *c = (char) (*c - 'A' + 'a');
  mi_node_set_attr(pool, x, mi_pool_string(pool, stat), dt_nums(t->perm, (size_t) t->n_kept));

  // Without permuted values, there is no null distribution to draw.
  const char *kind[] = { t->kind, "test", NULL }, *plots[8] = { NULL }, *w;
  const char *all = t->plots ? t->plots : mi_words_of(MI_PLOTS, t->kind);
  if (!all) all = mi_words_of(MI_PLOTS, "test");
  int any = 0, m = 0;
  for (int j = 0; j < t->n_kept && !any; j++) any = mi_isfinite(t->perm[j]);
  for (int j = 0; (w = mi_word(all, j)) != NULL; j++) if (any || strcmp(w, "null") != 0) plots[m++] = w;
  static const char *const NONE[] = { NULL };
  mi_stamp_t s = { kind, NONE, mi_title_of(t->title, t->from), NULL, plots, NULL };
  mi_stamp(f, x, &s);
  return x;
}


//======================================================
// default_columns(), columns_informing() and
// say_left_out() (R/design.r).
//======================================================
enum { DC_NONE, DC_ONE, DC_NAMES, DC_KEEP };

// What column `x` says of the samples, `use` of them at the rows `rows`.
static int informs (const mi_node *x, const int *rows, const char *use, int n) {
  mi_factor_t g;
  int m = 0, *at = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  for (int i = 0; i < n; i++) if (use[i] && !mi_is_missing(x, (size_t) rows[i])) at[m++] = rows[i];
  mi_groups_read(mi_take(x, at, m), "data", &g);
  if (g.n_levels < 2) return g.n_levels ? DC_ONE : DC_NONE;
  return (mi_node_inherits(x, "factor") || x->type == MI_T_STRING) && g.n_levels > m / 2.0 ? DC_NAMES : DC_KEEP;
}

mi_node *dt_columns_informing (mi_frame_t *f, const char *const *names, const mi_node *const *x, int p, const int *rows, int n, mi_node **left_out) {

  static const char *const WHY[] = { "no values", "one value", "fewer than 2 samples per category" };
  *left_out = NULL;

  // First each column on its own; then among the samples that have every
  // column kept.
  int  *why = (int *) mi_alloc((size_t) p + 1, sizeof(int)), some, again = 1;
  char *use = (char *) mi_alloc((size_t) n + 1, 1);
  memset(use, 1, (size_t) n);
  for (int j = 0; j < p; j++) why[j] = informs(x[j], rows, use, n);
  while (again) {
    some = again = 0;
    for (int i = 0; i < n; i++) {
      use[i] = 1;
      for (int j = 0; j < p; j++) if (why[j] == DC_KEEP && mi_is_missing(x[j], (size_t) rows[i])) use[i] = 0;
      some |= use[i];
    }
    if (!some) break;
    for (int j = 0; j < p; j++) if (why[j] == DC_KEEP) { why[j] = informs(x[j], rows, use, n); again |= why[j] != DC_KEEP; }
  }

  mi_names_t keep = { NULL, 0, 0 }, gone[2] = { { NULL, 0, 0 }, { NULL, 0, 0 } }, lost = { NULL, 0, 0 };
  const char **reason = (const char **) mi_alloc((size_t) p + 1, sizeof(char *));
  int seen = 0;
  for (int j = 0; j < p; j++) {
    if (why[j] == DC_KEEP) { mi_names_add(&keep, names[j]); continue; }
    reason[lost.n] = WHY[why[j]];
    mi_names_add(&lost, names[j]);
    mi_names_add(&gone[why[j] == DC_NAMES], names[j]);
    seen |= 1 << why[j];
  }
  if (!lost.n) return NULL;

  const char *line = "Left out ", *rhs = "~";
  for (int g = 0; g < 2; g++) {
    if (!gone[g].n) continue;
    const char *shown = "";
    for (int j = 0; j < gone[g].n && j < 3; j++) shown = mi_text("%s%s%s", shown, j ? ", " : "", gone[g].s[j]);
    if (gone[g].n > 3) shown = mi_text("%s, and %d more", shown, gone[g].n - 3);
    line = mi_text("%s%s%d column%s with %s: %s", line, g && gone[0].n ? "; and " : "", gone[g].n, gone[g].n == 1 ? "" : "s",
                   g ? WHY[DC_NAMES] : (seen & 3) == 3 ? "one value or none" : WHY[seen & 1 ? DC_NONE : DC_ONE], shown);
  }
  for (int j = 0; j < keep.n; j++) rhs = mi_text("%s%s%s", rhs, j ? " + " : "", mi_name_code(keep.s[j]));

  // (The history has the formula that names them.)
  mi_node *value = mi_strings(keep.s, keep.n), *said = mi_strings(keep.s, keep.n);
  mi_node_set_attr(NULL, said, ".record",  keep.n ? dt_formula(rhs) : mi_node_null(NULL));
  mi_node_set_attr(NULL, said, ".columns", mi_strings(lost.s, lost.n));
  mi_say_chosen(f, "formula", mi_text("%s.", line), said);
  *left_out = mi_strings(reason, lost.n);
  mi_set(*left_out, "names", mi_strings(lost.s, lost.n));
  return value;
}

mi_node *dt_default_columns (mi_frame_t *f, const mi_node *cols, mi_node **left_out) {
  mi_samples_t     s;
  mi_data_t        data;
  mi_formula_err_t err;
  int             *rows, p = (int) cols->n;
  const char      *in = mi_frame_value(f, "dm") ? "dm" : mi_frame_value(f, "counts") ? "counts" : "x";
  double           margin = 0;
  *left_out = NULL;
  if (*in == 'x' && (!mi_one_number(mi_frame_value(f, "margin"), &margin) || (margin != 1 && margin != 2) || !mi_frame_value(f, "x"))) return (mi_node *) cols;
  if (!p || !mi_samples_read(f, mi_frame_value(f, in), in, (int) margin, &s) || mi_data_read(mi_frame_value(f, "data"), &data, &err) ||
      mi_match_rows(s.labels, s.n, data.rows, data.n, "`dm`", "`data`", "row", &rows, &err)) return (mi_node *) cols;
  const mi_node **x = (const mi_node **) mi_alloc((size_t) p + 1, sizeof(mi_node *));
  for (int j = 0; j < p; j++) x[j] = mi_data_column(data.node, cols->v.s[j]);
  mi_node *kept = dt_columns_informing(f, cols->v.s, x, p, rows, s.n, left_out);
  return kept ? kept : (mi_node *) cols;
}


//======================================================
// Results as tables, for `split` (mi_result_table()).
//======================================================

// plain_rows(): a table with its row names as the column `id`, unless it has
// that; `rename`: the columns' names, those of anova tables, as plain ones.
static mi_node *plain_rows (const mi_node *tab, const char *id, int rename) {
  static const char *const PLAIN[][2] = { { "SumOfSqs", "sum_sq" }, { "Sum Sq", "sum_sq" }, { "Mean Sq", "mean_sq" }, { "R2", "r_squared" }, { "Pr(>F)", "p_value" },
                                          { "N.Perm", "n_perm" }, { "Df", "df" }, { "F", "f" } };
  mi_node       *out = mi_df_new(mi_df_rows(tab));
  const mi_node *rn  = mi_node_attr(tab, "row.names");
  if (rn->type == MI_T_STRING && !mi_node_get(tab, id)) {
    const char **s = (const char **) mi_alloc(rn->n + 1, sizeof(char *));
    for (size_t k = 0; k < rn->n; k++) {   // (gsub("`", "", term))
      char *to = (char *) mi_text("%s", rn->v.s[k]);
      s[k] = to;
      for (const char *c = rn->v.s[k]; rename; c++) {
        if (*c != '`') *to++ = *c;
        if (!*c) break;
      }
    }
    mi_df_add(out, id, mi_strings(s, (int) rn->n));
  }
  for (size_t c = 0; c < tab->n; c++) {
    const char *nm = mi_data_name(tab, (int) c);
    for (size_t k = 0; rename && k < sizeof(PLAIN) / sizeof(PLAIN[0]); k++) if (strcmp(nm, PLAIN[k][0]) == 0) { nm = PLAIN[k][1]; break; }
    mi_df_add(out, nm, tab->v.list[c]);
  }
  return out;
}

// distance_decay()'s pairs of samples, as as.data.frame(part = "pairs") has them.
static const mi_node *decay_pairs (const mi_node *fit) {
  const mi_node *p = mi_node_attr(fit, "pairs"), *labels = mi_node_get(p, "labels"), *levels = mi_node_get(p, "levels"), *group = mi_node_get(p, "group");
  int            n = (int) group->n;
  mi_node       *out = mi_df_new(n), *g = mi_node_new(mi_result_pool(), MI_T_STRING, (size_t) n);
  for (int k = 0; k < 2; k++) {
    const char    *nm   = k ? "item2" : "item1";
    const mi_node *at   = mi_node_get(p, nm);
    mi_node       *item = mi_node_new(mi_result_pool(), MI_T_STRING, (size_t) n);
    for (int i = 0; i < n; i++)
      item->v.s[i] = labels->type == MI_T_STRING ? labels->v.s[at->v.i[i] - 1] : mi_pool_string(mi_result_pool(), mi_text("%d", at->v.i[i]));
    mi_df_add(out, nm, item);
  }
  for (int i = 0; i < n && levels->type == MI_T_STRING; i++) g->v.s[i] = levels->v.s[group->v.i[i] - 1];
  mi_df_add(out, "group",    g);
  mi_df_add(out, "distance", mi_node_get(p, "distance"));
  mi_df_add(out, mi_node_attr(fit, "similarity")->v.i[0] ? "similarity" : "dissimilarity", mi_node_get(p, "value"));
  return out;
}

const mi_node *dt_table (const mi_node *fit, const char *part) {
  if (mi_node_inherits(fit, "data.frame")) return strcmp(part, "pairs") == 0 && mi_node_attr(fit, "similarity") ? decay_pairs(fit) : NULL;
  const mi_node *t = mi_node_get(fit, part);
  if (!t || !mi_node_inherits(t, "data.frame")) return NULL;
  return plain_rows(t, strcmp(part, "table") == 0 ? "term" : strcmp(part, "pairwise") == 0 ? "pair" : "metric", strcmp(part, "table") == 0);
}
