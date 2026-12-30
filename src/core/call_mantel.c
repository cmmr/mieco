// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The tests that correlate distances, by name (plans/core_call.md): mantel(),
// mantel_partial(), mantel_correlogram(), mantel_regression(), bioenv() and
// distance_decay(). Ported from mieco's own R code (MIT, the owner's):
// R/mantel.r, R/mantel_correlogram.r, R/mantel_regression.r, R/bioenv.r (which
// follows scikit-bio's bioenv(); its notice is in bioenv.c, the search) and
// R/distance_decay.r. The statistics are the kernels'.

#include "dist_tests.h"
#include "call.h"
#include "linalg.h"
#include "stats.h"
#include "mantel.h"
#include "bioenv.h"
#include "distance_decay.h"
#include "two_sample.h"

static const char *const FRAME[] = { "data.frame", NULL }, *const DM[] = { "dm", NULL };
enum { PEARSON = DT_PEARSON, SPEARMAN = DT_SPEARMAN, KENDALL = DT_KENDALL };
static const char METHODS[] = "pearson spearman kendall";

#define ARGS_SPLIT MI_ARG_NULL("split"), MI_ARG_CHOICES("split_adjust", "all level"), MI_ARG_CPUS, MI_ARGS_END
#define IS_NULL(x) (!(x) || (x)->type == MI_T_NULL)


//======================================================
// Distances in any form (mantel_dist(), mantel_coords(),
// mantel_align(), R/mantel.r), of the argument `arg`,
// which their errors name.
//======================================================
static int all_finite (const double *x, size_t n) {
  for (size_t k = 0; k < n; k++) if (!mi_isfinite(x[k])) return 0;
  return 1;
}

static int constant (const double *x, size_t n) {
  for (size_t k = 1; k < n; k++) if (x[k] != x[0]) return 0;
  return 1;
}

// A vector that is no `dist`.
static int is_values (const mi_node *v) { return mi_is_atomic(v) && !mi_node_attr(v, "dim") && !mi_node_inherits(v, "dist"); }
static int one_string (const mi_node *v) { return !IS_NULL(v) && v->type == MI_T_STRING && v->n == 1; }

// |v_i - v_j| of n values, in the order of a dist: the same values as
// Euclidean distances', without their square and root (which overflow or
// underflow for very large or small values).
static double *differences (const double *v, int n) {
  double *d = dt_doubles((size_t) n * (size_t) (n > 0 ? n - 1 : 0) / 2);
  size_t  k = 0;
  for (int j = 0; j < n; j++) for (int i = j + 1; i < n; i++) d[k++] = fabs(v[i] - v[j]);
  return d;
}

typedef struct { const mi_node *x; const char *arg; dt_dist_t *d; } reading_t;
static void read_dist (void *arg) {
  reading_t *r = (reading_t *) arg;
  if (!r->x) mi_input_error(NULL, NULL, "argument \"%s\" is missing, with no default", r->arg);   // (R's own words.)
  dt_dist(r->x, r->arg, r->d);
}

static dt_dist_t packed (const mi_node *x, const char *arg, int is_dm) {
  dt_dist_t d;
  memset(&d, 0, sizeof(d));
  if (!is_dm && mi_is_numeric(x) && is_values(x)) {
    const double  *v     = mi_doubles(x);
    const mi_node *names = mi_node_attr(x, "names");
    if (!all_finite(v, x->n)) mi_input_error(arg, NULL, "`%s` must not contain NA, NaN, or infinite values.", arg);
    d.n      = (int) x->n;
    d.N      = x->n ? x->n * (x->n - 1) / 2 : 0;
    d.dm     = differences(v, d.n);
    d.labels = names ? mi_labels(names) : NULL;
    if (!all_finite(d.dm, d.N)) mi_input_error(NULL, NULL, "The differences between values of `%s` are too large.", arg);
    return d;
  }
  // (Its errors name no argument but in their words, which are those of a
  // vector too.)
  reading_t    r = { x, arg, &d };
  mi_outcome_t o;
  if (mi_try(read_dist, &r, &o) != MI_OK) {
    const char *msg = o.error.text, *form = "a symmetric numeric matrix.", *at = is_dm ? NULL : strstr(msg, form);
    if (at) msg = mi_text("%.*s, or a numeric vector with one value per sample.", (int) (at - msg + (long) strlen(form) - 1), msg);
    mi_input_error(NULL, NULL, "%s", msg);
  }
  return d;
}

// Euclidean distances between the rows of a table of numbers.
static dt_dist_t coordinates (const mi_node *x, const char *arg) {
  int numeric = mi_is_numeric(x);
  if (mi_node_inherits(x, "data.frame")) {
    numeric = 1;
    for (size_t j = 0; j < x->n; j++) numeric &= mi_is_numeric(x->v.list[j]);
  }
  const mi_node *m = numeric ? dt_as_matrix(x) : NULL, *dim = mi_node_attr(m, "dim"), *dn = mi_node_attr(m, "dimnames");
  if (!dim) mi_input_error(arg, NULL, "`%s` coordinates must be numeric.", arg);
  const double *v = mi_doubles(m);
  if (!all_finite(v, m->n)) mi_input_error(arg, NULL, "`%s` coordinates must not contain NA, NaN, or infinite values.", arg);
  dt_dist_t d;
  memset(&d, 0, sizeof(d));
  d.n = mi_int_of(dim, 0);
  d.N = (size_t) d.n * (size_t) (d.n > 0 ? d.n - 1 : 0) / 2;
  double *own = dt_doubles(d.N);
  coord_dist(d.n, mi_int_of(dim, 1), v, own);
  d.dm = own;
  if (dn && dn->v.list[0]->type != MI_T_NULL) d.labels = mi_labels(dn->v.list[0]);
  return d;
}

// Names with a text of its own for a missing one.
static const char *const *plain_names (const char *const *s, int n) {
  const char **out = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
  for (int k = 0; k < n; k++) out[k] = s[k] ? s[k] : "\001NA";
  return out;
}

static int any_twice (const char *const *s, int n) {
  int *at;
  mi_match_names(s, n, s, n, &at);
  for (int k = 0; k < n; k++) if (at[k] != k) return 1;
  return 0;
}

// The distances in the order of dm's samples, matched by name when both have
// names.
static const double *aligned (const dt_dist_t *v, const char *arg, const dt_dist_t *dm) {
  int n = dm->n, *at, same = 1;
  if (v->n != n) mi_input_error(arg, NULL, "`%s` has %d samples, but `dm` has %d.", arg, v->n, n);
  if (!dm->labels || !v->labels) return v->dm;
  const char *const *a = plain_names(dm->labels, n), *const *b = plain_names(v->labels, n);
  for (int k = 0; k < n && same; k++) same = strcmp(a[k], b[k]) == 0;
  if (same) return v->dm;
  if (any_twice(a, n)) mi_input_error("dm", NULL, "`dm` has duplicate sample names.");
  if (any_twice(b, n)) mi_input_error(arg,  NULL, "`%s` has duplicate sample names.", arg);
  if (mi_match_names(a, n, b, n, &at)) mi_input_error(arg, NULL, "`%s` has no samples named %s.", arg, mi_unmatched(dm->labels, n, at));
  double *d = dt_doubles(dm->N);
  size_t  k = 0;
  for (int j = 0; j < n; j++) for (int i = j + 1; i < n; i++) d[k++] = v->dm[dt_pair(n, at[i], at[j])];
  return d;
}


//======================================================
// mantel_inputs() (R/mantel.r)
//======================================================
typedef struct {
  dt_dist_t     dm;
  const double *y, *given;    // In the order of dm's samples; `given`: or NULL.
  const int    *strata;       // Or NULL.
  const char   *from;         // The title that the result is "of", or NULL.
} inputs_t;

// The metadata with each sample's row, after model_design()'s checks of it and
// of `strata`, whose codes *strata gets. *data: no table is none given.
static void metadata (const mi_node *x, const mi_node *strata, const dt_dist_t *dm, const char *formula, mi_data_t *data, int **rows, const int **codes) {

  const mi_node   *dim = mi_node_attr(x, "dim"), *v = NULL;
  mi_formula_err_t err;
  if (!mi_node_inherits(x, "data.frame") && !(dim && dim->n == 2)) mi_input_error("data", NULL, "`data` must be a data.frame.");
  if (mi_data_read(x, data, &err)) mi_formula_raise(&err);
  if (!IS_NULL(strata)) {
    v = one_string(strata) && strata->v.s[0] ? mi_data_column(data->node, strata->v.s[0]) : NULL;
    if (!v && (strata->n != (size_t) data->n || mi_node_attr(strata, "dim")))
      mi_input_error("strata", NULL, "`strata` must be the name of a column of `data`, or have one value per row of `data` (%d).", data->n);
    if (!v) v = strata;
  }
  if (mi_match_rows(dm->labels, dm->n, data->rows, data->n, "`dm`", "`data`", "row", rows, &err)) mi_formula_raise(&err);
  int *own = NULL;
  if (v && mi_level_codes(mi_take(v, *rows, dm->n), "x", &own, &err)) mi_formula_raise(&err);
  *codes = own;
  mi_model_design_t des;
  if (mi_model_design(formula, data->node, NULL, *rows, dm->n, 1, &des, &err)) mi_formula_raise(&err);
}

static const mi_node *per_sample (const mi_node *v, const char *arg, const mi_data_t *data, const int *rows, const dt_dist_t *dm) {
  const mi_node   *out;
  mi_formula_err_t err;
  if (mi_per_sample(v, arg, data, rows, dm->labels, dm->n, "`dm`", &out, &err)) mi_formula_raise(&err);
  return out;
}

// The same values without their names.
static const mi_node *unnamed (const mi_node *x) {
  mi_node *out = mi_node_new(NULL, MI_T_NULL, 0);
  *out = *x;
  out->n_attr = 0;
  for (int a = 0; a < x->n_attr; a++) if (strcmp(x->attr_name[a], "names") != 0) mi_node_set_attr(NULL, out, x->attr_name[a], x->attr[a]);
  return out;
}

// `coords`: `y` may be several columns of `data`, or a table: positions.
// `name`: what the caller calls `y`.
static void read_inputs (const mi_frame_t *from, const mi_node *y, const char *name, const mi_node *given, int coords, inputs_t *in) {

  // (The arguments as R's helper has them, in a frame of its own.)
  static const mi_arg_t    ARGS[] = { MI_ARG("dm"), MI_ARG("data"), MI_ARG("strata"), MI_ARG("y"), MI_ARG("given"), MI_ARGS_END };
  static const char *const VARS[] = { "y", "given", "strata", NULL };
  mi_frame_t f = *from;
  f.table    = ARGS;
  f.n_args   = 5;
  f.value[0] = mi_frame_value(from, "dm");
  f.value[1] = mi_frame_value(from, "data");
  f.value[2] = mi_frame_value(from, "strata");
  f.value[3] = y;
  f.value[4] = given;
  mi_na_rule(&f, DM, VARS, 0);
  const mi_node *data = f.value[1], *strata = f.value[2], *v[] = { f.value[3], f.value[4] };
  const char    *args[] = { name, "given" };

  memset(in, 0, sizeof(*in));
  in->dm = packed(f.value[0], "dm", 1);
  int n  = in->dm.n;
  if (n < 3) mi_input_error("dm", NULL, "`dm` must have at least 3 samples.");
  if (IS_NULL(v[0])) mi_input_error(name, NULL, "`%s` is required: distances, one value per sample, or a column name of `data`.", name);

  // With `data`, `y`, `given` and `strata` may name its columns; its rows are
  // matched to dm's samples.
  dt_dist_t at;
  int       done = 0;
  if (IS_NULL(data)) {
    for (int k = 0; k < 2; k++) if (one_string(v[k])) mi_input_error(args[k], NULL, "`%s` names a column, but `data` is not given.", args[k]);
    if (!IS_NULL(strata)) in->strata = dt_strata_codes(per_sample(strata, "strata", NULL, NULL, &in->dm));
  }
  else {
    mi_data_t d;
    int      *rows;
    metadata(data, strata, &in->dm, "~ 1", &d, &rows, &in->strata);

    // Several column names: coordinates.
    if (coords && v[0]->type == MI_T_STRING && v[0]->n > 1) {
      int        p = (int) v[0]->n;
      mi_names_t lost = { NULL, 0, 0 };
      mi_node   *tab  = mi_df_new(n), *cols = mi_node_new(mi_result_pool(), MI_T_LIST, (size_t) p);
      for (int j = 0; j < p; j++) {
        const mi_node *c = v[0]->v.s[j] ? mi_data_column(d.node, v[0]->v.s[j]) : NULL;
        if (!c) mi_names_add(&lost, v[0]->v.s[j] ? v[0]->v.s[j] : "NA"); else cols->v.list[j] = mi_take(c, rows, n);
      }
      if (lost.n) mi_input_error(name, NULL, "`%s` names columns that are not in `data`: %s", name, mi_name_list(lost.s, lost.n));
      tab->v.list = cols->v.list;
      tab->n      = (size_t) p;
      mi_node_set_attr(mi_result_pool(), tab, "names", mi_strings(v[0]->v.s, p));
      at   = coordinates(tab, name);
      done = 1;
    }

    // A vector has one value per row of `data` (as `groups` and `strata`); a
    // name is that of a column of numbers.
    for (int k = done; k < 2; k++)
      if (!IS_NULL(v[k]) && is_values(v[k]) && !one_string(v[k])) v[k] = unnamed(per_sample(v[k], args[k], &d, rows, &in->dm));
    for (int k = done; k < 2; k++) {
      if (!one_string(v[k])) continue;
      const char    *col = v[k]->v.s[0] ? v[k]->v.s[0] : "NA";
      const mi_node *c   = v[k]->v.s[0] ? mi_data_column(d.node, col) : NULL;
      if (!c) mi_input_error(args[k], NULL, "`%s` is not a column of `data`: %s", args[k], mi_name_list(&col, 1));
      if (!mi_is_numeric(c))
        mi_input_error("data", NULL, "`data` column %s is not numeric.%s", mi_name_list(&col, 1), strcmp(name, "y") != 0 ? ""
                       : " A Mantel test correlates distances; to test a categorical variable, use permanova(), mrpp(), or anosim().");
      v[k] = unnamed(mi_take(c, rows, n));
    }
  }

  // A table of coordinates, one row per sample.
  const mi_node *dim = mi_node_attr(v[0], "dim");
  if (coords && !done && (mi_node_inherits(v[0], "data.frame") || (dim && dim->n == 2 && !dt_is_distances(v[0])))) {
    at   = coordinates(v[0], name);
    done = 1;
  }
  if (!done) at = packed(v[0], name, 0);
  if (!IS_NULL(v[1])) {
    dt_dist_t g = packed(v[1], "given", 0);
    in->given = aligned(&g, "given", &in->dm);
  }
  // The title names both matrices when both have titles, else dm's.
  in->from = in->dm.title && at.title ? mi_text("%s and %s", in->dm.title, at.title) : in->dm.title;
  in->y    = aligned(&at, name, &in->dm);
}


//======================================================
// mantel_cor(): the correlations of x, permuted, with
// each of the m targets: m x (n_perm + 1), the observed
// ones first.
//======================================================

// mantel_codes() and mantel_tied(): the values' codes 0, 1, ... in their
// order; their order, and where each code's begin in it (either NULL).
static int *codes_of (const double *v, size_t N, int **order, int **begin, int *n_codes, double *tied) {
  mi_key_t key = { v, NULL, 0 };
  int     *code = (int *) mi_alloc(N + 1, sizeof(int)), *o = (int *) mi_alloc(N + 1, sizeof(int)), *beg = (int *) mi_alloc(N + 2, sizeof(int)), K = 0;
  mi_order(&key, 1, (int) N, o, code);
  *tied = 0;
  for (size_t i = 0, j; i < N; i = j) {
    for (j = i; j < N && v[o[j]] == v[o[i]]; j++) code[o[j]] = K;
    beg[K++] = (int) i;
    *tied   += (double) (j - i) * ((double) (j - i) - 1) / 2;
  }
  beg[K] = (int) N;
  if (order) { *order = o; *begin = beg; *n_codes = K; }
  return code;
}

static double *correlations (const double *x, const double *const *target, int m, int n, size_t N, int method,
                             const dt_perm_t *pm, const int *strata, int seed, int cpus) {
  double       *out = dt_doubles((size_t) m * ((size_t) pm->n_perm + 1)), ties[3];
  double       *t[2] = { NULL, NULL };
  int          *tc[2] = { NULL, NULL };
  perm_source_t ps = dt_source(pm, n, strata, seed);
  if (method == KENDALL) {
    int *order, *begin, K;
    codes_of(x, N, &order, &begin, &K, &ties[0]);
    for (int k = 0; k < m; k++) tc[k] = codes_of(target[k], N, NULL, NULL, NULL, &ties[k + 1]);
    mantel_perm(n, MT_KENDALL, m, NULL, NULL, order, (const int *const *) tc, begin, K, ties, &ps, pm->n_perm, cpus, out);
    return out;
  }
  double *v = dt_doubles(N);
  dt_std(x, N, method == SPEARMAN, v);
  for (int k = 0; k < m; k++) { t[k] = dt_doubles(N); dt_std(target[k], N, method == SPEARMAN, t[k]); }
  mantel_perm(n, MT_PEARSON, m, v, (const double *const *) t, NULL, NULL, NULL, 0, NULL, &ps, pm->n_perm, cpus, out);
  return out;
}


//======================================================
// mantel() and mantel_partial(): mantel_core().
//======================================================
#define ARGS_MANTEL_REST MI_ARG_NULL("data"), MI_ARG_STR("method", "pearson"), MI_ARG_INT("permutations", 999), MI_ARG_NULL("strata"), \
  MI_ARG_STR("alternative", "greater"), MI_ARG_INT("seed", 0), MI_ARG_STR("p_adjust", "holm"), ARGS_SPLIT
static const mi_arg_t ARGS_MANTEL[]  = { MI_ARG("dm"), MI_ARG("y"), ARGS_MANTEL_REST };
static const mi_arg_t ARGS_PARTIAL[] = { MI_ARG("dm"), MI_ARG("y"), MI_ARG("given"), ARGS_MANTEL_REST };

static mi_node *mantel_core (mi_frame_t *f, const mi_node *given) {

  static const char *const NAMES[] = { "Pearson", "Spearman", "Kendall" };
  mi_check_arg(f, "seed");
  mi_check_arg(f, "cpus");
  int method = dt_choice(f, "method", METHODS), alternative = dt_choice(f, "alternative", "greater less two.sided");
  inputs_t  in;
  dt_perm_t pm;
  read_inputs(f, mi_frame_value(f, "y"), "y", given, 0, &in);
  int    n = in.dm.n, partial = in.given != NULL;
  size_t N = in.dm.N;
  dt_perm_matrix(f, n, &pm);
  dt_not_both(&pm, in.strata);
  size_t  B1 = (size_t) pm.n_perm + 1;
  double *r  = dt_doubles(B1);
  for (size_t b = 0; b < B1; b++) r[b] = MI_NA_REAL;

  // Constant distances have no correlation.
  const struct { const double *x; const char *arg; } V[] = { { in.dm.dm, "dm" }, { in.y, "y" }, { in.given, "given" } };
  int bad = 0;
  for (int k = 0; k < 3 && !bad; k++) if (V[k].x && constant(V[k].x, N)) {
    mi_warning("`%s` has the same distance between every pair of samples, so it has no correlation with anything.", V[k].arg);
    bad = 1;
  }

  const double *targets[] = { in.y, in.given };
  const char   *who       = NULL;
  int           beyond    = 0;
  if (!bad) {
    double *all = correlations(in.dm.dm, targets, 1 + partial, n, N, method, &pm, in.strata, f->seed, f->cpus);
    if (!partial) r = all;
    else {
      const dt_perm_t none = { 0, NULL };
      double ryg = correlations(in.y, targets + 1, 1, n, N, method, &none, NULL, f->seed, 1)[0];
      if (fabs(ryg) >= 1 - 1e-12) who = "y";
      else if (fabs(all[1]) >= 1 - 1e-12) who = "dm";
      if (who) mi_warning("`%s` and `given` are perfectly correlated, so there is no partial correlation.", who);
      else for (size_t b = 0; b < B1; b++) {
        double rxy = all[2 * b], rxg = all[2 * b + 1];
        beyond |= rxg * rxg > 1;
        r[b] = (rxy - rxg * ryg) / sqrt(1 - rxg * rxg) / sqrt(1 - ryg * ryg);   // As vegan.
        if (!mi_isfinite(r[b]) || fabs(rxg) >= 1 - 1e-12) r[b] = MI_NA_REAL;
      }
      if (beyond) mi_warning("NaNs produced");   // (As R's sqrt() says.)
    }
  }

  dt_test_t t = { "mantel", mi_text("%s (%s)", partial ? "Partial Mantel test" : "Mantel test", NAMES[method]), in.from, "r", r[0],
                  dt_perm_p(r[0], r + 1, pm.n_perm, alternative, DT_TOL), dt_perm_z(r[0], r + 1, pm.n_perm), pm.n_perm, n, r + 1, pm.n_perm,
                  dt_how(&pm, in.strata), NULL };
  return dt_result(f, &t, mi_list(4, "method", mi_result_node(mi_frame_value(f, "method")), "alternative", mi_result_node(mi_frame_value(f, "alternative")),
                                  "partial", mi_flag(partial), "n", mi_int(n)));
}

static void no_p_adjust (const mi_frame_t *f) { if (mi_given(f, "p_adjust")) mi_input_error("p_adjust", NULL, "`p_adjust` is only used with `split`."); }

static mi_node *run_mantel (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "mantel", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  no_p_adjust(&f);
  return mantel_core(&f, NULL);
}

static mi_node *run_partial (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "mantel_partial", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  no_p_adjust(&f);
  const mi_node *given = mi_frame_value(&f, "given");
  if (IS_NULL(given))
    mi_input_error("given", NULL, "`given` is required: the distances whose effect is removed, as a dist object, a matrix, one value per sample, "
                   "or a column name of `data`. For a simple Mantel test, use mantel().");
  return mantel_core(&f, given);
}


//======================================================
// mantel_correlogram()
//======================================================
static const mi_arg_t ARGS_CORRELOGRAM[] = {
  MI_ARG("dm"), MI_ARG("y"), MI_ARG_NULL("data"), MI_ARG_NULL("breaks"), MI_ARG_STR("n_classes", "auto"), MI_ARG_LGL("cutoff", 1),
  MI_ARG_STR("method", "pearson"), MI_ARG_INT("permutations", 999), MI_ARG_STR("p_adjust", "holm"), MI_ARG_LGL("progressive", 1), MI_ARG_NULL("strata"),
  MI_ARG_STR("alternative", "sign"), MI_ARG_INT("seed", 0), ARGS_SPLIT };

// 1225 as "1,225".
static const char *commas (size_t x) {
  const char *s = "";
  for (; x >= 1000; x /= 1000) s = mi_text(",%03d%s", (int) (x % 1000), s);
  return mi_text("%d%s", (int) x, s);
}

// correlogram_breaks(): those given, or classes of equal width over the range
// of y's distances. Returns how many classes.
static int class_breaks (mi_frame_t *f, const double *y, size_t N, const char *unit, const double **out) {
  const mi_node *x = mi_frame_value(f, "breaks"), *k = mi_frame_value(f, "n_classes");
  if (!IS_NULL(x)) {
    const double *v = mi_is_numeric(x) ? mi_doubles(x) : NULL;
    int ok = v && x->n >= 2 && all_finite(v, x->n);
    for (size_t j = 1; ok && j < x->n; j++) ok = v[j] > v[j - 1];
    if (!ok) mi_input_error("breaks", NULL, "`breaks` must be at least two finite numbers, in increasing order.");
    *out = v;
    return (int) x->n - 1;
  }
  double K;
  if (mi_is_auto(k)) {
    K = 1;
    for (size_t p = 1; p < N; p *= 2) K++;   // ceiling(log2(N) + 1)
    mi_say_auto(f, "n_classes", K, mi_text("Sturges' rule for %s pairs of %s", commas(N), unit ? unit : "samples"), K);
  }
  // (At most a million: 3e9 classes asked for 22 GB, which ended R on Windows.)
  else if (!mi_one_number(k, &K) || !mi_isfinite(K) || K < 1 || K > 1e6 || K != floor(K))
    mi_input_error("n_classes", NULL, "`n_classes` must be a whole number from 1 to 1,000,000.");
  double lo = y[0], hi = y[0], *v = dt_doubles((size_t) K + 1);
  for (size_t j = 1; j < N; j++) { if (y[j] < lo) lo = y[j]; if (y[j] > hi) hi = y[j]; }
  if (!(hi > lo) && unit) mi_input_error(NULL, NULL, "Every pair of %s is at the same phylogenetic distance, so there are no distance classes.", unit);
  if (!(hi > lo)) mi_input_error("y", NULL, "`y` has the same distance between every pair of samples, so it has no distance classes.");
  v[0] = lo;
  for (int j = 1; j < (int) K; j++) v[j] = lo + j * ((hi - lo) / K);
  v[(int) K] = hi;
  *out = v;
  return (int) K;
}

static void adjust (const double *p, int n, const char *method, double *out) {
  if (strcmp(method, "sidak") == 0) mi_sidak(p, n, out);
  else mi_p_adjust(p, n, mi_p_adjust_method(method), 0, out, dt_doubles(mi_p_adjust_wlen(n)));
}

const char *dt_correlogram_adjust (const mi_frame_t *f) {
  return dt_one_of(f, "p_adjust", "holm hochberg hommel bonferroni BH BY fdr none sidak", " (see stats::p.adjust())");
}

mi_node *dt_correlogram (mi_frame_t *f, const double *x, const double *y, int n, const dt_classes_t *o) {

  size_t N = (size_t) n * ((size_t) n - 1) / 2;
  int    B = o->pm->n_perm;

  // The classes: each pair's, and which are tested.
  const double *breaks;
  int           K = class_breaks(f, y, N, o->unit, &breaks), T = 0;
  int          *cls = (int *) mi_alloc(N + 1, sizeof(int)), *n_pairs = (int *) mi_alloc((size_t) K + 1, sizeof(int)), *idx = (int *) mi_alloc((size_t) K + 1, sizeof(int));
  memset(n_pairs, 0, (size_t) K * sizeof(int));
  for (size_t k = 0; k < N; k++) {
    cls[k] = y[k] == breaks[0] ? 0 : mi_find_interval(y[k], breaks, K + 1, 1, 0, 0) - 1;
    if (cls[k] < 0 || cls[k] >= K) cls[k] = -1; else n_pairs[cls[k]]++;
  }
  char *seen = (char *) mi_alloc((size_t) n + 1, 1);
  for (int c = 0; c < K; c++) {
    int ok = n_pairs[c] > 0 && (size_t) n_pairs[c] < N, all = 0;
    if (ok && o->cutoff && c + 1 > K / 2) {   // Every sample must have a pair in it.
      memset(seen, 0, (size_t) n);
      size_t k = 0;
      for (int j = 0; j < n; j++) for (int i = j + 1; i < n; i++) if (cls[k++] == c) seen[i] = seen[j] = 1;
      for (int i = 0; i < n; i++) all += seen[i];
      ok = all == n;
    }
    if (ok) idx[T++] = c;
  }
  if (constant(x, N)) {
    if (o->unit) mi_warning("Every pair of %s has the same niche difference, so it has no correlation with anything.", o->unit);
    else         mi_warning("`dm` has the same distance between every pair of samples, so it has no correlation with anything.");
    T = 0;
  }

  // The classes' statistics, observed and permuted.
  double *r = dt_doubles((size_t) K), *r_perm = dt_doubles((size_t) K * (size_t) B), *p = dt_doubles((size_t) K), *q = dt_doubles((size_t) K);
  for (size_t k = 0; k < (size_t) K * (size_t) B; k++) r_perm[k] = MI_NA_REAL;
  for (int c = 0; c < K; c++) r[c] = p[c] = q[c] = MI_NA_REAL;
  if (T) {
    int *code = (int *) mi_alloc(N, sizeof(int)), *to = (int *) mi_alloc((size_t) K, sizeof(int)), *vi = NULL;
    double *v = dt_doubles(N), *den = dt_doubles((size_t) T), *cen = dt_doubles((size_t) T), *s = dt_doubles((size_t) T * ((size_t) B + 1)), M = (double) N;
    for (int c = 0; c < K; c++) to[c] = -1;
    for (int t = 0; t < T; t++) to[idx[t]] = t;
    for (size_t k = 0; k < N; k++) code[k] = cls[k] < 0 ? -1 : to[cls[k]];
    if (o->method == KENDALL) {
      // Twice each distance's midrank, less N + 1: their sum over a class is
      // its Kendall score, concordant less discordant pairs.
      double n0 = M * (M - 1) / 2, n1;
      codes_of(x, N, NULL, NULL, NULL, &n1);
      mi_rank(x, (int) N, MI_TIES_AVERAGE, v, (int *) mi_alloc(2 * N, sizeof(int)));
      vi = (int *) mi_alloc(N, sizeof(int));
      for (size_t k = 0; k < N; k++) vi[k] = (int) (v[k] * 2 - (M + 1));
      for (int t = 0; t < T; t++) {
        double nk = n_pairs[idx[t]], n2 = nk * (nk - 1) / 2 + (M - nk) * (M - nk - 1) / 2;
        den[t] = sqrt(n0 - n1) * sqrt(n0 - n2);
        cen[t] = 0;
      }
    }
    else {
      // Standardized: the correlation with a class's indicator is its centred
      // sum over the class, scaled.
      dt_std(x, N, o->method == SPEARMAN, v);
      double all = mi_sum(v, N, 0);
      for (int t = 0; t < T; t++) {
        double nk = n_pairs[idx[t]];
        den[t] = sqrt(nk * (M - nk) / M);
        cen[t] = nk / M * all;
      }
    }
    perm_source_t ps = dt_source(o->pm, n, o->strata, f->seed);
    mantel_class_sums(n, T, vi ? NULL : v, vi, code, &ps, B, f->cpus, s);
    // vegan's sign: the model matrix is 0 in the class, 1 elsewhere.
    double *own = dt_doubles((size_t) B), *pt = dt_doubles((size_t) T), *qt = dt_doubles((size_t) T);
    for (int t = 0; t < T; t++) {
      int c = idx[t];
      r[c] = -(s[t] - cen[t]) / den[t];
      for (int b = 0; b < B; b++) own[b] = r_perm[(size_t) b * (size_t) K + (size_t) c] = -(s[((size_t) b + 1) * (size_t) T + (size_t) t] - cen[t]) / den[t];
      // The direction of r's sign; r within rounding of 0 counts as 0.
      p[c] = pt[t] = dt_perm_p(r[c], own, B, o->alternative >= 0 ? o->alternative : r[c] > 1e-12 ? DT_GREATER : DT_LESS, DT_TOL);
    }
    // Adjusted over the classes tested, in order of distance; the first alone
    // is unadjusted, exactly.
    adjust(pt, T, o->p_adjust, qt);
    for (int t = 0; t < T; t++) {
      if (o->progressive && t) adjust(pt, t + 1, o->p_adjust, qt);
      q[idx[t]] = o->progressive && !t ? pt[t] : qt[t];
    }
  }

  double *mid = dt_doubles((size_t) K);
  for (int c = 0; c < K; c++) mid[c] = (breaks[c] + breaks[c + 1]) / 2;
  mi_node *out = mi_df_new(K);
  mi_df_add(out, "class_from", dt_nums(breaks,     (size_t) K));
  mi_df_add(out, "class_to",   dt_nums(breaks + 1, (size_t) K));
  mi_df_add(out, "class_mid",  dt_nums(mid,        (size_t) K));
  mi_df_add(out, "n_pairs",    mi_ints(n_pairs, K));
  mi_df_add(out, "r",          dt_nums(r, (size_t) K));
  mi_df_add(out, "p_value",    dt_nums(p, (size_t) K));
  mi_df_add(out, "p_adjusted", dt_nums(q, (size_t) K));
  mi_df_built(out);
  mi_set(out, "breaks",      dt_nums(breaks, (size_t) K + 1));
  mi_set(out, "method",      mi_result_node(mi_frame_value(f, "method")));
  mi_set(out, "alternative", mi_frame_value(f, "alternative") ? mi_result_node(mi_frame_value(f, "alternative")) : mi_string("sign"));
  mi_set(out, "p_adjust",    mi_string(o->p_adjust));
  mi_set(out, "progressive", mi_result_node(mi_frame_value(f, "progressive")));
  mi_set(out, "n_perm",      mi_int(B));
  mi_set(out, "permutation", mi_string(dt_how(o->pm, o->strata)));
  mi_set(out, "r_perm",      dt_matrix(r_perm, K, B, NULL));
  return out;
}

static mi_node *run_correlogram (const mi_node *args) {

  mi_frame_t f;
  mi_frame_begin(&f, "mantel_correlogram", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  mi_check_arg(&f, "seed");
  mi_check_arg(&f, "cpus");
  int         method   = dt_choice(&f, "method", METHODS), alternative = dt_choice(&f, "alternative", "sign greater less two.sided") - 1;
  const char *p_adjust = dt_correlogram_adjust(&f);
  int         cutoff   = mi_flag_arg(&f, "cutoff"), progressive = mi_flag_arg(&f, "progressive");
  if (!IS_NULL(mi_frame_value(&f, "breaks")) && !mi_is_auto(mi_frame_value(&f, "n_classes")))
    mi_input_error(NULL, NULL, "Give `breaks` or `n_classes`, not both.");
  inputs_t  in;
  dt_perm_t pm;
  read_inputs(&f, mi_frame_value(&f, "y"), "y", NULL, 1, &in);
  int n = in.dm.n;
  dt_perm_matrix(&f, n, &pm);
  dt_not_both(&pm, in.strata);
  const dt_classes_t o = { method, alternative, cutoff, progressive, p_adjust, NULL, &pm, in.strata };
  mi_node           *out = dt_correlogram(&f, in.dm.dm, in.y, n, &o);
  const char *const kind[] = { "mantel_correlogram", NULL };
  mi_new_mieco(&f, out, kind, mi_title_of("Mantel correlogram", in.from), NULL, FRAME);
  return out;
}


//======================================================
// mantel_regression()
//======================================================
static const mi_arg_t ARGS_REGRESSION[] = {
  MI_ARG("dm"), MI_ARG("..."), MI_ARG_NULL("data"), MI_ARG_NULL("formula"), MI_ARG_STR("method", "pearson"), MI_ARG_INT("permutations", 999),
  MI_ARG_LGL("backward", 0), MI_ARG_DBL("alpha", 0.05), MI_ARG_NULL("strata"), MI_ARG_INT("seed", 0), MI_ARG_CPUS, MI_ARGS_END };

static const char *quote_name (const char *name) { return mi_name_list(&name, 1); }

// mrm_values_dist(): |v_i - v_j| for numbers, Euclidean distances for a
// matrix of them, and 0 (same) or 1 (different) for categories.
static const double *term_distances (const mi_node *v, const char *arg, int n) {

  const char    *q   = quote_name(arg);
  const mi_node *dim = mi_node_attr(v, "dim");
  double        *d;
  size_t         N   = (size_t) n * (size_t) (n - 1) / 2, k = 0;
  if (mi_node_inherits(v, "data.frame")) {
    for (size_t j = 0; j < v->n; j++) if (!mi_is_numeric(v->v.list[j])) mi_input_error(NULL, NULL, "Term %s must be numeric to be coordinates.", q);
    v   = dt_as_matrix(v);
    dim = mi_node_attr(v, "dim");
  }
  if (dim && mi_int_of(dim, 1) != 1) {
    if (!mi_is_numeric(v)) mi_input_error(NULL, NULL, "Term %s must be numeric to be coordinates.", q);
    if (!all_finite(mi_doubles(v), v->n)) mi_input_error(NULL, NULL, "Term %s must not contain NA, NaN, or infinite values.", q);
    d = dt_doubles(N);
    coord_dist(n, mi_int_of(dim, 1), mi_doubles(v), d);
    if (!all_finite(d, N)) mi_input_error(NULL, NULL, "The distances of term %s are too large.", q);
    return d;
  }
  if (mi_node_inherits(v, "factor") || v->type == MI_T_STRING || v->type == MI_T_LOGICAL) {
    const char **s = mi_labels(v);
    for (int i = 0; i < n; i++) if (mi_is_missing(v, (size_t) i)) {
      mi_condition_t c = { mi_text("Term %s must not contain NAs.", q), "mieco_na_error", "formula", NULL, NULL, 0, 0 };
      mi_raise(&c);
    }
    d = dt_doubles(N);
    for (int j = 0; j < n; j++) for (int i = j + 1; i < n; i++) d[k++] = s[i] && s[j] ? strcmp(s[i], s[j]) != 0 : s[i] != s[j];   // (A factor's level NA is one like any other.)
    return d;
  }
  if (!mi_is_numeric(v)) mi_input_error(NULL, NULL, "Term %s must be numeric, a factor, character, or logical.", q);
  if (!all_finite(mi_doubles(v), v->n)) mi_input_error(NULL, NULL, "Term %s must not contain NA, NaN, or infinite values.", q);
  d = differences(mi_doubles(v), n);
  if (!all_finite(d, N)) mi_input_error(NULL, NULL, "The differences between values of term %s are too large.", q);
  return d;
}

// mrm_dot_dist(): distances, coordinates, a column's name, or a value per
// sample.
static const double *dot_distances (const mi_node *v, const char *arg, const mi_data_t *data, const int *rows, const dt_dist_t *dm) {
  const mi_node *dim = mi_node_attr(v, "dim");
  int            matrix = dim && dim->n == 2 && v->type != MI_T_NULL;
  if (mi_node_inherits(v, "dist") || (matrix && dt_is_distances(v))) {
    dt_dist_t d = packed(v, arg, 0);
    return aligned(&d, arg, dm);
  }
  if (mi_node_inherits(v, "data.frame") || matrix) {
    mi_samples_t     s;
    mi_formula_err_t err;
    int             *at;
    mi_samples_read(NULL, v, "ord", 0, &s);
    if (mi_match_rows(dm->labels, dm->n, s.labels, s.n, "`dm`", mi_text("`%s`", arg), "row", &at, &err)) mi_formula_raise(&err);
    if (matrix) return term_distances(mi_take_rows(v, at, dm->n, 1), arg, dm->n);
    mi_node *df = mi_df_new(dm->n);
    for (size_t j = 0; j < v->n; j++) mi_df_add(df, mi_text("%d", (int) j), mi_take(v->v.list[j], at, dm->n));
    return term_distances(df, arg, dm->n);
  }
  if (IS_NULL(v) || !mi_is_atomic(v))
    mi_input_error(arg, NULL, "`%s` must be distances, coordinates, one value per sample, or a column name of `data`.", arg);
  if (data && one_string(v) && v->v.s[0] && !mi_data_column(data->node, v->v.s[0]))
    mi_input_error(arg, NULL, "`%s` is not a column of `data`: %s", arg, quote_name(v->v.s[0]));
  return term_distances(per_sample(v, arg, data, rows, dm), arg, dm->n);
}

// The variables of a formula, one by one (formula_variables()).
void dt_formula_terms (const char *text, const mi_node *data, const int *rows, int n, const char *msg, const char *given, mi_terms_t *t, mi_model_frame_t *mf) {
  mi_formula_err_t err;
  if (!text) mi_input_error("formula", NULL, "%s", msg);
  if (mi_formula_variables(text, data, rows, n, msg, given, t, mf, &err)) mi_formula_raise(&err);
}
static const char *formula_text (const mi_node *x) { return x->type == MI_T_FORMULA || (one_string(x) && x->v.s[0]) ? x->v.s[0] : NULL; }

// Term k's values by sample: a column of `data` as it is, or what arithmetic
// made. *name: its variable's; returns whether it is a column's.
int dt_variable_of (const mi_terms_t *t, const mi_model_frame_t *mf, int k, const mi_node *data, const int *rows, int n, const char **name, const mi_node **x) {
  int                v = t->terms[k].var[0];
  const mi_column_t *c = &mf->col[v];
  const mi_node     *col = mi_data_column(data, t->vars[v].text);
  *name = t->vars[v].text;
  if (col && strcmp(mi_label_column(t->terms[k].label), *name) == 0) { *x = mi_node_attr(col, "dim") ? mi_take_rows(col, rows, n, 1) : mi_take(col, rows, n); return 1; }
  if (c->category) {
    mi_factor_t g;
    memset(&g, 0, sizeof(g));
    g.n = n; g.code = (int *) c->code; g.n_levels = c->n_levels; g.levels = c->levels;
    *x = mi_factor_node(&g);
  }
  else *x = c->p > 1 ? dt_matrix(c->x, n, c->p, NULL) : dt_nums(c->x, (size_t) n);
  return col != NULL;
}

// The regression of y on some columns of X (N x p), and its permutations.
typedef struct {
  int           n, B, seed, cpus;
  size_t        N;
  const double *y, *X;
  const char  **labels;
  const perm_source_t *ps;
} mrm_t;
typedef struct { mi_node *coef, *t_perm; double r2, F, p, df[2], *f_perm; } mrm_fit_t;   // f_perm: B values

static mrm_fit_t mrm_fit (const mrm_t *m, const int *keep, int p) {

  size_t        N = m->N, P = (size_t) p, B1 = (size_t) m->B + 1;
  int           B = m->B;
  double        ybar = mi_mean(m->y, N, 0), M = (double) N, df = M - p - 1, *yc = dt_doubles(N);
  mrm_fit_t     r;
  const char  **term = (const char **) mi_alloc(P + 1, sizeof(char *));
  double       *est = dt_doubles(P + 1), *std = dt_doubles(P + 1), *t = dt_doubles(P + 1), *pv = dt_doubles(P + 1), *perm = dt_doubles((P + 1) * (size_t) B);
  term[0] = "(Intercept)";
  for (int j = 0; j < p; j++) term[j + 1] = m->labels[keep[j]];
  for (size_t k = 0; k < N; k++) yc[k] = m->y[k] - ybar;
  double tss = mi_dot(yc, yc, N), sdy = sqrt(tss / (M - 1));
  r.f_perm = dt_doubles((size_t) B);
  r.df[0]  = p;
  r.df[1]  = df;
  est[0]   = ybar;
  std[0]   = MI_NA_REAL;

  // No terms (all eliminated): the intercept is the mean, the same for every
  // permutation.
  if (!p) {
    t[0] = ybar / sqrt(tss / df / M);
    for (int b = 0; b < B; b++) { perm[b] = t[0]; r.f_perm[b] = MI_NA_REAL; }
    r.r2 = 0;
    r.F  = r.p = MI_NA_REAL;
  }
  else {
    double *Xc = dt_doubles(N * P), *xbar = dt_doubles(P), *Q = dt_doubles(N * P), *Rinv = dt_doubles(P * P), *U = dt_doubles(P * B1), *slope = dt_doubles(P * B1);
    double *work = dt_doubles(P * P), *ssr = dt_doubles(B1), *vb = dt_doubles(P), *fit = dt_doubles(N), *u = dt_doubles(P);
    for (size_t j = 0; j < P; j++) {
      const double *x = m->X + (size_t) keep[j] * N;
      xbar[j] = mi_mean(x, N, 0);
      for (size_t k = 0; k < N; k++) Xc[k + j * N] = x[k] - xbar[j];
    }
    la_qr_t qr;
    int     at;
    la_qr_new(&qr, Xc, (int) N, p, 1e-7);
    la_qr_q(&qr, qr.rank, Q);
    memset(Rinv, 0, P * P * sizeof(double));
    for (size_t j = 0; j < P; j++) Rinv[j * (P + 1)] = 1;
    la_backsolve(qr.qr, (int) N, p, Rinv, p, p, 1, 0, &at);

    // Q'y for the observed samples and each permutation: every statistic
    // follows from it.
    mantel_regression_perm(m->n, p, yc, Q, m->ps, B, m->cpus, U);
    la_matmul(Rinv, p, p, U, (int) B1, slope);
    la_matmul(Q, (int) N, p, U, 1, fit);
    mi_sum_t rss = { 0, 0 };
    for (size_t k = 0; k < N; k++) { double e = yc[k] - fit[k]; mi_sum_add(&rss, e * e); }   // The observed fit's residuals, exactly.
    for (size_t j = 0; j < P * P; j++) work[j] = Rinv[j] * Rinv[j];
    mi_row_sums(work, P, P, 0, 0, vb);
    la_crossprod(Rinv, p, p, xbar, 1, u);
    double vb0 = 1 / M + mi_dot(u, u, P);
    for (size_t b = 0; b < B1; b++) {
      const double *ub = U + b * P, *sb = slope + b * P;
      ssr[b] = mi_dot(ub, ub, P);
      double rs = b ? tss - ssr[b] : mi_sum_get(rss), s2 = (rs > 0 || mi_isnan(rs) || !b ? rs : 0) / df, b0 = ybar - mi_dot(sb, xbar, P), F = ssr[b] / p / s2;
      for (size_t j = 0; j <= P; j++) {
        double tj = j ? sb[j - 1] / sqrt(vb[j - 1] * s2) : b0 / sqrt(s2 * vb0);
        if (b) perm[b - 1 + j * (size_t) B] = tj; else t[j] = tj;
      }
      if (b) r.f_perm[b - 1] = F; else { r.F = F; est[0] = b0; }
    }
    for (size_t j = 0; j < P; j++) {
      est[j + 1] = slope[j];
      std[j + 1] = slope[j] * sqrt(mi_dot(Xc + j * N, Xc + j * N, N) / (M - 1)) / sdy;
    }
    r.r2 = ssr[0] / tss;
    r.p  = dt_perm_p(r.F, r.f_perm, B, DT_GREATER, DT_TOL);
  }
  for (size_t j = 0; j <= P; j++) pv[j] = dt_perm_p(t[j], perm + j * (size_t) B, B, DT_TWO_SIDED, DT_TOL);
  r.t_perm = dt_matrix(perm, B, p + 1, term);
  r.coef   = mi_df_new(p + 1);
  mi_df_add(r.coef, "term",         mi_strings(term, p + 1));
  mi_df_add(r.coef, "estimate",     dt_nums(est, P + 1));
  mi_df_add(r.coef, "std_estimate", dt_nums(std, P + 1));
  mi_df_add(r.coef, "t",            dt_nums(t,   P + 1));
  mi_df_add(r.coef, "p_value",      dt_nums(pv,  P + 1));
  mi_df_built(r.coef);
  return r;
}

static mi_node *run_regression (const mi_node *args) {

  mi_frame_t f;
  mi_frame_begin(&f, "mantel_regression", args);
  mi_check_arg(&f, "seed");
  mi_check_arg(&f, "cpus");
  int    backward = mi_flag_arg(&f, "backward");
  double alpha;
  if (!mi_one_number(mi_frame_value(&f, "alpha"), &alpha) || alpha < 0 || alpha > 1)
    mi_input_error("alpha", NULL, "`alpha` must be a single number from 0 to 1.");
  int ranks = dt_choice(&f, "method", "pearson spearman");

  // The terms in `...`: by name, or as they were written (`.label`, the
  // binding's).
  int             D    = f.dots ? (int) f.dots->n : 0, skip = 0, formula_in = mi_frame_value(&f, "data")->type == MI_T_FORMULA;
  const mi_node **dot  = (const mi_node **) mi_alloc((size_t) D + 1, sizeof(mi_node *));
  const char    **given = (const char **) mi_alloc((size_t) D + 1, sizeof(char *)), **var = (const char **) mi_alloc((size_t) D + 1, sizeof(char *));
  for (int k = 0; k < D; k++) {
    dot[k]   = f.dots->v.list[k];
    given[k] = mi_node_attr(f.dots, "names")->v.s[k];
    const mi_node *expr = mi_node_attr(dot[k], ".label");
    var[k]   = *given[k] ? given[k] : expr ? expr->v.s[0] : mi_text("..%d", k + 1);
    formula_in |= dot[k]->type == MI_T_FORMULA;
  }
  if (formula_in)
    mi_input_error(NULL, NULL, "Name the formula argument: mantel_regression(dm, data = meta, formula = ~ a + b), or give mantel_regression(dm ~ a + b, data = meta).");
  if (!mi_frame_value(&f, "dm")) mi_error("argument \"dm\" is missing, with no default");   // (R's own words.)
  dt_formula_dm(&f);

  // Samples with a missing value in a term or `strata` are left out: of the
  // arguments and the terms, together in a frame of their own.
  static const char *const OWN[] = { "dm", "data", "formula", "strata", "permutations" };
  mi_arg_t   *table = (mi_arg_t *) mi_alloc((size_t) D + 6, sizeof(mi_arg_t));
  const char **vars = (const char **) mi_alloc((size_t) D + 3, sizeof(char *));
  mi_frame_t  s = f;
  s.more  = (const mi_node **) mi_alloc((size_t) D + 1, sizeof(mi_node *));
  vars[0] = "formula"; vars[1] = "strata"; vars[D + 2] = NULL;
  memset(table, 0, ((size_t) D + 6) * sizeof(mi_arg_t));
  s.table  = table;
  s.n_args = 5 + D;
  for (int k = 0; k < 5; k++) { table[k].name = OWN[k]; s.value[k] = mi_frame_value(&f, OWN[k]); }
  for (int k = 0; k < D; k++) {
    table[5 + k].name = vars[2 + k] = var[k];
    *(5 + k < MI_MAX_ARGS ? &s.value[5 + k] : &s.more[5 + k - MI_MAX_ARGS]) = dot[k];
    for (int j = 0; j < 5 + k; j++) skip |= strcmp(table[j].name, var[k]) == 0;
  }
  if (!skip) mi_na_rule(&s, DM, vars, 0);
  const mi_node *data = s.value[1], *strata = s.value[3], *fo = mi_frame_value(&f, "formula");
  for (int k = 0; k < D; k++) dot[k] = 5 + k < MI_MAX_ARGS ? s.value[5 + k] : s.more[5 + k - MI_MAX_ARGS];

  dt_dist_t dm = packed(s.value[0], "dm", 1);
  int       n  = dm.n;
  size_t    N  = dm.N;
  if (n < 3) mi_input_error("dm", NULL, "`dm` must have at least 3 samples.");

  // The terms: formula's, then those in `...`, each as distances.
  static const char MSG[] = "`formula` must be a formula, such as `~ ph + temp`.", GIVEN[] = ": every term of a regression is fitted together";
  mi_data_t        d;
  mi_formula_err_t err;
  mi_terms_t       t;
  mi_model_frame_t mf;
  int             *rows = NULL, p = 0;
  const int       *codes = NULL;
  const char      *text  = formula_text(fo);
  if (!IS_NULL(fo)) {
    if (IS_NULL(data)) mi_input_error("data", NULL, "`data` is required with `formula`: the sample metadata.");
    if (mi_data_read(data, &d, &err)) mi_input_error("data", NULL, "`data` must be a data.frame.");
    dt_formula_terms(text, d.node, NULL, 0, MSG, GIVEN, &t, &mf);
    p = t.n_terms;
  }
  if (!IS_NULL(data)) metadata(data, strata, &dm, p ? text : "~ 1", &d, &rows, &codes);
  else if (!IS_NULL(strata)) codes = dt_strata_codes(per_sample(strata, "strata", NULL, NULL, &dm));
  int            F = p;
  const char   **label = (const char **) mi_alloc((size_t) (p + D) + 1, sizeof(char *));
  const double **term  = (const double **) mi_alloc((size_t) (p + D) + 1, sizeof(double *));
  if (F) dt_formula_terms(text, d.node, rows, n, MSG, GIVEN, &t, &mf);
  for (int k = 0; k < F; k++) {
    const mi_node *x;
    if (dt_variable_of(&t, &mf, k, d.node, rows, n, &label[k], &x)) label[k] = mi_name_code(label[k]);
    term[k] = term_distances(x, label[k], n);
  }
  for (int k = 0; k < D; k++, p++) {
    label[p] = *given[k] ? given[k] : one_string(dot[k]) && dot[k]->v.s[0] ? dot[k]->v.s[0] : var[k];
    term[p]  = dot_distances(dot[k], label[p], IS_NULL(data) ? NULL : &d, rows, &dm);
  }
  if (!p) mi_input_error(NULL, NULL, "Give at least one explanatory term: distances in `...`, or a `formula` with `data`.");
  int *first;
  mi_match_names(label, p, label, p, &first);
  for (int k = 0; k < p; k++) if (first[k] < k)
    mi_input_error(NULL, NULL, "Two terms are named %s. Name each term in `...` differently.", quote_name(label[k]));
  if ((double) N - p - 1 < 1)
    mi_input_error("formula", NULL, "There are too few pairs of samples (%d) for %d term%s: at least %d are needed.", (int) N, p, p > 1 ? "s" : "", p + 2);
  dt_perm_t pm;
  dt_perm_matrix(&f, n, &pm);
  dt_not_both(&pm, codes);
  if (backward && !pm.n_perm)
    mi_input_error("permutations", NULL, "Backward elimination needs permutations: its decisions use the permutation p-values.");

  // The response and the terms' distances, or their ranks; no term may be a
  // combination of the others.
  double *y = dt_doubles(N), *X = dt_doubles(N * (size_t) p), *Xc = dt_doubles(N * (size_t) p);
  int    *iw = (int *) mi_alloc(2 * N, sizeof(int));
  for (int j = -1; j < p; j++) {
    const double *from = j < 0 ? dm.dm : term[j];
    double       *to   = j < 0 ? y : X + (size_t) j * N;
    if (ranks) mi_rank(from, (int) N, MI_TIES_AVERAGE, to, iw); else memcpy(to, from, N * sizeof(double));
    double mean = j < 0 ? 0 : mi_mean(to, N, 0);
    for (size_t k = 0; j >= 0 && k < N; k++) Xc[k + (size_t) j * N] = to[k] - mean;
  }
  if (constant(y, N)) mi_input_error("dm", NULL, "`dm` has the same distance between every pair of samples, so there is nothing to explain.");
  la_qr_t qr;
  la_qr_new(&qr, Xc, (int) N, p, 1e-7);
  if (qr.rank < p) {
    const char **bad = (const char **) mi_alloc((size_t) p, sizeof(char *));
    int m = p - qr.rank;
    for (int k = 0; k < m; k++) bad[k] = label[qr.pivot[qr.rank + k]];
    mi_input_error("formula", NULL, "Collinear terms: %s %s a linear combination of the other terms (or the same for every pair of samples).",
                   mi_name_list(bad, m), m > 1 ? "are" : "is");
  }

  // The full model; then, for backward elimination, the least significant term
  // removed and the rest refitted, until every term left has p <= alpha.
  perm_source_t ps = dt_source(&pm, n, codes, f.seed);
  mrm_t         m  = { n, pm.n_perm, f.seed, f.cpus, N, y, X, label, &ps };
  int          *keep = (int *) mi_alloc((size_t) p, sizeof(int)), left = p, steps = 0;
  double       *el[4];
  const char  **gone = (const char **) mi_alloc((size_t) p, sizeof(char *));
  for (int j = 0; j < p; j++) keep[j] = j;
  for (int j = 0; j < 4; j++) el[j] = dt_doubles((size_t) p);
  mrm_fit_t r = mrm_fit(&m, keep, left);
  while (backward && left) {
    const double *pv = mi_node_get(r.coef, "p_value")->v.d + 1, *tv = mi_node_get(r.coef, "t")->v.d + 1;
    int           above = 0, na = 0, worst = 0;
    for (int j = 0; j < left; j++) { above |= pv[j] > alpha; na |= mi_isnan(pv[j]); }
    if (!above && na) mi_error("missing value where TRUE/FALSE needed");   // (R's own words.)
    if (!above) break;
    // The largest p-value; among ties, the smallest |t|, then the last.
    for (int j = 1; j < left; j++) {
      int new_na = mi_isnan(pv[j]), old_na = mi_isnan(pv[worst]);
      if (new_na != old_na ? old_na : pv[j] > pv[worst] || (!(pv[j] < pv[worst]) && fabs(tv[j]) <= fabs(tv[worst]))) worst = j;
    }
    gone[steps]  = label[keep[worst]];
    el[0][steps] = tv[worst];
    el[1][steps] = pv[worst];
    el[2][steps] = r.r2;
    for (int j = worst; j + 1 < left; j++) keep[j] = keep[j + 1];
    r = mrm_fit(&m, keep, --left);
    el[3][steps++] = r.r2;
  }

  mi_node *elim = NULL;
  if (backward) {
    int *step = (int *) mi_alloc((size_t) steps + 1, sizeof(int));
    for (int k = 0; k < steps; k++) step[k] = k + 1;
    static const char *const COLS[] = { "t", "p_value", "r_squared_before", "r_squared_after" };
    elim = mi_df_new(steps);
    mi_df_add(elim, "step", mi_ints(step, steps));
    mi_df_add(elim, "term", mi_strings(gone, steps));
    for (int j = 0; j < 4; j++) mi_df_add(elim, COLS[j], dt_nums(el[j], (size_t) steps));
    if (!steps) mi_df_built(elim);
  }
  mi_node *out = mi_list(11, "coefficients", r.coef, "r_squared", mi_dbl(r.r2), "F", mi_dbl(r.F), "p_value", mi_dbl(r.p), "df", dt_nums(r.df, 2),
    "n_perm", mi_int(pm.n_perm), "method", mi_string(ranks ? "spearman" : "pearson"), "n", mi_int(n), "permutation", mi_string(dt_how(&pm, codes)),
    "alpha", mi_result_node(mi_frame_value(&f, "alpha")), "elimination", elim);
  if (!backward) { out->n = 9; mi_node_attr(out, "names")->n = 9; }
  mi_set(out, "f_perm", dt_nums(r.f_perm, (size_t) pm.n_perm));
  mi_set(out, "t_perm", r.t_perm);
  static const char *const KIND[] = { "mantel_regression", NULL }, *const NONE[] = { NULL };
  mi_new_mieco(&f, out, KIND, mi_title_of("Multiple Regression on Distance Matrices", dm.title), NULL, NONE);
  return out;
}


//======================================================
// bioenv()
//======================================================
static const mi_arg_t ARGS_BIOENV[] = {
  MI_ARG("dm"), MI_ARG_NULL("formula"), MI_ARG_NULL("data"), MI_ARG_STR("method", "spearman"), MI_ARG_STR("metric", "euclidean"), MI_ARG_NULL("max_vars"),
  MI_ARG_NULL("given"), MI_ARG_CPUS, MI_ARGS_END };

static int is_table (const mi_node *x) {
  const mi_node *dim = mi_node_attr(x, "dim");
  return !IS_NULL(x) && (mi_node_inherits(x, "data.frame") || (dim && dim->n == 2));
}

// Whether a column holds a number per row.
static int flat_numeric (const mi_node *x) { return mi_is_numeric(x) && !mi_node_attr(x, "dim"); }

// The names `v` that `bad` marks, as an error of argument `arg`, whose field
// `columns` has those that are columns of `data` (or `all`).
MI_NORET static void refuse (const mi_names_t *v, const mi_node *data, int all, const char *arg, const char *cls, const char *before, const char *after) {
  mi_names_t cols = { NULL, 0, 0 };
  for (int k = 0; k < v->n; k++) if (all || mi_data_column(data, v->s[k])) mi_names_add(&cols, v->s[k]);
  mi_condition_t c = { mi_text("%s%s.%s", before, mi_name_list(v->s, v->n), after), cls, arg, NULL,
                       cols.n ? mi_node_wrap(NULL, MI_T_STRING, cols.s, (size_t) cols.n) : NULL, 0, 0 };
  mi_raise(&c);
}

const mi_node *dt_numeric_columns (mi_frame_t *f, const mi_data_t *d, const char *g_col, const char *none, mi_node **left_out) {
  mi_names_t num = { NULL, 0, 0 };
  for (int j = 0; j < (int) d->node->n; j++) {
    const char *nm = mi_data_name(d->node, j);
    if (flat_numeric(d->node->v.list[j]) && !(g_col && strcmp(nm, g_col) == 0)) mi_names_add(&num, nm);
  }
  if (!num.n && none) mi_input_error("data", NULL, "%s", none);
  dt_assign(f, "data", d->node);
  mi_node *vars = dt_default_columns(f, mi_strings(num.s, num.n), left_out);
  mi_node *own  = mi_df_new(d->n), *cols = mi_node_new(mi_result_pool(), MI_T_LIST, vars->n + 1), *names = mi_node_new(mi_result_pool(), MI_T_STRING, vars->n + 1);
  size_t   m    = 0;
  for (; m < vars->n; m++) { names->v.s[m] = vars->v.s[m]; cols->v.list[m] = (mi_node *) mi_data_column(d->node, vars->v.s[m]); }
  if (g_col) { names->v.s[m] = g_col; cols->v.list[m++] = (mi_node *) mi_data_column(d->node, g_col); }
  own->v.list = cols->v.list;
  own->n      = names->n = m;
  mi_node_set_attr(mi_result_pool(), own, "names", names);
  if (mi_node_attr(d->node, "row.names")) mi_node_set_attr(mi_result_pool(), own, "row.names", mi_node_attr(d->node, "row.names"));
  dt_assign(f, "data", own);
  return vars;
}

double *dt_env_vars (const mi_node *formula, const mi_data_t *d, const int *rows, int n, const char *g_col, const char *why, mi_names_t *name) {

  mi_names_t      bad = { NULL, 0, 0 };
  const mi_node **col  = NULL;
  int             p    = 0;
  if (IS_NULL(formula)) {
    col = (const mi_node **) mi_alloc(d->node->n + 1, sizeof(mi_node *));
    for (int j = 0; j < (int) d->node->n; j++) {
      const char *nm = mi_data_name(d->node, j);
      if (!flat_numeric(d->node->v.list[j]) || (g_col && strcmp(nm, g_col) == 0)) continue;
      mi_names_add(name, nm);
      if (name->n > p) col[p++] = mi_take(d->node->v.list[j], rows, n);
    }
    if (!p) mi_input_error("data", NULL, "`data` has no numeric column that varies among the samples to search.");
  }
  else {
    mi_terms_t       t;
    mi_model_frame_t mf;
    dt_formula_terms(formula_text(formula), d->node, rows, n, "`formula` must be a formula, such as `~ N + P + pH`.",
                  ": give the distances to partial out as `given`", &t, &mf);
    col = (const mi_node **) mi_alloc((size_t) t.n_terms + 1, sizeof(mi_node *));
    for (; p < t.n_terms; p++) {
      const char *nm;
      dt_variable_of(&t, &mf, p, d->node, rows, n, &nm, &col[p]);
      mi_names_add(name, nm);
      if (!flat_numeric(col[p])) mi_names_add(&bad, nm);
    }
    if (bad.n) refuse(&bad, d->node, 0, "formula", NULL, "Not numeric: ", mi_text(" %s", why));
  }
  double *z = dt_doubles((size_t) n * (size_t) p);
  for (int what = 0; what < 3; what++) {
    for (int j = 0; j < p; j++) {
      double *v = z + (size_t) j * (size_t) n;
      int     hit = what == 2;
      if (!what) memcpy(v, mi_doubles(col[j]), (size_t) n * sizeof(double));
      for (int i = 0; i < n; i++) hit = what == 0 ? hit | mi_isnan(v[i]) : what == 1 ? hit | (!mi_isfinite(v[i]) && !mi_isnan(v[i])) : hit & (v[i] == v[0]);
      if (hit) mi_names_add(&bad, name->s[j]);
    }
    if (!bad.n) continue;
    if (what == 0) refuse(&bad, d->node, 1, "data", "mieco_na_error", "Missing values (NA) in ", "");
    if (what == 1) refuse(&bad, d->node, 0, "data", NULL, "Infinite values in ", "");
    refuse(&bad, d->node, 0, "formula", NULL, "The same value for every sample, so it cannot be standardized: ", "");
  }
  return z;
}

static mi_node *run_bioenv (const mi_node *args) {

  static const int METHOD[] = { BE_SPEARMAN, BE_PEARSON, BE_KENDALL }, METRIC[] = { BE_EUCLIDEAN, BE_MAHALANOBIS, BE_MANHATTAN, BE_GOWER };
  static const int OF[]     = { SPEARMAN, PEARSON, KENDALL };
  mi_frame_t       f;
  mi_data_t        d;
  mi_formula_err_t err;
  mi_frame_begin(&f, "bioenv", args);
  mi_check_arg(&f, "cpus");

  // bioenv(dm, data): the metadata may come second, where `formula` is.
  const mi_node *fo = mi_frame_value(&f, "formula"), *none = mi_node_null(NULL), *dim = mi_node_attr(fo, "dim");
  if ((fo->type == MI_T_LIST || (dim && dim->n == 2)) && !is_table(mi_frame_value(&f, "data"))) {
    const mi_node *swap = mi_given(&f, "data") ? mi_frame_value(&f, "data") : none;
    dt_assign(&f, "data", fo);
    dt_assign(&f, "formula", swap);
    fo = swap;
  }
  int method = dt_choice(&f, "method", "spearman pearson kendall"), metric = dt_choice(&f, "metric", "euclidean mahalanobis manhattan gower");

  // Without `formula`, every numeric column of `data` (but `given`'s) that
  // varies among the samples is a candidate; the others are not used.
  const mi_node *vars = fo, *data = mi_frame_value(&f, "data"), *given = mi_frame_value(&f, "given");
  mi_node       *left_out = NULL;
  dim = mi_node_attr(data, "dim");
  const mi_node *dn = mi_node_attr(data, "dimnames");
  if (IS_NULL(fo) && is_table(data) && (!dim || (dn && dn->v.list[1]->type != MI_T_NULL)) && !mi_data_read(data, &d, &err)) {
    const char *g_col = one_string(given) && given->v.s[0] && mi_data_column(d.node, given->v.s[0]) ? given->v.s[0] : NULL;
    vars = dt_numeric_columns(&f, &d, g_col, NULL, &left_out);
  }
  static const mi_arg_t    ARGS[] = { MI_ARG("dm"), MI_ARG("data"), MI_ARG("na_vars"), MI_ARG("given"), MI_ARGS_END };
  static const char *const VARS[] = { "na_vars", "given", NULL };
  mi_frame_t s = f;
  s.table    = ARGS;
  s.n_args   = 4;
  s.value[0] = mi_frame_value(&f, "dm");
  s.value[1] = mi_frame_value(&f, "data");
  s.value[2] = vars;
  s.value[3] = given;
  mi_na_rule(&s, DM, VARS, 0);
  data  = s.value[1];
  given = s.value[3];

  dt_dist_t dm = packed(s.value[0], "dm", 1);
  int       n  = dm.n, *rows;
  size_t    N  = dm.N;
  if (n < 3) mi_input_error("dm", NULL, "`dm` must have at least 3 samples.");
  if (IS_NULL(data)) mi_input_error("data", NULL, "`data` is required: a data.frame of environmental variables.");
  if (!is_table(data)) mi_input_error("data", NULL, "`data` must be a data.frame.");
  if (mi_data_read(data, &d, &err)) mi_formula_raise(&err);
  if (mi_match_rows(dm.labels, n, d.rows, d.n, "`dm`", "`data`", "row", &rows, &err)) mi_formula_raise(&err);

  // `given`: distances, values per row of `data`, or a column's name.
  const double *g     = NULL;
  const char   *g_col = NULL;
  if (!IS_NULL(given)) {
    if (one_string(given)) {
      g_col = given->v.s[0] ? given->v.s[0] : "NA";
      const mi_node *c = given->v.s[0] ? mi_data_column(d.node, g_col) : NULL;
      if (!c) mi_input_error("given", NULL, "`given` is not a column of `data`: %s", quote_name(g_col));
      if (!mi_is_numeric(c)) mi_input_error("data", NULL, "`data` column %s is not numeric.", quote_name(g_col));
      given = unnamed(mi_take(c, rows, n));
    }
    else if (is_values(given)) {
      if (!mi_is_numeric(given)) mi_input_error("given", NULL, "`given` must be distances, numeric values, or a column name of `data`.");
      given = unnamed(per_sample(given, "given", &d, rows, &dm));
    }
    dt_dist_t own = packed(given, "given", 0);
    g = aligned(&own, "given", &dm);
  }

  mi_names_t name = { NULL, 0, 0 };
  double    *z    = dt_env_vars(mi_frame_value(&f, "formula"), &d, rows, n, g_col, "BIOENV standardizes numeric variables; leave factors out of `formula`.", &name);
  int        p    = name.n;
  size_t     P    = (size_t) p, NP = (size_t) n * P;
  double    *z2   = dt_doubles(NP);

  int            most = p;
  double         v;
  const mi_node *mv = mi_frame_value(&f, "max_vars");
  if (!IS_NULL(mv)) {
    if (!mi_one_number(mv, &v) || v < 1 || (mi_isfinite(v) && floor(v) != v)) mi_input_error("max_vars", NULL, "`max_vars` must be a whole number, 1 or more.");
    if (!mi_isfinite(v)) mi_error("missing value where TRUE/FALSE needed");   // (R's own words.)
    if (v < p) most = (int) v;
  }

  // Scaled to unit variance, or to unit range.
  if (metric < 2) mi_scale(z, (size_t) n, P, 1, 1, z2, dt_doubles(P), dt_doubles(P));
  else for (int j = 0; j < p; j++) {
    const double *x = z + (size_t) j * (size_t) n;
    double       *u = z2 + (size_t) j * (size_t) n, lo = x[0], hi;
    for (int i = 1; i < n; i++) if (x[i] < lo) lo = x[i];
    for (int i = 0; i < n; i++) u[i] = x[i] - lo;
    hi = u[0];
    for (int i = 1; i < n; i++) if (u[i] > hi) hi = u[i];
    for (int i = 0; i < n; i++) u[i] /= hi;
  }
  if (!all_finite(z2, NP)) mi_input_error("data", NULL, "The variables are too large or small to standardize.");

  // The targets: dm and the given distances.
  const double *target[] = { dm.dm, g };
  double       *t[2] = { NULL, NULL }, ties[2] = { 0, 0 }, rxz = 0;
  int          *tc[2] = { NULL, NULL }, m = 1 + (g != NULL);
  for (int k = 0; k < m; k++) if (constant(target[k], N))
    mi_input_error(k ? "given" : "dm", NULL, "`%s` has the same distance between every pair of samples, so it has no correlation with anything.", k ? "given" : "dm");
  if (g) {
    const dt_perm_t still = { 0, NULL };
    rxz = correlations(dm.dm, &target[1], 1, n, N, OF[method], &still, NULL, 0, 1)[0];
    if (fabs(rxz) >= 1 - 1e-12) mi_input_error("dm", NULL, "`dm` and `given` are perfectly correlated, so there is no partial correlation.");
  }
  for (int k = 0; k < m; k++) {
    if (OF[method] == KENDALL) tc[k] = codes_of(target[k], N, NULL, NULL, NULL, &ties[k]);
    else { t[k] = dt_doubles(N); dt_std(target[k], N, OF[method] == SPEARMAN, t[k]); }
  }
  double *r    = dt_doubles((size_t) most), subsets = 0, choose = 1;
  int    *best = (int *) mi_alloc((size_t) most * (size_t) most, sizeof(int)), *size = (int *) mi_alloc((size_t) most, sizeof(int)), top = -1;
  bioenv_search(n, p, z2, METHOD[method], METRIC[metric], most, m, (const double *const *) t, (const int *const *) tc, ties, rxz, f.cpus, r, best);

  // The best subset of each size, and overall.
  const char **set = (const char **) mi_alloc((size_t) most, sizeof(char *));
  for (int k = 0; k < most; k++) {
    const int *b = best + (size_t) k * (size_t) most;
    size[k] = k + 1;
    choose  = choose * (p - k) / (k + 1);
    subsets += choose;
    set[k]  = b[0] == MI_NA_INT ? NULL : "";
    for (int j = 0; j <= k && set[k]; j++) set[k] = mi_text("%s%s%s", set[k], j ? ", " : "", name.s[b[j] - 1]);
    if (!mi_isnan(r[k]) && (top < 0 || r[k] > r[top])) top = k;
  }
  mi_node *out = mi_df_new(most), *names = mi_node_new(mi_result_pool(), MI_T_STRING, (size_t) (top + 1));
  mi_df_add(out, "size",        mi_ints(size, most));
  mi_df_add(out, "variables",   mi_strings(set, most));
  mi_df_add(out, "correlation", dt_nums(r, (size_t) most));
  mi_df_built(out);
  for (int j = 0; j <= top; j++) names->v.s[j] = mi_pool_string(mi_result_pool(), name.s[best[(size_t) top * (size_t) most + (size_t) j] - 1]);
  mi_set(out, "best",      names);
  mi_set(out, "method",    mi_result_node(mi_frame_value(&f, "method")));
  mi_set(out, "metric",    mi_result_node(mi_frame_value(&f, "metric")));
  mi_set(out, "partial",   mi_flag(g != NULL));
  mi_set(out, "n_subsets", mi_dbl(subsets));
  mi_set(out, "left_out",  left_out);
  static const char *const KIND[] = { "bioenv", NULL };
  mi_new_mieco(&f, out, KIND, NULL, NULL, FRAME);
  return out;
}


//======================================================
// distance_decay()
//======================================================
static const mi_arg_t ARGS_DECAY[] = {
  MI_ARG("dm"), MI_ARG("space"), MI_ARG_NULL("groups"), MI_ARG_NULL("data"), MI_ARG_STR("model", "linear"), MI_ARG_STR("fit", "ols"),
  MI_ARG_LGL("log_space", 0), MI_ARG_LGL("similarity", 1), MI_ARG_INT("permutations", 999), MI_ARG_NULL("strata"), MI_ARG_LGL("compare", 1),
  MI_ARG_INT("n_draws", 1000), MI_ARG_STR("p_adjust", "holm"), MI_ARG_INT("seed", 0), ARGS_SPLIT };

// One group's fit: its m samples `at`, and their pairs' distances x and
// responses y, as the model has them.
typedef struct { int m, *at; size_t N; double *x, *y, a, b, r2, p; } decay_t;

// The samples of the pair `k` among those of `g`: names or positions, as
// name_list() and the error's field `samples` have them.
static const char *pair_names (const decay_t *g, size_t k, const char *const *labels, mi_node **samples) {
  int j = 0;
  while (k >= (size_t) (g->m - 1 - j)) k -= (size_t) (g->m - 1 - j++);
  int         s[]  = { g->at[j] + 1, g->at[j + 1 + (int) k] + 1 };
  const char *nm[] = { labels ? labels[s[0] - 1] : mi_text("%d", s[0]), labels ? labels[s[1] - 1] : mi_text("%d", s[1]) };
  *samples = labels ? mi_strings(nm, 2) : mi_ints(s, 2);
  for (int i = 0; i < 2; i++) if (!nm[i]) nm[i] = "NA";
  return mi_name_list(nm, 2);
}

static mi_node *run_decay (const mi_node *args) {

  mi_frame_t f;
  mi_frame_begin(&f, "distance_decay", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  mi_check_arg(&f, "seed");
  mi_check_arg(&f, "cpus");
  const char *model = dt_one_of(&f, "model", "linear exponential power", ""), *fit = dt_one_of(&f, "fit", "ols glm", "");
  const char *p_adjust = dt_one_of(&f, "p_adjust", "holm hochberg hommel bonferroni BH BY fdr none", "");
  int         log_space = mi_flag_arg(&f, "log_space"), similarity = mi_flag_arg(&f, "similarity"), compare = mi_flag_arg(&f, "compare");
  int         linear = *model == 'l', power = *model == 'p', glm = *fit == 'g';
  double      v;
  const mi_node *space = mi_frame_value(&f, "space");
  if (!mi_one_number(mi_frame_value(&f, "n_draws"), &v) || !mi_isfinite(v) || v < 2 || floor(v) != v || v > 1e7)
    mi_input_error("n_draws", NULL, "`n_draws` must be a whole number from 2 to 1e7.");
  int n_draws = (int) v;
  if (linear && glm)
    mi_input_error("fit", NULL, "`fit = 'glm'` is for the exponential and power models; the linear model is fitted by least squares.");
  if (!linear && log_space)
    mi_input_error("log_space", NULL, "`log_space = TRUE` is for the linear model. The power model already takes the logarithm of distance, and is the "
                   "exponential model's on log distances.");
  if (!linear && !similarity)
    mi_input_error("similarity", NULL, "The exponential and power models describe the decay of similarity: use `similarity = TRUE` (the fit of 1 - d is "
                   "also betapart's fit of dissimilarities).");
  if (IS_NULL(space))
    mi_input_error("space", NULL, "`space` is required: distances, coordinates, one value per sample, or column names of `data`.");

  // The pairs: dm's and space's distances, in dm's sample order.
  static const char *const VARS[] = { "space", "groups", "strata", NULL };
  mi_na_rule(&f, DM, VARS, 0);
  space = mi_frame_value(&f, "space");
  inputs_t in;
  read_inputs(&f, space, "space", NULL, 1, &in);
  int            n = in.dm.n, grouped = !IS_NULL(mi_frame_value(&f, "groups"));
  size_t         N = in.dm.N;
  const mi_node *units = is_table(space) || mi_node_inherits(space, "dist") ? mi_node_attr(space, "units") : NULL;
  if (mi_node_inherits(space, "data.frame") || !units || !one_string(units) || !units->v.s[0] || !*units->v.s[0]) units = NULL;
  double *resp = dt_doubles(N), top = in.dm.dm[0];
  for (size_t k = 0; k < N; k++) {
    if (in.dm.dm[k] > top) top = in.dm.dm[k];
    resp[k] = similarity ? 1 - in.dm.dm[k] : in.dm.dm[k];
  }
  if (similarity && top > 1)
    mi_input_error("similarity", NULL, "`dm` has dissimilarities above 1 (the largest is %s), so 1 - d is not a similarity. Give `similarity = FALSE`, or a "
                   "dissimilarity of at most 1, such as Bray-Curtis or Jaccard.", mi_format_to(top, 4));

  // The groups, each fitted from its own pairs.
  mi_factor_t g;
  dt_perm_t   pm;
  memset(&g, 0, sizeof(g));
  if (grouped) {
    mi_variable_t var;
    mi_test_groups(&f, in.dm.labels, n, "`dm`", &var);
    mi_factor_read(var.values, "groups", &g);
  }
  int K = grouped ? g.n_levels : 1;
  dt_perm_matrix(&f, n, &pm);
  dt_not_both(&pm, in.strata);
  if (pm.perms && grouped)
    mi_input_error("permutations", NULL, "A `permutations` matrix permutes every sample, so it cannot be used with `groups`, whose samples are permuted "
                   "within each group.");

  decay_t *G = (decay_t *) mi_alloc((size_t) K, sizeof(decay_t));
  size_t   total = 0, *pos = (size_t *) mi_alloc(N + 1, sizeof(size_t));
  for (int k = 0; k < K; k++) {
    decay_t *w = &G[k];
    w->m  = 0;
    w->at = (int *) mi_alloc((size_t) n, sizeof(int));
    for (int i = 0; i < n; i++) if (!grouped || g.code[i] == k) w->at[w->m++] = i;
    w->N  = (size_t) w->m * (size_t) (w->m - 1) / 2;
    w->x  = dt_doubles(w->N);
    w->y  = dt_doubles(w->N);
    size_t         *own = pos + total, q = 0, zero = 0, first = 0;
    const char     *who;
    mi_node        *samples;
    for (int j = 0; j < w->m; j++) for (int i = j + 1; i < w->m; i++) own[q++] = dt_pair(n, w->at[i], w->at[j]);
    total += w->N;

    // The model's x: distance, its base-10 log, or (power) its natural log.
    for (q = 0; q < w->N; q++) w->x[q] = in.y[own[q]];
    if (power || log_space) {
      for (q = 0; q < w->N; q++) if (w->x[q] <= 0) {
        who = pair_names(w, q, in.dm.labels, &samples);
        mi_input_error("space", NULL, "`space` puts samples %s at distance 0, whose logarithm is -Inf. %s, or merge the samples at the same place.", who,
                       power ? "The power model takes the logarithm of distance: use another model" : "Use `log_space = FALSE`");
      }
      for (q = 0; q < w->N; q++) w->x[q] = power ? log(w->x[q]) : log10(w->x[q]);
    }

    // Its y: the response, or its log.
    for (q = 0; q < w->N; q++) w->y[q] = resp[own[q]];
    if (!linear && !glm) {
      for (q = 0; q < w->N; q++) if (w->y[q] == 0 && !zero++) first = q;
      if (zero) {
        who = pair_names(w, first, in.dm.labels, &samples);
        mi_condition_t c = { NULL, NULL, "fit", samples, NULL, 0, 0 };
        c.text = mi_text("The least-squares fit (`fit = \"ols\"`) of the %s model takes the logarithm of similarity, and samples %s have similarity 0%s, whose "
                         "logarithm is -Inf. Fit the similarities themselves with `fit = \"glm\"`, or use `model = \"linear\"`.", model, who,
                         zero > 1 ? mi_text(" (as do %d other pairs)", (int) zero - 1) : "");
        mi_raise(&c);
      }
      for (q = 0; q < w->N; q++) w->y[q] = log(w->y[q]);
    }

    double      res[5];
    const char *where = grouped ? mi_text("In group %s, ", mi_name_list(&g.levels[k], 1)) : "";
    decay_fit(w->x, w->y, w->N, glm ? DD_GLM : DD_OLS, res);
    w->a = res[0]; w->b = res[1]; w->r2 = res[2]; w->p = MI_NA_REAL;
    // The GLM diverges when the best fit is a step: similarities of 0 on one
    // side of a distance, and not on the other.
    if (res[3] == 2) {
      mi_warning("%sthe GLM fit did not converge (the best fit is a step between pairs of similarity 0 and the others), so there is no slope.", where);
      w->a = w->b = w->r2 = MI_NA_REAL;
    }
    else if (w->N >= 2 && mi_isnan(w->b))
      mi_warning("%s%s", where, constant(w->x, w->N) ? "every pair is at the same distance, so there is no slope." : "the mean similarity is 0, so the GLM has no fit.");

    // The slope's permutation p-value.
    if (w->m < 3 || mi_isnan(w->b) || !pm.n_perm || constant(w->y, w->N)) continue;
    int       *codes = NULL;
    dt_perm_t  own_pm = pm;
    if (in.strata) {
      mi_node *st = mi_node_new(NULL, MI_T_INTEGER, (size_t) w->m);
      for (int i = 0; i < w->m; i++) st->v.i[i] = in.strata[w->at[i]];
      codes = (int *) dt_strata_codes(st);
    }
    if (!glm) {
      const double *target[] = { w->x };
      double       *r = correlations(w->y, target, 1, w->m, w->N, PEARSON, &own_pm, codes, f.seed, f.cpus);
      w->p = dt_perm_p(r[0], r + 1, pm.n_perm, DT_TWO_SIDED, DT_TOL);
    }
    else {
      double       *b  = dt_doubles((size_t) pm.n_perm + 1);
      perm_source_t ps = dt_source(&own_pm, w->m, codes, f.seed);
      decay_refit(w->m, w->x, w->y, DD_GLM, 0, &ps, pm.n_perm, f.seed, f.cpus, b);
      w->p = dt_perm_p(b[0], b + 1, pm.n_perm, DT_TWO_SIDED, DT_TOL * fabs(b[0]));
    }
  }

  // Comparisons of the groups' slopes: Z_dep over site-block bootstrap draws,
  // paired by draw.
  double  *se   = dt_doubles((size_t) K);
  mi_node *comp = NULL;
  for (int k = 0; k < K; k++) se[k] = MI_NA_REAL;
  if (compare && K >= 2) {
    size_t   D = (size_t) n_draws;
    double **draw = (double **) mi_alloc((size_t) K, sizeof(double *)), *some = dt_doubles(D), *z[3];
    for (int k = 0; k < K; k++) {
      draw[k] = dt_doubles(D);
      for (size_t b = 0; b < D; b++) draw[k][b] = MI_NA_REAL;
      if (G[k].m < 3 || mi_isnan(G[k].b)) continue;
      decay_refit(G[k].m, G[k].x, G[k].y, glm ? DD_GLM : DD_OLS, 1, NULL, n_draws, pair_seed(f.seed, k + 1), f.cpus, draw[k]);
      size_t m = 0;
      for (size_t b = 0; b < D; b++) if (!mi_isnan(draw[k][b])) some[m++] = draw[k][b];
      if (m >= 2) se[k] = mi_sd(some, m, 0);
    }
    int          P = K * (K - 1) / 2, q = 0;
    const char **g1 = (const char **) mi_alloc((size_t) P, sizeof(char *)), **g2 = (const char **) mi_alloc((size_t) P, sizeof(char *));
    for (int j = 0; j < 3; j++) z[j] = dt_doubles((size_t) P);
    for (int a = 0; a < K; a++) for (int b = a + 1; b < K; b++, q++) {
      size_t m = 0;
      g1[q] = g.levels[a];
      g2[q] = g.levels[b];
      for (size_t i = 0; i < D; i++) if (!mi_isnan(draw[a][i]) && !mi_isnan(draw[b][i])) some[m++] = draw[a][i] - draw[b][i];
      double s = m >= 2 ? mi_sd(some, m, 0) : 0;
      z[0][q] = mi_isnan(G[a].b) || mi_isnan(G[b].b) ? MI_NA_REAL : G[a].b - G[b].b;
      z[1][q] = z[2][q] = MI_NA_REAL;
      if (!mi_isnan(z[0][q]) && s > 0) {
        z[1][q] = z[0][q] / s;
        z[2][q] = 2 * mi_pnorm(-fabs(z[1][q]), 0, 1, 1, 0);
      }
    }
    comp = mi_df_new(P);
    mi_df_add(comp, "group1",     mi_strings(g1, P));
    mi_df_add(comp, "group2",     mi_strings(g2, P));
    mi_df_add(comp, "slope_diff", dt_nums(z[0], (size_t) P));
    mi_df_add(comp, "z",          dt_nums(z[1], (size_t) P));
    mi_df_add(comp, "p_value",    dt_nums(z[2], (size_t) P));
    mi_df_add(comp, "p_adjusted", dt_p_adjust(z[2], P, p_adjust));
  }

  // The result.
  double *num[5];
  int    *m = (int *) mi_alloc((size_t) K, sizeof(int)), *pairs = (int *) mi_alloc((size_t) K, sizeof(int));
  for (int j = 0; j < 5; j++) num[j] = dt_doubles((size_t) K);
  for (int k = 0; k < K; k++) {
    m[k]      = G[k].m;
    pairs[k]  = (int) G[k].N;
    num[0][k] = G[k].a; num[1][k] = G[k].b; num[2][k] = G[k].p; num[3][k] = G[k].r2;
    num[4][k] = *model == 'e' && G[k].b < 0 ? -log(2) / G[k].b : MI_NA_REAL;
  }
  static const char *const NO_GROUP[] = { NULL };
  mi_node *out = mi_df_new(K);
  mi_df_add(out, "group",            mi_strings(grouped ? g.levels : NO_GROUP, K));
  mi_df_add(out, "n_samples",        mi_ints(m, K));
  mi_df_add(out, "n_pairs",          mi_ints(pairs, K));
  mi_df_add(out, "intercept",        dt_nums(num[0], (size_t) K));
  mi_df_add(out, "slope",            dt_nums(num[1], (size_t) K));
  mi_df_add(out, "p_value",          dt_nums(num[2], (size_t) K));
  mi_df_add(out, "r_squared",        dt_nums(num[3], (size_t) K));
  mi_df_add(out, "slope_se",         dt_nums(se,     (size_t) K));
  mi_df_add(out, "halving_distance", dt_nums(num[4], (size_t) K));
  mi_df_built(out);

  int    *item1 = (int *) mi_alloc(total + 1, sizeof(int)), *item2 = (int *) mi_alloc(total + 1, sizeof(int)), *group = (int *) mi_alloc(total + 1, sizeof(int));
  double *dist  = dt_doubles(total), *value = dt_doubles(total);
  size_t  q = 0;
  for (int k = 0; k < K; k++) for (int j = 0; j < G[k].m; j++) for (int i = j + 1; i < G[k].m; i++, q++) {
    item1[q] = G[k].at[j] + 1;
    item2[q] = G[k].at[i] + 1;
    group[q] = k + 1;
    dist[q]  = in.y[pos[q]];
    value[q] = resp[pos[q]];
  }
  mi_set(out, "model",       mi_string(model));
  mi_set(out, "fit",         mi_string(fit));
  mi_set(out, "log_space",   mi_result_node(mi_frame_value(&f, "log_space")));
  mi_set(out, "similarity",  mi_result_node(mi_frame_value(&f, "similarity")));
  mi_set(out, "units",       units ? mi_result_node(units) : NULL);
  mi_set(out, "n_perm",      mi_int(pm.n_perm));
  mi_set(out, "permutation", mi_string(dt_how(&pm, in.strata)));
  mi_set(out, "n_draws",     comp ? mi_int(n_draws) : NULL);
  mi_set(out, "p_adjust",    comp ? mi_string(p_adjust) : NULL);
  mi_set(out, "comparisons", comp);
  mi_set(out, "pairs", mi_list(7, "item1", mi_ints(item1, (int) total), "item2", mi_ints(item2, (int) total), "group", mi_ints(group, (int) total),
    "distance", dt_nums(dist, total), "value", dt_nums(value, total), "labels", in.dm.labels ? mi_strings(in.dm.labels, n) : NULL,
    "levels", grouped ? mi_strings(g.levels, K) : NULL));
  static const char *const KIND[] = { "distance_decay", NULL };
  mi_new_mieco(&f, out, KIND, mi_title_of("Distance decay", in.from), NULL, FRAME);
  return out;
}


const mi_fn_t FNS_MANTEL[] = {
  { "mantel",             run_mantel,      ARGS_MANTEL },
  { "mantel_partial",     run_partial,     ARGS_PARTIAL },
  { "mantel_correlogram", run_correlogram, ARGS_CORRELOGRAM },
  { "mantel_regression",  run_regression,  ARGS_REGRESSION },
  { "bioenv",             run_bioenv,      ARGS_BIOENV },
  { "distance_decay",     run_decay,       ARGS_DECAY },
  { NULL, NULL, NULL }
};
