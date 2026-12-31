// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// alpha_power() by name: the closed forms' power, the size that a power asks
// for, and the power that resampling a pilot finds; permanova_power(); and
// composition_power() (plans/core_call.md, plans/core_remaining.md). Ported from
// mieco's own R code (MIT, the owner's): R/power.r, R/composition_power.r, and
// match_alpha_test(), R/alpha_test.r. The distributions are
// dist_noncentral.c's, the draws power.c's.

#include "alpha_input.h"
#include "alpha_tests.h"
#include "call.h"
#include "call_tables.h"
#include "composition_power.h"
#include "da_model.h"
#include "da_tests.h"
#include "dist_tests.h"
#include "eco.h"
#include "ecomatrix.h"
#include "linalg.h"
#include "normalize.h"
#include "permanova.h"
#include "power.h"
#include "two_sample.h"
#include "stats.h"

#define N_OF(a) (sizeof(a) / sizeof(a[0]))


//======================================================
// Arguments.
//======================================================
// power_level(): a number between 0 and 1.
static double level (const mi_frame_t *f, const char *arg) {
  double v;
  if (!mi_one_number(mi_frame_value(f, arg), &v) || !(v > 0 && v < 1)) mi_input_error(arg, NULL, "`%s` must be a single number between 0 and 1.", arg);
  return v;
}

static int given (const mi_node *x) { return x && x->type != MI_T_NULL; }

// power_groups()
static void check_categories (const mi_node *x) {
  if (!mi_node_inherits(x, "factor") && x->type != MI_T_STRING && x->type != MI_T_LOGICAL)
    mi_input_error("groups", NULL, "`groups` must be categorical: a factor, character, or logical vector.");
}

static void check_seed (mi_frame_t *f) {
  double v, lo = 0, hi = 0;
  for (int k = 0; MI_LIMITS[k].name; k++) if (strcmp(MI_LIMITS[k].name, "seed") == 0) { lo = MI_LIMITS[k].min; hi = MI_LIMITS[k].max; }
  if (!mi_one_number(mi_frame_value(f, "seed"), &v) || v < lo || v > hi || floor(v) != v)
    mi_input_error("seed", NULL, "`seed` must be an integer between %.0f and %.0f.", lo, hi);
  f->seed = (int) v;
}

static int cmp_text (const void *a, const void *b) {
  return strcmp(*(const char *const *) a, *(const char *const *) b);
}

// Whether `needle` is a whole name of a method of registry `reg`.
int mi_is_method (const char *reg, const char *needle) {
  for (int k = 0; MI_METHODS[k].id; k++) if (strcmp(MI_METHODS[k].div, reg) == 0 && mi_is_name(&MI_METHODS[k], needle)) return 1;
  return 0;
}

int mi_exact_method (const char *reg, const char *id) {
  for (int k = 0; MI_METHODS[k].id; k++) if (strcmp(MI_METHODS[k].div, reg) == 0 && strcmp(MI_METHODS[k].id, id) == 0) return 1;
  return 0;
}

// mi_match_row(): match_alpha_test(), match_dist_ord() and the like: the method of `reg` that `x`, the
// argument `arg`, names. `other`: what a name is that is none here, but of another
// wrapper (or, from a colon on, the rest of the message), or NULL. mi_match_row_of(): of the
// methods with the ids `of`, or of all where that is NULL.
const char *mi_match_row (const mi_node *x, const char *arg, const char *reg, const char *(*other)(const char *needle)) { return mi_match_row_of(x, arg, reg, other, NULL); }

const char *mi_match_row_of (const mi_node *x, const char *arg, const char *reg, const char *(*other)(const char *needle), const mi_names_t *of) {

  if (x->type != MI_T_STRING) mi_input_error(arg, NULL, "`%s` must be a character vector", arg);
  if (x->n != 1)              mi_input_error(arg, NULL, "`%s` must be length 1", arg);
  const char *test = x->v.s[0], *what;
  if (!test)                  mi_input_error(arg, NULL, "`%s` must not be NA", arg);
  int n = 0, first = 0;       // (A registry's rows are together.)
  while (strcmp(MI_METHODS[first].div, reg) != 0) first++;
  while (MI_METHODS[first + n].id && strcmp(MI_METHODS[first + n].div, reg) == 0) n++;
  mi_registry_t *rows = (mi_registry_t *) mi_alloc((size_t) n + 1, sizeof(mi_registry_t));
  for (int k = 0; k < n; k++) {
    rows[k] = MI_METHODS[first + k];
    if (of && mi_names_find(of, rows[k].id) < 0) rows[k].div = "";   // (Its names count still: mi_match_name().)
    else if (strcmp(rows[k].id, test) == 0) return rows[k].id;
  }
  const char *needle = mi_letters(test, strlen(test));
  if (!*needle) mi_input_error(arg, NULL, "`%s` must contain alphabetic characters", arg);
  if (other && !mi_is_method(reg, needle) && (what = other(needle)) != NULL) mi_input_error(arg, NULL, "`%s = \"%s\"`%s%s", arg, test, *what == ':' ? "" : " is ", what);

  const char **ids  = (const char **) mi_alloc((size_t) n + 1, sizeof(char *)), *list = "";
  int          hits = mi_match_name(rows, n, needle, reg, ids);
  // (match_da_test(): "MaAsLin" without its digit names both.)
  for (int k = 0, two = 0; strcmp(reg, "DA_TESTS") == 0 && strncmp("maaslin", needle, strlen(needle)) == 0 && k < hits; k++) if (strncmp(ids[k], "maaslin", 7) == 0) {
    for (int j = 0; j < hits; j++) two += strncmp(ids[j], "maaslin", 7) == 0;
    if (two == 1) ids[hits++] = ids[k][7] == '2' ? "maaslin3" : "maaslin2";
    break;
  }
  if (hits == 1) return ids[0];
  int m = hits;
  if (!hits) for (int k = 0; k < n; k++) if (*rows[k].div) ids[m++] = rows[k].id;
  qsort(ids, (size_t) m, sizeof(char *), cmp_text);
  for (int k = 0; k < m; k++) list = mi_text("%s%s%s", list, k ? ", " : "", ids[k]);
  if (hits) mi_input_error(arg, NULL, "`%s = \"%s\"` matches multiple options: %s", arg, test, list);
  mi_input_error(arg, NULL, "`%s = \"%s\"` does not match any option: %s", arg, test, list);
}

const char *mi_match_test (const mi_node *x, const char *reg, const char *(*other)(const char *needle)) { return mi_match_row(x, "test", reg, other); }

const char *mi_no_alpha_test (const char *needle) {
  return mi_is_method("DIST_TESTS", needle) ? "a test of a distance matrix, not of alpha diversity values: use dist_test()."
    : mi_is_method("DA_TESTS", needle)      ? "a differential abundance test of a count table: use da_test()."
    : mi_is_method("COUNT_ORDS", needle)    ? "an ordination, not a test: use count_ord()."
    : mi_is_method("ORDINATIONS", needle)   ? "an ordination, not a test: use dist_ord()."
    : mi_is_metric_name(needle)             ? "a diversity metric, not a test: compute it with alpha_div(), then test the values with alpha_test()." : NULL;
}

static const char *match_test (const mi_node *x) { return mi_match_test(x, "ALPHA_TESTS", mi_no_alpha_test); }


//======================================================
// The studies' sizes (power_sizes()): S rows, a column
// for each of the G groups.
//======================================================
typedef struct { int S, G, equal; double *n; } sizes_t;

// The default grid: 10 whole numbers from `from` to `top`, evenly spaced; said
// for the first metric (`say`).
static const mi_node *auto_sizes (mi_frame_t *f, double from, double top, const char *why, int say) {
  mi_node *v = mi_node_new(mi_result_pool(), MI_T_DOUBLE, 10);
  const char *line = "sizes = ";
  double by = (top - from) / 9;
  v->n = 0;
  for (int k = 0; k < 10; k++) {
    double x = k < 9 ? from + k * by : top;
    x = floor(x + 0.5);
    if (v->n && v->v.d[v->n - 1] == x) continue;
    line = mi_text("%s%s%.0f", line, v->n ? ", " : "", x);
    v->v.d[v->n++] = x;
  }
  if (say) mi_say_chosen(f, "sizes", mi_text("%s: %s.", line, why), v);
  return v;
}

// `ng`: the groups' samples, from which studies are drawn, or NULL. `top`: the
// largest default. `replace`: these may be drawn more than once. `need_df`: a study needs
// residual degrees of freedom.
static sizes_t read_sizes (mi_frame_t *f, const mi_node *x, const char *const *lev, int G, const int *ng, double top, int replace, const char *why, int say, int need_df) {

  if (mi_is_auto(x)) {
    if (top < 2) {
      int small = 0;
      for (int g = 1; g < G; g++) if (ng[g] < ng[small]) small = g;
      mi_input_error("sizes", NULL, "Group \"%s\" has only %d sample%s: the default `sizes` draw at least 2, and fewer than a group has. Give `sizes`, or `replace = TRUE`.",
                     lev[small] ? lev[small] : "NA", ng[small], ng[small] == 1 ? "" : "s");
    }
    x = auto_sizes(f, top < 3 ? top : 3, top, why, say);
  }
  const double *v  = mi_is_numeric(x) ? mi_doubles(x) : NULL;
  int           ok = v != NULL && x->n > 0;
  for (size_t k = 0; ok && k < x->n; k++) ok = mi_isfinite(v[k]) && v[k] >= 1 && floor(v[k]) == v[k] && v[k] <= 1e6;
  if (!ok) mi_input_error("sizes", NULL, "`sizes` must be whole numbers of at least 1.");

  const mi_node *dim = mi_node_attr(x, "dim"), *dn = mi_node_attr(x, "dimnames");
  sizes_t        s   = { (int) x->n, G, !(dim && dim->n == 2), NULL };
  int           *at  = (int *) mi_alloc((size_t) G + 1, sizeof(int));
  for (int g = 0; g < G; g++) at[g] = g;
  if (!s.equal) {
    s.S = mi_int_of(dim, 0);
    if (mi_int_of(dim, 1) != G) mi_input_error(NULL, NULL, "A `sizes` matrix must have one column per group (%d).", G);
    if (dn && dn->n == 2 && dn->v.list[1]->type == MI_T_STRING && mi_match_names(lev, G, dn->v.list[1]->v.s, G, &at))
      mi_input_error(NULL, NULL, "The columns of `sizes` must be named by the groups: %s.", mi_name_list(lev, G));
  }
  s.n = (double *) mi_alloc((size_t) s.S * (size_t) G + 1, sizeof(double));
  for (int r = 0; r < s.S; r++) {
    double N = 0;
    for (int g = 0; g < G; g++) N += s.n[r + (size_t) g * (size_t) s.S] = v[(size_t) r + (s.equal ? 0 : (size_t) at[g] * (size_t) s.S)];
    if (need_df && N <= G) ok = 0;
  }
  if (!ok) mi_input_error("sizes", NULL, "Each study needs more samples in all than groups (%d), to leave residual degrees of freedom.", G);
  for (int g = 0; ng && !replace && g < G; g++) {
    double most = 0;
    for (int r = 0; r < s.S; r++) most = s.n[r + (size_t) g * (size_t) s.S] > most ? s.n[r + (size_t) g * (size_t) s.S] : most;
    if (most > ng[g])
      mi_input_error("sizes", NULL, "Group \"%s\" has %d samples, fewer than the %.0f in `sizes`: draw with `replace = TRUE`, or give smaller `sizes`.",
                     lev[g] ? lev[g] : "NA", ng[g], most);
  }
  return s;
}


//======================================================
// The table (power_table()): a row for each size of each
// metric.
//======================================================
typedef struct { int R, G, equal; int *metric, *n; double *power, *lower, *upper; } table_t;   // n: R x G by row

static table_t table_new (size_t rows, int G, int equal) {
  table_t t = { 0, G, equal, (int *) mi_alloc(rows + 1, sizeof(int)), (int *) mi_alloc(rows * (size_t) G + 1, sizeof(int)), NULL, NULL, NULL };
  double **to[] = { &t.power, &t.lower, &t.upper };
  for (int k = 0; k < 3; k++) *to[k] = (double *) mi_alloc(rows + 1, sizeof(double));
  return t;
}

// The rows of one metric's sizes. `power`: of each; or `hits`, of n_draws, with
// their interval (power_wilson()).
static void table_add (table_t *t, int metric, const sizes_t *s, const double *power, const double *hits, double n, double conf_level) {
  double z = mi_qnorm(1 - (1 - conf_level) / 2, 0, 1, 1, 0), z2 = z * z;
  for (int i = 0; i < s->S; i++) {
    int r = t->R++;
    t->metric[r] = metric;
    for (int g = 0; g < t->G; g++) t->n[(size_t) r * (size_t) t->G + (size_t) g] = (int) s->n[(size_t) i + (size_t) g * (size_t) s->S];
    t->power[r] = power ? power[i] : hits[i] / n;
    t->lower[r] = t->upper[r] = MI_NA_REAL;
    if (power) continue;
    double p = hits[i] / n, ce = (p + z2 / (2 * n)) / (1 + z2 / n), hw = z * sqrt(p * (1 - p) / n + z2 / (4 * n * n)) / (1 + z2 / n);
    t->lower[r] = ce - hw > 0 ? ce - hw : 0;
    t->upper[r] = ce + hw < 1 ? ce + hw : 1;
  }
}

static mi_node *table_frame (const table_t *t, const char *const *metrics, const char *const *lev) {
  mi_node *out = mi_df_new(t->R), *names, *total = mi_node_new(mi_result_pool(), MI_T_INTEGER, (size_t) t->R);
  if (metrics) {
    mi_node *metric = mi_node_new(mi_result_pool(), MI_T_STRING, (size_t) t->R);
    for (int r = 0; r < t->R; r++) metric->v.s[r] = mi_pool_string(mi_result_pool(), metrics[t->metric[r]]);
    mi_df_add(out, "metric", metric);
  }
  for (int g = 0; g < (t->equal ? 1 : t->G); g++) {
    mi_node *size = mi_node_new(mi_result_pool(), MI_T_INTEGER, (size_t) t->R);
    for (int r = 0; r < t->R; r++) size->v.i[r] = t->n[(size_t) r * (size_t) t->G + (size_t) g];
    // (Two groups of one name are two columns.)
    mi_df_add(out, t->equal ? "size" : mi_text("n_%d", g), size);
    names = mi_node_attr(out, "names");
    if (!t->equal) names->v.s[names->n - 1] = mi_pool_string(mi_result_pool(), mi_text("\r%d", g));
  }
  size_t first = mi_node_attr(out, "names")->n - (t->equal ? 0 : (size_t) t->G);
  for (int r = 0; r < t->R; r++) for (int g = 0; g < t->G; g++) total->v.i[r] += t->n[(size_t) r * (size_t) t->G + (size_t) g];
  mi_df_add(out, "n_total", total);
  mi_df_add(out, "power",   dt_nums(t->power, (size_t) t->R));
  mi_df_add(out, "lower",   dt_nums(t->lower, (size_t) t->R));
  mi_df_add(out, "upper",   dt_nums(t->upper, (size_t) t->R));
  names = mi_node_attr(out, "names");
  for (int g = 0; g < t->G && !t->equal; g++) names->v.s[first + (size_t) g] = mi_pool_string(mi_result_pool(), mi_text("n_%s", lev[g] ? lev[g] : "NA"));
  return out;
}

static void power_end (const mi_frame_t *f, mi_node *out, const char *title) {
  static const char *const KIND[] = { "power", NULL }, *const BASE[] = { "data.frame", NULL };
  mi_stamp_t stamp = { KIND, BASE, title, NULL, NULL, NULL };
  mi_stamp(f, out, &stamp);
}

// power_n_draws()
static int read_draws (const mi_frame_t *f) {
  double n;
  if (!mi_one_number(mi_frame_value(f, "n_draws"), &n) || !(n >= 1 && n <= 1e7) || floor(n) != n)
    mi_input_error("n_draws", NULL, "`n_draws` must be a whole number from 1 to 1e7.");
  return (int) n;
}


//======================================================
// Effect sizes and power.
//======================================================

// power_effect(): Cohen's d or f of the values x (n, NaN missing) in groups.
static double effect (const double *x, const int *code, int n, int G, int two) {
  int    *ng = (int *) mi_alloc((size_t) G + 1, sizeof(int)), k = 0, N = 0;
  double *y  = (double *) mi_alloc((size_t) n + 1, sizeof(double)), *mu = (double *) mi_alloc((size_t) G + 1, sizeof(double)),
         *ss = (double *) mi_alloc((size_t) G + 1, sizeof(double));
  for (int g = 0; g < G; g++) {
    int m = 0;
    for (int i = 0; i < n; i++) if (code[i] == g && !mi_isnan(x[i])) y[m++] = x[i];
    if (!m) continue;
    ng[k] = m;
    mu[k] = mi_mean(y, (size_t) m, 0);
    ss[k] = (m > 1 ? mi_var(y, (size_t) m, 0) : 0) * (m - 1);
    N    += m;
    k++;
  }
  if (k < 2 || N <= k) return MI_NA_REAL;
  double sp = sqrt(mi_sum(ss, (size_t) k, 0) / (N - k));
  if (two) return fabs(mu[0] - mu[1]) / sp;
  int m = 0;
  for (int i = 0; i < n; i++) if (!mi_isnan(x[i])) y[m++] = x[i];
  double all = mi_mean(y, (size_t) m, 0);
  for (int g = 0; g < k; g++) ss[g] = (double) ng[g] / N * ((mu[g] - all) * (mu[g] - all));
  return sqrt(mi_sum(ss, (size_t) k, 0)) / sp;
}

// power_analytic(): the power of a study of n[g] samples in each of G groups.
static double power_of (double es, const double *n, int G, double alpha, int two) {
  double N = mi_sum(n, (size_t) G, 0);
  if (two) {
    double df = N - 2, ncp = es * sqrt(n[0] * n[1] / (n[0] + n[1])), qu = mi_qt(alpha / 2, df, 0, 0);
    return mi_pt_nc(qu, df, ncp, 0, 0) + mi_pt_nc(-qu, df, ncp, 1, 0);
  }
  double q = mi_qf(alpha, G - 1, N - G, 0, 0);
  return mi_pf_nc(q, G - 1, N - G, es * es * N, 0, 0);
}

typedef struct { double es, alpha, target, *n; int G, two; } solve_t;

static double equal_power (double size, void *ctx) {
  const solve_t *s = (const solve_t *) ctx;
  for (int g = 0; g < s->G; g++) s->n[g] = size;
  return power_of(s->es, s->n, s->G, s->alpha, s->two) - s->target;
}

// power_solve(): the smallest whole size per group whose power reaches the
// target.
static double solve (double es, int G, double alpha, double target, int two) {
  if (!mi_isfinite(es)) return MI_NA_REAL;
  if (!(es > 0)) return INFINITY;
  solve_t s = { es, alpha, target, (double *) mi_alloc((size_t) G + 1, sizeof(double)), G, two };
  double  lo = 1 + 1.0 / G + 1e-8, hi = 1e7, f_hi = equal_power(hi, &s), n;
  if (f_hi < 0) return INFINITY;
  double f_lo = equal_power(lo, &s);
  if (f_lo >= 0) n = lo;
  else {
    la_root_t r;
    la_uniroot(equal_power, &s, lo, hi, f_lo, f_hi, 1e-10, 1000, &r);
    n = r.root;
  }
  if (!mi_isfinite(n)) return INFINITY; // # nocov
  s.target = 0;
  n = ceil(n) > 2 ? ceil(n) : 2;
  while (n > 2 && equal_power(n - 1, &s) >= target) n--;
  while (equal_power(n, &s) < target) n++;
  return n;
}


//======================================================
// Resampling (alpha_power_draws()): how many of n_draws
// studies of size[g] samples of each group, drawn from
// the n values v, have a p-value below alpha.
//======================================================
enum { TTEST, WILCOXON, KRUSKAL, LM };

static double count_hits (const double *v, const int *code, int n, int G, const int *size, int s, int n_draws, int test, double alpha, int seed, int cpus) {

  int N = 0, k = 0, hits = 0;
  for (int g = 0; g < G; g++) N += size[g];
  size_t  M     = (size_t) N * (size_t) n_draws;
  int    *idx   = (int *) mi_alloc(M + 1, sizeof(int)), *codes = (int *) mi_alloc((size_t) N + 1, sizeof(int));
  double *V     = (double *) mi_alloc(M + 1, sizeof(double));
  const double *p;
  power_draws(n, code, G, size, s, n_draws, seed, 0, idx);
  for (size_t i = 0; i < M; i++) V[i] = v[idx[i] - 1];
  for (int g = 0; g < G; g++) for (int i = 0; i < size[g]; i++) codes[k++] = g + 1;

  if (test == TTEST || test == WILCOXON) {
    da_table_t      tab;
    mi_two_sample_t r;
    em_values_t     x = { V, NULL };
    init_n_ptrs(10);
    da_table_set(ecomatrix_from_dense(x, (int) M, N, n_draws, 1), NORM_NONE, 0, cpus, &tab);
    free_all();
    if (test == TTEST) mi_t_unpaired(&tab, codes, 0, 0.95, cpus, &r);
    else               mi_rank_unpaired(&tab, NULL, codes, 0.95, cpus, &r);
    p = r.p_value;
  }
  else if (test == KRUSKAL) {
    size_t  m = (size_t) n_draws;
    double *w = (double *) mi_alloc(m * (2 * (size_t) G + 5) + 1, sizeof(double)), *a = w + 2 * m * (size_t) G;
    alpha_ranks(N, n_draws, V, codes, G, cpus, w, w + m * (size_t) G, a);
    mi_kruskal_h(n_draws, G, w, w + m * (size_t) G, a, a + m, a + 2 * m, a + 3 * m, a + 4 * m);
    p = a + 4 * m;
  }
  else {
    size_t            m = (size_t) n_draws, P = (size_t) G;
    double           *X = (double *) mi_alloc((size_t) N * P, sizeof(double)), *q = (double *) mi_alloc(m + 1, sizeof(double)), *eff = (double *) mi_alloc(P, sizeof(double));
    alpha_lm_result_t fit;
    ysrc_t            src;
    for (size_t i = 0; i < (size_t) N * P; i++) X[i] = i < (size_t) N ? 1 : (size_t) codes[i % (size_t) N] == i / (size_t) N + 1;
    memset(&src, 0, sizeof(src));
    src.n       = N;
    src.m       = n_draws;
    src.Y       = V;
    fit.coef    = (double *) mi_alloc(m * P, sizeof(double));
    fit.effects = (double *) mi_alloc(m * P, sizeof(double));
    fit.xtxi    = (double *) mi_alloc(m * P * P, sizeof(double));
    fit.rss     = (double *) mi_alloc(m, sizeof(double));
    fit.mean    = (double *) mi_alloc(m, sizeof(double));
    fit.rank    = (int *) mi_alloc(m, sizeof(int));
    fit.n       = (int *) mi_alloc(m, sizeof(int));
    alpha_lm_fits(&src, G, X, 1e-7, cpus, &fit);
    for (size_t j = 0; j < m; j++) {
      int    df    = 0;
      double dfres = fit.n[j] - fit.rank[j] > 0 ? fit.n[j] - fit.rank[j] : NAN;
      for (size_t c = 1; c < P; c++) if (!mi_isnan(fit.effects[j + c * m])) { eff[df] = fit.effects[j + c * m]; eff[df] *= eff[df]; df++; }
      q[j] = df ? mi_pf(mi_sum(eff, (size_t) df, 0) / df / (fit.rss[j] / dfres), df, dfres, 0, 0) : NAN;
    }
    p = q;
  }
  for (int b = 0; b < n_draws; b++) hits += p[b] < alpha;
  return hits;
}


//======================================================
// alpha_power()
//======================================================
static const mi_arg_t ARGS_POWER[] = {
  MI_ARG_NULL("x"), MI_ARG_NULL("groups"), MI_ARG_NULL("data"), MI_ARG_STR("test", "auto"), MI_ARG_NULL("effect_size"), MI_ARG_STR("sizes", "auto"),
  MI_ARG_NULL("power"), MI_ARG_DBL("alpha", 0.05), MI_ARG_NULL("analytic"), MI_ARG_INT("n_draws", 1000), MI_ARG_DBL("conf_level", 0.95), MI_ARG_INT("seed", 0),
  MI_ARG_NULL("split"), MI_ARG_CPUS, MI_ARGS_END };

static mi_node *run_power (const mi_node *args) {

  mi_frame_t f;
  mi_frame_begin(&f, "alpha_power", args);
  if (mi_split_given(&f)) return mi_split_run(&f);

  const mi_node *x = mi_frame_value(&f, "x"), *own = mi_frame_value(&f, "effect_size"), *sizes = mi_frame_value(&f, "sizes"), *flag = mi_frame_value(&f, "analytic"),
                *aim = mi_frame_value(&f, "power");
  check_seed(&f);
  mi_check_arg(&f, "cpus");
  double alpha = level(&f, "alpha"), conf = level(&f, "conf_level"), target = NAN, es_own = NAN;
  if (given(flag) && (flag->type != MI_T_LOGICAL || flag->n != 1 || flag->v.i[0] == MI_NA_INT)) mi_input_error("analytic", NULL, "`analytic` must be TRUE or FALSE.");
  if (given(aim)) target = level(&f, "power");
  if (given(own) && (!mi_one_number(own, &es_own) || !mi_isfinite(es_own) || es_own < 0))
    mi_input_error("effect_size", NULL, "`effect_size` must be a single number of at least 0.");

  // The pilot's values and groups, or the number of groups.
  mi_alpha_input_t   in;
  int                G, m = 0;
  const char *const *lev;
  memset(&in, 0, sizeof(in));
  if (!given(x)) {
    if (!given(own)) mi_input_error("effect_size", NULL, "Give the pilot's values `x`, or an `effect_size`.");
    const mi_node *dim = mi_node_attr(sizes, "dim"), *dn = mi_node_attr(sizes, "dimnames"), *groups = mi_frame_value(&f, "groups");
    int            by_column = dim && dim->n == 2;
    double         n = 2;
    if (by_column) n = mi_int_of(dim, 1);
    else if (given(groups) && !mi_one_number(groups, &n)) n = NAN;
    if (!mi_isfinite(n) || n < 2 || floor(n) != n || n > INT_MAX)
      mi_input_error(NULL, NULL, "Without `x`, `groups` must be the number of groups: a whole number of at least 2.");
    G = (int) n;
    const char **s = (const char **) mi_alloc((size_t) G + 1, sizeof(char *));
    const mi_node *names = by_column && dn && dn->n == 2 && dn->v.list[1]->type == MI_T_STRING ? dn->v.list[1] : NULL;
    for (int g = 0; g < G; g++) s[g] = names ? names->v.s[g] : mi_text("%d", g + 1);
    lev = s;
  }
  else {
    mi_alpha_input(&f, NULL, 1, &in);
    G   = in.g.n_levels;
    lev = in.g.levels;
    m   = in.x.m;
  }

  const char    *id;
  const mi_node *test = mi_frame_value(&f, "test");
  if (mi_is_auto(test)) {
    id = G == 2 ? "alpha_ttest" : "alpha_lm";
    mi_say_chosen(&f, "test", mi_text("test = %s: there are %d groups.", id, G), mi_string(id));
  }
  else id = match_test(test);
  int ttest = strcmp(id, "alpha_ttest") == 0, wilcoxon = strcmp(id, "alpha_wilcoxon") == 0, lm = strcmp(id, "alpha_lm") == 0, two = ttest || wilcoxon;
  if (!two && !lm && strcmp(id, "alpha_kruskal") != 0)
    mi_input_error(NULL, NULL, "alpha_power() supports the tests alpha_ttest, alpha_wilcoxon, alpha_kruskal and alpha_lm (one-way), not %s.", id);
  if (two && G > 2)
    mi_input_error("test", NULL, "`test = \"%s\"` compares two groups, but there are %d: plan for alpha_lm (one-way ANOVA) or alpha_kruskal instead.", id, G);

  int analytic = given(flag) ? flag->v.i[0] : ttest || lm;
  if (analytic && !ttest && !lm)
    mi_input_error("analytic", NULL, "`%s` has no closed-form power: use `analytic = FALSE` (or NULL) to resample the pilot's values.", id);
  if (!analytic) {
    if (!given(x))
      mi_input_error("analytic", NULL, "Resampling (`analytic = FALSE`) needs the pilot's values `x`; an `effect_size` alone needs the closed form.");
    if (given(aim)) mi_input_error("power", NULL, "`power` (solving for the size) needs the closed form (`analytic = TRUE`).");
    if (given(own)) mi_input_error("effect_size", NULL, "`effect_size` is for the closed form: resampling uses the pilot's values.");
  }

  // Effect sizes, by metric; and the size that a power asks for.
  int     n_es = m ? m : 1;
  double *es   = (double *) mi_alloc((size_t) n_es + 1, sizeof(double)), *req = (double *) mi_alloc((size_t) n_es + 1, sizeof(double));
  for (int j = 0; j < n_es; j++) es[j] = given(own) ? es_own : effect(in.x.x + (size_t) j * (size_t) in.x.n, in.g.code, in.x.n, G, two);
  for (int j = 0; j < n_es && given(aim); j++) req[j] = solve(es[j], G, alpha, target, two);

  table_t tab;
  int     n_draws = MI_NA_INT;
  if (analytic && mi_is_auto(sizes)) {
    double top = 3;
    for (int j = 0; j < n_es; j++) {
      double n = given(aim) ? req[j] : solve(es[j], G, alpha, 0.95, two);
      if (given(aim) && !mi_isfinite(n)) continue;
      if (mi_isnan(n) || n > top) top = mi_isnan(n) ? INFINITY : n;
    }
    if (!mi_isfinite(top)) top = 100;
    sizes = auto_sizes(&f, 2, top, mi_text("to a power of %s", mi_format(given(aim) ? target : 0.95)), 1);
  }
  if (analytic) {
    sizes_t s  = read_sizes(&f, sizes, lev, G, NULL, 0, 1, NULL, 0, 1);
    double *pw = (double *) mi_alloc((size_t) s.S + 1, sizeof(double)), *n = (double *) mi_alloc((size_t) G + 1, sizeof(double));
    tab = table_new((size_t) s.S * (size_t) n_es, G, s.equal);
    for (int j = 0; j < n_es; j++) {
      for (int i = 0; i < s.S; i++) {
        for (int g = 0; g < G; g++) n[g] = s.n[(size_t) i + (size_t) g * (size_t) s.S];
        pw[i] = power_of(es[j], n, G, alpha, two);
      }
      table_add(&tab, j, &s, pw, NULL, 0, conf);
    }
  }
  else {
    n_draws = read_draws(&f);
    int     N = in.x.n, *code = (int *) mi_alloc((size_t) N + 1, sizeof(int)), *ng = (int *) mi_alloc((size_t) G + 1, sizeof(int)), *size = (int *) mi_alloc((size_t) G + 1, sizeof(int));
    double *v = (double *) mi_alloc((size_t) N + 1, sizeof(double));
    for (int j = 0; j < m; j++) {
      const double *y = in.x.x + (size_t) j * (size_t) N;
      int           k = 0, small = INT_MAX;
      memset(ng, 0, (size_t) G * sizeof(int));
      for (int i = 0; i < N; i++) if (mi_isfinite(y[i])) { ng[code[k] = in.g.code[i]]++; v[k++] = y[i]; }
      for (int g = 0; g < G; g++) {
        if (!ng[g]) mi_input_error(NULL, NULL, "Group \"%s\" has no values for metric %s.", lev[g], in.x.metrics[j]);
        if (ng[g] < small) small = ng[g];
      }
      sizes_t s = read_sizes(&f, sizes, lev, G, ng, small - 1, 0, "to one less than the smallest group", !j, 1);
      if (!j) tab = table_new((size_t) m * (mi_is_auto(sizes) ? 10 : (size_t) s.S), G, s.equal);
      double *hits = (double *) mi_alloc((size_t) s.S + 1, sizeof(double));
      for (int i = 0; i < s.S; i++) {
        for (int g = 0; g < G; g++) size[g] = (int) s.n[(size_t) i + (size_t) g * (size_t) s.S];
        hits[i] = count_hits(v, code, k, G, size, i, n_draws, ttest ? TTEST : wilcoxon ? WILCOXON : lm ? LM : KRUSKAL, alpha, f.seed, f.cpus);
      }
      table_add(&tab, j, &s, NULL, hits, n_draws, conf);
    }
  }
  mi_node *out = table_frame(&tab, m > 1 ? in.x.metrics : NULL, lev);

  // power_result()
  mi_node *sizes_of = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) n_es), *needed = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) n_es);
  for (int j = 0; j < n_es; j++) { sizes_of->v.d[j] = es[j]; needed->v.d[j] = req[j]; }
  if (m) {
    mi_set(sizes_of, "names", mi_strings(in.x.metrics, m));
    mi_set(needed,   "names", mi_strings(in.x.metrics, m));
  }
  else {
    sizes_of = mi_result_node(own);
    if (mi_node_attr(own, "names")) mi_set(needed, "names", mi_result_node(mi_node_attr(own, "names")));
  }
  mi_set(out, "method",        mi_string(f.fn));
  mi_set(out, "test",          mi_string(id));
  mi_set(out, "analytic",      given(flag) ? mi_result_node(flag) : mi_flag(analytic));
  mi_set(out, "alpha",         mi_dbl(alpha));
  mi_set(out, "n_draws",       mi_int(n_draws));
  mi_set(out, "conf_level",    mi_dbl(conf));
  mi_set(out, "effect_size",   sizes_of);
  mi_set(out, "effect_type",   mi_string(two ? "cohen_d" : "cohen_f"));
  if (given(aim)) {
    mi_set(out, "power_target",  mi_dbl(target));
    mi_set(out, "size_required", needed);
  }
  const char *name = analytic && ttest ? "Student's t-test" : analytic ? "One-Way ANOVA" : NULL;
  for (int k = 0; MI_METHODS[k].id && !name; k++) if (strcmp(MI_METHODS[k].id, id) == 0) name = MI_METHODS[k].name;
  power_end(&f, out, mi_text("Power of %s", name));
  return out;
}


//======================================================
// permanova_power()
//======================================================
static const mi_arg_t ARGS_PERMANOVA_POWER[] = {
  MI_ARG("dm"), MI_ARG("groups"), MI_ARG_NULL("data"), MI_ARG_STR("sizes", "auto"), MI_ARG_INT("n_draws", 500), MI_ARG_DBL("alpha", 0.05),
  MI_ARG_INT("permutations", 999), MI_ARG_LGL("replace", 0), MI_ARG_DBL("conf_level", 0.95), MI_ARG_INT("seed", 0), MI_ARG_NULL("split"), MI_ARG_CPUS, MI_ARGS_END };

static mi_node *run_permanova_power (const mi_node *args) {

  static const char *const DM[] = { "dm", NULL }, *const VARS[] = { "groups", NULL };
  mi_frame_t f;
  double     perms;
  mi_frame_begin(&f, "permanova_power", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  mi_check_arg(&f, "seed");
  mi_check_arg(&f, "cpus");
  int            n_draws = read_draws(&f), replace, least = INT_MAX;
  double         alpha = level(&f, "alpha"), conf = level(&f, "conf_level");
  const mi_node *flag  = mi_frame_value(&f, "replace"), *pm = mi_frame_value(&f, "permutations"), *dim = mi_node_attr(pm, "dim");
  if (flag->type != MI_T_LOGICAL || flag->n != 1 || flag->v.i[0] == MI_NA_INT) mi_input_error("replace", NULL, "`replace` must be TRUE or FALSE.");
  replace = flag->v.i[0];
  if ((dim && dim->n == 2) || !mi_one_number(pm, &perms) || !(perms >= 1 && perms <= 1e8) || floor(perms) != perms)
    mi_input_error("permutations", NULL, "`permutations` must be a whole number from 1 to 1e8.");
  if (1 / (perms + 1) >= alpha)
    mi_input_error("permutations", NULL, "With %.0f permutations, no p-value can be below `alpha` = %s: use at least %s permutations.", perms, mi_as_character(alpha), mi_as_character(ceil(1 / alpha)));

  dt_dist_t     d;
  mi_variable_t v;
  mi_factor_t   g;
  mi_na_rule(&f, DM, VARS, 0);
  dt_dm(&f, 3, &d);
  mi_test_groups(&f, d.labels, d.n, "`dm`", &v);
  check_categories(v.values);
  mi_factor_read(v.values, "groups", &g);
  int n = d.n, G = g.n_levels, *ng = (int *) mi_alloc((size_t) G + 1, sizeof(int));
  if (G < 2) mi_input_error("groups", NULL, "`groups` must have at least two different values.");
  memset(ng, 0, (size_t) G * sizeof(int));
  for (int i = 0; i < n; i++) ng[g.code[i]]++;
  for (int k = 0; k < G; k++) if (ng[k] < least) least = ng[k];
  sizes_t s = read_sizes(&f, mi_frame_value(&f, "sizes"), g.levels, G, ng, replace ? 2.0 * least : least - 1, replace,
                         replace ? "to twice the smallest group" : "to one less than the smallest group", 1, 1);

  // The pilot's effect size, from permanova()'s kernel.
  double        ssa, sst;
  dt_perm_t     none = { 0, NULL };
  perm_source_t ps   = dt_source(&none, n, NULL, 0);
  permanova_ss(n, d.dm, g.code, NULL, 0, NULL, NULL, 0, &ps, 0, f.cpus, &ssa, &sst);
  double ssw = sst - ssa, df1 = G - 1, df2 = n - G;
  if (!(sst > 0)) mi_input_error(NULL, NULL, "All distances in `dm` are 0, so there is nothing to test.");

  // The studies.
  size_t  S = (size_t) s.S, B = (size_t) n_draws;
  int    *sizes = (int *) mi_alloc(S * (size_t) G + 1, sizeof(int));
  double *res[4], *hits = (double *) mi_alloc(S + 1, sizeof(double)), *mean = (double *) mi_alloc(S + 1, sizeof(double));
  for (int k = 0; k < 4; k++) res[k] = (double *) mi_alloc(S * B + 1, sizeof(double));
  for (size_t i = 0; i < S * (size_t) G; i++) sizes[i] = (int) s.n[i];
  permanova_power(n, d.dm, g.code, G, s.S, sizes, n_draws, (int) perms, f.seed, replace, f.cpus, res[0], res[1], res[2], res[3]);
  for (size_t i = 0; i < S; i++) {
    hits[i] = 0;
    for (size_t b = 0; b < B; b++) hits[i] += res[0][i * B + b] < alpha;
  }
  table_t t = table_new(S, G, s.equal);
  table_add(&t, 0, &s, NULL, hits, n_draws, conf);
  mi_node *out = table_frame(&t, NULL, g.levels);
  static const char *const STATS[] = { "statistic", "r_squared", "omega_squared" };
  for (int k = 0; k < 3; k++) {
    mi_col_sums(res[k + 1], B, S, 1, 1, mean);
    for (size_t i = 0; i < S; i++) if (mi_isnan(mean[i])) mean[i] = MI_NA_REAL;
    mi_df_add(out, STATS[k], dt_nums(mean, S));
  }
  mi_set(out, "method",        mi_string(f.fn));
  mi_set(out, "alpha",         mi_dbl(alpha));
  mi_set(out, "n_draws",       mi_int(n_draws));
  mi_set(out, "permutations",  mi_int((int) perms));
  mi_set(out, "replace",       mi_result_node(flag));
  mi_set(out, "conf_level",    mi_dbl(conf));
  mi_set(out, "statistic",     mi_dbl(df2 > 0 ? (ssa / df1) / (ssw / df2) : MI_NA_REAL));
  mi_set(out, "r_squared",     mi_dbl(ssa / sst));
  mi_set(out, "omega_squared", mi_dbl(df2 > 0 ? (ssa - df1 * ssw / df2) / (sst + ssw / df2) : MI_NA_REAL));
  power_end(&f, out, mi_title_of("PERMANOVA Power", d.title));
  return out;
}


//======================================================
// composition_power() (R/composition_power.r)
//======================================================
static const mi_arg_t ARGS_COMPOSITION_POWER[] = {
  MI_ARG_NULL("counts"), MI_ARG_NULL("groups"), MI_ARG_NULL("data"), MI_ARG_NULL("pi"), MI_ARG_NULL("theta"), MI_ARG_NULL("depths"), MI_ARG_STR("sizes", "auto"),
  MI_ARG_INT("n_draws", 1000), MI_ARG_DBL("alpha", 0.05), MI_ARG_STR("df", "hmp"), MI_ARG_INT("margin", 1), MI_ARG_DBL("conf_level", 0.95), MI_ARG_INT("seed", 0),
  MI_ARG_CPUS, MI_ARGS_END };

// What is simulated: each group's mean proportions of J taxa (J x G), its
// overdispersion, and its samples' depths, one group after another.
typedef struct {
  int                G, J;
  const char *const *lev, *const *taxa;
  double            *pi, *theta;
  const double      *depth;
  int               *from;              // G + 1 places of `depth`, or NULL: none yet
  double             statistic, *own;   // The pilot's, and its theta (own NULL: none).
} model_t;

// From a pilot study, HMP's estimates.
static void read_pilot (mi_frame_t *f, model_t *m) {

  static const char *const COUNTS[] = { "counts", NULL }, *const VARS[] = { "groups", NULL };
  mi_da_input_t in;
  mi_variable_t v;
  mi_factor_t   g;
  if (given(mi_frame_value(f, "pi")) || given(mi_frame_value(f, "theta"))) mi_input_error(NULL, NULL, "Give `counts` (a pilot), or `pi` and `theta`, not both.");
  mi_check_arg(f, "counts");
  mi_check_arg(f, "margin");
  mi_na_rule(f, COUNTS, VARS, 0);
  mi_check_arg(f, "cpus");
  mi_check_arg(f, "counts");   // (Those of the samples kept.)
  mi_check_arg(f, "margin");
  mi_check_values(f, MI_V_NUMERIC | MI_V_FINITE | MI_V_NONNEG);
  mi_da_names(f, &in);
  if (in.D < 2) mi_input_error("counts", NULL, "`counts` must have at least 2 features for composition_power().");
  mi_test_groups(f, in.samples ? in.samples->v.s : NULL, in.n, "`counts`", &v);
  check_categories(v.values);
  mi_factor_read(v.values, "groups", &g);
  if (g.n_levels < 2) mi_input_error("groups", NULL, "`groups` must have at least two different values.");

  // The taxa with reads.
  size_t       n = (size_t) in.n;
  double      *X = dt_doubles(n * (size_t) in.D), *depth = dt_doubles(n), *own = dt_doubles(n), all;
  const char **taxa = (const char **) mi_alloc((size_t) in.D + 1, sizeof(char *));
  int          J = 0, G = g.n_levels, k = 0, most = 0;
  init_n_ptrs(10);
  ecomatrix_dense(mi_table_matrix(&f->counts, f->margin), 1, NULL, X);
  free_all();
  for (int j = 0; j < in.D; j++) {
    int any = 0;
    for (size_t i = 0; i < n; i++) any |= X[i + (size_t) j * n] > 0;
    if (!any) continue;
    if (J < j) memmove(X + (size_t) J * n, X + (size_t) j * n, n * sizeof(double));
    taxa[J++] = in.features[j];
  }
  if (J < 2) mi_input_error("counts", NULL, "`counts` must have reads in at least 2 taxa.");
  mi_row_sums(X, n, (size_t) J, 0, 0, depth);
  for (size_t i = 0; i < n; i++) if (depth[i] == 0) mi_input_error(NULL, NULL, "Every sample in `counts` must have reads.");

  m->G = G; m->J = J; m->lev = g.levels; m->taxa = taxa;
  m->pi    = dt_doubles((size_t) G * (size_t) J);
  m->theta = dt_doubles((size_t) G);
  m->own   = dt_doubles((size_t) G);
  m->from  = (int *) mi_alloc((size_t) G + 1, sizeof(int));
  m->statistic = composition_xmcupo(in.n, J, G, X, g.code, 0, m->pi, m->theta);
  memcpy(m->own, m->theta, (size_t) G * sizeof(double));
  for (int h = 0; h < G; h++) {
    m->from[h] = k;
    for (size_t i = 0; i < n; i++) if (g.code[i] == h) own[k++] = depth[i];
    if (k - m->from[h] > most) most = k - m->from[h];
  }
  m->from[G] = k;
  m->depth   = own;
  if (mi_is_auto(mi_frame_value(f, "sizes"))) {
    all = 2 * (double) most;
    mi_frame_replace(f, "sizes", auto_sizes(f, 2, all, "to twice the largest pilot group", 1));
  }
}

// From the arguments `pi` and `theta`.
static void read_given (const mi_frame_t *f, model_t *m) {

  const mi_node *pi = mi_frame_value(f, "pi"), *theta = mi_frame_value(f, "theta");
  if (!given(pi) || !given(theta))        mi_input_error(NULL, NULL, "Give the pilot's `counts`, or both `pi` and `theta`.");
  if (!given(mi_frame_value(f, "depths"))) mi_input_error("depths", NULL, "`depths` is required with `pi`: the reads of each simulated sample.");
  if (mi_is_auto(mi_frame_value(f, "sizes"))) mi_input_error("sizes", NULL, "`sizes` is required with `pi`: the samples per group to simulate.");
  pi = dt_as_matrix(pi);
  const mi_node *dim = mi_node_attr(pi, "dim"), *dn = mi_node_attr(pi, "dimnames");
  int            ok  = dim && dim->n == 2 && mi_is_numeric(pi) && mi_int_of(dim, 0) >= 2 && mi_int_of(dim, 1) >= 2;
  const double  *v   = ok ? mi_doubles(pi) : NULL;
  for (size_t k = 0; ok && k < pi->n; k++) ok = mi_isfinite(v[k]) && v[k] >= 0;
  if (!ok) mi_input_error("pi", NULL, "`pi` must be a numeric matrix with one row per group (at least 2) and one column per taxon (at least 2), of proportions.");
  int     G = mi_int_of(dim, 0), J = mi_int_of(dim, 1);
  double *rs = dt_doubles((size_t) G);
  mi_row_sums(v, (size_t) G, (size_t) J, 0, 0, rs);
  for (int g = 0; g < G; g++) if (!(rs[g] > 0)) mi_input_error(NULL, NULL, "Each row of `pi` must have a positive sum.");
  const mi_node *names[2] = { dn ? dn->v.list[0] : NULL, dn ? dn->v.list[1] : NULL };
  m->G = G; m->J = J;
  m->lev  = names[0] && names[0]->type == MI_T_STRING ? names[0]->v.s : mi_names_or_numbers(NULL, G);
  m->taxa = names[1] && names[1]->type == MI_T_STRING ? names[1]->v.s : mi_names_or_numbers(NULL, J);
  m->pi   = dt_doubles(pi->n);
  for (int g = 0; g < G; g++) for (int j = 0; j < J; j++) m->pi[(size_t) g * (size_t) J + (size_t) j] = v[(size_t) j * (size_t) G + (size_t) g] / rs[g];

  const double *t = mi_is_numeric(theta) && (theta->n == 1 || theta->n == (size_t) G) ? mi_doubles(theta) : NULL;
  for (size_t k = 0; t && k < theta->n; k++) if (!mi_isfinite(t[k])) t = NULL;
  if (!t) mi_input_error("theta", NULL, "`theta` must be one number, or one per group (row of `pi`).");
  m->theta = dt_doubles((size_t) G);
  for (int g = 0; g < G; g++) m->theta[g] = t[theta->n == 1 ? 0 : g];
}

// The argument `depths`: of every group, or a list of each one's.
static void read_depths (const mi_frame_t *f, model_t *m) {
  const mi_node *x = mi_frame_value(f, "depths");
  if (!given(x) && !m->from) return; // # nocov: read_given() needs them
  int            list = given(x) && x->type == MI_T_LIST, G = m->G;
  double        *all  = NULL;
  size_t         N    = 0;
  if (list && x->n != (size_t) G) mi_input_error(NULL, NULL, "A list of `depths` must have one vector per group (%d).", G);
  if (given(x)) {
    for (int g = 0; g < G; g++) N += (list ? x->v.list[g] : x)->n;
    all     = dt_doubles(N);
    m->from = (int *) mi_alloc((size_t) G + 1, sizeof(int));
    N       = 0;
  }
  for (int g = 0; g < G; g++) {
    const mi_node *d  = !given(x) ? NULL : list ? x->v.list[g] : x;
    size_t         n  = d ? d->n : (size_t) (m->from[g + 1] - m->from[g]);
    const double  *v  = !d ? m->depth + m->from[g] : mi_is_numeric(d) ? mi_doubles(d) : NULL;
    int            ok = v && n;
    for (size_t k = 0; ok && k < n; k++) ok = mi_isfinite(v[k]) && v[k] >= 1 && floor(v[k]) == v[k] && v[k] <= 9007199254740992.0;
    if (!ok) mi_input_error("depths", NULL, "`depths` must be whole numbers of at least 1.");
    if (!d) continue;
    memcpy(all + N, v, n * sizeof(double));
    m->from[g] = (int) N;
    N         += n;
  }
  if (all) { m->from[G] = (int) N; m->depth = all; }
}

// HMP's modified Cramer's phi of the pilot: `deps`, `from`: its samples' depths.
static double cramer_phi (const model_t *m, const double *deps, const int *from) {
  size_t  G   = (size_t) m->G, most = 0;
  for (size_t g = 0; g < G; g++) if ((size_t) (from[g + 1] - from[g]) > most) most = (size_t) (from[g + 1] - from[g]);
  double *xsc = dt_doubles(G), *u = dt_doubles(G), *r = dt_doubles(G), *sq = dt_doubles(most);
  for (size_t g = 0; g < G; g++) {
    size_t        n = (size_t) (from[g + 1] - from[g]);
    const double *N = deps + from[g];
    for (size_t k = 0; k < n; k++) sq[k] = N[k] * N[k];
    double s = mi_sum(N, n, 0);
    xsc[g] = (m->own[g] * (mi_sum(sq, n, 0) - s) + s) / (s * s);
  }
  // composition_xmcupo_r(), of groups with a taxon each of their own.
  for (size_t g = 0; g < G; g++) u[g] = 1 / xsc[g];
  double all = mi_sum(u, G, 0);
  for (size_t g = 0; g < G; g++) u[g] /= all;
  for (size_t g = 0; g < G; g++) {
    double *row = r;
    for (size_t j = 0; j < G; j++) { double d = (j == g) - u[j]; row[j] = d * d / u[j]; }
    xsc[g] = mi_sum(row, G, 0) / xsc[g];
  }
  double phi2 = m->statistic / mi_sum(xsc, G, 0);
  if (phi2 < 0) mi_warning("NaNs produced");   // (R's own words, of groups that vary less than a multinomial.)
  return phi2 < 0 ? NAN : sqrt(phi2);
}

static mi_node *run_composition_power (const mi_node *args) {

  mi_frame_t f;
  model_t    m;
  mi_frame_begin(&f, "composition_power", args);
  mi_check_arg(&f, "seed");
  mi_check_arg(&f, "cpus");
  int            n_draws = read_draws(&f);
  double         alpha = level(&f, "alpha"), conf = level(&f, "conf_level");
  const mi_node *df    = mi_frame_value(&f, "df");
  const char    *how   = df->type == MI_T_STRING && df->n == 1 && df->v.s[0] ? df->v.s[0] : "";
  if (strcmp(how, "hmp") != 0 && strcmp(how, "test") != 0) mi_input_error("df", NULL, "`df` must be 'hmp' or 'test'.");
  memset(&m, 0, sizeof(m));
  if (given(mi_frame_value(&f, "counts"))) read_pilot(&f, &m);
  else                                     read_given(&f, &m);

  int                G = m.G, J = m.J, over = 0, below = 0;
  const char       **who  = (const char **) mi_alloc((size_t) G + 1, sizeof(char *));
  const double      *deps = m.depth;   // The pilot's.
  const int         *from = m.from;
  for (int g = 0; g < G; g++) { over |= !(m.theta[g] < 1); if (m.theta[g] < 0) who[below++] = m.lev[g]; }
  if (over) mi_input_error("theta", NULL, "`theta` must be below 1.");
  if (below) {
    if (!m.own) mi_input_error("theta", NULL, "`theta` must be at least 0.");
    mi_warning("Group%s %s vary less than a multinomial (theta estimated below 0): simulated with theta = 0.", below > 1 ? "s" : "", mi_name_list(who, below));
    for (int g = 0; g < G; g++) if (m.theta[g] < 0) m.theta[g] = 0;
  }
  read_depths(&f, &m);
  sizes_t s   = read_sizes(&f, mi_frame_value(&f, "sizes"), m.lev, G, NULL, 0, 1, NULL, 0, 0);
  double  phi = m.own && J >= G ? cramer_phi(&m, deps, from) : 0;

  // The studies.
  size_t  S = (size_t) s.S, B = (size_t) n_draws;
  int    *sizes = (int *) mi_alloc(S * (size_t) G + 1, sizeof(int));
  double *stat  = dt_doubles(S * B), *hits = dt_doubles(S), dof = strcmp(how, "hmp") == 0 ? G * ((double) J - 1) : ((double) G - 1) * ((double) J - 1);
  for (size_t i = 0; i < S * (size_t) G; i++) sizes[i] = (int) s.n[i];
  composition_power(J, G, m.pi, m.theta, m.depth, m.from, s.S, sizes, n_draws, f.seed, f.cpus, stat);
  double crit = mi_qchisq(1 - alpha, dof, 1, 0);
  for (size_t i = 0; i < S; i++) {
    hits[i] = 0;
    for (size_t b = 0; b < B; b++) hits[i] += stat[i * B + b] > crit;
  }
  table_t t = table_new(S, G, s.equal);
  table_add(&t, 0, &s, NULL, hits, n_draws, conf);

  mi_node *out = table_frame(&t, NULL, m.lev), *pi = mi_matrix(NULL, G, J, mi_strings(m.lev, G), mi_strings(m.taxa, J));
  for (int g = 0; g < G; g++) for (int j = 0; j < J; j++) pi->v.d[(size_t) j * (size_t) G + (size_t) g] = m.pi[(size_t) g * (size_t) J + (size_t) j];
  mi_set(out, "method",     mi_string(f.fn));
  mi_set(out, "alpha",      mi_dbl(alpha));
  mi_set(out, "n_draws",    mi_int(n_draws));
  mi_set(out, "df",         mi_dbl(dof));
  mi_set(out, "conf_level", mi_dbl(conf));
  mi_set(out, "pi",         pi);
  mi_set(out, "theta",      dt_named(m.theta, G, m.lev));
  mi_set(out, "statistic",  m.own ? mi_dbl(m.statistic) : NULL);
  mi_set(out, "phi",        m.own && J >= G ? mi_dbl(phi) : NULL);
  power_end(&f, out, "Power of Dirichlet-Multinomial Mean Composition Test");
  return out;
}

const mi_fn_t FNS_POWER[] = {
  { "composition_power", run_composition_power, ARGS_COMPOSITION_POWER },
  { "permanova_power", run_permanova_power, ARGS_PERMANOVA_POWER },
  { "alpha_power", run_power, ARGS_POWER },
  { NULL, NULL, NULL }
};
