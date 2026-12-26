// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// alpha_power() by name: the closed forms' power, and the size that a power
// asks for (plans/core_call.md). Resampling a pilot draws random numbers, and
// is R's for now. Ported from mieco's own R code (MIT, the owner's):
// alpha_power(), power_sizes(), power_effect(), power_analytic(),
// power_solve() and the like, R/power.r, and match_alpha_test(),
// R/alpha_test.r. The distributions are dist_noncentral.c's.

#include "alpha_input.h"
#include "call.h"
#include "linalg.h"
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

static void check_seed (const mi_frame_t *f) {
  double v, lo = 0, hi = 0;
  for (int k = 0; MI_LIMITS[k].name; k++) if (strcmp(MI_LIMITS[k].name, "seed") == 0) { lo = MI_LIMITS[k].min; hi = MI_LIMITS[k].max; }
  if (!mi_one_number(mi_frame_value(f, "seed"), &v) || v < lo || v > hi || floor(v) != v)
    mi_input_error("seed", NULL, "`seed` must be an integer between %.0f and %.0f.", lo, hi);
}

static int cmp_text (const void *a, const void *b) {
  return strcmp(*(const char *const *) a, *(const char *const *) b);
}

// Whether `needle` is a whole name of a method of registry `reg`.
int mi_is_method (const char *reg, const char *needle) {
  for (int k = 0; MI_METHODS[k].id; k++) if (strcmp(MI_METHODS[k].div, reg) == 0 && mi_is_name(&MI_METHODS[k], needle)) return 1;
  return 0;
}

// match_alpha_test() and match_dist_test(): the test of `reg` that `x` names.
// `other`: what a name is that is none here, but of another wrapper, or NULL.
// mi_match_row(): of any wrapper (`other` may be NULL), whose argument is `arg`.
const char *mi_match_row (const mi_node *x, const char *arg, const char *reg, const char *(*other)(const char *needle)) {

  if (x->type != MI_T_STRING) mi_input_error(arg, NULL, "`%s` must be a character vector", arg);
  if (x->n != 1)              mi_input_error(arg, NULL, "`%s` must be length 1", arg);
  const char *test = x->v.s[0], *what;
  if (!test)                  mi_input_error(arg, NULL, "`%s` must not be NA", arg);
  int n = 0, first = 0;       // (A registry's rows are together.)
  while (strcmp(MI_METHODS[first].div, reg) != 0) first++;
  for (; MI_METHODS[first + n].id && strcmp(MI_METHODS[first + n].div, reg) == 0; n++) if (strcmp(MI_METHODS[first + n].id, test) == 0) return MI_METHODS[first + n].id;
  const char *needle = mi_letters(test, strlen(test));
  if (!*needle) mi_input_error(arg, NULL, "`%s` must contain alphabetic characters", arg);
  if (other && !mi_is_method(reg, needle) && (what = other(needle)) != NULL) mi_input_error(arg, NULL, "`%s = \"%s\"` is %s", arg, test, what);

  const char **ids  = (const char **) mi_alloc((size_t) n + 1, sizeof(char *)), *list = "";
  int          hits = mi_match_name(MI_METHODS + first, n, needle, reg, ids);
  if (hits == 1) return ids[0];
  int m = hits ? hits : n;
  if (!hits) for (int k = 0; k < n; k++) ids[k] = MI_METHODS[first + k].id;
  qsort(ids, (size_t) m, sizeof(char *), cmp_text);
  for (int k = 0; k < m; k++) list = mi_text("%s%s%s", list, k ? ", " : "", ids[k]);
  if (hits) mi_input_error(arg, NULL, "`%s = \"%s\"` matches multiple options: %s", arg, test, list);
  mi_input_error(arg, NULL, "`%s = \"%s\"` does not match any option: %s", arg, test, list);
}

const char *mi_match_test (const mi_node *x, const char *reg, const char *(*other)(const char *needle)) { return mi_match_row(x, "test", reg, other); }

static const char *no_alpha_test (const char *needle) {
  return mi_is_method("DIST_TESTS", needle) ? "a test of a distance matrix, not of alpha diversity values: use dist_test()."
    : mi_is_method("DA_TESTS", needle)      ? "a differential abundance test of a count table: use da_test()."
    : mi_is_method("COUNT_ORDS", needle)    ? "an ordination, not a test: use count_ord()."
    : mi_is_method("ORDINATIONS", needle)   ? "an ordination, not a test: use dist_ord()."
    : mi_is_metric_name(needle)             ? "a diversity metric, not a test: compute it with alpha_div(), then test the values with alpha_test()." : NULL;
}

static const char *match_test (const mi_node *x) { return mi_match_test(x, "ALPHA_TESTS", no_alpha_test); }


//======================================================
// The studies' sizes (power_sizes()): S rows, a column
// for each of the G groups.
//======================================================
typedef struct { int S, G, equal; double *n; } sizes_t;

static sizes_t read_sizes (const mi_node *x, const char *const *lev, int G) {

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
    if (N <= G) ok = 0;
  }
  if (!ok) mi_input_error("sizes", NULL, "Each study needs more samples in all than groups (%d), to leave residual degrees of freedom.", G);
  return s;
}

// The default grid: 10 whole numbers from 2 to `top`, evenly spaced, said.
static const mi_node *auto_sizes (mi_frame_t *f, double top, const char *why) {
  mi_node *v = mi_node_new(mi_result_pool(), MI_T_DOUBLE, 10);
  const char *line = "sizes = ";
  double by = (top - 2) / 9;
  v->n = 0;
  for (int k = 0; k < 10; k++) {
    double x = k < 9 ? 2 + k * by : top;
    x = floor(x + 0.5);
    if (v->n && v->v.d[v->n - 1] == x) continue;
    line = mi_text("%s%s%.0f", line, v->n ? ", " : "", x);
    v->v.d[v->n++] = x;
  }
  mi_say_chosen(f, "sizes", mi_text("%s: %s.", line, why), v);
  return v;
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
    double n;
    if (!given(x))
      mi_input_error("analytic", NULL, "Resampling (`analytic = FALSE`) needs the pilot's values `x`; an `effect_size` alone needs the closed form.");
    if (given(aim)) mi_input_error("power", NULL, "`power` (solving for the size) needs the closed form (`analytic = TRUE`).");
    if (given(own)) mi_input_error("effect_size", NULL, "`effect_size` is for the closed form: resampling uses the pilot's values.");
    if (!mi_one_number(mi_frame_value(&f, "n_draws"), &n) || !(n >= 1 && n <= 1e7) || floor(n) != n)
      mi_input_error("n_draws", NULL, "`n_draws` must be a whole number from 1 to 1e7.");
    mi_not_native(given(flag) ? "analytic" : "test", "mieco's core can't resample a pilot yet, which is how the power of `%s` is found: use R's mieco, or the closed form of "
                  "\"alpha_ttest\" (two groups) or \"alpha_lm\".", id);
  }

  // Effect sizes, by metric; and the size that a power asks for.
  int     n_es = m ? m : 1;
  double *es   = (double *) mi_alloc((size_t) n_es + 1, sizeof(double)), *req = (double *) mi_alloc((size_t) n_es + 1, sizeof(double));
  for (int j = 0; j < n_es; j++) es[j] = given(own) ? es_own : effect(in.x.x + (size_t) j * (size_t) in.x.n, in.g.code, in.x.n, G, two);
  for (int j = 0; j < n_es && given(aim); j++) req[j] = solve(es[j], G, alpha, target, two);

  if (mi_is_auto(sizes)) {
    double top = 3;
    for (int j = 0; j < n_es; j++) {
      double n = given(aim) ? req[j] : solve(es[j], G, alpha, 0.95, two);
      if (given(aim) && !mi_isfinite(n)) continue;
      if (mi_isnan(n) || n > top) top = mi_isnan(n) ? INFINITY : n;
    }
    if (!mi_isfinite(top)) top = 100;
    sizes = auto_sizes(&f, top, mi_text("to a power of %s", mi_format(given(aim) ? target : 0.95)));
  }
  sizes_t s = read_sizes(sizes, lev, G);

  // power_table(), of each metric.
  int       rows = s.S * n_es;
  mi_node  *out  = mi_df_new(rows), *power = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) rows), *total = mi_node_new(mi_result_pool(), MI_T_INTEGER, (size_t) rows),
           *none[2], *names;
  double   *n    = (double *) mi_alloc((size_t) G + 1, sizeof(double));
  for (int k = 0; k < 2; k++) none[k] = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) rows);
  for (int j = 0, r = 0; j < n_es; j++) for (int i = 0; i < s.S; i++, r++) {
    double N = 0;
    for (int g = 0; g < G; g++) N += n[g] = s.n[(size_t) i + (size_t) g * (size_t) s.S];
    total->v.i[r]   = (int) N;
    power->v.d[r]   = power_of(es[j], n, G, alpha, two);
    none[0]->v.d[r] = none[1]->v.d[r] = MI_NA_REAL;
  }
  if (m > 1) {
    mi_node *metric = mi_node_new(mi_result_pool(), MI_T_STRING, (size_t) rows);
    for (int r = 0; r < rows; r++) metric->v.s[r] = mi_pool_string(mi_result_pool(), in.x.metrics[r / s.S]);
    mi_df_add(out, "metric", metric);
  }
  for (int g = 0; g < (s.equal ? 1 : G); g++) {
    mi_node *size = mi_node_new(mi_result_pool(), MI_T_INTEGER, (size_t) rows);
    for (int r = 0; r < rows; r++) size->v.i[r] = (int) s.n[(size_t) (r % s.S) + (size_t) g * (size_t) s.S];
    // (Two groups of one name are two columns.)
    mi_df_add(out, s.equal ? "size" : mi_text("n_%d", g), size);
    names = mi_node_attr(out, "names");
    if (!s.equal) names->v.s[names->n - 1] = mi_pool_string(mi_result_pool(), mi_text("\r%d", g));
  }
  names = mi_node_attr(out, "names");
  size_t first = names->n - (s.equal ? 0 : (size_t) G);
  mi_df_add(out, "n_total", total);
  mi_df_add(out, "power",   power);
  mi_df_add(out, "lower",   none[0]);
  mi_df_add(out, "upper",   none[1]);
  names = mi_node_attr(out, "names");
  for (int g = 0; g < G && !s.equal; g++) names->v.s[first + (size_t) g] = mi_pool_string(mi_result_pool(), mi_text("n_%s", lev[g] ? lev[g] : "NA"));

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
  mi_set(out, "analytic",      given(flag) ? mi_result_node(flag) : mi_flag(1));
  mi_set(out, "alpha",         mi_dbl(alpha));
  mi_set(out, "n_draws",       mi_int(MI_NA_INT));
  mi_set(out, "conf_level",    mi_dbl(conf));
  mi_set(out, "effect_size",   sizes_of);
  mi_set(out, "effect_type",   mi_string(two ? "cohen_d" : "cohen_f"));
  if (given(aim)) {
    mi_set(out, "power_target",  mi_dbl(target));
    mi_set(out, "size_required", needed);
  }
  static const char *const KIND[] = { "power", NULL }, *const BASE[] = { "data.frame", NULL };
  mi_stamp_t stamp = { KIND, BASE, ttest ? "Power of Student's t-test" : "Power of One-Way ANOVA", NULL, NULL, NULL };
  mi_stamp(&f, out, &stamp);
  return out;
}

const mi_fn_t FNS_POWER[] = {
  { "alpha_power", run_power, ARGS_POWER },
  { NULL, NULL, NULL }
};
