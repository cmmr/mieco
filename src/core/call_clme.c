// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// alpha_clme(), the order-restricted trend test, by name (plans/core_call.md).
// Ported from mieco's own R code (MIT, the owner's): alpha_clme_fit() and
// clme_patterns(), R/alpha_clme.r. The model is lm_model.h's, and the fits and
// the bootstrap alpha_clme.c's, whose generator is the core's.

#include "lm_model.h"
#include "alpha_input.h"
#include "alpha_clme.h"
#include "linalg.h"
#include "stats.h"
#include "dist.h"
#include "two_sample.h"
#include "call.h"

static double *dbls (size_t n) { return (double *) mi_alloc(n + 1, sizeof(double)); }
static int    *ints (size_t n) { return (int *)    mi_alloc(n + 1, sizeof(int)); }


//======================================================
// The patterns (clme_patterns()): pairs of levels, the
// first of each at most the second.
//======================================================
enum { INCREASING, DECREASING, UMBRELLA, VALLEY, TREE, TREE_DECREASING, N_PATTERNS };
static const char *const PATTERNS[] = { "increasing", "decreasing", "umbrella", "valley", "tree", "tree_decreasing" };

typedef struct {
  const char           **levels;
  int                    K, n, cap;
  alpha_clme_pattern_t  *p;         // A and B by column, from 0.
  const char           **label;
} patterns_t;

static void add_pattern (patterns_t *t, const int *lo, const int *hi, int r, const int *blo, const int *bhi, int b, const char *label) {
  if (t->n == t->cap) {
    t->cap = 2 * t->cap + 8;
    alpha_clme_pattern_t *p = (alpha_clme_pattern_t *) mi_alloc((size_t) t->cap, sizeof(alpha_clme_pattern_t));
    const char          **l = (const char **) mi_alloc((size_t) t->cap, sizeof(char *));
    if (t->n) { memcpy(p, t->p, (size_t) t->n * sizeof(*p)); memcpy(l, t->label, (size_t) t->n * sizeof(*l)); }
    t->p     = p;
    t->label = l;
  }
  int *A = ints(2 * (size_t) r), *B = ints(2 * (size_t) b);
  for (int i = 0; i < r; i++) { A[i] = lo[i];  A[r + i] = hi[i]; }
  for (int i = 0; i < b; i++) { B[i] = blo[i]; B[b + i] = bhi[i]; }
  alpha_clme_pattern_t one = { r, A, b, B };
  t->p[t->n]       = one;
  t->label[t->n++] = label;
}

// A pattern by its name, of each node in `node`.
static void named_pattern (patterns_t *t, int kind, const char *name, const int *node, int n_node) {

  int K = t->K, *lo = ints((size_t) K), *hi = ints((size_t) K), *own = ints((size_t) K);
#define ADD(r, bl, bh, b, label) (kind & 1 ? add_pattern(t, hi, lo, r, bh, bl, b, label) : add_pattern(t, lo, hi, r, bl, bh, b, label))
  if (kind <= DECREASING) {
    const int first = 0, last = K - 1;
    for (int i = 0; i < K - 1; i++) { lo[i] = i; hi[i] = i + 1; }
    ADD(K - 1, &first, &last, 1, *name ? name : PATTERNS[kind]);
    return;
  }
  int bends = kind == UMBRELLA || kind == VALLEY;
  if (!n_node) {
    node = own;
    if (bends) for (int c = 1; c < K - 1; c++) own[n_node++] = c; else own[n_node++] = 0;
  }
  if (!n_node)
    mi_input_error("patterns", NULL, "An umbrella or valley needs a level between the first and the last: the term has %d levels. Give `nodes`, or use "
                   "\"increasing\" or \"decreasing\".", K);
  for (int k = 0; k < n_node; k++) {
    int         c     = node[k], r = 0, bl[2], bh[2], b = 0;
    const char *label = *name ? n_node > 1 ? mi_text("%s (%s)", name, t->levels[c]) : name : mi_text("%s (%s)", PATTERNS[kind], t->levels[c]);
    if (bends) {
      // Rises to the node, then falls.
      for (int i = 0; i < c; i++)         { lo[r] = i;     hi[r++] = i + 1; }
      for (int i = c; i < K - 1; i++)     { lo[r] = i + 1; hi[r++] = i; }
      if (c > 0)     { bl[b] = 0;     bh[b++] = c; }
      if (c < K - 1) { bl[b] = K - 1; bh[b++] = c; }
      ADD(r, bl, bh, b, label);
    }
    else {
      for (int i = 0; i < K; i++) if (i != c) { lo[r] = c; hi[r++] = i; }
      ADD(r, lo, hi, r, label);
    }
  }
#undef ADD
}

// ... and as a matrix: a row for each constraint, -1 for the lesser level and 1
// for the greater.
static void matrix_pattern (patterns_t *t, const mi_node *x, const char *name, int i) {

  const mi_node *dim = mi_node_attr(x, "dim"), *dn = mi_node_attr(x, "dimnames"), *cols = dn && dn->type == MI_T_LIST && dn->n == 2 ? dn->v.list[1] : NULL;
  int            R = mi_int_of(dim, 0), P = mi_int_of(dim, 1), ok = P == t->K && R >= 1, *at = ints((size_t) t->K), *lo = ints((size_t) R), *hi = ints((size_t) R);
  const double  *v = mi_doubles(x);
  for (int k = 0; k < t->K; k++) at[k] = k;
  if (ok && cols && cols->type == MI_T_STRING) {
    int *there, *back;
    if (!mi_match_names(t->levels, t->K, cols->v.s, P, &there) && !mi_match_names(cols->v.s, P, t->levels, t->K, &back)) at = there;
  }
  for (int r = 0; ok && r < R; r++) {
    int n = 0;
    lo[r] = hi[r] = -1;
    for (int k = 0; k < t->K; k++) {
      double c = v[(size_t) r + (size_t) R * (size_t) at[k]];
      n += c != 0;
      if (c == 1)  hi[r] = k;
      if (c == -1) lo[r] = k;
    }
    ok = n == 2 && lo[r] >= 0 && hi[r] >= 0;
  }
  if (!ok)
    mi_input_error("patterns", NULL, "A pattern given as a matrix needs a column per level of the term (%d), in its order, and rows that each hold one 1 "
                   "(the level constrained to be larger) and one -1 (the smaller), the rest 0.", t->K);
  add_pattern(t, lo, hi, R, lo, hi, R, *name ? name : mi_text("pattern%d", i + 1));
}

static int pattern_of (const char *s) {
  int k = 0;
  while (k < N_PATTERNS && (!s || strcmp(PATTERNS[k], s) != 0)) k++;
  return k < N_PATTERNS ? k : -1;
}

static int is_matrix (const mi_node *x) { const mi_node *dim = mi_node_attr(x, "dim"); return dim && dim->n == 2; }

static void read_patterns (const mi_frame_t *f, patterns_t *t) {

  static const char *const BAD = "`patterns` must be names (\"increasing\", \"decreasing\", \"umbrella\", \"valley\", \"tree\", \"tree_decreasing\"), a "
                                 "constraint matrix with a column per level of the term, or a list of these.";
  const mi_node *x = mi_frame_value(f, "patterns"), *nodes = mi_frame_value(f, "nodes"), *names = NULL;
  if (!x->n || (!is_matrix(x) && x->type != MI_T_STRING && x->type != MI_T_LIST)) mi_input_error("patterns", NULL, "%s", BAD);
  size_t          n    = is_matrix(x) ? 1 : x->n;
  const mi_node **item = (const mi_node **) mi_alloc(n, sizeof(mi_node *));
  if (!is_matrix(x)) names = mi_node_attr(x, "names");
  for (size_t i = 0; i < n; i++) item[i] = is_matrix(x) ? x : x->type == MI_T_LIST ? x->v.list[i] : mi_node_wrap(NULL, MI_T_STRING, x->v.s + i, 1);

  int K = t->K, *node = ints(nodes->n), n_node = 0, nodal = 0;
  if (nodes->type != MI_T_NULL) {
    int ok = nodes->n > 0 && (nodes->type == MI_T_STRING || mi_is_numeric(nodes));
    const double *v = nodes->type == MI_T_STRING ? NULL : mi_doubles(nodes);
    for (size_t k = 0; ok && k < nodes->n; k++) {
      int c = 0;
      if (v) c = v[k] >= 1 && v[k] <= K && floor(v[k]) == v[k] ? (int) v[k] - 1 : K;
      else while (c < K && !(nodes->v.s[k] && strcmp(t->levels[c], nodes->v.s[k]) == 0)) c++;
      ok = c < K;
      int j = 0;
      while (j < n_node && node[j] != c) j++;
      if (ok && j == n_node) node[n_node++] = c;
    }
    if (!ok) mi_input_error("nodes", NULL, "`nodes` must be levels of the term (%s) or their numbers, 1 to %d.", mi_name_list(t->levels, K), K);
  }
  for (size_t i = 0; i < n; i++) for (size_t k = 0; item[i]->type == MI_T_STRING && k < item[i]->n; k++) nodal |= pattern_of(item[i]->v.s[k]) >= UMBRELLA;
  if (n_node && !nodal) mi_input_error("nodes", NULL, "`nodes` is only used with the patterns \"umbrella\", \"valley\", \"tree\" and \"tree_decreasing\".");

  for (size_t i = 0; i < n; i++) {
    const char *name = names && names->type == MI_T_STRING && names->v.s[i] ? names->v.s[i] : "";
    if (item[i]->type == MI_T_STRING && item[i]->n == 1 && pattern_of(item[i]->v.s[0]) >= 0) named_pattern(t, pattern_of(item[i]->v.s[0]), name, node, n_node);
    else if (mi_is_numeric(item[i]) && is_matrix(item[i])) matrix_pattern(t, item[i], name, (int) i);
    else mi_input_error("patterns", NULL, "%s", BAD);
  }

  // make.unique(sep = " ")
  for (int k = 1; k < t->n; k++) for (int j = 0; j < k; j++) if (strcmp(t->label[j], t->label[k]) == 0) {
    const char *now;
    int         c = 0, i;
    do {
      now = mi_text("%s %d", t->label[j], ++c);
      for (i = 0; i < t->n && strcmp(t->label[i], now) != 0; i++);
    } while (i < t->n);
    t->label[k] = now;
    break;
  }
}


//======================================================
// alpha_clme().
//======================================================
static const mi_arg_t ARGS_CLME[] = {
  MI_ARG("x"), MI_ARG_NULL("formula"), MI_ARG_NULL("data"), MI_ARG_NULL("groups"), MI_ARG_NULL("term"), MI_ARG_CHOICES("patterns", "increasing decreasing"),
  MI_ARG_NULL("nodes"), MI_ARG_CHOICES("statistic", "williams lrt"), MI_ARG_LGL("var_equal", 1), MI_ARG_INT("n_bootstraps", 1000), MI_ARG_STR("p_adjust", "holm"),
  MI_ARG_DBL("conf_level", 0.95), MI_ARG_INT("seed", 0), MI_ARG_NULL("split"), MI_ARG_CHOICES("split_adjust", "all level"), MI_ARG_CPUS, MI_ARGS_END };

// A numeric term of more values than this was probably not meant as groups
// (CLME_MANY).
#define MANY 10

// The ordered term, `lm->groups`: the model's first when none was named (then
// *first is 1); and
// its levels, in their order (clme_levels()).
static const char **read_term (mi_lm_t *lm, int *n_levels, int *first) {

  static const char *const MSG = "`formula` must be a formula, such as `~ a + b`.";
  mi_formula_t      fo;
  mi_terms_t        t;
  mi_formula_opts_t own;
  mi_formula_err_t  err  = { 0 };
  mi_names_t        vars = { NULL, 0, 0 };
  mi_formula_own(&own, NULL, 0);
  int ok = !mi_formula_read(lm->formula, lm->data, MSG, &fo, &err) && !mi_formula_terms(&fo, lm->data, &own, &t, &err);
  if (ok) mi_terms_names(&t, &vars);
  *first = !lm->groups;
  if (!lm->groups) {
    if (!ok) mi_formula_raise(&err);
    lm->groups = t.n_terms ? mi_label_column(t.terms[0].label) : NULL;
    if (!lm->groups || !mi_lm_column(lm, lm->groups))
      mi_input_error("term", NULL, "`term` is required: the variable of `formula` whose levels are ordered, such as `term = \"dose\"`.");
  }
  const char *g = lm->groups, *code = mi_name_code(g);
  if (ok) {
    int main = 0, joint = 0;
    if (mi_names_find(&vars, g) < 0) mi_input_error("term", NULL, "`term` must be a variable of `formula`: `%s` is not.", g);
    for (int k = 0; k < t.n_terms; k++) {
      main |= strcmp(t.terms[k].label, code) == 0;
      for (int j = 0; j < t.terms[k].order; j++) joint += strcmp(t.vars[t.terms[k].var[j]].code, code) == 0;
    }
    if (!main) mi_input_error("formula", NULL, "`%s` must be a main effect of `formula`, as `~ %s + ...`.", g, code);
    if (joint > 1)
      mi_input_error("formula", NULL, "`%s` must not be in an interaction: its levels' means are what the order constrains. For an order within groups, "
                     "combine the variables into one factor and give `patterns` as a matrix.", g);
  }
  if (lm->rnd.found) mi_names_add(&vars, lm->rnd.group);
  for (int k = 0; k < vars.n; k++) {
    const mi_node *x = mi_lm_column(lm, vars.s[k]);
    if (x && mi_any_missing(x)) mi_class_error("mieco_na_error", "data", "Missing values (NA) in the variables of `formula`.");
  }

  const mi_node *x = mi_lm_column(lm, g);
  if (mi_node_inherits(x, "factor")) {
    const mi_node *lev = mi_node_attr(x, "levels");
    *n_levels = (int) lev->n;
    return lev->v.s;
  }
  if (!mi_is_numeric(x)) {
    const mi_node *cls  = mi_node_attr(x, "class");
    const char    *type = cls ? cls->v.s[0] : x->type == MI_T_STRING ? "character" : x->type == MI_T_LOGICAL ? "logical" : "list";
    mi_input_error("term", NULL, "`%s` must be a factor, whose levels are in the order to test, or numeric; it is %s. Make it a factor with its levels in "
                   "order, such as `factor(dose, levels = c(\"none\", \"low\", \"high\"))`.", g, type);
  }
  mi_factor_t f;
  mi_factor_read(x, g, &f);
  *n_levels = f.n_levels;
  return f.levels;
}

// The share of the bootstrap's values (`stride` apart) as large as `v`, but for
// rounding.
static double share (const double *boot, int B, size_t stride, double v) {
  double least = v - 1e-9 * fabs(v);
  int    n = 0, hit = 0;
  for (size_t b = 0; b < (size_t) B; b++) if (!mi_isnan(boot[b * stride])) { n++; hit += boot[b * stride] >= least; }
  return n ? (double) hit / n : NAN;
}

static mi_node *run_clme (const mi_node *args) {

  static const char *const X[] = { "x", NULL }, *const VARS[] = { "formula", "groups", NULL }, *const BASE[] = { "data.frame", NULL };
  mi_frame_t   f;
  mi_alpha_x_t x;
  mi_lm_t      lm;
  mi_frame_begin(&f, "alpha_clme", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  mi_lm_term(&f);

  mi_check_arg(&f, "cpus");
  int            seed      = (mi_check_arg(&f, "seed"), f.seed);
  double         conf      = mi_conf_level(&f), B_;
  int            var_equal = mi_flag_arg(&f, "var_equal"), williams;
  const mi_node *st        = mi_frame_value(&f, "statistic"), *all = NULL;
  int both = st->type == MI_T_STRING && st->n == 2 && !st->n_attr && st->v.s[0] && st->v.s[1] && !strcmp(st->v.s[0], "williams") && !strcmp(st->v.s[1], "lrt");
  int one  = st->type == MI_T_STRING && st->n == 1 && st->v.s[0];
  williams = both || (one && strcmp(st->v.s[0], "williams") == 0);
  if (!williams && !(one && strcmp(st->v.s[0], "lrt") == 0)) mi_input_error("statistic", NULL, "`statistic` must be 'williams' or 'lrt'.");
  if (!mi_one_number(mi_frame_value(&f, "n_bootstraps"), &B_) || floor(B_) != B_ || B_ < 1 || B_ > 1e5)
    mi_input_error("n_bootstraps", NULL, "`n_bootstraps` must be a whole number from 1 to 1e5.");
  int         B      = (int) B_;
  const char *method = mi_pairwise_method(&f, 1, 1);
  mi_na_rule(&f, X, VARS, 0);
  mi_alpha_values(&f, &x);
  mi_lm_formula(&f, 0, &lm);
  mi_lm_data(&f, x.samples, x.n, "`x`", "`formula = ~ dose + age` or `groups = \"dose\"`", &lm);

  // The ordered term.
  size_t       n = (size_t) x.n;
  int          K, M = x.m, n_empty = 0, first;
  const char **lev = read_term(&lm, &K, &first), *g = lm.groups;
  if (K < 2) mi_input_error("term", NULL, "`%s` needs at least two levels; it has %d.", g, K);
  int         *code, *count = ints((size_t) K);
  const char **empty = (const char **) mi_alloc((size_t) K, sizeof(char *));
  mi_match_names(mi_labels(mi_lm_column(&lm, g)), x.n, lev, K, &code);
  memset(count, 0, (size_t) K * sizeof(int));
  for (size_t i = 0; i < n; i++) count[code[i]]++;
  for (int k = 0; k < K; k++) if (!count[k]) empty[n_empty++] = lev[k];
  if (n_empty)
    mi_input_error("term", NULL, "Level%s %s of `%s` ha%s no samples: every level of the order needs some. Drop unused levels (droplevels()) first.",
                   n_empty > 1 ? "s" : "", mi_name_list(empty, n_empty), g, n_empty > 1 ? "ve" : "s");
  if (K > MANY && !mi_node_inherits(mi_lm_column(&lm, g), "factor"))
    mi_warning("`%s` has %d different values, and each of them is a group to put in order, which makes the bootstrap slow.%s For the trend of a number, "
               "use alpha_lm(); for fewer groups, cut().", g, K,
               first ? " It was taken as the first term of `formula`: name the variable whose groups have an order with `term`." : "");
  f.levels = mi_node_new(mi_result_pool(), MI_T_LIST, 1);
  mi_node_set(mi_result_pool(), f.levels, 0, g, mi_strings(lev, K));

  // The covariates' columns, without the term's and the intercept; and the
  // indicators of the term's levels before them.
  mi_factor_t gf = { x.n, code, K, lev, 0, NULL, -1 };
  mi_df_add((mi_node *) lm.data, g, mi_factor_node(&gf));
  mi_lm_design(&lm, "An order-restricted test", 0);
  const mi_design_t *d = &lm.d.x;
  double      *both_x = dbls(n * (size_t) (K + d->p)), *X2 = both_x + n * (size_t) K;
  const char **cov    = (const char **) mi_alloc((size_t) d->p + 1, sizeof(char *));
  int          p2     = 0;
  memset(both_x, 0, n * (size_t) K * sizeof(double));
  for (size_t i = 0; i < n; i++) both_x[i + n * (size_t) code[i]] = 1;
  for (int j = 0; j < d->p; j++) if (d->assign[j] && d->assign[j] != lm.d.term + 1) {
    memcpy(X2 + n * (size_t) p2, d->x + n * (size_t) j, n * sizeof(double));
    cov[p2++] = d->columns[j];
  }
  int     P = K + p2;
  la_qr_t q;
  la_qr_new(&q, both_x, x.n, P, 1e-7);
  if (q.rank < P)
    mi_input_error("formula", NULL, "The model's columns are not independent: a covariate is confounded with `%s`, or with another covariate.", g);

  // The random intercept; the residual variance's groups.
  mi_factor_t sub;
  int         Q = 0, *times = NULL;
  if (lm.rnd.found) {
    const char    *v  = lm.rnd.group;
    const mi_node *sv = mi_lm_column(&lm, v);
    if (!sv) mi_input_error("formula", NULL, "Not found in `data`: %s", mi_name_list(&v, 1));
    mi_factor_read(sv, v, &sub);
    int again = 0;
    Q     = sub.n_levels;
    times = ints((size_t) Q);
    memset(times, 0, (size_t) Q * sizeof(int));
    for (size_t i = 0; i < n; i++) again |= ++times[sub.code[i]] > 1;
    if (Q < 2 || !again)
      mi_input_error("formula", NULL, "The random intercept `(1 | %s)` needs at least two subjects, and a subject with more than one sample.", v);
  }
  for (int k = 0; k < K && !var_equal; k++) if (count[k] < 2)
    mi_input_error("var_equal", NULL, "With `var_equal = FALSE`, every level of `%s` needs at least two samples, to estimate its own residual variance.", g);

  patterns_t pt;
  memset(&pt, 0, sizeof(pt));
  pt.levels = lev;
  pt.K      = K;
  read_patterns(&f, &pt);


  //--------------------------------------------------------
  // Which metrics can be fitted: every level with a value
  // (two with var_equal = FALSE), more values than
  // coefficients, independent columns.
  //--------------------------------------------------------
  mi_alpha_missing(&x);
  int    *valid = ints((size_t) M), *used = ints((size_t) M);
  double *some  = dbls(n * (size_t) P), *offset = dbls((size_t) M);
  for (int j = 0; j < M; j++) {
    const double *y = x.x + (size_t) j * n;
    int    m = 0, good = 1, different = 0, *at = ints(n);
    double first = 0;
    for (size_t i = 0; i < n; i++) if (!mi_isnan(y[i])) {
      if (m) different |= y[i] != first; else first = y[i];
      at[m++] = (int) i;
    }
    used[j] = m;
    memset(count, 0, (size_t) K * sizeof(int));
    for (int i = 0; i < m; i++) count[code[at[i]]]++;
    for (int k = 0; k < K; k++) good &= count[k] >= (var_equal ? 1 : 2);
    good = good && m > P;
    if (good) {
      for (int c = 0; c < P; c++) for (int i = 0; i < m; i++) some[(size_t) i + (size_t) m * (size_t) c] = both_x[(size_t) at[i] + n * (size_t) c];
      la_qr_new(&q, some, m, P, 1e-7);
      good = q.rank == P && different;
    }
    if (good && Q) {
      int who = 0, again = 0;
      memset(times, 0, (size_t) Q * sizeof(int));
      for (int i = 0; i < m; i++) { int c = ++times[sub.code[at[i]]]; who += c == 1; again |= c > 1; }
      good = who >= 2 && again;
    }
    if (!good)
      mi_warning("Metric \"%s\" can't be fitted (too few samples left in a level, or a single value): its results are NaN.", x.metrics[j]);
    valid[j] = good;
  }

  int rmax = 1, kv = var_equal ? 1 : K;
  for (int t = 0; t < pt.n; t++) if (pt.p[t].r > rmax) rmax = pt.p[t].r;
  size_t MP = (size_t) M * (size_t) P, MB = (size_t) M * (size_t) B;
  alpha_clme_args_t   arg = { x.n, M, x.x, K, code, p2, X2, Q, Q ? sub.code : NULL, kv, var_equal ? NULL : code, pt.n, pt.p, williams, B, seed, NULL, valid, f.cpus };
  alpha_clme_result_t res = { dbls(MP), dbls(MP), dbls(MP), dbls(MP), dbls((size_t) M * (size_t) kv), dbls((size_t) M), dbls((size_t) M),
                              dbls((size_t) M * (size_t) pt.n), dbls((size_t) M * (size_t) rmax), ints((size_t) M), ints((size_t) M), dbls(MB), dbls(MB * (size_t) rmax),
                              ints((size_t) M) };
  alpha_clme(&arg, &res);


  //--------------------------------------------------------
  // The tables.
  //--------------------------------------------------------
  mi_pool *pool = mi_result_pool();
  mi_node *pattern = mi_node_new(pool, MI_T_STRING, (size_t) M), *metrics = mi_strings(x.metrics, M);
  double  *stat = dbls((size_t) M), *pval = dbls((size_t) M), z = mi_qnorm(1 - (1 - conf) / 2, 0, 1, 1, 0);
  int     *win  = ints((size_t) M), R = 0;
  for (int j = 0; j < M; j++) {
    valid[j] = valid[j] && res.ok[j];
    win[j]   = valid[j] ? res.winner[j] - 1 : 0;
    stat[j]  = valid[j] ? res.stat[j + M * win[j]] : NAN;
    pval[j]  = valid[j] ? share(res.boot_stat + j, B, (size_t) M, stat[j]) : NAN;
    pattern->v.s[j] = valid[j] ? mi_pool_string(pool, pt.label[win[j]]) : NULL;
    R += pt.p[win[j]].r;
  }
  mi_node *out = mi_df_new(M);
  mi_df_add(out, "metric",  metrics);
  mi_df_add(out, "pattern", pattern);
  mi_df_add(out, williams ? "w" : "lrt", mi_dbls(stat, M));
  mi_df_add(out, "p_value", mi_dbls(pval, M));

  // By metric, then coefficient `from` .. `from` + `each`, of an M x P matrix.
#define BY_METRIC(name, expr, from, each) do { \
    double *v = dbls((size_t) (M * (each))); \
    for (int j = 0, k = 0; j < M; j++) for (int c = (from); c < (from) + (each); c++, k++) { size_t a = (size_t) j + (size_t) M * (size_t) c; v[k] = (expr); } \
    mi_df_add(tab, name, mi_dbls(v, M * (each))); } while (0)
#define LABELS(name, strings, by, each) do { \
    mi_node *s = mi_node_new(pool, MI_T_STRING, (size_t) (M * (each))), *of = (strings); \
    for (int j = 0, k = 0; j < M; j++) for (int c = 0; c < (each); c++, k++) s->v.s[k] = of->v.s[(by) ? j : c]; \
    mi_df_add(tab, name, s); } while (0)
  mi_node *tab = mi_df_new(M * K), *means = tab, *coef = NULL;
  LABELS("metric", metrics, 1, K);
  LABELS("group", mi_strings(lev, K), 0, K);
  BY_METRIC("estimate",      res.theta[a], 0, K);
  BY_METRIC("unconstrained", res.unconstrained[a], 0, K);
  BY_METRIC("null",          res.null[a], 0, K);
  BY_METRIC("se",            res.se[a], 0, K);
  BY_METRIC("ci_lower",      res.theta[a] - z * res.se[a], 0, K);
  BY_METRIC("ci_upper",      res.theta[a] + z * res.se[a], 0, K);

  // The covariates' estimates, and what they add to the means at the
  // covariates' averages.
  if (p2) {
    coef = tab = mi_df_new(M * p2);
    LABELS("metric", metrics, 1, p2);
    LABELS("covariate", mi_strings(cov, p2), 0, p2);
    BY_METRIC("estimate", res.theta[a], K, p2);
    BY_METRIC("se",       res.se[a], K, p2);
    double *v = dbls(n), *part = dbls((size_t) p2);
    for (int j = 0; j < M; j++) {
      for (int c = 0; c < p2; c++) {
        int m = 0;
        for (size_t i = 0; i < n; i++) if (!mi_isnan(x.x[(size_t) j * n + i])) v[m++] = X2[i + n * (size_t) c];
        part[c] = mi_mean(v, (size_t) m, 0) * res.theta[j + M * (K + c)];
      }
      offset[j] = mi_sum(part, (size_t) p2, 0);
    }
  }
#undef BY_METRIC
#undef LABELS

  // The winning pattern's individual tests.
  mi_node *cons = mi_df_new(R), *who = mi_node_new(pool, MI_T_STRING, (size_t) R), *what = mi_node_new(pool, MI_T_STRING, (size_t) R);
  double  *v[4];
  int     *by = ints((size_t) R), *same;
  for (int k = 0; k < 4; k++) v[k] = dbls((size_t) R);
  mi_match_names(x.metrics, M, x.metrics, M, &same);
  for (int j = 0, k = 0; j < M; j++) {
    const alpha_clme_pattern_t *p = &pt.p[win[j]];
    for (int i = 0; i < p->r; i++, k++) {
      int lo = p->A[i], hi = p->A[p->r + i];
      who->v.s[k]  = metrics->v.s[j];
      what->v.s[k] = mi_pool_string(pool, mi_text("%s - %s", lev[hi], lev[lo]));
      v[0][k] = res.theta[j + M * hi] - res.theta[j + M * lo];
      v[1][k] = valid[j] ? res.ind[j + M * i] : NAN;
      v[2][k] = valid[j] ? share(res.boot_ind + (size_t) j + MB * (size_t) i, B, (size_t) M, v[1][k]) : NAN;
      by[k]   = same[j];
    }
  }
  mi_adjust_by(v[2], by, R, method, v[3]);
  mi_df_add(cons, "metric",     who);
  mi_df_add(cons, "contrast",   what);
  mi_df_add(cons, "estimate",   mi_dbls(v[0], R));
  mi_df_add(cons, "w",          mi_dbls(v[1], R));
  mi_df_add(cons, "p_value",    mi_dbls(v[2], R));
  mi_df_add(cons, "p_adjusted", mi_dbls(v[3], R));

  all = mi_node_new(pool, MI_T_LIST, (size_t) pt.n);
  for (int t = 0; t < pt.n; t++) {
    int      r = pt.p[t].r;
    mi_node *C = mi_matrix(NULL, r, K, NULL, mi_strings(lev, K));
    for (int i = 0; i < r; i++) { C->v.d[i + r * pt.p[t].A[i]] = -1; C->v.d[i + r * pt.p[t].A[r + i]] = 1; }
    mi_node_set(pool, (mi_node *) all, (size_t) t, pt.label[t], C);
  }
#define NAMED(v) mi_named_dbls(v, M, x.metrics)
#define SET(name, value) mi_set(out, name, value)
  SET("method",        mi_string(f.fn));
  SET("n_samples",     mi_int(x.n));
  SET("formula",       mi_lm_formula_node(&lm));
  SET("term",          mi_string(g));
  SET("statistic",     one ? mi_result_node(st) : mi_string("williams"));
  SET("patterns",      (mi_node *) all);
  SET("n_bootstraps",  mi_int(B));
  SET("p_value_bound", mi_dbl(1 / B_));
  SET("seed",          mi_int(seed));
  SET("p_adjust",      mi_string(method));
  SET("conf_level",    mi_dbl(conf));
  SET("var_equal",     var_equal ? NULL : mi_flag(0));
  SET("means",         means);
  SET("constraints",   cons);
  SET("coef",          coef);
  SET("n",             mi_named_ints(used, M, x.metrics));
  SET("resid_var",     var_equal ? NAMED(res.ssq) : mi_matrix(res.ssq, M, K, metrics, mi_strings(lev, K)));
  SET("random",        lm.rnd.found ? mi_string(lm.rnd.group) : NULL);
  SET("random_var",    Q ? NAMED(res.tsq) : NULL);
  SET("n_iters",       mi_named_ints(res.iterations, M, x.metrics));
  SET("values",        mi_list(4, "x", mi_matrix(x.x, x.n, M, NULL, mi_strings(x.metrics, M)), "groups", mi_factor_node(&gf), "name", mi_string(g),
                               "offset", p2 ? NAMED(offset) : NULL));
#undef NAMED
#undef SET
  const char *kind[] = { f.fn, "alpha_test", NULL }, *plots[] = { "box", NULL };
  mi_stamp_t s = { kind, BASE, NULL, mi_alpha_title("Order-Restricted Trend Test (CLME)", x.metrics, M), plots, NULL };
  mi_stamp(&f, out, &s);
  return out;
}


const mi_fn_t FNS_CLME[] = {
  { "alpha_clme", run_clme, ARGS_CLME },
  { NULL, NULL, NULL }
};
