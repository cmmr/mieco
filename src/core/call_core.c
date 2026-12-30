// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Which features the samples share, by name (plans/core_call.md). Ported from
// mieco's own R code (MIT, the owner's): core_features() and core_abundance(),
// R/core_features.r; core_occupancy(), R/core_occupancy.r; abundance_classes(),
// R/abundance_classes.r; shared_features(), R/shared_features.r; and the rule
// that they read `detection` and `prevalence` by, R/feature_rule.r. The numbers
// are feature_prevalence.c's and core_occupancy.c's.

#include "eco.h"
#include "call.h"
#include "call_tables.h"
#include "composition_barplot.h"
#include "core_occupancy.h"
#include "da_tests.h"
#include "feature_prevalence.h"
#include "normalize.h"
#include "stats.h"

static const char *const FRAME[] = { "data.frame", NULL };

static double *dbls (size_t n) { return (double *) mi_alloc(n + 1, sizeof(double)); }
static int    *ints (size_t n) { return (int *)    mi_alloc(n + 1, sizeof(int)); }


//======================================================
// The rule (R/feature_rule.r).
//======================================================
static int share (double x) { return x > 0 && x < 1; }

typedef struct { int n; double *v; } grid_t;

static int cmp_double (const void *a, const void *b) {
  double x = *(const double *) a, y = *(const double *) b;
  return (x > y) - (x < y);
}

// sort(unique(c(x, more)))
static grid_t sorted (const grid_t *x, double more) {
  grid_t g = { 0, dbls((size_t) x->n + 1) };
  double *all = dbls((size_t) x->n + 1);
  if (x->n) memcpy(all, x->v, (size_t) x->n * sizeof(double));
  all[x->n] = more;
  qsort(all, (size_t) x->n + 1, sizeof(double), cmp_double);
  for (int k = 0; k <= x->n; k++) if (!k || all[k] != g.v[g.n - 1]) g.v[g.n++] = all[k];
  return g;
}

static int place (const grid_t *g, double x) {
  int k = 0;
  while (k < g->n && g->v[k] != x) k++;
  return k;
}

// fr_detection() and fr_prevalence(), of a number, or (`grid`) of several.
static grid_t limits (const mi_frame_t *f, const char *arg, int detection, int grid) {
  const mi_node *x  = mi_frame_value(f, arg);
  const double  *v  = mi_is_numeric(x) ? mi_doubles(x) : NULL;
  int            ok = v && !mi_node_attr(x, "dim") && x->n >= 1 && (grid || x->n == 1), shares = 0, counts = 0;
  for (size_t k = 0; ok && k < x->n; k++) {
    ok = v[k] >= 0 && (detection ? mi_isfinite(v[k]) : v[k] < 1 || isinf(v[k]) || floor(v[k]) == v[k]);
    shares |= share(v[k]);
    counts |= v[k] >= 1;
  }
  const char *what = grid ? "NULL or numbers" : "a single number";
  if (!ok && detection)
    mi_input_error(arg, NULL, "`%s` must be %s of at least 0: 0 (any non-zero value), a fraction below 1 (a share of each sample's total), or 1 or more "
                   "(in the table's units).", arg, what);
  if (!ok)
    mi_input_error(arg, NULL, "`%s` must be %s of at least 0: a fraction below 1 (a share of the samples), a whole number of samples (1 or more), or Inf "
                   "(every sample).", arg, what);
  if (detection && shares && counts)
    mi_input_error(arg, NULL, "`%s` mixes fractions below 1 (shares of each sample's total) with values of 1 or more (in the table's units): give one kind "
                   "(0 may go with either).", arg);
  grid_t g = { (int) x->n, dbls(x->n) };
  memcpy(g.v, v, x->n * sizeof(double));
  return g;
}

// fr_need(): how many of n samples the prevalence p asks for.
static double need (double p, double n) {
  if (isinf(p)) return n;
  if (!share(p)) return p;
  double k = ceil(p * n - 1e-9 * (n > 1 ? n : 1));
  return k > 1 ? k : 1;
}


//======================================================
// The input (core_input()), and one pass over the table
// (core_kernel()).
//======================================================
typedef struct {
  mi_dims_t          d;
  const char *const *labels, *const *features;
  int                grouped, G, n_na, by_count;   // by_count: the limits are in the table's units.
  const char       **lev;
  int               *code, *code0;                 // Each sample's group, or -1; code0: with the empty samples.
  double             detection, prevalence;
  grid_t             detections, prevalences;
} core_t;

typedef struct { int *n_g, *present; double *sum, *median, *max, *quant; } pass_t;   // By group, feature (and limit).

static void table_as (const mi_frame_t *f, int norm, da_table_t *tab) {
  init_n_ptrs(10);
  da_table_set(mi_table_matrix(&f->counts, f->margin), norm, 0, f->cpus, tab);
  free_all();
}

// The samples of each group with each feature above, or at least, each limit.
static pass_t one_pass (const mi_frame_t *f, const core_t *c, int norm, const grid_t *lim, const double *probs, int Q) {
  size_t     G = (size_t) c->G, N = G * (size_t) c->d.p;
  pass_t     p = { ints(G), ints(N * (size_t) lim->n), dbls(N), dbls(N), dbls(N), dbls(N * (size_t) Q) };
  da_table_t tab;
  double    *cut = dbls((size_t) lim->n);
  for (int k = 0; k < lim->n; k++) cut[k] = lim->v[k] > 0 ? nextafter(lim->v[k], 0) : 0;
  table_as(f, norm, &tab);
  feature_prevalence(&tab, c->code, c->G, cut, lim->n, probs, Q, f->cpus, p.n_g, p.present, p.sum, p.median, p.max, p.quant);
  return p;
}

static pass_t kernel (const mi_frame_t *f, const core_t *c, const grid_t *lim, const double *probs, int Q, int sums) {
  static const double ZERO[] = { 0 };
  grid_t none = { 1, (double *) ZERO };
  pass_t p = one_pass(f, c, c->by_count ? NORM_NONE : NORM_PERCENT, lim, probs, c->by_count ? 0 : Q);
  if (sums && c->by_count) {
    pass_t s = one_pass(f, c, NORM_PERCENT, &none, probs, Q);
    p.sum = s.sum; p.median = s.median; p.max = s.max; p.quant = s.quant;
  }
  return p;
}

// `reads`: the function has `detection` and `prevalence`; `grids`: and grids of them.
static void core_input (mi_frame_t *f, int reads, int grids, core_t *c) {

  static const char *const COUNTS[] = { "counts", NULL }, *const GROUPS[] = { "groups", NULL };
  memset(c, 0, sizeof(*c));
  mi_check_arg(f, "counts");
  mi_check_arg(f, "margin");
  const mi_node *all  = mi_frame_value(f, "counts");
  const char    *kept = mi_na_rule(f, COUNTS, GROUPS, 0);
  if (kept) {
    mi_table_t was;
    mi_table_read(all, &was);
    int n = f->margin == 1 ? was.n_rows : was.n_cols;
    for (int i = 0; i < n; i++) c->n_na += !kept[i];
    mi_check_arg(f, "counts");
    mi_check_arg(f, "margin");
  }
  mi_check_arg(f, "cpus");
  mi_check_values(f, MI_V_NUMERIC | MI_V_FINITE | MI_V_NONNEG | MI_V_SUMMED);

  c->detection  = reads ? limits(f, "detection", 1, 0).v[0] : 0;
  c->prevalence = reads ? limits(f, "prevalence", 0, 0).v[0] : 0.5;
  int given = grids && mi_frame_value(f, "detections")->type != MI_T_NULL, shares = share(c->detection), counts = c->detection >= 1;
  c->detections = (grid_t) { 0, NULL };
  if (given) c->detections = limits(f, "detections", 1, 1);
  for (int k = 0; k < c->detections.n; k++) { shares |= share(c->detections.v[k]); counts |= c->detections.v[k] >= 1; }
  if (shares && counts)
    mi_input_error("detections", NULL, "`detection` and `detections` must be of one kind: fractions below 1 (shares of each sample's total) or values of 1 or "
                   "more (in the table's units); 0 goes with either.");
  if (grids && mi_frame_value(f, "prevalences")->type != MI_T_NULL) c->prevalences = limits(f, "prevalences", 0, 1);
  else if (grids) {
    c->prevalences = (grid_t) { 10, dbls(10) };
    for (int k = 0; k < 10; k++) c->prevalences.v[k] = 0.5 + k * 0.05;
  }
  c->prevalences = sorted(&c->prevalences, c->prevalence);
  c->by_count    = counts;

  // The groups; the samples without counts are left out.
  mi_dims_read(f, &c->d);
  int       n = c->d.n;
  char     *empty;
  mi_rows_t rows;
  c->labels   = c->d.samples ? c->d.samples->v.s : NULL;
  c->features = mi_names_or_numbers(c->d.features, c->d.p);
  c->grouped  = mi_frame_value(f, "groups") && mi_frame_value(f, "groups")->type != MI_T_NULL;
  c->G        = 1;
  c->code     = ints((size_t) n);
  c->code0    = ints((size_t) n);
  memset(c->code0, 0, ((size_t) n + 1) * sizeof(int));
  mi_rows_read(f, c->labels, n, &rows);
  if (c->grouped) {
    mi_factor_t g;
    mi_groups_of(f, "groups", &rows, c->labels, n, NULL, &g);
    c->code0 = g.code;
    c->lev   = g.levels;
    c->G     = g.n_levels;
  }
  mi_empty_samples_out(f, n, c->labels, c->code0, 1, &empty);
  for (int i = 0; i < n; i++) c->code[i] = empty[i] ? -1 : c->code0[i];

  // By default 0, then 19 values log-spaced from 0.001 (or 1) to the largest.
  if (grids && !given) {
    int    part = c->detection < 1;
    double top  = 0, low = part ? 0.001 : 1;
    init_n_ptrs(10);
    ecomatrix_t *em = mi_table_matrix(&f->counts, f->margin);
    if (part) normalize(em, NORM_PERCENT, f->cpus, 0, NULL);
    for (int i = 0; i < n; i++) if (c->code[i] >= 0)
      for (int k = em->pos_vec[i]; k < em->pos_vec[i + 1]; k++) if (em->val_vec[k] > top) top = em->val_vec[k];
    free_all();
    if (part && top >= 1) top = nextafter(1, 0);
    c->detections = (grid_t) { 1, dbls(20) };
    c->detections.v[0] = 0;
    if (top > low) {
      double a = log10(low), b = log10(top), by = (b - a) / 18;
      c->detections.n     = 20;
      c->detections.v[1]  = low;
      c->detections.v[19] = top;
      for (int k = 1; k < 18; k++) c->detections.v[k + 1] = mi_fprec(pow(10, a + k * by), 10);
    }
  }
  c->detections = sorted(&c->detections, c->detection);
}

static mi_node *by_group (const core_t *c, mi_node *x) {
  if (c->grouped) mi_set(x, "names", mi_strings(c->lev, c->G));
  return x;
}

// The samples left out: without counts, and without a group.
static mi_node *left_out (const core_t *c) {
  int m = c->n_na;
  for (int i = 0; i < c->d.n; i++) m += c->code[i] < 0;
  return mi_int(m);
}

// A column of each row's group.
static mi_node *group_column (const core_t *c, const int *group, int n) {
  mi_factor_t g = { n, (int *) group, c->G, c->lev, 0, NULL, -1 };
  return mi_factor_node(&g);
}


//======================================================
// core_features() and core_abundance() (core_compute()).
//======================================================
static mi_node *core_compute (mi_frame_t *f, int grids) {

  static const double PROBS[] = { 0.02, 0.09, 0.25, 0.5, 0.75, 0.91, 0.98 };
  static const char *const NAMES[] = { "2%", "9%", "25%", "50%", "75%", "91%", "98%", NULL };
  enum { Q = 7 };
  core_t c;
  core_input(f, 1, grids, &c);
  grid_t one = { 0, NULL }, lim = grids ? sorted(&c.detections, 0) : sorted(&one, c.detection);
  if (!grids) lim = sorted(&lim, 0);
  pass_t p   = kernel(f, &c, &lim, PROBS, grids ? Q : 0, grids);
  size_t G   = (size_t) c.G, D = (size_t) c.d.p, N = G * D;
  int    n   = c.d.n, *np = p.present + N * (size_t) place(&lim, c.detection), *nz = p.present + N * (size_t) place(&lim, 0);
#define CORE(k, j) (np[(size_t) (k) + G * (size_t) (j)] >= need(c.prevalence, p.n_g[k]))

  // Each sample's share of its own group's core.
  double *cab = dbls((size_t) n), *part = dbls((size_t) n);
  int    *seg = ints(D), *who = ints((size_t) n);
  for (int i = 0; i < n; i++) cab[i] = MI_NA_REAL;
  for (int k = 0; k < c.G; k++) {
    int m = 0, any = 0;
    for (int i = 0; i < n; i++) if (c.code[i] == k) who[m++] = i;
    for (size_t j = 0; j < D; j++) { int is = CORE(k, j); any |= is; seg[j] = is ? 0 : -1; }
    if (m && any) {
      init_n_ptrs(20);
      comp_bar_segments(mi_table_matrix(&f->counts, f->margin), seg, 1, -1, who, m, NULL, 0, 0, f->cpus, part, NULL);
      free_all();
    }
    for (int i = 0; i < m; i++) cab[who[i]] = any ? part[i] : 0;
  }
  mi_node *shares = mi_numbers(cab, n, c.d.samples);
  if (!grids) {
    static const char *const KIND[] = { "core_abundance", "alpha", NULL }, *const BASE[] = { NULL };
    mi_set(shares, "method", mi_string(f->fn));
    mi_new_mieco(f, shares, KIND, "Core Abundance", NULL, BASE);
    return shares;
  }

  // One row per group and present feature: the core first, by prevalence, then
  // by abundance.
  size_t       rows = 0, T = (size_t) c.detections.n;
  for (size_t k = 0; k < N; k++) rows += nz[k] > 0;
  const char **feature = (const char **) mi_alloc(rows + 1, sizeof(char *));
  int         *group = ints(rows), *n_present = ints(rows), *at = ints(rows), *ord = ints(D), *work = ints(D), *absent = ints(G);
  double      *prev = dbls(rows), *mean = dbls(rows), *median = dbls(rows), *keys = dbls(3 * D), *quant = dbls(rows * Q);
  mi_node     *is_core = mi_node_new(mi_result_pool(), MI_T_LOGICAL, rows), *grid = mi_node_new(mi_result_pool(), MI_T_INTEGER, rows * T);
  size_t       r = 0;
  for (size_t k = 0; k < G; k++) {
    int m = 0;
    for (size_t j = 0; j < D; j++) if (nz[k + G * j] > 0) {
      at[r + (size_t) m] = (int) j;
      keys[m]            = !CORE(k, j);
      keys[D + (size_t) m]     = -((double) np[k + G * j] / p.n_g[k]);
      keys[2 * D + (size_t) m] = -(p.sum[k + G * j] / p.n_g[k]);
      m++;
    }
    absent[k] = (int) D - m;
    const mi_key_t by[] = { { keys, NULL, 0 }, { keys + D, NULL, 0 }, { keys + 2 * D, NULL, 0 } };
    mi_order(by, 3, m, ord, work);
    for (int i = 0; i < m; i++) work[i] = at[r + (size_t) ord[i]];
    for (int i = 0; i < m; i++, r++) {
      size_t j = (size_t) work[i], cell = k + G * j;
      feature[r]   = c.features[j];
      group[r]     = (int) k;
      n_present[r] = np[cell];
      prev[r]      = (double) np[cell] / p.n_g[k];
      mean[r]      = p.sum[cell] / p.n_g[k];
      median[r]    = p.median[cell];
      is_core->v.i[r] = CORE(k, j);
      for (size_t q = 0; q < Q; q++) quant[r + rows * q] = p.quant[cell + N * q];
      for (size_t t = 0; t < T; t++) grid->v.i[r + rows * t] = p.present[cell + N * (size_t) place(&lim, c.detections.v[t])];
    }
  }
  int      m   = (int) rows, dim[] = { m, (int) T };
  mi_node *out = mi_df_new(m), *sizes = mi_node_new(mi_result_pool(), MI_T_LIST, G);
  if (c.grouped) mi_df_add(out, "group", group_column(&c, group, m));
  mi_df_add(out, "feature",          mi_strings(feature, m));
  mi_df_add(out, "n_present",        mi_ints(n_present, m));
  mi_df_add(out, "prevalence",       mi_numbers(prev, m, NULL));
  mi_df_add(out, "mean_abundance",   mi_numbers(mean, m, NULL));
  mi_df_add(out, "median_abundance", mi_numbers(median, m, NULL));
  mi_df_add(out, "core",             is_core);
  mi_set(grid, "dim", mi_ints(dim, 2));

  // How many features are core at each detection and prevalence.
  mi_node *own = mi_node_new(mi_result_pool(), MI_T_LIST, G);
  for (size_t k = 0; k < G; k++) {
    int      size[] = { (int) T, c.prevalences.n };
    mi_node *s = mi_node_new(mi_result_pool(), MI_T_INTEGER, T * (size_t) size[1]);
    for (size_t t = 0; t < T; t++) for (int v = 0; v < size[1]; v++) {
      const int *has = p.present + N * (size_t) place(&lim, c.detections.v[t]) + k;
      double     asks = need(c.prevalences.v[v], p.n_g[k]);
      int        many = 0;
      for (size_t j = 0; j < D; j++) many += has[G * j] >= asks;
      s->v.i[t + T * (size_t) v] = many;
    }
    mi_set(s, "dim", mi_ints(size, 2));
    sizes->v.list[k] = s;
    m = 0;
    for (int i = 0; i < n; i++) if (c.code0[i] == (int) k) who[m++] = i;
    own->v.list[k] = mi_take(shares, who, m);
  }
  static const char *const KIND[] = { "core_features", "features", NULL }, *const PLOTS[] = { "groups", "detection", "curve", "scatter", NULL };
  mi_set(out, "method",         mi_string(f->fn));
  mi_set(out, "detection",      mi_dbl(c.detection));
  mi_set(out, "prevalence",     mi_dbl(c.prevalence));
  mi_set(out, "n_samples",      by_group(&c, mi_ints(p.n_g, c.G)));
  mi_set(out, "n_absent",       by_group(&c, mi_ints(absent, c.G)));
  mi_set(out, "n_left_out",     left_out(&c));
  mi_set(out, "core_abundance", c.grouped ? by_group(&c, own) : shares);
  mi_set(out, "quantiles",      mi_matrix(quant, (int) rows, Q, NULL, mi_words(NAMES)));
  mi_set(out, "detections",     mi_numbers(c.detections.v, c.detections.n, NULL));
  mi_set(out, "prevalences",    mi_numbers(c.prevalences.v, c.prevalences.n, NULL));
  mi_set(out, "n_present_grid", grid);
  mi_set(out, "core_sizes",     c.grouped ? by_group(&c, sizes) : sizes->v.list[0]);
  mi_stamp_t s = { KIND, FRAME, "Core features", NULL, PLOTS + !c.grouped, "percent" };
  mi_stamp(f, out, &s);
  return out;
#undef CORE
}

static mi_node *run_core_features (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "core_features", args);
  if (mi_frame_value(&f, "split")->type != MI_T_NULL) return mi_split_run(&f);
  return core_compute(&f, 1);
}

static mi_node *run_core_abundance (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "core_abundance", args);
  return core_compute(&f, 0);
}

// A choice by its start, in any case (pmatch()): from 0, or -1.
static int partial (const mi_node *x, const char *const *choices) {
  int hit = -1;
  if (x->type != MI_T_STRING || x->n != 1 || !x->v.s[0]) return -1;
  for (int k = 0; choices[k]; k++) if (mi_starts(x->v.s[0], choices[k])) hit = k;
  return hit;
}


//======================================================
// abundance_classes() (ac_compute()).
//======================================================
static mi_node *run_abundance_classes (const mi_node *args) {

  static const char *const RULES[]   = { "all_samples", "mean", NULL };
  static const char *const CLASSES[] = { "AAT", "ART", "MT", "CRT", "CAT", "CRAT" }, *const POOLED[] = { "abundant", "moderate", "rare" };
  static const int         POOL[]    = { 0, 2, 1, 2, 0, 0 };
  static const char *const KIND[]    = { "abundance_classes", "features", NULL };
  mi_frame_t f;
  core_t     c;
  mi_frame_begin(&f, "abundance_classes", args);
  if (mi_frame_value(&f, "split")->type != MI_T_NULL) return mi_split_run(&f);
  core_input(&f, 0, 0, &c);
  double abundant, rare;
  if (!mi_one_number(mi_frame_value(&f, "abundant"), &abundant) || !share(abundant)) mi_input_error("abundant", NULL, "`abundant` must be a single number between 0 and 1.");
  if (!mi_one_number(mi_frame_value(&f, "rare"), &rare) || !share(rare) || rare < 2.2250738585072014e-308) mi_input_error("rare", NULL, "`rare` must be a single number between 0 and 1.");
  if (rare >= abundant) mi_input_error("rare", NULL, "`rare` (%s) must be below `abundant` (%s).", mi_as_character(rare), mi_as_character(abundant));
  int rule = partial(mi_frame_value(&f, "rule"), RULES);
  if (rule < 0) mi_input_error("rule", NULL, "`rule` must be \"all_samples\" or \"mean\".");

  static const double LEAST[] = { 0 };
  double  v[] = { 0, rare, abundant };
  grid_t  lim = { 3, v };
  pass_t  p   = one_pass(&f, &c, NORM_PERCENT, &lim, LEAST, 1);
  size_t  G = (size_t) c.G, D = (size_t) c.d.p, N = G * D;
  int    *group = ints(N), *cls = ints(N), *pool = ints(N), *seen = ints(N), *many = ints(N), *few = ints(N);
  double *low = dbls(N), *top = dbls(N), *mean = dbls(N);
  const char **feature = (const char **) mi_alloc(N + 1, sizeof(char *));
  for (size_t k = 0, r = 0; k < G; k++) for (size_t j = 0; j < D; j++, r++) {
    size_t at = k + G * j;
    int    ng = p.n_g[k], ge_r = p.present[at + N], ge_a = p.present[at + 2 * N];
    feature[r] = c.features[j];
    group[r]   = (int) k;
    seen[r]    = p.present[at];
    many[r]    = ge_a;
    few[r]     = ng - ge_r;
    low[r]     = ng ? p.quant[at] : MI_NA_REAL;
    top[r]     = ng ? p.max[at] : MI_NA_REAL;
    mean[r]    = ng ? p.sum[at] / ng : MI_NA_REAL;
    cls[r]     = ge_a == ng ? 0 : !ge_r ? 1 : ge_r < ng && ge_a ? 5 : ge_r < ng ? 3 : ge_a ? 4 : 2;
    pool[r]    = rule ? (mean[r] >= abundant ? 0 : mean[r] < rare ? 2 : 1) : POOL[cls[r]];
    if (!seen[r]) cls[r] = pool[r] = -1;
  }
  int         n   = (int) N;
  mi_node    *out = mi_df_new(n);
  mi_factor_t by_class = { n, cls, 6, (const char **) CLASSES, 0, NULL, -1 }, by_pool = { n, pool, 3, (const char **) POOLED, 0, NULL, -1 };
  if (c.grouped) mi_df_add(out, "group", group_column(&c, group, n));
  mi_df_add(out, "feature", mi_strings(feature, n));
  if (!rule) mi_df_add(out, "class", mi_factor_node(&by_class));
  mi_df_add(out, "pooled",     mi_factor_node(&by_pool));
  mi_df_add(out, "min",        mi_numbers(low, n, NULL));
  mi_df_add(out, "max",        mi_numbers(top, n, NULL));
  mi_df_add(out, "mean",       mi_numbers(mean, n, NULL));
  mi_df_add(out, "n_present",  mi_ints(seen, n));
  mi_df_add(out, "n_abundant", mi_ints(many, n));
  mi_df_add(out, "n_rare",     mi_ints(few, n));
  mi_set(out, "method",     mi_string(f.fn));
  mi_set(out, "abundant",   mi_dbl(abundant));
  mi_set(out, "rare",       mi_dbl(rare));
  mi_set(out, "rule",       mi_string(RULES[rule]));
  mi_set(out, "n_samples",  by_group(&c, mi_ints(p.n_g, c.G)));
  mi_set(out, "n_left_out", left_out(&c));
  mi_new_mieco(&f, out, KIND, "Abundance Classes", "percent", FRAME);
  return out;
}


//======================================================
// core_occupancy() (co_compute()).
//======================================================
static mi_node *run_core_occupancy (const mi_node *args) {

  static const char *const RULES[] = { "last_increase", "elbow", NULL }, *const KIND[] = { "core_occupancy", "features", NULL };
  mi_frame_t f;
  core_t     c;
  double     max_rank, increase;
  mi_frame_begin(&f, "core_occupancy", args);
  if (mi_frame_value(&f, "split")->type != MI_T_NULL) return mi_split_run(&f);
  core_input(&f, 0, 0, &c);
  if (!mi_one_number(mi_frame_value(&f, "max_rank"), &max_rank) || max_rank < 1 || (mi_isfinite(max_rank) && floor(max_rank) != max_rank))
    mi_input_error("max_rank", NULL, "`max_rank` must be a whole number of 1 or more (or Inf).");
  int rule = partial(mi_frame_value(&f, "rule"), RULES);
  if (rule < 0) mi_input_error("rule", NULL, "`rule` must be \"last_increase\" or \"elbow\".");
  increase = mi_num_arg(&f, "increase", 0, 1, INFINITY, "a single number of 1 or more, such as 1.02 (2%)");

  size_t G = (size_t) c.G, D = (size_t) c.d.p;
  int    n = 0, D1 = c.d.p, K = max_rank < D1 ? (int) max_rank : D1, *use = ints((size_t) c.d.n);
  for (int i = 0; i < c.d.n; i++) { use[i] = c.code[i] >= 0 ? 0 : -1; n += !use[i]; }
  if (n < 2) mi_input_error(NULL, NULL, "core_occupancy() needs at least 2 samples, but there is 1.");

  // The ranking: by occupancy or, with groups, by the index over those that have
  // samples.
  double  zero = 0, *occ = dbls(D), *mean = dbls(D), *index = dbls(D);
  grid_t  lim  = { 1, &zero };
  pass_t  p    = one_pass(&f, &c, NORM_PERCENT, &lim, NULL, 0);
  int     some = 0, *ord = ints(D), *work = ints(D);
  double *share_of = dbls(G);
  mi_col_sums(p.sum, G, D, 0, 0, mean);
  for (size_t k = 0; k < G; k++) some += p.n_g[k] > 0;
  for (size_t j = 0; j < D; j++) {
    int m = 0, full = 0, s = 0;
    for (size_t k = 0; k < G; k++) {
      s += p.present[k + G * j];
      if (p.n_g[k]) { share_of[m] = (double) p.present[k + G * j] / p.n_g[k]; full += share_of[m++] == 1; }
    }
    occ[j]   = (double) s / n;
    mean[j] /= n;
    index[j] = (mi_sum(share_of, (size_t) m, 0) + full) / (2.0 * some);
  }
  // (The same index from other shares, 0.05 + 0.1 and 0.15 + 0, is a tie, whatever the
  // rounding of their sums; ties keep the table's order.)
  if (c.grouped) mi_snap(index, D1, 0, dbls(D));
  const mi_key_t key = { c.grouped ? index : occ, NULL, 1 };
  mi_order(&key, 1, D1, ord, work);

  // Each feature's differences over the pairs: of the counts at equal depth,
  // else of relative abundances.
  double *depth = dbls((size_t) c.d.n), *d = dbls(D), least = INFINITY, most = 0, first = 0;
  init_n_ptrs(20);
  occupancy_depths(mi_table_matrix(&f.counts, f.margin), depth);
  free_all();
  for (int i = 0, seen = 0; i < c.d.n; i++) if (!use[i]) {
    if (!seen++) first = depth[i];
    if (depth[i] < least) least = depth[i];
    if (depth[i] > most)  most  = depth[i];
  }
  int equal = least == most;
  if (!equal && most / least - 1 > 1e-9)
    mi_warning("core_occupancy() assumes equal depths (see rarefy()), but the samples have different totals; Bray-Curtis is computed on relative abundances.");
  da_table_t tab;
  table_as(&f, equal ? NORM_NONE : NORM_PERCENT, &tab);
  occupancy_bc(&tab, use, f.cpus, d);
  double  pairs = (double) n * (n - 1) / 2, denom = 2 * pairs * (equal ? first : 1), total = mi_sum(d, D, 0) / denom;
  double *bc = dbls((size_t) K), *part = dbls((size_t) K), *inc = dbls((size_t) K), *fo = dbls((size_t) K);
  int    *rank = ints(D), last = 1, elbow = 1;
  for (int k = 0; k < K; k++) bc[k] = d[ord[k]];
  mi_cumsum(bc, (size_t) K, bc);
  for (int k = 0; k < K; k++) bc[k] /= denom;
  double best = -INFINITY;
  for (int k = 0; k < K; k++) {
    part[k] = bc[k] / total;
    inc[k]  = k ? bc[k] / bc[k - 1] : MI_NA_REAL;
    fo[k]   = k < K - 1 ? (bc[k] - bc[0]) / (k + 1) - (bc[K - 1] - bc[k]) / (K - k - 1) : MI_NA_REAL;
    if (inc[k] >= increase) last = k + 1;
    if (fo[k] > best) { best = fo[k]; elbow = k + 1; }
  }
  int      cut = rule ? elbow : last;
  mi_node *out = mi_df_new(D1), *is_core = mi_node_new(mi_result_pool(), MI_T_LOGICAL, D), *curve = mi_df_new(K);
  for (int j = 0; j < D1; j++) { rank[j] = j + 1; is_core->v.i[j] = j < cut; }
  mi_df_add(out, "feature",        mi_take(mi_strings(c.features, D1), ord, D1));
  mi_df_add(out, "occupancy",      mi_take(mi_numbers(occ, D1, NULL), ord, D1));
  mi_df_add(out, "mean_abundance", mi_take(mi_numbers(mean, D1, NULL), ord, D1));
  if (c.grouped) mi_df_add(out, "index", mi_take(mi_numbers(index, D1, NULL), ord, D1));
  mi_df_add(out, "rank", mi_ints(rank, D1));
  mi_df_add(out, "core", is_core);
  mi_df_add(curve, "rank",          mi_ints(rank, K));
  mi_df_add(curve, "mean_bc",       mi_numbers(bc, K, NULL));
  mi_df_add(curve, "proportion_bc", mi_numbers(part, K, NULL));
  mi_df_add(curve, "increase",      mi_numbers(inc, K, NULL));
  mi_df_add(curve, "fo_diff",       mi_numbers(fo, K, NULL));
  mi_df_built(curve);
  mi_set(out, "method",        mi_string(f.fn));
  mi_set(out, "curve",         curve);
  mi_set(out, "last_increase", mi_int(last));
  mi_set(out, "elbow",         mi_int(elbow));
  mi_set(out, "rule",          mi_string(RULES[rule]));
  mi_set(out, "increase",      mi_dbl(increase));
  mi_set(out, "total_bc",      mi_dbl(total));
  mi_set(out, "depth",         mi_dbl(equal ? first : MI_NA_REAL));
  mi_set(out, "n_samples",     by_group(&c, mi_ints(p.n_g, c.G)));
  mi_set(out, "n_left_out",    left_out(&c));
  mi_new_mieco(&f, out, KIND, "Abundance-Occupancy Core", "percent", FRAME);
  return out;
}


//======================================================
// shared_features() (shared_compute()).
//======================================================
static mi_node *run_shared_features (const mi_node *args) {

  static const char *const KIND[] = { "shared_features", NULL }, *const PLOTS[] = { "venn", "upset", NULL }, *const MANY[] = { "upset", "venn", NULL };
  mi_frame_t f;
  core_t     c;
  mi_frame_begin(&f, "shared_features", args);
  if (!mi_frame_value(&f, "groups") || mi_frame_value(&f, "groups")->type == MI_T_NULL)
    mi_input_error("groups", NULL, "`groups` is required: the group of each sample.");
  core_input(&f, 1, 0, &c);
  grid_t       lim = { 1, &c.detection };
  pass_t       p   = kernel(&f, &c, &lim, NULL, 0, 1);
  size_t       G = (size_t) c.G, D = (size_t) c.d.p;
  int          some = 0, R = 0;
  const char **has = (const char **) mi_alloc(G + 1, sizeof(char *));
  for (size_t k = 0; k < G; k++) if (p.n_g[k] > 0) has[some++] = c.lev[k];
  if (some < 2)
    mi_input_error("groups", NULL, "shared_features() needs at least 2 groups with samples; `groups` has %s.",
                   c.G == 1 ? mi_text("only %s", mi_name_list(c.lev, 1)) : mi_text("%d (%s)", some, mi_name_list(has, some)));

  // Each feature's groups, as text; its abundance: the mean of those of its groups.
  mi_node     *presence = mi_node_new(mi_result_pool(), MI_T_LOGICAL, D * G);
  char        *text = (char *) mi_alloc(D * (G + 1) + 1, 1);
  const char **key = (const char **) mi_alloc(D + 1, sizeof(char *));
  int         *in = ints(D), *at, *row = ints(D), *sizes = ints(G), m = 0;
  double      *abund = dbls(D), *part = dbls(D > G ? D : G);
  memset(sizes, 0, (G + 1) * sizeof(int));
  for (size_t j = 0; j < D; j++) {
    int any = 0;
    for (size_t k = 0; k < G; k++) {
      int is = p.present[k + G * j] >= need(c.prevalence, p.n_g[k]);
      presence->v.i[j + D * k] = is;
      sizes[k]  += is;
      any       |= is;
      part[k]    = is ? p.sum[k + G * j] / (p.n_g[k] ? p.n_g[k] : 1) : 0;
      text[j * (G + 1) + k] = is ? '1' : '0';
    }
    text[j * (G + 1) + G] = 0;
    abund[j] = mi_sum(part, G, 0) / some;
    if (any) { key[m] = text + j * (G + 1); in[m++] = (int) j; }
  }

  // The patterns, in the order of their first feature; then the largest first, by
  // fewer groups, and by the groups' order.
  mi_match_names(key, m, key, m, &at);
  for (int i = 0; i < m; i++) row[i] = at[i] == i ? R++ : row[at[i]];
  size_t       r = (size_t) R;
  int         *n = ints(r), *deg = ints(r), *ord = ints(r), *work = ints(r), *who = ints((size_t) m);
  const char **pat = (const char **) mi_alloc(r + 1, sizeof(char *)), **name = (const char **) mi_alloc(r + 1, sizeof(char *));
  double      *ab = dbls(r), *keys = dbls(r * (G + 2)), tot = 0;
  mi_key_t    *by = (mi_key_t *) mi_alloc(G + 2, sizeof(mi_key_t));
  for (int i = 0; i < m; i++) pat[row[i]] = key[i];
  for (size_t s = 0; s < r; s++) {
    int k = 0;
    for (int i = 0; i < m; i++) if (row[i] == (int) s) part[k++] = abund[in[i]];
    n[s]   = k;
    ab[s]  = mi_sum(part, (size_t) k, 0);
    deg[s] = 0;
    for (size_t g = 0; g < G; g++) { deg[s] += pat[s][g] == '1'; keys[s + r * (g + 2)] = pat[s][g] != '1'; }
    keys[s]     = -n[s];
    keys[s + r] = deg[s];
  }
  for (size_t g = 0; g < G + 2; g++) { by[g].d = keys + r * g; by[g].s = NULL; by[g].decreasing = 0; }
  if (R) mi_order(by, c.G + 2, R, ord, work);
  for (int i = 0; i < m; i++) part[i] = abund[in[i]];
  tot = mi_sum(part, (size_t) m, 0);

  const int    dim[] = { R, c.G }, all[] = { c.d.p, c.G };
  mi_node     *patterns = mi_node_new(mi_result_pool(), MI_T_LOGICAL, r * G), *members = mi_node_new(mi_result_pool(), MI_T_LIST, r), *dn[2];
  int         *degree = ints(r), *size = ints(r), *inclusive = ints(r);
  double      *share_n = dbls(r), *mean = dbls(r), *share_a = dbls(r);
  for (int k = 0; k < R; k++) {
    int s = ord[k], q = 0;
    name[k]      = "";
    degree[k]    = deg[s];
    size[k]      = n[s];
    share_n[k]   = (double) n[s] / m;
    mean[k]      = ab[s];
    share_a[k]   = tot > 0 ? ab[s] / tot : ab[s];
    inclusive[k] = 0;
    for (size_t g = 0; g < G; g++) {
      int is = patterns->v.i[(size_t) k + r * g] = pat[s][g] == '1';
      if (is) name[k] = mi_text("%s%s%s", name[k], *name[k] ? " & " : "", c.lev[g]);
    }
    for (int o = 0; o < R; o++) {   // (Those of all of its groups, and maybe more.)
      int whole = 1;
      for (size_t g = 0; g < G && whole; g++) whole = pat[s][g] != '1' || pat[o][g] == '1';
      if (whole) inclusive[k] += n[o];
    }
    for (int i = 0; i < m; i++) if (row[i] == s) who[q++] = in[i];
    members->v.list[k] = mi_take(mi_strings(c.features, c.d.p), who, q);
  }
  for (int k = 0; k < 2; k++) {
    dn[k] = mi_node_new(mi_result_pool(), MI_T_LIST, 2);
    dn[k]->v.list[1] = mi_strings(c.lev, c.G);
  }
  dn[0]->v.list[0] = mi_strings(c.features, c.d.p);
  mi_set(presence, "dim",      mi_ints(all, 2));
  mi_set(presence, "dimnames", dn[0]);
  mi_set(patterns, "dim",      mi_ints(dim, 2));
  mi_set(patterns, "dimnames", dn[1]);
  mi_set(members,  "names",    mi_strings(name, R));

  mi_node *out = mi_df_new(R);
  mi_df_add(out, "groups",          mi_strings(name, R));
  mi_df_add(out, "degree",          mi_ints(degree, R));
  mi_df_add(out, "n_features",      mi_ints(size, R));
  mi_df_add(out, "share_features",  mi_numbers(share_n, R, NULL));
  mi_df_add(out, "n_inclusive",     mi_ints(inclusive, R));
  mi_df_add(out, "mean_abundance",  mi_numbers(mean, R, NULL));
  mi_df_add(out, "share_abundance", mi_numbers(share_a, R, NULL));
  mi_df_built(out);
  if (!R) {
    size_t        nv;
    const double *v = mi_table_values(&f.counts, &nv);
    double        q = c.prevalence;
    int           large = 0;
    for (size_t k = 0; k < nv; k++) large |= v[k] > 1;
    const char *det = c.detection == 0 ? "> 0" : c.detection < 1 ? mi_text(">= %s%% of the sample", mi_as_character(100 * c.detection)) : mi_text(">= %s", mi_as_character(c.detection));
    const char *of  = isinf(q) ? "every sample" : q < 1 ? mi_text(">= %s%% of samples", mi_as_character(100 * q)) : mi_text(">= %s %s", mi_as_character(q), q == 1 ? "sample" : "samples");
    mi_warning("No feature is in any group, so no row is returned (%s).%s", q == 0 ? "none (prevalence = 0)" : mi_text("%s in %s", det, of), // (Of 0, every feature is.)
               c.detection >= 1 && !large ? " No value of `counts` is above 1, and a threshold of 1 or more is in the table's units: for a share, give a fraction below 1." : "");
  }
  mi_set(out, "method",     mi_string(f.fn));
  mi_set(out, "detection",  mi_dbl(c.detection));
  mi_set(out, "prevalence", mi_dbl(c.prevalence));
  mi_set(out, "n_samples",  by_group(&c, mi_ints(p.n_g, c.G)));
  mi_set(out, "set_sizes",  by_group(&c, mi_ints(sizes, c.G)));
  mi_set(out, "patterns",   patterns);
  mi_set(out, "members",    members);
  mi_set(out, "presence",   presence);
  mi_set(out, "n_absent",   mi_int(c.d.p - m));
  mi_set(out, "n_left_out", left_out(&c));
  mi_stamp_t s = { KIND, FRAME, "Shared features", NULL, c.G <= 3 ? PLOTS : c.G <= 5 ? MANY : PLOTS + 1, "percent" };
  mi_stamp(&f, out, &s);
  return out;
}


//======================================================
// The table.
//======================================================
#define SPLIT_CPUS MI_ARG_INT("margin", 1), MI_ARG_NULL("split"), MI_ARG_CPUS, MI_ARGS_END

static const mi_arg_t ARGS_CORE[] = {
  MI_ARG("counts"), MI_ARG_NULL("groups"), MI_ARG_NULL("data"), MI_ARG_DBL("detection", 0), MI_ARG_DBL("prevalence", 0.5), MI_ARG_NULL("detections"),
  MI_ARG_NULL("prevalences"), SPLIT_CPUS };
static const mi_arg_t ARGS_ABUNDANCE[] = {
  MI_ARG("counts"), MI_ARG_NULL("groups"), MI_ARG_NULL("data"), MI_ARG_DBL("detection", 0), MI_ARG_DBL("prevalence", 0.5), MI_ARG_INT("margin", 1), MI_ARG_CPUS, MI_ARGS_END };
static const mi_arg_t ARGS_SHARED[] = {
  MI_ARG("counts"), MI_ARG("groups"), MI_ARG_NULL("data"), MI_ARG_DBL("detection", 0), MI_ARG_DBL("prevalence", 1), MI_ARG_INT("margin", 1), MI_ARG_CPUS, MI_ARGS_END };
static const mi_arg_t ARGS_CLASSES[] = {
  MI_ARG("counts"), MI_ARG_NULL("groups"), MI_ARG_NULL("data"), MI_ARG_DBL("abundant", 0.01), MI_ARG_DBL("rare", 1e-4), MI_ARG_STR("rule", "all_samples"), SPLIT_CPUS };
static const mi_arg_t ARGS_OCCUPANCY[] = {
  MI_ARG("counts"), MI_ARG_NULL("groups"), MI_ARG_NULL("data"), MI_ARG_INT("max_rank", 500), MI_ARG_STR("rule", "last_increase"), MI_ARG_DBL("increase", 1.02), SPLIT_CPUS };

const mi_fn_t FNS_CORE[] = {
  { "core_features",     run_core_features,     ARGS_CORE },
  { "core_abundance",    run_core_abundance,    ARGS_ABUNDANCE },
  { "abundance_classes", run_abundance_classes, ARGS_CLASSES },
  { "core_occupancy",    run_core_occupancy,    ARGS_OCCUPANCY },
  { "shared_features",   run_shared_features,   ARGS_SHARED },
  { NULL, NULL, NULL }
};
