// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Species accumulation and sampling effort, by name (plans/core_call.md). Ported
// from mieco's own R code (MIT, the owner's): species_accumulation(),
// species_pool() and species_pool_accumulation(), R/species_accumulation.r;
// hill_extrapolation() and hill_standardize(), R/hill_extrapolation.r;
// rarefaction_curve(), R/rarefaction_curve.r; and alpha_div_rarefied()
// and beta_div_rarefied(), R/rarefied.r. The numbers
// are those files' of src/core/, with the notices of what they follow.

#include "eco.h"
#include "call.h"
#include "call_tables.h"
#include "clust.h"
#include "dist.h"
#include "dist_tests.h"
#include "hill_extrapolation.h"
#include "rarefaction_curve.h"
#include "rarefied.h"
#include "species_accumulation.h"
#include "stats.h"

static const char *const FRAME[] = { "data.frame", NULL }, *const NOTHING[] = { NULL };

static double *dbls (size_t n) { return (double *) mi_alloc(n + 1, sizeof(double)); }
static int    *ints (size_t n) { return (int *)    mi_alloc(n + 1, sizeof(int)); }
static const char **strs (size_t n) { return (const char **) mi_alloc(n + 1, sizeof(char *)); }

// pmax(a, b) and pmin(a, b): the missing one, if either is.
static double most  (double a, double b) { return mi_isnan(a) || a >= b ? a : b; }
static double least (double a, double b) { return mi_isnan(a) || a <= b ? a : b; }

// Of `times` values the mean, and the standard deviation, from their total (mi_plus())
// and the sum of their squares about the mean. Missing as the total is: a C library's
// sqrt() of an NA may be a plain NaN (R 3.6's on Windows).
static double mean_from (double total, int times) { return mi_isnan(total) ? total : total / times; }
static double sd_from (double squares, double total, int times) {
  if (times < 2) return MI_NA_REAL;
  if (mi_isnan(squares)) return mi_is_na(total) ? MI_NA_REAL : NAN;
  return sqrt(squares / (times - 1));
}


//======================================================
// Arguments.
//======================================================

// sa_choice(): one of `words`, or the only one that begins so, in any case.
static int choice_of (const mi_frame_t *f, const char *arg, const char *words) {
  const mi_node *x = mi_frame_value(f, arg);
  const char    *w, *all = "";
  int            hit = -1, hits = 0;
  if (x->type == MI_T_STRING && x->n == 1 && x->v.s[0] && x->v.s[0][0]) for (int k = 0; (w = mi_word(words, k)) != NULL; k++) {
    if (mi_same_text(x->v.s[0], w)) return k;
    size_t n = strlen(x->v.s[0]);
    if (n < strlen(w) && mi_same_text(x->v.s[0], mi_text("%.*s", (int) n, w))) { hit = k; hits++; }
  }
  if (hits == 1) return hit;
  for (int k = 0; (w = mi_word(words, k)) != NULL; k++) all = mi_text("%s%s\"%s\"", all, k ? ", " : "", w);
  mi_input_error(arg, NULL, "`%s` must be one of %s.", arg, all);
}

// rc_check_whole(), and hx_check_conf().
static int whole_arg (const mi_frame_t *f, const char *arg, double lo, const char *what) {
  if (mi_node_attr(mi_frame_value(f, arg), "dim")) mi_input_error(arg, NULL, "`%s` must be %s.", arg, what);
  return (int) mi_num_arg(f, arg, 1, lo, INT_MAX, what);
}
static int cutoff_arg (const mi_frame_t *f) { return whole_arg(f, "cutoff", 1, "a whole number of at least 1"); }

static double conf_arg (const mi_frame_t *f) {
  double v;
  if (!mi_one_number(mi_frame_value(f, "conf_level"), &v) || !(v > 0 && v < 1))
    mi_input_error("conf_level", NULL, "`conf_level` must be a single number between 0 and 1.");
  return v;
}


//======================================================
// The samples, in groups (sa_input()).
//======================================================
typedef struct {
  int          n, G, grouped;
  const int   *code;       // Each sample's group, or -1.
  const char **lev;
  int         *sites;      // The samples of each group.
  mi_node     *n_sites;    // The attribute.
} sites_t;

static void read_sites (mi_frame_t *f, int whole, sites_t *s) {

  static const char *const COUNTS[] = { "counts", NULL }, *const GROUPS[] = { "groups", NULL };
  mi_dims_t   d;
  mi_rows_t   rows;
  mi_factor_t g;
  mi_check_arg(f, "counts");
  mi_check_arg(f, "margin");
  if (mi_na_rule(f, COUNTS, GROUPS, 0)) { mi_check_arg(f, "counts"); mi_check_arg(f, "margin"); }
  mi_check_arg(f, "cpus");
  if (mi_frame_value(f, "seed")) mi_check_arg(f, "seed");
  if (whole) mi_assert_integer_counts(f);

  const mi_node *x = f->counts.values;
  int            lost = 0, negative = 0;
  if (!mi_is_numeric(x) && x->type != MI_T_LOGICAL) mi_input_error("counts", NULL, "`counts` must be numeric.");
  for (size_t k = 0; k < x->n; k++) {
    lost     |= mi_is_missing(x, k);
    negative |= (x->type == MI_T_DOUBLE ? x->v.d[k] : x->v.i[k]) < 0;
  }
  if (lost)     mi_input_error("counts", NULL, "`counts` must not contain missing values (NA).");
  if (negative) mi_input_error("counts", NULL, "`counts` must not contain negative values.");

  mi_dims_read(f, &d);
  const char *const *labels = d.samples ? d.samples->v.s : NULL;
  mi_rows_read(f, labels, d.n, &rows);
  memset(s, 0, sizeof(*s));
  s->n       = d.n;
  s->grouped = mi_frame_value(f, "groups")->type != MI_T_NULL;
  s->G       = 1;
  if (s->grouped) {
    mi_groups_of(f, "groups", &rows, labels, d.n, NULL, &g);
    s->G    = g.n_levels;
    s->lev  = g.levels;
    s->code = g.code;
  }
  else {
    int *code = ints((size_t) d.n);
    memset(code, 0, ((size_t) d.n + 1) * sizeof(int));
    s->code = code;
  }
  s->sites = ints((size_t) s->G);
  memset(s->sites, 0, ((size_t) s->G + 1) * sizeof(int));
  for (int i = 0; i < d.n; i++) if (s->code[i] >= 0) s->sites[s->code[i]]++;
  s->n_sites = mi_ints(s->sites, s->G);
  if (s->grouped) mi_set(s->n_sites, "names", mi_strings(s->lev, s->G));
}

// The rows' groups `of`, as a factor of all.
static mi_node *group_column (const sites_t *s, int *of, int n) {
  mi_factor_t g;
  memset(&g, 0, sizeof(g));
  g.n = n; g.code = of; g.n_levels = s->G; g.levels = s->lev; g.na_level = -1;
  return mi_factor_node(&g);
}

// The permutations of the samples: at least one.
static void orders_of (const mi_frame_t *f, const sites_t *s, dt_perm_t *pm) {
  dt_perm_matrix(f, s->n, pm);
  if (pm->n_perm < 1) mi_input_error("permutations", NULL, "`permutations` must be at least 1.");
  if (pm->perms && s->grouped) mi_input_error(NULL, NULL, "A `permutations` matrix needs `groups = NULL`.");
}

// The kernels' own view of the table; mi_free of what they took is free_all().
static void table_set (const mi_frame_t *f, const sites_t *s) {
  init_n_ptrs(40);
  species_setup(mi_table_matrix(&f->counts, f->margin), s->code, s->G);
}

// C_species_random(): each group's orders x values.
typedef struct { int mode, first, min, small, bc, cut; } random_t;
static double **random_orders (const mi_frame_t *f, const sites_t *s, const int *perms, int n_perm, const random_t *o) {
  double **out = (double **) mi_alloc((size_t) s->G + 1, sizeof(double *));
  for (int g = 0; g < s->G; g++) out[g] = dbls((size_t) n_perm * (size_t) species_random_cols(o->mode, o->min, s->sites[g]));
  table_set(f, s);
  species_random(perms, n_perm, f->seed, o->mode, o->first, o->min, o->small, o->bc, o->cut, f->cpus, out);
  free_all();
  return out;
}
static double *summary_of (const mi_frame_t *f, const double *x, int n, int c, double lo, double hi) {
  const double probs[] = { lo, hi };
  double      *out = dbls(4 * (size_t) c);
  init_n_ptrs(5);
  species_summary(x, n, c, probs, f->cpus, out);
  free_all();
  return out;
}
static double *pool_of (const mi_frame_t *f, const sites_t *s, int small, int bc, int cut) {
  double *out = dbls((size_t) s->G * SP_COLS);
  table_set(f, s);
  species_pool(small, bc, cut, f->cpus, out);
  free_all();
  return out;
}


//======================================================
// species_accumulation()
//======================================================
static mi_node *run_accumulation (const mi_node *args) {

  enum { EXACT, RANDOM, COLLECTOR, COLEMAN, RAREFACTION };
  static const char METHODS[] = "exact random collector coleman rarefaction", GAMMAS[] = "jack1 jack2 chao2 boot ice";
  static const int  GAMMA_AT[] = { 4, 6, 2, 7, 9 };   // Of species_pool()'s columns.
  static const char *const KIND[] = { "species_accumulation", NULL }, *const CURVE[] = { "curve", NULL };
  mi_frame_t f;
  sites_t    s;
  dt_perm_t  pm;
  mi_frame_begin(&f, "species_accumulation", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  int            method = choice_of(&f, "method", METHODS), n_perm = 1;
  const mi_node *x = mi_frame_value(&f, "permutations"), *dim = mi_node_attr(x, "dim");
  if (!(dim && dim->n == 2)) mi_num_arg(&f, "permutations", 1, 1, INFINITY, "a single whole number at least 1");
  read_sites(&f, method == RAREFACTION, &s);

  int      rows = 0, cond = 0, gamma = -1, *of, *site, *ind = NULL;
  double **res = NULL;
  for (int g = 0; g < s.G; g++) rows += s.sites[g];
  double  *rich = dbls((size_t) rows), *sd = dbls((size_t) rows);
  of   = ints((size_t) rows);
  site = ints((size_t) rows);
  for (int g = 0, r = 0; g < s.G; g++) for (int k = 1; k <= s.sites[g]; k++) { of[r] = g; site[r++] = k; }

  if (method == EXACT || method == COLEMAN) {
    double *gam = dbls((size_t) s.G);
    for (int g = 0; g < s.G; g++) gam[g] = 0;
    if (method == EXACT) {
      cond  = mi_flag_arg(&f, "conditioned");
      gamma = choice_of(&f, "gamma", GAMMAS);
      if (!cond) memcpy(gam, pool_of(&f, &s, 1, 0, 10) + (size_t) GAMMA_AT[gamma] * (size_t) s.G, (size_t) s.G * sizeof(double));
    }
    table_set(&f, &s);
    species_closed(method == COLEMAN, cond, gam, f.cpus, rich, sd);
    free_all();
  }
  else if (method != RAREFACTION) {
    pm.perms = NULL;
    if (method == RANDOM) { orders_of(&f, &s, &pm); n_perm = pm.n_perm; }
    const random_t o = { 0, method == RANDOM, 1, 1, 0, 10 };
    res = random_orders(&f, &s, pm.perms, n_perm, &o);
    for (int g = 0, r = 0; g < s.G; g++) {
      const double *sum = summary_of(&f, res[g], n_perm, s.sites[g], 0.5, 0.5);
      for (int k = 0; k < s.sites[g]; k++, r++) { rich[r] = sum[4 * k]; sd[r] = method == COLLECTOR ? MI_NA_REAL : sum[4 * k + 1]; }
    }
  }
  else {
    // The pooled reads, rarefied to the share of 1, 2, ... of the samples.
    mi_dims_t  d;
    mi_table_t t;
    mi_dims_read(&f, &d);
    int     n_use = 0, *use = ints((size_t) rows), *depth = ints((size_t) rows), *pos = ints((size_t) s.G + 1);
    double *pooled = dbls((size_t) s.G * (size_t) d.p), *cf = dbls(3 * (size_t) rows);
    init_n_ptrs(10);
    species_pooled(mi_table_matrix(&f.counts, f.margin), s.code, s.G, pooled);
    free_all();
    ind    = ints((size_t) rows);
    pos[0] = 0;
    for (int g = 0, r = 0; g < s.G; g++) {
      double reads = 0;
      for (int j = 0; j < d.p; j++) reads += pooled[(size_t) g + (size_t) j * (size_t) s.G];
      if (reads > INT_MAX) mi_input_error("counts", NULL, "The pooled samples have over 2147483647 reads, too many for `method = \"rarefaction\"`.");
      for (int k = 1; k <= s.sites[g]; k++, r++) {
        ind[r]  = (int) nearbyint(k * reads / s.sites[g]);
        rich[r] = sd[r] = 0;
        if (ind[r] >= 1) { use[n_use] = r; depth[n_use++] = ind[r]; }
      }
      pos[g + 1] = n_use;
    }
    if (n_use) {
      mi_table_read(mi_matrix(pooled, s.G, d.p, NULL, NULL), &t);
      init_n_ptrs(20);
      rarefaction_curve(mi_table_matrix(&t, 1), pos, depth, n_use, f.cpus, cf, cf + n_use, cf + 2 * (size_t) n_use);
      free_all();
      for (int k = 0; k < n_use; k++) { rich[use[k]] = cf[k]; sd[use[k]] = cf[n_use + k]; }
    }
  }

  mi_node *out = mi_df_new(rows);
  if (s.grouped) mi_df_add(out, "group", group_column(&s, of, rows));
  mi_df_add(out, "sites",    mi_ints(site, rows));
  mi_df_add(out, "richness", mi_numbers(rich, rows, NULL));
  mi_df_add(out, "sd",       mi_numbers(sd, rows, NULL));
  if (ind) mi_df_add(out, "individuals", mi_ints(ind, rows));
  if (!ind || s.grouped) mi_df_built(out);   // (Else a column was put in.)
  mi_set(out, "method",      mi_string("species_accumulation"));
  mi_set(out, "accumulator", mi_string(mi_word(METHODS, method)));
  mi_set(out, "n_sites",     s.n_sites);
  if (method == EXACT) mi_set(out, "conditioned", mi_flag(cond));
  if (method == EXACT && !cond) mi_set(out, "gamma", mi_string(mi_word(GAMMAS, gamma)));
  if (method == RANDOM) {
    mi_node *all = mi_node_new(mi_result_pool(), MI_T_LIST, (size_t) s.G);
    for (int g = 0; g < s.G; g++) all->v.list[g] = mi_matrix(res[g], n_perm, s.sites[g], NULL, NULL);
    if (s.grouped) mi_set(all, "names", mi_strings(s.lev, s.G));
    mi_set(out, "n_perm", mi_int(n_perm));
    mi_set(out, "richness_perm", s.grouped ? all : all->v.list[0]);
  }
  mi_stamp_t st = { KIND, FRAME, NULL, NULL, method == RANDOM ? NULL : CURVE, NULL };
  mi_stamp(&f, out, &st);
  return out;
}


//======================================================
// species_pool()
//======================================================

// Chao's (1987) log-linear interval (sa_interval()).
static void interval (double obs, double est, double se, double z, double *lower, double *upper) {
  double f0 = est - obs, K = exp(z * sqrt(log(1 + se * se / (f0 * f0))));
  *lower = f0 <= 0 ? est : obs + f0 / K;
  *upper = f0 <= 0 ? est : obs + f0 * K;
}

static mi_node *run_pool (const mi_node *args) {

  static const char *const COLUMNS[] = { "observed", "chao2", "chao2_se", "chao2_lower", "chao2_upper", "jack1", "jack1_se", "jack2", "boot", "boot_se", "ice", "ice_se",
                                         "ice_lower", "ice_upper" };
  static const int         FROM[]    = { 1, 2, 3, -1, -2, 4, 5, 6, 7, 8, 9, 10, -3, -4 };   // Of the kernel's columns, or the limits below.
  static const char *const KIND[]    = { "species_pool", NULL };
  mi_frame_t f;
  sites_t    s;
  mi_frame_begin(&f, "species_pool", args);
  read_sites(&f, 0, &s);
  int     small = mi_flag_arg(&f, "small_sample"), bc = mi_flag_arg(&f, "bias_corrected"), cut = cutoff_arg(&f), G = s.G;
  double  conf  = conf_arg(&f), z = mi_qnorm((1 + conf) / 2, 0, 1, 1, 0), *res = pool_of(&f, &s, small, bc, cut), *limit = dbls(4 * (size_t) G), *col = dbls((size_t) G);
  int    *of = ints((size_t) G);
#define RES(c) res[(size_t) (c) * (size_t) G + (size_t) g]
  for (int g = 0; g < G; g++) {
    of[g] = g;
    interval(RES(1), RES(2), RES(3),  z, &limit[g], &limit[G + g]);
    interval(RES(1), RES(9), RES(10), z, &limit[2 * G + g], &limit[3 * G + g]);
  }
  mi_node *out = mi_df_new(G);
  if (s.grouped) mi_df_add(out, "group", group_column(&s, of, G));
  mi_df_add(out, "n_sites", mi_ints(s.sites, G));
  mi_names_t one = { NULL, 0, 0 };
  int        ones = 0;
  for (int c = 0; c < 14; c++) {
    for (int g = 0; g < G; g++) col[g] = c && s.sites[g] < 2 ? MI_NA_REAL : FROM[c] < 0 ? limit[(-FROM[c] - 1) * G + g] : RES(FROM[c]);
    mi_df_add(out, COLUMNS[c], mi_numbers(col, G, NULL));
  }
#undef RES
  for (int g = 0; g < G; g++) if (s.sites[g] < 2) { ones++; if (s.grouped) mi_names_add(&one, s.lev[g]); }
  if (!ones || s.grouped) mi_df_built(out);
  if (ones && !s.grouped) mi_warning("One sample: no pool estimates.");
  else if (ones) dt_warning(mi_text("%d group%s of one sample (%s): no pool estimates.", ones, ones == 1 ? "" : "s", mi_name_list(one.s, one.n)));
  mi_set(out, "method",         mi_string("species_pool"));
  mi_set(out, "conf_level",     mi_dbl(conf));
  mi_set(out, "small_sample",   mi_flag(small));
  mi_set(out, "bias_corrected", mi_flag(bc));
  mi_set(out, "cutoff",         mi_int(cut));
  mi_new_mieco(&f, out, KIND, NULL, NULL, FRAME);
  return out;
}


//======================================================
// species_pool_accumulation()
//======================================================
static mi_node *run_pool_accumulation (const mi_node *args) {

  static const char *const INCID[] = { "observed", "chao2", "jack1", "jack2", "boot", "ice" }, *const ABUND[] = { "observed", "chao1", "ace" };
  static const char *const STATS[] = { "mean", "sd", "lower", "upper" }, *const KIND[] = { "species_pool_accumulation", NULL };
  mi_frame_t f;
  sites_t    s;
  dt_perm_t  pm;
  mi_frame_begin(&f, "species_pool_accumulation", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  int abund = mi_flag_arg(&f, "abundance"), E = abund ? 3 : 6, few = 0, rows = 0;
  read_sites(&f, abund, &s);
  random_t o = { abund ? 2 : 1, 1, abund ? 1 : 3, 0, abund, 0 };
  o.small = mi_flag_arg(&f, "small_sample");
  if (mi_frame_value(&f, "bias_corrected")->type != MI_T_NULL) o.bc  = mi_flag_arg(&f, "bias_corrected");
  if (mi_frame_value(&f, "min_sites")->type != MI_T_NULL)      o.min = whole_arg(&f, "min_sites", 1, "NULL or a whole number of at least 1");
  o.cut = cutoff_arg(&f);
  double conf = conf_arg(&f);
  orders_of(&f, &s, &pm);

  mi_names_t none = { NULL, 0, 0 };
  for (int g = 0; g < s.G; g++) {
    if (s.sites[g] >= o.min) { rows += (s.sites[g] - o.min + 1) * E; continue; }
    few++;
    if (s.grouped) mi_names_add(&none, s.lev[g]);
  }
  if (few && s.grouped)
    dt_warning(mi_text("%d group%s with fewer than `min_sites` (%d) samples: no rows (%s).", few, few == 1 ? "" : "s", o.min, mi_name_list(none.s, none.n)));
  else if (few) mi_warning("Fewer than `min_sites` (%d) samples: no rows.", o.min);

  double **res = random_orders(&f, &s, pm.perms, pm.n_perm, &o), *col = dbls(4 * (size_t) rows);
  int     *of = ints((size_t) rows), *est = ints((size_t) rows), *site = ints((size_t) rows), r = 0;
  for (int g = 0; g < s.G; g++) {
    int m = s.sites[g] - o.min + 1;
    if (m < 1) continue;
    const double *sum = summary_of(&f, res[g], pm.n_perm, m * E, (1 - conf) / 2, (1 + conf) / 2);   // (Estimator fastest.)
    for (int e = 0; e < E; e++) for (int k = 0; k < m; k++, r++) {
      of[r]   = g;
      est[r]  = e;
      site[r] = o.min + k;
      for (int c = 0; c < 4; c++) {
        double v = sum[4 * (k * E + e) + c];
        col[(size_t) c * (size_t) rows + (size_t) r] = mi_isnan(v) ? MI_NA_REAL : v;
      }
    }
  }
  mi_factor_t ef;
  memset(&ef, 0, sizeof(ef));
  ef.n = rows; ef.code = est; ef.n_levels = E; ef.levels = (const char **) (abund ? ABUND : INCID); ef.na_level = -1;
  mi_node *out = mi_df_new(rows);
  if (s.grouped) mi_df_add(out, "group", group_column(&s, of, rows));
  mi_df_add(out, "estimator", mi_factor_node(&ef));
  mi_df_add(out, "sites",     mi_ints(site, rows));
  for (int c = 0; c < 4; c++) mi_df_add(out, STATS[c], mi_numbers(col + (size_t) c * (size_t) rows, rows, NULL));
  mi_set(out, "method",     mi_string("species_pool_accumulation"));
  mi_set(out, "n_perm",     mi_int(pm.n_perm));
  mi_set(out, "conf_level", mi_dbl(conf));
  mi_set(out, "n_sites",    s.n_sites);
  mi_new_mieco(&f, out, KIND, NULL, NULL, FRAME);
  return out;
}


//======================================================
// hill_extrapolation() and hill_standardize(): the
// assemblages (hx_assemblages()), samples or, of
// incidences, groups of samples.
//======================================================
typedef struct {
  int                n, incidence;
  const char *const *labels;
  double            *totals;   // Each one's size, or number of samples.
  char              *use;      // Those that have estimates,
  char              *one;      // and groups of one sample.
  const int         *grp;      // NULL, or each sample's group.
} pools_t;

typedef struct { int *pos, *cov_pos; double *size, *level, *given; } wanted_t;   // Each assemblage's rows.
typedef struct { double *size, *size_sd, *cov, *cov_sd, *cov_depth, *cov_level, *asy, *asy_sd, *info; } hill_t;

static wanted_t wanted (int n, size_t rows, size_t cov) {
  wanted_t w = { ints((size_t) n + 1), ints((size_t) n + 1), dbls(rows), dbls(cov), dbls(cov) };
  memset(w.pos,     0, ((size_t) n + 1) * sizeof(int));
  memset(w.cov_pos, 0, ((size_t) n + 1) * sizeof(int));
  return w;
}

// hx_run(): 4 values per size (q = 0, 1, 2 and coverage), 3 or 4 per coverage,
// and 3 asymptotes, with their bootstrap standard deviations or NA.
static hill_t hill_run (const mi_frame_t *f, const pools_t *p, const wanted_t *w, const int *need, int n_boot, int seed) {
  size_t        n = (size_t) p->n, R = (size_t) w->pos[p->n], C = (size_t) w->cov_pos[p->n];
  hill_ext_in_t in = { p->n, p->grp, w->pos, w->size, (int) R, w->cov_pos, w->level, w->given, (int) C, need, n_boot, (uint64_t) (int64_t) seed, NULL, NULL };
  hill_t        h = { dbls(4 * R), dbls(4 * R), dbls(4 * C), dbls(3 * C), dbls(C), dbls(C), dbls(3 * n), dbls(3 * n), dbls(14 * n) };
  double       *sd = dbls(n_boot > 0 ? (size_t) hill_ext_n_sd(&in) : 0);
  int          *at = ints(n + 1);
  hill_ext_out_t out = { h.size, h.cov_depth, h.cov, h.asy, h.info, sd, at, h.cov_level };
  init_n_ptrs(48);
  hill_ext(mi_table_matrix(&f->counts, f->margin), &in, f->cpus, &out);
  free_all();
  for (size_t k = 0; k < 4 * R; k++) h.size_sd[k] = MI_NA_REAL;
  for (size_t k = 0; k < 3 * C; k++) h.cov_sd[k]  = MI_NA_REAL;
  for (size_t k = 0; k < 3 * n; k++) h.asy_sd[k]  = MI_NA_REAL;
  for (size_t s = 0; n_boot > 0 && s < n; s++) {
    size_t nr = (size_t) (w->pos[s + 1] - w->pos[s]), nc = (size_t) (w->cov_pos[s + 1] - w->cov_pos[s]);
    memcpy(h.size_sd + 4 * (size_t) w->pos[s],    sd + at[s],                   4 * nr * sizeof(double));
    memcpy(h.cov_sd + 3 * (size_t) w->cov_pos[s], sd + at[s] + 4 * nr,          3 * nc * sizeof(double));
    memcpy(h.asy_sd + 3 * s,                      sd + at[s] + 4 * nr + 3 * nc, 3 * sizeof(double));
  }
  return h;
}

// rarefied_counts(): a table of whole numbers, and `seed` and `cpus`.
static void read_whole (mi_frame_t *f) {
  mi_check_arg(f, "counts");
  mi_check_arg(f, "margin");
  mi_assert_integer_counts(f);
  mi_check_arg(f, "seed");
  mi_check_arg(f, "cpus");
  if (mi_any_negative(f)) mi_input_error("counts", NULL, "`counts` must not contain negative values.");
}

static void read_pools (mi_frame_t *f, pools_t *p) {

  static const int NONE[] = { 0, 0, 0 };
  mi_dims_t      d;
  const mi_node *x = mi_frame_value(f, "incidence");
  memset(p, 0, sizeof(*p));
  if (x->type != MI_T_LOGICAL || x->n != 1 || x->v.i[0] == MI_NA_INT) mi_input_error("incidence", NULL, "`incidence` must be TRUE or FALSE.");
  p->incidence = x->v.i[0];
  if (!p->incidence) {
    if (mi_frame_value(f, "groups")->type != MI_T_NULL || mi_frame_value(f, "data")->type != MI_T_NULL)
      mi_input_error("groups", NULL, "`groups` and `data` are used only with `incidence = TRUE`.");
    read_whole(f);
    mi_dims_read(f, &d);
    p->n      = d.n;
    p->labels = mi_names_or_numbers(d.samples, d.n);
    p->totals = mi_sample_sums(f);
  }
  else {
    static const char *const ALL[] = { "all" };
    sites_t s;
    read_sites(f, 0, &s);
    p->n      = s.G;
    p->labels = s.grouped ? (const char *const *) s.lev : ALL;
    p->grp    = s.code;
    p->totals = dbls((size_t) s.G);
    for (int g = 0; g < s.G; g++) p->totals[g] = s.sites[g];
  }

  // The assemblages without estimates.
  int     n = p->n, none = 0, ones = 0;
  double *rich = NULL;
  p->use = (char *) mi_alloc((size_t) n + 1, 1);
  p->one = (char *) mi_alloc((size_t) n + 1, 1);
  if (p->incidence) { wanted_t w = wanted(n, 0, 0); rich = hill_run(f, p, &w, NONE, 0, 0).info; }
  const char **lost = strs((size_t) n), **lone = strs((size_t) n), *shown = "";
  for (int g = 0; g < n; g++) {
    int gone  = rich ? rich[14 * g + 2] < 1 : p->totals[g] < 1;
    p->one[g] = rich && !gone && p->totals[g] < 2;
    p->use[g] = !gone && !p->one[g];
    if (gone && none < 5) shown = mi_text("%s%s%s", shown, none ? ", " : "", p->labels[g] ? p->labels[g] : "NA");
    if (gone)      lost[none++] = p->labels[g];
    if (p->one[g]) lone[ones++] = p->labels[g];
  }
  if (none) dt_warning(rich ? mi_text("%d group%s with no incidences (%s): no estimates.", none, none == 1 ? "" : "s", mi_name_list(lost, none))
                            : mi_text("%d empty sample%s (%s): no estimates.", none, none == 1 ? "" : "s", shown));
  if (ones) dt_warning(mi_text("%d group%s of one sample (%s): only the observed values, as one sampling unit can't be extrapolated.", ones, ones == 1 ? "" : "s",
                               mi_name_list(lone, ones)));
}

// hx_check_q(): how many, the first of each; need[q]: whether q is one.
static int orders_wanted (const mi_frame_t *f, int *q, int *need) {
  const mi_node *x  = mi_frame_value(f, "q");
  const double  *v  = mi_is_numeric(x) ? mi_doubles(x) : NULL;
  int            ok = v && x->n, n = 0;
  need[0] = need[1] = need[2] = 0;
  for (size_t k = 0; ok && k < x->n; k++) {
    ok = v[k] == 0 || v[k] == 1 || v[k] == 2;
    if (ok && !need[(int) v[k]]) { need[(int) v[k]] = 1; q[n++] = (int) v[k]; }
  }
  if (!ok) mi_input_error("q", NULL, "`q` must be one or more of 0, 1 and 2.");
  return n;
}

static const char *method_of (double depth, double N) {
  return mi_isnan(depth) ? NULL : depth < N ? "rarefaction" : depth == N ? "observed" : "extrapolation";
}

// A data frame's columns, filled by row.
typedef struct { int n, p; const char **sample, **method; double *col[12]; } table_t;
static table_t table_new (size_t rows, int p) {
  table_t t = { 0, p, strs(rows), strs(rows), { NULL } };
  for (int c = 0; c < p; c++) t.col[c] = dbls(rows);
  return t;
}
static mi_node *table_node (const table_t *t, const char *names, int incidence) {
  mi_node    *out = mi_df_new(t->n);
  const char *nm;
  for (int k = 0, c = 0; (nm = mi_word(names, k)) != NULL; k++) {
    const char *own = incidence && strcmp(nm, "sample") == 0 ? "group" : incidence && strcmp(nm, "depth") == 0 ? "units" : nm;
    mi_df_add(out, own, strcmp(nm, "sample") == 0 ? mi_strings(t->sample, t->n) : strcmp(nm, "method") == 0 ? mi_strings(t->method, t->n) : mi_numbers(t->col[c++], t->n, NULL));
  }
  return out;
}

// hx_grid(): the depths of an assemblage of N, in out (which has room); how many.
static int cmp_double (const void *a, const void *b) {
  double x = *(const double *) a, y = *(const double *) b;
  return (x > y) - (x < y);
}
static int add_steps (double from, double to, int n, double *out) {   // hx_steps()
  for (int k = 0; k < n; k++) out[k] = floor(k && k == n - 1 ? to : from + k * ((to - from) / (n - 1)));
  if (n == 1) out[0] = floor(from);
  return n > 0 ? n : 0;
}
static int depths_of (double N, const double *given, int n_given, int most_of, int K, double *out) {
  int    m = 0, n = 0;
  double M = most_of ? most_of : 2 * N;
  if (given) {
    memcpy(out, given, (size_t) n_given * sizeof(double));
    out[n_given] = N;
    m = n_given + 1;
    qsort(out, (size_t) m, sizeof(double), cmp_double);
  }
  else if (M <= N) m = add_steps(1, M, K, out);
  else {
    int h = K / 2;
    if (N > 1 && h > 1) m = add_steps(1, N - 1, h - 1, out);
    out[m++] = N;
    m += add_steps(N + 1, M, h, out + m);
  }
  for (int k = 0; k < m; k++) if ((!n || out[k] != out[n - 1]) && !(given && most_of && out[k] > (most_of > N ? most_of : N))) out[n++] = out[k];
  return n;
}

// rc_check_depths(): *n of them, or NULL.
static const double *depths_given (const mi_frame_t *f, int *n) {
  const mi_node *x = mi_frame_value(f, "depths");
  if (x->type == MI_T_NULL) return NULL;
  int           ok = mi_is_numeric(x) && !mi_node_attr(x, "dim") && x->n;
  const double *v  = ok ? mi_doubles(x) : NULL;
  for (size_t k = 0; ok && k < x->n; k++) ok = v[k] >= 1 && v[k] <= INT_MAX && floor(v[k]) == v[k];
  if (!ok) mi_input_error("depths", NULL, "`depths` must be NULL or whole numbers of at least 1.");
  *n = (int) x->n;
  return v;
}

static mi_node *run_hill (const mi_node *args) {

  mi_frame_t f;
  pools_t    p;
  int        q[3], need[3];
  mi_frame_begin(&f, "hill_extrapolation", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  read_pools(&f, &p);
  int n = p.n, Q = orders_wanted(&f, q, need), n_given = 0, most_of = 0;

  const double *given = depths_given(&f, &n_given);
  if (mi_frame_value(&f, "max_depth")->type != MI_T_NULL) most_of = whole_arg(&f, "max_depth", 1, "NULL or a whole number of at least 1");
  int    K = whole_arg(&f, "n_depths", 2, "a whole number of at least 2"), B = (int) mi_num_arg(&f, "n_bootstraps", 1, 0, INT_MAX, "a whole number of at least 0");
  double conf = conf_arg(&f), z = mi_qnorm((1 + conf) / 2, 0, 1, 1, 0);

  wanted_t w = wanted(n, (size_t) n * (size_t) (given ? n_given + 1 : K + 1), (size_t) n * (size_t) (given ? n_given + 1 : K + 1));
  double  *own = dbls((size_t) (given ? n_given + 1 : K + 1));
  for (int s = 0; s < n; s++) {
    int m = 1;
    own[0] = 1;
    if (p.use[s]) m = depths_of(p.totals[s], given, n_given, most_of, K, own);
    else if (!p.one[s]) m = 0;
    w.pos[s + 1]     = w.pos[s] + m;
    w.cov_pos[s + 1] = w.cov_pos[s] + (p.use[s] ? m : 0);
    for (int k = 0; k < m; k++) {
      w.size[w.pos[s] + k] = own[k];
      if (p.use[s]) { w.level[w.cov_pos[s] + k] = MI_NA_REAL; w.given[w.cov_pos[s] + k] = own[k]; }
    }
  }
  hill_t h = hill_run(&f, &p, &w, need, B, f.seed);

  // Groups of one sample keep the observed values alone (hx_mask_one()).
  for (int s = 0; s < n; s++) if (p.one[s]) {
    h.size[4 * w.pos[s] + 3] = MI_NA_REAL;
    for (int j = 0; j < 4; j++) h.size_sd[4 * w.pos[s] + j] = MI_NA_REAL;
    for (int j = 0; j < 3; j++) h.asy[3 * s + j] = h.asy_sd[3 * s + j] = MI_NA_REAL;
  }

  // By sample, q and depth.
  table_t size = table_new((size_t) Q * (size_t) w.pos[n], 8), cov = table_new((size_t) Q * (size_t) w.cov_pos[n], 6), asy = table_new((size_t) Q * (size_t) n, 6);
  for (int s = 0; s < n; s++) for (int j = 0; j < Q; j++) {
    double obs[2] = { MI_NA_REAL, MI_NA_REAL };   // Of richness, and of this q.
    int    found = 0;
    for (int r = w.pos[s]; r < w.pos[s + 1]; r++) {
      double est = h.size[4 * r + q[j]], by = z * h.size_sd[4 * r + q[j]], c = h.size[4 * r + 3], c_by = z * h.size_sd[4 * r + 3];
      double v[] = { q[j], w.size[r], est, most(est - by, 0), est + by, c, most(c - c_by, 0), least(c + c_by, 1) };
      for (int k = 0; k < 8; k++) size.col[k][size.n] = v[k];
      size.sample[size.n]   = p.labels[s];
      size.method[size.n++] = method_of(w.size[r], p.totals[s]);
      if (!found && w.size[r] == h.info[14 * s]) { found = 1; obs[0] = h.size[4 * r]; obs[1] = est; }
    }
    int first = cov.n;
    for (int r = w.cov_pos[s]; r < w.cov_pos[s + 1]; r++) {
      // Where coverage is flat over a range of depths, one row (the smallest).
      int seen = 0;
      for (int k = first; k < cov.n && !seen; k++) seen = cov.col[1][k] == h.cov_level[r] || (mi_isnan(cov.col[1][k]) && mi_isnan(h.cov_level[r]));
      if (seen) continue;
      double est = h.cov[4 * r + q[j]], by = z * h.cov_sd[3 * r + q[j]], v[] = { q[j], h.cov_level[r], h.cov_depth[r], est, most(est - by, 0), est + by };
      for (int k = 0; k < 6; k++) cov.col[k][cov.n] = v[k];
      cov.sample[cov.n]   = p.labels[s];
      cov.method[cov.n++] = method_of(h.cov_depth[r], p.totals[s]);
    }
    double est = h.asy[3 * s + q[j]], se = h.asy_sd[3 * s + q[j]], lo = est - z * se;
    double v[] = { q[j], obs[1], est, se, most(lo, q[j] ? 0 : obs[0]), est + z * se };
    if (!q[j] && mi_isnan(obs[0])) v[4] = obs[0];
    for (int k = 0; k < 6; k++) asy.col[k][asy.n] = v[k];
    asy.sample[asy.n++] = p.labels[s];
  }

  static const char *const PARTS[] = { "size", "coverage", "asymptotic", "info", NULL }, *const KIND[] = { "hill_extrapolation", NULL };
  int      inc = p.incidence;
  mi_node *info = mi_df_new(n);
  double  *col = dbls((size_t) n);
  mi_df_add(info, inc ? "group" : "sample", mi_strings(p.labels, n));
  for (int c = 0; c < 14; c++) {
    static const char *const INC[] = { "units", "incidences", "s_obs", "coverage" }, *const ABU[] = { "n", NULL, "s_obs", "coverage" };
    const char *nm = c > 3 ? mi_text(inc ? "Q%d" : "f%d", c - 3) : inc ? INC[c] : ABU[c];
    if (!nm) continue;
    for (int s = 0; s < n; s++) col[s] = c == 3 && p.one[s] ? MI_NA_REAL : h.info[14 * s + c];
    mi_df_add(info, nm, mi_numbers(col, n, NULL));
  }
  mi_node *out = mi_list(4, PARTS[0], table_node(&size, "sample q depth method estimate lower upper coverage coverage_lower coverage_upper", inc),
                         PARTS[1], table_node(&cov, "sample q coverage depth method estimate lower upper", inc),
                         PARTS[2], table_node(&asy, "sample q observed estimate se lower upper", inc), PARTS[3], info);
  mi_set(out, "conf_level",   mi_dbl(conf));
  mi_set(out, "n_bootstraps", mi_int(B));
  mi_set(out, "incidence",    mi_arg_node(&f, "incidence"));
  mi_new_mieco(&f, out, KIND, NULL, NULL, NOTHING);
  return out;
}


static mi_node *run_standardize (const mi_node *args) {

  static const int NONE[] = { 0, 0, 0 };
  static const char *const KIND[] = { "hill_standardize", NULL }, *const BASE[] = { "matrix", "array", NULL };
  mi_frame_t f;
  pools_t    p;
  int        q[3], need[3];
  mi_frame_begin(&f, "hill_standardize", args);
  read_pools(&f, &p);
  int            n = p.n, Q = orders_wanted(&f, q, need), B = (int) mi_num_arg(&f, "n_bootstraps", 1, 0, INT_MAX, "a whole number of at least 0");
  double         conf = conf_arg(&f), z = mi_qnorm((1 + conf) / 2, 0, 1, 1, 0), level = 0;
  const mi_node *c = mi_frame_value(&f, "coverage"), *dp = mi_frame_value(&f, "depth");
  int            by_depth = dp->type != MI_T_NULL;
  if (c->type != MI_T_NULL && by_depth) mi_input_error(NULL, NULL, "Give `coverage` or `depth`, not both.");
  if (c->type != MI_T_NULL && (!mi_one_number(c, &level) || !(level > 0 && level <= 1)))
    mi_input_error("coverage", NULL, "`coverage` must be NULL or a single number in (0, 1].");
  if (by_depth) level = whole_arg(&f, "depth", 1, "NULL or a whole number of at least 1");

  wanted_t w = wanted(n, (size_t) n, (size_t) n);
  if (!by_depth && c->type == MI_T_NULL) {
    // The smallest coverage of the samples extrapolated to twice their size.
    for (int s = 0; s < n; s++) { w.pos[s + 1] = w.pos[s] + p.use[s]; if (p.use[s]) w.size[w.pos[s]] = 2 * p.totals[s]; }
    hill_t two = hill_run(&f, &p, &w, NONE, 0, f.seed);
    level = 1;
    for (int r = 0; r < w.pos[n]; r++) if (!r || two.size[4 * r + 3] < level) level = two.size[4 * r + 3];
    w = wanted(n, (size_t) n, (size_t) n);
  }
  for (int s = 0; s < n; s++) {
    int *pos = by_depth ? w.pos : w.cov_pos;
    pos[s + 1] = pos[s] + p.use[s];
    if (!p.use[s]) continue;
    if (by_depth) w.size[pos[s]] = level; else { w.level[pos[s]] = level; w.given[pos[s]] = MI_NA_REAL; }
  }
  hill_t h = hill_run(&f, &p, &w, need, B, f.seed);

  size_t       N = (size_t) n * (size_t) Q;
  double      *est = dbls(N), *lo = dbls(N), *up = dbls(N), *dep = dbls((size_t) n), *cvg = dbls((size_t) n);
  const char **met = strs((size_t) n), *col[3];
  for (int s = 0, r = 0; s < n; s++) {
    dep[s] = cvg[s] = MI_NA_REAL;
    met[s] = NULL;
    for (int j = 0; j < Q; j++) est[s + j * n] = lo[s + j * n] = up[s + j * n] = MI_NA_REAL;
    if (!p.use[s]) continue;
    dep[s] = by_depth ? level : h.cov_depth[r];
    cvg[s] = by_depth ? h.size[4 * r + 3] : h.cov[4 * r + 3];
    met[s] = method_of(dep[s], p.totals[s]);
    for (int j = 0; j < Q; j++) {
      double v = (by_depth ? h.size : h.cov)[4 * r + q[j]], by = z * (by_depth ? h.size_sd[4 * r + q[j]] : h.cov_sd[3 * r + q[j]]);
      est[s + j * n] = v;
      lo[s + j * n]  = most(v - by, 0);
      up[s + j * n]  = v + by;
    }
    r++;
  }
  for (int j = 0; j < Q; j++) col[j] = mi_text("q%d", q[j]);
  const mi_node *rows = mi_strings(p.labels, n), *cols = mi_strings(col, Q);
  mi_node       *out  = mi_matrix(est, n, Q, rows, cols), *said = mi_strings(met, n);
  mi_set(said, "names", mi_strings(p.labels, n));
  if (B > 1) {
    mi_set(out, "lower", mi_matrix(lo, n, Q, rows, cols));
    mi_set(out, "upper", mi_matrix(up, n, Q, rows, cols));
  }
  mi_set(out, p.incidence ? "units" : "depth", mi_numbers(dep, n, rows));
  mi_set(out, "coverage",   mi_numbers(cvg, n, rows));
  mi_set(out, "method",     said);
  mi_set(out, "level",      mi_dbl(level));
  mi_set(out, "base",       mi_string(!by_depth ? "coverage" : p.incidence ? "units" : "depth"));
  mi_set(out, "conf_level", mi_dbl(conf));
  mi_set(out, "incidence",  mi_arg_node(&f, "incidence"));
  mi_new_mieco(&f, out, KIND, NULL, NULL, BASE);
  return out;
}


//======================================================
// rarefaction_curve() and alpha_div_rarefied(): metrics
// of tables rarefied again and again.
//======================================================

// The metrics `id` of a table drawn to `depth` with `seed`, or of the samples
// `keep` of the frame's as they are: metric k's values into out[k]. Of distances
// (`beta`), those of the `pairs` (or NULL: all); the first of them is kept, `first`.
typedef struct { mi_frame_t *f; const char *const *id; int n_id, depth; double seed; const char *keep; double **out; int beta; const mi_node *pairs; const mi_node **first; } draw_t;

static void run_draw (void *arg) {
  draw_t     *d = (draw_t *) arg;
  mi_frame_t *f = d->f;
  mi_node    *table;
  if (d->keep) {
    mi_samples_t s;
    mi_samples_read(f, mi_frame_value(f, "counts"), "counts", f->margin, &s);
    table = (mi_node *) mi_samples_keep(&s, d->keep);
  }
  else {
    if (d->seed == -2147483648.0) mi_warning("NAs introduced by coercion to integer range");
    table = mi_rarefied(f, &d->depth, 1, (int) d->seed, 1);
  }
  for (int k = 0; k < d->n_id; k++) {
    // (Those of the function's arguments that the metric takes.)
    const mi_arg_t *a = mi_fn_args(d->id[k]);
    int             n = 0, m = 0;
    while (a[n].name) n++;
    mi_node *args = mi_node_new(NULL, MI_T_LIST, (size_t) n), *res;
    for (int j = 0; j < n; j++) {
      const char    *nm = a[j].name;
      const mi_node *v  = strcmp(nm, "counts") == 0 ? table : strcmp(nm, "margin") == 0 ? mi_node_integer(NULL, f->margin) : strcmp(nm, "cpus") == 0 ? mi_node_integer(NULL, f->cpus)
                        : strcmp(nm, "tree") == 0 ? (f->tree_node ? f->tree_node : mi_node_null(NULL))
                        : d->beta && strcmp(nm, "clust") == 0 ? NULL : d->beta && strcmp(nm, "pairs") == 0 ? d->pairs : mi_frame_value(f, nm);
      if (v) mi_node_set(NULL, args, (size_t) m++, nm, (mi_node *) v);
    }
    args->n = (size_t) m;
    ((mi_node *) mi_node_attr(args, "names"))->n = (size_t) m;
    res = mi_call(d->id[k], args, NULL);
    memcpy(d->out[k], mi_doubles(res), res->n * sizeof(double));
    if (d->first && !*d->first) *d->first = res;
  }
}

// rarefied_quietly(): the draw's warnings wait in `store`, each text once, for
// store_warn(); its memory is free again after it.
typedef struct { int n, room; const char **text; } store_t;
static void draw (draw_t *d, store_t *store) {
  mi_outcome_t o;
  void        *mark = mi_mark();
  mi_pool     *pool = mi_result_pool_swap(NULL);
  int          stays = d->first && !*d->first, status = mi_try(run_draw, d, &o);
  mi_result_pool_swap(pool);
  for (mi_said_t *w = o.said; w; w = w->next) {
    if (w->is_message) {   // (What "auto" chose for the first draw.)
      const char *of = w->message.arg;
      if (!of || !w->message.value) mi_message(&w->message); // # nocov: "auto" says more
      else if (!d->f->said || strcmp(d->f->said, of) != 0) {
        d->f->said = of;
        mi_say_chosen(d->f, of, w->message.text, (mi_node *) w->message.value);
        stays = 1;
      }
      continue;
    }
    int k = 0;
    while (k < store->n && strcmp(store->text[k], w->warning.text) != 0) k++;
    if (k == store->n && store->n < store->room) { store->text[store->n++] = w->warning.text; stays = 1; }
  }
  if (status == MI_ERROR) mi_error("%s", o.error.text);
  if (status != MI_OK)    mi_raise(&o.error);
  if (!stays) mi_release(mark);
}
static store_t store_new (void) { store_t s = { 0, 64, strs(64) }; return s; }
static void store_warn (const store_t *s) { for (int k = 0; k < s->n; k++) dt_warning(s->text[k]); }

static double seed_of (const mi_frame_t *f, int t) { return fmod(f->seed + 2147483647.0 + t, 4294967296.0) - 2147483648.0; }   // rarefied_seeds()

// rarefied_times(), rarefied_average() (of its words, which), and the metrics' own
// arguments.
enum { MEAN, MEDIAN, MEDOID };
static int times_arg (const mi_frame_t *f) { return mi_at_most(mi_num_arg(f, "times", 1, 1, INT_MAX, "a whole number of at least 1"), "times", 1000000); }
static int average_arg (const mi_frame_t *f, int beta) {
  static const char *const WORDS[] = { "mean", "median", "medoid" };
  const mi_node *x = mi_frame_value(f, "average");
  const char    *s = x->type == MI_T_STRING && x->n == 1 ? x->v.s[0] : NULL, *all = beta ? "\"mean\", \"median\", \"medoid\"" : "\"mean\", \"median\"";
  if (!s || !*s) mi_input_error("average", NULL, "`average` must be one of %s.", all);
  int hits = 0, hit = 0;
  for (int k = 0; k < 2 + beta; k++) if (mi_starts(s, WORDS[k])) { hits++; hit = k; }
  if (hits == 1) return hit;
  if (!beta && strlen(s) >= 4 && mi_starts(s, "medoid"))
    mi_input_error("average", NULL, "`average = \"medoid\"` is only for beta diversity; use \"mean\" or \"median\" for alpha diversity.");
  mi_input_error("average", NULL, "`average = \"%s\"` must be one of %s%s.", s, all, hits ? " (it matches several)" : "");
}
static void metric_args (mi_frame_t *f) {
  static const char *const OWN[] = { "cutoff", "digits", "q", "bias_corrected", "theta" };
  for (int k = 0; k < 5; k++) mi_check_arg(f, OWN[k]);
}

static mi_node *run_curve (const mi_node *args) {

  static const char *const KIND[] = { "rarefaction_curve", NULL };
  mi_frame_t f;
  mi_dims_t  d;
  mi_frame_begin(&f, "rarefaction_curve", args);
  if (mi_split_given(&f)) return mi_split_run(&f);

  // The metrics first, so that a misspelt metric is the error reported.
  const mi_node *x  = mi_frame_value(&f, "metric");
  int            ok = x->type == MI_T_STRING && x->n, K = 0;
  for (size_t k = 0; ok && k < x->n; k++) ok = x->v.s[k] != NULL;
  if (!ok) mi_input_error("metric", NULL, "`metric` must be one or more alpha diversity metric names.");
  const char **id = strs(x->n);
  for (size_t k = 0; k < x->n; k++) {
    int j = 0;
    id[K] = mi_match_metric(mi_strings(&x->v.s[k], 1), "alpha");
    while (strcmp(id[j], id[K]) != 0) j++;
    K += j == K;
  }

  read_whole(&f);
  int           times = times_arg(&f), n_given = 0, top = 0;
  const double *given = depths_given(&f, &n_given);
  int           steps = whole_arg(&f, "n_depths", 2, "a whole number of at least 2");
  if (mi_frame_value(&f, "max_depth")->type != MI_T_NULL) top = whole_arg(&f, "max_depth", 1, "NULL or a whole number of at least 1");

  // Which metrics have their closed form (rc_check_analytic()): richness alone.
  char *closed = (char *) mi_alloc((size_t) K, 1);
  x = mi_frame_value(&f, "analytic");
  int own = x->type == MI_T_NULL, flag = !own && x->type == MI_T_LOGICAL && x->n == 1 && !x->n_attr ? x->v.i[0] : MI_NA_INT;
  if (!own && flag == MI_NA_INT) mi_input_error("analytic", NULL, "`analytic` must be NULL, TRUE or FALSE.");
  const char *none = "", *names[1] = { "observed" };
  int         m = 0, n_closed = 0;
  for (int k = 0; k < K; k++) {
    int is = strcmp(id[k], "observed") == 0;
    closed[k] = is && (own || flag);
    n_closed += closed[k];
    if (flag == 1 && !own && !is) none = mi_text("%s%s\"%s\"", none, *none ? ", " : "", id[k]);
  }
  if (*none) mi_input_error("analytic", NULL, "`analytic = TRUE` needs a closed form, which only \"observed\" has; not %s. "
                                              "Use `analytic = NULL` to resample the other metrics.", none);
  int median = average_arg(&f, 0);
  metric_args(&f);

  // The depths (rc_grid()), and each sample's.
  mi_dims_read(&f, &d);
  int                n = d.n, G = 0, R = 0;
  const char *const *labels = mi_names_or_numbers(d.samples, n);
  double            *totals = mi_sample_sums(&f), *grid = dbls((size_t) (given ? n_given : steps)), last = top, high = 0;
  for (int i = 0; i < n; i++) if (totals[i] > high) high = totals[i];
  if (!top) { last = given ? 0 : high; for (int k = 0; k < n_given; k++) if (given[k] > last) last = given[k]; }
  if (given) {
    double *all = dbls((size_t) n_given);
    memcpy(all, given, (size_t) n_given * sizeof(double));
    qsort(all, (size_t) n_given, sizeof(double), cmp_double);
    for (int k = 0; k < n_given; k++) if (all[k] <= last && (!G || all[k] != grid[G - 1])) grid[G++] = all[k];
  }
  else if (last >= 1) {
    double by = (last - 1) / (steps - 1);
    for (int k = 0; k < steps; k++) {
      double v = floor(k == steps - 1 ? last : k * by + 1);
      if (!G || v != grid[G - 1]) grid[G++] = v;
    }
  }
  int  *pos = ints((size_t) n + 1), *depth = ints((size_t) n * ((size_t) G + 1)), *sam = ints((size_t) n * ((size_t) G + 1));
  char *alone = (char *) mi_alloc((size_t) n + 1, 1);   // At its own total, no depth of the grid.
  pos[0] = 0;
  for (int i = 0; i < n; i++) {
    alone[i] = 0;
    for (int k = 0; k < G && grid[k] <= totals[i]; k++) depth[R++] = (int) grid[k];
    if (totals[i] >= 1 && totals[i] <= last && (R == pos[i] || depth[R - 1] != totals[i])) { depth[R++] = (int) totals[i]; alone[i] = 1; }
    for (int r = pos[i]; r < R; r++) sam[r] = i;
    pos[i + 1] = R;
  }
  int G_used = 0;
  while (G_used < G && grid[G_used] <= high) G_used++;

  // Closed forms: expected richness, its sd, and coverage, of every row.
  size_t  RR = (size_t) R;
  double *cf = dbls(3 * RR), *val = dbls(RR * (size_t) K), *sd = dbls(RR * (size_t) K);
  init_n_ptrs(20);
  rarefaction_curve(mi_table_matrix(&f.counts, f.margin), pos, depth, R, f.cpus, cf, cf + R, cf + 2 * RR);
  free_all();

  // The others, resampled.
  const char **mine = strs((size_t) K);
  int         *at = ints((size_t) K), *rows = ints((size_t) n);
  for (int k = 0; k < K; k++) if (!closed[k]) { at[m] = k; mine[m++] = id[k]; }
  if (m && R) {
    store_t  store = store_new();
    double **got = (double **) mi_alloc((size_t) m, sizeof(double *)), **base = (double **) mi_alloc((size_t) m, sizeof(double *));
    double  *sum = dbls(RR * (size_t) m), *mean = dbls(RR * (size_t) m), *m2 = dbls(RR * (size_t) m), *all = median ? dbls(RR * (size_t) m * (size_t) times) : NULL;
    for (size_t k = 0; k < RR * (size_t) m; k++) sum[k] = mean[k] = m2[k] = 0;
    int some = 0;
    for (int k = 0; k < m; k++) { got[k] = dbls((size_t) n); base[k] = dbls((size_t) n); }
    for (int i = 0; i < n; i++) some |= alone[i];
    // (rarefy() returns a sample at its own total as it is.)
    if (some) { draw_t w = { &f, mine, m, 0, 0, alone, base, 0, NULL, NULL }; draw(&w, &store); }
    for (int t = 1; t <= times; t++) for (int j = 0; j < G_used + some; j++) {
      int n_rows = 0;
      for (int i = 0; i < n; i++) if (j == G_used ? alone[i] : totals[i] >= grid[j]) rows[n_rows++] = j == G_used ? pos[i + 1] - 1 : pos[i] + j;
      if (j < G_used) { draw_t w = { &f, mine, m, (int) grid[j], seed_of(&f, t), NULL, got, 0, NULL, NULL }; draw(&w, &store); }
      for (int k = 0; k < m; k++) for (int r = 0; r < n_rows; r++) {
        size_t c = (size_t) k * RR + (size_t) rows[r];
        double a = (j == G_used ? base : got)[k][r], delta = a - mean[c];
        sum[c]   = mi_plus(sum[c], a);
        mean[c] += delta / t;
        m2[c]   += delta * (a - mean[c]);
        if (median) all[(size_t) k * RR * (size_t) times + (size_t) (t - 1) * RR + (size_t) rows[r]] = a;
      }
    }
    for (int k = 0; k < m; k++) {
      double *v = val + (size_t) at[k] * RR, *s = sd + (size_t) at[k] * RR;
      if (median) row_medians(all + (size_t) k * RR * (size_t) times, R, times, f.cpus, v);
      for (size_t r = 0; r < RR; r++) {
        double total = sum[(size_t) k * RR + r];
        if (!median) v[r] = mean_from(total, times);
        s[r] = sd_from(m2[(size_t) k * RR + r], total, times);
      }
    }
    store_warn(&store);
  }
  for (int k = 0; k < K; k++) if (closed[k]) { memcpy(val + (size_t) k * RR, cf, RR * sizeof(double)); memcpy(sd + (size_t) k * RR, cf + R, RR * sizeof(double)); }

  // By sample, metric and depth.
  size_t       N = RR * (size_t) K, r = 0;
  const char **who = strs(N), **what = strs(N);
  int         *dep = ints(N);
  double      *col = dbls(3 * N);
  for (int i = 0; i < n; i++) for (int k = 0; k < K; k++) for (int j = pos[i]; j < pos[i + 1]; j++, r++) {
    who[r]         = labels[i];
    what[r]        = id[k];
    dep[r]         = depth[j];
    col[r]         = val[(size_t) k * RR + (size_t) j];
    col[N + r]     = sd[(size_t) k * RR + (size_t) j];
    col[2 * N + r] = cf[2 * RR + (size_t) j];
  }
  mi_node *out = mi_df_new((int) N);
  mi_df_add(out, "sample",   mi_strings(who, (int) N));
  mi_df_add(out, "metric",   mi_strings(what, (int) N));
  mi_df_add(out, "depth",    mi_ints(dep, (int) N));
  mi_df_add(out, "value",    mi_numbers(col, (int) N, NULL));
  mi_df_add(out, "sd",       mi_numbers(col + N, (int) N, NULL));
  mi_df_add(out, "coverage", mi_numbers(col + 2 * N, (int) N, NULL));
  if (N) mi_df_built(out);
  mi_set(out, "totals",   mi_numbers(totals, n, mi_strings(labels, n)));
  mi_set(out, "analytic", mi_strings(names, n_closed));
  mi_set(out, "times",    mi_int(times));
  mi_set(out, "average",  mi_string(median ? "median" : "mean"));
  mi_new_mieco(&f, out, KIND, NULL, NULL, FRAME);
  return out;
}


// rarefied_setup(): the metric, and the samples that are kept (m of them, `kept`),
// those with `depth` observations or more.
typedef struct { const char *id; int times, depth, average, sd, m, few, *kept, *at; mi_dims_t d; } setup_t;

static void rarefied_setup (mi_frame_t *f, int beta, setup_t *s) {
  s->id    = mi_match_metric(mi_frame_value(f, "metric") ? mi_frame_value(f, "metric") : mi_node_null(NULL), beta ? "beta" : "alpha");
  read_whole(f);
  s->times = times_arg(f);
  const mi_node *x = mi_frame_value(f, "depth");
  if (!mi_is_auto(x)) {
    if (mi_is_numeric(x) && x->n > 1)
      mi_input_error("depth", NULL, "`depth` must be a single whole number: one depth for every sample. To rarefy each sample to a depth of its own, use rarefy().");
    s->depth = whole_arg(f, "depth", 1, "NULL or a single whole number of at least 1");
  }
  s->average = average_arg(f, beta);
  s->sd      = mi_flag_arg(f, "sd");
  double *sums = mi_sample_sums(f);
  mi_dims_read(f, &s->d);
  int n = s->d.n;
  s->at   = ints((size_t) n);
  s->kept = ints((size_t) n);
  s->m    = s->few = 0;
  if (mi_is_auto(x)) s->depth = mi_auto_depth(f, sums, n);
  for (int i = 0; i < n; i++) if (sums[i] >= s->depth) s->kept[s->m++] = i; else s->at[s->few++] = i;
  if (s->m < 1 + beta)
    mi_input_error("depth", NULL, "Only %d of the %d samples %s at least %d observations; at least %s needed.", s->m, n, s->m == 1 ? "has" : "have", s->depth, beta ? "two are" : "one is");
  if (s->few)
    mi_warning("%d of the %d samples %s fewer than %d observations and %s dropped.", s->few, n, s->few == 1 ? "has" : "have", s->depth, s->few == 1 ? "was" : "were");
}

static void set_dropped (mi_node *out, const setup_t *s) {
  mi_set(out, "depth",   mi_int(s->depth));
  for (int i = 0; i < s->few && !s->d.samples; i++) s->at[i]++;
  mi_set(out, "dropped", s->d.samples ? mi_take(s->d.samples, s->at, s->few) : mi_ints(s->at, s->few));
}

static mi_node *run_alpha_rarefied (const mi_node *args) {

  static const char *const KIND[] = { "alpha", NULL };
  mi_frame_t f;
  setup_t    s;
  mi_frame_begin(&f, "alpha_div_rarefied", args);
  rarefied_setup(&f, 0, &s);
  metric_args(&f);
  const char *id = s.id;
  int         m = s.m, times = s.times;

  size_t   M = (size_t) m;
  double  *all = dbls(M * (size_t) times), *v = dbls(M), *acc = dbls(M), *own = dbls((size_t) times), *got[1];
  store_t  store = store_new();
  for (int t = 1; t <= times; t++) {
    got[0] = all + M * (size_t) (t - 1);
    draw_t w = { &f, &id, 1, s.depth, seed_of(&f, t), NULL, got, 0, NULL, NULL };
    draw(&w, &store);
    for (size_t i = 0; i < M; i++) acc[i] = t == 1 ? got[0][i] : mi_plus(acc[i], got[0][i]);
  }
  if (s.average == MEDIAN) row_medians(all, m, times, f.cpus, v);
  else for (size_t i = 0; i < M; i++) v[i] = mean_from(acc[i], times);

  const mi_node *names = s.d.samples ? mi_take(s.d.samples, s.kept, m) : NULL;
  mi_node       *out = mi_numbers(v, m, names);
  set_dropped(out, &s);
  if (s.sd) {
    for (size_t i = 0; i < M; i++) { for (int t = 0; t < times; t++) own[t] = all[i + M * (size_t) t]; v[i] = mi_sd(own, (size_t) times, 0); }
    mi_set(out, "sd", mi_numbers(v, m, names));
  }
  store_warn(&store);
  const char *order = "";
  double      off = fabs(f.theta - 0.5);
  if (f.theta > 1.5e-8) off /= f.theta;   // (R's all.equal().)
  if (strcmp(id, "hill") == 0 || strcmp(id, "renyi") == 0 || strcmp(id, "tsallis") == 0 || strcmp(id, "hill_phylo") == 0) order = mi_text("q = %s, ", mi_format(f.q));
  else if (strcmp(id, "bwpd") == 0 && off > 1.490116119384765625e-8) order = mi_text("theta = %s, ", mi_format(f.theta));
  mi_set(out, "method", mi_string(id));
  mi_new_mieco(&f, out, KIND, mi_text("%s (%srarefied %d\xC3\x97)", mi_metric_name(id), order, times), NULL, NOTHING);
  return out;
}


// beta_div_rarefied() (rarefied_beta_fit())
static mi_node *run_beta_rarefied (const mi_node *args) {

  static const char *const KIND[] = { "dist", NULL }, *const BASE[] = { "dist", NULL };
  mi_frame_t f;
  setup_t    s;
  mi_frame_begin(&f, "beta_div_rarefied", args);
  mi_check_arg(&f, "clust");
  rarefied_setup(&f, 1, &s);
  int     times = s.times, medoid = 0;
  size_t  N = (size_t) s.m * (size_t) (s.m - 1) / 2, T = (size_t) times;

  // `pairs` counts among the samples kept.
  const mi_node *pairs = mi_frame_value(&f, "pairs");
  if (pairs->type != MI_T_NULL) {
    mi_frame_t g = f;
    mi_table_read(mi_matrix(NULL, s.m, 1, NULL, NULL), &g.counts);
    g.margin = 1;
    mi_check_arg(&g, "pairs");
    pairs = mi_ints(g.pairs, g.n_pairs);
  }

  double        *v = dbls(N), *val = dbls(N), *sd = dbls(N), *got[1] = { v };
  const mi_node *first = NULL;
  store_t        store = store_new();
#define DRAW(t, of) do { draw_t w = { &f, &s.id, 1, s.depth, seed_of(&f, t), NULL, got, 1, of, &first }; draw(&w, &store); } while (0)
  if (s.average == MEAN) {   // A running sum, and Welford's mean and squares.
    double *mean = dbls(N);
    for (int t = 1; t <= times; t++) {
      DRAW(t, pairs);
      for (size_t i = 0; i < N; i++) {
        if (t == 1) { val[i] = mean[i] = v[i]; sd[i] = 0; continue; }
        val[i] = mi_plus(val[i], v[i]);
        double delta = v[i] - mean[i];
        mean[i] += delta / t;
        sd[i]   += delta * (v[i] - mean[i]);
      }
    }
    for (size_t i = 0; i < N; i++) { sd[i] = sd_from(sd[i], val[i], times); val[i] = mean_from(val[i], times); }
  }
  else {
    // Every draw's value of a pair at once, in blocks of pairs, whose draws are
    // made again for each.
    size_t  n = N, size = (size_t) (256.0 * 1048576 / 8 / times);
    int    *todo = ints(N);
    char   *in   = (char *) mi_alloc(N + 1, 1);
    if (size < 1) size = 1; // # nocov
    memset(in, pairs->type == MI_T_NULL, N);
    for (size_t k = 0; pairs->type != MI_T_NULL && k < pairs->n; k++) in[pairs->v.i[k] - 1] = 1;
    n = 0;
    for (size_t i = 0; i < N; i++) { if (in[i]) todo[n++] = (int) i + 1; val[i] = sd[i] = MI_NA_REAL; }
    double *M = dbls((n < size ? n : size) * T), *ssq = dbls(T * T), *mu = dbls(size < n ? size : n);
    memset(ssq, 0, T * T * sizeof(double));
    for (size_t from = 0; from == 0 || from < n; from += size) {
      size_t   b = n - from < size ? n - from : size;
      mi_node *blk = mi_ints(todo + from, (int) b);
      for (int t = 1; t <= times; t++) {
        DRAW(t, blk);
        for (size_t i = 0; i < b; i++) M[i + (size_t) (t - 1) * b] = v[todo[from + i] - 1];
      }
      if (s.average == MEDIAN) {
        row_medians(M, (int) b, times, f.cpus, mu);
        for (size_t i = 0; i < b; i++) val[todo[from + i] - 1] = mu[i];
      }
      else medoid_accum(M, (int) b, times, f.cpus, ssq);
      if (!s.sd || times < 2) continue;
      mi_row_sums(M, b, T, 1, 0, mu);
      for (size_t i = 0; i < b; i++) {
        double s2 = 0;
        for (size_t t = 0; t < T; t++) { double e = M[i + t * b] - mu[i]; s2 += e * e; }
        sd[todo[from + i] - 1] = sd_from(s2, mu[i], times);
      }
    }
    if (s.average == MEDOID) {   // The draw nearest to the others, whole.
      double *far = dbls(T);
      for (size_t i = 0; i < T * T; i++) ssq[i] = sqrt(ssq[i]);
      mi_row_sums(ssq, T, T, 0, 0, far);
      for (int t = 0; t < times; t++) if (!mi_isnan(far[t]) && (!medoid || far[t] < far[medoid - 1])) medoid = t + 1;
      DRAW(medoid, pairs);
      memcpy(val, v, N * sizeof(double));
    }
  }
#undef DRAW

  // The first draw's labels and attributes, with the new values.
  mi_node    *out   = mi_node_copy(mi_result_pool(), first), *dev;
  const char *title = mi_text("%s (rarefied %d\xC3\x97)", mi_metric_name(s.id), times);
  memcpy(out->v.d, val, N * sizeof(double));
  dev = mi_node_copy(mi_result_pool(), out);
  mi_dist_clust(&f, out);
  mi_node *clust = mi_node_get(mi_node_attr(out, ".mieco"), "clust"), *ord = mi_node_attr(out, "order");
  mi_node_set_attr(mi_result_pool(), out, ".mieco", NULL);
  set_dropped(out, &s);
  if (s.sd) {
    memcpy(dev->v.d, sd, N * sizeof(double));
    mi_node_set_attr(mi_result_pool(), dev, "method", NULL);
    mi_node_set_attr(mi_result_pool(), dev, ".mieco", NULL);
    if (ord) {
      clust_reorder(dev->v.d, s.m, ord->v.i);
      mi_set(dev, "Labels", mi_node_attr(out, "Labels"));
      mi_set(dev, "order",  ord);
    }
    mi_new_mieco(&f, dev, KIND, mi_title_of("SD", title), NULL, BASE);
    if (clust) mi_set_mieco(dev, "clust", clust);
    mi_set(out, "sd", dev);
  }
  if (medoid) mi_set(out, "medoid", mi_int(medoid));
  mi_new_mieco(&f, out, KIND, title, NULL, BASE);
  if (clust) mi_set_mieco(out, "clust", clust);
  store_warn(&store);
  return out;
}


//======================================================
// The functions' arguments, in R's order.
//======================================================
static const mi_arg_t ARGS_ACCUMULATION[] = {
  MI_ARG("counts"), MI_ARG_STR("method", "exact"), MI_ARG_NULL("groups"), MI_ARG_NULL("data"), MI_ARG_INT("permutations", 100), MI_ARG_LGL("conditioned", 1),
  MI_ARG_STR("gamma", "jack1"), MI_ARG_INT("margin", 1), MI_ARG_INT("seed", 0), MI_ARG_NULL("split"), MI_ARG_CPUS, MI_ARGS_END };
static const mi_arg_t ARGS_POOL[] = {
  MI_ARG("counts"), MI_ARG_NULL("groups"), MI_ARG_NULL("data"), MI_ARG_LGL("small_sample", 1), MI_ARG_LGL("bias_corrected", 0), MI_ARG_INT("cutoff", 10),
  MI_ARG_DBL("conf_level", 0.95), MI_ARG_INT("margin", 1), MI_ARG_CPUS, MI_ARGS_END };
static const mi_arg_t ARGS_POOL_ACCUMULATION[] = {
  MI_ARG("counts"), MI_ARG_NULL("groups"), MI_ARG_NULL("data"), MI_ARG_INT("permutations", 100), MI_ARG_LGL("abundance", 0), MI_ARG_NULL("min_sites"),
  MI_ARG_LGL("small_sample", 1), MI_ARG_NULL("bias_corrected"), MI_ARG_INT("cutoff", 10), MI_ARG_DBL("conf_level", 0.95), MI_ARG_INT("margin", 1),
  MI_ARG_INT("seed", 0), MI_ARG_NULL("split"), MI_ARG_CPUS, MI_ARGS_END };
static const mi_arg_t ARGS_HILL[] = {
  MI_ARG("counts"), MI_ARG_SEQ("q", 0, 2, 1), MI_ARG_LGL("incidence", 0), MI_ARG_NULL("groups"), MI_ARG_NULL("data"), MI_ARG_NULL("depths"), MI_ARG_NULL("max_depth"),
  MI_ARG_INT("n_depths", 40), MI_ARG_INT("n_bootstraps", 50), MI_ARG_DBL("conf_level", 0.95), MI_ARG_INT("margin", 1), MI_ARG_INT("seed", 0), MI_ARG_NULL("split"),
  MI_ARG_CPUS, MI_ARGS_END };
static const mi_arg_t ARGS_STANDARDIZE[] = {
  MI_ARG("counts"), MI_ARG_SEQ("q", 0, 2, 1), MI_ARG_LGL("incidence", 0), MI_ARG_NULL("groups"), MI_ARG_NULL("data"), MI_ARG_NULL("coverage"), MI_ARG_NULL("depth"),
  MI_ARG_INT("n_bootstraps", 50), MI_ARG_DBL("conf_level", 0.95), MI_ARG_INT("margin", 1), MI_ARG_INT("seed", 0), MI_ARG_CPUS, MI_ARGS_END };

static const mi_arg_t ARGS_CURVE[] = {
  MI_ARG("counts"), MI_ARG_STR("metric", "observed"), MI_ARG_NULL("depths"), MI_ARG_INT("n_depths", 20), MI_ARG_NULL("max_depth"), MI_ARG_INT("times", 10),
  MI_ARG_NULL("analytic"), MI_ARG_STR("average", "mean"), MI_ARG_INT("cutoff", 10), MI_ARG_INT("digits", 3), MI_ARG_NULL("tree"), MI_ARG_DBL("q", 2),
  MI_ARG_LGL("bias_corrected", 1), MI_ARG_INT("margin", 1), MI_ARG_INT("seed", 0), MI_ARG_NULL("data"), MI_ARG_NULL("split"), MI_ARG_CPUS, MI_ARG_DBL("theta", 0.5),
  MI_ARGS_END };
static const mi_arg_t ARGS_BETA_RAREFIED[] = {
  MI_ARG("counts"), MI_ARG("metric"), MI_ARG_STR("depth", "auto"), MI_ARG_INT("times", 100), MI_ARG_STR("average", "mean"), MI_ARG_LGL("sd", 0), MI_ARG_INT("margin", 1),
  MI_ARG_STR("norm", "none"), MI_ARG_STR("pseudocount", "auto"), MI_ARG_DBL("power", 1.5), MI_ARG_DBL("alpha", 0.5), MI_ARG_NULL("tree"), MI_ARG_NULL("pairs"),
  MI_ARG_NULL("clust"), MI_ARG_INT("seed", 0), MI_ARG_CPUS, MI_ARGS_END };
static const mi_arg_t ARGS_ALPHA_RAREFIED[] = {
  MI_ARG("counts"), MI_ARG("metric"), MI_ARG_STR("depth", "auto"), MI_ARG_INT("times", 100), MI_ARG_STR("average", "mean"), MI_ARG_LGL("sd", 0), MI_ARG_INT("cutoff", 10),
  MI_ARG_INT("digits", 3), MI_ARG_NULL("tree"), MI_ARG_INT("margin", 1), MI_ARG_DBL("q", 2), MI_ARG_LGL("bias_corrected", 1), MI_ARG_INT("seed", 0), MI_ARG_CPUS,
  MI_ARG_DBL("theta", 0.5), MI_ARGS_END };

const mi_fn_t FNS_CURVES[] = {
  { "species_accumulation",      run_accumulation,      ARGS_ACCUMULATION },
  { "species_pool",              run_pool,              ARGS_POOL },
  { "species_pool_accumulation", run_pool_accumulation, ARGS_POOL_ACCUMULATION },
  { "hill_extrapolation",        run_hill,              ARGS_HILL },
  { "hill_standardize",          run_standardize,       ARGS_STANDARDIZE },
  { "rarefaction_curve",         run_curve,             ARGS_CURVE },
  { "alpha_div_rarefied",        run_alpha_rarefied,    ARGS_ALPHA_RAREFIED },
  { "beta_div_rarefied", run_beta_rarefied, ARGS_BETA_RAREFIED },
  { NULL, NULL, NULL }
};
