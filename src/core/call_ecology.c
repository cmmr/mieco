// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Which features go with which samples, by name (plans/core_call.md). Ported
// from mieco's own R code (MIT, the owner's): nodf(), weighted_nodf() and
// nodf_test(), R/nestedness.r; niche_breadth(), niche_breadth_test() and
// niche_breadth_community(), R/niche_breadth.r; simper(), R/simper.r; and
// indicator_species(), R/indicator_species.r. The numbers are those files' of
// src/core/, with the notices of what they follow.

#include "eco.h"
#include "call.h"
#include "da_tests.h"
#include "indicator_species.h"
#include "nestedness.h"
#include "niche_breadth.h"
#include "simper.h"
#include "stats.h"
#include "two_sample.h"

static const char *const FRAME[] = { "data.frame", NULL }, *const NONE[] = { NULL };

static double *dbls (size_t n) { return (double *) mi_alloc(n + 1, sizeof(double)); }
static int    *ints (size_t n) { return (int *)    mi_alloc(n + 1, sizeof(int)); }

#define ONE(x) mi_numbers((double[]) { x }, 1, NULL)   // A number, NA as it is.

static void feature_table (const mi_frame_t *f, da_table_t *tab) {
  init_n_ptrs(10);
  da_table_set(mi_table_matrix(&f->counts, f->margin), NORM_NONE, 0, f->cpus, tab);
  free_all();
}


//======================================================
// nodf(), weighted_nodf() and nodf_test().
//======================================================
static const char *const NODF_TITLES[] = { "Nestedness (NODF)", "Weighted Nestedness (WNODF)" };

typedef struct { int order, wbinary; mi_dims_t d; nodf_table_t t; } nodf_input_t;

static void nodf_input (mi_frame_t *f, nodf_input_t *in) {
  mi_check_arg(f, "counts");
  mi_check_arg(f, "margin");
  mi_assert_numeric_counts(f);
  in->order   = mi_flag_arg(f, "order");
  in->wbinary = mi_frame_value(f, "wbinary") ? mi_flag_arg(f, "wbinary") : 0;
  mi_dims_read(f, &in->d);
  init_n_ptrs(20);
  nodf_table_set(mi_table_matrix(&f->counts, f->margin), &in->t);
}

// The places, from 0, of n rows (or columns) by decreasing fill, then total; or
// as they are.
static int *by_fill (const int *fill, const double *total, int n, int sorted) {
  int    *at = ints((size_t) n), *work = ints((size_t) n);
  double *k  = dbls(2 * (size_t) n);
  for (int i = 0; i < n; i++) { k[i] = -fill[i]; at[i] = i; if (total) k[n + i] = -total[i]; }
  const mi_key_t keys[] = { { k, NULL, 0 }, { k + n, NULL, 0 } };
  if (sorted) mi_order(keys, total ? 2 : 1, n, at, work);
  return at;
}

static mi_node *nodf_observed (const mi_node *args, int weighted) {

  static const char *const PARTS[] = { "nodf", "nodf_samples", "nodf_features", NULL }, *const CELLS[] = { "sample", "feature", "value", NULL };
  static const char *const KIND[] = { "nodf", NULL };
  mi_frame_t   f;
  nodf_input_t in;
  mi_frame_begin(&f, weighted ? "weighted_nodf" : "nodf", args);
  nodf_input(&f, &in);
  size_t  n = (size_t) in.d.n, D = (size_t) in.d.p, F = (size_t) in.t.F;
  double  stat[3], *cells = dbls(3 * F);
  nodf_t  r = { stat, ints(n), ints(D), dbls(n), dbls(D), ints(F), ints(F), dbls(F) };
  nodf(&in.t, weighted, !in.order, in.wbinary, &r);

  int *so = by_fill(r.row_fill, weighted ? r.row_total : NULL, in.d.n, in.order), *fo = by_fill(r.col_fill, weighted ? r.col_total : NULL, in.d.p, in.order);
  int *ps = ints(n), *pf = ints(D);
  for (size_t i = 0; i < n; i++) ps[so[i]] = (int) i + 1;
  for (size_t j = 0; j < D; j++) pf[fo[j]] = (int) j + 1;
  for (size_t k = 0; k < F; k++) {
    cells[k]         = ps[r.cell_row[k] - 1];
    cells[k + F]     = pf[r.cell_col[k] - 1];
    cells[k + 2 * F] = weighted ? r.cell_val[k] : 1;
  }
  mi_node *out = mi_numbers(stat, 3, mi_words(PARTS)), *names[2];
  for (int k = 0; k < 2; k++) {
    int len = k ? in.d.p : in.d.n;
    names[k] = mi_take(mi_strings(mi_names_or_numbers(k ? in.d.features : in.d.samples, len), len), k ? fo : so, len);
  }
  mi_set(out, "method",   mi_string(f.fn));
  mi_set(out, "order",    mi_arg_node(&f, "order"));
  mi_set(out, "fill",     ONE((double) F / ((double) n * (double) D)));
  mi_set(out, "wbinary",  weighted ? mi_arg_node(&f, "wbinary") : NULL);
  mi_set(out, "samples",  names[0]);
  mi_set(out, "features", names[1]);
  mi_set(out, "cells",    mi_matrix(cells, (int) F, 3, NULL, mi_words(CELLS)));
  mi_new_mieco(&f, out, KIND, NULL, NULL, NONE);
  return out;
}
static mi_node *run_nodf          (const mi_node *args) { return nodf_observed(args, 0); }
static mi_node *run_weighted_nodf (const mi_node *args) { return nodf_observed(args, 1); }

// nodf_summary(): list(statistic, null_mean, null_sd, z, p_value).
static mi_node *nodf_summary (double obs, const double *perm, int R, int alternative, double *pz) {
  double *null = dbls((size_t) R), mu = MI_NA_REAL, sd = MI_NA_REAL, top = 0;
  int     n = 0, ge = 0, le = 0;
  pz[0] = pz[1] = MI_NA_REAL;
  for (int k = 0; k < R; k++) if (!mi_isnan(perm[k])) null[n++] = perm[k];
  if (!mi_isnan(obs) && n) {
    mu = mi_mean(null, (size_t) n, 0);
    if (n > 1) sd = mi_sd(null, (size_t) n, 0);
    for (int k = 0; k < n; k++) {
      double a = fabs(obs), b = fabs(null[k]), tol = 1e-12 * (a > b ? a : b);
      if (b > top) top = b;
      ge += null[k] >= obs - tol;
      le += null[k] <= obs + tol;
    }
    if (n > 1 && sd > 1e-12 * top) pz[1] = (obs - mu) / sd;
    double p = alternative == 0 ? ge + 1 : alternative == 1 ? le + 1 : 2.0 * (ge < le ? ge : le) + 1;
    pz[0] = p / (n + 1.0);
    if (alternative == 2 && pz[0] > 1) pz[0] = 1;
  }
  return mi_list(5, "statistic", ONE(obs), "null_mean", ONE(mu), "null_sd", ONE(sd), "z", ONE(pz[1]), "p_value", ONE(pz[0]));
}

static mi_node *run_nodf_test (const mi_node *args) {

  static const char *const MODELS[] = { "r00", "r0", "r1", "r2", "c0", "curveball", "quasiswap", "independent_swap", "trial_swap",
                                        "swap", "tswap", "r00samp", "r0samp", "c0samp", "swshsamp" };
  static const int         SAME[]   = { 7, 8, 0, 1, 4, 6 }, SHUFFLE[] = { 0, 1, 1, 1, 2, 0, 0, 0, 0 };   // (Other names of these; how values are dealt.)
  static const char *const SIDES[]  = { "greater", "less", "two.sided", NULL };
  static const char *const WHY[]    = { "20 times the samples", "", "10 times the presences", "1,000 times the presences" };
  static const char *const PARTS[]  = { "nodf_samples", "nodf_features", NULL };
  mi_frame_t   f;
  nodf_input_t in;
  mi_frame_begin(&f, "nodf_test", args);
  int weighted = mi_flag_arg(&f, "weighted"), model = mi_choice_arg(&f, "null_model", MODELS, 9, 15);
  if (model > 8) model = SAME[model - 9];
  int side = mi_choice_arg(&f, "alternative", SIDES, 3, 3), R = (int) mi_num_arg(&f, "n_draws", 1, 1, INT_MAX, "a whole number of at least 1");
  int steps = model == 5 || model > 6, any = mi_is_auto(mi_frame_value(&f, "n_swaps"));
  int swaps = any ? -1 : (int) mi_num_arg(&f, "n_swaps", 1, 0, INT_MAX, "\"auto\" or a whole number of at least 0");
  mi_check_arg(&f, "seed");
  mi_check_arg(&f, "cpus");
  nodf_input(&f, &in);

  double      obs[3], pz[3][2];
  nodf_test_t r = { obs, dbls(3 * (size_t) R), 0, 0, 0, 0 };
  nodf_test(&in.t, weighted, !in.order, in.wbinary, model, SHUFFLE[model], R, swaps, f.seed, f.cpus, NULL, &r);
  if (any && steps)
    mi_say_chosen(&f, "n_swaps", mi_text("n_swaps = %d: %s, and at least 1,000.", r.n_swaps, WHY[model - 5]), mi_int(r.n_swaps));
  if (r.nested)
    mi_warning("No other table has the observed margins (every pair of samples is nested), so every \"%s\" null table is the observed one.", MODELS[model]);
  if (r.n_failed) // # nocov start: no such table is known
    mi_warning("%d of %d quasiswap null tables still had counts above 1 after a long run without progress; they are left out.", r.n_failed, R); // # nocov end

  mi_node *part[3];
  for (int k = 0; k < 3; k++) part[k] = nodf_summary(obs[k], r.null + (size_t) k * (size_t) R, R, side, pz[k]);
  mi_perm_test_t t = { "nodf_test", NODF_TITLES[weighted], NULL, "nodf", obs[0], R, in.d.n, r.null, mi_text("%s null tables", MODELS[model]), NULL };
  t.more = mi_list(11, "null_mean", mi_node_get(part[0], "null_mean"), "null_sd", mi_node_get(part[0], "null_sd"), "nodf_samples", part[1], "nodf_features", part[2],
                   "null_model", mi_string(MODELS[model]), "n_swaps", steps ? mi_int(r.n_swaps) : NULL, "n_greedy", model == 6 ? mi_int(r.n_greedy) : NULL,
                   "weighted", mi_arg_node(&f, "weighted"), "order", mi_arg_node(&f, "order"), "alternative", mi_string(SIDES[side]),
                   "fill", ONE((double) in.t.F / ((double) in.d.n * (double) in.d.p)));
  mi_node *out = mi_test_new(&f, &t);
  for (int k = 0; k < 2; k++) out->v.list[k + 1] = ONE(pz[0][k]);   // (By its own rules.)
  mi_set(out, "parts_perm", mi_matrix(r.null + R, R, 2, NULL, mi_words(PARTS)));
  mi_mieco_last(out);
  return out;
}


//======================================================
// niche_breadth(), niche_breadth_test() and
// niche_breadth_community().
//======================================================
static const char *const INDICES[] = { "levins", "levins_std", "shannon", "hurlbert", "feinsinger", "occurrence", NULL };
static const char        MOVED[]   = "counts (whole numbers), not proportions: the null tables move individual reads.";

typedef struct {
  int          norm, K, *state;   // Each sample's, or -1.
  const char **states;
  double      *q;                 // Or NULL.
  mi_dims_t    d;
  da_table_t   tab;
} niche_t;

// niche_resources(): positive numbers for the K states, whose sum is made 1.
static double *resources (const mi_node *x, const char *const *states, int K) {
  if (!x || x->type == MI_T_NULL) return NULL;
  const mi_node *dim = mi_node_attr(x, "dim"), *dn = mi_node_attr(x, "dimnames"), *names = mi_node_attr(x, "names");
  if (dim && dim->n == 1) { dim = NULL; names = dn && dn->type == MI_T_LIST && dn->n == 1 && dn->v.list[0]->type == MI_T_STRING ? dn->v.list[0] : NULL; }
  const double *v  = mi_is_numeric(x) ? mi_doubles(x) : NULL;
  int           ok = v && !dim, *at;
  for (size_t k = 0; ok && k < x->n; k++) ok = mi_isfinite(v[k]) && v[k] > 0;
  if (!ok) mi_input_error("resources", NULL, "`resources` must be positive numbers, one per state.");
  double *q = dbls((size_t) K);
  if (names) {
    const char **lost = (const char **) mi_alloc((size_t) K + 1, sizeof(char *));
    int          m    = mi_match_names(states, K, names->v.s, (int) names->n, &at), l = 0;
    for (int k = 0; k < K; k++) if (at[k] < 0) lost[l++] = states[k]; else q[k] = v[at[k]];
    if (m) mi_input_error("resources", NULL, "`resources` has no value for state%s %s.", m > 1 ? "s" : "", mi_name_list(lost, m));
  }
  else if (x->n != (size_t) K) mi_input_error("resources", NULL, "`resources` must have one value per state (%d), or be named by state.", K);
  else memcpy(q, v, (size_t) K * sizeof(double));
  double sum = mi_sum(q, (size_t) K, 0);
  for (int k = 0; k < K; k++) q[k] /= sum;
  return q;
}

// niche_input()
static void niche_input (mi_frame_t *f, int whole, niche_t *in) {

  static const char *const COUNTS[] = { "counts", NULL }, *const GROUPS[] = { "groups", NULL };
  static const char *const NORMS[]  = { "none", "percent", "chord", "hellinger", "binary" };
  memset(in, 0, sizeof(*in));
  mi_check_arg(f, "counts");
  mi_check_arg(f, "margin");
  if (mi_na_rule(f, COUNTS, GROUPS, 0)) { mi_check_arg(f, "counts"); mi_check_arg(f, "margin"); }
  mi_check_arg(f, "cpus");
  mi_count_values(&f->counts, "`counts`", whole ? MOVED : NULL);
  const mi_node *x = mi_frame_value(f, "norm");
  in->norm = -1;
  if (x->type == MI_T_STRING && x->n == 1 && x->v.s[0]) for (int k = 0; k < 5; k++) if (mi_same_text(x->v.s[0], NORMS[k])) in->norm = k;
  if (in->norm < 0) mi_input_error("norm", NULL, "`norm` must be one of \"none\", \"percent\", \"chord\", \"hellinger\", \"binary\".");
  mi_dims_read(f, &in->d);

  int                n      = in->d.n;
  const char *const *labels = in->d.samples ? in->d.samples->v.s : NULL;
  mi_rows_t          rows;
  char              *empty;
  mi_rows_read(f, labels, n, &rows);
  feature_table(f, &in->tab);
  mi_empty_samples_out(f, n, labels, NULL, &empty);

  in->state = ints((size_t) n);
  if (mi_frame_value(f, "groups")->type == MI_T_NULL) {
    const char *const *all = mi_names_or_numbers(in->d.samples, n);
    in->states = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
    for (int i = 0; i < n; i++) {
      in->state[i] = empty[i] ? -1 : in->K;
      if (!empty[i]) in->states[in->K++] = all[i];
    }
  }
  else {
    mi_factor_t g;
    mi_groups_of(f, "groups", &rows, labels, n, empty, &g);
    if (!g.n_levels) mi_input_error("groups", NULL, "No sample with counts has a group: every value of `groups` is NA."); // # nocov: the rule for missing values stops
    in->state  = g.code;
    in->K      = g.n_levels;
    in->states = g.levels;
    if (g.na_level >= 0) in->states[g.na_level] = NULL;
  }
  in->q = resources(mi_frame_value(f, "resources"), in->states, in->K);
}

// niche_attrs()
static void niche_end (const mi_frame_t *f, mi_node *out, const niche_t *in, int with_q) {
  static const char *const NORMS[] = { "none", "percent", "chord", "hellinger", "binary" };
  mi_set(out, "method",   mi_string(f->fn));
  mi_set(out, "n_states", mi_int(in->K));
  mi_set(out, "norm",     mi_string(NORMS[in->norm]));
  if (with_q) {
    double *q = dbls((size_t) in->K);
    for (int k = 0; k < in->K; k++) q[k] = in->q ? in->q[k] : 1.0 / in->K;
    mi_set(out, "resources", mi_numbers(q, in->K, mi_strings(in->states, in->K)));
  }
  const char *kind[] = { f->fn, "features", NULL };
  mi_new_mieco(f, out, kind, NULL, in->norm ? NORMS[in->norm] : NULL, FRAME);
}

// `feature`, `total` and `occurrence`; *vals gets the indices, by feature.
static mi_node *niche_columns (const mi_frame_t *f, const niche_t *in, double **vals) {
  int     D     = in->d.p;
  double *total = dbls((size_t) D), *v = *vals = dbls((size_t) D * NB_N_INDEX);
  int    *occ   = ints((size_t) D);
  niche_breadth(&in->tab, in->norm, in->state, in->K, in->q, f->cpus, total, v);
  for (int j = 0; j < D; j++) occ[j] = mi_isnan(v[(size_t) D * NB_OCCURRENCE + (size_t) j]) ? MI_NA_INT : (int) v[(size_t) D * NB_OCCURRENCE + (size_t) j];
  mi_node *out = mi_df_new(D);
  mi_df_add(out, "feature",    mi_strings(mi_names_or_numbers(in->d.features, D), D));
  mi_df_add(out, "total",      mi_numbers(total, D, NULL));
  mi_df_add(out, "occurrence", mi_ints(occ, D));
  return out;
}

// `index`: which of INDICES, each once, in the order given. Returns how many.
static int indices_of (const mi_frame_t *f, int *index) {
  const mi_node *x   = mi_frame_value(f, "index");
  const char    *all = "", **lost;
  int            n   = 0, m = 0;
  for (int k = 0; INDICES[k]; k++) all = mi_text("%s%s\"%s\"", all, k ? ", " : "", INDICES[k]);
  if (x->type != MI_T_STRING || !x->n || mi_any_missing(x)) mi_input_error(NULL, NULL, "`index` must be one or more of %s.", all);
  lost = (const char **) mi_alloc(x->n, sizeof(char *));
  for (size_t j = 0; j < x->n; j++) {
    int k = 0, seen = 0;
    while (INDICES[k] && strcmp(mi_choice_key(INDICES[k]), mi_choice_key(x->v.s[j])) != 0) k++;
    if (!INDICES[k]) { lost[m++] = x->v.s[j]; continue; }
    for (int i = 0; i < n; i++) seen |= index[i] == k;
    if (!seen) index[n++] = k;
  }
  if (m) mi_input_error(NULL, NULL, "`index` must be one or more of %s, not %s.", all, mi_name_list(lost, m));
  return n;
}

static mi_node *run_niche_breadth (const mi_node *args) {
  mi_frame_t f;
  niche_t    in;
  double    *v;
  int        index[NB_N_INDEX], with_q = 0, more = 0;
  mi_frame_begin(&f, "niche_breadth", args);
  int n = indices_of(&f, index);
  niche_input(&f, 0, &in);
  mi_node *out = niche_columns(&f, &in, &v);
  for (int k = 0; k < n; k++) {
    with_q |= index[k] == NB_HURLBERT || index[k] == NB_FEINSINGER;
    if (index[k] == NB_OCCURRENCE) continue;
    more = 1;
    mi_df_add(out, INDICES[index[k]], mi_numbers(v + (size_t) index[k] * (size_t) in.d.p, in.d.p, NULL));
  }
  if (!more) mi_df_built(out);
  niche_end(&f, out, &in, with_q);
  return out;
}

static mi_node *run_niche_breadth_test (const mi_node *args) {

  static const char *const MODELS[] = { "quasiswap_count", "r2dtable", "quasiswap" }, *const CLASSES[] = { "specialist", "neutral", "generalist" };
  mi_frame_t f;
  niche_t    in;
  double    *v;
  mi_frame_begin(&f, "niche_breadth_test", args);
  int    index = mi_choice_arg(&f, "index", INDICES, 6, 6), model = mi_choice_arg(&f, "null_model", MODELS, 2, 3) == 1;
  double conf  = mi_conf_level(&f);
  int    R     = (int) mi_num_arg(&f, "n_draws", 1, 1, INT_MAX, "a whole number of at least 1");
  mi_check_arg(&f, "seed");
  niche_input(&f, 1, &in);
  int           D = in.d.p, *cls = ints((size_t) D);
  double       *x = dbls(10 * (size_t) D), probs[2] = { (1 - conf) / 2, (1 + conf) / 2 };
#define COL(k) (x + (size_t) (k) * (size_t) D)
  niche_test_t  t = { COL(0), COL(1), COL(2), COL(3), COL(4), COL(5), COL(6), COL(7), NULL };
  double       *z = COL(8), *p = COL(9);
#undef COL
  int failed = niche_breadth_test(&in.tab, in.norm, in.state, in.K, in.q, index, !model, R, f.seed, NULL, probs, 256.0 * 1048576, f.cpus, &t);
  if (failed) // # nocov start: no such table is known
    mi_warning("The fill of %d of %d null tables could not be restored to the observed one (no 2 x 2 move changed it in a long run); they are used as they are.", failed, R); // # nocov end
  for (int j = 0; j < D; j++) {
    double obs = t.obs[j], low = t.lower[j], up = t.upper[j], a = fabs(obs), few = t.n_ge[j] < t.n_le[j] ? t.n_ge[j] : t.n_le[j];
    z[j]   = !mi_isnan(t.null_sd[j]) && t.null_sd[j] > 1e-12 * fabs(t.null_mean[j]) ? (obs - t.null_mean[j]) / t.null_sd[j] : MI_NA_REAL;
    p[j]   = 2 * (few + 1) / (t.n_used[j] + 1);
    if (p[j] > 1) p[j] = 1;
    cls[j] = mi_isnan(obs) || mi_isnan(low) ? -1 : low - obs > 1e-12 * (a > fabs(low) ? a : fabs(low)) ? 0 : obs - up > 1e-12 * (a > fabs(up) ? a : fabs(up)) ? 2 : 1;
  }
  mi_node    *out = niche_columns(&f, &in, &v);
  mi_factor_t g   = { D, cls, 3, (const char **) CLASSES, 0, NULL, -1 };
  static const char *const NAMES[] = { "obs", "null_mean", "null_sd", "lower", "upper" };
  for (int k = 0; k < 5; k++) mi_df_add(out, NAMES[k], mi_numbers(x + (size_t) k * (size_t) D, D, NULL));
  mi_df_add(out, "z",       mi_numbers(z, D, NULL));
  mi_df_add(out, "p_value", mi_numbers(p, D, NULL));
  mi_df_add(out, "class",   mi_factor_node(&g));
  mi_df_built(out);
  niche_end(&f, out, &in, index == NB_HURLBERT || index == NB_FEINSINGER);
  mi_set(out, "index",      mi_string(INDICES[index]));
  mi_set(out, "null_model", mi_string(MODELS[model]));
  mi_set(out, "n_draws",    mi_int(R));
  mi_set(out, "conf_level", mi_dbl(conf));
  mi_mieco_last(out);
  return out;
}

static mi_node *run_niche_community (const mi_node *args) {

  mi_frame_t f;
  mi_dims_t  d;
  mi_frame_begin(&f, "niche_breadth_community", args);
  int index = mi_choice_arg(&f, "index", INDICES, 6, 6), weighted = mi_flag_arg(&f, "weighted"), *at;
  mi_check_arg(&f, "counts");
  mi_check_arg(&f, "margin");
  mi_check_arg(&f, "cpus");
  mi_count_values(&f.counts, "`counts`", NULL);
  mi_dims_read(&f, &d);

  const mi_node *x = mi_frame_value(&f, "breadth"), *kind = mi_node_get(mi_node_attr(x, ".mieco"), "kind"), *col = NULL, *names = NULL;
  if (x->type == MI_T_NULL) {
    mi_node *own = mi_list(4, "counts", mi_frame_value(&f, "counts"), "index", mi_string(INDICES[index]), "margin", mi_int(f.margin), "cpus", mi_int(f.cpus));
    x    = mi_call("niche_breadth", own, mi_result_pool());
    kind = mi_node_get(mi_node_attr(x, ".mieco"), "kind");
  }
  if (kind && kind->n && strcmp(kind->v.s[0], "niche_breadth") == 0) {
    col = mi_node_get(x, INDICES[index]);
    if (!col)
      mi_input_error("breadth", NULL, "`breadth` has no column '%s': compute it with niche_breadth(index = '%s'), or set `index` to one of its columns.", INDICES[index], INDICES[index]);
    names = mi_node_get(x, "feature");
  }
  else if (mi_is_numeric(x) && !mi_node_attr(x, "dim")) { col = x; names = mi_node_attr(x, "names"); }
  else mi_input_error("breadth", NULL, "`breadth` must be a niche_breadth() result or a numeric vector.");
  const double *v = mi_doubles(col);
  double       *b = dbls((size_t) d.p);
  int           by_name = names && d.features;
  if (by_name) mi_match_names(d.features->v.s, d.p, names->v.s, (int) names->n, &at);
  else if (col->n != (size_t) d.p) mi_input_error("breadth", NULL, "`breadth` must have one value per feature of `counts` (%d) or be named by feature.", d.p);
  for (int j = 0; j < d.p; j++) {
    int k = by_name ? at[j] : j;
    b[j] = k >= 0 && mi_isfinite(v[k]) ? v[k] : MI_NA_REAL;
  }
  da_table_t tab;
  double    *out = dbls((size_t) d.n);
  feature_table(&f, &tab);
  niche_breadth_community(&tab, b, weighted, out);
  return mi_numbers(out, d.n, d.samples);
}


//======================================================
// simper()
//======================================================

// induced_perms(): each permutation of all the samples, as one of the m samples
// `idx`: from each, on to the next of them.
static const int *induced (const mi_perms_t *p, int n, const int *idx, int m) {
  int *pos = ints((size_t) n), *out = ints((size_t) p->n * (size_t) m);
  for (int i = 0; i < n; i++) pos[i] = -1;
  for (int i = 0; i < m; i++) pos[idx[i]] = i;
  for (int r = 0; r < p->n; r++) for (int i = 0; i < m; i++) {
    int to = idx[i];
    do to = p->perms[(size_t) r * (size_t) n + (size_t) to]; while (pos[to] < 0);
    out[(size_t) r * (size_t) m + (size_t) i] = pos[to];
  }
  return out;
}

static mi_node *run_simper (const mi_node *args) {

  static const char *const COUNTS[] = { "counts", NULL }, *const VARS[] = { "groups", "strata", NULL };
  mi_frame_t    f;
  mi_dims_t     d;
  mi_perms_t    pm;
  mi_variable_t var;
  mi_factor_t   g;
  mi_frame_begin(&f, "simper", args);
  const mi_node *nm = mi_frame_value(&f, "norm");
  if (nm->type == MI_T_STRING && nm->n == 1 && nm->v.s[0] && (mi_same_text(nm->v.s[0], "clr") || mi_same_text(nm->v.s[0], "rclr") || mi_same_text(nm->v.s[0], "log")))
    mi_input_error("norm", NULL, "`norm = '%s'` gives negative values, which Bray-Curtis can't use. Use 'none', 'percent', 'chord', 'hellinger', or 'binary'.", nm->v.s[0]);
  mi_check_arg(&f, "counts");
  mi_check_arg(&f, "norm");
  mi_check_arg(&f, "margin");
  if (mi_na_rule(&f, COUNTS, VARS, 0)) { mi_check_arg(&f, "counts"); mi_check_arg(&f, "margin"); }
  mi_check_arg(&f, "seed");
  mi_check_arg(&f, "cpus");
  const char *method = mi_pairwise_method(&f, 1, 1);
  mi_dims_read(&f, &d);
  int                n = d.n, p = d.p;
  size_t             P = (size_t) p;
  const char *const *labels = d.samples ? d.samples->v.s : NULL;
  memset(&pm, 0, sizeof(pm));
  mi_perms_read(&f, n, &pm);
  mi_test_groups(&f, labels, n, "`counts`", &var);
  mi_perms_strata(&pm, mi_sample_values(&f, "strata", labels, n, "`counts`"));
  mi_factor_read(var.values, "groups", &g);
  int K = g.n_levels, Q = K * (K - 1) / 2;
  if (K < 2) mi_input_error("groups", NULL, "`groups` must have at least two different values.");
  if (pm.given && pm.strata) mi_input_error(NULL, NULL, "Give `strata` or a `permutations` matrix, not both.");

  simper_table_t tab;
  double        *tot = dbls((size_t) n), *means = dbls(P * (size_t) K);
  init_n_ptrs(10);
  simper_table(mi_table_matrix(&f.counts, f.margin), f.norm, f.cpus, &tab);
  simper_means(&tab, g.code, K, tot, means);
  int *empty = ints((size_t) n), m = 0;
  for (int i = 0; i < n; i++) if (tot[i] == 0) empty[m++] = i;
  if (m) {
    const char *all = "";
    for (int k = 0; k < m && k < 10; k++) all = mi_text("%s%s%s", all, k ? ", " : "", labels ? (labels[empty[k]] ? labels[empty[k]] : "NA") : mi_text("%d", empty[k] + 1));
    mi_input_error(NULL, NULL, "Samples with no counts: %s%s. Bray-Curtis is undefined between two empty samples; remove them first.", all,
                   m > 10 ? mi_text(", and %d more", m - 10) : "");
  }

  // A block of rows for each pair of groups, by decreasing average.
  enum { AVERAGE, SD, RATIO, MEAN_A, MEAN_B, CUMSUM, P_VALUE, P_ADJUSTED, N_COLUMNS };
  static const char *const COLUMNS[] = { "average", "sd", "ratio", "mean_a", "mean_b", "cumsum", "p_value", "p_adjusted" };
  size_t       N    = (size_t) Q * P;
  double      *col  = dbls(N * N_COLUMNS), *S = dbls(P), *ss = dbls(P), *run = dbls(P), *overall = dbls((size_t) Q);
  int         *count = ints(P), *ord = ints(P), *work = ints(P), *idx = ints((size_t) n), *lab = ints((size_t) n), *zero = ints(P);
  const char **pair = (const char **) mi_alloc(N + 1, sizeof(char *)), **taxon = (const char **) mi_alloc(N + 1, sizeof(char *)), **label = (const char **) mi_alloc((size_t) Q + 1, sizeof(char *));
  const char *const *taxa = mi_names_or_numbers(d.features, p);
  memset(zero, 0, (P + 1) * sizeof(int));
  for (int a = 0, q = 0; a < K; a++) for (int b = a + 1; b < K; b++, q++) {
    int n1 = 0, n2 = 0;
    m = 0;
    for (int i = 0; i < n; i++) if (g.code[i] == a || g.code[i] == b) { lab[m] = g.code[i] == b; n1 += !lab[m]; n2 += lab[m]; idx[m++] = i; }
    perm_source_t ps;
    double        np = (double) n1 * n2;
    const int    *own = pm.strata ? mi_ranks_of(pm.strata, idx, m) : NULL;
    if (pm.n) perm_source_set(&ps, m, pm.given ? induced(&pm, n, idx, m) : NULL, own, pair_seed(f.seed, q + 1));
    simper_pair(&tab, tot, m, idx, lab, pm.n ? &ps : NULL, pm.n, f.cpus, S, ss, count);
    for (int j = 0; j < p; j++) S[j] /= np;
    const mi_key_t by = { S, NULL, 1 };
    mi_order(&by, 1, p, ord, work);
    overall[q] = mi_sum(S, P, 0);
    label[q]   = mi_text("%s-%s", g.levels[a], g.levels[b]);
    double *at = col + (size_t) q * P;
#define AT(c, k) at[(size_t) (c) * N + (size_t) (k)]
    for (int k = 0; k < p; k++) run[k] = S[ord[k]];
    mi_cumsum(run, P, run);
    for (int k = 0; k < p; k++) {
      int j = ord[k];
      pair[(size_t) q * P + (size_t) k]  = label[q];
      taxon[(size_t) q * P + (size_t) k] = taxa[j];
      AT(AVERAGE, k) = S[j];
      AT(SD, k)      = np > 1 ? sqrt(ss[j] / (np - 1)) : MI_NA_REAL;
      AT(RATIO, k)   = S[j] / AT(SD, k);
      AT(MEAN_A, k)  = means[(size_t) a * P + (size_t) j];
      AT(MEAN_B, k)  = means[(size_t) b * P + (size_t) j];
      AT(CUMSUM, k)  = run[k] / overall[q];
      AT(P_VALUE, k) = pm.n && S[j] != 0 ? (count[j] + 1) / (pm.n + 1.0) : MI_NA_REAL;
    }
    mi_adjust_by(&AT(P_VALUE, 0), zero, p, method, &AT(P_ADJUSTED, 0));
#undef AT
  }
  mi_node *out = mi_df_new((int) N);
  mi_df_add(out, "pair",    mi_strings(pair, (int) N));
  mi_df_add(out, "feature", mi_strings(taxon, (int) N));
  for (int c = 0; c < N_COLUMNS; c++) mi_df_add(out, COLUMNS[c], mi_numbers(col + (size_t) c * N, (int) N, NULL));
  static const char *const KIND[] = { "simper", "features", NULL };
  mi_set(out, "overall",     mi_numbers(overall, Q, mi_strings(label, Q)));
  mi_set(out, "n_perm",      mi_int(pm.n));
  mi_set(out, "p_adjust",    mi_string(method));
  mi_set(out, "permutation", mi_string(pm.given ? "supplied matrix" : pm.strata ? "within strata" : "free"));
  mi_new_mieco(&f, out, KIND, NULL, f.norm == NORM_NONE ? NULL : mi_norm_id(f.norm), FRAME);
  return out;
}


//======================================================
// indicator_species()
//======================================================
static const char *const INDSP[] = { "indval", "indval_g", "r", "r_g" };

// The combinations of the K groups, by their number of groups, then by the
// groups' places: indicspecies' order. `mask`: bit k is group k.
typedef struct { int n, *mask, *id, *size; const char **name; } combos_t;

static double offset (int K, int size) { double s = 0; for (int k = 1; k < size; k++) s += mi_choose(K, k); return s; }   // How many are smaller.

static int bits (int mask) { int n = 0; for (; mask; mask &= mask - 1) n++; return n; }

static double rank_of (int mask, int K) {
  int    size = bits(mask), j = 0;
  double r    = 0;
  for (int v = 0; v < K && j < size; v++) if (mask >> v & 1) j++; else r += mi_choose(K - v - 1, size - j - 1);
  return offset(K, size) + r + 1;
}

static int unrank (double id, int K) {
  int size = 1, mask = 0;
  while (id > offset(K, size + 1)) size++;
  double r = id - offset(K, size) - 1;
  for (int v = 0, j = 0; j < size; v++) {
    double c = mi_choose(K - v - 1, size - j - 1);
    if (c <= r) r -= c; else { mask |= 1 << v; j++; }
  }
  return mask;
}

// The groups that `s` names, joined with "+", none twice and not of `used`; 0
// for none. (Their names may hold a "+" too.)
static int parse_combo (const char *s, const char *const *lev, int K, int used) {
  for (int k = 0; k < K; k++) if (!(used >> k & 1) && strcmp(lev[k], s) == 0) return 1 << k;
  for (int k = 0; k < K; k++) {
    size_t n = strlen(lev[k]);
    if (used >> k & 1 || strncmp(s, lev[k], n) != 0 || s[n] != '+' || !s[n + 1]) continue;
    int rest = parse_combo(s + n + 1, lev, K, used | 1 << k);
    if (rest) return rest | 1 << k;
  }
  return 0;
}

static int order_arg (const mi_frame_t *f, const char *name) { return (int) mi_num_arg(f, name, 1, 1, INT_MAX, "a whole number of at least 1"); }

static void read_combos (const mi_frame_t *f, const char *const *lev, int K, int index, combos_t *out) {

  const mi_node *x   = mi_frame_value(f, "combinations");
  int            low = order_arg(f, "min_order"), high = mi_frame_value(f, "max_order")->type == MI_T_NULL ? K : order_arg(f, "max_order"), n = 0, *mask;
  double         all = 0;
  if (high > K)   mi_input_error("max_order", NULL, "`max_order` must be at most the number of groups (%d).", K);
  if (low > high) mi_input_error("min_order", NULL, "`min_order` must not be larger than `max_order` (%d).", high);
  int corr = index > 1;
  if (corr && high > K - 1) high = K - 1;   // (The correlations are undefined for all the groups together.)
  if (low > high)
    mi_input_error("min_order", NULL, "With `index = '%s'`, the combination of all the groups can't be tested (there are no other samples): `min_order` must be "
                   "less than the number of groups (%d).", INDSP[index], K);

  if (x->type == MI_T_NULL) {
    for (int size = low; size <= high; size++) all += mi_choose(K, size);
    if (all > 1048576)
      mi_input_error("max_order", NULL, "%d groups have %s combinations of %d to %d groups, more than 2^20: set `max_order` or `combinations`.", K, mi_big_number(all), low, high);
    mask = ints((size_t) all);
    for (int size = low; size <= high; size++) for (double id = offset(K, size) + 1; id <= offset(K, size + 1); id++) mask[n++] = unrank(id, K);
  }
  else {
    mask = ints(x->n);
    if (mi_is_numeric(x)) {
      const double *v  = mi_doubles(x);
      int           ok = x->n > 0;
      double        most = ldexp(1, K) - 1;
      for (size_t k = 0; ok && k < x->n; k++) ok = v[k] >= 1 && v[k] <= most && floor(v[k]) == v[k];
      if (!ok) mi_input_error("combinations", NULL, "`combinations` must be names of groups or combinations, or whole numbers from 1 to %.0f (the combination ids).", most);
      for (size_t k = 0; k < x->n; k++) mask[n++] = unrank(v[k], K);
    }
    else if (x->type == MI_T_STRING || mi_node_inherits(x, "factor")) {
      const char **s = mi_labels(x);
      int          ok = x->n > 0;
      for (size_t k = 0; ok && k < x->n; k++) ok = !mi_is_missing(x, k) && s[k];
      if (!ok) mi_input_error("combinations", NULL, "`combinations` must not be empty or contain NAs.");
      for (size_t k = 0; k < x->n; k++) if (!(mask[n++] = parse_combo(s[k], lev, K, 0))) {
        const char *groups = "";
        for (int j = 0; j < K && j < 10; j++) groups = mi_text("%s%s\"%s\"", groups, j ? ", " : "", lev[j]);
        mi_input_error("combinations", NULL, "`combinations`: \"%s\" is not a group or a combination of groups joined with \"+\". The groups are %s%s.", s[k], groups,
                       K > 10 ? mi_text(", and %d more", K - 10) : "");
      }
    }
    else mi_input_error("combinations", NULL, "`combinations` must be NULL, names of groups or combinations (such as \"a+b\"), or combination ids.");
    int m = 0;
    for (int k = 0; k < n; k++) if (bits(mask[k]) >= low && bits(mask[k]) <= high) mask[m++] = mask[k];
    if (!m)
      mi_input_error("combinations", NULL, "None of `combinations` has %d to %d groups%s.", low, high,
                     corr ? " (the combination of all the groups can't be tested with correlations)" : "");
    // In their order, each once.
    double *id  = dbls((size_t) m);
    int    *ord = ints((size_t) m), *work = ints((size_t) m), *own = ints((size_t) m);
    for (int k = 0; k < m; k++) id[k] = rank_of(mask[k], K);
    const mi_key_t by = { id, NULL, 0 };
    mi_order(&by, 1, m, ord, work);
    n = 0;
    for (int k = 0; k < m; k++) if (!k || id[ord[k]] != id[ord[k - 1]]) own[n++] = mask[ord[k]];
    mask = own;
  }

  out->n    = n;
  out->mask = mask;
  out->id   = ints((size_t) n);
  out->size = ints((size_t) n);
  out->name = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
  for (int k = 0; k < n; k++) {
    out->id[k]   = (int) rank_of(mask[k], K);
    out->size[k] = bits(mask[k]);
    out->name[k] = "";
    for (int v = 0; v < K; v++) if (mask[k] >> v & 1) out->name[k] = mi_text("%s%s%s", out->name[k], *out->name[k] ? "+" : "", lev[v]);
  }
}

static mi_node *run_indicator_species (const mi_node *args) {

  static const char *const COUNTS[] = { "counts", NULL }, *const VARS[] = { "groups", "strata", NULL };
  mi_frame_t    f;
  mi_dims_t     d;
  mi_perms_t    pm;
  mi_variable_t var;
  mi_factor_t   g;
  mi_frame_begin(&f, "indicator_species", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  mi_check_arg(&f, "counts");
  mi_check_arg(&f, "margin");
  if (mi_na_rule(&f, COUNTS, VARS, 0)) { mi_check_arg(&f, "counts"); mi_check_arg(&f, "margin"); }
  mi_check_arg(&f, "seed");
  mi_check_arg(&f, "cpus");

  // indsp_index(): by its letters alone. (All four are the default: the first.)
  const mi_node *x = mi_frame_value(&f, "index");
  int index = -1, four = x->type == MI_T_STRING && x->n == 4 && !x->n_attr;
  static const char *const DEFAULT[] = { "indval_g", "indval", "r", "r_g" };
  for (int k = 0; k < 4 && four; k++) four = x->v.s[k] && strcmp(x->v.s[k], DEFAULT[k]) == 0;
  if (four) index = 1;
  else if (x->type == MI_T_STRING && x->n == 1 && x->v.s[0]) {
    char *s = (char *) mi_letters(x->v.s[0], strlen(x->v.s[0]));
    for (int k = 0; k < 4; k++) if (strcmp(s, mi_letters(INDSP[k], strlen(INDSP[k]))) == 0) index = k;
  }
  if (index < 0) mi_input_error("index", NULL, "`index` must be one of 'indval_g', 'indval', 'r', or 'r_g'.");
  int negative = mi_flag_arg(&f, "negative");
  if (negative && index < 2)
    mi_input_error("negative", NULL, "`negative = TRUE` is only for `index = 'r'` or `'r_g'`: the indicator values are never negative.");
  double alpha;
  if (!mi_one_number(mi_frame_value(&f, "alpha"), &alpha) || alpha <= 0 || alpha >= 1)
    mi_input_error("alpha", NULL, "`alpha` must be a single number strictly between 0 and 1.");
  const char *method = mi_pairwise_method(&f, 1, 1);
  mi_dims_read(&f, &d);
  int                n = d.n, D = d.p;
  const char *const *labels = d.samples ? d.samples->v.s : NULL;
  memset(&pm, 0, sizeof(pm));
  mi_perms_read(&f, n, &pm);
  mi_test_groups(&f, labels, n, "`counts`", &var);
  mi_perms_strata(&pm, mi_sample_values(&f, "strata", labels, n, "`counts`"));
  mi_groups_read(var.values, "groups", &g);
  int K = g.n_levels;
  if (K < 2)  mi_input_error("groups", NULL, "`groups` must have at least two different values.");
  if (K > 30) mi_input_error("groups", NULL, "`groups` has %d groups; at most 30 are allowed.", K);
  if (pm.given && pm.strata) mi_input_error(NULL, NULL, "Give `strata` or a `permutations` matrix, not both.");
  combos_t cmb;
  read_combos(&f, g.levels, K, index, &cmb);

  da_table_t    tab;
  perm_source_t ps;
  size_t        N = (size_t) D;
  double       *stat = dbls(5 * N), *a = stat + D, *b = a + D, *p = b + D, *q = p + D, *means = dbls(N * (size_t) K);
  int          *best = ints(N), *count = ints(N), *id = ints(N), *size = ints(N), *zero = ints(N);
  feature_table(&f, &tab);
  if (pm.n) mi_perms_source(&f, &pm, n, &ps);
  indicator_species(&tab, g.code, K, cmb.mask, cmb.n, index, negative, pm.n ? &ps : NULL, pm.n, f.cpus, best, stat, a, b, count, means, NULL);
  const char **name   = (const char **) mi_alloc(N + 1, sizeof(char *));
  mi_node     *reject = mi_node_new(mi_result_pool(), MI_T_LOGICAL, N);
  memset(zero, 0, (N + 1) * sizeof(int));
  for (int j = 0; j < D; j++) {
    int k   = best[j] == MI_NA_INT ? -1 : best[j] - 1;
    name[j] = k < 0 ? NULL : cmb.name[k];
    id[j]   = k < 0 ? MI_NA_INT : cmb.id[k];
    size[j] = k < 0 ? MI_NA_INT : cmb.size[k];
    if (k < 0) stat[j] = MI_NA_REAL;
    if (index > 1) a[j] = b[j] = MI_NA_REAL;
    p[j] = pm.n && count[j] != MI_NA_INT ? (count[j] + 1) / (pm.n + 1.0) : MI_NA_REAL;
  }
  mi_adjust_by(p, zero, D, method, q);
  for (int j = 0; j < D; j++) reject->v.i[j] = !mi_isnan(q[j]) && q[j] <= alpha;

  const char *const *features = mi_names_or_numbers(d.features, D);
  mi_node *out = mi_df_new(D), *by_group = mi_matrix(NULL, K, D, mi_strings(g.levels, K), mi_strings(features, D)), *ids = mi_ints(cmb.id, cmb.n);
  for (int j = 0; j < D; j++) for (int k = 0; k < K; k++) by_group->v.d[(size_t) j * (size_t) K + (size_t) k] = means[(size_t) k * N + (size_t) j];
  mi_set(ids, "names", mi_strings(cmb.name, cmb.n));
  mi_df_add(out, "feature",        mi_strings(features, D));
  mi_df_add(out, "combination",    mi_strings(name, D));
  mi_df_add(out, "combination_id", mi_ints(id, D));
  mi_df_add(out, "n_groups",       mi_ints(size, D));
  mi_df_add(out, "stat",           mi_numbers(stat, D, NULL));
  mi_df_add(out, "a",              mi_numbers(a, D, NULL));
  mi_df_add(out, "b",              mi_numbers(b, D, NULL));
  mi_df_add(out, "p_value",        mi_numbers(p, D, NULL));
  mi_df_add(out, "p_adjusted",     mi_numbers(q, D, NULL));
  mi_df_add(out, "reject",         reject);
  static const char *const KIND[] = { "indicator_species", "da", "features", NULL };
  mi_set(out, "method",       mi_string(f.fn));
  mi_set(out, "index",        mi_string(INDSP[index]));
  mi_set(out, "groups",       mi_strings(g.levels, K));
  mi_set(out, "combinations", ids);
  mi_set(out, "alpha",        mi_dbl(alpha));
  mi_set(out, "p_adjust",     mi_string(method));
  mi_set(out, "n_perm",       mi_int(pm.n));
  mi_set(out, "permutation",  mi_string(pm.given ? "supplied matrix" : pm.strata ? "within strata" : "free"));
  mi_set(out, "means",        by_group);
  mi_set(out, "n_samples",    mi_int(n));
  mi_new_mieco(&f, out, KIND, NULL, NULL, FRAME);
  return out;
}


//======================================================
// The table.
//======================================================
static const mi_arg_t ARGS_NODF[] = { MI_ARG("counts"), MI_ARG_LGL("order", 1), MI_ARG_INT("margin", 1), MI_ARGS_END };
static const mi_arg_t ARGS_WNODF[] = { MI_ARG("counts"), MI_ARG_LGL("order", 1), MI_ARG_LGL("wbinary", 0), MI_ARG_INT("margin", 1), MI_ARGS_END };
static const mi_arg_t ARGS_NODF_TEST[] = {
  MI_ARG("counts"), MI_ARG_LGL("weighted", 0), MI_ARG_LGL("order", 1), MI_ARG_STR("null_model", "curveball"), MI_ARG_INT("n_draws", 999),
  MI_ARG_STR("n_swaps", "auto"), MI_ARG_STR("alternative", "greater"), MI_ARG_LGL("wbinary", 0), MI_ARG_INT("margin", 1), MI_ARG_INT("seed", 0), MI_ARG_CPUS, MI_ARGS_END };
static const mi_arg_t ARGS_NICHE[] = {
  MI_ARG("counts"), MI_ARG_STR("index", "levins_std"), MI_ARG_NULL("groups"), MI_ARG_NULL("data"), MI_ARG_NULL("resources"), MI_ARG_STR("norm", "percent"),
  MI_ARG_INT("margin", 1), MI_ARG_CPUS, MI_ARGS_END };
static const mi_arg_t ARGS_NICHE_TEST[] = {
  MI_ARG("counts"), MI_ARG_STR("index", "levins_std"), MI_ARG_NULL("groups"), MI_ARG_NULL("data"), MI_ARG_NULL("resources"), MI_ARG_STR("norm", "percent"),
  MI_ARG_STR("null_model", "quasiswap_count"), MI_ARG_INT("n_draws", 1000), MI_ARG_DBL("conf_level", 0.95), MI_ARG_INT("margin", 1), MI_ARG_INT("seed", 0),
  MI_ARG_CPUS, MI_ARGS_END };
static const mi_arg_t ARGS_COMMUNITY[] = {
  MI_ARG("counts"), MI_ARG_NULL("breadth"), MI_ARG_LGL("weighted", 1), MI_ARG_STR("index", "levins_std"), MI_ARG_INT("margin", 1), MI_ARG_CPUS, MI_ARGS_END };
static const mi_arg_t ARGS_SIMPER[] = {
  MI_ARG("counts"), MI_ARG("groups"), MI_ARG_NULL("data"), MI_ARG_INT("margin", 1), MI_ARG_STR("norm", "none"), MI_ARG_STR("p_adjust", "BH"),
  MI_ARG_INT("permutations", 999), MI_ARG_NULL("strata"), MI_ARG_INT("seed", 0), MI_ARG_CPUS, MI_ARGS_END };
static const mi_arg_t ARGS_INDSP[] = {
  MI_ARG("counts"), MI_ARG("groups"), MI_ARG_NULL("data"), MI_ARG_INT("margin", 1), MI_ARG_CHOICES("index", "indval_g indval r r_g"), MI_ARG_INT("min_order", 1),
  MI_ARG_NULL("max_order"), MI_ARG_NULL("combinations"), MI_ARG_LGL("negative", 0), MI_ARG_DBL("alpha", 0.05), MI_ARG_STR("p_adjust", "BH"),
  MI_ARG_INT("permutations", 999), MI_ARG_NULL("strata"), MI_ARG_INT("seed", 0), MI_ARG_NULL("split"), MI_ARG_CHOICES("split_adjust", "all level"),
  MI_ARG_CPUS, MI_ARGS_END };

const mi_fn_t FNS_ECOLOGY[] = {
  { "nodf",                    run_nodf,               ARGS_NODF },
  { "weighted_nodf",           run_weighted_nodf,      ARGS_WNODF },
  { "nodf_test",               run_nodf_test,          ARGS_NODF_TEST },
  { "niche_breadth",           run_niche_breadth,      ARGS_NICHE },
  { "niche_breadth_test",      run_niche_breadth_test, ARGS_NICHE_TEST },
  { "niche_breadth_community", run_niche_community,    ARGS_COMMUNITY },
  { "simper",                  run_simper,             ARGS_SIMPER },
  { "indicator_species",       run_indicator_species,  ARGS_INDSP },
  { NULL, NULL, NULL }
};
