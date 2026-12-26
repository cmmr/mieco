// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Models of how communities come about and change, by name (plans/core_call.md).
// Ported from mieco's own R code (MIT, the owner's): neutral_model(),
// R/neutral_model.r; stochasticity_ratio(), R/stochasticity_ratio.r; and titan(),
// R/titan.r. The numbers are those files' of src/core/, with the notices of what
// they follow.

#include "eco.h"
#include "call.h"
#include "da_tests.h"
#include "neutral_model.h"
#include "select.h"
#include "stats.h"
#include "stochasticity_ratio.h"
#include "titan.h"
#include "two_sample.h"

static const char *const FRAME[] = { "data.frame", NULL };

static double *dbls (size_t n) { return (double *) mi_alloc(n + 1, sizeof(double)); }
static int    *ints (size_t n) { return (int *)    mi_alloc(n + 1, sizeof(int)); }

static void table_of (const mi_table_t *t, int margin, int cpus, da_table_t *tab) {
  init_n_ptrs(10);
  da_table_set(mi_table_matrix(t, margin), NORM_NONE, 0, cpus, tab);
  free_all();
}


//======================================================
// neutral_model()
//======================================================
static const char COUNTS_ONLY[] = "counts (whole numbers), not proportions: the reads per sample, N, set the detection limit 1/N.";

// neutral_pool(): the features' shares of all the counts of `pool`, for those of
// `counts`, some of which are `present`.
static double *pool_shares (const mi_frame_t *f, const mi_dims_t *d, const char *const *features, const char *present) {

  const mi_node *x = mi_frame_value(f, "pool");
  mi_table_t     t;
  mi_table_read(x, &t);
  if (t.form == MI_TABLE_NONE) mi_input_error("pool", NULL, "`pool`: `counts` must be a valid numeric matrix, with at least one sample and one feature.");
  int            margin = t.margin ? t.margin : f->margin, P = margin == 1 ? t.n_cols : t.n_rows, m = 0, *at;
  const mi_node *names  = mi_table_names(&t, 3 - margin);
  da_table_t     tab;
  mi_count_values(&t, "`pool`", COUNTS_ONLY);
  table_of(&t, margin, f->cpus, &tab);
  double *total = dbls((size_t) P), *out = dbls((size_t) d->p), sum;
  int    *occ = ints((size_t) P), *all = ints((size_t) tab.n);
  memset(all, 0, (size_t) tab.n * sizeof(int));
  neutral_stats(&tab, all, 1, f->cpus, total, occ);
  sum = mi_sum(total, (size_t) P, 0);
  if (!(sum > 0)) mi_input_error("pool", NULL, "`pool` is empty (no counts).");

  if (names && d->features) {
    const char **lost = (const char **) mi_alloc((size_t) d->p + 1, sizeof(char *));
    mi_match_names(names->v.s, P, names->v.s, P, &at);
    for (int k = 0; k < P; k++) if (at[k] >= 0 && at[k] < k) mi_input_error("pool", NULL, "`pool` has duplicate feature names.");
    mi_match_names(features, d->p, names->v.s, P, &at);
    for (int j = 0; j < d->p; j++) {
      out[j] = at[j] < 0 ? 0 : total[at[j]] / sum;
      if (at[j] < 0 && present[j]) lost[m++] = features[j];
    }
    if (m) mi_input_error(NULL, NULL, "%d feature%s in `counts` %s not in `pool`: %s.", m, m == 1 ? "" : "s", m == 1 ? "is" : "are", mi_name_list(lost, m));
    return out;
  }
  if (P != d->p) mi_input_error("pool", NULL, "`pool` has %d features, but `counts` has %d. Name the features of both to match them by name.", P, d->p);
  for (int j = 0; j < P; j++) out[j] = total[j] / sum;
  return out;
}

static void fit_warnings (const neutral_fit_t *r, const char *what, double occ) {
  if (r->several)
    mi_warning("The residual sum of squares%s has more than one minimum in m that fit equally well (within 1e-8); m is the best of them.", what);
  if (r->edge)
    mi_warning("The least-squares m%s is at the edge of the search interval [1e-12, 10000]: the fit keeps improving as m %s, so m is not identifiable.", what, r->edge < 0 ? "falls" : "grows");
  if (r->exact)
    mi_warning("The model fits every occurrence%s exactly (every feature that is in every sample is predicted to be), so m is not identifiable: any larger m fits as "
               "well. Its interval is NA.", what);
  if (r->flat)
    mi_warning("Every feature%s has the same occurrence (%s), so R-squared is undefined (NA).", what, mi_format(occ));
  if (r->m > 1)
    mi_warning("The fitted immigration probability m%s is %s, above 1: the occurrences are closer to random sampling than the model allows (near-saturated data?).",
               what, mi_format(mi_fprec(r->m, 4)));
}

// Of each group: m, its interval and error, N m, N, 1 / N, n; and the models' fits.
enum { M, LOWER, UPPER, SE, NM, N_READS, DETECTION, N_SAMPLES, GOF, N_STATS = GOF + 12 };
static const char *const STATS[] = { "m", "m_lower", "m_upper", "m_se", "nm", "n_individuals", "detection", "n_samples", "r_squared", "rmse", "aic", "bic",
  "r_squared_binomial", "rmse_binomial", "aic_binomial", "bic_binomial", "r_squared_poisson", "rmse_poisson", "aic_poisson", "bic_poisson" };

const mi_node *mi_neutral_table (const mi_node *x) {
  const mi_node *kind = mi_node_get(mi_node_attr(x, ".mieco"), "kind"), *m = mi_node_attr(x, "m");
  if (!kind || !kind->n || strcmp(kind->v.s[0], "neutral_model") != 0 || !m) return NULL;
  mi_node *out = mi_df_new((int) m->n);
  if (mi_node_attr(m, "names")) mi_df_add(out, "group", mi_result_node(mi_node_attr(m, "names")));
  for (int j = -1; j < N_STATS; j++) {   // (The samples' number first.)
    if (j == N_SAMPLES) continue;
    const char *nm = STATS[j < 0 ? N_SAMPLES : j];
    mi_node    *v  = mi_node_copy(mi_result_pool(), mi_node_attr(x, nm));
    mi_node_set_attr(mi_result_pool(), v, "names", NULL);
    mi_df_add(out, nm, v);
  }
  return out;
}

static mi_node *run_neutral_model (const mi_node *args) {

  static const char *const COUNTS[] = { "counts", NULL }, *const GROUPS[] = { "groups", NULL }, *const KIND[] = { "neutral_model", "features", NULL };
  static const char *const SIDES[]  = { "above", "neutral", "below" };
  mi_frame_t  f;
  mi_dims_t   d;
  mi_rows_t   rows;
  mi_factor_t g;
  mi_frame_begin(&f, "neutral_model", args);
  if (mi_frame_value(&f, "split")->type != MI_T_NULL) return mi_split_run(&f);
  mi_check_arg(&f, "counts");
  mi_check_arg(&f, "margin");
  if (mi_na_rule(&f, COUNTS, GROUPS, 0)) { mi_check_arg(&f, "counts"); mi_check_arg(&f, "margin"); }
  mi_check_arg(&f, "cpus");
  mi_count_values(&f.counts, "`counts`", COUNTS_ONLY);
  mi_dims_read(&f, &d);
  int                n = d.n, D = d.p, grouped = mi_frame_value(&f, "groups")->type != MI_T_NULL;
  const char *const *labels = d.samples ? d.samples->v.s : NULL, *const *features = mi_names_or_numbers(d.features, D);
  mi_rows_read(&f, labels, n, &rows);
  double conf = mi_conf_level(&f);

  // The groups; the samples without counts are left out.
  char *empty;
  memset(&g, 0, sizeof(g));
  g.code     = ints((size_t) n);
  g.n_levels = 1;
  memset(g.code, 0, ((size_t) n + 1) * sizeof(int));
  if (grouped) mi_groups_of(&f, "groups", &rows, labels, n, NULL, &g);
  mi_empty_samples_out(&f, n, labels, g.code, 0, &empty);
  for (int i = 0; i < n; i++) if (empty[i]) g.code[i] = -1;

  size_t     G = (size_t) g.n_levels, N = G * (size_t) D;
  da_table_t tab;
  double    *total = dbls(N), *depth = dbls((size_t) n), *own = NULL;
  int       *seen = ints(N);
  char      *present = (char *) mi_alloc((size_t) D + 1, 1);
  table_of(&f.counts, f.margin, f.cpus, &tab);
  neutral_stats(&tab, g.code, g.n_levels, f.cpus, total, seen);
  memset(depth, 0, (size_t) n * sizeof(double));
  for (int j = 0; j < D; j++) {
    present[j] = 0;
    for (size_t k = 0; k < G; k++) present[j] |= seen[k + G * (size_t) j] > 0;
    for (int e = tab.fpos[j]; e < tab.fpos[j + 1]; e++) depth[tab.fsam[e]] += tab.fval[e];
  }
  if (mi_frame_value(&f, "pool")->type != MI_T_NULL) own = pool_shares(&f, &d, features, present);

  double      *stats = dbls(G * N_STATS), *col = dbls(7 * N), *p = dbls((size_t) D), *x = dbls((size_t) n);
  int         *group = ints(N), *side = ints(N), *ord = ints((size_t) D), *work = ints((size_t) D), *at = ints((size_t) D);
  const char **feature = (const char **) mi_alloc(N + 1, sizeof(char *)), **uneven = (const char **) mi_alloc(G + 1, sizeof(char *)), **lost = (const char **) mi_alloc((size_t) D + 1, sizeof(char *));
  mi_node     *dropped = mi_node_new(mi_result_pool(), MI_T_LIST, G);
  size_t       r = 0;
  int          n_uneven = 0;
#define COL(c) (col + (size_t) (c) * N)
  for (size_t k = 0; k < G; k++) {
    const char *what = grouped ? mi_text(" in group %s", mi_name_list(&g.levels[k], 1)) : "";
    int         m = 0, K = 0, out = 0, unlike = 0;
    for (int i = 0; i < n; i++) if (g.code[i] == (int) k) { x[m++] = depth[i]; unlike |= x[m - 1] != x[0]; }
    if (m < 2) mi_input_error(NULL, NULL, "The neutral model needs at least 2 samples%s, but %s", what, m == 1 ? "there is 1." : "there are none.");
    double reads = mi_mean(x, (size_t) m, 0), sum = mi_sum(x, (size_t) m, 0);
    if (unlike) uneven[n_uneven++] = grouped ? g.levels[k] : "";
    for (int j = 0; j < D; j++) {
      double share = own ? own[j] : total[k + G * (size_t) j] / sum;
      if (share > 0 && seen[k + G * (size_t) j]) { p[K] = share; at[K++] = j; }
      else lost[out++] = features[j];
    }
    if (K < 2) mi_input_error(NULL, NULL, "The neutral model needs at least 2 features with counts%s, but there %s", what, K == 1 ? "is 1." : "are none.");
    const mi_key_t by = { p, NULL, 0 };
    mi_order(&by, 1, K, ord, work);
    for (int i = 0; i < K; i++) {
      feature[r + (size_t) i] = features[at[ord[i]]];
      group[r + (size_t) i]   = (int) k;
      COL(0)[r + (size_t) i]  = p[ord[i]];
      COL(1)[r + (size_t) i]  = (double) seen[k + G * (size_t) at[ord[i]]] / m;
    }
    neutral_fit_t fit = { COL(2) + r, COL(3) + r, COL(4) + r, COL(5) + r, COL(6) + r, side + r, 0, 0, 0, 0, { 0 }, 0, 0, 0, 0 };
    neutral_fit(COL(0) + r, COL(1) + r, K, reads, m, conf, &fit);
    fit_warnings(&fit, what, COL(1)[r]);
    double s[N_STATS] = { fit.m, fit.lower, fit.upper, fit.se, reads * fit.m, reads, 1 / reads, m };
    memcpy(s + GOF, fit.gof, sizeof(fit.gof));
    for (size_t j = 0; j < N_STATS; j++) stats[k + G * j] = s[j];
    dropped->v.list[k] = mi_strings(lost, out);
    r += (size_t) K;
  }
  if (n_uneven)
    mi_warning("neutral_model() assumes equal depths (see rarefy()), but the samples%s have different totals; N is their mean.",
               grouped ? mi_text(" in group%s %s", n_uneven > 1 ? "s" : "", mi_name_list(uneven, n_uneven)) : "");

  int         R    = (int) r;
  mi_node    *out  = mi_df_new(R);
  mi_factor_t of   = { R, group, g.n_levels, g.levels, 0, NULL, -1 }, part = { R, side, 3, (const char **) SIDES, 0, NULL, -1 };
  static const char *const COLUMNS[] = { "mean_abundance", "occurrence", "predicted", "lower", "upper", "predicted_binomial", "predicted_poisson" };
  if (grouped) mi_df_add(out, "group", mi_factor_node(&of));
  mi_df_add(out, "feature", mi_strings(feature, R));
  for (int c = 0; c < 7; c++) {
    mi_df_add(out, COLUMNS[c], mi_numbers(COL(c), R, NULL));
    if (c == 4) mi_df_add(out, "partition", mi_factor_node(&part));
  }
#undef COL
  mi_set(out, "method", mi_string(f.fn));
  for (size_t j = 0; j < N_STATS; j++) {
    mi_node *v = mi_numbers(stats + G * j, (int) G, NULL);
    if (j == N_SAMPLES) for (size_t k = 0; k < G; k++) { if (!k) v = mi_node_new(mi_result_pool(), MI_T_INTEGER, G); v->v.i[k] = (int) stats[k + G * j]; }
    if (grouped) mi_set(v, "names", mi_strings(g.levels, (int) G));
    mi_set(out, STATS[j], v);
  }
  if (grouped) mi_set(dropped, "names", mi_strings(g.levels, (int) G));
  mi_set(out, "conf_level", mi_dbl(conf));
  mi_set(out, "dropped",    grouped ? dropped : dropped->v.list[0]);
  mi_new_mieco(&f, out, KIND, NULL, NULL, FRAME);
  return out;
}


//======================================================
// stochasticity_ratio() (sr_core()).
//======================================================

// decay_choice(): one of `choices`, or the start of one alone.
static int choice_of (const mi_frame_t *f, const char *arg, const char *const *choices) {
  const mi_node *x   = mi_frame_value(f, arg);
  const char    *all = "", *s = x->type == MI_T_STRING && x->n == 1 && x->v.s[0] ? x->v.s[0] : "";
  int            hit = -1, hits = 0;
  for (int k = 0; choices[k]; k++) {
    if (*s && strcmp(s, choices[k]) == 0) return k;
    if (*s && strncmp(s, choices[k], strlen(s)) == 0) { hit = k; hits++; }
    all = mi_text("%s%s'%s'", all, k ? ", " : "", choices[k]);
  }
  if (hits != 1) mi_input_error(arg, NULL, "`%s` must be one of %s.", arg, all);
  return hit;
}

// sr_boot_p(): twice the share of the pairs of two groups' values whose
// difference isn't of the sign of d. (The missing values are left out, b sorted.)
static double boot_p (const double *a, int na, const double *b, int nb, double d) {
  if (mi_isnan(d)) return MI_NA_REAL;
  if (!na || !nb || d == 0) return 1;
  double count = 0;
  for (int k = 0; k < na; k++) count += d > 0 ? nb - mi_find_interval(a[k], b, nb, 1, 0, 0) : mi_find_interval(a[k], b, nb, 0, 0, 0);
  double p = 2 * count / ((double) na * nb);
  return p < 1 ? p : 1;
}

static mi_node *run_stochasticity (const mi_node *args) {

  static const char *const METRICS[] = { "jaccard", "bray", NULL }, *const NULLS[] = { "pf", "pe", "ff", NULL };
  static const char *const ADJUST[]  = { "holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none", NULL };
  static const char *const CALLED[]  = { "jaccard", "sorensen", "ruzicka", "bray" }, *const INDEX[] = { "st", "nst", "mst" };
  static const char *const COUNTS[]  = { "counts", NULL }, *const GROUPS[] = { "groups", NULL }, *const KIND[] = { "stochasticity_ratio", NULL };
  mi_frame_t f;
  mi_dims_t  d;
  mi_frame_begin(&f, "stochasticity_ratio", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  int metric = choice_of(&f, "metric", METRICS), model = choice_of(&f, "null_model", NULLS), adjust = choice_of(&f, "p_adjust", ADJUST);
  int weighted = mi_flag_arg(&f, "abundance_weighted"), compare = mi_flag_arg(&f, "compare");
  int draws = (int) mi_num_arg(&f, "n_draws", 1, 1, 1e5, "a whole number from 1 to 1e5"), boots = (int) mi_num_arg(&f, "n_bootstraps", 1, 1, 1e5, "a whole number from 1 to 1e5");
  mi_check_arg(&f, "counts");
  mi_check_arg(&f, "margin");
  if (mi_na_rule(&f, COUNTS, GROUPS, 0)) { mi_check_arg(&f, "counts"); mi_check_arg(&f, "margin"); }
  mi_check_arg(&f, "cpus");
  mi_check_arg(&f, "seed");
  mi_assert_numeric_counts(&f);
  const mi_node *v = f.counts.values;
  int            finite = 1, negative = 0;
  for (size_t k = 0; k < v->n; k++) {
    double one = v->type == MI_T_DOUBLE ? v->v.d[k] : v->v.i[k] == MI_NA_INT ? NAN : v->v.i[k];
    finite   &= mi_isfinite(one);
    negative |= one < 0;
  }
  if (!finite)  mi_input_error("counts", NULL, "`counts` must not contain NA, NaN, or infinite values.");
  if (negative) mi_input_error("counts", NULL, "`counts` must not contain negative values.");
  if (weighted) mi_check_whole(&f, " (counts of individuals) with `abundance_weighted = TRUE`: rarefy them first, with rarefy(), or use `abundance_weighted = FALSE`.");
  mi_dims_read(&f, &d);
  int                n = d.n, m = 0, *has = ints((size_t) n), *at = ints((size_t) n);
  const char *const *labels = d.samples ? d.samples->v.s : NULL;
  if (n < 2) mi_input_error("counts", NULL, "`counts` must have at least two samples.");
  mi_richness(&f, n, has);
  for (int i = 0; i < n; i++) if (!has[i]) at[m++] = i;
  if (m) {
    mi_condition_t c = { mi_text("Sample%s %s ha%s no counts: remove %s first.", m == 1 ? "" : "s", mi_whose(at, m, d.samples), m == 1 ? "s" : "ve", m == 1 ? "it" : "them"),
                         NULL, "counts", labels ? mi_take(mi_strings(labels, n), at, m) : NULL, NULL, 0, 0 };
    mi_raise(&c);
  }

  // The groups.
  int          grouped = mi_frame_value(&f, "groups")->type != MI_T_NULL, few = 0;
  mi_factor_t  g;
  const char **alone = NULL, *none = NULL;
  memset(&g, 0, sizeof(g));
  g.code     = ints((size_t) n);
  g.n_levels = 1;
  g.levels   = &none;
  memset(g.code, 0, ((size_t) n + 1) * sizeof(int));
  if (grouped) {
    mi_variable_t var;
    mi_test_groups(&f, labels, n, "`counts`", &var);
    mi_factor_read(var.values, "groups", &g);
  }
  int  G = g.n_levels, *q = ints((size_t) G), *np = ints((size_t) G);
  alone = (const char **) mi_alloc((size_t) G + 1, sizeof(char *));
  memset(q, 0, ((size_t) G + 1) * sizeof(int));
  for (int i = 0; i < n; i++) q[g.code[i]]++;
  for (int k = 0; k < G; k++) { np[k] = (int) ((double) q[k] * (q[k] - 1) / 2); if (q[k] < 2) alone[few++] = g.levels[k]; }
  if (few == G) mi_input_error("groups", NULL, "No group has two or more samples, so there are no pairs to compare.");
  if (few) mi_warning("Group%s %s ha%s one sample, so no pairs: its ratios are NA.", few == 1 ? "" : "s", mi_name_list(alone, few), few == 1 ? "s" : "ve");

  // The draws.
  int      B = compare ? boots : 0, opt[] = { metric, weighted, model, draws, B, f.cpus, G, 0, 0 };
  sr_csr_t x;
  init_n_ptrs(20);
  stochasticity_table_set(mi_table_matrix(&f.counts, f.margin), &x);
  free_all();
  int      P = stochasticity_pairs(g.code, n, G);
  size_t   PP = (size_t) P, NB = (size_t) G * ((size_t) B + 1), each = (size_t) B + 1;
  double  *y = dbls(4 * PP), *w = dbls(6 * NB), *ratio = dbls(3 * NB);
  sr_out_t s = { ints(PP), ints(PP), y, y + PP, y + 2 * PP, y + 3 * PP, w, w + NB, w + 2 * NB, w + 3 * NB, w + 4 * NB, w + 5 * NB };
  stochasticity_ratio(&x, g.code, opt, f.seed, NULL, NULL, NULL, &s);
  for (size_t t = 0; t < NB; t++) {   // ST, NST and MST: group by group, the observed first.
    double sw = s.sw[t], range = s.s_xid[t] - s.mn[t];
    ratio[t]          = sw > 0 ? s.s_st[t] / sw : MI_NA_REAL;
    ratio[t + NB]     = sw > 0 && range != 0 ? 1 - (s.s_xi[t] - s.mn[t]) / range : MI_NA_REAL;
    ratio[t + 2 * NB] = sw > 0 ? s.s_mst[t] / sw : MI_NA_REAL;
  }
#define OBSERVED(ix, g) ratio[(size_t) (ix) * NB + (size_t) (g) * each]

  mi_node *out = mi_df_new(G), *pairs = mi_df_new(P);
  double  *obs = dbls((size_t) G);
  mi_df_add(out, "group",     mi_strings(g.levels, G));
  mi_df_add(out, "n_samples", mi_ints(q, G));
  mi_df_add(out, "n_pairs",   mi_ints(np, G));
  for (int ix = 0; ix < 3; ix++) {
    for (int k = 0; k < G; k++) obs[k] = OBSERVED(ix, k);
    mi_df_add(out, INDEX[ix], mi_numbers(obs, G, NULL));
  }
  mi_df_built(out);
  mi_node *names = mi_strings(mi_names_or_numbers(d.samples, n), n), *of = mi_node_new(mi_result_pool(), MI_T_STRING, PP);
  for (int k = 0, p = 0; k < G; k++) for (int e = 0; e < np[k]; e++) of->v.s[p++] = mi_pool_string(mi_result_pool(), g.levels[k]);
  for (int p = 0; p < P; p++) { s.i[p]--; s.j[p]--; }
  mi_df_add(pairs, "item1",           mi_take(names, s.i, P));
  mi_df_add(pairs, "item2",           mi_take(names, s.j, P));
  mi_df_add(pairs, "group",           of);
  mi_df_add(pairs, "similarity",      mi_numbers(s.sim, P, NULL));
  mi_df_add(pairs, "null_similarity", mi_numbers(s.mean, P, NULL));
  mi_df_add(pairs, "st",              mi_numbers(s.st, P, NULL));
  mi_df_add(pairs, "mst",             mi_numbers(s.mst, P, NULL));
  mi_df_built(pairs);

  // The bootstraps' summaries, and each pair of groups compared.
  mi_node *boot = NULL, *comp = NULL, *values = NULL;
  if (B) {
    static const double      PROBS[] = { 0, 0.25, 0.5, 0.75, 1 };
    static const char *const NAMES[] = { "observed", "mean", "sd", "min", "q25", "median", "q75", "max" };
    size_t       L = 3 * (size_t) G, C = 3 * (size_t) G * ((size_t) G - 1) / 2, r = 0;
    const char **group = (const char **) mi_alloc(L + 1, sizeof(char *)), **index = (const char **) mi_alloc(L + C + 1, sizeof(char *));
    const char **one = (const char **) mi_alloc(C + 1, sizeof(char *)), **two = (const char **) mi_alloc(C + 1, sizeof(char *));
    double      *sum = dbls(8 * L), *own = dbls(3 * NB), *work = dbls(each), *diff = dbls(3 * C);
    int         *len = ints(L), *zero = ints(C);
    memset(zero, 0, (C + 1) * sizeof(int));
    values = mi_node_new(mi_result_pool(), MI_T_LIST, 3);
    for (size_t l = 0; l < L; l++) {   // Index by index, the groups.
      double *b = own + l * each, *a = ratio + l * each, qs[5];
      int     k = 0;
      for (size_t t = 0; t < each; t++) if (!mi_isnan(a[t])) b[k++] = a[t];
      group[l] = g.levels[l % (size_t) G];
      index[l] = INDEX[l / (size_t) G];
      len[l]   = k;
      for (int e = 0; e < 5; e++) qs[e] = MI_NA_REAL;
      if (k) mi_quantile(b, k, PROBS, 5, qs, work);
      sum[l]         = a[0];
      sum[l + L]     = k ? mi_mean(b, (size_t) k, 0) : MI_NA_REAL;
      sum[l + 2 * L] = k > 1 ? mi_sd(b, (size_t) k, 0) : MI_NA_REAL;
      for (size_t e = 0; e < 5; e++) sum[l + (3 + e) * L] = qs[e];
    }
    for (int ix = 0; ix < 3; ix++) mi_node_set(mi_result_pool(), values, (size_t) ix, INDEX[ix], mi_matrix(ratio + (size_t) ix * NB, B + 1, G, NULL, mi_strings(g.levels, G)));
    boot = mi_df_new((int) L);
    mi_df_add(boot, "group", mi_strings(group, (int) L));
    mi_df_add(boot, "index", mi_strings(index, (int) L));
    for (int c = 0; c < 8; c++) mi_df_add(boot, NAMES[c], mi_numbers(sum + (size_t) c * L, (int) L, NULL));

    for (int ix = 0; ix < 3; ix++) {
      size_t from = r;
      for (int k = 0; k < G; k++) for (int l = k + 1; l < G; l++, r++) {
        size_t a = (size_t) ix * (size_t) G + (size_t) k, b = (size_t) ix * (size_t) G + (size_t) l;
        if (len[b]) { memcpy(work, own + b * each, (size_t) len[b] * sizeof(double)); sort_values(work, len[b]); }
        index[r]    = INDEX[ix];
        one[r]      = g.levels[k];
        two[r]      = g.levels[l];
        diff[r]     = OBSERVED(ix, k) - OBSERVED(ix, l);
        diff[r + C] = boot_p(own + a * each, len[a], work, len[b], diff[r]);
      }
      mi_adjust_by(diff + C + from, zero, (int) (r - from), ADJUST[adjust], diff + 2 * C + from);
    }
    if (r) {
      comp = mi_df_new((int) r);
      mi_df_add(comp, "index",      mi_strings(index, (int) r));
      mi_df_add(comp, "group1",     mi_strings(one, (int) r));
      mi_df_add(comp, "group2",     mi_strings(two, (int) r));
      mi_df_add(comp, "difference", mi_numbers(diff, (int) r, NULL));
      mi_df_add(comp, "p_value",    mi_numbers(diff + C, (int) r, NULL));
      mi_df_add(comp, "p_adjusted", mi_numbers(diff + 2 * C, (int) r, NULL));
    }
  }
#undef OBSERVED
  static const char *const PLOTS[] = { "bar", "box", NULL }, *const BAR[] = { "bar", NULL };
  mi_set(out, "metric",             mi_string(CALLED[2 * weighted + metric]));
  mi_set(out, "null_model",         mi_string(NULLS[model]));
  mi_set(out, "abundance_weighted", mi_arg_node(&f, "abundance_weighted"));
  mi_set(out, "n_draws",            mi_int(draws));
  mi_set(out, "n_bootstraps",       B ? mi_int(B) : NULL);
  mi_set(out, "p_adjust",           comp ? mi_string(ADJUST[adjust]) : NULL);
  mi_set(out, "pairs",              pairs);
  mi_set(out, "bootstrap",          boot);
  mi_set(out, "comparisons",        comp);
  mi_set(out, "bootstrap_values",   values);
  mi_stamp_t st = { KIND, FRAME, NULL, NULL, B ? PLOTS : BAR, NULL };
  mi_stamp(&f, out, &st);
  return out;
}


//======================================================
// titan() (titan_run()).
//======================================================

// The choice that `arg` is, whose default is both.
static int one_of_two (const mi_frame_t *f, const char *arg, const char *a, const char *b) {
  const mi_node *x = mi_frame_value(f, arg);
  if (x->type == MI_T_STRING && x->n == 2 && !x->n_attr && x->v.s[0] && x->v.s[1] && strcmp(x->v.s[0], a) == 0 && strcmp(x->v.s[1], b) == 0) return 0;
  if (x->type == MI_T_STRING && x->n == 1 && x->v.s[0]) for (int k = 0; k < 2; k++) if (strcmp(x->v.s[0], k ? b : a) == 0) return k;
  return -1;
}

static double chance (const mi_frame_t *f, const char *arg, int open) {
  double v;
  if (!mi_one_number(mi_frame_value(f, arg), &v) || (open ? v <= 0 || v >= 1 : v < 0 || v > 1))
    mi_input_error(arg, NULL, "`%s` must be a single number %sbetween 0 and 1.", arg, open ? "strictly " : "");
  return v;
}

static mi_node *by_feature (const void *x, int type, int D, int m, const mi_node *features) {
  mi_node *v = mi_node_new(mi_result_pool(), type, (size_t) D * (size_t) m), *dn = mi_node_new(mi_result_pool(), MI_T_LIST, 2);
  int dim[] = { D, m };
  if (v->n) memcpy(v->v.any, x, v->n * (type == MI_T_DOUBLE ? sizeof(double) : sizeof(int)));
  dn->v.list[0] = mi_result_node(features);
  mi_set(v, "dim", mi_ints(dim, 2));
  mi_set(v, "dimnames", dn);
  return v;
}

static mi_node *run_titan (const mi_node *args) {

  static const char *const COUNTS[] = { "counts", NULL }, *const VARS[] = { "gradient", NULL }, *const KIND[] = { "titan", "features", NULL };
  static const double PROBS[] = { 0.05, 0.10, 0.50, 0.90, 0.95 };
  mi_frame_t       f;
  mi_dims_t        d;
  mi_rows_t        rows;
  mi_perms_t       pm;
  const mi_node   *g;
  mi_formula_err_t err = { 0 };
  mi_frame_begin(&f, "titan", args);
  const mi_node *x = mi_frame_value(&f, "gradient");
  if (!x) mi_input_error("gradient", NULL, "`gradient` is required: one value per sample, or a column name of `data`.");
  mi_check_arg(&f, "counts");
  mi_check_arg(&f, "margin");
  if (mi_na_rule(&f, COUNTS, VARS, 0)) { mi_check_arg(&f, "counts"); mi_check_arg(&f, "margin"); x = mi_frame_value(&f, "gradient"); }
  mi_check_arg(&f, "seed");
  mi_check_arg(&f, "cpus");
  mi_dims_read(&f, &d);
  int                n = d.n, D = d.p;
  size_t             DD = (size_t) D;
  const char *const *labels = d.samples ? d.samples->v.s : NULL;
  mi_rows_read(&f, labels, n, &rows);
  if (mi_per_sample(x, "gradient", &rows.d, rows.at, labels, n, "`counts`", &g, &err)) mi_formula_raise(&err);
  const char *what = rows.d.node && x->type == MI_T_STRING && x->n == 1 && x->v.s[0] && mi_data_column(rows.d.node, x->v.s[0])
    ? mi_text("`data` column %s", mi_name_list(x->v.s, 1)) : "`gradient`";
  if (!g || !mi_is_numeric(g)) mi_input_error("gradient", NULL, "%s must be numeric: each sample's value of the gradient.", what);
  const double *grad = mi_doubles(g);
  for (int i = 0; i < n; i++) if (!mi_isfinite(grad[i])) mi_input_error("gradient", NULL, "%s must be finite (no NA, NaN or infinite values).", what);

  int ms = (int) mi_num_arg(&f, "min_split", 1, 1, 1e9, "a whole number of at least 1");
  if (n < 2.0 * ms)
    mi_input_error("min_split", NULL, "There are %d samples, too few for `min_split = %d`: at least %.0f are needed (`min_split` on either side of a split).", n, ms, 2.0 * ms);
  memset(&pm, 0, sizeof(pm));
  mi_perms_read(&f, n, &pm);
  if (pm.n < 2)       mi_input_error("permutations", NULL, "`permutations` must be at least 2: z scores need a standard deviation.");
  if (pm.n > 1000000) mi_input_error("permutations", NULL, "`permutations` must be at most 1e6.");
  int B = (int) mi_num_arg(&f, "n_bootstraps", 1, 0, 1e9, "a whole number of at least 0");
  if (B > 1000000) mi_input_error("n_bootstraps", NULL, "`n_bootstraps` must be at most 1e6.");
  int whole = one_of_two(&f, "permute", "split", "gradient");
  if (whole < 0) mi_input_error("permute", NULL, "`permute` must be 'split' or 'gradient'.");
  if (pm.given && !whole)
    mi_input_error("permutations", NULL, "A `permutations` matrix permutes the samples along the whole gradient: give `permute = 'gradient'` with it.");
  int by_indval = one_of_two(&f, "change_point", "z", "indval"), total = one_of_two(&f, "index", "indval_g", "indval");
  if (by_indval < 0) mi_input_error("change_point", NULL, "`change_point` must be 'z' or 'indval'.");
  const mi_node *ix = mi_frame_value(&f, "index");
  if (total < 0 && ix->type == MI_T_STRING && ix->n == 1 && ix->v.s[0]) {
    const char *s = mi_letters(ix->v.s[0], strlen(ix->v.s[0]));
    total = strcmp(s, "indvalg") == 0 ? 0 : strcmp(s, "indval") == 0 ? 1 : -1;
  }
  if (total < 0) mi_input_error("index", NULL, "`index` must be 'indval_g' or 'indval'.");
  double alpha = chance(&f, "alpha", 1), purity = chance(&f, "min_purity", 0), reliable = chance(&f, "min_reliability", 0);

  da_table_t    tab;
  perm_source_t ps;
  int           K  = n - 2 * ms + 1;
  size_t        KK = (size_t) K, BB = (size_t) B;
  table_of(&f.counts, f.margin, f.cpus, &tab);
  if (whole) perm_source_set(&ps, n, pm.perms, NULL, f.seed);
  titan_result_t r = { ints(DD), ints((size_t) n), dbls((size_t) n), dbls(DD * KK), ints(DD * KK), dbls(DD * KK), dbls(DD * KK), ints(DD), dbls(DD * BB), ints(DD * BB),
                       dbls(DD * BB), dbls(DD * BB), ints(DD), dbls(4 * BB) };
  titan(&tab, grad, ms, total, !by_indval, !whole, whole ? &ps : NULL, f.seed, pm.n, B, alpha, purity, reliable, 268435456, f.cpus, &r);

  // By feature; those in fewer than 3 samples weren't analysed.
  double  *split = dbls(KK), *col = dbls(12 * DD), *own = dbls(BB > DD ? BB : DD), *work = dbls(2 * BB);
  int     *group = ints(DD);
  mi_node *is_one = mi_node_new(mi_result_pool(), MI_T_LOGICAL, DD);
  for (int k = 0; k < K; k++) split[k] = (r.x[ms + k - 1] + r.x[ms + k]) / 2;
  enum { POINT, INDVAL, P_VALUE, Z, Q05, PURITY = Q05 + 5, RELIABLE, MEDIAN };
#define COL(c) col[(size_t) (c) * DD + j]
  for (size_t j = 0; j < DD; j++) {
    int    use = r.npres[j] >= 3, best = r.best[j] == MI_NA_INT ? -1 : r.best[j] - 1, grp = best < 0 ? MI_NA_INT : r.grp[j + DD * (size_t) best];
    size_t at  = j + DD * (size_t) (best < 0 ? 0 : best);
    group[j]   = grp == 1 || grp == 2 ? grp - 1 : -1;
    COL(POINT)   = best < 0 ? MI_NA_REAL : split[best];
    COL(INDVAL)  = best < 0 ? MI_NA_REAL : r.iv[at];
    COL(P_VALUE) = best < 0 ? MI_NA_REAL : r.p[at];
    COL(Z)       = best < 0 ? MI_NA_REAL : r.z[at];
    for (int c = Q05; c <= MEDIAN; c++) COL(c) = MI_NA_REAL;
    is_one->v.i[j] = B && use ? r.ind[j] > 0 : MI_NA_INT;
    if (!B || !use) continue;
    int    pure = 0, sure = 0, lost = grp == MI_NA_INT, gone = 0;
    double qs[5];
    for (size_t b = 0; b < BB; b++) {
      int    to = r.bgrp[j + DD * b];
      double p  = r.bp[j + DD * b];
      lost |= to == MI_NA_INT;
      gone |= mi_isnan(p);
      pure += to == grp;
      sure += p <= alpha;
      own[b] = r.bz[j + DD * b];
    }
    COL(PURITY)   = lost ? MI_NA_REAL : (double) pure / B;
    COL(RELIABLE) = gone ? MI_NA_REAL : (double) sure / B;
    COL(MEDIAN)   = mi_median(own, B, 0, work);
    for (size_t b = 0; b < BB; b++) own[b] = r.bcp[j + DD * b];
    mi_quantile(own, B, PROBS, 5, qs, work);
    for (int c = 0; c < 5; c++) COL(Q05 + c) = qs[c];
  }

  // The sums of z of the two groups at each split: of every feature, and of the
  // indicators alone.
  double *sums = dbls(4 * KK), points[4], quant[20];
  for (int s = 0; s < 4; s++) {
    int any = s < 2;
    for (size_t j = 0; j < DD; j++) any |= r.ind[j] > 0 && group[j] == s - 2;
    for (size_t k = 0; k < KK; k++) {
      int m = 0;
      for (size_t j = 0; j < DD; j++) {
        if (s < 2 ? r.npres[j] < 3 : !(r.ind[j] > 0 && group[j] == s - 2)) continue;
        double z = r.z[j + DD * k];
        own[m++] = mi_isnan(z) || (s < 2 && r.grp[j + DD * k] != s + 1) ? 0 : z;
      }
      sums[k + KK * (size_t) s] = any ? mi_sum(own, (size_t) m, 0) : MI_NA_REAL;
    }
    double top = -INFINITY;   // (The first largest; some can be NaN, of infinite z's.)
    points[s]  = MI_NA_REAL;
    for (size_t k = 0; k < KK; k++) {
      double v = sums[k + KK * (size_t) s];
      if (v > top || (mi_isnan(points[s]) && !mi_isnan(v))) { top = v; points[s] = split[k]; }
    }
    int     gone = !B;
    double *b = r.bsum + BB * (size_t) s, qs[5];
    for (size_t t = 0; t < BB; t++) gone |= mi_isnan(b[t]);
    for (int c = 0; c < 5; c++) qs[c] = MI_NA_REAL;
    if (!gone) { memcpy(own, b, BB * sizeof(double)); mi_quantile(own, B, PROBS, 5, qs, work); }
    for (int c = 0; c < 5; c++) quant[s + 4 * c] = qs[c];
  }

  static const char *const SIDES[]   = { "z-", "z+" }, *const SUMS[] = { "sumz-", "sumz+", "fsumz-", "fsumz+", NULL }, *const NAMES[] = { "sumz_minus", "sumz_plus", "fsumz_minus", "fsumz_plus" };
  static const char *const COLUMNS[] = { "change_point", "indval", "p_value", "z", "q05", "q10", "q50", "q90", "q95", "purity", "reliability", "z_median" };
  mi_factor_t sides  = { D, group, 2, (const char **) SIDES, 0, NULL, -1 };
  mi_node    *out    = mi_df_new(D), *community = mi_df_new(4), *sumz = mi_df_new(K), *features = mi_strings(mi_names_or_numbers(d.features, D), D);
  mi_df_add(out, "feature",   features);
  mi_df_add(out, "n_present", mi_ints(r.npres, D));
  mi_df_add(out, "group",     mi_factor_node(&sides));
  for (int c = 0; c < 12; c++) mi_df_add(out, COLUMNS[c], mi_numbers(col + (size_t) c * DD, D, NULL));
#undef COL
  mi_df_add(out, "indicator", is_one);
  mi_df_add(community, "change_point", mi_numbers(points, 4, NULL));
  for (int c = 0; c < 5; c++) mi_df_add(community, COLUMNS[4 + c], mi_numbers(quant + 4 * c, 4, NULL));
  mi_df_row_names(community, SUMS);
  mi_df_built(community);
  mi_df_add(sumz, "split", mi_numbers(split, K, NULL));
  for (int s = 0; s < 4; s++) mi_df_add(sumz, NAMES[s], mi_numbers(sums + KK * (size_t) s, K, NULL));
  mi_df_built(sumz);
  mi_set(out, "method",             mi_string("titan"));
  mi_set(out, "change_point",       mi_string(by_indval ? "indval" : "z"));
  mi_set(out, "index",              mi_string(total ? "indval" : "indval_g"));
  mi_set(out, "min_split",          mi_int(ms));
  mi_set(out, "n_perm",             mi_int(pm.n));
  mi_set(out, "permute",            mi_string(whole ? "gradient" : "split"));
  mi_set(out, "n_bootstraps",       mi_int(B));
  mi_set(out, "alpha",              mi_dbl(alpha));
  mi_set(out, "min_purity",         mi_dbl(purity));
  mi_set(out, "min_reliability",    mi_dbl(reliable));
  mi_set(out, "community",          community);
  mi_set(out, "sumz",               sumz);
  mi_set(out, "splits",             mi_numbers(split, K, NULL));
  mi_set(out, "indval",             by_feature(r.iv, MI_T_DOUBLE, D, K, features));
  mi_set(out, "z",                  by_feature(r.z, MI_T_DOUBLE, D, K, features));
  mi_set(out, "p_values",           by_feature(r.p, MI_T_DOUBLE, D, K, features));
  mi_set(out, "groups",             by_feature(r.grp, MI_T_INTEGER, D, K, features));
  mi_set(out, "boot_change_points", by_feature(r.bcp, MI_T_DOUBLE, D, B, features));
  mi_set(out, "boot_sumz",          mi_matrix(r.bsum, B, 4, NULL, mi_words(SUMS)));
  mi_set(out, "gradient",           mi_numbers(r.x, n, NULL));
  mi_set(out, "n_samples",          mi_int(n));
  mi_new_mieco(&f, out, KIND, NULL, NULL, FRAME);
  return out;
}


//======================================================
// The table.
//======================================================
static const mi_arg_t ARGS_NEUTRAL[] = {
  MI_ARG("counts"), MI_ARG_NULL("groups"), MI_ARG_NULL("data"), MI_ARG_NULL("pool"), MI_ARG_INT("margin", 1), MI_ARG_DBL("conf_level", 0.95), MI_ARG_NULL("split"),
  MI_ARG_CPUS, MI_ARGS_END };
static const mi_arg_t ARGS_STOCHASTICITY[] = {
  MI_ARG("counts"), MI_ARG_NULL("groups"), MI_ARG_NULL("data"), MI_ARG_STR("metric", "jaccard"), MI_ARG_STR("null_model", "pf"), MI_ARG_LGL("abundance_weighted", 1),
  MI_ARG_INT("n_draws", 1000), MI_ARG_LGL("compare", 1), MI_ARG_INT("n_bootstraps", 999), MI_ARG_STR("p_adjust", "holm"), MI_ARG_INT("margin", 1),
  MI_ARG_INT("seed", 0), MI_ARG_NULL("split"), MI_ARG_CHOICES("split_adjust", "all level"), MI_ARG_CPUS, MI_ARGS_END };
static const mi_arg_t ARGS_TITAN[] = {
  MI_ARG("counts"), MI_ARG("gradient"), MI_ARG_NULL("data"), MI_ARG_INT("margin", 1), MI_ARG_INT("min_split", 5), MI_ARG_INT("permutations", 250),
  MI_ARG_CHOICES("permute", "split gradient"), MI_ARG_INT("n_bootstraps", 500), MI_ARG_CHOICES("change_point", "z indval"), MI_ARG_CHOICES("index", "indval_g indval"),
  MI_ARG_DBL("alpha", 0.05), MI_ARG_DBL("min_purity", 0.95), MI_ARG_DBL("min_reliability", 0.95), MI_ARG_INT("seed", 0), MI_ARG_CPUS, MI_ARGS_END };

const mi_fn_t FNS_NEUTRAL[] = {
  { "neutral_model",       run_neutral_model, ARGS_NEUTRAL },
  { "stochasticity_ratio", run_stochasticity, ARGS_STOCHASTICITY },
  { "titan",               run_titan,         ARGS_TITAN },
  { NULL, NULL, NULL }
};
