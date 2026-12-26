// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Phylogenetic structure and turnover against null models, by name
// (plans/core_call.md). Ported from mieco's own R code (MIT, the owner's):
// mpd_ses() and mntd_ses(), R/phylo_structure.r; beta_nti(), raup_crick_bray(),
// raup_crick_null() and assembly_processes(), R/assembly_processes.r; icamp(),
// R/icamp.r. The numbers are phylo_structure.c's, assembly.c's and icamp.c's.

#include "eco.h"
#include "call.h"
#include "dist_tests.h"
#include "hclust.h"
#include "icamp.h"
#include "mantel.h"
#include "phylo_signal.h"
#include "phylo_structure.h"
#include "prune_tree.h"
#include "root_midpoint.h"
#include "stats.h"

static const char *const FRAME[] = { "data.frame", NULL }, *const DIST[] = { "dist", NULL };

static double *dbls (size_t n) { return (double *) mi_alloc(n + 1, sizeof(double)); }
static int    *ints (size_t n) { return (int *)    mi_alloc(n + 1, sizeof(int)); }


//======================================================
// mpd_ses() and mntd_ses() (phylo_ses()).
//======================================================

// phylo_null_model(): in lower case, and without dots, spaces and underscores.
static const char *const NULLS[] = {
  "", "taxa_labels", "richness", "frequency", "sample_pool", "phylogeny_pool", "independent_swap", "trial_swap", "exact" };

static int null_model (const mi_frame_t *f, int stat) {
  const mi_node *x   = mi_frame_value(f, "null_model");
  const char    *s   = x->n == 1 ? mi_label(x, 0) : NULL, *k = s ? mi_choice_key(s) : "?", *all = "";
  int            text = x->type == MI_T_STRING;
  for (int m = PS_TAXA_LABELS; m <= PS_EXACT - stat; m++) {
    if (text && strcmp(k, mi_choice_key(NULLS[m])) == 0) return m;
    all = mi_text("%s%s'%s'", all, *all ? ", " : "", NULLS[m]);
  }
  mi_input_error("null_model", NULL, "`null_model` must be one of %s.%s", all, strcmp(k, "exact") == 0 && !(text && x->n_attr) ? " No exact null moments are implemented for MNTD." : "");
}

static mi_node *phylo_ses (const mi_node *args, int stat) {

  mi_frame_t f;
  mi_frame_begin(&f, stat ? "mntd_ses" : "mpd_ses", args);
  int weighted = mi_flag_arg(&f, "weighted"), model = null_model(&f, stat), draws = mi_draws_arg(&f, 1), exact = model == PS_EXACT;
  int n_swaps  = (int) mi_num_arg(&f, "n_swaps", 1, 0, INT_MAX, "a whole number of at least 0");
  int swap     = model == PS_IND_SWAP || model == PS_TRIAL_SWAP;

  mi_dims_t d;
  mi_taxa_t taxa;
  mi_tree_or_dm(&f);
  mi_check_arg(&f, "counts");
  mi_check_arg(&f, "margin");
  mi_check_arg(&f, "seed");
  mi_check_arg(&f, "cpus");
  mi_assert_numeric_counts(&f);
  mi_taxa_read(&f, model == PS_TAXA_LABELS || model == PS_PHYLO_POOL || exact, &taxa);
  mi_dims_read(&f, &d);

  int     n = d.n, nested = 1, *n_taxa = ints((size_t) n), *used = ints((size_t) n);
  size_t  N = (size_t) n;
  double *obs = dbls(6 * N), *mean = obs + n, *sd = mean + n, *rank = sd + n, *z = rank + n, *p = z + n;
  if (taxa.n < 2) {   // At most one taxon: every MPD and MNTD is NA.
    mi_richness(&f, n, n_taxa);
    for (int i = 0; i < n; i++) { obs[i] = mean[i] = sd[i] = rank[i] = MI_NA_REAL; used[i] = 0; }
  }
  else {
    ps_table_t tab;
    init_n_ptrs(20);
    phylo_structure_table(mi_table_matrix(&f.counts, f.margin), taxa.n, &tab);
    free_all();
    nested = phylo_structure(&tab, NULL, taxa.epar, taxa.echd, taxa.elen, taxa.dm, taxa.n, stat, weighted, model, draws, n_swaps,
                             (uint64_t) (int64_t) f.seed, f.cpus, n_taxa, obs, mean, sd, rank, used);
  }
  if (nested && swap)
    mi_warning("No swap is possible: every pair of samples is nested (one holds all the taxa of the other), so every null table is the observed one.");

  mi_node *out = mi_df_new(n), *index = mi_numbers(mean, n, NULL);
  for (int i = 0; i < n; i++) {
    z[i]            = (obs[i] - mean[i]) / sd[i];
    p[i]            = exact ? MI_NA_REAL : rank[i] / (used[i] + 1.0);
    index->v.d[i]   = -z[i];
    if (exact) used[i] = MI_NA_INT;
  }
  mi_df_add(out, "sample",    mi_strings(mi_names_or_numbers(d.samples, n), n));
  mi_df_add(out, "n_taxa",    mi_ints(n_taxa, n));
  mi_df_add(out, "obs",       mi_numbers(obs, n, NULL));
  mi_df_add(out, "null_mean", mi_numbers(mean, n, NULL));
  mi_df_add(out, "null_sd",   mi_numbers(sd, n, NULL));
  mi_df_add(out, "z",         mi_numbers(z, n, NULL));
  mi_df_add(out, stat ? "nti" : "nri", index);
  mi_df_add(out, "rank",      mi_numbers(rank, n, NULL));
  mi_df_add(out, "p_value",   mi_numbers(p, n, NULL));
  mi_df_add(out, "n_draws",   mi_ints(used, n));
  mi_df_built(out);
  mi_set(out, "method",     mi_string(f.fn));
  mi_set(out, "null_model", mi_string(NULLS[model]));
  mi_set(out, "n_draws",    mi_int(exact ? MI_NA_INT : draws));
  mi_set(out, "n_swaps",    swap ? mi_int(n_swaps) : NULL);
  mi_set(out, "weighted",   mi_arg_node(&f, "weighted"));
  const char *kind[] = { f.fn, NULL };
  mi_new_mieco(&f, out, kind, stat ? "Nearest Taxon Index (NTI)" : "Net Relatedness Index (NRI)", NULL, FRAME);
  return out;
}
static mi_node *run_mpd_ses  (const mi_node *args) { return phylo_ses(args, 0); }
static mi_node *run_mntd_ses (const mi_node *args) { return phylo_ses(args, 1); }


//======================================================
// beta_nti() (beta_nti_core()).
//======================================================
static const char *const DIST_KIND[] = { "dist", NULL };

static mi_node *beta_nti (mi_frame_t *f, int draws, int weighted, mi_node **more) {

  mi_dims_t   d;
  mi_taxa_t   taxa;
  asm_csr_t   x;
  asm_pairs_t pr;
  mi_tree_or_dm(f);
  mi_check_arg(f, "counts");
  mi_check_arg(f, "margin");
  mi_check_arg(f, "cpus");
  if (mi_frame_value(f, "pairs")) mi_check_arg(f, "pairs");
  mi_check_arg(f, "seed");
  mi_assert_numeric_counts(f);
  mi_taxa_read(f, 0, &taxa);
  mi_dims_read(f, &d);
  init_n_ptrs(20);
  assembly_table(mi_table_matrix(&f->counts, f->margin), &x);
  mi_pairs_read(f, x.n, &pr);

  mi_node *z   = mi_pairs_dist(x.n, d.samples);
  int      n   = (int) z->n, *used = ints(z->n);
  double  *obs = dbls(3 * z->n), *mean = obs + n, *sd = mean + n;
  assembly_beta_phylo(&x, &pr, taxa.epar, taxa.echd, taxa.elen, taxa.dm, 1, weighted, draws, f->seed, f->cpus, NULL, obs, mean, sd, used);
  for (int k = 0; k < n; k++) {
    double dev = obs[k] - mean[k];
    z->v.d[k] = dev / sd[k];
    if (sd[k] == 0 && used[k] > 1 && !mi_isnan(dev)) {   // Every draw gives the same.
      double most = fabs(obs[k]) > fabs(mean[k]) ? fabs(obs[k]) : fabs(mean[k]);
      z->v.d[k] = fabs(dev) <= 1e-12 * most ? 0 : dev > 0 ? INFINITY : -INFINITY;
    }
  }
  for (int k = 0; more && k < 3; k++) more[k] = mi_numbers(obs + (size_t) k * (size_t) n, n, NULL);
  return z;
}

static mi_node *run_beta_nti (const mi_node *args) {
  mi_frame_t f;
  mi_node   *more[3];
  mi_frame_begin(&f, "beta_nti", args);
  int      weighted = mi_flag_arg(&f, "weighted"), draws = mi_draws_arg(&f, 1);
  mi_node *z = beta_nti(&f, draws, weighted, more);
  mi_set(z, "method",    mi_string("beta_nti"));
  mi_set(z, "beta_mntd", more[0]);
  mi_set(z, "null_mean", more[1]);
  mi_set(z, "null_sd",   more[2]);
  mi_set(z, "n_draws",   mi_int(draws));
  mi_set(z, "weighted",  mi_arg_node(&f, "weighted"));
  mi_new_mieco(&f, z, DIST_KIND, "Beta Nearest Taxon Index (betaNTI)", NULL, DIST);
  return z;
}


//======================================================
// raup_crick_bray() (mode 0) and raup_crick_null() (1).
//======================================================
static mi_node *raup_crick (mi_frame_t *f, int mode, int draws, int seed, double **obs) {

  asm_csr_t   x;
  asm_pairs_t pr;
  mi_dims_t   d;
  mi_check_arg(f, "counts");
  mi_check_arg(f, "margin");
  mi_check_arg(f, "cpus");
  if (mi_frame_value(f, "pairs")) { mi_check_arg(f, "seed"); mi_check_arg(f, "pairs"); }
  mi_assert_numeric_counts(f);
  if (!mode) mi_check_whole(f, " (counts of individuals) for raup_crick_bray(): rarefy them first, with rarefy().");
  mi_dims_read(f, &d);
  init_n_ptrs(20);
  assembly_table(mi_table_matrix(&f->counts, f->margin), &x);
  if (!mode) assembly_whole(&x);
  mi_pairs_read(f, x.n, &pr);

  mi_node *v  = mi_pairs_dist(x.n, d.samples);
  int      n  = (int) v->n, *lt = ints(3 * v->n), *eq = lt + n, *gt = eq + n;
  *obs = dbls(v->n);
  assembly_raup_crick(&x, &pr, mode, draws, seed, f->cpus, NULL, *obs, lt, eq, gt);
#define OR_NA(x, value) ((x) == MI_NA_INT ? MI_NA_REAL : (value))
  if (!mode) {
    for (int k = 0; k < n; k++) v->v.d[k] = OR_NA(lt[k], 2 * ((lt[k] + eq[k] / 2.0) / draws) - 1);
    return v;
  }
  // (A pair with an empty sample: NA.)
  int *rich = ints((size_t) x.n);
  mi_richness(f, x.n, rich);
  for (int i = 0, k = 0; i < x.n; i++) for (int j = i + 1; j < x.n; j++, k++)
    v->v.d[k] = rich[i] && rich[j] ? OR_NA(eq[k], ((double) eq[k] + gt[k] + 1) / (draws + 1.0)) : MI_NA_REAL;
  return v;
}

static mi_node *run_raup_crick (const mi_node *args, int mode) {
  mi_frame_t f;
  double    *obs;
  mi_frame_begin(&f, mode ? "raup_crick_null" : "raup_crick_bray", args);
  int      draws = mi_draws_arg(&f, 1);
  mi_check_arg(&f, "counts");   // (Its checks come before `seed` is read.)
  mi_check_arg(&f, "margin");
  mi_check_arg(&f, "cpus");
  mi_check_arg(&f, "seed");
  mi_node *v = raup_crick(&f, mode, draws, f.seed, &obs);
  mi_set(v, "method", mi_string(f.fn));
  if (!mode) mi_set(v, "bray", mi_numbers(obs, (int) v->n, NULL));
  else {
    int *shared = ints(v->n);
    for (size_t k = 0; k < v->n; k++) shared[k] = mi_isnan(obs[k]) ? MI_NA_INT : (int) obs[k];
    mi_set(v, "shared", mi_ints(shared, (int) v->n));
  }
  mi_set(v, "n_draws", mi_int(draws));
  mi_new_mieco(&f, v, DIST_KIND, mode ? "Raup-Crick Dissimilarity (Null Model)" : "Raup-Crick (Bray-Curtis)", NULL, DIST);
  return v;
}
static mi_node *run_raup_crick_bray (const mi_node *args) { return run_raup_crick(args, 0); }
static mi_node *run_raup_crick_null (const mi_node *args) { return run_raup_crick(args, 1); }


//======================================================
// assembly_processes() (assembly_core()).
//======================================================
#define N_PROCESSES 5
static const char *const PROCESSES[] = {
  "homogeneous selection", "heterogeneous selection", "homogenizing dispersal", "dispersal limitation", "undominated" };

// assembly_triangle(): a dist, or a square matrix of numbers.
typedef struct { int n; const double *v; const char *const *labels; } triangle_t;

static triangle_t triangle (const mi_node *x, const char *what) {
  const mi_node *dim = mi_node_attr(x, "dim"), *dn = mi_node_attr(x, "dimnames"), *lab = NULL;
  triangle_t     t   = { 0, NULL, NULL };
  if (mi_node_inherits(x, "dist") && mi_node_attr(x, "Size") && (x->type == MI_T_DOUBLE || x->type == MI_T_INTEGER)) {
    t.n = mi_int_of(mi_node_attr(x, "Size"), 0);
    t.v = mi_doubles(x);
    lab = mi_node_attr(x, "Labels");
    size_t all = (size_t) t.n * ((size_t) t.n - 1) / 2;
    if (all > x->n) {   // (Beyond its values, NA.)
      double *v = dbls(all);
      for (size_t k = 0; k < all; k++) v[k] = k < x->n ? t.v[k] : MI_NA_REAL;
      t.v = v;
    }
  }
  else if (dim && dim->n == 2 && mi_is_numeric(x) && mi_int_of(dim, 0) == mi_int_of(dim, 1)) {
    size_t        n = (size_t) (t.n = mi_int_of(dim, 0)), k = 0;
    const double *m = mi_doubles(x);
    double       *v = dbls(n * n / 2);
    for (size_t i = 0; i < n; i++) for (size_t j = i + 1; j < n; j++) v[k++] = m[j + i * n];
    t.v = v;
    if (dn && dn->type == MI_T_LIST && dn->n == 2) lab = dn->v.list[0];
  }
  else mi_input_error(what, NULL, "`%s` must be a result of %s(), a dist, or a square matrix.", what, what);
  if (lab && lab->type != MI_T_NULL && lab->n) t.labels = mi_labels(lab);
  return t;
}

static int same_names (const char *const *a, const char *const *b, int n) {
  for (int i = 0; i < n; i++) if (a[i] != b[i] && (!a[i] || !b[i] || strcmp(a[i], b[i]) != 0)) return 0;
  return 1;
}

// stats::as.dist() of a square matrix, for the rule of missing metadata.
static void as_dist (mi_frame_t *f, const char *name) {
  const mi_node *x = mi_frame_value(f, name), *dim = mi_node_attr(x, "dim");
  if (!dim || dim->n != 2 || mi_node_inherits(x, "dist") || mi_int_of(dim, 0) != mi_int_of(dim, 1) || !mi_is_numeric(x)) return;
  triangle_t t = triangle(x, name);
  mi_node   *d = mi_pairs_dist(t.n, t.labels ? mi_strings(t.labels, t.n) : NULL);
  if (d->n) memcpy(d->v.d, t.v, d->n * sizeof(double));
  mi_frame_replace(f, name, d);
}

// The pairs of samples, named.
static mi_node *pair_table (const mi_pair_groups_t *g, const int *keep, int n, const char *const *names) {
  mi_node     *out = mi_df_new(n);
  const char **a   = (const char **) mi_alloc((size_t) n + 1, sizeof(char *)), **b = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
  int         *at  = ints((size_t) n);
  for (int k = 0; k < n; k++) { a[k] = names[at[k] = g->i[keep[k]]]; b[k] = names[g->j[keep[k]]]; }
  mi_df_add(out, "sample_1", mi_strings(a, n));
  mi_df_add(out, "sample_2", mi_strings(b, n));
  if (g->values) mi_df_add(out, "group", mi_take(g->values, at, n));
  return out;
}

static const char *underscored (const char *s) {
  char *t = (char *) mi_text("%s", s);
  for (char *c = t; *c; c++) if (*c == ' ') *c = '_';
  return t;
}

static mi_node *run_assembly (const mi_node *args) {

  static const char *const COUNTS[] = { "counts", NULL }, *const NTI[] = { "beta_nti", NULL };
  static const char *const VARS[]   = { "groups", "beta_nti", "rc_bray", NULL }, *const OTHERS[] = { "groups", "rc_bray", NULL };
  mi_frame_t f;
  mi_frame_begin(&f, "assembly_processes", args);
#define HAS(name) (mi_frame_value(&f, name)->type != MI_T_NULL)
  if (HAS("split")) return mi_split_run(&f);

  double cut[2];
  for (int k = 0; k < 2; k++) cut[k] = mi_num_arg(&f, k ? "rc_threshold" : "nti_threshold", 0, 0, INFINITY, "a single non-negative number");
  int given = HAS("beta_nti") && HAS("rc_bray"), draws = given ? 0 : mi_draws_arg(&f, 1), counts = HAS("counts");

  // Samples with a missing group are left out: of the counts, and of the given
  // results, which must then be distances over the same samples.
  if (HAS("groups")) {
    as_dist(&f, "beta_nti");
    as_dist(&f, "rc_bray");
    if (counts) {
      mi_check_arg(&f, "counts");
      mi_check_arg(&f, "margin");
      mi_na_rule(&f, COUNTS, VARS, 0);
    }
    else if (given) mi_na_rule(&f, NTI, OTHERS, 0);
  }

  mi_dims_t  d;
  triangle_t t[2];
  memset(&d, 0, sizeof(d));
  if (counts) {
    mi_check_arg(&f, "counts");
    mi_check_arg(&f, "margin");
    mi_dims_read(&f, &d);
  }
  else if (given) {
    t[0]      = triangle(mi_frame_value(&f, "beta_nti"), "beta_nti");
    d.n       = t[0].n;
    d.samples = t[0].labels ? mi_strings(t[0].labels, d.n) : NULL;
  }
  else mi_input_error("counts", NULL, "`counts` is required, unless `beta_nti` and `rc_bray` are both given.");
  if (d.n < 2) mi_input_error("counts", NULL, "`counts` must have at least two samples.");

  mi_pair_groups_t g;
  mi_pair_groups(&f, &d, &g);
  if (g.values) { f.pairs = g.pair; f.n_pairs = g.n_pairs; }
  if (!HAS("beta_nti")) {
    mi_node *z = beta_nti(&f, draws, 1, NULL);
    mi_frame_replace(&f, "beta_nti", z);
  }
  if (!HAS("rc_bray")) {
    // (Another seed: two null models on the same streams would not be
    // independent of each other.)
    double *obs;
    mi_check_arg(&f, "seed");
    if (!counts) mi_input_error("counts", NULL, "`counts` must be a valid numeric matrix, with at least one sample and one feature."); // # nocov
    mi_frame_replace(&f, "rc_bray", raup_crick(&f, 0, draws, pair_seed(f.seed, 1), &obs));
  }
#undef HAS
  for (int k = 0; k < 2; k++) t[k] = triangle(mi_frame_value(&f, k ? "rc_bray" : "beta_nti"), k ? "rc_bray" : "beta_nti");
  if (t[0].n != d.n || t[1].n != d.n) mi_input_error("beta_nti", NULL, "`beta_nti` and `rc_bray` must be over the same samples as `counts`.");
  for (int k = 0; k < 2; k++) if (d.samples && t[k].labels && !same_names(t[k].labels, d.samples->v.s, d.n))
    mi_input_error(k ? "rc_bray" : "beta_nti", NULL, "`%s` is not over the same samples as `counts`.", k ? "rc_bray" : "beta_nti");

  // Each pair that has a betaNTI, and its class.
  int  n = 0, *keep = ints((size_t) g.n_pairs), *cls = ints((size_t) g.n_pairs);
  for (int k = 0; k < g.n_pairs; k++) if (!mi_isnan(t[0].v[g.pair[k] - 1])) keep[n++] = k;
  mi_node *nti = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) n), *rc = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) n);
  for (int k = 0; k < n; k++) {
    double b = nti->v.d[k] = t[0].v[g.pair[keep[k]] - 1], r = rc->v.d[k] = t[1].v[g.pair[keep[k]] - 1];
    cls[k] = b < -cut[0] ? 0 : b > cut[0] ? 1 : mi_isnan(r) ? -1 : r < -cut[1] ? 2 : r > cut[1] ? 3 : 4;
  }
  mi_node    *out  = pair_table(&g, keep, n, mi_names_or_numbers(d.samples, d.n));
  mi_factor_t proc = { n, cls, N_PROCESSES, (const char **) PROCESSES, 0, NULL, -1 };
  mi_df_add(out, "beta_nti", nti);
  mi_df_add(out, "rc_bray",  rc);
  mi_df_add(out, "process",  mi_factor_node(&proc));

  // Proportions, over all pairs and by group.
  int rows = 1;
  const char **name = (const char **) mi_alloc((size_t) g.n_levels + 2, sizeof(char *));
  int *size  = ints((size_t) g.n_levels + 1), *count = ints(((size_t) g.n_levels + 1) * N_PROCESSES);
  memset(size,  0, ((size_t) g.n_levels + 1) * sizeof(int));
  memset(count, 0, ((size_t) g.n_levels + 1) * N_PROCESSES * sizeof(int));
  name[0] = "all";
  for (int l = 0; l < g.n_levels; l++) {
    int any = 0;
    for (int k = 0; k < n; k++) any |= g.of[keep[k]] == l;
    if (!any) continue;   // (No pair of it has a betaNTI.)
    name[rows] = g.level[l];
    for (int k = 0; k < n; k++) if (g.of[keep[k]] == l && cls[k] >= 0) { size[rows]++; count[rows * N_PROCESSES + cls[k]]++; }
    rows++;
  }
  for (int k = 0; k < n; k++) if (cls[k] >= 0) { size[0]++; count[cls[k]]++; }
  mi_node *props = mi_df_new(rows);
  mi_df_add(props, "group",   mi_strings(name, rows));
  mi_df_add(props, "n_pairs", mi_ints(size, rows));
  for (int p = 0; p < N_PROCESSES; p++) {
    mi_node *v = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) rows);
    for (int r = 0; r < rows; r++) v->v.d[r] = size[r] ? (double) count[r * N_PROCESSES + p] / size[r] : MI_NA_REAL;
    mi_df_add(props, underscored(PROCESSES[p]), v);
  }

  static const char *const KIND[] = { "assembly", NULL };
  mi_set(out, "proportions",   props);
  mi_set(out, "nti_threshold", mi_arg_node(&f, "nti_threshold"));
  mi_set(out, "rc_threshold",  mi_arg_node(&f, "rc_threshold"));
  mi_set(out, "n_draws",       mi_int(given ? MI_NA_INT : draws));
  mi_new_mieco(&f, out, KIND, "Community Assembly Processes", NULL, FRAME);
  return out;
}


//======================================================
// icamp() (icamp_core()).
//======================================================
static const char *const DRIFT[] = {
  "homogeneous_selection", "heterogeneous_selection", "homogenizing_dispersal", "dispersal_limitation", "drift" };

// icamp_bins(), and its bins numbered: by their labels, or (`by_taxon`) in the
// order of their first taxon.
static int number_bins (const int *label, int m, int by_taxon, int *out) {
  int most = 0, K = 0;
  for (int k = 0; k < m; k++) if (label[k] > most) most = label[k];
  int *no = ints((size_t) most);
  memset(no, 0, ((size_t) most + 1) * sizeof(int));
  if (by_taxon) for (int k = 0; k < m; k++) { if (!no[label[k]]) no[label[k]] = ++K; }
  else {
    for (int k = 0; k < m; k++) no[label[k]] = 1;
    for (int l = 0; l <= most; l++) if (no[l]) no[l] = ++K;
  }
  for (int k = 0; k < m; k++) out[k] = no[label[k]];
  return K;
}

// icamp_bins_tree(): the bins (from 1; 0: not present) of the D features.
static int bins_of_tree (const mi_tree_t *t, const char *const *features, const char *present, int D, double ds, int size, int *bin, double *cut) {
  int *at, *keep = ints((size_t) t->n_tips), m = 0;
  mi_match_names(t->tips, t->n_tips, features, D, &at);
  for (int k = 0; k < t->n_tips; k++) m += keep[k] = at[k] >= 0 && present[at[k]];
  if (m == 1) {
    for (int j = 0; j < D; j++) if (present[j]) bin[j] = 1;
    return 1;
  }
  pruned_tree_t pr;
  double        diameter;
  prune_tree(t->edge, t->n_edges, t->length, t->n_tips, keep, 0, &pr);
  int *label = ints((size_t) pr.n_tips), *strict = ints((size_t) pr.n_tips);
  icamp_bins(pr.n_edges, pr.edge, pr.len, pr.n_tips, ds, size, label, strict, &diameter, cut);
  int K = number_bins(label, pr.n_tips, 0, strict);
  for (int k = 0; k < pr.n_tips; k++) bin[at[pr.tips[k] - 1]] = strict[k];
  return K;
}

// icamp_bins_dm(): of the average-linkage tree of the taxa present, whose nodes
// sit at half their merge's height.
static int bins_of_dm (const double *dm, const char *present, int D, double ds, int size, int *bin, double *cut) {
  int   *idx = ints((size_t) D), m = 0;
  for (int j = 0; j < D; j++) if (present[j]) idx[m++] = j;
  if (m == 1) { bin[idx[0]] = 1; return 1; }
  size_t  M = (size_t) m, E = 2 * (M - 1), n = 0;
  double *d = dbls(M * M / 2), *h = dbls(M), *len = dbls(E), diameter;
  int    *merge = ints(E), *order = ints(M), *edge = ints(2 * E), *label = ints(M), *strict = ints(M);
  for (size_t a = 0; a < M; a++) for (size_t b = a + 1; b < M; b++) {
    size_t i = (size_t) idx[a], j = (size_t) idx[b];
    d[n++] = dm[i * (size_t) D - i * (i + 1) / 2 + j - i - 1];
  }
  int status = hclust_tree(d, m, HCLUST_AVERAGE, NULL, merge, h, order);
  if (status) mi_error("%s", hclust_problem(status)); // # nocov: the distances are finite
  for (size_t e = 0; e < E; e++) {
    size_t k = e % (M - 1);
    int    v = merge[e];
    len[e]      = h[k] / 2 - (v < 0 ? 0 : h[v - 1] / 2);
    if (len[e] < 0) len[e] = 0;
    edge[e]     = m + (int) k + 1;
    edge[e + E] = v < 0 ? -v : m + v;
  }
  icamp_bins((int) E, edge, len, m, ds, size, label, strict, &diameter, cut);
  int K = number_bins(label, m, 1, strict);
  for (int k = 0; k < m; k++) bin[idx[k]] = strict[k];
  return K;
}

static mi_node *run_icamp (const mi_node *args) {

  static const char *const INDEX[] = { "confidence", "ses_rc" }, *const COUNTS[] = { "counts", NULL }, *const GROUPS[] = { "groups", NULL };
  static const char *const LIMITS[] = { "nti_threshold", "rc_threshold", "conf_threshold", "max_distance" };
  mi_frame_t f;
  mi_dims_t  d;
  mi_taxa_t  taxa;
  double     cuts[4];
  mi_frame_begin(&f, "icamp", args);
  if (mi_frame_value(&f, "split")->type != MI_T_NULL) return mi_split_run(&f);
  mi_tree_or_dm(&f);
  int index = mi_choice_arg(&f, "index", INDEX, 2, 2);
  for (int k = 0; k < 4; k++) cuts[k] = mi_num_arg(&f, LIMITS[k], 0, 0, INFINITY, "a single non-negative number");
  if (cuts[2] > 1) mi_input_error("conf_threshold", NULL, "`conf_threshold` must be from 0 to 1.");
  int size  = (int) mi_num_arg(&f, "min_bin_size", 1, 1, INT_MAX, "a whole number, 1 or more");
  int draws = mi_draws_arg(&f, 2), grouped = mi_frame_value(&f, "groups")->type != MI_T_NULL;
  mi_check_arg(&f, "counts");
  mi_check_arg(&f, "margin");
  if (grouped && mi_na_rule(&f, COUNTS, GROUPS, 0)) { mi_check_arg(&f, "counts"); mi_check_arg(&f, "margin"); }
  mi_check_arg(&f, "cpus");
  mi_check_arg(&f, "seed");
  mi_assert_numeric_counts(&f);
  mi_check_whole(&f, " (counts of individuals) for icamp(): rarefy them first, with rarefy().");
  mi_dims_read(&f, &d);
  int n = d.n, D = d.p, any = 0, bad = 0;
  if (n < 2) mi_input_error("counts", NULL, "`counts` must have at least two samples.");

  // Each sample's individuals, and the taxa that some sample has.
  size_t        nv;
  const double *v       = mi_table_values(&f.counts, &nv);
  char         *present = (char *) mi_alloc((size_t) D + 1, 1);
  double       *ftot    = dbls((size_t) D);
  memset(ftot, 0, (size_t) D * sizeof(double));
  for (size_t k = 0; k < nv; k++) bad |= mi_isnan(v[k]);
  if (!bad) {
    init_n_ptrs(10);
    const ecomatrix_t *em = mi_table_matrix(&f.counts, f.margin);
    for (int i = 0; i < n; i++) {
      double sum = 0;
      for (int k = em->pos_vec[i]; k < em->pos_vec[i + 1]; k++) { sum += em->val_vec[k]; ftot[em->otu_vec[k]] += em->val_vec[k]; }
      bad |= mi_isnan(sum) || sum > 2147483648.0;
    }
    free_all();
  }
  if (bad) mi_input_error("counts", NULL, "`counts` must have no missing values, and samples of at most 2^31 individuals.");
  for (int j = 0; j < D; j++) any |= present[j] = ftot[j] > 0;
  if (!any) mi_input_error("counts", NULL, "`counts` has no taxon present in any sample.");

  // The distances among the taxa, and the bins.
  int    *bin = ints((size_t) D), K;
  double  cut = 0;
  memset(bin, 0, ((size_t) D + 1) * sizeof(int));
  mi_taxa_read(&f, 0, &taxa);
  if (mi_frame_value(&f, "taxa_dm")->type != MI_T_NULL) K = bins_of_dm(taxa.dm, present, D, cuts[3], size, bin, &cut);
  else {
    mi_phylo_t    t;
    mi_cut_tree_t one;
    if (D < 2) mi_cut_tree(f.tree_node, d.features->v.s, D, &one);   // (An error.)
    mi_tree_check(f.tree_node, 1, &t);
    mi_warn_unrooted_tree(&t.tree);
    K = bins_of_tree(&t.tree, d.features->v.s, present, D, cuts[3], size, bin, &cut);
  }

  mi_pair_groups_t g;
  mi_pair_groups(&f, &d, &g);
  if (g.values) { f.pairs = g.pair; f.n_pairs = g.n_pairs; }

  // The null model analysis.
  asm_csr_t   x;
  asm_pairs_t pr;
  asm_icamp_t s;
  int         P = g.n_pairs, *keep = ints((size_t) P), *zero = ints((size_t) D);
  double     *imp = dbls((size_t) P * N_PROCESSES);
  for (int j = 0; j < D; j++) zero[j] = bin[j] - 1;
  for (int k = 0; k < P; k++) keep[k] = k;
  init_n_ptrs(20);
  assembly_table(mi_table_matrix(&f.counts, f.margin), &x);
  assembly_whole(&x);
  mi_pairs_read(&f, n, &pr);
  assembly_icamp(&x, &pr, zero, taxa.epar, taxa.echd, taxa.elen, taxa.dm, grouped ? g.of : NULL, index, cuts, draws, f.seed, f.cpus, 0, imp, &s);

  mi_node *pairs = pair_table(&g, keep, P, mi_names_or_numbers(d.samples, n));
  for (int p = 0; p < N_PROCESSES; p++) mi_df_add(pairs, DRIFT[p], mi_numbers(imp + (size_t) p * (size_t) P, P, NULL));

  // By group: "all" of them, then each.
  int          G = grouped ? g.n_levels + 1 : 1, *np = ints((size_t) G), *gb = ints((size_t) G * (size_t) K), *bb = ints((size_t) G * (size_t) K);
  size_t       B = (size_t) G * (size_t) K;
  const char **gname = (const char **) mi_alloc((size_t) G, sizeof(char *)), **bname = (const char **) mi_alloc(B + 1, sizeof(char *));
  double      *mean = dbls((size_t) G * N_PROCESSES), *one = dbls((size_t) P), *ab = dbls(B), *pt = dbls(B * N_PROCESSES), *part = dbls(B * N_PROCESSES);
  int         *n_taxa = ints(B), *dom = ints(B);
  for (int a = 0; a < G; a++) {
    gname[a] = a ? g.level[a - 1] : "all";
    for (int p = 0; p < N_PROCESSES; p++) {
      np[a] = 0;
      for (int k = 0; k < P; k++) {
        int whole = !a || g.of[k] == a - 1;
        for (int q = 0; q < N_PROCESSES; q++) whole &= !mi_isnan(imp[(size_t) q * (size_t) P + (size_t) k]);
        if (whole) one[np[a]++] = imp[(size_t) p * (size_t) P + (size_t) k];
      }
      mean[p * G + a] = np[a] ? mi_mean(one, (size_t) np[a], 0) : MI_NA_REAL;
    }
    // (The kernel has the groups first, and all of them last.)
    int r = a ? a - 1 : G - 1;
#define BINS(b, q) s.bins[(size_t) r + (size_t) s.n_groups * ((size_t) (b) + (size_t) s.n_bins * (size_t) (q))]
    double m = BINS(0, 6);
    for (int b = 0; b < K; b++) {
      size_t at = (size_t) a * (size_t) K + (size_t) b;
      double sw = BINS(b, 0), most = -1;
      gb[at]     = a;
      bb[at]     = b + 1;
      bname[at]  = gname[a];
      n_taxa[at] = 0;
      for (int j = 0; j < D; j++) n_taxa[at] += bin[j] == b + 1;
      ab[at]  = m > 0 ? sw / m : MI_NA_REAL;
      dom[at] = -1;
      for (int p = 0; p < N_PROCESSES; p++) {
        double c = BINS(b, p + 1);
        pt[at + B * (size_t) p]   = sw > 0 ? c / sw : MI_NA_REAL;
        part[at + B * (size_t) p] = m > 0 ? c / m : MI_NA_REAL;
        if (sw > 0 && c / sw > most) { most = c / sw; dom[at] = p; }
      }
    }
#undef BINS
  }
  mi_node *groups = mi_df_new(G), *bins = mi_df_new((int) B), *contrib = mi_df_new((int) B), *tab = mi_df_new(D);
  mi_df_add(groups, "group",   mi_strings(gname, G));
  mi_df_add(groups, "n_pairs", mi_ints(np, G));
  mi_factor_t proc = { (int) B, dom, N_PROCESSES, (const char **) DRIFT, 0, NULL, -1 };
  for (int k = 0; k < 2; k++) {
    mi_node *t = k ? contrib : bins;
    mi_df_add(t, "group",     mi_strings(bname, (int) B));
    mi_df_add(t, "bin",       mi_ints(bb, (int) B));
    mi_df_add(t, "n_taxa",    mi_ints(n_taxa, (int) B));
    mi_df_add(t, "abundance", mi_numbers(ab, (int) B, NULL));
    if (!k) mi_df_add(t, "process", mi_factor_node(&proc));
  }
  for (int p = 0; p < N_PROCESSES; p++) {
    mi_df_add(groups,  DRIFT[p], mi_numbers(mean + p * G, G, NULL));
    mi_df_add(bins,    DRIFT[p], mi_numbers(pt   + B * (size_t) p, (int) B, NULL));
    mi_df_add(contrib, DRIFT[p], mi_numbers(part + B * (size_t) p, (int) B, NULL));
  }
  for (int j = 0; j < D; j++) if (!bin[j]) bin[j] = MI_NA_INT;
  mi_df_add(tab, "feature", mi_strings(mi_names_or_numbers(d.features, D), D));
  mi_df_add(tab, "bin",     mi_ints(bin, D));
  mi_df_built(tab);

  static const char *const KIND[] = { "icamp", NULL }, *const NONE[] = { NULL };
  mi_node *out = mi_list(5, "pairs", pairs, "groups", groups, "bins", bins, "contributions", contrib, "taxa", tab);
  mi_set(out, "index",          mi_string(INDEX[index]));
  mi_set(out, "nti_threshold",  mi_arg_node(&f, "nti_threshold"));
  mi_set(out, "rc_threshold",   mi_arg_node(&f, "rc_threshold"));
  mi_set(out, "conf_threshold", mi_arg_node(&f, "conf_threshold"));
  mi_set(out, "n_draws",        mi_int(draws));
  mi_set(out, "max_distance",   mi_arg_node(&f, "max_distance"));
  mi_set(out, "min_bin_size",   mi_int(size));
  mi_set(out, "cut",            mi_dbl(cut));
  mi_new_mieco(&f, out, KIND, "Community Assembly by Phylogenetic Bin (iCAMP)", NULL, NONE);
  return out;
}


//======================================================
// The table.
//======================================================
static const mi_arg_t ARGS_SES[] = {
  MI_ARG("counts"), MI_ARG_NULL("tree"), MI_ARG_NULL("taxa_dm"), MI_ARG_LGL("weighted", 0), MI_ARG_STR("null_model", "taxa_labels"),
  MI_ARG_INT("n_draws", 999), MI_ARG_INT("n_swaps", 1000), MI_ARG_INT("margin", 1), MI_ARG_INT("seed", 0), MI_ARG_CPUS, MI_ARGS_END };

static const mi_arg_t ARGS_NTI[] = {
  MI_ARG("counts"), MI_ARG_NULL("tree"), MI_ARG_NULL("taxa_dm"), MI_ARG_LGL("weighted", 1), MI_ARG_INT("n_draws", 999), MI_ARG_INT("margin", 1),
  MI_ARG_NULL("pairs"), MI_ARG_INT("seed", 0), MI_ARG_CPUS, MI_ARGS_END };

static const mi_arg_t ARGS_RC[] = {
  MI_ARG("counts"), MI_ARG_INT("n_draws", 999), MI_ARG_INT("margin", 1), MI_ARG_NULL("pairs"), MI_ARG_INT("seed", 0), MI_ARG_CPUS, MI_ARGS_END };

static const mi_arg_t ARGS_ASSEMBLY[] = {
  MI_ARG_NULL("counts"), MI_ARG_NULL("tree"), MI_ARG_NULL("taxa_dm"), MI_ARG_NULL("groups"), MI_ARG_NULL("data"), MI_ARG_INT("n_draws", 999),
  MI_ARG_DBL("nti_threshold", 2), MI_ARG_DBL("rc_threshold", 0.95), MI_ARG_NULL("beta_nti"), MI_ARG_NULL("rc_bray"), MI_ARG_INT("margin", 1),
  MI_ARG_INT("seed", 0), MI_ARG_NULL("split"), MI_ARG_CPUS, MI_ARGS_END };

static const mi_arg_t ARGS_ICAMP[] = {
  MI_ARG("counts"), MI_ARG_NULL("tree"), MI_ARG_NULL("taxa_dm"), MI_ARG_NULL("groups"), MI_ARG_NULL("data"), MI_ARG_DBL("max_distance", 0.2),
  MI_ARG_INT("min_bin_size", 24), MI_ARG_STR("index", "confidence"), MI_ARG_DBL("nti_threshold", 1.96), MI_ARG_DBL("rc_threshold", 0.95),
  MI_ARG_DBL("conf_threshold", 0.975), MI_ARG_INT("n_draws", 1000), MI_ARG_INT("margin", 1), MI_ARG_INT("seed", 0), MI_ARG_NULL("split"),
  MI_ARG_CPUS, MI_ARGS_END };

//======================================================
// phylo_signal() (R/phylo_signal.r), whose correlogram is
// call_mantel.c's.
//======================================================

// columns_formula(): names of columns of `data`, as the formula that adds them.
static const mi_node *columns_formula (const mi_node *x, const mi_node *data) {
  const char *text = "~";
  if (x->type != MI_T_STRING || !x->n) return x;
  for (size_t k = 0; k < x->n; k++) {
    if (!x->v.s[k] || strchr(x->v.s[k], '~') || !mi_data_column(data, x->v.s[k])) return x;
    text = mi_text("%s%s%s", text, k ? " + " : "", mi_name_code(x->v.s[k]));
  }
  return dt_formula(text);
}

// as.data.frame(x, part = "optima"): a row per taxon.
const mi_node *mi_optima_table (const mi_node *x) {
  const mi_node *names = mi_node_attr(x, "dimnames");
  int            p = mi_int_of(mi_node_attr(x, "dim"), 0);
  mi_node       *out = mi_df_new(p);
  mi_df_add(out, "feature", mi_strings(names->v.list[0]->v.s, p));
  for (size_t j = 0; j < names->v.list[1]->n; j++) mi_df_add(out, names->v.list[1]->v.s[j], mi_numbers(x->v.d + j * (size_t) p, p, NULL));
  mi_df_built(out);
  return out;
}

// ps_phylo_dist(): the distances among the `p` taxa `keep` of the table's D.
static const double *signal_dm (const mi_frame_t *f, const char *const *features, int D, const int *keep, int p) {
  const mi_node *x = mi_frame_value(f, "taxa_dm"), *lab;
  const char   **used = (const char **) mi_alloc((size_t) p, sizeof(char *));
  mi_taxa_t      taxa;
  mi_table_t     t;
  size_t         m = 0;
  if (features) for (int j = 0; j < p; j++) used[j] = features[keep[j]];
  if (x->type != MI_T_NULL) {
    // With labels, only the taxa used need be among them; without, its rows are
    // all the taxa, in order.
    if (mi_node_inherits(x, "dist")) lab = mi_node_attr(x, "Labels");
    else { mi_table_read(x, &t); lab = mi_table_names(&t, 1); }
    if (features && lab && lab->type != MI_T_NULL) { mi_taxa_of(f, used, p, 0, &taxa); return taxa.dm; }
    mi_taxa_of(f, features, D, 0, &taxa);
    if (p == D) return taxa.dm;
  }
  double *out = dbls((size_t) p * ((size_t) p - 1) / 2);
  if (x->type != MI_T_NULL) {
    for (int b = 0; b < p; b++) for (int a = b + 1; a < p; a++) out[m++] = taxa.dm[dt_pair(D, keep[a], keep[b])];
    return out;
  }
  mi_taxa_of(f, used, p, 0, &taxa);
  patristic(p, taxa.epar, taxa.echd, taxa.elen, f->cpus, out);
  return out;
}

static mi_node *run_phylo_signal (const mi_node *args) {

  static const mi_arg_t    INNER[]  = { MI_ARG("counts"), MI_ARG("data"), MI_ARG("na_vars"), MI_ARG("margin"), MI_ARG("permutations"), MI_ARGS_END };
  static const char *const COUNTS[] = { "counts", NULL }, *const VARS[] = { "na_vars", NULL }, *const KIND[] = { "phylo_signal", "mantel_correlogram", NULL };
  mi_frame_t       f;
  mi_dims_t        d;
  mi_data_t        df;
  mi_formula_err_t err = { 0 };
  dt_perm_t        pm;
  dt_classes_t     o = { 0 };
  mi_frame_begin(&f, "phylo_signal", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  mi_tree_or_dm(&f);
  mi_check_arg(&f, "counts");
  mi_check_arg(&f, "margin");
  mi_check_arg(&f, "seed");
  mi_check_arg(&f, "cpus");
  o.method      = dt_choice(&f, "method", "pearson spearman kendall");
  o.p_adjust    = dt_correlogram_adjust(&f);
  int scale     = mi_flag_arg(&f, "scale");
  o.progressive = mi_flag_arg(&f, "progressive");
  if (mi_frame_value(&f, "breaks")->type != MI_T_NULL && mi_given(&f, "n_classes")) mi_input_error(NULL, NULL, "Give `breaks` or `n_classes`, not both.");

  // The variables: those of `formula`, or every numeric column that varies among
  // the samples.
  const mi_node *data = mi_frame_value(&f, "data"), *dim = mi_node_attr(data, "dim"), *formula = mi_frame_value(&f, "formula"), *vars = formula;
  mi_node       *left_out = NULL;
  if (data->type == MI_T_NULL) mi_input_error("data", NULL, "`data` is required: a data frame of the environmental variables, one row per sample.");
  if (!mi_node_inherits(data, "data.frame") && !(dim && dim->n == 2)) mi_input_error("data", NULL, "`data` must be a data frame, with one row per sample.");
  if (mi_data_read(data, &df, &err)) mi_formula_raise(&err);
  if (formula->type == MI_T_NULL) vars = dt_numeric_columns(&f, &df, NULL, "`data` has no numeric column.", &left_out);
  else vars = formula = columns_formula(formula, data);
  mi_frame_t s = f;
  s.table    = INNER;
  s.n_args   = 5;
  s.value[0] = mi_frame_value(&f, "counts");
  s.value[1] = mi_frame_value(&f, "data");
  s.value[2] = vars;
  s.value[3] = mi_frame_value(&f, "margin");
  s.value[4] = mi_frame_value(&f, "permutations");
  if (mi_na_rule(&s, COUNTS, VARS, 0)) {
    mi_frame_replace(&f, "counts", s.value[0]);
    mi_check_arg(&f, "counts");
    mi_check_arg(&f, "margin");
  }
  if (mi_data_read(s.value[1], &df, &err)) mi_formula_raise(&err);

  mi_count_values(&f.counts, "`counts`", NULL);
  mi_dims_read(&f, &d);
  int                n = d.n, D = d.p, *rows, p = 0, k;
  const char *const *features = d.features ? d.features->v.s : NULL;
  if (!features && mi_frame_value(&f, "taxa_dm")->type == MI_T_NULL) mi_input_error("counts", NULL, "`counts` must have taxa names, to match them to the tips of `tree`.");
  if (features && (k = mi_first_repeat(features, D)) >= 0) mi_input_error("counts", NULL, "`counts` has duplicated taxa names: \"%s\".", features[k] ? features[k] : "NA");
  if (mi_match_rows(d.samples ? d.samples->v.s : NULL, n, df.rows, df.n, "`counts`", "`data`", "row", &rows, &err)) mi_formula_raise(&err);
  mi_names_t name = { NULL, 0, 0 };
  double    *env  = dt_env_vars(formula, &df, rows, n, NULL, "Niche optima are means of numeric variables; leave factors out of `formula`.", &name);

  // The optima, and the taxa that have them.
  size_t  V = (size_t) name.n, DD = (size_t) D;
  double *opt = dbls(DD * V), *w = dbls(DD), *sds = dbls(V);
  int    *keep = ints(DD);
  init_n_ptrs(20);
  ps_optima(mi_table_matrix(&f.counts, f.margin), env, name.n, opt, w);
  free_all();
  const char *const *labels = mi_names_or_numbers(d.features, D);
  mi_names_t         gone = { NULL, 0, 0 };
  const char        *said = "";
  for (int j = 0; j < D; j++) {
    if (w[j] > 0) { keep[p++] = j; continue; }
    if (gone.n < 5) said = mi_text("%s%s%s", said, gone.n ? ", " : "", labels[j] ? labels[j] : "NA");
    mi_names_add(&gone, labels[j]);
  }
  if (gone.n) {
    if (gone.n > 5) said = mi_text("%s, and %d more", said, gone.n - 5);
    mi_message_t m = { mi_text("Left out %d tax%s absent from every sample: %s.", gone.n, gone.n == 1 ? "on" : "a", said), NULL, NULL, NULL, NULL, 0 };
    mi_message(&m);
  }
  if (p < 3) mi_input_error("counts", NULL, "`counts` must have at least 3 taxa present in some sample; it has %d.", p);
  double      *own = dbls((size_t) p * V), *std = dbls((size_t) p * V), *x = dbls((size_t) p * ((size_t) p - 1) / 2);
  const char **who = (const char **) mi_alloc((size_t) p, sizeof(char *));
  for (size_t v = 0; v < V; v++) sds[v] = mi_sd(env + v * (size_t) n, (size_t) n, 0);
  for (int j = 0; j < p; j++) who[j] = labels[keep[j]];
  for (size_t v = 0; v < V; v++) for (size_t j = 0, at; j < (size_t) p; j++) {
    at      = v * (size_t) p + j;
    own[at] = opt[v * DD + (size_t) keep[j]];
    std[at] = scale ? own[at] / sds[v] : own[at];
  }
  coord_dist(p, name.n, std, x);

  const double *y = signal_dm(&f, features, D, keep, p);
  dt_perms(&f, p, "taxon", &pm);
  o.pm          = &pm;
  o.alternative = -1;   // "sign"
  o.cutoff      = 1;
  o.unit        = "taxa";
  mi_node *out = dt_correlogram(&f, x, y, p, &o);
  mi_set(out, "optima",    mi_matrix(own, p, name.n, mi_strings(who, p), mi_strings(name.s, name.n)));
  mi_set(out, "variables", mi_strings(name.s, name.n));
  mi_set(out, "scale",     mi_arg_node(&f, "scale"));
  mi_set(out, "dropped",   mi_strings(gone.s, gone.n));
  mi_set(out, "left_out",  left_out);
  mi_new_mieco(&f, out, KIND, NULL, NULL, FRAME);
  return out;
}


static const mi_arg_t ARGS_SIGNAL[] = {
  MI_ARG("counts"), MI_ARG_NULL("data"), MI_ARG_NULL("formula"), MI_ARG_NULL("tree"), MI_ARG_NULL("taxa_dm"), MI_ARG_LGL("scale", 1), MI_ARG_INT("margin", 1),
  MI_ARG_NULL("breaks"), MI_ARG_INT("n_classes", 50), MI_ARG_STR("method", "pearson"), MI_ARG_INT("permutations", 999), MI_ARG_STR("p_adjust", "holm"),
  MI_ARG_LGL("progressive", 1), MI_ARG_INT("seed", 0), MI_ARG_NULL("split"),
  MI_ARG_CHOICES("split_adjust", "all level"), MI_ARG_CPUS, MI_ARGS_END };

const mi_fn_t FNS_PHYLO[] = {
  { "mpd_ses",            run_mpd_ses,         ARGS_SES },
  { "mntd_ses",           run_mntd_ses,        ARGS_SES },
  { "beta_nti",           run_beta_nti,        ARGS_NTI },
  { "raup_crick_bray",    run_raup_crick_bray, ARGS_RC },
  { "raup_crick_null",    run_raup_crick_null, ARGS_RC },
  { "assembly_processes", run_assembly,        ARGS_ASSEMBLY },
  { "icamp",              run_icamp,           ARGS_ICAMP },
  { "phylo_signal",       run_phylo_signal,    ARGS_SIGNAL },
  { NULL, NULL, NULL }
};
