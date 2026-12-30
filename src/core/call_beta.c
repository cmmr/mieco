// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The beta diversity metrics by name, for mi_call(): each handler is its
// function of R/beta_div.r, R/vegdist_metrics.r, R/beta_partition.r,
// R/assembly_processes.r (beta_mpd() and the like) or R/philr.r, line for line.

#include "call.h"
#include "call_tables.h"
#include "beta_div.h"
#include "unifrac.h"
#include "eco.h"
#include "stats.h"


//======================================================
// The distances `v` of n samples by their places: place
// k is the pair (i, j), i < j, from 0.
//======================================================
static void pair_at (size_t k, int n, int *i, int *j) {
  size_t left = (size_t) n - 1;
  for (*i = 0; k >= left; (*i)++) k -= left--;
  *j = *i + 1 + (int) k;
}

// The name of sample i, or its place: "NA" for a missing name.
static const char *label_of (const mi_node *ids, int i) {
  if (!ids) return mi_text("%d", i + 1);
  return ids->v.s[i] ? ids->v.s[i] : "NA";
}


//======================================================
// .Call(C_beta_div, ...) and .Call(C_unifrac, ...), as
// src/core/beta_div.c and src/core/unifrac.c do them.
//======================================================
static mi_node *bare_dist (int n) {
  size_t n_dist = (size_t) n * ((size_t) n - 1) / 2;
  if (n_dist > INT_MAX) mi_error("%d samples have too many pairs.", n); // # nocov
  return mi_node_new(mi_result_pool(), MI_T_DOUBLE, n_dist);
}

static void set_dist_class (mi_node *d) {
  mi_pool *pool = mi_result_pool();
  mi_node *cls  = mi_node_new(pool, MI_T_STRING, 2);
  cls->v.s[0]   = "mieco";
  cls->v.s[1]   = "dist";
  mi_node_set_attr(pool, d, "class", cls);
}

static mi_node *new_dist (int n, const mi_node *ids) {
  mi_pool *pool = mi_result_pool();
  mi_node *d    = bare_dist(n);
  set_dist_class(d);
  mi_node_set_attr(pool, d, "Size",  mi_node_integer(pool, n));
  mi_node_set_attr(pool, d, "Diag",  mi_node_logical(pool, 0));
  mi_node_set_attr(pool, d, "Upper", mi_node_logical(pool, 0));
  if (ids) mi_node_set_attr(pool, d, "Labels", mi_result_node(ids));
  return d;
}

static mi_node *beta_kernel (const mi_frame_t *f, int algorithm) {
  
  init_n_ptrs(10);
  
  ecomatrix_t *em = mi_table_matrix(&f->counts, f->margin);
  mi_node     *d  = new_dist(em->n_samples, mi_table_names(&f->counts, f->margin));
  
  beta_div(algorithm, em, f->norm, f->pseudocount, f->pairs, f->n_pairs, f->cpus, f->power, d->v.d);
  
  free_all();
  return d;
}

static mi_node *unifrac_kernel (const mi_frame_t *f, int algorithm) {
  
  init_n_ptrs(f->cpus + 10);
  
  ecomatrix_t *em = mi_table_by_tip(&f->counts, f->margin, &f->tree);
  ecotree_t   *et = mi_tree_nodes(&f->tree);
  mi_node     *d  = new_dist(em->n_samples, mi_table_names(&f->counts, f->margin));
  
  unifrac(algorithm, em, et, f->pairs, f->n_pairs, f->cpus, f->alpha, d->v.d);
  
  free_all();
  return d;
}


// bphylo_metric() (R/assembly_processes.r), up to its dist_result(): the mean
// distance between the features of two samples (stat 0), or to the nearest one
// (1).
static mi_node *bphylo_kernel (mi_frame_t *f, int stat, int weighted) {

  mi_check_arg(f, "clust");
  mi_tree_or_dm(f);
  mi_check_arg(f, "counts");
  mi_check_arg(f, "margin");
  mi_check_arg(f, "cpus");
  mi_check_arg(f, "pairs");
  mi_assert_numeric_counts(f);
  mi_taxa_t taxa;
  mi_taxa_read(f, 0, &taxa);

  asm_csr_t x;
  init_n_ptrs(20);
  assembly_table(mi_table_matrix(&f->counts, f->margin), &x);

  asm_pairs_t pr;
  mi_pairs_read(f, x.n, &pr);
  mi_node *d = mi_pairs_dist(x.n, mi_table_names(&f->counts, f->margin));

  // (Of the null model, which observed values have none of.)
  double *none = (double *) mi_alloc(d->n + 1, 2 * sizeof(double));
  int    *used = (int *)    mi_alloc(d->n + 1, sizeof(int));
  assembly_beta_phylo(
    &x, &pr, taxa.epar, taxa.echd, taxa.elen, taxa.dm, stat, weighted, 0, 0, f->cpus, NULL, d->v.d, none, none + d->n, used );
  return d;
}


//======================================================
// Arithmetic on the finished distances.
//======================================================
static mi_node *times_two (mi_node *d) {
  for (size_t k = 0; k < d->n; k++) d->v.d[k] = 2 * d->v.d[k];
  return d;
}

static mi_node *squared (mi_node *d) {
  for (size_t k = 0; k < d->n; k++) d->v.d[k] = d->v.d[k] * d->v.d[k];
  return d;
}

// sqrt(), with R's warning.
static mi_node *square_root (mi_node *d) {
  int invalid = 0;
  for (size_t k = 0; k < d->n; k++) {
    double x = d->v.d[k];
    if (x < 0) invalid = 1;
    // (A missing distance stays as it is, NA or NaN, as R's sqrt() leaves
    // it: the C library's own may give another NaN for it, and that of
    // Windows before UCRT does, which made NaN of the NA of a pair not
    // asked for.)
    if (mi_isnan(x)) continue;
    d->v.d[k] = sqrt(x);
  }
  if (invalid) mi_warning("NaNs produced");
  return d;
}


//======================================================
// The checks of the values (R/metric_values.r).
//======================================================

static int gives_negative (int norm) {
  return norm == NORM_CLR || norm == NORM_RCLR || norm == NORM_LOG;
}

// metric_values_check(), for a metric of abundances ("nonneg").
static void metric_values_check (const mi_frame_t *f) {
  const char *name = mi_metric_name(f->fn);
  if (gives_negative(f->norm))
    mi_input_error(
      "norm", NULL, "%s needs non-negative values; `norm = '%s'` gives negative ones. %s", name, mi_norm_id(f->norm),
      f->norm == NORM_CLR  ? "Use Euclidean distance on CLR values: the Aitchison distance (`metric = 'aitchison'`, or "
                             "`metric = 'euclidean', norm = 'clr'`)."
    : f->norm == NORM_RCLR ? "Use Euclidean distance on RCLR values: the robust Aitchison distance (`metric = "
                             "'robust_aitchison'`, or `metric = 'euclidean', norm = 'rclr'`)."
    :                        "Use a metric for any values, such as `metric = 'euclidean'`, or a `norm` without logs, "
                             "such as 'percent'." );
  if (f->norm != NORM_BINARY && mi_any_negative(f))
    mi_input_error(
      "counts", NULL, "%s needs non-negative values; `counts` has negative ones. Use a metric for any values, such as "
      "`metric = 'euclidean'`.", name );
}

// ... and for mahalanobis_distance(), whose norms FN_NORMS lists
// (R/schema_specs.r).
static void mahalanobis_norm_check (const mi_frame_t *f) {
  if (f->norm != NORM_PERCENT && f->norm != NORM_CLR && f->norm != NORM_RCLR && f->norm != NORM_CHISQ) return;
  const char *name = mi_metric_name(f->fn);
  mi_input_error(
    "norm", NULL, "`norm = '%s'` can't be used with %s: %s needs an invertible covariance of the features, which is "
    "singular when every sample's values add up to the same total (proportions, CLR, RCLR and chi-square values, and "
    "rarefied counts).", mi_norm_id(f->norm), name, name );
}

// vd_nonneg() (R/vegdist_metrics.r)
static void vd_nonneg (const mi_frame_t *f) {
  if (mi_any_negative(f)) mi_input_error("counts", NULL, "`counts` contains negative values.");
}

// part_norm() and part_nonneg() (R/beta_partition.r)
static void part_norm (const mi_frame_t *f, int incidence) {
  const mi_node *x = mi_frame_value(f, "norm");
  if (x->type != MI_T_STRING || x->n != 1 || !x->v.s[0])
    mi_input_error("norm", NULL, "`norm` must be a single string.");
  int norm = mi_norm_starting(x);
  if (incidence && norm >= 0 && norm != NORM_NONE)
    mi_input_error("norm", NULL, "`norm` is only used by the abundance indices ('bray', 'ruzicka'); the incidence indices use presence and absence.");
  if (norm >= 0 && gives_negative(norm))
    mi_input_error(
      "norm", NULL, "`norm = '%s'` gives negative values, which the abundance partition can't use. Use one that keeps "
      "them non-negative, such as 'none', 'percent', 'hellinger' or 'tmm'.", x->v.s[0] );
}

static void part_nonneg (const mi_frame_t *f) {
  if (mi_any_negative(f))
    mi_input_error(
      "counts", NULL, "`counts` contains negative values; the partition of beta diversity needs abundances of at "
      "least 0." );
}

// bhattacharyya_finite()
static void bhattacharyya_finite (const mi_node *d) {
  size_t first = 0, n_inf = 0;
  for (size_t k = 0; k < d->n; k++)
    if (isinf(d->v.d[k]) && n_inf++ == 0) first = k;
  if (!n_inf) return;
  int i, j;
  const mi_node *ids = mi_node_attr(d, "Labels");
  pair_at(first, mi_node_attr(d, "Size")->v.i[0], &i, &j);
  mi_input_error(
    "counts", NULL, "Samples '%s', '%s' share no feature, so their Bhattacharyya distance is infinite%s: choose another "
    "metric, such as hellinger, or leave out samples that share nothing.", label_of(ids, i), label_of(ids, j),
    n_inf > 1 ? mi_text(" (and %d more pairs)", (int) n_inf - 1) : "" );
}


// A sample of a warning: its name, and its place among those gathered.
typedef struct { const char *name; size_t at; } sample_t;

static int cmp_name (const void *a, const void *b) {
  const sample_t *x = (const sample_t *) a, *y = (const sample_t *) b;
  int c = !x->name || !y->name ? (y->name != NULL) - (x->name != NULL) : strcmp(x->name, y->name);
  return c ? c : (x->at > y->at) - (x->at < y->at);
}

// unique(x), in place: how many are left.
static size_t unique (const char **x, size_t n) {
  sample_t *s    = (sample_t *) mi_alloc(n, sizeof(sample_t));
  char     *once = (char *)     mi_alloc(n, 1);
  for (size_t k = 0; k < n; k++) { s[k].name = x[k]; s[k].at = k; }
  qsort(s, n, sizeof(sample_t), cmp_name);
  for (size_t k = 0; k < n; k++)
    once[s[k].at] = k == 0 || (s[k].name && s[k - 1].name ? strcmp(s[k].name, s[k - 1].name) != 0
                                                          : s[k].name != s[k - 1].name);
  size_t m = 0;
  for (size_t k = 0; k < n; k++) if (once[k]) x[m++] = x[k];
  return m;
}

// dist_values_check(): a warning of distances that are not finite or, for a
// metric that can't be, negative.
static void dist_values_check (const mi_node *d, const char *id) {
  
  const double *v    = d->v.d;
  size_t        n    = d->n, n_bad = 0;
  double        most = 1;
  int           negative = 0;
  
  for (size_t k = 0; k < n; k++) {
    if (!mi_isfinite(v[k]) && !mi_is_na(v[k])) n_bad++;
    else if (fabs(v[k]) > most)             most = fabs(v[k]);
  }
  // (Rounding error leaves zeros a little below 0.)
  double tol = 1e-10 * most;
  if (!n_bad && strcmp(id, "morisita") != 0) {
    negative = 1;
    for (size_t k = 0; k < n; k++) n_bad += v[k] < -tol;
  }
  if (!n_bad) return;
  
  // The samples of each pair: the first ones, then the second ones.
  const mi_node *ids     = mi_node_attr(d, "Labels");
  int            size    = mi_node_attr(d, "Size")->v.i[0];
  const char   **samples = (const char **) mi_alloc(2 * n_bad, sizeof(const char *));
  const char    *text    = "";
  size_t         k = 0, m = 0;
  for (int i = 0; i < size - 1; i++)
    for (int j = i + 1; j < size; j++, k++) {
      if (negative ? !(v[k] < -tol) : mi_isfinite(v[k]) || mi_is_na(v[k])) continue;
      if (m < 3) text = mi_text("%s%s'%s' and '%s'", text, m ? "; " : "", label_of(ids, i), label_of(ids, j));
      samples[m]         = ids ? ids->v.s[i] : label_of(ids, i);
      samples[n_bad + m] = ids ? ids->v.s[j] : label_of(ids, j);
      m++;
    }
  if (n_bad > 3) text = mi_text("%s; and %d more", text, (int) n_bad - 3);
  
  mi_class_warning(
    "mieco_invalid_distances", samples, unique(samples, 2 * n_bad),
    "%d %s of %s %s %s, between %s. The metric may not be defined for these values (check `norm` and the table); "
    "clustering and ordination need finite ones.",
    (int) n_bad, n_bad == 1 ? "distance" : "distances", mi_metric_name(id), n_bad == 1 ? "is" : "are",
    negative ? "negative" : "not finite (NaN or infinite)", text );
}


//======================================================
// dist_result() (R/dist_clust.r), with dist_norm_of():
// the norm is recorded when it is an argument, or as the
// step `norm` of a metric that transforms the counts.
//======================================================
static mi_node *dist_result_of (const mi_frame_t *f, mi_node *d, const char *id, const char *norm) {
  
  static const char *const KIND[] = { "dist", NULL };
  static const char *const BASE[] = { "dist", NULL };
  
  mi_pool *pool = mi_result_pool();
  if (!norm && mi_frame_value(f, "norm") && f->norm != NORM_NONE) norm = mi_norm_id(f->norm);
  
  mi_node_set_attr(pool, d, "method", mi_node_string(pool, id));
  dist_values_check(d, id);
  mi_new_mieco(f, d, KIND, mi_metric_name(id), norm, BASE);
  mi_dist_clust(f, d);
  return d;
}

static mi_node *dist_result (const mi_frame_t *f, mi_node *d, const char *id) {
  return dist_result_of(f, d, id, NULL);
}


//======================================================
// The distances between philr()'s coordinates, with the
// weights 'enorm.x.gm.counts' and 'blw.sqrt'.
//======================================================
static mi_node *philr_kernel (mi_frame_t *f) {
  const mi_node *x = mi_philr(f, mi_node_string(NULL, "enorm.x.gm.counts"), mi_node_string(NULL, "blw.sqrt"));
  mi_check_arg(f, "pairs");
  mi_check_arg(f, "clust");
  if (x->n > INT_MAX) mi_error("%d samples have too many coordinates.", mi_n_samples(f)); // # nocov
  mi_table_t t;
  mi_table_read(x, &t);
  init_n_ptrs(10);
  mi_node *d = new_dist(mi_n_samples(f), mi_table_names(&f->counts, f->margin));
  beta_div(BDIV_EUCLIDEAN, mi_table_matrix(&t, f->margin), NORM_NONE, 0, f->pairs, f->n_pairs, f->cpus, 0, d->v.d);
  free_all();
  return d;
}


//======================================================
// The functions' arguments.
//======================================================
#define PAIRS_CLUST_CPUS MI_ARG_NULL("pairs"), MI_ARG_NULL("clust"), MI_ARG_CPUS, MI_ARGS_END

static const mi_arg_t ARGS_BETA[] = {
  MI_ARG("counts"), MI_ARG_INT("margin", 1), PAIRS_CLUST_CPUS };

static const mi_arg_t ARGS_NORM[] = {
  MI_ARG("counts"), MI_ARG_INT("margin", 1), MI_ARG_STR("norm", "none"), MI_ARG_STR("pseudocount", "auto"),
  PAIRS_CLUST_CPUS };

static const mi_arg_t ARGS_PART[] = {
  MI_ARG("counts"), MI_ARG_INT("margin", 1), MI_ARG_STR("norm", "none"), PAIRS_CLUST_CPUS };

static const mi_arg_t ARGS_AITCHISON[] = {
  MI_ARG("counts"), MI_ARG_INT("margin", 1), MI_ARG_STR("pseudocount", "auto"), PAIRS_CLUST_CPUS };

static const mi_arg_t ARGS_MINKOWSKI[] = {
  MI_ARG("counts"), MI_ARG_INT("margin", 1), MI_ARG_DBL("power", 1.5), MI_ARG_STR("norm", "none"),
  MI_ARG_STR("pseudocount", "auto"), PAIRS_CLUST_CPUS };

static const mi_arg_t ARGS_UNIFRAC[] = {
  MI_ARG("counts"), MI_ARG_NULL("tree"), MI_ARG_INT("margin", 1), PAIRS_CLUST_CPUS };

static const mi_arg_t ARGS_GENERALIZED[] = {
  MI_ARG("counts"), MI_ARG_NULL("tree"), MI_ARG_DBL("alpha", 0.5), MI_ARG_INT("margin", 1), PAIRS_CLUST_CPUS };

static const mi_arg_t ARGS_TAXA[] = {
  MI_ARG("counts"), MI_ARG_NULL("tree"), MI_ARG_NULL("taxa_dm"), MI_ARG_INT("margin", 1), PAIRS_CLUST_CPUS };

static const mi_arg_t ARGS_PHILR[] = {
  MI_ARG("counts"), MI_ARG_NULL("tree"), MI_ARG_INT("margin", 1), MI_ARG_STR("pseudocount", "auto"), PAIRS_CLUST_CPUS };


//======================================================
// The functions.
//======================================================
static mi_node *run_aitchison (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "aitchison", args);
  mi_frame_norm(&f, NORM_CLR);
  mi_validate_args(&f);
  return dist_result(&f, beta_kernel(&f, BDIV_EUCLIDEAN), "aitchison");
}

static mi_node *run_bhattacharyya (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "bhattacharyya", args);
  mi_frame_norm(&f, NORM_PERCENT);
  mi_validate_args(&f);
  mi_node *d = beta_kernel(&f, BDIV_BHATTACHARYYA);
  bhattacharyya_finite(d);
  return dist_result(&f, d, "bhattacharyya");
}

static mi_node *run_bray (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "bray", args);
  mi_validate_args(&f);
  metric_values_check(&f);
  return dist_result(&f, beta_kernel(&f, BDIV_BRAY), "bray");
}

static mi_node *run_canberra (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "canberra", args);
  mi_validate_args(&f);
  metric_values_check(&f);
  return dist_result(&f, beta_kernel(&f, BDIV_CANBERRA), "canberra");
}

static mi_node *run_chebyshev (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "chebyshev", args);
  mi_validate_args(&f);
  return dist_result(&f, beta_kernel(&f, BDIV_CHEBYSHEV), "chebyshev");
}

static mi_node *run_chord (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "chord", args);
  mi_frame_norm(&f, NORM_CHORD);
  mi_validate_args(&f);
  return dist_result(&f, beta_kernel(&f, BDIV_EUCLIDEAN), "chord");
}

static mi_node *run_clark (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "clark", args);
  mi_validate_args(&f);
  metric_values_check(&f);
  return dist_result(&f, beta_kernel(&f, BDIV_CLARK), "clark");
}

static mi_node *run_divergence (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "divergence", args);
  const mi_node *pc = mi_frame_value(&f, "pseudocount");
  if (!mi_is_auto(pc)) (void) mi_check_positive(pc, "pseudocount");
  mi_frame_norm(&f, NORM_PERCENT);
  mi_validate_args(&f);
  metric_values_check(&f);
  return dist_result(&f, beta_kernel(&f, BDIV_DIVERGENCE), "divergence");
}

static mi_node *run_euclidean (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "euclidean", args);
  mi_validate_args(&f);
  return dist_result(&f, beta_kernel(&f, BDIV_EUCLIDEAN), "euclidean");
}

static mi_node *run_gower (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "gower", args);
  mi_validate_args(&f);
  return dist_result(&f, beta_kernel(&f, BDIV_GOWER), "gower");
}

static mi_node *run_hellinger (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "hellinger", args);
  mi_frame_norm(&f, NORM_PERCENT);
  mi_validate_args(&f);
  return dist_result(&f, square_root(beta_kernel(&f, BDIV_SQUARED_CHORD)), "hellinger");
}

static mi_node *run_horn (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "horn", args);
  mi_validate_args(&f);
  metric_values_check(&f);
  return dist_result(&f, beta_kernel(&f, BDIV_HORN), "horn");
}

static mi_node *run_jensen (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "jensen", args);
  mi_frame_norm(&f, NORM_PERCENT);
  mi_validate_args(&f);
  return dist_result(&f, square_root(beta_kernel(&f, BDIV_JSD)), "jensen");
}

static mi_node *run_jsd (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "jsd", args);
  mi_frame_norm(&f, NORM_PERCENT);
  mi_validate_args(&f);
  return dist_result(&f, beta_kernel(&f, BDIV_JSD), "jsd");
}

static mi_node *run_lorentzian (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "lorentzian", args);
  mi_validate_args(&f);
  return dist_result(&f, beta_kernel(&f, BDIV_LORENTZIAN), "lorentzian");
}

static mi_node *run_manhattan (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "manhattan", args);
  mi_validate_args(&f);
  return dist_result(&f, beta_kernel(&f, BDIV_MANHATTAN), "manhattan");
}

static mi_node *run_matusita (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "matusita", args);
  mi_frame_norm(&f, NORM_PERCENT);
  mi_validate_args(&f);
  return dist_result(&f, square_root(beta_kernel(&f, BDIV_SQUARED_CHORD)), "matusita");
}

static mi_node *run_minkowski (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "minkowski", args);
  mi_validate_args(&f);
  return dist_result(&f, beta_kernel(&f, BDIV_MINKOWSKI), "minkowski");
}

static mi_node *run_morisita (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "morisita", args);
  mi_frame_norm(&f, NORM_NONE);
  mi_validate_args(&f);
  mi_assert_integer_counts(&f);
  return dist_result(&f, beta_kernel(&f, BDIV_MORISITA), "morisita");
}

static mi_node *run_motyka (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "motyka", args);
  mi_validate_args(&f);
  metric_values_check(&f);
  return dist_result(&f, beta_kernel(&f, BDIV_MOTYKA), "motyka");
}

static mi_node *run_psym_chisq (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "psym_chisq", args);
  mi_frame_norm(&f, NORM_PERCENT);
  mi_validate_args(&f);
  return dist_result(&f, times_two(beta_kernel(&f, BDIV_SQUARED_CHISQ)), "psym_chisq");
}

static mi_node *run_robust_aitchison (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "robust_aitchison", args);
  mi_frame_norm(&f, NORM_RCLR);
  mi_validate_args(&f);
  return dist_result(&f, beta_kernel(&f, BDIV_EUCLIDEAN), "robust_aitchison");
}

static mi_node *run_soergel (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "soergel", args);
  mi_validate_args(&f);
  metric_values_check(&f);
  return dist_result(&f, beta_kernel(&f, BDIV_SOERGEL), "soergel");
}

static mi_node *run_squared_chisq (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "squared_chisq", args);
  mi_frame_norm(&f, NORM_PERCENT);
  mi_validate_args(&f);
  return dist_result(&f, beta_kernel(&f, BDIV_SQUARED_CHISQ), "squared_chisq");
}

static mi_node *run_squared_chord (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "squared_chord", args);
  mi_frame_norm(&f, NORM_PERCENT);
  mi_validate_args(&f);
  return dist_result(&f, beta_kernel(&f, BDIV_SQUARED_CHORD), "squared_chord");
}

static mi_node *run_squared_euclidean (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "squared_euclidean", args);
  mi_validate_args(&f);
  return dist_result(&f, squared(beta_kernel(&f, BDIV_EUCLIDEAN)), "squared_euclidean");
}

static mi_node *run_topsoe (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "topsoe", args);
  mi_frame_norm(&f, NORM_PERCENT);
  mi_validate_args(&f);
  return dist_result(&f, times_two(beta_kernel(&f, BDIV_JSD)), "topsoe");
}

static mi_node *run_wave_hedges (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "wave_hedges", args);
  mi_validate_args(&f);
  metric_values_check(&f);
  return dist_result(&f, beta_kernel(&f, BDIV_WAVE_HEDGES), "wave_hedges");
}

static mi_node *run_hamming (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "hamming", args);
  mi_frame_norm(&f, NORM_NONE);
  mi_validate_args(&f);
  return dist_result(&f, beta_kernel(&f, BDIV_HAMMING), "hamming");
}

static mi_node *run_jaccard (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "jaccard", args);
  mi_frame_norm(&f, NORM_NONE);
  mi_validate_args(&f);
  return dist_result(&f, beta_kernel(&f, BDIV_JACCARD), "jaccard");
}

static mi_node *run_ochiai (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "ochiai", args);
  mi_frame_norm(&f, NORM_NONE);
  mi_validate_args(&f);
  return dist_result(&f, beta_kernel(&f, BDIV_OCHIAI), "ochiai");
}

static mi_node *run_sorensen (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "sorensen", args);
  mi_frame_norm(&f, NORM_NONE);
  mi_validate_args(&f);
  return dist_result(&f, beta_kernel(&f, BDIV_SORENSEN), "sorensen");
}


// vegan's (R/vegdist_metrics.r).

static mi_node *run_kulczynski (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "kulczynski", args);
  mi_validate_args(&f);
  metric_values_check(&f);
  vd_nonneg(&f);
  return dist_result(&f, beta_kernel(&f, BDIV_KULCZYNSKI), "kulczynski");
}

static mi_node *run_binomial_deviance (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "binomial_deviance", args);
  mi_validate_args(&f);
  metric_values_check(&f);
  vd_nonneg(&f);
  return dist_result(&f, beta_kernel(&f, BDIV_BINOMIAL), "binomial_deviance");
}

static mi_node *run_alt_gower (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "alt_gower", args);
  mi_validate_args(&f);
  vd_nonneg(&f);
  return dist_result(&f, beta_kernel(&f, BDIV_ALT_GOWER), "alt_gower");
}

static mi_node *run_cao (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "cao", args);
  mi_frame_norm(&f, NORM_NONE);
  mi_validate_args(&f);
  vd_nonneg(&f);
  return dist_result(&f, beta_kernel(&f, BDIV_CAO), "cao");
}

static mi_node *run_chao_jaccard (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "chao_jaccard", args);
  mi_frame_norm(&f, NORM_NONE);
  mi_validate_args(&f);
  vd_nonneg(&f);
  mi_assert_integer_counts(&f);
  return dist_result(&f, beta_kernel(&f, BDIV_CHAO_JACCARD), "chao_jaccard");
}

static mi_node *run_mahalanobis_distance (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "mahalanobis_distance", args);
  mi_validate_args(&f);
  mahalanobis_norm_check(&f);
  return dist_result(&f, beta_kernel(&f, BDIV_MAHALANOBIS), "mahalanobis_distance");
}

static mi_node *run_chisq_distance (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "chisq_distance", args);
  mi_frame_norm(&f, NORM_CHISQ);
  mi_validate_args(&f);
  vd_nonneg(&f);
  return dist_result(&f, beta_kernel(&f, BDIV_EUCLIDEAN), "chisq_distance");
}

static mi_node *run_mountford (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "mountford", args);
  mi_frame_norm(&f, NORM_NONE);
  mi_validate_args(&f);
  vd_nonneg(&f);
  return dist_result(&f, beta_kernel(&f, BDIV_MOUNTFORD), "mountford");
}

static mi_node *run_raup_crick (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "raup_crick", args);
  mi_frame_norm(&f, NORM_NONE);
  mi_validate_args(&f);
  vd_nonneg(&f);
  return dist_result(&f, beta_kernel(&f, BDIV_RAUP_CRICK), "raup_crick");
}


// The parts of a dissimilarity (R/beta_partition.r).

static mi_node *run_sorensen_turnover (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "sorensen_turnover", args);
  mi_frame_norm(&f, NORM_NONE);
  mi_validate_args(&f);
  part_nonneg(&f);
  return dist_result(&f, beta_kernel(&f, BDIV_SORENSEN_TURNOVER), "sorensen_turnover");
}

static mi_node *run_sorensen_nestedness (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "sorensen_nestedness", args);
  mi_frame_norm(&f, NORM_NONE);
  mi_validate_args(&f);
  part_nonneg(&f);
  return dist_result(&f, beta_kernel(&f, BDIV_SORENSEN_NESTEDNESS), "sorensen_nestedness");
}

static mi_node *run_jaccard_turnover (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "jaccard_turnover", args);
  mi_frame_norm(&f, NORM_NONE);
  mi_validate_args(&f);
  part_nonneg(&f);
  return dist_result(&f, beta_kernel(&f, BDIV_JACCARD_TURNOVER), "jaccard_turnover");
}

static mi_node *run_jaccard_nestedness (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "jaccard_nestedness", args);
  mi_frame_norm(&f, NORM_NONE);
  mi_validate_args(&f);
  part_nonneg(&f);
  return dist_result(&f, beta_kernel(&f, BDIV_JACCARD_NESTEDNESS), "jaccard_nestedness");
}

static mi_node *run_bray_balanced (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "bray_balanced", args);
  part_norm(&f, 0);
  mi_validate_args(&f);
  part_nonneg(&f);
  return dist_result(&f, beta_kernel(&f, BDIV_BRAY_BALANCED), "bray_balanced");
}

static mi_node *run_bray_gradient (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "bray_gradient", args);
  part_norm(&f, 0);
  mi_validate_args(&f);
  part_nonneg(&f);
  return dist_result(&f, beta_kernel(&f, BDIV_BRAY_GRADIENT), "bray_gradient");
}

static mi_node *run_soergel_balanced (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "soergel_balanced", args);
  part_norm(&f, 0);
  mi_validate_args(&f);
  part_nonneg(&f);
  return dist_result(&f, beta_kernel(&f, BDIV_SOERGEL_BALANCED), "soergel_balanced");
}

static mi_node *run_soergel_gradient (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "soergel_gradient", args);
  part_norm(&f, 0);
  mi_validate_args(&f);
  part_nonneg(&f);
  return dist_result(&f, beta_kernel(&f, BDIV_SOERGEL_GRADIENT), "soergel_gradient");
}

// beta_partition() and beta_partition_multi(): PARTITIONS and part_index().
typedef struct { const char *index; int code; const char *part[4], *metric[3]; } family_t;
static const family_t PARTITIONS[] = {
  { "sorensen", PART_SORENSEN, { "turnover", "nestedness", "total", NULL }, { "sorensen_turnover", "sorensen_nestedness", "sorensen" } },
  { "jaccard",  PART_JACCARD,  { "turnover", "nestedness", "total", NULL }, { "jaccard_turnover", "jaccard_nestedness", "jaccard" } },
  { "bray",     PART_BRAY,     { "balanced", "gradient", "total", NULL },   { "bray_balanced", "bray_gradient", "bray" } },
  { "ruzicka",  PART_RUZICKA,  { "balanced", "gradient", "total", NULL },   { "soergel_balanced", "soergel_gradient", "soergel" } } };

// What both do before the arguments of their own: the index, and the table.
static const family_t *part_input (mi_frame_t *f) {
  const mi_node  *x   = mi_frame_value(f, "index");
  const family_t *fam = NULL;
  for (int k = 0; k < 4 && x->type == MI_T_STRING && x->n == 1 && x->v.s[0]; k++)
    if (mi_same_text(x->v.s[0], PARTITIONS[k].index) || (k == 3 && mi_same_text(x->v.s[0], "soergel"))) fam = &PARTITIONS[k];
  if (!fam) mi_input_error("index", NULL, "`index` must be one of \"sorensen\", \"jaccard\", \"bray\" or \"ruzicka\".");
  part_norm(f, fam->code == PART_SORENSEN || fam->code == PART_JACCARD);
  mi_check_arg(f, "counts");
  part_nonneg(f);
  mi_check_arg(f, "margin");
  mi_check_arg(f, "norm");
  return fam;
}

static mi_node *run_beta_partition (const mi_node *args) {

  static const char *const KIND[] = { "beta_partition", NULL }, *const DIST[] = { "dist", NULL }, *const NONE[] = { NULL };
  mi_frame_t f;
  mi_node   *d[3];
  mi_frame_begin(&f, "beta_partition", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  const family_t *fam = part_input(&f);
  mi_check_arg(&f, "pairs");
  mi_check_arg(&f, "clust");
  mi_check_arg(&f, "cpus");

  init_n_ptrs(16);
  ecomatrix_t *em   = mi_table_matrix(&f.counts, f.margin);
  const char  *norm = f.norm == NORM_NONE ? NULL : mi_norm_id(f.norm);
  for (int k = 0; k < 3; k++) d[k] = new_dist(em->n_samples, mi_table_names(&f.counts, f.margin));
  beta_partition(fam->code, em, f.norm, f.pairs, f.n_pairs, f.cpus, d[0]->v.d, d[1]->v.d, d[2]->v.d);
  free_all();
  for (int k = 0; k < 3; k++) {
    mi_node_set_attr(mi_result_pool(), d[k], "method", mi_string(fam->metric[k]));
    mi_new_mieco(&f, d[k], DIST, mi_metric_name(fam->metric[k]), norm, DIST);
  }

  // Clustered by the total, and the other two in the same order.
  mi_dist_clust(&f, d[2]);
  for (int k = 0; k < 2; k++) mi_dist_clust_as(&f, d[k], d[2]);

  mi_node *x = mi_list(3, fam->part[0], d[0], fam->part[1], d[1], fam->part[2], d[2]);
  mi_set(x, "index", mi_string(fam->index));
  mi_stamp_t stamp = { KIND, NONE, NULL, NULL, NULL, norm };
  mi_stamp(&f, x, &stamp);
  return x;
}

static mi_node *run_beta_partition_multi (const mi_node *args) {

  static const char *const KIND[] = { "beta_partition_multi", NULL }, *const NONE[] = { NULL };
  mi_frame_t f;
  double     sites = 0, draws = 0, all[3];
  mi_frame_begin(&f, "beta_partition_multi", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  const family_t *fam = part_input(&f);
  mi_check_arg(&f, "seed");
  mi_check_arg(&f, "cpus");
  int            n  = mi_n_samples(&f), some = mi_frame_value(&f, "n_sites")->type != MI_T_NULL;
  const mi_node *nd = mi_frame_value(&f, "n_draws");
  if (n < 2) mi_input_error("counts", NULL, "`counts` must have at least two samples.");
  if (some) {
    if (!mi_one_number(mi_frame_value(&f, "n_sites"), &sites) || !(sites >= 2 && sites <= n) || floor(sites) != sites)
      mi_input_error("n_sites", NULL, "`n_sites` must be NULL or a whole number from 2 to %d (the number of samples).", n);
    if (!mi_one_number(nd, &draws) || !(draws >= 1 && draws <= INT_MAX) || floor(draws) != draws)
      mi_input_error("n_draws", NULL, "`n_draws` must be a whole number of at least 1.");
  }

  mi_node *value = mi_node_new(mi_result_pool(), MI_T_DOUBLE, 3), *names = mi_words(fam->part);
  init_n_ptrs(16);
  beta_multi(fam->code, mi_table_matrix(&f.counts, f.margin), f.norm, 0, 1, f.seed, f.cpus, value->v.d);
  free_all();
  mi_set(value, "names", names);
  mi_node *x = mi_list(some ? 4 : 1, "value", value, "draws", NULL, "mean", NULL, "sd", NULL);
  if (some) {
    int      m = (int) draws;
    mi_node *b = mi_matrix(NULL, m, 3, NULL, names), *mean = mi_node_new(mi_result_pool(), MI_T_DOUBLE, 3), *sd = mi_node_new(mi_result_pool(), MI_T_DOUBLE, 3);
    init_n_ptrs(16);
    beta_multi(fam->code, mi_table_matrix(&f.counts, f.margin), f.norm, (int) sites, m, f.seed, f.cpus, b->v.d);
    free_all();
    mi_col_sums(b->v.d, (size_t) m, 3, 1, 0, all);
    for (int k = 0; k < 3; k++) {
      mean->v.d[k] = all[k];
      sd->v.d[k]   = mi_sd(b->v.d + (size_t) k * (size_t) m, (size_t) m, 0);
    }
    mi_set(mean, "names", names);
    mi_set(sd,   "names", names);
    mi_node *parts[] = { b, mean, sd };
    for (int k = 0; k < 3; k++) x->v.list[k + 1] = parts[k];
  }
  mi_set(x, "index",     mi_string(fam->index));
  mi_set(x, "n_samples", mi_int(n));
  mi_set(x, "n_sites",   some ? mi_int((int) sites) : NULL);
  mi_set(x, "n_draws",   some ? mi_int((int) draws) : NULL);
  mi_stamp_t stamp = { KIND, NONE, NULL, NULL, NULL, f.norm == NORM_NONE ? NULL : mi_norm_id(f.norm) };
  mi_stamp(&f, x, &stamp);
  return x;
}

static const mi_arg_t ARGS_PARTITION[] = {
  MI_ARG("counts"), MI_ARG_STR("index", "sorensen"), MI_ARG_INT("margin", 1), MI_ARG_STR("norm", "none"), MI_ARG_NULL("pairs"), MI_ARG_NULL("clust"),
  MI_ARG_NULL("data"), MI_ARG_NULL("split"), MI_ARG_CPUS, MI_ARGS_END };
static const mi_arg_t ARGS_PARTITION_MULTI[] = {
  MI_ARG("counts"), MI_ARG_STR("index", "sorensen"), MI_ARG_INT("margin", 1), MI_ARG_STR("norm", "none"), MI_ARG_NULL("n_sites"), MI_ARG_INT("n_draws", 100),
  MI_ARG_INT("seed", 0), MI_ARG_NULL("data"), MI_ARG_NULL("split"), MI_ARG_CPUS, MI_ARGS_END };


// The UniFrac family.

static mi_node *run_unweighted_unifrac (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "unweighted_unifrac", args);
  mi_validate_args(&f);
  mi_warn_unrooted(&f);
  return dist_result(&f, unifrac_kernel(&f, U_UNIFRAC), "unweighted_unifrac");
}

static mi_node *run_weighted_unifrac (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "weighted_unifrac", args);
  mi_validate_args(&f);
  return dist_result(&f, unifrac_kernel(&f, W_UNIFRAC), "weighted_unifrac");
}

static mi_node *run_normalized_unifrac (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "normalized_unifrac", args);
  mi_validate_args(&f);
  mi_warn_unrooted(&f);
  return dist_result(&f, unifrac_kernel(&f, N_UNIFRAC), "normalized_unifrac");
}

static mi_node *run_generalized_unifrac (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "generalized_unifrac", args);
  mi_validate_args(&f);
  mi_warn_unrooted(&f);
  return dist_result(&f, unifrac_kernel(&f, G_UNIFRAC), "generalized_unifrac");
}

static mi_node *run_variance_adjusted_unifrac (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "variance_adjusted_unifrac", args);
  mi_validate_args(&f);
  mi_warn_unrooted(&f);
  return dist_result(&f, unifrac_kernel(&f, V_UNIFRAC), "variance_adjusted_unifrac");
}


// The distances among features between two samples (R/assembly_processes.r).

static mi_node *run_beta_mpd (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "beta_mpd", args);
  return dist_result(&f, bphylo_kernel(&f, 0, 0), "beta_mpd");
}

static mi_node *run_weighted_beta_mpd (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "weighted_beta_mpd", args);
  return dist_result(&f, bphylo_kernel(&f, 0, 1), "weighted_beta_mpd");
}

static mi_node *run_beta_mntd (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "beta_mntd", args);
  return dist_result(&f, bphylo_kernel(&f, 1, 0), "beta_mntd");
}

static mi_node *run_weighted_beta_mntd (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "weighted_beta_mntd", args);
  return dist_result(&f, bphylo_kernel(&f, 1, 1), "weighted_beta_mntd");
}


static mi_node *run_philr_distance (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "philr_distance", args);
  return dist_result_of(&f, philr_kernel(&f), "philr_distance", "philr");
}


const mi_fn_t FNS_BETA[] = {
  { "aitchison",                 run_aitchison,                 ARGS_AITCHISON },
  { "bhattacharyya",             run_bhattacharyya,             ARGS_BETA },
  { "bray",                      run_bray,                      ARGS_NORM },
  { "canberra",                  run_canberra,                  ARGS_NORM },
  { "chebyshev",                 run_chebyshev,                 ARGS_NORM },
  { "chord",                     run_chord,                     ARGS_BETA },
  { "clark",                     run_clark,                     ARGS_NORM },
  { "divergence",                run_divergence,                ARGS_NORM },
  { "euclidean",                 run_euclidean,                 ARGS_NORM },
  { "gower",                     run_gower,                     ARGS_NORM },
  { "hellinger",                 run_hellinger,                 ARGS_BETA },
  { "horn",                      run_horn,                      ARGS_NORM },
  { "jensen",                    run_jensen,                    ARGS_BETA },
  { "jsd",                       run_jsd,                       ARGS_BETA },
  { "lorentzian",                run_lorentzian,                ARGS_NORM },
  { "manhattan",                 run_manhattan,                 ARGS_NORM },
  { "matusita",                  run_matusita,                  ARGS_BETA },
  { "minkowski",                 run_minkowski,                 ARGS_MINKOWSKI },
  { "morisita",                  run_morisita,                  ARGS_BETA },
  { "motyka",                    run_motyka,                    ARGS_NORM },
  { "psym_chisq",                run_psym_chisq,                ARGS_BETA },
  { "robust_aitchison",          run_robust_aitchison,          ARGS_BETA },
  { "soergel",                   run_soergel,                   ARGS_NORM },
  { "squared_chisq",             run_squared_chisq,             ARGS_BETA },
  { "squared_chord",             run_squared_chord,             ARGS_BETA },
  { "squared_euclidean",         run_squared_euclidean,         ARGS_NORM },
  { "topsoe",                    run_topsoe,                    ARGS_BETA },
  { "wave_hedges",               run_wave_hedges,               ARGS_NORM },
  { "hamming",                   run_hamming,                   ARGS_BETA },
  { "jaccard",                   run_jaccard,                   ARGS_BETA },
  { "ochiai",                    run_ochiai,                    ARGS_BETA },
  { "sorensen",                  run_sorensen,                  ARGS_BETA },
  { "kulczynski",                run_kulczynski,                ARGS_NORM },
  { "binomial_deviance",         run_binomial_deviance,         ARGS_NORM },
  { "alt_gower",                 run_alt_gower,                 ARGS_NORM },
  { "cao",                       run_cao,                       ARGS_BETA },
  { "chao_jaccard",              run_chao_jaccard,              ARGS_BETA },
  { "mahalanobis_distance",      run_mahalanobis_distance,      ARGS_NORM },
  { "chisq_distance",            run_chisq_distance,            ARGS_BETA },
  { "mountford",                 run_mountford,                 ARGS_BETA },
  { "raup_crick",                run_raup_crick,                ARGS_BETA },
  { "sorensen_turnover",         run_sorensen_turnover,         ARGS_BETA },
  { "sorensen_nestedness",       run_sorensen_nestedness,       ARGS_BETA },
  { "jaccard_turnover",          run_jaccard_turnover,          ARGS_BETA },
  { "jaccard_nestedness",        run_jaccard_nestedness,        ARGS_BETA },
  { "bray_balanced",             run_bray_balanced,             ARGS_PART },
  { "bray_gradient",             run_bray_gradient,             ARGS_PART },
  { "soergel_balanced",          run_soergel_balanced,          ARGS_PART },
  { "soergel_gradient",          run_soergel_gradient,          ARGS_PART },
  { "unweighted_unifrac",        run_unweighted_unifrac,        ARGS_UNIFRAC },
  { "weighted_unifrac",          run_weighted_unifrac,          ARGS_UNIFRAC },
  { "normalized_unifrac",        run_normalized_unifrac,        ARGS_UNIFRAC },
  { "generalized_unifrac",       run_generalized_unifrac,       ARGS_GENERALIZED },
  { "variance_adjusted_unifrac", run_variance_adjusted_unifrac, ARGS_UNIFRAC },
  { "beta_mpd",                  run_beta_mpd,                  ARGS_TAXA },
  { "weighted_beta_mpd",         run_weighted_beta_mpd,         ARGS_TAXA },
  { "beta_mntd",                 run_beta_mntd,                 ARGS_TAXA },
  { "weighted_beta_mntd",        run_weighted_beta_mntd,        ARGS_TAXA },
  { "philr_distance",            run_philr_distance,            ARGS_PHILR },
  { "beta_partition",            run_beta_partition,            ARGS_PARTITION },
  { "beta_partition_multi",      run_beta_partition_multi,      ARGS_PARTITION_MULTI },
  { NULL, NULL, NULL }
};
