// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The beta diversity metrics by name, for mi_call(): each handler is its
// function of R/beta_div.r, R/vegdist_metrics.r, R/beta_partition.r,
// R/assembly_processes.r (beta_mpd() and the like) or R/philr.r, line for line.

#include "call.h"
#include "frame.h"
#include "beta_div.h"
#include "unifrac.h"
#include "assembly.h"
#include "philr.h"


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
// `clust` (R/dist_clust.r): the order of the samples by
// stats::hclust(), or along pcoa()'s first axis, which
// the core has neither of by name. So a call that asks
// for one ends here, once every argument is checked and
// before anything is computed.
//======================================================
static void assert_no_clustering (const mi_frame_t *f) {
  if (!f->clust || strcmp(f->clust, "none") == 0) return;
  mi_not_native(
    "clust", "`clust = \"%s\"` makes R's %s() put the samples in the order that %s gives them, which mieco's "
    "core can't do yet. Use `clust = \"none\"` or leave `clust` out, or use the R package.",
    f->clust, f->fn, strcmp(f->clust, "pcoa") == 0 ? "the first axis of pcoa()" : "stats::hclust()" );
}


//======================================================
// .Call(C_beta_div, ...) and .Call(C_unifrac, ...), as
// src/beta_div.c and src/unifrac.c do them.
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
  
  assert_no_clustering(f);
  init_n_ptrs(10);
  
  ecomatrix_t *em = mi_table_matrix(&f->counts, f->margin);
  mi_node     *d  = new_dist(em->n_samples, mi_table_names(&f->counts, f->margin));
  
  beta_div(algorithm, em, f->norm, f->pseudocount, f->pairs, f->n_pairs, f->cpus, f->power, d->v.d);
  
  free_all();
  return d;
}

static mi_node *unifrac_kernel (const mi_frame_t *f, int algorithm) {
  
  assert_no_clustering(f);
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
// (1). (assembly_dist() sets the class after the other attributes.)
static int cmp_double (const void *a, const void *b) {
  double x = *(const double *) a, y = *(const double *) b;
  return (x > y) - (x < y);
}

static mi_node *bphylo_kernel (mi_frame_t *f, int stat, int weighted) {

  mi_check_arg(f, "clust");
  mi_tree_or_dm(f);
  mi_check_arg(f, "counts");
  mi_check_arg(f, "margin");
  mi_check_arg(f, "cpus");
  mi_check_arg(f, "pairs");
  mi_assert_numeric_counts(f);
  mi_taxa_t taxa;
  mi_taxa_read(f, &taxa);
  assert_no_clustering(f);

  asm_csr_t x;
  init_n_ptrs(20);
  assembly_table(mi_table_matrix(&f->counts, f->margin), &x);

  // The pairs in order, each once.
  double *at = f->pairs ? (double *) mi_alloc((size_t) f->n_pairs + 1, sizeof(double)) : NULL;
  int     P  = 0;
  for (int k = 0; k < f->n_pairs; k++) at[k] = f->pairs[k];
  if (at) qsort(at, (size_t) f->n_pairs, sizeof(double), cmp_double);
  for (int k = 0; k < f->n_pairs; k++) if (k == 0 || at[k] != at[P - 1]) at[P++] = at[k];
  asm_pairs_t pr;
  assembly_pairs(at, P, x.n, &pr);

  mi_node *d    = bare_dist(x.n);
  mi_pool *pool = mi_result_pool();
  const mi_node *ids = mi_table_names(&f->counts, f->margin);
  mi_node_set_attr(pool, d, "Size",  mi_node_integer(pool, x.n));
  if (ids) mi_node_set_attr(pool, d, "Labels", mi_result_node(ids));
  mi_node_set_attr(pool, d, "Diag",  mi_node_logical(pool, 0));
  mi_node_set_attr(pool, d, "Upper", mi_node_logical(pool, 0));
  set_dist_class(d);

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
static void part_norm (const mi_frame_t *f) {
  const mi_node *x = mi_frame_value(f, "norm");
  if (x->type != MI_T_STRING || x->n != 1 || !x->v.s[0])
    mi_input_error("norm", NULL, "`norm` must be a single string.");
  int norm = mi_norm_starting(x);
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
  if (f->clust) {
    // (A 'none' with a name R gives to hclust(), whose message this is.)
    const mi_node *given = mi_frame_value(f, "clust");
    if (given->type == MI_T_STRING && given->n_attr) mi_error("invalid clustering method none");
    mi_set_mieco(d, "clust", mi_node_string(pool, f->clust));
  }
  return d;
}

static mi_node *dist_result (const mi_frame_t *f, mi_node *d, const char *id) {
  return dist_result_of(f, d, id, NULL);
}


//======================================================
// philr_run() (R/philr.r) with the weights of the
// distance, 'enorm.x.gm.counts' and 'blw.sqrt', and the
// distances between the coordinates.
//======================================================
static mi_node *philr_kernel (mi_frame_t *f) {

  static const char *const WHAT = "the PhILR transform";

  // log_ratio_input() (R/log_ratio_transforms.r)
  mi_check_arg(f, "counts");
  mi_step_gate(f, "philr", WHAT);
  mi_check_arg(f, "margin");
  mi_check_arg(f, "cpus");
  mi_assert_numeric_counts(f);
  const mi_node *x = f->counts.values;
  for (size_t k = 0; k < x->n; k++)
    if (x->type == MI_T_DOUBLE ? !mi_isfinite(x->v.d[k]) : x->v.i[k] == MI_NA_INT)
      mi_input_error("counts", NULL, "`counts` must not contain NA, NaN, or infinite values.");
  int by_row = f->margin == 1;
  int n = by_row ? f->counts.n_rows : f->counts.n_cols;
  int D = by_row ? f->counts.n_cols : f->counts.n_rows;
  if (D < 2) mi_input_error("counts", NULL, "`counts` must have at least 2 features for %s.", WHAT);

  const mi_node *features = mi_table_names(&f->counts, 3 - f->margin), *tree = f->tree_node;
  mi_cut_tree_t  tr;
  mi_cut_tree(tree ? tree : mi_node_null(NULL), features ? features->v.s : NULL, D, &tr);
  const philr_tree_t *t = &tr.t;

  double pc = mi_log_pseudocount(f, mi_frame_value(f, "pseudocount"), WHAT, 1);
  if ((double) n * (D - 1) > 1e8)   // # nocov start: a table of gigabytes
    mi_warning("The result is a dense %d x %s matrix (%.1f GB).", n, mi_as_character(D - 1), (double) n * (D - 1) * 8 / 1e9);
                                    // # nocov end
  if (tr.whole.length) { f->tree = tr.whole; mi_warn_unrooted(f); }
  if (t->n_poly > 0)
    mi_warning(
      "`tree` has %d %s with more than two children; resolved with zero-length branches, as ape::multi2di(random = FALSE) "
      "does. Resolve the tree first to choose how.", t->n_poly, t->n_poly == 1 ? "node" : "nodes" );

  // philr_part_weights()
  init_n_ptrs(10);
  ecomatrix_t *em = mi_table_matrix(&f->counts, f->margin);
  double      *st = (double *) mi_alloc((size_t) D, 4 * sizeof(double));
  double      *p  = (double *) mi_alloc((size_t) D, sizeof(double));
  philr_stats(em, pc, st);
  free_all();
  int         n_bad = 0;
  const char *bad   = "";
  for (int j = 0; j < D; j++) {
    p[j] = sqrt(st[j + (size_t) D]) / st[j] * exp(st[j + 2 * (size_t) D]);
    if (mi_isfinite(p[j]) && p[j] > 0) continue;
    if (n_bad++ < 5) bad = mi_text("%s%s\"%s\"", bad, n_bad > 1 ? ", " : "", label_of(features, j));
  }
  if (n_bad) {
    if (n_bad > 5) bad = mi_text("%s, and %d more", bad, n_bad - 5);
    mi_input_error(
      "part_weights", NULL, "`part_weights = \"enorm.x.gm.counts\"` gives weights that are not positive numbers (%s). "
      "Remove them, or choose other weights.", bad );
  }

  // philr_ilr_weights()
  int     ni = t->ni;
  double *w  = (double *) mi_alloc((size_t) ni, sizeof(double));
  for (int j = 0; j < ni; j++) {
    if (mi_isnan(t->blw[j]))
      mi_input_error(
        "ilr_weights", NULL, "`ilr_weights = \"blw.sqrt\"` needs `tree` to have branch lengths, with none missing and at "
        "least one positive." );
    w[j] = sqrt(t->blw[j]);
  }

  mi_check_arg(f, "pairs");
  mi_check_arg(f, "clust");
  assert_no_clustering(f);

  // The coordinates, in the table's orientation, take its place.
  if ((double) n * ni > INT_MAX) mi_error("%d samples have too many coordinates.", n); // # nocov
  double *coords = (double *) mi_alloc((size_t) n * (size_t) ni, sizeof(double));
  init_n_ptrs(10);
  em = mi_table_matrix(&f->counts, f->margin);
  philr_coords(em, f->margin, t->c1, t->c2, tr.col, p, w, pc, f->cpus, coords);
  free_all();

  init_n_ptrs(10);
  em_values_t v = { coords, NULL };
  em = ecomatrix_from_dense(v, n * ni, by_row ? n : ni, by_row ? ni : n, f->margin);
  mi_node *d = new_dist(n, mi_table_names(&f->counts, f->margin));
  beta_div(BDIV_EUCLIDEAN, em, NORM_NONE, 0, f->pairs, f->n_pairs, f->cpus, 0, d->v.d);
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
  part_norm(&f);
  mi_validate_args(&f);
  part_nonneg(&f);
  return dist_result(&f, beta_kernel(&f, BDIV_BRAY_BALANCED), "bray_balanced");
}

static mi_node *run_bray_gradient (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "bray_gradient", args);
  part_norm(&f);
  mi_validate_args(&f);
  part_nonneg(&f);
  return dist_result(&f, beta_kernel(&f, BDIV_BRAY_GRADIENT), "bray_gradient");
}

static mi_node *run_soergel_balanced (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "soergel_balanced", args);
  part_norm(&f);
  mi_validate_args(&f);
  part_nonneg(&f);
  return dist_result(&f, beta_kernel(&f, BDIV_SOERGEL_BALANCED), "soergel_balanced");
}

static mi_node *run_soergel_gradient (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "soergel_gradient", args);
  part_norm(&f);
  mi_validate_args(&f);
  part_nonneg(&f);
  return dist_result(&f, beta_kernel(&f, BDIV_SOERGEL_GRADIENT), "soergel_gradient");
}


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
  { NULL, NULL, NULL }
};
