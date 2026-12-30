// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Associations among a table's features, by name (plans/core_call.md, "Family
// B7, as built"): vlr(), rho_p(), phi_s(), sparcc(), spiec_easi_mb(),
// spiec_easi_glasso(), secom_pearson(), secom_spearman(), secom_dcor(),
// feature_assoc() and assoc_pairs(). Ported from mieco's own R code (MIT, the
// owner's): R/proportionality.r, R/sparcc.r, R/spiec_easi.r, R/feature_assoc.r,
// R/assoc_pairs.r and feature_set() of R/log_ratio.r; and R/secom.r, which
// follows secom_linear() and secom_dist() of ANCOMBC 2.4.0 (Artistic License
// 2.0; its notice is in secom.c). The numbers are the kernels'.

#include "assoc.h"
#include "call.h"
#include "call_tables.h"
#include "proportionality.h"
#include "secom.h"
#include "select.h"
#include "sparcc.h"
#include "spiec_easi.h"
#include "da_tests.h"
#include "stats.h"


//======================================================
// Arguments.
//======================================================
int mi_count_arg (const mi_frame_t *f, const char *name, double least, const char *what) {
  double v;
  if (!mi_one_number(mi_frame_value(f, name), &v) || !mi_isfinite(v) || v < least || floor(v) != v || v > INT_MAX)
    mi_input_error(name, NULL, "`%s` must be %s.", name, what);
  return (int) v;
}

int mi_whole (const mi_frame_t *f, const char *name, int least) {
  return mi_count_arg(f, name, least, least > 0 ? "a single positive integer" : "a single non-negative integer");
}

double mi_limits (const mi_frame_t *f, const char *name, double lo, double hi, int flags) {
  double v;
  const mi_node *x = mi_frame_value(f, name);
  if ((flags & MI_NULL_OK) && IS_NULL(x)) return NAN;
  if (mi_one_number(x, &v) && (!(flags & MI_WHOLE) || (mi_isfinite(v) && floor(v) == v)) && (flags & MI_LO_X ? v > lo : v >= lo) && (flags & MI_HI_X ? v < hi : v <= hi)) return v;
  int         low = mi_isfinite(lo), high = mi_isfinite(hi);
  const char *range = low && high && !(flags & (MI_LO_X | MI_HI_X)) ? mi_text(" from %s to %s", mi_as_character(lo), mi_as_character(hi))
    : mi_text("%s%s%s", low ? mi_text(" %s %s", flags & MI_LO_X ? "greater than" : "at least", mi_as_character(lo)) : "", low && high ? " and" : "",
              high ? mi_text(" %s %s", flags & MI_HI_X ? "less than" : "at most", mi_as_character(hi)) : "");
  mi_input_error(name, NULL, "`%s` must be %sa single %s%s.", name, flags & MI_NULL_OK ? "NULL or " : "", flags & MI_WHOLE ? "whole number" : "number", range);
}

int mi_one_of (const mi_node *x, const char *words, int fold) {
  const char *w;
  if (IS_NULL(x) || x->type != MI_T_STRING || x->n != 1 || !x->v.s[0]) return -1;
  char *s = (char *) mi_text("%s", x->v.s[0]);
  for (char *c = s; fold && *c; c++) if (*c >= 'A' && *c <= 'Z') *c = (char) (*c - 'A' + 'a');
  for (int k = 0; (w = mi_word(words, k)) != NULL; k++) if (strcmp(w, s) == 0) return k;
  return -1;
}

void mi_stop (const char *fmt, ...) {
  char           *text = (char *) mi_alloc(4096, 1);
  mi_condition_t  c    = { text, "mieco_error", NULL, NULL, NULL, 0, 0 };
  va_list         ap;
  va_start(ap, fmt);
  mi_vsnprintf(text, 4096, fmt, ap);
  va_end(ap);
  mi_raise(&c);
}


int mi_word_start (const mi_frame_t *f, const char *name, const char *words, char quote) {
  const mi_node *x = mi_frame_value(f, name);
  const char    *w, *all = "";
  int            hit = -1, hits = 0, same = x->type == MI_T_STRING && !x->n_attr, k;
  for (k = 0; (w = mi_word(words, k)) != NULL; k++) {
    all = mi_text("%s%s%c%s%c", all, k ? ", " : "", quote, w, quote);
    same = same && (size_t) k < x->n && x->v.s[k] && strcmp(x->v.s[k], w) == 0;
    if (x->type == MI_T_STRING && x->n == 1 && x->v.s[0] && *x->v.s[0] && mi_starts(x->v.s[0], w)) { hit = k; hits++; }
  }
  if (same && x->n == (size_t) k) return 0;
  if (hits == 1) return hit;
  mi_input_error(name, NULL, "`%s` must be one of %s.", name, all);
}

double *mi_sort_unique (const double *x, int n, int *n_unique, int *at) {
  double  *u = dt_doubles((size_t) n);
  int     *o = mi_int_alloc((size_t) n), k = 0;
  mi_key_t key = { x, NULL, 0 };
  mi_order(&key, 1, n, o, mi_int_alloc((size_t) n));
  for (int i = 0; i < n; i++) { if (!k || x[o[i]] != u[k - 1]) u[k++] = x[o[i]]; at[o[i]] = k - 1; }
  *n_unique = k;
  return u;
}

int mi_is_table (const mi_node *x) {
  const mi_node *dim = mi_node_attr(x, "dim");
  return mi_node_inherits(x, "data.frame") || (dim && dim->n == 2);
}

void mi_samples_data (const mi_frame_t *f, mi_samples_of_t *s) {
  const mi_node   *data = mi_frame_value(f, "data");
  mi_formula_err_t err  = { 0 };
  int             *rows;
  memset(&s->data, 0, sizeof(s->data));
  s->rows = NULL;
  if (IS_NULL(data)) return;
  if (!mi_is_table(data)) mi_input_error("data", NULL, "`data` must be a data.frame.");
  if (mi_data_read(data, &s->data, &err) || mi_match_rows(s->labels, s->n, s->data.rows, s->data.n, s->ref, "`data`", "row", &rows, &err)) mi_formula_raise(&err);
  s->rows = rows;
}

void mi_outcome_raise (const mi_outcome_t *o) {
  if (!o->error.cls && o->status == MI_INPUT_ERROR && !o->error.samples) mi_input_error(o->error.arg, NULL, "%s", o->error.text);
  if (!o->error.cls && o->status != MI_INPUT_ERROR) mi_error("%s", o->error.text);
  mi_raise(&o->error);
}

void mi_outcome_say (const mi_outcome_t *o) {
  for (mi_said_t *w = o->said; w; w = w->next) if (w->is_message) mi_message(&w->message); else mi_warn(&w->warning);
}


//======================================================
// The methods (FEATURE_ASSOCS), and their results.
//======================================================
int mi_assoc_info (const char *id) {
  static const struct { const char *id; int is; } ASSOCS[] = {
    { "vlr", 0 }, { "rho_p", MI_SIMILARITY }, { "phi_s", 0 }, { "sparcc", MI_SIMILARITY | MI_FISHER_Z },
    { "spiec_easi_mb", MI_SIMILARITY | MI_SPARSE }, { "spiec_easi_glasso", MI_SIMILARITY | MI_SPARSE },
    { "secom_pearson", MI_SIMILARITY | MI_FISHER_Z | MI_STRICT }, { "secom_spearman", MI_SIMILARITY | MI_STRICT }, { "secom_dcor", MI_SIMILARITY },
    { "assoc_spearman", MI_SIMILARITY | MI_FISHER_Z }, { "assoc_pearson", MI_SIMILARITY | MI_FISHER_Z } };
  for (size_t k = 0; id && k < sizeof(ASSOCS) / sizeof(ASSOCS[0]); k++) if (strcmp(ASSOCS[k].id, id) == 0) return ASSOCS[k].is | MI_ASSOC;
  return 0;
}

const char *mi_assoc_name (const char *id) {
  for (int k = 0; MI_METHODS[k].id; k++) if (strcmp(MI_METHODS[k].div, "FEATURE_ASSOCS") == 0 && strcmp(MI_METHODS[k].id, id) == 0) return MI_METHODS[k].name;
  return id; // # nocov
}

mi_node *mi_assoc_new (const char *id, const double *r, int D, const mi_node *features, int n_samples) {
  static const char *const CLS[] = { "mieco", "dist", NULL };
  mi_node *x = dt_nums(r, (size_t) D * (size_t) (D - 1) / 2);
  mi_set(x, "Size",   mi_int(D));
  mi_set(x, "Labels", features ? mi_result_node(features) : NULL);
  mi_set(x, "Diag",   mi_flag(0));
  mi_set(x, "Upper",  mi_flag(0));
  mi_set(x, "class",  mi_words(CLS));
  mi_set(x, "method", mi_string(id));
  if (n_samples) mi_set(x, "n_samples", mi_int(n_samples));
  return x;
}

void mi_assoc_end (const mi_frame_t *f, mi_node *r, const char *id, const char *from, const char *norm, const char *const *plots) {
  static const char *const KIND[] = { "dist", NULL };
  const mi_stamp_t s = { KIND, KIND, mi_title_of(mi_assoc_name(id), from), NULL, plots, norm };
  mi_stamp(f, r, &s);
  mi_dist_clust(f, r);
}

// `norm` or another setting's values, which are stored ones.
static int stored_whole (const mi_node *x) {
  if (x->type == MI_T_DOUBLE) for (size_t k = 0; k < x->n; k++) if (floor(x->v.d[k]) != x->v.d[k]) return 0;
  return 1;
}

#define ARG_CLUST MI_ARG_NULL("clust"), MI_ARG_INT("seed", 0), MI_ARG_CPUS, MI_ARGS_END


//======================================================
// feature_set() (R/log_ratio.r)
//======================================================
int mi_feature_set_of (const mi_node *x, const mi_node *features, int D, const char *arg, const char *src, int **out) {

  const char *msg = mi_text("`%s` must select features: their names, their 1-based indices, or a logical vector with one value per feature.", arg);
  int         n   = IS_NULL(x) ? 0 : (int) x->n, text = !IS_NULL(x) && (x->type == MI_T_STRING || mi_node_inherits(x, "factor")), m = 0;
  if (IS_NULL(x) || !mi_is_atomic(x) || !(text || x->type == MI_T_LOGICAL || mi_is_numeric(x))) mi_input_error(NULL, NULL, "%s", msg);
  if (!n)                mi_input_error(arg, NULL, "`%s` selects no features.", arg);
  if (mi_any_missing(x)) mi_input_error(arg, NULL, "`%s` must not contain NA.", arg);

  char *in = (char *) mi_alloc((size_t) D + 1, 1);
  int  *at = *out = mi_int_alloc((size_t) (n > D ? n : D));
  memset(in, 0, (size_t) D + 1);
  mi_names_t bad = { NULL, 0, 0 }, dup = { NULL, 0, 0 };

  if (x->type == MI_T_LOGICAL) {
    if (n != D) mi_input_error(NULL, NULL, "A logical `%s` needs one value per feature: %s has %d features, not %d.", arg, src, D, n);
    for (int k = 0; k < n; k++) in[k] = x->v.i[k] != 0;
  }
  else {
    const char  **name = mi_labels(x);
    const double *v    = text ? NULL : mi_doubles(x);
    if (text) {
      if (!features) mi_input_error(NULL, NULL, "%s has no feature names; give `%s` as indices.", *src == 't' ? "The result" : src, arg);
      mi_match_names(name, n, features->v.s, D, &at);
      for (int k = 0; k < n; k++) if (at[k] < 0) mi_names_add(&bad, name[k]);
      if (bad.n) mi_input_error(arg, NULL, "`%s` names %s not in %s: %s.", arg, bad.n == 1 ? "a feature" : mi_text("%d features", bad.n), src, mi_name_list(bad.s, bad.n));
    }
    else {
      for (int k = 0; k < n; k++) if (!mi_isfinite(v[k]) || floor(v[k]) != v[k]) mi_input_error(NULL, NULL, "%s", msg);
      for (int k = 0; k < n; k++) if (v[k] < 1 || v[k] > D) mi_names_add(&bad, mi_as_character(v[k])); else at[k] = (int) v[k] - 1;
    }
    for (int k = 0; k < n && !bad.n; k++) { if (in[at[k]]) mi_names_add(&dup, text ? name[k] : mi_as_character(v[k])); in[at[k]] = 1; }
    const mi_names_t *w    = bad.n ? &bad : &dup;
    const char       *list = "";
    for (int k = 0; k < w->n && k < 5; k++) list = mi_text("%s%s%s", list, k ? ", " : "", w->s[k]);
    if (bad.n) mi_input_error(arg, NULL, "`%s` has %s outside 1 to %d (%s has %d features): %s.", arg, bad.n == 1 ? "an index" : "indices", D, src, D, list);
    if (dup.n) mi_input_error(arg, NULL, "`%s` selects %s more than once: %s.", arg, dup.n == 1 ? "a feature" : "features", text ? mi_name_list(dup.s, dup.n) : list);
  }
  for (int j = 0; j < D; j++) if (in[j]) (*out)[m++] = j;
  if (!m) mi_input_error(arg, NULL, "`%s` selects no features: it is all FALSE.", arg);
  return m;
}

int mi_feature_set (const mi_node *x, const mi_node *features, int D, const char *arg, int **out) {
  return mi_feature_set_of(x, features, D, arg, "`counts`", out);
}


//======================================================
// vlr(), rho_p(), phi_s() (proportionality())
//======================================================
static mi_node *proportions (const mi_node *args, const char *id, int method) {

  const char *what = method == PROP_VLR ? "the variance of log ratios" : "proportionality";
  mi_frame_t  f;
  mi_frame_begin(&f, id, args);
  mi_check_arg(&f, "clust");
  mi_log_ratio_table(&f, NULL, NULL, what);
  double pc = mi_log_pseudocount(&f, mi_frame_value(&f, "pseudocount"), what, MI_PC_CONSTANT | MI_PC_ZERO);
  int    n  = mi_n_samples(&f), D = mi_n_features(&f), K = 0, n_ref = 0, *ref = NULL, *keep = mi_int_alloc((size_t) D);
  if (n < 2) mi_input_error("counts", NULL, "`counts` must have at least 2 samples for %s.", what);

  const mi_node *features = mi_table_names(&f.counts, 3 - f.margin), *denominator = mi_frame_value(&f, "denominator");
  if (!IS_NULL(denominator)) n_ref = mi_feature_set(denominator, features, D, "denominator", &ref);
  for (int j = 0; j < D; j++) if (n_ref != 1 || j != ref[0]) keep[K++] = j;
  if (K < 2) mi_input_error("counts", NULL, "`counts` must have at least 2 features besides the `denominator` for %s.", what);

  mi_node *labels = features ? mi_take(features, keep, K) : NULL;
  if (!features && K < D) {
    labels = mi_node_new(mi_result_pool(), MI_T_STRING, (size_t) K);
    for (int k = 0; k < K; k++) labels->v.s[k] = mi_pool_string(mi_result_pool(), mi_text("%d", keep[k] + 1));
  }
  double *r = dt_doubles((size_t) K * (size_t) (K - 1) / 2);
  init_n_ptrs(10);
  ecomatrix_t *em = mi_table_matrix(&f.counts, f.margin);
  if (pc == 0 && (double) em->nnz < (double) n * D)
    mi_error("`counts` has zeros, and `pseudocount = 0` leaves their logs undefined. Use `pseudocount = NULL` or a positive pseudocount, or replace_zeros() first.");
  proportionality(em, method, pc, ref, n_ref ? n_ref : D, keep, K, f.cpus, NULL, r);
  free_all();
  mi_node *out = mi_assoc_new(id, r, K, labels, 0);
  mi_assoc_end(&f, out, id, NULL, NULL, NULL);
  return out;
}

static mi_node *run_vlr   (const mi_node *args) { return proportions(args, "vlr",   PROP_VLR); }
static mi_node *run_rho_p (const mi_node *args) { return proportions(args, "rho_p", PROP_RHO_P); }
static mi_node *run_phi_s (const mi_node *args) { return proportions(args, "phi_s", PROP_PHI_S); }

static const mi_arg_t ARGS_VLR[] = { MI_ARG("counts"), MI_ARG_INT("margin", 1), MI_ARG_STR("pseudocount", "auto"), MI_ARG_NULL("clust"), MI_ARG_CPUS, MI_ARGS_END };
static const mi_arg_t ARGS_RHO[] = { MI_ARG("counts"), MI_ARG_INT("margin", 1), MI_ARG_NULL("denominator"), MI_ARG_STR("pseudocount", "auto"), MI_ARG_NULL("clust"),
  MI_ARG_CPUS, MI_ARGS_END };


//======================================================
// sparcc()
//======================================================
static mi_node *run_sparcc (const mi_node *args) {

  mi_frame_t f;
  mi_frame_begin(&f, "sparcc", args);
  mi_check_arg(&f, "clust");
  mi_check_arg(&f, "counts");
  mi_check_arg(&f, "margin");
  mi_check_arg(&f, "cpus");
  mi_check_values(&f, MI_V_NUMERIC | MI_V_FINITE | MI_V_NONNEG);
  if (!stored_whole(f.counts.values))
    mi_warning("`counts` are not all whole numbers. SparCC expects raw counts: the spread of its Dirichlet draws, and so its results, depend on their size.");
  int n = mi_n_samples(&f), D = mi_n_features(&f);
  if (D < 4) mi_input_error("counts", NULL, "`counts` must have at least 4 features for SparCC.");
  if (n < 3) mi_input_error("counts", NULL, "`counts` must have at least 3 samples for SparCC.");
  mi_check_arg(&f, "seed");
  int    draws = mi_whole(&f, "n_draws", 1), max = mi_whole(&f, "max_exclusions", 0), perms = mi_whole(&f, "permutations", 0);
  double thr;
  if (!mi_one_number(mi_frame_value(&f, "exclusion_threshold"), &thr) || thr < 0)
    mi_input_error("exclusion_threshold", NULL, "`exclusion_threshold` must be a single non-negative number.");

  size_t          P   = (size_t) D * (size_t) (D - 1) / 2;
  sparcc_result_t res = { dt_doubles(P), dt_doubles((size_t) D), dt_doubles(perms ? P : 0), 0, 0, dt_doubles((size_t) D * (size_t) draws),
                          mi_int_alloc((size_t) draws), mi_int_alloc((size_t) draws), NULL, NULL, NULL };
  init_n_ptrs(30);
  sparcc(mi_table_matrix(&f.counts, f.margin), draws, (size_t) max > P ? (int) P : max, thr, perms, f.seed, NULL, 0, 0, f.cpus, &res);   // (Frees the table.)

  const mi_node *features = mi_table_names(&f.counts, 3 - f.margin);
  mi_node *r = mi_assoc_new("sparcc", res.rho, D, features, n), *var = dt_nums(res.variances, (size_t) D);
  if (features) mi_set(var, "names", mi_result_node(features));
  mi_set(r, "variances", var);
  if (perms) mi_set(r, "p_value", dt_nums(res.p_value, P));

  int n_na = 0, n_big = 0;
  for (size_t k = 0; k < P; k++) { n_na += mi_isnan(res.rho[k]); n_big += fabs(res.rho[k]) > 1; }
  if (res.n_nonpos)
    mi_warning("In %d of the %d draws, some features had an estimated variance that was not positive (%d in all); their correlations in those draws were left out of the "
               "medians.", res.n_draws_nonpos, draws, res.n_nonpos);
  if (n_na)  mi_warning("%d of the %.0f pairs have no correlation in any draw, and are NA.", n_na, (double) P);
  if (n_big)
    mi_warning("%d of the %.0f correlations are beyond -1 or 1: the variances are poorly estimated (too few features, or too many strongly correlated pairs excluded).",
               n_big, (double) P);

  mi_assoc_end(&f, r, "sparcc", NULL, NULL, NULL);
  const mi_node *ord = mi_node_attr(r, "order");
  if (ord) {
    for (int j = 0; j < D; j++) var->v.d[j] = res.variances[ord->v.i[j] - 1];
    mi_set(var, "names", mi_result_node(mi_node_attr(r, "Labels")));
  }
  return r;
}

static const mi_arg_t ARGS_SPARCC[] = {
  MI_ARG("counts"), MI_ARG_INT("margin", 1), MI_ARG_INT("n_draws", 100), MI_ARG_INT("max_exclusions", 20), MI_ARG_DBL("exclusion_threshold", 0.1),
  MI_ARG_INT("permutations", 0), ARG_CLUST };


//======================================================
// spiec_easi_mb() and spiec_easi_glasso()
//======================================================
static double between (const mi_frame_t *f, const char *name, double lo, double hi, int hi_ok, const char *what) {
  double v;
  if (!mi_one_number(mi_frame_value(f, name), &v) || !mi_isfinite(v) || !(v > lo) || !(v < hi || (hi_ok && v == hi))) mi_input_error(name, NULL, "`%s` must be %s.", name, what);
  return v;
}

static const char *gnum (double x) { return mi_isnan(x) ? "NaN" : mi_text("%g", x); }   // (As R's sprintf("%g").)

MI_NORET static void glasso_failed (double lambda) {
  mi_stop("The graphical lasso failed at lambda = %s: the correlation matrix is too ill-conditioned there. Use a larger `lambda_min_ratio` or `lambda`, "
          "or spiec_easi_mb().", gnum(lambda));
}

static mi_node *spiec_easi (const mi_node *args, const char *id, int mb) {

  static const char *const PLOTS[] = { "heatmap", "curve", NULL };
  mi_frame_t f;
  mi_frame_begin(&f, id, args);
  int rule_and = mb && dt_choice(&f, "rule", "or and") == 1;
  mi_check_arg(&f, "clust");
  mi_check_arg(&f, "seed");
  mi_log_ratio_table(&f, NULL, NULL, "SPIEC-EASI");
  double pc = mi_log_pseudocount(&f, mi_frame_value(&f, "pseudocount"), "SPIEC-EASI", 1);
  int    n = mi_n_samples(&f), D = mi_n_features(&f);
  if (D < 3) mi_input_error("counts", NULL, "`counts` must have at least 3 features for SPIEC-EASI.");
  if (n < 4) mi_input_error("counts", NULL, "`counts` must have at least 4 samples for SPIEC-EASI.");

  int    max_iter = mi_count_arg(&f, "max_iters", 1, "a single integer of at least 1"), L;
  double tol = between(&f, "tol", 0, INFINITY, 0, "a single positive number"), cap = between(&f, "max_instability", 0, 1, 1, "a single number above 0 and at most 1"), ratio = 0;
  const mi_node *given = mi_frame_value(&f, "lambda"), *size = mi_frame_value(&f, "subsample_size");
  if (IS_NULL(given)) {
    L     = mi_count_arg(&f, "n_lambdas", 1, "a single integer of at least 1");
    ratio = between(&f, "lambda_min_ratio", 0, 1, 0, "a single number between 0 and 1");
  }
  else {
    const double *v = mi_is_numeric(given) ? mi_doubles(given) : NULL;
    int ok = v && given->n > 0;
    for (size_t k = 0; ok && k < given->n; k++) ok = mi_isfinite(v[k]) && v[k] >= 0 && (!k || v[k] < v[k - 1]);
    if (!ok) mi_input_error("lambda", NULL, "`lambda` must be NULL or a decreasing vector of non-negative numbers.");
    L = (int) given->n;
  }
  int    B = mi_count_arg(&f, "n_subsamples", 2, "a single integer of at least 2");
  double m = floor(n * (n > 144 ? 10 * sqrt(n) / n : 0.8));
  if (!IS_NULL(size)) {
    if (!mi_one_number(size, &m) || !mi_isfinite(m) || floor(m) != m || m < 2) mi_input_error("subsample_size", NULL, "`subsample_size` must be NULL or a single integer of at least 2.");
    if (m >= n) mi_input_error("subsample_size", NULL, "`subsample_size` must be smaller than the number of samples (%d).", n);
  }

  // Memory: each task keeps about 4 D^2 doubles and an m x D copy of the data;
  // at most 2 GB across the threads.
  double room = floor(2147483648.0 / ((4 * (double) D * D + m * D) * 8));
  size_t N = (size_t) n, P = (size_t) D * (size_t) (D - 1) / 2;
  double *Z = dt_doubles(N * (size_t) D), *lambda = dt_doubles((size_t) L), *w = dt_doubles(P);
  da_table_t t;
  init_n_ptrs(10);
  da_table_set(mi_table_matrix(&f.counts, f.margin), NORM_CLR, pc, f.cpus, &t);
  free_all();
  for (int j = 0; j < D; j++) da_table_column(&t, j, Z + (size_t) j * N);

  int    n_const, *constant = mi_int_alloc((size_t) D), *nc = mi_int_alloc((size_t) L);
  double most = spiec_easi_lambda_max(n, D, Z, &n_const);
  if (IS_NULL(given)) spiec_easi_path(most, ratio, L, lambda);
  else                memcpy(lambda, mi_doubles(given), (size_t) L * sizeof(double));
  spiec_easi_args_t arg = { n, D, Z, L, lambda, B, (int) m, NULL, f.seed, mb ? SE_MB : SE_GLASSO, rule_and, 1, max_iter, tol, cap, 0, 2147483648.0,
                            room < 1 ? 1 : room < f.cpus ? (int) room : f.cpus };
  spiec_easi_result_t st;
  memset(&st, 0, sizeof(st));
  st.counts     = mi_int_alloc(P * (size_t) L);
  st.subsamples = mi_int_alloc((size_t) m * (size_t) B);
  st.nonconv    = mi_int_alloc((size_t) L);
  spiec_easi_stars(&arg, &st);
  if (st.fail == 1) mi_no_memory("Memory allocation failed."); // # nocov
  if (!st.n_fit) glasso_failed(lambda[0]);

  // stars_instability() and stars_select()
  double *inst = dt_doubles((size_t) L);
  int     k = 0;
  for (int l = 0; l < L; l++) {
    double s = 0;
    const int *c = st.counts + (size_t) l * P;
    for (size_t q = 0; q < P; q++) s += (double) c[q] * (B - (double) c[q]);
    s = 4 * s / ((double) B * B * (D * (double) (D - 1) / 2));
    inst[l] = l >= st.n_fit ? MI_NA_REAL : l && inst[l - 1] > s ? inst[l - 1] : s;
    if (l < st.n_fit && inst[l] <= cap) k = l;
  }
  int n_fit = spiec_easi_fit(n, D, Z, lambda, k + 1, arg.estimator, rule_and, 1, max_iter, tol, w, constant, nc, NULL, NULL);
  if (n_fit < k + 1) glasso_failed(lambda[n_fit]); // # nocov: every subsample fits

  const mi_node *features = mi_table_names(&f.counts, 3 - f.margin);
  double  *stable = dt_doubles(P);
  mi_node *r = mi_assoc_new(id, w, D, features, n);
  for (size_t q = 0; q < P; q++) stable[q] = (double) st.counts[q + (size_t) k * P] / B;
  mi_set(r, "lambda_selected", mi_dbl(lambda[k]));
  mi_set(r, "max_instability", mi_dbl(cap));
  mi_set(r, "lambda",          dt_nums(lambda, (size_t) L));
  mi_set(r, "instability",     dt_nums(inst,   (size_t) L));
  mi_set(r, "stability",       dt_nums(stable, P));

  int         flat = 0, bad = 0, big = 0, edges = 0;
  const char *list = "";
  for (int j = 0; j < D; j++) if (constant[j] && ++flat <= 5) list = mi_text("%s%s%s", list, flat > 1 ? ", " : "", features ? (features->v.s[j] ? features->v.s[j] : "NA") : mi_text("%d", j + 1));
  if (flat) mi_warning("%d feature%s with zero variance after the clr (%s) %s no edges.", flat, flat > 1 ? "s" : "", list, flat > 1 ? "have" : "has");
  if (inst[0] > cap)
    mi_warning("The instability is above `max_instability` (%g) at every lambda; the largest lambda (%s) was selected.", cap, gnum(lambda[0]));
  else if (st.stop == 2 && k + 1 == st.n_fit)
    mi_warning("The graphical lasso failed at lambda = %s and below (the correlation matrix is too ill-conditioned there), so StARS selected the last lambda before it; "
               "a smaller one might have been stable. Try spiec_easi_mb().", gnum(lambda[st.n_fit]));
  else if (st.stop == 0 && k + 1 == L && L > 1)
    mi_warning("StARS selected the smallest lambda of the path: the path may be too short (lower `lambda_min_ratio`).");
  for (int l = 0; l <= k; l++) bad += st.nonconv[l] + nc[l];
  if (bad) mi_warning("The solver did not converge within `max_iters` (%d) in %d of the fits at or above the selected lambda; raise `max_iters` or `tol`.", max_iter, bad);
  for (size_t q = 0; q < P; q++) {
    if (mi_isnan(w[q])) mi_error("missing value where TRUE/FALSE needed");   // (R's own words, of its count of these.)
    big += fabs(w[q]) > 1; edges += w[q] != 0;
  }
  if (big) mi_warning("%d of the %d edge weights are beyond -1 or 1 (%s).", big, edges, mb ? "regression coefficients of strongly collinear features"
                      : "the graphical lasso did not reach a positive definite estimate");
  mi_assoc_end(&f, r, id, NULL, NULL, PLOTS);
  return r;
}

static mi_node *run_mb     (const mi_node *args) { return spiec_easi(args, "spiec_easi_mb", 1); }
static mi_node *run_glasso (const mi_node *args) { return spiec_easi(args, "spiec_easi_glasso", 0); }

#define ARGS_SE \
  MI_ARG_INT("n_lambdas", 20), MI_ARG_DBL("lambda_min_ratio", 1e-3), MI_ARG_NULL("lambda"), MI_ARG_INT("n_subsamples", 20), MI_ARG_NULL("subsample_size"), \
  MI_ARG_DBL("max_instability", 0.05), MI_ARG_INT("max_iters", 100), MI_ARG_DBL("tol", 1e-6), ARG_CLUST
static const mi_arg_t ARGS_MB[]     = { MI_ARG("counts"), MI_ARG_INT("margin", 1), MI_ARG_DBL("pseudocount", 1), MI_ARG_STR("rule", "or"), ARGS_SE };
static const mi_arg_t ARGS_GLASSO[] = { MI_ARG("counts"), MI_ARG_INT("margin", 1), MI_ARG_DBL("pseudocount", 1), ARGS_SE };


//======================================================
// secom_pearson(), secom_spearman(), secom_dcor()
//======================================================

// secom_table(): a table, checked, and its size.
typedef struct { mi_table_t t; int margin, n, D; const mi_node *samples; } secom_table_t;
static void secom_table (const mi_node *x, int margin, const char *what, secom_table_t *s) {
  const mi_node *v = s->t.values;
  if (!mi_is_numeric(v) && !(v->type == MI_T_LOGICAL && s->t.form == MI_TABLE_DENSE && mi_node_attr(x, "dim"))) mi_input_error(NULL, NULL, "%s must be numeric.", what);
  int bad = 0, negative = 0;
  for (size_t k = 0; k < v->n; k++) {
    double d = v->type == MI_T_DOUBLE ? v->v.d[k] : v->v.i[k] == MI_NA_INT ? NAN : v->v.i[k];
    bad |= !mi_isfinite(d); negative |= d < 0;
  }
  if (bad)      mi_input_error(NULL, NULL, "%s must not contain NA, NaN, or infinite values.", what);
  if (negative) mi_input_error(NULL, NULL, "%s must not contain negative values.", what);
  s->margin  = s->t.margin ? s->t.margin : margin;
  s->n       = s->margin == 1 ? s->t.n_rows : s->t.n_cols;
  s->D       = s->margin == 1 ? s->t.n_cols : s->t.n_rows;
  s->samples = mi_table_names(&s->t, s->margin);
}

// The table `em` with sample order[i] of its own as sample i.
static ecomatrix_t *in_order (ecomatrix_t *em, const int *order) {
  int     n = em->n_samples, k = 0;
  int    *pos = (int *) safe_malloc(((size_t) n + 1) * sizeof(int)), *otu = (int *) safe_malloc(((size_t) em->nnz + 1) * sizeof(int));
  double *val = (double *) safe_malloc(((size_t) em->nnz + 1) * sizeof(double));
  for (int i = 0; i < n; i++) {
    pos[i] = k;
    for (int e = em->pos_vec[order[i]]; e < em->pos_vec[order[i] + 1]; e++, k++) { otu[k] = em->otu_vec[e]; val[k] = em->val_vec[e]; }
  }
  pos[n] = k;
  em->pos_vec = pos; em->otu_vec = otu; em->val_vec = val;
  return em;
}

static mi_node *secom (const mi_node *args, const char *id, int kind) {

  mi_frame_t    f;
  secom_table_t t, b;
  mi_frame_begin(&f, id, args);
  mi_check_arg(&f, "clust");
  mi_check_arg(&f, "counts");
  mi_check_arg(&f, "margin");
  mi_check_arg(&f, "cpus");
  t.t = f.counts;
  secom_table(mi_frame_value(&f, "counts"), f.margin, "`counts`", &t);
  int n = t.n, D = t.D, *order = NULL;
  if (D < 2) mi_input_error("counts", NULL, "`counts` must have at least 2 features for SECOM.");
  if (n < 3) mi_input_error("counts", NULL, "`counts` must have at least 3 samples for SECOM.");
  double pc;
  if (!mi_one_number(mi_frame_value(&f, "pseudocount"), &pc) || !mi_isfinite(pc) || pc < 0) mi_input_error("pseudocount", NULL, "`pseudocount` must be a single non-negative number.");
  mi_pseudocount_fits(&f, pc);

  const mi_node *other = mi_frame_value(&f, "bias_counts");
  b = t;
  if (!IS_NULL(other)) {
    mi_table_read(other, &b.t);
    if (b.t.form == MI_TABLE_NONE) mi_input_error("counts", NULL, "`counts` must be a valid numeric matrix, with at least one sample and one feature.");
    secom_table(other, f.margin, "`bias_counts`", &b);
    if (b.n != n) mi_input_error("bias_counts", NULL, "`bias_counts` must have the same samples as `counts`: it has %d, and `counts` has %d.", b.n, n);
    if (b.samples && t.samples) {
      int *own, twice = 0, same = 1;
      for (int i = 0; i < n && same; i++) same = b.samples->v.s[i] && t.samples->v.s[i] ? strcmp(b.samples->v.s[i], t.samples->v.s[i]) == 0 : b.samples->v.s[i] == t.samples->v.s[i];
      if (!same) {
        mi_match_names(b.samples->v.s, n, b.samples->v.s, n, &own);
        for (int i = 0; i < n; i++) twice |= own[i] != i;
        if (mi_match_names(t.samples->v.s, n, b.samples->v.s, n, &order) || twice || mi_match_names(b.samples->v.s, n, t.samples->v.s, n, &own))
          mi_input_error("bias_counts", NULL, "`bias_counts` must have the same samples as `counts`.");
      }
    }
  }
  mi_check_arg(&f, "seed");

  const mi_node *wins = mi_frame_value(&f, "winsorize");
  const double  *pw   = mi_is_numeric(wins) ? mi_doubles(wins) : NULL;
  if (!pw || wins->n != 2 || mi_isnan(pw[0]) || mi_isnan(pw[1]) || pw[0] < 0 || pw[1] > 1 || pw[0] > pw[1])
    mi_input_error("winsorize", NULL, "`winsorize` must be two probabilities, the lower one first, such as c(0.05, 0.95).");
  double filter = mi_limits(&f, "max_bias_corr", 0, INFINITY, 0);
  int    linear = kind != SC_DCOR, T = 0, splits = 0, n1 = (int) (n - floor(n / log(n))), perms = 0;
  if (linear) { T = mi_whole(&f, "n_thresholds", 1); splits = mi_whole(&f, "n_splits", 1); }
  else perms = mi_whole(&f, "permutations", 0);

  // The biases, the bias-corrected abundances, winsorised.
  size_t  N = (size_t) n, P = (size_t) D * (size_t) (D - 1) / 2;
  double *bias = dt_doubles(N), *y = dt_doubles(N * (size_t) D), *w = dt_doubles(N * (size_t) D), *cs = dt_doubles((size_t) D), *work = dt_doubles(3 * N), *r = dt_doubles(P);
  init_n_ptrs(20);
  ecomatrix_t *em = mi_table_matrix(&b.t, b.margin);
  int used = secom_bias(order ? in_order(em, order) : em, bias), missing = 0, few = 0, *np = mi_int_alloc(P), *hits = perms ? mi_int_alloc(P) : NULL;
  init_n_ptrs(20);
  secom_logs(mi_table_matrix(&f.counts, f.margin), pc, y);
  free_all();
  for (int j = 0; j < D; j++) {
    double *wj = w + (size_t) j * N;
    int     m  = secom_correct(n, bias, y + (size_t) j * N, wj, cs + j, work, work + N, work + 2 * N), seen = 0;
    sort_values(work, m);
    secom_winsorise(n, wj, work, m, pw[0], pw[1]);
    mi_snap(wj, n, 0, work);   // (Two values that are one but for rounding are tied.)
    for (int i = 0; i < n; i++) seen += !mi_isnan(wj[i]);
    few |= seen < 10;
  }
  if (!used) mi_input_error(NULL, NULL, "No feature can be used to estimate the sample biases: each needs non-zero counts in at least 2 samples, not all equal.");
  if (b.D < 50)
    mi_warning("The sample biases were estimated from %d features. SECOM needs many (more than 50) for its estimate to be consistent: give a finer table as `bias_counts`.", b.D);
  for (int i = 0; i < n; i++) if (mi_isnan(bias[i])) { missing++; bias[i] = MI_NA_REAL; }
  if (missing)
    mi_warning("%d of the %d samples have no counts in the features used for the sample biases, so their biases, and all their values, are missing.", missing, n);

  // The correlations, and their p-values.
  secom_assoc(n, D, w, kind, perms, f.seed, f.cpus, r, np, hits);
  for (size_t k = 0; k < P; k++) few |= np[k] < 10;
  if (few)
    mi_warning("Some pairs of features have fewer than 10 samples in common (or some features fewer than 10 non-zero samples): their correlations are unstable. Pairs with "
               "fewer than 2 have correlation 0 and p-value 1. See `attr(x, \"n_pairs\")`.");
  double *p = linear || perms ? dt_doubles(P) : NULL, *grid = dt_doubles((size_t) T), *error = dt_doubles((size_t) T), top = 0;
  int     none = 0, at = 0;
  for (size_t k = 0; k < P && linear; k++) {
    double df = np[k] - 2, s = df / (1 - r[k] * r[k]);
    none |= s < 0;
    p[k] = 2 * mi_pt(-fabs(r[k] * (s < 0 ? NAN : sqrt(s))), df, 1, 0);
    if (fabs(r[k]) == 1) p[k] = 0;   // Also with 2 samples, as Hmisc.
    if (np[k] < 2 || mi_isnan(p[k])) p[k] = 1;
    if (r[k] <= 1 - 1e-12 && fabs(r[k]) > top) top = fabs(r[k]);   // (ANCOMBC leaves out 1. Here also 1 but for rounding.)
  }
  if (none) mi_warning("NaNs produced");
  for (size_t k = 0; k < P && perms; k++) p[k] = (hits[k] + 1) / ((double) perms + 1);

  // The cross-validated threshold.
  if (linear) {
    for (int k = 1; k < T; k++) grid[k] = k == T - 1 ? top : k * (top / (T - 1));
    grid[0] = 0;
    double *loss = dt_doubles((size_t) splits * (size_t) T);
    secom_cv(n, D, w, kind, grid, T, NULL, splits, n1, f.seed, f.cpus, loss, mi_int_alloc((size_t) n1 * (size_t) splits));
    mi_col_sums(loss, (size_t) splits, (size_t) T, 1, 0, error);
    for (at = 0; at < T && mi_isnan(error[at]); at++);
    if (at == T) mi_error("subscript out of bounds"); // # nocov
    for (int k = at; k < T; k++) if (error[k] < error[at] * (1 - 1e-11)) at = k;   // (Where it is flat, the first.)
  }

  // The false-positive filter.
  int n_na = 0;
  for (int i = 0, k = 0; i < D; i++) for (int j = i + 1; j < D; j++, k++) {
    if (cs[i] > filter && cs[j] > filter) { r[k] = 0; if (p) p[k] = 1; }
    n_na += mi_isnan(r[k]);
  }
  if (n_na) mi_warning("%d of the %.0f pairs have no correlation (a feature is constant on their samples in common), and are NA.", n_na, (double) P);

  mi_node *out = mi_assoc_new(id, r, D, mi_table_names(&f.counts, 3 - f.margin), n), *own = dt_nums(bias, N);
  if (t.samples) mi_set(own, "names", mi_result_node(t.samples));
  mi_set(out, "bias", own);
  if (linear) {
    mi_set(out, "threshold",  mi_dbl(grid[at]));
    mi_set(out, "thresholds", dt_nums(grid,  (size_t) T));
    mi_set(out, "cv_error",   dt_nums(error, (size_t) T));
  }
  if (p) mi_set(out, "p_value", dt_nums(p, P));
  mi_node *pairs = mi_node_new(mi_result_pool(), MI_T_INTEGER, P);
  if (P) memcpy(pairs->v.i, np, P * sizeof(int));
  mi_set(out, "n_pairs", pairs);
  mi_assoc_end(&f, out, id, NULL, NULL, NULL);
  return out;
}

static mi_node *run_secom_p (const mi_node *args) { return secom(args, "secom_pearson",  SC_PEARSON); }
static mi_node *run_secom_s (const mi_node *args) { return secom(args, "secom_spearman", SC_SPEARMAN); }
static mi_node *run_secom_d (const mi_node *args) { return secom(args, "secom_dcor",     SC_DCOR); }

#define ARGS_SECOM(...) { \
  MI_ARG("counts"), MI_ARG_INT("margin", 1), MI_ARG_DBL("pseudocount", 0), MI_ARG_NULL("bias_counts"), MI_ARG_TWO("winsorize", 0.05, 0.95), \
  MI_ARG_DBL("max_bias_corr", 0.5), __VA_ARGS__, ARG_CLUST }
static const mi_arg_t ARGS_LINEAR[] = ARGS_SECOM(MI_ARG_INT("n_thresholds", 100), MI_ARG_INT("n_splits", 10));
static const mi_arg_t ARGS_DCOR[]   = ARGS_SECOM(MI_ARG_INT("permutations", 999));


//======================================================
// feature_assoc()
//======================================================
static mi_node *run_feature_assoc (const mi_node *args) {

  mi_frame_t f;
  mi_frame_begin(&f, "feature_assoc", args);
  const mi_node *method = mi_frame_value(&f, "method"), *counts = mi_frame_value(&f, "counts");
  if (!method) mi_error("argument \"method\" is missing, with no default");   // (R's own words.)
  const char     *id    = mi_match_row(method, "method", "FEATURE_ASSOCS", NULL), *nm;
  const mi_arg_t *table = mi_fn_args(id);
  size_t   n = 0, dots = f.dots ? f.dots->n : 0;
  mi_node *own = mi_node_new(NULL, MI_T_LIST, dots + 1);
  int      seed = 0;
  for (int a = 0; table[a].name; a++) seed |= strcmp(table[a].name, "seed") == 0;
  if (counts) mi_node_set(NULL, own, n++, "counts", (mi_node *) counts);
  for (size_t k = 0; k < dots; k++) if (strcmp(nm = mi_node_attr(f.dots, "names")->v.s[k], "seed") != 0 || seed) mi_node_set(NULL, own, n++, nm, f.dots->v.list[k]);
  own->n = n;
  if (n) mi_node_attr(own, "names")->n = n;
  return mi_call(id, own, NULL);
}

static const mi_arg_t ARGS_ASSOC[] = { MI_ARG("counts"), MI_ARG("method"), MI_ARG("..."), MI_ARGS_END };


//======================================================
// assoc_pairs(), and what assoc_network() shares with it
//======================================================
void mi_pairs_input (const mi_node *x, mi_pairs_in_t *a) {

  static const char *const MSG = "`x` must be correlations between features: a result of sparcc() or rho_p(), or a symmetric matrix of correlations with 1 on the diagonal.";
  memset(a, 0, sizeof(*a));
  if (!x) mi_error("argument \"x\" is missing, with no default");   // (R's own words.)

  if (mi_node_inherits(x, "dist")) {
    const mi_node *m = mi_node_attr(x, "method"), *size = mi_node_attr(x, "Size"), *lab = mi_node_attr(x, "Labels"), *ord = mi_node_attr(x, "order"),
                  *p = mi_node_attr(x, "p_value"), *s = mi_node_attr(x, "stability");
    a->method = m && m->type == MI_T_STRING && m->n == 1 ? m->v.s[0] : NULL;
    int info = mi_assoc_info(a->method);
    if (!info || !size || !mi_is_numeric(x)) mi_input_error(NULL, NULL, "%s", MSG);
    if (!(info & MI_SIMILARITY)) mi_input_error("x", NULL, "`x` is from %s(), a dissimilarity, not a correlation. Use rho_p() for proportionality on a correlation scale.", a->method);
    a->n      = mi_int_of(size, 0);
    a->P      = x->n;
    a->values = mi_doubles(x);
    int *pos  = mi_int_alloc((size_t) a->n), own = ord && mi_is_numeric(ord) && ord->n == (size_t) a->n;
    for (int j = 0; j < a->n; j++) pos[j] = own ? mi_int_of(ord, (size_t) j) : j + 1;
    a->position = pos;
    if (lab) a->labels = mi_labels(lab);
    if (p && mi_is_numeric(p) && p->n == x->n) a->p_value   = mi_doubles(p);
    if (s && mi_is_numeric(s) && s->n == x->n) a->stability = mi_doubles(s);
  }
  else {
    const mi_node *dim = mi_node_attr(x, "dim"), *dn = mi_node_attr(x, "dimnames");
    int n = dim && dim->n == 2 && mi_is_numeric(x) && mi_int_of(dim, 0) == mi_int_of(dim, 1) ? mi_int_of(dim, 0) : 0;
    const double *v = n >= 2 ? mi_doubles(x) : NULL;
    int ok = v && mi_is_transpose(v, n, DT_TOL);
    for (int j = 0; ok && j < n; j++) ok = fabs(v[(size_t) j * ((size_t) n + 1)] - 1) <= 1e-8;
    if (!ok) mi_input_error(NULL, NULL, "%s", MSG);
    a->n = n;
    a->P = (size_t) n * (size_t) (n - 1) / 2;
    double *own = dt_doubles(a->P);
    int    *pos = mi_int_alloc((size_t) n);
    size_t  k   = 0;
    for (int j = 0; j < n; j++) { pos[j] = j + 1; for (int i = j + 1; i < n; i++) own[k++] = v[i + (size_t) j * (size_t) n]; }
    a->values   = own;
    a->position = pos;
    a->whole    = x->type == MI_T_INTEGER;
    for (int side = 1; side >= 0 && dn && !a->labels; side--) if (dn->v.list[side]->type != MI_T_NULL) a->labels = mi_labels(dn->v.list[side]);
  }
  if (!a->labels) {
    a->labels = (const char **) mi_alloc((size_t) a->n + 1, sizeof(char *));
    for (int j = 0; j < a->n; j++) a->labels[j] = mi_text("%d", a->position[j]);
  }
}

double mi_pairs_threshold (mi_frame_t *f, const mi_node *x, const char *method, const mi_node *threshold, int *strict) {
  double v = 0.3;
  *strict = 0;
  if (!mi_is_auto(threshold)) { mi_one_number(threshold, &v); return v; }
  int            info = mi_assoc_info(method);
  const mi_node *own  = mi_node_attr(x, "threshold");
  const char    *why  = "";
  if (info & MI_SPARSE) { v = 0; *strict = 1; why = ": the non-zero entries of the selected network"; }
  else if (info && own && mi_one_number(own, &v) && mi_isfinite(v)) { *strict = (info & MI_STRICT) != 0; why = ": the method's own cutoff"; }
  else v = 0.3;
  mi_say_chosen(f, "threshold", mi_text("threshold = %s%s.", mi_format(v), why), mi_dbl(v));
  return v;
}

typedef struct { double size; int k; } strength_t;
static int stronger (const void *a, const void *b) {
  const strength_t *x = (const strength_t *) a, *y = (const strength_t *) b;
  return x->size != y->size ? (x->size > y->size ? -1 : 1) : x->k - y->k;
}

void mi_pairs_select (const mi_pairs_in_t *a, double threshold, double alpha, const char *p_adjust, int strict, mi_selected_t *s) {

  strength_t *of = (strength_t *) mi_alloc(a->P + 1, sizeof(strength_t));
  memset(s, 0, sizeof(*s));
  if (a->p_value) {
    s->p_adjusted = dt_doubles(a->P);
    mi_p_adjust(a->p_value, (int) a->P, mi_p_adjust_method(p_adjust), 0, s->p_adjusted, dt_doubles(mi_p_adjust_wlen((int) a->P)));
  }
  for (size_t k = 0; k < a->P; k++) {
    double v = fabs(a->values[k]);
    if ((strict ? v > threshold : v >= threshold) && (mi_isnan(alpha) || !a->p_value || s->p_adjusted[k] <= alpha)) { of[s->k].size = v; of[s->k++].k = (int) k; }
  }
  qsort(of, (size_t) s->k, sizeof(strength_t), stronger);

  size_t K = (size_t) s->k + 1;
  s->at = mi_int_alloc(K); s->pos_from = mi_int_alloc(K); s->pos_to = mi_int_alloc(K);
  s->from = (const char **) mi_alloc(K, sizeof(char *));
  s->to   = (const char **) mi_alloc(K, sizeof(char *));
  int *row = mi_int_alloc(a->P), k = 0;   // Each pair's first feature.
  for (int i = 0; i < a->n - 1; i++) for (int j = i + 1; j < a->n && (size_t) k < a->P; j++) row[k++] = i;
  for (int e = 0; e < s->k; e++) {
    int i, j;
    k = s->at[e] = of[e].k;
    i = row[k];
    j = k - (int) dt_pair(a->n, i, i + 1) + i + 1;
    // `from` is the one that comes first in the input.
    if (a->position[i] >= a->position[j]) { int was = i; i = j; j = was; }
    s->from[e] = a->labels[i]; s->to[e] = a->labels[j];
    s->pos_from[e] = a->position[i]; s->pos_to[e] = a->position[j];
  }
}

static mi_node *pick (const double *x, const mi_selected_t *s, int whole) {
  mi_node *v = mi_node_new(mi_result_pool(), whole ? MI_T_INTEGER : MI_T_DOUBLE, (size_t) s->k);
  for (int e = 0; e < s->k; e++) if (whole) v->v.i[e] = (int) x[s->at[e]]; else v->v.d[e] = x[s->at[e]];
  return v;
}

mi_node *mi_pairs_table (const mi_pairs_in_t *a, const mi_selected_t *s) {
  mi_node *t = mi_df_new(s->k);
  mi_df_add(t, "from",        mi_strings(s->from, s->k));
  mi_df_add(t, "to",          mi_strings(s->to,   s->k));
  mi_df_add(t, "association", pick(a->values, s, a->whole));
  if (a->stability) mi_df_add(t, "stability", pick(a->stability, s, 0));
  if (a->p_value) {
    mi_df_add(t, "p_value",    pick(a->p_value,    s, 0));
    mi_df_add(t, "p_adjusted", pick(s->p_adjusted, s, 0));
  }
  return t;
}

const char *mi_pairs_p_adjust (const mi_frame_t *f) {
  static const char METHODS[] = "holm hochberg hommel bonferroni BH BY fdr none";
  int k = mi_one_of(mi_frame_value(f, "p_adjust"), METHODS, 0);
  if (k < 0) mi_input_error("p_adjust", NULL, "`p_adjust` must be one of \"holm\", \"hochberg\", \"hommel\", \"bonferroni\", \"BH\", \"BY\", \"fdr\", \"none\".");
  return mi_word(METHODS, k);
}

double mi_pairs_alpha (const mi_frame_t *f) {
  const mi_node *x = mi_frame_value(f, "alpha");
  double v = NAN;
  if (!IS_NULL(x) && (!mi_one_number(x, &v) || v <= 0 || v > 1)) mi_input_error("alpha", NULL, "`alpha` must be NULL or a single number above 0 and at most 1.");
  return v;
}

static mi_node *run_assoc_pairs (const mi_node *args) {

  static const char *const KIND[] = { "assoc_pairs", NULL }, *const BASE[] = { "data.frame", NULL };
  mi_frame_t f;
  mi_frame_begin(&f, "assoc_pairs", args);
  const mi_node *x = mi_frame_value(&f, "x"), *cut = mi_frame_value(&f, "threshold");
  double v;
  if (!mi_is_auto(cut) && (!mi_one_number(cut, &v) || !mi_isfinite(v) || v < 0)) mi_input_error("threshold", NULL, "`threshold` must be \"auto\" or a single non-negative number.");
  double      alpha  = mi_pairs_alpha(&f);
  const char *adjust = mi_pairs_p_adjust(&f);
  mi_pairs_in_t a;
  mi_selected_t s;
  int           strict;
  mi_pairs_input(x, &a);
  if (!mi_isnan(alpha) && !a.p_value)
    mi_input_error("alpha", NULL, "`alpha` needs p-values, and `x` has none. Use assoc_spearman() or assoc_pearson(), or sparcc() with `permutations`, to get them.");
  double threshold = mi_pairs_threshold(&f, x, a.method, cut, &strict);
  mi_pairs_select(&a, threshold, alpha, adjust, strict, &s);
  mi_node *t = mi_pairs_table(&a, &s);
  mi_stamp_t stamp = { KIND, BASE, NULL, NULL, NULL, NULL };
  mi_stamp(&f, t, &stamp);
  mi_set(t, "method",    a.method ? mi_string(a.method) : NULL);
  mi_set(t, "threshold", mi_dbl(threshold));
  mi_set(t, "strict",    strict ? mi_flag(1) : NULL);
  mi_set(t, "alpha",     mi_isnan(alpha) ? NULL : mi_dbl(alpha));
  mi_set(t, "p_adjust",  a.p_value ? mi_string(adjust) : NULL);
  return t;
}

static const mi_arg_t ARGS_PAIRS[] = { MI_ARG("x"), MI_ARG_STR("threshold", "auto"), MI_ARG_NULL("alpha"), MI_ARG_STR("p_adjust", "BH"), MI_ARGS_END };

const mi_fn_t FNS_ASSOC[] = {
  { "vlr", run_vlr, ARGS_VLR },
  { "rho_p", run_rho_p, ARGS_RHO },
  { "phi_s", run_phi_s, ARGS_RHO },
  { "sparcc", run_sparcc, ARGS_SPARCC },
  { "spiec_easi_mb", run_mb, ARGS_MB },
  { "spiec_easi_glasso", run_glasso, ARGS_GLASSO },
  { "secom_pearson", run_secom_p, ARGS_LINEAR },
  { "secom_spearman", run_secom_s, ARGS_LINEAR },
  { "secom_dcor", run_secom_d, ARGS_DCOR },
  { "feature_assoc", run_feature_assoc, ARGS_ASSOC },
  { "assoc_pairs", run_assoc_pairs, ARGS_PAIRS },
  { NULL, NULL, NULL }
};
