// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// replace_zeros() and its methods by name; and `zeros`, an argument of the tests
// of features: the table with its zeros replaced, as replace_zeros() makes it,
// before the function's own steps (frame_data.h). Ported from mieco's own R code (MIT, the owner's):
// da_zeros(), R/da_test.r; match_zero_replacement(), zero_replacement_input()
// and cmult_replace(), R/replace_zeros.r. The kernels are replace_zeros.c's,
// which names what replace_zeros_mult() follows (scikit-bio's multi_replace(),
// BSD-3) with its licence.

#include "call_tables.h"
#include "call.h"
#include "replace_zeros.h"

// ZERO_REPLACEMENTS (R/replace_zeros.r), in its order. A test of the R package
// compares the two.
static const mi_registry_t METHODS[] = {
  { "mult", "", "Multiplicative Replacement",            "multiplicative multreplacement multirepl multireplace" },
  { "czm",  "", "Count Zero Multiplicative",             "countzeromultiplicative" },
  { "gbm",  "", "Geometric Bayesian-Multiplicative",     "geometricbayesianmultiplicative cmultrepl" },
  { "sq",   "", "Square-Root Bayesian-Multiplicative",   "squareroot sqrtbm" },
  { "bl",   "", "Bayes-Laplace Bayesian-Multiplicative", "bayeslaplace laplace" },
};
enum { MULT, CZM, GBM, SQ, BL, N_METHODS };

int mi_cmp_text (const void *a, const void *b) {
  return strcmp(*(const char *const *) a, *(const char *const *) b);
}

static const char *comma_list (const char *const *s, int n) {
  const char *all = "";
  for (int k = 0; k < n; k++) all = mi_text("%s%s%s", all, k ? ", " : "", s[k]);
  return all;
}

static int method_of (const char *id) {
  int k = 0;
  while (k < N_METHODS && strcmp(METHODS[k].id, id) != 0) k++;
  return k;
}

// match_zero_replacement()
static int match_method (const char *given) {
  int k = method_of(given);
  if (k < N_METHODS) return k;
  const char *needle = mi_letters(given, strlen(given)), *ids[N_METHODS];
  if (!*needle) mi_input_error("method", NULL, "`method` must contain alphabetic characters");
  int n = mi_match_name(METHODS, N_METHODS, needle, "", ids);
  if (n == 1) return method_of(ids[0]);
  if (!n) for (k = 0; k < N_METHODS; k++) ids[k] = METHODS[k].id;
  qsort(ids, (size_t) (n ? n : N_METHODS), sizeof(char *), mi_cmp_text);
  if (n) mi_input_error("method", NULL, "`method = \"%s\"` matches multiple options: %s", given, comma_list(ids, n));
  mi_input_error("method", NULL, "`method = \"%s\"` does not match any option: %s", given, comma_list(ids, N_METHODS));
}

const char *mi_zero_method (const char *name, int raise) {
  const char *needle = mi_letters(name, strlen(name)), *ids[N_METHODS];
  if (raise || method_of(name) < N_METHODS) return METHODS[match_method(name)].id;
  return *needle && mi_match_name(METHODS, N_METHODS, needle, "", ids) == 1 ? ids[0] : NULL;
}

// The samples or features `at`, by name (`names`, or NULL) or number.
const char *mi_whose (const int *at, int n, const mi_node *names) {
  const char **s = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
  for (int k = 0; k < n; k++) s[k] = !names ? mi_text("%d", at[k] + 1) : names->v.s[at[k]] ? names->v.s[at[k]] : "NA";
  return mi_name_list(s, n);
}

// What the methods take: `delta`, or NULL for the default; and the rest, of
// cmult_replace(). NULL for all of it: the defaults.
typedef struct { const mi_node *delta; double frac, threshold; int adjust; } options_t;

// replace_zeros(counts, METHODS[method].id, ...): the table, dense, with its
// attributes.
static mi_node *replaced (const mi_frame_t *f, int method, const options_t *o) {

  // zero_replacement_input()
  mi_step_gate(f, "zeros", "zero replacement");
  mi_check_values(f, MI_V_NUMERIC | MI_V_FINITE | MI_V_NONNEG);
  const mi_node *x = f->counts.values;
  int margin = f->margin, D = mi_n_features(f), n = mi_n_samples(f), part = 0, bayes = method != MULT && method != CZM;
  for (size_t k = 0; k < x->n && x->type == MI_T_DOUBLE; k++) part |= x->v.d[k] != floor(x->v.d[k]);
  if (method != MULT && part)
    mi_warning("`counts` has values that are not whole numbers. This method uses each sample's total as its number of reads, so give it counts, "
               "not proportions.");
  if (bayes && n < 2)
    mi_input_error(NULL, NULL, "This method needs at least 2 samples: the prior of each sample is estimated from the others. Use `czm` for a single sample.");

  const mi_node *samples = mi_table_names(&f->counts, margin), *features = mi_table_names(&f->counts, 3 - margin);
  int    *sz   = (int *) mi_alloc((size_t) n + 1, sizeof(int)), *fn = (int *) mi_alloc((size_t) D + 1, sizeof(int));
  int    *at   = (int *) mi_alloc((size_t) (n > D ? n : D) + 1, sizeof(int)), m = 0;
  double *kept = (double *) mi_alloc((size_t) n + 1, sizeof(double));
  init_n_ptrs(10);
  ecomatrix_t *em = mi_table_matrix(&f->counts, margin);
  zero_counts(em, sz, fn);

  for (int i = 0; i < n; i++) if (sz[i] == D) at[m++] = i;
  if (m)
    mi_input_error("counts", NULL, "`counts` has %d sample%s with no non-zero values (%s): there is nothing to scale. Remove %s first.",
                   m, m == 1 ? "" : "s", mi_whose(at, m, samples), m == 1 ? "it" : "them");
  for (int j = 0; j < D && bayes; j++) if (!fn[j]) at[m++] = j;
  if (m)
    mi_input_error("counts", NULL, "`counts` has %d feature%s that %s zero in every sample (%s): nothing can be estimated for %s. Remove %s first.",
                   m, m == 1 ? "" : "s", m == 1 ? "is" : "are", mi_whose(at, m, features), m == 1 ? "it" : "them", m == 1 ? "it" : "them");
  if ((double) n * D > 1e8)
    mi_warning("The result is a dense %d x %d matrix (%.1f GB).", n, D, (double) n * D * 8 / 1e9); // # nocov

  mi_node *out = mi_matrix(NULL, margin == 1 ? n : D, margin == 1 ? D : n, NULL, NULL);
  mi_node *took;
  if (method == MULT) {
    const mi_node *delta = o ? o->delta : NULL;
    // (Its default leaves something of every sample.)
    if (!delta) took = mi_dbl(mult_default_delta(D));
    else {
      const double *v  = !mi_node_attr(delta, "dim") && mi_is_numeric(delta) ? mi_doubles(delta) : NULL;
      int           ok = v && delta->n;
      for (size_t k = 0; ok && k < delta->n; k++) ok = v[k] > 0 && v[k] < 1;
      if (!ok) mi_input_error("delta", NULL, "`delta` must be a proportion between 0 and 1 (exclusive): one value, or one per sample.");
      if (delta->n > 1) v = mi_doubles(mi_sample_values(f, "delta", samples ? samples->v.s : NULL, n, "`counts`"));
      took = mi_dbls(v, delta->n > 1 ? n : 1);
      if (delta->n > 1) mi_named(took, samples);
    }
    for (int i = 0; i < n; i++) if (1 - sz[i] * took->v.d[took->n > 1 ? i : 0] <= 0) at[m++] = i;
    if (m)
      mi_input_error("delta", NULL, "Multiplicative replacement created negative proportions (or zeros) in %d sample%s (%s): `delta` times a sample's number of "
                     "zeros must be below 1. Consider using a smaller `delta`.", m, m == 1 ? "" : "s", mi_whose(at, m, samples));
    replace_zeros_mult(em, margin, took->v.d, (int) took->n, out->v.d);
  }
  else {
    for (int j = 0; j < D && method == GBM; j++) if (fn[j] == 1) at[m++] = j;
    if (m)
      mi_input_error("counts", NULL, "`counts` has %d feature%s that %s non-zero in only one sample (%s). GBM cannot be computed for that sample: the "
                     "feature's prior there is zero, so the prior strength is infinite. Remove %s first (e.g. keep the features found in at least 2 "
                     "samples), or use `sq` or `bl`.", m, m == 1 ? "" : "s", m == 1 ? "is" : "are", mi_whose(at, m, features), m == 1 ? "it" : "them");
    took = mi_dbl(replace_zeros_cmult(em, margin, method == CZM ? 0 : method == BL ? 1 : method == SQ ? 2 : 3, o ? o->frac : 0.65, o ? o->threshold : 0.5,
                                      o ? o->adjust : 1, out->v.d, kept));
    for (int i = 0; i < n; i++) if (!(kept[i] > 0)) at[m++] = i;
    if (m)
      mi_input_error("frac", NULL, "Count zero multiplicative replacement created negative proportions (or zeros) in %d sample%s (%s): the values "
                     "imputed for %s zeros add up to 1 or more. Use a smaller `frac` or `threshold`.", m, m == 1 ? "" : "s", mi_whose(at, m, samples),
                     m == 1 ? "its" : "their");
  }
  free_all();

  if (samples || features) {
    mi_node *dn = mi_node_new(mi_result_pool(), MI_T_LIST, 2);
    if (samples)  dn->v.list[margin - 1] = mi_result_node(samples);
    if (features) dn->v.list[2 - margin] = mi_result_node(features);
    mi_set(out, "dimnames", dn);
  }
  double zeros = 0;
  for (int i = 0; i < n; i++) zeros += sz[i];
  mi_set(out, "method", mi_string(METHODS[method].id));
  mi_set(out, method == MULT ? "delta" : "n_adjusted", took);
  mi_set(out, "n_replaced", mi_dbl(zeros));
  return out;
}

mi_node *mi_norm_and (const mi_node *norm, const char *step) {
  size_t   n    = norm && norm->type == MI_T_STRING ? norm->n : 0;
  mi_node *done = mi_node_new(NULL, MI_T_STRING, n + 1);
  for (size_t k = 0; k < n; k++) done->v.s[k] = norm->v.s[k];
  done->v.s[n] = step;
  return done;
}

void mi_zeros_arg (mi_frame_t *f) {

  const mi_node *z = mi_frame_value(f, "zeros"), *pc = mi_frame_value(f, "pseudocount");
  if (!z || z->type == MI_T_NULL) return;
  if (z->type != MI_T_STRING || z->n != 1 || !z->v.s[0]) {
    const char *ids[N_METHODS];
    for (int k = 0; k < N_METHODS; k++) ids[k] = METHODS[k].id;
    mi_input_error("zeros", NULL, "`zeros` must be NULL or the name of a zero replacement method: %s.", comma_list(ids, N_METHODS));
  }
  int method = match_method(z->v.s[0]);
  if (pc && mi_given(f, "pseudocount") && !mi_is_auto(pc))
    mi_input_error("zeros", NULL, "`zeros` and `pseudocount` are alternative treatments of the zeros: give one of them.");

  mi_check_arg(f, "counts");
  mi_check_arg(f, "margin");
  mi_node       *x    = replaced(f, method, NULL);
  // (An object's record isn't its table's: native_record(), R/native_call.r.)
  const mi_node *info = mi_node_attr(mi_frame_value(f, "counts"), ".mieco");
  mi_set(x, ".mieco", mi_list(2, "kind", mi_string("table"), "norm", mi_norm_and(mi_node_get(info, "kind") ? mi_node_get(info, "norm") : NULL, "zeros")));
  mi_frame_replace(f, "counts", x);
  mi_frame_replace(f, "margin", mi_int(f->margin));
  f->prior_norm = mi_norm_and(f->prior_norm, "zeros");
}


//======================================================
// replace_zeros() and its methods.
//======================================================
static double fraction (const mi_frame_t *f, const char *arg, int one_ok, const char *why) {
  double v;
  const mi_node *x = mi_frame_value(f, arg);
  if (x && (!mi_one_number(x, &v) || !(v > 0 && (v < 1 || (one_ok && v == 1))))) mi_input_error(arg, NULL, "`%s` must be a single number %s.", arg, why);
  return x ? v : 0.5;
}

static mi_node *run_method (const mi_node *args, const char *fn, int method) {
  mi_frame_t f;
  options_t  o = { NULL, 0, 0, 0 };
  mi_frame_begin(&f, fn, args);
  if (method == MULT) {
    o.delta = mi_frame_value(&f, "delta");
    if (o.delta->type == MI_T_NULL) o.delta = NULL;
  }
  else {
    o.frac      = fraction(&f, "frac", 0, "between 0 and 1 (exclusive)");
    o.threshold = fraction(&f, "threshold", 1, "above 0 and at most 1");
    const mi_node *adjust = mi_frame_value(&f, "adjust");
    if (adjust->type != MI_T_LOGICAL || adjust->n != 1 || adjust->v.i[0] == MI_NA_INT) mi_input_error("adjust", NULL, "`adjust` must be TRUE or FALSE.");
    o.adjust = adjust->v.i[0];
  }
  mi_check_arg(&f, "counts");
  mi_step_gate(&f, "zeros", "zero replacement");
  mi_check_arg(&f, "margin");
  return mi_table_result(&f, replaced(&f, method, &o), "zeros");
}

static mi_node *run_mult (const mi_node *args) { return run_method(args, "replace_zeros_mult", MULT); }
static mi_node *run_czm  (const mi_node *args) { return run_method(args, "replace_zeros_czm",  CZM); }
static mi_node *run_gbm  (const mi_node *args) { return run_method(args, "replace_zeros_gbm",  GBM); }
static mi_node *run_sq   (const mi_node *args) { return run_method(args, "replace_zeros_sq",   SQ); }
static mi_node *run_bl   (const mi_node *args) { return run_method(args, "replace_zeros_bl",   BL); }

// The method's function, with the other arguments: its result, record and all.
static mi_node *run_replace (const mi_node *args) {
  const mi_node *names = mi_node_attr(args, "names");
  mi_node       *own   = mi_node_new(NULL, MI_T_LIST, args && args->n ? args->n : 0), *mine = mi_node_new(NULL, MI_T_LIST, own->n);
  size_t         n = 0, m = 0;
  for (size_t k = 0; k < own->n; k++) {
    const char *nm = names && names->v.s[k] ? names->v.s[k] : "";
    if (strcmp(nm, "method") != 0) mi_node_set(NULL, own, n++, nm, args->v.list[k]);
    if (strcmp(nm, "method") == 0 || strcmp(nm, "counts") == 0) mi_node_set(NULL, mine, m++, nm, args->v.list[k]);
  }
  own->n = n;
  mine->n = m;
  if (n) mi_node_attr(own, "names")->n = n;
  if (m) mi_node_attr(mine, "names")->n = m;
  mi_frame_t f;
  mi_frame_begin(&f, "replace_zeros", mine);
  const mi_node *x = mi_frame_value(&f, "method");
  if (!x)
    mi_input_error("method", NULL, "`method` is required: the zero replacement method, one of bl, czm, gbm, mult, sq. There is no default, because the choice affects "
                   "every downstream log ratio.");
  if (x->type != MI_T_STRING) mi_input_error("method", NULL, "`method` must be a character vector");
  if (x->n != 1)              mi_input_error("method", NULL, "`method` must be length 1");
  if (!x->v.s[0])             mi_input_error("method", NULL, "`method` must not be NA");
  return mi_call(mi_text("replace_zeros_%s", METHODS[match_method(x->v.s[0])].id), own, NULL);
}

#define COUNTS_MARGIN MI_ARG("counts"), MI_ARG_INT("margin", 1)
static const mi_arg_t ARGS_REPLACE[] = { MI_ARG("counts"), MI_ARG("method"), MI_ARG("..."), MI_ARGS_END };
static const mi_arg_t ARGS_MULT[]    = { COUNTS_MARGIN, MI_ARG_NULL("delta"), MI_ARGS_END };
static const mi_arg_t ARGS_BAYES[]   = { COUNTS_MARGIN, MI_ARG_DBL("frac", 0.65), MI_ARG_LGL("adjust", 1), MI_ARGS_END };
static const mi_arg_t ARGS_CZM[]     = { COUNTS_MARGIN, MI_ARG_DBL("frac", 0.65), MI_ARG_DBL("threshold", 0.5), MI_ARG_LGL("adjust", 1), MI_ARGS_END };

const mi_fn_t FNS_ZEROS[] = {
  { "replace_zeros",      run_replace, ARGS_REPLACE },
  { "replace_zeros_mult", run_mult,    ARGS_MULT },
  { "replace_zeros_czm",  run_czm,     ARGS_CZM },
  { "replace_zeros_gbm",  run_gbm,     ARGS_BAYES },
  { "replace_zeros_sq",   run_sq,      ARGS_BAYES },
  { "replace_zeros_bl",   run_bl,      ARGS_BAYES },
  { NULL, NULL, NULL }
};
