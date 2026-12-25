// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// `zeros`, an argument of the tests of features: the table with its zeros
// replaced, as replace_zeros() makes it, before the function's own steps
// (frame_data.h). Ported from mieco's own R code (MIT, the owner's):
// da_zeros(), R/da_test.r; match_zero_replacement(), zero_replacement_input()
// and cmult_replace(), R/replace_zeros.r. The kernels are replace_zeros.c's.

#include "frame_data.h"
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

static int cmp_text (const void *a, const void *b) {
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
  qsort(ids, (size_t) (n ? n : N_METHODS), sizeof(char *), cmp_text);
  if (n) mi_input_error("method", NULL, "`method = \"%s\"` matches multiple options: %s", given, comma_list(ids, n));
  mi_input_error("method", NULL, "`method = \"%s\"` does not match any option: %s", given, comma_list(ids, N_METHODS));
}

// The samples or features `at`, by name (`names`, or NULL) or number.
static const char *whose (const int *at, int n, const mi_node *names) {
  const char **s = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
  for (int k = 0; k < n; k++) s[k] = !names ? mi_text("%d", at[k] + 1) : names->v.s[at[k]] ? names->v.s[at[k]] : "NA";
  return mi_name_list(s, n);
}

// replace_zeros(counts, METHODS[method].id, margin = margin): the table, dense.
static mi_node *replaced (const mi_frame_t *f, int method) {

  // zero_replacement_input()
  mi_step_gate(f, "zeros", "zero replacement");
  mi_assert_numeric_counts(f);
  const mi_node *x = f->counts.values;
  int margin = f->margin, D = margin == 1 ? f->counts.n_cols : f->counts.n_rows, n = margin == 1 ? f->counts.n_rows : f->counts.n_cols;
  int finite = 1, negative = 0, part = 0, bayes = method != MULT && method != CZM;
  for (size_t k = 0; k < x->n; k++) {
    double v = x->type == MI_T_DOUBLE ? x->v.d[k] : x->v.i[k] == MI_NA_INT ? NAN : x->v.i[k];
    finite   &= mi_isfinite(v);
    negative |= v < 0;
    part     |= v != floor(v);
  }
  if (!finite)  mi_input_error("counts", NULL, "`counts` must not contain NA, NaN, or infinite values.");
  if (negative) mi_input_error("counts", NULL, "`counts` must not contain negative values.");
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
                   m, m == 1 ? "" : "s", whose(at, m, samples), m == 1 ? "it" : "them");
  for (int j = 0; j < D && bayes; j++) if (!fn[j]) at[m++] = j;
  if (m)
    mi_input_error("counts", NULL, "`counts` has %d feature%s that %s zero in every sample (%s): nothing can be estimated for %s. Remove %s first.",
                   m, m == 1 ? "" : "s", m == 1 ? "is" : "are", whose(at, m, features), m == 1 ? "it" : "them", m == 1 ? "it" : "them");
  if ((double) n * D > 1e8)
    mi_warning("The result is a dense %d x %d matrix (%.1f GB).", n, D, (double) n * D * 8 / 1e9); // # nocov

  mi_node *out = mi_matrix(NULL, margin == 1 ? n : D, margin == 1 ? D : n, NULL, NULL);
  if (method == MULT) {
    // (Its default `delta` leaves something of every sample.)
    double delta = mult_default_delta(D);
    replace_zeros_mult(em, margin, &delta, 1, out->v.d);
  }
  else {
    for (int j = 0; j < D && method == GBM; j++) if (fn[j] == 1) at[m++] = j;
    if (m)
      mi_input_error("counts", NULL, "`counts` has %d feature%s that %s non-zero in only one sample (%s). GBM cannot be computed for that sample: the "
                     "feature's prior there is zero, so the prior strength is infinite. Remove %s first (e.g. keep the features found in at least 2 "
                     "samples), or use `sq` or `bl`.", m, m == 1 ? "" : "s", m == 1 ? "is" : "are", whose(at, m, features), m == 1 ? "it" : "them");
    replace_zeros_cmult(em, margin, method == CZM ? 0 : method == BL ? 1 : method == SQ ? 2 : 3, 0.65, 0.5, 1, out->v.d, kept);
    for (int i = 0; i < n; i++) if (!(kept[i] > 0)) at[m++] = i;
    if (m)
      mi_input_error("frac", NULL, "Count zero multiplicative replacement created negative proportions (or zeros) in %d sample%s (%s): the values "
                     "imputed for %s zeros add up to 1 or more. Use a smaller `frac` or `threshold`.", m, m == 1 ? "" : "s", whose(at, m, samples),
                     m == 1 ? "its" : "their");
  }
  free_all();

  if (samples || features) {
    mi_node *dn = mi_node_new(mi_result_pool(), MI_T_LIST, 2);
    if (samples)  dn->v.list[margin - 1] = mi_result_node(samples);
    if (features) dn->v.list[2 - margin] = mi_result_node(features);
    mi_set(out, "dimnames", dn);
  }
  return out;
}

// What was done to a table, `norm`, and then its zeros' replacement.
static mi_node *and_zeros (const mi_node *norm) {
  size_t   n    = norm && norm->type == MI_T_STRING ? norm->n : 0;
  mi_node *done = mi_node_new(NULL, MI_T_STRING, n + 1);
  for (size_t k = 0; k < n; k++) done->v.s[k] = norm->v.s[k];
  done->v.s[n] = "zeros";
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
  mi_node       *x    = replaced(f, method);
  // (An object's record isn't its table's: native_record(), R/native_call.r.)
  const mi_node *info = mi_node_attr(mi_frame_value(f, "counts"), ".mieco");
  mi_set(x, ".mieco", mi_list(2, "kind", mi_string("table"), "norm", and_zeros(mi_node_get(info, "kind") ? mi_node_get(info, "norm") : NULL)));
  mi_frame_replace(f, "counts", x);
  mi_frame_replace(f, "margin", mi_int(f->margin));
  f->prior_norm = and_zeros(f->prior_norm);
}
