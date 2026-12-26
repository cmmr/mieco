// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The input of the tests of alpha diversity (alpha_input.h). Ported from
// mieco's own R code (MIT, the owner's): alpha_values(), alpha_group_input()
// and alpha_missing_warning(), R/alpha_tests.r.

#include "alpha_input.h"
#include "call.h"


//======================================================
// `x` (alpha_values()): n x m numbers, NaN where one is
// not finite.
//======================================================
void mi_alpha_values (const mi_frame_t *f, mi_alpha_x_t *v) {

  static const char *const BAD =
    "`x` must be a numeric vector with one value per sample, or a numeric matrix or data frame with a row per sample and a column per metric.";
  const mi_node *x = mi_frame_value(f, "x"), *dim = mi_node_attr(x, "dim"), *metrics = NULL;
  memset(v, 0, sizeof(*v));
  if (!x) mi_input_error("x", NULL, "%s", BAD);

  if (x->type == MI_T_LIST && mi_node_inherits(x, "data.frame")) {
    mi_data_t        d;
    mi_formula_err_t err;
    if (mi_data_read(x, &d, &err)) mi_formula_raise(&err); // # nocov
    int ok = x->n > 0;
    for (size_t j = 0; j < x->n && ok; j++) ok = mi_is_numeric(x->v.list[j]) && x->v.list[j]->n == (size_t) d.n;
    if (!ok) mi_input_error("x", NULL, "%s", BAD);
    v->n       = d.n;
    v->m       = (int) x->n;
    v->samples = d.rows;
    metrics    = mi_node_attr(x, "names");
    v->x       = (double *) mi_alloc((size_t) v->n * (size_t) v->m + 1, sizeof(double));
    for (int j = 0; j < v->m; j++) if (v->n) memcpy(v->x + (size_t) j * (size_t) v->n, mi_doubles(x->v.list[j]), (size_t) v->n * sizeof(double));
  }
  else if ((dim && dim->n != 2) || !mi_is_numeric(x)) mi_input_error("x", NULL, "%s", BAD);
  else {
    v->n = dim ? mi_int_of(dim, 0) : (int) x->n;
    v->m = dim ? mi_int_of(dim, 1) : 1;
    v->x = (double *) mi_alloc(x->n + 1, sizeof(double));
    if (x->n) memcpy(v->x, mi_doubles(x), x->n * sizeof(double));
    const mi_node *dn = dim ? mi_node_attr(x, "dimnames") : NULL, *rows = dim ? (dn ? dn->v.list[0] : NULL) : mi_node_attr(x, "names");
    if (rows && rows->type == MI_T_STRING) v->samples = rows->v.s;
    // The values of alpha_div() and the metrics name their metric; another
    // vector is named for its variable, which the binding knows.
    if (dim) metrics = dn && dn->v.list[1]->type == MI_T_STRING ? dn->v.list[1] : NULL;
    else {
      const mi_node *kind = mi_node_get(mi_node_attr(x, ".mieco"), "kind"), *label = mi_node_attr(x, ".label");
      int alpha = 0;
      for (size_t k = 0; kind && kind->type == MI_T_STRING && k < kind->n; k++) alpha |= kind->v.s[k] && strcmp(kind->v.s[k], "alpha") == 0;
      metrics = alpha ? mi_node_attr(x, "method") : label ? label : mi_node_string(NULL, "x");
    }
  }

  if (v->m < 1) mi_input_error("x", NULL, "`x` must have at least one metric (column).");
  if (v->n < 2) mi_input_error("x", NULL, "`x` must have at least two samples.");
  v->metrics = (const char **) mi_alloc((size_t) v->m + 1, sizeof(char *));
  for (int j = 0; j < v->m; j++) {
    const char *s = metrics && metrics->type == MI_T_STRING && (size_t) j < metrics->n ? metrics->v.s[j] : NULL;
    v->metrics[j] = s && *s ? s : mi_text("%d", j + 1);
  }
  if (v->samples) {
    int none = 0, twice = 0, *at;
    mi_match_names(v->samples, v->n, v->samples, v->n, &at);
    for (int i = 0; i < v->n; i++) { none += at[i] < 0; twice |= at[i] >= 0 && at[i] != i; }
    if (twice || none > 1) mi_input_error("x", NULL, "`x` has duplicate sample names.");
    if (none) v->samples = NULL;
  }
  for (size_t k = 0; k < (size_t) v->n * (size_t) v->m; k++) if (!mi_isfinite(v->x[k])) v->x[k] = NAN;
}


//======================================================
// The values and their groups (alpha_group_input()).
//======================================================
void mi_alpha_input (mi_frame_t *f, const char *extra, int categorical, mi_alpha_input_t *in) {

  static const char *const X[] = { "x", NULL };
  const char *const vars[] = { "groups", extra, NULL };
  mi_variable_t v;
  mi_check_arg(f, "cpus");
  mi_na_rule(f, X, vars, 0);
  mi_alpha_values(f, &in->x);
  mi_variable_read(f, "groups", in->x.samples, in->x.n, "`x`", &v);
  in->column = v.column;
  if (extra) mi_factor_read(mi_sample_values(f, extra, in->x.samples, in->x.n, "`x`"), extra, &in->extra);

  in->y = NULL;
  if (categorical) {
    mi_factor_read(v.values, "groups", &in->g);
    if (in->g.n_levels < 2) mi_input_error("groups", NULL, "`groups` must have at least two different values.");
  }
  else if (mi_is_numeric(v.values)) in->y = mi_doubles(v.values);
  else
    mi_input_error("groups", NULL, "`groups` must be numeric for a correlation; for categorical groups, use alpha_wilcoxon(), alpha_kruskal(), or alpha_lm().");

  mi_alpha_missing(&in->x);
}

// alpha_missing_warning()
void mi_alpha_missing (const mi_alpha_x_t *x) {
  for (int j = 0; j < x->m; j++) {
    int m = 0;
    for (int i = 0; i < x->n; i++) m += mi_isnan(x->x[(size_t) j * (size_t) x->n + (size_t) i]);
    if (m) mi_warning("Metric \"%s\": %d sample%s with a missing or non-finite value (NA, NaN, or Inf) %s left out of its test.",
                      x->metrics[j], m, m > 1 ? "s" : "", m > 1 ? "were" : "was");
  }
}

const char *mi_alpha_title (const char *name, const char *const *metrics, int m) {
  const char *names = "";
  for (int j = 0; j < m; j++) names = mi_text("%s%s%s", names, j ? ", " : "", mi_value_title(metrics[j]));
  return mi_title_of(name, names);
}
