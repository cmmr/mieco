// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// A result read again: alpha_table() and da_table(), the same columns of whatever
// test, and split_level(), one level's own result. Ported from mieco's own R code
// (MIT, the owner's), R/alpha_test.r, R/da_test.r and R/split.r as they were on
// 2026-12-30.

#include "call.h"
#include "frame_data.h"
#include "mi_schema.h"

static const mi_node *attr_of (const mi_node *x, const char *name) {
  const mi_node *a = mi_node_attr(x, name);
  return a && a->type != MI_T_NULL ? a : NULL;
}

static int is_kind (const mi_node *x, const char *name) {
  const mi_node *kind = mi_node_get(attr_of(x, ".mieco"), "kind");
  for (size_t k = 0; kind && kind->type == MI_T_STRING && k < kind->n; k++) if (kind->v.s[k] && strcmp(kind->v.s[k], name) == 0) return 1;
  return 0;
}

// nrow(), of row names in full or as R shortens them, c(NA, n) (those of head(x)).
static int rows_of (const mi_node *x) {
  const mi_node *r = mi_node_attr(x, "row.names");
  if (!r) return -1;
  return r->type == MI_T_INTEGER && r->n == 2 && r->v.i[0] == MI_NA_INT ? abs(r->v.i[1]) : (int) r->n;
}

// A column of a data frame, with a value for each row, or NULL.
static const mi_node *column (const mi_node *x, const char *name) {
  const mi_node *c = x && x->type == MI_T_LIST && name ? mi_node_get(x, name) : NULL;
  return c && c->type != MI_T_NULL && c->n == (size_t) rows_of(x) ? c : NULL;
}

// The first of `words` that is a column, or NULL.
static const char *first_of (const mi_node *x, const char *words) {
  const char *w;
  for (int k = 0; (w = mi_word(words, k)) != NULL; k++) if (column(x, w)) return w;
  return NULL;
}

static const mi_node *x_of (const mi_frame_t *f) {
  const mi_node *x = mi_frame_value(f, "x");
  if (!x) mi_error("argument \"x\" is missing, with no default");   // (R's own words.)
  return x;
}

// split_info()
static const mi_node *split_info (const mi_node *x) {
  const mi_node *info = attr_of(x, "split"), *levels = info && info->type == MI_T_LIST ? mi_node_get(info, "levels") : NULL;
  if (!levels || levels->type != MI_T_LIST || !levels->n || !mi_is_atomic(levels->v.list[0])) mi_input_error("x", NULL, "`x` has lost its `split` attribute: use the result as returned.");
  return info;
}

static const char *split_column (const mi_node *x) {
  const mi_node *c = mi_node_get(split_info(x), "column");
  return c && c->type == MI_T_STRING && c->n ? c->v.s[0] : NULL;
}

// The rows `at` of a column that has to be there, as text, and as numbers (missing ones
// where there is no such column).
MI_NORET static void lost (const char *name) { mi_input_error("x", NULL, "`x` has lost its column `%s`: use the result as returned.", name); }

static mi_node *texts (const mi_node *x, const char *name, const int *at, int n) {
  const mi_node *c   = column(x, name);
  mi_node       *out = mi_node_new(mi_result_pool(), MI_T_STRING, (size_t) n);
  if (!c || !mi_is_atomic(c)) lost(name);
  const char **s = mi_labels(c);
  for (int k = 0; k < n; k++) out->v.s[k] = mi_pool_string(mi_result_pool(), s[at[k]]);
  return out;
}

static mi_node *numbers (const mi_node *x, const char *name, const int *at, int n) {
  const mi_node *c   = column(x, name);
  const double  *v   = c ? mi_doubles(c) : NULL;
  mi_node       *out = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) n);
  if (c && !v && c->type != MI_T_LOGICAL) lost(name);
  for (int k = 0; k < n; k++) out->v.d[k] = v ? v[at[k]] : c && c->v.i[at[k]] != MI_NA_INT ? c->v.i[at[k]] : MI_NA_REAL;
  return out;
}

static int *every_row (int n) {
  int *at = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  for (int k = 0; k < n; k++) at[k] = k;
  return at;
}

static mi_node *string_or_na (const char *s) {
  mi_node *x = mi_node_new(mi_result_pool(), MI_T_STRING, 1);
  x->v.s[0] = mi_pool_string(mi_result_pool(), s);
  return x;
}

static void set_from (mi_node *df, const char *name, const mi_node *x) {
  const mi_node *a = attr_of(x, name);
  if (a) mi_set(df, name, mi_node_copy(mi_result_pool(), a));
}


//======================================================
// alpha_table()
//======================================================
static mi_node *run_alpha_table (const mi_node *args) {

  mi_frame_t f;
  mi_frame_begin(&f, "alpha_table", args);
  const mi_node *x = x_of(&f);
  if (!is_kind(x, "alpha_test") || !mi_node_inherits(x, "data.frame") || rows_of(x) < 0) mi_input_error("x", NULL, "`x` must be a result of alpha_test() or of one of its tests.");
  int         n    = rows_of(x), *at = every_row(n);
  const char *eff  = first_of(x, "median_diff diff epsilon_squared estimate");
  const char *stat = first_of(x, "w v t h f statistic chisq z lrt");
  const char *what = column(x, "term") ? "term" : column(x, "pattern") ? "pattern" : NULL;

  mi_node *comparison = mi_node_new(mi_result_pool(), MI_T_STRING, (size_t) n);
  if (column(x, "group1") && column(x, "group2")) {
    const char **a = mi_labels(column(x, "group1")), **b = mi_labels(column(x, "group2"));
    for (int k = 0; k < n; k++) comparison->v.s[k] = mi_pool_string(mi_result_pool(), mi_text("%s vs %s", a[k] ? a[k] : "NA", b[k] ? b[k] : "NA"));
  }
  else if (what) comparison = texts(x, what, at, n);

  mi_node *df = mi_df_new(n);
  if (is_kind(x, "split")) {   // Which level each row is of.
    const char *by = split_column(x);
    if (!column(x, by)) lost(by ? by : "split");
    mi_df_add(df, by, mi_take(column(x, by), at, n));
    // (The rows keep the names that the user's choice of them left: 2, 5.)
    const mi_node *rows = mi_node_attr(x, "row.names");
    if (rows->type == MI_T_STRING || (rows->type == MI_T_INTEGER && n && (int) rows->n == n && (rows->v.i[0] != 1 || rows->v.i[n - 1] != n)))
      mi_node_set_attr(mi_result_pool(), df, "row.names", mi_node_copy(mi_result_pool(), rows));
  }
  mi_df_add(df, "metric",     texts(x, "metric", at, n));
  mi_df_add(df, "comparison", comparison);
  mi_df_add(df, "effect",     numbers(x, eff, at, n));
  mi_df_add(df, "statistic",  numbers(x, stat, at, n));
  mi_df_add(df, "p_value",    numbers(x, "p_value", at, n));
  mi_df_add(df, "p_adjusted", numbers(x, "p_adjusted", at, n));
  mi_df_built(df);
  set_from(df, "method", x);
  mi_set(df, "effect_name",    string_or_na(eff));
  mi_set(df, "statistic_name", string_or_na(stat));
  set_from(df, "p_value_bound", x);
  return df;
}


//======================================================
// da_table()
//======================================================
static mi_node *run_da_table (const mi_node *args) {

  mi_frame_t f;
  mi_frame_begin(&f, "da_table", args);
  const mi_node *x = x_of(&f);
  if (!is_kind(x, "da") || !mi_node_inherits(x, "data.frame") || rows_of(x) < 0) {
    // da_lm()'s pairs and means: already one table each, with no covariate per row.
    if (mi_node_inherits(x, "data.frame") && column(x, "feature") && first_of(x, "group1 group estimate") && column(x, "p_adjusted") && column(x, "reject"))
      mi_input_error("x", NULL, "`x` looks like the `pairwise` or `means` attribute of a da_lm() result: da_table() reads the main table of a result, and these "
                     "tables are already one table each (`feature`, the pair or mean, `estimate`, `p_value`, `p_adjusted`, `reject`).");
    mi_input_error("x", NULL, "`x` must be a result of da_test() or of one of its methods.");
  }

  const mi_node *method = attr_of(x, "method"), *by = attr_of(x, "by");
  const char    *id     = mi_match_da_test(method ? method : mi_node_null(NULL));
  const mi_node *row    = mi_schema_row(mi_schema_open(NULL), "da_tests", id);
  // da_ftests(): da_lm()'s tests of whole terms, whose statistic has no direction.
  int            terms  = strcmp(id, "da_lm") == 0 && by && by->type == MI_T_STRING && !(by->n == 1 && by->v.s[0] && strcmp(by->v.s[0], "onedf") == 0);
  const char    *eff    = terms ? first_of(x, "lrt chisq f") : mi_node_get(row, "effect")->v.s[0], *base = mi_node_get(row, "base")->v.s[0];
  const char    *what   = terms ? "term" : "covariate";

  int           all = rows_of(x), *at = every_row(all), n = 0;
  const char  **cov = column(x, what) ? mi_labels(column(x, what)) : NULL;
  for (int k = 0; k < all; k++) if (!cov || !cov[k] || strcmp(cov[k], "(Intercept)") != 0) at[n++] = k;

  mi_node    *df = mi_df_new(n);
  const char *sp = is_kind(x, "split") ? split_column(x) : NULL;
  if (is_kind(x, "split")) {
    if (!column(x, sp)) lost(sp ? sp : "split");
    mi_df_add(df, sp, mi_take(column(x, sp), at, n));
  }
  const mi_node *reject = column(x, "reject");
  if (!reject || reject->type != MI_T_LOGICAL) lost("reject");
  mi_node *decided = mi_node_new(mi_result_pool(), MI_T_LOGICAL, (size_t) n);
  for (int k = 0; k < n; k++) decided->v.i[k] = reject->v.i[at[k]];
  mi_df_add(df, "feature",    texts(x, "feature", at, n));
  mi_df_add(df, "covariate",  cov ? texts(x, what, at, n) : mi_node_new(mi_result_pool(), MI_T_STRING, (size_t) n));
  mi_df_add(df, "effect",     numbers(x, eff, at, n));
  mi_df_add(df, "p_value",    numbers(x, "p_value", at, n));
  mi_df_add(df, "p_adjusted", numbers(x, "p_adjusted", at, n));
  mi_df_add(df, "reject",     decided);
  if (sp) {   // ... and why a level wasn't tested.
    if (column(x, "reason")) mi_df_add(df, "reason", texts(x, "reason", at, n));
  }
  mi_df_built(df);
  if (sp) mi_set(df, "split", mi_string(sp));

  set_from(df, "method", x);
  mi_set(df, "effect_name", string_or_na(eff));
  if (!terms && attr_of(x, "log_base")) set_from(df, "log_base", x);
  else {
    mi_node *b = mi_node_double(mi_result_pool(), MI_NA_REAL);
    if (!terms && base) b->v.d[0] = strcmp(base, "e") == 0 ? 2.718281828459045 : strcmp(base, "2") == 0 ? 2 : MI_NA_REAL;
    mi_set(df, "log_base", b);
  }
  set_from(df, "alpha", x);
  set_from(df, "p_adjust", x);
  return df;
}


//======================================================
// split_level(). A binding that has the levels' results
// as objects of its own asks for the level's name alone,
// by the attribute `.which` of the arguments.
//======================================================
static mi_node *run_split_level (const mi_node *args) {

  mi_frame_t f;
  mi_frame_begin(&f, "split_level", args);
  const mi_node *x = x_of(&f), *v = mi_frame_value(&f, "level");
  if (!is_kind(x, "split")) mi_input_error("x", NULL, "`x` was not made with `split`: it has no levels to choose from.");
  const mi_node *info = split_info(x), *levels = mi_node_get(info, "levels"), *by = mi_node_get(info, "by"), *why = mi_node_get(levels, "reason"), *tested = mi_node_get(levels, "tested");
  const char   **names = mi_labels(levels->v.list[0]);
  int            n = (int) levels->v.list[0]->n, at = -1;
  if (!v) mi_error("argument \"level\" is missing, with no default");   // (R's own words.)
  if (by && by->type != MI_T_STRING) by = NULL;

  // split_pick(): by name, or by number when no level has that name.
  double k;
  if (mi_is_atomic(v) && v->n == 1 && !mi_is_missing(v, 0)) {
    const char *name = mi_labels(v)[0];
    for (int j = 0; j < n && at < 0; j++) if (name && names[j] && strcmp(names[j], name) == 0) at = j;
    if (at < 0 && mi_one_number(v, &k) && k >= 1 && k <= n && k == floor(k)) at = (int) k - 1;
  }
  if (at < 0) {
    const char *of = by ? by->v.s[0] : "split", *all = "";
    for (int j = 0; j < n && j < 10; j++) all = mi_text("%s%s'%s'", all, j ? ", " : "", names[j] ? names[j] : "NA");
    if (n > 10) all = mi_text("%s, and %d more", all, n - 10);
    mi_input_error("level", NULL, "`level` must be a level of %s (%s), by name or by number.", mi_name_list(&of, 1), all);
  }
  if (!tested || tested->type != MI_T_LOGICAL || (int) tested->n != n || tested->v.i[at] != 1) {
    const mi_node *adjust = mi_node_get(info, "p_adjust");
    const char    *reason = why && why->type == MI_T_STRING && (int) why->n == n ? why->v.s[at] : NULL;
    mi_input_error("level", NULL, "Level '%s' of %s has no result%s. %s", names[at], by ? mi_text("'%s'", by->v.s[0]) : "`split`",
                   adjust && adjust->type != MI_T_NULL ? ": it could not be tested" : "", reason ? reason : "NA");
  }
  if (mi_node_attr(args, ".which")) return mi_string(names[at]);
  const mi_node *fit = mi_node_get(attr_of(x, "fits"), names[at]);
  if (!fit) mi_input_error("x", NULL, "`x` has lost its `fits` attribute: use the result as returned.");
  return mi_result_node(fit);
}


static const mi_arg_t ARGS_X[]     = { MI_ARG("x"), MI_ARGS_END };
static const mi_arg_t ARGS_LEVEL[] = { MI_ARG("x"), MI_ARG("level"), MI_ARGS_END };

const mi_fn_t FNS_REREAD[] = {
  { "alpha_table", run_alpha_table, ARGS_X },
  { "da_table",    run_da_table,    ARGS_X },
  { "split_level", run_split_level, ARGS_LEVEL },
  { NULL, NULL, NULL }
};
