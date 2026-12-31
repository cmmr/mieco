// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What mieco has, for a program that offers it: list_metrics(), list_norms(), the
// other listers of the wrappers' methods, list_methods(), list_wrappers(),
// list_gradients() and list_references(); and one method by any of its names,
// match_metric(), match_da_test() and the like. Ported from mieco's own R code (MIT, the
// owner's), those functions as they were on 2026-12-30 (the last ones, 2026-12-31).
//
// The rows are the schema's (MI_SCHEMA_ROWS), which are made of R's registries. A
// function is given by its name (`val = "func"`, and `func` of one method): a
// binding whose functions are values puts its own there, as R's does. Which method a
// name means is the wrappers' own question, and has one answer: mi_match_row() and
// what is beside it.

#include "call.h"
#include "dist_tests.h"   // dt_choice(), dt_pmatch()
#include "mi_schema.h"
#include "references.h"


//======================================================
// The rows of a registry, some of them.
//======================================================
typedef struct {
  const mi_node **row;
  int             n;
} rows_t;

static rows_t rows_from (mi_schema_t *s, const char *from) {
  rows_t r = { NULL, 0 };
  int    n = 0;
  while (MI_SCHEMA_ROWS[n].from) n++;
  r.row = (const mi_node **) mi_alloc((size_t) n + 1, sizeof(mi_node *));
  for (int k = 0; k < n; k++) if (strcmp(MI_SCHEMA_ROWS[k].from, from) == 0) r.row[r.n++] = mi_schema_row(s, from, MI_SCHEMA_ROWS[k].id);
  return r;
}

static const char *text_at (const mi_node *row, const char *name) {
  const mi_node *x = mi_node_get(row, name);
  return x && x->type == MI_T_STRING && x->n == 1 ? x->v.s[0] : NULL;
}

// Some columns of the registries are lists in the schema, and text here: "a, b".
static const char *separator (const char *column) {
  if (strcmp(column, "settings") == 0 || strcmp(column, "default_settings") == 0) return ", ";
  return strcmp(column, "colors") == 0 ? "," : NULL;
}

// The value of a row, as it is in the table.
static const mi_node *value_at (const mi_node *row, const char *column) {
  const mi_node *x   = mi_node_get(row, column);
  const char    *sep = separator(column);
  if (!sep) return x;
  mi_node  *out = mi_node_new(mi_result_pool(), MI_T_STRING, 1);
  mi_text_t t   = { NULL, 0, 0 };
  for (size_t k = 0; k < x->n; k++) {
    if (k) mi_text_adds(&t, sep);
    mi_text_adds(&t, x->v.s[k]);
  }
  out->v.s[0] = x->n ? mi_pool_string(mi_result_pool(), mi_text_end(&t)) : NULL;
  return out;
}

static mi_node *column_of (const rows_t *r, const char *column, int type) {
  mi_node *out = mi_node_new(mi_result_pool(), type, (size_t) r->n);
  for (int k = 0; k < r->n; k++) {
    const mi_node *x = value_at(r->row[k], column);
    if (type == MI_T_STRING)      out->v.s[k] = mi_pool_string(mi_result_pool(), x->v.s[0]);
    else if (type == MI_T_DOUBLE) out->v.d[k] = x->type == MI_T_DOUBLE ? x->v.d[0] : x->v.i[0];
    else                          out->v.i[k] = x->v.i[0];
  }
  return out;
}

// The columns that say how to offer a method (METHOD_INFO_COLS), and those that every
// lister has after them.
static const char INFO[] = " input continuous covariates blocked random cost draws cpus citation tier use_when ";
static const char LAST[] = " seed tree added ";
static const char MORE[] = " fn aliases needs ";   // The schema's own.

static int among (const char *words, const char *word) { return strstr(words, mi_text(" %s ", word)) != NULL; }

// The registry's own columns, in order: those before INFO.
static mi_names_t own_columns (const mi_node *row) {
  mi_names_t     out   = { NULL, 0, 0 };
  const mi_node *names = mi_node_attr(row, "names");
  for (size_t k = 0; k < names->n; k++) if (!among(INFO, names->v.s[k]) && !among(LAST, names->v.s[k]) && !among(MORE, names->v.s[k])) mi_names_add(&out, names->v.s[k]);
  return out;
}

static void add_words (mi_names_t *to, const char *words) {
  const char *w;
  for (int k = 0; (w = mi_word(words + 1, k)) != NULL; k++) mi_names_add(to, w);
}

// The rows as a table. `like`: a row, for the columns' types where there are none.
static mi_node *table_of (const rows_t *r, const mi_names_t *columns, const mi_node *like, const char *row_names) {
  mi_node *df = mi_df_new(r->n);
  for (int j = 0; j < columns->n; j++) {
    int type = separator(columns->s[j]) ? MI_T_STRING : MI_T_LOGICAL;
    // (A number is whole in some rows, and not in others.)
    const mi_node *x = mi_node_get(like, columns->s[j]);
    if (type != MI_T_STRING) type = x->type;
    for (int k = 0; k < r->n && !separator(columns->s[j]); k++) { x = mi_node_get(r->row[k], columns->s[j]); if (x->type > type) type = x->type; }
    mi_df_add(df, columns->s[j], column_of(r, columns->s[j], type));
  }
  if (row_names) mi_df_row_names(df, mi_labels(column_of(r, row_names, MI_T_STRING)));
  return df;
}


//======================================================
// The listers' arguments.
//======================================================

// match.arg() of c(NA, <words>), two of them: 0 for NA, else which of them, from 1.
static int or_na (mi_frame_t *f, const char *name, const char *words) {
  const mi_node *x = mi_frame_value(f, name);
  if (x->type == MI_T_NULL || !mi_given(f, name) || (mi_is_atomic(x) && x->n == 1 && mi_is_missing(x, 0))) return 0;
  // (The default itself, given.)
  size_t n = 0;
  while (mi_word(words, (int) n)) n++;
  if (x->type == MI_T_STRING && x->n == n + 1 && !x->v.s[0]) {
    size_t k = 1;
    while (k <= n && x->v.s[k] && strcmp(x->v.s[k], mi_word(words, (int) k - 1)) == 0) k++;
    if (k > n) return 0;
  }
  int k = dt_pmatch(x, mi_text("NA %s", words));
  if (k >= 0) return k;
  mi_input_error(name, NULL, "`%s` must be '%s', '%s' or NA.", name, mi_word(words, 0), mi_word(words, 1));
}

// `val`, and `nm`: the column that names what is listed, or NULL.
static const char *names_by (mi_frame_t *f, const char *val) {
  static const char *const BY[] = { NULL, "id", "name" };
  if (!mi_given(f, "nm")) return strcmp(val, "list") == 0 || strcmp(val, "func") == 0 ? "id" : NULL;
  return BY[or_na(f, "nm", "id name")];
}

static const char *val_of (mi_frame_t *f, const char *choices) { return mi_word(choices, dt_choice(f, "val", choices)); }

// The names of a function's arguments.
static mi_node *params_of (mi_schema_t *s, const char *fn) {
  const mi_arg_t *a = mi_fn_args(fn);
  size_t          n = 0;
  if (a) {
    while (a[n].name) n++;
    mi_node *out = mi_node_new(mi_result_pool(), MI_T_STRING, n);
    for (size_t k = 0; k < n; k++) out->v.s[k] = a[k].name;
    return out;
  }
  // (One that only R runs.)
  const mi_node *args = mi_node_get(mi_schema_entry(s, fn), "params");
  mi_node       *out  = mi_node_new(mi_result_pool(), MI_T_STRING, args->n);
  for (; n < args->n; n++) out->v.s[n] = mi_pool_string(mi_result_pool(), text_at(args->v.list[n], "name"));
  return out;
}

// One method as a list: the registry's own columns, the function and its arguments.
// METRICS_LIST: of list_metrics(), whose values in such a list are all text, and which has no
// `seed`, `tree` and `added`; METRIC: of match_metric(), where they are what they are.
// NORMS_LIST: a normalization, which is no function.
enum { PLAIN, METRICS_LIST, METRIC, NORMS_LIST };

static mi_node *one_method (mi_schema_t *s, const mi_node *row, const mi_names_t *own, int kind) {
  mi_pool    *pool = mi_result_pool();
  const char *fn   = text_at(row, "fn"), *w;
  size_t      m    = 0;
  mi_node    *one  = mi_node_new(pool, MI_T_LIST, (size_t) own->n + (kind == NORMS_LIST ? 0 : kind == PLAIN ? 5 : 2));
  for (int j = 0; j < own->n; j++) {
    const mi_node *x = value_at(row, own->s[j]);
    if (kind == METRICS_LIST && x->type == MI_T_LOGICAL) {
      mi_node *t = mi_node_new(pool, MI_T_STRING, 1);
      t->v.s[0] = x->v.i[0] == MI_NA_INT ? NULL : x->v.i[0] ? "TRUE" : "FALSE";
      x = t;
    }
    mi_node_set(pool, one, m++, own->s[j], mi_node_copy(pool, x));
  }
  if (kind != NORMS_LIST) {
    mi_node_set(pool, one, m++, "func",   mi_node_string(pool, fn));
    mi_node_set(pool, one, m++, "params", params_of(s, fn));
  }
  if (kind == PLAIN) for (int j = 0; (w = mi_word(LAST + 1, j)) != NULL; j++) mi_node_set(pool, one, m++, w, mi_node_copy(pool, mi_node_get(row, w)));
  return one;
}

// What a lister returns: the table, one column of it, the functions' names, or a list
// for each method.
static mi_node *listed (mi_schema_t *s, const rows_t *r, const mi_names_t *own, const mi_names_t *all, const mi_node *like, const char *val, const char *nm, int kind) {

  mi_pool *pool = mi_result_pool();
  if (strcmp(val, "data.frame") == 0) return table_of(r, all, like, nm);

  mi_node *out;
  if (strcmp(val, "func") == 0) {
    out = mi_node_new(pool, MI_T_LIST, (size_t) r->n);
    for (int k = 0; k < r->n; k++) out->v.list[k] = mi_node_string(pool, text_at(r->row[k], "fn"));
  }
  else if (strcmp(val, "list") == 0) {
    out = mi_node_new(pool, MI_T_LIST, (size_t) r->n);
    for (int k = 0; k < r->n; k++) out->v.list[k] = one_method(s, r->row[k], own, kind);
  }
  else {
    const mi_node *x = mi_node_get(like, val);
    out = column_of(r, val, x->type);
  }
  if (nm) mi_node_set_attr(pool, out, "names", column_of(r, nm, MI_T_STRING));
  return out;
}

// `groups`, of the tests: those that take variables of these kinds.
static void keep_groups (const mi_frame_t *f, rows_t *r) {
  const mi_node *x = mi_frame_value(f, "groups");
  if (x->type == MI_T_NULL) return;
  const char *const *want = mi_labels(x);
  mi_names_t         bad  = { NULL, 0, 0 };
  for (size_t k = 0; k < x->n; k++) if (!want[k] || !among(" categorical numeric ", want[k])) mi_names_add(&bad, want[k] ? want[k] : "NA");
  if (bad.n) {
    const char *all = bad.s[0];
    for (int k = 1; k < bad.n; k++) all = mi_text("%s, %s", all, bad.s[k]);
    mi_input_error(NULL, NULL, "Invalid value for `groups`: %s\nOptions are: NULL, categorical, numeric.", all);
  }
  int n = 0;
  for (int k = 0; k < r->n; k++) {
    int here = 0;
    for (size_t j = 0; j < x->n; j++) here |= among(mi_text(" %s ", text_at(r->row[k], "groups")), want[j]);
    if (here) r->row[n++] = r->row[k];
  }
  r->n = n;
}

// The wrappers' listers that have the columns of list_methods() as they are.
typedef struct { const char *fn, *from, *vals; } lister_t;
static const lister_t LISTERS[] = {
  { "list_alpha_tests",       "alpha_tests",       "data.frame list func id name design groups" },
  { "list_batch_corrections", "batch_corrections", "data.frame list func id name" },
  { "list_count_ords",        "count_ords",        "data.frame list func id name design" },
  { "list_da_tests",          "da_tests",          "data.frame list func id name design" },
  { "list_dist_ords",         "dist_ords",         "data.frame list func id name design" },
  { "list_dist_tests",        "dist_tests",        "data.frame list func id name design groups" },
  { "list_feature_assocs",    "feature_assocs",    "data.frame list func id name" },
  { "list_zero_replacements", "zero_replacements", "data.frame list func id name" }
};

static mi_node *list_these (const lister_t *l, const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, l->fn, args);
  const char    *val  = val_of(&f, l->vals), *nm = names_by(&f, val);
  mi_schema_t   *s    = mi_schema_open(NULL);
  rows_t         r    = rows_from(s, l->from);
  const mi_node *like = r.row[0];
  if (mi_frame_value(&f, "groups")) keep_groups(&f, &r);
  mi_names_t own = own_columns(like), all = own_columns(like);
  add_words(&all, INFO);
  add_words(&all, LAST);
  mi_node *out = listed(s, &r, &own, &all, like, val, nm, PLAIN);
  if (mi_node_inherits(out, "data.frame")) mi_df_built(out);
  return out;
}

static mi_node *run_alpha_tests       (const mi_node *args) { return list_these(&LISTERS[0], args); }
static mi_node *run_batch_corrections (const mi_node *args) { return list_these(&LISTERS[1], args); }
static mi_node *run_count_ords        (const mi_node *args) { return list_these(&LISTERS[2], args); }
static mi_node *run_da_tests          (const mi_node *args) { return list_these(&LISTERS[3], args); }
static mi_node *run_dist_ords         (const mi_node *args) { return list_these(&LISTERS[4], args); }
static mi_node *run_dist_tests        (const mi_node *args) { return list_these(&LISTERS[5], args); }
static mi_node *run_feature_assocs    (const mi_node *args) { return list_these(&LISTERS[6], args); }
static mi_node *run_zero_replacements (const mi_node *args) { return list_these(&LISTERS[7], args); }


//======================================================
// list_metrics()
//======================================================

// Those whose column is what the argument of that name says, when it says anything.
static void keep_flag (const mi_frame_t *f, const char *name, rows_t *r) {
  const mi_node *x = mi_frame_value(f, name);
  if (x->type == MI_T_NULL || (mi_is_atomic(x) && x->n == 1 && mi_is_missing(x, 0))) return;
  if (!mi_is_atomic(x) || x->n != 1) mi_input_error(name, NULL, "`%s` must be TRUE, FALSE or NULL.", name);
  double      v    = NAN;
  const char *text = mi_labels(x)[0];
  if (x->type == MI_T_LOGICAL) v = x->v.i[0];
  else if (!mi_one_number(x, &v)) v = strcmp(text, "TRUE") == 0 ? 1 : strcmp(text, "FALSE") == 0 ? 0 : NAN;
  if (v != 0 && v != 1) mi_input_error(NULL, NULL, "Invalid value for `%s`: %s\nOptions are: NULL, FALSE, TRUE.", name, text);
  int n = 0;
  for (int k = 0; k < r->n; k++) if (mi_node_get(r->row[k], name)->v.i[0] == (int) v) r->row[n++] = r->row[k];
  r->n = n;
}

static const char *div_of (mi_frame_t *f) {
  static const char *const DIVS[] = { NULL, "alpha", "beta" };
  return DIVS[or_na(f, "div", "alpha beta")];
}

static const char *const FLAGS[] = { "phylo", "weighted", "int_only", "true_metric" };

// The metrics of `div` (NULL: all) that the four arguments ask for, in the order of METRICS
// (R/metrics.r). `like`: one of them all.
static rows_t metric_rows (const mi_frame_t *f, mi_schema_t *s, const char *div, const mi_node **like) {
  const mi_node *known = mi_frame_metrics(), *id = mi_node_get(known, "id"), *of = mi_node_get(known, "div");
  rows_t         r     = { (const mi_node **) mi_alloc(id->n + 1, sizeof(mi_node *)), 0 };
  for (size_t k = 0; k < id->n; k++) if (!div || strcmp(div, of->v.s[k]) == 0) r.row[r.n++] = mi_schema_row(s, mi_text("metrics:%s", of->v.s[k]), id->v.s[k]);
  *like = r.row[0];
  for (int k = 0; k < 4; k++) keep_flag(f, FLAGS[k], &r);
  return r;
}

// Their columns: the names come before the ids.
static mi_names_t metric_columns (const mi_node *row) {
  mi_names_t own = { NULL, 0, 0 }, has = own_columns(row);
  mi_names_add(&own, "name");
  for (int k = 0; k < has.n; k++) if (strcmp(has.s[k], "design") != 0) mi_names_add(&own, has.s[k]);
  return own;
}

static mi_node *run_metrics (const mi_node *args) {

  mi_frame_t f;
  mi_frame_begin(&f, "list_metrics", args);
  const char    *div  = div_of(&f);
  const char    *val  = val_of(&f, "data.frame list func id name div phylo weighted int_only true_metric"), *nm = names_by(&f, val);
  mi_schema_t   *s    = mi_schema_open(NULL);

  const mi_node *like;
  rows_t         r   = metric_rows(&f, s, div, &like);
  mi_names_t     own = metric_columns(like), all = { NULL, 0, 0 };
  for (int k = 0; k < own.n; k++) mi_names_add(&all, own.s[k]);
  if (r.n) add_words(&all, INFO);
  return listed(s, &r, &own, &all, like, val, nm, METRICS_LIST);
}


//======================================================
// list_norms(), list_methods(), list_wrappers(),
// list_gradients()
//======================================================
static mi_node *run_norms (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "list_norms", args);
  const char    *val  = val_of(&f, "data.frame list id name"), *nm = names_by(&f, val);
  mi_schema_t   *s    = mi_schema_open(NULL);
  rows_t         r    = rows_from(s, "norms");
  const mi_node *like = r.row[0], *x = mi_frame_value(&f, "kind");
  if (x->type != MI_T_NULL) {
    const char *kind  = x->type == MI_T_STRING && x->n == 1 ? x->v.s[0] : NULL, *said = "";
    mi_names_t  kinds = { NULL, 0, 0 };
    int         n     = 0;
    for (int k = 0; k < r.n; k++) mi_names_add(&kinds, text_at(r.row[k], "kind"));
    for (int k = 0; k < kinds.n; k++) said = mi_text("%s%s\"%s\"", said, k ? ", " : "", kinds.s[k]);
    if (!kind || mi_names_find(&kinds, kind) < 0) mi_input_error("kind", NULL, "`kind` must be NULL or one of %s.", said);
    for (int k = 0; k < r.n; k++) if (strcmp(text_at(r.row[k], "kind"), kind) == 0) r.row[n++] = r.row[k];
    r.n = n;
  }
  mi_names_t own = own_columns(like), all = own_columns(like);
  add_words(&all, INFO);
  return listed(s, &r, &own, &all, like, val, nm, NORMS_LIST);
}

static mi_node *methods_table (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "list_methods", args);
  mi_schema_t   *s = mi_schema_open(NULL);
  const mi_node *x = mi_frame_value(&f, "wrapper");
  const char    *w = x && x->type == MI_T_STRING && x->n == 1 ? x->v.s[0] : NULL, *said = "";
  rows_t         r = rows_from(s, "wrappers");
  int            k = 0;
  if (!x) mi_error("argument \"wrapper\" is missing, with no default");   // (R's own words.)
  while (k < r.n && !(w && strcmp(text_at(r.row[k], "wrapper"), w) == 0)) k++;
  if (k == r.n) {
    for (k = 0; k < r.n; k++) said = mi_text("%s%s\"%s\"", said, k ? ", " : "", text_at(r.row[k], "wrapper"));
    mi_input_error("wrapper", NULL, "`wrapper` must be one of %s.", said);
  }
  for (int j = 0; j < (int) (sizeof(LISTERS) / sizeof(LISTERS[0])); j++) {
    if (strcmp(LISTERS[j].fn, text_at(r.row[k], "lister")) != 0) continue;
    r = rows_from(s, LISTERS[j].from);
    mi_names_t all = own_columns(r.row[0]);
    add_words(&all, INFO);
    add_words(&all, LAST);
    return table_of(&r, &all, r.row[0], NULL);
  }

  int norms = strcmp(w, "normalize") == 0, n = 0;
  r = rows_from(s, norms ? "norms" : strcmp(w, "alpha_div") == 0 ? "metrics:alpha" : "metrics:beta");
  mi_names_t own = own_columns(r.row[0]), all = { NULL, 0, 0 };
  if (!norms) {
    add_words(&own, INFO);
    add_words(&own, LAST);
    return table_of(&r, &own, r.row[0], NULL);
  }
  // (No norm is a method, and a norm no function: what every method has is said here.)
  for (k = 0; k < r.n; k++) if (strcmp(text_at(r.row[k], "id"), "none") != 0) r.row[n++] = r.row[k];
  r.n = n;
  mi_names_t info = { NULL, 0, 0 };
  add_words(&info, INFO);
  mi_node *df = mi_df_new(n);
  for (int j = 0; j < own.n; j++) {
    if (j == 2) {
      mi_node *design = mi_node_new(mi_result_pool(), MI_T_STRING, (size_t) n);
      for (k = 0; k < n; k++) design->v.s[k] = "none";
      mi_df_add(df, "design", design);
    }
    mi_names_add(&all, own.s[j]);
    mi_df_add(df, own.s[j], column_of(&r, own.s[j], mi_node_get(r.row[0], own.s[j])->type));
  }
  for (int j = 0; j < info.n; j++) mi_df_add(df, info.s[j], column_of(&r, info.s[j], mi_node_get(r.row[0], info.s[j])->type));
  mi_node *no = mi_node_new(mi_result_pool(), MI_T_LOGICAL, (size_t) n), *added = mi_node_new(mi_result_pool(), MI_T_STRING, (size_t) n);
  for (k = 0; k < n; k++) added->v.s[k] = "0.1.0";
  mi_df_add(df, "seed", no);
  mi_df_add(df, "tree", mi_node_copy(mi_result_pool(), no));
  mi_df_add(df, "added", added);
  return df;
}

static mi_node *run_methods (const mi_node *args) {
  mi_node *df = methods_table(args);
  mi_df_built(df);
  return df;
}

static mi_node *run_wrappers (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "list_wrappers", args);
  mi_schema_t *s   = mi_schema_open(NULL);
  rows_t       r   = rows_from(s, "wrappers");
  mi_names_t   all = { NULL, 0, 0 };
  add_words(&all, " wrapper input selector design result lister matcher ");
  mi_node *df = table_of(&r, &all, r.row[0], NULL);
  mi_df_built(df);
  return df;
}

static mi_node *run_gradients (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "list_gradients", args);
  mi_schema_t   *s    = mi_schema_open(NULL);
  rows_t         r    = rows_from(s, "gradients");
  const mi_node *like = r.row[0], *x = mi_frame_value(&f, "kind");
  if (x->type != MI_T_NULL) {
    int n = 0, bad = x->type != MI_T_STRING;
    for (size_t k = 0; !bad && k < x->n; k++) bad = !x->v.s[k] || !among(" sequential diverging ", x->v.s[k]);
    if (bad) mi_input_error("kind", NULL, "`kind` must be \"sequential\", \"diverging\", or NULL for both.");
    for (int k = 0; k < r.n; k++) {
      int here = 0;
      for (size_t j = 0; j < x->n; j++) here |= strcmp(text_at(r.row[k], "kind"), x->v.s[j]) == 0;
      if (here) r.row[n++] = r.row[k];
    }
    r.n = n;
  }
  mi_names_t all = own_columns(like);
  mi_node   *df  = table_of(&r, &all, like, NULL);
  if (x->type == MI_T_NULL) mi_df_built(df);
  return df;
}


//======================================================
// list_references()
//======================================================
static mi_node *run_references (const mi_node *args) {
  static const char *const COLUMNS[] = { "key", "authors", "year", "title", "source", "doi", "text" };
  mi_frame_t f;
  mi_frame_begin(&f, "list_references", args);
  const mi_node *x = mi_frame_value(&f, "keys");
  int            n = 0;
  if (x->type != MI_T_NULL) {
    int bad = x->type != MI_T_STRING;
    for (size_t k = 0; !bad && k < x->n; k++) bad = !x->v.s[k];
    if (bad) mi_input_error("keys", NULL, "`keys` must be reference keys, such as \"bray1957\".");
    mi_names_t lost = { NULL, 0, 0 };
    for (size_t k = 0; k < x->n; k++) if (!mi_reference(x->v.s[k])) mi_names_add(&lost, x->v.s[k]);
    const char *all = lost.n ? lost.s[0] : NULL;
    for (int k = 1; k < lost.n; k++) all = mi_text("%s, %s", all, lost.s[k]);
    if (all) mi_input_error("keys", NULL, "Unknown reference key: %s.", all);
    n = (int) x->n;
  }
  else while (MI_REFERENCES[n].key) n++;
  mi_pool *pool = mi_result_pool();
  mi_node *col[7], *df = mi_df_new(n);
  for (int j = 0; j < 7; j++) col[j] = mi_node_new(pool, j == 2 ? MI_T_INTEGER : MI_T_STRING, (size_t) n);
  for (int k = 0; k < n; k++) {
    const mi_reference_t *r = x->type != MI_T_NULL ? mi_reference(x->v.s[k]) : &MI_REFERENCES[k];
    mi_cited_t            c;
    mi_reference_read(r->text, &c);
    col[0]->v.s[k] = r->key;
    col[1]->v.s[k] = mi_pool_string(pool, c.authors);
    col[2]->v.i[k] = c.year;
    col[3]->v.s[k] = mi_pool_string(pool, c.title);
    col[4]->v.s[k] = mi_pool_string(pool, c.source);
    col[5]->v.s[k] = mi_pool_string(pool, c.doi);
    col[6]->v.s[k] = r->text;
  }
  for (int j = 0; j < 7; j++) mi_df_add(df, COLUMNS[j], col[j]);
  mi_df_built(df);
  return df;
}


//======================================================
// One method, by its id, its name, an alias or the start
// of one: match_metric(), match_da_test() and the like.
//======================================================

// The argument that names it. (Whether it is one text is for those that match to say.)
static const mi_node *named (const mi_frame_t *f, const char *arg) {
  const mi_node *x = mi_frame_value(f, arg);
  if (!x) mi_error("argument \"%s\" is missing, with no default", arg);   // (R's own words.)
  return x;
}

static const char *one_text (const mi_node *x, const char *arg) {
  if (x->type != MI_T_STRING) mi_input_error(arg, NULL, "`%s` must be a character vector", arg);
  if (x->n != 1)              mi_input_error(arg, NULL, "`%s` must be length 1", arg);
  if (!x->v.s[0])             mi_input_error(arg, NULL, "`%s` must not be NA", arg);
  return x->v.s[0];
}

static mi_names_t ids_of (const rows_t *r) {
  mi_names_t out = { NULL, 0, 0 };
  for (int k = 0; k < r->n; k++) mi_names_add(&out, text_at(r->row[k], "id"));
  return out;
}

static mi_node *method_of (const char *from, const char *id) {
  mi_schema_t   *s   = mi_schema_open(NULL);
  const mi_node *row = mi_schema_row(s, from, id);
  mi_names_t     own = own_columns(row);
  return one_method(s, row, &own, PLAIN);
}

static mi_node *run_match_alpha_test (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "match_alpha_test", args);
  return method_of("alpha_tests", mi_wrapped_test("alpha_test", named(&f, "test")));
}

static mi_node *run_match_da_test (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "match_da_test", args);
  return method_of("da_tests", mi_match_da_test(named(&f, "test")));
}

static mi_node *run_match_dist_test (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "match_dist_test", args);
  const mi_node *x = named(&f, "test");
  (void) one_text(x, "test");   // (Before what `groups` is.)
  rows_t r = rows_from(mi_schema_open(NULL), "dist_tests");
  keep_groups(&f, &r);
  mi_names_t of = ids_of(&r);
  return method_of("dist_tests", mi_match_dist_test(x, &of));
}

static mi_node *run_match_count_ord (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "match_count_ord", args);
  return method_of("count_ords", mi_match_ord(named(&f, "method"), 1));
}

static mi_node *run_match_dist_ord (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "match_dist_ord", args);
  return method_of("dist_ords", mi_match_ord(named(&f, "method"), 0));
}

static mi_node *run_match_feature_assoc (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "match_feature_assoc", args);
  return method_of("feature_assocs", mi_match_row(named(&f, "method"), "method", "FEATURE_ASSOCS", NULL));
}

static mi_node *run_match_batch_correction (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "match_batch_correction", args);
  return method_of("batch_corrections", mi_match_row(named(&f, "method"), "method", "BATCH_CORRECTIONS", NULL));
}

static mi_node *run_match_zero_replacement (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "match_zero_replacement", args);
  return method_of("zero_replacements", mi_zero_method(one_text(named(&f, "method"), "method"), 1));
}

static mi_node *run_match_metric (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "match_metric", args);
  const mi_node *x  = named(&f, "metric"), *like;
  mi_names_t     of = { NULL, 0, 0 };
  mi_schema_t   *s  = mi_schema_open(NULL);
  if (x->type == MI_T_STRING && x->n == 1) {   // (What `metric` is comes first.)
    const char *div = div_of(&f);
    int         any = 0;
    for (int k = 0; k < 4; k++) any |= mi_given(&f, FLAGS[k]);
    if (any) {
      rows_t r = metric_rows(&f, s, div, &like);
      of = ids_of(&r);
    }
    else {   // (Without reading every row: alpha_div() and beta_div() ask this in R.)
      const mi_node *known = mi_frame_metrics(), *id = mi_node_get(known, "id"), *is = mi_node_get(known, "div");
      for (size_t k = 0; k < id->n; k++) if (!div || strcmp(div, is->v.s[k]) == 0) mi_names_add(&of, id->v.s[k]);
    }
  }
  const char    *id  = mi_match_metric_of(x, &of);
  const mi_node *row = mi_schema_row(s, "metrics:alpha", id);
  if (!row) row = mi_schema_row(s, "metrics:beta", id);
  mi_names_t own = metric_columns(row);
  return one_method(s, row, &own, METRIC);
}

static mi_node *run_match_norm (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "match_norm", args);
  const char  *x = one_text(named(&f, "norm"), "norm"), **hits, *all = "";
  int          n = mi_schema_norms(x, &hits);
  mi_schema_t *s = mi_schema_open(NULL);
  if (n != 1) {
    if (!*mi_letters(x, strlen(x))) mi_input_error("norm", NULL, "`norm` must contain alphabetic characters");
    rows_t     r    = rows_from(s, "norms");
    mi_names_t each = ids_of(&r);
    for (int k = 0; k < (n ? n : each.n); k++) all = mi_text("%s%s%s", all, k ? ", " : "", n ? hits[k] : each.s[k]);
    mi_input_error("norm", NULL, n ? "`norm = \"%s\"` matches multiple options: %s" : "`norm = \"%s\"` does not match any option: %s", x, all);
  }
  const mi_node *row = mi_schema_row(s, "norms", hits[0]);
  mi_names_t     has = own_columns(row), own = { NULL, 0, 0 };
  for (int k = 0; k < has.n; k++) if (strcmp(has.s[k], "negative") != 0) mi_names_add(&own, has.s[k]);
  return one_method(s, row, &own, NORMS_LIST);
}


//======================================================
// By name.
//======================================================
#define VAL(words) MI_ARG_CHOICES("val", words)
#define NM         MI_ARG_OR_NA("nm", "id name")
static const mi_arg_t ARGS_NONE[]     = { MI_ARGS_END };
static const mi_arg_t ARGS_PLAIN[]    = { VAL("data.frame list func id name"), NM, MI_ARGS_END };
static const mi_arg_t ARGS_DESIGN[]   = { VAL("data.frame list func id name design"), NM, MI_ARGS_END };
static const mi_arg_t ARGS_GROUPS[]   = { VAL("data.frame list func id name design groups"), NM, MI_ARG_NULL("groups"), MI_ARGS_END };
static const mi_arg_t ARGS_METRICS[]  = {
  MI_ARG_OR_NA("div", "alpha beta"), VAL("data.frame list func id name div phylo weighted int_only true_metric"), NM,
  MI_ARG_NULL("phylo"), MI_ARG_NULL("weighted"), MI_ARG_NULL("int_only"), MI_ARG_NULL("true_metric"), MI_ARGS_END };
static const mi_arg_t ARGS_NORMS[]    = { VAL("data.frame list id name"), NM, MI_ARG_NULL("kind"), MI_ARGS_END };
static const mi_arg_t ARGS_METHODS[]  = { MI_ARG("wrapper"), MI_ARGS_END };
static const mi_arg_t ARGS_KIND[]     = { MI_ARG_NULL("kind"), MI_ARGS_END };
static const mi_arg_t ARGS_TEST[]     = { MI_ARG("test"), MI_ARGS_END };
static const mi_arg_t ARGS_TEST_OF[]  = { MI_ARG("test"), MI_ARG_NULL("groups"), MI_ARGS_END };
static const mi_arg_t ARGS_METHOD[]   = { MI_ARG("method"), MI_ARGS_END };
static const mi_arg_t ARGS_NORM[]     = { MI_ARG("norm"), MI_ARGS_END };
static const mi_arg_t ARGS_METRIC[]   = {
  MI_ARG("metric"), MI_ARG_NULL("div"), MI_ARG_NULL("phylo"), MI_ARG_NULL("weighted"), MI_ARG_NULL("int_only"), MI_ARG_NULL("true_metric"), MI_ARGS_END };
static const mi_arg_t ARGS_KEYS[]     = { MI_ARG_NULL("keys"), MI_ARGS_END };

const mi_fn_t FNS_REGISTRY[] = {
  { "list_alpha_tests",       run_alpha_tests,       ARGS_GROUPS },
  { "list_batch_corrections", run_batch_corrections, ARGS_PLAIN },
  { "list_count_ords",        run_count_ords,        ARGS_DESIGN },
  { "list_da_tests",          run_da_tests,          ARGS_DESIGN },
  { "list_dist_ords",         run_dist_ords,         ARGS_DESIGN },
  { "list_dist_tests",        run_dist_tests,        ARGS_GROUPS },
  { "list_feature_assocs",    run_feature_assocs,    ARGS_PLAIN },
  { "list_gradients",         run_gradients,         ARGS_KIND },
  { "list_methods",           run_methods,           ARGS_METHODS },
  { "list_metrics",           run_metrics,           ARGS_METRICS },
  { "list_norms",             run_norms,             ARGS_NORMS },
  { "list_references",        run_references,        ARGS_KEYS },
  { "list_wrappers",          run_wrappers,          ARGS_NONE },
  { "list_zero_replacements", run_zero_replacements, ARGS_PLAIN },
  { "match_alpha_test",       run_match_alpha_test,       ARGS_TEST },
  { "match_batch_correction", run_match_batch_correction, ARGS_METHOD },
  { "match_count_ord",        run_match_count_ord,        ARGS_METHOD },
  { "match_da_test",          run_match_da_test,          ARGS_TEST },
  { "match_dist_ord",         run_match_dist_ord,         ARGS_METHOD },
  { "match_dist_test",        run_match_dist_test,        ARGS_TEST_OF },
  { "match_feature_assoc",    run_match_feature_assoc,    ARGS_METHOD },
  { "match_metric",           run_match_metric,           ARGS_METRIC },
  { "match_norm",             run_match_norm,             ARGS_NORM },
  { "match_zero_replacement", run_match_zero_replacement, ARGS_METHOD },
  { NULL, NULL, NULL }
};
