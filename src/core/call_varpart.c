// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Variance partitioning by name (plans/core_call.md): varpart(),
// varpart_hierarchical(), vif() and forward_select(). Ported from mieco's own R code (MIT, the
// owner's): R/varpart.r, R/varpart_hierarchical.r, R/vif.r, R/forward_select.r, and perm_matrix(),
// R/design.r. The numbers are varpart.c's, dbrda.c's and cca.c's.

#include "frame_data.h"
#include "dist_tests.h"
#include "permanova.h"
#include "varpart.h"
#include "pca.h"
#include "cca.h"
#include "dbrda.h"
#include "stats.h"
#include "call.h"

#include <float.h>

static const char *const BASE[] = { "data.frame", NULL };

static double *dbls (size_t n) { return (double *) mi_alloc(n + 1, sizeof(double)); }
static int    *ints (size_t n) { return (int *)    mi_alloc(n + 1, sizeof(int)); }

// Numbers for the result, whose NA stays NA.
static mi_node *raw (const double *v, int n) { return mi_node_copy(mi_result_pool(), mi_node_wrap(NULL, MI_T_DOUBLE, v, (size_t) n)); }

static int is_matrix (const mi_node *x) { const mi_node *dim = mi_node_attr(x, "dim"); return dim && dim->n == 2; }
static int is_null   (const mi_node *x) { return !x || x->type == MI_T_NULL; }


//======================================================
// The community (varpart_response()): distances, a count
// table, or one for CCA.
//======================================================
enum { RDA, DBRDA, CCA };
static const char *const KINDS[] = { "rda", "dbrda", "cca" };

typedef struct {
  int                kind, n;
  const char *const *labels;     // Or NULL.
  const double      *dm;
  mi_frame_t         f;          // Of a table: `counts`, `margin`, `norm`, `pseudocount`, checked.
} response_t;

static void read_response (mi_frame_t *f, const mi_node *x, const mi_node *margin, int chisquare, response_t *y) {

  static const mi_arg_t TABLE[] = { MI_ARG("counts"), MI_ARG("norm"), MI_ARG("pseudocount"), MI_ARG("margin"), MI_ARGS_END };
  const mi_node *norm = mi_frame_value(f, "norm");
  memset(y, 0, sizeof(*y));
  if (!x) mi_error("argument \"x\" is missing, with no default");
  if (x->type == MI_T_FORMULA)
    mi_input_error("x", NULL, "`x` must be a dist object or a count table, not a formula. Give the sets of explanatory variables after it.");
  if (mi_node_inherits(x, "dist")) {
    if (chisquare) mi_input_error("chisquare", NULL, "`chisquare = TRUE` needs a count table, not distances.");
    if (norm->type != MI_T_STRING || norm->n != 1 || norm->n_attr || !norm->v.s[0] || strcmp(norm->v.s[0], "none") != 0)
      mi_input_error("norm", NULL, "`norm` applies to a count table, not distances.");
    mi_distances_t d;
    mi_dist_read(x, "dm", &d);
    y->kind   = DBRDA;
    y->n      = d.n;
    y->labels = d.labels;
    y->dm     = d.dm;
    return;
  }

  y->f        = *f;
  y->f.table  = TABLE;
  y->f.n_args = 4;
  const mi_node *value[] = { x, norm, mi_frame_value(f, "pseudocount"), margin };
  memcpy(y->f.value, value, sizeof(value));
  for (int k = 0; k < 4; k++) mi_check_arg(&y->f, TABLE[k].name);
  if (chisquare && y->f.norm != NORM_NONE)
    mi_input_error("norm", NULL, "With `chisquare = TRUE`, `norm` must be 'none': CCA analyzes the counts themselves.");
  y->kind = chisquare ? CCA : RDA;
  y->n    = y->f.margin == 1 ? y->f.counts.n_rows : y->f.counts.n_cols;
  const mi_node *names = mi_table_names(&y->f.counts, y->f.margin);
  y->labels = names ? names->v.s : NULL;
}


//======================================================
// The sets of explanatory variables.
//======================================================

// ... or parts, of varpart_hierarchical()'s one set (varpart_split()).
typedef struct {
  int             k;
  const mi_node **set;
  const char    **name, **label;
} sets_t;

static sets_t sets_new (int k) {
  sets_t s = { k, (const mi_node **) mi_alloc((size_t) k + 1, sizeof(mi_node *)), (const char **) mi_alloc((size_t) k + 1, sizeof(char *)),
               (const char **) mi_alloc((size_t) k + 1, sizeof(char *)) };
  return s;
}

static mi_node *formula_node (const char *text) {
  mi_node *x = mi_node_string(NULL, text);
  x->type = MI_T_FORMULA;
  return x;
}

static const char *one_line (const char *s) {
  char *t = (char *) mi_text("%s", s);
  for (char *c = t; *c; c++) if (*c == '\n') *c = ' ';
  return t;
}

static int is_two_sided (const char *text) {
  mi_formula_t     fo;
  mi_formula_err_t err = { 0 };
  return !mi_formula_parse(one_line(text), &fo, &err) && fo.lhs;
}

// The columns of a table, for a formula's text; or NULL.
static const mi_node *table_of (const mi_node *data) {
  mi_data_t        d;
  mi_formula_err_t err = { 0 };
  if (is_null(data) || !(mi_node_inherits(data, "data.frame") || is_matrix(data)) || mi_data_read(data, &d, &err)) return NULL;
  return d.node;
}

// `sets`: a list of column names, or of formulas (varpart_sets()).
static sets_t given_sets (const mi_node *x, const mi_node *data) {

  const mi_node *names = mi_node_attr(x, "names");
  if (x->type != MI_T_LIST || mi_node_inherits(x, "data.frame"))
    mi_input_error("sets", NULL, "`sets` must be a named list of sets of column names, such as list(env = c(\"ph\", \"temp\"), space = c(\"x\", \"y\")).");
  int ok = names && names->type == MI_T_STRING;
  for (size_t k = 0; ok && k < x->n; k++) ok = names->v.s[k] && *names->v.s[k];
  if (!ok) mi_input_error("sets", NULL, "`sets` must name every set.");
  sets_t s = sets_new((int) x->n);
  for (int k = 0; k < s.k; k++) {
    const mi_node *v = x->v.list[k];
    s.name[k] = names->v.s[k];
    if (v->type == MI_T_FORMULA) s.set[k] = v;
    else if (v->type == MI_T_STRING && v->n == 1 && v->v.s[0] && strchr(v->v.s[0], '~')) {
      mi_formula_t     fo;
      mi_formula_err_t err = { 0 };
      if (mi_formula_parse(v->v.s[0], &fo, &err))
        mi_input_error("sets", NULL, "`sets` must hold column names of `data` or formulas.%s", mi_backtick_hint(v->v.s[0], data, ""));
      s.set[k] = formula_node(mi_formula_text(&fo));
    }
    else {
      ok = v->type == MI_T_STRING && v->n;
      const char *all = "";
      for (size_t j = 0; ok && j < v->n; j++) {
        ok = v->v.s[j] && *v->v.s[j];
        if (ok) all = mi_text("%s%s%s", all, j ? " + " : "", mi_name_code(v->v.s[j]));
      }
      if (!ok) mi_input_error("sets", NULL, "`sets` must hold column names of `data` (or one-sided formulas).");
      s.set[k] = formula_node(mi_text("~%s", all));
    }
    s.label[k] = one_line(s.set[k]->v.s[0]);
  }
  return s;
}

// Those in place of R's `...`, whose text the binding gives as `.label`.
static sets_t other_sets (const mi_node *dots) {
  sets_t         s     = sets_new(dots ? (int) dots->n : 0);
  const mi_node *names = mi_node_attr(dots, "names");
  for (int k = 0; k < s.k; k++) {
    const mi_node *label = mi_node_attr(dots->v.list[k], ".label");
    s.set[k]   = dots->v.list[k];
    s.name[k]  = names && names->v.s[k] && *names->v.s[k] ? names->v.s[k] : mi_text("X%d", k + 1);
    s.label[k] = label ? label->v.s[0] : s.set[k]->type == MI_T_FORMULA ? one_line(s.set[k]->v.s[0]) : s.set[k]->type == MI_T_NULL ? "NULL" : s.name[k];
  }
  return s;
}

// The terms of a formula, or 0 when it can't be read (formula_model_or_null()).
static int read_terms (const char *text, const mi_node *data, mi_terms_t *t) {
  mi_formula_t      fo;
  mi_formula_opts_t own;
  mi_formula_err_t  err = { 0 };
  mi_formula_own(&own, NULL, 0);
  return !mi_formula_read(one_line(text), data, "", &fo, &err) && !mi_formula_terms(&fo, data, &own, t, &err);
}

static mi_node *append (mi_node *list, const char *name, mi_node *value) {
  mi_pool *pool = mi_result_pool();
  size_t   n    = list ? list->n : 0;
  mi_node *out  = mi_node_new(pool, MI_T_LIST, n + 1);
  for (size_t k = 0; k < n; k++) mi_node_set(pool, out, k, mi_data_name(list, (int) k), list->v.list[k]);
  mi_node_set(pool, out, n, name, value);
  return out;
}

// Whether the history has `name` as a set: the names in `...`, which
// mi_frame_begin() recorded one by one, are then in `sets`.
static int is_set (const mi_frame_t *f, const mi_node *given, const char *name) {
  if (strcmp(name, "sets") == 0) return 1;
  for (size_t k = 0; f->dots && !given && k < f->dots->n; k++) if (strcmp(mi_node_attr(f->dots, "names")->v.s[k], name) == 0) return 1;
  return 0;
}

// The history's record (varpart_record(), mieco_step_record()): `sets` as given;
// else the formulas in `...`, as `sets` would give them; else that there were
// some.
static void record_sets (mi_frame_t *f, const mi_node *given, const sets_t *s, const mi_node *data) {

  mi_pool *pool = mi_result_pool();
  mi_node *val  = NULL, *kept = NULL;

  int all = s->k > 0;
  for (int k = 0; k < s->k && !given; k++) all = all && s->set[k]->type == MI_T_FORMULA && !is_two_sided(s->set[k]->v.s[0]);
  if (given || all) {
    val = mi_node_new(pool, MI_T_LIST, (size_t) s->k);
    for (int k = 0; k < s->k; k++) {
      const mi_node *x = given ? given->v.list[k] : s->set[k];
      mi_node       *v = NULL;
      mi_terms_t     t;
      if (x->type != MI_T_FORMULA) v = mi_strings(x->v.s, (int) x->n);
      // (By its columns' names, when it is a sum of them.)
      else if (!given && read_terms(x->v.s[0], NULL, &t) && t.n_terms && t.intercept) {
        v = mi_node_new(pool, MI_T_STRING, (size_t) t.n_terms);
        for (int j = 0; v && j < t.n_terms; j++) {
          const char *nm = mi_label_column(t.terms[j].label);
          if (strcmp(mi_name_code(nm), t.terms[j].label) != 0 || !data || !mi_data_column(data, nm)) v = NULL;
          else v->v.s[j] = mi_pool_string(pool, nm);
        }
      }
      if (!v) v = mi_string(one_line(x->v.s[0]));
      mi_node_set(pool, val, (size_t) k, s->name[k], v);
    }
  }
  for (size_t k = 0; f->kept && k < f->kept->n; k++)
    if (!is_set(f, given, mi_data_name(f->kept, (int) k))) kept = append(kept, mi_data_name(f->kept, (int) k), f->kept->v.list[k]);
  f->kept      = val ? append(kept, "sets", val) : kept;
  f->kept_last = 0;
  mi_names_t omit = { NULL, 0, 0 };
  for (size_t k = 0; f->omitted && k < f->omitted->n; k++) if (!is_set(f, given, f->omitted->v.s[k])) mi_names_add(&omit, f->omitted->v.s[k]);
  if (!val) mi_names_add(&omit, "sets");
  f->omitted = omit.n ? mi_strings(omit.s, omit.n) : NULL;
}

// One set of several terms or columns as a set of each. 0 when it has one.
static int split_set (sets_t *s, const mi_node *data) {

  const mi_node *x = s->set[0], *dim = mi_node_attr(x, "dim");
  sets_t         out;
  if (x->type == MI_T_FORMULA) {
    mi_terms_t t;
    if (is_two_sided(x->v.s[0])) mi_input_error(NULL, NULL, "Set %s must be a one-sided formula, such as `~ ph + temp`.", mi_name_list(s->name, 1));
    if (!read_terms(x->v.s[0], mi_node_inherits(data, "data.frame") ? data : NULL, &t) || t.n_terms < 2) return 0;
    out = sets_new(t.n_terms);
    for (int k = 0; k < out.k; k++) {
      out.set[k]   = formula_node(mi_text("~%s", t.terms[k].label));
      out.name[k]  = mi_label_column(t.terms[k].label);
      out.label[k] = mi_text("~ %s", t.terms[k].label);
    }
  }
  else {
    int            df    = mi_node_inherits(x, "data.frame");
    const mi_node *names = df ? mi_node_attr(x, "names") : mi_node_attr(x, "dimnames");
    if (!df && !is_matrix(x)) return 0;
    if (!df) names = names && names->type == MI_T_LIST && names->n == 2 && names->v.list[1]->type == MI_T_STRING ? names->v.list[1] : NULL;
    out = sets_new(df ? (int) x->n : mi_int_of(dim, 1));
    if (out.k < 2) return 0;
    for (int k = 0; k < out.k; k++) {
      const char *nm = names ? names->v.s[k] : NULL;
      out.name[k]    = out.label[k] = nm && *nm ? nm : mi_text("%s.%d", s->name[0], k + 1);
      if (!df) { out.set[k] = mi_take_rows(x, &k, 1, 2); continue; }
      mi_node *one = mi_df_new(mi_df_rows(x));
      mi_node_set_attr(mi_result_pool(), one, "row.names", mi_node_attr(x, "row.names"));
      one->v.list = x->v.list + k;
      one->n      = 1;
      mi_node_set_attr(mi_result_pool(), one, "names", mi_node_wrap(NULL, MI_T_STRING, &names->v.s[k], 1));
      out.set[k]  = one;
    }
  }
  *s = out;
  return 1;
}

// One set as numbers, n rows by *p columns (varpart_set()).
static const double *set_columns (const mi_node *s, const char *name, const mi_node *data, const response_t *y, int *p) {

  const char       *what = mi_text("Set %s", mi_name_list(&name, 1));
  mi_formula_err_t  err  = { 0 };
  mi_model_design_t m;
  mi_data_t         d;
  int              *rows;
  size_t            n = (size_t) y->n;

  if (s->type == MI_T_FORMULA) {
    if (is_two_sided(s->v.s[0])) mi_input_error(NULL, NULL, "%s must be a one-sided formula, such as `~ ph + temp`.", what);
    if (is_null(data)) mi_input_error(NULL, NULL, "%s is a formula, so `data` is required.", what);
    if (mi_data_read(data, &d, &err) || mi_match_rows(y->labels, y->n, d.rows, d.n, "`dm`", "`data`", "row", &rows, &err) ||
        mi_model_design(one_line(s->v.s[0]), d.node, NULL, rows, y->n, 0, &m, &err)) mi_formula_raise(&err);
    if (m.has_z)
      mi_input_error(NULL, NULL, "%s has Condition() terms. varpart() conditions each set on the others itself; give the variables as a set of their own.", what);
    *p = m.x.p;
    return m.x.x;
  }

  // A vector is a table of one column, of the set's name.
  if (mi_is_atomic(s) && !mi_node_attr(s, "dim")) {
    if (!mi_is_numeric(s) && !mi_node_inherits(s, "factor") && s->type != MI_T_STRING && s->type != MI_T_LOGICAL)
      mi_input_error(NULL, NULL, "%s must be a formula, data frame, matrix, or vector.", what);
    if (mi_data_read(s, &d, &err)) mi_formula_raise(&err); // # nocov: a vector can be read
    mi_node_attr(d.node, "names")->v.s[0] = mi_pool_string(mi_result_pool(), name);
    s = d.node;
  }

  if (is_matrix(s)) {
    if (!mi_is_numeric(s) && s->type != MI_T_LOGICAL) mi_input_error(NULL, NULL, "%s is a matrix, so it must be numeric.", what);
    const mi_node *dim = mi_node_attr(s, "dim"), *dn = mi_node_attr(s, "dimnames"), *rn = dn && dn->type == MI_T_LIST && dn->n == 2 ? dn->v.list[0] : NULL;
    int            nr  = mi_int_of(dim, 0), na = 0, inf = 0;
    if (mi_match_rows(y->labels, y->n, rn && rn->type == MI_T_STRING ? rn->v.s : NULL, nr, "`x`", what, "row", &rows, &err)) mi_formula_raise(&err);
    *p = mi_int_of(dim, 1);
    double *x = dbls(n * (size_t) *p);
    for (size_t j = 0; j < (size_t) *p; j++) for (size_t i = 0; i < n; i++) {
      size_t at = (size_t) rows[i] + (size_t) nr * j;
      double v  = s->type == MI_T_DOUBLE ? s->v.d[at] : s->v.i[at] == MI_NA_INT ? MI_NA_REAL : s->v.i[at];
      x[i + n * j] = v;
      na  |= mi_isnan(v);
      inf |= !mi_isfinite(v);
    }
    if (na)  mi_input_error(NULL, NULL, "%s has missing values (NA).", what);
    if (inf) mi_input_error(NULL, NULL, "%s has infinite values.", what);
    return x;
  }

  if (!mi_node_inherits(s, "data.frame")) mi_input_error(NULL, NULL, "%s must be a formula, data frame, matrix, or vector.", what);
  if (!s->n) mi_input_error(NULL, NULL, "%s has no columns.", what);
  if (mi_data_read(s, &d, &err) || mi_match_rows(y->labels, y->n, d.rows, d.n, "`x`", what, "row", &rows, &err)) mi_formula_raise(&err);
  mi_names_t na = { NULL, 0, 0 }, inf = na;
  for (size_t k = 0; k < s->n; k++) {
    const mi_node *v = s->v.list[k];
    for (size_t i = 0; i < n && mi_data_flat(v); i++) {
      if (mi_is_missing(v, (size_t) rows[i])) mi_names_add(&na, mi_data_name(s, (int) k));
      else if (v->type == MI_T_DOUBLE && mi_is_numeric(v) && !mi_isfinite(v->v.d[rows[i]])) mi_names_add(&inf, mi_data_name(s, (int) k));
    }
  }
  if (na.n)  mi_input_error(NULL, NULL, "%s has missing values (NA) in %s.", what, mi_name_list(na.s, na.n));
  if (inf.n) mi_input_error(NULL, NULL, "%s has infinite values in %s.", what, mi_name_list(inf.s, inf.n));
  if (mi_model_design(NULL, s, NULL, rows, y->n, 0, &m, &err)) mi_formula_raise(&err);
  *p = m.x.p;
  return m.x.x;
}

// varpart_setup(): the response, and the sets' model columns, `X`, with the
// set of each. `testing`: -1 for varpart().
typedef struct {
  response_t y;
  sets_t     s;
  int        split, m;
  double    *X;
  int       *owner;
} model_t;

static void check_k (int k, int testing) {
  if (testing < 0) {
    if (k < 2 || k > 4) mi_input_error(NULL, NULL, "Give two to four sets of explanatory variables in `...`; got %d.", k);
    return;
  }
  if (k < 2)
    mi_input_error(NULL, NULL, "Give two or more sets of explanatory variables in `...`, or one formula, data frame or matrix with two or more terms or "
                   "columns; got %s", k == 1 ? "one with one." : "none.");
  if (k > 20) mi_input_error(NULL, NULL, "Give at most 20 sets of explanatory variables (2^k - 1 unions are fitted); got %d.", k);
  if (k > 13 && testing)
    mi_input_error("test_permutations", NULL, "The test of the individual importances is for at most 13 sets; got %d. Set `test_permutations = 0`.", k);
  int all = (1 << k) - 1;
  if (k > 13) mi_warning("%d sets: %s unions of sets are fitted, which may take long.", k,
                         all < 1000000 ? mi_text("%d,%03d", all / 1000, all % 1000) : mi_text("%d,%03d,%03d", all / 1000000, all / 1000 % 1000, all % 1000));
}

static void read_model (mi_frame_t *f, int chisquare, int testing, model_t *mod) {

  const mi_node *x = mi_frame_value(f, "x"), *data = mi_frame_value(f, "data"), *given = mi_frame_value(f, "sets"), *margin = mi_frame_value(f, "margin");
  memset(mod, 0, sizeof(*mod));
  read_response(f, x, margin, chisquare, &mod->y);
  if (mod->y.kind != DBRDA) { f->kept = mod->y.f.kept; f->kept_last = mod->y.f.kept_last; f->said = mod->y.f.said; }
  if (mod->y.n < 3) mi_input_error("x", NULL, "`x` must have at least 3 samples.");

  if (is_null(given)) given = NULL;
  if (given && f->dots) mi_input_error("sets", NULL, "Give the sets in `...` or in `sets`, not both.");
  mod->s = given ? given_sets(given, table_of(data)) : other_sets(f->dots);
  sets_t *s = &mod->s;
  record_sets(f, given, s, table_of(data));
  mod->split = testing >= 0 && s->k == 1 && split_set(s, data);
  check_k(s->k, testing);
  mi_names_t once = { NULL, 0, 0 };
  const char **twice = (const char **) mi_alloc((size_t) s->k, sizeof(char *));
  int          n_twice = 0, named = 1;
  for (int k = 0; k < s->k; k++) {
    if (mi_names_find(&once, s->name[k]) >= 0) twice[n_twice++] = s->name[k]; else mi_names_add(&once, s->name[k]);
    named &= strcmp(s->name[k], "x") != 0 && strcmp(s->name[k], "data") != 0 && strcmp(s->name[k], "margin") != 0;
  }
  if (n_twice) mi_input_error(NULL, NULL, "The sets must have different names: %s", mi_name_list(twice, n_twice));

  // Samples with a missing value in any set are left out of every set.
  if (named) {
    static const char *const X[] = { "x", NULL };
    mi_arg_t    *table = (mi_arg_t *) mi_alloc((size_t) s->k + 4, sizeof(mi_arg_t));
    const char **vars  = (const char **) mi_alloc((size_t) s->k + 1, sizeof(char *));
    mi_frame_t   g     = *f;
    const mi_arg_t own[] = { MI_ARG("x"), MI_ARG("data"), MI_ARG("margin") }, end = MI_ARGS_END;
    memcpy(table, own, sizeof(own));
    g.table = table;
    g.value[0] = x; g.value[1] = data; g.value[2] = margin;
    for (int k = 0; k < s->k; k++) {
      const mi_arg_t one = MI_ARG(s->name[k]);
      table[3 + k]   = one;
      vars[k]        = s->name[k];
      g.value[3 + k] = s->set[k];
    }
    table[3 + s->k] = end;
    vars[s->k]      = NULL;
    g.n_args        = 3 + s->k;
    if (mi_na_rule(&g, X, vars, mod->y.kind == DBRDA ? 0 : mod->y.f.margin)) {
      data = g.value[1];
      for (int k = 0; k < s->k; k++) s->set[k] = g.value[3 + k];
      read_response(f, g.value[0], g.value[2], chisquare, &mod->y);
    }
  }

  if (!is_null(data) && !mi_node_inherits(data, "data.frame") && !is_matrix(data)) mi_input_error("data", NULL, "`data` must be a data.frame.");
  const double **cols = (const double **) mi_alloc((size_t) s->k, sizeof(double *));
  int           *p    = ints((size_t) s->k), n = mod->y.n;
  for (int k = 0; k < s->k; k++) {
    cols[k] = set_columns(s->set[k], s->name[k], data, &mod->y, &p[k]);
    mod->m += p[k];
  }
  mod->X     = dbls((size_t) n * (size_t) mod->m);
  mod->owner = ints((size_t) mod->m);
  for (int k = 0, at = 0; k < s->k; k++) {
    if (p[k]) memcpy(mod->X + (size_t) n * (size_t) at, cols[k], (size_t) n * (size_t) p[k] * sizeof(double));
    for (int j = 0; j < p[k]; j++) mod->owner[at++] = k;
  }
}


//======================================================
// The fits of every union of the sets.
//======================================================

// C_cord_cross(): the cross products of the design X (n x m) with the
// community, in blocks of `block` columns. Returns the total inertia.
static double cross_products (const response_t *y, const double *X, int m, int block, int cpus, double *cross) {
  double *Xc = cord_center(X, y->n, m), total;
  if (y->kind == DBRDA) return cord_cross_dist(y->dm, Xc, y->n, m, block, cpus, cross);
  pca_table_t tbl;
  init_n_ptrs(10);
  total = pca_table_set(mi_table_matrix(&y->f.counts, y->f.margin), y->f.norm, y->f.pseudocount, 0, cpus, &tbl);
  cord_cross_table(&tbl, Xc, y->n, m, block, cpus, cross);
  free_all();
  return total;
}

// perm_matrix(): a number of permutations, or (*perms) one per row of a matrix.
static int read_permutations (const mi_node *x, int n, const int **perms) {
  double v;
  *perms = NULL;
  if (!is_matrix(x)) {
    if (!mi_one_number(x, &v) || !mi_isfinite(v) || v < 0 || floor(v) != v)
      mi_input_error("permutations", NULL, "`permutations` must be a whole number of at least 0, or a matrix with one permutation per row."); // # nocov: checked before
    if (v > 1e8) mi_input_error("permutations", NULL, "`permutations` must be at most 1e8 (100 million).");
    return (int) v;
  }
  const mi_node *dim = mi_node_attr(x, "dim");
  int            R   = mi_int_of(dim, 0), ok = mi_is_numeric(x) && !mi_any_missing(x) && mi_int_of(dim, 1) == n;
  const double  *d   = ok ? mi_doubles(x) : NULL;
  int           *p   = ints(x->n), *seen = ints((size_t) n);
  for (size_t k = 0; ok && k < x->n; k++) ok = floor(d[k]) == d[k] && d[k] >= 1 && d[k] <= n;
  if (!ok)
    mi_input_error(NULL, NULL, "A `permutations` matrix must have %d columns (one per sample) of whole numbers, with one permutation of 1 to %d per row.", n, n);
  for (int i = 0; i < n; i++) seen[i] = -1;
  for (int r = 0; r < R; r++) for (int i = 0; i < n; i++) {
    int v1 = (int) d[(size_t) r + (size_t) R * (size_t) i] - 1;
    if (seen[v1] == r) mi_input_error(NULL, NULL, "Row %d of `permutations` is not a permutation of 1 to %d.", r + 1, n);
    seen[v1] = r;
    p[(size_t) i + (size_t) n * (size_t) r] = v1;
  }
  *perms = p;
  return R;
}

// By CCA (varpart_cca()), each union with the same permutations. Returns their
// number.
static int cca_unions (const mi_frame_t *f, const model_t *mod, int seed, int adjusted, int fixed, double *r2, double *adj, int *rank, double *total) {

  int           n = mod->y.n, k = mod->s.k, n_perm = 0;
  const int    *perms = NULL;
  double       *X     = dbls((size_t) n * (size_t) mod->m);
  if (adjusted) {
    n_perm = read_permutations(mi_frame_value(f, "permutations"), n, &perms);
    if (n_perm < 1)
      mi_input_error("permutations", NULL, "With `chisquare = TRUE`, `permutations` must be at least 1: the adjusted R-squared is estimated by permutation.");
  }
  double *inertia = dbls((size_t) n_perm), *cond = dbls((size_t) n_perm);
  for (int mask = 1; mask < 1 << k; mask++) {
    void *mark = mi_mark();
    int   p = 0, nt, pt, *empty, kept = 0;
    for (int j = 0; j < mod->m; j++) if (mask >> mod->owner[j] & 1) memcpy(X + (size_t) n * (size_t) p++, mod->X + (size_t) n * (size_t) j, (size_t) n * sizeof(double));
    double *down;
    init_n_ptrs(10);
    double trace = cca_table_set(mi_table_matrix(&mod->y.f.counts, mod->y.f.margin), f->cpus, &nt, &pt, &empty, 0, &down);
    if (trace < 0) {
      const char **who = (const char **) mi_alloc((size_t) n, sizeof(char *)), *all = "";
      int          m   = 0;
      for (int i = 0; i < n; i++) if (empty[i]) who[m++] = mod->y.labels ? (mod->y.labels[i] ? mod->y.labels[i] : "NA") : mi_text("%d", i + 1);
      for (int i = 0; i < m && i < 5; i++) all = mi_text("%s%s%s", all, i ? ", " : "", who[i]);
      mi_input_error(NULL, NULL, "`counts` has %d sample%s with no observations (all zero), which CCA cannot place: %s%s. Remove %s first.", m,
                     m > 1 ? "s" : "", all, m > 5 ? mi_text(", and %d more", m - 5) : "", m > 1 ? "them" : "it");
    }
    cord_design_t des;
    cord_result_t res;
    cca_solve(trace, n, X, p, 0, 1, f->cpus, &des, &res);
    for (int j = 0; j < res.p; j++) kept += res.kept[j];
    if (n_perm) {
      perm_source_t ps;
      perm_source_set(&ps, n, perms, NULL, seed);
      cca_perms(&des, X, fixed, &ps, n_perm, inertia, cond);
    }
    // (cca_r_squared(), without conditions.)
    double a = MI_NA_REAL, r = res.total > 0 ? res.constrained / res.total : MI_NA_REAL;
    if (res.total > 0 && !kept) a = 0;
    else if (res.total > 0 && n_perm && n - 1 - kept > 0) a = 1 - (1 - r) / (1 - mi_mean(inertia, (size_t) n_perm, 0) / res.total);
    r2[mask - 1]   = r;
    adj[mask - 1]  = a;
    rank[mask - 1] = kept;
    *total         = res.total;
    mi_release(mark);
  }
  return n_perm;
}

static void check_ranks (const sets_t *s, const int *rank) {
  const char **empty = (const char **) mi_alloc((size_t) s->k, sizeof(char *));
  int          n     = 0, sum = 0, all = rank[(1 << s->k) - 2];
  for (int k = 0; k < s->k; k++) { sum += rank[(1 << k) - 1]; if (!rank[(1 << k) - 1]) empty[n++] = s->name[k]; }
  if (n) mi_input_error("sets", NULL, "Set %s has no variation among the samples.", mi_name_list(empty, n));
  if (sum > all)
    mi_warning("Some sets are collinear (their columns are linear combinations of each other's): %d of %d model columns are shared, and are counted in the "
               "shared fractions.", sum - all, sum);
}

// The response's centred design, cross products and total inertia
// (response_cross()).
static double centred_cross (const mi_frame_t *f, model_t *mod, double *cross) {
  size_t n = (size_t) mod->y.n;
  for (int j = 0; j < mod->m; j++) {
    double *x = mod->X + n * (size_t) j, mean = mi_mean(x, n, 0);
    for (size_t i = 0; i < n; i++) x[i] -= mean;
  }
  double total = cross_products(&mod->y, mod->X, mod->m, mod->m, f->cpus, cross);
  if (!(total > 0)) mi_input_error("x", NULL, "`x` has no variation to partition.");
  return total;
}

static int flag (const mi_frame_t *f, const char *name) {
  const mi_node *x = mi_frame_value(f, name);
  if (x->type != MI_T_LOGICAL || x->n != 1 || x->v.i[0] == MI_NA_INT) mi_input_error(name, NULL, "`%s` must be TRUE or FALSE.", name);
  return x->v.i[0];
}

// check_limits() of a number of permutations.
static double count_of (const mi_frame_t *f, const char *name, double least) {
  double v;
  if (!mi_one_number(mi_frame_value(f, name), &v) || !mi_isfinite(v) || floor(v) != v || v < least)
    mi_input_error(name, NULL, "`%s` must be a single whole number at least %g.", name, least);
  return v;
}

// The subsets of k sets as masks, by size, then in order (combn()'s): 2^k - 1.
static int subsets (int k, int *mask) {
  int n = 0, at[32];
  for (int size = 1; size <= k; size++) {
    for (int i = 0; i < size; i++) at[i] = i;
    for (int i = 0; i >= 0;) {
      int bits = 0;
      for (int j = 0; j < size; j++) bits |= 1 << at[j];
      mask[n++] = bits;
      for (i = size - 1; i >= 0 && at[i] == k - size + i; i--);
      if (i >= 0) { at[i]++; for (int j = i + 1; j < size; j++) at[j] = at[j - 1] + 1; }
    }
  }
  return n;
}

static int size_of (int mask) { int n = 0; for (; mask; mask >>= 1) n += mask & 1; return n; }

static const char *names_of (const sets_t *s, int mask, const char *sep) {
  const char *t = "";
  for (int k = 0; k < s->k; k++) if (mask >> k & 1) t = mi_text("%s%s%s", t, *t ? sep : "", s->name[k]);
  return t;
}


//======================================================
// varpart().
//======================================================

// The regions of the diagram of k sets, in vegan's order, as masks.
static const int REGIONS[3][15] = {
  { 1, 2, 3 }, { 1, 2, 4, 3, 6, 5, 7 }, { 1, 2, 4, 8, 3, 6, 5, 9, 10, 12, 11, 7, 14, 13, 15 } };

// The Venn fraction that exactly the sets in `w` share: over S in w, by size
// and then in order, (-1)^(|w| - |S| + 1) v(all but S).
static double fraction (const double *v, int w, int all, const int *order, int n) {
  double   first = 0;
  mi_sum_t s = { 0, 0 };
  for (int k = -1; k < n; k++) {
    int S = k < 0 ? 0 : order[k];
    if (S & ~w) continue;
    double x = all & ~S ? v[(all & ~S) - 1] : 0;
    if (mi_isnan(x) && !mi_isnan(first)) first = x;
    mi_sum_add(&s, (size_of(w) - size_of(S)) & 1 ? x : -x);
  }
  return mi_isnan(first) ? first : mi_sum_get(s);
}

// The letters of the regions that `hit` marks: "[a+d]".
static const char *letters (const char *hit, int n) {
  const char *t = "";
  for (int k = 0; k < n; k++) if (hit[k]) t = mi_text("%s%s%c", t, *t ? "+" : "", 'a' + k);
  return mi_text("[%s]", t);
}

typedef struct { int n; const char **label, **row; int *df, *testable; double *r2, *adj; } fractions_t;

static fractions_t fractions_new (int n) {
  size_t N = (size_t) n + 1;
  fractions_t t = { 0, (const char **) mi_alloc(N, sizeof(char *)), (const char **) mi_alloc(N, sizeof(char *)), ints(N), ints(N), dbls(N), dbls(N) };
  return t;
}

static void fraction_add (fractions_t *t, const char *label, const char *row, int df, double r2, double adj, int testable) {
  t->label[t->n] = label; t->row[t->n] = row; t->df[t->n] = df; t->r2[t->n] = r2; t->adj[t->n] = adj; t->testable[t->n++] = testable;
}

static mi_node *fraction_table (const fractions_t *t, const char *first) {
  mi_node *df = mi_df_new(t->n), *testable = mi_ints(t->testable, t->n);
  testable->type = MI_T_LOGICAL;
  mi_df_add(df, first,           mi_strings(t->label, t->n));
  mi_df_add(df, "df",            mi_ints(t->df, t->n));
  mi_df_add(df, "r_squared",     raw(t->r2, t->n));
  mi_df_add(df, "adj_r_squared", raw(t->adj, t->n));
  mi_df_add(df, "testable",      testable);
  mi_df_row_names(df, t->row);
  mi_df_built(df);
  return df;
}

static const mi_arg_t ARGS_VARPART[] = {
  MI_ARG("x"), MI_ARG("..."), MI_ARG_NULL("data"), MI_ARG_NULL("sets"), MI_ARG_STR("norm", "none"), MI_ARG_STR("pseudocount", "auto"), MI_ARG_INT("margin", 1),
  MI_ARG_LGL("chisquare", 0), MI_ARG_INT("permutations", 1000), MI_ARG_INT("seed", 0), MI_ARG_CPUS, MI_ARGS_END };

static mi_node *run_varpart (const mi_node *args) {

  mi_frame_t f;
  model_t    mod;
  mi_frame_begin(&f, "varpart", args);
  mi_check_arg(&f, "cpus");
  int seed = (mi_check_arg(&f, "seed"), f.seed);
  if (!is_matrix(mi_frame_value(&f, "permutations"))) count_of(&f, "permutations", 0);
  int chisquare = flag(&f, "chisquare");
  read_model(&f, chisquare, -1, &mod);

  int     k = mod.s.k, all = (1 << k) - 1, n = mod.y.n, n_perm = 0, rank[15], order[15];
  double  r2[15], adj[15], total = 0;
  if (chisquare) n_perm = cca_unions(&f, &mod, seed, 1, 1, r2, adj, rank, &total);
  else {
    double *cross = dbls((size_t) mod.m * (size_t) mod.m), inertia;
    int    *cols  = ints((size_t) mod.m), *kept = ints((size_t) mod.m);
    total = centred_cross(&f, &mod, cross);
    for (int mask = 1; mask <= all; mask++) {
      int nc = 0;
      for (int j = 0; j < mod.m; j++) if (mask >> mod.owner[j] & 1) cols[nc++] = j;
      rank[mask - 1] = vp_inertia(mod.X, n, mod.m, cols, nc, cross, &inertia, kept);
      r2[mask - 1]   = inertia / total;
      adj[mask - 1]  = vp_adjusted(r2[mask - 1], n, rank[mask - 1]);
    }
  }
  check_ranks(&mod.s, rank);

  // The fractions (varpart_fractions()), each union, and each set given some,
  // but not all, of the others.
  const int  *region = REGIONS[k - 2];
  int         m      = subsets(k, order);
  char        hit[16];
  fractions_t t = fractions_new(all + 1), u = fractions_new(all), c = fractions_new(64);
#define RANK(mask) ((mask) ? rank[(mask) - 1] : 0)
  for (int j = 0; j < all; j++)
    fraction_add(&t, names_of(&mod.s, region[j], " & "), mi_text("[%c]", 'a' + j), size_of(region[j]) == 1 ? RANK(all) - RANK(all & ~region[j]) : MI_NA_INT,
                 fraction(r2, region[j], all, order, m), fraction(adj, region[j], all, order, m), size_of(region[j]) == 1);
  fraction_add(&t, "residuals", mi_text("[%c]", 'a' + all), MI_NA_INT, 1 - r2[all - 1], 1 - adj[all - 1], 0);
  for (int i = 0; i < m; i++) {
    for (int j = 0; j < all; j++) hit[j] = (region[j] & order[i]) != 0;
    fraction_add(&u, letters(hit, all), names_of(&mod.s, order[i], "+"), RANK(order[i]), r2[order[i] - 1], adj[order[i] - 1], 1);
  }
  for (int size = 1; size <= k - 2; size++) for (int i = 0; i < k; i++) for (int z = 0; z < m; z++) {
    int with = order[z], own = 1 << i;
    if (size_of(with) != size || with & own) continue;
    for (int j = 0; j < all; j++) hit[j] = (region[j] & own) && !(region[j] & with);
    fraction_add(&c, letters(hit, all), mi_text("%s | %s", mod.s.name[i], names_of(&mod.s, with, "+")), RANK(with | own) - RANK(with),
                 r2[(with | own) - 1] - r2[with - 1], adj[(with | own) - 1] - adj[with - 1], 1);
  }
#undef RANK

  mi_node    *out    = fraction_table(&t, "sets"), *labels = mi_strings(mod.s.label, k);
  const char *norm   = mod.y.kind == RDA ? mi_norm_id(mod.y.f.norm) : NULL;
  mi_set(labels, "names", mi_strings(mod.s.name, k));
  mi_set(out, "unions",      fraction_table(&u, "fractions"));
  mi_set(out, "conditional", k > 2 ? fraction_table(&c, "fractions") : NULL);
  mi_set(out, "method",      mi_string(KINDS[mod.y.kind]));
  mi_set(out, "norm",        norm ? mi_string(norm) : NULL);
  mi_set(out, "total",       mi_dbl(total));
  mi_set(out, "n",           mi_int(n));
  mi_set(out, "set_labels",  labels);
  mi_set(out, "n_perm",      chisquare ? mi_int(n_perm) : NULL);
  static const char *const KIND[] = { "varpart", NULL };
  mi_stamp_t s = { KIND, BASE, NULL, NULL, NULL, norm && strcmp(norm, "none") != 0 ? norm : NULL };
  mi_stamp(&f, out, &s);
  return out;
}


//======================================================
// varpart_hierarchical().
//======================================================
static const mi_arg_t ARGS_HIERARCHICAL[] = {
  MI_ARG("x"), MI_ARG("..."), MI_ARG_NULL("data"), MI_ARG_NULL("sets"), MI_ARG_STR("norm", "none"), MI_ARG_STR("pseudocount", "auto"), MI_ARG_INT("margin", 1),
  MI_ARG_LGL("chisquare", 0), MI_ARG_LGL("adjusted", 1), MI_ARG_INT("test_permutations", 0), MI_ARG_INT("permutations", 1000), MI_ARG_INT("seed", 0),
  MI_ARG_CPUS, MI_ARGS_END };

// The individual importances from every union's inertia (q columns).
static void importances (const double *inertia, const int *rank, int k, int q, int n, double total, int adjusted, double *comm, double *out) {
  size_t  all = ((size_t) 1 << k) - 1;
  double *v   = dbls(all * (size_t) q);
  for (size_t c = 0; c < all * (size_t) q; c++) {
    v[c] = inertia[c] / total;
    if (adjusted) v[c] = vp_adjusted(v[c], n, rank[c % all]);
  }
  vp_commonality(v, k, q, comm);
  vp_individual(comm, k, q, out);
}

// hp_test(): the importances (n_perm x k) with the rows of all sets permuted
// together or, `split`, of each on its own. Returns the permutations' number.
static int permuted (const mi_frame_t *f, const model_t *mod, double total, int adjusted, int seed, double **out) {

  const mi_node *tp = mi_frame_value(f, "test_permutations");
  const int     *given;
  int            k = mod->s.k, m = mod->m, n = mod->y.n, split = mod->split;
  if (is_matrix(tp) && split)
    mi_input_error("test_permutations", NULL, "A matrix of `test_permutations` permutes the rows of all the sets together; the sets split from one formula, "
                   "data frame or matrix are each permuted on their own. Give a number of permutations.");
  int            B   = read_permutations(tp, n, &given), own = split ? k : 1;
  if (B < 1) mi_input_error("test_permutations", NULL, "`test_permutations` is a matrix without rows: it needs a permutation in each.");
  size_t         N   = (size_t) n, mm = (size_t) m * (size_t) m, all = ((size_t) 1 << k) - 1;
  int           *p   = ints(N * (size_t) own), *rank = ints(all), rows = 0;
  int            wide  = mod->y.kind == RDA ? (mod->y.f.margin == 1 ? mod->y.f.counts.n_cols : mod->y.f.counts.n_rows) : n;
  double         room  = floor(4194304.0 / ((double) (n > wide ? n : wide) * m));
  int            chunk = room < 1 ? 1 : room > B ? B : (int) room;
  double        *X  = dbls(N * (size_t) m * (size_t) chunk), *M = dbls(mm), *cross = dbls(mm * (size_t) (split ? chunk : B)), *one = dbls((size_t) k);
  double        *inertia = dbls(all * (size_t) (split ? 1 : B)), *comm = dbls(all * (size_t) (split ? 1 : B)), *res = dbls((size_t) k * (size_t) B);
  perm_source_t  ps;
  *out = dbls((size_t) k * (size_t) B);
  perm_source_set(&ps, n, NULL, NULL, seed);
  for (int from = 0; from < B; from += chunk) {
    int now = B - from < chunk ? B - from : chunk;
    for (int b = 0; b < now; b++) {
      for (int s = 0; s < own; s++) {
        if (given) memcpy(p, given + N * (size_t) (from + b), N * sizeof(int));
        else perm_source_get(&ps, (from + b) * own + s + 1, p + N * (size_t) s);
      }
      double *x = X + N * (size_t) m * (size_t) b;
      for (int j = 0; j < m; j++) {
        const int *q = p + N * (size_t) (split ? mod->owner[j] : 0);
        for (size_t i = 0; i < N; i++) x[i + N * (size_t) j] = mod->X[(size_t) q[i] + N * (size_t) j];
      }
    }
    double *to = cross + (split ? 0 : mm * (size_t) from);
    cross_products(&mod->y, X, m * now, m, f->cpus, to);
    // (Permuted together, the design's decompositions don't change.)
    for (int b = 0; split && b < now; b++) {
      void *mark = mi_mark();
      rows = vp_reduce(X + N * (size_t) m * (size_t) b, n, m, M);
      vp_unions(M, rows, m, mod->owner, k, to + mm * (size_t) b, 1, inertia, rank);
      importances(inertia, rank, k, 1, n, total, adjusted, comm, one);
      for (int s = 0; s < k; s++) (*out)[(size_t) (from + b) + (size_t) B * (size_t) s] = one[s];
      mi_release(mark);
    }
  }
  if (!split) {
    rows = vp_reduce(mod->X, n, m, M);
    vp_unions(M, rows, m, mod->owner, k, cross, B, inertia, rank);
    importances(inertia, rank, k, B, n, total, adjusted, comm, res);
    for (int b = 0; b < B; b++) for (int s = 0; s < k; s++) (*out)[(size_t) b + (size_t) B * (size_t) s] = res[(size_t) s + (size_t) k * (size_t) b];
  }
  return B;
}

static mi_node *run_hierarchical (const mi_node *args) {

  mi_frame_t f;
  model_t    mod;
  mi_frame_begin(&f, "varpart_hierarchical", args);
  mi_check_arg(&f, "cpus");
  int            seed = (mi_check_arg(&f, "seed"), f.seed), testing;
  const mi_node *tp   = mi_frame_value(&f, "test_permutations");
  testing = is_matrix(tp) || count_of(&f, "test_permutations", 0) > 0;
  int chisquare = flag(&f, "chisquare"), adjusted = flag(&f, "adjusted");
  if (chisquare && adjusted && !is_matrix(mi_frame_value(&f, "permutations"))) count_of(&f, "permutations", 1);
  if (testing && chisquare)
    mi_input_error("test_permutations", NULL, "The test of the individual importances is for RDA and db-RDA: with `chisquare = TRUE`, set `test_permutations = 0`.");
  read_model(&f, chisquare, testing, &mod);

  int     k = mod.s.k, all = (1 << k) - 1, n = mod.y.n, n_perm = 0, *rank = ints((size_t) all);
  size_t  A = (size_t) all;
  double *r2 = dbls(A), *adj = dbls(A), *comm = dbls(A), *ind = dbls((size_t) k), total = 0;
  if (chisquare) n_perm = cca_unions(&f, &mod, seed, adjusted, 0, r2, adj, rank, &total);
  else {
    double *cross = dbls((size_t) mod.m * (size_t) mod.m), *M = dbls((size_t) mod.m * (size_t) mod.m);
    total = centred_cross(&f, &mod, cross);
    int rows = vp_reduce(mod.X, n, mod.m, M);
    vp_unions(M, rows, mod.m, mod.owner, k, cross, 1, r2, rank);
    for (int j = 0; j < all; j++) {
      r2[j] /= total;
      adj[j] = vp_adjusted(r2[j], n, rank[j]);
    }
  }
  check_ranks(&mod.s, rank);

  const double *v = adjusted ? adj : r2;
  vp_commonality(v, k, 1, comm);
  vp_individual(comm, k, 1, ind);
  double  expl = v[all - 1], *col[4];
  int    *df   = ints(A), *order = ints(A), *sizes = ints(A);
  for (int j = 0; j < 4; j++) col[j] = dbls(A);
  for (int j = 0; j < k; j++) {
    df[j]     = rank[(1 << j) - 1];
    col[0][j] = comm[(1 << j) - 1];
    col[1][j] = ind[j] - col[0][j];
    col[2][j] = 100 * ind[j] / expl;
  }
  mi_node *out = mi_df_new(k);
  mi_df_add(out, "set",                mi_strings(mod.s.name, k));
  mi_df_add(out, "df",                 mi_ints(df, k));
  mi_df_add(out, "unique",             raw(col[0], k));
  mi_df_add(out, "average_share",      raw(col[1], k));
  mi_df_add(out, "individual",         raw(ind, k));
  mi_df_add(out, "individual_percent", raw(col[2], k));
  if (!testing) mi_df_built(out);

  double *perm = NULL;
  int     B    = 0;
  if (testing) {
    B = permuted(&f, &mod, total, adjusted, seed, &perm);
    for (int j = 0; j < k; j++) {
      double least = ind[j] - sqrt(DBL_EPSILON);
      int    hit   = 0;
      for (int b = 0; b < B; b++) hit += perm[(size_t) b + (size_t) B * (size_t) j] >= least;
      col[3][j] = !B || mi_isnan(ind[j]) ? MI_NA_REAL : (hit + 1.0) / (B + 1.0);
    }
    mi_df_add(out, "p_value", raw(col[3], k));
  }

  // The fractions and unions, by size, then in order.
  int          m     = subsets(k, order);
  const char **both  = (const char **) mi_alloc(A, sizeof(char *)), **plus = (const char **) mi_alloc(A, sizeof(char *));
  for (int j = 0; j < m; j++) {
    int at    = order[j] - 1;
    both[j]   = names_of(&mod.s, order[j], " & ");
    plus[j]   = names_of(&mod.s, order[j], "+");
    sizes[j]  = size_of(order[j]);
    df[j]     = rank[at];
    col[0][j] = comm[at];
    col[1][j] = 100 * comm[at] / expl;
    col[2][j] = r2[at];
    col[3][j] = adj[at];
  }
  mi_node *shared = mi_df_new(m), *unions = mi_df_new(m), *labels = mi_strings(mod.s.label, k);
  mi_df_add(shared, "sets",          mi_strings(both, m));
  mi_df_add(shared, "n_sets",        mi_ints(sizes, m));
  mi_df_add(shared, "fraction",      raw(col[0], m));
  mi_df_add(shared, "percent",       raw(col[1], m));
  mi_df_add(unions, "sets",          mi_strings(plus, m));
  mi_df_add(unions, "df",            mi_ints(df, m));
  mi_df_add(unions, "r_squared",     raw(col[2], m));
  mi_df_add(unions, "adj_r_squared", raw(col[3], m));
  mi_df_built(shared);
  mi_df_built(unions);
  mi_set(labels, "names", mi_strings(mod.s.name, k));
  const char *norm = mod.y.kind == RDA ? mi_norm_id(mod.y.f.norm) : NULL;
  mi_set(out, "explained",       raw(&expl, 1));
  mi_set(out, "commonalities",   shared);
  mi_set(out, "unions",          unions);
  mi_set(out, "adjusted",        mi_result_node(mi_frame_value(&f, "adjusted")));
  mi_set(out, "method",          mi_string(KINDS[mod.y.kind]));
  mi_set(out, "norm",            norm ? mi_string(norm) : NULL);
  mi_set(out, "total",           mi_dbl(total));
  mi_set(out, "n",               mi_int(n));
  mi_set(out, "set_labels",      labels);
  mi_set(out, "n_perm",          chisquare && adjusted ? mi_int(n_perm) : NULL);
  if (testing) {
    mi_node *values = mi_matrix(NULL, B, k, NULL, mi_strings(mod.s.name, k));
    memcpy(values->v.d, perm, (size_t) B * (size_t) k * sizeof(double));
    mi_set(out, "n_perm_test",     mi_int(B));
    mi_set(out, "permuted",        mi_string(mod.split ? "each set" : "all sets together"));
    mi_set(out, "individual_perm", values);
  }
  static const char *const KIND[] = { "varpart_hierarchical", NULL }, *const PLOTS[] = { "bar", NULL };
  mi_stamp_t s = { KIND, BASE, NULL, NULL, k <= 4 ? NULL : PLOTS, norm && strcmp(norm, "none") != 0 ? norm : NULL };
  mi_stamp(&f, out, &s);
  return out;
}


//======================================================
// vif(): of a constrained ordination, which has them.
//======================================================
static const mi_arg_t ARGS_VIF[] = { MI_ARG("ord"), MI_ARGS_END };

static int is_kind (const mi_node *x, const char *kind) {
  const mi_node *k = mi_node_get(mi_node_attr(x, ".mieco"), "kind");
  for (size_t j = 0; k && k->type == MI_T_STRING && j < k->n; j++) if (k->v.s[j] && strcmp(k->v.s[j], kind) == 0) return mi_node_inherits(x, "mieco");
  return 0;
}

static mi_node *run_vif (const mi_node *args) {

  static const char *const METHODS[] = { "rda", "cca", "dbrda", "capscale" }, *const KIND[] = { "vif", NULL }, *const PLAIN[] = { NULL };
  mi_frame_t f;
  mi_frame_begin(&f, "vif", args);
  const mi_node *ord = mi_frame_value(&f, "ord"), *m = is_kind(ord, "ord") ? mi_node_attr(ord, "method") : NULL, *v = mi_node_attr(ord, "vif");
  if (!ord) mi_error("argument \"ord\" is missing, with no default");
  int ok = 0;
  for (int k = 0; k < 4; k++) ok |= m && m->type == MI_T_STRING && m->n == 1 && m->v.s[0] && strcmp(m->v.s[0], METHODS[k]) == 0;
  if (!ok)
    mi_input_error("ord", NULL, "`ord` must be a result of rda(), cca(), dbrda() or capscale()%s%s.",
                   is_kind(ord, "prc") ? " (a principal_response_curves() result keeps its RDA as `$rda`)" : "",
                   m && m->type == MI_T_STRING ? mi_text(", not of %s()", m->v.s[0]) : "");
  if (is_null(v))
    mi_input_error("ord", NULL, "`ord` has no constraints (only conditions, or none): variance inflation factors are for the constraints of a constrained ordination.");
  mi_node       *out   = raw(mi_doubles(v), (int) v->n);
  const mi_node *title = mi_node_get(mi_node_attr(ord, ".mieco"), "title");
  if (mi_node_attr(v, "names")) mi_set(out, "names", mi_result_node(mi_node_attr(v, "names")));
  mi_stamp_t s = { KIND, PLAIN, mi_title_of("Variance Inflation Factors", title && title->type == MI_T_STRING && title->n ? title->v.s[0] : NULL), NULL, NULL, NULL };
  mi_stamp(&f, out, &s);
  return out;
}


//======================================================
// forward_select()
//======================================================

// The candidates' design: the terms' columns (with the term of each, from 0),
// then the conditions'; the terms of the community that they explain.
typedef struct {
  const mi_frame_t  *f;
  const response_t  *y;
  mi_model_design_t  d;
  int                n, m, T, rz;     // Samples; columns, terms', then conditions'; terms; the conditions' rank.
  double            *X, *Xc;          // n x m, and centred.
  double            *cross, total, r2z, adjz, ss_z;
  const double      *dm;              // Of the tests; NULL: none is made.
  mi_basis_t         cond;
  perm_source_t      ps;
  int                n_perm;
} select_t;
typedef struct { double r2, adj, ss; int rank; } fit_t;

// The columns of the `k` terms `ts` (which `sorted`: in their formula's order) and,
// with `z`, of the conditions before them. Returns how many.
static int columns_of (const select_t *s, const int *ts, int k, int sorted, int z, int *cols) {
  int p = 0, own = s->d.x.p;
  for (int j = own; z && j < s->m; j++) cols[p++] = j;
  if (sorted) {
    for (int t = 0; t < s->T; t++) for (int a = 0; a < k; a++) if (ts[a] == t) for (int j = 0; j < own; j++) if (s->d.x.assign[j] == t + 1) cols[p++] = j;
  }
  else for (int a = 0; a < k; a++) for (int j = 0; j < own; j++) if (s->d.x.assign[j] == ts[a] + 1) cols[p++] = j;
  return p;
}

// fit_terms(): the model of the terms `ts`, given the conditions.
static fit_t fit_terms (const select_t *s, const int *ts, int k) {
  int   *cols = ints((size_t) s->m), *kept = ints((size_t) s->m), rank, p = columns_of(s, ts, k, 1, 1, cols);
  double ss = 0;
  fit_t  f;
  rank   = vp_inertia(s->Xc, s->n, s->m, cols, p, s->cross, &ss, kept);
  f.ss   = ss;
  f.rank = rank - s->rz;
  f.r2   = ss / s->total - s->r2z;
  f.adj  = vp_adjusted(ss / s->total, s->n, rank) - s->adjz;
  return f;
}

// The pseudo-F of a model against a smaller one.
static double f_of (const select_t *s, const fit_t *big, const fit_t *small) {
  int q = big->rank - small->rank, df = s->n - 1 - s->rz - big->rank;
  return q <= 0 || df <= 0 ? MI_NA_REAL : ((big->ss - small->ss) / q) / ((s->total - big->ss) / df);
}

// step_test(): the p-value of the F of the terms `ts` after the terms `given` (and the
// conditions), with the same permutations every time.
static double step_test (const select_t *s, const int *ts, int k, const int *given, int g) {
  if (!s->dm) return MI_NA_REAL;
  size_t      n = (size_t) s->n;
  int        *cols = ints((size_t) s->m), first = columns_of(s, given, g, 0, 0, cols), p = first + columns_of(s, ts, k, 0, 0, cols + first), small = 0;
  double     *x = dbls(n * (size_t) p), total;
  mi_basis_t  b;
  for (int j = 0; j < p; j++) memcpy(x + n * (size_t) j, s->X + n * (size_t) cols[j], n * sizeof(double));
  mi_design_basis(x, s->n, p, &s->cond, &b);
  for (int j = 0; j < b.rank; j++) small += b.keep[j] < first;
  int q = b.rank - small, df = s->n - 1 - s->rz - b.rank, B = s->n_perm + 1;
  if (!q || df <= 0) return MI_NA_REAL;
  size_t  m  = (size_t) b.rank;
  double *ss = dbls(m * (size_t) B), *stat = dbls((size_t) B);
  int    *of = ints(m);
  for (size_t j = 0; j < m; j++) of[j] = 1;
  permanova_ss(s->n, s->dm, NULL, b.cols, b.rank, of, s->cond.rank ? s->cond.cols : NULL, s->cond.rank, &s->ps, s->n_perm, s->f->cpus, ss, &total);
  for (int i = 0; i < B; i++) {
    double all = mi_sum(ss + m * (size_t) i, m, 0), less = mi_sum(ss + m * (size_t) i, (size_t) small, 0);
    stat[i] = ((all - less) / q) / ((total - s->ss_z - all) / df);
  }
  return dt_perm_p(stat[0], stat + 1, s->n_perm, DT_GREATER, DT_TOL);
}

// The steps of the selection as a table: `n` rows, each of a model after the last.
typedef struct { const char *name; fit_t fit, prev; double F, p; } step_t;
static mi_node *step_table (const step_t *s, int n) {
  const char **name = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
  int         *df   = ints((size_t) n);
  double      *v[6];
  static const char *const NAMES[] = { "r_squared", "r_squared_cum", "adj_r_squared", "adj_r_squared_cum", "F", "p_value" };
  for (int k = 0; k < 6; k++) v[k] = dbls((size_t) n);
  for (int i = 0; i < n; i++) {
    const double all[] = { s[i].fit.r2 - s[i].prev.r2, s[i].fit.r2, s[i].fit.adj - s[i].prev.adj, s[i].fit.adj, s[i].F, s[i].p };
    name[i] = s[i].name;
    df[i]   = s[i].fit.rank - s[i].prev.rank;
    for (int k = 0; k < 6; k++) v[k][i] = all[k];
  }
  mi_node *out = mi_df_new(n);
  mi_df_add(out, "variable", mi_strings(name, n));
  mi_df_add(out, "df", mi_ints(df, n));
  for (int k = 0; k < 6; k++) mi_df_add(out, NAMES[k], raw(v[k], n));
  return out;
}

static const mi_arg_t ARGS_FORWARD[] = {
  MI_ARG("x"), MI_ARG_NULL("formula"), MI_ARG("data"), MI_ARG_STR("norm", "none"), MI_ARG_STR("pseudocount", "auto"), MI_ARG_INT("margin", 1), MI_ARG_DBL("alpha", 0.05),
  MI_ARG_NULL("max_vars"), MI_ARG_LGL("global_test", 1), MI_ARG_INT("permutations", 999), MI_ARG_NULL("strata"), MI_ARG_INT("seed", 0), MI_ARG_CPUS, MI_ARGS_END };

static mi_node *run_forward (const mi_node *args) {

  static const char *const X[] = { "x", NULL }, *const VARS[] = { "na_vars", "strata", NULL }, *const KIND[] = { "forward_select", NULL };
  static const mi_arg_t    OWN[] = { MI_ARG("x"), MI_ARG("data"), MI_ARG("margin"), MI_ARG("na_vars"), MI_ARG("strata"), MI_ARGS_END };
  mi_frame_t f;
  select_t   s;
  double     alpha, most = INFINITY;
  mi_frame_begin(&f, "forward_select", args);
  mi_check_arg(&f, "seed");
  mi_check_arg(&f, "cpus");
  if (!mi_one_number(mi_frame_value(&f, "alpha"), &alpha) || !(alpha > 0 && alpha <= 1)) mi_input_error("alpha", NULL, "`alpha` must be a number greater than 0 and at most 1.");
  int            overall = flag(&f, "global_test");
  const mi_node *max_vars = mi_frame_value(&f, "max_vars"), *x = mi_frame_value(&f, "x"), *data = mi_frame_value(&f, "data"), *formula = mi_frame_value(&f, "formula"),
                *strata = mi_frame_value(&f, "strata"), *vars = formula;
  if (!is_null(max_vars) && (!mi_one_number(max_vars, &most) || !mi_isfinite(most) || most < 1 || floor(most) != most))
    mi_input_error("max_vars", NULL, "`max_vars` must be a whole number, 1 or more, or NULL.");

  // Without `formula`, every column of `data` (but `strata`) that can be a term is a
  // candidate.
  mi_node       *left  = NULL;
  const mi_node *table = is_null(formula) ? table_of(data) : NULL, *dn = mi_node_attr(data, "dimnames");
  if (table && (mi_node_inherits(data, "data.frame") || (dn && dn->v.list[1]->type == MI_T_STRING))) {
    const char *by = strata->type == MI_T_STRING && strata->n == 1 && strata->v.s[0] && mi_data_column(table, strata->v.s[0]) ? strata->v.s[0] : NULL;
    mi_names_t  all = { NULL, 0, 0 };
    for (size_t k = 0; k < table->n; k++) if (!by || strcmp(mi_data_name(table, (int) k), by) != 0) mi_names_add(&all, mi_data_name(table, (int) k));
    vars = dt_default_columns(&f, mi_strings(all.s, all.n), &left);
    if (!vars->n) mi_input_error("data", NULL, "No column of `data` varies among the samples, so there are no candidates.");
    mi_data_t        own;
    mi_formula_err_t none = { 0 };
    mi_data_read(data, &own, &none);
    mi_node *some = mi_df_new(own.n);
    for (size_t k = 0; k < vars->n + (by != NULL); k++) {
      const char *nm = k < vars->n ? vars->v.s[k] : by;
      mi_df_add(some, nm, mi_result_node(mi_data_column(table, nm)));
    }
    if (own.rows) mi_df_row_names(some, own.rows);
    data = some;
  }

  // Samples with a missing value are left out.
  mi_frame_t g = f;
  g.table = OWN;
  g.n_args = 5;
  const mi_node *own[] = { x, data, mi_frame_value(&f, "margin"), vars, strata };
  double margin = 0;
  memcpy(g.value, own, sizeof(own));
  int dist = mi_node_inherits(x, "dist");
  if (x && (dist || (mi_one_number(own[2], &margin) && (margin == 1 || margin == 2)))) {   // (Or `margin` is refused, below.)
    mi_na_rule(&g, X, VARS, dist ? 0 : (int) margin);
    x      = g.value[0];
    data   = g.value[1];
    strata = g.value[4];
  }
  response_t y;
  read_response(&f, x, g.value[2], 0, &y);
  if (y.kind == RDA) { f.kept = y.f.kept; f.kept_last = y.f.kept_last; }
  int n = y.n;
  if (n < 3) mi_input_error("x", NULL, "`x` must have at least 3 samples.");
  if (is_null(data)) mi_input_error("data", NULL, "`data` is required: a data.frame of the candidate variables.");
  if (data->type == MI_T_FORMULA) mi_input_error(NULL, NULL, "Give `formula` before `data`: forward_select(x, ~ a + b, data).");
  if (!mi_node_inherits(data, "data.frame") && !is_matrix(data)) mi_input_error("data", NULL, "`data` must be a data.frame.");

  // model_design()
  mi_data_t        d;
  mi_formula_err_t err = { 0 };
  int             *rows, *codes = NULL;
  if (mi_data_read(data, &d, &err)) mi_formula_raise(&err);
  const mi_node *by_row = dt_row_strata(strata, &d);
  if (mi_match_rows(y.labels, n, d.rows, d.n, "`dm`", "`data`", "row", &rows, &err)) mi_formula_raise(&err);
  if (by_row && mi_level_codes(mi_take(by_row, rows, n), "strata", &codes, &err)) mi_formula_raise(&err);
  if (!is_null(formula) && ((formula->type != MI_T_FORMULA && formula->type != MI_T_STRING) || formula->n != 1 || !formula->v.s[0]))
    mi_input_error("formula", NULL, "`formula` must be a formula, such as `~ treatment + ph`.");
  memset(&s, 0, sizeof(s));
  if (mi_model_design(is_null(formula) ? NULL : one_line(formula->v.s[0]), d.node, is_null(formula) && by_row && strata->n == 1 ? strata->v.s[0] : NULL, rows, n, 0, &s.d, &err))
    mi_formula_raise(&err);
  dt_perm_t pm;
  dt_perm_matrix(&f, n, &pm);
  dt_not_both(&pm, codes);

  size_t N  = (size_t) n;
  int    pz = s.d.has_z ? s.d.z.p : 0, T = s.d.terms.n_terms;
  s.f      = &f;
  s.y      = &y;
  s.n      = n;
  s.T      = T;
  s.m      = s.d.x.p + pz;
  s.n_perm = pm.n_perm;
  s.X      = dbls(N * (size_t) s.m);
  s.Xc     = dbls(N * (size_t) s.m);
  s.cross  = dbls((size_t) s.m * (size_t) s.m);
  if (s.d.x.p) memcpy(s.X, s.d.x.x, N * (size_t) s.d.x.p * sizeof(double));
  if (pz)      memcpy(s.X + N * (size_t) s.d.x.p, s.d.z.x, N * (size_t) pz * sizeof(double));
  for (int j = 0; j < s.m; j++) {
    double *v = s.X + N * (size_t) j, mean = mi_mean(v, N, 0);
    for (size_t i = 0; i < N; i++) s.Xc[N * (size_t) j + i] = v[i] - mean;
  }
  s.total = cross_products(&y, s.Xc, s.m, s.m, f.cpus, s.cross);
  if (!(s.total > 0)) mi_input_error("x", NULL, "`x` has no variation: every sample is the same.");

  fit_t base = fit_terms(&s, NULL, 0), full;   // (Of the conditions alone, with nothing taken off.)
  s.rz   = base.rank;
  s.r2z  = base.ss / s.total;
  s.adjz = s.rz > 0 ? vp_adjusted(s.r2z, n, s.rz) : 0;
  base.r2 = base.adj = base.rank = 0;

  // The tests' distances, permutations, and conditions.
  mi_condition_basis(NULL, n, 0, &s.cond);
  if (pm.n_perm > 0) {
    s.dm = y.dm;
    if (y.kind == RDA) {
      dt_dist_t    dist;
      mi_node     *of, *call;
      mi_outcome_t o;
      // ("auto" without zeros chose none, 0, which euclidean() would refuse as given.)
      call = mi_list(5, "counts", y.f.value[0], "margin", mi_int(y.f.margin), "norm", mi_string(mi_norm_id(y.f.norm)),
                     "pseudocount", y.f.pseudocount == 0 ? mi_string("auto") : mi_dbl(y.f.pseudocount), "cpus", mi_int(f.cpus));
      if (mi_call_apart("euclidean", call, &of, &o)) mi_raise(&o.error); // # nocov: the table was read before
      dt_dist(of, "dm", &dist);
      s.dm = dist.dm;
    }
    if (pz) mi_condition_basis(s.d.z.x, n, pz, &s.cond);
    if (!s.cond.rank) mi_condition_basis(NULL, n, 0, &s.cond);
    s.ps = dt_source(&pm, n, codes, f.seed);
    if (s.cond.rank) {
      double *ss = dbls((size_t) s.cond.rank), again;
      int    *of = ints((size_t) s.cond.rank);
      perm_source_t still = s.ps;
      for (int j = 0; j < s.cond.rank; j++) of[j] = 1;
      permanova_ss(n, s.dm, NULL, s.cond.cols, s.cond.rank, of, NULL, 0, &still, 0, f.cpus, ss, &again);
      s.ss_z = mi_sum(ss, (size_t) s.cond.rank, 0);
    }
  }

  // The global model.
  int   *all = ints((size_t) T), *chosen = ints((size_t) T + 1), n_chosen = 0, testing = s.dm != NULL;
  char  *in = (char *) mi_alloc((size_t) T + 1, 1), *can = (char *) mi_alloc((size_t) T + 1, 1);
  for (int t = 0; t < T; t++) all[t] = t;
  full = fit_terms(&s, all, T);
  if (!full.rank) mi_input_error("formula", NULL, "No candidate varies among the samples (or all are aliased with the `Condition()` terms).");
  double      F0 = f_of(&s, &full, &base), p0 = MI_NA_REAL;
  const char *stop = NULL;
  if (overall && testing && mi_isnan(p0 = step_test(&s, all, T, NULL, 0)))
    mi_warning("The global model has no residual degrees of freedom, so it cannot be tested; selecting without the global test.");
  if (mi_isnan(full.adj))
    mi_warning("The global model has no residual degrees of freedom, so its adjusted R-squared is undefined and is not used as a stopping rule.");
  if (overall && testing && p0 > alpha) {
    stop = "global test not significant";
    mi_warning("The global model is not significant (p = %s > alpha = %s), so no variable was selected.", mi_format_to(p0, 4), mi_format(alpha));
  }

  // Forward selection.
#define SAME_R2 1e-12   // Two that differ by less differ by rounding.
  step_t *steps = (step_t *) mi_alloc((size_t) T + 1, sizeof(step_t));
  int     next = 0;
  fit_t   prev = base;
  memset(in, 0, (size_t) T + 1);
  while (!stop) {
    int   t = -1, any = 0;   // Of the candidates that respect marginality, the best.
    fit_t fit = base;
    mi_terms_addable(&s.d.terms, in, can);
    for (int k = 0; k < T; k++) if (can[k]) {
      void *mark = mi_mark();
      any = 1;
      chosen[n_chosen] = k;
      fit_t one = fit_terms(&s, chosen, n_chosen + 1);
      if (!mi_isnan(one.adj) && (t < 0 || one.adj > fit.adj + SAME_R2)) { t = k; fit = one; }   // (Of two as good, the first.)
      mi_release(mark);
    }
    if (!any) { stop = "no candidates left"; break; }
    if (t < 0) { stop = "adjusted R-squared does not increase"; break; }
    step_t *now = &steps[n_chosen];
    now->name = s.d.terms.terms[t].label;
    now->fit  = fit;
    now->prev = prev;
    now->F    = f_of(&s, &fit, &prev);
    now->p    = MI_NA_REAL;
    next      = 1;
    if (n_chosen >= most) stop = "max_vars reached";
    else if (!(fit.adj > prev.adj + SAME_R2)) stop = "adjusted R-squared does not increase";
    else if (!mi_isnan(full.adj) && fit.adj > full.adj + SAME_R2) stop = "adjusted R-squared would exceed the global model's";
    else {
      now->p = step_test(&s, &t, 1, chosen, n_chosen);
      if (testing && !(now->p <= alpha)) stop = "not significant";
    }
    if (stop) break;
    chosen[n_chosen++] = t;
    in[t] = 1;
    prev  = fit;
    next  = 0;
  }

  mi_node    *out = step_table(steps, n_chosen);
  const char *rhs = n_chosen ? "~" : "~1", *norm = mi_norm_id(y.f.norm);
  for (int k = 0; k < n_chosen; k++) rhs = mi_text("%s%s%s", rhs, k ? " + " : "", steps[k].name);
  mi_node *global = mi_df_new(1), *best = next ? step_table(steps + n_chosen, 1) : NULL;
  mi_df_add(global, "df",            mi_int(full.rank));
  mi_df_add(global, "r_squared",     raw(&full.r2, 1));
  mi_df_add(global, "adj_r_squared", raw(&full.adj, 1));
  mi_df_add(global, "F",             raw(&F0, 1));
  mi_df_add(global, "p_value",       raw(&p0, 1));
  mi_df_built(global);
  if (best) mi_df_built(best);
  mi_node *selected = mi_node_copy(mi_result_pool(), dt_formula(rhs));
  mi_set(selected, "class", mi_string("formula"));
  mi_set(out, "selected",    selected);
  mi_set(out, "global",      global);
  mi_set(out, "stop",        mi_string(stop));
  mi_set(out, "next_best",   best);
  mi_set(out, "method",      mi_string(KINDS[y.kind]));
  mi_set(out, "norm",        y.kind == RDA ? mi_string(norm) : NULL);
  mi_set(out, "n",           mi_int(n));
  mi_set(out, "n_perm",      mi_int(pm.n_perm));
  mi_set(out, "permutation", mi_string(pm.perms ? "supplied matrix" : codes ? "within strata" : "free"));
  mi_set(out, "left_out",    left);
  static const char *const FRAME[] = { "data.frame", NULL };
  mi_new_mieco(&f, out, KIND, NULL, y.kind == RDA && y.f.norm != NORM_NONE ? norm : NULL, FRAME);
  return out;
}

const mi_fn_t FNS_VARPART[] = {
  { "varpart",              run_varpart,      ARGS_VARPART },
  { "varpart_hierarchical", run_hierarchical, ARGS_HIERARCHICAL },
  { "vif",                  run_vif,          ARGS_VIF },
  { "forward_select",       run_forward,      ARGS_FORWARD },
  { NULL, NULL, NULL }
};
