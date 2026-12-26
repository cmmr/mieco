// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The model of a call by name: `formula` (or `groups`), `data`, and a random
// term (lm_model.h). Ported from mieco's own R code (MIT, the owner's):
// da_design(), da_term(), formula_random() and formula_with_random() of
// R/da_design.r, and the beginning of alpha_lm_fit(), R/alpha_tests.r, and of
// alpha_clme_fit(), R/alpha_clme.r. The formulas are formula.h's.

#include "lm_model.h"
#include "dist.h"
#include "stats.h"
#include "call.h"

static int is_null (const mi_node *x) { return !x || x->type == MI_T_NULL; }


//======================================================
// The formula.
//======================================================
void mi_lm_term (mi_frame_t *f) {
  const mi_node *term = mi_frame_value(f, "term");
  int formula = !is_null(mi_frame_value(f, "formula")), groups = !is_null(mi_frame_value(f, "groups"));
  if (!is_null(term)) {
    if (groups) mi_input_error(NULL, NULL, "Give `term` (with `formula`) or `groups` (alone), not both.");
    if (!formula)
      mi_input_error("term", NULL, "`term` names a term of `formula`. Without a `formula`, give `groups`: the model is then `~ groups`.");
    mi_frame_replace(f, "groups", term);
  }
  else if (groups && formula)
    mi_input_error(NULL, NULL, "With `formula`, name its term of interest with `term`, not `groups`. `groups` alone is the model `~ groups`.");
}

void mi_lm_formula (const mi_frame_t *f, int slopes, mi_lm_t *lm) {

  memset(lm, 0, sizeof(*lm));
  const mi_node *x = mi_frame_value(f, "formula");
  if (is_null(x)) return;
  lm->given   = x;
  lm->is_text = x->type == MI_T_STRING;
  if ((!lm->is_text && x->type != MI_T_FORMULA) || x->n != 1 || !x->v.s[0]) return;

  // (A long formula of R's has line breaks.)
  char *s = (char *) mi_text("%s", x->v.s[0]);
  if (!lm->is_text) for (char *c = s; *c; c++) if (*c == '\n') *c = ' ';
  lm->formula = s;

  mi_formula_err_t err = { 0 };
  mi_formula_t     fo;
  if (mi_formula_random(s, slopes, &lm->rnd, &err)) mi_formula_raise(&err);
  if (lm->rnd.found) {
    lm->formula = mi_formula_text(&lm->rnd.fixed);
    lm->is_text = 0;
  }
  else if (!lm->is_text && !mi_formula_parse(s, &fo, &err) && fo.lhs) {
    fo.lhs      = NULL;
    lm->formula = mi_formula_text(&fo);
  }
}

const char *mi_lm_random_text (const mi_lm_t *lm) {
  return lm->rnd.slopes ? mi_expr_text(lm->rnd.term, 1) : mi_text("(1 | %s)", mi_name_code(lm->rnd.group));
}

mi_node *mi_lm_formula_node (const mi_lm_t *lm) {
  mi_node *x = mi_string(lm->rnd.found ? mi_text("%s + %s", lm->formula, mi_lm_random_text(lm)) : lm->formula);
  x->type = MI_T_FORMULA;
  mi_set(x, "class", mi_string("formula"));
  return x;
}


//======================================================
// The metadata, and `groups`.
//======================================================
void mi_lm_data (const mi_frame_t *f, const char *const *samples, int n, const char *ref, const char *such, mi_lm_t *lm) {

  const mi_node   *g = mi_frame_value(f, "groups"), *values = NULL;
  mi_formula_err_t err = { 0 };
  mi_data_t        d;
  int             *rows = NULL;
  lm->n       = n;
  lm->samples = samples;
  if (is_null(g)) g = NULL;
  if (!lm->given && !g) mi_input_error("formula", NULL, "`formula` or `groups` is required, such as %s.", such);

  if (mi_data_read(mi_frame_value(f, "data"), &d, &err)) mi_formula_raise(&err);
  if (d.node && mi_match_rows(samples, n, d.rows, d.n, ref, "`data`", "row", &rows, &err)) mi_formula_raise(&err);

  // `groups`: the name of a column, or values, which become the column `group`.
  if (g) {
    if (!mi_is_atomic(g) || mi_node_attr(g, "dim"))
      mi_input_error("groups", NULL, "`groups` must be the name of a column of `data`, or a vector with one value per sample.");
    if (g->type == MI_T_STRING && g->n == 1 && g->v.s[0] && d.node && mi_data_column(d.node, g->v.s[0])) lm->groups = g->v.s[0];
    else {
      if (lm->given) mi_input_error("term", NULL, "`term` must name the term of interest: a column of `data` in `formula`.");
      if (d.node && mi_data_column(d.node, "group"))
        mi_input_error("data", NULL, "`data` already has a column named \"group\": give `groups` as the name of a column of `data`.");
      if (mi_per_sample(g, "groups", &d, rows, samples, n, ref, &values, &err)) mi_formula_raise(&err);
      lm->groups = "group";
    }
    if (!lm->given) lm->formula = mi_text("~%s", mi_name_code(lm->groups));
  }
  if (!d.node && !values) mi_input_error("data", NULL, "`data` is required: a data.frame of sample metadata.");

  // (The names that R's data.frame() gives the rows.)
  const char **names = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
  for (int i = 0; i < n; i++) names[i] = d.rows ? d.rows[rows[i]] : mi_text("%d", (rows ? rows[i] : i) + 1);
  mi_node *own = values && !d.node ? mi_node_attr(values, "names") : NULL;
  if (own && own->type == MI_T_STRING && !mi_any_missing(own)) {
    int *at, k = 0;
    mi_match_names(own->v.s, n, own->v.s, n, &at);
    while (k < n && at[k] == k) k++;
    if (k == n) names = own->v.s;
  }
  lm->rows = names;
  mi_node *data = d.node ? mi_take_frame(d.node, rows, n, NULL) : mi_df_new(n);
  if (values) {
    // (data.frame() takes the names of its one column.)
    mi_node *v = mi_node_copy(mi_result_pool(), values);
    if (!d.node) mi_node_set_attr(mi_result_pool(), v, "names", NULL);
    mi_df_add(data, "group", v);
  }
  lm->data = data;
}


//======================================================
// The design (da_design()).
//======================================================
void mi_lm_design (mi_lm_t *lm, const char *what, int warn) {

  static const char *const MSG = "`formula` must be a formula, such as `~ status + age`.";
  mi_formula_err_t err = { 0 };
  if (!lm->formula) mi_input_error("formula", NULL, "%s", MSG);
  if (lm->is_text) {
    mi_formula_t fo;
    if (mi_formula_read(lm->formula, lm->data, MSG, &fo, &err)) mi_formula_raise(&err);
    lm->formula = mi_formula_text(&fo);
  }
  if (mi_da_design(lm->formula, lm->data, lm->groups, NULL, 0, what, lm->standardize, &lm->d, &err)) mi_formula_raise(&err);
  if (lm->d.deficient && warn)
    mi_warning("The design is rank deficient: some of its columns are combinations of others, so their coefficients are not unique.");

  // The variables as the model has them: categories as factors.
  mi_node *data = mi_df_new(lm->n);
  for (size_t k = 0; k < lm->data->n; k++) {
    const char *nm = mi_data_name(lm->data, (int) k);
    int         v  = mi_lm_frame_factor(lm, nm);
    mi_node    *x  = lm->data->v.list[k];
    if (v >= 0) {
      const mi_column_t *c = &lm->d.frame.col[v];
      mi_factor_t g = { lm->n, (int *) c->code, c->n_levels, c->levels, 0, NULL, -1 };
      x = mi_factor_node(&g);
    }
    else if (lm->standardize && mi_is_numeric(x)) for (int j = 0; j < lm->d.terms.n_vars; j++) if (lm->d.terms.vars[j].kind == MI_V_COLUMN && strcmp(lm->d.terms.vars[j].text, nm) == 0) {
      mi_node *z = mi_node_new(mi_result_pool(), MI_T_DOUBLE, x->n);
      double   c, s;
      mi_scale(mi_doubles(x), x->n, 1, 1, 1, z->v.d, &c, &s);
      x = z;
    }
    mi_df_add(data, nm, x);
  }
  lm->data = data;
}

int mi_lm_frame_factor (const mi_lm_t *lm, const char *name) {
  const mi_terms_t *t = &lm->d.terms;
  for (int v = 0; v < t->n_vars; v++) if (lm->d.frame.col[v].category && strcmp(t->vars[v].text, name) == 0) return v;
  return -1;
}

const mi_node *mi_lm_column (const mi_lm_t *lm, const char *name) { return mi_data_column(lm->data, name); }

mi_node *mi_lm_levels (const mi_lm_t *lm) {
  const mi_terms_t *t = &lm->d.terms;
  int n = 0, k = 0;
  for (int v = 0; v < t->n_vars; v++) n += lm->d.frame.col[v].category;
  mi_node *out = mi_node_new(mi_result_pool(), MI_T_LIST, (size_t) n);
  mi_node_set_attr(mi_result_pool(), out, "names", mi_node_new(mi_result_pool(), MI_T_STRING, (size_t) n));
  for (int v = 0; v < t->n_vars; v++) if (lm->d.frame.col[v].category)
    mi_node_set(mi_result_pool(), out, (size_t) k++, t->vars[v].text, mi_strings(lm->d.frame.col[v].levels, lm->d.frame.col[v].n_levels));
  return out;
}

int mi_lm_codes (const mi_node *x, const char *name, int **codes) {
  mi_factor_t g;
  if (x->type != MI_T_STRING) mi_factor_read(x, name, &g);   // (Of a class without a text here: an error.)
  mi_factor_read(mi_node_wrap(NULL, MI_T_STRING, mi_labels(x), x->n), name, &g);
  *codes = (int *) mi_alloc(x->n + 1, sizeof(int));
  for (size_t i = 0; i < x->n; i++) (*codes)[i] = g.code[i] + 1;
  return g.n_levels;
}


//======================================================
// Values with names, and adjusted p-values.
//======================================================
static mi_node *named (mi_node *x, const char *const *names) {
  mi_set(x, "names", mi_strings(names, (int) x->n));
  return x;
}

mi_node *mi_named_dbls (const double *v, int n, const char *const *names) {
  return named(mi_node_copy(mi_result_pool(), mi_node_wrap(NULL, MI_T_DOUBLE, v, (size_t) n)), names);
}

mi_node *mi_named_ints (const int *v, int n, const char *const *names) { return named(mi_ints(v, n), names); }

void mi_adjust_runs (const double *p, int families, int step, int size, int stride, const char *method, double *out) {
  int     code = mi_p_adjust_method(method);
  double *q    = (double *) mi_alloc((size_t) size + 1, sizeof(double)), *work = (double *) mi_alloc(mi_p_adjust_wlen(size), sizeof(double));
  for (int k = 0; k < families; k++) {
    int m = 0;
#define AT(i) ((size_t) k * (size_t) step + (size_t) (i) * (size_t) stride)
    for (int i = 0; i < size; i++) if (!mi_isnan(p[AT(i)])) q[m++] = p[AT(i)];
    mi_p_adjust(q, m, code, m, q, work);
    m = 0;
    for (int i = 0; i < size; i++) out[AT(i)] = mi_isnan(p[AT(i)]) ? p[AT(i)] : q[m++];
#undef AT
  }
}
