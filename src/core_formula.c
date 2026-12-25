// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The core's model formulas (core/formula.h), for the tests that compare
// them with the vectors of plans/formula_spec.md (test-core_formula.r). No R
// function of mieco's calls this.

#include "mieco.h"
#include "formula.h"


//======================================================
// R's objects as nodes and back: vectors, lists and the
// attributes that a data frame has.
//======================================================
static mi_node *to_node (SEXP x) {
  static const char *const ATTR[] = { "names", "levels", "class", "row.names", "dim" };
  size_t   n    = (size_t) xlength(x);
  mi_node *node = NULL;
  switch (TYPEOF(x)) {
    case LGLSXP:  node = mi_node_wrap(NULL, MI_T_LOGICAL, LOGICAL(x), n); break;
    case INTSXP:  node = mi_node_wrap(NULL, MI_T_INTEGER, INTEGER(x), n); break;
    case REALSXP: node = mi_node_wrap(NULL, MI_T_DOUBLE,  REAL(x),    n); break;
    case STRSXP:
      node = mi_node_new(NULL, MI_T_STRING, n);
      for (size_t i = 0; i < n; i++) {
        SEXP s = STRING_ELT(x, (R_xlen_t) i);
        node->v.s[i] = s == NA_STRING ? NULL : translateCharUTF8(s);
      }
      break;
    case VECSXP:
      node = mi_node_new(NULL, MI_T_LIST, n);
      for (size_t i = 0; i < n; i++) node->v.list[i] = to_node(VECTOR_ELT(x, (R_xlen_t) i));
      break;
    default: return mi_node_null(NULL);
  }
  for (int k = 0; k < 5; k++) {
    SEXP a = getAttrib(x, install(ATTR[k]));
    if (!isNull(a)) mi_node_set_attr(NULL, node, ATTR[k], to_node(a));
  }
  return node;
}

static SEXP from_node (const mi_node *node) {
  SEXP x = R_NilValue;
  R_xlen_t n = (R_xlen_t) node->n;
  switch (node->type) {
    case MI_T_LOGICAL: x = PROTECT(allocVector(LGLSXP,  n)); if (n) memcpy(LOGICAL(x), node->v.i, node->n * sizeof(int));    break;
    case MI_T_INTEGER: x = PROTECT(allocVector(INTSXP,  n)); if (n) memcpy(INTEGER(x), node->v.i, node->n * sizeof(int));    break;
    case MI_T_DOUBLE:  x = PROTECT(allocVector(REALSXP, n)); if (n) memcpy(REAL(x),    node->v.d, node->n * sizeof(double)); break;
    case MI_T_STRING:
      x = PROTECT(allocVector(STRSXP, n));
      for (R_xlen_t i = 0; i < n; i++) SET_STRING_ELT(x, i, node->v.s[i] ? mkCharCE(node->v.s[i], CE_UTF8) : NA_STRING);
      break;
    case MI_T_LIST:
      x = PROTECT(allocVector(VECSXP, n));
      for (R_xlen_t i = 0; i < n; i++) SET_VECTOR_ELT(x, i, from_node(node->v.list[i]));
      break;
    default: return R_NilValue;
  }
  for (int k = 0; k < node->n_attr; k++) {
    SEXP a = PROTECT(from_node(node->attr[k]));
    setAttrib(x, install(node->attr_name[k]), a);
    UNPROTECT(1);
  }
  UNPROTECT(1);
  return x;
}


//======================================================
// Arguments and results, by name.
//======================================================
static mi_node *new_list (int n) { return mi_node_new(NULL, MI_T_LIST, (size_t) n); }

static const char *text_arg (const mi_node *args, const char *name) {
  const mi_node *x = mi_node_get(args, name);
  return x && x->type == MI_T_STRING && x->n ? x->v.s[0] : NULL;
}

static int int_arg (const mi_node *args, const char *name) {
  const mi_node *x = mi_node_get(args, name);
  return !x || !x->n ? 0 : x->type == MI_T_DOUBLE ? (int) x->v.d[0] : x->type == MI_T_STRING || x->type == MI_T_LIST ? 0 : x->v.i[0];
}

static mi_node *strings_node (const char *const *s, int n) {
  mi_node *x = mi_node_new(NULL, MI_T_STRING, (size_t) n);
  for (int k = 0; k < n; k++) x->v.s[k] = s[k];
  return x;
}

static mi_node *ints_node (const int *v, int n, int plus) {
  mi_node *x = mi_node_new(NULL, MI_T_INTEGER, (size_t) n);
  for (int k = 0; k < n; k++) x->v.i[k] = v[k] + plus;
  return x;
}

static mi_node *error_node (const mi_formula_err_t *err) {
  static const char *const STAGE[] = { "", "parse", "terms", "outside", "design" };
  mi_node *e = new_list(5), *out = new_list(1);
  mi_node_set(NULL, e, 0, "stage",   mi_node_string(NULL, STAGE[err->kind]));
  mi_node_set(NULL, e, 1, "message", mi_node_string(NULL, err->text));
  mi_node_set(NULL, e, 2, "arg",     err->arg ? mi_node_string(NULL, err->arg) : mi_node_null(NULL));
  mi_node_set(NULL, e, 3, "class",   mi_node_string(NULL, err->cls ? err->cls : "mieco_input_error"));
  mi_node_set(NULL, e, 4, "columns", err->n_columns ? strings_node(err->columns, err->n_columns) : mi_node_null(NULL));
  mi_node_set(NULL, out, 0, "error", e);
  return out;
}

static mi_node *labels_node (const mi_terms_t *t) {
  mi_node *x = mi_node_new(NULL, MI_T_STRING, (size_t) t->n_terms);
  for (int k = 0; k < t->n_terms; k++) x->v.s[k] = t->terms[k].label;
  return x;
}


//======================================================
// sexp_what: what to do (below).
// sexp_args: a named list of its arguments, among them
//            the settings of mi_formula_opts_t.
// Returns a list, of results or with one element, error.
//======================================================
SEXP C_core_formula (SEXP sexp_what, SEXP sexp_args) {

  const char    *what = CHAR(asChar(sexp_what));
  const mi_node *args = to_node(sexp_args);
  const mi_node *data = mi_node_get(args, "data");
  const char    *text = text_arg(args, "formula");
  mi_node       *out  = NULL;
  mi_formula_err_t err;
  int status = MI_F_OK;
  memset(&err, 0, sizeof(err));
  if (data && data->type != MI_T_LIST) data = NULL;

  mi_formula_opts_t o;
  memset(&o, 0, sizeof(o));
  const mi_node *rows = mi_node_get(args, "rows");
  const char    *na   = text_arg(args, "na");
  if (rows && rows->type == MI_T_INTEGER) { o.rows = rows->v.i; o.n_rows = (int) rows->n; }
  o.na                = !na ? MI_NA_OMIT : strcmp(na, "fail") == 0 ? MI_NA_FAIL : strcmp(na, "pass") == 0 ? MI_NA_PASS : MI_NA_OMIT;
  o.keep_order        = int_arg(args, "keep_order");
  o.no_dot            = int_arg(args, "no_dot");
  o.no_offset         = int_arg(args, "no_offset");
  o.plain_errors      = int_arg(args, "plain_errors");
  o.max_terms         = int_arg(args, "max_terms");
  o.standardize       = int_arg(args, "standardize");
  o.drop_levels       = int_arg(args, "drop_levels");
  o.drop_logical      = int_arg(args, "drop_logical");
  o.xlevels           = mi_node_get(args, "xlevels");
  o.contrasts         = text_arg(args, "contrasts");
  o.contrasts_ordered = text_arg(args, "contrasts_ordered");

  mi_formula_t     f;
  mi_terms_t       t, left;
  mi_model_frame_t mf;
  mi_design_t      d;

  // The formula as text; its terms; its design too; its droppable terms; and
  // the model without the terms `drop`.
  if (strcmp(what, "text") == 0) {
    status = mi_formula_parse(text, &f, &err);
    if (!status) { out = new_list(1); mi_node_set(NULL, out, 0, "text", mi_node_string(NULL, mi_formula_text(&f))); }
  }
  else if (strcmp(what, "terms") == 0 || strcmp(what, "design") == 0 || strcmp(what, "scope") == 0 || strcmp(what, "drop") == 0) {
    out    = new_list(5);
    status = mi_formula_parse(text, &f, &err);
    if (!status) status = mi_formula_terms(&f, data, &o, &t, &err);
    if (!status) {
      mi_node_set(NULL, out, 0, "terms", mi_terms_node(NULL, &t));
      mi_node_set(NULL, out, 1, "text",  mi_node_string(NULL, mi_terms_text(&t, NULL)));
    }
    if (!status && strcmp(what, "scope") == 0) {
      char    *can = (char *) R_alloc((size_t) t.n_terms + 1, 1);
      mi_node *s   = mi_node_new(NULL, MI_T_STRING, (size_t) mi_terms_droppable(&t, can));
      for (int k = 0, m = 0; k < t.n_terms; k++) if (can[k]) s->v.s[m++] = t.terms[k].label;
      mi_node_set(NULL, out, 2, "droppable", s);
    }
    if (!status && strcmp(what, "drop") == 0) {
      const mi_node *w    = mi_node_get(args, "drop");
      char          *drop = (char *) R_alloc((size_t) t.n_terms + 1, 1);
      memset(drop, 0, (size_t) t.n_terms + 1);
      for (size_t k = 0; k < w->n; k++) drop[w->v.i[k] - 1] = 1;
      mi_terms_drop(&t, drop, &left);
      mi_node_set(NULL, out, 0, "terms", mi_terms_node(NULL, &left));
      mi_node_set(NULL, out, 1, "text",  mi_node_string(NULL, mi_terms_text(&t, drop)));
    }
    if (!status && strcmp(what, "design") == 0) {
      status = mi_model_frame(&t, data, &o, &mf, &err);
      if (!status) status = mi_model_matrix(&t, &mf, &o, &d, &err);
      if (!status) {
        mi_node_set(NULL, out, 2, "design", mi_design_node(NULL, &d));
        mi_node_set(NULL, out, 3, "rows",   ints_node(mf.rows, mf.n, 1));
      }
    }
  }

  else if (strcmp(what, "names") == 0) {
    const mi_node *x    = mi_node_get(args, "x");
    mi_node       *code = mi_node_new(NULL, MI_T_STRING, x->n), *back = mi_node_new(NULL, MI_T_STRING, x->n);
    for (size_t k = 0; k < x->n; k++) { code->v.s[k] = mi_name_code(x->v.s[k]); back->v.s[k] = mi_label_column(code->v.s[k]); }
    out = new_list(2);
    mi_node_set(NULL, out, 0, "code", code);
    mi_node_set(NULL, out, 1, "back", back);
  }

  else if (strcmp(what, "contrasts") == 0) {
    const mi_node *levels = mi_node_get(args, "levels");
    double        *x      = NULL;
    const char   **suffix = NULL;
    int n = (int) levels->n, ok = mi_contrasts(o.contrasts, n, levels->v.s, &x, &suffix);
    out = new_list(3);
    mi_node_set(NULL, out, 0, "ok", mi_node_integer(NULL, ok));
    if (ok > 0) {
      mi_node_set(NULL, out, 1, "x",      mi_node_wrap(NULL, MI_T_DOUBLE, x, (size_t) n * (size_t) (n - 1)));
      mi_node_set(NULL, out, 2, "suffix", strings_node(suffix, n - 1));
    }
  }

  else if (strcmp(what, "mean") == 0) {
    const mi_node *x = mi_node_get(args, "x");
    out = new_list(1);
    mi_node_set(NULL, out, 0, "mean", mi_node_double(NULL, mi_mean_exact(x->v.d, (int) x->n)));
  }

  else if (strcmp(what, "model_design") == 0) {
    mi_model_design_t m;
    status = mi_model_design(text, data, text_arg(args, "strata"), o.rows, o.n_rows, int_arg(args, "allow_empty"), &m, &err);
    if (!status) {
      out = new_list(4);
      mi_node_set(NULL, out, 0, "term_labels", labels_node(&m.terms));
      mi_node_set(NULL, out, 1, "x",           mi_design_node(NULL, &m.x));
      if (m.has_z)  mi_node_set(NULL, out, 2, "z",      mi_design_node(NULL, &m.z));
      if (m.strata) mi_node_set(NULL, out, 3, "strata", ints_node(m.strata, m.x.n, 0));
    }
  }

  else if (strcmp(what, "da_design") == 0) {
    mi_da_design_t m;
    status = mi_da_design(text, data, text_arg(args, "groups"), o.rows, o.n_rows, "A linear model", o.standardize, &m, &err);
    if (!status) {
      mi_node *xlev = new_list(m.x.n_contrasts), *fac = new_list(m.n_factors);
      for (int v = 0, k = 0; v < m.terms.n_vars; v++) if (m.frame.col[v].category)
        mi_node_set(NULL, xlev, (size_t) k++, m.terms.vars[v].text, strings_node(m.frame.col[v].levels, m.frame.col[v].n_levels));
      for (int k = 0; k < m.n_factors; k++) {
        const mi_da_factor_t *g = &m.factors[k];
        mi_node *x = mi_node_new(NULL, MI_T_INTEGER, (size_t) (3 + g->n_levels + m.x.n));
        x->v.i[0] = g->standard;
        x->v.i[1] = g->rebase;
        x->v.i[2] = g->n_levels;
        memcpy(x->v.i + 3,               g->column, (size_t) g->n_levels * sizeof(int));
        memcpy(x->v.i + 3 + g->n_levels, g->code,   (size_t) m.x.n * sizeof(int));
        fac->v.list[k] = x;
      }
      out = new_list(6);
      mi_node_set(NULL, out, 0, "term_labels", labels_node(&m.terms));
      mi_node_set(NULL, out, 1, "x",           mi_design_node(NULL, &m.x));
      mi_node_set(NULL, out, 2, "xlevels",     xlev);
      mi_node_set(NULL, out, 3, "intercept",   mi_node_integer(NULL, m.intercept));
      mi_node_set(NULL, out, 4, "factors",     fac);
      mi_node_set(NULL, out, 5, "term",        mi_node_integer(NULL, m.term));
    }
  }

  else if (strcmp(what, "batch_covariates") == 0) {
    const mi_node *rn = mi_node_get(args, "row_names");
    status = mi_batch_covariates(text, data, o.rows, o.n_rows, rn && rn->type == MI_T_STRING ? rn->v.s : NULL, &d, &err);
    if (!status) { out = new_list(1); mi_node_set(NULL, out, 0, "x", mi_design_node(NULL, &d)); }
  }

  else if (strcmp(what, "formula_random") == 0) {
    mi_random_t r;
    status = mi_formula_random(text, int_arg(args, "slopes"), &r, &err);
    if (!status) {
      out = new_list(6);
      mi_node_set(NULL, out, 0, "fixed", mi_node_string(NULL, r.found ? mi_formula_text(&r.fixed) : text));
      if (r.found)  mi_node_set(NULL, out, 1, "random", mi_node_string(NULL, r.group));
      if (r.slopes) {
        mi_node_set(NULL, out, 2, "slopes", mi_node_string(NULL, mi_expr_text(r.slopes, 1)));
        mi_node_set(NULL, out, 3, "term",   mi_node_string(NULL, mi_expr_text(r.term, 1)));
        mi_node_set(NULL, out, 4, "diag",   mi_node_logical(NULL, r.diag));
        if (data) {
          status = mi_random_slopes(&r, data, o.rows, o.n_rows, &d, &err);
          if (!status) mi_node_set(NULL, out, 5, "z", mi_design_node(NULL, &d));
        }
      }
    }
  }

  else if (strcmp(what, "schema_model") == 0) {
    status = mi_formula_from_parts(mi_node_get(args, "model"), data, &text, &err);
    if (!status) { out = new_list(1); mi_node_set(NULL, out, 0, "text", mi_node_string(NULL, text)); }
  }

  // The error as a caller of the core gets it.
  else if (strcmp(what, "raise") == 0) {
    status = mi_formula_parse(text, &f, &err);
    if (!status) status = mi_formula_terms(&f, data, &o, &t, &err);
    if (status) mi_formula_raise(&err);
    out = new_list(0);
  }

  else error("C_core_formula: %s", what);

  return from_node(status ? error_node(&err) : out);
}
