// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The model frame: a value per row for each variable of a formula, from a
// data frame's node.
//
// Written from plans/formula_spec.md (section 5) and its test vectors only:
// see formula.h.

#include "formula.h"


//======================================================
// A data frame's node: a list of columns with `names`,
// or NULL.
//======================================================
void mi_data_dim (const mi_node *data, int *n, int *p) {
  *n = -1;
  *p = 0;
  if (!data || data->type != MI_T_LIST || data->n > INT_MAX) return;
  *p = (int) data->n;
  if (*p) {
    size_t m = data->v.list[0]->n;
    const mi_node *dim = mi_node_attr(data->v.list[0], "dim");
    if (dim && dim->type == MI_T_INTEGER && dim->n) m = (size_t) dim->v.i[0];
    *n = m <= INT_MAX ? (int) m : -1;
    return;
  }
  // Without columns, its row names; R's short form of 1 .. n is c(NA, -n).
  const mi_node *rn = mi_node_attr(data, "row.names");
  *n = !rn ? 0 : rn->type == MI_T_INTEGER && rn->n == 2 && rn->v.i[0] == MI_NA_INT ? abs(rn->v.i[1]) : (int) rn->n;
}

const char *mi_data_name (const mi_node *data, int k) {
  const mi_node *names = mi_node_attr(data, "names");
  return names && names->type == MI_T_STRING && (size_t) k < names->n ? names->v.s[k] : NULL;
}

const mi_node *mi_data_column (const mi_node *data, const char *name) {
  return data ? mi_node_get(data, name) : NULL;
}

static const char *join (const char *a, const char *b, const char *c) {
  mi_text_t t = { NULL, 0, 0 };
  mi_text_adds(&t, a);
  mi_text_adds(&t, b);
  mi_text_adds(&t, c);
  return mi_text_end(&t);
}


//======================================================
// Sums as exact as twice double's precision makes them
// (Knuth's two-sum, Dekker's product): what R has from
// its long double sums on x86 but for the last bit now
// and then, and the same bits on every machine, those
// without a long double included.
//======================================================
static double sum_exact (const double *x, int n, double *rest) {
  double s = 0, e = 0;
  for (int k = 0; k < n; k++) {
    double t = s + x[k], b = t - s;
    e += (s - (t - b)) + (x[k] - b);
    s  = t;
  }
  *rest = mi_isfinite(s) ? e : 0;
  return s;
}

double mi_mean_exact (const double *x, int n) {
  double e, s = sum_exact(x, n, &e), q = s / n;
  if (!mi_isfinite(s) || fabs(s) > 1e290) return q;
  // What q * n leaves of s: q's halves times n are exact for n below 2^27.
  double c = 134217729.0 * q, hi = c - (c - q), lo = q - hi;
  return q + (((s - hi * n) - lo * n) + e) / n;
}


//======================================================
// A column's values.
//======================================================
static int row_of (const mi_formula_opts_t *o, int k) { return o->rows ? o->rows[k] : k; }

// Its numbers (a logical's 0 and 1), or NULL if it has none.
static double *numbers_of (const mi_node *x, const mi_formula_opts_t *o, int n) {
  if (x->type != MI_T_DOUBLE && x->type != MI_T_LOGICAL &&
      (x->type != MI_T_INTEGER || mi_node_attr(x, "levels"))) return NULL;
  double *v = (double *) mi_alloc((size_t) n + 1, sizeof(double));
  for (int k = 0; k < n; k++) {
    int r = row_of(o, k);
    v[k] = x->type == MI_T_DOUBLE ? x->v.d[r] : x->v.i[r] == MI_NA_INT ? MI_NA_REAL : x->v.i[r];
  }
  if (o->standardize && x->type != MI_T_LOGICAL && n) {
    double m = mi_mean_exact(v, n), e;
    double *sq = (double *) mi_alloc((size_t) n, sizeof(double));
    for (int k = 0; k < n; k++) { v[k] -= m; sq[k] = v[k] * v[k]; }
    double s = sum_exact(sq, n, &e);
    s = sqrt((s + e) / (n > 1 ? n - 1 : 1));
    for (int k = 0; k < n; k++) v[k] /= s;
  }
  return v;
}

static int cmp_text (const void *a, const void *b) {
  return strcmp(*(const char *const *) a, *(const char *const *) b);
}

// A value as the text by which it is matched to a fit's levels.
static const char *value_text (const mi_node *x, int r) {
  if (x->type == MI_T_STRING)  return x->v.s[r];
  if (x->type == MI_T_LOGICAL) return x->v.i[r] == MI_NA_INT ? NULL : x->v.i[r] ? "TRUE" : "FALSE";
  const mi_node *levels = mi_node_attr(x, "levels");
  if (levels && levels->type == MI_T_STRING) {
    int i = x->v.i[r];
    if (i < 1 || (size_t) i > levels->n) return NULL;
    return levels->v.s[i - 1] ? levels->v.s[i - 1] : "NA";
  }
  // spec: how a number is matched is not said: here, by its text (3.3).
  double v = x->type == MI_T_DOUBLE ? x->v.d[r] : x->v.i[r] == MI_NA_INT ? MI_NA_REAL : x->v.i[r];
  if (mi_isnan(v)) return NULL;
  mi_expr_t *e = mi_expr_new(MI_E_NUMBER, NULL, NULL);
  e->num = fabs(v);
  return join(v < 0 ? "-" : "", mi_expr_text(e, 0), "");
}

static int fit_levels (const mi_node *x, const char *name, const mi_node *levels, const mi_formula_opts_t *o, int n,
                       mi_column_t *col, mi_formula_err_t *err) {
  mi_names_t lev = { NULL, 0, 0 }, unknown = { NULL, 0, 0 };
  for (size_t k = 0; k < levels->n; k++) mi_names_add(&lev, levels->v.s[k] ? levels->v.s[k] : "NA");
  int *code = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  for (int k = 0; k < n; k++) {
    const char *v = value_text(x, row_of(o, k));
    code[k] = v ? mi_names_find(&lev, v) : -1;
    if (v && code[k] < 0) mi_names_add(&unknown, v);
  }
  if (unknown.n) {
    qsort((void *) unknown.s, (size_t) unknown.n, sizeof(char *), cmp_text);
    mi_text_t t = { NULL, 0, 0 };
    mi_text_adds(&t, "factor ");
    mi_text_adds(&t, name);
    mi_text_adds(&t, " has new levels ");
    for (int k = 0; k < unknown.n; k++) { if (k) mi_text_adds(&t, ", "); mi_text_adds(&t, unknown.s[k]); }
    return mi_formula_fail(err, MI_F_DATA, "data", mi_text_end(&t));
  }
  col->category = 1;
  col->code     = code;
  col->levels   = lev.s;
  col->n_levels = lev.n;
  // spec: whether a fit's ordered factor stays one when the new values are
  // text is not said: here it is what the new column is.
  col->ordered  = mi_node_inherits(x, "ordered");
  return MI_F_OK;
}

int mi_column_read (const mi_node *x, const char *name, const mi_formula_opts_t *opts,
                    mi_column_t *col, mi_formula_err_t *err) {

  static const mi_formula_opts_t DEFAULTS;
  const mi_formula_opts_t *o = opts ? opts : &DEFAULTS;
  int n = o->rows ? o->n_rows : (int) x->n;
  memset(col, 0, sizeof(*col));

  // spec: matrix columns, which R has, are left out there (5.1).
  const mi_node *levels = mi_node_attr(x, "levels");
  if (mi_node_attr(x, "dim") || (x->type != MI_T_DOUBLE && x->type != MI_T_INTEGER && x->type != MI_T_LOGICAL && x->type != MI_T_STRING))
    return mi_formula_fail(err, MI_F_DATA, "data", join("Column '", name, "' of `data` must have one number, text or logical value per row."));

  const mi_node *fit = o->xlevels ? mi_node_get(o->xlevels, name) : NULL;
  if (fit && fit->type == MI_T_STRING) return fit_levels(x, name, fit, o, n, col, err);

  if (x->type == MI_T_DOUBLE || (x->type == MI_T_INTEGER && !levels)) {
    col->x = numbers_of(x, o, n);
    return MI_F_OK;
  }

  int *code     = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  col->category = 1;
  col->code     = code;

  if (x->type == MI_T_LOGICAL) {
    static const char *const BOTH[] = { "FALSE", "TRUE" };
    col->logical  = 1;
    col->n_levels = 2;
    col->levels   = (const char **) mi_alloc(2, sizeof(char *));
    memcpy((void *) col->levels, BOTH, sizeof(BOTH));
    for (int k = 0; k < n; k++) { int v = x->v.i[row_of(o, k)]; code[k] = v == MI_NA_INT ? -1 : v != 0; }
  }
  else if (x->type == MI_T_INTEGER) {
    col->ordered  = mi_node_inherits(x, "ordered");
    col->n_levels = (int) levels->n;
    col->levels   = (const char **) mi_alloc(levels->n + 1, sizeof(char *));
    if (levels->n) memcpy((void *) col->levels, levels->v.s, levels->n * sizeof(char *));
    for (int k = 0; k < n; k++) { int v = x->v.i[row_of(o, k)]; code[k] = v >= 1 && v <= col->n_levels ? v - 1 : -1; }
  }
  // Text: its distinct values, sorted by their bytes (5.3).
  else {
    const char **s = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
    int m = 0, u = 0;
    for (int k = 0; k < n; k++) { const char *v = x->v.s[row_of(o, k)]; if (v) s[m++] = v; }
    qsort((void *) s, (size_t) m, sizeof(char *), cmp_text);
    for (int k = 0; k < m; k++) if (!u || strcmp(s[u - 1], s[k]) != 0) s[u++] = s[k];
    col->levels   = s;
    col->n_levels = u;
    for (int k = 0; k < n; k++) {
      const char *v = x->v.s[row_of(o, k)], **at = v ? (const char **) bsearch(&v, s, (size_t) u, sizeof(char *), cmp_text) : NULL;
      code[k] = at ? (int) (at - s) : -1;
    }
  }
  return MI_F_OK;
}


//======================================================
// Arithmetic, row by row (section 5.4).
//======================================================
static double power (double x, double y) {
  if (y == 0 || x == 1) return 1;
  if (mi_isnan(x)) return x;
  if (mi_isnan(y)) return y;
  if (y == 2) return x * x;
  return pow(x, y);
}

static double calculate (int op, double x, double y) {
  if (op == MI_E_POW) x = power(x, y);
  else if (mi_isnan(x)) return x;
  else if (mi_isnan(y)) return y;
  else switch (op) {
    case MI_E_PLUS:  x = x + y; break;
    case MI_E_MINUS: x = x - y; break;
    case MI_E_MUL:   x = x * y; break;
    case MI_E_DIV:   x = x / y; break;
    case MI_E_IDIV:  x = floor(x / y); break;
    default: {   // MI_E_MOD
      if (y == 0) return NAN;
      double r = fmod(x, y);
      x = r != 0 && (r < 0) != (y < 0) ? r + y : r;
    }
  }
  // One NaN for what is no number, whatever the machine's own is; a missing
  // value stays what it was.
  return mi_isnan(x) && !mi_is_na(x) ? NAN : x;
}

static double *evaluate (const mi_expr_t *e, const char *whole, const mi_node *data, const mi_formula_opts_t *o, int n,
                         mi_formula_err_t *err) {

  const mi_expr_t **spine;
  int     m;
  double *v = NULL;
  e = mi_expr_spine(e, &spine, &m);

  if (e->op == MI_E_NAME) {
    const mi_node *x = mi_data_column(data, e->name);
    v = x && !mi_node_attr(x, "dim") ? numbers_of(x, o, n) : NULL;
    if (!v) {
      // spec: this error has no wording there.
      mi_formula_fail(err, MI_F_DATA, "formula",
                      join(join("`formula` can't hold `", whole, "`: '"), e->name, "' is not a numeric column of `data`."));
      return NULL;
    }
  }
  else if (e->op == MI_E_NUMBER) {
    // spec: an I() that names no column is not described: here its value
    // stands in every row.
    v = (double *) mi_alloc((size_t) n + 1, sizeof(double));
    for (int k = 0; k < n; k++) v[k] = e->num;
  }
  else {   // MI_E_PAREN, MI_E_PLUS1, MI_E_MINUS1
    v = evaluate(e->l, whole, data, o, n, err);
    if (v && e->op == MI_E_MINUS1) for (int k = 0; k < n; k++) if (!mi_isnan(v[k])) v[k] = -v[k];
  }
  for (int j = 0; j < m && v; j++) {
    const double *y = evaluate(spine[j]->r, whole, data, o, n, err);
    if (!y) return NULL;
    for (int k = 0; k < n; k++) v[k] = calculate(spine[j]->op, v[k], y[k]);
  }
  return v;
}


//======================================================
// The frame.
//======================================================

// Of the frame's rows, those that `keep` lists; and, with `drop`, without
// the levels that then don't occur.
static void subset (mi_column_t *c, const int *keep, int n, int drop) {

  if (!c->category) {
    double *x = (double *) mi_alloc((size_t) n + 1, sizeof(double));
    for (int k = 0; k < n; k++) x[k] = c->x[keep[k]];
    c->x = x;
    return;
  }

  int *code = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  int *to   = (int *) mi_alloc((size_t) c->n_levels + 1, sizeof(int));
  memset(to, 0, ((size_t) c->n_levels + 1) * sizeof(int));
  for (int k = 0; k < n; k++) { code[k] = c->code[keep[k]]; if (code[k] >= 0) to[code[k]] = 1; }
  c->n_used = 0;
  for (int j = 0; j < c->n_levels; j++) c->n_used += to[j];
  c->code = code;
  if (!drop || c->n_used == c->n_levels) return;

  const char **levels = (const char **) mi_alloc((size_t) c->n_used + 1, sizeof(char *));
  int m = 0;
  for (int j = 0; j < c->n_levels; j++) if (to[j]) { levels[m] = c->levels[j]; to[j] = m++; }
  for (int k = 0; k < n; k++) if (code[k] >= 0) code[k] = to[code[k]];
  c->levels   = levels;
  c->n_levels = m;
}

int mi_model_frame (const mi_terms_t *t, const mi_node *data, const mi_formula_opts_t *opts,
                    mi_model_frame_t *mf, mi_formula_err_t *err) {

  static const mi_formula_opts_t DEFAULTS;
  const mi_formula_opts_t *o = opts ? opts : &DEFAULTS;
  int n, p;
  memset(mf, 0, sizeof(*mf));
  mi_data_dim(data, &n, &p);
  if (n < 0) return mi_formula_fail(err, MI_F_DATA, "data", "`data` is required: a data.frame of sample metadata.");
  for (int k = 0; k < p; k++) {
    const mi_node *x = data->v.list[k];
    if (!mi_node_attr(x, "dim") && x->n != (size_t) n)
      return mi_formula_fail(err, MI_F_DATA, "data", "The columns of `data` differ in length.");
  }
  if (o->rows) n = o->n_rows;

  // What the caller has to take out of the formula first.
  for (int v = 0; v < t->n_vars; v++) {
    if (t->vars[v].kind == MI_V_CONDITION)
      return mi_formula_fail(err, MI_F_DATA, "formula", "`formula` can't have `Condition()` terms here: add the variable as a term, to adjust for it.");
    if (t->vars[v].kind == MI_V_RANDOM)
      return mi_formula_fail(err, MI_F_DATA, "formula", join("`formula` can't have random effects such as `(", t->vars[v].text, ")` here."));
  }

  mi_names_t names = { NULL, 0, 0 }, lost = { NULL, 0, 0 };
  if (t->response) mi_expr_names(t->vars[0].expr, &names);
  mi_terms_names(t, &names);
  for (int k = 0; k < names.n; k++) if (!mi_data_column(data, names.s[k])) mi_names_add(&lost, names.s[k]);
  if (lost.n) return mi_formula_fail(err, MI_F_DATA, "formula", join("Not found in `data`: ", mi_name_list(lost.s, lost.n), ""));

  mf->col = (mi_column_t *) mi_alloc((size_t) t->n_vars + 1, sizeof(mi_column_t));
  memset(mf->col, 0, ((size_t) t->n_vars + 1) * sizeof(mi_column_t));
  char *miss = (char *) mi_alloc((size_t) n + 1, 1);
  memset(miss, 0, (size_t) n + 1);

  for (int v = 0; v < t->n_vars; v++) {
    const mi_var_t  *var = &t->vars[v];
    const mi_expr_t *e   = var->expr;
    mi_column_t     *c   = &mf->col[v];
    // `(y) ~ a`: the column itself.
    if (v == 0 && t->response) while (e->op == MI_E_PAREN) e = e->l;
    if (e->op == MI_E_NAME) {
      int status = mi_column_read(mi_data_column(data, e->name), e->name, o, c, err);
      if (status) return status;
    }
    else {
      if (e->op == MI_E_CALL && !e->odd && e->n_args == 1 && (strcmp(e->name, "I") == 0 || strcmp(e->name, "offset") == 0)) e = e->args[0];
      if (mi_expr_outside(e, 1))   // Only a left side: the others were seen to.
        return mi_formula_fail(err, MI_F_OUTSIDE, "formula",
          join("`formula` can't hold `", var->text, "`: here a formula takes columns of `data`, not functions of them. "
               "Add the transformed values to `data` as a column of their own, and name that."));
      c->x = evaluate(e, var->text, data, o, n, err);
      if (!c->x) return err->kind;
    }
    for (int k = 0; k < n; k++) if (c->category ? c->code[k] < 0 : mi_isnan(c->x[k])) miss[k] = 1;
  }

  mf->rows = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  for (int k = 0; k < n; k++) {
    if (miss[k] && o->na == MI_NA_FAIL) return mi_formula_fail(err, MI_F_DATA, "data", "missing values in object");
    if (!miss[k] || o->na == MI_NA_PASS) mf->rows[mf->n++] = k;
  }

  for (int v = 0; v < t->n_vars; v++) {
    mi_column_t   *c    = &mf->col[v];
    const mi_node *x    = t->vars[v].kind == MI_V_COLUMN ? mi_data_column(data, t->vars[v].expr->name) : NULL;
    int            text = x && x->type == MI_T_STRING;
    int            fit  = x && o->xlevels && mi_node_get(o->xlevels, t->vars[v].expr->name);
    subset(c, mf->rows, mf->n, !fit && (text || (c->logical ? o->drop_logical : o->drop_levels)));
  }
  return MI_F_OK;
}
