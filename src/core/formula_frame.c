// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The model frame: a value per row for each variable of a formula, from a
// data frame's node.
//
// Written from plans/formula_spec.md (section 5) and its test vectors only:
// see formula.h.

#include "formula.h"
#include "select.h"


//======================================================
// A data frame's node: a list of columns with `names`,
// or NULL.
//======================================================

// A column with one number, text or logical value per row. Others (lists,
// tables, objects of the binding's) may stand in `data` as long as no
// formula names them.
int mi_data_flat (const mi_node *x) {
  return !mi_node_attr(x, "dim") &&
         (x->type == MI_T_DOUBLE || x->type == MI_T_INTEGER || x->type == MI_T_LOGICAL || x->type == MI_T_STRING);
}

void mi_data_dim (const mi_node *data, int *n, int *p) {
  *n = -1;
  *p = 0;
  if (!data || data->type != MI_T_LIST || data->n > INT_MAX) return;
  *p = (int) data->n;
  // Its first column that has a value per row (not a list, or a table).
  for (int k = 0; k < *p; k++) {
    const mi_node *x = data->v.list[k];
    if (mi_data_matrix(x)) { *n = mi_node_attr(x, "dim")->v.i[0]; return; }
    if (!mi_data_flat(x)) continue;
    *n = x->n <= INT_MAX ? (int) x->n : -1;
    return;
  }
  // Without one, its row names; R's short form of 1 .. n is c(NA, -n).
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

// A matrix of numbers as a column of `data`: its number of columns, or 0.
int mi_data_matrix (const mi_node *x) {
  const mi_node *dim = mi_node_attr(x, "dim");
  if (!dim || dim->type != MI_T_INTEGER || dim->n != 2 || mi_node_attr(x, "levels")) return 0;
  return x->type == MI_T_DOUBLE || x->type == MI_T_INTEGER || x->type == MI_T_LOGICAL ? dim->v.i[1] : 0;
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
  // A number is matched by its text, as in R.
  double v = x->type == MI_T_DOUBLE ? x->v.d[r] : x->v.i[r] == MI_NA_INT ? MI_NA_REAL : x->v.i[r];
  if (mi_isnan(v)) return NULL;
  mi_expr_t *e = mi_expr_new(MI_E_NUMBER, NULL, NULL);
  e->num = fabs(v);
  return join(v < 0 ? "-" : "", mi_expr_text(e, 0), "");
}

// A value that the fit did not have gets the code UNKNOWN: an error if its
// row is one of the frame's (new_levels()).
#define UNKNOWN (-2)

static void fit_levels (const mi_node *x, const mi_node *levels, const mi_formula_opts_t *o, int n, mi_column_t *col) {
  mi_names_t lev = { NULL, 0, 0 };
  for (size_t k = 0; k < levels->n; k++) mi_names_add(&lev, levels->v.s[k] ? levels->v.s[k] : "NA");
  int *code = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  for (int k = 0; k < n; k++) {
    const char *v = value_text(x, row_of(o, k));
    code[k] = v ? mi_names_find(&lev, v) : -1;
    if (v && code[k] < 0) code[k] = UNKNOWN;
  }
  col->category = 1;
  col->code     = code;
  col->levels   = lev.s;
  col->n_levels = lev.n;
  // As in R, an ordered factor of the fit is one here only when the new
  // column is.
  col->ordered  = mi_node_inherits(x, "ordered");
}

// The error of a column's values, in the rows `keep`, that the fit did not
// have (`keep` NULL: all).
static int new_levels (const mi_node *x, const char *name, const mi_column_t *c, const int *keep, int n,
                       const mi_formula_opts_t *o, mi_formula_err_t *err) {
  mi_names_t unknown = { NULL, 0, 0 };
  for (int k = 0; k < n; k++) {
    int at = keep ? keep[k] : k;
    if (c->code[at] == UNKNOWN) mi_names_add(&unknown, value_text(x, row_of(o, at)));
  }
  if (!unknown.n) return MI_F_OK;
  qsort((void *) unknown.s, (size_t) unknown.n, sizeof(char *), cmp_text);
  mi_text_t t = { NULL, 0, 0 };
  mi_text_adds(&t, "factor ");
  mi_text_adds(&t, name);
  mi_text_adds(&t, " has new levels ");
  for (int k = 0; k < unknown.n; k++) { if (k) mi_text_adds(&t, ", "); mi_text_adds(&t, unknown.s[k]); }
  return mi_formula_fail(err, MI_F_DATA, "data", mi_text_end(&t));
}

int mi_column_read (const mi_node *x, const char *name, const mi_formula_opts_t *opts,
                    mi_column_t *col, mi_formula_err_t *err) {

  static const mi_formula_opts_t DEFAULTS;
  const mi_formula_opts_t *o = opts ? opts : &DEFAULTS;
  int n = o->rows ? o->n_rows : (int) x->n;
  memset(col, 0, sizeof(*col));

  const mi_node *levels = mi_node_attr(x, "levels");

  // A matrix: its columns, by their names or numbers.
  int p = mi_data_matrix(x);
  if (p) {
    int            rows  = mi_node_attr(x, "dim")->v.i[0];
    const mi_node *names = mi_node_attr(x, "dimnames");
    names = names && names->type == MI_T_LIST && names->n == 2 && names->v.list[1]->type == MI_T_STRING ? names->v.list[1] : NULL;
    if (!o->rows) n = rows;
    double *all = (double *) mi_alloc((size_t) n * (size_t) p + 1, sizeof(double));
    for (int j = 0; j < p; j++) {
      mi_node one = *x;
      one.n = (size_t) rows;
      if (x->type == MI_T_DOUBLE) one.v.d = x->v.d + (size_t) j * (size_t) rows; else one.v.i = x->v.i + (size_t) j * (size_t) rows;
      memcpy(all + (size_t) j * (size_t) n, numbers_of(&one, o, n), (size_t) n * sizeof(double));
    }
    col->x = all;
    col->p = p;
    if (names) col->suffix = names->v.s;
    return MI_F_OK;
  }
  if (!mi_data_flat(x))
    return mi_formula_fail(err, MI_F_DATA, "data", join("Column '", name, "' of `data` must have one number, text or logical value per row."));

  const mi_node *fit = o->xlevels ? mi_node_get(o->xlevels, name) : NULL;
  if (fit && fit->type == MI_T_STRING) {
    fit_levels(x, fit, o, n, col);
    return MI_F_OK;
  }

  if (x->type == MI_T_DOUBLE || (x->type == MI_T_INTEGER && !levels)) {
    col->x = numbers_of(x, o, n);
    col->p = 1;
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

// x %% y, with the sign of y, and x %/% y: a pair, such that x is
// y * (x %/% y) + x %% y (section 5.4).
static double remainder_of (double x, double y) {
  if (y == 0 || !mi_isfinite(x)) return NAN;
  if (!mi_isfinite(y)) return x == 0 || (x < 0) == (y < 0) ? x : y;
  double r = fmod(x, y);
  return r != 0 && (r < 0) != (y < 0) ? r + y : r;
}

static double quotient (double x, double y) {
  if (y == 0 || !mi_isfinite(x)) return x / y;
  if (!mi_isfinite(y)) return x == 0 || (x < 0) == (y < 0) ? 0 : -1;
  double q = x / y;
  if (fabs(q) >= 4503599627370496.0) return q;   // 2^52: a whole number.
  return floor((x - remainder_of(x, y)) / y + 0.5);
}

double mi_formula_calculate (int op, double x, double y) {
  if (op == MI_E_POW) x = power(x, y);
  else if (mi_isnan(x)) return x;
  else if (mi_isnan(y)) return y;
  else switch (op) {
    case MI_E_PLUS:  x = x + y; break;
    case MI_E_MINUS: x = x - y; break;
    case MI_E_MUL:   x = x * y; break;
    case MI_E_DIV:   x = x / y; break;
    case MI_E_IDIV:  x = quotient(x, y); break;
    default:         x = remainder_of(x, y);   // MI_E_MOD
  }
  // One NaN for what is no number, whatever the machine's own is; a missing
  // value stays what it was.
  return mi_isnan(x) && !mi_is_na(x) ? NAN : x;
}

// Where an expression is worked out, and what is kept of it.
typedef struct {
  const mi_node           *data;
  const mi_formula_opts_t *o;
  int                      n;
  const char              *whole;   // The variable, for messages.
  mi_model_frame_t        *mf;      // Gets the constants of scale(), ...
  mi_formula_err_t        *err;
} values_t;

static double *evaluate (values_t *w, const mi_expr_t *e);

// The columns of a call of scale(), poly(), ns() or bs(), whose values are
// `x`; with the fit's constants when the settings have them.
static int make_columns (values_t *w, const mi_expr_t *e, const mi_call_t *f, const double *x, mi_columns_t *c) {
  const char    *code = mi_expr_text(e, 0);
  const mi_node *was  = w->o->fit ? mi_node_get(w->o->fit, code) : NULL;
  int known = was && was->type == MI_T_DOUBLE, status;
  status = mi_function_columns(e, f, x, w->n, known ? was->v.d : NULL, known ? (int) was->n : 0, c, w->err);
  if (status || !c->n_fit) return status;

  mi_model_frame_t *mf = w->mf;
  int k = mf->fit_names.n;
  mi_names_add(&mf->fit_names, code);
  if (mf->fit_names.n == k) return MI_F_OK;
  const double **fit = (const double **) mi_alloc((size_t) k + 1, sizeof(double *));
  int           *n   = (int *) mi_alloc((size_t) k + 1, sizeof(int));
  if (k) { memcpy(fit, mf->fit, (size_t) k * sizeof(double *)); memcpy(n, mf->n_fit, (size_t) k * sizeof(int)); }
  fit[k] = c->fit;
  n[k]   = c->n_fit;
  mf->fit   = fit;
  mf->n_fit = n;
  return MI_F_OK;
}

static double *call_values (values_t *w, const mi_expr_t *e) {
  mi_call_t f;
  if (mi_function_read(e, &f, w->err)) return NULL;
  double *v = evaluate(w, f.x);
  if (!v || f.fn == MI_FN_I) return v;
  if (f.fn == MI_FN_SCALE) {
    mi_columns_t c;
    return make_columns(w, e, &f, v, &c) ? NULL : c.x;
  }
  for (int k = 0; k < w->n; k++) v[k] = mi_function_value(f.fn, f.base, v[k]);
  return v;
}

static double *evaluate (values_t *w, const mi_expr_t *e) {

  const mi_expr_t **spine;
  int     m, n = w->n;
  double *v = NULL;
  e = mi_expr_spine(e, &spine, &m);

  if (e->op == MI_E_NAME) {
    const mi_node *x = mi_data_column(w->data, e->name);
    v = x && !mi_node_attr(x, "dim") ? numbers_of(x, w->o, n) : NULL;
    if (!v) {
      mi_formula_fail(w->err, MI_F_DATA, "formula",
                      join(join("`formula` can't hold `", w->whole, "`: '"), e->name, "' is not a numeric column of `data`."));
      return NULL;
    }
  }
  else if (e->op == MI_E_NUMBER) {
    v = (double *) mi_alloc((size_t) n + 1, sizeof(double));
    for (int k = 0; k < n; k++) v[k] = e->num;
  }
  else if (e->op == MI_E_CALL) v = call_values(w, e);
  else {   // MI_E_PAREN, MI_E_PLUS1, MI_E_MINUS1
    v = evaluate(w, e->l);
    if (v && e->op == MI_E_MINUS1) for (int k = 0; k < n; k++) if (!mi_isnan(v[k])) v[k] = -v[k];
  }
  for (int j = 0; j < m && v; j++) {
    const double *y = evaluate(w, spine[j]->r);
    if (!y) return NULL;
    for (int k = 0; k < n; k++) v[k] = mi_formula_calculate(spine[j]->op, v[k], y[k]);
  }
  return v;
}

// factor(x): a column as a category, numbers by their text, with the levels
// that occur.
static int make_category (values_t *w, const mi_expr_t *e, const char *text, mi_column_t *c) {

  mi_call_t f;
  mi_node  *x = NULL;
  int status = mi_function_read(e, &f, w->err), n = w->n;
  if (status) return status;
  const mi_expr_t *of = f.x;
  while (of->op == MI_E_PAREN) of = of->l;

  // A column's own rows; or the numbers that arithmetic gives.
  mi_formula_opts_t o = *w->o;
  o.xlevels = NULL;
  if (of->op == MI_E_NAME) x = (mi_node *) mi_data_column(w->data, of->name);
  else {
    double *v = evaluate(w, of);
    if (!v) return w->err->kind;
    x      = mi_node_wrap(NULL, MI_T_DOUBLE, v, (size_t) n);
    o.rows = NULL;
  }
  const mi_node *fit = w->o->xlevels ? mi_node_get(w->o->xlevels, text) : NULL;
  if (!mi_data_flat(x) || (fit && fit->type == MI_T_STRING) || (x->type != MI_T_DOUBLE && (x->type != MI_T_INTEGER || mi_node_attr(x, "levels")))) {
    if (fit && fit->type == MI_T_STRING && mi_data_flat(x)) { fit_levels(x, fit, &o, n, c); return new_levels(x, text, c, NULL, n, &o, w->err); }
    return mi_column_read(x, of->name, &o, c, w->err);
  }

  // Numbers, in their order; those of one text are one level.
  double *s = (double *) mi_alloc((size_t) n + 1, sizeof(double));
  int     m = 0;
  for (int k = 0; k < n; k++) {
    int r = row_of(&o, k);
    double v = x->type == MI_T_DOUBLE ? x->v.d[r] : x->v.i[r] == MI_NA_INT ? MI_NA_REAL : x->v.i[r];
    if (!mi_isnan(v)) s[m++] = v;
  }
  sort_values(s, m);
  mi_node *levels = mi_node_new(NULL, MI_T_STRING, (size_t) m), *one = mi_node_wrap(NULL, MI_T_DOUBLE, s, (size_t) m);
  size_t   u = 0;
  for (int k = 0; k < m; k++) {
    if (k && s[k] == s[k - 1]) continue;
    const char *v = value_text(one, k);
    if (!u || strcmp(levels->v.s[u - 1], v) != 0) levels->v.s[u++] = v;
  }
  levels->n = u;
  fit_levels(x, levels, &o, n, c);
  return MI_F_OK;
}

mi_node *mi_fit_node (mi_pool *pool, const mi_model_frame_t *mf) {
  mi_node *out = mi_node_new(pool, MI_T_LIST, (size_t) mf->fit_names.n);
  for (int k = 0; k < mf->fit_names.n; k++) {
    mi_node *x = mi_node_new(pool, MI_T_DOUBLE, (size_t) mf->n_fit[k]);
    memcpy(x->v.d, mf->fit[k], x->n * sizeof(double));
    mi_node_set(pool, out, (size_t) k, mi_pool_string(pool, mf->fit_names.s[k]), x);
  }
  return out;
}

// `strict`: a function or arithmetic that gives no number for one.
static int no_number (values_t *w, const mi_expr_t *e, const mi_column_t *c) {
  mi_names_t of = { NULL, 0, 0 };
  int nan = 0, inf = 0;
  for (size_t k = 0; k < (size_t) w->n * (size_t) c->p; k++) if (!mi_isfinite(c->x[k])) {
    int was = 0, r = row_of(w->o, (int) (k % (size_t) w->n));
    if (!of.n) mi_expr_names(e, &of);
    for (int j = 0; j < of.n && !was; j++) {
      const mi_node *x = mi_data_column(w->data, of.s[j]);
      was = x->type == MI_T_DOUBLE ? !mi_isfinite(x->v.d[r]) : x->v.i[r] == MI_NA_INT;
    }
    if (was) continue;
    if (mi_isnan(c->x[k])) nan = 1; else inf = 1;
  }
  if (!nan && !inf) return MI_F_OK;
  const char *what = nan ? "` in `formula` is not a number in some samples, as log(-1) and 0/0 are not."
                         : "` in `formula` is infinite in some samples, as log(0) and 1/0 are.";
  return mi_formula_fail(w->err, MI_F_DATA, "formula", join(join("`", w->whole, what),
    w->o->standardize ? " With `standardize = TRUE`, it is of the standardized values: use `standardize = FALSE`." : "", ""));
}


//======================================================
// The frame.
//======================================================

// Of the frame's `all` rows, those that `keep` lists; and, with `drop`, without
// the levels that then don't occur.
static void subset (mi_column_t *c, int all, const int *keep, int n, int drop) {

  if (!c->category) {
    double *x = (double *) mi_alloc((size_t) n * (size_t) c->p + 1, sizeof(double));
    for (int j = 0; j < c->p; j++)
      for (int k = 0; k < n; k++) x[(size_t) j * (size_t) n + (size_t) k] = c->x[(size_t) j * (size_t) all + (size_t) keep[k]];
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
    if (mi_data_flat(x) && x->n != (size_t) n)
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
      if (e->op == MI_E_CALL && !e->odd && e->n_args == 1 && !e->pkg && strcmp(e->name, "offset") == 0) e = e->args[0];
      const mi_expr_t *bad = mi_expr_outside(e, e->op != MI_E_CALL);
      if (bad)   // Only a left side: the others were seen to.
        return mi_formula_fail(err, MI_F_OUTSIDE, "formula", mi_formula_outside_text(bad));
      mi_names_t of = { NULL, 0, 0 };
      mi_expr_names(e, &of);
      if (!of.n && !(v == 0 && t->response))
        return mi_formula_fail(err, MI_F_DATA, "formula", join("`formula` can't hold `", var->text, "`: it names no column of `data`."));
      values_t  w = { data, o, n, var->text, mf, err };
      mi_call_t f;
      int       kind = MI_K_VALUE, status = MI_F_OK;
      if (e->op == MI_E_CALL) {
        status = mi_function_read(e, &f, err);
        if (status) return status;
        kind = f.kind;
      }
      if (kind == MI_K_CATEGORY) status = make_category(&w, e, var->text, c);
      else if (kind == MI_K_COLUMNS && f.fn == MI_FN_CBIND) {
        double *x = (double *) mi_alloc((size_t) n * (size_t) e->n_args + 1, sizeof(double));
        c->suffix = (const char **) mi_alloc((size_t) e->n_args, sizeof(char *));
        for (int j = 0; j < e->n_args && !status; j++) {
          const double *y = evaluate(&w, e->args[j]);
          if (!y) status = err->kind;
          else memcpy(x + (size_t) j * (size_t) n, y, (size_t) n * sizeof(double));
          c->suffix[j] = e->args[j]->name;
        }
        c->x = x;
        c->p = e->n_args;
      }
      else if (kind == MI_K_COLUMNS) {
        mi_columns_t   m;
        const double  *x = evaluate(&w, f.x);
        status = !x ? err->kind : make_columns(&w, e, &f, x, &m);
        if (!status) { c->x = m.x; c->p = m.p; }
      }
      else {
        c->p = 1;
        c->x = evaluate(&w, e);
        if (!c->x) status = err->kind;
      }
      if (!status && !c->category && o->strict) status = no_number(&w, e, c);
      if (status) return status;
    }
    for (int k = 0; k < n && c->category; k++) if (c->code[k] == -1) miss[k] = 1;
    for (int j = 0; j < c->p && !c->category; j++)
      for (int k = 0; k < n; k++) if (mi_isnan(c->x[(size_t) j * (size_t) n + (size_t) k])) miss[k] = 1;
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
    int            made = !x && c->category;   // factor()
    int            fit  = x && o->xlevels && mi_node_get(o->xlevels, t->vars[v].expr->name);
    if (fit && c->category) {
      int status = new_levels(x, t->vars[v].expr->name, c, mf->rows, mf->n, o, err);
      if (status) return status;
    }
    fit = fit || (made && o->xlevels && mi_node_get(o->xlevels, t->vars[v].text));
    subset(c, n, mf->rows, mf->n, !fit && (text || made || (c->logical ? o->drop_logical : o->drop_levels)));
  }
  return MI_F_OK;
}
