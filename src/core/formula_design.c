// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The design matrix of a model frame: contrasts, columns and their names.
//
// Written from plans/formula_spec.md (section 6) and its test vectors only:
// see formula.h.

#include "formula.h"

#include <stdio.h>   // snprintf


//======================================================
// Contrasts (section 6.1).
//======================================================

// The orthonormal polynomials of degree 1 .. n - 1 on n equally spaced
// scores. Each is the one before times the centred scores, made orthogonal,
// twice, to the constant and to all before it. The leading coefficient
// stays positive. Only + - * / and sqrt(): the same bits everywhere.
static void polynomials (int n, double *C) {
  double one = 1 / sqrt((double) n);
  for (int j = 0; j < n - 1; j++) {
    double       *c   = C + (size_t) j * (size_t) n;
    const double *was = j ? c - n : NULL;
    for (int i = 0; i < n; i++) c[i] = (i - (n - 1) / 2.0) * (was ? was[i] : one);
    for (int pass = 0; pass < 2; pass++)
      for (int k = -1; k < j; k++) {
        const double *q = k < 0 ? NULL : C + (size_t) k * (size_t) n;
        double s = 0;
        for (int i = 0; i < n; i++) s += c[i] * (q ? q[i] : one);
        for (int i = 0; i < n; i++) c[i] -= s * (q ? q[i] : one);
      }
    double s = 0;
    for (int i = 0; i < n; i++) s += c[i] * c[i];
    s = sqrt(s);
    for (int i = 0; i < n; i++) c[i] /= s;
  }
}

int mi_contrasts (const char *name, int n, const char *const *levels, double **x, const char ***suffix) {

  enum { TREATMENT, SAS, SUM, HELMERT, POLY };
  static const char *const NAMES[] = { "contr.treatment", "contr.SAS", "contr.sum", "contr.helmert", "contr.poly" };
  int which = 0, m = n > 1 ? n - 1 : 0;
  while (which < 5 && strcmp(NAMES[which], name) != 0) which++;
  if (which == 5) return 0;
  if (which == POLY && n > 95) return -1;

  double      *C = (double *)      mi_alloc((size_t) n * (size_t) m + 1, sizeof(double));
  const char **s = (const char **) mi_alloc((size_t) m + 1, sizeof(char *));
  *x      = C;
  *suffix = s;
  if (which == POLY && m) polynomials(n, C);

  for (int j = 0; j < m; j++) {
    for (int i = 0; i < n && which != POLY; i++)
      C[(size_t) j * (size_t) n + (size_t) i] =
          which == TREATMENT ? i == j + 1
        : which == SAS       ? i == j
        : which == SUM       ? (i == j) - (i == n - 1)
        : i <= j ? -1 : i == j + 1 ? j + 1 : 0;

    if (which == TREATMENT || which == SAS) {
      s[j] = levels[which == TREATMENT ? j + 1 : j];
      if (!s[j]) s[j] = "NA";
    }
    else if (which == POLY && j < 3) s[j] = j == 0 ? ".L" : j == 1 ? ".Q" : ".C";
    else {
      char number[16];
      snprintf(number, sizeof(number), which == POLY ? "^%d" : "%d", j + 1);
      mi_text_t t = { NULL, 0, 0 };
      mi_text_adds(&t, number);
      s[j] = mi_text_end(&t);
    }
  }
  return 1;
}


//======================================================
// The matrix (section 6.2).
//======================================================

// One variable's part of a term.
typedef struct {
  const mi_column_t *col;
  const double      *C;        // Its contrasts; NULL: in full, or a number.
  int                n;        // How many columns it has.
  int                rows;
  const char        *name;
  const char *const *suffix;   // NULL: one number.
} part_t;

static double part_value (const part_t *p, int j, int row) {
  const mi_column_t *c = p->col;
  if (!c->category) return c->x[(size_t) j * (size_t) p->rows + (size_t) row];
  int i = c->code[row];
  if (i < 0) return MI_NA_REAL;
  return p->C ? p->C[(size_t) j * (size_t) c->n_levels + (size_t) i] : i == j;
}

// A product in which a missing value is what it was (NA, not another NaN),
// the first of two, on every machine.
static double times (double a, double b) {
  if (mi_isnan(a)) return a;
  if (mi_isnan(b)) return b;
  a *= b;
  return mi_isnan(a) ? NAN : a;   // 0 * Inf
}

static const char *contrasts_of (const mi_column_t *c, const mi_formula_opts_t *o) {
  if (c->ordered) return o->contrasts_ordered ? o->contrasts_ordered : "contr.poly";
  return o->contrasts ? o->contrasts : "contr.treatment";
}

int mi_model_matrix (const mi_terms_t *t, const mi_model_frame_t *mf, const mi_formula_opts_t *opts,
                     mi_design_t *d, mi_formula_err_t *err) {

  static const mi_formula_opts_t DEFAULTS;
  const mi_formula_opts_t *o = opts ? opts : &DEFAULTS;
  int n = mf->n, nv = t->n_vars;
  memset(d, 0, sizeof(*d));
  d->n = n;

  // Each category's contrasts, needed or not.
  double      **C      = (double **)      mi_alloc((size_t) nv + 1, sizeof(double *));
  const char ***suffix = (const char ***) mi_alloc((size_t) nv + 1, sizeof(char **));
  d->contrast_vars = (const char **) mi_alloc((size_t) nv + 1, sizeof(char *));
  d->contrasts     = (const char **) mi_alloc((size_t) nv + 1, sizeof(char *));
  for (int v = 0; v < nv; v++) {
    const mi_column_t *c = &mf->col[v];
    // poly(x, 2)1, poly(x, 2)2
    if (!c->category && c->p > 1) {
      suffix[v] = c->suffix ? c->suffix : (const char **) mi_alloc((size_t) c->p, sizeof(char *));
      for (int j = 0; j < c->p && !c->suffix; j++) {
        char number[16];
        snprintf(number, sizeof(number), "%d", j + 1);
        mi_text_t s = { NULL, 0, 0 };
        mi_text_adds(&s, number);
        suffix[v][j] = mi_text_end(&s);
      }
    }
    if (!c->category) continue;
    int is_response = v == 0 && t->response;
    if (c->n_levels < 2 && !is_response)
      return mi_formula_fail(err, MI_F_DATA, "data", "contrasts can be applied only to factors with 2 or more levels");
    const char *name = contrasts_of(c, o);
    int ok = mi_contrasts(name, c->n_levels, c->levels, &C[v], &suffix[v]);
    if (ok == 0) {
      mi_text_t s = { NULL, 0, 0 };
      mi_text_adds(&s, "There are no contrasts called \"");
      mi_text_adds(&s, name);
      mi_text_adds(&s, "\".");
      return mi_formula_fail(err, MI_F_DATA, NULL, mi_text_end(&s));
    }
    if (ok < 0 && !is_response) {
      char number[128];
      snprintf(number, sizeof(number), "orthogonal polynomials cannot be represented accurately enough for %d degrees of freedom", c->n_levels - 1);
      mi_text_t s = { NULL, 0, 0 };
      mi_text_adds(&s, number);
      return mi_formula_fail(err, MI_F_DATA, "data", mi_text_end(&s));
    }
    if (is_response) continue;
    d->contrast_vars[d->n_contrasts] = t->vars[v].text;
    d->contrasts[d->n_contrasts++]   = name;
  }

  // Each term's parts, and how many columns there are in all.
  size_t total = 0;
  for (int k = 0; k < t->n_terms; k++) total += (size_t) t->terms[k].order;
  part_t *parts = (part_t *) mi_alloc(total + 1, sizeof(part_t)), *part = parts;
  double  p     = t->intercept;
  int     first = !t->intercept;
  for (int k = 0; k < t->n_terms; k++) {
    const mi_term_t *m = &t->terms[k];
    double cols = 1;
    for (int j = 0; j < m->order; j++, part++) {
      int v = m->var[j], full = m->code[j] == 2;
      const mi_column_t *c = &mf->col[v];
      memset(part, 0, sizeof(*part));
      part->col  = c;
      part->name = t->vars[v].code;
      part->rows = n;
      part->n    = c->category ? 1 : c->p;
      if (part->n > 1) part->suffix = suffix[v];
      if (c->category) {
        if (first) { full = 1; first = 0; }
        part->n      = full ? c->n_levels : c->n_levels > 1 ? c->n_levels - 1 : 0;
        part->suffix = full ? c->levels   : suffix[v];
        part->C      = full ? NULL        : C[v];
      }
      cols *= part->n;
    }
    p += cols;
  }
  if (p > INT_MAX) return mi_formula_fail(err, MI_F_DATA, "formula", "The design of `formula` has too many columns.");

  d->p       = (int) p;
  d->x       = (double *)      mi_alloc((size_t) n * (size_t) d->p + 1, sizeof(double));
  d->columns = (const char **) mi_alloc((size_t) d->p + 1, sizeof(char *));
  d->assign  = (int *)         mi_alloc((size_t) d->p + 1, sizeof(int));

  int at = 0;
  if (t->intercept) {
    for (int i = 0; i < n; i++) d->x[i] = 1;
    d->columns[0] = "(Intercept)";
    d->assign[0]  = 0;
    at = 1;
  }

  // The first variable's columns vary fastest.
  part = parts;
  for (int k = 0; k < t->n_terms; part += t->terms[k++].order) {
    int order = t->terms[k].order, cols = 1;
    for (int j = 0; j < order; j++) cols *= part[j].n;
    for (int q = 0; q < cols; q++, at++) {
      if ((at & 0x3FF) == 0x3FF) mi_check_interrupt();
      double   *x = d->x + (size_t) at * (size_t) n;
      mi_text_t s = { NULL, 0, 0 };
      for (int j = 0, left = q; j < order; left /= part[j++].n) {
        int which = left % part[j].n;
        if (j) mi_text_adds(&s, ":");
        mi_text_adds(&s, part[j].name);
        if (part[j].suffix) mi_text_adds(&s, part[j].suffix[which] ? part[j].suffix[which] : "NA");
        for (int i = 0; i < n; i++) {
          double y = part_value(&part[j], which, i);
          x[i] = j ? times(x[i], y) : y;
        }
      }
      d->columns[at] = mi_text_end(&s);
      d->assign[at]  = k + 1;
    }
  }
  return MI_F_OK;
}

int mi_formula_design (const char *text, const mi_node *data, const mi_formula_opts_t *opts,
                       mi_terms_t *t, mi_model_frame_t *mf, mi_design_t *d, mi_formula_err_t *err) {
  mi_formula_t f;
  int status = mi_formula_parse(text, &f, err);
  if (!status) status = mi_formula_terms(&f, data, opts, t, err);
  if (!status) status = mi_model_frame(t, data, opts, mf, err);
  if (!status) status = mi_model_matrix(t, mf, opts, d, err);
  return status;
}

void mi_design_no_intercept (mi_design_t *d) {
  int m = 0;
  for (int k = 0; k < d->p; k++) {
    if (d->assign[k] == 0) continue;
    if (m != k && d->n) memmove(d->x + (size_t) m * (size_t) d->n, d->x + (size_t) k * (size_t) d->n, (size_t) d->n * sizeof(double));
    d->columns[m]  = d->columns[k];
    d->assign[m++] = d->assign[k];
  }
  d->p = m;
}

void mi_design_centre (mi_design_t *d) {
  for (int k = 0; k < d->p; k++) {
    double *x = d->x + (size_t) k * (size_t) d->n, m = d->n ? mi_mean_exact(x, d->n) : 0;
    for (int i = 0; i < d->n; i++) x[i] -= m;
  }
}


//======================================================
// As a node.
//======================================================
mi_node *mi_design_node (mi_pool *pool, const mi_design_t *d) {

  size_t   np    = (size_t) d->n * (size_t) d->p;
  mi_node *x     = mi_node_new(pool, MI_T_DOUBLE,  np);
  mi_node *dim   = mi_node_new(pool, MI_T_INTEGER, 2);
  mi_node *names = mi_node_new(pool, MI_T_LIST,    2);
  mi_node *cols  = mi_node_new(pool, MI_T_STRING,  (size_t) d->p);
  mi_node *asg   = mi_node_new(pool, MI_T_INTEGER, (size_t) d->p);
  if (np) memcpy(x->v.d, d->x, np * sizeof(double));
  dim->v.i[0] = d->n;
  dim->v.i[1] = d->p;
  for (int k = 0; k < d->p; k++) {
    cols->v.s[k] = mi_pool_string(pool, d->columns[k]);
    asg->v.i[k]  = d->assign[k];
  }
  if (d->p) names->v.list[1] = cols;
  mi_node_set_attr(pool, x, "dim",      dim);
  mi_node_set_attr(pool, x, "dimnames", names);
  mi_node_set_attr(pool, x, "assign",   asg);
  if (d->n_contrasts) {
    mi_node *ctr = mi_node_new(pool, MI_T_LIST, (size_t) d->n_contrasts);
    for (int k = 0; k < d->n_contrasts; k++)
      mi_node_set(pool, ctr, (size_t) k, d->contrast_vars[k], mi_node_string(pool, d->contrasts[k]));
    mi_node_set_attr(pool, x, "contrasts", ctr);
  }
  return x;
}
