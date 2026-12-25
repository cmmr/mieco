// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// mieco's own layer on formulas: what model_design(), da_design(),
// batch_covariates(), formula_random() and schema_model() do in R/design.r,
// R/da_design.r, R/batch_correct.r and R/mieco_schema.r (MIT, the owner's),
// from which this is ported, with plans/formula_spec.md (section 8).
//
// Where those stop with an error of R's own, in place of a message, this has
// the message that the specification proposes (section 11, question 8).

#include "formula.h"

#include <stdio.h>   // snprintf


// Text from pieces, ended by NULL.
static const char *paste (const char *first, ...) {
  mi_text_t t = { NULL, 0, 0 };
  va_list   ap;
  va_start(ap, first);
  for (const char *s = first; s; s = va_arg(ap, const char *)) mi_text_adds(&t, s);
  va_end(ap);
  return mi_text_end(&t);
}

static const char *number (int k) {
  char s[16];
  snprintf(s, sizeof(s), "%d", k);
  return paste(s, NULL);
}

static int fail_columns (mi_formula_err_t *err, const char *arg, const char *cls, const mi_names_t *cols, const char *text) {
  mi_formula_fail(err, MI_F_DATA, arg, text);
  err->cls       = cls;
  err->columns   = cols->s;
  err->n_columns = cols->n;
  return MI_F_DATA;
}


//======================================================
// The hint about backticks (8.5).
//======================================================
static int is_space (char c) { return c == ' ' || (c >= '\t' && c <= '\r'); }

static const char *without_space (const char *s) {
  mi_text_t t = { NULL, 0, 0 };
  for (; *s; s++) if (!is_space(*s)) mi_text_add(&t, s, 1);
  return mi_text_end(&t);
}

static int n_characters (const char *s) {
  int n = 0;
  for (; *s; s++) n += ((unsigned char) *s & 0xC0) != 0x80;
  return n;
}

const char *mi_backtick_hint (const char *text, const mi_node *data, const char *lead) {

  int n, p;
  mi_names_t cols = { NULL, 0, 0 };
  mi_data_dim(data, &n, &p);
  for (int k = 0; k < p; k++) {
    const char *nm = mi_data_name(data, k);
    if (nm && *nm && !mi_name_is_syntactic(nm)) mi_names_add(&cols, nm);
  }
  if (!text || !cols.n) return "";

  // Without those in backticks, the longest name first.
  const char *bare = text;
  char       *done = (char *) mi_alloc((size_t) cols.n, 1);
  memset(done, 0, (size_t) cols.n);
  for (int pass = 0; pass < cols.n; pass++) {
    int best = -1;
    for (int k = 0; k < cols.n; k++)
      if (!done[k] && (best < 0 || n_characters(cols.s[k]) > n_characters(cols.s[best]))) best = k;
    done[best] = 1;
    const char *quoted = paste("`", cols.s[best], "`", NULL), *at;
    mi_text_t   t = { NULL, 0, 0 };
    while ((at = strstr(bare, quoted)) != NULL) {
      mi_text_add(&t, bare, (size_t) (at - bare));
      bare = at + strlen(quoted);
    }
    mi_text_adds(&t, bare);
    bare = mi_text_end(&t);
  }

  bare = without_space(bare);
  for (int k = 0; k < cols.n; k++)
    if (strstr(bare, without_space(cols.s[k])))
      return paste(lead, " In a formula, write a column whose name is not syntactic in backticks, such as ~ ",
                   mi_name_code(cols.s[k]), ".", NULL);
  return "";
}


//======================================================
// What every formula goes through (8.1).
//======================================================
static int fail_read (const char *text, const mi_node *data, const char *msg, mi_formula_err_t *err) {
  return mi_formula_fail(err, MI_F_PARSE, "formula", paste(msg, mi_backtick_hint(text, data, ""), NULL));
}

int mi_formula_read (const char *text, const mi_node *data, const char *msg, mi_formula_t *f, mi_formula_err_t *err) {
  int status;
  if (!strchr(text, '~')) {
    if (mi_data_column(data, text)) {
      memset(f, 0, sizeof(*f));
      f->text = text;
      f->rhs  = mi_expr_name(text);
      return MI_F_OK;
    }
    status = mi_formula_parse(paste("~ ", text, NULL), f, err);
  }
  else status = mi_formula_parse(text, f, err);
  if (status) return fail_read(text, data, msg, err);
  f->lhs = NULL;
  return MI_F_OK;
}

static int is_missing (const mi_node *x, int r) {
  switch (x->type) {
    case MI_T_DOUBLE:  return mi_isnan(x->v.d[r]);
    case MI_T_STRING:  return x->v.s[r] == NULL;
    case MI_T_LOGICAL:
    case MI_T_INTEGER: return x->v.i[r] == MI_NA_INT;
    default:           return 0;   // The frame has their error.
  }
}

static const char MISSING[] = "mieco_na_error";

static const char NO_DATA[] = "`data` is required: a data.frame of sample metadata.";

// The rows of `data`, all of whose columns must have as many: what is read
// below is within them.
static int check_data (const mi_node *data, int *n, mi_formula_err_t *err) {
  int p;
  mi_data_dim(data, n, &p);
  if (*n < 0) return mi_formula_fail(err, MI_F_DATA, "data", NO_DATA);
  for (int k = 0; k < p; k++)
    if (!mi_node_attr(data->v.list[k], "dim") && data->v.list[k]->n != (size_t) *n)
      return mi_formula_fail(err, MI_F_DATA, "data", "The columns of `data` differ in length.");
  return MI_F_OK;
}

// The terms of `f`, and its columns: found, without missing values, finite.
// *missing gets the names of those with missing values, whose error the
// caller may word itself.
static int checked_terms (const mi_formula_t *f, const mi_node *data, const mi_formula_opts_t *o, int conditions,
                          mi_terms_t *t, mi_names_t *missing, mi_formula_err_t *err) {

  int n, p;
  mi_data_dim(data, &n, &p);
  if (o->rows) n = o->n_rows;

  int status = mi_formula_terms(f, data, o, t, err);
  if (status) {
    if (status == MI_F_TERMS) err->text = paste("Invalid `formula`: ", err->text, NULL);
    if (status == MI_F_OUTSIDE) {
      // `~ Age (yr)` is a call of Age(), to the grammar.
      const char *hint = mi_backtick_hint(mi_formula_text(f), data, ".");
      if (*hint) {
        mi_names_t names = { NULL, 0, 0 }, lost = { NULL, 0, 0 };
        mi_expr_names(f->rhs, &names);
        for (int k = 0; k < names.n; k++)
          if (strcmp(names.s[k], ".") != 0 && !mi_data_column(data, names.s[k])) mi_names_add(&lost, names.s[k]);
        err->text = lost.n ? paste("Not found in `data`: ", mi_name_list(lost.s, lost.n), hint, NULL)
                           : paste(err->text, hint + 1, NULL);   // Without the full stop.
      }
    }
    return status;
  }

  for (int v = 0; v < t->n_vars; v++) {
    if (t->vars[v].kind == MI_V_RANDOM)
      return mi_formula_fail(err, MI_F_DATA, "formula",
                             paste("`formula` can't have random effects such as `(", t->vars[v].text, ")` here.", NULL));
    if (t->vars[v].kind == MI_V_CONDITION && !conditions)
      return mi_formula_fail(err, MI_F_DATA, "formula",
                             "`formula` can't have `Condition()` terms here: add the variable as a term, to adjust for it.");
  }

  mi_names_t names = { NULL, 0, 0 }, lost = { NULL, 0, 0 }, inf = { NULL, 0, 0 };
  mi_terms_names(t, &names);
  for (int k = 0; k < names.n; k++) if (!mi_data_column(data, names.s[k])) mi_names_add(&lost, names.s[k]);
  if (lost.n)
    return mi_formula_fail(err, MI_F_DATA, "formula",
                           paste("Not found in `data`: ", mi_name_list(lost.s, lost.n), mi_backtick_hint(mi_formula_text(f), data, "."), NULL));

  for (int k = 0; k < names.n; k++) {
    const mi_node *x = mi_data_column(data, names.s[k]);
    if (mi_node_attr(x, "dim")) continue;   // The frame has their error.
    int na = 0, big = 0;
    for (int i = 0; i < n; i++) {
      int r = o->rows ? o->rows[i] : i;
      if (is_missing(x, r)) na = 1;
      else if (x->type == MI_T_DOUBLE && !mi_isfinite(x->v.d[r])) big = 1;
    }
    if (na)  mi_names_add(missing, names.s[k]);
    // (NaN is not finite either, but its error comes first.)
    if (big) mi_names_add(&inf, names.s[k]);
  }
  if (missing->n)
    return fail_columns(err, "data", MISSING, missing,
                        paste("Missing values (NA) in `data` column", missing->n > 1 ? "s" : "", ": ", mi_name_list(missing->s, missing->n), NULL));
  if (inf.n)
    return mi_formula_fail(err, MI_F_DATA, "formula",
                           paste("Infinite values in `data` column", inf.n > 1 ? "s" : "", ": ", mi_name_list(inf.s, inf.n), NULL));
  return MI_F_OK;
}

// The categories of the frame of which only one occurs.
static mi_names_t single (const mi_terms_t *t, const mi_model_frame_t *mf) {
  mi_names_t one = { NULL, 0, 0 };
  for (int v = 0; v < t->n_vars; v++)
    if (mf->col[v].category && mf->col[v].n_used < 2) mi_names_add(&one, t->vars[v].text);
  return one;
}



//======================================================
// model_design() (8.2).
//======================================================

// The design of `t` without its intercept, each column centred.
static int centred (const mi_terms_t *t, const mi_node *data, const mi_formula_opts_t *o, mi_design_t *d, mi_formula_err_t *err) {

  mi_model_frame_t mf;
  int status = mi_model_frame(t, data, o, &mf, err);
  if (status) return status;

  // The columns have no missing values: an I() can make one.
  for (int v = 0; v < t->n_vars; v++)
    for (int i = 0; i < mf.n && !mf.col[v].category; i++)
      if (mi_isnan(mf.col[v].x[i]))
        return mi_formula_fail(err, MI_F_DATA, "formula", paste("`", t->vars[v].code, "` in `formula` has missing values, as 0/0 gives.", NULL));

  mi_names_t one = single(t, &mf);
  if (one.n)
    return fail_columns(err, "data", NULL, &one,
                        paste("The model needs categories to compare, and ", mi_name_list(one.s, one.n), one.n == 1 ? " has" : " have", " only one.", NULL));

  status = mi_model_matrix(t, &mf, o, d, err);
  if (status) return status;
  mi_design_no_intercept(d);
  mi_design_centre(d);
  return MI_F_OK;
}

static int cmp_double (const void *a, const void *b) {
  double x = *(const double *) a, y = *(const double *) b;
  return (x > y) - (x < y);
}

// The strata's codes from 0, in the order of their sorted values (a
// factor's, of its levels).
static int strata_codes (const char *strata, const mi_node *data, const mi_formula_opts_t *o, int n, int **codes, mi_formula_err_t *err) {
  mi_formula_opts_t every = *o;
  mi_column_t       col;
  every.xlevels = NULL;
  int status = mi_column_read(mi_data_column(data, strata), strata, &every, &col, err);
  if (status) return status;
  int *code = (int *) mi_alloc((size_t) n + 1, sizeof(int)), na = 0;
  if (col.category) {
    int *to = (int *) mi_alloc((size_t) col.n_levels + 1, sizeof(int)), m = 0;
    memset(to, 0, ((size_t) col.n_levels + 1) * sizeof(int));
    for (int i = 0; i < n; i++) if (col.code[i] < 0) na = 1; else to[col.code[i]] = 1;
    for (int j = 0; j < col.n_levels; j++) if (to[j]) to[j] = m++;
    for (int i = 0; i < n && !na; i++) code[i] = to[col.code[i]];
  }
  else {
    double *s = (double *) mi_alloc((size_t) n + 1, sizeof(double));
    int     m = 0;
    for (int i = 0; i < n; i++) { s[i] = col.x[i]; if (mi_isnan(s[i])) na = 1; }
    if (!na) {
      qsort(s, (size_t) n, sizeof(double), cmp_double);
      for (int i = 0; i < n; i++) if (!m || s[m - 1] != s[i]) s[m++] = s[i];
      for (int i = 0; i < n; i++) code[i] = (int) ((const double *) bsearch(&col.x[i], s, (size_t) m, sizeof(double), cmp_double) - s);
    }
  }
  if (na) {
    mi_formula_fail(err, MI_F_DATA, "strata", "`strata` must not contain NAs.");
    err->cls = MISSING;
    return MI_F_DATA;
  }
  *codes = code;
  return MI_F_OK;
}

int mi_model_design (const char *text, const mi_node *data, const char *strata, const int *rows, int n_rows,
                     int allow_empty, mi_model_design_t *d, mi_formula_err_t *err) {

  static const char *const MSG = "`formula` must be a formula, such as `~ treatment + ph`.";
  int n, status;
  memset(d, 0, sizeof(*d));
  status = check_data(data, &n, err);
  if (status) return status;

  mi_formula_opts_t o;
  memset(&o, 0, sizeof(o));
  o.rows        = rows;
  o.n_rows      = n_rows;
  o.na          = MI_NA_PASS;
  o.drop_levels = 1;

  if (strata) {
    if (!mi_data_column(data, strata))
      return mi_formula_fail(err, MI_F_DATA, "strata",
                             paste("`strata` must be the name of a column of `data`, or have one value per row of `data` (", number(n), ").", NULL));
    status = strata_codes(strata, data, &o, rows ? n_rows : n, &d->strata, err);
    if (status) return status;
  }

  // The formula; none is every column, but the blocks of a permutation.
  mi_formula_t f;
  memset(&f, 0, sizeof(f));
  if (!text) {
    f.rhs = mi_expr_name(".");
    if (strata) f.rhs = mi_expr_new(MI_E_MINUS, f.rhs, mi_expr_name(strata));
  }
  else {
    if (mi_formula_parse(text, &f, err)) return fail_read(text, data, MSG, err);
    f.lhs = NULL;
  }

  mi_terms_t t;
  mi_names_t missing = { NULL, 0, 0 };
  status = checked_terms(&f, data, &o, 1, &t, &missing, err);
  if (status) return status;

  // Condition(a + b, c): ~ a + b + c.
  char      *drop = (char *) mi_alloc((size_t) t.n_terms + 1, 1);
  int        n_drop = 0, any = 0;
  mi_expr_t *given  = NULL;
  memset(drop, 0, (size_t) t.n_terms + 1);
  for (int v = 0; v < t.n_vars; v++) {
    if (t.vars[v].kind != MI_V_CONDITION) continue;
    any = 1;
    for (int k = 0; k < t.vars[v].expr->n_args; k++) {
      mi_expr_t *a = t.vars[v].expr->args[k];
      given = given ? mi_expr_new(MI_E_PLUS, given, a) : a;
    }
    int found = 0;
    for (int k = 0; k < t.n_terms; k++)
      for (int j = 0; j < t.terms[k].order; j++) if (t.terms[k].var[j] == v) {
        if (t.terms[k].order > 1) return mi_formula_fail(err, MI_F_TERMS, "formula", "Condition() terms cannot be part of an interaction.");
        found = drop[k] = 1;
        n_drop++;
      }
    if (!found) return mi_formula_fail(err, MI_F_TERMS, "formula", "`Condition()` can't be taken out of a formula.");
  }
  if (given) {
    mi_formula_t g;
    mi_terms_t   gt;
    memset(&g, 0, sizeof(g));
    g.rhs    = given;
    o.no_dot = 1;
    missing.n = 0;
    status = checked_terms(&g, data, &o, 0, &gt, &missing, err);
    if (!status) status = centred(&gt, data, &o, &d->z, err);
    if (status) return status;
    o.no_dot = 0;
    d->has_z = d->z.p > 0;
  }

  if (n_drop == t.n_terms) {
    if (!allow_empty) return mi_formula_fail(err, MI_F_TERMS, "formula", "`formula` has no terms to test.");
    d->x.n = rows ? n_rows : n;
    return MI_F_OK;
  }
  if (any) mi_terms_drop(&t, drop, &d->terms); else d->terms = t;
  return centred(&d->terms, data, &o, &d->x, err);
}


//======================================================
// da_design() (8.3).
//======================================================
int mi_da_design (const char *text, const mi_node *data, const char *groups, const int *rows, int n_rows,
                  const char *what, int standardize, mi_da_design_t *d, mi_formula_err_t *err) {

  int n, p, status;
  memset(d, 0, sizeof(*d));
  d->term = -1;
  if (!text && !groups)
    return mi_formula_fail(err, MI_F_DATA, "formula",
                           "`formula` or `groups` is required, such as `formula = ~ status + age` or `groups = \"status\"`.");
  status = check_data(data, &n, err);
  if (status) return status;
  if (groups && !mi_data_column(data, groups)) {
    if (text) return mi_formula_fail(err, MI_F_DATA, "term", "`term` must name the term of interest: a column of `data` in `formula`.");
    const char *const one[] = { groups };
    return mi_formula_fail(err, MI_F_DATA, "groups",
                           paste("`groups` must be the name of a column of `data`, but ", mi_name_list(one, 1), " is not one.", NULL));
  }

  mi_formula_opts_t o;
  memset(&o, 0, sizeof(o));
  o.rows              = rows;
  o.n_rows            = n_rows;
  o.na                = MI_NA_PASS;
  o.drop_levels       = 1;
  o.drop_logical      = 1;
  o.contrasts         = "contr.treatment";
  o.contrasts_ordered = "contr.treatment";

  mi_formula_t f;
  memset(&f, 0, sizeof(f));
  if (!text) f.rhs = mi_expr_name(groups);
  else {
    status = mi_formula_read(text, data, "`formula` must be a formula, such as `~ status + age`.", &f, err);
    if (status) return status;
  }

  mi_terms_t *t = &d->terms;
  mi_names_t  missing = { NULL, 0, 0 };
  status = checked_terms(&f, data, &o, 0, t, &missing, err);
  if (status) return status;

  if (standardize) {
    mi_names_t names = { NULL, 0, 0 }, flat = { NULL, 0, 0 };
    mi_terms_names(t, &names);
    for (int k = 0; k < names.n; k++) {
      mi_column_t c;
      status = mi_column_read(mi_data_column(data, names.s[k]), names.s[k], &o, &c, err);
      if (status) return status;
      int m = rows ? n_rows : n, i = 1;
      if (c.category) continue;
      while (i < m && c.x[i] == c.x[0]) i++;
      if (i >= m) mi_names_add(&flat, names.s[k]);
    }
    if (flat.n)
      return mi_formula_fail(err, MI_F_DATA, "formula",
                             paste("A numeric variable in `formula` has a single value, so it can't be standardized: ", mi_name_list(flat.s, flat.n), NULL));
    o.standardize = 1;
  }

  status = mi_model_frame(t, data, &o, &d->frame, err);
  if (status) return status;
  mi_names_t one = single(t, &d->frame);
  if (one.n)
    return mi_formula_fail(err, MI_F_DATA, "formula", paste("A categorical variable in `formula` has a single value: ", mi_name_list(one.s, one.n), NULL));
  status = mi_model_matrix(t, &d->frame, &o, &d->x, err);
  if (status) return status;

  n = d->x.n;
  p = d->x.p;
  if (standardize)
    for (size_t k = 0; k < (size_t) n * (size_t) p; k++) if (!mi_isfinite(d->x.x[k]))
      return mi_formula_fail(err, MI_F_DATA, "formula",
                             "The design has non-finite values. With `standardize = TRUE`, functions in `formula` (such as log(x)) apply to the "
                             "standardized variables: use `standardize = FALSE`.");
  if (!p) return mi_formula_fail(err, MI_F_TERMS, "formula", "`formula` has no terms.");
  if (n <= p)
    return mi_formula_fail(err, MI_F_DATA, "formula",
                           paste(what, " needs more samples than design columns: ", number(n), " sample", n != 1 ? "s" : "", ", ",
                                 number(p), " column", p != 1 ? "s" : "", ".", NULL));

  // The factors with a main effect.
  d->intercept = t->intercept ? 0 : -1;
  d->factors   = (mi_da_factor_t *) mi_alloc((size_t) t->n_vars + 1, sizeof(mi_da_factor_t));
  for (int v = 0; v < t->n_vars; v++) {
    const mi_column_t *c = &d->frame.col[v];
    // As R's da_design(): a factor whose name needs backticks is not among
    // them (section 12 of the specification, "Found on the way").
    if (!c->category || strcmp(t->vars[v].text, t->vars[v].code) != 0) continue;
    int main = 0, joint = 0, from = 0, m = 0;
    for (int k = 0; k < t->n_terms; k++)
      for (int j = 0; j < t->terms[k].order; j++) if (t->terms[k].var[j] == v) {
        if (t->terms[k].order == 1) main = k + 1; else joint = 1;
      }
    if (!main) continue;
    for (int j = p - 1; j >= 0; j--) if (d->x.assign[j] == main) { from = j; m++; }
    mi_da_factor_t *g = &d->factors[d->n_factors++];
    g->standard = m == c->n_levels - 1;
    g->rebase   = g->standard && !joint && t->intercept;
    g->n_levels = c->n_levels;
    g->column   = (int *) mi_alloc((size_t) c->n_levels, sizeof(int));
    g->code     = (int *) mi_alloc((size_t) n, sizeof(int));
    for (int j = 0; j < c->n_levels; j++) g->column[j] = !g->standard ? from + j : j ? from + j - 1 : -1;
    memcpy(g->code, c->code, (size_t) n * sizeof(int));
  }

  if (groups) {
    for (int k = 0; k < t->n_terms && d->term < 0; k++)
      if (strcmp(t->terms[k].order == 1 ? t->vars[t->terms[k].var[0]].text : t->terms[k].label, groups) == 0) d->term = k;
    if (d->term < 0) {
      const char *const name[] = { groups };
      return mi_formula_fail(err, MI_F_DATA, "groups", paste("`groups` must be a term in `formula`: ", mi_name_list(name, 1), " is not.", NULL));
    }
  }
  return MI_F_OK;
}


//======================================================
// batch_covariates() (8.3).
//======================================================
int mi_batch_covariates (const char *text, const mi_node *data, const int *rows, int n_rows,
                         const char *const *row_names, mi_design_t *d, mi_formula_err_t *err) {

  int n, p, status;
  memset(d, 0, sizeof(*d));
  mi_data_dim(data, &n, &p);
  if (rows) n = n_rows;
  d->n = n > 0 ? n : 0;
  if (!text) return MI_F_OK;

  mi_formula_t f;
  status = mi_formula_read(text, data, "`formula` must be a one-sided formula, such as `~ disease + age`.", &f, err);
  if (status) return status;
  if (!data)
    return mi_formula_fail(err, MI_F_DATA, "formula", "`formula` needs `data`: a data.frame of sample metadata with the variables it names.");
  status = check_data(data, &p, err);
  if (status) return status;

  mi_formula_opts_t o;
  memset(&o, 0, sizeof(o));
  o.rows         = rows;
  o.n_rows       = n_rows;
  o.na           = MI_NA_PASS;
  o.drop_levels  = 1;
  o.drop_logical = 1;

  mi_terms_t t;
  mi_names_t missing = { NULL, 0, 0 };
  status = checked_terms(&f, data, &o, 0, &t, &missing, err);
  if (missing.n) {
    // A correction returns every sample, so this names them.
    const char **bad = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
    int m = 0;
    for (int i = 0; i < n; i++) {
      int r = rows ? rows[i] : i, na = 0;
      for (int k = 0; k < missing.n && !na; k++) na = is_missing(mi_data_column(data, missing.s[k]), r);
      if (na) bad[m++] = row_names ? row_names[r] : number(r + 1);
    }
    err->text = paste(err->text, ", for ", number(m), " sample", m > 1 ? "s" : "", ": ", mi_name_list(bad, m),
                      ". A batch correction returns every sample of `counts`, so it doesn't leave samples out: fill in the covariates, "
                      "leave them out of `formula`, or remove those samples first.", NULL);
  }
  if (status || !t.n_terms) return status;
  t.intercept = 1;

  mi_model_frame_t mf;
  status = mi_model_frame(&t, data, &o, &mf, err);
  if (status) return status;
  mi_names_t one = single(&t, &mf);
  if (one.n)
    return mi_formula_fail(err, MI_F_DATA, "formula",
                           paste("A categorical variable in `formula` has a single value, so its effect can't be told apart from the batches': ",
                                 mi_name_list(one.s, one.n), NULL));
  status = mi_model_matrix(&t, &mf, &o, d, err);
  if (!status) mi_design_no_intercept(d);
  return status;
}


//======================================================
// Random terms (8.4).
//======================================================
static int has_bar (const mi_expr_t *e) {
  const mi_expr_t **spine;
  int n;
  e = mi_expr_spine(e, &spine, &n);
  for (int k = 0; k < n; k++)
    if (spine[k]->op == MI_E_BAR || spine[k]->op == MI_E_BAR2 || has_bar(spine[k]->r)) return 1;
  if ((e->l && has_bar(e->l)) || (e->r && has_bar(e->r))) return 1;
  for (int k = 0; k < e->n_args; k++) if (has_bar(e->args[k])) return 1;
  return 0;
}

static int is_one (const mi_expr_t *e) { return e->op == MI_E_NUMBER && e->num == 1 && !e->whole; }

// ( expr | name )
static int is_random (const mi_expr_t *e, int slopes) {
  if (e->op != MI_E_PAREN) return 0;
  e = e->l;
  return (e->op == MI_E_BAR || (slopes && e->op == MI_E_BAR2)) && (slopes || is_one(e->l)) && e->r->op == MI_E_NAME;
}

int mi_formula_random (const char *text, int slopes, mi_random_t *r, mi_formula_err_t *err) {

  mi_formula_t f;
  memset(r, 0, sizeof(*r));
  if (mi_formula_parse(strchr(text, '~') ? text : paste("~ ", text, NULL), &f, err)) return MI_F_OK;   // 8.1 has its error.

  // The parts between the outermost +, from the left.
  const mi_expr_t **spine, *term = NULL;
  int        n, k, n_random = 0, wrong = 0;
  mi_expr_t *fixed = NULL;
  (void) mi_expr_spine(f.rhs, &spine, &n);
  for (k = n; k > 0 && spine[k - 1]->op == MI_E_PLUS; k--);
  for (int j = k; j <= n; j++) {
    mi_expr_t *part = j > k ? spine[j - 1]->r : k < n ? spine[k]->l : f.rhs;
    if (has_bar(part)) {
      n_random++;
      term = part;
      if (!is_random(part, slopes)) wrong = 1;
    }
    else fixed = fixed ? mi_expr_new(MI_E_PLUS, fixed, part) : part;
  }
  if (!n_random) return MI_F_OK;

  if (wrong || n_random > 1)
    return mi_formula_fail(err, MI_F_TERMS, "formula", slopes
      ? "Of random effects, `formula` may have one term, of columns of `data`: a random intercept, such as `(1 | subject)`, or random slopes, "
        "such as `(day | subject)`, `(day || subject)` or `(splines::ns(day, 2) | subject)`."
      : "Of random effects, `formula` may have one random intercept, such as `(1 | subject)`, of a column of `data`.");
  if (!fixed) return mi_formula_fail(err, MI_F_TERMS, "formula", "`formula` must have at least one fixed effect besides `(1 | ...)`.");

  r->found      = 1;
  r->fixed.text = f.text;
  r->fixed.rhs  = fixed;
  r->group      = term->l->r->name;
  const mi_expr_t *slope = term->l->l;
  if (is_one(slope)) return MI_F_OK;

  mi_formula_t g;
  mi_terms_t   t;
  memset(&g, 0, sizeof(g));
  g.rhs = (mi_expr_t *) slope;
  int status = mi_formula_terms(&g, NULL, NULL, &t, err);
  if (status == MI_F_OUTSIDE) return status;
  if (status || !t.intercept)
    return mi_formula_fail(err, MI_F_TERMS, "formula",
                           paste("Random slopes always have their random intercept: `", mi_expr_text(term, 1), "` must not remove it (no `0 +` or `- 1`).", NULL));
  mi_names_t names = { NULL, 0, 0 };
  mi_expr_names(slope, &names);
  if (names.n != 1)
    return mi_formula_fail(err, MI_F_TERMS, "formula",
                           paste("Random slopes are of one numeric variable, such as `(day | subject)` or `(splines::ns(day, 2) | subject)`; `",
                                 mi_expr_text(term, 1), "` has ", names.n ? number(names.n) : "none", names.n ? " variables" : "", ".", NULL));
  r->slopes = slope;
  r->term   = term;
  r->diag   = term->l->op == MI_E_BAR2;
  return MI_F_OK;
}

int mi_random_slopes (const mi_random_t *r, const mi_node *data, const int *rows, int n_rows,
                      mi_design_t *d, mi_formula_err_t *err) {

  mi_names_t names = { NULL, 0, 0 };
  int        n, status = check_data(data, &n, err);
  memset(d, 0, sizeof(*d));
  if (status) return status;
  mi_expr_names(r->slopes, &names);
  const char    *v    = names.s[0];
  const mi_node *x    = mi_data_column(data, v);
  const char    *term = mi_expr_text(r->term, 1);
  if (!x) return mi_formula_fail(err, MI_F_DATA, "formula", paste("Not found in `data`: ", mi_name_list(names.s, 1), NULL));

  const char *cls = mi_node_inherits(x, "ordered") ? "ordered" : mi_node_attr(x, "levels") ? "factor"
                  : x->type == MI_T_STRING ? "character" : x->type == MI_T_LOGICAL ? "logical" : NULL;
  if (cls)
    return mi_formula_fail(err, MI_F_DATA, "formula",
                           paste("Random slopes are of a numeric variable: `", v, "` is ", cls, ". For a random intercept per level, use `(1 | ", v, ")`.", NULL));

  mi_formula_opts_t o;
  memset(&o, 0, sizeof(o));
  o.rows   = rows;
  o.n_rows = n_rows;
  o.na     = MI_NA_PASS;

  mi_formula_t     g;
  mi_terms_t       t;
  mi_model_frame_t mf;
  mi_names_t       missing = { NULL, 0, 0 };
  memset(&g, 0, sizeof(g));
  g.rhs = (mi_expr_t *) r->slopes;
  status = checked_terms(&g, data, &o, 0, &t, &missing, err);
  if (!status) status = mi_model_frame(&t, data, &o, &mf, err);
  if (!status) status = mi_model_matrix(&t, &mf, &o, d, err);
  if (status) return status;
  if (d->p > 4)
    return mi_formula_fail(err, MI_F_DATA, "formula",
                           paste("Random slopes `", term, "` have ", number(d->p), " columns with the intercept; at most 4 can be estimated here. "
                                 "Use fewer degrees of freedom, or `||`.", NULL));
  if (d->p < 2) return mi_formula_fail(err, MI_F_DATA, "formula", paste("Random slopes `", term, "` vary too little to be estimated.", NULL));
  return MI_F_OK;
}


//======================================================
// A model as its parts (8.6; R/mieco_schema.r).
//======================================================

// One more, whether or not it is there (mi_names_add() leaves out those
// that are).
static void push (mi_names_t *x, const char *s) {
  if (x->n == x->cap) {
    const char **now = (const char **) mi_alloc(2 * (size_t) x->cap + 8, sizeof(char *));
    if (x->n) memcpy(now, x->s, (size_t) x->n * sizeof(char *));
    x->s   = now;
    x->cap = 2 * x->cap + 8;
  }
  x->s[x->n++] = s;
}

// The text in a node, of a string or of a list of them, added to `here`,
// and to `all`, which has each once.
static void flat (const mi_node *x, mi_names_t *all, mi_names_t *here) {
  if (!x) return;
  if (x->type == MI_T_LIST) for (size_t k = 0; k < x->n; k++) flat(x->v.list[k], all, here);
  if (x->type != MI_T_STRING) return;
  for (size_t k = 0; k < x->n; k++) if (x->v.s[k]) {
    mi_names_add(all, x->v.s[k]);
    push(here, x->v.s[k]);
  }
}

static const char *joined (const mi_names_t *x, const char *sep, int code) {
  mi_text_t t = { NULL, 0, 0 };
  for (int k = 0; k < x->n; k++) {
    if (k) mi_text_adds(&t, sep);
    mi_text_adds(&t, code ? mi_name_code(x->s[k]) : x->s[k]);
  }
  return mi_text_end(&t);
}

static int is_number_column (const mi_node *x) {
  return (x->type == MI_T_DOUBLE || x->type == MI_T_INTEGER) && !mi_node_attr(x, "levels");
}

static int parts_text (const mi_node *m, const mi_node *data, const char **text, mi_formula_err_t *err) {

  static const char *const PARTS[] = { "terms", "interactions", "splines", "random", "condition" };
  const mi_node *names = mi_node_attr(m, "names");
  int ok = names && names->type == MI_T_STRING;
  for (size_t k = 0; ok && k < names->n; k++) {
    int j = 0;
    while (j < 5 && (!names->v.s[k] || strcmp(PARTS[j], names->v.s[k]) != 0)) j++;
    ok = j < 5;
  }
  if (!ok) return mi_formula_fail(err, MI_F_PARSE, "formula", "`formula` as parts, takes only terms, interactions, splines, random, condition.");

  const mi_node *inter = mi_node_get(m, "interactions"), *spl = mi_node_get(m, "splines"), *rnd = mi_node_get(m, "random");
  mi_names_t used = { NULL, 0, 0 }, numeric = { NULL, 0, 0 }, terms = used, cond = used, group = used, slope = used, rhs = used, skip = used;
  if (inter && inter->type != MI_T_LIST) inter = NULL;
  if (spl   && spl->type   != MI_T_LIST) spl   = NULL;
  if (rnd   && (rnd->type  != MI_T_LIST || !rnd->n)) rnd = NULL;

  flat(mi_node_get(m, "terms"), &used, &terms);
  flat(inter, &used, &skip);
  flat(mi_node_get(m, "condition"), &used, &cond);
  for (size_t k = 0; spl && k < spl->n; k++) flat(mi_node_get(spl->v.list[k], "var"), &used, &skip);
  for (size_t k = 0; spl && k < spl->n; k++) flat(mi_node_get(spl->v.list[k], "var"), &numeric, &skip);
  if (rnd) {
    flat(mi_node_get(rnd, "group"), &used, &group);
    flat(mi_node_get(rnd, "slope"), &used, &slope);
    for (int k = 0; k < slope.n; k++) mi_names_add(&numeric, slope.s[k]);
  }

  int n, p;
  mi_data_dim(data, &n, &p);
  if (n >= 0) {
    mi_names_t lost = { NULL, 0, 0 }, all = lost, text_ = lost;
    for (int k = 0; k < used.n; k++) if (!mi_data_column(data, used.s[k])) mi_names_add(&lost, paste("\"", used.s[k], "\"", NULL));
    for (int k = 0; k < p; k++) if (mi_data_name(data, k)) mi_names_add(&all, mi_data_name(data, k));
    if (lost.n)
      return mi_formula_fail(err, MI_F_DATA, "formula",
                             paste("`formula`: the metadata has no column ", joined(&lost, ", ", 0), ". Its columns: ", joined(&all, ", ", 0), ".", NULL));
    for (int k = 0; k < numeric.n; k++) if (!is_number_column(mi_data_column(data, numeric.s[k]))) mi_names_add(&text_, numeric.s[k]);
    if (text_.n)
      return mi_formula_fail(err, MI_F_DATA, "formula", paste("`formula` must name numeric columns: ", joined(&text_, ", ", 0), " is not.", NULL));
  }

  for (int k = 0; k < terms.n; k++) push(&rhs, mi_name_code(terms.s[k]));
  for (size_t k = 0; inter && k < inter->n; k++) {
    mi_names_t x = { NULL, 0, 0 };
    flat(inter->v.list[k], &skip, &x);
    if (x.n < 2) return mi_formula_fail(err, MI_F_PARSE, "formula", "`formula` : each interaction joins two or more columns.");
    push(&rhs, joined(&x, ":", 1));
  }
  for (size_t k = 0; spl && k < spl->n; k++) {
    const mi_node *df = mi_node_get(spl->v.list[k], "df");
    mi_names_t     x  = { NULL, 0, 0 };
    mi_expr_t     *e  = mi_expr_new(MI_E_NUMBER, NULL, NULL);
    flat(mi_node_get(spl->v.list[k], "var"), &skip, &x);
    e->num = !df || df->type == MI_T_NULL ? 3 : df->type == MI_T_DOUBLE && df->n ? df->v.d[0] : df->type == MI_T_INTEGER && df->n ? df->v.i[0] : 0;
    if (!(e->num >= 1) || floor(e->num) != e->num)
      return mi_formula_fail(err, MI_F_PARSE, "formula", "`formula` : a spline's `df` must be a whole number of at least 1.");
    push(&rhs, paste("splines::ns(", joined(&x, ", ", 1), ", ", mi_expr_text(e, 0), ")", NULL));
  }
  if (cond.n) push(&rhs, paste("Condition(", joined(&cond, " + ", 1), ")", NULL));
  if (rnd) {
    const mi_node *cor = mi_node_get(rnd, "correlated");
    if (!group.n) return mi_formula_fail(err, MI_F_PARSE, "formula", "`formula` : `random` needs a `group`.");
    push(&rhs, paste("(", slope.n ? mi_name_code(slope.s[0]) : "1",
                             cor && cor->type == MI_T_LOGICAL && cor->n == 1 && cor->v.i[0] == 0 ? " || " : " | ",
                             mi_name_code(group.s[0]), ")", NULL));
  }
  if (!rhs.n) return mi_formula_fail(err, MI_F_PARSE, "formula", "`formula` has no terms.");
  *text = paste("~ ", joined(&rhs, " + ", 0), NULL);
  return MI_F_OK;
}

int mi_formula_from_parts (const mi_node *model, const mi_node *data, const char **text, mi_formula_err_t *err) {

  if (model && model->type == MI_T_LIST) return parts_text(model, data, text, err);
  if (!model || (model->type != MI_T_STRING && model->type != MI_T_FORMULA) || model->n != 1 || !model->v.s[0])
    return mi_formula_fail(err, MI_F_PARSE, "formula", "`formula` must be a formula, or its parts.");

  mi_formula_t f;
  const char  *s = model->v.s[0];
  if (mi_formula_parse(strchr(s, '~') ? s : paste("~ ", mi_data_column(data, s) ? mi_name_code(s) : s, NULL), &f, err)) {
    // (R's message goes on with where its parser stopped.)
    const char *hint = mi_backtick_hint(s, data, ".");
    return mi_formula_fail(err, MI_F_PARSE, "formula", paste("`formula` is not a formula", *hint ? hint : ".", NULL));
  }
  *text = mi_formula_text(&f);

  int n, p;
  mi_data_dim(data, &n, &p);
  mi_names_t names = { NULL, 0, 0 }, lost = { NULL, 0, 0 };
  mi_expr_names(f.rhs, &names);
  for (int k = 0; k < names.n && n >= 0; k++) if (!mi_data_column(data, names.s[k])) mi_names_add(&lost, names.s[k]);
  if (lost.n)
    return mi_formula_fail(err, MI_F_DATA, "formula",
                           paste("`formula` names columns that the metadata doesn't have: ", joined(&lost, ", ", 0), ".",
                                 mi_backtick_hint(*text, data, ""), NULL));
  return MI_F_OK;
}
