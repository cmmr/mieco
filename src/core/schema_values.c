// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// One argument's value against its spec, and as the function would read it.
// Ported from mieco's own R code (R/mieco_schema.r): schema_value(),
// schema_type(), forms_text(), levels_column(), contrast_variables(),
// formula_first_term(), schema_limits(), schema_columns(), schema_choice() and
// schema_model().

#include "schema_ask.h"
#include "text_table.h"   // mi_is_number_text()

#include <limits.h>

typedef struct {
  ask_t         *a;
  const char    *arg;
  const mi_node *spec;
  const mi_node *x;
  mi_finding_t  *bad;
} check_t;

static const mi_node *check_type (const check_t *c, const char *type);

// What is wrong: "`norm` <text>". Returns NULL.
static const mi_node *says (const check_t *c, const char *code, const char *text) {
  mi_finding_t f = { c->arg, mi_text("%s%s", ask_arg(&c->a->words, c->arg), text), "invalid", code, NULL, NULL, NULL, NULL };
  *c->bad = f;
  return NULL;
}

static int takes (const mi_node *spec, const char *form) { return ask_has(ask_get(spec, "forms"), form); }

// setdiff(x, y): the texts of x that y lacks, each once.
static mi_names_t lacking (const char *const *x, size_t n, const char *const *y, size_t m) {
  mi_names_t out = { NULL, 0, 0 };
  for (size_t k = 0; k < n; k++) {
    int has = 0;
    for (size_t j = 0; j < m && !has; j++) has = same(x[k], y[j]);
    if (!has) mi_names_add(&out, x[k] ? x[k] : "NA");
  }
  return out;
}

static int any_missing (const mi_node *x) {
  for (size_t k = 0; k < x->n; k++) if (mi_is_missing(x, k)) return 1;
  return 0;
}

static int is_text (const mi_node *x) { return x->type == MI_T_STRING && x->n && !any_missing(x); }


//======================================================
// Formulas.
//======================================================
int ask_terms (const mi_node *f, mi_terms_t *t) {
  const char *text = f && f->type == MI_T_FORMULA ? f->v.s[0] : ask_one(f);
  mi_formula_t      p;
  mi_formula_err_t  err;
  mi_formula_opts_t o;
  if (!text) return 0;
  mi_formula_own(&o, NULL, 0);
  return !mi_formula_read(text, NULL, "", &p, &err) && !mi_formula_terms(&p, NULL, &o, t, &err);
}

static const char *variable_of (const mi_terms_t *t, int k) {
  const mi_var_t *v = &t->vars[t->terms[k].var[0]];
  return t->terms[k].order == 1 && v->kind == MI_V_COLUMN ? v->text : NULL;
}

const char *ask_one_term (const mi_node *f) {
  mi_formula_t     p;
  mi_formula_err_t err;
  mi_terms_t       t;
  const char      *text = ask_one(f);
  if (!text || mi_formula_read(text, NULL, "", &p, &err)) return NULL;
  mi_formula_t whole;
  if (strchr(text, '~') && !mi_formula_parse(text, &whole, &err) && whole.lhs) return NULL;
  if (!ask_terms(f, &t) || t.n_terms != 1 || t.n_vars != 1) return NULL;
  return variable_of(&t, 0);
}

// The first operand of a sum, `- x` and a number aside: the first term of a formula
// that holds functions which only R's mgcv knows (alpha_gam()'s).
static const mi_expr_t *first_of_sum (const mi_expr_t *e) {
  while (e && (e->op == MI_E_PLUS || e->op == MI_E_MINUS || e->op == MI_E_PAREN || e->op == MI_E_PLUS1)) {
    const mi_expr_t *l = e->l ? first_of_sum(e->l) : NULL;
    if (l) return l;
    if (e->op == MI_E_MINUS) return NULL;
    e = e->r;
  }
  return e && e->op != MI_E_NUMBER ? e : NULL;
}

static int has_smooth (const mi_expr_t *e) {
  static const char *const SMOOTHS[] = { "s", "te", "ti", "t2", NULL };
  if (!e) return 0;
  for (int k = 0; e->op == MI_E_CALL && SMOOTHS[k]; k++) if (same(e->name, SMOOTHS[k])) return 1;
  return has_smooth(e->l) || has_smooth(e->r);
}

const char *ask_first_term (const mi_node *f) {
  if (f->type == MI_T_LIST) {   // (A model's parts.)
    const char *const *terms = ask_strings(ask_get(f, "terms"));
    const mi_node     *all   = ask_unlist(ask_get(f, "terms"));
    return terms && all->n ? terms[0] : NULL;
  }
  mi_terms_t t;
  if (ask_terms(f, &t)) return t.n_terms ? variable_of(&t, 0) : NULL;
  mi_formula_t     p;
  mi_formula_err_t err;
  const char      *text = f->type == MI_T_FORMULA ? f->v.s[0] : ask_one(f);
  if (!text || mi_formula_parse(text, &p, &err) || !has_smooth(p.rhs)) return NULL;
  const mi_expr_t *first = first_of_sum(p.rhs);
  return first && first->op == MI_E_NAME ? first->name : NULL;
}


//======================================================
// Numbers.
//======================================================
static const mi_node *check_limits (const check_t *c, const mi_node *x) {
  double        lo = 0, hi = 0;
  int           has_lo = ask_number(c->spec, "min", &lo), has_hi = ask_number(c->spec, "max", &hi), off = 0;
  int           lo_x = ask_true(c->spec, "exclusive_min"), hi_x = ask_true(c->spec, "exclusive_max");
  const double *v = mi_doubles(x);
  for (size_t k = 0; k < x->n; k++) off |= (has_lo && (lo_x ? v[k] <= lo : v[k] < lo)) || (has_hi && (hi_x ? v[k] >= hi : v[k] > hi));
  if (!off) return x;
  const char *low = has_lo ? mi_text("%s%s", lo_x ? "greater than " : "at least ", ask_num(lo)) : "";
  const char *top = has_hi ? mi_text("%s%s", hi_x ? "less than " : "at most ", ask_num(hi)) : "";
  return says(c, "out_of_range", mi_text(" must be %s%s%s.", low, has_lo && has_hi ? " and " : "", top));
}

typedef struct { const char *arg, *column; const facts_t *of; } levels_t;
static levels_t levels_column (const check_t *c);

static const mi_node *check_number (const check_t *c, int whole) {
  const mi_node *x = c->x;
  if (!mi_is_numeric(x) || !x->n || any_missing(x)) return says(c, "wrong_type", " must be a number.");
  const double *v = mi_doubles(x);
  int           plain = 1;
  for (size_t k = 0; k < x->n; k++) {
    if (whole && mi_isfinite(v[k]) && floor(v[k]) != v[k]) return says(c, "wrong_type", " must be a whole number.");
    plain &= mi_isfinite(v[k]) && fabs(v[k]) <= INT_MAX;
  }
  if (!check_limits(c, x)) return NULL;

  // Levels by number.
  if (same(ask_text(c->spec, "type"), "levels")) {
    levels_t l = levels_column(c);
    double   n = !l.of ? NONE : l.of->n_levels > 0 ? l.of->n_levels : l.of->n_distinct;
    for (size_t k = 0; n >= 0 && k < x->n; k++) if (v[k] > n)
      return says(c, "unknown_level", mi_text(" must be levels of %s, by name or by number (1 to %s).", ask_arg(&c->a->words, l.arg), ask_num(n)));
  }
  if (!whole || !plain || (x->type == MI_T_INTEGER && !x->n_attr)) return x;
  mi_node *out = mi_node_new(NULL, MI_T_INTEGER, x->n);
  for (size_t k = 0; k < x->n; k++) out->v.i[k] = (int) v[k];
  return out;
}


//======================================================
// Choices.
//======================================================
static const mi_node *no_choice (const check_t *c, const mi_node *choices) {
  // (With labels, the choices' labels.)
  mi_text_t t = { NULL, 0, 0 };
  int       m = 0;
  for (size_t k = 0; k < choices->n; k++) {
    if (choices->type == MI_T_STRING && !choices->v.s[k]) continue;
    if (m++) mi_text_adds(&t, ", ");
    mi_text_adds(&t, c->a->words.labels ? ask_choice(&c->a->words, c->arg, choices, k) : ask_strings(choices)[k]);
  }
  // (Of an object that is no value, a function say, there is nothing to show.)
  const mi_node *given = ask_unlist(c->x);
  const char    *own   = given && mi_is_atomic(given) ? ask_joined(mi_labels(given), (int) given->n, "\", \"") : "";
  return says(c, "not_a_choice", mi_text(given && !mi_is_atomic(given) ? " must be one of: %s.%s" : " must be one of: %s, not \"%s\".", mi_text_end(&t), own));
}

static int same_letters (const char *a, const char *b, size_t n) {   // The first n, whatever their case.
  for (size_t k = 0; k < n; k++) {
    char x = a[k] >= 'A' && a[k] <= 'Z' ? (char) (a[k] + 32) : a[k], y = b[k] >= 'A' && b[k] <= 'Z' ? (char) (b[k] + 32) : b[k];
    if (x != y) return 0;
    if (!x) return 1;
  }
  return 1;
}

// Exactly, ignoring case, or by an unambiguous start.
static const char *fixed_choice (const mi_node *choices, const char *x) {
  for (size_t k = 0; k < choices->n; k++) if (same(choices->v.s[k], x)) return choices->v.s[k];
  for (int whole = 1; whole >= 0 && *x; whole--) {
    const char *hit = NULL;
    int         m   = 0;
    for (size_t k = 0; k < choices->n; k++)
      if (choices->v.s[k] && same_letters(choices->v.s[k], x, strlen(x) + (size_t) whole)) { hit = choices->v.s[k]; m++; }
    if (m == 1) return hit;
  }
  return NULL;
}

static const mi_node *check_choice (const check_t *c) {

  const char    *from    = ask_text(c->spec, "from");
  const mi_node *choices = ask_get(c->spec, "choices"), *x = c->x;
  if (from) {
    mi_node *ids = mi_node_new(NULL, MI_T_STRING, choices->n);
    for (size_t k = 0; k < choices->n; k++) ids->v.s[k] = ask_text(choices->v.list[k], "id");
    choices = ids;
  }
  if (!choices) choices = mi_node_new(NULL, MI_T_STRING, 0);

  if (!from && mi_is_numeric(choices)) {
    const double *own = mi_doubles(choices), *v = mi_is_numeric(x) ? mi_doubles(x) : NULL;
    int           ok  = v != NULL;
    for (size_t k = 0; ok && k < x->n; k++) {
      int has = 0;
      for (size_t j = 0; j < choices->n; j++) has |= own[j] == v[k];
      ok = has;
    }
    if (!ok) return no_choice(c, choices);
    if (choices->type != MI_T_INTEGER || (x->type == MI_T_INTEGER && !x->n_attr)) return x;
    mi_node *out = mi_node_new(NULL, MI_T_INTEGER, x->n);
    for (size_t k = 0; k < x->n; k++) out->v.i[k] = (int) v[k];
    return out;
  }

  if (!from && x->n == 1 && mi_is_atomic(x) && mi_is_missing(x, 0) && any_missing(choices)) return mi_node_logical(NULL, MI_NODE_NA_INT);
  if (x->type != MI_T_STRING || any_missing(x)) return no_choice(c, choices);
  mi_node *out = mi_node_new(NULL, MI_T_STRING, x->n);
  int      changed = x->n_attr;
  for (size_t k = 0; k < x->n; k++) {
    const char *id = from ? mi_schema_match(from, x->v.s[k]) : fixed_choice(choices, x->v.s[k]);
    if (!id || !ask_has(choices, id)) return no_choice(c, choices);
    out->v.s[k] = id;
    changed |= !same(id, x->v.s[k]);
  }
  return changed ? out : x;
}


//======================================================
// Variables of the samples.
//======================================================
// Names of columns, of the class that `spec` (or NULL) wants.
static const mi_node *check_names (const check_t *c, const mi_node *x, const mi_node *spec) {

  const info_t *info = &c->a->info;
  if (x->type != MI_T_STRING || any_missing(x)) return says(c, "wrong_type", " must name columns of the metadata.");
  if (!info->has_columns) return x;
  mi_names_t miss = lacking(x->v.s, x->n, info->names, (size_t) info->n_columns), odd = { NULL, 0, 0 };
  if (miss.n) {
    says(c, "unknown_column", mi_text(": the metadata has no column \"%s\". Its columns: %s.",
         ask_joined(miss.s, miss.n, "\", \""), ask_joined(info->names, info->n_columns, ", ")));
    c->bad->columns = ask_words(miss.s, miss.n);
    return NULL;
  }
  if (!spec || !same(ask_text(spec, "class"), "numeric")) return x;
  const char **all = (const char **) mi_alloc(x->n + 1, sizeof(char *));
  int          n   = 0;
  for (size_t k = 0; k < x->n; k++) {
    const facts_t *f = ask_column(info, x->v.s[k]);
    if (f->cls == OF_NUMBERS) continue;
    // Those of a second table (cross_assoc()'s `y`) may be logical, which it reads as 0 and 1.
    int ok = same(ask_text(spec, "type"), "columns") && takes(spec, "counts") && f->factor != 1 && f->n_levels > 0;
    for (int l = 0; ok && l < f->n_levels; l++) ok = same(f->levels[l], "FALSE") || same(f->levels[l], "TRUE");
    if (ok) continue;
    all[n++] = x->v.s[k];
    mi_names_add(&odd, x->v.s[k]);
  }
  if (!n) return x;
  says(c, "column_type", mi_text(" must name numeric columns: %s is not.", ask_joined(all, n, ", ")));
  c->bad->columns = ask_words(odd.s, odd.n);
  return NULL;
}

static const mi_node *check_values (const check_t *c) {
  const mi_node *x = c->x;
  int            n = c->a->info.n_samples;
  if (!ask_is_vector(x)) return says(c, "wrong_type", " must be a vector of values.");
  // Text given for numeric columns is their names.
  if (same(ask_text(c->spec, "type"), "columns") && same(ask_text(c->spec, "class"), "numeric") && x->type == MI_T_STRING)
    return says(c, "wrong_type", " must name columns of the metadata, or be numbers.");
  if (n >= 0 && x->n != (size_t) n) return says(c, "wrong_length", mi_text(" must have one value per sample (%d), not %.0f.", n, (double) x->n));
  return x;
}

// Column names, or one value per sample: names when they are all columns (or, with no
// columns known, few enough).
static const mi_node *check_samples (const check_t *c) {
  const mi_node *x    = c->x;
  const info_t  *info = &c->a->info;
  double         most = INFINITY;
  int            names = x->type == MI_T_STRING && !any_missing(x);
  ask_number(c->spec, "max_n", &most);
  if (names) {
    int one_each = info->n_samples >= 0 && x->n == (size_t) info->n_samples;
    if (info->has_columns) {
      int all = 1;
      for (size_t k = 0; k < x->n && all; k++) all = ask_column_at(info, x->v.s[k]) >= 0;
      names = all || !one_each;
    }
    else names = (double) x->n <= most && !one_each;
  }
  if (!names) return check_values(c);
  if ((double) x->n > most) return says(c, "too_many", mi_text(" names at most %s column%s.", ask_num(most), most > 1 ? "s" : ""));
  return check_names(c, x, c->spec);
}

static const mi_node *check_features (const check_t *c) {
  const mi_node *x    = c->x, *own = c->a->info.features;
  size_t         nf   = own ? own->n : 0;
  const char    *from = nf ? mi_text(", from 1 to %.0f", (double) nf) : "";
  if (x->type == MI_T_STRING) {
    mi_names_t miss = { NULL, 0, 0 };
    if (nf) miss = lacking(x->v.s, x->n, own->v.s, nf);
    if (!miss.n) return x;
    says(c, "unknown_feature", mi_text(" names features that the data don't have: %s.", ask_joined(miss.s, miss.n < 5 ? miss.n : 5, ", ")));
    c->bad->features = ask_words(miss.s, miss.n);
    return NULL;
  }
  if (mi_is_numeric(x)) {
    const double *v = mi_doubles(x);
    for (size_t k = 0; k < x->n; k++)
      if (!mi_isfinite(v[k]) || floor(v[k]) != v[k] || v[k] < 1 || (nf && v[k] > (double) nf) || v[k] > INT_MAX)
        return says(c, "unknown_feature", mi_text(" must be feature indices%s.", from));
    if (x->type == MI_T_INTEGER && !x->n_attr) return x;
    mi_node *out = mi_node_new(NULL, MI_T_INTEGER, x->n);
    for (size_t k = 0; k < x->n; k++) out->v.i[k] = (int) v[k];
    return out;
  }
  if (x->type != MI_T_LOGICAL) return says(c, "wrong_type", " must be feature names, indices or a logical vector.");
  if (any_missing(x) || (nf && x->n != nf))
    return says(c, "wrong_length", mi_text(" as a logical vector, must have one value per feature%s.", nf ? mi_text(" (%.0f)", (double) nf) : ""));
  return x;
}

static const mi_node *check_rank (const check_t *c) {
  const mi_node *own = c->a->info.ranks;
  const char    *x   = ask_one(c->x);
  if (!x || !*x) return says(c, "wrong_type", " must name a rank of the taxonomy, such as \"Phylum\".");
  int has = !own || !own->n;
  for (size_t k = 0; !has && k < own->n; k++) has = own->v.s[k] && same_letters(own->v.s[k], x, strlen(x) + 1);
  return has ? c->x : says(c, "unknown_rank", mi_text(" must be one of the ranks: %s.", ask_joined(own->v.s, (int) own->n, ", ")));
}

// Named sets of columns of `data`.
static const mi_node *check_column_sets (const check_t *c) {

  const mi_node *x = c->x, *names = x->type == MI_T_LIST ? mi_node_attr(x, "names") : NULL;
  int            ok = names != NULL && !mi_node_inherits(x, "data.frame");
  for (size_t k = 0; ok && k < names->n; k++) {
    ok = names->v.s[k] && *names->v.s[k];
    for (size_t j = 0; ok && j < k; j++) ok = !same(names->v.s[j], names->v.s[k]);
  }
  if (!ok) return says(c, "wrong_type", " must be a list of sets of columns of the metadata, each named, such as list(env = c(\"ph\", \"temp\"), space = c(\"x\", \"y\")).");
  double least = 2, most = INFINITY;
  ask_number(c->spec, "min_n", &least);
  ask_number(c->spec, "max_n", &most);
  if ((double) x->n < least || (double) x->n > most)
    return says(c, "wrong_length", mi_text(" must have from %s to %s sets, not %.0f.", ask_num(least), ask_num(most), (double) x->n));

  mi_node *out = mi_node_new(NULL, MI_T_LIST, x->n);
  mi_node_set_attr(NULL, out, "names", (mi_node *) names);
  for (size_t k = 0; k < x->n; k++) {
    const mi_node *v = ask_unlist(x->v.list[k]);
    if (!v || v->type != MI_T_STRING || !v->n) return says(c, "wrong_type", " must hold column names of the metadata in each set.");
    if (v->n_attr) v = mi_node_wrap(NULL, MI_T_STRING, v->v.s, v->n);
    out->v.list[k] = (mi_node *) v;
    // A one-sided formula as text, as a history keeps a set that is not a sum of
    // columns: its variables must be columns.
    if (v->n == 1 && v->v.s[0] && strchr(v->v.s[0], '~')) {
      mi_formula_t     f;
      mi_formula_err_t err;
      mi_names_t       vars = { NULL, 0, 0 };
      const char      *msg  = mi_text("%s must hold column names of the metadata or formulas.", ask_arg(&c->a->words, c->arg));
      if (mi_formula_read(v->v.s[0], ask_columns_node(&c->a->info), msg, &f, &err)) {
        mi_finding_t bad = { c->arg, err.text, "invalid", "formula", NULL, NULL, NULL, NULL };
        *c->bad = bad;
        return NULL;
      }
      mi_expr_names(f.rhs, &vars);
      if (!check_names(c, ask_words(vars.s, vars.n), NULL)) return NULL;
    }
    else if (!check_names(c, v, NULL)) return NULL;
  }
  return out;
}


//======================================================
// Levels.
//======================================================
// The column whose values an argument of type `levels` takes: the one that its `of`
// names; for `groups` not given, `term`, or, without one, the first term of `formula`,
// which `groups` alone stands for.
static levels_t levels_column (const check_t *c) {
  levels_t       l   = { ask_text(c->spec, "of"), NULL, NULL };
  const mi_node *col = ask_get(c->a->args, l.arg);
  if (same(l.arg, "groups") && is_null(col)) {
    const mi_node *term = ask_get(c->a->args, "term"), *f = ask_get(c->a->args, "formula");
    if (!is_null(term)) { l.arg = "term"; col = term; }
    else if (!is_null(f)) {
      l.arg    = "formula";
      l.column = ask_first_term(f);
      col      = NULL;
    }
  }
  if (!l.column) l.column = ask_one(col);
  if (l.column) l.of = ask_column(&c->a->info, l.column);
  return l;
}

// For a `contrast` with a formula, where neither `groups` nor `term` says which of its
// variables it is of: the categorical ones that are terms of their own. 0 when that is
// not so.
static int contrast_variables (const check_t *c, mi_names_t *vars) {
  const mi_node *args = c->a->args, *f = ask_get(args, "formula");
  mi_names_t     none = { NULL, 0, 0 }, all = none;
  mi_terms_t     t;
  *vars = none;
  if (!same(c->arg, "contrast") || !same(ask_text(c->spec, "of"), "groups")) return 0;
  if (!is_null(ask_get(args, "groups")) || !is_null(ask_get(args, "term")) || is_null(f)) return 0;
  if (f->type == MI_T_LIST) {
    const mi_node *terms = ask_unlist(ask_get(f, "terms"));
    for (size_t k = 0; terms && k < terms->n; k++) if (mi_labels(terms)[k]) mi_names_add(&all, mi_labels(terms)[k]);
  }
  else if (ask_terms(f, &t)) for (int k = 0; k < t.n_terms; k++) if (variable_of(&t, k)) mi_names_add(&all, variable_of(&t, k));
  for (int k = 0; k < all.n; k++) {
    const facts_t *x = ask_column(&c->a->info, all.s[k]);
    if (x && x->n_levels > 0) mi_names_add(vars, all.s[k]);
  }
  return 1;
}

static const mi_node *check_levels (const check_t *c) {

  const mi_node *x    = c->x;
  const info_t  *info = &c->a->info;
  int            ok   = ask_is_vector(x) && !any_missing(x);
  mi_names_t     vars;
  // Of the first of the formula's categorical variables that has both levels, as the
  // functions read it.
  if (contrast_variables(c, &vars)) {
    if (!ok) return says(c, "wrong_type", mi_text(" must be levels of a variable of %s.", ask_arg(&c->a->words, "formula")));
    const char *const *s   = mi_labels(x);
    const char        *all = "";
    if (!vars.n) return x;
    for (int v = 0; v < vars.n; v++) {
      const facts_t *f = ask_column(info, vars.s[v]);
      if (!lacking(s, x->n, f->levels, (size_t) f->n_levels).n) return x;
      all = mi_text("%s%s\"%s\": %s", all, v ? "; " : "", vars.s[v], ask_joined(f->levels, f->n_levels, ", "));
    }
    says(c, "unknown_level", mi_text(" must be levels of one categorical variable of %s (%s), not %s.",
         ask_arg(&c->a->words, "formula"), all, ask_joined(s, (int) x->n, ", ")));
    c->bad->levels  = ask_words(s, (int) x->n);
    c->bad->columns = ask_words(vars.s, vars.n);
    return NULL;
  }
  levels_t l = levels_column(c);
  if (!mi_is_atomic(x) || any_missing(x)) return says(c, "wrong_type", mi_text(" must be values of %s.", ask_arg(&c->a->words, l.arg)));
  // A number is the level's number, where the function takes one.
  if (mi_is_numeric(x) && takes(c->spec, "integer")) return check_number(c, 1);
  if (!l.of || l.of->n_levels < 1) return x;
  mi_names_t miss = lacking(mi_labels(x), x->n, l.of->levels, (size_t) l.of->n_levels);
  if (!miss.n) return x;
  says(c, "unknown_level", mi_text(" must be values of %s (\"%s\": %s)%s, not %s.", ask_arg(&c->a->words, l.arg), l.column,
       ask_joined(l.of->levels, l.of->n_levels, ", "), takes(c->spec, "integer") ? " or their numbers" : "", ask_joined(miss.s, miss.n, ", ")));
  c->bad->levels  = ask_words(miss.s, miss.n);
  c->bad->columns = ask_word(l.column);
  return NULL;
}


//======================================================
// Models and formulas.
//======================================================
static const mi_node *check_model (const check_t *c) {
  const mi_node   *allows = ask_get(c->spec, "model");
  mi_formula_err_t err;
  const char      *text;
  if (!mi_formula_from_parts(c->x, allows && allows->type == MI_T_LIST ? allows : NULL, ask_columns_node(&c->a->info), &text, &err)) {
    if (same(ask_one(c->x), text) && !c->x->n_attr) return c->x;
    return ask_word(text);
  }
  mi_formula_say(&err, ask_arg(&c->a->words, c->arg), c->arg);
  mi_finding_t f = { c->arg, err.text, "invalid", "formula", NULL, err.n_columns ? ask_words(err.columns, err.n_columns) : NULL, NULL, NULL };
  *c->bad = f;
  return NULL;
}

// Whether a value for an argument of another type (`given`: columns) is a formula as text.
static int is_formula_word (const mi_node *spec, const mi_node *x) {
  const char *s = ask_one(x);
  return s && *s == '~' && takes(spec, "formula") && !same(ask_text(spec, "type"), "model");
}

static int is_object (const mi_node *x) { return x->type == MI_T_LIST || mi_node_attr(x, "dim"); }

static int is_matrix (const mi_node *x) {
  const mi_node *dim = mi_node_attr(x, "dim");
  return dim && dim->n == 2;
}

static int is_function (const mi_node *x) {
  return mi_node_inherits(x, ".unsupported") && (same(x->v.s[0], "closure") || same(x->v.s[0], "builtin") || same(x->v.s[0], "special"));
}


//======================================================
// One type or form: schema_type().
//======================================================
static const mi_node *check_type (const check_t *c, const char *type) {

  const mi_node *x = c->x;
#define IS(t) same(type, t)
  if (IS("logical")) return x->type == MI_T_LOGICAL && x->n && !any_missing(x) ? x : says(c, "wrong_type", " must be TRUE or FALSE.");
  if (IS("integer")) return check_number(c, 1);
  if (IS("number"))  return check_number(c, 0);
  if (IS("string"))  return is_text(x) ? x : says(c, "wrong_type", " must be a character string.");
  if (IS("choice"))  return check_choice(c);
  if (IS("values"))  return check_values(c);
  if (IS("samples")) return check_samples(c);
  if (IS("columns")) return is_text(x) ? check_names(c, x, c->spec) : says(c, "wrong_type", " must name columns of the metadata.");
  if (IS("features"))    return check_features(c);
  if (IS("rank"))        return check_rank(c);
  if (IS("column_sets")) return check_column_sets(c);
  if (IS("levels"))      return check_levels(c);
  if (IS("model"))       return check_model(c);
  if (IS("formula")) {
    if (x->type == MI_T_FORMULA) return x;
    const char *s = ask_one(x);
    return s && strchr(s, '~') ? x : says(c, "wrong_type", " must be a formula.");
  }
  if (IS("list"))   return x->type == MI_T_LIST ? x : says(c, "wrong_type", " must be a list.");
  // R objects, which only reach here as forms of another argument.
  if (IS("matrix") || IS("table"))
    return is_matrix(x) || mi_node_inherits(x, "data.frame") ? x : says(c, "wrong_type", " must be a matrix or data frame.");
  if (IS("function"))   return is_function(x) ? x : says(c, "wrong_type", " must be a function.");
  if (IS("dist"))       return mi_node_inherits(x, "dist") || is_matrix(x) ? x : says(c, "wrong_type", " must be distances.");
  if (IS("counts"))     return is_object(x) || !mi_is_atomic(x) ? x : says(c, "wrong_type", " must be a count table.");
  if (IS("ordination")) return is_object(x) || !mi_is_atomic(x) ? x : says(c, "wrong_type", " must be an ordination.");
  static const char ANY[] = "tree result alpha object metadata dots";
  if (!ask_among(type, ANY)) mi_error("Internal error: unknown schema type \"%s\".", type);
  return x;
#undef IS
}

// The other forms of a value that a web form can give too, in words. (Those that only R
// can, such as a matrix, are in the help page.) NULL when there are none.
static const char *forms_text (const check_t *c) {
  static const char *const WORDS[][2] = {
    { "logical", "TRUE or FALSE" }, { "integer", "a whole number" }, { "number", "a number" }, { "string", "text" }, { "formula", "a formula" } };
  const mi_node *forms = ask_get(c->spec, "forms");
  const char    *all   = "";
  for (size_t k = 0; forms && k < forms->n; k++) {
    const char *f = forms->v.s[k], *w = NULL;
    if (same(f, ask_text(c->spec, "type"))) continue;
    if (same(f, "choice")) w = ask_choices(&c->a->words, c->arg, ask_get(c->spec, "choices"));
    for (int j = 0; j < 5; j++) if (same(f, WORDS[j][0])) w = WORDS[j][1];
    if (w) all = mi_text("%s%s%s", all, *all ? ", or " : "", w);
  }
  return *all ? all : NULL;
}

// Text that is numbers and words together, for an argument that takes several of either
// (c("0.3", "sqrt"), of random_forest()'s `max_features`), with the words as the choices
// have them. NULL when it isn't that; and with *bad, when a number of it is out of range.
static const mi_node *check_mixed (const check_t *c, int *refused) {
  const mi_node *x = c->x, *forms = ask_get(c->spec, "forms"), *choices = ask_get(c->spec, "choices");
  if (x->type != MI_T_STRING || x->n < 2 || any_missing(x) || !takes(c->spec, "choice") || !choices || choices->type != MI_T_STRING) return NULL;
  if (!same(ask_text(c->spec, "type"), "number") && !ask_has(forms, "number")) return NULL;
  mi_node *out = mi_node_new(NULL, MI_T_STRING, x->n), *num = mi_node_new(NULL, MI_T_DOUBLE, x->n);
  size_t   n   = 0;
  for (size_t k = 0; k < x->n; k++) {
    const char *id = fixed_choice(choices, x->v.s[k]);
    out->v.s[k] = id ? id : x->v.s[k];
    if (id) continue;
    if (!mi_is_number_text(x->v.s[k])) return NULL;
    num->v.d[n] = mi_number_of_text(x->v.s[k]);
    if (mi_isnan(num->v.d[n++])) return NULL;
  }
  num->n = n;
  if (!n || n == x->n) return NULL;
  if (!check_limits(c, num)) { *refused = 1; return NULL; }
  return out;
}

// Whether it is names of features, given to an argument of another type that takes them too
// (plot_abundance()'s `n_features`): several, whatever its `max_n`.
static int names_features (const check_t *c) {
  return is_text(c->x) && takes(c->spec, "features") && !same(ask_text(c->spec, "type"), "features");
}

// The value as one of the types that the argument takes: its own, or another form.
static const mi_node *check_forms (const check_t *c) {

  const char    *type = ask_text(c->spec, "type");
  const mi_node *out  = check_type(c, type), *forms = ask_get(c->spec, "forms");
  if (out) return out;
  int refused = 0;
  if ((out = check_mixed(c, &refused)) != NULL || refused) return out;

  mi_finding_t other;
  check_t      also = *c;
  also.bad = &other;
  for (size_t k = 0; forms && k < forms->n; k++)
    if (!same(forms->v.s[k], type) && (out = check_type(&also, forms->v.s[k])) != NULL) return out;

  // (Words where a number or the names of features would do are read as names.)
  if (names_features(c)) return check_type(c, "features");
  const char *more = ask_among(type, "logical integer number string choice") ? forms_text(c) : NULL;
  if (more) c->bad->message = mi_text("%s It may also be %s.", c->bad->message, more);
  return NULL;
}

// The values of `x` at `at` (from 0; -1: a missing one).
static mi_node *values_at (const mi_node *x, const int *at, size_t n) {
  mi_node *out = mi_node_new(NULL, x->type, n);
  for (size_t k = 0; k < n; k++) {
    if      (x->type == MI_T_STRING) out->v.s[k] = at[k] < 0 ? NULL       : x->v.s[at[k]];
    else if (x->type == MI_T_DOUBLE) out->v.d[k] = at[k] < 0 ? MI_NA_REAL : x->v.d[at[k]];
    else                             out->v.i[k] = at[k] < 0 ? MI_NA_INT  : x->v.i[at[k]];
  }
  return out;
}

// The values that da_sensitivity() is to try of a setting. Those that are missing are the base
// run's own, and the others are checked without them; formulas one by one.
static const mi_node *check_varied (check_t *c) {
  const mi_node *x  = c->x;
  int           *at = (int *) mi_alloc(x->n + 1, sizeof(int)), *back = (int *) mi_alloc(x->n + 1, sizeof(int)), n = 0;
  for (size_t k = 0; k < x->n; k++) {
    back[k] = mi_is_missing(x, k) ? -1 : n;
    if (back[k] >= 0) at[n++] = (int) k;
  }
  if (!n) return says(c, "wrong_type", ": every value is the base run's, so there is nothing to vary.");
  c->x = values_at(x, at, (size_t) n);
  if (c->x->type != MI_T_STRING || !same(ask_text(c->spec, "type"), "model")) {
    const mi_node *some = check_forms(c);
    return some ? values_at(some, back, x->n) : NULL;
  }
  mi_node *all = mi_node_new(NULL, MI_T_STRING, (size_t) n);
  for (int k = 0; k < n; k++) {
    c->x = mi_node_string(NULL, x->v.s[at[k]]);
    const mi_node *one = check_forms(c);
    if (!one) return NULL;
    all->v.s[k] = ask_one(one);
  }
  return values_at(all, back, x->n);
}

const mi_node *ask_value (ask_t *a, const char *arg, const mi_node *spec, const mi_node *x, mi_finding_t *bad) {

  static const mi_node NOTHING = { MI_T_NULL, 0, { NULL }, 0, NULL, NULL };
  const char *type = ask_text(spec, "type");
  check_t     c    = { a, arg, spec, x, bad };

  // "auto", which the function resolves itself; NULL means the same.
  if (!is_null(ask_get(spec, "auto"))) {
    if (is_null(x)) return &NOTHING;
    const mi_node *one = ask_unlist(x);
    if (one && same(ask_one(one), "auto")) return one == x && !x->n_attr ? x : ask_word("auto");
  }
  if (is_null(x)) return is_null(ask_get(spec, "null")) ? says(&c, "null", " must not be NULL.") : &NOTHING;

  // JSON arrays come as lists of single values.
  if (x->type == MI_T_LIST && !ask_among(type, "model list column_sets") && x->n && ask_flat(x) && !(same(type, "features") && takes(spec, "list"))) {
    const mi_node *names = same(type, "string") && takes(spec, "list") ? mi_node_attr(x, "names") : NULL;
    c.x = x = ask_unlist(x);
    if (names) mi_node_set_attr(NULL, (mi_node *) x, "names", (mi_node *) names);   // (Colours by what they are of.)
  }

  double most;
  size_t n = ask_length(x);
  if (ask_number(spec, "max_n", &most) && (double) n > most && x->type != MI_T_LIST && !same(type, "samples") && !names_features(&c))
    return says(&c, "too_many", mi_text(" takes at most %s value%s, not %.0f.", ask_num(most), most > 1 ? "s" : "", (double) n));

  // One word that starts with `~` is a formula wherever one can be given, and no column's name.
  if (is_formula_word(spec, x)) {
    mi_formula_t     f;
    mi_formula_err_t err;
    return mi_formula_parse(x->v.s[0], &f, &err) ? says(&c, "formula", " is not a formula.") : x;
  }

  if (ask_true(spec, "vary") && ask_is_vector(x) && x->n > 1 && (any_missing(x) || (same(type, "model") && x->type == MI_T_STRING))) {
    int none = 1;
    for (size_t k = 0; k < x->n; k++) none &= mi_is_missing(x, k);
    if (none || x->type != MI_T_LOGICAL) return check_varied(&c);
  }
  return check_forms(&c);
}
