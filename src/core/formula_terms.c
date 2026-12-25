// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The terms of a model formula: which variables, in which order, and how
// each is coded in each term.
//
// Written from plans/formula_spec.md (section 4) and its test vectors only:
// see formula.h.

#include "formula.h"

#include <stdio.h>   // snprintf


//======================================================
// Sets of variables, each kept once. A term is one, and
// goes by its number: the lists of section 4.2 are of
// these numbers.
//======================================================
typedef struct {
  int  n;
  int *v;    // Increasing.
} set_t;

typedef struct {
  int *id;
  int  n, cap;
} list_t;

typedef struct {

  const mi_node           *data;
  const mi_formula_opts_t *opts;
  mi_formula_err_t        *err;
  int                      status;

  mi_var_t *vars;
  int       n_vars, cap_vars;
  int      *var_table, var_size;    // Open addressing on `code`; -1: free.
  mi_names_t left;                  // The names of the left side.
  int       intercept;

  set_t *sets;
  int    n_sets, cap_sets;
  int   *table, table_size;         // Open addressing on `v`; -1: free.
  int   *stamp, now;                // stamp[id] == now: it is in the list
                                    // being made.
} terms_t;

static int fail (terms_t *c, int kind, const char *text) {
  if (!c->status) c->status = mi_formula_fail(c->err, kind, "formula", text);
  return c->status;
}

static void *grown (const void *was, size_t n, size_t cap, size_t size) {
  void *now = mi_alloc(cap, (int) size);
  if (n) memcpy(now, was, n * size);
  return now;
}

static uint32_t hash_ints (const int *v, int n) {
  uint32_t h = 2166136261u;
  for (int k = 0; k < n; k++) { h ^= (uint32_t) v[k]; h *= 16777619u; h ^= h >> 15; }
  return h;
}

static uint32_t hash_text (const char *s) {
  uint32_t h = 2166136261u;
  for (; *s; s++) { h ^= (unsigned char) *s; h *= 16777619u; }
  return h ^ h >> 15;
}

// The number of the set of the n variables `v`, a copy of which is kept if
// it is new.
static int set_id (terms_t *c, const int *v, int n) {

  if (2 * (c->n_sets + 1) > c->table_size) {
    if (c->n_sets > INT_MAX / 8) mi_error("`formula` has too many terms.");   // # nocov
    c->table_size = c->table_size ? 2 * c->table_size : 64;
    c->table      = (int *) mi_alloc((size_t) c->table_size, sizeof(int));
    for (int k = 0; k < c->table_size; k++) c->table[k] = -1;
    for (int id = 0; id < c->n_sets; id++) {
      uint32_t at = hash_ints(c->sets[id].v, c->sets[id].n) & (uint32_t) (c->table_size - 1);
      while (c->table[at] >= 0) at = (at + 1) & (uint32_t) (c->table_size - 1);
      c->table[at] = id;
    }
  }

  uint32_t at = hash_ints(v, n) & (uint32_t) (c->table_size - 1);
  for (; c->table[at] >= 0; at = (at + 1) & (uint32_t) (c->table_size - 1)) {
    const set_t *s = &c->sets[c->table[at]];
    if (s->n == n && memcmp(s->v, v, (size_t) n * sizeof(int)) == 0) return c->table[at];
  }

  if (c->n_sets == c->cap_sets) {
    int cap     = 2 * c->cap_sets + 32;
    c->sets     = (set_t *) grown(c->sets,  (size_t) c->n_sets, (size_t) cap, sizeof(set_t));
    c->stamp    = (int *)   grown(c->stamp, (size_t) c->n_sets, (size_t) cap, sizeof(int));
    c->cap_sets = cap;
  }
  if ((c->n_sets & 0xFFFF) == 0xFFFF) mi_check_interrupt();
  c->sets[c->n_sets].n  = n;
  c->sets[c->n_sets].v  = (int *) grown(v, (size_t) n, (size_t) n, sizeof(int));
  c->stamp[c->n_sets]   = 0;
  c->table[at]          = c->n_sets;
  return c->n_sets++;
}

// Writes the union of two sets to `out`; returns its size.
static int unite (const int *a, int na, const int *b, int nb, int *out) {
  int i = 0, j = 0, n = 0;
  while (i < na || j < nb) {
    if      (j == nb || (i < na && a[i] < b[j])) out[n++] = a[i++];
    else if (i == na || b[j] < a[i])             out[n++] = b[j++];
    else                                         { out[n++] = a[i++]; j++; }
  }
  return n;
}

static void push (list_t *l, int id) {
  if (l->n == l->cap) {
    int cap = l->cap ? 2 * l->cap : 8;
    l->id   = (int *) grown(l->id, (size_t) l->n, (size_t) cap, sizeof(int));
    l->cap  = cap;
  }
  l->id[l->n++] = id;
}

// Starts a list whose elements push_new() keeps apart, with those that `l`
// has.
static void start (terms_t *c, const list_t *l) {
  c->now++;
  for (int k = 0; k < l->n; k++) c->stamp[l->id[k]] = c->now;
}

static void push_new (terms_t *c, list_t *l, int id) {
  if (c->status || c->stamp[id] == c->now) return;
  c->stamp[id] = c->now;
  push(l, id);
  // Offsets count too, though they are dropped: the limit is on the work.
  if (c->opts->max_terms > 0 && l->n > c->opts->max_terms) {
    char text[64];
    snprintf(text, sizeof(text), "`formula` has more than %d terms.", c->opts->max_terms);
    mi_text_t t = { NULL, 0, 0 };
    mi_text_adds(&t, text);
    fail(c, MI_F_TERMS, mi_text_end(&t));
  }
}

// U(X): the union of a list's terms.
static int union_of (terms_t *c, const list_t *l) {
  char *in = (char *) mi_alloc((size_t) c->n_vars + 1, 1);
  int  *v  = (int *)  mi_alloc((size_t) c->n_vars + 1, sizeof(int)), n = 0;
  memset(in, 0, (size_t) c->n_vars + 1);
  for (int k = 0; k < l->n; k++)
    for (int j = 0; j < c->sets[l->id[k]].n; j++) in[c->sets[l->id[k]].v[j]] = 1;
  for (int k = 0; k < c->n_vars; k++) if (in[k]) v[n++] = k;
  return set_id(c, v, n);
}


//======================================================
// The variables.
//======================================================

// I(x*1L) and I(x*1), whose labels are the same, are one, as in R. A name and an expression are never
// one, whatever their text.
static int variable (terms_t *c, const mi_expr_t *e, int left) {

  mi_var_t v;
  v.expr = e;
  v.kind = MI_V_RESPONSE;
  v.code = mi_expr_text(e, 0);
  v.text = e->op == MI_E_NAME ? e->name : mi_expr_text(e, 1);
  if (e->op == MI_E_NAME) v.kind = MI_V_COLUMN;
  else if (e->op == MI_E_BAR || e->op == MI_E_BAR2) v.kind = MI_V_RANDOM;
  else if (e->op == MI_E_CALL)
    v.kind = left && strcmp(e->name, "Condition") != 0        ? MI_V_RESPONSE
           : !e->pkg && strcmp(e->name, "offset") == 0    ? MI_V_OFFSET
           : !e->pkg && strcmp(e->name, "Condition") == 0 ? MI_V_CONDITION : MI_V_FUNCTION;

  if (2 * (c->n_vars + 1) > c->var_size) {
    c->var_size  = c->var_size ? 2 * c->var_size : 32;
    c->var_table = (int *) mi_alloc((size_t) c->var_size, sizeof(int));
    for (int k = 0; k < c->var_size; k++) c->var_table[k] = -1;
    for (int k = 0; k < c->n_vars; k++) {
      uint32_t at = hash_text(c->vars[k].code) & (uint32_t) (c->var_size - 1);
      while (c->var_table[at] >= 0) at = (at + 1) & (uint32_t) (c->var_size - 1);
      c->var_table[at] = k;
    }
  }
  uint32_t at = hash_text(v.code) & (uint32_t) (c->var_size - 1);
  for (; c->var_table[at] >= 0; at = (at + 1) & (uint32_t) (c->var_size - 1))
    if (strcmp(c->vars[c->var_table[at]].code, v.code) == 0) return c->var_table[at];

  if (c->n_vars == c->cap_vars) {
    c->cap_vars = 2 * c->cap_vars + 8;
    c->vars     = (mi_var_t *) grown(c->vars, (size_t) c->n_vars, (size_t) c->cap_vars, sizeof(mi_var_t));
  }
  c->var_table[at]  = c->n_vars;
  c->vars[c->n_vars] = v;
  return c->n_vars++;
}

static void push_variable (terms_t *c, list_t *l, const mi_expr_t *e) {
  int v = variable(c, e, 0);
  push_new(c, l, set_id(c, &v, 1));
}

// Every column that the left side does not name.
static void push_dot (terms_t *c, list_t *l) {
  int n, p;
  mi_data_dim(c->data, &n, &p);
  if (n < 0) { fail(c, MI_F_TERMS, "'.' in formula and no 'data' argument"); return; }
  mi_names_t seen = { NULL, 0, 0 };
  for (int k = 0; k < p; k++) {
    const char *nm = mi_data_name(c->data, k);
    if (!nm) continue;
    if (mi_names_find(&seen, nm) >= 0) {
      mi_text_t t = { NULL, 0, 0 };
      mi_text_adds(&t, "duplicated name '");
      mi_text_adds(&t, nm);
      mi_text_adds(&t, "' in data frame using '.'");
      fail(c, MI_F_TERMS, mi_text_end(&t));
      return;
    }
    mi_names_add(&seen, nm);
  }
  for (int k = 0; k < seen.n; k++)
    if (mi_names_find(&c->left, seen.s[k]) < 0) push_variable(c, l, mi_expr_name(seen.s[k]));
}


//======================================================
// The walk of section 4.2. `minus`: under an odd number
// of minus signs (4.3).
//======================================================
static list_t walk (terms_t *c, const mi_expr_t *e, int minus);

static const char NO_TERM[]  = "invalid model formula in ExtractVars";
static const char NO_POWER[] = "invalid power in formula";

static int fail_term (terms_t *c, const mi_expr_t *e) {
  if (!c->opts->plain_errors) return fail(c, MI_F_TERMS, NO_TERM);
  mi_text_t t = { NULL, 0, 0 };
  mi_text_adds(&t, e->op == MI_E_NUMBER ? "`formula` can't hold the number " : "`formula` can't hold ");
  mi_text_adds(&t, mi_expr_text(e, 1));
  mi_text_adds(&t, ": only 0 and 1, for the intercept, are terms.");
  return fail(c, MI_F_TERMS, mi_text_end(&t));
}

static int fail_outside (terms_t *c, const mi_expr_t *e) {
  return fail(c, MI_F_OUTSIDE, mi_formula_outside_text(e));
}

static list_t leaf (terms_t *c, const mi_expr_t *e, int minus) {

  list_t l = { NULL, 0, 0 };
  switch (e->op) {
    case MI_E_NAME:
      start(c, &l);
      if (strcmp(e->name, ".") == 0 && !c->opts->no_dot) push_dot(c, &l);
      else if (mi_expr_outside(e, 0)) fail_outside(c, e);
      else push_variable(c, &l, e);
      break;
    case MI_E_NUMBER:
    case MI_E_TRUE:
    case MI_E_FALSE: {
      double x = e->op == MI_E_NUMBER ? e->num : e->op == MI_E_TRUE;
      if (x != 0 && x != 1) fail_term(c, e);
      else c->intercept = (x == 1) != minus;
      break;
    }
    case MI_E_NULL:   break;
    case MI_E_PAREN:
    case MI_E_PLUS1:  return walk(c, e->l, minus);
    case MI_E_MINUS1: (void) walk(c, e->l, !minus); break;
    case MI_E_TILDE:  return walk(c, e->r, minus);
    case MI_E_CALL:
    case MI_E_OTHER: {
      const mi_expr_t *bad = mi_expr_outside(e, 0);
      if (bad) { fail_outside(c, bad); break; }
      if (c->opts->no_offset && !e->pkg && strcmp(e->name, "offset") == 0) {
        fail(c, MI_F_TERMS, "`formula` can't hold `offset()`: this model has no offsets.");
        break;
      }
      // The arguments of its functions. (Those of Condition() and of random
      // terms are checked as the formulas that they are.)
      if (strcmp(e->name, "Condition") != 0 || e->pkg) {
        int status = mi_functions_check(e, c->err);
        if (status) { c->status = status; break; }
      }
      start(c, &l);
      push_variable(c, &l, e);
      break;
    }
    default: fail_term(c, e);
  }
  return l;
}

// l : r for each l of L, and within it each r of R, added to `out`.
static void cross (terms_t *c, list_t *out, const list_t *L, const list_t *R) {
  int *v = (int *) mi_alloc(2 * (size_t) c->n_vars + 1, sizeof(int));
  for (int i = 0; i < L->n && !c->status; i++)
    for (int j = 0; j < R->n; j++) {
      set_t a = c->sets[L->id[i]], b = c->sets[R->id[j]];
      push_new(c, out, set_id(c, v, unite(a.v, a.n, b.v, b.n, v)));
    }
}

static list_t binary (terms_t *c, const mi_expr_t *e, list_t L, int minus) {

  list_t R = { NULL, 0, 0 }, out = { NULL, 0, 0 };

  // `|`: one variable, whatever it holds.
  if (e->op == MI_E_POW) {
    // A plain number (section 4.2's notes), in whole steps.
    double x = e->r->op == MI_E_NUMBER ? floor(e->r->num) : 0;
    if (!(x >= 2)) {
      fail(c, MI_F_TERMS, c->opts->plain_errors
           ? "The power in `formula` must be a whole number of 2 or more, as in `(a + b)^2`." : NO_POWER);
      return out;
    }
    out = L;
    while (--x >= 1 && !c->status) {
      list_t S = out;
      memset(&out, 0, sizeof(out));
      start(c, &out);
      cross(c, &out, &S, &L);
      if (out.n == S.n && (!S.n || memcmp(out.id, S.id, (size_t) S.n * sizeof(int)) == 0)) break;
    }
    return out;
  }

  R = walk(c, e->r, e->op == MI_E_MINUS ? !minus : minus);
  if (c->status) return out;

  switch (e->op) {

    case MI_E_PLUS:
      start(c, &L);
      for (int k = 0; k < R.n; k++) push_new(c, &L, R.id[k]);
      return L;

    case MI_E_MINUS:
      start(c, &R);
      for (int k = 0; k < L.n; k++) if (c->stamp[L.id[k]] != c->now) push(&out, L.id[k]);
      return out;

    case MI_E_COLON:
      start(c, &out);
      cross(c, &out, &L, &R);
      return out;

    case MI_E_MUL:
      if (!R.n || !L.n) return L;
      start(c, &out);
      for (int k = 0; k < L.n; k++) push_new(c, &out, L.id[k]);
      for (int k = 0; k < R.n; k++) push_new(c, &out, R.id[k]);
      cross(c, &out, &L, &R);
      return out;

    case MI_E_DIV: {
      if (!R.n || !L.n) return L;
      int    u   = union_of(c, &L);
      list_t all = { &u, 1, 1 };
      start(c, &out);
      for (int k = 0; k < L.n; k++) push_new(c, &out, L.id[k]);
      cross(c, &out, &all, &R);
      return out;
    }

    default: {   // MI_E_IN
      if (!R.n || !L.n) return L;
      int    u   = union_of(c, &R);
      list_t all = { &u, 1, 1 };
      start(c, &out);
      cross(c, &out, &L, &all);
      return out;
    }
  }
}

static list_t walk (terms_t *c, const mi_expr_t *e, int minus) {

  const mi_expr_t **spine;
  list_t l = { NULL, 0, 0 };
  int    n, k = 0;
  const mi_expr_t *x = mi_expr_spine(e, &spine, &n);

  // The outermost | is one variable with all within it: `a + 1 | g`.
  for (int j = n - 1; j >= 0; j--) if (spine[j]->op == MI_E_BAR || spine[j]->op == MI_E_BAR2) {
    const mi_expr_t *bad = mi_expr_outside(spine[j], 0);
    if (bad) { fail_outside(c, bad); return l; }
    start(c, &l);
    push_variable(c, &l, spine[j]);
    k = j + 1;
    break;
  }
  if (!k) l = leaf(c, x, minus);

  for (; k < n && !c->status; k++) {
    int op = spine[k]->op;
    // (Of two operands: 4.2 has `~ e` only.)
    if (op == MI_E_TILDE)                          fail_term(c, spine[k]);
    else if (op == MI_E_MOD || op == MI_E_IDIV)    fail_outside(c, spine[k]);
    else l = binary(c, spine[k], l, minus);
  }
  return l;
}


//======================================================
// Labels and codes, of terms in their final order.
//======================================================

static int is_subset (const int *a, int na, const int *b, int nb, int but) {
  int j = 0;
  for (int i = 0; i < na; i++) {
    if (a[i] == but) continue;
    while (j < nb && b[j] < a[i]) j++;
    if (j == nb || b[j] != a[i]) return 0;
  }
  return 1;
}

// The terms that hold each variable, in order: of[start[v] .. start[v + 1]).
static void holders (const mi_terms_t *t, int **first, int **of) {
  int *at = (int *) mi_alloc((size_t) t->n_vars + 2, sizeof(int)), total = 0;
  memset(at, 0, ((size_t) t->n_vars + 2) * sizeof(int));
  for (int k = 0; k < t->n_terms; k++) for (int j = 0; j < t->terms[k].order; j++) at[t->terms[k].var[j] + 2]++;
  for (int v = 2; v < t->n_vars + 2; v++) at[v] += at[v - 1];
  total = at[t->n_vars + 1];
  *of   = (int *) mi_alloc((size_t) total + 1, sizeof(int));
  for (int k = 0; k < t->n_terms; k++) for (int j = 0; j < t->terms[k].order; j++) (*of)[at[t->terms[k].var[j] + 1]++] = k;
  *first = at;
}

// 1 if one of the terms from `from` to `to` - 1, other than `self`, holds
// all variables of `term` but `but`, of which there is at least one.
static int is_within (const mi_terms_t *t, const mi_term_t *term, int but, int from, int to, int self,
                      const int *first, const int *of) {
  int rare = -1, m = INT_MAX;
  for (int j = 0; j < term->order; j++) {
    int v = term->var[j];
    if (v != but && first[v + 1] - first[v] < m) { rare = v; m = first[v + 1] - first[v]; }
  }
  for (int k = first[rare]; k < first[rare + 1] && of[k] < to; k++)
    if (of[k] >= from && of[k] != self &&
        is_subset(term->var, term->order, t->terms[of[k]].var, t->terms[of[k]].order, but)) return 1;
  return 0;
}

static void finish (mi_terms_t *t) {

  int *first, *of;
  holders(t, &first, &of);

  for (int k = 0; k < t->n_terms; k++) {
    mi_term_t *m = &t->terms[k];
    mi_text_t  s = { NULL, 0, 0 };
    m->code = (int *) mi_alloc((size_t) m->order, sizeof(int));
    for (int j = 0; j < m->order; j++) {
      if (j) mi_text_adds(&s, ":");
      mi_text_adds(&s, t->vars[m->var[j]].code);
      m->code[j] = m->order == 1 || is_within(t, m, m->var[j], 0, k, k, first, of) ? 1 : 2;
    }
    m->label = mi_text_end(&s);
  }
}


int mi_formula_terms (const mi_formula_t *f, const mi_node *data, const mi_formula_opts_t *opts,
                      mi_terms_t *t, mi_formula_err_t *err) {

  static const mi_formula_opts_t DEFAULTS;
  terms_t c;
  memset(&c, 0, sizeof(c));
  memset(t,  0, sizeof(*t));
  c.data      = data;
  c.opts      = opts ? opts : &DEFAULTS;
  c.err       = err;
  c.intercept = 1;

  if (f->lhs) {
    if (f->lhs->op == MI_E_STRING) return mi_formula_fail(err, MI_F_TERMS, "formula", "invalid term in model formula");
    mi_expr_names(f->lhs, &c.left);
    (void) variable(&c, f->lhs, 1);
  }

  list_t l = walk(&c, f->rhs, 0);
  if (c.status) return c.status;

  t->n_vars    = c.n_vars;
  t->vars      = c.vars;
  t->intercept = c.intercept;
  t->response  = f->lhs != NULL;
  t->terms     = (mi_term_t *) mi_alloc((size_t) l.n + 1, sizeof(mi_term_t));

  // Without the offsets' terms (4.6), by their order (4.4).
  int most = 0;
  for (int k = 0; k < l.n; k++) if (c.sets[l.id[k]].n > most) most = c.sets[l.id[k]].n;
  for (int m = c.opts->keep_order ? most : 1; m <= most; m++)
    for (int k = 0; k < l.n; k++) {
      const set_t *s = &c.sets[l.id[k]];
      int keep = c.opts->keep_order || s->n == m;
      for (int j = 0; j < s->n && keep; j++) keep = c.vars[s->v[j]].kind != MI_V_OFFSET;
      if (!keep) continue;
      memset(&t->terms[t->n_terms], 0, sizeof(mi_term_t));
      t->terms[t->n_terms].order = s->n;
      t->terms[t->n_terms].var   = s->v;
      t->n_terms++;
    }
  finish(t);
  return MI_F_OK;
}


//======================================================
// Changing a model (section 4.7).
//======================================================
static int cmp_int (const void *a, const void *b) {
  int x = *(const int *) a, y = *(const int *) b;
  return (x > y) - (x < y);
}

// The variables are numbered as the labels show them, then the offsets. The
// same model as from the labels' text, but that a number in an I() keeps
// the digits that its text leaves out.
void mi_terms_drop (const mi_terms_t *t, const char *drop, mi_terms_t *out) {

  memset(out, 0, sizeof(*out));
  int *to = (int *) mi_alloc((size_t) t->n_vars + 1, sizeof(int));
  for (int v = 0; v < t->n_vars; v++) to[v] = -1;
  out->vars      = (mi_var_t *)  mi_alloc((size_t) t->n_vars  + 1, sizeof(mi_var_t));
  out->terms     = (mi_term_t *) mi_alloc((size_t) t->n_terms + 1, sizeof(mi_term_t));
  out->intercept = t->intercept;
  out->response  = t->response;
  if (t->response) { to[0] = 0; out->vars[out->n_vars++] = t->vars[0]; }

  for (int k = 0; k < t->n_terms; k++) {
    if (drop && drop[k]) continue;
    const mi_term_t *m   = &t->terms[k];
    mi_term_t       *now = &out->terms[out->n_terms++];
    memset(now, 0, sizeof(*now));
    now->order = m->order;
    now->var   = (int *) mi_alloc((size_t) m->order, sizeof(int));
    for (int j = 0; j < m->order; j++) {
      int v = m->var[j];
      if (to[v] < 0) { to[v] = out->n_vars; out->vars[out->n_vars++] = t->vars[v]; }
      now->var[j] = to[v];
    }
    qsort(now->var, (size_t) m->order, sizeof(int), cmp_int);
  }
  for (int v = 0; v < t->n_vars; v++)
    if (to[v] < 0 && t->vars[v].kind == MI_V_OFFSET) out->vars[out->n_vars++] = t->vars[v];
  finish(out);
}

int mi_terms_droppable (const mi_terms_t *t, char *can) {
  int *first, *of, n = 0;
  holders(t, &first, &of);
  for (int k = 0; k < t->n_terms; k++) {
    can[k] = !is_within(t, &t->terms[k], -1, 0, t->n_terms, k, first, of);
    n += can[k];
  }
  return n;
}

// a is a proper subset of b.
static int is_part (const mi_term_t *a, const mi_term_t *b) {
  return a->order < b->order && is_subset(a->var, a->order, b->var, b->order, -1);
}

int mi_terms_addable (const mi_terms_t *t, const char *in, char *can) {
  int n = 0;
  for (int k = 0; k < t->n_terms; k++) {
    can[k] = !in[k];
    for (int j = 0; j < t->n_terms && can[k]; j++) if (!in[j] && is_part(&t->terms[j], &t->terms[k])) can[k] = 0;
    n += can[k];
  }
  return n;
}

// Text without spaces and backticks.
static const char *loose (const char *s) {
  mi_text_t t = { NULL, 0, 0 };
  for (; *s; s++) if (*s != '`' && *s != ' ') mi_text_add(&t, s, 1);
  return mi_text_end(&t);
}

// Whether `text`, loose(), is the term's variables that aren't `used`,
// joined by `:` in some order.
static int is_written (const mi_terms_t *t, const mi_term_t *term, char *used, const char *text) {
  int left = 0;
  for (int j = 0; j < term->order; j++) left += !used[j];
  for (int j = 0; j < term->order; j++) {
    const char *name = loose(t->vars[term->var[j]].code);
    size_t      n    = strlen(name);
    if (used[j] || strncmp(text, name, n) != 0 || text[n] != (left > 1 ? ':' : 0)) continue;
    if (left == 1) return 1;
    used[j] = 1;
    if (is_written(t, term, used, text + n + 1)) return 1;
    used[j] = 0;
  }
  return 0;
}

int mi_terms_find (const mi_terms_t *t, const char *label) {

  // A label as it is; the name of a column, as it is.
  for (int k = 0; k < t->n_terms; k++) if (strcmp(t->terms[k].label, label) == 0) return k;
  for (int k = 0; k < t->n_terms; k++)
    if (t->terms[k].order == 1 && strcmp(t->vars[t->terms[k].var[0]].text, label) == 0) return k;

  // Its variables in another order, or without their backticks: "b:a",
  // "Body Site:a", "I( x^2 )".
  const char *text = loose(label);
  for (int k = 0; k < t->n_terms; k++) {
    char *used = (char *) mi_alloc((size_t) t->terms[k].order, 1);
    memset(used, 0, (size_t) t->terms[k].order);
    if (is_written(t, &t->terms[k], used, text)) return k;
  }
  return -1;
}

const char *mi_terms_text (const mi_terms_t *t, const char *drop) {
  mi_text_t s = { NULL, 0, 0 };
  int       n = 0;
  if (t->response) { mi_text_adds(&s, t->vars[0].code); mi_text_adds(&s, " "); }
  mi_text_adds(&s, t->response ? "~ " : "~");
  for (int k = 0; k < t->n_terms; k++) {
    if (drop && drop[k]) continue;
    if (n++) mi_text_adds(&s, " + ");
    mi_text_adds(&s, t->terms[k].label);
  }
  for (int v = t->response; v < t->n_vars; v++) if (t->vars[v].kind == MI_V_OFFSET) {
    if (n++) mi_text_adds(&s, " + ");
    mi_text_adds(&s, t->vars[v].code);
  }
  if (!t->intercept) mi_text_adds(&s, n ? " - 1" : "0");
  else if (!n)       mi_text_adds(&s, "1");
  return mi_text_end(&s);
}

void mi_terms_names (const mi_terms_t *t, mi_names_t *names) {
  for (int v = t->response; v < t->n_vars; v++) mi_expr_names(t->vars[v].expr, names);
}


//======================================================
// As a node.
//======================================================
static mi_node *strings (mi_pool *pool, int n) { return mi_node_new(pool, MI_T_STRING, (size_t) n); }

static void add (mi_pool *pool, mi_node *list, int *at, const char *name, mi_node *value) {
  mi_node_set(pool, list, (size_t) (*at)++, name, value);
}

static mi_node *vars_of_kind (mi_pool *pool, const mi_terms_t *t, int kind) {
  int n = 0;
  for (int pass = 0; ; pass++) {
    mi_node *x = pass ? mi_node_new(pool, MI_T_INTEGER, (size_t) n) : NULL;
    n = 0;
    for (int v = 0; v < t->n_vars; v++) if (t->vars[v].kind == kind) { if (x) x->v.i[n] = v + 1; n++; }
    if (x) return x;
    if (!n) return mi_node_null(pool);
  }
}

mi_node *mi_terms_node (mi_pool *pool, const mi_terms_t *t) {

  int      nr   = t->n_terms ? t->n_vars : 0, at = 0;   // (Without terms, factors is empty.)
  mi_node *vars = strings(pool, t->n_vars), *rows = strings(pool, nr), *labels = strings(pool, t->n_terms);
  mi_node *ord  = mi_node_new(pool, MI_T_INTEGER, (size_t) t->n_terms);
  mi_node *fac  = mi_node_new(pool, MI_T_INTEGER, (size_t) nr * (size_t) t->n_terms);

  for (int v = 0; v < t->n_vars; v++) vars->v.s[v] = mi_pool_string(pool, t->vars[v].text);
  for (int v = 0; v < nr; v++)        rows->v.s[v] = mi_pool_string(pool, t->vars[v].code);
  for (int k = 0; k < t->n_terms; k++) {
    const mi_term_t *m = &t->terms[k];
    labels->v.s[k] = mi_pool_string(pool, m->label);
    ord->v.i[k]    = m->order;
    for (int j = 0; j < m->order; j++) fac->v.i[(size_t) k * (size_t) nr + (size_t) m->var[j]] = m->code[j];
  }
  mi_node *dim = mi_node_new(pool, MI_T_INTEGER, 2);
  dim->v.i[0] = nr;
  dim->v.i[1] = t->n_terms;
  mi_node_set_attr(pool, fac, "dim", dim);

  mi_node *out = mi_node_new(pool, MI_T_LIST, 9);
  add(pool, out, &at, "variables", vars);
  add(pool, out, &at, "labels",    labels);
  add(pool, out, &at, "order",     ord);
  add(pool, out, &at, "intercept", mi_node_integer(pool, t->intercept));
  add(pool, out, &at, "response",  mi_node_integer(pool, t->response));
  add(pool, out, &at, "offset",    vars_of_kind(pool, t, MI_V_OFFSET));
  add(pool, out, &at, "condition", vars_of_kind(pool, t, MI_V_CONDITION));
  add(pool, out, &at, "rows",      rows);
  add(pool, out, &at, "factors",   fac);
  return out;
}
