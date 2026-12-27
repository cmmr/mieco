// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What the arguments of a request must be to one another and to the data. Ported
// from mieco's own R code (R/mieco_resolve.r): schema_state(), resolve_state(),
// samples_facts(), rule_holds(), levels_room(), changing_columns(), cond_pred(),
// rule_text(), rule_when(), rule_must(), cond_fact(), rule_problems(),
// needs_unmet(), wrapper_own(), method_rules() and design_problems(); and
// changing_terms() (R/design.r).

#include "schema_ask.h"

const mi_node ASK_SUPPLIED = { MI_T_LIST, 0, { NULL }, 0, NULL, NULL };


//======================================================
// The arguments' values: those given (as checked), else
// their defaults. "auto", which the function resolves
// itself, is not a value given.
//======================================================
const char *ask_wrapper_name (const char *wrapper, const mi_node *row, const char *arg) {   // WRAPPER_ARG_NAMES
  if (!same(wrapper, "dist_test") || !row || !same(arg, "y")) return arg;
  const char *id = ask_text(row, "id");
  return same(id, "mantel") || same(id, "mantel_partial") ? "groups" : arg;
}

static int is_auto (const mi_node *x) { return same(ask_one(x), "auto"); }

typedef struct { const mi_node *spec, *x; int r_only, known, supplied, extra, is_auto; } one_t;

static one_t look (const state_t *s, const char *arg) {
  one_t o;
  o.spec     = ask_spec(s->specs, arg);
  o.x        = ask_get(s->args, arg);
  o.r_only   = ask_true(o.spec, "r_only");
  o.known    = s->a->supplies || same(arg, "...");
  o.supplied = ask_has(s->a->supplies, arg);
  o.extra    = !o.r_only && o.supplied && !o.x;
  o.is_auto  = !is_null(ask_get(o.spec, "auto")) && (!o.x || is_auto(o.x));
  return o;
}

static const mi_node *base_value (const state_t *s, const char *arg) {
  one_t o = look(s, arg);
  if (o.r_only && o.known) return o.supplied ? &ASK_SUPPLIED : NULL;
  if (o.extra) return &ASK_SUPPLIED;
  const mi_node *x = o.x ? o.x : ask_get(o.spec, "default");
  return is_null(x) ? NULL : x;
}

const mi_node *state_value (const state_t *s, const char *arg) {
  arg = ask_wrapper_name(s->wrapper, s->row, arg);
  const mi_node *x = base_value(s, arg);
  // For a method of one variable given a formula of one, that variable.
  if (!x && same(arg, "groups") && same(ask_text(s->row, "design"), "groups")) {
    const char *term = ask_one_term(base_value(s, "formula"));
    if (term) return ask_word(term);
  }
  return x;
}

int state_given (const state_t *s, const char *arg) {
  one_t o = look(s, ask_wrapper_name(s->wrapper, s->row, arg));
  if (o.r_only && o.known) return o.supplied;
  return o.extra || (!is_null(o.x) && !o.is_auto);
}

int state_set (const state_t *s, const char *arg) {
  one_t o = look(s, ask_wrapper_name(s->wrapper, s->row, arg));
  if (o.r_only && o.known) return o.supplied;
  if (o.extra) return 1;
  if (o.is_auto) return 0;
  if (o.x) return !is_null(o.x);
  return !is_null(ask_get(o.spec, "default")) || !is_null(ask_get(o.spec, "default_expr"));
}

int state_r_only (const state_t *s, const char *arg) {
  one_t o = look(s, ask_wrapper_name(s->wrapper, s->row, arg));
  return o.r_only && !o.known;
}

int state_offer (const state_t *s, const char *arg) {
  one_t o = look(s, ask_wrapper_name(s->wrapper, s->row, arg));
  return !o.r_only || o.supplied;
}


//======================================================
// What is known of a variable, a column or its values:
// samples_facts(). 0 for no value.
//======================================================
static int facts_of (const state_t *s, const mi_node *v, facts_t *f) {
  static const facts_t NOTHING = { NULL, OF_UNKNOWN, NULL, NONE, NULL, NONE, NONE, NONE, NULL, NONE, NONE, NULL };
  *f = NOTHING;
  if (is_null(v)) return 0;
  if (ask_flat(v)) v = ask_unlist(v);
  const char *name = ask_one(v);
  if (name) {
    const facts_t *col = ask_column(&s->a->info, name);
    if (col) *f = *col;
    if (f->cls != OF_CATEGORIES) f->n_levels = NONE;
    f->name = name;
    return 1;
  }
  if (!ask_is_vector(v)) return 1;
  ask_describe(v, f);
  f->n_samples = (double) v->n;
  return 1;
}

static double counted (const facts_t *f) {   // The samples of the levels.
  double all = 0;
  for (int l = 0; f->size && l < f->n_levels; l++) all += f->size[l];
  return all;
}


//======================================================
// Conditions. One about the data that the summary can't
// settle is taken to hold.
//======================================================
static const char *const DATA_CONDITIONS[] = {
  "class", "n_levels", "max_levels", "min_levels", "min_per_level", "complete", "levels_below_samples", "ordered", "constant_within", NULL };

static int is_data_cond (const mi_node *c) {
  for (int k = 0; DATA_CONDITIONS[k]; k++) if (ask_get(c, DATA_CONDITIONS[k])) return 1;
  return 0;
}

// Whether value k of x is one of `set`, as match() compares: as text when either is.
static int value_in (const mi_node *x, size_t k, const mi_node *set) {
  if (!mi_is_atomic(x)) return 0;
  int text = x->type == MI_T_STRING || set->type == MI_T_STRING || mi_node_inherits(x, "factor");
  if (text) {
    const char *own = mi_labels(x)[k];
    const char *const *s = mi_labels(set);
    for (size_t j = 0; j < set->n; j++) if (own ? same(s[j], own) : !s[j]) return 1;
    return 0;
  }
  for (size_t j = 0; j < set->n; j++) {
    if (mi_is_missing(x, k) || mi_is_missing(set, j)) { if (mi_is_missing(x, k) && mi_is_missing(set, j)) return 1; continue; }
    if ((x->type == MI_T_DOUBLE ? x->v.d[k] : x->v.i[k]) == (set->type == MI_T_DOUBLE ? set->v.d[j] : set->v.i[j])) return 1;
  }
  return 0;
}

// Whether one of the texts in `x` (from R also a list, or constraint matrices, which are
// none of the choices) is one of `set`.
static int any_text_in (const mi_node *x, const mi_node *set) {
  if (is_null(x)) return 0;
  if (x->type == MI_T_LIST) { for (size_t k = 0; k < x->n; k++) if (any_text_in(x->v.list[k], set)) return 1; return 0; }
  for (size_t k = 0; x->type == MI_T_STRING && k < x->n; k++) if (value_in(x, k, set)) return 1;
  return 0;
}

// The number of distinct values, or NONE when it isn't known: the levels of a categorical
// column, and with `numbers` a numeric column's distinct values (where the function
// reads its numbers as groups); not of one number as a sample's value.
static double n_values (const state_t *s, const mi_node *v, int numbers) {
  if (IS_SUPPLIED(v)) return NONE;
  if (v->type == MI_T_STRING && v->n == 1) {
    const facts_t *col = v->v.s[0] ? ask_column(&s->a->info, v->v.s[0]) : NULL;
    if (!col) return NONE;
    if (numbers && col->cls == OF_NUMBERS && col->n_distinct >= 0) return col->n_distinct;
    return col->cls == OF_CATEGORIES ? col->n_levels : NONE;
  }
  if (mi_is_numeric(v) && v->n == 1) return NONE;
  const mi_node *x = ask_unlist(v);
  facts_t        f;
  if (!x || !mi_is_atomic(x)) return 0;
  ask_describe(x, &f);
  if (f.cls == OF_NUMBERS) return f.n_distinct;
  double n = 0;   // (A factor's levels that occur.)
  for (int l = 0; l < f.n_levels; l++) n += f.size[l] > 0;
  return n;
}

// For `levels_below_samples`: the number of levels, and the room for them, the share of the
// samples rounded down. 0 when either isn't known.
typedef struct { double levels, room, n, share; const char *arg; } room_t;
static int levels_room (const state_t *s, const mi_node *c, const mi_node *v, room_t *r) {
  const mi_node *share = ask_get(c, "levels_below_samples");
  facts_t        f;
  r->arg = ask_one(share);
  if (r->arg) share = state_value(s, r->arg);
  if (!mi_one_number(share, &r->share)) return 0;
  facts_of(s, v, &f);
  // A numeric column's distinct values are read as its levels.
  if (f.cls == OF_NUMBERS && f.n_distinct >= 0) r->levels = f.n_distinct;
  else if (f.cls == OF_CATEGORIES && f.n_levels >= 0) {
    r->levels = f.size ? 0 : f.n_levels;
    for (int l = 0; f.size && l < f.n_levels; l++) r->levels += f.size[l] > 0;
  }
  else return 0;
  if (s->a->info.n_samples >= 0) r->n = s->a->info.n_samples;
  else if (f.n_samples >= 0)     r->n = f.n_samples;
  else if (f.size)               r->n = counted(&f) + (f.n_missing > 0 ? f.n_missing : 0);
  else return 0;
  r->room = floor(r->n * r->share);
  return 1;
}

// changed_within(): whether the values `x` change among the samples of one of `by`.
static int changes_in (const mi_node *x, const mi_node *by) {
  mi_factor_t v, g;
  if (!mi_is_atomic(x) || !mi_is_atomic(by) || x->n != by->n) return 0;
  mi_groups_read(x,  "data", &v);
  mi_groups_read(by, "data", &g);
  int *first = (int *) mi_alloc((size_t) g.n_levels + 1, sizeof(int));
  for (int l = 0; l < g.n_levels; l++) first[l] = -1;
  for (int i = 0; i < g.n; i++) {
    if (v.code[i] < 0 || g.code[i] < 0) continue;
    if (first[g.code[i]] < 0) first[g.code[i]] = v.code[i]; else if (first[g.code[i]] != v.code[i]) return 1;
  }
  return 0;
}

// Whether column `name` is known to change within the levels of column `by`. Without the
// data frame, from the summary's `constant`.
static int changes (const state_t *s, const char *name, const char *by) {
  const info_t *info = &s->a->info;
  int           at = ask_column_at(info, name), b = ask_column_at(info, by);
  if (same(name, by) || at < 0) return 0;
  if (info->frame) return changes_in(info->column[at].x, info->column[b].x);
  const facts_t *f = &info->column[b];
  for (int k = 0; k < f->n_constant; k++) if (same(f->constant[k], name)) return 0;
  return f->n_constant >= 0;
}

// For `constant_within`: the first of the columns that `v` names (of a formula, of its
// tested terms that have only variables that change) which changes within the levels of
// the other argument's column; or NULL.
static const char *changing_column (const state_t *s, const mi_node *c, const mi_node *v, const char **within) {
  const char *by = ask_one(state_value(s, ask_text(c, "constant_within")));
  if (!by || ask_column_at(&s->a->info, by) < 0) return NULL;
  *within = by;
  if (is_null(v)) return NULL;
  v = ask_unlist(v);
  if (!v || v->type != MI_T_STRING) return NULL;
  if (!same(ask_text(c, "param"), "formula")) {
    for (size_t k = 0; k < v->n; k++) if (v->v.s[k] && changes(s, v->v.s[k], by)) return v->v.s[k];
    return NULL;
  }
  mi_terms_t t;
  if (!ask_terms(v, &t)) return NULL;
  for (int k = 0; k < t.n_terms; k++) {
    mi_names_t names = { NULL, 0, 0 };
    if (strncmp(t.terms[k].label, "Condition(", 10) == 0) continue;
    for (int j = 0; j < t.terms[k].order; j++) mi_expr_names(t.vars[t.terms[k].var[j]].expr, &names);
    int all = names.n > 0;
    for (int j = 0; j < names.n && all; j++) all = changes(s, names.s[j], by);
    if (all) return names.s[0];
  }
  return NULL;
}

int rule_holds (const state_t *s, const mi_node *c, const mi_node *v) {

  const mi_node *x;
  facts_t        f;
  room_t         r;
  double         d, lim;
  if (is_null(v)) v = NULL;
  if ((x = ask_get(c, "any")) != NULL) {
    for (size_t k = 0; k < x->n; k++) if (rule_holds(s, x->v.list[k], state_value(s, ask_text(x->v.list[k], "param")))) return 1;
    return 0;
  }

  // `complete` of the metadata: no column of it has missing values.
  if (same(ask_text(c, "param"), "data") && ask_true(c, "complete")) {
    for (int k = 0; k < s->a->info.n_columns; k++) if (ask_column(&s->a->info, s->a->info.names[k])->n_missing > 0) return 0;
    return 1;
  }
  int one = v && ask_length(v) == 1 && v->type != MI_T_LIST;
  if (ask_true(c, "is_null")) return !v;

  if (ask_number(c, "n_levels", &lim)) {
    if (!v) return 0;
    d = n_values(s, v, 1);
    return d < 0 || d == lim;
  }
  if (ask_number(c, "max_levels", &lim)) {
    if (!v || mi_is_numeric(v)) return 1;
    d = n_values(s, v, 0);
    return d < 0 || d <= lim;
  }
  if (ask_number(c, "min_levels", &lim)) {
    if (!v) return 1;
    facts_of(s, v, &f);
    if (f.cls == OF_NUMBERS && f.name) return 1;
    d = n_values(s, v, 0);
    return d < 0 || d >= lim;
  }
  if ((x = ask_get(c, "class")) != NULL) {
    facts_of(s, v, &f);
    return f.cls == OF_UNKNOWN || f.cls == (same(ask_one(x), "numeric") ? OF_NUMBERS : OF_CATEGORIES);
  }
  if (ask_number(c, "min_per_level", &lim)) {
    facts_of(s, v, &f);
    for (int l = 0; f.cls == OF_CATEGORIES && f.size && l < f.n_levels; l++) if (f.size[l] > 0 && f.size[l] < lim) return 0;
    return 1;
  }
  if (ask_true(c, "complete")) { facts_of(s, v, &f); return !(f.n_missing > 0); }
  if (ask_true(c, "ordered"))  { facts_of(s, v, &f); return f.cls != OF_CATEGORIES || f.factor != 0; }
  if (ask_get(c, "levels_below_samples")) return !levels_room(s, c, v, &r) || r.levels < r.room;
  if (ask_get(c, "constant_within")) { const char *by; return !changing_column(s, c, v, &by); }

  if ((x = ask_get(c, "is"))  != NULL) return one && value_in(v, 0, x);
  if ((x = ask_get(c, "not")) != NULL) return !(one && value_in(v, 0, x));
  if (ask_true(c, "not_null")) return v != NULL;
  if ((x = ask_get(c, "some")) != NULL) return any_text_in(v, x);
  if ((x = ask_get(c, "none")) != NULL) return !any_text_in(v, x);
  if ((x = ask_get(c, "above")) != NULL) return !mi_one_number(v, &d) || !mi_one_number(state_value(s, ask_one(x)), &lim) || d > lim;

  int lo = ask_number(c, "min", &lim), hi = ask_number(c, "max", &lim);
  if (lo || hi) {
    if (!one || !mi_one_number(v, &d)) return 0;
    if (ask_number(c, "min", &lim) && (ask_true(c, "exclusive_min") ? d <= lim : d < lim)) return 0;
    if (ask_number(c, "max", &lim) && (ask_true(c, "exclusive_max") ? d >= lim : d > lim)) return 0;
  }
  return 1;
}


//======================================================
// Conditions in words.
//======================================================
#define ARG(name) ask_arg(&s->a->words, name)

// A share of the samples: "`boot_fraction` of the samples".
static const char *share_text (const state_t *s, const mi_node *c) {
  double      x   = 1;
  const char *arg = ask_text(c, "levels_below_samples");
  if (arg) return mi_text("%s of the samples", ARG(arg));
  ask_number(c, "levels_below_samples", &x);
  return x == 1 ? "the samples" : mi_text("%s of the samples", ask_num(x));
}

// What a condition on a value says of it, after "is"; NULL for one about the data.
static const char *cond_pred (const state_t *s, const mi_node *c) {
  const char    *arg = ask_text(c, "param");
  const mi_node *x;
  double         d;
  if ((x = ask_get(c, "is"))  != NULL) return ask_choices(&s->a->words, arg, x);
  if ((x = ask_get(c, "not")) != NULL) return mi_text("not %s", ask_choices(&s->a->words, arg, x));
  if (ask_true(c, "not_null")) return "given";
  if (ask_true(c, "is_null"))  return "not given";
  if ((x = ask_get(c, "above")) != NULL) return mi_text("more than %s", ARG(ask_one(x)));
  if (is_data_cond(c)) return NULL;
  const char *lo = ask_number(c, "min", &d) ? mi_text("%s %s", ask_true(c, "exclusive_min") ? "greater than" : "at least", ask_num(d)) : "";
  const char *hi = ask_number(c, "max", &d) ? mi_text("%s %s", ask_true(c, "exclusive_max") ? "less than" : "at most", ask_num(d)) : "";
  return mi_text("%s%s%s", lo, *lo && *hi ? " and " : "", hi);
}

const char *rule_text (const state_t *s, const mi_node *c) {
  const mi_node *x = ask_get(c, "any");
  double         d;
  if (x) {
    const char *all = "";
    for (size_t k = 0; k < x->n; k++) all = mi_text("%s%s%s", all, k ? " or " : "", rule_text(s, x->v.list[k]));
    return all;
  }
  const char *arg = ask_text(c, "param"), *p = ARG(arg), *pred;
  if ((x = ask_get(c, "some")) != NULL) return mi_text("%s has %s", p, ask_choices(&s->a->words, arg, x));
  if ((x = ask_get(c, "none")) != NULL) return mi_text("%s has none of %s", p, ask_choices(&s->a->words, arg, x));
  if ((pred = cond_pred(s, c)) != NULL) return mi_text("%s is %s", p, pred);
  if (ask_number(c, "n_levels",   &d)) return mi_text("%s has exactly %s levels", p, ask_num(d));
  if (ask_number(c, "max_levels", &d)) return mi_text("%s is numeric or has at most %s levels", p, ask_num(d));
  if (ask_number(c, "min_levels", &d)) return mi_text("%s has at least %s levels", p, ask_num(d));
  if ((x = ask_get(c, "class")) != NULL)  return mi_text("%s is %s", p, ask_one(x));
  if (ask_number(c, "min_per_level", &d)) return mi_text("%s has at least %s samples in every level", p, ask_num(d));
  if (ask_true(c, "complete")) return mi_text("%s has no missing values", p);
  if (ask_true(c, "ordered"))  return mi_text("%s is a factor (its levels in order) or numeric", p);
  if (ask_get(c, "levels_below_samples")) return mi_text("%s has fewer levels than %s", p, share_text(s, c));
  return mi_text("%s is the same in all the samples of each of %s", p, ARG(ask_text(c, "constant_within")));
}

// Whether the sentence that `of`, a condition, makes names `arg`.
static int says_name (const mi_node *of, const char *arg) {
  if (!of || of->type != MI_T_LIST) return 0;
  const mi_node *any = ask_get(of, "any");
  for (size_t k = 0; any && k < any->n; k++) if (same(ask_text(any->v.list[k], "param"), arg)) return 1;
  return !any && (same(ask_text(of, "param"), arg) || same(ask_text(of, "above"), arg) || same(ask_text(of, "constant_within"), arg));
}

// The conditions of a rule that applies: "`test` is "mirkat" and `pairwise` is FALSE". Those
// that tell the reader nothing are left out: that `split` is not given (it holds for
// everyone who doesn't split, and splitting is no way round a rule), and that an argument
// is given which the sentence itself names. "" when none is left.
const char *rule_when (const state_t *s, const mi_node *when, const mi_node *of) {
  const char *all = "";
  for (size_t k = 0; when && k < when->n; k++) {
    const mi_node *c   = when->v.list[k];
    const char    *arg = ask_text(c, "param");
    if ((ask_true(c, "is_null") && same(arg, "split")) || (ask_true(c, "not_null") && says_name(of, arg))) continue;
    all = mi_text("%s%s%s", all, *all ? " and " : "", rule_text(s, c));
  }
  return all;
}

// What a condition asks of its argument; negated, what it can't be.
const char *rule_must (const state_t *s, const mi_node *c, int negate) {
  const char    *arg = ask_text(c, "param"), *p = arg ? ARG(arg) : "";
  const mi_node *x;
  double         d;
  if (ask_number(c, "n_levels",   &d)) return mi_text("%s %s exactly %s levels", p, negate ? "can't have" : "must have", ask_num(d));
  if (ask_number(c, "max_levels", &d)) return mi_text("%s must be numeric or have at most %s levels", p, ask_num(d));
  if (ask_number(c, "min_levels", &d)) return mi_text("%s must have at least %s levels", p, ask_num(d));
  if ((x = ask_get(c, "class")) != NULL)  return mi_text("%s must be %s", p, ask_one(x));
  if (ask_number(c, "min_per_level", &d)) return mi_text("%s must have at least %s samples in every level", p, ask_num(d));
  if (ask_true(c, "complete")) return mi_text("%s must have no missing values", p);
  if (ask_true(c, "ordered"))  return mi_text("%s must be a factor, its levels in order, or numeric", p);
  if (ask_get(c, "levels_below_samples")) return mi_text("%s must have fewer levels than %s", p, share_text(s, c));
  if (ask_get(c, "constant_within"))
    return mi_text("%s %s in all the samples of each of %s", p, same(arg, "formula") ? "must test what is the same" : "must be the same", ARG(ask_text(c, "constant_within")));
  if (ask_get(c, "any") || ask_get(c, "some") || ask_get(c, "none")) return mi_text("%s%s", negate ? "Not " : "", rule_text(s, c));
  return mi_text("%s %s %s", p, negate ? "can't be" : "must be", cond_pred(s, c));
}

static const char *plural (double n, const char *one, const char *more) { return n == 1 ? one : more; }

// What the data hold where a condition about them fails: ""Treatment" has 6 levels". NULL when
// there is nothing to say. `f`, or NULL: gets the columns and levels.
const char *rule_fact (const state_t *s, const mi_node *c, const mi_node *v, mi_finding_t *found) {
  facts_t f;
  room_t  r;
  double  d;
  if (!facts_of(s, v, &f)) return NULL;
  if (found && f.name) found->columns = ask_word(f.name);
  const char *who = f.name ? mi_text("\"%s\"", f.name) : "it";
  int exact = ask_get(c, "n_levels") != NULL;
  if (exact && f.n_levels < 0 && f.n_distinct >= 0)
    return mi_text("%s has %s %s", who, ask_num(f.n_distinct), plural(f.n_distinct, "distinct value", "distinct values"));
  if (exact || ask_get(c, "max_levels") || ask_get(c, "min_levels"))
    return f.n_levels < 0 ? NULL : mi_text("%s has %d %s", who, f.n_levels, plural(f.n_levels, "level", "levels"));
  if (ask_get(c, "class")) return f.cls == OF_UNKNOWN ? NULL : mi_text("%s is %s", who, f.cls == OF_NUMBERS ? "numeric" : "categorical");
  if (ask_number(c, "min_per_level", &d) && f.size) {
    for (int l = 0; l < f.n_levels; l++) {
      if (!(f.size[l] > 0 && f.size[l] < d)) continue;
      if (found) found->levels = ask_word(f.levels[l]);
      return mi_text("level \"%s\"%s has %s %s", f.levels[l], f.name ? mi_text(" of %s", who) : "", ask_num(f.size[l]), plural(f.size[l], "sample", "samples"));
    }
    return NULL;
  }
  if (ask_true(c, "complete") && f.n_missing >= 0)
    return mi_text("%s has %s %s", who, ask_num(f.n_missing), plural(f.n_missing, "missing value", "missing values"));
  if (ask_true(c, "ordered")) return mi_text("%s has categories without an order", who);
  if (ask_get(c, "levels_below_samples")) {
    if (!levels_room(s, c, v, &r)) return NULL;
    return mi_text("%s has %s levels, and %s%s samples is %s", who, ask_num(r.levels),
                   r.arg ? mi_text("%s (%s) of ", ARG(r.arg), ask_num(r.share)) : "", ask_num(r.n), ask_num(r.room));
  }
  if (ask_get(c, "constant_within")) {
    const char *by = NULL, *name = changing_column(s, c, v, &by);
    if (found && name) {
      const char **both = (const char **) mi_alloc(2, sizeof(char *));
      both[0] = name;
      both[1] = by;
      found->columns = ask_words(both, 2);
    }
    return name ? mi_text("\"%s\" changes within \"%s\"", name, by) : NULL;
  }
  return NULL;
}


//======================================================
// The rules, as problems: rule_problems(). A rule that
// depends on an argument only an R caller gives, and that
// the caller doesn't say it supplies, is left to the
// function, as is such an argument in what a rule asks.
//======================================================
static const char *const PARTS[] = { "when", "one_of", "any_of", "requires", "forbids" };

// The elements of a part: names (a vector of text) and conditions.
static size_t       n_parts (const mi_node *x) { return x ? x->n : 0; }
static const char  *name_at (const mi_node *x, size_t k) { return x->type == MI_T_STRING ? x->v.s[k] : ask_one(x->v.list[k]); }
static const mi_node *cond_at (const mi_node *x, size_t k) { return name_at(x, k) ? NULL : x->v.list[k]; }

// The argument that an element is about (NULL for an `any`).
static const char *about (const mi_node *x, size_t k) {
  const char *name = name_at(x, k);
  return name ? name : ask_text(x->v.list[k], "param");
}

// Whether element k names `arg`; `all`: also as the other argument of a condition.
static int names (const mi_node *x, size_t k, const char *arg, int all) {
  const mi_node *c = cond_at(x, k), *any = ask_get(c, "any");
  if (!c) return same(name_at(x, k), arg);
  for (size_t j = 0; any && j < any->n; j++) if (same(ask_text(any->v.list[j], "param"), arg)) return 1;
  return !any && (same(ask_text(c, "param"), arg) || (all && (same(ask_text(c, "above"), arg) || same(ask_text(c, "constant_within"), arg))));
}

int rule_names (const mi_node *rule, const char *arg) {
  for (int p = 0; p < 5; p++) {
    const mi_node *x = ask_get(rule, PARTS[p]);
    for (size_t k = 0; k < n_parts(x); k++) if (names(x, k, arg, 0)) return 1;
  }
  return 0;
}

int rule_when_names (const mi_node *rule, const char *arg) {
  const mi_node *x = ask_get(rule, "when");
  for (size_t k = 0; k < n_parts(x); k++) if (names(x, k, arg, 0)) return 1;
  return 0;
}

int rule_whens (const state_t *s, const mi_node *rule) {
  const mi_node *when = ask_get(rule, "when");
  for (size_t k = 0; k < n_parts(when); k++) if (!rule_holds(s, when->v.list[k], state_value(s, about(when, k)))) return 0;
  return 1;
}

static int when_r_only (const state_t *s, const mi_node *when) {
  for (size_t k = 0; k < n_parts(when); k++) {
    const mi_node *c = when->v.list[k], *any = ask_get(c, "any");
    for (size_t j = 0; any && j < any->n; j++) if (state_r_only(s, ask_text(any->v.list[j], "param"))) return 1;
    if (any) continue;
    if (state_r_only(s, ask_text(c, "param"))) return 1;
    if (ask_text(c, "above") && state_r_only(s, ask_text(c, "above"))) return 1;
    if (ask_text(c, "constant_within") && state_r_only(s, ask_text(c, "constant_within"))) return 1;
  }
  return 0;
}

// " when `transform` is "log": why", after what a message says of `of` (or NULL).
static const char *while_text (const state_t *s, const mi_node *rule, const mi_node *of) {
  const char *txt = rule_when(s, ask_get(rule, "when"), of), *why = ask_text(rule, "why");
  return mi_text("%s%s%s%s", *txt ? " when " : "", txt, why && *why ? ": " : "", why && *why ? why : "");
}

static int holds_at (const state_t *s, const mi_node *x, size_t k) {
  return rule_holds(s, x->v.list[k], state_value(s, about(x, k)));
}

static int r_only_at (const state_t *s, const mi_node *x, size_t k) {
  const char *arg = about(x, k);
  return arg && state_r_only(s, arg);
}

static void one_of (const state_t *s, const mi_node *rule, int exactly, mi_findings_t *out) {
  const mi_node *x = ask_get(rule, exactly ? "one_of" : "any_of");
  size_t         n = 0, m = 0, *can = (size_t *) mi_alloc(n_parts(x) + 1, sizeof(size_t));
  if (!n_parts(x)) return;
  for (size_t k = 0; k < x->n; k++) if (r_only_at(s, x, k)) return;
  for (size_t k = 0; k < x->n; k++) n += (size_t) (cond_at(x, k) ? holds_at(s, x, k) : state_set(s, name_at(x, k)));
  if (exactly ? n == 1 : n >= 1) return;
  // None set: of those that the caller can give (not `...`, nor an argument only an R caller
  // gives that it doesn't supply), one is needed.
  for (size_t k = 0; k < x->n; k++) if (n || !about(x, k) || state_offer(s, about(x, k))) can[m++] = k;
  if (!m) for (; m < x->n; m++) can[m] = m;
  if (m == 1 && !cond_at(x, can[0])) {
    ask_problem(out, about(x, can[0]), "missing", "missing", mi_text("%s is needed%s.", ARG(about(x, can[0])), while_text(s, rule, NULL)));
    return;
  }
  const char *all = "";
  for (size_t k = 0; k < m; k++) all = mi_text("%s%s%s", all, k ? ", " : "", cond_at(x, can[k]) ? rule_text(s, cond_at(x, can[k])) : ARG(about(x, can[k])));
  ask_problem(out, about(x, can[0]), n ? "invalid" : "missing", n ? "conflict" : "missing",
              mi_text("Give %s one of: %s%s.", exactly ? "exactly" : "at least", all, while_text(s, rule, NULL)));
}

static const char *code_of (const mi_node *c) {
  static const char *const CODES[][2] = {
    { "class", "column_type" }, { "n_levels", "column_levels" }, { "max_levels", "column_levels" }, { "min_levels", "column_levels" },
    { "levels_below_samples", "column_levels" }, { "min_per_level", "level_samples" }, { "complete", "missing_values" },
    { "ordered", "column_order" }, { "constant_within", "column_varies" } };
  for (int k = 0; k < 9; k++) if (ask_get(c, CODES[k][0])) return CODES[k][1];
  return "conflict";
}

void rule_problems (const state_t *s, const mi_node *rule, const char *const *skip, int n_skip, mi_findings_t *out) {

  const mi_node *x, *when = ask_get(rule, "when");
  for (int p = 0; p < 5; p++) {
    x = ask_get(rule, PARTS[p]);
    for (size_t k = 0; k < n_parts(x); k++) for (int j = 0; j < n_skip; j++) if (names(x, k, skip[j], 1)) return;
  }
  if (when_r_only(s, when) || !rule_whens(s, rule)) return;

  one_of(s, rule, 1, out);
  one_of(s, rule, 0, out);

  x = ask_get(rule, "requires");
  for (size_t k = 0; k < n_parts(x); k++) {
    const mi_node *c = cond_at(x, k);
    const char    *arg = about(x, k);
    int            of_data = c && same(arg, "data") && is_data_cond(c);
    if ((r_only_at(s, x, k) && !of_data) || (c ? holds_at(s, x, k) : state_set(s, arg))) continue;
    if (!c) { ask_problem(out, arg, "missing", "missing", mi_text("%s is needed%s.", ARG(arg), while_text(s, rule, NULL))); continue; }
    if (of_data) {
      const info_t *info = &s->a->info;
      mi_names_t    all  = { NULL, 0, 0 };
      for (int j = 0; j < info->n_columns; j++) if (ask_column(info, info->names[j])->n_missing > 0) mi_names_add(&all, info->names[j]);
      double       n = ask_column(info, all.s[0])->n_missing;
      mi_finding_t f = { arg, mi_text("The metadata must have no missing values%s: \"%s\" has %s%s", while_text(s, rule, NULL), all.s[0], ask_num(n),
                                      plural(n, " missing value.", " missing values.")), "data", "missing_values", NULL, ask_words(all.s, all.n), NULL, NULL };
      mi_finding_add(out, &f);
      continue;
    }
    const mi_node *v = arg ? state_value(s, arg) : NULL;
    if (is_data_cond(c) && v) {
      mi_finding_t f    = { arg, NULL, "data", code_of(c), NULL, NULL, NULL, NULL };
      const char  *fact = rule_fact(s, c, v, &f);
      f.message = mi_text("%s%s%s%s.", rule_must(s, c, 0), while_text(s, rule, c), fact ? ": " : "", fact ? fact : "");
      mi_finding_add(out, &f);
    }
    else ask_problem(out, arg, v ? "invalid" : "missing", v ? "conflict" : "missing", mi_text("%s%s.", rule_must(s, c, 0), while_text(s, rule, c)));
  }

  x = ask_get(rule, "forbids");
  for (size_t k = 0; k < n_parts(x); k++) {
    const mi_node *c = cond_at(x, k);
    const char    *arg = about(x, k);
    if (r_only_at(s, x, k) || !(c ? holds_at(s, x, k) : state_given(s, arg))) continue;
    if (c) ask_problem(out, arg, "invalid", "conflict", mi_text("%s%s.", rule_must(s, c, 1), while_text(s, rule, c)));
    else   ask_problem(out, arg, "invalid", "conflict", mi_text("%s can't be given%s.", ARG(arg), while_text(s, rule, NULL)));
  }
}


//======================================================
// A wrapper's method: its own rules, with the wrapper's
// names of the arguments, but for those about how the
// method is called (`groups` or `formula`; the input),
// which are the wrapper's to check; and the class of
// variable that it takes.
//======================================================

// The arguments that a wrapper gives its method itself, which a caller gives the wrapper, not
// the method's `...`: the wrapper's own, the method's input (its first argument), and those
// that the wrapper makes from its own (alpha_test() and da_test() pass `groups`, with a
// `formula`, as the method's `term`).
int ask_is_own (ask_t *a, const char *wrapper, const char *method, const char *arg) {
  const mi_node *own = ask_get(mi_schema_entry(a->s, wrapper), "params"), *first = ask_get(mi_schema_entry(a->s, method), "params");
  for (size_t k = 0; own && k < own->n; k++) if (same(ask_text(own->v.list[k], "name"), arg)) return 1;
  if (first && first->n && same(ask_text(first->v.list[0], "name"), arg)) return 1;
  return same(arg, "term") && (same(wrapper, "alpha_test") || same(wrapper, "da_test"));
}

static const mi_node *renamed (const mi_node *x, const char *wrapper, const mi_node *row) {   // An element, a condition, or a list of them.
  static const char *const INSIDE[] = { "param", "any", "when", "one_of", "any_of", "requires", "forbids", NULL };
  if (x->type == MI_T_STRING) {
    mi_node *out = mi_node_new(NULL, MI_T_STRING, x->n);
    for (size_t k = 0; k < x->n; k++) out->v.s[k] = ask_wrapper_name(wrapper, row, x->v.s[k]);
    return out;
  }
  if (x->type != MI_T_LIST) return x; // # nocov
  const mi_node *nms = mi_node_attr(x, "names");
  mi_node       *out = mi_node_new(NULL, MI_T_LIST, x->n);
  if (nms) mi_node_set_attr(NULL, out, "names", (mi_node *) nms);
  for (size_t k = 0; k < x->n; k++) {
    int in = !nms;
    for (int j = 0; nms && INSIDE[j]; j++) in |= same(nms->v.s[k], INSIDE[j]);
    out->v.list[k] = in ? (mi_node *) renamed(x->v.list[k], wrapper, row) : x->v.list[k];
  }
  return out;
}

const mi_node *ask_method_rules (ask_t *a, const char *wrapper, const mi_node *row) {
  const char    *fn    = ask_text(row, "fn"), *classes = ask_text(row, "groups");
  const mi_node *rules = fn ? ask_get(mi_schema_entry(a->s, fn), "rules") : NULL;
  mi_node       *out   = mi_node_new(NULL, MI_T_LIST, n_parts(rules) + 1);
  size_t         n     = 0;
  int            other = !same(ask_wrapper_name(wrapper, row, "y"), "y");
  for (size_t k = 0; k < n_parts(rules); k++) {
    const mi_node *r = other ? renamed(rules->v.list[k], wrapper, row) : rules->v.list[k];
    int            called = ask_get(r, "one_of") || ask_get(r, "any_of");
    for (int p = 3; p < 5; p++) {
      const mi_node *x = ask_get(r, PARTS[p]);
      for (size_t j = 0; j < n_parts(x) && !called; j++) called = name_at(x, j) && ask_is_own(a, wrapper, fn, name_at(x, j));
    }
    if (!called) out->v.list[n++] = (mi_node *) r;
  }
  // The class of variable that it takes: the registry's `groups`, which the wrapper checks.
  if (fn && classes && *classes && !strpbrk(classes, " ,") && !same(ask_text(row, "design"), "none"))
    out->v.list[n++] = mi_list(1, "requires", mi_list(1, NULL, mi_list(2, "param", ask_word("groups"), "class", ask_word(classes))));
  out->n = n;
  return out;
}

int ask_has_design (const char *fn) { return ask_among(fn, "dist_ord count_ord dist_test alpha_test da_test"); }

// The model methods whose `formula`, under a wrapper, is of covariates of `groups`.
int ask_covariates (const char *fn, const char *id) { return same(fn, "dist_test") && same(id, "mirkat"); }

// A wrapper's arguments against the method chosen: what its registry row's `design` takes of
// `groups`, `given` and `formula` ("none": none of them; "groups": one variable, as `groups` or,
// for alpha_test() and da_test(), a formula of one; "model": `groups` or a `formula`), and the
// random effects that its `random` allows, as the wrapper checks them.
void design_problems (const state_t *s, const char *fn, const char *selector, mi_findings_t *out) {

  if (!s->row || !ask_has_design(fn)) return;
  const char *id = ask_text(s->row, "id"), *design = ask_text(s->row, "design"), *random = ask_text(s->row, "random");
  int         one = same(fn, "alpha_test") || same(fn, "da_test"), labels = s->a->words.labels != NULL;
  int         has_groups = state_given(s, "groups"), has_f = state_given(s, "formula");
  const mi_node *fv  = has_f ? state_value(s, "formula") : NULL;
  const char    *f   = !has_f ? NULL : ask_one(fv) ? ask_one(fv) : IS_SUPPLIED(fv) ? "" : ask_joined(ask_strings(fv), (int) ask_unlist(fv)->n, " ");
  const char    *why = labels ? "." : " (see the `design` column of the methods' list).";
  // The method and the arguments, as messages name them.
  const char *M  = labels ? ask_choice(&s->a->words, selector, ask_word(id), 0) : mi_text("`%s`", id);
  const char *G  = ARG("groups"), *GV = ARG("given"), *FM = ARG("formula");
#define SAY(arg, type, ...) ask_problem(out, arg, type, same(type, "missing") ? "missing" : "design", mi_text(__VA_ARGS__))

  if (same(design, "none")) {
    static const char *const OF[] = { "groups", "given", "formula" };
    for (int k = 0; k < 3; k++) if (state_given(s, OF[k])) SAY(OF[k], "invalid", "%s takes no %s: it has no model of the samples%s", M, ARG(OF[k]), why);
    return;
  }

  if (same(design, "groups")) {
    if (state_given(s, "given")) SAY("given", "invalid", "%s takes one variable, %s, and no %s%s", M, G, GV, why);
    const mi_node *g = has_groups ? state_value(s, "groups") : NULL;
    if (g && g->type == MI_T_STRING && g->n > 1) {
      int all = 1;
      for (size_t k = 0; k < g->n; k++) all &= ask_column_at(&s->a->info, g->v.s[k]) >= 0;
      if (all) SAY("groups", "invalid", "%s takes one variable as %s, not several%s", M, G, why);
    }
    if (f) {
      if (!one)            SAY("formula", "invalid", "%s takes one variable, as %s, not a %s%s", M, G, FM, why);
      else if (has_groups) SAY("formula", "invalid", "%s compares one grouping: give %s or a formula of one variable, not both%s", M, G, why);
      else if (!ask_one_term(ask_word(f))) SAY("formula", "invalid", "%s takes a %s of one variable only, such as `~ status`%s", M, FM, why);
    }
    if (!has_groups && !f)
      SAY("groups", "missing", "%s needs %s%s: it compares the samples by one variable%s", M, G, one ? mi_text(" (or a %s of one variable)", FM) : "", why);
    return;
  }

  // A model: `groups` or a formula (alpha_test() and da_test() take both, `groups` the term
  // of interest; a method whose formula is of covariates needs `groups`, its outcome); its
  // random effects.
  int covariates = ask_covariates(fn, id);
  if (covariates && !has_groups) SAY("groups", "missing", "%s needs %s, the variable it tests; %s gives covariates only.", M, G, FM);
  else if (!has_groups && !f)    SAY("groups", "missing", "%s needs %s or a %s: it models the samples%s", M, G, FM, why);
  if (!one && !covariates && has_groups && f)
    SAY("formula", "invalid", "%s takes %s or a %s, not both: a %s names the variables itself.", M, G, FM, FM);
  if (!f || !strchr(f, '|')) return;
  if (same(random, "none")) SAY("formula", "invalid", "%s takes no random effects in %s (its `random` is \"none\").", M, FM);
  else if (same(random, "intercept")) {
    int slope = 0;
    for (const char *at = strchr(f, '('); at; at = strchr(at + 1, '(')) {
      size_t n = strcspn(at + 1, "()|");
      if (at[1 + n] != '|' || !n) continue;
      const char *l = at + 1;
      while (n && *l == ' ')       { l++; n--; }
      while (n && l[n - 1] == ' ') n--;
      slope |= !(n == 1 && *l == '1') && !(n == 5 && strncmp(l, "0 + 1", 5) == 0);
    }
    if (slope) SAY("formula", "invalid", "%s takes a random intercept, such as `(1 | subject)`, not random slopes (its `random` is \"intercept\").", M);
  }
#undef SAY
}


//======================================================
// The needs of a function or a method that the data don't
// meet, each a sentence, after `before`: needs_unmet().
//======================================================
void needs_unmet (const state_t *s, const mi_node *needs, const char *arg, const char *before, mi_findings_t *out) {

  static const char *const VALUES[][2] = {
    { "counts", "whole-number counts" }, { "proportions", "proportions" }, { "abundances", "abundances that are not whole numbers" } };
  const info_t  *info   = &s->a->info;
  const mi_node *values = ask_get(needs, "values");
  double         least;
#define SAY(code, ...) ask_problem(out, arg, "data", code, mi_text("%s%s", before, mi_text(__VA_ARGS__)))
  if (!needs) return;
  if (values && info->values && !ask_has(values, info->values)) {
    const char *all = "", *own = "";
    for (size_t k = 0; k < values->n; k++) for (int j = 0; j < 3; j++)
      if (same(values->v.s[k], VALUES[j][0])) all = mi_text("%s%s%s", all, k ? " or " : "", VALUES[j][1]);
    for (int j = 0; j < 3; j++) if (same(info->values, VALUES[j][0])) own = VALUES[j][1];
    SAY("data_values", "Needs %s; the table holds %s.", all, own);
  }
  if (ask_true(needs, "tree") && info->tree == 0) SAY("data_tree", "Needs a phylogenetic tree of the features, which the data don't have.");
  if (ask_number(needs, "min_samples", &least) && info->n_samples >= 0 && info->n_samples < least)
    SAY("data_samples", "Needs at least %s samples; the data have %d.", ask_num(least), info->n_samples);
  if (ask_number(needs, "min_features", &least) && info->n_features >= 0 && info->n_features < least)
    SAY("data_features", "Needs at least %s features; the data have %d.", ask_num(least), info->n_features);
  if (ask_true(needs, "more_samples_than_features") && info->n_samples >= 0 && info->n_features >= 0 && info->n_samples <= info->n_features)
    SAY("data_samples", "Needs more samples than features; the data have %d samples and %d features.", info->n_samples, info->n_features);
#undef SAY
}
