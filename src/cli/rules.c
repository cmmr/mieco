// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What the arguments of a call must be to one another and to the data. Ported
// from mieco's R code (R/mieco_resolve.r): data_column(), samples_facts(),
// rule_holds(), levels_room(), changing_columns(), msg_val(), rule_values(),
// cond_pred(), rule_text(), rule_when(), rule_must(), cond_fact(),
// rule_problems(), schema_state(), resolve_state(), formula_one_term(),
// design_problems(), split_problems(), split_outlook(), needs_unmet() and
// resolve_needs(); formula_first_term() (R/mieco_schema.r) and
// changing_terms() (R/design.r). The messages are those of mieco_check(), word for
// word, with the arguments as flags.

#include "cli.h"
#include "formula.h"
#include "frame_data.h"


//======================================================
// What is known of a call.
//======================================================
typedef struct {
  const cli_call_t   *c;
  const cli_method_t *method;
  const mi_node      *data;
  int                 n_samples;   // -1: not known.
} state_t;

static int same (const char *a, const char *b) { return strcmp(a, b) == 0; }

static int is_auto (const mi_json_t *x) {
  return x && x->type != MI_J_OBJECT && cli_n_values(x) == 1 && cli_value_at(x, 0)->type == MI_J_STRING && same(cli_value_at(x, 0)->v.s, "auto");
}

// The terms of a formula, or of its right side alone; 0 for what is none.
static int terms_of (const char *text, mi_terms_t *t) {
  mi_formula_t      f;
  mi_formula_err_t  err;
  mi_formula_opts_t o;
  mi_formula_own(&o, NULL, 0);
  return !mi_formula_read(text, NULL, "", &f, &err) && !mi_formula_terms(&f, NULL, &o, t, &err);
}

const char *cli_first_term (const mi_json_t *f) {
  if (f->type == MI_J_OBJECT) {   // (A model's parts.)
    const mi_json_t *terms = mi_json_get(f, "terms");
    return terms && terms->type != MI_J_OBJECT && cli_n_values(terms) && cli_value_at(terms, 0)->type == MI_J_STRING ? cli_value_at(terms, 0)->v.s : NULL;
  }
  mi_terms_t t;
  if (cli_n_values(f) != 1 || cli_value_at(f, 0)->type != MI_J_STRING || !terms_of(cli_value_at(f, 0)->v.s, &t) || !t.n_terms) return NULL;
  return t.terms[0].order == 1 && t.vars[t.terms[0].var[0]].kind == MI_V_COLUMN ? t.vars[t.terms[0].var[0]].text : NULL;
}

const char *const *cli_main_effects (const mi_json_t *f, int *n) {
  mi_names_t names = { NULL, 0, 0 };
  mi_terms_t t;
  if (f->type == MI_J_OBJECT) {
    const mi_json_t *terms = mi_json_get(f, "terms");
    for (size_t k = 0; terms && terms->type != MI_J_OBJECT && k < cli_n_values(terms); k++)
      if (cli_value_at(terms, k)->type == MI_J_STRING) mi_names_add(&names, cli_value_at(terms, k)->v.s);
  }
  else if (cli_n_values(f) == 1 && cli_value_at(f, 0)->type == MI_J_STRING && terms_of(cli_value_at(f, 0)->v.s, &t))
    for (int k = 0; k < t.n_terms; k++)
      if (t.terms[k].order == 1 && t.vars[t.terms[k].var[0]].kind == MI_V_COLUMN) mi_names_add(&names, t.vars[t.terms[k].var[0]].text);
  *n = names.n;
  return names.s;
}

// The variable of a formula of one term, or NULL.
static const char *one_term (const cli_value_t *v) {
  const char *text = cli_one_string(v);
  mi_terms_t  t;
  mi_formula_t     f;
  mi_formula_err_t err;
  if (!text || mi_formula_parse(text, &f, &err) || f.lhs || !terms_of(text, &t) || t.n_terms != 1 || t.n_vars != 1) return NULL;
  return t.vars[0].kind == MI_V_COLUMN ? t.vars[0].text : NULL;
}

static int given (const state_t *s, const char *arg) {
  const cli_param_t *p = cli_param(s->c->specs, arg);
  const mi_json_t   *x = mi_json_get(s->c->args, arg);
  if (!p) return 0;
  if (mi_json_get(s->c->inputs, arg)) return 1;
  return x && x->type != MI_J_NULL && !(p->has_auto && is_auto(x));
}

// Whether it has a value, given or by default.
static int set (const state_t *s, const char *arg) {
  const cli_param_t *p = cli_param(s->c->specs, arg);
  const mi_json_t   *x = mi_json_get(s->c->args, arg);
  if (!p) return 0;
  if (mi_json_get(s->c->inputs, arg)) return 1;
  if (p->r_only) return x && x->type != MI_J_NULL;
  if (p->has_auto && (!x || is_auto(x))) return 0;
  return x ? x->type != MI_J_NULL : p->dflt_is != DFLT_NONE;
}

// Whether a caller can give it: not `...`, nor a file that this one doesn't.
static int offered (const state_t *s, const char *arg) {
  const cli_param_t *p = cli_param(s->c->specs, arg);
  return p && (!p->r_only || given(s, arg));
}

static cli_value_t value_of (const state_t *s, const char *arg) {
  cli_value_t v = cli_value_of(s->c, arg);
  // (Every table is handed over with its samples in rows.)
  if (v.kind == V_NONE && same(arg, "margin")) { v.kind = V_WORDS; v.json = mi_json_num(1); }
  if (v.kind == V_NONE && same(arg, "groups") && s->method && s->method->design && same(s->method->design, "groups")) {
    cli_value_t f    = cli_value_of(s->c, "formula");
    const char *term = one_term(&f);
    if (term) { v.kind = V_WORDS; v.json = mi_json_str(term); }
  }
  return v;
}

// Values of the samples that are given one by one, or NULL.
static const mi_node *vector_of (const cli_value_t *v) {
  if (v->kind == V_VALUES) return v->values;
  return v->kind == V_WORDS && v->json->type != MI_J_OBJECT && !cli_one_string(v) ? cli_arg_node(NULL, v->json, P_NONE) : NULL;
}


//======================================================
// What is known of a variable: samples_facts(). Counts
// that aren't are -1.
//======================================================
typedef struct {
  const char        *name;       // Of the column, or NULL.
  int                cls;        // CLASS_ANY: not known.
  int                n_levels;   // Of categories,
  const char *const *levels;
  int               *size;       // and how many samples each has.
  int                n_distinct;   // Of numbers.
  int                n_missing, n_samples;
  int                factor;
} facts_t;

static void describe (const mi_node *x, facts_t *f) {
  f->n_missing = 0;
  for (size_t k = 0; k < x->n; k++) f->n_missing += mi_is_missing(x, k);
  f->levels = cli_levels(x, &f->n_levels);
  f->factor = mi_node_inherits(x, "factor");
  f->cls    = f->levels || !mi_is_numeric(x) || f->factor ? CLASS_CATEGORICAL : CLASS_NUMERIC;
  if (f->cls == CLASS_NUMERIC) { f->n_distinct = f->n_levels; f->n_levels = -1; return; }
  f->size = (int *) mi_alloc((size_t) f->n_levels + 1, sizeof(int));
  memset(f->size, 0, ((size_t) f->n_levels + 1) * sizeof(int));
  if (f->factor) { for (size_t k = 0; k < x->n; k++) if (x->v.i[k] >= 1 && x->v.i[k] <= f->n_levels) f->size[x->v.i[k] - 1]++; return; }
  mi_factor_t g;
  mi_factor_read(x, "data", &g);
  for (int k = 0; k < g.n; k++) if (g.code[k] >= 0) f->size[g.code[k]]++;
}

// 0 for no value.
static int facts_of (const state_t *s, const cli_value_t *v, facts_t *f) {
  memset(f, 0, sizeof *f);
  f->n_levels = f->n_distinct = f->n_missing = f->n_samples = f->factor = -1;
  if (v->kind == V_NONE) return 0;
  const char    *one = cli_one_string(v);
  const mi_node *x   = one ? cli_column(s->data, one) : vector_of(v);
  f->name = one;
  if (!x || !mi_is_atomic(x) || !x->n) return 1;
  f->n_samples = one ? s->n_samples : (int) x->n;
  describe(x, f);
  return 1;
}


//======================================================
// Conditions.
//======================================================
static const mi_json_t *one_value (const cli_value_t *v) {
  return v->kind == V_WORDS && v->json->type != MI_J_OBJECT && cli_n_values(v->json) == 1 ? cli_value_at(v->json, 0) : NULL;
}

static int among (const mi_json_t *x, const char *words) {
  return cli_among(x->type == MI_J_TRUE ? "true" : x->type == MI_J_FALSE ? "false" : cli_value_text(x), words);
}

static int one_number (const cli_value_t *v, double *d) {
  const mi_json_t *x = one_value(v);
  if (!x || x->type != MI_J_NUMBER || mi_isnan(x->v.d)) return 0;
  *d = x->v.d;
  return 1;
}

// For C_BELOW_SAMPLES: the number of levels, and the room for them. 0 when either
// is not known.
typedef struct { int levels, n; double room, share; } room_t;
static int room_of (const state_t *s, const cli_cond_t *c, const cli_value_t *v, room_t *r) {
  facts_t f;
  r->share = c->x;
  if (c->words) { cli_value_t share = value_of(s, c->words); if (!one_number(&share, &r->share)) return 0; }
  facts_of(s, v, &f);
  if (f.cls == CLASS_NUMERIC) r->levels = f.n_distinct;
  else if (f.cls == CLASS_CATEGORICAL) { r->levels = 0; for (int l = 0; l < f.n_levels; l++) r->levels += f.size[l] > 0; }
  else return 0;
  r->n    = s->n_samples >= 0 ? s->n_samples : f.n_samples;
  r->room = floor(r->n * r->share);
  return 1;
}

// Whether column `a` changes among the samples of one value of column `b`.
static int changes_in (const mi_node *a, const mi_node *b) {
  mi_factor_t x, g;
  mi_groups_read(a, "data", &x);
  mi_groups_read(b, "data", &g);
  int *first = (int *) mi_alloc((size_t) g.n_levels + 1, sizeof(int));
  for (int l = 0; l < g.n_levels; l++) first[l] = -1;
  for (int i = 0; i < g.n; i++) {
    if (x.code[i] < 0 || g.code[i] < 0) continue;
    if (first[g.code[i]] < 0) first[g.code[i]] = x.code[i]; else if (first[g.code[i]] != x.code[i]) return 1;
  }
  return 0;
}

// For C_CONSTANT: the first of the columns that `v` names, or of a formula's terms,
// which changes within the levels of the other argument's column; or NULL.
static const char *changing_column (const state_t *s, const cli_cond_t *c, const cli_value_t *v) {
  cli_value_t    other = value_of(s, c->words);
  const char    *by    = cli_one_string(&other);
  const mi_node *plots = by ? cli_column(s->data, by) : NULL;
  if (!plots || v->kind != V_WORDS) return NULL;
#define CHANGES(name) (!same(name, by) && cli_column(s->data, name) && changes_in(cli_column(s->data, name), plots))
  if (!same(c->arg, "formula")) {
    for (size_t k = 0; v->json->type != MI_J_OBJECT && k < cli_n_values(v->json); k++) {
      const mi_json_t *x = cli_value_at(v->json, k);
      if (x->type == MI_J_STRING && CHANGES(x->v.s)) return x->v.s;
    }
    return NULL;
  }
  mi_terms_t  t;
  const char *text = cli_one_string(v);
  if (!text || !terms_of(text, &t)) return NULL;
  for (int k = 0; k < t.n_terms; k++) {
    mi_names_t names = { NULL, 0, 0 };
    if (strncmp(t.terms[k].label, "Condition(", 10) == 0) continue;
    for (int j = 0; j < t.terms[k].order; j++) mi_expr_names(t.vars[t.terms[k].var[j]].expr, &names);
    int all = names.n > 0;
    for (int j = 0; j < names.n && all; j++) all = CHANGES(names.s[j]);
    if (all) return names.s[0];
  }
  return NULL;
#undef CHANGES
}

// rule_holds(). What the data can't settle holds.
static int holds (const state_t *s, const cli_cond_t *c) {

  if (c->is == C_ANY) {
    for (int k = 0; k < c->n; k++) if (holds(s, &CLI_CONDS[c->from + k])) return 1;
    return 0;
  }
  if (c->is == C_COMPLETE && same(c->arg, "data")) {
    for (size_t k = 0; s->data && k < s->data->n; k++)
      for (size_t i = 0; i < s->data->v.list[k]->n; i++) if (mi_is_missing(s->data->v.list[k], i)) return 0;
    return 1;
  }
  cli_value_t      v   = value_of(s, c->arg);
  const mi_json_t *one = one_value(&v);
  facts_t          f;
  room_t           r;
  double           d, o;
  switch (c->is) {
    case C_IS:    return one && among(one, c->words);
    case C_NOT:   return !(one && among(one, c->words));
    case C_GIVEN: return v.kind != V_NONE;
    case C_NULL:  return v.kind == V_NONE;
    case C_SOME: case C_NONE: {
      int hit = 0;
      for (size_t k = 0; v.kind == V_WORDS && v.json->type != MI_J_OBJECT && k < cli_n_values(v.json); k++) hit |= cli_value_at(v.json, k)->type == MI_J_STRING && among(cli_value_at(v.json, k), c->words);
      return hit == (c->is == C_SOME);
    }
    case C_ABOVE: {
      cli_value_t other = value_of(s, c->words);
      return !one_number(&v, &d) || !one_number(&other, &o) || d > o;
    }
    case C_RANGE:
      if (!one_number(&v, &d)) return 0;
      return !((c->strict & 1 ? d <= c->x : d < c->x) || (c->strict & 2 ? d >= c->y : d > c->y));
    case C_CLASS:
      facts_of(s, &v, &f);
      return f.cls == CLASS_ANY || f.cls == (same(c->words, "numeric") ? CLASS_NUMERIC : CLASS_CATEGORICAL);
    case C_LEVELS: case C_MIN_LEVELS: case C_MAX_LEVELS: {
      if (v.kind == V_NONE) return c->is != C_LEVELS;
      facts_of(s, &v, &f);
      if (one && one->type == MI_J_NUMBER) return 1;
      if (f.cls == CLASS_NUMERIC && (c->is != C_LEVELS)) return f.name != NULL || c->is == C_MAX_LEVELS || f.n_distinct >= c->x;
      int n = f.cls == CLASS_NUMERIC ? f.n_distinct : f.n_levels;
      return n < 0 || (c->is == C_LEVELS ? n == c->x : c->is == C_MIN_LEVELS ? n >= c->x : n <= c->x);
    }
    case C_PER_LEVEL:
      facts_of(s, &v, &f);
      for (int l = 0; f.cls == CLASS_CATEGORICAL && l < f.n_levels; l++) if (f.size[l] > 0 && f.size[l] < c->x) return 0;
      return 1;
    case C_COMPLETE: facts_of(s, &v, &f); return f.n_missing <= 0;
    case C_ORDERED:  facts_of(s, &v, &f); return f.cls != CLASS_CATEGORICAL || f.factor != 0;
    case C_BELOW_SAMPLES: return !room_of(s, c, &v, &r) || r.levels < r.room;
    case C_CONSTANT:      return !changing_column(s, c, &v);
  }
  return 1;
}


//======================================================
// Conditions in words.
//======================================================
static const char *flag_of (const state_t *s, const char *arg) {
  return cli_param(s->c->specs, arg) ? cli_flag_name(arg) : mi_text("`%s`", arg);
}

// "a, b or c", of the values of a condition.
static const char *values_text (const state_t *s, const cli_cond_t *c) {
  const cli_param_t *p   = cli_param(s->c->specs, c->arg);
  const char        *all = "";
  int                n   = 0;
  while (mi_word(c->words, n)) n++;
  for (int k = 0; k < n; k++) {
    const char *w = mi_word(c->words, k), *name = p && p->from ? cli_name_of(p->from, w) : NULL;
    if (!name) name = c->text ? mi_text("\"%s\"", w) : same(w, "true") ? "TRUE" : same(w, "false") ? "FALSE" : w;
    all = mi_text("%s%s%s", all, !k ? "" : k == n - 1 ? " or " : ", ", name);
  }
  return all;
}

static const char *number (double x) { return mi_as_character(x); }

// A share of the samples.
static const char *share_text (const state_t *s, const cli_cond_t *c) {
  if (c->words) return mi_text("%s of the samples", flag_of(s, c->words));
  return c->x == 1 ? "the samples" : mi_text("%s of the samples", number(c->x));
}

// What a condition on a value says of it, after "is".
static const char *pred_text (const state_t *s, const cli_cond_t *c) {
  switch (c->is) {
    case C_IS:    return values_text(s, c);
    case C_NOT:   return mi_text("not %s", values_text(s, c));
    case C_GIVEN: return "given";
    case C_NULL:  return "not given";
    case C_ABOVE: return mi_text("more than %s", flag_of(s, c->words));
    case C_RANGE: {
      const char *lo = mi_isnan(c->x) ? "" : mi_text("%s %s", c->strict & 1 ? "greater than" : "at least", number(c->x));
      const char *hi = mi_isnan(c->y) ? "" : mi_text("%s %s", c->strict & 2 ? "less than" : "at most", number(c->y));
      return mi_text("%s%s%s", lo, *lo && *hi ? " and " : "", hi);
    }
  }
  return "";
}

static const char *cond_text (const state_t *s, const cli_cond_t *c) {
  if (c->is == C_ANY) {
    const char *all = "";
    for (int k = 0; k < c->n; k++) all = mi_text("%s%s%s", all, k ? " or " : "", cond_text(s, &CLI_CONDS[c->from + k]));
    return all;
  }
  const char *p = flag_of(s, c->arg), *x = number(c->x);
  switch (c->is) {
    case C_NAMED:      return p;
    case C_SOME:       return mi_text("%s has %s", p, values_text(s, c));
    case C_NONE:       return mi_text("%s has none of %s", p, values_text(s, c));
    case C_LEVELS:     return mi_text("%s has exactly %s levels", p, x);
    case C_MAX_LEVELS: return mi_text("%s is numeric or has at most %s levels", p, x);
    case C_MIN_LEVELS: return mi_text("%s has at least %s levels", p, x);
    case C_CLASS:      return mi_text("%s is %s", p, c->words);
    case C_PER_LEVEL:  return mi_text("%s has at least %s samples in every level", p, x);
    case C_COMPLETE:   return mi_text("%s has no missing values", p);
    case C_ORDERED:    return mi_text("%s is a factor (its levels in order) or numeric", p);
    case C_BELOW_SAMPLES: return mi_text("%s has fewer levels than %s", p, share_text(s, c));
    case C_CONSTANT:   return mi_text("%s is the same in all the samples of each of %s", p, flag_of(s, c->words));
  }
  return mi_text("%s is %s", p, pred_text(s, c));
}

// The conditions of a rule that applies, but for those that tell nothing: that
// there is no split, and that what the sentence itself names (`x`, or NULL) is given.
static int names_it (const cli_cond_t *x, const char *arg) {
  if (!x || x->is == C_NAMED) return 0;
  if (x->is == C_ANY) { for (int k = 0; k < x->n; k++) if (same(CLI_CONDS[x->from + k].arg, arg)) return 1; return 0; }
  return same(x->arg, arg) || ((x->is == C_ABOVE || x->is == C_CONSTANT) && same(x->words, arg));
}

static const char *while_text (const state_t *s, const cli_rule_t *r, const cli_cond_t *x) {
  const char *all = "";
  int         n   = 0;
  for (int k = 0; k < r->when.n; k++) {
    const cli_cond_t *w = &CLI_CONDS[r->when.from + k];
    if ((w->is == C_NULL && same(w->arg, "split")) || (w->is == C_GIVEN && names_it(x, w->arg))) continue;
    all = mi_text("%s%s%s", all, n++ ? " and " : " when ", cond_text(s, w));
  }
  return r->why ? mi_text("%s: %s", all, r->why) : all;
}

// What a condition asks of its argument, or with `not` can't be.
static const char *must_text (const state_t *s, const cli_cond_t *c, int not) {
  if (c->is == C_ANY || c->is == C_SOME || c->is == C_NONE) return mi_text("%s%s", not ? "Not " : "", cond_text(s, c));
  const char *p = flag_of(s, c->arg), *x = number(c->x);
  switch (c->is) {
    case C_LEVELS:     return mi_text("%s %s exactly %s levels", p, not ? "can't have" : "must have", x);
    case C_MAX_LEVELS: return mi_text("%s must be numeric or have at most %s levels", p, x);
    case C_MIN_LEVELS: return mi_text("%s must have at least %s levels", p, x);
    case C_CLASS:      return mi_text("%s must be %s", p, c->words);
    case C_PER_LEVEL:  return mi_text("%s must have at least %s samples in every level", p, x);
    case C_COMPLETE:   return mi_text("%s must have no missing values", p);
    case C_ORDERED:    return mi_text("%s must be a factor, its levels in order, or numeric", p);
    case C_BELOW_SAMPLES: return mi_text("%s must have fewer levels than %s", p, share_text(s, c));
    case C_CONSTANT:   return mi_text("%s %s in all the samples of each of %s", p, same(c->arg, "formula") ? "must test what is the same" : "must be the same", flag_of(s, c->words));
  }
  return mi_text("%s %s %s", p, not ? "can't be" : "must be", pred_text(s, c));
}

static const char *plural (double n, const char *one, const char *more) { return n == 1 ? one : more; }

// What the data hold where a condition about them fails: ": <fact>", or "".
static const char *fact_text (const state_t *s, const cli_cond_t *c, const cli_value_t *v) {
  facts_t f;
  if (!facts_of(s, v, &f)) return "";
  const char *who = f.name ? mi_text("\"%s\"", f.name) : "it";
  switch (c->is) {
    case C_LEVELS: case C_MIN_LEVELS: case C_MAX_LEVELS:
      if (c->is == C_LEVELS && f.n_levels < 0 && f.n_distinct >= 0)
        return mi_text(": %s has %d %s", who, f.n_distinct, plural(f.n_distinct, "distinct value", "distinct values"));
      return f.n_levels < 0 ? "" : mi_text(": %s has %d %s", who, f.n_levels, plural(f.n_levels, "level", "levels"));
    case C_CLASS: return f.cls == CLASS_ANY ? "" : mi_text(": %s is %s", who, f.cls == CLASS_NUMERIC ? "numeric" : "categorical");
    case C_PER_LEVEL:
      for (int l = 0; l < f.n_levels; l++) if (f.size[l] > 0 && f.size[l] < c->x)
        return mi_text(": level \"%s\"%s has %d %s", f.levels[l], f.name ? mi_text(" of %s", who) : "", f.size[l], plural(f.size[l], "sample", "samples"));
      return "";
    case C_COMPLETE: return f.n_missing < 0 ? "" : mi_text(": %s has %d missing %s", who, f.n_missing, plural(f.n_missing, "value", "values"));
    case C_ORDERED:  return mi_text(": %s has categories without an order", who);
    case C_BELOW_SAMPLES: {
      room_t r;
      if (!room_of(s, c, v, &r)) return "";
      return mi_text(": %s has %d levels, and %s%d samples is %s", who, r.levels, c->words ? mi_text("%s (%s) of ", flag_of(s, c->words), number(r.share)) : "", r.n, number(r.room));
    }
    case C_CONSTANT: {
      cli_value_t other = value_of(s, c->words);
      return mi_text(": \"%s\" changes within \"%s\"", changing_column(s, c, v), cli_one_string(&other));
    }
  }
  return "";
}


//======================================================
// The rules, as problems: rule_problems().
//======================================================

// Whether a condition is about an argument whose value was refused.
static int about_bad (const state_t *s, cli_range_t l, const int *bad) {
  for (int k = 0; k < l.n; k++) {
    const cli_cond_t *c = &CLI_CONDS[l.from + k];
    cli_range_t       in = { c->from, c->n };
    if (c->is == C_ANY) { if (about_bad(s, in, bad)) return 1; continue; }
    int at = cli_param_at(s->c->specs, c->arg), other = c->is == C_ABOVE || c->is == C_CONSTANT ? cli_param_at(s->c->specs, c->words) : -1;
    if ((at >= 0 && bad[at]) || (other >= 0 && bad[other])) return 1;
  }
  return 0;
}

static const char *arg_of (const cli_cond_t *c) {   // (Of `any`, the first's.)
  return c->is == C_ANY ? CLI_CONDS[c->from].arg : c->arg;
}

static void one_set (const state_t *s, const cli_rule_t *r, cli_range_t l, int exactly, cli_problems_t *out) {
  if (!l.n) return;
  int n = 0, m = 0;
  for (int k = 0; k < l.n; k++) { const cli_cond_t *x = &CLI_CONDS[l.from + k]; n += x->is == C_NAMED ? set(s, x->arg) : holds(s, x); }
  if (exactly ? n == 1 : n >= 1) return;
  // None set: of those that the caller can give, one is needed.
  const cli_cond_t **can = (const cli_cond_t **) mi_alloc((size_t) l.n, sizeof(cli_cond_t *));
  for (int k = 0; k < l.n; k++) if (n || offered(s, arg_of(&CLI_CONDS[l.from + k]))) can[m++] = &CLI_CONDS[l.from + k];
  if (!m) for (; m < l.n; m++) can[m] = &CLI_CONDS[l.from + m];
  if (m == 1 && can[0]->is == C_NAMED) {
    cli_problem(out, can[0]->arg, mi_text("%s is needed%s.", flag_of(s, can[0]->arg), while_text(s, r, NULL)), "missing");
    return;
  }
  const char *all = "";
  for (int k = 0; k < m; k++) all = mi_text("%s%s%s", all, k ? ", " : "", cond_text(s, can[k]));
  cli_problem(out, arg_of(can[0]), mi_text("Give %s one of: %s%s.", exactly ? "exactly" : "at least", all, while_text(s, r, NULL)), n ? "invalid" : "missing");
}

static void check_rules (const state_t *s, int from, int n, const int *bad, cli_problems_t *out) {
  for (int k = from; k < from + n; k++) {
    const cli_rule_t *r = &CLI_RULES[k];
    int               skip = about_bad(s, r->when, bad) || about_bad(s, r->one_of, bad) || about_bad(s, r->any_of, bad) || about_bad(s, r->need, bad) || about_bad(s, r->forbid, bad);
    for (int w = 0; w < r->when.n && !skip; w++) skip = !holds(s, &CLI_CONDS[r->when.from + w]);
    if (skip) continue;
    one_set(s, r, r->one_of, 1, out);
    one_set(s, r, r->any_of, 0, out);

    for (int j = 0; j < r->need.n; j++) {
      const cli_cond_t *x = &CLI_CONDS[r->need.from + j];
      if (x->is == C_NAMED ? set(s, x->arg) : holds(s, x)) continue;
      if (x->is == C_NAMED) { cli_problem(out, x->arg, mi_text("%s is needed%s.", flag_of(s, x->arg), while_text(s, r, NULL)), "missing"); continue; }
      const char *arg = arg_of(x);
      if (IS_DATA_COND(x) && same(arg, "data")) {
        size_t c = 0, m = 0;
        for (; c < s->data->n; c++) {
          m = 0;
          for (size_t i = 0; i < s->data->v.list[c]->n; i++) m += (size_t) mi_is_missing(s->data->v.list[c], i);
          if (m) break;
        }
        cli_problem(out, arg, mi_text("The metadata must have no missing values%s: \"%s\" has %.0f missing value%s.", while_text(s, r, NULL),
                                      mi_data_name(s->data, (int) c), (double) m, m == 1 ? "" : "s"), "data");
        continue;
      }
      cli_value_t v = value_of(s, arg);
      if (IS_DATA_COND(x) && v.kind != V_NONE)
        cli_problem(out, arg, mi_text("%s%s%s.", must_text(s, x, 0), while_text(s, r, x), fact_text(s, x, &v)), "data");
      else cli_problem(out, arg, mi_text("%s%s.", must_text(s, x, 0), while_text(s, r, x)), v.kind == V_NONE ? "missing" : "invalid");
    }

    for (int j = 0; j < r->forbid.n; j++) {
      const cli_cond_t *x = &CLI_CONDS[r->forbid.from + j];
      if (!(x->is == C_NAMED ? given(s, x->arg) : holds(s, x))) continue;
      if (x->is == C_NAMED) cli_problem(out, x->arg, mi_text("%s can't be given%s.", flag_of(s, x->arg), while_text(s, r, NULL)), "invalid");
      else                  cli_problem(out, arg_of(x), mi_text("%s%s.", must_text(s, x, 1), while_text(s, r, x)), "invalid");
    }
  }
}


//======================================================
// A wrapper's arguments against the method chosen:
// design_problems().
//======================================================
static void check_design (const state_t *s, cli_problems_t *out) {

  const cli_method_t *m = s->method;
  if (!m || !m->design) return;
  const char *fn  = s->c->specs->fn->name;
  int         one = same(fn, "alpha_test") || same(fn, "da_test");
  cli_value_t f   = value_of(s, "formula");
  int         has_groups = given(s, "groups"), has_f = given(s, "formula");
  const char *text = has_f ? cli_one_string(&f) : NULL;
#define SAY(arg, type, ...) cli_problem(out, arg, mi_text(__VA_ARGS__), type)

  if (same(m->design, "none")) {
    static const char *const NONE_OF[] = { "groups", "given", "formula" };
    for (int k = 0; k < 3; k++) if (given(s, NONE_OF[k])) SAY(NONE_OF[k], "invalid", "%s takes no --%s: it has no model of the samples.", m->name, NONE_OF[k]);
    return;
  }

  if (same(m->design, "groups")) {
    if (given(s, "given")) SAY("given", "invalid", "%s takes one variable, --groups, and no --given.", m->name);
    cli_value_t g = value_of(s, "groups");
    if (has_groups && g.kind == V_WORDS && g.json->type == MI_J_ARRAY && g.json->n > 1) {
      int all = 1;
      for (size_t k = 0; k < g.json->n; k++) all &= g.json->v.item[k].type == MI_J_STRING && cli_column(s->data, g.json->v.item[k].v.s) != NULL;
      if (all) SAY("groups", "invalid", "%s takes one variable as --groups, not several.", m->name);
    }
    if (has_f) {
      if (!one)              SAY("formula", "invalid", "%s takes one variable, as --groups, not a --formula.", m->name);
      else if (has_groups)   SAY("formula", "invalid", "%s compares one grouping: give --groups or a formula of one variable, not both.", m->name);
      else if (!one_term(&f)) SAY("formula", "invalid", "%s takes a --formula of one variable only, such as `~ status`.", m->name);
    }
    if (!has_groups && !has_f)
      SAY("groups", "missing", "%s needs --groups%s: it compares the samples by one variable.", m->name, one ? " (or a --formula of one variable)" : "");
    return;
  }

  // A model.
  int covariates = same(fn, "dist_test") && same(m->id, "mirkat");   // MODEL_COVARIATES
  if (covariates && !has_groups)   SAY("groups", "missing", "%s needs --groups, the variable it tests; --formula gives covariates only.", m->name);
  else if (!has_groups && !has_f)  SAY("groups", "missing", "%s needs --groups or a --formula: it models the samples.", m->name);
  if (!one && !covariates && has_groups && has_f)
    SAY("formula", "invalid", "%s takes --groups or a --formula, not both: a --formula names the variables itself.", m->name);
  if (!text || !strchr(text, '|')) return;
  if (same(m->random, "none")) SAY("formula", "invalid", "%s takes no random effects in --formula (its `random` is \"none\").", m->name);
  else if (same(m->random, "intercept")) {
    int slope = 0;
    for (const char *at = strchr(text, '('); at; at = strchr(at + 1, '(')) {
      size_t n = strcspn(at + 1, "()|");
      if (at[1 + n] != '|' || !n) continue;
      const char *l = at + 1;
      while (n && *l == ' ')          { l++; n--; }
      while (n && l[n - 1] == ' ')    n--;
      slope |= !(n == 1 && *l == '1') && !(n == 5 && strncmp(l, "0 + 1", 5) == 0);
    }
    if (slope) SAY("formula", "invalid", "%s takes a random intercept, such as `(1 | subject)`, not random slopes (its `random` is \"intercept\").", m->name);
  }
#undef SAY
}


//======================================================
// What a `split` can't be, or will not give:
// split_problems(), split_outlook().
//======================================================
static const char *const OTHERS[] = {   // SPLIT_OTHER_ARGS
  "groups", "given", "term", "strata", "subjects", "states", "formula", "y", "space", "sources", "folds", "plots", "subgroups", "phi_formula", NULL };

static int is_formula_arg (const char *arg) {
  size_t n = strlen(arg);
  return n >= 7 && same(arg + n - 7, "formula");
}

// The columns that an argument names, those of a formula with what a `.` stands for;
// `known`: only those that the metadata has.
static mi_names_t columns_of (const state_t *s, const char *arg, int known) {
  mi_names_t  out = { NULL, 0, 0 }, all = { NULL, 0, 0 };
  cli_value_t v   = value_of(s, arg);
  const char *text = cli_one_string(&v);
  if (is_formula_arg(arg)) {
    mi_formula_t     f;
    mi_formula_err_t err;
    if (!text || mi_formula_parse(text, &f, &err)) return out;
    if (f.lhs) mi_expr_names(f.lhs, &all);
    mi_expr_names(f.rhs, &all);
    if (known && mi_names_find(&all, ".") >= 0) for (size_t k = 0; s->data && k < s->data->n; k++) mi_names_add(&all, mi_data_name(s->data, (int) k));
  }
  else if (v.kind == V_WORDS && v.json->type != MI_J_OBJECT)
    for (size_t k = 0; k < cli_n_values(v.json); k++) if (cli_value_at(v.json, k)->type == MI_J_STRING) mi_names_add(&all, cli_value_at(v.json, k)->v.s);
  for (int k = 0; k < all.n; k++) if (!known || cli_column(s->data, all.s[k])) mi_names_add(&out, all.s[k]);
  return out;
}

static void check_split (const state_t *s, cli_problems_t *out) {
  cli_value_t v    = value_of(s, "split");
  const char *name = cli_one_string(&v);
  for (int k = 0; name && OTHERS[k]; k++) {
    if (!cli_param(s->c->specs, OTHERS[k])) continue;
    mi_names_t used = columns_of(s, OTHERS[k], 0);
    if (mi_names_find(&used, name) < 0) continue;
    cli_problem(out, "split", mi_text("--split and --%s both use \"%s\", which has one value in each level of the split.", OTHERS[k], name), "invalid");
    return;
  }
}

static void check_outlook (const state_t *s, int least, int one_group, const char *na_ok, cli_problems_t *out) {

  cli_value_t    v    = value_of(s, "split");
  const char    *name = cli_one_string(&v);
  const mi_node *x    = name ? cli_column(s->data, name) : vector_of(&v);
  if (!x || !mi_is_atomic(x) || (!name && x->n < 2)) return;
  const char *what = name ? mi_text("\"%s\"", name) : "--split";

  mi_factor_t g;
  mi_factor_read(x, "split", &g);
  int L = g.n_levels;
  if (L > 1 && g.n && L > g.n / 2.0) {
    cli_problem(out, "split", mi_text("--split must have at least two samples in each level, on average: %s has %d different values among %d samples.", what, L, g.n), "data");
    return;
  }
  if (!L) return;

  // Without the samples that have no value in another variable of the call.
  int *size = (int *) mi_alloc((size_t) L, sizeof(int)), *code = (int *) mi_alloc((size_t) g.n + 1, sizeof(int));
  char *one = (char *) mi_alloc((size_t) L, 1);
  for (int i = 0; i < g.n; i++) code[i] = g.code[i];
  for (int k = 0; name && OTHERS[k]; k++) {
    if (!cli_param(s->c->specs, OTHERS[k]) || (na_ok && cli_among(OTHERS[k], na_ok))) continue;
    mi_names_t used = columns_of(s, OTHERS[k], 1);
    for (int j = 0; j < used.n; j++) {
      const mi_node *c = cli_column(s->data, used.s[j]);
      for (int i = 0; i < g.n; i++) if (mi_is_missing(c, (size_t) i)) code[i] = -1;
    }
  }
  memset(size, 0, (size_t) L * sizeof(int));
  memset(one, 0, (size_t) L);
  for (int i = 0; i < g.n; i++) if (code[i] >= 0) size[code[i]]++;
  int n_few = 0, n_one = 0, top = 0;
  for (int l = 0; l < L; l++) { n_few += size[l] < least; if (size[l] > size[top]) top = l; }

  // One group in a whole level, for what compares groups.
  static const char *const GROUPS[] = { "groups", "y" };
  const char *by = NULL;
  for (int k = 0; k < 2 && !one_group && s->data && s->n_samples == g.n; k++) {
    if (!cli_param(s->c->specs, GROUPS[k])) continue;
    mi_names_t used = columns_of(s, GROUPS[k], 1);
    if (used.n != 1 || (name && same(used.s[0], name))) continue;
    if (!by) by = used.s[0];
    mi_factor_t h;
    mi_factor_read(cli_column(s->data, used.s[0]), "groups", &h);
    int *first = (int *) mi_alloc((size_t) L, sizeof(int));
    for (int l = 0; l < L; l++) first[l] = -1;
    for (int i = 0; i < g.n; i++) {
      int l = code[i];
      if (l < 0) continue;
      first[l] = first[l] == -1 || first[l] == h.code[i] ? h.code[i] : -2;
    }
    for (int l = 0; l < L; l++) one[l] |= size[l] >= least && first[l] >= 0;
  }
  for (int l = 0; l < L; l++) n_one += one[l];
  if (n_few + n_one < L) return;
  cli_problem(out, "split",
    n_few == L ? mi_text("--split leaves too few samples in every level: at least %d are needed, and the largest level of %s, \"%s\", has %d.",
                         least, what, g.levels[top], size[top])
    : !n_few   ? mi_text("--split leaves nothing to compare: \"%s\" has one value in each level of %s.", by, what)
    :            mi_text("--split leaves no level of %s that can be analysed: %d of %d have fewer than %d samples, and \"%s\" has one value in each of the others.",
                         what, n_few, L, least, by), "data");
}


//======================================================
// All of it, in schema_resolve()'s order.
//======================================================
void cli_check_rules (const cli_call_t *c, const int *bad, cli_problems_t *out) {

  const cli_fn_t     *fn = c->specs->fn;
  const cli_method_t *m  = c->specs->method;
  const mi_node      *rows = c->facts->data ? mi_node_attr(c->facts->data, "row.names") : NULL;
  // (A value that was refused is as one not given.)
  cli_call_t own = *c;
  own.args = mi_json_new(MI_J_OBJECT);
  for (size_t a = 0; a < c->args->n; a++) if (!bad[cli_param_at(c->specs, c->args->key[a])]) mi_json_set(own.args, c->args->key[a], &c->args->v.item[a]);
  state_t s = { &own, m, c->facts->data, rows ? (int) rows->n : -1 };

  check_rules(&s, fn->rules, fn->n_rules, bad, out);
  check_design(&s, out);
  int at = cli_param_at(c->specs, "split"), refused = at < 0 || !fn->split_least || bad[at];
  if (!refused) check_split(&s, out);
  // (Not when it is refused already, nor before a wrapper's method is known.)
  for (int k = 0; k < out->n && !refused; k++) refused = out->all[k].arg && same(out->all[k].arg, "split");
  if (!refused && (!fn->selector || m)) {
    if (m) check_outlook(&s, m->split_least, m->split_one_group, m->split_na_ok, out);
    else   check_outlook(&s, fn->split_least, fn->split_one_group, fn->split_na_ok, out);
  }
  if (m) check_rules(&s, m->rules, m->n_rules, bad, out);
  if (s.n_samples >= 0 && s.n_samples < fn->min_samples)
    cli_problem(out, NULL, mi_text("Needs at least %d samples; the data have %d.", fn->min_samples, s.n_samples), "data");
  if (m && s.n_samples >= 0 && s.n_samples < m->min_samples) // # nocov: no method has such a need yet
    cli_problem(out, fn->selector, mi_text("--%s %s: Needs at least %d samples; the data have %d.", fn->selector, m->name, m->min_samples, s.n_samples), "data"); // # nocov
}
