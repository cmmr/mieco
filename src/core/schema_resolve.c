// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// A whole request: every problem that it has, in the order in which mieco_check()
// reports them, and, for a form, the state of every argument and of every method.
// Ported from mieco's own R code (R/mieco_resolve.r): schema_resolve_(),
// schema_plot_kind(), spec_choices(), resolve_needs(), param_activity(),
// resolve_params(), resolve_columns() and resolve_choices().

#include "schema_ask.h"
#include "result_table.h"
#include "call.h"
#include "study_keys.h"

typedef struct {
  ask_t          a;
  const mi_node *entry, *args;
  specs_t        specs, more;      // The function's; and its method's own arguments,
  specs_t        all;              // and both.
  const char    *wrapper;          // The function, or the one whose arguments its `...` takes.
  const char    *selector, *method;
  const mi_node *row;              // The method's, in its registry.
  const mi_node *rules[3];         // The function's, those of `wrapper`, of the kind drawn.
  const char    *kind;             // Of the result drawn, or NULL.
  const char   **bad;              // The arguments whose value was refused.
  int            n_bad;
} call_t;

static const char *spec_name (const mi_node *spec) { return ask_text(spec, "name"); }

static size_t length_of (const mi_node *list) { return list ? list->n : 0; }

static int is_bad (const call_t *c, const char *arg) {
  for (int k = 0; k < c->n_bad; k++) if (same(c->bad[k], arg)) return 1;
  return 0;
}

// The arguments without those that `drop` names.
static const mi_node *without (const mi_node *args, const mi_names_t *drop) {
  mi_node *out = mi_node_new(NULL, MI_T_LIST, args->n);
  size_t   n   = 0;
  for (size_t k = 0; k < args->n; k++) if (mi_names_find(drop, mi_data_name(args, (int) k)) < 0) mi_node_set(NULL, out, n++, mi_data_name(args, (int) k), args->v.list[k]);
  out->n = n;
  if (n) mi_node_attr(out, "names")->n = n;
  return out;
}


//======================================================
// The request itself.
//======================================================
static const mi_node *read_args (const mi_node *args, mi_findings_t *out) {
  static const char BAD[] = "bad_request";
  mi_node *none = mi_node_new(NULL, MI_T_LIST, 0);
  if (!args) return none;
  if (args->type != MI_T_LIST || mi_node_inherits(args, "data.frame")) {
    ask_problem(out, "args", "invalid", BAD, "`args` must be a named list.");
    return none;
  }
  const mi_node *names = mi_node_attr(args, "names");
  mi_node       *all   = mi_node_new(NULL, MI_T_LIST, args->n);
  mi_names_t     twice = { NULL, 0, 0 };
  size_t         n     = 0;
  int            unnamed = args->n && !names;
  for (size_t k = 0; names && k < args->n; k++) {
    const char *nm = names->v.s[k];
    if (!nm || !*nm) { unnamed = 1; continue; }
    if (n && ask_get(all, nm)) { mi_names_add(&twice, mi_text("`%s`", nm)); continue; }
    mi_node_set(NULL, all, n++, nm, args->v.list[k]);
  }
  all->n = n;
  if (n) mi_node_attr(all, "names")->n = n;
  if (unnamed) ask_problem(out, "args", "invalid", BAD, "Every element of `args` must be named.");
  if (twice.n) ask_problem(out, "args", "invalid", BAD, mi_text("`args` names %s more than once.", ask_joined(twice.s, twice.n, ", ")));
  return all;
}


//======================================================
// A plot: the kind of result, among the entry's `kinds`,
// that `kind` (a result, or its kinds) is drawn as.
//======================================================
static const char *plots_text (const char *const *plots, size_t n) {
  const char *all = "";
  for (size_t k = 0; k < n; k++) all = mi_text("%s%splot_%s()", all, k ? ", " : "", plots[k]);
  return all;
}

static const mi_schema_kind_t *drawn_as (const mi_node *chain) {
  for (size_t j = 0; j < chain->n; j++)
    for (const mi_schema_kind_t *k = MI_SCHEMA_KINDS; k->kind; k++) if (same(k->kind, chain->v.s[j])) return k;
  return NULL;
}

static int is_result (const mi_node *x) {
  const mi_node *info = x ? mi_node_attr(x, ".mieco") : NULL;
  return x && (mi_node_inherits(x, "mieco") || (info && info->type == MI_T_LIST));
}

static const mi_node *chain_of (const mi_node *kind) {   // mieco_kind(), or the kinds given.
  static const mi_node NO_KIND = { MI_T_STRING, 0, { NULL }, 0, NULL, NULL };
  const mi_node *x = is_result(kind) ? ask_get(mi_node_attr(kind, ".mieco"), "kind") : kind;
  return x && x->type == MI_T_STRING ? x : &NO_KIND;
}

static const char *plot_kind (const call_t *c, const mi_node *kind, mi_findings_t *out) {

  const mi_node *kinds = ask_get(c->entry, "kinds"), *chain = chain_of(kind), *have = NULL;
#define SAY(...) do { ask_problem(out, "kind", "invalid", "bad_kind", mi_text(__VA_ARGS__)); return NULL; } while (0)
  if (is_result(kind)) {
    static const mi_node NO_PLOTS = { MI_T_STRING, 0, { NULL }, 0, NULL, NULL };
    have = ask_get(mi_node_attr(kind, ".mieco"), "plots");
    if (!have || have->type != MI_T_STRING) have = &NO_PLOTS;
  }
  else {
    int ok = kind->type == MI_T_STRING && kind->n;
    for (size_t k = 0; ok && k < kind->n; k++) ok = kind->v.s[k] != NULL;
    if (!ok) SAY("`kind` must be a mieco result, or its kinds (attr(x, \".mieco\")$kind).");
  }
  const mi_schema_kind_t *k   = drawn_as(chain);
  const mi_node          *own = k ? ask_get(kinds, k->kind) : NULL;
  const char             *first = chain->n ? chain->v.s[0] : "";
  if (!own) {
    const char *plots = have ? plots_text(have->v.s, have->n) : "";
    for (int j = 0; !have && k && k->plots && mi_word(k->plots, j); j++) plots = mi_text("%s%splot_%s()", plots, j ? ", " : "", mi_word(k->plots, j));
    if (*plots) SAY("%s() cannot draw a result of kind \"%s\", whose plots are %s.", c->a.fn, first, plots);
    SAY("%s() cannot draw a result of kind \"%s\", which has no plot.", c->a.fn, first);
  }
  int split = ask_has(chain, "split");
  if (!have && !split && ask_true(own, "split_only")) SAY("%s() draws a result of kind \"%s\" only when it was made with `split`.", c->a.fn, first);
  if (!have && split && !ask_get(own, "split"))        SAY("%s() can't show a split result: take one level out with split_level().", c->a.fn);
  if (have && !ask_has(have, ask_text(c->entry, "plot"))) SAY("%s() cannot draw this result: its plots are %s.", c->a.fn, have->n ? plots_text(have->v.s, have->n) : "none");
  return k->kind;
#undef SAY
}

// Of a command that goes by the kind of a result and draws none (`mieco predict`): the kind,
// among the entry's `kinds`, that `kind` is.
static const char *model_kind (const call_t *c, const mi_node *kind, mi_findings_t *out) {
  const mi_node *kinds = ask_get(c->entry, "kinds"), *chain = chain_of(kind);
  const char    *arg   = spec_name(ask_get(c->entry, "params")->v.list[0]), *all = "";
  int            split = ask_has(chain, "split");
  for (size_t k = 0; k < chain->n && !split; k++) if (chain->v.s[k] && ask_get(kinds, chain->v.s[k])) return chain->v.s[k];
  if (split) {
    ask_problem(out, arg, "invalid", "bad_kind", mi_text("%s is the result of a call with `split`, a model for each level: fit the level's samples alone.", ask_arg(&c->a.words, arg)));
    return NULL;
  }
  for (size_t k = 0; k < kinds->n; k++) all = mi_text("%s%s%s()", all, !k ? "" : k + 1 < kinds->n ? ", " : " and ", mi_data_name(kinds, (int) k));
  const char *what = chain->n && chain->v.s[0] ? mi_text(" (it is of kind \"%s\")", chain->v.s[0]) : "";
  ask_problem(out, arg, "invalid", "bad_kind", mi_text("%s is not a fitted model%s: %s() is for the results of %s.", ask_arg(&c->a.words, arg), what, c->a.fn, all));
  return NULL;
}

// A table of a result, or NULL when it has none (or is damaged).
typedef struct { const mi_node *x; const char *part; mi_node *out; } table_t;
static void run_table (void *arg) { table_t *t = (table_t *) arg; t->out = mi_result_frame(t->x, t->part); }
static const mi_node *table_of (const mi_node *x, const char *part) {
  table_t      t   = { x, part, NULL };
  mi_outcome_t how;
  mi_pool     *was = mi_result_pool_swap(NULL);
  int          ok  = mi_try(run_table, &t, &how) == MI_OK;
  mi_result_pool_swap(was);
  return ok ? t.out : NULL;
}

// The choices, in the result `x` drawn, of an argument whose spec says where they are: 0 when it
// doesn't.
static int choices_in (const mi_node *spec, const mi_node *x, mi_names_t *out) {
  const mi_node *in = ask_get(spec, "choices_in"), *not = ask_get(spec, "choices_not"), *attr = ask_get(spec, "choices_attr");
  mi_names_t     none = { NULL, 0, 0 };
  *out = none;
  if (attr) {
    const mi_node *own = mi_node_attr(x, ask_one(attr)), *names = own ? mi_node_attr(own, "names") : NULL;
    for (size_t k = 0; names && k < names->n; k++) mi_names_add(out, names->v.s[k]);
    return 1;
  }
  if (!in && !not) return 0;
  const mi_node *tab = table_of(x, ask_text(spec, "choices_part")), *names = tab ? mi_node_attr(tab, "names") : NULL;
  if (not) {
    for (size_t k = 0; names && k < names->n; k++) if (!ask_has(not, names->v.s[k])) mi_names_add(out, names->v.s[k]);
    return 1;
  }
  double         at;
  const mi_node *col = !tab ? NULL : ask_one(in) ? mi_node_get(tab, ask_one(in)) : mi_one_number(in, &at) && at >= 1 && at <= (double) tab->n ? tab->v.list[(size_t) at - 1] : NULL;
  for (size_t k = 0; col && mi_is_atomic(col) && k < col->n && out->n < 2; k++) if (!mi_is_missing(col, k)) mi_names_add(out, mi_labels(col)[k]);
  return 1;
}


//======================================================
// The state of the arguments: resolve_params().
//======================================================
static const char *of_design (const char *fn, const char *arg, const mi_node *row) {
  if (!row || !ask_has_design(fn) || !ask_among(arg, "groups given formula")) return NULL;
  const char *name = ask_text(row, "name"), *design = ask_text(row, "design");
  if (same(design, "none")) return mi_text("%s has no model of the samples.", name);
  if (same(design, "groups") && (same(arg, "given") || (same(arg, "formula") && !same(fn, "alpha_test") && !same(fn, "da_test"))))
    return mi_text("%s compares the samples by one variable, with no covariates.", name);
  return NULL;
}

// Why an argument has no effect, or NULL when it has: param_activity().
static const char *inactive (const state_t *s, const char *fn, const char *arg, const mi_node *spec) {
  const char *why = of_design(fn, arg, s->row);
  if (why) return why;
  const mi_node *when = ask_get(spec, "when");
  why = "";
  for (size_t k = 0; when && k < when->n; k++) {
    const mi_node *w = when->v.list[k];
    if (!rule_holds(s, w, state_value(s, ask_text(w, "param")))) why = mi_text("%s%s%s", why, *why ? " and " : "", rule_text(s, w));
  }
  return *why ? mi_text("Only used when %s.", why) : NULL;
}

// The columns that a `formula` not given stands for (its spec's `default_columns`), as far as the
// data say, and why the others are left out, each on its own; NULL when it is no such formula, or the
// columns aren't known: resolve_columns().
static mi_node *default_columns (const state_t *s, const mi_node *rule) {
  static const char *const LEFT_OUT[] = { "no values", "one value", "fewer than 2 samples per category" };
  const info_t *info = &s->a->info;
  if (is_null(rule) || !info->has_columns) return NULL;
  if (!info->names) return mi_list(2, "columns", NULL, "left_out", mi_node_new(NULL, MI_T_LIST, 0));   // (`list()`, of no columns.)
  const mi_node *used = ask_text(rule, "except") ? state_value(s, ask_text(rule, "except")) : NULL;
  int            numeric = same(ask_text(rule, "class"), "numeric"), n = 0, m = 0;
  const char   **keep = (const char **) mi_alloc((size_t) info->n_columns + 1, sizeof(char *));
  mi_node       *out  = mi_node_new(NULL, MI_T_LIST, (size_t) info->n_columns);
  mi_node_set_attr(NULL, out, "names", mi_node_new(NULL, MI_T_STRING, (size_t) info->n_columns));
  for (int k = 0; k < info->n_columns; k++) {
    const facts_t *f = ask_column(info, info->names[k]);
    if (ask_has(used, info->names[k]) || (numeric && f->cls != OF_NUMBERS)) continue;
    double      levels = f->cls == OF_NUMBERS ? f->n_distinct : f->size ? 0 : f->n_levels, all = 0;
    for (int l = 0; f->size && l < f->n_levels; l++) { all += f->size[l]; levels += f->cls != OF_NUMBERS && f->size[l] > 0; }
    if (f->cls != OF_NUMBERS && f->n_levels < 0) levels = 0;
    const char *why = levels < 0 ? NULL : levels < 2 ? LEFT_OUT[(int) levels] : f->cls != OF_NUMBERS && f->size && few_per_level(levels, all) ? LEFT_OUT[2] : NULL;
    if (!why) keep[n++] = info->names[k];
    else mi_node_set(NULL, out, (size_t) m++, info->names[k], mi_node_string(NULL, why));
  }
  out->n = mi_node_attr(out, "names")->n = (size_t) m;
  return mi_list(2, "columns", mi_node_copy(NULL, ask_words(keep, n)), "left_out", out);
}

static mi_node *resolve_params (const call_t *c, const state_t *s, const mi_node *method_rules, const mi_node *result) {

  const specs_t *all = &c->all;
  const char   **why = (const char **) mi_alloc((size_t) all->n + 1, sizeof(char *));
  char          *need = (char *) mi_alloc((size_t) all->n + 1, 1);
#define PLACE(arg, k) for (int k = 0; k < all->n; k++) if (same(all->name[k], arg))
  for (int k = 0; k < all->n; k++) {
    why[k]  = inactive(s, c->wrapper, all->name[k], all->spec[k]);
    need[k] = (char) ask_true(all->spec[k], "required");
  }

  // Required now: by the schema; by a rule that applies; one of a set that a rule wants one of, when
  // none is set (the first that has an effect); `groups` for a method that needs it.
  const mi_node *rules[4] = { c->rules[0], c->rules[1], c->rules[2], method_rules };
  for (int j = 0; j < 4; j++) for (size_t r = 0; r < length_of(rules[j]); r++) {
    const mi_node *rule = rules[j]->v.list[r], *x = ask_get(rule, "requires");
    if (!rule_whens(s, rule)) continue;
    for (size_t e = 0; x && e < x->n; e++) {
      const char *arg = x->type == MI_T_STRING ? x->v.s[e] : ask_one(x->v.list[e]);
      if (arg) PLACE(arg, k) need[k] = 1;
    }
    for (int exactly = 1; exactly >= 0; exactly--) {
      const char *live = NULL;
      int         some = 0;
      x = ask_get(rule, exactly ? "one_of" : "any_of");
      for (size_t e = 0; x && e < x->n; e++) {
        const char *arg = x->type == MI_T_STRING ? x->v.s[e] : ask_one(x->v.list[e]);
        if (!arg) continue;
        some |= state_r_only(s, arg) || state_set(s, arg);
        if (!live && state_offer(s, arg)) PLACE(arg, k) if (!why[k] && !same(ask_text(all->spec[k], "type"), "dots")) live = arg;
      }
      if (!some && live) PLACE(live, k) need[k] = 1;
    }
  }
  const char *design = s->row && ask_has_design(c->wrapper) ? ask_text(s->row, "design") : NULL;
  if ((same(design, "groups") || same(design, "model")) && !state_given(s, "groups") &&
      (!state_given(s, "formula") || ask_covariates(c->wrapper, ask_text(s->row, "id")))) PLACE("groups", k) need[k] = 1;

  // Forbidden by a rule that applies: no effect.
  for (int j = 0; j < 4; j++) for (size_t r = 0; r < length_of(rules[j]); r++) {
    const mi_node *rule = rules[j]->v.list[r], *x = ask_get(rule, "forbids"), *when = ask_get(rule, "when");
    if (!length_of(when) || !x || !rule_whens(s, rule)) continue;
    for (size_t e = 0; e < x->n; e++) {
      const char *arg = x->type == MI_T_STRING ? x->v.s[e] : ask_one(x->v.list[e]);
      if (arg) PLACE(arg, k) if (!why[k]) why[k] = mi_text("Can't be given when %s.", rule_when(s, when, NULL));
    }
  }

  mi_node *out = mi_node_new(NULL, MI_T_LIST, (size_t) all->n), *names = mi_node_new(NULL, MI_T_STRING, (size_t) all->n);
  size_t   n   = 0;
  for (int k = 0; k < all->n; k++) {
    const mi_node *spec = all->spec[k];
    if (same(ask_text(spec, "type"), "dots")) continue;
    // A plot's argument whose choices are in the result drawn: nothing to choose when it holds one, or none.
    mi_names_t in;
    if (result && !why[k] && ask_spec(&c->specs, all->name[k]) && choices_in(spec, result, &in) && in.n < 2) {
      const char *what = ask_text(spec, "choices_in") ? ask_text(spec, "choices_in") : all->name[k];
      why[k] = in.n ? mi_text("The result has one %s, \"%s\": there is nothing to choose.", what, in.s[0]) : mi_text("The result has no %s: there is nothing to choose.", what);
    }
    mi_node *cols = state_value(s, all->name[k]) ? NULL : default_columns(s, ask_get(spec, "default_columns"));
    mi_node *x    = mi_node_new(NULL, MI_T_LIST, cols ? 6 : 5);
    const mi_node *dflt = ask_get(spec, "default");
    mi_node_set(NULL, x, 0, "active",   mi_node_logical(NULL, !why[k]));
    mi_node_set(NULL, x, 1, "why",      why[k] ? mi_node_string(NULL, why[k]) : mi_node_null(NULL));
    mi_node_set(NULL, x, 2, "required", mi_node_logical(NULL, need[k]));
    mi_node_set(NULL, x, 3, "default",  dflt ? (mi_node *) dflt : mi_node_null(NULL));
    mi_node_set(NULL, x, 4, "r_only",   mi_node_logical(NULL, ask_true(spec, "r_only")));
    if (cols) mi_node_set(NULL, x, 5, "default_columns", cols);
    names->v.s[n]    = all->name[k];
    out->v.list[n++] = x;
  }
  out->n = names->n = n;
  if (all->n) mi_node_set_attr(NULL, out, "names", names);
  return out;
#undef PLACE
}


//======================================================
// For each argument whose choices are a registry's, and
// each other `choice` argument that a rule names, by
// choice: why the data or the other arguments rule the
// choice out, or NULL: resolve_choices(). That is the
// first problem the choice would have that is about the
// data, or that a rule naming the argument raises against
// it (a rule that refuses the choice, or that the choice
// sets off: `transform = "log"` with `norm = "clr"`).
//======================================================
static mi_node *resolve_choices (call_t *c, const state_t *s, const mi_node *checked, const mi_node *method_rules) {

  const specs_t *all  = &c->all;
  mi_node       *out  = mi_node_new(NULL, MI_T_LIST, (size_t) all->n);
  size_t         n    = 0;
  const mi_node *rules[3] = { c->rules[0], c->rules[1], method_rules };
  mi_findings_t  found = { NULL, 0, 0 };

  for (int k = 0; k < all->n; k++) {
    const char    *arg  = all->name[k];
    const mi_node *spec = all->spec[k], *choices = ask_get(spec, "choices");
    int            reg  = ask_get(spec, "from") != NULL, named = 0;
    if (ask_true(spec, "r_only")) continue;
    for (int j = 0; j < 3 && !reg && !named; j++) for (size_t r = 0; r < length_of(rules[j]) && !named; r++) named = rule_names(rules[j]->v.list[r], arg);
    if (!reg && !(same(ask_text(spec, "type"), "choice") && length_of(choices) && named)) continue;

    // (The candidate replaces a value that may have been refused.)
    const char **skip = (const char **) mi_alloc((size_t) c->n_bad + 1, sizeof(char *));
    int          n_skip = 0;
    for (int b = 0; b < c->n_bad; b++) if (!same(c->bad[b], arg)) skip[n_skip++] = c->bad[b];

    mi_node *res = mi_node_new(NULL, MI_T_LIST, choices->n), *ids = mi_node_new(NULL, MI_T_STRING, choices->n);
    for (size_t i = 0; i < choices->n; i++) {
      const mi_node *ch = reg ? choices->v.list[i] : NULL;
      ids->v.s[i] = reg ? ask_text(ch, "id") : ask_strings(choices)[i];
      const mi_node *value = reg ? ask_word(ids->v.s[i]) : choices->type == MI_T_STRING ? mi_node_wrap(NULL, MI_T_STRING, choices->v.s + i, 1)
                           : choices->type == MI_T_DOUBLE ? mi_node_wrap(NULL, MI_T_DOUBLE, choices->v.d + i, 1) : mi_node_wrap(NULL, choices->type, choices->v.i + i, 1);
      int            candidate = same(arg, c->selector);
      const mi_node *own_rules = method_rules;
      specs_t        specs     = { NULL, NULL, 0, 0 };
      state_t        st        = *s;
      mi_node       *args      = mi_node_new(NULL, MI_T_LIST, checked->n + 1);
      size_t         m         = 0;
      if (candidate) {
        // The candidate method, with the arguments that it shares.
        const char    *fn   = ask_text(ch, "fn");
        const mi_node *own  = ask_get(mi_schema_entry(c->a.s, fn), "params");
        for (int j = 0; j < c->specs.n; j++) ask_put(&specs, c->specs.name[j], c->specs.spec[j]);
        for (size_t j = 0; j < length_of(own); j++) {
          const char *nm = spec_name(own->v.list[j]);
          if (!ask_spec(&c->specs, nm) && !ask_is_own(&c->a, c->wrapper, fn, nm) && same(ask_wrapper_name(c->wrapper, ch, nm), nm)) ask_put(&specs, nm, own->v.list[j]);
        }
        for (size_t j = 0; j < checked->n; j++) {
          const char *nm = mi_data_name(checked, (int) j);
          int         has = ask_spec(&c->specs, nm) != NULL;
          for (size_t q = 0; q < length_of(own) && !has; q++) has = same(spec_name(own->v.list[q]), nm);
          if (has && !same(nm, arg)) mi_node_set(NULL, args, m++, nm, checked->v.list[j]);
        }
        st.specs  = &specs;
        st.row    = ch;
        own_rules = ask_method_rules(&c->a, c->wrapper, ch);
      }
      else for (size_t j = 0; j < checked->n; j++) if (!same(mi_data_name(checked, (int) j), arg)) mi_node_set(NULL, args, m++, mi_data_name(checked, (int) j), checked->v.list[j]);
      mi_node_set(NULL, args, m++, arg, (mi_node *) value);
      args->n = mi_node_attr(args, "names")->n = m;
      st.args = args;

      const char *why = NULL;
      found.n = 0;
      if (reg) {
        needs_unmet(&st, ask_get(ch, "needs"), NULL, "", &found);
        if (found.n) why = found.all[0].message;
      }
      for (int j = 0; j < 3 && !why; j++) {
        const mi_node *rr = j < 2 ? rules[j] : own_rules;
        for (size_t r = 0; r < length_of(rr) && !why; r++) {
          const mi_node *rule = rr->v.list[r];
          if (!(j == 2 && candidate) && !rule_names(rule, arg)) continue;
          int on_when = rule_when_names(rule, arg);
          found.n = 0;
          rule_problems(&st, rule, skip, n_skip, &found);
          for (int p = 0; p < found.n && !why; p++)
            if (same(found.all[p].type, "data") || (same(found.all[p].type, "invalid") && (same(found.all[p].arg, arg) || on_when))) why = found.all[p].message;
        }
      }
      res->v.list[i] = why ? mi_node_string(NULL, why) : mi_node_null(NULL);
    }
    mi_node_set_attr(NULL, res, "names", ids);
    mi_node_set(NULL, out, n++, arg, res);
  }
  out->n = n;
  if (n) mi_node_attr(out, "names")->n = n;
  return out;
}


//======================================================
// All of it: schema_resolve_().
//======================================================

// The method that `id` names, and its own arguments. (A setting that da_sensitivity()
// varies, `vary`, takes several values, NA among them for the base run's, or TRUE.)
static void take_method (call_t *c, const char *from, const char *id, const mi_node *dots) {
  c->row    = mi_schema_row(c->a.s, from, id);
  c->method = ask_text(c->row, "fn");
  const mi_node *own = ask_get(mi_schema_entry(c->a.s, c->method), "params"), *settings = ask_get(c->row, "settings");
  for (size_t k = 0; k < length_of(own); k++) {
    const mi_node *spec = own->v.list[k];
    const char    *nm   = spec_name(spec);
    if (ask_spec(&c->specs, nm) || ask_is_own(&c->a, c->wrapper, c->method, nm) || !same(ask_wrapper_name(c->wrapper, c->row, nm), nm)) continue;
    if (ask_true(dots, "vary") && ask_has(settings, nm)) {
      const mi_node *names = mi_node_attr(spec, "names"), *forms = ask_get(spec, "forms");
      const char    *type  = ask_text(spec, "type");
      mi_node       *x     = mi_node_new(NULL, MI_T_LIST, spec->n + 2);
      mi_names_t     all   = { NULL, 0, 0 };
      size_t         n     = 0;
      mi_names_add(&all, type);
      for (size_t f = 0; f < length_of(forms); f++) mi_names_add(&all, forms->v.s[f]);
      mi_names_add(&all, "logical");
      for (size_t f = 0; f < spec->n; f++) if (!same(names->v.s[f], "max_n") && !same(names->v.s[f], "forms")) mi_node_set(NULL, x, n++, names->v.s[f], spec->v.list[f]);
      mi_node_set(NULL, x, n++, "forms", (mi_node *) ask_words(all.s, all.n));
      mi_node_set(NULL, x, n++, "vary", mi_node_logical(NULL, 1));
      x->n = mi_node_attr(x, "names")->n = n;
      spec = x;
    }
    ask_put(&c->more, nm, spec);
  }
}

// The arguments of a plot of the kind `k`, and of a split result.
static void put_kind (call_t *c, const mi_node *k, int split) {
  const mi_node *args = ask_get(k, "args"), *more = split ? ask_get(ask_get(k, "split"), "args") : NULL;
  for (size_t j = 0; j < length_of(args); j++) {
    const char *nm = spec_name(args->v.list[j]);
    if (!ask_spec(&c->specs, nm) && !same(nm, "...")) ask_put(&c->specs, nm, args->v.list[j]);
  }
  for (size_t j = 0; j < length_of(more); j++) ask_put(&c->specs, spec_name(more->v.list[j]), more->v.list[j]);
}

// The argument `spec` of another function as `...` takes it: with the default that it has there
// (`own`: the `...`'s), where that is another.
static const mi_node *with_default (const mi_node *spec, const mi_node *own) {
  const mi_node *x = ask_get(own, spec_name(spec));
  if (!x) return spec;
  mi_node *out = mi_node_new(NULL, MI_T_LIST, spec->n);
  for (size_t k = 0; k < spec->n; k++) mi_node_set(NULL, out, k, mi_data_name(spec, (int) k), same(mi_data_name(spec, (int) k), "default") ? (mi_node *) x : spec->v.list[k]);
  return out;
}

// The function's own arguments, and those of another that its `...` takes too (`via`): of a
// wrapper (da_sensitivity()'s base run is da_test()'s), those after its selector; else those that
// `choices` names (feature_volatility()'s settings of random_forest()).
static const mi_node *put_own (call_t *c) {
  const mi_node *params = ask_get(c->entry, "params");
  for (size_t k = 0; k < length_of(params); k++) ask_put(&c->specs, spec_name(params->v.list[k]), params->v.list[k]);
  const mi_node *dots = ask_spec(&c->specs, "...");
  const char    *via  = ask_text(dots, "via");
  const mi_node *some = ask_get(dots, "choices");
  c->wrapper = via && !some ? via : c->a.fn;
  c->rules[0] = ask_get(c->entry, "rules");
  if (via && some) {
    const mi_node *own = ask_get(mi_schema_entry(c->a.s, via), "params"), *dflt = ask_get(dots, "default");
    for (size_t k = 0; k < own->n; k++) if (ask_has(some, spec_name(own->v.list[k]))) ask_put(&c->specs, spec_name(own->v.list[k]), with_default(own->v.list[k], dflt));
  }
  else if (via) {
    const mi_node *e = mi_schema_entry(c->a.s, via), *own = ask_get(e, "params");
    const char    *sel = NULL;
    int            after = 0;
    for (size_t k = 0; k < own->n; k++) if (same(spec_name(own->v.list[k]), "...")) sel = ask_text(own->v.list[k], "to");
    for (size_t k = 0; k < own->n; k++) {
      const char *nm = spec_name(own->v.list[k]);
      if (after && !same(nm, "...") && !ask_spec(&c->specs, nm)) ask_put(&c->specs, nm, own->v.list[k]);
      after |= same(nm, sel);
    }
    c->rules[1] = ask_get(e, "rules");
  }
  const char *to = ask_text(dots, "to");
  if (to && ask_get(ask_spec(&c->specs, to), "from")) c->selector = to;
  return dots;
}

// The arguments with those that the study's keys stand for (study_keys.h), but for what the
// caller will give itself: `keyed`, their keys' words by name; `lacks`, what the problem of
// another that is missing is to add. Both lists, or NULL.
static const mi_node *with_keys (const call_t *c, const mi_node *args, int said, const mi_node **keyed, const mi_node **lacks) {
  const char    *column[MI_N_ROLES];
  const mi_node *own = c->a.supplies, *none;
  size_t         m = length_of(own), n = args->n;
  mi_node       *all = mi_node_new(NULL, MI_T_LIST, n + m), *words = NULL;
  mi_names_t     drop = { NULL, 0, 0 };
  for (size_t k = 0; k < n; k++) mi_node_set(NULL, all, k, mi_data_name(args, (int) k), args->v.list[k]);
  for (size_t k = 0; k < m; k++) { mi_node_set(NULL, all, n + k, own->v.s[k], mi_node_null(NULL)); mi_names_add(&drop, own->v.s[k]); }
  mi_key_columns(c->a.info.keys, column);
  const mi_node *filled = mi_key_fill(c->a.fn, all, column, said);
  if ((none = mi_node_attr(filled, ".no_keys")) != NULL) {
    mi_node *x = mi_node_new(NULL, MI_T_LIST, none->n);
    for (size_t k = 0; k < none->n; k++) mi_node_set(NULL, x, k, mi_node_attr(none, "names")->v.s[k], mi_string(none->v.s[k]));
    *lacks = x;
  }
  if (!mi_key_marks(filled, NULL, &words)) return args;
  mi_node *x = mi_node_new(NULL, MI_T_LIST, words->n), *out = (mi_node *) without(filled, &drop);
  for (size_t k = 0; k < words->n; k++) mi_node_set(NULL, x, k, mi_node_attr(words, "names")->v.s[k], mi_string(words->v.s[k]));
  // (Their values bare, as a caller gives them.)
  for (size_t k = 0; k < out->n; k++) if (ask_get(x, mi_data_name(out, (int) k))) out->v.list[k] = mi_node_string(NULL, out->v.list[k]->v.s[0]);
  *keyed = x;
  return out;
}

// The rules of da_sensitivity()'s method without those that let only one of two settings be
// given, where a setting of the two is varied: each run then has one of them alone.
static const mi_node *varied_rules (const call_t *c, const mi_node *rules, const mi_node *args) {
  const mi_node *settings = ask_get(c->row, "settings");
  mi_node       *out      = mi_node_new(NULL, MI_T_LIST, length_of(rules));
  size_t         n        = 0;
  for (size_t r = 0; r < length_of(rules); r++) {
    const mi_node *rule = rules->v.list[r], *when = ask_get(rule, "when"), *not_with = ask_get(rule, "forbids");
    const char    *two[2] = { length_of(when) == 1 && when->type == MI_T_LIST ? ask_text(when->v.list[0], "param") : NULL, ask_one(not_with) };
    int            varied = 0, settings_both = two[0] && two[1] && ask_has(settings, two[0]) && ask_has(settings, two[1]);
    for (int k = 0; k < 2 && settings_both; k++) {
      const mi_node *v = ask_get(args, two[k]);
      varied |= v && (v->n > 1 || (v->type == MI_T_LOGICAL && v->n == 1 && v->v.i[0] == 1));
    }
    if (!varied) out->v.list[n++] = (mi_node *) rule;
  }
  out->n = n;
  return out;
}

static void no_argument (call_t *c, const char *arg, const char *where, mi_findings_t *out) {
  ask_problem(out, arg, "invalid", "unknown_argument", mi_text("`%s()` has no argument %s%s.", c->a.fn, ask_arg(&c->a.words, arg), where));
}

void mi_schema_resolve (const mi_request_t *q, int full, mi_answer_t *ans) {

  call_t         c;
  mi_findings_t *out = &ans->problems;
  mi_finding_t   bad;
  memset(ans, 0, sizeof *ans);
  memset(&c,  0, sizeof c);
  if (!q->fn) mi_input_error("fn", NULL, "`fn` must be the name of a function.");
  c.a.s   = mi_schema_open(NULL);
  c.a.fn  = q->fn;
  c.entry = q->entry ? q->entry : mi_schema_entry(c.a.s, q->fn);
  if (!c.entry) mi_input_error("fn", NULL, "`%s` is not a function that mieco_schema() describes: see `names(mieco_schema())`.", q->fn);
  ask_labels(q->labels);
  c.a.words.labels = is_null(q->labels) ? NULL : q->labels;

  // The request itself.
  const mi_node *args  = read_args(q->args, out), *keyed = NULL, *lacks = NULL, *kind = is_null(q->kind) ? NULL : q->kind;
  const mi_node *dots  = put_own(&c), *plot = ask_get(c.entry, "plot"), *kinds = ask_get(c.entry, "kinds");
  c.a.words.specs = c.specs;
  const char    *why   = ask_data(q->data, &c.a.info);
  if (why) ask_problem(out, "data", "invalid", "bad_data", why);
  if (!is_null(q->supplies)) {
    c.a.supplies = q->supplies;
    int ok = q->supplies->type == MI_T_STRING;
    for (size_t k = 0; ok && k < q->supplies->n; k++) ok = q->supplies->v.s[k] != NULL;
    if (!ok) {
      ask_problem(out, "supplies", "invalid", "bad_request", "`supplies` must name the arguments that the caller will give itself, such as \"counts\".");
      c.a.supplies = NULL;
    }
  }
  if (!why && c.a.info.keys) args = with_keys(&c, args, q->key_defaults, &keyed, &lacks);
  if (kind && !kinds) {
    ask_problem(out, "kind", "invalid", "bad_kind", "`kind` is only for the functions that draw results, such as plot_scatter().");
    kind = NULL;
  }

  // A plot: the arguments of the kind of result drawn; without a kind, of any kind that
  // the plot draws (`either`: a list of the specs that each of these can have). And so of a
  // model that predicts.
  mi_names_t drop = { NULL, 0, 0 };
  specs_t    either = { NULL, NULL, 0, 0 };
  int        result = is_result(kind);
  if (kinds) {
    if (kind && (c.kind = plot ? plot_kind(&c, kind, out) : model_kind(&c, kind, out)) != NULL) {
      put_kind(&c, ask_get(kinds, c.kind), ask_has(chain_of(kind), "split"));
      c.rules[2] = ask_get(ask_get(kinds, c.kind), "rules");
    }
    else if (!kind) for (size_t j = 0; j < length_of(kinds); j++) for (int split = 0; split < 2; split++) {
      const mi_node *own = ask_get(split ? ask_get(kinds->v.list[j], "split") : kinds->v.list[j], "args");
      for (size_t i = 0; i < length_of(own); i++) {
        const char *nm = spec_name(own->v.list[i]);
        if (!ask_get(args, nm) || ask_spec(&c.specs, nm)) continue;
        mi_node *all = (mi_node *) ask_spec(&either, nm);
        if (!all) {
          all = mi_node_new(NULL, MI_T_LIST, 2 * length_of(kinds));
          all->n = 0;
          ask_put(&either, nm, all);
        }
        all->v.list[all->n++] = own->v.list[i];
      }
    }
    for (int k = 0; k < either.n; k++) ask_put(&c.specs, either.name[k], either.spec[k]->v.list[0]);
    for (size_t k = 0; k < length_of(args); k++) {
      const char *nm = mi_data_name(args, (int) k);
      if (ask_spec(&c.specs, nm)) continue;
      mi_names_add(&drop, nm);
      // (With a kind that can't be drawn, its problem says it all.)
      if (!kind || c.kind) no_argument(&c, nm, c.kind ? mi_text(" for a result of kind \"%s\"", c.kind) : " for any kind of result", out);
    }
    args = without(args, &drop);
  }

  // The panels' arguments of a function that draws them itself.
  const mi_node *panels = ask_get(ask_get(c.entry, "split"), "args");
  for (size_t k = 0; k < length_of(panels); k++) ask_put(&c.specs, spec_name(panels->v.list[k]), panels->v.list[k]);

  // A wrapper whose `...` goes to the method chosen: that method's arguments, and its
  // registry row.
  c.a.args        = args;
  c.a.words.specs = c.specs;
  int unknown = 0;
  for (size_t k = 0; k < length_of(args); k++) unknown += !ask_spec(&c.specs, mi_data_name(args, (int) k));
  drop.n = 0;
  if (c.selector) {
    const mi_node *spec = ask_spec(&c.specs, c.selector), *v = ask_get(args, c.selector);
    if (!v) v = ask_get(spec, "default");
    const mi_node *id = is_null(v) ? NULL : ask_value(&c.a, c.selector, spec, v, &bad);
    if (!is_null(v) && !id) {
      // Arguments of a method that isn't known can't be checked.
      if (unknown) mi_finding_add(out, &bad);
      for (size_t k = 0; k < length_of(args); k++) if (!ask_spec(&c.specs, mi_data_name(args, (int) k))) mi_names_add(&drop, mi_data_name(args, (int) k));
    }
    else if (ask_one(id)) take_method(&c, ask_text(spec, "from"), ask_one(id), dots);
    args = without(args, &drop);
  }
  drop.n = 0;
  for (size_t k = 0; k < length_of(args); k++) {
    const char *nm = mi_data_name(args, (int) k);
    if (ask_spec(&c.specs, nm)) continue;
    const mi_node *spec = ask_spec(&c.more, nm);
    if (spec) { ask_put(&c.specs, nm, spec); continue; }
    no_argument(&c, nm, "", out);
    mi_names_add(&drop, nm);
  }
  args = without(args, &drop);
  for (int k = 0; k < c.specs.n; k++) ask_put(&c.all, c.specs.name[k], c.specs.spec[k]);
  for (int k = 0; k < c.more.n; k++) if (!ask_spec(&c.specs, c.more.name[k])) ask_put(&c.all, c.more.name[k], c.more.spec[k]);
  c.a.words.specs = c.all;

  // Those that only R can give, and those that must be given.
  const char *r_only = "", *first = NULL;
  drop.n = 0;
  for (size_t k = 0; k < length_of(args); k++) {
    const char *nm = mi_data_name(args, (int) k);
    if (!ask_true(ask_spec(&c.specs, nm), "r_only")) continue;
    r_only = mi_text("%s%s%s", r_only, first ? ", " : "", ask_arg(&c.a.words, nm));
    if (!first) first = nm;
    mi_names_add(&drop, nm);
  }
  if (first) ask_problem(out, first, "invalid", "r_only", mi_text("%s can only be given by an R caller.", r_only));
  args = without(args, &drop);
  for (int k = 0; k < c.all.n; k++) {
    const char *nm = c.all.name[k];
    if (!ask_true(c.all.spec[k], "required") || ask_true(c.all.spec[k], "r_only") || ask_get(args, nm) || ask_spec(&either, nm) || ask_has(c.a.supplies, nm)) continue;
    const char *more = ask_text(lacks, nm);
    ask_problem(out, nm, "missing", "missing", mi_text("`%s()` needs %s.%s%s", ask_spec(&c.specs, nm) ? c.a.fn : c.method, ask_arg(&c.a.words, nm), more ? " " : "", more ? more : ""));
  }

  // Each value, as the function would read it.
  mi_node *checked = mi_node_new(NULL, MI_T_LIST, length_of(args));
  size_t   n       = 0;
  c.a.args      = args;
  c.bad         = (const char **) mi_alloc(length_of(args) + 1, sizeof(char *));
  ans->as_given = (const char **) mi_alloc(length_of(args) + 1, sizeof(char *));
  for (size_t k = 0; k < length_of(args); k++) {
    const char    *nm     = mi_data_name(args, (int) k);
    const mi_node *others = ask_spec(&either, nm), *v = NULL;
    mi_finding_t   why_not;
    for (size_t j = 0; !v && j < (others ? others->n : 1); j++) {
      v = ask_value(&c.a, nm, others ? others->v.list[j] : ask_spec(&c.specs, nm), args->v.list[k], &why_not);
      if (!v && !j) bad = why_not;
    }
    if (v) {
      // (One that a key gave is nothing that the caller has.)
      ans->as_given[n] = !ask_text(keyed, nm) && (v == args->v.list[k] || (is_null(v) && is_null(args->v.list[k]))) ? nm : NULL;
      mi_node_set(NULL, checked, n++, nm, (mi_node *) v);
      continue;
    }
    int said = 0;
    for (int j = 0; j < out->n; j++) said |= same(out->all[j].arg, nm) && same(out->all[j].message, bad.message);
    if (!said) mi_finding_add(out, &bad);
    c.bad[c.n_bad++] = nm;
  }
  checked->n = n;
  if (n) mi_node_attr(checked, "names")->n = n;

  // The rules, the wrapper's design, the split, the method's rules, and the needs.
  state_t        s     = { &c.a, &c.all, checked, c.row, c.wrapper };
  const mi_node *split = ask_get(c.entry, "split"), *own = c.row ? ask_method_rules(&c.a, c.wrapper, c.row) : NULL;
  if (own && ask_true(dots, "vary")) own = varied_rules(&c, own, checked);
  for (int j = 0; j < 3; j++) for (size_t r = 0; r < length_of(c.rules[j]); r++) rule_problems(&s, c.rules[j]->v.list[r], c.bad, c.n_bad, out);
  design_problems(&s, c.wrapper, c.selector, out);
  if (split && !is_bad(&c, "split")) split_problems(&s, out);
  // (Not when it is refused already, nor before a wrapper's method is known.)
  double   columns;
  int      refused = !split || !ask_number(split, "max_columns", &columns) || !(columns > 0) || (c.selector && !c.method);
  mi_node *note = NULL;
  for (int k = 0; k < out->n && !refused; k++) refused = same(out->all[k].arg, "split");
  if (!refused) note = split_outlook(&s, c.method ? c.method : c.a.fn, out);
  for (size_t r = 0; r < length_of(own); r++) rule_problems(&s, own->v.list[r], c.bad, c.n_bad, out);
  needs_unmet(&s, ask_get(c.entry, "needs"), NULL, "", out);
  for (int k = 0; k < c.specs.n; k++) {
    const char    *nm   = c.specs.name[k];
    const mi_node *spec = c.specs.spec[k], *v;
    const char    *from = ask_text(spec, "from"), *id;
    if (!from || ask_true(spec, "r_only") || !(v = state_value(&s, nm)) || !(id = ask_one(v))) continue;
    const mi_node *needs = ask_get(mi_schema_row(c.a.s, from, id), "needs");
    if (!needs) continue;
    needs_unmet(&s, needs, nm, c.a.words.labels ? mi_text("%s %s: ", ask_arg(&c.a.words, nm), ask_choice(&c.a.words, nm, v, 0))
                                                : mi_text("`%s = \"%s\"`: ", nm, id), out);
  }

  ans->method = c.method;
  ans->args   = checked;
  size_t n_keyed = length_of(keyed), m = 0;
  ans->notes  = mi_node_new(NULL, MI_T_LIST, n_keyed + (note ? 1 : 0));
  for (size_t k = 0; k < n_keyed; k++) {
    const char *nm = mi_data_name(keyed, (int) k), *column = ask_text(checked, nm);
    if (!column) continue;   // (Refused.)
    ans->notes->v.list[m++] = mi_list(2, "arg", ask_word(nm), "message", ask_word(mi_text("%s.", mi_key_text(c.method ? c.method : c.a.fn, nm, column, ask_text(keyed, nm)))));
  }
  if (note) ans->notes->v.list[m++] = note;
  ans->notes->n = m;
  if (!full) return;
  ans->params  = resolve_params(&c, &s, own, c.kind && result ? kind : NULL);
  ans->choices = resolve_choices(&c, &s, checked, own);
}


//======================================================
// The arguments that a function takes, by name.
//======================================================
mi_node *mi_schema_takes (mi_schema_t *schema, mi_pool *pool, const char *fn, const char *chosen, const mi_node *kinds) {
  call_t c;
  memset(&c, 0, sizeof c);
  c.a.s   = schema;
  c.a.fn  = fn;
  c.entry = mi_schema_entry(schema, fn);
  if (!c.entry) mi_input_error("fn", NULL, "`%s` is not a function that mieco_schema() describes: see `names(mieco_schema())`.", fn ? fn : "");
  const mi_node *dots = put_own(&c), *all = ask_get(c.entry, "kinds"), *panels = ask_get(ask_get(c.entry, "split"), "args");
  if (c.selector) {
    const mi_node *spec = ask_spec(&c.specs, c.selector);
    const char    *from = ask_text(spec, "from"), *word = chosen ? chosen : ask_text(spec, "default"), *id = word && *word ? mi_schema_match(from, word) : NULL;
    if (id && mi_schema_row(schema, from, id)) take_method(&c, from, id, dots);
    for (int k = 0; k < c.more.n; k++) ask_put(&c.specs, c.more.name[k], c.more.spec[k]);
  }
  for (size_t k = 0; k < length_of(all); k++) {
    if (!is_null(kinds) && !ask_has(kinds, mi_data_name(all, (int) k))) continue;
    for (int split = 0; split < 2; split++) {
      const mi_node *own = ask_get(split ? ask_get(all->v.list[k], "split") : all->v.list[k], "args");
      for (size_t j = 0; j < length_of(own); j++) if (!ask_spec(&c.specs, spec_name(own->v.list[j]))) ask_put(&c.specs, spec_name(own->v.list[j]), own->v.list[j]);
    }
  }
  for (size_t k = 0; k < length_of(panels); k++) if (!ask_spec(&c.specs, spec_name(panels->v.list[k]))) ask_put(&c.specs, spec_name(panels->v.list[k]), panels->v.list[k]);
  mi_node *out = mi_node_new(pool, MI_T_LIST, (size_t) c.specs.n);
  for (int k = 0; k < c.specs.n; k++) mi_node_set(pool, out, (size_t) k, c.specs.name[k], mi_node_copy(pool, c.specs.spec[k]));
  return out;
}
