// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Arguments: their words as values, and these as the core checks and reads them
// (schema.h). Ported from mieco's R code: cli_specs(), cli_file_form(),
// cli_wants(), cli_named(), cli_untyped() and cli_typed() (R/cli.r), and what
// cli_prepare() (R/cli_run.r) does with them.

#include "cli.h"
#include "formula.h"
#include "frame_data.h"

int cli_among (const char *word, const char *words) {
  size_t n = strlen(word);
  for (const char *w = words; w && n; ) {
    size_t len = strcspn(w, " ");
    if (len == n && memcmp(w, word, n) == 0) return 1;
    w = w[len] ? w + len + 1 : NULL;
  }
  return 0;
}


//======================================================
// The arguments that a command has: cli_specs().
//======================================================
int cli_param_at (const cli_specs_t *s, const char *name) {
  for (int k = 0; k < s->n; k++) if (strcmp(s->param[k]->name, name) == 0) return k;
  return -1;
}

const cli_param_t *cli_param (const cli_specs_t *s, const char *name) {
  int k = cli_param_at(s, name);
  return k < 0 ? NULL : s->param[k];
}

cli_specs_t *cli_specs (const cli_fn_t *fn, const char *chosen) {
  cli_specs_t *s = (cli_specs_t *) mi_alloc(1, sizeof(cli_specs_t));
  memset(s, 0, sizeof *s);
  s->fn = fn;
  for (int k = 0; k < fn->n_params; k++) s->param[s->n++] = &CLI_PARAMS[CLI_ARGS[fn->params + k]];
  if (!fn->selector) return s;
  const cli_param_t *sel = cli_param(s, fn->selector);
  if (!chosen) chosen = sel->dflt;
  const char *id = chosen ? mi_schema_match(sel->from, chosen) : NULL;
  for (int m = fn->methods; id && m < fn->methods + fn->n_methods; m++) {
    if (strcmp(CLI_METHODS[m].id, id) != 0) continue;
    s->method = &CLI_METHODS[m];
    for (int k = 0; k < s->method->n_params && s->n < MAX_PARAMS; k++) s->param[s->n++] = &CLI_PARAMS[CLI_ARGS[s->method->params + k]];
  }
  return s;
}

int cli_predicts (const cli_fn_t *fn) { return strcmp(fn->name, "predict") == 0; }

const cli_specs_t *cli_model_specs (const cli_fn_t *fn, const mi_node *x) {
  const mi_node *kind = mi_node_get(mi_node_attr(x, ".mieco"), "kind");
  for (size_t j = 0; kind && kind->type == MI_T_STRING && j < kind->n; j++) for (const cli_method_t *m = CLI_MODELS; m->id; m++) {
    if (!kind->v.s[j] || strcmp(m->id, kind->v.s[j]) != 0) continue;
    cli_specs_t *s   = (cli_specs_t *) mi_alloc(1, sizeof(cli_specs_t));
    cli_fn_t    *own = (cli_fn_t *) mi_alloc(1, sizeof(cli_fn_t));
    memset(s, 0, sizeof *s);
    *own       = *fn;
    own->kinds = m->id;
    s->fn      = own;
    for (int k = 0; k < m->n_params; k++) s->param[s->n++] = &CLI_PARAMS[CLI_ARGS[m->params + k]];
    return s;
  }
  return NULL;
}

unsigned cli_types (const cli_param_t *p) {
  unsigned bits = BIT(p->type);
  for (int k = 0; p->forms[k]; k++) bits |= BIT(p->forms[k]);
  return bits;
}

static unsigned form_bits (const cli_param_t *p) { return cli_types(p) & ~(p->type <= P_OBJECT ? BIT(p->type) : 0); }

int cli_file_form (const cli_param_t *p) {
  unsigned forms = form_bits(p);
  if (p->type == P_LIST)   return strcmp(p->name, "counts") == 0 ? FORM_TABLES : FORM_NO;
  if (p->type <= P_OBJECT) return forms & (BIT(P_COLUMNS) | BIT(P_STRING) | BIT(P_LOGICAL) | BIT(P_CHOICE)) ? FORM_AT : FORM_PATH;
  if (p->type == P_SAMPLES || p->type == P_RANK) return FORM_AT;
  return forms & (BIT(P_MATRIX) | BIT(P_TABLE) | BIT(P_DIST) | BIT(P_COUNTS) | BIT(P_VALUES) | BIT(P_ORDINATION) | BIT(P_RESULT) | BIT(P_TREE)) ? FORM_AT : FORM_NO;
}

unsigned cli_wants (const cli_param_t *p) {
  unsigned forms = form_bits(p);
  switch (p->type) {
    case P_METADATA: case P_DIST: case P_TREE: case P_RESULT: return BIT(p->type);
    case P_SAMPLES:  case P_RANK:  return BIT(P_VALUES);
    case P_TABLE:    case P_ALPHA: return BIT(P_MATRIX);
    case P_COUNTS:                 return BIT(P_COUNTS) | forms;
    case P_LIST:                   return BIT(P_COUNTS);
    case P_ORDINATION:             return BIT(P_MATRIX) | forms;
    case P_OBJECT:                 return forms ? forms : BIT(P_VALUES);
  }
  return forms;
}

int cli_sided (const cli_param_t *p) {
  return cli_file_form(p) != FORM_NO && (cli_wants(p) & BIT(P_COUNTS));
}


//======================================================
// Words to values: cli_typed(), cli_named().
//======================================================
static int logical_of (const char *s) {
  return cli_same(s, "true") ? 1 : cli_same(s, "false") ? 0 : -1;
}

// The values as one value, or as an array of several.
static mi_json_t *one_or_all (mi_json_t *all) {
  return all->n == 1 ? &all->v.item[0] : all;
}

static mi_json_t *all_numbers (const char *const *words, int n) {
  mi_json_t *out = mi_json_new(MI_J_ARRAY);
  for (int k = 0; k < n; k++) if (!cli_is_number(words[k])) return NULL;
  for (int k = 0; k < n; k++) mi_json_add(out, mi_json_num(cli_number(words[k])));
  return one_or_all(out);
}

static mi_json_t *all_logicals (const char *const *words, int n) {
  mi_json_t *out = mi_json_new(MI_J_ARRAY);
  for (int k = 0; k < n; k++) if (logical_of(words[k]) < 0) return NULL;
  for (int k = 0; k < n; k++) mi_json_add(out, mi_json_lgl(logical_of(words[k])));
  return one_or_all(out);
}

static mi_json_t *all_text (const char *const *words, int n) {
  mi_json_t *out = mi_json_new(MI_J_ARRAY);
  for (int k = 0; k < n; k++) mi_json_add(out, mi_json_str(words[k]));
  return one_or_all(out);
}

// Values of no declared type.
mi_json_t *cli_untyped (const char *const *words, int n) {
  mi_json_t *out = all_numbers(words, n);
  if (!out) out = all_logicals(words, n);
  return out ? out : all_text(words, n);
}

static mi_json_t *untyped_of (const char *arg, const char *const *words, int n) {
  (void) arg;
  return cli_untyped(words, n);
}

static mi_json_t *text_of (const char *arg, const char *const *words, int n) {
  (void) arg;
  return all_text(words, n);
}

// Whether a word is "name=value".
static int has_name (const char *s) {
  size_t eq = strcspn(s, "=");
  return eq && s[eq] && s[eq + 1];
}

// Whether an argument of text can have a name for each of its values.
int cli_by_name (const cli_param_t *p) {
  return (p->type == P_STRING || p->type == P_FEATURES) && (cli_types(p) & BIT(P_LIST));
}

void cli_named (const char *arg, const char *const *words, int n, int once, mi_json_t *out, mi_json_t *(*make)(const char *arg, const char *const *words, int n)) {

  const char **key = (const char **) mi_alloc((size_t) n + 1, sizeof(char *)), **value = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
  for (int k = 0; k < n; k++) {
    size_t eq = strcspn(words[k], "=");
    if (!has_name(words[k]))
      mi_input_error(arg, NULL, "--%s takes named values, as in \"%s a=... b=...\": \"%s\" has no name.", arg, arg, words[k]);
    key[k]   = mi_text("%.*s", (int) eq, words[k]);
    value[k] = words[k] + eq + 1;
  }
  for (int k = 0; k < n && once; k++) for (int j = 0; j < k; j++)
    if (strcmp(key[j], key[k]) == 0) mi_input_error(arg, NULL, "--%s names \"%s\" twice.", arg, key[k]);
  const char **own = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
  for (int k = 0; k < n; k++) {
    int m = 0;
    if (mi_json_get(out, key[k])) continue;
    for (int j = k; j < n; j++) if (strcmp(key[j], key[k]) == 0) own[m++] = value[j];
    mi_json_set(out, key[k], make(arg, own, m));
  }
}

mi_json_t *cli_typed (const cli_param_t *p, const char *const *words, int n) {

  if (p->has_auto && n == 1 && strcmp(words[0], "auto") == 0) return mi_json_str("auto");

  // Of a setting that da_sensitivity() varies, one of several values: the base run's.
  int missing = 0;
  for (int k = 0; k < n && p->varied && n > 1; k++) missing += strcmp(words[k], "NA") == 0;
  if (missing) {
    const char **some = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
    int          m    = 0;
    for (int k = 0; k < n; k++) if (strcmp(words[k], "NA") != 0) some[m++] = words[k];
    mi_json_t *v = m ? cli_typed(p, some, m) : NULL, *all = mi_json_new(MI_J_ARRAY);
    for (int k = 0, j = 0; k < n; k++)
      mi_json_add(all, strcmp(words[k], "NA") == 0 ? mi_json_new(MI_J_NULL) : v->type == MI_J_ARRAY ? &v->v.item[j++] : v);
    return all;
  }

  unsigned   all = cli_types(p);
  mi_json_t *out;
  // Colours, or parts of features, by name: when every word has one.
  if (cli_by_name(p)) {
    int named = 1;
    for (int j = 0; j < n; j++) named &= has_name(words[j]);
    if (named) {
      out = mi_json_new(MI_J_OBJECT);
      cli_named(p->name, words, n, p->type == P_STRING, out, text_of);
      return out;
    }
  }
  for (int k = -1; k < 0 || p->forms[k]; k++) {
    int type = k < 0 ? p->type : p->forms[k];
    switch (type) {
      case P_INTEGER: case P_NUMBER:
        if ((out = all_numbers(words, n)) != NULL) return out;
        break;
      case P_LOGICAL:
        if ((out = all_logicals(words, n)) != NULL) return out;
        break;
      case P_CHOICE: {
        if (p->numeric && !p->from) { if ((out = all_numbers(words, n)) != NULL) return out; break; }
        int known = p->choices != NULL && !p->from;
        for (int j = 0; j < n && known; j++) known = cli_among(words[j], p->choices);
        if (!p->forms[0] || known) return all_text(words, n);
        break;
      }
      case P_SAMPLES:
        if (!(all & BIT(P_NUMBER))) return all_text(words, n);
        break;
      case P_LIST: {
        int named = 1;
        for (int j = 0; j < n; j++) named &= has_name(words[j]);
        if (!named) break;
        out = mi_json_new(MI_J_OBJECT);
        cli_named(p->name, words, n, 0, out, untyped_of);
        return out;
      }
      case P_STRING: case P_COLUMNS: case P_FEATURES: case P_RANK: case P_LEVELS: case P_MODEL: case P_FORMULA:
        return all_text(words, n);
    }
  }
  return all_text(words, n);
}


//======================================================
// JSON values as nodes, as R has them, and back.
//======================================================
static size_t n_values (const mi_json_t *x) { return x->type == MI_J_ARRAY ? x->n : 1; }
static const mi_json_t *value_at (const mi_json_t *x, size_t k) { return x->type == MI_J_ARRAY ? &x->v.item[k] : x; }

static mi_node *node_of (const mi_json_t *x) {

  if (x->type == MI_J_NULL) return mi_node_null(NULL);
  if (x->type == MI_J_OBJECT) {
    mi_node *out = mi_node_new(NULL, MI_T_LIST, x->n);
    for (size_t k = 0; k < x->n; k++) mi_node_set(NULL, out, k, x->key[k], node_of(&x->v.item[k]));
    return out;
  }
  size_t n = n_values(x);
  int    t = MI_J_NULL, mixed = 0;
  for (size_t k = 0; k < n; k++) {
    int u = value_at(x, k)->type;
    if (u == MI_J_TRUE) u = MI_J_FALSE;
    if (u == MI_J_NULL) continue;
    if (u > MI_J_STRING || (t != MI_J_NULL && u != t)) mixed = 1;
    t = u;
  }
  if (mixed || !n) {
    mi_node *out = mi_node_new(NULL, MI_T_LIST, n);
    for (size_t k = 0; k < n; k++) out->v.list[k] = node_of(value_at(x, k));
    return out;
  }
  mi_node *out = mi_node_new(NULL, t == MI_J_STRING ? MI_T_STRING : t == MI_J_NUMBER ? MI_T_DOUBLE : MI_T_LOGICAL, n);
  for (size_t k = 0; k < n; k++) {
    const mi_json_t *v    = value_at(x, k);
    int              none = v->type == MI_J_NULL;
    if      (t == MI_J_STRING) out->v.s[k] = none ? NULL : v->v.s;
    else if (t != MI_J_NUMBER) out->v.i[k] = none ? MI_NA_INT : v->type == MI_J_TRUE;
    else                       out->v.d[k] = none ? MI_NA_REAL : v->v.d;
  }
  return out;
}

static mi_json_t *scalar_of (const mi_node *x, size_t k) {
  if (mi_is_missing(x, k)) return mi_json_new(MI_J_NULL);
  return x->type == MI_T_STRING ? mi_json_str(x->v.s[k]) : x->type == MI_T_DOUBLE ? mi_json_num(x->v.d[k]) :
         x->type == MI_T_LOGICAL ? mi_json_lgl(x->v.i[k]) : mi_json_num(x->v.i[k]);
}

static mi_json_t *json_of (const mi_node *x) {
  if (x->type == MI_T_NULL) return mi_json_new(MI_J_NULL);
  const mi_node *names = x->type == MI_T_LIST ? mi_node_attr(x, "names") : NULL;
  if (x->type != MI_T_LIST && x->n == 1) return scalar_of(x, 0);
  mi_json_t *out = mi_json_new(names ? MI_J_OBJECT : MI_J_ARRAY);
  out->list = x->type == MI_T_LIST;
  for (size_t k = 0; k < x->n; k++) {
    mi_json_t *v = x->type == MI_T_LIST ? json_of(x->v.list[k]) : scalar_of(x, k);
    if (names) mi_json_set(out, names->v.s[k], v); else mi_json_add(out, v);
  }
  return out;
}


//======================================================
// The check, which is the core's.
//======================================================

// One text for each name (colours), as R has them: a vector with names.
static mi_node *named_text (const cli_param_t *p, const mi_json_t *x) {
  mi_node *out = mi_node_new(NULL, MI_T_STRING, x->n), *names = mi_node_new(NULL, MI_T_STRING, x->n);
  for (size_t k = 0; k < x->n; k++) {
    if (x->v.item[k].type != MI_J_STRING) mi_input_error(p->name, NULL, "%s takes one value for each name.", cli_flag_name(p->name));
    out->v.s[k]   = x->v.item[k].v.s;
    names->v.s[k] = x->key[k];
  }
  mi_node_set_attr(NULL, out, "names", names);
  return out;
}

// A graphical parameter, which no function's schema has, as a spec.
static mi_node *spec_of (const cli_param_t *p) {
  return mi_list(3, "name", mi_string(p->name), "type", mi_string(p->type == P_NUMBER ? "number" : "string"), "max_n", mi_node_integer(NULL, p->max_n));
}

// A formula where the function takes one (cli_is_formula(), R/cli_run.r), written as R
// writes it. (The record has the user's words.)
static mi_node *as_formula (const cli_param_t *p, mi_node *x) {
  mi_formula_t     f;
  mi_formula_err_t err;
  if (!(cli_types(p) & BIT(P_FORMULA)) || p->type == P_MODEL || x->type != MI_T_STRING || x->n != 1 || !x->v.s[0] || *x->v.s[0] != '~' ||
      mi_formula_parse(x->v.s[0], &f, &err)) return x;
  mi_node *out = mi_node_new(NULL, MI_T_FORMULA, 1);
  out->v.s[0] = mi_formula_text(&f);
  mi_node_set_attr(NULL, out, "class", mi_node_string(NULL, "formula"));
  return out;
}

void cli_check_args (const cli_call_t *c, mi_node **nodes, mi_findings_t *out) {

  const cli_specs_t *s     = c->specs;
  const char        *fn    = s->fn->name;
  const mi_node     *entry = mi_schema_fn(fn) ? mi_schema_entry(mi_schema_open(NULL), fn) : NULL;
  const mi_node     *first = entry && mi_node_get(entry, "kinds") ? c->drawn : NULL;
  int                plot  = s->fn->draws && (first || strcmp(s->fn->draws, CLI_OWN) == 0), paper = plot ? CLI_FIGURES[0].n_graphic : 0;   // What every figure takes, the last of a plot's.
  const mi_node     *known = first ? mi_schema_takes(mi_schema_open(NULL), NULL, fn, NULL, mi_node_get(mi_node_attr(first, ".mieco"), "kind")) : NULL;
  size_t             most  = c->args->n + c->inputs->n + (c->given ? c->given->n : 0) + 1, n = 0, m = 0;
  mi_node           *args  = mi_node_new(NULL, MI_T_LIST, most), *supplies = mi_node_new(NULL, MI_T_STRING, most), *labels = mi_node_new(NULL, MI_T_LIST, (size_t) s->n);
  for (int k = 0; k < s->n; k++) mi_node_set(NULL, labels, (size_t) k, s->param[k]->name, mi_node_string(NULL, cli_flag_name(s->param[k]->name)));

  // Of files and hosts' settings only that they are given is known here, and so of named values
  // where one would do (alpha_lm()'s `at`): they are for the function to check.
  for (size_t a = 0; a < c->args->n; a++) {
    int                k = cli_param_at(s, c->args->key[a]);
    const cli_param_t *p = s->param[k];
    const mi_json_t   *x = &c->args->v.item[a];
    nodes[k] = x->type == MI_J_OBJECT && p->type == P_STRING && cli_by_name(p) ? named_text(p, x) : node_of(x);
    const cli_param_t *mine = c->own ? cli_param(c->own, p->name) : NULL;
    if (plot && k >= s->n - paper && !(known && mi_node_get(known, p->name)) && x->type != MI_J_OBJECT) {
      const mi_node *res = mi_call(".check_value", mi_list(4, "arg", mi_string(p->name), "spec", spec_of(p), "value", nodes[k], "labels", labels), NULL);
      const mi_node *bad = mi_node_get(res, "problems");
      if (bad->n) {
        mi_finding_t f = { p->name, mi_node_get(bad->v.list[0], "message")->v.s[0], "invalid", mi_node_get(bad->v.list[0], "code")->v.s[0], NULL, NULL, NULL, NULL };
        mi_finding_add(out, &f);
        return;
      }
    }
    else if (!p->r_only && !(mine && mine->r_only) && (x->type != MI_J_OBJECT || p->type == P_MODEL || p->type == P_COLUMN_SETS)) { mi_node_set(NULL, args, n++, p->name, nodes[k]); continue; }
    if (x->type != MI_J_NULL) supplies->v.s[m++] = p->name;
  }
  // Values per sample from a file are checked as a column is.
  for (size_t a = 0; a < c->inputs->n; a++) {
    int k = cli_param_at(s, c->inputs->key[a]);
    // (A file that a plot of this kind of result has no use for.)
    if (c->own && !cli_param(c->own, c->inputs->key[a])) {
      mi_finding_t f = { c->inputs->key[a], mi_text("`%s()` has no argument %s for a result of kind \"%s\".", fn, cli_flag_name(c->inputs->key[a]), c->own->fn->kinds), "invalid", "unknown_argument", NULL, NULL, NULL, NULL };
      mi_finding_add(out, &f);
      continue;
    }
    if (c->values[k]) mi_node_set(NULL, args, n++, s->param[k]->name, (mi_node *) c->values[k]);
    else supplies->v.s[m++] = c->inputs->key[a];
  }
  for (size_t a = 0; c->given && a < c->given->n; a++) supplies->v.s[m++] = mi_data_name(c->given, (int) a);
  args->n     = n;
  supplies->n = m;
  if (n) mi_node_attr(args, "names")->n = n;
  if (!entry) return;   // (`mieco convert`.)

  // (What the keys stand for is in `args` by now: this is for the words of what is missing.)
  const mi_node *data = c->data;
  if (c->keys) {
    if (!data) data = mi_list(1, "keys", (mi_node *) c->keys);
    else { mi_node *own = mi_node_copy(NULL, data); mi_node_set_attr(NULL, own, ".keys", (mi_node *) c->keys); data = own; }
  }
  mi_request_t q = { fn, NULL, args, data, first && mi_node_attr(first, ".mieco") ? first : NULL, supplies, labels, c->key_defaults };
  mi_answer_t  a;
  mi_schema_resolve(&q, 0, &a);
  for (int j = 0; j < a.problems.n; j++) mi_finding_add(out, &a.problems.all[j]);
  if (out->n) return;
  for (size_t j = 0; j < a.args->n; j++) {
    const char *nm = mi_data_name(a.args, (int) j);
    int         k  = cli_param_at(s, nm);
    mi_json_t  *x  = mi_json_get(c->args, nm);
    if (!x) continue;   // (A file's.)
    // (A formula stays as it was written, not as R writes it.)
    int text = 0;
    for (size_t e = 0; e < n_values(x) && s->param[k]->type == P_MODEL && x->type != MI_J_OBJECT; e++)
      text |= value_at(x, e)->type == MI_J_STRING && strchr(value_at(x, e)->v.s, '~');
    if (!text && !a.as_given[j]) { *x = *json_of(a.args->v.list[j]); nodes[k] = a.args->v.list[j]; }
    nodes[k] = as_formula(s->param[k], nodes[k]);
  }
}
