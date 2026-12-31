// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The schema by name, for the bindings (mi_schema.h): what mieco_schema(),
// mieco_check() and mieco_resolve() are in R, mieco.schema(), .check() and
// .resolve() in Python.
//
//   .schema(fn)            an entry; of several names, or none (every function),
//                          a list by name
//                          (and, by its name alone, that of a command that is no function: `predict`)
//   .schema_functions()    the names
//   .schema_arg(fn, name)  one argument's description, or NULL
//   .schema_takes(fn, chosen, kinds)   the arguments that a call has, by name
//   .schema_match(from, x) the ids that names stand for in a registry, or NA
//   .kind_functions(kind)  the functions whose results are of this kind
//   .check(fn, args, data, kind, supplies, labels)     list(ok, args, .same, problems)
//   .resolve(the same)     mieco_resolve()'s list, and `.same`
//   .check_value(arg, spec, value, labels)             list(value, .same, problems)
//   .condition(condition, values, data, labels)        for tests: what holds, in words
//
// (Both also `key_defaults`: whether the keys that `data` has stand for what `args` lacks,
// study_keys.h.)
//
// `.same` names the arguments whose value the function reads as it was given: they are
// NULL in `args`, for the binding to put its own objects there. `.check` and `.resolve`
// take an `entry` for tests: one made up, in place of the function's.

#include "call.h"
#include "schema_ask.h"
#include "study_keys.h"

static const mi_node *arg_of (const mi_node *args, const char *name) {
  const mi_node *x = args && args->type == MI_T_LIST ? mi_node_get(args, name) : NULL;
  return is_null(x) ? NULL : x;
}

MI_NORET static void unknown (const char *fn) {
  mi_input_error("fn", NULL, "`%s` is not a function that mieco_schema() describes: see `names(mieco_schema())`.", fn);
}

static const char *fn_of (const mi_node *args) {
  const char *fn = ask_one(arg_of(args, "fn"));
  if (!fn) mi_input_error("fn", NULL, "`fn` must be the name of a function.");
  return fn;
}

static const char *text_of (const mi_node *args, const char *name) {
  const char *x = ask_one(arg_of(args, name));
  if (!x) mi_input_error(name, NULL, "`%s` must be one string.", name);
  return x;
}

static mi_node *for_result (const mi_node *x) { return x ? mi_node_copy(mi_result_pool(), x) : mi_node_null(mi_result_pool()); }

static mi_node *run_schema (const mi_node *args) {
  mi_pool       *pool = mi_result_pool();
  mi_schema_t   *s    = mi_schema_open(pool);
  const mi_node *fn   = arg_of(args, "fn");
  if (fn && fn->n == 1) {
    const mi_node *e = mi_schema_entry(s, fn_of(args));
    if (!e) unknown(ask_one(fn));
    return (mi_node *) e;
  }
  if (fn && fn->type != MI_T_STRING) fn_of(args);
  size_t n = 0;
  if (fn) n = fn->n; else while (MI_SCHEMA_FNS[n].name) n++;
  mi_node *out = mi_node_new(pool, MI_T_LIST, n);
  for (size_t k = 0; k < n; k++) {
    const char *name = fn ? fn->v.s[k] : MI_SCHEMA_FNS[k].name;
    if (!name) fn_of(NULL);
    if (!mi_schema_fn(name)) unknown(name);
    mi_node_set(pool, out, k, name, (mi_node *) mi_schema_entry(s, name));
  }
  return out;
}

static mi_node *run_functions (const mi_node *args) {
  (void) args;
  size_t n = 0;
  while (MI_SCHEMA_FNS[n].name) n++;
  mi_node *out = mi_node_new(mi_result_pool(), MI_T_STRING, n);
  for (size_t k = 0; k < n; k++) out->v.s[k] = MI_SCHEMA_FNS[k].name;
  return out;
}

static mi_node *run_kind_functions (const mi_node *args) {
  const char *kind = text_of(args, "kind");
  size_t      n    = 0;
  while (MI_SCHEMA_FNS[n].name) n++;
  mi_node *out = mi_node_new(mi_result_pool(), MI_T_STRING, n);
  n = 0;
  for (const mi_schema_fn_t *f = MI_SCHEMA_FNS; f->name; f++) if (f->kinds && ask_among(kind, f->kinds)) out->v.s[n++] = f->name;
  out->n = n;
  return out;
}

static mi_node *run_arg (const mi_node *args) {
  mi_schema_t   *s = mi_schema_open(mi_result_pool());
  const mi_node *x = mi_schema_arg(s, fn_of(args), text_of(args, "name"));
  return x ? (mi_node *) x : mi_node_null(mi_result_pool());
}

static mi_node *run_takes (const mi_node *args) {
  return mi_schema_takes(mi_schema_open(NULL), mi_result_pool(), fn_of(args), ask_one(arg_of(args, "chosen")), arg_of(args, "kinds"));
}

static mi_node *run_match (const mi_node *args) {
  const char    *from = text_of(args, "from");
  const mi_node *x    = arg_of(args, "x");
  size_t         n    = x && x->type == MI_T_STRING ? x->n : 0;
  mi_node       *out  = mi_node_new(mi_result_pool(), MI_T_STRING, n);
  for (size_t k = 0; k < n; k++) out->v.s[k] = x->v.s[k] ? mi_pool_string(mi_result_pool(), mi_schema_match(from, x->v.s[k])) : NULL;
  return out;
}


//======================================================
// Requests.
//======================================================
static mi_request_t request_of (const mi_node *args) {
  mi_request_t q = { fn_of(args), arg_of(args, "entry"), args ? mi_node_get(args, "args") : NULL, arg_of(args, "data"), arg_of(args, "kind"),
                     arg_of(args, "supplies"), arg_of(args, "labels"), mi_key_setting(arg_of(args, "key_defaults")) };
  return q;
}

// The names of the arguments that are as they were given, which are then taken out.
static mi_node *take_same (mi_answer_t *a) {
  mi_node *out = mi_node_new(NULL, MI_T_STRING, a->args->n);
  size_t   n   = 0;
  for (size_t k = 0; k < a->args->n; k++) if (a->as_given[k]) { out->v.s[n++] = a->as_given[k]; a->args->v.list[k] = mi_node_null(NULL); }
  out->n = n;
  return out;
}

static mi_node *run_check (const mi_node *args) {
  mi_request_t q = request_of(args);
  mi_answer_t  a;
  mi_schema_resolve(&q, 0, &a);
  mi_node *same = take_same(&a);
  int      ok   = !a.problems.n;
  return mi_list(4, "ok", mi_flag(ok), "args", ok ? for_result(a.args) : NULL, ".same", for_result(same), "problems", mi_findings_node(mi_result_pool(), &a.problems));
}

static mi_node *run_resolve (const mi_node *args) {
  mi_request_t q = request_of(args);
  mi_answer_t  a;
  mi_schema_resolve(&q, 1, &a);
  mi_node *same = take_same(&a);
  int      ok   = !a.problems.n;
  return mi_list(9, "fn", mi_string(q.fn), "method", a.method ? mi_string(a.method) : NULL, "ok", mi_flag(ok), "args", ok ? for_result(a.args) : NULL,
                 "problems", mi_findings_node(mi_result_pool(), &a.problems), "notes", for_result(a.notes), "params", for_result(a.params),
                 "choices", for_result(a.choices), ".same", for_result(same));
}

static mi_node *run_check_value (const mi_node *args) {
  ask_t          a;
  mi_finding_t   bad;
  mi_findings_t  all  = { NULL, 0, 0 };
  const mi_node *spec = arg_of(args, "spec"), *x = mi_node_get(args, "value");
  const char    *arg  = text_of(args, "arg");
  memset(&a, 0, sizeof a);
  a.fn = "";
  a.args = mi_node_new(NULL, MI_T_LIST, 0);
  const char *why = ask_data(arg_of(args, "data"), &a.info);
  if (why) mi_input_error("data", NULL, "%s", why);
  ask_labels(arg_of(args, "labels"));
  a.words.labels = arg_of(args, "labels");
  ask_put(&a.words.specs, arg, spec);
  const mi_node *v = ask_value(&a, arg, spec, x, &bad);
  if (!v) mi_finding_add(&all, &bad);
  int same = v && v == x;
  return mi_list(3, "value", v && !same ? for_result(v) : NULL, ".same", mi_flag(same), "problems", mi_findings_node(mi_result_pool(), &all));
}


//======================================================
// The parts, for their tests.
//======================================================
static mi_node *run_condition (const mi_node *args) {
  const mi_node *c = arg_of(args, "condition"), *values = arg_of(args, "values");
  ask_t          a;
  specs_t        none = { NULL, NULL, 0, 0 };
  memset(&a, 0, sizeof a);
  a.fn = "";
  const char *why = ask_data(arg_of(args, "data"), &a.info);
  if (why) mi_input_error("data", NULL, "%s", why);
  ask_labels(arg_of(args, "labels"));
  a.words.labels = arg_of(args, "labels");
  a.args = values ? values : mi_node_new(NULL, MI_T_LIST, 0);
  state_t        s    = { &a, &none, a.args, NULL, NULL };
  const char    *arg  = ask_text(c, "param");
  const mi_node *v    = arg ? state_value(&s, arg) : NULL;
  const char    *fact = rule_fact(&s, c, v, NULL);
  return mi_list(5, "holds", mi_flag(rule_holds(&s, c, v)), "text", mi_string(rule_text(&s, c)), "must", mi_string(rule_must(&s, c, 0)),
                 "must_not", mi_string(rule_must(&s, c, 1)), "fact", fact ? mi_string(fact) : NULL);
}

const mi_fn_t FNS_SCHEMA[] = {
  { ".schema",           run_schema,         NULL },
  { ".schema_functions", run_functions,      NULL },
  { ".schema_arg",       run_arg,            NULL },
  { ".schema_takes",     run_takes,          NULL },
  { ".schema_match",     run_match,          NULL },
  { ".kind_functions",   run_kind_functions, NULL },
  { ".check",            run_check,          NULL },
  { ".resolve",          run_resolve,        NULL },
  { ".check_value",      run_check_value,    NULL },
  { ".condition",        run_condition,      NULL },
  { NULL, NULL, NULL }
};
