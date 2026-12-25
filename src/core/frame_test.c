// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The parts of the frame for data as functions of their own, by names that
// begin with a dot, for the tests that hold each to the R function that it
// follows (tests/full/build/test-native_data.r): what a part does with any
// input can then be compared before a function that needs it is native.

#include "frame_data.h"
#include "call.h"

static const mi_node *arg_of (const mi_node *args, const char *name) {
  const mi_node *x = mi_node_get(args, name);
  return x && x->type != MI_T_NULL ? x : NULL;
}

static const char *const *strings_of (const mi_node *x) { return x && x->type == MI_T_STRING ? x->v.s : NULL; }

// alpha_factor(alpha_na_level(x))
static mi_node *run_factor (const mi_node *args) {
  mi_factor_t g;
  mi_factor_read(mi_node_get(args, "x"), "x", &g);
  return mi_factor_node(&g);
}

// na_rule(): the arguments with a value per sample (named by `inputs` and
// `vars`), and what it leaves of them; `.kept`, which samples.
static const mi_arg_t ARGS_NA_RULE[] = {
  MI_ARG_NULL("x"), MI_ARG_NULL("dm"), MI_ARG_NULL("counts"), MI_ARG_NULL("ord"), MI_ARG_NULL("data"), MI_ARG_NULL("groups"), MI_ARG_NULL("formula"),
  MI_ARG_NULL("strata"), MI_ARG_NULL("y"), MI_ARG_NULL("given"), MI_ARG_NULL("permutations"), MI_ARG_INT("margin", 1), MI_ARG_NULL("inputs"),
  MI_ARG_NULL("vars"), MI_ARG_INT("x_margin", 0), MI_ARGS_END };

static mi_node *run_na_rule (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, ".na_rule", args);
  const char *in[MI_MAX_VARS + 1] = { NULL }, *vars[MI_MAX_VARS + 1] = { NULL };
  const mi_node *i = mi_frame_value(&f, "inputs"), *v = mi_frame_value(&f, "vars");
  for (size_t k = 0; k < i->n && k < MI_MAX_VARS; k++) in[k]   = i->v.s[k];
  for (size_t k = 0; k < v->n && k < MI_MAX_VARS; k++) vars[k] = v->v.s[k];
  const char *kept = mi_na_rule(&f, in, vars, mi_int_of(mi_frame_value(&f, "x_margin"), 0));
  mi_node *out = mi_node_new(mi_result_pool(), MI_T_LIST, 13), *k = NULL;
  for (int a = 0; a < 12; a++) mi_node_set(mi_result_pool(), out, (size_t) a, f.table[a].name, mi_result_node(f.value[a]));
  if (kept) {
    mi_samples_t s;
    mi_samples_read(&f, mi_node_get(args, in[0]), in[0], mi_int_of(mi_frame_value(&f, "x_margin"), 0), &s);
    k = mi_node_new(mi_result_pool(), MI_T_LOGICAL, (size_t) s.n);
    for (int j = 0; j < s.n; j++) k->v.i[j] = kept[j];
  }
  mi_node_set(mi_result_pool(), out, 12, ".kept", k ? k : mi_node_null(mi_result_pool()));
  return out;
}

static mi_node *run_split_why (const mi_node *args) {
  return mi_string(mi_split_why(mi_node_get(args, "msg")->v.s[0], arg_of(args, "labels"), arg_of(args, "same"), mi_int_of(mi_node_get(args, "n"), 0)));
}

// regmatches() of the pattern's first group, or of all of it.
static mi_node *run_pattern (const mi_node *args) {
  int from, to;
  const char *text = mi_node_get(args, "text")->v.s[0];
  if (!mi_pattern(mi_node_get(args, "pattern")->v.s[0], text, &from, &to)) return mi_string(NULL);
  return mi_string(mi_text("%.*s", to - from, text + from));
}

static mi_node *run_taxonomy (const mi_node *args) {
  const mi_node *features = arg_of(args, "features");
  mi_taxonomy_t  t;
  mi_taxonomy_read(mi_node_get(args, "taxonomy"), arg_of(args, "counts"), strings_of(features), features ? (int) features->n : 0, &t);
  mi_node *out = mi_strings(t.name, t.n * t.n_ranks), *dim = mi_node_new(mi_result_pool(), MI_T_INTEGER, 2);
  dim->v.i[0] = t.n;
  dim->v.i[1] = t.n_ranks;
  mi_set(out, "dim", dim);
  mi_node *dn = mi_node_new(mi_result_pool(), MI_T_LIST, 2);
  if (t.features) dn->v.list[0] = mi_strings(t.features, t.n);
  dn->v.list[1] = mi_strings(t.ranks, t.n_ranks);
  mi_set(out, "dimnames", dn);
  return out;
}

static mi_node *run_feature_groups (const mi_node *args) {
  const mi_node      *features = arg_of(args, "features");
  int                 p = mi_int_of(mi_node_get(args, "p"), 0);
  mi_feature_groups_t g;
  mi_feature_groups(mi_node_get(args, "feature_groups"), arg_of(args, "counts"), strings_of(features), p, &g);
  mi_node *index = mi_ints(g.index, p);
  for (int i = 0; i < p; i++) index->v.i[i]++;
  return mi_list(2, "index", index, "labels", mi_strings(g.labels, g.n_groups));
}

static mi_node *run_registries (const mi_node *args) { (void) args; return mi_frame_registries(); }

const mi_fn_t FNS_FRAME_TEST[] = {
  { ".factor",         run_factor,         NULL },
  { ".na_rule",        run_na_rule,        ARGS_NA_RULE },
  { ".split_why",      run_split_why,      NULL },
  { ".pattern",        run_pattern,        NULL },
  { ".taxonomy",       run_taxonomy,       NULL },
  { ".feature_groups", run_feature_groups, NULL },
  { ".registries",     run_registries,     NULL },
  { NULL, NULL, NULL }
};
