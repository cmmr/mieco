// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// mi_call(): the functions the core can run by name (mieco_api.h). The
// guarded mieco_call() is in standalone.c, with the rest of what a binding
// without R's errors needs.

#include "mieco_core.h"
#include "mieco_api.h"
#include "call.h"
#include "version.h"


//======================================================
// For the bindings' own tests: the arguments, copied.
// What a binding gives and what it gets back can then be
// compared, value by value and attribute by attribute.
//======================================================
static mi_node *run_echo (const mi_node *args) {
  return mi_node_copy(mi_result_pool(), args);
}

// ... and the three ways a call can fail to return.
static mi_node *run_fail (const mi_node *args) {
  const mi_node *how = mi_node_get(args, "how");
  const char    *h   = how && how->type == MI_T_STRING && how->n == 1 && how->v.s[0] ? how->v.s[0] : "";
  if (strcmp(h, "input") == 0)
    mi_input_error("how", "S1", "`how` asked for an input error.");
  if (strcmp(h, "warning") == 0) {
    mi_warning("`how` asked for a warning.");
    return mi_node_logical(mi_result_pool(), 1);
  }
  mi_error("`how` asked for an error.");
}

static const mi_fn_t FNS_TEST[] = {
  { ".echo", run_echo },
  { ".fail", run_fail },
  { NULL, NULL }
};


//======================================================
// The functions, by family. A family is a table ending
// with a NULL name, declared in call.h and defined
// beside its handlers.
//======================================================
static const mi_fn_t *const FAMILIES[] = {
  FNS_TEST,
};

#define N_FAMILIES ((int) (sizeof(FAMILIES) / sizeof(FAMILIES[0])))

static const mi_fn_t *find_fn (const char *fn) {
  if (!fn) return NULL;
  for (int f = 0; f < N_FAMILIES; f++)
    for (const mi_fn_t *e = FAMILIES[f]; e->name; e++)
      if (strcmp(e->name, fn) == 0) return e;
  return NULL;
}

int mieco_has (const char *fn) {
  return find_fn(fn) != NULL;
}

int mieco_n_functions (void) {
  int n = 0;
  for (int f = 0; f < N_FAMILIES; f++)
    for (const mi_fn_t *e = FAMILIES[f]; e->name; e++) n++;
  return n;
}

const char *mieco_function (int i) {
  for (int f = 0; f < N_FAMILIES; f++)
    for (const mi_fn_t *e = FAMILIES[f]; e->name; e++)
      if (i-- == 0) return e->name;
  return NULL;
}

const char *mieco_version (void) {
  return MIECO_VERSION;
}


//======================================================
// The call.
//======================================================
extern int mi_call_depth;   // value.c

static mi_pool *result_pool = NULL;

mi_pool *mi_result_pool (void) {
  return result_pool;
}

mi_node *mi_call (const char *fn, const mi_node *args, mi_pool *pool) {

  const mi_fn_t *e = find_fn(fn);
  if (!e) mi_input_error("fn", NULL, "mieco's core has no function \"%s\".", fn ? fn : "");
  if (args && args->type != MI_T_LIST && args->type != MI_T_NULL)
    mi_input_error("args", NULL, "The arguments of a call must be a list.");

  // A handler that calls another function's (a wrapper its method's)
  // keeps the pool. An error leaves these as they are: the next outermost
  // call sets them again (mi_call_reset()).
  mi_pool *outer = result_pool;
  if (mi_call_depth == 0) result_pool = pool;
  mi_call_depth++;

  mi_node *res = e->run(args);

  mi_call_depth--;
  if (mi_call_depth == 0) result_pool = outer;
  return res;
}

void mi_call_reset (void) {
  mi_call_depth = 0;
  result_pool   = NULL;
}
