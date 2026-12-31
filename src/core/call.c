// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// mi_call(): the functions the core can run by name (mieco_api.h). The
// guarded mieco_call() is in standalone.c, with the rest of what a binding
// without R's errors needs.

#include "mieco_core.h"
#include "mieco_api.h"
#include "call.h"
#include "dataset.h"
#include "study_keys.h"
#include "version.h"


//======================================================
// For the bindings' own tests, by names that begin with
// a dot. The arguments, copied: what a binding gives and
// what it gets back can then be compared, value by value
// and attribute by attribute.
//======================================================
static mi_node *run_echo (const mi_node *args) {
  return mi_node_copy(mi_result_pool(), args);
}

// The ways a call can fail to return, and what it can say on the way.
static mi_node *run_fail (const mi_node *args) {
  const mi_node *how = mi_node_get(args, "how");
  const char    *h   = how && how->type == MI_T_STRING && how->n == 1 && how->v.s[0] ? how->v.s[0] : "";
  // (`text`: a message of the caller's, beyond ASCII say.)
  const mi_node *text = mi_node_get(args, "text");
  const char    *t    = text && text->type == MI_T_STRING && text->n == 1 ? text->v.s[0] : NULL;
  if (strcmp(h, "input") == 0)
    mi_input_error("how", "S1", "%s", t ? t : "`how` asked for an input error.");
  if (strcmp(h, "warning") == 0) {
    mi_warning("%s", t ? t : "`how` asked for a warning.");
    return mi_node_logical(mi_result_pool(), 1);
  }
  if (strcmp(h, "class_warning") == 0) {
    static const char *const samples[] = { "S1", NULL };
    mi_class_warning("mieco_test_warning", samples, 2, "`how` asked for a warning of a class.");
    return mi_node_logical(mi_result_pool(), 1);
  }
  if (strcmp(h, "message") == 0) {
    mi_message_t m = { "how = 2: it was asked for.", "mieco_auto", ".fail", "how", mi_node_integer(NULL, 2), 0 };
    mi_message(&m);
    return mi_node_logical(mi_result_pool(), 1);
  }
  if (strcmp(h, "not_native") == 0)
    mi_not_native("how", "`how` asked for what the core lacks.");
  mi_error("%s", t ? t : "`how` asked for an error.");
}

// The arguments of the function `name`, as its table has them: their
// names, whether each is required, and their defaults.
static mi_node *run_args (const mi_node *args) {
  const mi_node  *arg   = mi_node_get(args, "name");
  const char     *name  = arg && arg->type == MI_T_STRING && arg->n == 1 ? arg->v.s[0] : NULL;
  const mi_arg_t *table = mi_fn_args(name);
  if (!table) mi_input_error("name", NULL, "mieco's core has no arguments of a function \"%s\".", name ? name : "");

  mi_pool *pool = mi_result_pool();
  size_t   n    = 0;
  while (table[n].name) n++;
  mi_node *names = mi_node_new(pool, MI_T_STRING,  n);
  mi_node *need  = mi_node_new(pool, MI_T_LOGICAL, n);
  mi_node *dflt  = mi_node_new(pool, MI_T_LIST,    n);
  for (size_t k = 0; k < n; k++) {
    const mi_node *d = mi_arg_default(&table[k]);
    names->v.s[k] = table[k].name;
    need->v.i[k]  = table[k].def == MI_DEF_NONE;
    if (d) dflt->v.list[k] = mi_result_node(d);
  }
  mi_node *res = mi_node_new(pool, MI_T_LIST, 3);
  mi_node_set(pool, res, 0, "name",     names);
  mi_node_set(pool, res, 1, "required", need);
  mi_node_set(pool, res, 2, "default",  dflt);
  return res;
}

// The other tables that the core has of R's: the arguments' limits and the
// metrics.
static mi_node *run_limits  (const mi_node *args) { (void) args; return mi_frame_limits(); }
static mi_node *run_metrics (const mi_node *args) { (void) args; return mi_frame_metrics(); }

static const mi_fn_t FNS_TEST[] = {
  { ".echo",    run_echo,    NULL },
  { ".fail",    run_fail,    NULL },
  { ".args",    run_args,    NULL },
  { ".limits",  run_limits,  NULL },
  { ".metrics", run_metrics, NULL },
  { NULL, NULL, NULL }
};


//======================================================
// The functions, by family (call.h).
//======================================================
static const mi_fn_t *const FAMILIES[] = {
  FNS_TEST,
  FNS_ALPHA,
  FNS_BETA,
  FNS_BY_METRIC,
  FNS_TEXT,
  FNS_RESULT,
  FNS_ALPHA_TESTS,
  FNS_DA_TESTS,
  FNS_LETTERS,
  FNS_POWER,
  FNS_LM,
  FNS_CLME,
  FNS_VARPART,
  FNS_TABLES,
  FNS_LOG_RATIO,
  FNS_RATIOS,
  FNS_ZEROS,
  FNS_ORD,
  FNS_ORD_MODEL,
  FNS_ORD_PAIRS,
  FNS_DESEQ2,
  FNS_EDGER,
  FNS_LIMMA,
  FNS_METAGENOMESEQ,
  FNS_CORNCOB,
  FNS_LINDA,
  FNS_MAASLIN,
  FNS_FASTANCOM,
  FNS_ANCOMBC,
  FNS_LEFSE,
  FNS_DIST_TESTS,
  FNS_MANTEL,
  FNS_MIRKAT,
  FNS_ASSOC,
  FNS_CROSS,
  FNS_NETWORK,
  FNS_LONGITUDINAL,
  FNS_DECONTAM,
  FNS_BATCH,
  FNS_PRC,
  FNS_ENVFIT,
  FNS_PHYLO,
  FNS_TREES,
  FNS_ECOLOGY,
  FNS_CORE,
  FNS_NEUTRAL,
  FNS_CURVES,
  FNS_DIRMULT,
  FNS_RADEMU,
  FNS_WRAPPERS,
  FNS_EMBED,
  FNS_DISCRIM,
  FNS_DIABLO,
  FNS_COMMUNITY,
  FNS_SOURCE,
  FNS_LASSO,
  FNS_FOREST,
  FNS_RPCA,
  FNS_PREDICT,
  FNS_SPACE,
  FNS_SENSITIVITY,
  FNS_REGISTRY,
  FNS_REREAD,
  FNS_METHODS,
  FNS_TERNARY,
  FNS_DENDROGRAM,
  FNS_COMPOSITION,
  FNS_ABUNDANCE,
  FNS_PLOT,
  FNS_SCHEMA,
  FNS_FRAME_TEST,
};

#define N_FAMILIES ((int) (sizeof(FAMILIES) / sizeof(FAMILIES[0])))

static const mi_fn_t *find_fn (const char *fn) {
  if (!fn) return NULL;
  for (int f = 0; f < N_FAMILIES; f++)
    for (const mi_fn_t *e = FAMILIES[f]; e->name; e++)
      if (strcmp(e->name, fn) == 0) return e;
  return NULL;
}

const mi_arg_t *mi_fn_args (const char *fn) {
  const mi_fn_t *e = find_fn(fn);
  return e ? e->args : NULL;
}

int mieco_has (const char *fn) { // # nocov start: other bindings' (test_core.c)
  return find_fn(fn) != NULL;
}                                // # nocov end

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
  return NULL; // # nocov
}

const char *mieco_version (void) {
  return MIECO_VERSION;
}


//======================================================
// The call.
//======================================================
extern MI_THREAD_LOCAL int mi_call_depth;   // value.c

static mi_pool *result_pool = NULL;

mi_pool *mi_result_pool (void) {
  return result_pool;
}

mi_pool *mi_result_pool_swap (mi_pool *pool) {
  mi_pool *was = result_pool;
  result_pool  = pool;
  return was;
}

mi_node *mi_call (const char *fn, const mi_node *args, mi_pool *pool) {

  const mi_fn_t *e = find_fn(fn);
  if (!e) mi_input_error("fn", NULL, "mieco's core has no function \"%s\".", fn ? fn : "");
  if (args && args->type != MI_T_LIST && args->type != MI_T_NULL)
    mi_input_error("args", NULL, "The arguments of a call must be a list."); // # nocov

  // A handler that calls another function's (a wrapper its method's)
  // keeps the pool. An error leaves these as they are: the next outermost
  // call sets them again (mi_call_reset()).
  mi_pool *outer = result_pool;
  int      outermost = mi_call_depth == 0;
  if (outermost) result_pool = pool;
  mi_call_depth++;

  args = mi_dataset_args(fn, e->args, args);
  if (outermost && *fn != '.') mi_key_say(fn, args);
  mi_node *res = e->run(args);

  mi_call_depth--;
  if (mi_call_depth == 0) result_pool = outer;
  return res;
}

typedef struct { const char *fn; const mi_node *args; mi_node *result; } apart_t;

static void run_apart (void *arg) {
  apart_t *a = (apart_t *) arg;
  a->result = mi_call(a->fn, a->args, NULL);
}

int mi_call_apart (const char *fn, const mi_node *args, mi_node **result, mi_outcome_t *out) {
  apart_t  a   = { fn, args, NULL };
  mi_pool *was = result_pool;
  result_pool = NULL;
  mi_try(run_apart, &a, out);
  result_pool = was;
  *result     = a.result;
  return out->status;
}

void mi_call_reset (void) {
  mi_call_depth = 0;
  result_pool   = NULL;
  mi_try_reset();
  mi_moxi_drop_arrays();
  mi_dataset_let_go();
  mi_moxi_let_go();
}
