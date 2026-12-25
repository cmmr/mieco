// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The frame of a call by name (frame.h): the twins of R's mieco_begin(),
// validate_args(), new_mieco() and mieco_stamp(). Each part names the R
// function that it follows, and its results and messages are that
// function's: tests/full/build/test-native_call.r compares them.

#include "frame.h"
#include "call.h"
#include "cpus.h"
#include "root_midpoint.h"

#include <stdarg.h>
#include <stdio.h>  // vsnprintf


//======================================================
// Text.
//======================================================
const char *mi_text (const char *fmt, ...) {
  va_list ap;
  va_start(ap, fmt);
  int n = vsnprintf(NULL, 0, fmt, ap);
  va_end(ap);
  char *s = (char *) mi_alloc((size_t) n + 1, 1);
  va_start(ap, fmt);
  vsnprintf(s, (size_t) n + 1, fmt, ap);
  va_end(ap);
  return s;
}

// Up to 7 significant digits, as few as give the number to 7; in the
// fixed notation unless the scientific one is shorter.
const char *mi_format (double x) {
  
  if (mi_is_na(x)) return "NA";
  if (mi_isnan(x))    return "NaN";
  if (isinf(x))    return x > 0 ? "Inf" : "-Inf";
  if (x == 0)      return "0";
  
  // "-d.dddddde-dd": the digits, without the zeros they end with, and the
  // exponent.
  char buf[32];
  snprintf(buf, sizeof(buf), "%.6e", x);
  char *e    = strchr(buf, 'e');
  int   expo = atoi(e + 1);
  int   sig  = 7;
  for (char *c = e - 1; *c == '0'; c--) sig--;
  
  int right     = sig - expo - 1 > 0 ? sig - expo - 1 : 0;
  int fixed_len = (expo > 0 ? expo + 1 : 1) + (right ? right + 1 : 0);
  int sci_len   = (sig > 1 ? sig + 1 : 1) + (abs(expo) >= 100 ? 5 : 4);
  
  return fixed_len <= sci_len ? mi_text("%.*f", right, x) : mi_text("%.*e", sig - 1, x);
}


//======================================================
// The names of the metrics (METRICS, R/metrics.r) that
// the native functions compute.
//======================================================
static const struct { const char *id, *name; } METRICS[] = {
  { "ace",               "Abundance-based Coverage Estimator (ACE)" },
  { "berger",            "Berger-Parker Index" },
  { "brillouin",         "Brillouin Index" },
  { "bwpd",              "Balance-Weighted Phylogenetic Diversity (BWPD)" },
  { "chao1",             "Chao1" },
  { "dominance",         "Simpson's Dominance Index" },
  { "faith",             "Faith's Phylogenetic Diversity" },
  { "fisher",            "Fisher's Alpha" },
  { "gini",              "Gini Index" },
  { "goods_coverage",    "Good's Coverage" },
  { "heip",              "Heip's Evenness" },
  { "hill",              "Hill Number" },
  { "hill_phylo",        "Phylogenetic Hill Number" },
  { "inv_simpson",       "Inverse Simpson Index" },
  { "margalef",          "Margalef's Richness Index" },
  { "mcintosh",          "McIntosh Index" },
  { "mcintosh_evenness", "McIntosh's Evenness" },
  { "menhinick",         "Menhinick's Richness Index" },
  { "observed",          "Observed Features" },
  { "pielou",            "Pielou's Evenness" },
  { "renyi",             "Renyi Entropy" },
  { "shannon",           "Shannon Diversity Index" },
  { "shannon_phylo",     "Phylogenetic Entropy (Allen)" },
  { "simpson",           "Gini-Simpson Index" },
  { "simpson_evenness",  "Simpson's Evenness" },
  { "squares",           "Squares Richness Estimator" },
  { "strong",            "Strong's Dominance Index" },
  { "tsallis",           "Tsallis Entropy" },
};
#define N_METRICS (sizeof(METRICS) / sizeof(METRICS[0]))

const char *mi_metric_name (const char *id) {
  for (size_t k = 0; k < N_METRICS; k++)
    if (strcmp(METRICS[k].id, id) == 0) return METRICS[k].name;
  mi_error("Internal error: no metric \"%s\".", id); // # nocov
}

mi_node *mi_frame_metrics (void) {
  mi_pool *pool = mi_result_pool();
  mi_node *id   = mi_node_new(pool, MI_T_STRING, N_METRICS);
  mi_node *name = mi_node_new(pool, MI_T_STRING, N_METRICS);
  for (size_t k = 0; k < N_METRICS; k++) {
    id->v.s[k]   = METRICS[k].id;
    name->v.s[k] = METRICS[k].name;
  }
  mi_node *res = mi_node_new(pool, MI_T_LIST, 2);
  mi_node_set(pool, res, 0, "id",   id);
  mi_node_set(pool, res, 1, "name", name);
  return res;
}


//======================================================
// The limits of the arguments, by name (PARAM_SPECS,
// R/schema_specs.r). INFINITY: none.
//======================================================
static const struct { const char *name; double min, max; } LIMITS[] = {
  { "cpus",   1, INFINITY },
  { "cutoff", 1, INFINITY },
  { "digits", 0, 10 },
  { "q",      0, INFINITY },
  { "theta",  0, 1 },
};
#define N_LIMITS (sizeof(LIMITS) / sizeof(LIMITS[0]))

static void limits_of (const char *name, double *lo, double *hi) {
  for (size_t k = 0; k < N_LIMITS; k++)
    if (strcmp(LIMITS[k].name, name) == 0) {
      *lo = LIMITS[k].min;
      *hi = LIMITS[k].max;
      return;
    }
  mi_error("Internal error: no limits of `%s`.", name); // # nocov
}

mi_node *mi_frame_limits (void) {
  mi_pool *pool = mi_result_pool();
  mi_node *name = mi_node_new(pool, MI_T_STRING, N_LIMITS);
  mi_node *lo   = mi_node_new(pool, MI_T_DOUBLE, N_LIMITS);
  mi_node *hi   = mi_node_new(pool, MI_T_DOUBLE, N_LIMITS);
  for (size_t k = 0; k < N_LIMITS; k++) {
    name->v.s[k] = LIMITS[k].name;
    lo->v.d[k]   = LIMITS[k].min;
    hi->v.d[k]   = LIMITS[k].max;
  }
  mi_node *res = mi_node_new(pool, MI_T_LIST, 3);
  mi_node_set(pool, res, 0, "name", name);
  mi_node_set(pool, res, 1, "min",  lo);
  mi_node_set(pool, res, 2, "max",  hi);
  return res;
}


//======================================================
// Nodes.
//======================================================
mi_node *mi_result_node (const mi_node *node) {
  mi_pool *pool = mi_result_pool();
  // (With no pool, the arguments and the result are both the call's.)
  return pool ? mi_node_copy(pool, node) : (mi_node *) node;
}

mi_node *mi_arg_default (const mi_arg_t *a) {
  switch (a->def) {
    case MI_DEF_NONE:
    case MI_DEF_CPUS:    return NULL;
    case MI_DEF_LOGICAL: return mi_node_logical(NULL, (int) a->num);
    case MI_DEF_INTEGER: return mi_node_integer(NULL, (int) a->num);
    case MI_DEF_DOUBLE:  return mi_node_double(NULL, a->num);
    case MI_DEF_STRING:  return mi_node_string(NULL, a->str); // # nocov: no native function has one yet
  }
  return mi_node_null(NULL);
}

const char *mi_label (const mi_node *x, size_t k) {
  if (x->type == MI_T_STRING) return x->v.s[k];
  const mi_node *levels = mi_node_attr(x, "levels");
  if (x->type != MI_T_INTEGER || !levels || levels->type != MI_T_STRING) return NULL;
  int i = x->v.i[k];
  return i >= 1 && (size_t) i <= levels->n ? levels->v.s[i - 1] : NULL;
}

// A list that grows by one element, with its name if not NULL.
static mi_node *list_add (mi_node *list, const char *name, mi_node *value) {
  mi_pool *pool = mi_result_pool();
  size_t   n    = list ? list->n : 0;
  mi_node *out  = mi_node_new(pool, MI_T_LIST, n + 1);
  for (size_t k = 0; k < n; k++) {
    const mi_node *names = mi_node_attr(list, "names");
    mi_node_set(pool, out, k, names ? names->v.s[k] : NULL, list->v.list[k]);
  }
  mi_node_set(pool, out, n, name, value);
  return out;
}

// is.numeric(): not a factor, a date or a time.
static int is_numeric (const mi_node *x) {
  return x && (x->type == MI_T_INTEGER || x->type == MI_T_DOUBLE) &&
    !mi_node_inherits(x, "factor")  && !mi_node_inherits(x, "Date") &&
    !mi_node_inherits(x, "POSIXt")  && !mi_node_inherits(x, "difftime");
}

// Value k as a double, NA as NA.
static double number_of (const mi_node *x, size_t k) {
  if (x->type == MI_T_DOUBLE) return x->v.d[k];
  return x->v.i[k] == MI_NA_INT ? MI_NA_REAL : x->v.i[k];
}

// 1 if `x` is a single number, not missing, which *out gets.
static int one_number (const mi_node *x, double *out) {
  if (!is_numeric(x) || x->n != 1) return 0;
  *out = number_of(x, 0);
  return !mi_isnan(*out);
}

// ... a whole one, that an integer holds.
static int one_integer (const mi_node *x, int *out) {
  double d;
  if (!one_number(x, &d) || floor(d) != d || fabs(d) > INT_MAX) return 0;
  *out = (int) d;
  return 1;
}


//======================================================
// The record of the call: mieco_begin(), and what it
// keeps of an argument (R/mieco.r).
//======================================================

// mieco_attr(): the `.mieco` list that an argument carries, or NULL.
static const mi_node *mieco_of (const mi_node *x) {
  const mi_node *info = mi_node_attr(x, ".mieco");
  return info && info->type == MI_T_LIST ? info : NULL;
}

static int has_string (const mi_node *x, const char *s) {
  if (x && x->type == MI_T_STRING)
    for (size_t k = 0; k < x->n; k++)
      if (x->v.s[k] && strcmp(x->v.s[k], s) == 0) return 1;
  return 0;
}

// stop_split_input(): a result with several levels, where one is needed.
MI_NORET static void stop_split (const mi_node *x, const char *arg) {
  
  const mi_node *split = mi_node_attr(x, "split");
  if (!split || split->type != MI_T_LIST)
    mi_input_error("x", NULL, "`x` has lost its `split` attribute: use the result as returned.");
  
  const mi_node *by     = mi_node_get(split, "by");
  const mi_node *levels = mi_node_get(split, "levels");
  const mi_node *tested = mi_node_get(levels, "tested");
  const mi_node *names  = levels && levels->type == MI_T_LIST && levels->n ? levels->v.list[0] : mi_node_null(NULL);
  
  // The first level that has a result.
  size_t k = 0;
  while (tested && tested->type == MI_T_LOGICAL && k + 1 < tested->n && tested->v.i[k] != 1) k++;
  const char *first = k < names->n ? mi_label(names, k) : NULL;
  if (!first) first = "?"; // # nocov
  
  const char *what = by && by->type == MI_T_STRING && by->n ? by->v.s[0] : "split";
  mi_input_error(
    arg, NULL, "`%s` is a split result, with %d levels of '%s': give one level's, such as split_level(%s, \"%s\").",
    arg, (int) names->n, what, arg, first );
}

// step_value(): the value as history keeps it, NULL's node for NULL, or C's
// NULL when it is too large to keep.
#define STEP_MAX_LEN 8

static mi_node *step_value (const mi_node *x) {
  
  mi_pool *pool = mi_result_pool();
  
  switch (x->type) {
    
    case MI_T_NULL: return mi_node_null(pool);
    
    // A formula as one line of text.
    case MI_T_FORMULA: {
      const char *s   = x->v.s[0];
      char       *out = (char *) mi_pool_alloc(pool, strlen(s) + 1, 1), *o = out;
      for (;;) {
        s += strspn(s, " \t\r");
        size_t len = strcspn(s, "\n"), keep = len;
        while (keep && strchr(" \t\r", s[keep - 1])) keep--;
        memcpy(o, s, keep);
        o += keep;
        if (!s[len]) break;
        *o++ = ' ';
        s   += len + 1;
      }
      mi_node *node = mi_node_new(pool, MI_T_STRING, 1);
      node->v.s[0]  = out;
      return node;
    }
    
    case MI_T_LOGICAL:
    case MI_T_INTEGER:
    case MI_T_DOUBLE:
    case MI_T_STRING: break;
    
    default: return NULL;
  }
  
  if (x->n > STEP_MAX_LEN || mi_node_attr(x, "dim")) return NULL;
  
  // A factor as its labels.
  if (mi_node_inherits(x, "factor")) {
    mi_node *text = mi_node_new(NULL, MI_T_STRING, x->n);
    for (size_t k = 0; k < x->n; k++) text->v.s[k] = mi_label(x, k);
    x = text;
  }
  
  if (x->type == MI_T_STRING)
    for (size_t k = 0; k < x->n; k++)
      if (x->v.s[k] && strlen(x->v.s[k]) > 200) return NULL;
  
  // Without attributes but names.
  mi_node *bare = mi_node_wrap(NULL, x->type, x->v.any, x->n);
  mi_node *node = mi_node_copy(pool, bare);
  if (mi_node_attr(x, "names")) mi_node_set_attr(pool, node, "names", mi_result_node(mi_node_attr(x, "names")));
  return node;
}

// step_is_default(): whether the value kept is the argument's default.
static int step_is_default (const mi_node *x, const mi_arg_t *a) {
  
  if (x->type == MI_T_NULL)
    return a->def == MI_DEF_NULL || (a->def == MI_DEF_STRING && strcmp(a->str, "auto") == 0);
  if (x->n != 1 || mi_node_attr(x, "names")) return 0;
  
  switch (a->def) {
    case MI_DEF_LOGICAL: return x->type == MI_T_LOGICAL && x->v.i[0] == (int) a->num;
    case MI_DEF_INTEGER:
    case MI_DEF_DOUBLE:  return (x->type == MI_T_INTEGER || x->type == MI_T_DOUBLE) && number_of(x, 0) == a->num;
    case MI_DEF_STRING:  return x->type == MI_T_STRING && x->v.s[0] && strcmp(x->v.s[0], a->str) == 0; // # nocov: no native function has one yet
  }
  return 0;
}

void mi_frame_begin (mi_frame_t *f, const char *fn, const mi_node *args) {
  
  memset(f, 0, sizeof(*f));
  f->fn    = fn;
  f->table = mi_fn_args(fn);
  while (f->table[f->n_args].name) f->n_args++;
  
  // The arguments, by name.
  const mi_node *names = mi_node_attr(args, "names");
  for (size_t k = 0; args && k < args->n; k++) {
    const char *nm = names && names->v.s[k] ? names->v.s[k] : "";
    int         a  = 0;
    while (a < f->n_args && strcmp(f->table[a].name, nm) != 0) a++;
    if (!*nm)
      mi_input_error("args", NULL, "`%s()`: every argument must be named.", fn);
    if (a == f->n_args)
      mi_input_error(nm, NULL, "`%s()` has no argument `%s`.", fn, nm);
    if (f->given[a])
      mi_input_error(nm, NULL, "`%s()`: the argument `%s` is given twice.", fn, nm);
    f->value[a] = args->v.list[k];
    f->given[a] = 1;
  }
  
  // What its history will say of them.
  const char *omitted[MI_MAX_ARGS];
  size_t      n_omit = 0;
  int         first  = 1;
  
  for (int a = 0; a < f->n_args; a++) {
    
    const mi_arg_t *arg = &f->table[a];
    if (!f->given[a]) { f->value[a] = mi_arg_default(arg); continue; }
    // How to compute, not what: never recorded.
    if (arg->def == MI_DEF_CPUS) continue;
    
    const mi_node *val  = f->value[a];
    const mi_node *info = mieco_of(val);
    if (info) {
      if (has_string(mi_node_get(info, "kind"), "split")) stop_split(val, arg->name);
      const mi_node *history = mi_node_get(info, "history");
      if (history && !history->n) history = NULL;
      if (first) {
        f->prior      = history;
        f->prior_norm = mi_node_get(info, "norm");
        first         = 0;
      }
      else if (history) f->inputs = list_add(f->inputs, arg->name, mi_result_node(history));
      continue;
    }
    
    // What the binding made the table from, when history would keep that.
    const mi_node *given = mi_node_attr(val, ".given");
    mi_node       *keep  = step_value(given ? given : val);
    if (!keep) omitted[n_omit++] = arg->name;
    else if (!step_is_default(keep, arg)) f->kept = list_add(f->kept, arg->name, keep);
  }
  
  if (n_omit) {
    f->omitted = mi_node_new(mi_result_pool(), MI_T_STRING, n_omit);
    for (size_t k = 0; k < n_omit; k++) f->omitted->v.s[k] = omitted[k];
  }
}

const mi_node *mi_frame_value (const mi_frame_t *f, const char *name) {
  for (int a = 0; a < f->n_args; a++)
    if (strcmp(f->table[a].name, name) == 0) return f->value[a];
  return NULL; // # nocov
}


//======================================================
// The gate (norm_gate(), R/norms.r): a norm that would
// distort a table that mieco already transformed.
//======================================================

// By NORM_*: the id, the state it leaves the values in, and whether it
// needs counts.
enum { ST_COUNTS, ST_SCALED, ST_HELLINGER, ST_CHISQ, ST_BINARY, ST_LOG };

static const struct { const char *id; int state; } NORM_STEPS[] = {
  { "none",          ST_COUNTS },
  { "percent",       ST_SCALED },
  { "clr",           ST_LOG },
  { "chord",         ST_SCALED },
  { "binary",        ST_BINARY },
  { "rclr",          ST_LOG },
  { "hellinger",     ST_HELLINGER },
  { "log",           ST_LOG },
  { "chisq",         ST_CHISQ },
  { "css",           ST_SCALED },
  { "tmm",           ST_SCALED },
  { "rle",           ST_SCALED },
  { "rle_poscounts", ST_SCALED },
  { "gmpr",          ST_SCALED },
  // Steps that are no norm: of other functions.
  { "qmp",           ST_SCALED },
  { "zeros",         ST_SCALED },
  { "alr",           ST_LOG },
  { "ilr",           ST_LOG },
  { "philr",         ST_LOG },
  { "log_ratio",     ST_LOG },
};
#define N_NORM_STEPS (sizeof(NORM_STEPS) / sizeof(NORM_STEPS[0]))

static const char *const STATE_TEXT[] = {
  "",
  "its samples are rescaled, no longer counts",
  "its values are square roots of proportions",
  "its values are chi-square transformed",
  "its values are presence/absence (0 and 1)",
  "its values are logs or log ratios",
};

static int norm_allowed (int state, int norm) {
  switch (state) {
    case ST_COUNTS:    return 1;
    case ST_SCALED:    return !IS_SF_NORM(norm);
    case ST_HELLINGER: return norm == NORM_CHORD || norm == NORM_BINARY;
    case ST_CHISQ:
    case ST_BINARY:    return norm == NORM_BINARY;
  }
  return 0;
}

static void norm_gate (const mi_node *counts, int norm) {
  
  // The record of a table: another result's is of the counts behind it.
  const mi_node *info = mieco_of(counts);
  const mi_node *kind = info ? mi_node_get(info, "kind") : NULL;
  const mi_node *done = info ? mi_node_get(info, "norm") : NULL;
  if (!has_string(kind, "table") && !has_string(kind, "batch")) return;
  if (!done || done->type != MI_T_STRING) return;
  
  int state = ST_COUNTS;
  for (size_t k = 0; k < done->n; k++)
    for (size_t s = 1; s < N_NORM_STEPS; s++)
      if (done->v.s[k] && strcmp(done->v.s[k], NORM_STEPS[s].id) == 0 &&
          !(state == ST_HELLINGER && s == NORM_CHORD)) // Chord changes nothing.
        state = NORM_STEPS[s].state;
  if (norm_allowed(state, norm)) return;
  
  const char *prior = "";
  for (size_t k = 0; k < done->n; k++)
    prior = mi_text("%s%s'%s'", prior, k ? ", " : "", done->v.s[k] ? done->v.s[k] : "NA");
  
  mi_class_error(
    "mieco_norm_error", "counts",
    "`counts` was already transformed by mieco (%s), so %s: `norm = '%s'` %s. Start from the "
    "untransformed table, or use `norm = 'none'`. If you are sure, remove the record first: "
    "`attr(counts, '.mieco') <- NULL` (see ?mieco_norm).",
    prior, STATE_TEXT[state], NORM_STEPS[norm].id,
    state == ST_SCALED ? "needs counts" : "would distort them" );
}

void mi_frame_norm (mi_frame_t *f, int norm) {
  f->has_norm = 1;
  f->norm     = norm;
}


//======================================================
// The checks (R/validate.r), one per argument name. Each
// reads the argument's value and leaves it in the frame.
//======================================================

static void check_counts (mi_frame_t *f, const mi_node *x) {
  mi_table_read(x, &f->counts);
  if (f->counts.form == MI_TABLE_NONE)
    mi_input_error("counts", NULL, "`counts` must be a valid numeric matrix, with at least one sample and one feature.");
  
  // A table may carry its tree, for a function that needs one.
  for (int a = 0; a < f->n_args; a++)
    if (strcmp(f->table[a].name, "tree") == 0) {
      f->tree_node = f->value[a];
      if (f->tree_node->type == MI_T_NULL) f->tree_node = mi_node_attr(x, "tree");
    }
}

static void check_norm (mi_frame_t *f, const mi_node *x) {
  (void) x;
  if (f->norm != NORM_NONE) norm_gate(mi_frame_value(f, "counts"), f->norm);
}

static void check_margin (mi_frame_t *f, const mi_node *x) {
  // An object, or one sample's values, says itself where its samples are.
  if (f->counts.margin) { f->margin = f->counts.margin; return; }
  double m;
  if (!one_number(x, &m) || (m != 1 && m != 2))
    mi_input_error("margin", NULL, "`margin` must be 1 or 2.");
  f->margin = (int) m;
}

static void check_bias_corrected (mi_frame_t *f, const mi_node *x) {
  if (x->type != MI_T_LOGICAL || x->n != 1 || x->n_attr || x->v.i[0] == MI_NA_INT)
    mi_input_error("bias_corrected", NULL, "`bias_corrected` must be TRUE or FALSE.");
  f->bias_corrected = x->v.i[0];
}

static void check_cpus (mi_frame_t *f, const mi_node *x) {
  int cap, dflt, n;
  double lo, hi;
  cpu_limits(&cap, &dflt);
  if (!x) { f->cpus = dflt; return; }
  limits_of("cpus", &lo, &hi);
  if (!one_integer(x, &n) || n < lo)
    mi_input_error("cpus", NULL, "`cpus` must be an integer greater than 0.");
  // No more threads than the process may use.
  f->cpus = n < cap ? n : cap;
}

static void check_cutoff (mi_frame_t *f, const mi_node *x) {
  double lo, hi;
  limits_of("cutoff", &lo, &hi);
  if (!one_integer(x, &f->cutoff) || f->cutoff < lo)
    mi_input_error("cutoff", NULL, "`cutoff` must be a positive integer.");
}

static void check_digits (mi_frame_t *f, const mi_node *x) {
  double lo, hi;
  limits_of("digits", &lo, &hi);
  if (!one_integer(x, &f->digits) || f->digits < lo || f->digits > hi)
    mi_input_error("digits", NULL, "`digits` must be an integer between %g and %g.", lo, hi);
}

static void check_q (mi_frame_t *f, const mi_node *x) {
  double lo, hi;
  limits_of("q", &lo, &hi);
  if (!one_number(x, &f->q) || f->q < lo)
    mi_input_error("q", NULL, "`q` must be a single number of at least %g (Inf is allowed).", lo);
}

static void check_theta (mi_frame_t *f, const mi_node *x) {
  double lo, hi;
  limits_of("theta", &lo, &hi);
  if (!one_number(x, &f->theta) || f->theta < lo || f->theta > hi)
    mi_input_error("theta", NULL, "`theta` must be a single number between %g and %g.", lo, hi);
}

static void check_tree (mi_frame_t *f, const mi_node *x) {
  (void) x;
  const char *why = mi_tree_read(f->tree_node, &f->counts, f->margin, &f->tree);
  if (why)
    mi_input_error("tree", NULL, "`tree` is not a valid phylo object, or its tips are not the features of `counts` (%s).", why);
}

// In validate_args()'s order: the four that others need first, then by name.
static const struct {
  const char *name;
  void      (*check)(mi_frame_t *f, const mi_node *x);
} CHECKS[] = {
  { "counts",         check_counts },
  { "norm",           check_norm },
  { "margin",         check_margin },
  { "bias_corrected", check_bias_corrected },
  { "cpus",           check_cpus },
  { "cutoff",         check_cutoff },
  { "digits",         check_digits },
  { "q",              check_q },
  { "theta",          check_theta },
  { "tree",           check_tree },
};
#define N_CHECKS (sizeof(CHECKS) / sizeof(CHECKS[0]))

void mi_validate_args (mi_frame_t *f) {
  int done = 0;
  for (size_t k = 0; k < N_CHECKS; k++) {
    if (f->has_norm && CHECKS[k].check == check_norm) check_norm(f, NULL);
    for (int a = 0; a < f->n_args; a++)
      if (strcmp(f->table[a].name, CHECKS[k].name) == 0) {
        CHECKS[k].check(f, f->value[a]);
        done++;
      }
  }
  if (done != f->n_args) mi_error("Internal error: `%s()` has an argument without a check.", f->fn); // # nocov
}

void mi_assert_integer_counts (const mi_frame_t *f) {
  const mi_node *x  = f->counts.values;
  int            ok = 1;
  if (x->type == MI_T_DOUBLE) {
    for (size_t k = 0; k < x->n && ok; k++) ok = mi_isfinite(x->v.d[k]) && floor(x->v.d[k]) == x->v.d[k];
  }
  else if (x->type == MI_T_INTEGER || x->type == MI_T_LOGICAL) {
    for (size_t k = 0; k < x->n && ok; k++) ok = x->v.i[k] != MI_NA_INT;
  }
  // (R's own message, from `counts %% 1`.)
  else mi_error("non-numeric argument to binary operator");
  
  if (!ok) mi_input_error("counts", NULL, "`counts` must be whole numbers (integers).");
}

void mi_warn_unrooted (const mi_frame_t *f) {
  double b[3];   // The root's children, and the two farthest tips.
  if (root_balance(f->tree.edge, f->tree.n_edges, f->tree.length, f->tree.n_tips, b)) return; // # nocov
  if (b[0] >= 3 && b[1] - b[2] > 1e-8 * fabs(b[1]))
    mi_warning(
      "`tree` looks unrooted: its root has %d children and is not at the midpoint, so the result "
      "depends on where the tree was rooted. Root it first, e.g. with root_midpoint().", (int) b[0] );
}


//======================================================
// Results: new_mieco(), mieco_stamp(), step_history(),
// plots_of() and set_mieco() (R/mieco.r).
//======================================================

static mi_node *strings (const char *const *x, const char *before) {
  size_t n = 0, b = before ? 1 : 0;
  while (x[n]) n++;
  mi_node *node = mi_node_new(mi_result_pool(), MI_T_STRING, n + b);
  if (before) node->v.s[0] = before;
  for (size_t k = 0; k < n; k++) node->v.s[k + b] = x[k];
  return node;
}

void mi_new_mieco (
    const mi_frame_t *f, mi_node *x, const char *const *kind,
    const char *title, const char *norm, const char *const *base ) {
  
  mi_pool *pool = mi_result_pool();
  mi_node_set_attr(pool, x, "class", strings(base, "mieco"));
  
  mi_node *info = list_add(NULL, "fn", mi_node_string(pool, f->fn));
  info = list_add(info, "kind",  strings(kind, NULL));
  info = list_add(info, "title", mi_node_string(pool, title));
  
  // What was done to the counts: before this call, and by it.
  size_t np = f->prior_norm && f->prior_norm->type == MI_T_STRING ? f->prior_norm->n : 0;
  if (np || norm) {
    mi_node *done = mi_node_new(pool, MI_T_STRING, np + (norm ? 1 : 0));
    for (size_t k = 0; k < np; k++) done->v.s[k] = mi_pool_string(pool, f->prior_norm->v.s[k]);
    if (norm) done->v.s[np] = norm; // # nocov: no native function has a `norm` argument yet
    info = list_add(info, "norm", done);
  }
  
  mi_node *step = list_add(NULL, "fn", mi_node_string(pool, f->fn));
  if (f->kept)    step = list_add(step, "args",    f->kept);
  if (f->omitted) step = list_add(step, "omitted", f->omitted);
  if (f->inputs)  step = list_add(step, "inputs",  f->inputs);
  mi_node *history = f->prior ? mi_result_node(f->prior) : NULL;
  info = list_add(info, "history", list_add(history, NULL, step));
  mi_node_set_attr(pool, x, ".mieco", info);
}
