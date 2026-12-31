// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The frame of a call by name (frame.h): the twins of R's mieco_begin(),
// validate_args(), new_mieco() and mieco_stamp(). Each part names the R
// function that it follows, and its results and messages are that
// function's: tests/full/build/test-native_call.r compares them.

#include "frame.h"
#include "frame_data.h"
#include "call.h"
#include "cpus.h"
#include "eco.h"
#include "root_midpoint.h"
#include "study_keys.h"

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
  if (n < 0) return ""; // # nocov: longer than an int says
  char *s = (char *) mi_alloc((size_t) n + 1, 1);
  va_start(ap, fmt);
  mi_vsnprintf(s, (size_t) n + 1, fmt, ap);
  va_end(ap);
  return s;
}

// Up to `digits` significant digits, as few as give the number to as many;
// in the fixed notation unless the scientific one is shorter.
static const char *number_text (double x, int digits) {
  
  if (mi_is_na(x)) return "NA";
  if (mi_isnan(x))    return "NaN";
  if (isinf(x))    return x > 0 ? "Inf" : "-Inf";
  if (x == 0)      return "0";
  
  // "-d.dddddde-dd": the digits, without the zeros they end with, and the
  // exponent.
  char buf[32];
  snprintf(buf, sizeof(buf), "%.*e", digits - 1, x);
  char *e    = strchr(buf, 'e');
  int   expo = atoi(e + 1);
  int   sig  = digits;
  for (char *c = e - 1; *c == '0'; c--) sig--;
  
  int right     = sig - expo - 1 > 0 ? sig - expo - 1 : 0;
  int fixed_len = (expo > 0 ? expo + 1 : 1) + (right ? right + 1 : 0);
  int sci_len   = (sig > 1 ? sig + 1 : 1) + (abs(expo) >= 100 ? 5 : 4);
  
  return fixed_len <= sci_len ? mi_text("%.*f", right, x) : mi_text("%.*e", sig - 1, x);
}

const char *mi_format       (double x) { return number_text(x, 7); }

// Finite numbers other than 0, in one notation with as many decimals each.
const char *const *mi_format_all (const double *x, int n) {
  const char **out = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
  int          left = 1, right = 0, sig = 1, wide = 4;
  for (int k = 0; k < n; k++) {
    char buf[32];
    snprintf(buf, sizeof(buf), "%.*e", 6, x[k]);
    char *e = strchr(buf, 'e');
    int   expo = atoi(e + 1), s = 7;
    for (char *c = e - 1; *c == '0'; c--) s--;
    if (expo + 1 > left)     left  = expo + 1;
    if (s - expo - 1 > right) right = s - expo - 1;
    if (s > sig)             sig   = s;
    if (abs(expo) >= 100)    wide  = 5;
  }
  int fixed = left + (right ? right + 1 : 0) <= (sig > 1 ? sig + 1 : 1) + wide;
  for (int k = 0; k < n; k++) out[k] = fixed ? mi_text("%.*f", right, x[k]) : mi_text("%.*e", sig - 1, x[k]);
  return out;
}
const char *mi_format_to    (double x, int digits) { return number_text(x, digits); }
const char *mi_as_character (double x) { return number_text(x, 15); }


//======================================================
// The limits of the arguments, by name: those of
// frame_tables.c. INFINITY: none.
//======================================================
static void limits_of (const char *name, double *lo, double *hi) {
  for (size_t k = 0; MI_LIMITS[k].name; k++)
    if (strcmp(MI_LIMITS[k].name, name) == 0) {
      *lo = MI_LIMITS[k].min;
      *hi = MI_LIMITS[k].max;
      return;
    }
  mi_error("Internal error: no limits of `%s`.", name); // # nocov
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
    case MI_DEF_STRING:  return mi_node_string(NULL, a->str);
    case MI_DEF_FORMULA: {
      mi_node *x = mi_node_string(NULL, a->str);
      x->type = MI_T_FORMULA;
      mi_node_set_attr(NULL, x, "class", mi_node_string(NULL, "formula"));
      return x;
    }
    case MI_DEF_CHOICES: {
      size_t n = 0;
      while (mi_word(a->str, (int) n)) n++;
      mi_node *x = mi_node_new(NULL, MI_T_STRING, n);
      for (size_t k = 0; k < n; k++) x->v.s[k] = mi_word(a->str, (int) k);
      return x;
    }
    case MI_DEF_OR_NA: {
      size_t n = 0;
      while (mi_word(a->str, (int) n)) n++;
      mi_node *x = mi_node_new(NULL, MI_T_STRING, n + 1);
      for (size_t k = 0; k < n; k++) x->v.s[k + 1] = mi_word(a->str, (int) k);
      return x;
    }
    case MI_DEF_NUMBERS: {
      int n = 0;
      while (mi_word(a->str, n)) n++;
      mi_node *x = mi_node_new(NULL, MI_T_DOUBLE, (size_t) n);
      for (int k = 0; k < n; k++) x->v.d[k] = atof(mi_word(a->str, k));   // (Whole numbers.)
      return x;
    }
    case MI_DEF_LIST:    return mi_node_new(NULL, MI_T_LIST, 0);
    case MI_DEF_FLAGS: {
      mi_node *x = mi_node_new(NULL, MI_T_LOGICAL, 2);
      x->v.i[0] = 0;
      x->v.i[1] = 1;
      return x;
    }
    case MI_DEF_TWO: {
      mi_node *x = mi_node_new(NULL, MI_T_DOUBLE, 2);
      x->v.d[0] = a->num;
      x->v.d[1] = a->to;
      return x;
    }
    case MI_DEF_SEQ: {
      int      n = (int) ((a->to - a->num) / a->by + 1e-10);
      mi_node *x = mi_node_new(NULL, MI_T_DOUBLE, (size_t) n + 1);
      for (int k = 0; k <= n; k++) {
        x->v.d[k] = a->num + k * a->by;
        if (x->v.d[k] > a->to) x->v.d[k] = a->to;
      }
      return x;
    }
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
int mi_is_numeric (const mi_node *x) {
  return x && (x->type == MI_T_INTEGER || x->type == MI_T_DOUBLE) &&
    !mi_node_inherits(x, "factor")  && !mi_node_inherits(x, "Date") &&
    !mi_node_inherits(x, "POSIXt")  && !mi_node_inherits(x, "difftime");
}

// Value k as a double, NA as NA.
static double number_of (const mi_node *x, size_t k) {
  if (x->type == MI_T_DOUBLE) return x->v.d[k];
  return x->v.i[k] == MI_NA_INT ? MI_NA_REAL : x->v.i[k];
}

int mi_one_number (const mi_node *x, double *out) {
  if (!mi_is_numeric(x) || x->n != 1) return 0;
  *out = number_of(x, 0);
  return !mi_isnan(*out);
}

// ... a whole one, that an integer holds.
static int one_integer (const mi_node *x, int *out) {
  double d;
  if (!mi_one_number(x, &d) || floor(d) != d || fabs(d) > INT_MAX) return 0;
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
  // (Of several choices, all of them or the first.)
  if (a->def == MI_DEF_CHOICES) {
    if (x->type != MI_T_STRING || !x->n || mi_node_attr(x, "names")) return 0;
    for (size_t k = 0; k < x->n; k++) {
      const char *w = mi_word(a->str, (int) k);
      if (!w || !x->v.s[k] || strcmp(w, x->v.s[k]) != 0) return 0;
    }
    return x->n == 1 || !mi_word(a->str, (int) x->n);
  }
  if (a->def == MI_DEF_FLAGS) return x->type == MI_T_LOGICAL && x->n == 2 && !mi_node_attr(x, "names") && !x->v.i[0] && x->v.i[1] == 1;
  if (a->def == MI_DEF_TWO) return mi_is_numeric(x) && x->n == 2 && !mi_node_attr(x, "names") && number_of(x, 0) == a->num && number_of(x, 1) == a->to;
  if ((a->def == MI_DEF_SEQ || a->def == MI_DEF_NUMBERS) && mi_is_numeric(x) && !mi_node_attr(x, "names")) {
    const mi_node *own  = mi_arg_default(a);
    int            same = own->n == x->n;
    for (size_t k = 0; same && k < x->n; k++) same = number_of(x, k) == own->v.d[k];
    return same;
  }
  if (x->n != 1 || mi_node_attr(x, "names")) return 0;
  
  switch (a->def) {
    case MI_DEF_LOGICAL: return x->type == MI_T_LOGICAL && x->v.i[0] == (int) a->num;
    case MI_DEF_INTEGER:
    case MI_DEF_DOUBLE:  return (x->type == MI_T_INTEGER || x->type == MI_T_DOUBLE) && number_of(x, 0) == a->num;
    case MI_DEF_STRING:  return x->type == MI_T_STRING && x->v.s[0] && strcmp(x->v.s[0], a->str) == 0;
  }
  return 0;
}

// ... or that value itself.
static int same_value (const mi_node *x, const mi_node *own) {
  double a, b;
  return mi_node_identical(x, own) || (mi_one_number(x, &a) && mi_one_number(own, &b) && a == b && !mi_node_attr(x, "names") && !mi_node_attr(own, "names"));
}

// Whether the function reads a result of several levels: SPLIT_READERS
// (R/split.r), those of them that are here.
static int reads_split (const char *fn) {
  static const char *const READERS[] = { "pairwise_letters", "ord_biplot", "envfit", "alpha_table", "da_table", "split_level", "methods_text" };
  for (int k = 0; k < 7; k++) if (strcmp(READERS[k], fn) == 0) return 1;
  return 0;
}

// check_count() (R/validate.r) of every argument given that counts something: before
// anything is allocated for it.
static void check_sizes (const mi_frame_t *f) {
  for (const mi_count_t *c = MI_COUNT_LIMITS; c->fn; c++) {
    if (strcmp(c->fn, f->fn) != 0) continue;
    for (int a = 0; a < f->n_args; a++) {
      const mi_node *x = f->value[a];
      if (!f->given[a] || strcmp(f->table[a].name, c->arg) != 0 || !mi_is_numeric(x) || mi_node_attr(x, "dim")) continue;
      for (size_t k = 0; k < x->n; k++) {
        double v = number_of(x, k);
        if (mi_isfinite(v) && v > c->most) mi_input_error(c->arg, NULL, "`%s` must be at most %s.", c->arg, mi_big_number(c->most));
      }
    }
  }
}

void mi_frame_begin (mi_frame_t *f, const char *fn, const mi_node *args) {
  
  memset(f, 0, sizeof(*f));
  f->fn    = fn;
  // (The function that the user called, when it called this one.)
  const mi_node *caller = mi_node_attr(args, ".caller");
  f->caller = caller ? caller->v.s[0] : fn;
  f->table = mi_fn_args(fn);
  int has_dots = 0;
  while (f->table[f->n_args].name) has_dots |= strcmp(f->table[f->n_args++].name, "...") == 0;
  
  // The arguments, by name. (`.predict_splsda` is a method of predict().)
  const char    *shown = strncmp(fn, ".predict", 8) == 0 ? "predict" : fn;
  const mi_node *names = mi_node_attr(args, "names");
  for (size_t k = 0; args && k < args->n; k++) {
    const char *nm = names && names->v.s[k] ? names->v.s[k] : "";
    int         a  = 0;
    while (a < f->n_args && strcmp(f->table[a].name, nm) != 0) a++;
    if (a == f->n_args && has_dots) {
      f->dots = list_add(f->dots, nm, args->v.list[k]);
      continue;
    }
    if (!*nm)
      mi_input_error("args", NULL, "`%s()`: every argument must be named.", shown);
    if (a == f->n_args)
      mi_input_error(nm, NULL, "`%s()` has no argument `%s`.", shown, nm);
    if (f->given[a])
      mi_input_error(nm, NULL, "`%s()`: the argument `%s` is given twice.", shown, nm);
    f->value[a] = strcmp(nm, "data") == 0 ? mi_columns_named(args->v.list[k]) : args->v.list[k];
    f->given[a] = 1;
  }
  
  // What its history will say of them.
  const char    **omitted = (const char **) mi_alloc((size_t) f->n_args + (args ? args->n : 0) + 1, sizeof(char *));
  const mi_node  *lhs     = NULL;
  size_t          n_omit  = 0;
  int             first   = 1;
  int             n_dots  = f->dots ? (int) f->dots->n : 0;
  
  // (Those in `...` without a name: a result's history alone.)
  for (int k = 0; k < n_dots; k++) {
    const mi_node *info = mieco_of(f->dots->v.list[k]), *history = info ? mi_node_get(info, "history") : NULL;
    if (!*mi_node_attr(f->dots, "names")->v.s[k] && history && history->n) f->inputs = list_add(f->inputs, mi_text("..%d", k + 1), mi_result_node(history));
  }
  
  for (int a = 0; a < f->n_args + n_dots; a++) {
    
    // (Those in `...` with one are recorded as the function's own are.)
    int             dot   = a - f->n_args;
    const mi_arg_t  extra = { dot < 0 ? NULL : mi_node_attr(f->dots, "names")->v.s[dot], MI_DEF_NONE, 0, NULL, 0, 0 };
    const mi_arg_t *arg   = dot < 0 ? &f->table[a] : &extra;
    const mi_node  *own   = arg->def == MI_DEF_OF_FIRST ? mi_node_attr(f->value[0], arg->str)
                                : arg->def == MI_DEF_OF ? mi_frame_value(f, arg->str) : NULL;
    if (dot < 0 && !f->given[a]) { f->value[a] = own ? own : mi_arg_default(arg); continue; }
    if (dot >= 0 && !*arg->name) continue;
    // How to compute, not what: never recorded. Nor what the binding found in
    // another argument (the metadata of an object that `counts` was).
    const mi_node *val  = dot < 0 ? f->value[a] : f->dots->v.list[dot];
    if (arg->def == MI_DEF_CPUS || strcmp(arg->name, "cpus") == 0 || strcmp(arg->name, "warn") == 0 || mi_node_attr(val, ".found")) continue;
    
    // (What was a formula's left side: history has the formula, and below, that
    // of the value.)
    const mi_node *info = mieco_of(val), *formula = mi_node_attr(val, ".lhs");
    if (formula) lhs = info;
    if (info && !formula) {
      if (has_string(mi_node_get(info, "kind"), "split") && !reads_split(fn)) stop_split(val, arg->name);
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
    mi_node       *keep  = step_value(formula ? formula : given ? given : val);
    if (!keep) omitted[n_omit++] = arg->name;
    else if (own ? !same_value(keep, own) : !step_is_default(keep, arg)) f->kept = list_add(f->kept, arg->name, keep);
  }
  
  check_sizes(f);
  mi_key_marks(args, NULL, &f->keys);
  f->no_keys = mi_node_attr(args, ".no_keys");

  if (lhs && !f->prior && !f->prior_norm) {   // mieco_adopt()
    const mi_node *history = mi_node_get(lhs, "history");
    f->prior      = history && history->n ? history : NULL;
    f->prior_norm = mi_node_get(lhs, "norm");
  }

  // Sample metadata with its samples as row names (`given` can be a table of it).
  for (int a = 0; a < f->n_args && a < MI_MAX_ARGS; a++)
    if ((strcmp(f->table[a].name, "data") == 0 || strcmp(f->table[a].name, "given") == 0) && f->given[a]) f->value[a] = mi_sample_data(f->value[a]);
  
  if (n_omit) {
    f->omitted = mi_node_new(mi_result_pool(), MI_T_STRING, n_omit);
    for (size_t k = 0; k < n_omit; k++) f->omitted->v.s[k] = mi_pool_string(mi_result_pool(), omitted[k]);
  }
}

// What "auto" chose, in the history: in place of what was given, or last.
static void record_auto (mi_frame_t *f, const char *arg, mi_node *value) {
  const mi_node *names = f->kept ? mi_node_attr(f->kept, "names") : NULL;
  for (size_t k = 0; names && k < names->n; k++) if (strcmp(names->v.s[k], arg) == 0) { f->kept->v.list[k] = value; return; }
  if (!f->kept) f->kept_last = 1;   // (R appends `args` to a step that has none.)
  f->kept = list_add(f->kept, arg, value);
}

void mi_record_auto (mi_frame_t *f, const char *arg, mi_node *value) { record_auto(f, arg, value); }

void mi_say_auto (mi_frame_t *f, const char *arg, double shown, const char *why, double value) {
  if (f->said && strcmp(f->said, arg) == 0) return;
  f->said = arg;
  record_auto(f, arg, mi_node_double(mi_result_pool(), value));
  mi_message_t m = {
    mi_text("%s = %s: %s.", arg, mi_format(shown), why), "mieco_auto", f->caller, arg, mi_node_double(NULL, shown), 0 };
  mi_message(&m);
}

void mi_say_chosen (mi_frame_t *f, const char *arg, const char *line, mi_node *value) {
  // (Of a value that history has in another form, `.record`.)
  const mi_node *record = mi_node_attr(value, ".record");
  mi_node       *keep   = record && record->type == MI_T_NULL ? NULL : step_value(record ? record : value);
  if (keep) record_auto(f, arg, keep);
  mi_message_t m = { line, "mieco_auto", f->caller, arg, value, 0 };
  mi_message(&m);
}

void mi_step_tables (mi_frame_t *f, const char *arg, const char *prefix) {
  const mi_node *x = mi_frame_value(f, arg), *names = mi_node_attr(x, "names");
  if (!x || x->type != MI_T_LIST || mi_node_attr(x, "class") || !x->n) return;
  mi_node *nm = mi_node_new(mi_result_pool(), MI_T_STRING, x->n);
  for (size_t k = 0; k < x->n; k++) {
    nm->v.s[k] = mi_pool_string(mi_result_pool(), names ? names->v.s[k] ? names->v.s[k] : "" : mi_text("%s%d", prefix, (int) k + 1));
    if (!*nm->v.s[k]) return;
    for (size_t j = 0; j < k; j++) if (strcmp(nm->v.s[j], nm->v.s[k]) == 0) return;
  }
  for (size_t k = 0; k < x->n; k++) {
    const mi_node *info = mieco_of(x->v.list[k]), *history = info ? mi_node_get(info, "history") : NULL;
    if (history && history->n) f->inputs = list_add(f->inputs, nm->v.s[k], mi_result_node(history));
  }
  f->tables = nm;
}

const mi_node *mi_frame_value (const mi_frame_t *f, const char *name) {
  for (int a = 0; a < f->n_args; a++)
    if (strcmp(f->table[a].name, name) == 0) return a < MI_MAX_ARGS ? f->value[a] : f->more[a - MI_MAX_ARGS];
  return NULL;
}


//======================================================
// The gate (norm_gate(), R/norms.r): a norm that would
// distort a table that mieco already transformed.
//======================================================

// By NORM_*: the id, and the state it leaves the values in.
enum { ST_SAME = -1, ST_COUNTS, ST_SCALED, ST_HELLINGER, ST_CHISQ, ST_BINARY, ST_LOG };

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
  { "rarefy",        ST_SAME },
};
#define STEP_RAREFY (N_NORM_STEPS - 1)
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
    case ST_SCALED:    return !IS_SF_NORM(norm) && norm != (int) STEP_RAREFY;
    case ST_HELLINGER: return norm == NORM_CHORD || norm == NORM_BINARY;
    case ST_CHISQ:
    case ST_BINARY:    return norm == NORM_BINARY;
  }
  return 0;
}

// `norm`: of NORM_STEPS. `step`: how the error calls it, or NULL for the
// argument `norm`.
static void norm_gate (const mi_node *counts, int norm, const char *step) {
  
  // The record of a table: another result's is of the counts behind it.
  const mi_node *info = mieco_of(counts);
  const mi_node *kind = info ? mi_node_get(info, "kind") : NULL;
  const mi_node *done = info ? mi_node_get(info, "norm") : NULL;
  if (!has_string(kind, "table") && !has_string(kind, "batch")) return;
  if (!done || done->type != MI_T_STRING) return;
  
  int state = ST_COUNTS;
  for (size_t k = 0; k < done->n; k++)
    for (size_t s = 1; s < N_NORM_STEPS; s++)
      if (done->v.s[k] && strcmp(done->v.s[k], NORM_STEPS[s].id) == 0 && NORM_STEPS[s].state != ST_SAME &&
          !(state == ST_HELLINGER && s == NORM_CHORD)) // Chord changes nothing.
        state = NORM_STEPS[s].state;
  if (norm_allowed(state, norm)) return;
  
  const char *prior = "";
  for (size_t k = 0; k < done->n; k++)
    prior = mi_text("%s%s'%s'", prior, k ? ", " : "", done->v.s[k] ? done->v.s[k] : "NA");
  
  mi_class_error(
    "mieco_norm_error", "counts",
    "`counts` was already transformed by mieco (%s), so %s: %s %s. Start from the untransformed table%s. "
    "If you are sure, remove the record first: `attr(counts, '.mieco') <- NULL` (see ?mieco_norm).",
    prior, STATE_TEXT[state], step ? step : mi_text("`norm = '%s'`", NORM_STEPS[norm].id),
    state == ST_SCALED ? "needs counts" : "would distort them", step ? "" : ", or use `norm = 'none'`" );
}

void mi_step_gate (const mi_frame_t *f, const char *id, const char *step) {
  size_t k = 0;
  while (k < N_NORM_STEPS && strcmp(NORM_STEPS[k].id, id) != 0) k++;
  norm_gate(mi_frame_value(f, "counts"), (int) k, step);
}

const char *mi_norm_id (int norm) {
  return NORM_STEPS[norm].id;
}

// The norms' codes in the order of list_norms(), which the error follows.
static const int NORM_CHOICES[] = {
  NORM_NONE, NORM_PERCENT, NORM_CHORD, NORM_HELLINGER, NORM_BINARY, NORM_CLR, NORM_RCLR, NORM_LOG,
  NORM_CHISQ, NORM_CSS, NORM_TMM, NORM_RLE, NORM_RLE_POSCOUNTS, NORM_GMPR };
#define N_NORMS (sizeof(NORM_CHOICES) / sizeof(NORM_CHOICES[0]))

// `x` in lower case as `id`, or as the start of it.
static int starts (const char *x, const char *id, int whole) {
  size_t n = 0;
  for (; x[n]; n++) {
    char c = x[n] >= 'A' && x[n] <= 'Z' ? (char) (x[n] - 'A' + 'a') : x[n];
    if (c != id[n]) return 0;
  }
  return n > 0 && (!whole || !id[n]);
}
int mi_starts (const char *x, const char *id) { return starts(x, id, 0); }

// norm_id() (R/validate.r), for what as.character() makes one string of.
int mi_norm_starting (const mi_node *x) {

  // (Every choice, as an argument's default may list them: the first.)
  if (x->type == MI_T_STRING && x->n == N_NORMS) {
    size_t k = 0;
    while (k < N_NORMS && x->v.s[k] && starts(x->v.s[k], mi_norm_id(NORM_CHOICES[k]), 1)) k++;
    if (k == N_NORMS) return NORM_CHOICES[0];
  }

  if (x->type == MI_T_LIST && x->n == 1 && x->v.list[0]->type == MI_T_STRING) x = x->v.list[0];
  if (x->n != 1) return -1;
  const char *s = x->type == MI_T_LANGUAGE ? x->v.s[0] : mi_label(x, 0);
  if (!s) return -1;

  int hit = -1, hits = 0;
  for (size_t k = 0; k < N_NORMS; k++) {
    const char *id = mi_norm_id(NORM_CHOICES[k]);
    if (starts(s, id, 1)) return NORM_CHOICES[k];
    if (starts(s, id, 0)) { hit = NORM_CHOICES[k]; hits++; }
  }
  return hits == 1 ? hit : -1;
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
  if (!f->has_norm) {
    f->norm = mi_norm_starting(x);
    if (f->norm < 0) {
      const char *ids = "";
      for (size_t k = 0; k < N_NORMS; k++)
        ids = mi_text("%s%s\"%s\"", ids, k ? ", " : "", mi_norm_id(NORM_CHOICES[k]));
      mi_input_error("norm", NULL, "`norm` must be one of %s.", ids);
    }
  }
  // (normalize(), whose `norm` is all that it does, can't be told to leave it out.)
  if (f->norm != NORM_NONE)
    norm_gate(mi_frame_value(f, "counts"), f->norm, strcmp(f->fn, "normalize") == 0 ? mi_text("`norm = '%s'`", mi_norm_id(f->norm)) : NULL);
}

int mi_any_negative (const mi_frame_t *f) {
  size_t        n;
  const double *v = mi_table_values(&f->counts, &n);
  if (v) for (size_t k = 0; k < n; k++) if (v[k] < 0) return 1;
  return 0;
}

int mi_is_auto (const mi_node *x) {
  return x->type == MI_T_NULL ||
    (x->type == MI_T_STRING && x->n == 1 && !x->n_attr && x->v.s[0] && strcmp(x->v.s[0], "auto") == 0);
}

// Beside a pseudocount of 1e12, counts are all the same number but for its last digits, and
// their log ratios are those digits' rounding.
void mi_pseudocount_fits (const mi_frame_t *f, double pc) {
  size_t        n;
  const double *v = mi_table_values(&f->counts, &n);
  double        largest = 0;
  for (size_t k = 0; v && k < n; k++) if (v[k] > largest) largest = v[k];
  if (largest > 0 && pc > 1000 * largest)
    mi_input_error("pseudocount", NULL, "`pseudocount` (%g) is more than 1,000 times the largest value of `counts` (%g), which would drown what they differ by.", pc, largest);
}

// log_pseudocount() (R/validate.r).
double mi_log_pseudocount (mi_frame_t *f, const mi_node *x, const char *what, int ok) {

  // (A matrix of lists: R's own message, from where it adds or takes the least.)
  static const char *const LIST = "invalid 'type' (list) of argument";
  size_t        n;
  int           list = f->counts.values->type == MI_T_LIST;
  const double *v    = mi_table_values(&f->counts, &n);
  if (list && !v) mi_error("%s", LIST);
  double        lo = INFINITY, hi = -INFINITY, least = INFINITY;
  size_t        nonzero = 0;
  int           finite  = v != NULL && n > 0;
  for (size_t k = 0; k < n && finite; k++) {
    if (!mi_isfinite(v[k]))           finite = 0;
    if (v[k] < lo)                 lo = v[k];
    if (v[k] > hi)                 hi = v[k];
    if (v[k] > 0 && v[k] < least)  least = v[k];
    if (v[k] != 0)                 nonzero++;
  }

  if (!finite)  mi_input_error("counts", NULL, "`counts` contains non-finite values; cannot perform %s.", what);
  if (lo < 0)   mi_input_error("counts", NULL, "`counts` contains negative values; cannot perform %s.", what);
  if (hi == 0)  mi_input_error("counts", NULL, "`counts` contains only zeros; cannot perform %s.", what);
  if (lo == hi && !(ok & MI_PC_CONSTANT))
                mi_input_error("counts", NULL, "`counts` contains a single unique value; cannot perform %s.", what);

  if (!mi_is_auto(x)) {
    double pc;
    if (!mi_one_number(x, &pc) || !mi_isfinite(pc) || pc < 0 || (pc == 0 && !(ok & MI_PC_ZERO)))
      mi_input_error("pseudocount", NULL, "`pseudocount` must be a single %s number, or \"auto\".", ok & MI_PC_ZERO ? "non-negative" : "positive");
    mi_pseudocount_fits(f, pc);
    return pc;
  }

  // No zeros, stored or left out of a sparse table: none is needed.
  if (lo != 0 && nonzero >= (double) f->counts.n_rows * f->counts.n_cols) return 0;

  if (list) mi_error("%s", LIST);
  double pc = mi_fprec(least / 2, 2);
  mi_say_auto(f, "pseudocount", pc, "half the smallest value above zero", pc);
  return pc;
}

static void check_pseudocount (mi_frame_t *f, const mi_node *x) {

  f->pseudocount = 0;
  if (f->norm == NORM_CLR || f->norm == NORM_LOG) {
    f->pseudocount = mi_log_pseudocount(f, x, f->norm == NORM_CLR ? "CLR normalization" : "log normalization", 0);
    return;
  }

  // What other norms can't take: square roots of negative values, and size
  // factors of what is no count.
  const char *what =
      f->norm == NORM_HELLINGER     ? "Hellinger"
    : f->norm == NORM_CHISQ         ? "chi-square"
    : f->norm == NORM_CSS           ? "CSS"
    : f->norm == NORM_TMM           ? "TMM"
    : f->norm == NORM_RLE           ? "RLE"
    : f->norm == NORM_RLE_POSCOUNTS ? "RLE (poscounts)"
    : f->norm == NORM_GMPR          ? "GMPR" : NULL;
  if (what && mi_any_negative(f))
    mi_input_error("counts", NULL, "`counts` contains negative values; cannot perform %s normalization.", what);
}

static void check_margin (mi_frame_t *f, const mi_node *x) {
  // An object, or one sample's values, says itself where its samples are.
  if (f->counts.margin) { f->margin = f->counts.margin; return; }
  double m;
  if (!mi_one_number(x, &m) || (m != 1 && m != 2))
    mi_input_error("margin", NULL, "`margin` must be 1 or 2.");
  f->margin = (int) m;
}

// What R's as.numeric() makes of numbers, true and false of any class.
static int as_one_number (const mi_node *x, double *out) {
  if (x->n != 1 || (x->type != MI_T_LOGICAL && x->type != MI_T_INTEGER && x->type != MI_T_DOUBLE)) return 0;
  *out = number_of(x, 0);
  return !mi_isnan(*out);
}

static void check_alpha (mi_frame_t *f, const mi_node *x) {
  double lo, hi;
  limits_of("alpha", &lo, &hi);
  if (!as_one_number(x, &f->alpha) || f->alpha < lo || f->alpha > hi)
    mi_input_error("alpha", NULL, "`alpha` must be a single number between %g and %g.", lo, hi);
}

// identical(x, TRUE) || identical(x, FALSE)
static int one_flag (const mi_node *x) { return x->type == MI_T_LOGICAL && x->n == 1 && !x->n_attr && x->v.i[0] != MI_NA_INT; }

static void check_bias_corrected (mi_frame_t *f, const mi_node *x) {
  if (!one_flag(x)) mi_input_error("bias_corrected", NULL, "`bias_corrected` must be TRUE or FALSE.");
  f->bias_corrected = x->v.i[0];
}

// Those of rarefy(), which reads the arguments itself: but for `seed`, these only check.
static void check_drop (mi_frame_t *f, const mi_node *x) {
  (void) f;
  if (!one_flag(x)) mi_input_error("drop", NULL, "`drop` must be either TRUE or FALSE.");
}

static void check_warn (mi_frame_t *f, const mi_node *x) {
  (void) f;
  if (!one_flag(x)) mi_input_error("warn", NULL, "`warn` must be either TRUE or FALSE.");
}

static void check_coverage (mi_frame_t *f, const mi_node *x) {
  double v;
  (void) f;
  if (x->type != MI_T_NULL && (mi_node_attr(x, "dim") || !mi_one_number(x, &v) || v <= 0 || v > 1))
    mi_input_error("coverage", NULL, "`coverage` must be NULL or a single number greater than 0 and at most 1.");
}

static void check_depth (mi_frame_t *f, const mi_node *x) {
  (void) f;
  if (mi_is_auto(x)) return;
  int ok = mi_is_numeric(x) && !mi_node_attr(x, "dim") && x->n >= 1;
  for (size_t k = 0; ok && k < x->n; k++) { double v = number_of(x, k); ok = v >= 1 && v <= INT_MAX && floor(v) == v; }
  if (!ok) mi_input_error("depth", NULL, "`depth` must be a positive integer, one per sample, or \"auto\".");
}

static void check_times (mi_frame_t *f, const mi_node *x) {
  int n;
  (void) f;
  if (x->type != MI_T_NULL && (!one_integer(x, &n) || n < 1)) mi_input_error("times", NULL, "`times` must be NULL or a whole number of at least 1.");
}

static void check_seed (mi_frame_t *f, const mi_node *x) {
  double lo, hi;
  limits_of("seed", &lo, &hi);
  if (!one_integer(x, &f->seed) || f->seed < lo) mi_input_error("seed", NULL, "`seed` must be an integer between %.0f and %.0f.", lo, hi);
}

// The values of `clust`, besides NULL and FALSE (DIST_CLUST, R/dist_clust.r).
static const char *const CLUST[] = {
  "average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa", "none" };
#define N_CLUST (sizeof(CLUST) / sizeof(CLUST[0]))

// What the function does with one that the core lacks is its result
// wrapper's: call_beta.c.
static void check_clust (mi_frame_t *f, const mi_node *x) {
  f->clust = NULL;
  if (x->type == MI_T_NULL) return;
  if (x->type == MI_T_LOGICAL && x->n == 1 && x->v.i[0] == 0) { f->clust = "none"; return; }
  if (x->type == MI_T_STRING && x->n == 1 && x->v.s[0])
    for (size_t k = 0; k < N_CLUST; k++)
      if (strcmp(x->v.s[0], CLUST[k]) == 0) { f->clust = CLUST[k]; return; }
  const char *all = "";
  for (size_t k = 0; k < N_CLUST; k++) all = mi_text("%s%s\"%s\"", all, k ? ", " : "", CLUST[k]);
  mi_input_error("clust", NULL, "`clust` must be NULL, FALSE, or one of %s.", all);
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

// typeof(), of what a node was made from.
static const char *type_name (const mi_node *x) {
  switch (x->type) {
    case MI_T_LOGICAL: return "logical"; // # nocov
    case MI_T_INTEGER: return "integer";
    case MI_T_DOUBLE:  return "double";
    case MI_T_STRING:  return "character";
    case MI_T_LIST:    return "list";
  }
  // (Of what nodes have no type for, the text is its type.)
  return x->type == MI_T_LANGUAGE && mi_node_attr(x, "class") ? x->v.s[0] : "language";
}

int mi_any_missing (const mi_node *x) {
  for (size_t k = 0; k < x->n; k++)
    switch (x->type) {
      case MI_T_LOGICAL:
      case MI_T_INTEGER: if (x->v.i[k] == MI_NA_INT) return 1; break;
      case MI_T_DOUBLE:  if (mi_isnan(x->v.d[k]))       return 1; break;
      case MI_T_STRING:  if (!x->v.s[k])             return 1; break;
      case MI_T_LIST:    if (x->v.list[k]->n == 1 && x->v.list[k]->type != MI_T_LIST && mi_any_missing(x->v.list[k])) return 1; break;
    }
  return 0;
}

static void check_pairs (mi_frame_t *f, const mi_node *x) {

  double n     = f->margin == 1 ? f->counts.n_rows : f->counts.n_cols;
  double n_all = n * (n - 1) / 2;
  if (n < 2) mi_input_error("counts", NULL, "`counts` must have at least two samples.");

  f->pairs = NULL;
  if (x->type == MI_T_NULL) return;

  // A function that the binding could not evaluate.
  const mi_node *error = mi_node_attr(x, ".error");
  if (error) mi_input_error("pairs", NULL, "`pairs` could not be evaluated: %s", error->v.s[0]);
  if (mi_any_missing(x))
    mi_input_error("pairs", NULL, "`pairs` must be indices or TRUE/FALSE values, without NA.");

  f->pairs = (int *) mi_alloc(x->n + 1, sizeof(int));
  if (x->type == MI_T_LOGICAL) {
    if ((double) x->n != n_all)
      mi_input_error("pairs", NULL, "`pairs`, as a logical vector, must have one value per pair of samples (%.0f).", n_all);
    for (size_t k = 0; k < x->n; k++) if (x->v.i[k]) f->pairs[f->n_pairs++] = (int) k + 1;
  }
  else if (mi_is_numeric(x)) {
    int infinite = 0, in_range = 1;
    for (size_t k = 0; k < x->n; k++) {
      double d = number_of(x, k);
      if (isinf(d)) { infinite = 1; continue; }
      double part = d - floor(d);   // (As `%%` has it: 0 for a hair below 0.)
      if (part - floor(part) > 0) mi_input_error("pairs", NULL, "`pairs` must be whole numbers: the indices of pairs of samples.");
      if (d < 1 || d > n_all || d > INT_MAX) in_range = 0;
      else f->pairs[f->n_pairs++] = (int) d;
    }
    // (R's own words, of its check for whole numbers.)
    if (infinite)
      mi_input_error("pairs", NULL, "`pairs` could not be evaluated: missing value where TRUE/FALSE needed");
    if (!in_range)
      mi_input_error("pairs", NULL, "`pairs` must be between 1 and %.0f, the number of pairs of samples.", n_all);
  }
  else
    mi_input_error("pairs", NULL, "`pairs` must be a numeric or logical vector, or a function, not %s.", type_name(x));
}

double mi_check_positive (const mi_node *x, const char *name) {
  double d;
  if (!mi_one_number(x, &d) || d <= 0)
    mi_input_error(name, NULL, "`%s` must be a single number greater than 0.", name);
  return d;
}

static void check_power (mi_frame_t *f, const mi_node *x) {
  if (!as_one_number(x, &f->power))
    mi_input_error("power", NULL, "`power` must be a single number.");
  f->power = mi_check_positive(mi_node_double(NULL, f->power), "power");
}

static void check_q (mi_frame_t *f, const mi_node *x) {
  double lo, hi;
  limits_of("q", &lo, &hi);
  if (!mi_one_number(x, &f->q) || f->q < lo)
    mi_input_error("q", NULL, "`q` must be a single number of at least %g (Inf is allowed).", lo);
}

static void check_theta (mi_frame_t *f, const mi_node *x) {
  double lo, hi;
  limits_of("theta", &lo, &hi);
  if (!mi_one_number(x, &f->theta) || f->theta < lo || f->theta > hi)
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
  { "pseudocount",    check_pseudocount },
  { "margin",         check_margin },
  { "alpha",          check_alpha },
  { "bias_corrected", check_bias_corrected },
  { "clust",          check_clust },
  { "coverage",       check_coverage },
  { "cpus",           check_cpus },
  { "cutoff",         check_cutoff },
  { "depth",          check_depth },
  { "digits",         check_digits },
  { "drop",           check_drop },
  { "pairs",          check_pairs },
  { "power",          check_power },
  { "q",              check_q },
  { "seed",           check_seed },
  { "theta",          check_theta },
  { "times",          check_times },
  { "tree",           check_tree },
  { "warn",           check_warn },
};
#define N_CHECKS (sizeof(CHECKS) / sizeof(CHECKS[0]))

void mi_check_arg (mi_frame_t *f, const char *name) {
  for (size_t k = 0; k < N_CHECKS; k++)
    if (strcmp(CHECKS[k].name, name) == 0) CHECKS[k].check(f, mi_frame_value(f, name));
}

void mi_validate_args (mi_frame_t *f) {
  int done = 0;
  for (size_t k = 0; k < N_CHECKS; k++) {
    int fixed = f->has_norm && CHECKS[k].check == check_norm;
    if (fixed) check_norm(f, NULL);
    for (int a = 0; a < f->n_args; a++)
      if (strcmp(f->table[a].name, CHECKS[k].name) == 0) {
        if (!fixed) CHECKS[k].check(f, f->value[a]);
        done++;
      }
  }
  if (done != f->n_args) mi_error("Internal error: `%s()` has an argument without a check.", f->fn); // # nocov

  // A vector of a type that nodes lack, which no check refused (this call
  // doesn't read the argument, or the binding made a number of it): history
  // would keep it.
  for (int a = 0; a < f->n_args; a++) {
    const mi_node *x = f->value[a], *was = mi_node_attr(x, ".given");
    if (was) x = was;
    if (f->given[a] && x->type == MI_T_LANGUAGE && mi_node_attr(x, "class") &&
        (strcmp(x->v.s[0], "complex") == 0 || strcmp(x->v.s[0], "raw") == 0))
      mi_input_error(f->table[a].name, NULL, "`%s` has values of the type \"%s\", which mieco's core doesn't have.",
                     f->table[a].name, x->v.s[0]);
  }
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

void mi_assert_numeric_counts (const mi_frame_t *f) {
  // (Of true and false, only a plain matrix is made numbers.)
  const mi_node *x = f->counts.values;
  if (!mi_is_numeric(x) && !(x->type == MI_T_LOGICAL && f->counts.form == MI_TABLE_DENSE))
    mi_input_error("counts", NULL, "`counts` must be numeric.");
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
  for (size_t k = 0; k < n; k++) node->v.s[k + b] = mi_pool_string(mi_result_pool(), x[k]);
  return node;
}

// plots_of(): the plots of the first kind that has any, the default first.
static mi_node *plots_of (const char *const *kind) {
  for (int k = 0; kind[k]; k++) {
    const char *words = mi_words_of(MI_PLOTS, kind[k]);
    if (!words) continue;
    size_t n = 0;
    while (mi_word(words, (int) n)) n++;
    mi_node *x = mi_node_new(mi_result_pool(), MI_T_STRING, n);
    for (size_t j = 0; j < n; j++) x->v.s[j] = mi_pool_string(mi_result_pool(), mi_word(words, (int) j));
    return x;
  }
  return NULL;
}

void mi_set_mieco (mi_node *x, const char *name, mi_node *value) {
  mi_node *info = list_add(mi_node_attr(x, ".mieco"), name, value);
  mi_node_set_attr(mi_result_pool(), x, ".mieco", info);
}

void mi_new_mieco (
    const mi_frame_t *f, mi_node *x, const char *const *kind,
    const char *title, const char *norm, const char *const *base ) {
  mi_stamp_t s = { kind, base, title, NULL, NULL, norm };
  mi_stamp(f, x, &s);
}

void mi_stamp (const mi_frame_t *f, mi_node *x, const mi_stamp_t *s) {
  
  mi_pool *pool = mi_result_pool();
  mi_node_set_attr(pool, x, "class", strings(s->base, "mieco"));
  
  // A result that its function didn't title has a default title, which is
  // kept beside it too.
  const char *auto_title = s->title ? NULL : s->auto_title;
  for (int k = 0; !s->title && !auto_title && MI_TITLES[k].fn; k++)
    if (strcmp(MI_TITLES[k].fn, f->fn) == 0) auto_title = MI_TITLES[k].title;
  const char *title = s->title ? s->title : auto_title;
  
  mi_node *info = list_add(NULL, "fn", mi_node_string(pool, f->fn));
  info = list_add(info, "kind",  strings(s->kind, NULL));
  if (title) info = list_add(info, "title", mi_node_string(pool, title));
  mi_node *plots = s->plots ? strings(s->plots, NULL) : plots_of(s->kind);
  if (plots && plots->n) info = list_add(info, "plots", plots);
  
  // What was done to the counts: before this call, and by it.
  size_t np = f->prior_norm && f->prior_norm->type == MI_T_STRING ? f->prior_norm->n : 0;
  int own = 0;   // (One step, or several: "clr batch".)
  while (s->norm && mi_word(s->norm, own)) own++;
  if (np || own) {
    mi_node *done = mi_node_new(pool, MI_T_STRING, np + (size_t) own);
    for (size_t k = 0; k < np; k++) done->v.s[k] = mi_pool_string(pool, f->prior_norm->v.s[k]);
    for (int k = 0; k < own; k++) done->v.s[np + (size_t) k] = mi_pool_string(pool, mi_word(s->norm, k));
    info = list_add(info, "norm", done);
  }
  
  mi_node *step = list_add(NULL, "fn", mi_node_string(pool, f->fn));
  if (f->kept && !f->kept_last) step = list_add(step, "args", f->kept);
  if (f->omitted)               step = list_add(step, "omitted", f->omitted);
  if (f->inputs)                step = list_add(step, "inputs",  f->inputs);
  if (f->tables)                step = list_add(step, "tables", f->tables);
  if (f->kept &&  f->kept_last) step = list_add(step, "args", f->kept);
  if (f->levels)                step = list_add(step, "levels", f->levels);
  if (f->split)                 step = list_add(step, "split", f->split);
  if (f->keys) {
    mi_node *keys = mi_node_new(pool, MI_T_LIST, f->keys->n);   // (A list, which every language has with its names.)
    for (size_t k = 0; k < keys->n; k++) mi_node_set(pool, keys, k, mi_node_attr(f->keys, "names")->v.s[k], mi_node_string(pool, f->keys->v.s[k]));
    step = list_add(step, "keys",         keys);
    step = list_add(step, "key_defaults", mi_node_logical(mi_result_pool(), 1));
  }
  mi_node *history = f->prior ? mi_result_node(f->prior) : NULL;
  info = list_add(info, "history", list_add(history, NULL, step));
  if (auto_title) info = list_add(info, "auto_title", mi_node_string(pool, auto_title));
  mi_node_set_attr(pool, x, ".mieco", info);
}
