// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Arguments and their checks (schema.h). Ported from mieco's R code:
// cli_typed() (R/cli.r), schema_value(), schema_type(), schema_limits() and
// schema_choice() (R/mieco_schema.r), schema_resolve() (R/mieco_resolve.r),
// match_name() (R/utils.r) and match_norm() (R/norms.r).

#include "cli.h"

int cli_param_at (const cli_fn_t *fn, const char *name) {
  for (int k = 0; k < fn->n_params; k++)
    if (strcmp(CLI_PARAMS[fn->params[k]].name, name) == 0) return k;
  return -1;
}

const cli_param_t *cli_param (const cli_fn_t *fn, const char *name) {
  int k = cli_param_at(fn, name);
  return k < 0 ? NULL : &CLI_PARAMS[fn->params[k]];
}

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
// Words to values: cli_typed().
//======================================================
static int logical_of (const char *s) {
  return cli_same(s, "true") ? 1 : cli_same(s, "false") ? 0 : -1;
}

// The values as one value, or as an array of several.
static mi_json_t *one_or_all (mi_json_t *all) {
  return all->n == 1 ? &all->v.item[0] : all;
}

mi_json_t *cli_typed (const cli_param_t *p, const char *const *words, int n) {

  mi_json_t *out = mi_json_new(MI_J_ARRAY);
  if (p->has_auto && n == 1 && strcmp(words[0], "auto") == 0) return mi_json_str("auto");

  int numbers = 1, logicals = 1, choices = p->choices != NULL && p->from == FROM_NONE;
  for (int k = 0; k < n; k++) {
    numbers  &= cli_is_number(words[k]);
    logicals &= logical_of(words[k]) >= 0;
    choices  &= cli_among(words[k], p->choices);
  }
  if ((p->type == P_INTEGER || p->type == P_NUMBER || p->numeric) && numbers) {
    for (int k = 0; k < n; k++) mi_json_add(out, mi_json_num(cli_number(words[k])));
    return one_or_all(out);
  }
  if ((p->type == P_LOGICAL || p->or_logical) && logicals && !choices) {
    for (int k = 0; k < n; k++) mi_json_add(out, mi_json_lgl(logical_of(words[k])));
    return one_or_all(out);
  }
  for (int k = 0; k < n; k++) mi_json_add(out, mi_json_str(words[k]));
  return one_or_all(out);
}


//======================================================
// A registry's name, from an alias or the start of one.
//======================================================

// The letters of `s`, in lower case, up to `n` bytes.
static const char *letters (const char *s, size_t n) {
  char  *out = (char *) mi_alloc(n + 1, 1);
  size_t m   = 0;
  for (size_t k = 0; k < n; k++) {
    char c = s[k];
    if (c >= 'A' && c <= 'Z') c = (char) (c + 32);
    if (c >= 'a' && c <= 'z') out[m++] = c;
  }
  out[m] = '\0';
  return out;
}

static const char *match_norm (const char *x) {
  for (const cli_name_t *r = CLI_NORMS; r->id; r++) if (strcmp(r->id, x) == 0) return r->id;
  const char *needle = letters(x, strlen(x));
  if (!*needle) return NULL;
  // A whole name of one of them, else the start of one's.
  for (int whole = 1; whole >= 0; whole--) {
    const char *hit = NULL;
    int         n   = 0;
    for (const cli_name_t *r = CLI_NORMS; r->id; r++) {
      const char *names[2] = { letters(r->id, strlen(r->id)), letters(r->name, strlen(r->name)) };
      int         here     = 0;
      for (int k = 0; k < 2; k++)
        here |= whole ? strcmp(names[k], needle) == 0 : strncmp(names[k], needle, strlen(needle)) == 0;
      for (const char *w = r->more; w && *w; ) {
        size_t len = strcspn(w, " "), m = strlen(needle);
        here |= (whole ? len == m : len >= m) && memcmp(w, needle, m) == 0;
        w += len;
        w += strspn(w, " ");
      }
      if (here) { hit = r->id; n++; }
    }
    if (n == 1) return hit;
  }
  return NULL;
}

static const char *match_choice (int from, const char *x) {
  if (from == FROM_NORMS) return match_norm(x);
  return mi_metric_match(x, from == FROM_ALPHA ? "alpha" : "beta");
}

static const char *choice_name (int from, const char *id) {
  if (from == FROM_ALPHA || from == FROM_BETA) return mi_metric_name(id);
  if (from == FROM_NORMS)
    for (const cli_name_t *r = CLI_NORMS; r->id; r++) if (strcmp(r->id, id) == 0) return r->name;
  return id;
}


//======================================================
// The checks.
//======================================================
static void add_problem (cli_problems_t *out, const char *arg, const char *message, const char *type) {
  if (out->n == out->cap) {
    int            cap = out->cap ? 2 * out->cap : 8;
    cli_problem_t *all = (cli_problem_t *) mi_alloc((size_t) cap, sizeof(cli_problem_t));
    if (out->n) memcpy(all, out->all, (size_t) out->n * sizeof(cli_problem_t));
    out->all = all;
    out->cap = cap;
  }
  cli_problem_t p = { arg, message, type };
  out->all[out->n++] = p;
}

static const mi_json_t *value_at (const mi_json_t *x, size_t k) {
  return x->type == MI_J_ARRAY ? &x->v.item[k] : x;
}

static size_t n_values (const mi_json_t *x) {
  return x->type == MI_J_ARRAY ? x->n : 1;
}

static const char *number_of (double x) {
  char *s = (char *) mi_alloc(MI_NUMBER_LEN, 1);
  mi_number_text(x, s);
  return s;
}

static const char *value_text (const mi_json_t *x) {
  return x->type == MI_J_STRING ? x->v.s : x->type == MI_J_NUMBER ? number_of(x->v.d) :
         x->type == MI_J_TRUE ? "TRUE" : x->type == MI_J_FALSE ? "FALSE" : "NA";
}

static const char *choice_list (const cli_param_t *p) {
  const char *all = "", *sep = "";
  for (const char *w = p->choices; *w; sep = ", ") {
    size_t      len = strcspn(w, " ");
    const char *id  = mi_text("%.*s", (int) len, w);
    // (Numbers and names as they are, text in quotes.)
    all = mi_text(p->numeric || p->from ? "%s%s%s" : "%s%s\"%s\"", all, sep, choice_name(p->from, id));
    w  += len;
    w  += strspn(w, " ");
  }
  return all;
}

// What is wrong with a number or a whole number, or NULL.
static const char *check_numbers (const cli_param_t *p, const mi_json_t *x) {
  for (size_t k = 0; k < n_values(x); k++) {
    const mi_json_t *v = value_at(x, k);
    if (v->type != MI_J_NUMBER || mi_isnan(v->v.d)) return "must be a number.";
  }
  for (size_t k = 0; k < n_values(x) && p->type == P_INTEGER; k++) {
    double d = value_at(x, k)->v.d;
    if (mi_isfinite(d) && floor(d) != d) return "must be a whole number.";
  }
  int off = 0;
  for (size_t k = 0; k < n_values(x); k++) {
    double d = value_at(x, k)->v.d;
    off |= (p->above_min ? d <= p->min : d < p->min) || (p->below_max ? d >= p->max : d > p->max);
  }
  if (!off) return NULL;
  const char *lo = mi_isnan(p->min) ? "" : mi_text("%s%s", p->above_min ? "greater than " : "at least ", number_of(p->min));
  const char *hi = mi_isnan(p->max) ? "" : mi_text("%s%s", p->below_max ? "less than " : "at most ", number_of(p->max));
  return mi_text("must be %s%s%s.", lo, *lo && *hi ? " and " : "", hi);
}

// A choice, exactly, or whatever its case, or by the start of its name.
static const char *fixed_choice (const cli_param_t *p, const char *x) {
  if (cli_among(x, p->choices)) return x;
  for (int whole = 1; whole >= 0 && *x; whole--) {
    const char *hit = NULL;
    int         n   = 0;
    for (const char *w = p->choices; *w; ) {
      size_t      len = strcspn(w, " ");
      const char *id  = mi_text("%.*s", (int) len, w);
      if (whole ? cli_same(x, id) : len >= strlen(x) && cli_same(x, mi_text("%.*s", (int) strlen(x), id))) { hit = id; n++; }
      w += len;
      w += strspn(w, " ");
    }
    if (n == 1) return hit;
  }
  return NULL;
}

static const char *check_choice (const cli_param_t *p, mi_json_t *x) {
  int ok = 1;
  for (size_t k = 0; k < n_values(x) && ok; k++) {
    mi_json_t *v = (mi_json_t *) value_at(x, k);
    if (p->numeric) { ok = v->type == MI_J_NUMBER && cli_among(number_of(v->v.d), p->choices); continue; }
    const char *id = v->type != MI_J_STRING ? NULL : p->from ? match_choice(p->from, v->v.s) : fixed_choice(p, v->v.s);
    ok = id && cli_among(id, p->choices);
    if (ok) v->v.s = id;
  }
  if (ok) return NULL;
  const char *given = "";
  for (size_t k = 0; k < n_values(x); k++) given = mi_text("%s%s%s", given, k ? "\", \"" : "", value_text(value_at(x, k)));
  return mi_text("must be one of: %s, not \"%s\".", choice_list(p), given);
}

static const char *check_logical (const mi_json_t *x) {
  for (size_t k = 0; k < n_values(x); k++) {
    int t = value_at(x, k)->type;
    if (t != MI_J_TRUE && t != MI_J_FALSE) return "must be TRUE or FALSE.";
  }
  return NULL;
}

// What is wrong with a value, or NULL: schema_value().
static const char *check_value (const cli_param_t *p, mi_json_t *x) {
  if (x->type == MI_J_NULL) return p->has_auto || p->or_null ? NULL : "must not be NULL.";
  if (p->has_auto && n_values(x) == 1 && value_at(x, 0)->type == MI_J_STRING && strcmp(value_at(x, 0)->v.s, "auto") == 0) return NULL;
  int plain = x->type != MI_J_OBJECT && n_values(x) > 0;
  for (size_t k = 0; plain && k < n_values(x); k++) plain = value_at(x, k)->type <= MI_J_STRING;
  if (!plain) return "must be one or more plain values.";
  if (p->one && n_values(x) > 1) return mi_text("takes at most 1 value, not %.0f.", (double) n_values(x));

  const char *why = p->type == P_CHOICE ? check_choice(p, x) : p->type == P_LOGICAL ? check_logical(x) : check_numbers(p, x);
  if (!why || !p->or_logical) return why;
  return check_logical(x) ? mi_text("%s It may also be TRUE or FALSE.", why) : NULL;
}

void cli_check_args (const cli_fn_t *fn, mi_json_t *args, const mi_json_t *inputs, cli_problems_t *out) {

  int bad[MAX_PARAMS] = { 0 };
  for (int k = 0; k < fn->n_params; k++) {
    const cli_param_t *p = &CLI_PARAMS[fn->params[k]];
    if (p->required && !p->r_only && !mi_json_get(args, p->name) && !mi_json_get(inputs, p->name))
      add_problem(out, p->name, mi_text("`%s()` needs --%s.", fn->name, p->name), "missing");
  }
  for (size_t a = 0; a < args->n; a++) {
    int                k = cli_param_at(fn, args->key[a]);
    const cli_param_t *p = &CLI_PARAMS[fn->params[k]];
    if (p->r_only) continue;
    const char *why = check_value(p, &args->v.item[a]);
    if (!why) continue;
    add_problem(out, p->name, mi_text("--%s %s", p->name, why), "invalid");
    bad[k] = 1;
  }

  // The rules between arguments: rule_problems().
  const mi_json_t *metric = mi_json_get(args, "metric"), *tree = mi_json_get(inputs, "tree");
  int              m      = cli_param_at(fn, "metric");
  for (int k = fn->rules; k < fn->rules + fn->n_rules; k++) {
    const cli_rule_t *r = &CLI_RULES[k];
    int               a = cli_param_at(fn, r->arg);
    if (bad[a] || (r->metrics && bad[m])) continue;
    if (r->tree && !tree) continue;
    if (r->metrics && !(metric && metric->type == MI_J_STRING && cli_among(metric->v.s, r->metrics))) continue;
    if (!r->is) {
      const mi_json_t *v = mi_json_get(args, r->arg);
      if (!mi_json_get(inputs, r->arg) && (!v || v->type == MI_J_NULL)) continue;
    }
    else {
      const mi_json_t *v  = mi_json_get(args, r->arg);
      const char      *is = v ? (v->type == MI_J_STRING ? v->v.s : "") : CLI_PARAMS[fn->params[a]].dflt;
      if (!is || !cli_among(is, r->is)) continue;
    }
    add_problem(out, r->arg, r->message, "invalid");
  }
}


//======================================================
// Nodes.
//======================================================
mi_node *cli_arg_node (const cli_param_t *p, const mi_json_t *x) {

  if (x->type == MI_J_NULL) return mi_node_null(NULL);
  size_t n = x->type == MI_J_OBJECT ? 0 : n_values(x);
  int    t = n ? value_at(x, 0)->type : MI_J_NULL;
  for (size_t k = 1; k < n; k++) {
    int u = value_at(x, k)->type;
    if (u != t && !(t <= MI_J_TRUE && t >= MI_J_FALSE && u <= MI_J_TRUE && u >= MI_J_FALSE)) n = 0;
  }
  // (What is no vector, of an argument that is not checked here: the core
  // refuses a list.)
  if (!n || t == MI_J_NULL || t > MI_J_STRING) return mi_node_new(NULL, MI_T_LIST, 0);

  // Whole numbers of an argument that takes them are integers.
  int whole = t == MI_J_NUMBER && (p->type == P_INTEGER || p->numeric);
  for (size_t k = 0; k < n && whole; k++) {
    double d = value_at(x, k)->v.d;
    whole = floor(d) == d && fabs(d) <= INT_MAX;
  }
  mi_node *out = mi_node_new(NULL, t == MI_J_STRING ? MI_T_STRING : t == MI_J_NUMBER ? (whole ? MI_T_INTEGER : MI_T_DOUBLE) : MI_T_LOGICAL, n);
  for (size_t k = 0; k < n; k++) {
    const mi_json_t *v = value_at(x, k);
    if      (t == MI_J_STRING) out->v.s[k] = v->v.s;
    else if (t != MI_J_NUMBER) out->v.i[k] = v->type == MI_J_TRUE;
    else if (whole)            out->v.i[k] = (int) v->v.d;
    else                       out->v.d[k] = v->v.d;
  }
  return out;
}
