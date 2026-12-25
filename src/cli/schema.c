// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Arguments and their checks (schema.h). Ported from mieco's R code:
// cli_typed() (R/cli.r), schema_value(), schema_type(), schema_limits() and
// schema_choice() (R/mieco_schema.r), schema_resolve(), rule_problems(),
// samples_facts(), split_problems() and split_outlook() (R/mieco_resolve.r),
// match_name() (R/utils.r) and match_norm() (R/norms.r).

#include "cli.h"
#include "frame_data.h"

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

//======================================================
// Variables of the samples: samples_facts().
//======================================================
static const mi_node *column (const mi_node *data, const char *name) {
  return data ? mi_node_get(data, name) : NULL;
}

static int n_rows (const mi_node *data) {
  const mi_node *rows = mi_node_attr(data, "row.names");
  return rows ? (int) rows->n : 0;
}

static const char *column_names (const mi_node *data) {
  const mi_node *names = mi_node_attr(data, "names");
  const char    *all   = "";
  for (size_t k = 0; names && k < names->n; k++) all = mi_text("%s%s%s", all, k ? ", " : "", names->v.s[k]);
  return all;
}

// The levels of a variable of categories, a factor's own (whether or not a
// sample has them), and NULL for a numeric one; *n: how many, or how many
// different numbers.
static const char *const *levels_of (const mi_node *x, int *n) {
  const mi_node *own = mi_node_attr(x, "levels");
  if (x->type == MI_T_INTEGER && own) { *n = (int) own->n; return own->v.s; }
  mi_factor_t g;
  mi_factor_read(x, "data", &g);
  *n = g.n_levels;
  return mi_is_numeric(x) ? NULL : g.levels;
}

// What an argument has for a value: nothing (NULL, or not given), a file that
// isn't checked, words, or values read from a file.
enum { V_NONE, V_FILE, V_WORDS, V_VALUES };
typedef struct {
  int              kind;
  const char      *dflt;     // V_WORDS: the default, unless
  const mi_json_t *json;     // ... words were given.
  const mi_node   *values;
} value_t;

typedef struct {
  const cli_fn_t    *fn;
  const mi_json_t   *args, *inputs;
  const cli_facts_t *facts;
} call_t;

static value_t value_of (const call_t *c, const char *arg) {
  value_t v = { V_NONE, NULL, NULL, NULL };
  int     k = cli_param_at(c->fn, arg);
  if (k < 0) return v;
  if (c->facts->values[k]) { v.kind = V_VALUES; v.values = c->facts->values[k]; return v; }
  v.json = mi_json_get(c->args, arg);
  if (v.json) { v.kind = v.json->type == MI_J_NULL ? V_NONE : V_WORDS; return v; }
  if (mi_json_get(c->inputs, arg)) { v.kind = V_FILE; return v; }
  v.dflt = CLI_PARAMS[c->fn->params[k]].dflt;
  if (v.dflt) v.kind = V_WORDS;
  return v;
}

// The value as one string, or NULL.
static const char *one_string (const value_t *v) {
  if (v->kind != V_WORDS) return NULL;
  if (!v->json) return v->dflt;
  const mi_json_t *x = v->json->type == MI_J_ARRAY && v->json->n == 1 ? &v->json->v.item[0] : v->json;
  return x->type == MI_J_STRING ? x->v.s : NULL;
}

// The values of the samples that an argument stands for, by a column's name
// (*name) or as they are; NULL when they are not known.
static const mi_node *variable_of (const call_t *c, const char *arg, const char **name) {
  value_t v = value_of(c, arg);
  *name = NULL;
  if (v.kind == V_VALUES) return v.values;
  if (v.kind != V_WORDS)  return NULL;
  *name = one_string(&v);
  if (*name) return column(c->facts->data, *name);
  return cli_arg_node(cli_param(c->fn, arg), v.json);
}

// A column's name, or a value per sample: schema_type()'s "samples".
static const char *check_samples (const mi_json_t *x, const mi_node *data) {
  size_t n = n_values(x), missing = 0;
  int    text = 1;
  for (size_t k = 0; k < n; k++) text &= value_at(x, k)->type == MI_J_STRING;
  if (!data) return NULL;
  const char *none = "";
  for (size_t k = 0; k < n && text; k++) {
    if (column(data, value_at(x, k)->v.s)) continue;
    int before = 0;
    for (size_t j = 0; j < k; j++) before |= strcmp(value_at(x, j)->v.s, value_at(x, k)->v.s) == 0;
    if (!before) none = mi_text("%s%s\"%s\"", none, missing++ ? ", " : "", value_at(x, k)->v.s);
  }
  size_t rows = (size_t) n_rows(data);
  if (text && !missing) return NULL;
  if (text && n != rows) return mi_text(": the metadata has no column %s. Its columns: %s.", none, column_names(data));
  return n == rows ? NULL : mi_text(" must have one value per sample (%.0f), not %.0f.", (double) rows, (double) n);
}

// Values of the variable of another argument: schema_type()'s "levels".
static const char *check_levels (const cli_param_t *p, const mi_json_t *x, const call_t *c) {
  for (size_t k = 0; k < n_values(x); k++) if (value_at(x, k)->type == MI_J_NULL) return mi_text(" must be values of --%s.", p->of);
  const char    *name;
  value_t        of = value_of(c, p->of);
  const mi_node *v  = of.kind == V_WORDS ? variable_of(c, p->of, &name) : NULL;
  if (!v || !name) return NULL;
  int                n;
  const char *const *lev = levels_of(v, &n);
  if (!lev || !n) return NULL;
  const char *miss = "", *all = "";
  int         n_miss = 0;
  for (size_t k = 0; k < n_values(x); k++) {
    const char *s = value_text(value_at(x, k));
    int         has = 0;
    for (int l = 0; l < n; l++) has |= lev[l] && strcmp(lev[l], s) == 0;
    for (size_t j = 0; j < k; j++) has |= strcmp(value_text(value_at(x, j)), s) == 0;
    if (!has) miss = mi_text("%s%s%s", miss, n_miss++ ? ", " : "", s);
  }
  if (!n_miss) return NULL;
  for (int l = 0; l < n; l++) all = mi_text("%s%s%s", all, l ? ", " : "", lev[l] ? lev[l] : "NA");
  return mi_text(" must be values of --%s (\"%s\": %s), not %s.", p->of, name, all, miss);
}

// What is wrong with a value, or NULL: schema_value().
static const char *check_value (const cli_param_t *p, mi_json_t *x, const call_t *c) {
  if (x->type == MI_J_NULL) return p->has_auto || p->or_null ? NULL : " must not be NULL.";
  if (p->has_auto && n_values(x) == 1 && value_at(x, 0)->type == MI_J_STRING && strcmp(value_at(x, 0)->v.s, "auto") == 0) return NULL;
  int plain = x->type != MI_J_OBJECT && n_values(x) > 0;
  for (size_t k = 0; plain && k < n_values(x); k++) plain = value_at(x, k)->type <= MI_J_STRING;
  if (!plain) return " must be one or more plain values.";
  if (p->max_n && n_values(x) > (size_t) p->max_n)
    return mi_text(" takes at most %d value%s, not %.0f.", p->max_n, p->max_n > 1 ? "s" : "", (double) n_values(x));
  if (p->type == P_SAMPLES) return check_samples(x, c->facts->data);
  if (p->type == P_LEVELS)  return check_levels(p, x, c);

  const char *why = p->type == P_CHOICE ? check_choice(p, x) : p->type == P_LOGICAL ? check_logical(x) : check_numbers(p, x);
  if (!why) return NULL;
  if (!p->or_logical) return mi_text(" %s", why);
  return check_logical(x) ? mi_text(" %s It may also be TRUE or FALSE.", why) : NULL;
}

// A condition of a rule: rule_holds().
static int one_of (const value_t *v, const char *words) {
  if (v->kind != V_WORDS) return 0;
  if (!v->json) return cli_among(v->dflt, words);
  if (n_values(v->json) != 1) return 0;
  const mi_json_t *x = value_at(v->json, 0);
  return cli_among(x->type == MI_J_TRUE ? "true" : x->type == MI_J_FALSE ? "false" : value_text(x), words);
}

// Whether the variable of `arg` has not `n` levels, and is known to: *fact is
// then what it has.
static int other_levels (const call_t *c, const char *arg, int n, const char **fact) {
  const char    *name;
  const mi_node *v = variable_of(c, arg, &name);
  if (!v || (!name && v->n == 1 && mi_is_numeric(v))) return 0;
  int                have;
  const char *const *lev = levels_of(v, &have);
  if (have == n) return 0;
  *fact = mi_text("%s has %d %s%s", name ? mi_text("\"%s\"", name) : "it", have, lev ? "level" : "distinct value", have == 1 ? "" : "s");
  return 1;
}

static void check_rules (const call_t *c, const int *bad, cli_problems_t *out) {
  for (int k = c->fn->rules; k < c->fn->rules + c->fn->n_rules; k++) {
    const cli_rule_t *r    = &CLI_RULES[k];
    int               skip = bad[cli_param_at(c->fn, r->arg)];
    for (int w = 0; w < MAX_WHEN && r->when[w].is; w++) skip |= bad[cli_param_at(c->fn, r->when[w].arg)];
    for (int w = 0; w < MAX_WHEN && r->when[w].is && !skip; w++) {
      value_t v = value_of(c, r->when[w].arg);
      skip = r->when[w].is == WHEN_ONE_OF ? !one_of(&v, r->when[w].words) : (v.kind == V_NONE) != (r->when[w].is == WHEN_NULL);
    }
    if (skip) continue;

    if (r->must == RULE_N_LEVELS) {
      const char *fact;
      value_t     v = value_of(c, r->arg);
      if (v.kind == V_NONE)                         add_problem(out, r->arg, mi_text("%s.", r->message), "missing");
      else if (other_levels(c, r->arg, r->n, &fact)) add_problem(out, r->arg, mi_text("%s: %s.", r->message, fact), "data");
      continue;
    }
    value_t          v     = value_of(c, r->arg);
    const mi_json_t *given = mi_json_get(c->args, r->arg);
    if (r->must == RULE_NOT_ONE_OF ? one_of(&v, r->words) : mi_json_get(c->inputs, r->arg) || (given && given->type != MI_J_NULL))
      add_problem(out, r->arg, r->message, "invalid");
  }
}

// What a `split` can't be, or will not give: split_problems(), split_outlook().
static void check_split (const call_t *c, const int *bad, cli_problems_t *out) {

  static const char *const OTHERS[] = { "groups", "strata", "subjects", NULL };   // SPLIT_OTHER_ARGS
  int         at = cli_param_at(c->fn, "split");
  const char *name;
  if (at < 0 || !c->fn->split_least || bad[at]) return;
  const mi_node *v = variable_of(c, "split", &name);
  for (int k = 0; name && OTHERS[k]; k++) {
    value_t         o = value_of(c, OTHERS[k]);
    int             same = 0;
    for (size_t i = 0; o.kind == V_WORDS && o.json && i < n_values(o.json); i++) {
      const mi_json_t *x = value_at(o.json, i);
      same |= x->type == MI_J_STRING && strcmp(x->v.s, name) == 0;
    }
    if (!same) continue;
    add_problem(out, "split", mi_text("--split and --%s both use \"%s\", which has one value in each level of the split.", OTHERS[k], name), "invalid");
    return;
  }
  if (!v || (!name && v->n < 2)) return;

  mi_factor_t g;
  mi_factor_read(v, "split", &g);
  const char *what = name ? mi_text("\"%s\"", name) : "--split";
  int         L    = g.n_levels;
  if (L > 1 && g.n && L > g.n / 2.0) {
    add_problem(out, "split", mi_text("--split must have at least two samples in each level, on average: %s has %d different values among %d samples.",
                                      what, L, g.n), "data");
    return;
  }
  if (!L) return;

  // Without the samples that have no value in another variable of the call.
  const mi_node *data = c->facts->data, *groups = NULL;
  const char    *by   = NULL;
  int           *size = (int *) mi_alloc((size_t) L, sizeof(int)), *code = (int *) mi_alloc((size_t) g.n + 1, sizeof(int));
  for (int i = 0; i < g.n; i++) code[i] = g.code[i];
  for (int k = 0; name && OTHERS[k]; k++) {
    const char    *other;
    const mi_node *x = variable_of(c, OTHERS[k], &other);
    if (!x || !other || !data) continue;
    for (int i = 0; i < g.n; i++) if (mi_is_missing(x, (size_t) i)) code[i] = -1;
  }
  memset(size, 0, (size_t) L * sizeof(int));
  for (int i = 0; i < g.n; i++) if (code[i] >= 0) size[code[i]]++;
  int least = c->fn->split_least, n_few = 0, n_one = 0, top = 0;
  for (int l = 0; l < L; l++) { n_few += size[l] < least; if (size[l] > size[top]) top = l; }

  // One group in a whole level.
  if (cli_param_at(c->fn, "groups") >= 0) groups = variable_of(c, "groups", &by);
  if (groups && by && name && data) {
    mi_factor_t h;
    mi_factor_read(groups, "groups", &h);
    int *first = (int *) mi_alloc((size_t) L, sizeof(int));
    for (int l = 0; l < L; l++) first[l] = -1;
    for (int i = 0; i < g.n; i++) {
      int l = code[i];
      if (l < 0) continue;
      first[l] = first[l] == -1 || first[l] == h.code[i] ? h.code[i] : -2;
    }
    for (int l = 0; l < L; l++) n_one += size[l] >= least && first[l] >= 0;
  }
  if (n_few + n_one < L) return;
  add_problem(out, "split",
    n_few == L ? mi_text("--split leaves too few samples in every level: at least %d are needed, and the largest level of %s, \"%s\", has %d.",
                         least, what, g.levels[top], size[top])
    : !n_few   ? mi_text("--split leaves nothing to compare: \"%s\" has one value in each level of %s.", by, what)
    :            mi_text("--split leaves no level of %s that can be analysed: %d of %d have fewer than %d samples, and \"%s\" has one value in each of the others.",
                         what, n_few, L, least, by), "data");
}

void cli_check_args (const cli_fn_t *fn, mi_json_t *args, const mi_json_t *inputs, const cli_facts_t *facts, cli_problems_t *out) {

  int    bad[MAX_PARAMS] = { 0 };
  call_t c = { fn, args, inputs, facts };
  for (int k = 0; k < fn->n_params; k++) {
    const cli_param_t *p = &CLI_PARAMS[fn->params[k]];
    if (p->required && !p->r_only && !mi_json_get(args, p->name) && !mi_json_get(inputs, p->name))
      add_problem(out, p->name, mi_text("`%s()` needs --%s.", fn->name, p->name), "missing");
  }
  for (size_t a = 0; a < args->n; a++) {
    int                k = cli_param_at(fn, args->key[a]);
    const cli_param_t *p = &CLI_PARAMS[fn->params[k]];
    if (p->r_only) continue;
    const char *why = check_value(p, &args->v.item[a], &c);
    if (!why) continue;
    add_problem(out, p->name, mi_text("--%s%s", p->name, why), "invalid");
    bad[k] = 1;
  }
  check_rules(&c, bad, out);
  check_split(&c, bad, out);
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
