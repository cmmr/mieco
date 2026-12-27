// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Arguments and their checks, each on its own (schema.h; those between them
// are in rules.c). Ported from mieco's R code: cli_specs(), cli_file_form(),
// cli_wants(), cli_named(), cli_untyped() and cli_typed() (R/cli.r),
// schema_value(), schema_type(), forms_text(), schema_limits(),
// schema_columns(), schema_choice(), schema_model() and levels_column()
// (R/mieco_schema.r), and what matches a method's name (match_norm(),
// match_dist_test() and the like).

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
// The names of a registry.
//======================================================
#define MAX_NAMES_OF 200

// The rows of CLI_NAMES that are `from`'s: *n of them, one after another.
static const cli_name_t *rows_of (const char *from, int *n) {
  const cli_name_t *r = CLI_NAMES;
  while (r->id && strcmp(r->div, from) != 0) r++;
  *n = 0;
  while (r[*n].id && strcmp(r[*n].div, from) == 0) (*n)++;
  return r;
}

const char *cli_name_of (const char *from, const char *id) {
  int               n;
  const cli_name_t *r = rows_of(from, &n);
  for (int k = 0; k < n; k++) if (strcmp(r[k].id, id) == 0) return r[k].name;
  return NULL;
}

static const char *match_norm (const char *x) {
  int               n;
  const cli_name_t *rows   = rows_of("norms", &n);
  const char       *needle = mi_letters(x, strlen(x));
  if (!*needle) return NULL;
  // A whole name of one of them, else the start of one's.
  for (int whole = 1; whole >= 0; whole--) {
    const char *hit = NULL;
    int         m   = 0;
    for (int r = 0; r < n; r++) {
      const char *names[2] = { mi_letters(rows[r].id, strlen(rows[r].id)), mi_letters(rows[r].name, strlen(rows[r].name)) };
      int         here     = 0;
      for (int k = 0; k < 2; k++)
        here |= whole ? strcmp(names[k], needle) == 0 : strncmp(names[k], needle, strlen(needle)) == 0;
      for (const char *w = rows[r].more; w && *w; ) {
        size_t len = strcspn(w, " "), l = strlen(needle);
        here |= (whole ? len == l : len >= l) && memcmp(w, needle, l) == 0;
        w += len;
        w += strspn(w, " ");
      }
      if (here) { hit = rows[r].id; m++; }
    }
    if (m == 1) return hit;
  }
  return NULL;
}

// The letters and digits of `s`, in lower case.
static const char *with_digits (const char *s) {
  char *out = (char *) mi_alloc(strlen(s) + 1, 1), *to = out;
  for (; *s; s++) {
    char c = *s >= 'A' && *s <= 'Z' ? (char) (*s + 32) : *s;
    if ((c >= 'a' && c <= 'z') || (c >= '0' && c <= '9')) *to++ = c;
  }
  *to = '\0';
  return out;
}

// A test of differential abundance by its name with the digits: "ANCOM-BC2". 1, and
// *id, NULL for one that is none ("MaAsLin 4"); 0 to go on by its letters. match_da_test()
static int match_digits (const cli_name_t *rows, int n, const char *x, const char **id) {
  const char *digits = with_digits(x);
  *id = NULL;
  if (strncmp(digits, "maaslin", 7) == 0 && digits[7] && strchr("01456789", digits[7])) return 1;
  int               m, hits = 0;
  const cli_name_t *more = rows_of("da_digits", &m);
  for (int k = 0; k < n + m; k++) {
    const cli_name_t *r = k < n ? &rows[k] : &more[k - n];
    if (strcmp(with_digits(r->name), digits) != 0 && (k >= n || strcmp(with_digits(r->id), digits) != 0)) continue;
    if (!*id || strcmp(*id, r->id) != 0) hits++;
    *id = r->id;
  }
  if (hits == 1) return 1;
  // (Without its digit it names both.)
  const char *letters = mi_letters(x, strlen(x));
  *id = NULL;
  return *letters && strncmp("maaslin", letters, strlen(letters)) == 0;
}

const char *cli_match (const char *from, const char *x) {

  if (strncmp(from, "metrics:", 8) == 0) return mi_metric_match(x, from + 8);
  int               n;
  const cli_name_t *rows = rows_of(from, &n);
  for (int k = 0; k < n; k++) if (strcmp(rows[k].id, x) == 0) return rows[k].id;
  if (strcmp(from, "norms") == 0) return match_norm(x);
  if (strcmp(from, "gradients") == 0) {   // (By their whole name.)
    for (int k = 0; k < n; k++) if (cli_same(rows[k].id, x)) return rows[k].id;
    return NULL;
  }
  const char *id;
  if (strcmp(from, "da_tests") == 0 && match_digits(rows, n, x, &id)) return id;
  const char *needle = mi_letters(x, strlen(x));
  if (!*needle || n > MAX_NAMES_OF) return NULL;

  // A test's name that is another wrapper's is none here.
  static const char *const TESTS[] = { "dist_tests", "alpha_tests", "da_tests" }, *const OWN[] = { "DIST_TESTS", "ALPHA_TESTS", "DA_TESTS" };
  static const char *const OTHERS[] = { "DIST_TESTS", "ALPHA_TESTS", "DA_TESTS", "COUNT_ORDS", "ORDINATIONS" };
  for (int t = 0; t < 3; t++) {
    if (strcmp(from, TESTS[t]) != 0 || mi_is_method(OWN[t], needle)) continue;
    for (int k = 0; k < 5; k++) if (strcmp(OTHERS[k], OWN[t]) != 0 && mi_is_method(OTHERS[k], needle)) return NULL;
  }
  mi_registry_t *reg  = (mi_registry_t *) mi_alloc((size_t) n + 1, sizeof(mi_registry_t));
  const char    *hits[MAX_NAMES_OF + 1];
  for (int k = 0; k < n; k++) { mi_registry_t r = { rows[k].id, rows[k].div, rows[k].name, rows[k].more }; reg[k] = r; }
  return mi_match_name(reg, n, needle, from, hits) == 1 ? hits[0] : NULL;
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
  const char *id = chosen ? cli_match(sel->from, chosen) : NULL;
  for (int m = fn->methods; id && m < fn->methods + fn->n_methods; m++) {
    if (strcmp(CLI_METHODS[m].id, id) != 0) continue;
    s->method = &CLI_METHODS[m];
    for (int k = 0; k < s->method->n_params && s->n < MAX_PARAMS; k++) s->param[s->n++] = &CLI_PARAMS[CLI_ARGS[s->method->params + k]];
  }
  return s;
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

void cli_named (const char *arg, const char *const *words, int n, int once, mi_json_t *out, mi_json_t *(*make)(const char *arg, const char *const *words, int n)) {

  const char **key = (const char **) mi_alloc((size_t) n + 1, sizeof(char *)), **value = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
  for (int k = 0; k < n; k++) {
    size_t eq = strcspn(words[k], "=");
    if (!eq || !words[k][eq] || !words[k][eq + 1])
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

  unsigned   all = cli_types(p);
  mi_json_t *out;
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
        for (int j = 0; j < n; j++) { size_t eq = strcspn(words[j], "="); named &= eq && words[j][eq] && words[j][eq + 1]; }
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
// Values.
//======================================================
void cli_problem (cli_problems_t *out, const char *arg, const char *message, const char *type) {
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

const mi_json_t *cli_value_at (const mi_json_t *x, size_t k) {
  return x->type == MI_J_ARRAY ? &x->v.item[k] : x;
}

size_t cli_n_values (const mi_json_t *x) {
  return x->type == MI_J_ARRAY ? x->n : 1;
}

static const char *number_of (double x) {
  char *s = (char *) mi_alloc(MI_NUMBER_LEN, 1);
  mi_number_text(x, s);
  return s;
}

const char *cli_value_text (const mi_json_t *x) {
  return x->type == MI_J_STRING ? x->v.s : x->type == MI_J_NUMBER ? mi_as_character(x->v.d) :
         x->type == MI_J_TRUE ? "TRUE" : x->type == MI_J_FALSE ? "FALSE" : "NA";
}

static int all_are (const mi_json_t *x, int type) {
  if (x->type == MI_J_OBJECT || !cli_n_values(x)) return 0;
  for (size_t k = 0; k < cli_n_values(x); k++) {
    int t = cli_value_at(x, k)->type;
    if (t != type && !(type == MI_J_TRUE && t == MI_J_FALSE)) return 0;
  }
  return 1;
}

const char *cli_one_string (const cli_value_t *v) {
  if (v->kind != V_WORDS || v->json->type == MI_J_OBJECT || cli_n_values(v->json) != 1) return NULL;
  const mi_json_t *x = cli_value_at(v->json, 0);
  return x->type == MI_J_STRING ? x->v.s : NULL;
}


//======================================================
// The checks of a value: schema_type(). Each gives what is
// wrong, a whole sentence, or NULL.
//======================================================
typedef struct {
  const cli_call_t  *call;
  const cli_param_t *p;
  mi_json_t         *x;
} check_t;

#define SAYS(p, ...) mi_text("%s%s", cli_flag_name((p)->name), mi_text(__VA_ARGS__))

static const char *choice_list (const cli_param_t *p) {
  const char *all = "", *sep = "";
  for (const char *w = p->choices; *w; sep = ", ") {
    size_t      len  = strcspn(w, " ");
    const char *id   = mi_text("%.*s", (int) len, w), *name = p->from ? cli_name_of(p->from, id) : NULL;
    // (Numbers and names as they are, text in quotes.)
    all = mi_text(p->numeric || name ? "%s%s%s" : "%s%s\"%s\"", all, sep, name ? name : id);
    w  += len;
    w  += strspn(w, " ");
  }
  return all;
}

// What is wrong with a number or a whole number.
static const char *check_numbers (const check_t *c, int whole) {
  const cli_param_t *p = c->p;
  const mi_json_t   *x = c->x;
  if (!all_are(x, MI_J_NUMBER)) return SAYS(p, " must be a number.");
  for (size_t k = 0; k < cli_n_values(x); k++) if (mi_isnan(cli_value_at(x, k)->v.d)) return SAYS(p, " must be a number.");
  for (size_t k = 0; k < cli_n_values(x) && whole; k++) {
    double d = cli_value_at(x, k)->v.d;
    if (mi_isfinite(d) && floor(d) != d) return SAYS(p, " must be a whole number.");
  }
  int off = 0;
  for (size_t k = 0; k < cli_n_values(x); k++) {
    double d = cli_value_at(x, k)->v.d;
    off |= (p->above_min ? d <= p->min : d < p->min) || (p->below_max ? d >= p->max : d > p->max);
  }
  if (!off) return NULL;
  const char *lo = mi_isnan(p->min) ? "" : mi_text("%s%s", p->above_min ? "greater than " : "at least ", mi_as_character(p->min));
  const char *hi = mi_isnan(p->max) ? "" : mi_text("%s%s", p->below_max ? "less than " : "at most ", mi_as_character(p->max));
  return SAYS(p, " must be %s%s%s.", lo, *lo && *hi ? " and " : "", hi);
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

static const char *check_choice (const check_t *c) {
  const cli_param_t *p  = c->p;
  int                ok = c->x->type != MI_J_OBJECT;
  for (size_t k = 0; ok && k < cli_n_values(c->x); k++) {
    const mi_json_t *v = cli_value_at(c->x, k);
    if (p->numeric) { ok = v->type == MI_J_NUMBER && cli_among(number_of(v->v.d), p->choices); continue; }
    const char *id = v->type != MI_J_STRING ? NULL : p->from ? cli_match(p->from, v->v.s) : fixed_choice(p, v->v.s);
    ok = id && cli_among(id, p->choices);
  }
  if (ok) {
    for (size_t k = 0; k < cli_n_values(c->x) && !p->numeric; k++) {
      mi_json_t *v = (mi_json_t *) cli_value_at(c->x, k);
      v->v.s = p->from ? cli_match(p->from, v->v.s) : fixed_choice(p, v->v.s);
    }
    return NULL;
  }
  const char *given = "";
  for (size_t k = 0; c->x->type != MI_J_OBJECT && k < cli_n_values(c->x); k++) given = mi_text("%s%s%s", given, k ? "\", \"" : "", cli_value_text(cli_value_at(c->x, k)));
  return SAYS(p, " must be one of: %s, not \"%s\".", choice_list(p), given);
}


//======================================================
// Variables of the samples.
//======================================================
const mi_node *cli_column (const mi_node *data, const char *name) {
  return data ? mi_node_get(data, name) : NULL;
}

static int n_rows (const mi_node *data) {
  const mi_node *rows = data ? mi_node_attr(data, "row.names") : NULL;
  return rows ? (int) rows->n : -1;
}

const char *cli_column_names (const mi_node *data) {
  const mi_node *names = mi_node_attr(data, "names");
  const char    *all   = "";
  for (size_t k = 0; names && k < names->n; k++) all = mi_text("%s%s%s", all, k ? ", " : "", names->v.s[k]);
  return all;
}

const char *const *cli_levels (const mi_node *x, int *n) {
  const mi_node *own = mi_node_attr(x, "levels");
  if (x->type == MI_T_INTEGER && own) { *n = (int) own->n; return own->v.s; }
  mi_factor_t g;
  if (mi_is_numeric(x)) { mi_groups_read(x, "data", &g); *n = g.n_levels; return NULL; }
  mi_factor_read(x, "data", &g);
  *n = g.n_levels;
  return g.levels;
}

// What an argument has, as schema_state()'s value() gives it.
static mi_json_t *default_of (const cli_param_t *p) {
  if (p->dflt_is == DFLT_TEXT && !p->choices) return mi_json_str(p->dflt);
  mi_json_t *out = mi_json_new(MI_J_ARRAY);
  for (const char *w = p->dflt; w && *w; ) {
    size_t      len = strcspn(w, " ");
    const char *one = mi_text("%.*s", (int) len, w);
    mi_json_add(out, p->dflt_is == DFLT_NUMBER ? mi_json_num(cli_number(one)) : p->dflt_is == DFLT_LOGICAL ? mi_json_lgl(cli_same(one, "true")) : mi_json_str(one));
    w += len;
    w += strspn(w, " ");
  }
  return one_or_all(out);
}

cli_value_t cli_value_of (const cli_call_t *c, const char *arg) {
  cli_value_t        v = { V_NONE, NULL, NULL };
  int                k = cli_param_at(c->specs, arg);
  if (k < 0) return v;
  const cli_param_t *p = c->specs->param[k];
  if (c->facts->values[k]) { v.kind = V_VALUES; v.values = c->facts->values[k]; return v; }
  v.json = mi_json_get(c->args, arg);
  // (Of what isn't checked here, only that it is given is known.)
  if (v.json && (p->r_only || (v.json->type == MI_J_OBJECT && p->type != P_MODEL && p->type != P_COLUMN_SETS))) {
    v.kind = v.json->type == MI_J_NULL ? V_NONE : V_FILE;
    v.json = NULL;
    return v;
  }
  if (v.json) { v.kind = v.json->type == MI_J_NULL ? V_NONE : V_WORDS; return v; }
  if (mi_json_get(c->inputs, arg)) { v.kind = V_FILE; return v; }
  if (p->r_only || !p->dflt) return v;
  v.kind = V_WORDS;
  v.json = default_of(p);
  return v;
}

// schema_columns(): names of columns, of the class that the argument wants.
static const char *check_names (const cli_param_t *p, const char *const *names, int n, const mi_node *data, int of_class) {

  if (!data) return NULL;
  const char *none = "", *odd = "";
  int         missing = 0, n_odd = 0;
  for (int k = 0; k < n; k++) {
    if (cli_column(data, names[k])) continue;
    int before = 0;
    for (int j = 0; j < k; j++) before |= strcmp(names[j], names[k]) == 0;
    if (!before) none = mi_text("%s%s\"%s\"", none, missing++ ? ", " : "", names[k]);
  }
  if (missing) return SAYS(p, ": the metadata has no column %s. Its columns: %s.", none, cli_column_names(data));
  for (int k = 0; k < n && of_class == CLASS_NUMERIC; k++) {
    const mi_node *x = cli_column(data, names[k]);
    if (mi_is_numeric(x) && !mi_node_inherits(x, "factor")) continue;
    // Those of a second table may be true and false, 0 and 1.
    if (p->type == P_COLUMNS && (cli_types(p) & BIT(P_COUNTS)) && !mi_node_inherits(x, "factor")) {
      int                m, ok = 1;
      const char *const *lev = cli_levels(x, &m);
      for (int l = 0; l < m; l++) ok &= strcmp(lev[l], "FALSE") == 0 || strcmp(lev[l], "TRUE") == 0;
      if (m && ok) continue;
    }
    odd = mi_text("%s%s%s", odd, n_odd++ ? ", " : "", names[k]);
  }
  return n_odd ? SAYS(p, " must name numeric columns: %s is not.", odd) : NULL;
}

static const char **strings_of (const mi_json_t *x) {
  const char **s = (const char **) mi_alloc(cli_n_values(x) + 1, sizeof(char *));
  for (size_t k = 0; k < cli_n_values(x); k++) s[k] = cli_value_at(x, k)->v.s;
  return s;
}

static const char *check_columns (const check_t *c) {
  if (!all_are(c->x, MI_J_STRING)) return SAYS(c->p, " must name columns of the metadata.");
  return check_names(c->p, strings_of(c->x), (int) cli_n_values(c->x), c->call->facts->data, c->p->of_class);
}

static const char *check_values (const check_t *c) {
  size_t n    = c->x->type == MI_J_OBJECT ? 0 : cli_n_values(c->x);
  int    rows = n_rows(c->call->facts->data);
  if (!n) return SAYS(c->p, " must be a vector of values.");
  // Text given for numeric columns is their names.
  if (c->p->type == P_COLUMNS && c->p->of_class == CLASS_NUMERIC && all_are(c->x, MI_J_STRING)) return SAYS(c->p, " must name columns of the metadata, or be numbers.");
  if (rows >= 0 && n != (size_t) rows) return SAYS(c->p, " must have one value per sample (%d), not %.0f.", rows, (double) n);
  return NULL;
}

// Column names, or one value per sample: names when they are all columns.
static const char *check_samples (const check_t *c) {
  const mi_node *data = c->call->facts->data;
  size_t         n    = cli_n_values(c->x);
  int            rows = n_rows(data), text = all_are(c->x, MI_J_STRING);
  if (text && data) {
    int all = 1;
    for (size_t k = 0; k < n; k++) all &= cli_column(data, cli_value_at(c->x, k)->v.s) != NULL;
    text = all || rows < 0 || n != (size_t) rows;
  }
  else if (text) text = !c->p->max_n || n <= (size_t) c->p->max_n;
  if (!text) return check_values(c);
  if (c->p->max_n && n > (size_t) c->p->max_n) return SAYS(c->p, " names at most %d column%s.", c->p->max_n, c->p->max_n > 1 ? "s" : "");
  return check_names(c->p, strings_of(c->x), (int) n, data, c->p->of_class);
}

static const char *check_features (const check_t *c) {
  size_t n = cli_n_values(c->x);
  if (all_are(c->x, MI_J_STRING) || all_are(c->x, MI_J_TRUE)) return NULL;
  if (!all_are(c->x, MI_J_NUMBER)) return SAYS(c->p, " must be feature names, indices or a logical vector.");
  for (size_t k = 0; k < n; k++) {
    double d = cli_value_at(c->x, k)->v.d;
    if (mi_isnan(d) || floor(d) != d || d < 1) return SAYS(c->p, " must be feature indices.");
  }
  return NULL;
}

// The column whose values an argument of the type P_LEVELS takes: levels_column().
// *arg: the argument that names it; the column's name, or NULL when unknown.
static const char *levels_column (const cli_call_t *c, const cli_param_t *p, const char **arg) {
  *arg = p->of;
  const mi_json_t *given = mi_json_get(c->args, p->of);
  if (strcmp(p->of, "groups") == 0 && (!given || given->type == MI_J_NULL) && !mi_json_get(c->inputs, p->of)) {
    const mi_json_t *term = mi_json_get(c->args, "term"), *f = mi_json_get(c->args, "formula");
    if (term && term->type != MI_J_NULL) { *arg = "term"; given = term; }
    else if (f && f->type != MI_J_NULL) {
      *arg = "formula";
      return cli_first_term(f);
    }
  }
  if (!given || cli_n_values(given) != 1 || cli_value_at(given, 0)->type != MI_J_STRING) return NULL;
  return cli_value_at(given, 0)->v.s;
}

// For a `contrast` with a formula, where neither `groups` nor `term` says of what: 1,
// and what is wrong (*why), when its values are not levels of one of the categorical
// variables of the formula. contrast_variables() and its use.
static int check_contrast (const check_t *c, const char **why) {
  const mi_json_t *f = mi_json_get(c->call->args, "formula"), *g = mi_json_get(c->call->args, "groups"), *t = mi_json_get(c->call->args, "term");
  const mi_node   *data = c->call->facts->data;
  if (strcmp(c->p->name, "contrast") != 0 || strcmp(c->p->of, "groups") != 0 || !f || f->type == MI_J_NULL) return 0;
  if ((g && g->type != MI_J_NULL) || mi_json_get(c->call->inputs, "groups") || (t && t->type != MI_J_NULL)) return 0;
  *why = NULL;
  if (c->x->type == MI_J_OBJECT) { *why = SAYS(c->p, " must be levels of a variable of --formula."); return 1; }
  for (size_t k = 0; k < cli_n_values(c->x); k++) {
    int u = cli_value_at(c->x, k)->type;
    if (u == MI_J_NULL || u > MI_J_STRING) { *why = SAYS(c->p, " must be levels of a variable of --formula."); return 1; }
  }
  int                m, some = 0;
  const char *const *vars = cli_main_effects(f, &m);
  const char        *all = "", *given = "";
  for (int v = 0; v < m; v++) {
    const mi_node     *x = cli_column(data, vars[v]);
    int                n = 0, hits = 0;
    const char *const *lev = x ? cli_levels(x, &n) : NULL;
    if (!lev || !n) continue;
    for (size_t k = 0; k < cli_n_values(c->x); k++) for (int l = 0; l < n; l++)
      if (strcmp(lev[l], cli_value_text(cli_value_at(c->x, k))) == 0) { hits++; break; }
    if ((size_t) hits == cli_n_values(c->x)) return 1;
    all = mi_text("%s%s\"%s\": ", all, some++ ? "; " : "", vars[v]);
    for (int l = 0; l < n; l++) all = mi_text("%s%s%s", all, l ? ", " : "", lev[l]);
  }
  for (size_t k = 0; k < cli_n_values(c->x); k++) given = mi_text("%s%s%s", given, k ? ", " : "", cli_value_text(cli_value_at(c->x, k)));
  if (some) *why = SAYS(c->p, " must be levels of one categorical variable of --formula (%s), not %s.", all, given);
  return 1;
}

// Values of the variable of another argument. `by_number`: *whole gets 1 for
// levels that are given by number.
static const char *check_levels (const check_t *c, int *whole) {
  const cli_param_t *p = c->p;
  const char        *own, *arg, *name = levels_column(c->call, p, &arg);
  if (check_contrast(c, &own)) return own;
  const mi_node     *col  = name ? cli_column(c->call->facts->data, name) : NULL;
  int                n    = 0, numbers = (cli_types(p) & BIT(P_INTEGER)) != 0;
  const char *const *lev  = col ? cli_levels(col, &n) : NULL;
  int                plain = c->x->type != MI_J_OBJECT;
  for (size_t k = 0; plain && k < cli_n_values(c->x); k++) { int t = cli_value_at(c->x, k)->type; plain = t != MI_J_NULL && t <= MI_J_STRING; }
  if (!plain) return SAYS(p, " must be values of --%s.", arg);
  if (numbers && all_are(c->x, MI_J_NUMBER)) {
    const char *why = check_numbers(c, 1);
    *whole = 1;
    if (why) return why;
    for (size_t k = 0; col && k < cli_n_values(c->x); k++)
      if (cli_value_at(c->x, k)->v.d > n) return SAYS(p, " must be levels of --%s, by name or by number (1 to %d).", arg, n);
    return NULL;
  }
  if (!lev || !n) return NULL;
  const char *miss = "", *all = "";
  int         n_miss = 0;
  for (size_t k = 0; k < cli_n_values(c->x); k++) {
    const char *s   = cli_value_text(cli_value_at(c->x, k));
    int         has = 0;
    for (int l = 0; l < n; l++) has |= lev[l] && strcmp(lev[l], s) == 0;
    for (size_t j = 0; j < k; j++) has |= strcmp(cli_value_text(cli_value_at(c->x, j)), s) == 0;
    if (!has) miss = mi_text("%s%s%s", miss, n_miss++ ? ", " : "", s);
  }
  if (!n_miss) return NULL;
  for (int l = 0; l < n; l++) all = mi_text("%s%s%s", all, l ? ", " : "", lev[l] ? lev[l] : "NA");
  return SAYS(p, " must be values of --%s (\"%s\": %s)%s, not %s.", arg, name, all, numbers ? " or their numbers" : "", miss);
}

// The columns of the metadata with nothing but whether each is of numbers, which is
// all that a model's check looks at.
static const mi_node *kinds_of_columns (const mi_node *data) {
  if (!data) return NULL;
  mi_node *out = mi_node_new(NULL, MI_T_LIST, data->n);
  for (size_t k = 0; k < data->n; k++)
    out->v.list[k] = mi_node_new(NULL, mi_is_numeric(data->v.list[k]) && !mi_node_inherits(data->v.list[k], "factor") ? MI_T_DOUBLE : MI_T_STRING, 0);
  mi_node_set_attr(NULL, out, "names", mi_node_attr(data, "names"));
  return out;
}

static const char *check_model (const check_t *c) {
  mi_node *allows = mi_node_new(NULL, MI_T_LIST, 5);
  size_t   n      = 0;
  for (const char *w = c->p->model; w && *w && n < 5; ) {
    size_t      len = strcspn(w, " "), eq = strcspn(w, "= ");
    const char *key = mi_text("%.*s", (int) eq, w);
    mi_node_set(NULL, allows, n++, key, eq < len ? mi_node_string(NULL, mi_text("%.*s", (int) (len - eq - 1), w + eq + 1)) : mi_node_logical(NULL, 1));
    w += len;
    w += strspn(w, " ");
  }
  allows->n = n;
  if (n) mi_node_attr(allows, "names")->n = n;
  mi_formula_err_t err;
  const char      *text;
  if (mi_formula_from_parts(cli_arg_node(c->p, c->x, P_MODEL), n ? allows : NULL, kinds_of_columns(c->call->facts->data), &text, &err)) {
    mi_formula_say(&err, mi_text("--%s", c->p->name), c->p->name);
    return err.text;
  }
  // (A formula stays as it was written.)
  if (!(all_are(c->x, MI_J_STRING) && cli_n_values(c->x) == 1 && strchr(cli_value_at(c->x, 0)->v.s, '~'))) *c->x = *mi_json_str(text);
  return NULL;
}

static const char *check_column_sets (const check_t *c) {
  const cli_param_t *p     = c->p;
  int                least = p->min_n ? p->min_n : 2;
  if (c->x->type != MI_J_OBJECT)
    return SAYS(p, " must be a list of sets of columns of the metadata, each named, such as list(env = c(\"ph\", \"temp\"), space = c(\"x\", \"y\")).");
  if (c->x->n < (size_t) least || (p->max_n && c->x->n > (size_t) p->max_n))
    return SAYS(p, " must have from %d to %s sets, not %.0f.", least, p->max_n ? mi_text("%d", p->max_n) : "Inf", (double) c->x->n);
  for (size_t k = 0; k < c->x->n; k++) {
    mi_json_t  *v = &c->x->v.item[k];
    const char *why;
    if (!all_are(v, MI_J_STRING)) return SAYS(p, " must hold column names of the metadata in each set.");
    const char *one = cli_n_values(v) == 1 ? cli_value_at(v, 0)->v.s : NULL;
    if (one && strchr(one, '~')) {
      mi_formula_t     f;
      mi_formula_err_t err;
      mi_names_t       vars = { NULL, 0, 0 };
      if (mi_formula_read(one, c->call->facts->data, SAYS(p, " must hold column names of the metadata or formulas."), &f, &err)) return err.text;
      mi_expr_names(f.rhs, &vars);
      why = check_names(p, vars.s, vars.n, c->call->facts->data, CLASS_ANY);
    }
    else why = check_names(p, strings_of(v), (int) cli_n_values(v), c->call->facts->data, CLASS_ANY);
    if (why) return why;
  }
  return NULL;
}

// One type or form: schema_type(). *as gets the type that the values are read as.
static const char *check_type (const check_t *c, int type, int *as) {
  const cli_param_t *p = c->p;
  *as = type;
  switch (type) {
    case P_LOGICAL:  return all_are(c->x, MI_J_TRUE) ? NULL : SAYS(p, " must be TRUE or FALSE.");
    case P_INTEGER:  return check_numbers(c, 1);
    case P_NUMBER:   return check_numbers(c, 0);
    case P_STRING:   return all_are(c->x, MI_J_STRING) ? NULL : SAYS(p, " must be a character string.");
    case P_CHOICE:   return check_choice(c);
    case P_VALUES:   return check_values(c);
    case P_SAMPLES:  return check_samples(c);
    case P_COLUMNS:  return check_columns(c);
    case P_FEATURES: return check_features(c);
    case P_MODEL:    return check_model(c);
    case P_LEVELS: {
      int         whole = 0;
      const char *why   = check_levels(c, &whole);
      if (whole) *as = P_INTEGER;
      return why;
    }
    case P_RANK: {
      int one = all_are(c->x, MI_J_STRING) && cli_n_values(c->x) == 1 && *cli_value_at(c->x, 0)->v.s;
      return one ? NULL : SAYS(p, " must name a rank of the taxonomy, such as \"Phylum\".");
    }
    case P_FORMULA: {
      int one = all_are(c->x, MI_J_STRING) && cli_n_values(c->x) == 1 && strchr(cli_value_at(c->x, 0)->v.s, '~');
      return one ? NULL : SAYS(p, " must be a formula.");
    }
    case P_LIST:        return c->x->type == MI_J_OBJECT || c->x->list ? NULL : SAYS(p, " must be a list.");
    case P_COLUMN_SETS: return check_column_sets(c);
    // R objects, which only reach here as forms of another argument.
    case P_MATRIX: case P_TABLE: return SAYS(p, " must be a matrix or data frame.");
    case P_FUNCTION:   return SAYS(p, " must be a function.");
    case P_DIST:       return SAYS(p, " must be distances.");
    case P_COUNTS:     return SAYS(p, " must be a count table.");
    case P_ORDINATION: return SAYS(p, " must be an ordination.");
  }
  return NULL;
}

// The other forms that a value can have here, in words: forms_text().
static const char *forms_text (const cli_param_t *p) {
  const char *all = "";
  for (int k = 0; p->forms[k]; k++) {
    int         f = p->forms[k];
    const char *w = f == P_LOGICAL ? "TRUE or FALSE" : f == P_INTEGER ? "a whole number" : f == P_NUMBER ? "a number" : f == P_STRING ? "text" :
                    f == P_FORMULA ? "a formula" : NULL;
    if (f == P_CHOICE && p->choices) {
      w = "";
      int n = 0, i = 0;
      while (mi_word(p->choices, n)) n++;
      for (; i < n; i++) w = mi_text("%s%s%s", w, !i ? "" : i == n - 1 ? " or " : ", ", mi_text(p->numeric ? "%s" : "\"%s\"", mi_word(p->choices, i)));
    }
    if (w) all = mi_text("%s%s%s", all, *all ? ", or " : "", w);
  }
  return *all ? all : NULL;
}

// What is wrong with a value, or NULL: schema_value().
static const char *check_value (const cli_call_t *call, const cli_param_t *p, mi_json_t *x, int *as) {
  check_t c = { call, p, x };
  *as = p->type;
  if (x->type == MI_J_NULL) return p->has_auto || p->or_null ? NULL : SAYS(p, " must not be NULL.");
  if (p->has_auto && x->type != MI_J_OBJECT && cli_n_values(x) == 1 && cli_value_at(x, 0)->type == MI_J_STRING && strcmp(cli_value_at(x, 0)->v.s, "auto") == 0) {
    *as = P_STRING;
    return NULL;
  }
  if (p->max_n && x->type != MI_J_OBJECT && cli_n_values(x) > (size_t) p->max_n && p->type != P_SAMPLES)
    return SAYS(p, " takes at most %d value%s, not %.0f.", p->max_n, p->max_n > 1 ? "s" : "", (double) cli_n_values(x));

  // One word that starts with `~` is a formula wherever one can be given, and no column's
  // name: is_formula_word().
  int takes = 0;
  for (int k = 0; p->forms[k]; k++) takes |= p->forms[k] == P_FORMULA;
  if (takes && p->type != P_MODEL && all_are(x, MI_J_STRING) && cli_n_values(x) == 1 && *cli_value_at(x, 0)->v.s == '~') {
    mi_formula_t     f;
    mi_formula_err_t err;
    *as = P_FORMULA;
    return mi_formula_parse(cli_value_at(x, 0)->v.s, &f, &err) ? SAYS(p, " is not a formula.") : NULL;
  }

  const char *why = check_type(&c, p->type, as);
  if (!why) return NULL;
  for (int k = 0; p->forms[k]; k++) if (!check_type(&c, p->forms[k], as)) {
    if (*as == P_FORMULA) *as = p->type;   // (`y ~ x`: as it was given, for the function to refuse.)
    return NULL;
  }
  *as = p->type;
  const char *other = p->type == P_LOGICAL || p->type == P_INTEGER || p->type == P_NUMBER || p->type == P_STRING || p->type == P_CHOICE ? forms_text(p) : NULL;
  return other ? mi_text("%s It may also be %s.", why, other) : why;
}

void cli_check_args (const cli_call_t *c, int *as, cli_problems_t *out) {

  const cli_specs_t *s = c->specs;
  int                bad[MAX_PARAMS] = { 0 };

  // Without a method that is one, its arguments can't be checked.
  mi_json_t *sel = s->method ? mi_json_get(c->args, s->fn->selector) : NULL;
  int        what;
  if (sel && check_value(c, cli_param(s, s->fn->selector), sel, &what)) {
    cli_specs_t own   = *s;
    cli_call_t  other = *c;
    own.method  = NULL;
    own.n       = s->fn->n_params;
    other.specs = &own;
    other.args  = mi_json_new(MI_J_OBJECT);
    for (size_t a = 0; a < c->args->n; a++) if (cli_param_at(&own, c->args->key[a]) >= 0) mi_json_set(other.args, c->args->key[a], &c->args->v.item[a]);
    cli_check_args(&other, as, out);
    return;
  }
  for (int k = 0; k < s->n; k++) {
    const cli_param_t *p = s->param[k];
    if (p->required && !p->r_only && !mi_json_get(c->args, p->name) && !mi_json_get(c->inputs, p->name))
      cli_problem(out, p->name, mi_text("`%s()` needs %s.", k < s->fn->n_params ? s->fn->name : s->method->fn, cli_flag_name(p->name)), "missing");
  }
  for (size_t a = 0; a < c->args->n; a++) {
    int                k = cli_param_at(s, c->args->key[a]);
    const cli_param_t *p = s->param[k];
    mi_json_t         *x = &c->args->v.item[a];
    as[k] = P_NONE;
    // Files' and hosts' settings are for the function to check, and so are named
    // values where one would do.
    if (p->r_only || (x->type == MI_J_OBJECT && p->type != P_MODEL && p->type != P_COLUMN_SETS)) continue;
    const char *why = check_value(c, p, x, &as[k]);
    if (!why) continue;
    cli_problem(out, p->name, why, "invalid");
    bad[k] = 1;
  }
  cli_check_rules(c, bad, out);
}


//======================================================
// Nodes.
//======================================================
mi_node *cli_arg_node (const cli_param_t *p, const mi_json_t *x, int as) {

  if (x->type == MI_J_NULL) return mi_node_null(NULL);
  if (x->type == MI_J_OBJECT) {
    mi_node *out = mi_node_new(NULL, MI_T_LIST, x->n);
    for (size_t k = 0; k < x->n; k++) mi_node_set(NULL, out, k, x->key[k], cli_arg_node(p, &x->v.item[k], P_NONE));
    return out;
  }
  size_t n = cli_n_values(x);
  int    t = MI_J_NULL, mixed = 0;
  for (size_t k = 0; k < n; k++) {
    int u = cli_value_at(x, k)->type;
    if (u == MI_J_TRUE) u = MI_J_FALSE;
    if (u == MI_J_NULL) continue;
    if (u > MI_J_STRING || (t != MI_J_NULL && u != t)) mixed = 1;
    t = u;
  }
  if (mixed || !n) {
    mi_node *out = mi_node_new(NULL, MI_T_LIST, n);
    for (size_t k = 0; k < n; k++) out->v.list[k] = cli_arg_node(p, cli_value_at(x, k), P_NONE);
    return out;
  }

  // Whole numbers of an argument that takes them are integers.
  int whole = t == MI_J_NUMBER && (as == P_INTEGER || as == P_FEATURES);
  for (size_t k = 0; k < n && whole; k++) {
    const mi_json_t *v = cli_value_at(x, k);
    whole = v->type == MI_J_NUMBER && floor(v->v.d) == v->v.d && fabs(v->v.d) <= INT_MAX;
  }
  // A formula, written as R writes it. (The record has the user's words.)
  mi_formula_t     f;
  mi_formula_err_t err;
  if (as == P_FORMULA && t == MI_J_STRING && n == 1 && !mi_formula_parse(cli_value_at(x, 0)->v.s, &f, &err)) {
    mi_node *fo = mi_node_new(NULL, MI_T_FORMULA, 1);
    fo->v.s[0] = mi_formula_text(&f);
    mi_node_set_attr(NULL, fo, "class", mi_node_string(NULL, "formula"));
    return fo;
  }

  mi_node *out = mi_node_new(NULL, t == MI_J_STRING ? MI_T_STRING : t == MI_J_NUMBER ? (whole ? MI_T_INTEGER : MI_T_DOUBLE) : MI_T_LOGICAL, n);
  for (size_t k = 0; k < n; k++) {
    const mi_json_t *v    = cli_value_at(x, k);
    int              none = v->type == MI_J_NULL;
    if      (t == MI_J_STRING) out->v.s[k] = none ? NULL : v->v.s;
    else if (t != MI_J_NUMBER) out->v.i[k] = none ? MI_NA_INT : v->type == MI_J_TRUE;
    else if (whole)            out->v.i[k] = (int) v->v.d;
    else                       out->v.d[k] = none ? MI_NA_REAL : v->v.d;
  }
  return out;
}
