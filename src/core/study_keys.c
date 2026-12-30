// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What a study says of its samples, in place of an argument that a call lacks
// (study_keys.h). mieco's own.

#include "study_keys.h"
#include "call.h"
#include "dist_tests.h"
#include "formula.h"

#include <stdlib.h>   // getenv

static int given (const mi_node *x) { return x && x->type != MI_T_NULL; }

static const struct { const char *name, *word; } KEYS[MI_N_ROLES] = {
  { "subject", "subject_key" }, { "time", "time_key" }, { "batch", "batch_key" }, { "controls", "samp_category" } };


//======================================================
// The switch.
//======================================================
static int same_word (const char *x, const char *word) {
  for (; *x && *word; x++, word++) if ((*x >= 'A' && *x <= 'Z' ? *x - 'A' + 'a' : *x) != *word) return 0;
  return !*x && !*word;
}

int mi_key_defaults (int said) {
  if (said >= 0) return said != 0;
  const char *v = getenv("MIECO_KEY_DEFAULTS");
  if (!v || !*v || strcmp(v, "0") == 0 || same_word(v, "false")) return 0;
  if (strcmp(v, "1") == 0 || same_word(v, "true")) return 1;
  mi_input_error(NULL, NULL, "The environment variable MIECO_KEY_DEFAULTS must be 1 or true, or 0 or false, not \"%s\".", v);
}

int mi_key_setting (const mi_node *x) {
  return x && x->type == MI_T_LOGICAL && x->n == 1 && x->v.i[0] != MI_NA_INT ? x->v.i[0] != 0 : -1;
}

int mi_key_named (const char *name) {
  for (int k = 0; name && k < MI_N_ROLES; k++) if (strcmp(KEYS[k].name, name) == 0) return 1;
  return 0;
}

// The arguments, by name. (Not `strata`, blocks of any kind: whether subjects are the right
// ones depends on what is tested, and for what doesn't change within a subject they leave
// nothing to permute.)
static const mi_key_use_t KEY_ARGS[] = {
  { "subjects", MI_KEY_SUBJECT }, { "plots", MI_KEY_SUBJECT }, { "states", MI_KEY_TIME }, { "time", MI_KEY_TIME }, { "neg", MI_KEY_CONTROLS }, { "batch", MI_KEY_BATCH } };
#define N_KEY_ARGS ((int) (sizeof(KEY_ARGS) / sizeof(KEY_ARGS[0])))

// What a column taken for an argument that a call can be without changes.
static const struct { const char *fn, *arg, *text; } CHANGES[] = {
  { "alpha_ttest",    "subjects", ", so the test is paired: give NULL for an unpaired one" },
  { "alpha_wilcoxon", "subjects", ", so the test is paired: give NULL for an unpaired one" },
  { "da_ttest",       "subjects", ", so the test is paired: give NULL for an unpaired one" },
  { "da_wilcoxon",    "subjects", ", so the test is paired: give NULL for an unpaired one" },
  { "dysbiosis_score", "subjects", ", so a score leaves out the controls of its own subject: give NULL to leave out only the sample itself" },
  { "rademu",         "subjects", ", so the samples of a subject are repeated measures: give NULL for independent samples" },
  { "permanova",      "plots",    ", so whole subjects are permuted: give NULL to permute samples" },
  { "principal_response_curves", "plots", ", so whole subjects are permuted: give NULL to permute samples" },
  { "decontam",       "batch",    ", so each batch is scored on its own and the scores combined: give NULL to score all samples together" },
  { "percentile_norm", "batch",   ", so each batch is compared with its own controls: give NULL for one batch" },
  { "decontam",       "neg",      ": give NULL for none" },
  { "plot_frequency", "neg",      ": give NULL for none" },
  { NULL, NULL, NULL } };


//======================================================
// Which arguments.
//======================================================
typedef struct { const char *fn; const mi_node *test; const char *id; } match_t;
static void match_it (void *x) {
  match_t *m = (match_t *) x;
  m->id = mi_wrapped_test(m->fn, m->test);
}

// The function that reads the arguments: `fn`, or the method that it runs by its name
// (NULL: there is none of that name, which the call will say).
static const char *reader (const char *fn, const mi_node *args) {
  static const char *const WRAPPERS[] = { "alpha_test", "da_test", "dist_test", "da_sensitivity", NULL };
  int k = 0;
  while (WRAPPERS[k] && strcmp(WRAPPERS[k], fn) != 0) k++;
  if (!WRAPPERS[k]) return fn;
  match_t      m = { fn, args ? mi_node_get(args, "test") : NULL, NULL };
  mi_outcome_t o;
  if (!given(m.test) || mi_try(match_it, &m, &o) != MI_OK) return NULL;
  return m.id;
}

static int takes (const char *fn, const char *arg) {
  // (The one that only R has.)
  if (strcmp(fn, "plot_frequency") == 0) return strcmp(arg, "neg") == 0;
  const mi_arg_t *a = mi_fn_args(fn);
  while (a && a->name && strcmp(a->name, arg) != 0) a++;
  return a && a->name;
}

int mi_key_uses (const char *fn, const mi_node *args, mi_key_use_t *use) {
  const char *by = *fn == '.' ? NULL : reader(fn, args);
  int         n  = 0;
  if (!by) return 0;
  const mi_node *measure = args ? mi_node_get(args, "measure") : NULL, *strata = args ? mi_node_get(args, "strata") : NULL, *perms = args ? mi_node_get(args, "permutations") : NULL;
  for (int k = 0; k < N_KEY_ARGS; k++) {
    const char *arg = KEY_ARGS[k].arg;
    if (!takes(by, arg) || (args && mi_node_get(args, arg))) continue;
    // (A mean needs no times. `measure` may be the start of a word.)
    if (strcmp(by, "subject_summary") == 0 && strcmp(arg, "states") == 0) {
      const char *s = measure && measure->type == MI_T_STRING && measure->n == 1 ? measure->v.s[0] : NULL;
      if (!s || strncmp("mean", s, strlen(s)) == 0) continue;
    }
    // (Who gives strata, or the permutations themselves, has said how the samples belong
    // together. No function takes that and `subjects`, or `plots`.)
    if (KEY_ARGS[k].key == MI_KEY_SUBJECT && (given(strata) || (given(perms) && mi_node_attr(perms, "dim")))) continue;
    use[n++] = KEY_ARGS[k];
  }
  return n;
}

void mi_key_columns (const mi_node *x, const char *column[MI_N_ROLES]) {
  const mi_node *names = x && x->type == MI_T_STRING ? mi_node_attr(x, "names") : NULL;
  for (int k = 0; k < MI_N_ROLES; k++) {
    column[k] = NULL;
    for (size_t j = 0; names && j < x->n; j++) if (names->v.s[j] && strcmp(names->v.s[j], KEYS[k].name) == 0) column[k] = x->v.s[j];
  }
}


//======================================================
// Filled in, and said.
//======================================================
static mi_node *text_by_name (const char *const *s, const char *const *names, int n) {
  mi_node *x = mi_node_new(mi_result_pool(), MI_T_STRING, (size_t) n), *nm = mi_node_new(mi_result_pool(), MI_T_STRING, (size_t) n);
  for (int k = 0; k < n; k++) { x->v.s[k] = mi_pool_string(mi_result_pool(), s[k]); nm->v.s[k] = mi_pool_string(mi_result_pool(), names[k]); }
  mi_node_set_attr(mi_result_pool(), x, "names", nm);
  return x;
}

// What a file hasn't.
static const char *lacks_key (int key) {
  return key == MI_KEY_CONTROLS ? "The file has no column `samp_category` with a \"negative control\", either."
                                : mi_text("The file has no `%s` that says which column it is, either.", KEYS[key].word);
}

// What it has, and isn't used.
static const char *off_key (int key, const char *column) {
  const char *const has = key == MI_KEY_CONTROLS ? "has negative controls in column" : mi_text("has the `%s`", KEYS[key].word);
  return mi_text("The file %s %s, which is taken only when key defaults are on: with --key-defaults or MIECO_KEY_DEFAULTS=1, in R `options(mieco.key_defaults = TRUE)`, "
                 "in Python `mieco.options.key_defaults = True`.", has, mi_name_list(&column, 1));
}

const mi_node *mi_key_fill (const char *fn, const mi_node *args, const char *const column[MI_N_ROLES], int said) {
  mi_key_use_t   use[MI_MAX_KEY_USES];
  int            m = mi_key_uses(fn, args, use), k = 0;
  if (!m) return args;
  int            on = mi_key_defaults(said);
  size_t         was = args ? args->n : 0, n = was;
  const mi_node *names = args ? mi_node_attr(args, "names") : NULL;
  mi_node       *out = mi_node_new(NULL, MI_T_LIST, was + (size_t) m);
  const char    *lacks[MI_MAX_KEY_USES], *why[MI_MAX_KEY_USES];
  int            n_lacks = 0;
  for (size_t j = 0; j < was; j++) mi_node_set(NULL, out, j, names && names->v.s[j] ? names->v.s[j] : "", args->v.list[j]);
  for (int a = 0; args && a < args->n_attr; a++) if (strcmp(args->attr_name[a], "names") != 0) mi_node_set_attr(NULL, out, args->attr_name[a], args->attr[a]);
  for (; k < m; k++) {
    const char *col = column[use[k].key];
    if (!on && !col) continue;
    if (!on || !col) { lacks[n_lacks] = use[k].arg; why[n_lacks++] = col ? off_key(use[k].key, col) : lacks_key(use[k].key); continue; }
    mi_node *x = mi_node_string(NULL, col);
    mi_node_set_attr(NULL, x, ".key", mi_node_string(NULL, KEYS[use[k].key].word));
    mi_node_set(NULL, out, n++, use[k].arg, x);
  }
  out->n = n;
  if (n) mi_node_attr(out, "names")->n = n;
  if (n_lacks) mi_node_set_attr(NULL, out, ".no_keys", text_by_name(why, lacks, n_lacks));
  return out;
}

static const char *word_on (const mi_node *x) {
  const mi_node *w = x && x->type == MI_T_STRING && x->n == 1 && x->v.s[0] ? mi_node_attr(x, ".key") : NULL;
  return w && w->type == MI_T_STRING && w->n == 1 ? w->v.s[0] : NULL;
}

int mi_key_marks (const mi_node *args, mi_node **columns, mi_node **words) {
  const mi_node *names = args ? mi_node_attr(args, "names") : NULL;
  const char    *arg[MI_MAX_KEY_USES], *column[MI_MAX_KEY_USES], *word[MI_MAX_KEY_USES];
  int            n = 0;
  for (size_t k = 0; names && k < args->n && n < MI_MAX_KEY_USES; k++) {
    const char *w = word_on(args->v.list[k]);
    if (!w || !names->v.s[k]) continue;
    arg[n] = names->v.s[k]; column[n] = args->v.list[k]->v.s[0]; word[n++] = w;
  }
  if (!n) return 0;
  if (columns) *columns = text_by_name(column, arg, n);
  if (words)   *words   = text_by_name(word, arg, n);
  return n;
}

const char *mi_key_text (const char *fn, const char *arg, const char *column, const char *word) {
  const char *more = "";
  for (int j = 0; fn && CHANGES[j].fn; j++) if (strcmp(CHANGES[j].fn, fn) == 0 && strcmp(CHANGES[j].arg, arg) == 0) more = CHANGES[j].text;
  // (That column is called as its key.)
  if (strcmp(word, KEYS[MI_KEY_CONTROLS].word) == 0) return mi_text("%s: column %s (the file's negative controls)%s", arg, mi_name_list(&column, 1), more);
  return mi_text("%s: column %s (the file's %s)%s", arg, mi_name_list(&column, 1), word, more);
}

void mi_key_say (const char *fn, const mi_node *args) {
  mi_node *columns, *words;
  int      n = mi_key_marks(args, &columns, &words);
  if (!n) return;
  const mi_node *arg  = mi_node_attr(columns, "names");
  const char    *by   = reader(fn, args), *line = "";
  for (int k = 0; k < n; k++) line = mi_text("%s%s%s", line, k ? "; " : "", mi_key_text(by, arg->v.s[k], columns->v.s[k], words->v.s[k]));
  mi_message_t m = { mi_text("%s.", line), "mieco_keys", fn, arg->v.s[0], columns, 0 };
  mi_message(&m);
}

const char *mi_no_key (const mi_frame_t *f, const char *arg) {
  const mi_node *names = f->no_keys ? mi_node_attr(f->no_keys, "names") : NULL;
  for (size_t k = 0; names && k < f->no_keys->n; k++) if (strcmp(names->v.s[k], arg) == 0) return mi_text(" %s", f->no_keys->v.s[k]);
  return "";
}
