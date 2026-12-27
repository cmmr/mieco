// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What a `split` can't be, and what it will give, as far as the data say before
// the run. Ported from mieco's own R code (R/mieco_resolve.r): split_problems(),
// split_outlook(); and few_per_level(), formula_columns() (R/design.r).

#include "schema_ask.h"

// The arguments that name variables of the call: SPLIT_OTHER_ARGS.
static const char *const OTHERS[] = {
  "groups", "given", "term", "strata", "subjects", "states", "formula", "y", "space", "sources", "folds", "plots", "subgroups", "phi_formula", NULL };

#define ARG(name) ask_arg(&s->a->words, name)

int few_per_level (double levels, double n) { return levels > n / 2; }

static int ends_with (const char *s, const char *end) {
  size_t n = strlen(s), m = strlen(end);
  return n >= m && strcmp(s + n - m, end) == 0;
}

// The columns that an argument names, those of a formula with what a `.` stands for;
// `known`: only those that the metadata has.
static mi_names_t columns_of (const state_t *s, const char *arg, int known) {
  const info_t  *info = &s->a->info;
  const mi_node *v    = state_value(s, arg);
  mi_names_t     none = { NULL, 0, 0 }, out = none, all = none;
  if (!v || IS_SUPPLIED(v)) return none;
  if (ends_with(arg, "formula")) {
    mi_formula_t     f;
    mi_formula_err_t err;
    if (!ask_one(v) || mi_formula_parse(ask_one(v), &f, &err)) return none;
    if (f.lhs) mi_expr_names(f.lhs, &all);
    mi_expr_names(f.rhs, &all);
    if (known && mi_names_find(&all, ".") >= 0) for (int k = 0; k < info->n_columns; k++) mi_names_add(&all, info->names[k]);
  }
  else if (v->type == MI_T_STRING) for (size_t k = 0; k < v->n; k++) if (v->v.s[k]) mi_names_add(&all, v->v.s[k]);
  for (int k = 0; k < all.n; k++) if (!known || ask_column_at(info, all.s[k]) >= 0) mi_names_add(&out, all.s[k]);
  return out;
}

// A `split` by a column that the call uses otherwise, as split_check() refuses it.
void split_problems (const state_t *s, mi_findings_t *out) {
  const mi_node *v    = state_value(s, "split");
  const char    *name = v && !IS_SUPPLIED(v) ? ask_one(v) : NULL;
  for (int k = 0; name && OTHERS[k]; k++) {
    if (!ask_spec(s->specs, OTHERS[k])) continue;
    mi_names_t used = columns_of(s, OTHERS[k], 0);
    if (mi_names_find(&used, name) < 0) continue;
    mi_finding_t f = { "split", mi_text("%s and %s both use \"%s\", which has one value in each level of the split.", ARG("split"), ARG(OTHERS[k]), name),
                       "invalid", "split_column", NULL, ask_word(name), NULL, NULL };
    mi_finding_add(out, &f);
    return;
  }
}

static void no_split (mi_findings_t *out, const char *code, const char *column, const char *message) {
  mi_finding_t f = { "split", message, "data", code, NULL, column ? ask_word(column) : NULL, NULL, NULL };
  mi_finding_add(out, &f);
}

// What a `split` will give for the function `fn` (a wrapper's method). A problem, when no level
// can have a result: too many levels for the samples, too few samples in each, or one group in
// each. A note, when some can't: the levels, each with its reason, in split_why()'s words.
// Samples without a value of another variable of the call count as left out where the data
// frame itself is given.
mi_node *split_outlook (const state_t *s, const char *fn, mi_findings_t *out) {

  const info_t         *info = &s->a->info;
  const mi_schema_fn_t *own  = mi_schema_fn(fn);
  const mi_node        *v    = state_value(s, "split"), *x = NULL;
  const char           *name = v && !IS_SUPPLIED(v) ? ask_one(v) : NULL;
  int                   least = own ? own->split_least : 2, at = ask_column_at(info, name);
  facts_t               k = { NULL, OF_UNKNOWN, NULL, NONE, NULL, NONE, NONE, NONE, NULL, NONE, NONE, NULL };
  if (name) { if (at < 0) return NULL; if (info->frame) x = info->column[at].x; }
  else if (v && mi_is_atomic(v) && v->n > 1) x = v;
  else return NULL;
  if (x && !mi_is_atomic(x)) return NULL;
  const char *what = name ? mi_text("\"%s\"", name) : ARG("split");

  // Each sample's level, where the values are known, and else the levels' numbers of
  // samples.
  mi_factor_t        g;
  const char *const *lev;
  int                L = 0;
  double             n = NONE, many, *size;
  if (x) {
    mi_factor_read(x, "split", &g);
    lev  = g.levels;
    L    = g.n_levels;
    n    = g.n;
    many = L;
    size = (double *) mi_alloc((size_t) L + 1, sizeof(double));
  }
  else {
    k = *ask_column(info, name);
    const char **some = (const char **) mi_alloc((size_t) (k.n_levels > 0 ? k.n_levels : 0) + 1, sizeof(char *));
    size = (double *) mi_alloc((size_t) (k.n_levels > 0 ? k.n_levels : 0) + 1, sizeof(double));
    double all = k.n_missing > 0 ? k.n_missing : 0;
    for (int l = 0; k.size && l < k.n_levels; l++) if (k.size[l] > 0) { some[L] = k.levels[l]; size[L++] = k.size[l]; all += k.size[l]; }
    lev  = some;
    n    = info->n_samples >= 0 ? info->n_samples : all;
    many = k.cls == OF_NUMBERS ? k.n_distinct : L;
  }
  if (!same(fn, "plot_abundance") && many > 1 && few_per_level(many, n)) {
    no_split(out, "split_levels", name, mi_text("%s must have at least two samples in each level, on average: %s has %s different values among %s samples.",
                                                ARG("split"), what, ask_num(many), ask_num(n)));
    return NULL;
  }
  if (!L) return NULL;

  // Without the samples that have no value in another variable of the call.
  int *code = NULL;
  if (x) {
    code = (int *) mi_alloc((size_t) g.n + 1, sizeof(int));
    memcpy(code, g.code, (size_t) g.n * sizeof(int));
    for (int j = 0; name && info->frame && OTHERS[j]; j++) {
      if (!ask_spec(s->specs, OTHERS[j]) || (own && own->split_na_ok && ask_among(OTHERS[j], own->split_na_ok))) continue;
      mi_names_t used = columns_of(s, OTHERS[j], 1);
      for (int u = 0; u < used.n; u++) {
        const mi_node *c = info->column[ask_column_at(info, used.s[u])].x;
        for (int i = 0; i < g.n && (size_t) i < c->n; i++) if (mi_is_missing(c, (size_t) i)) code[i] = -1;
      }
    }
    memset(size, 0, (size_t) L * sizeof(double));
    for (int i = 0; i < g.n; i++) if (code[i] >= 0) size[code[i]]++;
  }
  const char **why = (const char **) mi_alloc((size_t) L, sizeof(char *));
  int          n_few = 0, top = 0, n_bad = 0;
  for (int l = 0; l < L; l++) {
    why[l] = NULL;
    if (size[l] > size[top]) top = l;
    if (!(size[l] < least)) continue;
    n_few++;
    why[l] = mi_text("It has %s, and at least %s are needed.", size[l] == 1 ? "one sample" : size[l] == 0 ? "no samples" : mi_text("%s samples", ask_num(size[l])),
                     least == 2 ? "two" : mi_text("%d", least));
  }

  // One group in the whole level, for what compares groups.
  static const char *const GROUPS[] = { "groups", "y" };
  mi_names_t one = { NULL, 0, 0 };
  for (int j = 0; j < 2 && !(own && own->split_one_group); j++) {
    if (!ask_spec(s->specs, GROUPS[j])) continue;
    mi_names_t used = columns_of(s, GROUPS[j], 1);
    if (used.n != 1 || same(used.s[0], name)) continue;
    mi_names_add(&one, used.s[0]);
  }
  for (int j = 0; j < one.n; j++) {
    const facts_t *f = ask_column(info, one.s[j]);
    if (!x) {
      int constant = 0;
      for (int c = 0; c < k.n_constant; c++) constant |= same(k.constant[c], one.s[j]);
      for (int l = 0; constant && l < L; l++) if (!(size[l] < least)) why[l] = mi_text("'%s' is the same in all of its samples, so there is nothing to compare.", one.s[j]);
      continue;
    }
    if (!f->x || !mi_is_atomic(f->x) || f->x->n != (size_t) g.n) continue;
    const char *const *text = mi_labels(f->x);
    int               *first = (int *) mi_alloc((size_t) L, sizeof(int));   // -1: none yet; -2: several
    for (int l = 0; l < L; l++) first[l] = -1;
    for (int i = 0; i < g.n; i++) {
      int l = code[i];
      if (l < 0 || first[l] == -2) continue;
      if (first[l] == -1) first[l] = i;
      else if (!same(text[first[l]], text[i]) && (text[first[l]] || text[i])) first[l] = -2;
    }
    for (int l = 0; l < L; l++) if (first[l] >= 0 && text[first[l]] && !(size[l] < least))
      why[l] = mi_text("'%s' is '%s' in all of its samples, so there is nothing to compare.", one.s[j], text[first[l]]);
  }
  for (int l = 0; l < L; l++) n_bad += why[l] != NULL;
  if (n_bad == L) {
    no_split(out, "split_empty", name,
      n_few == L ? mi_text("%s leaves too few samples in every level: at least %d are needed, and the largest level of %s, \"%s\", has %s.",
                           ARG("split"), least, what, lev[top], ask_num(size[top]))
      : !n_few   ? mi_text("%s leaves nothing to compare: \"%s\" has one value in each level of %s.", ARG("split"), one.s[0], what)
      :            mi_text("%s leaves no level of %s that can be analysed: %d of %d have fewer than %d samples, and \"%s\" has one value in each of the others.",
                           ARG("split"), what, n_few, L, least, one.s[0]));
    return NULL;
  }
  if (!n_bad) return NULL;
  mi_node    *reasons = mi_node_new(NULL, MI_T_LIST, (size_t) n_bad);
  const char *first   = "";
  int         m       = 0;
  for (int l = 0; l < L; l++) if (why[l]) {
    if (m < 5) first = mi_text("%s%s\"%s\"", first, m ? ", " : "", lev[l]);
    mi_node_set(NULL, reasons, (size_t) m++, lev[l], mi_node_string(NULL, why[l]));
  }
  return mi_list(3, "arg", ask_word("split"),
    "message", ask_word(mi_text("%d of the %d levels of %s will have no result: %s%s.", n_bad, L, what, first, n_bad > 5 ? mi_text(", and %d more", n_bad - 5) : "")),
    "levels", reasons);
}
