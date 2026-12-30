// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// da_sensitivity() by name (plans/core_remaining.md): a test of features, by
// da_test(), run again with other settings, and what of its result stays. Ported
// from mieco's own R code (MIT, the owner's), R/da_sensitivity.r, whose functions
// are named here. DA_SETTINGS and DA_TESTS (R/da_test.r) are MI_DA_SETTINGS and
// MI_DA_EFFECTS (frame_tables.c).

#include "assoc.h"
#include "call.h"
#include "call_tables.h"

#include <stdlib.h>

#define MAX_SETS 8


//======================================================
// The arguments that go on to da_test().
//======================================================
typedef struct { int n; const char **name; const mi_node **value; } args_t;

static int find_arg (const args_t *a, const char *name) {
  for (int k = 0; k < a->n; k++) if (strcmp(a->name[k], name) == 0) return k;
  return -1;
}
static const mi_node *get_arg (const args_t *a, const char *name) { int k = find_arg(a, name); return k < 0 ? NULL : a->value[k]; }
static void drop_arg (args_t *a, const char *name) {
  int k = find_arg(a, name);
  for (; k >= 0 && k < a->n - 1; k++) { a->name[k] = a->name[k + 1]; a->value[k] = a->value[k + 1]; }
  if (k >= 0) a->n--;
}
static void set_arg (args_t *a, const char *name, const mi_node *value) {
  int k = find_arg(a, name);
  if (k < 0) a->name[k = a->n++] = name;
  a->value[k] = value;
}
static args_t copy_args (const args_t *a) {   // With room for the settings.
  args_t b = { a->n, (const char **) mi_alloc((size_t) a->n + MAX_SETS + 2, sizeof(char *)), (const mi_node **) mi_alloc((size_t) a->n + MAX_SETS + 2, sizeof(mi_node *)) };
  for (int k = 0; k < a->n; k++) { b.name[k] = a->name[k]; b.value[k] = a->value[k]; }
  return b;
}

static int takes (const char *id, const char *arg) {
  for (const mi_arg_t *t = mi_fn_args(id); t->name; t++) if (strcmp(t->name, arg) == 0) return 1;
  return 0;
}

// da_sens_args(): the start of an argument's name stands for it, as for da_test().
static args_t read_args (const mi_frame_t *f, const char *id) {
  static const char *const OWN[] = { "groups", "data", "given", "formula" };
  args_t none = { 0, NULL, NULL }, a = copy_args(&none);
  if (!f->dots) return a;
  const char *const *names = mi_node_attr(f->dots, "names")->v.s;
  a.n     = (int) f->dots->n;
  a.name  = (const char **) mi_alloc(f->dots->n + MAX_SETS + 2, sizeof(char *));
  a.value = (const mi_node **) mi_alloc(f->dots->n + MAX_SETS + 2, sizeof(mi_node *));
  for (int k = 0; k < a.n; k++) {
    const char *s = names[k] ? names[k] : "", *hit = NULL;
    int         hits = 0, whole = 0;
    size_t      len  = strlen(s);
    for (int j = 0; j < 4; j++) if (strncmp(OWN[j], s, len) == 0) { hits++; hit = OWN[j]; whole |= strlen(hit) == len; }
    for (const mi_arg_t *t = mi_fn_args(id); t->name; t++) {
      int own = strcmp(t->name, "...") == 0;
      for (int j = 0; j < 4; j++) own |= strcmp(OWN[j], t->name) == 0;
      if (!own && strncmp(t->name, s, len) == 0) { hits++; hit = t->name; whole |= strlen(hit) == len; }
    }
    a.name[k]  = len && !whole && hits == 1 ? hit : s;
    a.value[k] = f->dots->v.list[k];
  }
  return a;
}


//======================================================
// The grids (da_sens_plan()).
//======================================================
typedef struct {
  const char    *name;
  int            number, n;
  double        *num;       // Its values; the base run's own (once, at most) is NA, or
  const char   **text;      // NULL.
  const mi_node *base;      // The base run's value, or NULL: not known.
  int            chosen;    // The values are not the call's own.
} grid_t;
static int is_base (const grid_t *g, int k) { return g->number ? mi_isnan(g->num[k]) : !g->text[k]; }
static int all_base (const grid_t *g) {
  for (int k = 0; k < g->n; k++) if (!is_base(g, k)) return 0;
  return 1;
}

typedef struct { args_t args; int n; grid_t grid[MAX_SETS]; } plan_t;

static const mi_da_setting_t *setting_of (const char *id, const char *setting) {   // `id` NULL: of any method
  for (const mi_da_setting_t *s = MI_DA_SETTINGS; s->id; s++) if ((!id || strcmp(s->id, id) == 0) && strcmp(s->setting, setting) == 0) return s;
  return NULL;
}

// The settings of method `id` (or, `by_default`, those that it varies when none is given), "a, b".
static const char *settings_of (const char *id, int by_default) {
  const char *all = "";
  for (const mi_da_setting_t *s = MI_DA_SETTINGS; s->id; s++) if (strcmp(s->id, id) == 0 && (s->by_default || !by_default)) all = mi_text("%s%s%s", all, *all ? ", " : "", s->setting);
  return all;
}
// The methods that have `setting` (NULL: any).
static const char *methods_with (const char *setting) {
  const char *all = "", *last = "";
  for (const mi_da_setting_t *s = MI_DA_SETTINGS; s->id; s++) if ((!setting || strcmp(s->setting, setting) == 0) && strcmp(s->id, last) != 0) {
    all  = mi_text("%s%s%s", all, *all ? ", " : "", s->id);
    last = s->id;
  }
  return all;
}

static int is_text (const mi_node *x) { return x->type == MI_T_STRING && !mi_node_inherits(x, "factor"); }
static int is_true (const mi_node *x) { return x->type == MI_T_LOGICAL && x->n == 1 && x->v.i[0] == 1; }
static int all_missing (const mi_node *x) {
  for (size_t k = 0; k < x->n; k++) if (!mi_is_missing(x, k)) return 0;
  return 1;
}

// Whether a value that was given is a grid: TRUE, or two or more numbers (or
// names, of a setting that has these). (A numeric `norm`, size factors, is a value.)
static int is_grid (const mi_node *v, int number) {
  if (is_true(v)) return 1;
  if (!mi_is_atomic(v) || v->n < 2) return 0;
  return all_missing(v) || (number ? mi_is_numeric(v) : is_text(v));
}

// da_sens_base(): the value that the base run has of a setting, or NULL.
static const mi_node *base_of (const char *id, const args_t *a, const char *nm) {
  const mi_node *v = get_arg(a, nm);
  if (find_arg(a, nm) < 0) for (const mi_arg_t *t = mi_fn_args(id); t->name; t++) if (strcmp(t->name, nm) == 0) v = mi_arg_default(t);
  if (!v || !mi_is_atomic(v) || (v->type == MI_T_STRING && !v->n_attr && v->n == 1 && v->v.s[0] && strcmp(v->v.s[0], "auto") == 0)) return NULL;
  if (is_text(v) && v->n > 1) v = v->v.s[0] ? mi_string(v->v.s[0]) : NULL;
  if (!v || v->n != 1 || mi_is_missing(v, 0)) return NULL;
  if (strcmp(nm, "zeros") == 0 && is_text(v) && mi_zero_method(v->v.s[0], 0)) v = mi_string(mi_zero_method(v->v.s[0], 0));
  return v;
}

// tolower(a) == tolower(b)
static int same_word (const char *a, const char *b) {
#define LOWER(c) ((c) >= 'A' && (c) <= 'Z' ? (c) - 'A' + 'a' : (c))
  while (*a && LOWER(*a) == LOWER(*b)) { a++; b++; }
  return LOWER(*a) == LOWER(*b);
#undef LOWER
}

// da_sens_grid(): the values to try, `v` (NULL: the setting's own), of which that
// of the base run is NA, once.
static void read_grid (grid_t *g, const mi_node *v, const char *own) {
  const char *nm = g->name;
  int         pc = strcmp(nm, "pseudocount") == 0, n = 0, k = 0;
  while (mi_word(own, n)) n++;
  if (v) n = (int) v->n;
  g->num  = dt_doubles((size_t) n);
  g->text = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
  if (g->number) {
    const double *x  = v && mi_is_numeric(v) ? mi_doubles(v) : NULL;   // (Else all are missing.)
    double        base = 0;
    int           has  = mi_is_numeric(g->base), ok = 1;
    if (has) base = mi_doubles(g->base)[0];
    for (int i = 0; i < n; i++) {
      g->num[i] = v ? (x ? x[i] : MI_NA_REAL) : strtod(mi_word(own, i), NULL);
      ok &= mi_isnan(g->num[i]) || (mi_isfinite(g->num[i]) && g->num[i] >= 0);
    }
    if (!ok) mi_input_error(nm, NULL, "`%s` must be TRUE or a vector of %s numbers.", nm, pc ? "positive" : "non-negative");
    for (int i = 0; i < n; i++) if (mi_isnan(g->num[i]) || (has && g->num[i] == base)) g->num[i] = MI_NA_REAL;
    for (int i = 0; i < n && pc; i++) if (g->num[i] == 0) mi_input_error(nm, NULL, "`pseudocount` must be TRUE or a vector of positive numbers.");
  }
  else {
    const char *base = g->base && is_text(g->base) ? g->base->v.s[0] : NULL;
    for (int i = 0; i < n; i++) g->text[i] = !v ? mi_word(own, i) : is_text(v) ? v->v.s[i] : NULL;
    if (strcmp(nm, "zeros") == 0) for (int i = 0; i < n; i++) if (g->text[i]) g->text[i] = mi_zero_method(g->text[i], 1);
    for (int i = 0; i < n && base; i++) if (g->text[i] && same_word(g->text[i], base)) g->text[i] = NULL;
  }
  g->n = n;
  for (int i = 0; i < n; i++) for (int j = 0; j < i; j++) if (!is_base(g, i) && !is_base(g, j) && (g->number ? g->num[i] == g->num[j] : strcmp(g->text[i], g->text[j]) == 0))
    mi_input_error(nm, NULL, "`%s` must not repeat a value.", nm);
  for (int i = 0, seen = 0; i < n; i++) {
    if (is_base(g, i) && seen++) continue;
    g->num[k]    = g->num[i];
    g->text[k++] = g->text[i];
  }
  g->n = k;
}

// da_sens_pc_noop(): why a pseudocount would change nothing, or NULL.
static const char *no_pseudocount (const char *id, const plan_t *p, int crossed) {
  mi_names_t     norms = { NULL, 0, 0 };
  const mi_node *v     = get_arg(&p->args, "norm"), *zh = get_arg(&p->args, "zero_handling");
  if (takes(id, "norm")) {
    if (find_arg(&p->args, "norm") < 0) for (const mi_arg_t *t = mi_fn_args(id); t->name; t++) if (strcmp(t->name, "norm") == 0) v = mi_arg_default(t);
    for (size_t k = 0; v && is_text(v) && k < v->n; k++) if (v->v.s[k]) mi_names_add(&norms, v->v.s[k]);
    for (int g = 0; g < p->n && crossed; g++) if (strcmp(p->grid[g].name, "norm") == 0)
      for (int k = 0; k < p->grid[g].n; k++) if (!is_base(&p->grid[g], k)) mi_names_add(&norms, p->grid[g].text[k]);
    for (int k = 0; k < norms.n; k++) {
      int norm = mi_norm_starting(mi_string(norms.s[k]));
      if (norm >= 0 && norm != NORM_CLR && norm != NORM_LOG)
        return mi_text("with `norm = \"%s\"`, `%s` adds no pseudocount, so every run would be the same. Use `norm = \"clr\"` or `\"log\"`.", mi_norm_id(norm), id);
    }
  }
  // (linda() with imputed zeros adds none either.)
  if (takes(id, "zero_handling") && zh && is_text(zh) && zh->n == 1 && zh->v.s[0] && *zh->v.s[0] && mi_starts(zh->v.s[0], "imputation"))
    return mi_text("with `zero_handling = \"imputation\"`, `%s` adds no pseudocount, so every run would be the same. Use `zero_handling = \"pseudocount\"`.", id);
  return NULL;
}

static void drop_grid (plan_t *p, int g) {
  for (; g < p->n - 1; g++) p->grid[g] = p->grid[g + 1];
  p->n--;
}

static void read_plan (const char *id, int crossed, plan_t *p) {

  if (!setting_of(id, "pseudocount") && !*settings_of(id, 0))
    mi_input_error("test", NULL, "`%s` has no settings that da_sensitivity() can vary. Methods that have: %s.", id, methods_with(NULL));

  // Those that were given as grids.
  args_t         given = copy_args(&p->args);
  const mi_node *value[MAX_SETS];
  p->n = 0;
  for (int k = 0; k < given.n; k++) {
    const char            *nm  = given.name[k];
    const mi_da_setting_t *any = setting_of(NULL, nm), *own = setting_of(id, nm);
    if (!any || find_arg(&p->args, nm) < 0 || !is_grid(given.value[k], any->number)) continue;
    if (!own)
      mi_input_error(nm, NULL, "`%s`: `%s` can't vary it%s. Its settings: %s. Methods that can vary `%s`: %s.", nm, id,
                     strcmp(nm, "zeros") == 0 ? " (it models counts, or presence, so it needs the table's zeros)" : "", settings_of(id, 0), nm, methods_with(nm));
    grid_t g = { own->setting, own->number, 0, NULL, NULL, NULL, is_true(given.value[k]) };
    value[p->n]     = g.chosen ? NULL : given.value[k];
    p->grid[p->n++] = g;
    drop_arg(&p->args, nm);
  }
  int all_own = !p->n;
  for (const mi_da_setting_t *s = MI_DA_SETTINGS; s->id && all_own; s++) if (strcmp(s->id, id) == 0 && s->by_default) {
    grid_t g = { s->setting, s->number, 0, NULL, NULL, NULL, 1 };
    value[p->n]     = NULL;
    p->grid[p->n++] = g;
  }
  for (int g = 0; g < p->n; g++) p->grid[g].base = base_of(id, &p->args, p->grid[g].name);
  for (int g = 0; g < p->n; g++) read_grid(&p->grid[g], value[g], setting_of(id, p->grid[g].name)->values);

  // A pseudocount that changes nothing, and a setting whose every value is the base run's.
  for (int g = 0; g < p->n; g++) if (strcmp(p->grid[g].name, "pseudocount") == 0) {
    const char *why = no_pseudocount(id, p, crossed);
    if (why && !all_own) mi_input_error("pseudocount", NULL, "`pseudocount`: %s", why);
    if (why) drop_grid(p, g);
    break;
  }
  for (int g = 0; g < p->n; g++) if (all_base(&p->grid[g])) {
    if (!all_own) mi_input_error(p->grid[g].name, NULL, "`%s`: every value is the base run's, so there is nothing to vary.", p->grid[g].name);
    drop_grid(p, g--); // # nocov: no method's default values are all its base run's
  }
  if (!p->n) // # nocov start: as above, and no default pseudocount grid is the only one dropped
    mi_input_error("test", NULL, "`%s`: none of its default settings (%s) would change the result. Give values to try for one of its settings: %s.", id, settings_of(id, 1), settings_of(id, 0));
  // # nocov end
}


//======================================================
// The runs (da_sens_runs()): of each, which value of
// each grid (-1: the base run's). The first is the base.
//======================================================
typedef struct { int n, *pick; const char **setting, **parameter, **why; } runs_t;   // pick: n x MAX_SETS by row
#define PICK(r, i, g) (r)->pick[(size_t) (i) * MAX_SETS + (size_t) (g)]

static void add_run (runs_t *r, const int *pick, int *room) {
  if (r->n == *room) {
    int *more = mi_int_alloc((size_t) (*room *= 2) * MAX_SETS);
    memcpy(more, r->pick, (size_t) r->n * MAX_SETS * sizeof(int));
    r->pick = more;
  }
  memcpy(&PICK(r, r->n, 0), pick, MAX_SETS * sizeof(int));
  r->n++;
}

static const char *value_text (const grid_t *g, int k) { return g->number ? mi_as_character(g->num[k]) : g->text[k]; }

static void make_runs (const plan_t *p, int crossed, runs_t *r) {

  int none[MAX_SETS], pc = -1, zeros = -1, room = 16;
  for (int g = 0; g < MAX_SETS; g++) none[g] = -1;
  for (int g = 0; g < p->n; g++) { if (strcmp(p->grid[g].name, "pseudocount") == 0) pc = g; if (strcmp(p->grid[g].name, "zeros") == 0) zeros = g; }
  r->n    = 0;
  r->pick = mi_int_alloc((size_t) room * MAX_SETS);
  add_run(r, none, &room);
  if (!crossed) {
    for (int g = 0; g < p->n; g++) for (int k = 0; k < p->grid[g].n; k++) if (!is_base(&p->grid[g], k)) {
      int one[MAX_SETS];
      memcpy(one, none, sizeof(one));
      one[g] = k;
      add_run(r, one, &room);
    }
  }
  else {
    // Every combination. A pseudocount and a replacement of the zeros exclude each
    // other: one factor.
    runs_t all = *r;
    int    r2  = room;
    all.pick = mi_int_alloc((size_t) room * MAX_SETS);
    memcpy(all.pick, r->pick, MAX_SETS * sizeof(int));
    for (int g = 0; g < p->n; g++) {
      if (g == zeros && pc >= 0) continue;
      runs_t next = { 0, NULL, NULL, NULL, NULL };
      int    r3   = 16;
      next.pick = mi_int_alloc((size_t) r3 * MAX_SETS);
      for (int c = 0; c < all.n; c++) for (int side = 0, seen = 0; side < (g == pc && zeros >= 0 ? 2 : 1); side++) {
        int h = side ? zeros : g;
        for (int k = 0; k < p->grid[h].n; k++) {
          int one[MAX_SETS], base = is_base(&p->grid[h], k);
          if (base && seen++) continue;
          memcpy(one, &PICK(&all, c, 0), sizeof(one));
          if (!base) one[h] = k;
          add_run(&next, one, &r3);
        }
      }
      all = next;
      r2  = r3;
    }
    (void) r2;
    for (int c = 0; c < all.n; c++) if (memcmp(&PICK(&all, c, 0), none, sizeof(none)) != 0) add_run(r, &PICK(&all, c, 0), &room);
  }

  r->setting   = (const char **) mi_alloc((size_t) r->n + 1, sizeof(char *));
  r->parameter = (const char **) mi_alloc((size_t) r->n + 1, sizeof(char *));
  r->why       = (const char **) mi_alloc((size_t) r->n + 1, sizeof(char *));
  for (int i = 0; i < r->n; i++) {
    const char *all = "", *what = "base";
    int         n   = 0;
    for (int g = 0; g < p->n; g++) if (PICK(r, i, g) >= 0) {
      all  = mi_text("%s%s%s = %s", all, n ? ", " : "", p->grid[g].name, value_text(&p->grid[g], PICK(r, i, g)));
      what = n++ ? "crossed" : p->grid[g].name;
    }
    r->setting[i]   = n ? all : "base";
    r->parameter[i] = what;
    r->why[i]       = NULL;
  }
}


//======================================================
// A run of da_test(), and what the runs say.
//======================================================
typedef struct { mi_node *args, *result; } test_t;
static void run_test (void *arg) {
  test_t *t = (test_t *) arg;
  t->result = mi_call("da_test", t->args, mi_result_pool());
}

static int try_test (const mi_frame_t *f, const char *id, const args_t *a, mi_node **fit, mi_outcome_t *o) {
  test_t t = { mi_node_new(NULL, MI_T_LIST, (size_t) a->n + 2), NULL };
  mi_node_set(NULL, t.args, 0, "counts", (mi_node *) mi_frame_value(f, "counts"));
  mi_node_set(NULL, t.args, 1, "test",   mi_node_string(NULL, id));
  for (int k = 0; k < a->n; k++) mi_node_set(NULL, t.args, (size_t) k + 2, a->name[k], (mi_node *) a->value[k]);
  mi_try(run_test, &t, o);
  *fit = t.result;
  return o->status;
}

// What "auto" chose is said once, of each method and argument.
static void pass_message (const mi_message_t *m, mi_names_t *told) {
  if (m->cls && strcmp(m->cls, "mieco_auto") == 0) {
    const char *key = mi_text("%s %s", m->fn ? m->fn : "", m->arg ? m->arg : "");
    if (mi_names_find(told, key) >= 0) return;
    mi_names_add(told, key);
  }
  mi_message(m);
}

// restate_error(): the error of the run `setting`.
MI_NORET static void raise_run (const mi_outcome_t *o, const char *setting) {
  mi_outcome_t own = *o;
  own.error.text = mi_text("The run with %s failed: %s", setting, o->error.text);
  if (!own.error.cls && own.status != MI_INPUT_ERROR) mi_input_error(NULL, NULL, "%s", own.error.text);
  mi_outcome_raise(&own);
}

// The default pseudocounts are on the scale of counts (da_sens_input()).
static void check_scale (const mi_frame_t *f, const args_t *a) {
  static const mi_arg_t ARGS[] = { MI_ARG("counts"), MI_ARG("margin"), MI_ARGS_END };
  mi_frame_t g = *f;
  size_t     n;
  int        parts = 0;
  g.table = ARGS; g.n_args = 2;
  g.value[0] = mi_frame_value(f, "counts"); g.given[0] = 1;
  g.value[1] = find_arg(a, "margin") >= 0 ? get_arg(a, "margin") : mi_int(1); g.given[1] = 1;
  if (g.value[1]->type == MI_T_NULL) g.value[1] = mi_int(1);
  mi_check_arg(&g, "counts");
  mi_check_arg(&g, "margin");
  const double *v = mi_table_values(&g.counts, &n);
  for (size_t k = 0; v && k < n; k++) parts |= mi_isfinite(v[k]) && nearbyint(v[k]) != v[k];
  if (parts) mi_warning("`counts` are not whole numbers, but the default pseudocounts (0.1, 0.5, 1) are on the scale of counts: give `pseudocount` values on the scale of your data.");
}


//======================================================
// The tables.
//======================================================
static mi_node *column (int type, int n) { return mi_node_new(mi_result_pool(), type, (size_t) n); }
static const char *kept_text (const char *s) { return mi_pool_string(mi_result_pool(), s); }

// The settings' columns of the runs `at` (m of them), between `parameter` and `setting`.
static void add_settings (mi_node *df, const plan_t *p, const runs_t *r, const int *at, int m, const char *use) {
  mi_node *parameter = column(MI_T_STRING, m), *setting = column(MI_T_STRING, m);
  for (int i = 0; i < m; i++) { parameter->v.s[i] = kept_text(r->parameter[at[i]]); setting->v.s[i] = kept_text(r->setting[at[i]]); }
  mi_df_add(df, "parameter", parameter);
  for (int g = 0; g < p->n; g++) if (!use || use[g]) {
    const grid_t *s = &p->grid[g];
    mi_node      *v = column(s->number ? MI_T_DOUBLE : MI_T_STRING, m);
    for (int i = 0; i < m; i++) {
      int k = PICK(r, at[i], g);
      if (s->number) v->v.d[i] = k < 0 ? MI_NA_REAL : s->num[k]; else v->v.s[i] = k < 0 ? NULL : kept_text(s->text[k]);
    }
    mi_df_add(df, s->name, v);
  }
  mi_df_add(df, "setting", setting);
}

// rademu_was_tested(): of the rows of a result (NULL: all were).
static int *tested_of (const mi_node *fit, const char *id) {
  if (strcmp(id, "rademu") != 0) return NULL;
  const mi_node *conv = mi_node_attr(fit, "converged"), *dim = mi_node_attr(conv, "dim"), *dn = mi_node_attr(conv, "dimnames"), *stat = mi_node_get(fit, "statistic");
  int            n = mi_df_rows(fit), nr = mi_int_of(dim, 0), *out = mi_int_alloc((size_t) n), *row, *col;
  mi_match_names(mi_labels(mi_node_get(fit, "feature")),   n, mi_labels(dn->v.list[0]), nr, &row);
  mi_match_names(mi_labels(mi_node_get(fit, "covariate")), n, mi_labels(dn->v.list[1]), mi_int_of(dim, 1), &col);
  for (int i = 0; i < n; i++) out[i] = !mi_is_missing(stat, (size_t) i) || (row[i] >= 0 && col[i] >= 0 && !mi_is_missing(conv, (size_t) row[i] + (size_t) col[i] * (size_t) nr));
  return out;
}

// The rows of all runs: one per feature (and covariate) of each.
typedef struct { int n, *run, *reject, *tested; const char **feature, **covariate; double *effect, *p; } rows_t;

static void read_rows (mi_node *const *fits, int m, const char *id, const char *effect, rows_t *t) {
  size_t N = 0;
  memset(t, 0, sizeof(*t));
  for (int i = 0; i < m; i++) N += (size_t) mi_df_rows(fits[i]);
  t->run       = mi_int_alloc(N); t->reject = mi_int_alloc(N); t->tested = mi_int_alloc(N);
  t->feature   = (const char **) mi_alloc(N + 1, sizeof(char *));
  t->covariate = (const char **) mi_alloc(N + 1, sizeof(char *));
  t->effect    = dt_doubles(N);
  t->p         = dt_doubles(N);
  for (int i = 0; i < m; i++) {
    const mi_node *fit = fits[i], *cov = mi_node_get(fit, "covariate"), *eff = effect ? mi_node_get(fit, effect) : NULL, *p = mi_node_get(fit, "p_adjusted"), *rej = mi_node_get(fit, "reject");
    const char   **who = mi_labels(mi_node_get(fit, "feature")), **c = cov ? mi_labels(cov) : NULL;
    const double  *e = eff ? mi_doubles(eff) : NULL, *q = p ? mi_doubles(p) : NULL;
    const int     *own = tested_of(fit, id);
    for (int j = 0; j < mi_df_rows(fit); j++) {
      if (c && c[j] && strcmp(c[j], "(Intercept)") == 0) continue;
      int k = t->n++;
      t->run[k]       = i;
      t->feature[k]   = who[j];
      t->covariate[k] = c ? c[j] : NULL;
      t->effect[k]    = e ? e[j] : MI_NA_REAL;
      t->p[k]         = q ? q[j] : MI_NA_REAL;
      t->reject[k]    = rej && rej->type == MI_T_LOGICAL ? rej->v.i[j] : MI_NA_INT;
      t->tested[k]    = own ? own[j] : 1;
    }
  }
}

static mi_node *flags (const int *v, int n) {
  mi_node *x = column(MI_T_LOGICAL, n);
  if (n) memcpy(x->v.i, v, (size_t) n * sizeof(int));
  return x;
}

// da_sens_summary(): of each feature (and covariate), in how many runs it was
// rejected, and whether that and the effect's sign stay.
static mi_node *summary_of (const rows_t *t) {
  int          n = t->n, L = 0, *key, *of = mi_int_alloc((size_t) n), *first = mi_int_alloc((size_t) n), *runs = mi_int_alloc((size_t) n), *rej = mi_int_alloc((size_t) n),
              *any = mi_int_alloc((size_t) n), *base = mi_int_alloc((size_t) n), *sign = mi_int_alloc((size_t) n), *passed = mi_int_alloc((size_t) n), *robust = mi_int_alloc((size_t) n);
  const char **text = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
  for (int i = 0; i < n; i++) text[i] = mi_text("%s\r%s", t->feature[i] ? t->feature[i] : "NA", t->covariate[i] ? t->covariate[i] : "NA");
  mi_match_names(text, n, text, n, &key);
  enum { NONE = -2, MIXED = 2 };
  for (int i = 0; i < n; i++) {
    if (key[i] == i) { first[L] = i; runs[L] = rej[L] = any[L] = base[L] = 0; sign[L] = NONE; of[i] = L++; }
    int    k = of[key[i]], r = t->reject[i] == 1;
    double e = t->effect[i];
    of[i] = k;
    runs[k]++;
    rej[k] += r;
    any[k] |= t->tested[i];
    if (!t->run[i]) base[k] = r;
    if (mi_isfinite(e)) { int s = (e > 0) - (e < 0); sign[k] = sign[k] == NONE || sign[k] == s ? s : MIXED; }
  }
  mi_node *df = mi_df_new(L), *who = column(MI_T_STRING, L), *cov = column(MI_T_STRING, L), *share = column(MI_T_DOUBLE, L);
  for (int k = 0; k < L; k++) {
    who->v.s[k]   = kept_text(t->feature[first[k]]);
    cov->v.s[k]   = kept_text(t->covariate[first[k]]);
    share->v.d[k] = (double) rej[k] / runs[k];
    passed[k]     = !any[k] ? MI_NA_INT : rej[k] == 0 || rej[k] == runs[k];
    robust[k]     = !base[k] ? 0 : passed[k];
    sign[k]       = sign[k] == NONE ? MI_NA_INT : sign[k] != MIXED;
  }
  mi_df_add(df, "feature",     who);
  mi_df_add(df, "covariate",   cov);
  mi_df_add(df, "n_runs",      mi_ints(runs, L));
  mi_df_add(df, "n_reject",    mi_ints(rej, L));
  mi_df_add(df, "prop_reject", share);
  mi_df_add(df, "passed",      flags(passed, L));
  mi_df_add(df, "robust",      flags(robust, L));
  mi_df_add(df, "sign_stable", flags(sign, L));
  mi_df_built(df);
  return df;
}


//======================================================
// da_sensitivity()
//======================================================
static mi_node *run_da_sensitivity (const mi_node *args) {

  static const char *const KIND[] = { "da_sensitivity", NULL }, *const BASE[] = { "data.frame", NULL }, *const PLOTS[] = { "heatmap", "curve", NULL }, *const ONE_PLOT[] = { "heatmap", NULL };
  mi_frame_t f;
  plan_t     p;
  runs_t     r;
  mi_frame_begin(&f, "da_sensitivity", args);
  const mi_node *test = mi_frame_value(&f, "test"), *flag = mi_frame_value(&f, "crossed"), *v;
  if (!test) mi_error("argument \"test\" is missing, with no default");   // (R's own words.)
  const char *id = mi_match_da_test(test), *effect = mi_words_of(MI_DA_EFFECTS, id);
  p.args = read_args(&f, id);
  if (!IS_NULL(get_arg(&p.args, "split")) || !IS_NULL(get_arg(&p.args, "split_adjust")))
    mi_input_error("split", NULL, "da_sensitivity() takes no `split`: to see how sensitive one level's results are, give it that level's samples alone.");
  if (flag->type != MI_T_LOGICAL || flag->n != 1 || flag->v.i[0] == MI_NA_INT) mi_input_error("crossed", NULL, "`crossed` must be TRUE or FALSE.");
  int crossed = flag->v.i[0], v2 = strncmp(id, "ancombc", 7) == 0;
  read_plan(id, crossed, &p);
  make_runs(&p, crossed, &r);
  if (!mi_frame_value(&f, "counts")) mi_input_error("counts", NULL, "`counts` must be a valid numeric matrix, with at least one sample and one feature.");
  for (int g = 0; g < p.n; g++) if (p.grid[g].chosen && strcmp(p.grid[g].name, "pseudocount") == 0) check_scale(&f, &p.args);

  // The base run, whose warnings are given as usual.
  mi_node    **fits = (mi_node **) mi_alloc((size_t) r.n + 1, sizeof(mi_node *));
  mi_outcome_t o;
  memset(fits, 0, ((size_t) r.n + 1) * sizeof(mi_node *));
  mi_names_t   seen = { NULL, 0, 0 }, told = seen, said = seen, whys = seen;
  try_test(&f, id, &p.args, &fits[0], &o);
  for (mi_said_t *w = o.said; w; w = w->next) if (w->is_message) pass_message(&w->message, &told); else { mi_names_add(&seen, w->warning.text); mi_warn(&w->warning); }
  if (o.status != MI_OK) mi_outcome_raise(&o);
  const mi_node *base = fits[0], *by = mi_node_attr(base, "by");
  if (strcmp(id, "da_lm") == 0 && by && by->type == MI_T_STRING && !(by->n == 1 && by->v.s[0] && strcmp(by->v.s[0], "onedf") == 0))
    mi_input_error(NULL, NULL, "da_sensitivity() needs coefficients, with a direction: this da_lm() result has %s (`by = '%s'`). Fit it again with `by = 'onedf'`.",
                   mi_node_get(base, "f") ? "F-tests" : "tests of whole terms", by->n && by->v.s[0] ? by->v.s[0] : "NA");

  // (ANCOM-BC's own sensitivity analysis: fits that the base run has made.)
  const mi_node *own = v2 ? mi_node_attr(base, "sensitivity") : NULL, *pcs = own ? mi_node_get(own, "pseudocounts") : NULL, *made = own ? mi_node_get(own, "fits") : NULL;

  // The others, whose warnings are given once. One that fails with a value that
  // wasn't the call's own is left out; else its error is the call's.
  int n_bad = 0;
  for (int i = 1; i < r.n; i++) {
    args_t a   = copy_args(&p.args);
    int    set = 0, last = 0, chosen = 0, has_pc = 0, has_zeros = 0;
    for (int g = 0; g < p.n; g++) if (PICK(&r, i, g) >= 0) { set++; last = g; chosen |= p.grid[g].chosen; }
    if (set == 1 && pcs && made && strcmp(p.grid[last].name, "pseudocount") == 0) {
      const double *x = mi_doubles(pcs);
      for (size_t k = 0; x && k < pcs->n && !fits[i]; k++) if (x[k] == p.grid[last].num[PICK(&r, i, last)]) fits[i] = made->v.list[k];
      if (fits[i]) continue;
    }
    if (v2) set_arg(&a, "sensitivity", mi_flag(0));
    for (int g = 0; g < p.n; g++) if (PICK(&r, i, g) >= 0) {
      const grid_t *s = &p.grid[g];
      int           k = PICK(&r, i, g);
      set_arg(&a, s->name, s->number ? mi_dbl(s->num[k]) : mi_string(s->text[k]));
      has_pc    |= strcmp(s->name, "pseudocount") == 0;
      has_zeros |= strcmp(s->name, "zeros") == 0;
    }
    // (Two treatments of the zeros: one replaces the other.)
    if (has_pc)    drop_arg(&a, "zeros");
    if (has_zeros) drop_arg(&a, "pseudocount");
    try_test(&f, id, &a, &fits[i], &o);
    for (mi_said_t *w = o.said; w; w = w->next) if (w->is_message) pass_message(&w->message, &told);
    if (o.status != MI_OK) {
      if (!chosen) raise_run(&o, r.setting[i]);
      r.why[i] = o.error.text;
      fits[i]  = NULL;
      n_bad++;
      continue;
    }
    for (mi_said_t *w = o.said; w; w = w->next) if (!w->is_message) mi_names_add(&said, w->warning.text);
  }
  for (int k = 0; k < said.n; k++) if (mi_names_find(&seen, said.s[k]) < 0) dt_warning(said.s[k]);

  // The runs that failed (da_sens_skip()).
  if (n_bad && n_bad == r.n - 1) {
    const char *all = "";
    for (int i = 1; i < r.n; i++) all = mi_text("%s%sThe run with %s failed: %s", all, i > 1 ? " " : "", r.setting[i], r.why[i]);
    mi_input_error("test", NULL, "Only the base run of `%s` could be made, so there is nothing to compare it with. %s", id, all);
  }
  for (int i = 1; i < r.n; i++) if (r.why[i]) mi_names_add(&whys, r.why[i]);
  for (int k = 0; k < whys.n; k++) {
    const char *all = "";
    int         m   = 0;
    for (int i = 1; i < r.n; i++) if (r.why[i] && strcmp(r.why[i], whys.s[k]) == 0) all = mi_text("%s%s%s", all, m++ ? "; " : "", r.setting[i]);
    dt_warning(mi_text("da_sensitivity() skipped the run%s with %s, which failed on these data: %s", m > 1 ? "s" : "", all, whys.s[k]));
  }
  int  *good = mi_int_alloc((size_t) r.n), *bad = mi_int_alloc((size_t) r.n), m = 0, b = 0;
  char *use  = (char *) mi_alloc(MAX_SETS, 1);
  memset(use, 0, MAX_SETS);
  for (int i = 0; i < r.n; i++) if (r.why[i]) bad[b++] = i; else { fits[m] = fits[i]; good[m++] = i; for (int g = 0; g < p.n; g++) use[g] |= PICK(&r, i, g) >= 0; }

  mi_node *skipped = mi_df_new(b), *runs = mi_df_new(m), *reason = column(MI_T_STRING, b), *number = column(MI_T_INTEGER, m), *settings = NULL, *all = column(MI_T_LIST, m);
  add_settings(skipped, &p, &r, bad, b, NULL);
  for (int i = 0; i < b; i++) reason->v.s[i] = kept_text(r.why[bad[i]]);
  mi_df_add(skipped, "reason", reason);
  for (int i = 0; i < m; i++) { number->v.i[i] = i; all->v.list[i] = fits[i]; }
  mi_df_add(runs, "run", number);
  add_settings(runs, &p, &r, good, m, use);
  mi_df_built(runs);
  int n_sets = 0;
  for (int g = 0; g < p.n; g++) n_sets += use[g];
  settings = column(MI_T_LIST, n_sets);
  n_sets   = 0;
  for (int g = 0; g < p.n; g++) if (use[g]) {
    const grid_t *s = &p.grid[g];
    mi_node      *x = column(s->number ? MI_T_DOUBLE : MI_T_STRING, s->n);
    x->n = 0;
    for (int k = 0; k < s->n; k++) {
      int in = is_base(s, k);
      for (int i = 0; i < m; i++) in |= PICK(&r, good[i], g) == k;
      if (!in) continue;
      if (s->number) x->v.d[x->n++] = s->num[k]; else x->v.s[x->n++] = s->text[k] ? kept_text(s->text[k]) : NULL;
    }
    mi_node_set(mi_result_pool(), settings, (size_t) n_sets++, s->name, mi_list(2, "values", x, "base", s->base ? mi_result_node(s->base) : NULL));
  }

  // The table: a row per feature (and covariate) of each run.
  rows_t t;
  read_rows(fits, m, id, effect, &t);
  mi_node *out = mi_df_new(t.n), *what = column(MI_T_STRING, t.n), *how = column(MI_T_STRING, t.n);
  for (int i = 0; i < t.n; i++) { what->v.s[i] = kept_text(r.parameter[good[t.run[i]]]); how->v.s[i] = kept_text(r.setting[good[t.run[i]]]); }
  mi_df_add(out, "feature",    mi_strings(t.feature, t.n));
  mi_df_add(out, "covariate",  mi_strings(t.covariate, t.n));
  mi_df_add(out, "run",        mi_ints(t.run, t.n));
  mi_df_add(out, "parameter",  what);
  mi_df_add(out, "setting",    how);
  mi_df_add(out, "effect",     dt_nums(t.effect, (size_t) t.n));
  mi_df_add(out, "p_adjusted", dt_nums(t.p, (size_t) t.n));
  mi_df_add(out, "reject",     flags(t.reject, t.n));

  const char *covariate = NULL;
  if (mi_da_has_model(id)) {
    const mi_node *cov = mi_node_get(base, "covariate");
    const char   **c   = cov ? mi_labels(cov) : NULL;
    mi_names_t     covs = { NULL, 0, 0 };
    for (size_t k = 0; cov && k < cov->n; k++) mi_names_add(&covs, c[k] ? c[k] : "NA");
    covariate = mi_term_covariate(base, &covs);
  }
  v = mi_node_attr(base, "log_base");
  mi_set(out, "method",      mi_string(id));
  mi_set(out, "effect_name", mi_string(effect));
  mi_set(out, "alpha",       mi_node_attr(base, "alpha"));
  mi_set(out, "log_base",    v ? (mi_node *) v : mi_dbl(MI_NA_REAL));   // (Those of ancom() and lefse() have none.)
  mi_set(out, "covariate",   covariate ? mi_string(covariate) : NULL);
  mi_set(out, "runs",        runs);
  mi_set(out, "settings",    settings);
  mi_set(out, "skipped",     skipped);
  mi_set(out, "fits",        all);
  mi_set(out, "summary",     summary_of(&t));
  mi_stamp_t stamp = { KIND, BASE, NULL, NULL, effect ? PLOTS : ONE_PLOT, NULL };
  mi_stamp(&f, out, &stamp);
  return out;
}

static const mi_arg_t ARGS_DA_SENSITIVITY[] = { MI_ARG("counts"), MI_ARG("test"), MI_ARG("..."), MI_ARG_LGL("crossed", 0), MI_ARGS_END };

const mi_fn_t FNS_SENSITIVITY[] = {
  { "da_sensitivity", run_da_sensitivity, ARGS_DA_SENSITIVITY },
  { NULL, NULL, NULL }
};
