// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The functions that run a method by its name, with the arguments that every
// method has: dist_test(), alpha_test(), da_test(), count_ord() and dist_ord()
// (plans/core_call.md, "Family B10, as built"). Ported from mieco's own R code
// (MIT, the owner's): R/stat_tests.r, R/alpha_test.r, R/da_test.r, R/count_ord.r,
// R/dist_ord.r, and wrapper_design() of R/wrappers.r.

#include "dist_tests.h"
#include "call.h"
#include "da_model.h"

// What a method models (`design` of its registry), and the kinds of values that
// the tests of one variable are for (`groups` of theirs).
enum { NONE, GROUPS, MODEL };
enum { CATEGORIES = 1, NUMBERS = 2 };
typedef struct { const char *id; int design, takes; } method_t;

static const method_t DIST_TESTS[] = {
  { "anosim", GROUPS, CATEGORIES }, { "mantel", GROUPS, NUMBERS }, { "mantel_partial", MODEL, NUMBERS }, { "mirkat", MODEL, 3 }, { "mrpp", GROUPS, CATEGORIES },
  { "permanova", MODEL, 3 }, { "permdisp", GROUPS, CATEGORIES }, { NULL, 0, 0 } };
static const method_t ALPHA_TESTS[] = {
  { "alpha_wilcoxon", GROUPS, CATEGORIES }, { "alpha_kruskal", GROUPS, CATEGORIES }, { "alpha_ttest", GROUPS, CATEGORIES }, { "alpha_lm", MODEL, 3 },
  { "alpha_cor", GROUPS, NUMBERS }, { "alpha_gam", MODEL, 3 }, { "alpha_clme", MODEL, 3 }, { NULL, 0, 0 } };
// (Every other test of features has a model, and every other ordination none.)
static const method_t OTHERS[] = {
  { "ancom", GROUPS, 0 }, { "dirmult_ttest", GROUPS, 0 }, { "da_wilcoxon", GROUPS, 0 }, { "da_ttest", GROUPS, 0 }, { "edger_exact", GROUPS, 0 }, { "lefse", GROUPS, 0 },
  { "indicator_species", GROUPS, 0 }, { "metagenomeseq", GROUPS, 0 },
  { "cca", MODEL, 0 }, { "rda", MODEL, 0 }, { "lda", GROUPS, 0 }, { "plsda", GROUPS, 0 }, { "oplsda", GROUPS, 0 }, { "splsda", GROUPS, 0 },
  { "capda", GROUPS, 0 }, { "capscale", MODEL, 0 }, { "dbrda", MODEL, 0 }, { NULL, 0, 0 } };

static int design_of (const char *id, int other) {
  for (int k = 0; OTHERS[k].id; k++) if (strcmp(OTHERS[k].id, id) == 0) return OTHERS[k].design;
  return other;
}

int mi_da_has_model (const char *id) { return design_of(id, MODEL) == MODEL; }

static int given (const mi_node *x) { return x && x->type != MI_T_NULL; }

static const mi_node *method_arg (const mi_frame_t *f, const char *arg) {
  const mi_node *x = mi_frame_value(f, arg);
  if (!x) mi_error("argument \"%s\" is missing, with no default", arg);   // (R's own words.)
  return x;
}


//======================================================
// Which method: the other wrappers' are named so.
//======================================================
static const char *no_dist_test (const char *needle) {
  int da = mi_is_method("DA_TESTS", needle), alpha = mi_is_method("ALPHA_TESTS", needle);
  return da && alpha ? "a test of a count table (use da_test()) or of alpha diversity values (use alpha_test())."
    : da    ? "a differential abundance test of a count table: use da_test()."
    : alpha ? "a test of alpha diversity values: use alpha_test()." : NULL;
}

static const char *no_da_test (const char *needle) {
  return mi_is_method("ALPHA_TESTS", needle) ? "a test of alpha diversity values, not of a count table: use alpha_test()."
    : mi_is_method("COUNT_ORDS", needle)     ? "an ordination, not a differential abundance test: use count_ord()."
    : mi_is_method("ORDINATIONS", needle)    ? "an ordination, not a differential abundance test: use dist_ord()." : NULL;
}

// The letters and digits of `s`, in lower case.
static const char *with_digits (const char *s) {
  char *t = (char *) mi_text("%s", s), *o = t;
  for (; *s; s++) {
    char c = *s >= 'A' && *s <= 'Z' ? (char) (*s - 'A' + 'a') : *s;
    if ((c >= 'a' && c <= 'z') || (c >= '0' && c <= '9')) *o++ = c;
  }
  *o = 0;
  return t;
}

// The id of the method of `reg` whose whole name `needle` is, or NULL.
static const char *method_named (const char *reg, const char *needle) {
  const char *id = NULL;
  for (int k = 0; MI_METHODS[k].id; k++) if (strcmp(MI_METHODS[k].div, reg) == 0 && mi_is_name(&MI_METHODS[k], needle)) { id = MI_METHODS[k].id; break; }
  return id;
}

// match_da_test()
const char *mi_match_da_test (const mi_node *x) {
  const char *s = x->type == MI_T_STRING && x->n == 1 ? x->v.s[0] : NULL, *id;
  if (s && !mi_exact_method("DA_TESTS", s)) {
    // A name with its digits, which the letters alone don't have: "ANCOM-BC2".
    const char *digits = with_digits(s), *hit = strcmp(digits, "aldex3") == 0 ? "dirmult_lm" : NULL;
    int         hits   = hit != NULL;
    if (strncmp(digits, "maaslin", 7) == 0 && ((digits[7] >= '0' && digits[7] <= '1') || (digits[7] >= '4' && digits[7] <= '9')))
      mi_input_error("test", NULL, "`test = \"%s\"`: of the MaAsLin methods, mieco has MaAsLin 2 (`maaslin2`) and MaAsLin 3 (`maaslin3`).", s);
    for (int k = 0; MI_METHODS[k].id; k++)
      if (strcmp(MI_METHODS[k].div, "DA_TESTS") == 0 && (strcmp(with_digits(MI_METHODS[k].id), digits) == 0 || strcmp(with_digits(MI_METHODS[k].name), digits) == 0)) {
        hits++;
        hit = MI_METHODS[k].id;
      }
    if (hits == 1) return hit;
    if ((id = method_named("DIST_TESTS", mi_letters(s, strlen(s)))) != NULL)
      mi_input_error("test", NULL, "`test = \"%s\"`: %s() is a distance test, not a differential abundance test: use dist_test().", s, id);
  }
  return mi_match_test(x, "DA_TESTS", no_da_test);
}


//======================================================
// The design (wrapper_design()).
//======================================================
typedef struct { const mi_node *groups, *data, *given, *formula, *term; int back; } design_t;
enum { CONDITION, COVARIATES, ADDITIVE };

// The names of columns of `data` in `x`, the argument `arg`, once each, added
// to `out`.
static void column_names (const mi_node *x, const char *arg, const mi_data_t *d, mi_names_t *out) {
  mi_names_t lost = { NULL, 0, 0 };
  int        text = x->type == MI_T_STRING && !mi_node_inherits(x, "factor"), ok = text && d->node, na = text && mi_any_missing(x);
  const char *not_found = "";
  for (size_t k = 0; text && !na && d->node && k < x->n; k++) if (!mi_data_column(d->node, x->v.s[k])) { ok = 0; mi_names_add(&lost, x->v.s[k]); }
  for (int k = 0; k < lost.n; k++) not_found = mi_text("%s%s%s", not_found, k ? ", " : " Not found: ", lost.s[k]);
  if (!ok || na)
    mi_input_error(NULL, NULL, "%s must name columns of `data`.%s%s", strcmp(arg, "given") == 0 ? "`given`" : "With `given` or several `groups`, `groups`", not_found,
                   lost.n ? "." : text && d->node && !na ? " Not found: ." : "");
  for (size_t k = 0; k < x->n; k++) {
    if (strchr(x->v.s[k], '`')) mi_input_error(NULL, NULL, "Column names with a backtick can't be used in `%s`.", arg);
    mi_names_add(out, x->v.s[k]);
  }
}

static const char *sum_text (const mi_names_t *x) {
  const char *s = "";
  for (int k = 0; k < x->n; k++) s = mi_text("%s%s%s", s, k ? " + " : "", mi_name_code(x->s[k]));
  return s;
}

// `data` with its columns' names, or without a node when it has none.
static void named_data (const mi_node *data, mi_data_t *d) {
  mi_formula_err_t err;
  const mi_node   *dim = mi_node_attr(data, "dim"), *dn = mi_node_attr(data, "dimnames");
  memset(d, 0, sizeof(*d));
  if (given(data) && !(mi_is_atomic(data) && !dim) && !(dim && !(dn && dn->v.list[1]->type != MI_T_NULL))) mi_data_read(data, d, &err);
}

static void wrapper_design (const char *id, int design, int style, design_t *w) {

  if (w->given->type == MI_T_FORMULA || (w->given->type == MI_T_STRING && w->given->n == 1 && w->given->v.s[0] && strchr(w->given->v.s[0], '~')))
    mi_input_error("given", NULL, "`given` names columns of `data`, such as `given = c(\"age\", \"sex\")`. Give a formula by name: `formula = ~ ...`.");
  if (design == NONE) {
    if (given(w->groups) || given(w->given) || given(w->formula))
      mi_input_error(id, NULL, "`%s` takes no `groups`, `given` or `formula`: it has no model of the samples. See the `design` column of the methods' list.", id);
    w->data = NULL;
    return;
  }
  if (design == GROUPS) {
    if (given(w->given)) mi_input_error(id, NULL, "`%s` takes one variable, `groups`, and no `given`. The methods whose `design` is \"model\" take both.", id);
    if (given(w->formula)) mi_input_error(id, NULL, "`%s` takes one variable, as `groups`, not a `formula`.", id);
    return;
  }

  mi_data_t   d;
  mi_names_t  g = { NULL, 0, 0 }, c = g, both = g;
  const char *all = "";
  named_data(w->data, &d);
  int several = w->groups->type == MI_T_STRING && w->groups->n > 1 && d.node;
  for (size_t k = 0; several && k < w->groups->n; k++) several = w->groups->v.s[k] && mi_data_column(d.node, w->groups->v.s[k]);
  if (!given(w->given) && !several) return;
  if (given(w->formula)) mi_input_error(NULL, NULL, "Give `formula`, or column names as `groups` and `given`, not both.");
  if (given(w->given)) column_names(w->given, "given", &d, &c);
  w->given = NULL;
  // mirkat(): `groups` stays the outcome, in any form it takes.
  if (style == COVARIATES) {
    if (!c.n) mi_error("attempt to use zero-length variable name");   // (R's own words, of a formula without a term.)
    w->formula = dt_formula(mi_text("~%s", sum_text(&c)));
    return;
  }
  if (given(w->groups)) column_names(w->groups, "groups", &d, &g);
  for (int k = 0; k < g.n; k++) if (mi_names_find(&c, g.s[k]) >= 0) { mi_names_add(&both, g.s[k]); all = mi_text("%s%s%s", all, *all ? ", " : "", g.s[k]); }
  if (both.n) mi_input_error(NULL, NULL, "In both `groups` and `given`: %s.", all);
  if (style == ADDITIVE) {
    if (!g.n) mi_input_error(id, NULL, "`%s` needs `groups`: `given` alone leaves nothing to test.", id);
    w->term = mi_string(g.s[0]);
  }
  w->formula = dt_formula(mi_text("~%s%s%s", sum_text(&g), g.n && c.n ? " + " : "", !c.n ? "" : style == ADDITIVE ? sum_text(&c) : mi_text("Condition(%s)", sum_text(&c))));
  w->groups  = NULL;
}

// da_formula_groups(): the variable of a formula of one, such as ~ status.
static const mi_node *formula_groups (const mi_node *x, const mi_node *data, const char *id, const char *models) {
  static const char *const MSG = "`formula` must be a formula, such as `~ status`.";
  mi_formula_err_t  err = { 0 };
  mi_formula_opts_t o;
  mi_formula_t      f;
  mi_terms_t        t;
  mi_names_t        left = { NULL, 0, 0 };
  mi_data_t         d;
  int               ok;
  memset(&d, 0, sizeof(d));
  if (mi_node_inherits(data, "data.frame") || mi_node_attr(data, "dim")) named_data(data, &d);
  if (x->type == MI_T_STRING && x->n == 1 && x->v.s[0]) {
    if (mi_formula_read(x->v.s[0], d.node, MSG, &f, &err)) mi_formula_raise(&err);
    ok = 1;
  }
  else {
    if (x->type != MI_T_FORMULA || x->n != 1 || !x->v.s[0]) mi_input_error("formula", NULL, "%s", MSG);
    char *s = (char *) mi_text("%s", x->v.s[0]);
    for (char *c = s; *c; c++) if (*c == '\n') *c = ' ';
    ok = !mi_formula_parse(s, &f, &err);
  }
  mi_formula_own(&o, NULL, 0);
  if (ok && f.lhs) mi_expr_names(f.lhs, &left);
  if (ok) f.lhs = NULL;
  ok = ok && !mi_formula_terms(&f, NULL, &o, &t, &err);
  if (ok && t.n_terms + left.n != 1)
    mi_input_error(id, NULL, "`%s` compares one grouping; use a model method such as %s for `formula` (%d terms).", id, models, t.n_terms + left.n);
  if (ok && !t.n_terms && !t.n_vars) return mi_node_new(mi_result_pool(), MI_T_STRING, 0);   // y ~ 1: R's function finds no column.
  if (!ok || t.n_terms != 1 || t.n_vars != 1 || t.vars[0].kind != MI_V_COLUMN)
    mi_input_error("formula", NULL, "`formula` for `%s` must be a single variable of `data`, such as `~ status`.", id);
  return mi_string(t.vars[0].text);
}

// test_group_type(): whether `groups` is of a kind that test `t` tests.
static void check_type (const mi_node *groups, const mi_node *data, const method_t *tests, const method_t *t, int split) {

  mi_data_t        d;
  mi_formula_err_t err;
  const mi_node   *v = NULL;
  const char      *what = "`groups`", *type, *col = groups->type == MI_T_STRING && groups->n == 1 ? groups->v.s[0] : NULL, *others = "";
  int              one = groups->type == MI_T_STRING && groups->n == 1, table = 0;
  if (!given(data)) { if (mi_is_atomic(groups) && !one) v = groups; }
  else {
    if (mi_data_read(data, &d, &err)) return;
    table = !mi_is_atomic(data) || mi_node_attr(data, "dim");
    if (table && col && mi_data_column(d.node, col)) {
      v    = mi_data_column(d.node, col);
      what = mi_text("`data` column %s", mi_name_list(&col, 1));
    }
    else if (mi_is_atomic(groups) && groups->n == (size_t) d.n) v = groups;
  }
  if (!v) return;

  const mi_node *cls = mi_node_attr(v, "class");
  int categories = mi_node_inherits(v, "factor") || v->type == MI_T_STRING || v->type == MI_T_LOGICAL, numbers = !categories && mi_is_numeric(v), k = 0,
      is = categories ? CATEGORIES : numbers ? NUMBERS : 0;
  if (categories) {
    mi_names_t   u = { NULL, 0, 0 };
    const char **s = mi_labels(v);
    for (size_t i = 0; i < v->n; i++) if (s[i]) mi_names_add(&u, s[i]);
    k = u.n;
  }
  if (strcmp(t->id, "mirkat") == 0 && categories && !split && k != 2)
    mi_input_error("test", NULL, "`test = \"mirkat\"` tests numeric values or a binary outcome (two categories), but %s has %d categories.", what, k);
  if (is & t->takes) return;

  type = categories ? "categorical" : numbers ? "numeric" : cls && cls->type == MI_T_STRING ? cls->v.s[0] : "list";
  for (; tests->id; tests++)
    if ((is & tests->takes) && !(categories && k != 2 && strcmp(tests->id, "mirkat") == 0)) others = mi_text("%s%s%s", others, *others ? ", " : "", tests->id);
  mi_input_error("test", NULL, "`test = \"%s\"` tests %s%s%s, but %s is %s%s.%s", t->id,
    t->takes & CATEGORIES ? "categorical groups (a factor, character, or logical vector)" : "", t->takes == 3 ? " or " : "",
    t->takes & NUMBERS ? "numeric values" : "", what, is ? "" : "of class ", type, *others ? mi_text(" For %s values, use: %s.", type, others) : "");
}


//======================================================
// The method's own call: what it has been given, and the
// arguments in `...` (but `seed`, for one that draws
// nothing).
//======================================================
static mi_node *run_method (const mi_frame_t *f, const char *id, const char *input, const char *y, const design_t *w) {
  const mi_node *split = mi_frame_value(f, "split");
  const struct { const char *name; const mi_node *value; } OWN[] = {
    { input, mi_frame_value(f, input) }, { y, w->groups }, { "given", w->given }, { "data", w->data }, { "formula", w->formula }, { "term", w->term } };
  size_t          n = 0, n_dots = f->dots ? f->dots->n : 0;
  const mi_arg_t *takes = mi_fn_args(id);
  int             seed = 0;
  // (What only the binding has, alpha_gam(): what to call it with, beside the
  // arguments that go on as they are. `.back` says that it can.)
  if (!takes && w->back) {
    mi_node *res = mi_list(4, "fn", mi_node_string(NULL, id), "groups", (mi_node *) w->groups, "formula", (mi_node *) w->formula,
                           "term", (mi_node *) w->term);
    mi_node_set_attr(NULL, res, "class", mi_node_string(NULL, ".r_call"));
    return res;
  }
  if (!takes) mi_not_native(mi_frame_value(f, "method") ? "method" : "test", "mieco's core has no `%s()` yet: use R's mieco.", id);
  for (; takes->name; takes++) seed |= strcmp(takes->name, "seed") == 0;
  mi_node *call = mi_node_new(NULL, MI_T_LIST, n_dots + 7);
  for (int k = 0; k < 6; k++) if (given(OWN[k].value)) mi_node_set(NULL, call, n++, OWN[k].name, (mi_node *) OWN[k].value);
  for (size_t k = 0; k < n_dots; k++) {
    const char *nm = mi_node_attr(f->dots, "names")->v.s[k];
    if (seed || !nm || strcmp(nm, "seed") != 0) mi_node_set(NULL, call, n++, nm, f->dots->v.list[k]);
  }
  if (given(split)) mi_node_set(NULL, call, n++, "split", (mi_node *) split);
  call->n = n;
  if (n) mi_node_attr(call, "names")->n = n;
  return mi_call(id, call, NULL);
}

static void begin (mi_frame_t *f, const char *fn, const mi_node *args, design_t *w) {
  mi_frame_begin(f, fn, args);
  w->back    = mi_node_attr(args, ".back") != NULL;
  w->groups  = mi_frame_value(f, "groups");
  w->data    = mi_frame_value(f, "data");
  if (mi_node_attr(w->data, ".found")) w->data = mi_da_bare_table(w->data);   // (Which the method is given.)
  w->given   = mi_frame_value(f, "given");
  w->formula = mi_frame_value(f, "formula");
  w->term    = NULL;
}

const char *mi_match_dist_test (const mi_node *x, const mi_names_t *of) { return mi_match_row_of(x, "test", "DIST_TESTS", no_dist_test, of); }

const char *mi_wrapped_test (const char *fn, const mi_node *test) {
  if (strcmp(fn, "dist_test") == 0)  return mi_match_dist_test(test, NULL);
  if (strcmp(fn, "alpha_test") == 0) return mi_match_test(test, "ALPHA_TESTS", mi_no_alpha_test);
  return mi_match_da_test(test);
}

static mi_node *run_dist_test (const mi_node *args) {
  mi_frame_t      f;
  design_t        w;
  begin(&f, "dist_test", args, &w);
  const char     *id = mi_match_dist_test(method_arg(&f, "test"), NULL);
  const method_t *t  = DIST_TESTS;
  while (strcmp(t->id, id) != 0) t++;
  // mantel() and mantel_partial() call the variable `y`; the latter's `given`
  // is distances, or a column, in any form it takes.
  int mantel = strncmp(id, "mantel", 6) == 0;
  if (mantel) {
    if (given(w.formula)) mi_input_error(NULL, NULL, "`%s` takes one variable, as `groups`, not a `formula`.", id);
    if (t->design == GROUPS && given(w.given)) mi_input_error("mantel", NULL, "`mantel` takes no `given`: `mantel_partial` does.");
  }
  else wrapper_design(id, t->design, strcmp(id, "mirkat") == 0 ? COVARIATES : CONDITION, &w);
  if (given(w.groups)) check_type(w.groups, w.data, DIST_TESTS, t, given(mi_frame_value(&f, "split")));
  return run_method(&f, id, "dm", mantel ? "y" : "groups", &w);
}

// alpha_test() and da_test(): a method of one variable, which a formula may name, or
// of a model.
static mi_node *by_name (mi_frame_t *f, const char *id, const char *input, const method_t *t, int model, const char *models, design_t *w) {
  if (!model) {
    if (given(w->formula)) {
      if (given(w->groups))
        mi_input_error(NULL, NULL, t ? "`%s` tests one variable: give `groups` or a formula of one variable, not both."
                                     : "`%s` compares one grouping: give `groups` or a formula of one variable, not both.", id);
      w->groups  = formula_groups(w->formula, w->data, id, models);
      w->formula = mi_node_null(NULL);
    }
    wrapper_design(id, GROUPS, CONDITION, w);
    if (t && given(w->groups)) check_type(w->groups, w->data, ALPHA_TESTS, t, 0);
  }
  else {
    wrapper_design(id, MODEL, ADDITIVE, w);
    // With a formula, the wrapper's `groups` is its term of interest.
    if (!w->term && given(w->formula)) { w->term = w->groups; w->groups = NULL; }
  }
  return run_method(f, id, input, "groups", w);
}

static mi_node *run_alpha_test (const mi_node *args) {
  mi_frame_t      f;
  design_t        w;
  begin(&f, "alpha_test", args, &w);
  const char     *id = mi_match_test(method_arg(&f, "test"), "ALPHA_TESTS", mi_no_alpha_test);
  const method_t *t  = ALPHA_TESTS;
  while (strcmp(t->id, id) != 0) t++;
  return by_name(&f, id, "x", t, t->design == MODEL, "`alpha_lm`", &w);
}

static mi_node *run_da_test (const mi_node *args) {
  mi_frame_t f;
  design_t   w;
  begin(&f, "da_test", args, &w);
  const char *id = mi_match_da_test(method_arg(&f, "test"));
  return by_name(&f, id, "counts", NULL, design_of(id, MODEL) == MODEL, "`da_lm` or `ancombc2`", &w);
}

// count_ord() and dist_ord(): methods of the other are named with how to call them.
static const char *no_ord (const char *needle, int counts) {
  const char *id = method_named(counts ? "ORDINATIONS" : "COUNT_ORDS", needle);
  return id && counts ? mi_text(": %s() takes distances, not a count table. Use dist_ord(dm, \"%s\"), or call %s() directly.", id, id, id)
    : id ? mi_text(": %s() takes a count table, not distances. Use count_ord(counts, \"%s\"), or call %s() directly.", id, id, id)
    : mi_is_method("DIST_TESTS", needle) ? "a test, not an ordination: use dist_test()."
    : mi_is_method("DA_TESTS", needle)   ? "a differential abundance test, not an ordination: use da_test()." : NULL;
}
static const char *no_count_ord (const char *needle) { return no_ord(needle, 1); }
static const char *no_dist_ord  (const char *needle) { return no_ord(needle, 0); }
const char *mi_match_ord (const mi_node *x, int counts) { return mi_match_row(x, "method", counts ? "COUNT_ORDS" : "ORDINATIONS", counts ? no_count_ord : no_dist_ord); }

static mi_node *ordination (const mi_node *args, int counts) {
  mi_frame_t  f;
  design_t    w;
  begin(&f, counts ? "count_ord" : "dist_ord", args, &w);
  const char *id = mi_match_ord(method_arg(&f, "method"), counts);
  const mi_node *data = w.data;
  wrapper_design(id, design_of(id, NONE), CONDITION, &w);
  if (given(mi_frame_value(&f, "split"))) w.data = data;
  return run_method(&f, id, counts ? "counts" : "dm", "groups", &w);
}
static mi_node *run_count_ord (const mi_node *args) { return ordination(args, 1); }
static mi_node *run_dist_ord  (const mi_node *args) { return ordination(args, 0); }

static const mi_arg_t ARGS_COUNT_ORD[] = {
  MI_ARG("counts"), MI_ARG("method"), MI_ARG_NULL("groups"), MI_ARG_NULL("data"), MI_ARG_NULL("given"), MI_ARG("..."), MI_ARG_NULL("formula"), MI_ARG_NULL("split"), MI_ARGS_END };
static const mi_arg_t ARGS_DIST_ORD[] = {
  MI_ARG("dm"), MI_ARG("method"), MI_ARG_NULL("groups"), MI_ARG_NULL("data"), MI_ARG_NULL("given"), MI_ARG("..."), MI_ARG_NULL("formula"), MI_ARG_NULL("split"), MI_ARGS_END };
static const mi_arg_t ARGS_DIST_TEST[] = {
  MI_ARG("dm"), MI_ARG("test"), MI_ARG_NULL("groups"), MI_ARG_NULL("data"), MI_ARG_NULL("given"), MI_ARG("..."), MI_ARG_NULL("formula"), MI_ARG_NULL("split"), MI_ARGS_END };
static const mi_arg_t ARGS_ALPHA_TEST[] = {
  MI_ARG("x"), MI_ARG("test"), MI_ARG_NULL("groups"), MI_ARG_NULL("data"), MI_ARG_NULL("given"), MI_ARG("..."), MI_ARG_NULL("formula"), MI_ARG_NULL("split"), MI_ARGS_END };
static const mi_arg_t ARGS_DA_TEST[] = {
  MI_ARG("counts"), MI_ARG("test"), MI_ARG_NULL("groups"), MI_ARG_NULL("data"), MI_ARG_NULL("given"), MI_ARG("..."), MI_ARG_NULL("formula"), MI_ARG_NULL("split"), MI_ARGS_END };

const mi_fn_t FNS_WRAPPERS[] = {
  { "dist_test",  run_dist_test,  ARGS_DIST_TEST },
  { "alpha_test", run_alpha_test, ARGS_ALPHA_TEST },
  { "da_test",    run_da_test,    ARGS_DA_TEST },
  { "count_ord",  run_count_ord,  ARGS_COUNT_ORD },
  { "dist_ord",   run_dist_ord,   ARGS_DIST_ORD },
  { NULL, NULL, NULL }
};
