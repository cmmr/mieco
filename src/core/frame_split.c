// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// `split`: a function run once within each level of a column, and the levels'
// results as one (frame_data.h). Ported from mieco's own R code (MIT, the
// owner's): split_run() and its helpers, R/split.r, and split_why(),
// R/split_reasons.r; and for the tests of features, R/split_da.r. Each part
// names the R function that it follows.

#include "frame_data.h"
#include "two_sample.h"
#include "ancombc.h"
#include "call.h"
#include "dist_tests.h"
#include "ord.h"
#include "eco.h"


//======================================================
// Why a level has no result: split_facts() and
// split_why() (R/split_reasons.r).
//======================================================
static int has (const char *pattern, const char *msg) { return mi_pattern(pattern, msg, NULL, NULL); }

// What the pattern's group matched; the message itself where it isn't in it.
static const char *found (const char *pattern, const char *msg) {
  int from, to;
  return mi_pattern(pattern, msg, &from, &to) ? mi_text("%.*s", to - from, msg + from) : msg;
}

static int whole_number (const char *s) {
  for (const char *c = s; *c; c++) if (*c < '0' || *c > '9') return 0;
  return *s != 0;
}

static const char *named (const mi_node *x, const char *name) {
  const mi_node *names = mi_node_attr(x, "names");
  for (size_t k = 0; name && names && k < x->n; k++) if (strcmp(names->v.s[k], name) == 0) return x->v.s[k];
  return NULL;
}

// The first letter as a capital, where it is one of ASCII's.
static const char *capital (const char *s) {
  char *out = (char *) mi_text("%s", s);
  if (*out >= 'a' && *out <= 'z') out[0] = (char) (out[0] - 'a' + 'A');
  return out;
}

// gsub(what, with, s, fixed = TRUE)
static const char *replace (const char *s, const char *what, const char *with) {
  mi_text_t t = { NULL, 0, 0 };
  for (const char *at; (at = strstr(s, what)) != NULL; s = at + strlen(what)) {
    mi_text_add(&t, s, (size_t) (at - s));
    mi_text_adds(&t, with);
  }
  mi_text_adds(&t, s);
  return mi_text_end(&t);
}

const char *mi_split_why (const char *msg, const mi_node *labels, const mi_node *same, int n) {

  static const char *const SAME =
    "must have (at least )?(two|2|exactly two) (different |distinct )?(values|groups|classes)|needs at least two levels|"
    "has a single value|needs categories to compare|All samples are in one group|has only one group|"
    "compares two groups, and .* has 1|must have two categories .* has 1|has the same (value|distance)|The same value for every sample|"
    "fewer unique covariate combinations";
  static const char *const ALONE =
    "No group has two or more samples|Every group has only one sample|is in a group of its own|needs replicates";
  static const char *const EMPTY =
    "with no observations|is empty|has no taxon present|present in some sample; it has 0|have no (counts|reads)|"
    "After filtering, 0 samples|at least one sample and one feature|samples with counts|\\(the shallowest has 0\\)";

  // (Already in these words: an ordination's own, a split input's.)
  if (has("^(It|Its|None of its) ", msg)) return msg;
  const char    *line = replace(msg, "\n", " ");
  const char    *size = n == 1 ? "It has one sample" : mi_text("It has %d samples", n);
  const mi_node *vars = mi_node_attr(same, "names");
  size_t         n_same = same ? same->n : 0;
#define LABEL(arg) (named(labels, arg) ? named(labels, arg) : "NA")

  // One value of a variable in the whole level.
  if (has(SAME, msg)) {
    const char *arg = named(labels, found("`([a-z_]+)`", line)), *v = NULL;
    if (arg && named(same, arg)) v = arg;
    for (size_t k = 0; k < n_same && !v; k++) if (strstr(msg, vars->v.s[k])) v = vars->v.s[k];
    if (!v && !arg && n_same) v = vars->v.s[0];
    // (Values that are no column's have no name.)
    if (n > 1 && v)
      return *v == '\'' ? mi_text("%s is %s in all of its samples, so there is nothing to compare.", v, named(same, v))
                        : mi_text("All of its samples have the same value (%s), so there is nothing to compare.", named(same, v));
  }

  if (has("no sinks", msg))
    return mi_text("It has no sinks: every one of its samples has a value of %s.", LABEL("sources"));
  if (has("^`control` must be one of", msg))
    return mi_text("It has no controls to compare with: none of its samples has the control's value of %s.", LABEL("groups"));

  // Too few samples.
  if (has("needs more samples than design columns", msg))
    return mi_text("%s, too few for this model: it needs more than %s, one for each of its coefficients.", size, found("([0-9]+) columns", line));
  if (has("more samples than groups", msg) && has("[0-9]+ samples, [0-9]+ groups", msg))
    return mi_text("%s in %s groups, and %s are needed.", size, found("([0-9]+) groups", line),
                   has("at least two more", msg) ? "at least two more samples than groups" : "more samples than groups");
  if (has("no residual degrees of freedom", msg))
    return mi_text("%s, too few for this model: none are left over to measure the variation within groups.", size);
  if (has(ALONE, msg)) return "Each of its groups has one sample, and at least one needs two or more.";
  if (has("samples in the two groups", msg))
    return mi_text("%s in the two groups, and at least %s are needed.", size, found("at least ([0-9]+) samples", line));
  if (has("^`n_folds`", msg)) return "None of its groups has a sample for each fold of the cross-validation.";
  if (has("^`boot_fraction`", msg))
    return mi_text("%s, too few for the bootstrap: a subsample must have more samples than there are groups.", size);
  if (has(EMPTY, msg) && !has("Sources|source environments", msg) && n > 1) {
    const char *k = found("has ([0-9]+) samples? with no observations", line);
    if (whole_number(k) && atoi(k) < n)
      return mi_text("%s of its %d samples have no counts%s: leave them out first.", k, n, found("^.*(: [^:]*)[.] Remove them first[.]$", msg));
    if (!has("^(`counts` must have at least 3 samples|Samples )", msg) || n > 2) return "None of its samples has any counts.";
  }
  int         from, to;
  const char *need = "";
  if (mi_pattern("at least ((two|[0-9]+) (more )?(samples|of each))", line, &from, &to))
    need = mi_text("%.*s", (int) strcspn(line + from, " "), line + from);
  if (strcmp(need, "two") == 0) need = "2";
  if (!whole_number(need)) need = has("^Fewer than `min_sites`", msg) ? found("\\(([0-9]+)\\)", line) : "2";
  if (n == 1 || (has("samples", msg) && has("at least|Fewer than `min_sites`", msg) && n < atoi(need)))
    return mi_text("%s, and at least %s are needed.", size, atoi(need) <= 2 ? "two" : need);

  if (has("^With `plots`, whole plots are exchanged", msg)) {
    const char *v = has("\"[^\"]+\" changes within", msg) ? mi_text("'%s'", found("\"([^\"]+)\" changes within", line)) : LABEL("groups");
    return mi_text("%s changes within %s, so it can't be tested by exchanging these as a whole.", capital(v), LABEL("plots"));
  }

  // Samples that don't differ.
  if (has("distance greater than 0|All distances (in `dm` )?are 0|no PCoA axes with positive", msg))
    return "Its samples don't differ: every distance between them is 0.";
  if (has("^`(dm|y)` has the same distance", msg)) return "Every pair of its samples is at the same distance, so there is nothing to compare.";
  if (has("^`(ord|x)` has no variation", msg)) return "Its samples don't differ, so there is nothing to compare.";
  if (has("^`(target|y)` has no variation", msg)) return "Its samples don't differ in what they are compared with, so there is nothing to compare.";
  if (has("^`x` must not contain NA", msg)) return "Some of its values are missing or infinite.";
  if (has("^Too few samples", msg)) return mi_text("%s, too few for %s with these settings.", size, found("for ([A-Za-z]+)", line));
  if (has("^No pairs of samples", msg)) return "None of its subjects has samples at two time points to compare.";
  if (has("covariance is singular", msg) && mi_pattern(" Use fewer features.*$", msg, &from, &to)) msg = mi_text("%.*s", from, msg);
  if (has("^No feature passes the filters", msg)) return "No feature passes the filters in this level.";
  if (has("^`axes` must be .* and 1[.]$", msg)) return "Its ordination has one axis, and two are needed.";

  // In its own words, but for the arguments, what to do with them, and the
  // code.
  static const char *const DO = " (Give|Use|Set|Raise|Lower|Choose|Check|Name|Remove) [^.]*`[^.]*[.]";
  while (mi_pattern(DO, msg, &from, &to)) {
    // (From the space before the group.)
    const char *end = strchr(strchr(msg + from, '`'), '.');
    msg = mi_text("%.*s%s", from - 1, msg, end + 1);
  }
  const mi_node *args = mi_node_attr(labels, "names");
  for (size_t k = 0; labels && k < labels->n; k++) msg = replace(msg, mi_text("`%s`", args->v.s[k]), labels->v.s[k]);
  msg = replace(msg, "mgcv::gam(): ", "");
  while (*msg && strchr(" \t\r\n", *msg)) msg++;
  mi_text_t t = { NULL, 0, 0 };
  for (const char *c = msg; *c; c++) {
    if (*c == '`') continue;
    if (c[0] == '(' && c[1] == ')' && c > msg && ((c[-1] >= 'a' && c[-1] <= 'z') || (c[-1] >= '0' && c[-1] <= '9'))) { c++; continue; }
    mi_text_add(&t, c, 1);
  }
  char  *out = (char *) mi_text_end(&t);
  size_t len = strlen(out);
  while (len && strchr(" \t\r\n", out[len - 1])) out[--len] = '\0';
  return mi_text("%s%s", capital(out), len && strchr(".!?", out[len - 1]) ? "" : ".");
#undef LABEL
}


//======================================================
// What the split is of.
//======================================================
#define MAX_PARTS 8

// What a row of SPLIT_FNS that says `more` adds to the main table: the column
// `add`, the field `of` of the level's result.
typedef struct { const char *fn, *add, *of; } extra_t;
static const extra_t EXTRAS[] = { { "permanova", "r_squared", "r2" }, { "mrpp", "a", "A" }, { "dysbiosis_score", "cutoff", "cutoff" }, { NULL, NULL, NULL } };

typedef struct {
  mi_frame_t          *f;
  const mi_split_fn_t *spec;
  int                  margin;   // Of an input `x` that is a table, or 0.
  const char *const   *vars;     // The per-sample arguments, without `split`,
  const char *const   *with;     // and with it.
  const extra_t       *extra;    // Its row of EXTRAS, or NULL.
  const char          *own;      // Why p-values can't be adjusted over the levels.
  const char          *scope;    // "all", "level", or NULL without p-values
  const char          *method;   // of p.adjust()
  const char          *by;       // The column, or NULL.
  const char          *what;     // How messages name it: "'Body Site'"
  mi_scan_t            scan;     // The samples kept.
  mi_factor_t          before;   // Every sample's level,
  int                  named;    // (given with names of their own)
  mi_factor_t          levels;   // and that of those kept.
  const char          *given[MI_MAX_ARGS];
  int                  n_given;
  // Of a count table (`absent`): its features, by name or number, and which
  // have no counts in which level (features x levels).
  int                  n_features;
  const char *const   *features;
  const char          *gone;
  const mi_node       *taxonomy;  // lefse()'s, a row per feature, or NULL.
  // Of a function whose input is a split result (`follows`): the levels' own.
  const mi_node       *source;
  // Tables made of the levels' results (part_of()).
  struct { const mi_node *fit; const char *part; const mi_node *tb; } *made;
  int                  n_made;
} split_t;

// A level's run.
typedef struct {
  mi_node       *fit;       // NULL: it has none,
  mi_condition_t error;     // for this reason.
  int            status;    // Of the error.
  mi_said_t     *said;
  int            n;
} run_t;

static const char *const *words (const char *all, const char *more, const char *not_this) {
  const char **s = (const char **) mi_alloc(MI_MAX_VARS + 1, sizeof(char *));
  int n = 0;
  for (int k = 0; mi_word(all, k); k++) if (!not_this || strcmp(mi_word(all, k), not_this) != 0) s[n++] = mi_word(all, k);
  if (more) s[n++] = more;
  s[n] = NULL;
  return s;
}

static int in_words (const char *const *s, const char *x) {
  for (int k = 0; s[k]; k++) if (strcmp(s[k], x) == 0) return 1;
  return 0;
}

// Whether the function's row of SPLIT_FNS has `word` (`more`, frame_tables.c).
static int more_has (const split_t *s, const char *word) {
  for (int k = 0; mi_word(s->spec->more, k); k++) if (strcmp(mi_word(s->spec->more, k), word) == 0) return 1;
  return 0;
}

int mi_split_given (const mi_frame_t *f) {
  const mi_node *split = mi_frame_value(f, "split"), *adjust = mi_frame_value(f, "split_adjust");
  if (split && split->type != MI_T_NULL) return 1;
  if (adjust) {
    int ok = adjust->type == MI_T_STRING && !adjust->n_attr && adjust->n && adjust->v.s[0] && strcmp(adjust->v.s[0], "all") == 0 &&
      (adjust->n == 1 || (adjust->n == 2 && adjust->v.s[1] && strcmp(adjust->v.s[1], "level") == 0));
    if (!ok) mi_input_error("split_adjust", NULL, "`split_adjust` is only used with `split`.");
  }
  return 0;
}

// split_scope()
static const char *split_scope (const mi_node *x, const char *own, const char *fn) {
  if (x->type == MI_T_STRING && x->n == 2 && x->v.s[0] && x->v.s[1] && strcmp(x->v.s[0], "all") == 0 && strcmp(x->v.s[1], "level") == 0) return own ? "level" : "all";
  if (own && x->type == MI_T_STRING && x->n == 1 && !x->n_attr && x->v.s[0] && strcmp(x->v.s[0], "all") == 0)
    mi_input_error("split_adjust", NULL, "%s() decides within each level, so `split_adjust` can't be \"all\": %s, which is not an adjustment of p-values "
                   "that can be pooled.", fn, own);
  if (x->type == MI_T_STRING && x->n == 1 && x->v.s[0]) {
    if (strcmp(x->v.s[0], "all")   == 0) return "all";
    if (strcmp(x->v.s[0], "level") == 0) return "level";
  }
  mi_input_error("split_adjust", NULL, "`split_adjust` must be 'all' (over all the levels) or 'level' (within each).");
}

// split_check()
static void split_check (const split_t *s) {

  const mi_node *v = mi_frame_value(s->f, "split"), *perms = mi_frame_value(s->f, "permutations"), *dim = mi_node_attr(perms, "dim");
  if (dim && dim->n == 2)
    mi_input_error("permutations", NULL, "`permutations` is a matrix for all the samples, which can't follow the split: give the number of permutations.");
  // (`whole` of its row: beta_partition()'s alone.)
  const mi_node *whole = more_has(s, "whole") ? mi_frame_value(s->f, "pairs") : NULL;
  if (whole && whole->type != MI_T_NULL) mi_input_error("pairs", NULL, "`pairs` names pairs of all the samples, which can't follow the split: leave it out.");
  if (!v) return;   // (An input that is split already.)
  if (!mi_is_atomic(v) || mi_node_attr(v, "dim"))
    mi_input_error("split", NULL, "`split` must be the name of a column of `data`, or a vector with one value per sample.");

  // The columns, where `data` is a table.
  const mi_node   *given = mi_frame_value(s->f, "data");
  mi_data_t        data;
  mi_formula_err_t err;
  memset(&data, 0, sizeof(data));
  if (given && !(mi_is_atomic(given) && !mi_node_attr(given, "dim"))) (void) mi_data_read(given, &data, &err);
  if (v->type != MI_T_STRING || !data.node) return;

  size_t k = 0;
  while (k < v->n && v->v.s[k] && mi_data_column(data.node, v->v.s[k])) k++;
  if (v->n > 1 && k == v->n && v->n != (size_t) data.n) {
    const char *all = "";
    for (k = 0; k < v->n; k++) all = mi_text("%s%sdata[[\"%s\"]]", all, k ? ", " : "", v->v.s[k]);
    mi_input_error("split", NULL, "`split` takes one column. To split by the combinations of several, give `split = interaction(%s)`.", all);
  }
  if (v->n != 1 || !v->v.s[0] || !k) return;

  for (int j = 0; s->vars[j]; j++) {
    const char    *var = s->vars[j];
    const mi_node *a   = mi_frame_value(s->f, var);
    mi_names_t     used = { NULL, 0, 0 };
    if (strcmp(var, "term") == 0 || !a) continue;
    if (a->type == MI_T_FORMULA || (a->type == MI_T_STRING && a->n == 1 && a->v.s[0] && strchr(a->v.s[0], '~'))) {
      mi_formula_t fo;
      if (mi_formula_parse(a->v.s[0], &fo, &err)) continue;
      if (fo.lhs) mi_expr_names(fo.lhs, &used);
      mi_expr_names(fo.rhs, &used);
    }
    else if (a->type == MI_T_STRING && a->n == 1 && a->v.s[0]) mi_names_add(&used, a->v.s[0]);
    if (mi_names_find(&used, v->v.s[0]) < 0) continue;
    mi_input_error("split", NULL, "`split` and `%s` both use the column %s, which has one value in each level of the split. %s", var, mi_name_list(v->v.s, 1),
                   strcmp(var, "strata") == 0
                   ? "`strata` makes one test of all the samples, compared within its blocks; `split` makes a separate test in each level (see ?mieco_split). Give one of them."
                   : "Give another column to one of them.");
  }
}

// (What is no table is validate_counts()'s to refuse.)
MI_NORET static void no_table (void) {
  mi_input_error("counts", NULL, "`counts` must be a valid numeric matrix, with at least one sample and one feature.");
}

// split_values()
static int split_values (const split_t *s, mi_factor_t *g) {
  const char  *input = s->spec->input, *ref = mi_text("`%s`", input);
  mi_samples_t xs;
  if (!mi_samples_read(s->f, mi_frame_value(s->f, input), input, s->margin, &xs)) {
    mi_table_t t;
    mi_table_read(mi_frame_value(s->f, input), &t);
    if (strcmp(input, "counts") == 0 && t.form == MI_TABLE_NONE) no_table();
    mi_input_error(input, NULL, "`%s` can't be split: it must hold values of the samples.", input);
  }
  const mi_node *v = mi_sample_values(s->f, "split", xs.labels, xs.n, ref);
  size_t k = 0;
  while (k < v->n && mi_is_missing(v, k)) k++;
  if (k == v->n) mi_input_error("split", NULL, "`split` has no values: all are missing (NA).");
  mi_factor_read(v, "split", g);
  int own  = g->names != NULL;
  g->names = xs.labels ? mi_strings(xs.labels, xs.n) : NULL;
  return own;
}


static void split_check_levels (int L, int n) {
  if (L >= 2 && L > n / 2.0)
    mi_input_error("split", NULL, "`split` has %d different values among %d samples, fewer than two samples each. Give a column of categories, "
                   "such as a body site (cut() makes them from numbers).", L, n);
}

// split_levels_table() of a function that draws: every level has a place.
static mi_node *levels_table (const mi_factor_t *g, const char *column) {
  int      L   = g->n_levels;
  mi_node *df  = mi_df_new(L), *size = mi_node_new(mi_result_pool(), MI_T_INTEGER, (size_t) L), *ok = mi_node_new(mi_result_pool(), MI_T_LOGICAL, (size_t) L);
  mi_factor_t each = *g;
  each.n     = L;
  each.names = NULL;
  each.code  = (int *) mi_alloc((size_t) L + 1, sizeof(int));
  each.ordered = 0;
  for (int k = 0; k < L; k++) { each.code[k] = k; ok->v.i[k] = 1; }
  for (int i = 0; i < g->n; i++) if (g->code[i] >= 0) size->v.i[g->code[i]]++;
  mi_df_add(df, "\001", mi_factor_node(&each));
  mi_df_add(df, "n_samples", size);
  mi_df_add(df, "tested",    ok);
  mi_df_add(df, "reason",    mi_node_new(mi_result_pool(), MI_T_STRING, (size_t) L));
  mi_node_attr(df, "names")->v.s[0] = mi_pool_string(mi_result_pool(), column);
  mi_df_built(df);
  return df;
}

void mi_split_samples (mi_frame_t *f, const char *const *vars, mi_split_samples_t *out) {

  static const mi_split_fn_t SPEC   = { "", "counts", "groups", NULL, NULL, NULL, NULL, 0, 0, NULL, NULL };
  static const char *const   INPUT[] = { "counts", NULL };
  split_t     s;
  mi_factor_t g;
  int         n_vars = 0;
  memset(&s, 0, sizeof(s));
  memset(out, 0, sizeof(*out));
  s.f    = f;
  s.spec = &SPEC;
  s.vars = words(SPEC.vars, NULL, NULL);
  split_check(&s);
  s.named = split_values(&s, &g);
  split_check_levels(g.n_levels, g.n);
  const mi_node   *v = mi_frame_value(f, "split"), *names = g.names;
  mi_data_t        d;
  mi_formula_err_t err;
  if (v->type == MI_T_STRING && v->n == 1 && v->v.s[0] && !mi_data_read(mi_frame_value(f, "data"), &d, &err) && d.node && mi_data_column(d.node, v->v.s[0])) out->by = v->v.s[0];

  // Those without a level are left out.
  int          n = g.n, lost = 0;
  char        *keep  = (char *) mi_alloc((size_t) n + 1, 1);
  const char **shown = (const char **) mi_alloc((size_t) n + 1, sizeof(char *)), *column = out->by ? out->by : "split";
  out->level = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  out->kept  = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  for (int i = 0; i < n; i++) {
    if ((keep[i] = g.code[i] >= 0) != 0) { out->level[out->m] = g.code[i]; out->kept[out->m++] = i; }
    else shown[lost++] = names ? (names->v.s[i] ? names->v.s[i] : "NA") : mi_text("%d", i + 1);
  }
  if (lost) {
    mi_node *dropped = mi_node_new(NULL, names ? MI_T_STRING : MI_T_INTEGER, (size_t) lost);
    for (int i = 0, k = 0; i < n; i++) if (!keep[i]) { if (names) dropped->v.s[k++] = names->v.s[i]; else dropped->v.i[k++] = i + 1; }
    while (vars[n_vars]) n_vars++;
    const char **with = (const char **) mi_alloc((size_t) n_vars + 2, sizeof(char *));
    memcpy(with, vars, (size_t) n_vars * sizeof(char *));
    with[n_vars]     = "split";
    with[n_vars + 1] = NULL;
    if (mi_sample_scan(f, INPUT, with, 0, &s.scan)) mi_sample_subset(f, &s.scan, keep);
    mi_na_dropped(dropped, shown, lost, n, out->by ? mi_text("`data` column '%s'", out->by) : "`split`", &column, 1);
  }
  out->n_levels = g.n_levels;
  out->levels   = g.levels;
  if (!s.named) g.names = NULL;   // (Then they are the last of its attributes.)
  mi_node *samples = mi_factor_node(&g);
  if (names && !s.named) mi_set(samples, "names", mi_result_node(names));
  out->info     = mi_list(4, "by", out->by ? mi_string(out->by) : NULL, "column", mi_string(column), "levels", levels_table(&g, column), "samples", samples);
}


//======================================================
// A level's own run (split_one()).
//======================================================
typedef struct { const char *fn; mi_node *args, *result; } level_call_t;

static void run_level_call (void *arg) {
  level_call_t *c = (level_call_t *) arg;
  c->result = mi_call(c->fn, c->args, mi_result_pool());
}

// The factors that the call uses, without the levels that the samples left
// don't have (split_droplevels()).
static const mi_node *drop_levels (const mi_node *x) {
  if (!x || !mi_node_inherits(x, "factor")) return x;
  const mi_node *lev = mi_node_attr(x, "levels");
  char *used = (char *) mi_alloc(lev->n + 1, 1);
  size_t all = 0;
  memset(used, 0, lev->n + 1);
  for (size_t i = 0; i < x->n; i++) if (x->v.i[i] >= 1 && (size_t) x->v.i[i] <= lev->n) used[x->v.i[i] - 1] = 1;
  for (size_t j = 0; j < lev->n; j++) all += used[j];
  if (all == lev->n) return x;
  mi_factor_t g;
  mi_factor_read(x, "split", &g);
  mi_node *out = mi_factor_node(&g);
  if (g.na_level >= 0) mi_node_attr(out, "levels")->v.s[g.na_level] = NULL;
  return out;
}

//--------------------------------------------------------
// The count table (R/split_da.r). A feature with no
// counts in any of a level's samples is left out of its
// run, and has a row that says so.
//--------------------------------------------------------

// The same values with attributes of their own.
static mi_node *shallow (const mi_node *x) {
  mi_node *out = mi_node_new(mi_result_pool(), MI_T_NULL, 0);
  *out = *x;
  out->n_attr = 0;
  for (int a = 0; a < x->n_attr; a++) mi_node_set_attr(mi_result_pool(), out, x->attr_name[a], x->attr[a]);
  return out;
}

// `x` with `names` for its features, its margin `k` (1 or 2).
static const mi_node *name_features (const mi_node *x, int k, mi_node *names) {
  mi_pool *pool = mi_result_pool();
  mi_node *out  = shallow(x), *dn = mi_node_new(pool, MI_T_LIST, 2);
  const char    *own = mi_node_attr(x, "dim") ? NULL : mi_node_inherits(x, "simple_triplet_matrix") ? "dimnames" : "Dimnames";
  const mi_node *was = own ? mi_node_get(x, own) : mi_node_attr(x, "dimnames");
  if (was && was->type == MI_T_LIST && was->n == 2) dn->v.list[2 - k] = mi_result_node(was->v.list[2 - k]);
  dn->v.list[k - 1] = names;
  if (own) {
    out->v.list = (mi_node **) mi_pool_alloc(pool, x->n + 1, sizeof(mi_node *));
    memcpy(out->v.list, x->v.list, x->n * sizeof(mi_node *));
  }
  if (!own) mi_node_set_attr(pool, out, "dimnames", dn);
  else {
    int has = 0;
    for (size_t j = 0; j < x->n; j++) if (strcmp(mi_data_name(x, (int) j), own) == 0) { out->v.list[j] = dn; has = 1; }
    if (!has) {   // (slam's, whose element `dimnames` need not be there.)
      const mi_node *was_names = mi_node_attr(x, "names");
      mi_node       *all = mi_node_new(pool, MI_T_STRING, x->n + 1);
      for (size_t j = 0; j < x->n; j++) all->v.s[j] = was_names->v.s[j];
      all->v.s[x->n]    = mi_pool_string(pool, own);
      out->v.list[x->n] = dn;
      out->n++;
      mi_node_set_attr(pool, out, "names", all);
    }
  }
  return out;
}

// split_name_features() and split_absent()
static void read_features (split_t *s) {
  mi_samples_t *xs = &s->scan.xs[0];
  int           k  = 3 - xs->margin;
  mi_table_t    t;
  mi_table_read(xs->x, &t);
  if (t.form == MI_TABLE_NONE) no_table();
  s->n_features = k == 1 ? t.n_rows : t.n_cols;
  const mi_node *names = mi_table_names(&t, k);
  if (!names) {
    mi_node *num = mi_node_new(mi_result_pool(), MI_T_STRING, (size_t) s->n_features);
    for (int j = 0; j < s->n_features; j++) num->v.s[j] = mi_pool_string(mi_result_pool(), mi_text("%d", j + 1));
    xs->x = name_features(xs->x, k, num);
    names = num;
  }
  s->features = names->v.s;

  // split_taxonomy()
  const mi_node *tax = mi_frame_value(s->f, "taxonomy");
  if (tax && tax->type != MI_T_NULL) {
    mi_taxonomy_t of;
    int D = s->n_features;
    mi_taxonomy_read(tax, mi_frame_value(s->f, "counts"), s->features, D, &of);
    mi_node *shape = mi_matrix(NULL, D, of.n_ranks, mi_result_node(names), mi_strings(of.ranks, of.n_ranks)), *own = mi_strings(of.name, D * of.n_ranks);
    mi_set(own, "dim",      mi_node_attr(shape, "dim"));
    mi_set(own, "dimnames", mi_node_attr(shape, "dimnames"));
    s->taxonomy = own;
  }

  int   L = s->before.n_levels, D = s->n_features, *g = (int *) mi_alloc((size_t) xs->n + 1, sizeof(int));
  int  *count = (int *) mi_alloc((size_t) D * (size_t) L + 1, sizeof(int));
  char *gone  = (char *) mi_alloc((size_t) D * (size_t) L + 1, 1);
  for (int i = 0; i < xs->n; i++) {
    g[i] = 0;
    while (strcmp(s->before.levels[g[i]], s->levels.levels[s->levels.code[i]]) != 0) g[i]++;
  }
  init_n_ptrs(10);
  ancombc_nonzero(mi_table_matrix(&t, xs->margin), g, L, count);
  free_all();
  for (size_t c = 0; c < (size_t) D * (size_t) L; c++) gone[c] = count[c] == 0;
  s->gone = gone;
}

// split_drop_features(): of the level's own table.
static void drop_features (const split_t *s, mi_frame_t *sub, int l) {
  const mi_samples_t *xs = &s->scan.xs[0];
  const mi_node      *x  = mi_frame_value(sub, s->spec->input);
  const char         *gone = s->gone + (size_t) l * (size_t) s->n_features;
  char *stay = (char *) mi_alloc((size_t) s->n_features + 1, 1);
  int   any  = 0;
  for (int j = 0; j < s->n_features; j++) { any |= gone[j]; stay[j] = !gone[j]; }
  if (any) {
    mi_samples_t t = { x, MI_S_TABLE, s->n_features, NULL, 3 - xs->margin, NULL };
    x = mi_samples_keep(&t, stay);
  }
  if (s->taxonomy) {
    mi_samples_t t = { s->taxonomy, MI_S_TABLE, s->n_features, NULL, 1, NULL };
    mi_frame_replace(sub, "taxonomy", any ? mi_samples_keep(&t, stay) : s->taxonomy);
  }
  mi_node *out = shallow(x);
  // Where its samples are: `margin` says so, but of a table that the binding
  // turned.
  mi_node_set_attr(mi_result_pool(), out, ".margin", mi_table_turned(xs->x) ? mi_int(xs->margin) : NULL);
  // What mieco did to the table, which taking some of it loses.
  const mi_node *info = mi_node_attr(xs->x, ".mieco");
  mi_node_set_attr(mi_result_pool(), out, ".mieco", mi_node_get(info, "kind") ? mi_result_node(info) : NULL);
  mi_frame_replace(sub, s->spec->input, out);
}

// split_flag_text(): what a method's own flag says, of a level.
static const char *flag_text (const char *flag) {
  static const char *const FLAGS[][2] = {
    { "Filtered: min_prevalence", "Filtered: in too few of this level's samples." },
    { "Filtered: min_abundance",  "Filtered: too few counts in this level." },
    { "Filtered: min_variance",   "Filtered: it varies too little in this level." },
    { "All values are the same",  "It has the same value in every sample of this level." },
    { "All linear values are the same",   "Its abundance is the same wherever it is present in this level." },
    { "All logistic values are the same", "It is present in every sample of this level, or in none." },
    { "Aliased: a combination of other design columns", "The model can't tell this variable from the others in this level." },
    { "The mixed model did not converge", "The model did not converge in this level." },
    { "zero",          "It is absent from every sample of this level." },
    { "separated",     "It is absent from one of the groups compared in this level, so the model has no finite estimate." },
    { "not converged", "The model did not converge in this level." },
    { "The model could not be fitted",    "The model could not be fitted in this level." },
    { "No data points have the baseline factor level", "It is absent from the reference group in this level." },
    { "contrasts can be applied only to factors with 2 or more levels", "It is present in one group only in this level." },
    { "glm.fit: algorithm did not converge", "The model did not converge in this level." },
    { "glm.fit: fitted probabilities numerically 0 or 1 occurred", "The model separates the samples with it from those without it completely." },
    { "grouping factors must have > 1 sampled level", "It is present in one subject only in this level." },
    { "number of levels of each grouping factor must be < number of observations", "It is present once per subject at most in this level." },
    { "Fitting error (NA p-value returned from fitting procedure)", "The model gave no p-value in this level." } };
  for (size_t k = 0; k < sizeof(FLAGS) / sizeof(FLAGS[0]); k++) if (strcmp(FLAGS[k][0], flag) == 0) return FLAGS[k][1];
  return mi_pool_string(mi_result_pool(), flag);
}

// split_da_reasons(): why a row has no p-value.
static mi_node *own_reasons (const mi_node *fit) {
  int            n   = mi_df_rows(fit);
  const mi_node *p   = mi_node_get(fit, "p_value"), *adj = mi_node_get(fit, "p_adjusted"), *feature = mi_node_get(fit, "feature");
  mi_node       *out = mi_node_new(mi_result_pool(), MI_T_STRING, (size_t) n);
  const mi_node *own = mi_node_get(fit, "reason"), *said[2] = { mi_node_get(fit, "flag_prevalence"), mi_node_get(fit, "flag") };
  if (own) {
    for (int i = 0; i < n; i++) if (own->v.s[i]) out->v.s[i] = flag_text(own->v.s[i]);
    return out;
  }
  if (!said[1]) said[1] = mi_node_get(fit, "flag_abundance");
  const char *untested = mi_node_get(fit, "combination") ? "Its best combination is every group, which has no test." : "It could not be tested in this level.";
  // (Attributes by feature, as the rows are: the last that holds, says why.)
  static const char *const FLAGS[][2] = { { "filtered", "Filtered: too few counts in this level." }, { "cooks_outlier", "It has an outlier (Cook's distance)." } };
  const mi_node *flag[2], *zero = mi_node_get(fit, "zero_comparison"), *tested = zero ? mi_node_attr(fit, "converged") : NULL, *stat = mi_node_get(fit, "statistic");
  int           *at[2], *row;
  if (tested) {   // rademu()'s: its features by its covariates.
    const mi_node *names = mi_node_attr(tested, "dimnames")->v.list[0];
    mi_match_names(feature->v.s, n, names->v.s, (int) names->n, &row);
  }
  for (int k = 0; k < 2; k++) if ((flag[k] = mi_node_attr(fit, FLAGS[k][0])) != NULL && flag[k]->type == MI_T_LOGICAL)
    mi_match_names(feature->v.s, n, mi_node_attr(flag[k], "names")->v.s, (int) flag[k]->n, &at[k]);
  else flag[k] = NULL;
  for (int i = 0; p && i < n; i++) {
    if (mi_is_missing(p, (size_t) i)) {
      out->v.s[i] = untested;
      for (int k = 0; k < 2; k++) if (said[k] && said[k]->v.s[i]) out->v.s[i] = flag_text(said[k]->v.s[i]);
      for (int k = 0; k < 2; k++) if (flag[k] && at[k][i] >= 0 && flag[k]->v.i[at[k][i]] == 1) out->v.s[i] = FLAGS[k][1];
      if (tested) {
        int D = (int) mi_node_attr(tested, "dimnames")->v.list[0]->n, K = n / D;
        if (zero->v.i[i] == 1) out->v.s[i] = "Neither of the groups compared has counts of it in this level.";
        if (mi_is_missing(stat, (size_t) i) && (row[i] < 0 || tested->v.i[i % K * D + row[i]] == MI_NA_INT)) out->v.s[i] = "Not among the tests asked for.";
      }
    }
    else if (adj && mi_is_missing(adj, (size_t) i)) out->v.s[i] = "Left out of the adjustment by independent filtering.";
  }
  return out;
}

// split_da_rows(): a level's table with a column `reason`, and the rows of the
// features that the level lacks after its own, as many for each as the first
// feature has (one for each coefficient). Of lefse()'s clades (`runs`, else
// NULL), those that other levels have, with their rank and name.
static const mi_node *with_absent (const split_t *s, const mi_node *fit, const run_t *runs) {

  int            n = mi_df_rows(fit), m = 0, *at, *once, n_one = 0;
  const mi_node *feature = mi_node_get(fit, "feature");
  split_t        clades;
  const mi_node *says[2] = { NULL, NULL };
  if (runs) {
    const char *const WORDS[] = { "feature", "rank", "clade" };
    mi_node *all[3] = { NULL, NULL, NULL };
    for (int k = 0; k < 3; k++) {
      size_t N = 0, o = 0;
      for (int l = 0; l < s->before.n_levels; l++) if (runs[l].fit) { all[0] = mi_node_get(runs[l].fit, WORDS[k]); N += all[0]->n; }
      mi_node *x = mi_node_new(mi_result_pool(), all[0]->type, N);
      for (int a = 0; a < all[0]->n_attr; a++) mi_node_set_attr(mi_result_pool(), x, all[0]->attr_name[a], all[0]->attr[a]);
      for (int l = 0; l < s->before.n_levels; l++) if (runs[l].fit) {
        const mi_node *y = mi_node_get(runs[l].fit, WORDS[k]);
        for (size_t i = 0; i < y->n; i++, o++) if (y->type == MI_T_STRING) x->v.s[o] = y->v.s[i]; else x->v.i[o] = y->v.i[i];
      }
      if (k) says[k - 1] = x; else { clades = *s; clades.features = x->v.s; clades.n_features = (int) N; s = &clades; }
      all[0] = x;
    }
  }
  mi_match_names(s->features, s->n_features, feature->v.s, n, &at);
  mi_match_names(s->features, s->n_features, s->features, s->n_features, &once);
  int *lost = (int *) mi_alloc((size_t) s->n_features + 1, sizeof(int)), *one = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  for (int j = 0; j < s->n_features; j++) {
    // (A name that is missing is one like any other.)
    int none = at[j] < 0, first = once[j] == j;
    if (!s->features[j]) {
      none = first = 1;
      for (int i = 0; i < n; i++) if (!feature->v.s[i]) none = 0;
      for (int i = 0; i < j; i++) if (!s->features[i]) first = 0;
    }
    if (none && first) lost[m++] = j;
  }
  for (int i = 0; i < n; i++) {
    const char *a = feature->v.s[i], *b = feature->v.s[0];
    if (a && b && strcmp(a, b) == 0) one[n_one++] = i;
  }

  int  add = m * n_one, *row = (int *) mi_alloc((size_t) (n + add) + 1, sizeof(int));
  for (int i = 0; i < n + add; i++) row[i] = i < n ? i : -1;
  mi_node *out = mi_df_new(n + add);
  for (size_t c = 0; c < fit->n; c++) {
    const char *nm  = mi_data_name(fit, (int) c);
    mi_node    *col = mi_take(fit->v.list[c], row, n + add);
    int by_feature = strcmp(nm, "feature") == 0, same = strcmp(nm, "covariate") == 0 || strcmp(nm, "term") == 0;
    const mi_node *tells = says[0] && strcmp(nm, "rank") == 0 ? says[0] : says[0] && strcmp(nm, "clade") == 0 ? says[1] : NULL;
    for (int i = 0; i < add && tells; i++) if (col->type == MI_T_STRING) col->v.s[n + i] = tells->v.s[lost[i / n_one]]; else col->v.i[n + i] = tells->v.i[lost[i / n_one]];
    for (int i = 0; i < add && (by_feature || same); i++)
      col->v.s[n + i] = by_feature ? mi_pool_string(mi_result_pool(), s->features[lost[i / n_one]]) : col->v.s[one[i % n_one]];
    mi_df_add(out, nm, col);
  }
  mi_node *reason = mi_take(own_reasons(fit), row, n + add);
  for (int i = n; i < n + add; i++) reason->v.s[i] = "Absent: 0 in every sample of this level.";
  mi_df_add(out, "reason", reason);
  return out;
}

// Some names, as mi_name_list() has them, but no more than `most`.
static const char *some_names (const char *const *s, int n, int most) {
  const char *all = "";
  for (int k = 0; k < n && k < most; k++) all = mi_text("%s%s'%s'", all, k ? ", " : "", s[k]);
  return n > most ? mi_text("%s, and %d more", all, n - most) : all;
}

// split_reference_warning(): the reference of a model's variable is its first
// group with samples in the level.
static void model_references (const split_t *s, const run_t *runs) {

  int             L = s->before.n_levels, n = 0;
  mi_names_t      vars = { NULL, 0, 0 };
  const mi_node **refs = (const mi_node **) mi_alloc((size_t) L + 1, sizeof(mi_node *));
  const char    **r = (const char **) mi_alloc((size_t) L + 1, sizeof(char *)), **at = (const char **) mi_alloc((size_t) L + 1, sizeof(char *));
  for (int l = 0; l < L; l++) {
    const mi_node *by = runs[l].fit ? mi_node_attr(runs[l].fit, "by") : NULL, *own = runs[l].fit ? mi_node_attr(runs[l].fit, "design") : NULL;
    n      += runs[l].fit != NULL;
    refs[l] = own ? mi_node_attr(own, "xlevels") : NULL;
    // (Tests of whole terms have no reference: da_ftests().)
    if (by && strcmp(mi_label(mi_node_attr(runs[l].fit, "method"), 0), "da_lm") == 0 && strcmp(by->v.s[0], "onedf") != 0) refs[l] = NULL;
    for (size_t k = 0; refs[l] && k < refs[l]->n; k++) mi_names_add(&vars, mi_data_name(refs[l], (int) k));
  }
  for (int v = 0; v < vars.n; v++) {
    mi_names_t kinds = { NULL, 0, 0 }, odd = kinds;
    int best = -1, most = 0, m = 0;
    for (int l = 0; l < L; l++) {
      const mi_node *lev = refs[l] ? mi_node_get(refs[l], vars.s[v]) : NULL;
      if ((r[l] = lev ? lev->v.s[0] : NULL) != NULL) mi_names_add(&kinds, r[l]);
    }
    for (int k = 0; k < kinds.n; k++) {
      int c = 0;
      for (int l = 0; l < L; l++) c += r[l] && strcmp(r[l], kinds.s[k]) == 0;
      if (c > most) { most = c; best = k; }
    }
    for (int l = 0; l < L; l++) if (r[l] && strcmp(r[l], kinds.s[best]) != 0) { at[m++] = s->before.levels[l]; mi_names_add(&odd, r[l]); }
    if (m)
      mi_warning("In %s of %s (%s), the coefficients of '%s' are differences from %s, as '%s' has no samples there: they are not the comparisons of the "
                 "other levels.", n > 1 ? mi_text("%d of the %d levels", m, n) : "the level", s->what, mi_name_list(at, m), vars.s[v],
                 mi_name_list(odd.s, odd.n), kinds.s[best]);
  }
}

// ... and two groups are compared that aren't the same in every level.
static void reference_warning (const split_t *s, const run_t *runs) {
  int L = s->before.n_levels;
  mi_names_t   kinds = { NULL, 0, 0 };
  const char **text  = (const char **) mi_alloc((size_t) L + 1, sizeof(char *));
  for (int l = 0; l < L; l++) {
    if (!runs[l].fit) { text[l] = NULL; continue; }
    const mi_node *ct = mi_node_attr(runs[l].fit, "design") ? NULL : mi_node_attr(runs[l].fit, "contrast");
    text[l] = !ct || ct->n != 2 ? "NA"
      : mi_text("'%s' with %s", ct->v.s[0], ct->v.s[1] ? mi_text("'%s'", ct->v.s[1]) : "all others");
    mi_names_add(&kinds, text[l]);
  }
  if (kinds.n < 2) return;
  const char  *all = "";
  const char **at  = (const char **) mi_alloc((size_t) L + 1, sizeof(char *));
  for (int k = 0; k < kinds.n; k++) {
    int n = 0;
    for (int l = 0; l < L; l++) if (text[l] && strcmp(text[l], kinds.s[k]) == 0) at[n++] = s->before.levels[l];
    all = mi_text("%s%s%s in %s", all, k ? "; " : "", kinds.s[k], some_names(at, n, 3));
  }
  mi_warning("The levels of %s compare different groups: %s. Give `contrast` to compare the same two in each.", s->what, all);
}


// split_own(): the level's own `ord`, and its samples' part of `counts`,
// matched to them by name, else by position.
static void follow_level (split_t *s, mi_frame_t *sub, const mi_node *fit, const char *keep) {
  const mi_node *counts = mi_frame_value(s->f, "counts"), *dn = mi_node_attr(fit, "dimnames"), *ids = dn ? dn->v.list[0] : NULL;
  mi_samples_t   t;
  mi_frame_replace(sub, s->spec->input, fit);
  if (!counts || counts->type == MI_T_NULL) return;
  if (!mi_samples_read(s->f, counts, "counts", 0, &t)) {
    mi_table_t tab;
    mi_table_read(counts, &tab);
    if (tab.form == MI_TABLE_NONE && !mi_node_attr(counts, "dim")) no_table();
    return;
  }
  char *mine = (char *) mi_alloc((size_t) t.n + 1, 1);
  int  *at, named = ids && ids->type == MI_T_STRING && t.labels && !mi_match_names(ids->v.s, (int) ids->n, t.labels, t.n, &at);
  if (named) {
    mi_match_names(t.labels, t.n, ids->v.s, (int) ids->n, &at);
    for (int i = 0; i < t.n; i++) mine[i] = at[i] >= 0;
  }
  else if (t.n == s->scan.n) memcpy(mine, keep, (size_t) t.n);
  if (named || t.n == s->scan.n) mi_frame_replace(sub, "counts", mi_samples_keep(&t, mine));
  if (!mi_table_turned(counts)) mi_frame_replace(sub, "margin", mi_int(t.margin));
}

static run_t run_level (split_t *s, const char *keep, int n, int level) {

  mi_frame_t sub = *s->f;
  mi_sample_subset(&sub, &s->scan, keep);
  if (s->source) follow_level(s, &sub, mi_node_get(mi_node_attr(s->source, "fits"), s->before.levels[level]), keep);
  // (Of a table that the binding turned, taking some loses where its samples are.)
  const mi_node *input = mi_frame_value(&sub, s->spec->input);
  if (s->scan.xs[0].kind == MI_S_TABLE && mi_table_turned(s->scan.xs[0].x) && !mi_node_attr(input, ".margin")) {
    mi_node *turned = shallow(input);
    mi_node_set_attr(mi_result_pool(), turned, ".margin", mi_int(s->scan.xs[0].margin));
    mi_frame_replace(&sub, s->spec->input, turned);
  }
  const mi_node *data = mi_frame_value(&sub, "data");
  if (data && mi_node_inherits(data, "data.frame"))
    for (size_t k = 0; k < data->n; k++)
      if (mi_names_find(&s->scan.columns, mi_data_name(data, (int) k)) >= 0) data->v.list[k] = (mi_node *) drop_levels(data->v.list[k]);
  for (int k = 0; k < s->scan.n_values; k++) mi_frame_replace(&sub, s->scan.value_of[k], drop_levels(mi_frame_value(&sub, s->scan.value_of[k])));

  if (s->gone) drop_features(s, &sub, level);

  mi_node *args = mi_node_new(NULL, MI_T_LIST, (size_t) s->n_given);
  for (int k = 0; k < s->n_given; k++) {
    const mi_node *v = mi_frame_value(&sub, s->given[k]);
    mi_node_set(NULL, args, (size_t) k, s->given[k], (mi_node *) v);
  }
  // (The variable that the caller gave names what it holds.)
  const mi_node *label = mi_node_attr(mi_frame_value(s->f, s->spec->input), ".label");
  if (label) {
    mi_node *x = mi_node_get(args, s->spec->input);
    if (!mi_node_attr(x, ".label")) mi_node_set_attr(mi_result_pool(), x, ".label", mi_result_node(label));
  }

  level_call_t c = { s->f->fn, args, NULL };
  mi_outcome_t o;
  run_t        r;
  memset(&r, 0, sizeof(r));
  r.status = mi_try(run_level_call, &c, &o);
  r.said   = o.said;
  r.n      = n;
  if (r.status == MI_OK) r.fit = c.result;
  else {
    r.error = o.error;
    // An error that isn't mieco's own is a warning too.
    if (r.status == MI_ERROR) {
      mi_said_t *w = (mi_said_t *) mi_alloc(1, sizeof(mi_said_t)), **last = &r.said;
      memset(w, 0, sizeof(*w));
      w->warning.text = o.error.text;
      while (*last) last = &(*last)->next;
      *last = w;
    }
  }
  return r;
}

static run_t no_run (const char *why, int n) {
  run_t r;
  memset(&r, 0, sizeof(r));
  r.status     = MI_INPUT_ERROR;
  r.error.text = why;
  r.n          = n;
  return r;
}


//======================================================
// What the runs said (split_signal(), split_stop()).
//======================================================
static const char *text_of (const mi_said_t *s) {
  const char *t = s->is_message ? s->message.text : s->warning.text;
  size_t      n = strlen(t);
  return n && t[n - 1] == '\n' ? mi_text("%.*s", (int) n - 1, t) : t;
}

static void split_signal (const split_t *s, const run_t *runs) {
  int L = s->before.n_levels, ok = 0;
  for (int l = 0; l < L; l++) ok |= runs[l].status == MI_OK;
  if (!ok) return;
  // Each different one once, with the levels that it came from.
  mi_names_t seen = { NULL, 0, 0 };
  for (int l = 0; l < L; l++) for (const mi_said_t *w = runs[l].said; w; w = w->next) {
    const char *key = mi_text("%d%s", w->is_message, text_of(w));
    int n = seen.n;
    mi_names_add(&seen, key);
    if (seen.n == n) continue;
    mi_names_t at = { NULL, 0, 0 };
    for (int j = l; j < L; j++) for (const mi_said_t *v = runs[j].said; v; v = v->next)
      if (strcmp(key, mi_text("%d%s", v->is_message, text_of(v))) == 0) mi_names_add(&at, s->before.levels[j]);
    const char *where = at.n == L && L > 1 ? mi_text("In every level of %s", s->what)
      : mi_text("In %s of %s (%s)", L > 1 ? mi_text("%d of the %d levels", at.n, L) : "the level", s->what, mi_name_list(at.s, at.n));
    const char *line = mi_text("%s: %s", where, text_of(w));
    if (w->is_message) {
      mi_message_t m = w->message;
      m.text    = line;
      m.relayed = 1;
      mi_message(&m);
    }
    else {
      mi_condition_t c = w->warning;
      c.text = line;
      if (c.cls) mi_warn(&c); else mi_warning("%s", line);
    }
  }
}

static void split_stop (const split_t *s, const run_t *runs) {
  mi_condition_t e = runs[0].error;
  int L = s->before.n_levels, same = 1;
  for (int l = 0; l < L; l++) same &= strcmp(runs[l].error.text, e.text) == 0;
  if (!same)
    e.text = mi_text("None of the %d levels of %s %s. In '%s': %s", L, s->what, s->method ? "could be tested" : "has a result", s->before.levels[0], e.text);
  if (runs[0].status == MI_ERROR) mi_error("%s", e.text);
  mi_raise(&e);
}


//======================================================
// The tables (split_table(), split_stack(),
// split_p_adjust(), split_why()).
//======================================================

// The part `part` of a level's result, or NULL (split_table()).
static const mi_node *part_of (split_t *s, const mi_node *fit, const char *part) {
  if (mi_node_inherits(fit, "data.frame")) {
    if (strcmp(part, s->spec->main) == 0) return fit;
    const mi_node *t = mi_node_attr(fit, part);
    if (!t && strcmp(part, "fit") == 0) t = mi_neutral_table(fit);
    if (t && strcmp(part, "optima") == 0) return mi_optima_table(t);
    if (!t || mi_node_inherits(t, "data.frame")) return t;   // (Pairs of samples aren't one yet.)
  }
  for (int k = 0; k < s->n_made; k++) if (s->made[k].fit == fit && strcmp(s->made[k].part, part) == 0) return s->made[k].tb;
  s->made[s->n_made].fit  = fit;
  s->made[s->n_made].part = part;
  const mi_node *tb = mi_result_table(fit, part);
  if (tb && !mi_df_rows(tb) && !mi_node_inherits(fit, "data.frame") && strcmp(part, s->spec->main) != 0) tb = NULL;   // (has_list_part())
  if (tb && s->extra && strcmp(part, s->spec->main) == 0 && !mi_node_get(tb, s->extra->add)) {   // Its own column, after the statistic.
    mi_node *out = mi_df_new(mi_df_rows(tb));
    for (size_t c = 0; c < tb->n; c++) {
      const char *nm = mi_data_name(tb, (int) c);
      mi_df_add(out, nm, tb->v.list[c]);
      if (strcmp(nm, "statistic") == 0) mi_df_add(out, s->extra->add, mi_node_get(fit, s->extra->of));
    }
    tb = out;
  }
  return s->made[s->n_made++].tb = tb;
}

// What else the row of SPLIT_FNS says of the levels' runs: an ordination of one
// sample, or without axes, shows nothing (`refuse`: split_no_axes()); and a test
// that returned a result with nothing in it, with a warning that says why,
// counts as one that failed (split_untestable()).
static void said_why (run_t *r, const char *why) {   // split_said_why()
  mi_said_t *kept = NULL, **last = &kept;
  for (mi_said_t *w = r->said; w; w = w->next) if (w->is_message) { *last = w; last = &w->next; } else why = w->warning.text;
  *last = NULL;
  *r = no_run(why, r->n);
  r->said = kept;
}
static int is_true (const mi_node *x) { return x && x->type == MI_T_LOGICAL && x->n == 1 && x->v.i[0] == 1; }
static int in_words_of (const char *words, const char *w) {
  const char *one;
  for (int k = 0; (one = mi_word(words, k)) != NULL; k++) if (strcmp(one, w) == 0) return 1;
  return 0;
}
static void judge (const split_t *s, run_t *r) {
  if (!r->fit) return;
  if (strcmp(s->spec->main, "scores") == 0) {
    const mi_node *dim = mi_node_attr(r->fit, "dim");
    if (mi_int_of(dim, 0) < 2)  *r = no_run("It has one sample, and an ordination needs at least two.", r->n);
    else if (!mi_int_of(dim, 1)) *r = no_run("Its samples don't differ, so the ordination has no axes.", r->n);
  }
  // split_empty()
  if (in_words_of(s->spec->more, "empty")) {
    const mi_node *tab = mi_node_inherits(r->fit, "data.frame") ? r->fit : mi_node_get(r->fit, s->spec->main);
    if (!mi_df_rows(tab)) said_why(r, "It has nothing to compute from.");
  }
  if (strcmp(s->spec->main, "test") == 0) {
    const mi_node *stat = mi_node_get(r->fit, "statistic"), *sizes = mi_node_get(r->fit, "class_n");
    if (!stat || !(mi_is_missing(stat, 0) || (sizes && sizes->n == 1))) return;
    said_why(r, "Its statistic is undefined.");
  }
}

static const mi_node *column_of (const mi_node *tb, const char *name) { return tb ? mi_node_get(tb, name) : NULL; }

// split_column(): the column's own name, or one that no table has.
static const char *split_column (split_t *s, const run_t *runs, const char *const *parts) {
  static const char *const TAKEN[] = { "reason", "p_adjusted", "n_samples", "tested", NULL };
  const char *nm = s->by ? s->by : "split";
  for (;;) {
    int taken = in_words(TAKEN, nm);
    for (int l = 0; l < s->before.n_levels; l++) for (int p = 0; parts[p]; p++)
      if (runs[l].fit && column_of(part_of(s, runs[l].fit, parts[p]), nm)) taken = 1;
    if (!taken) return nm;
    nm = mi_text("split_%s", nm);
  }
}

static mi_node *missing_like (const mi_node *x, int n) {
  int *at = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  for (int i = 0; i < n; i++) at[i] = -1;
  return mi_take(x, at, n);
}

// A factor of the levels, each `times[l]` times.
static mi_node *level_column (const mi_factor_t *g, const int *times) {
  mi_factor_t r = *g;
  r.n       = 0;
  r.ordered = 0;
  r.names   = NULL;
  for (int l = 0; l < g->n_levels; l++) r.n += times[l];
  r.code = (int *) mi_alloc((size_t) r.n + 1, sizeof(int));
  for (int l = 0, k = 0; l < g->n_levels; l++) for (int i = 0; i < times[l]; i++) r.code[k++] = l;
  return mi_factor_node(&r);
}

// split_stack(): one level's table under the other. A level that has no
// result has a row of missing values for each of the others' units. `tab`: by
// level, or NULL; a column `reason` of its own is that of its rows.
static mi_node *split_stack (const split_t *s, const mi_node *const *tab, const char *column, const char *const *why) {

  int L = s->before.n_levels;
  const mi_node *first = NULL;
  mi_names_t cols = { NULL, 0, 0 };
  for (int l = 0; l < L; l++) {
    if (tab[l] && !first) first = tab[l];
    for (size_t c = 0; tab[l] && c < tab[l]->n; c++) {
      const char *nm = mi_data_name(tab[l], (int) c);
      size_t len = strlen(nm);   // (What p-values of 0 are below is worked out again, over the levels.)
      if (strcmp(nm, "reason") != 0 && !(len >= 6 && strcmp(nm + len - 6, "_bound") == 0)) mi_names_add(&cols, nm);
    }
  }

  // The units: each combination that a level has of the columns that name them.
  const char *const *unit = words(s->spec->unit, NULL, NULL);
  int n_unit = 0, n_rows = 0;
  while (unit[n_unit]) n_unit++;
  for (int l = 0; l < L; l++) if (tab[l]) n_rows += mi_df_rows(tab[l]);
  const char ***label = (const char ***) mi_alloc((size_t) n_unit + 1, sizeof(char **));
  for (int u = 0; u < n_unit; u++) label[u] = (const char **) mi_alloc((size_t) n_rows + 1, sizeof(char *));
  const char **keys = (const char **) mi_alloc((size_t) n_rows + 1, sizeof(char *));
  int has_unit = 0, n_keys = 0, row = 0, *at;
  for (int u = 0; u < n_unit; u++) has_unit |= mi_names_find(&cols, unit[u]) >= 0;
  for (int l = 0; l < L && has_unit; l++) {
    int n = tab[l] ? mi_df_rows(tab[l]) : 0;
    for (int i = 0; i < n; i++) keys[row + i] = "";
    for (int u = 0; u < n_unit && n; u++) {
      const mi_node *c    = column_of(tab[l], unit[u]);
      const char   **text = c ? mi_labels(c) : NULL;
      for (int i = 0; i < n; i++) {
        label[u][row + i] = text ? text[i] : NULL;
        keys[row + i]     = mi_text("%s%s\r", keys[row + i], label[u][row + i] ? label[u][row + i] : "NA");
      }
    }
    row += n;
  }
  mi_match_names(keys, row, keys, row, &at);
  for (int i = 0; i < row; i++) if (at[i] == i) {
    for (int u = 0; u < n_unit; u++) label[u][n_keys] = label[u][i];
    n_keys++;
  }
  int blank = n_keys > 0 ? n_keys : 1;

  int *times = (int *) mi_alloc((size_t) L + 1, sizeof(int)), total = 0;
  for (int l = 0; l < L; l++) total += times[l] = why[l] ? blank : tab[l] ? mi_df_rows(tab[l]) : 0;

  mi_node *out = mi_df_new(total);
  mi_df_add(out, column, level_column(&s->before, times));
  const mi_node **pieces = (const mi_node **) mi_alloc((size_t) L + 1, sizeof(mi_node *));
  for (int c = 0; c <= cols.n; c++) {
    const char *nm = c < cols.n ? cols.s[c] : "reason";
    int         k  = 0;
    for (int l = 0; l < L; l++) {
      if (!times[l] && (total || k || !tab[l])) continue;   // (With no row at all, one table says what the columns are.)
      mi_node       *own = NULL;
      const mi_node *has = why[l] ? NULL : column_of(tab[l], nm);
      if (has) own = (mi_node *) has;
      else if (c == cols.n) {
        own = mi_node_new(mi_result_pool(), MI_T_STRING, (size_t) times[l]);
        for (int i = 0; i < times[l]; i++) own->v.s[i] = mi_pool_string(mi_result_pool(), why[l]);
      }
      else {
        int u = 0;
        while (u < n_unit && strcmp(unit[u], nm) != 0) u++;
        if (why[l] && u < n_unit && n_keys) own = mi_strings(label[u], n_keys);
        else own = why[l] && column_of(first, nm) ? missing_like(column_of(first, nm), times[l]) : missing_like(mi_flag(0), times[l]);
      }
      pieces[k++] = own;
    }
    // (rbind() of these alone: the frame's own stacking.)
    const mi_node **tabs = (const mi_node **) mi_alloc((size_t) k + 1, sizeof(mi_node *));
    for (int j = 0; j < k; j++) {
      mi_node *one = mi_df_new((int) pieces[j]->n);
      mi_df_add(one, nm, (mi_node *) pieces[j]);
      tabs[j] = one;
    }
    mi_df_add(out, nm, mi_df_stack(tabs, k)->v.list[0]);
  }
  if (!total) mi_df_built(out);   // (rbind() of tables without rows gives back the first.)
  return out;
}

// split_families(): each row's, by the first row of it. The rows of a family
// agree in the columns `family`, "metric,term" (or none: one family), or, "*",
// in all that aren't da_lm()'s own of a pair or mean (SPLIT_PAIR_COLUMNS).
static int *families (const mi_node *tb, const char *family) {
  static const char *const OWN[] = { "feature", "estimate", "se", "dof", "t", "z", "ci_lower", "ci_upper", "cohen_d", "p_value", "p_adjusted", "reject",
                                     "reason", NULL };
  int            n = mi_df_rows(tb), m = 0, *by, every = strcmp(family, "*") == 0;
  const char   **keys = (const char **) mi_alloc((size_t) n + 1, sizeof(char *)), *all = mi_text(",%s,", family);
  const char  ***cols = (const char ***) mi_alloc(tb->n + 1, sizeof(char **));
  for (size_t c = 0; c < tb->n; c++) {
    const char *nm = mi_data_name(tb, (int) c);
    // (The first column is the split's.)
    if (every ? c && !in_words(OWN, nm) : strstr(all, mi_text(",%s,", nm)) != NULL) cols[m++] = mi_labels(tb->v.list[c]);
  }
  for (int i = 0; i < n; i++) {
    keys[i] = "";
    for (int k = 0; k < m; k++) keys[i] = mi_text("%s%s\r", keys[i], cols[k][i] ? cols[k][i] : "NA");
  }
  mi_match_names(keys, n, keys, n, &by);
  return by;
}

// The attributes as `[<-` leaves a data frame's.
static void class_last (mi_node *tb) {
  mi_node *cls = mi_node_attr(tb, "class");
  mi_node_set_attr(mi_result_pool(), tb, "class", NULL);
  mi_node_set_attr(mi_result_pool(), tb, "class", cls);
}

// The first row of each row's test, where one of a level fills several, those of
// one `variable` (`repeats`); else NULL.
static const int *tests_of (const split_t *s, const mi_node *tb) { return more_has(s, "repeats") ? families(tb, mi_text("%s,variable", mi_data_name(tb, 0))) : NULL; }

// split_p_adjust(): `family`, the columns whose rows are adjusted together,
// "metric,term" (or none: all). `cols`: of the p-values, the adjusted ones and
// the decisions, which are made again by the function's `alpha`
// (split_reject()); NULL: these are the function's.
static void split_p_adjust (const split_t *s, mi_node *tb, const char *family, const mi_node *alpha, const char *const *cols) {

  const mi_node *p_col = column_of(tb, cols[0]), *own = column_of(tb, cols[1]);
  if (!p_col) return;
  int     n   = mi_df_rows(tb);
  double *p   = (double *) mi_alloc((size_t) n + 1, sizeof(double)), *adj = (double *) mi_alloc((size_t) n + 1, sizeof(double));
  const double *was = own ? mi_doubles(own) : NULL;
  memcpy(p, mi_doubles(p_col), (size_t) n * sizeof(double));

  if (strcmp(s->scope, "all") == 0) {
    for (int i = 0; i < n; i++) if (was && mi_isnan(was[i])) p[i] = MI_NA_REAL;
    const int *test = tests_of(s, tb);
    if (!test) mi_adjust_by(p, families(tb, family), n, s->method, adj);
    else {   // Once for each test.
      int    *by = families(tb, family), m = 0, *at = (int *) mi_alloc((size_t) n + 1, sizeof(int));
      double *q  = (double *) mi_alloc(2 * (size_t) n + 1, sizeof(double));
      int    *of = (int *) mi_alloc((size_t) n + 1, sizeof(int));
      for (int i = 0; i < n; i++) if (test[i] == i) { q[m] = p[i]; of[m] = by[i]; at[i] = m++; }
      mi_adjust_by(q, of, m, s->method, q + n);
      for (int i = 0; i < n; i++) adj[i] = q[n + at[test[i]]];
    }
    for (int i = 0; i < n; i++) if (was && mi_isnan(p[i])) adj[i] = was[i];
    const mi_node *reject = cols[2] ? column_of(tb, cols[2]) : NULL, *was_no = cols[2] ? column_of(tb, "reject") : NULL;
    if (reject && alpha) {
      mi_node *again = mi_node_new(mi_result_pool(), MI_T_LOGICAL, (size_t) n);
      // (DA_REJECTS_BELOW: those that reject below `alpha`, not at it.)
      int below = strncmp(s->f->fn, "deseq2", 6) == 0 || strcmp(s->f->fn, "corncob") == 0;
      for (int i = 0; i < n; i++) again->v.i[i] = was_no->v.i[i] == MI_NA_INT ? MI_NA_INT : below ? adj[i] < alpha->v.d[0] : adj[i] <= alpha->v.d[0];
      mi_df_add(tb, cols[2], again);
    }
  }
  else memcpy(adj, was ? was : p, (size_t) n * sizeof(double));

  mi_node *col = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) n);
  if (n) memcpy(col->v.d, adj, (size_t) n * sizeof(double));
  if (own) {
    mi_df_add(tb, cols[1], col);
    class_last(tb);
    return;
  }

  // After the p-values. (cbind() makes the table anew.)
  mi_df_built(tb);
  mi_node *names = mi_node_attr(tb, "names");
  size_t   at    = 0;
  mi_df_add(tb, cols[1], col);
  while (strcmp(names->v.s[at], cols[0]) != 0) at++;
  for (size_t k = tb->n - 1; k > at + 1; k--) {
    mi_node    *c  = tb->v.list[k];
    const char *nm = names->v.s[k];
    tb->v.list[k] = tb->v.list[k - 1]; names->v.s[k] = names->v.s[k - 1];
    tb->v.list[k - 1] = c;             names->v.s[k - 1] = nm;
  }
}

// split_reject(): decisions from the adjusted p-values `adj`, by row: NA in a
// level that wasn't tested, or that lacks the feature.
static mi_node *decisions (const mi_node *tb, const double *adj, double alpha) {
  const mi_node *was = column_of(tb, "reject");
  mi_node       *yes = mi_node_new(mi_result_pool(), MI_T_LOGICAL, was->n);
  for (size_t i = 0; i < was->n; i++) yes->v.i[i] = was->v.i[i] == MI_NA_INT ? MI_NA_INT : adj[i] <= alpha;
  return yes;
}

// split_decide_maaslin3(): its abundance and prevalence models' p-values are one
// family, over the levels too; `reject` is TRUE for either, or for the joint test.
static void decide_maaslin3 (const split_t *s, mi_node *tb, double alpha) {
  static const char *const P[] = { "p_abundance", "p_prevalence" }, *const Q[] = { "q_abundance", "q_prevalence" }, *const F[] = { "flag_abundance", "flag_prevalence" },
                          *const R[] = { "reject_abundance", "reject_prevalence" };
  int      n = mi_df_rows(tb), *by = (int *) mi_alloc(2 * (size_t) n + 1, sizeof(int));
  double  *p = (double *) mi_alloc(2 * (size_t) n + 1, sizeof(double)), *q = (double *) mi_alloc(2 * (size_t) n + 1, sizeof(double));
  mi_node *all = decisions(tb, column_of(tb, "p_adjusted")->v.d, alpha), *one[2];
  // (Those with an error had no part in the adjustment, and have no `q_`.)
  for (int k = 0; k < 2; k++) for (int i = 0; i < n; i++) {
    by[k * n + i] = 0;
    p[k * n + i]  = mi_isnan(column_of(tb, Q[k])->v.d[i]) ? MI_NA_REAL : column_of(tb, P[k])->v.d[i];
  }
  mi_adjust_by(p, by, 2 * n, s->method, q);
  for (int k = 0; k < 2; k++) {
    mi_node *col = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) n);
    for (int i = 0; i < n; i++) col->v.d[i] = mi_isnan(p[k * n + i]) ? column_of(tb, Q[k])->v.d[i] : q[k * n + i];
    mi_df_add(tb, Q[k], col);
    one[k] = decisions(tb, col->v.d, alpha);
    for (int i = 0; i < n; i++) {
      const char *flag = column_of(tb, F[k])->v.s[i];
      if (flag && !(k && strncmp(flag, "<4 average observations", 23) == 0)) one[k]->v.i[i] = 0;
      if (one[k]->v.i[i] == 1) all->v.i[i] = 1;
      else if (one[k]->v.i[i] == MI_NA_INT && all->v.i[i] == 0) all->v.i[i] = MI_NA_INT; // # nocov: all three are of one row
    }
  }
  mi_df_add(tb, "reject", all);
  for (int k = 0; k < 2; k++) mi_df_add(tb, R[k], one[k]);
}

// split_decide_dirmult_ttest(): the interval must exclude 0 too.
static void decide_dirmult_ttest (mi_node *tb, double alpha) {
  mi_node      *all = decisions(tb, column_of(tb, "p_adjusted")->v.d, alpha);
  const double *lo = column_of(tb, "ci_lower")->v.d, *hi = column_of(tb, "ci_upper")->v.d;
  for (size_t i = 0; i < all->n; i++) if (all->v.i[i] == 1 && !((lo[i] > 0 && hi[i] > 0) || (lo[i] < 0 && hi[i] < 0))) all->v.i[i] = 0;
  mi_df_add(tb, "reject", all);
}

// split_decide_ancombc(): with the sensitivity analysis, a decision is robust when
// it is the same with each pseudocount, whose p-values are adjusted over the
// levels as the main fit's are.
static void decide_ancombc (const split_t *s, mi_node *tb, const run_t *runs, double alpha) {
  int      n = mi_df_rows(tb), L = s->before.n_levels, first = 0, *by = families(tb, "covariate");
  mi_node *all = decisions(tb, column_of(tb, "p_adjusted")->v.d, alpha), *passed = mi_node_new(mi_result_pool(), MI_T_LOGICAL, (size_t) n), *robust;
  double  *p = (double *) mi_alloc((size_t) n + 1, sizeof(double)), *q = (double *) mi_alloc((size_t) n + 1, sizeof(double));
  mi_df_add(tb, "reject", all);
  if (!column_of(tb, "passed_ss")) return;
  while (!runs[first].fit) first++;
  size_t n_fits = mi_node_get(mi_node_attr(runs[first].fit, "sensitivity"), "fits")->n;
  for (int i = 0; i < n; i++) passed->v.i[i] = 1;
  for (size_t k = 0; k < n_fits; k++) {
    int *level = tb->v.list[0]->v.i;
    for (int l = 0, i = 0; l < L; l++) {
      const mi_node *own = runs[l].fit ? mi_node_get(mi_node_get(mi_node_attr(runs[l].fit, "sensitivity"), "fits")->v.list[k], "p_value") : NULL;
      for (size_t j = 0; i < n && level[i] == l + 1; i++, j++) p[i] = own && j < own->n ? own->v.d[j] : MI_NA_REAL;
    }
    mi_adjust_by(p, by, n, s->method, q);
    const mi_node *now = decisions(tb, q, alpha);
    for (int i = 0; i < n; i++) if (passed->v.i[i]) passed->v.i[i] = all->v.i[i] == MI_NA_INT ? MI_NA_INT : now->v.i[i] == all->v.i[i];
  }
  robust = mi_node_new(mi_result_pool(), MI_T_LOGICAL, (size_t) n);
  for (int i = 0; i < n; i++) robust->v.i[i] = all->v.i[i] == MI_NA_INT ? MI_NA_INT : all->v.i[i] && passed->v.i[i];
  mi_df_add(tb, "passed_ss",     passed);
  mi_df_add(tb, "reject_robust", robust);
}

// split_bias_counts(): ancombc2()'s `bias_counts`, another table of the same
// samples: found by name in each level, so both need the samples' names.
static void bias_names (const split_t *s) {
  const mi_node *b = mi_frame_value(s->f, "bias_counts"), *dn, *dim = mi_node_attr(b, "dim");
  if (!b || b->type == MI_T_NULL) return;
  mi_table_t t;
  mi_table_read(b, &t);
  int ok = s->scan.labels && (!(dim ? dim->n == 2 : b->type == MI_T_LIST && mi_node_attr(b, "class") && t.form != MI_TABLE_NONE) || mi_node_attr(b, ".object")), *at;
  if (s->scan.labels && !ok && (dn = t.dimnames) != NULL) for (int m = 0; m < 2 && !ok; m++) {
    const mi_node *names = dn->v.list[m];
    ok = names->type == MI_T_STRING && mi_match_names(s->scan.labels, s->scan.n, names->v.s, (int) names->n, &at) < s->scan.n;
  }
  if (!ok) mi_input_error("bias_counts", NULL, "With `split`, `counts` and `bias_counts` must both have sample names.");
}

// split_floor_warning(): with too few draws behind each p-value, none above 0
// can be small enough once adjusted over the levels. `most`: the tests of the
// largest family.
static void floor_warning (const split_t *s, const mi_node *fit, int most) {
  const char    *arg    = mi_word(s->spec->draws, 0);
  const mi_node *n_perm = mi_node_inherits(fit, "data.frame") || fit->type != MI_T_LIST ? mi_node_attr(fit, "n_perm") : mi_node_get(fit, "n_perm");
  int            perm   = strcmp(arg, "permutations") == 0;
  double         B, low;
  if (!n_perm && fit->type == MI_T_LIST) n_perm = mi_node_get(mi_node_get(fit, "test"), "n_perm");
  if (!s->scope || strcmp(s->scope, "all") != 0 || (strcmp(s->method, "holm") != 0 && strcmp(s->method, "bonferroni") != 0) ||
      !mi_one_number(mi_frame_value(s->f, arg), &B) || (perm && (!n_perm || !(mi_int_of(n_perm, 0) > 0)))) return;
  low = 1 / (B + perm);
  if (most * low <= 0.05 * (1 + 1e-9)) return;
  mi_warning("With %s %s, p-values are known to %s at best: adjusted over %d tests, none %sis below 0.05. Give at least `%s = %.0f`, or "
             "`split_adjust = \"level\"`.", mi_as_character(B), s->spec->draws + strlen(arg) + 1, mi_format(mi_fprec(low, 2)), most,
             perm ? "" : "above 0 ", arg, ceil(most / 0.05 - 1e-9) - perm);
}

// split_facts(): what each argument is called (`labels`), and the variables of
// one value among the samples `keep` marks (`same`).
static const char *split_reason (const split_t *s, const run_t *run, const char *keep) {

  static const struct { const char *arg, *words; } WORDS[] = {
    { "counts", "the table" }, { "x", "its values" }, { "dm", "its distances" }, { "ord", "its ordination" }, { "data", "the metadata" },
    { "formula", "the model" }, { "groups", "the groups" }, { "term", "the groups" }, { "treatment", "the groups" }, { "y", "the variable" },
    { "given", "the variable adjusted for" }, { "target", "the second configuration" }, { "space", "the positions" },
    { "subjects", "the subjects" }, { "states", "the time points" }, { "strata", "the strata" }, { "plots", "the plots" },
    { "sources", "the sources" }, { "depth", "the rarefaction depth" } };
  enum { N = sizeof(WORDS) / sizeof(WORDS[0]) };

  const mi_scan_t *sc = &s->scan;
  mi_node *labels = mi_node_new(NULL, MI_T_STRING, N), *names = mi_node_new(NULL, MI_T_STRING, N);
  for (int k = 0; k < N; k++) { labels->v.s[k] = WORDS[k].words; names->v.s[k] = WORDS[k].arg; }
  mi_node_set_attr(NULL, labels, "names", names);

  mi_names_t  vars = { NULL, 0, 0 };
  const char *value[2 * MI_MAX_VARS + 64];
  int         n = 0;
  for (int i = 0; i < sc->n; i++) n += keep[i] != 0;

  // (The arguments, then the columns, but the split's own.)
  int n_args = 0;
  while (s->vars[n_args]) n_args++;
  for (int k = 0; k < n_args + sc->columns.n; k++) {
    const mi_node *v = NULL;
    const char    *label = NULL;
    const int     *rows  = NULL;
    if (k < n_args) {
      const mi_node *a = mi_frame_value(s->f, s->vars[k]);
      int at = 0;
      while (at < N && strcmp(WORDS[at].arg, s->vars[k]) != 0) at++;
      if (at < N && a && a->type == MI_T_STRING && a->n == 1 && a->v.s[0] && mi_names_find(&sc->columns, a->v.s[0]) >= 0)
        labels->v.s[at] = mi_text("'%s'", a->v.s[0]);
      for (int j = 0; j < sc->n_values; j++) if (strcmp(sc->value_of[j], s->vars[k]) == 0) v = sc->value[j];
      label = at < N ? labels->v.s[at] : s->vars[k];
    }
    else {
      const char *col = sc->columns.s[k - n_args];
      if (s->by && strcmp(col, s->by) == 0) continue;
      v     = mi_data_column(sc->data.node, col);
      rows  = sc->rows;
      label = mi_text("'%s'", col);
    }
    if (!v || vars.n >= (int) (sizeof(value) / sizeof(value[0]))) continue;
    // Its one value.
    const char **text = mi_labels(v), *one = NULL;
    int several = 0;
    double d = 0;
    for (int i = 0; i < sc->n && !several; i++) if (keep[i]) {
      size_t at = (size_t) (rows ? rows[i] : i);
      if (at >= v->n || mi_is_missing(v, at)) continue;
      if (mi_is_numeric(v)) {
        double x = v->type == MI_T_DOUBLE ? v->v.d[at] : v->v.i[at];
        several = one && x != d;
        d       = x;
        one     = mi_format(x);
      }
      else {
        const char *x = text[at] ? text[at] : "NA";   // (A factor's level NA.)
        several = one && strcmp(one, x) != 0;
        one     = x;
      }
    }
    if (several || !one) continue;
    mi_names_add(&vars, label);
    value[mi_names_find(&vars, label)] = mi_is_numeric(v) ? one : mi_text("'%s'", one);
  }
  mi_node *same = mi_node_wrap(NULL, MI_T_STRING, value, (size_t) vars.n);
  mi_node_set_attr(NULL, same, "names", mi_node_wrap(NULL, MI_T_STRING, vars.s, (size_t) vars.n));
  return mi_split_why(run->error.text, labels, same, n);
}


//======================================================
// split_run()
//======================================================

// split_orders(): the values, in order, of each categorical variable.
static mi_node *split_orders (const mi_scan_t *sc) {
  int      n = 0, most = sc->columns.n + sc->n_values;
  mi_node **lev = (mi_node **) mi_alloc((size_t) most + 1, sizeof(mi_node *));
  for (int k = 0; k < most; k++) {
    const char    *name = k < sc->columns.n ? sc->columns.s[k] : sc->value_of[k - sc->columns.n];
    const mi_node *v    = k < sc->columns.n ? mi_take(mi_data_column(sc->data.node, name), sc->rows, sc->n) : sc->value[k - sc->columns.n];
    // Numbers are no groups.
    if (!mi_node_inherits(v, "factor") && v->type != MI_T_STRING && v->type != MI_T_LOGICAL) continue;
    mi_factor_t g;
    mi_factor_read(v, name, &g);
    int missing = 0;
    for (int i = 0; i < g.n; i++) missing |= g.code[i] < 0;
    if (g.n_levels + missing > 100) continue;
    mi_node *l = mi_strings(g.levels, g.n_levels);
    if (g.na_level >= 0) l->v.s[g.na_level] = NULL;
    int j = 0;
    while (j < n && !mi_node_identical(lev[j], l)) j++;
    if (j == n) lev[n++] = l;
  }
  mi_node *out = mi_node_new(mi_result_pool(), MI_T_LIST, (size_t) n);
  for (int k = 0; k < n; k++) out->v.list[k] = lev[k];
  return out;
}

// Some columns of a data frame or a matrix.
static mi_node *take_columns (const mi_node *x, const int *at, int m) {
  const mi_node *dim = mi_node_attr(x, "dim"), *dn = mi_node_attr(x, "dimnames");
  mi_node       *out;
  if (!dim) {
    out = mi_node_new(NULL, MI_T_LIST, (size_t) m);
    for (int j = 0; j < m; j++) out->v.list[j] = x->v.list[at[j]];
    for (int a = 0; a < x->n_attr; a++) mi_node_set_attr(NULL, out, x->attr_name[a], strcmp(x->attr_name[a], "names") == 0 ? mi_take(x->attr[a], at, m) : x->attr[a]);
    return out;
  }
  int     n = mi_int_of(dim, 0), dims[2] = { n, m }, *cell = (int *) mi_alloc((size_t) n * (size_t) m + 1, sizeof(int));
  mi_node bare = *x, *names = mi_node_new(NULL, MI_T_LIST, 2);
  bare.n_attr = 0;
  for (int j = 0; j < m; j++) for (int i = 0; i < n; i++) cell[i + (size_t) j * (size_t) n] = i + at[j] * n;
  out = mi_take(&bare, cell, n * m);
  names->v.list[0] = dn->v.list[0];
  names->v.list[1] = mi_take(dn->v.list[1], at, m);
  mi_node_set_attr(NULL, out, "dim", mi_ints(dims, 2));
  mi_node_set_attr(NULL, out, "dimnames", names);
  return out;
}

// split_follow(): the levels and the samples of `x`, a split result, which the
// function goes through (split_run()'s `follows`).
static void follow (split_t *s, const mi_node *x) {
  const mi_node *info = mi_node_attr(x, "split");
  if (!info || info->type != MI_T_LIST) mi_input_error("x", NULL, "`x` has lost its `split` attribute: use the result as returned.");
  const mi_node *own = mi_node_get(info, "samples"), *lev = mi_node_get(info, "levels")->v.list[0], *by = mi_node_get(info, "by"), *names = mi_node_attr(own, "names");
  s->source = x;
  mi_factor_read(own, "split", &s->before);
  int *at;
  const char **all = mi_labels(lev);
  mi_match_names(s->before.levels, s->before.n_levels, all, (int) lev->n, &at);
  for (int i = 0; i < s->before.n; i++) if (s->before.code[i] >= 0) s->before.code[i] = at[s->before.code[i]];
  s->before.names    = names;
  s->before.n_levels = (int) lev->n;
  s->before.levels   = all;
  s->levels          = s->before;
  if (by && by->type == MI_T_STRING) s->by = by->v.s[0];

  // The input as a table with a row per sample, by which the others are matched.
  int n = s->before.n;
  mi_node *rows = mi_matrix(NULL, n, 1, names, NULL);
  s->scan.n           = n;
  s->scan.labels      = names ? names->v.s : NULL;
  s->scan.n_inputs    = 1;
  s->scan.input[0]    = s->spec->input;
  s->scan.n_values    = 1;
  s->scan.value_of    = (const char **)    mi_alloc(1, sizeof(char *));
  s->scan.value       = (const mi_node **) mi_alloc(1, sizeof(mi_node *));
  s->scan.value_of[0] = "split";
  s->scan.value[0]    = own;
  mi_samples_read(s->f, rows, "ord", 0, &s->scan.xs[0]);
  if (!mi_word(s->spec->vars, 0)) return;

  // `data` without the split's column, and what the call uses of it.
  const mi_node *data = mi_frame_value(s->f, "data"), *names_of;
  if (data && s->by && (names_of = mi_node_attr(data, "dimnames") ? mi_node_attr(data, "dimnames")->v.list[1] : mi_node_attr(data, "names")) != NULL &&
      names_of->type == MI_T_STRING) {
    int *own_cols = (int *) mi_alloc(names_of->n + 1, sizeof(int)), m = 0;
    for (size_t j = 0; j < names_of->n; j++) if (!names_of->v.s[j] || strcmp(names_of->v.s[j], s->by) != 0) own_cols[m++] = (int) j;
    if (m < (int) names_of->n) mi_frame_replace(s->f, "data", take_columns(data, own_cols, m));
  }
  static const mi_arg_t ARGS[] = { MI_ARG("x"), MI_ARG("data"), MI_ARG("strata"), MI_ARG("split"), MI_ARGS_END };
  const char *const     inputs[] = { s->spec->input, NULL };
  mi_arg_t             *table = (mi_arg_t *) mi_alloc(5, sizeof(mi_arg_t));
  mi_frame_t            f = *s->f;
  mi_scan_t             scan;
  memcpy(table, ARGS, sizeof(ARGS));
  table[0].name = s->spec->input;
  f.table = table; f.n_args = 4;
  f.value[0] = rows; f.value[1] = mi_frame_value(s->f, "data"); f.value[2] = mi_frame_value(s->f, "strata"); f.value[3] = own;
  mi_sample_values(&f, "split", s->scan.labels, n, mi_text("`%s`", s->spec->input));   // (For the error of a `data` that lacks some.)
  if (mi_sample_scan(&f, inputs, s->with, 0, &scan)) s->scan = scan;
}

mi_node *mi_split_run (mi_frame_t *f) {

  split_t s;
  memset(&s, 0, sizeof(s));
  s.f = f;
  for (int k = 0; MI_SPLIT_FNS[k].fn; k++) if (strcmp(MI_SPLIT_FNS[k].fn, f->fn) == 0) s.spec = &MI_SPLIT_FNS[k];
  // (Functions whose result is a data frame, their own table.)
  static const char *const MAIN[] = { "tests", "power", "scores", "test", "arrows", "classes", "fits", "pairs", "features", "groups", "curves", "size",
                                      "samples", "differences", "means", "variables", "proportions", "importance", "value", NULL };
  // (What of the rest of its row is known here; `more` is a row of EXTRAS.)
  static const char *const DECIDES[] = { "maaslin3", "ancombc", "ancombc2", "dirmult_ttest", NULL };
  static const char *const MORE[] = { "refuse", "makes", "follows", "rows", "own", "adjusts", "floor", "columns", "input", "empty", "alone", "na_ok", "table_x", "repeats", "whole", NULL };
  int known = s.spec && in_words(MAIN, s.spec->main);
  for (int k = 0; EXTRAS[k].fn; k++) if (strcmp(EXTRAS[k].fn, f->fn) == 0) s.extra = &EXTRAS[k];
  for (int k = 0; known && mi_word(s.spec->more, k); k++) {
    const char *w = mi_word(s.spec->more, k);
    known = in_words(MORE, w) || (strcmp(w, "more") == 0 && s.extra) || (strcmp(w, "decide") == 0 && in_words(DECIDES, f->fn));   // (Or a rule of its own, below.)
  }
  if (!known)
    mi_not_native("split", "mieco's core can't split `%s()` yet: run it on the samples of each level, or use R's mieco.", f->fn);
  // An input that depends on the call: `x`, which can name a column of `data`, whose
  // rows are then the samples (split_x_input()); and of assembly_processes(), its
  // table or, without one, the results given.
  mi_split_fn_t row = *s.spec;
  s.spec = &row;
  if (!row.input && mi_frame_value(f, "beta_nti")) row.input = mi_frame_value(f, "counts")->type == MI_T_NULL && mi_frame_value(f, "beta_nti")->type != MI_T_NULL ? "beta_nti" : "counts";
  else if (!row.input) {
    const mi_node *v = mi_frame_value(f, "x"), *data = mi_frame_value(f, "data");
    row.input = v && v->type == MI_T_STRING && v->n == 1 && data->type != MI_T_NULL ? "data" : "x";
  }
  const char    *input = s.spec->input;
  const mi_node *x     = mi_frame_value(f, input), *split = mi_frame_value(f, "split");
  // (R's binding has evaluated a formula's left side, if anyone can.)
  mi_formula_t     two;
  mi_formula_err_t err;
  if (x && x->type == MI_T_FORMULA && (strcmp(input, "x") == 0 ||
      (strcmp(input, "dm") == 0 && strcmp(s.spec->main, "scores") != 0 && !mi_formula_parse(x->v.s[0], &two, &err) && two.lhs)))
    mi_not_native(input, "`%s` is a formula, whose variables only R can look up: give the values themselves.", input);

  if (strcmp(f->fn, "ancom") == 0) s.own = "ANCOM counts, for each feature, its rejected log ratios (W)";
  if (s.spec->tables || s.own) {
    const mi_node *one = mi_frame_value(f, "progressive");
    if (one && !(one->type == MI_T_LOGICAL && one->n == 1 && one->v.i[0] == 0)) s.own = "each class is adjusted with the nearer classes of its level (`progressive = TRUE`)";
    s.scope  = split_scope(mi_frame_value(f, "split_adjust"), s.own, f->fn);
    s.method = one ? dt_one_of(f, "p_adjust", "holm hochberg hommel bonferroni BH BY fdr none sidak", " (see stats::p.adjust())") : mi_pairwise_method(f, 1, 1);
  }

  // The levels; the samples with a missing value left out. (One value for all
  // the samples isn't a per-sample argument.)
  const char *vars = "";
  for (int k = 0; mi_word(s.spec->vars, k); k++) {
    const mi_node *v = mi_frame_value(f, mi_word(s.spec->vars, k));
    if (!(v && mi_is_numeric(v) && v->n == 1)) vars = mi_text("%s%s%s", vars, *vars ? " " : "", mi_word(s.spec->vars, k));
  }
  s.vars = words(s.spec->vars, NULL, input);
  s.with = words(vars, "split", input);
  const char *const inputs[] = { input, NULL }, *const alone[] = { "split", NULL };
  const char *kept = NULL;
  double      side;
  // (An `x` that is a table may have its samples in columns.)
  if (more_has(&s, "table_x") && strcmp(input, "x") == 0 && !(mi_is_atomic(x) && !mi_node_attr(x, "dim")) && mi_one_number(mi_frame_value(f, "margin"), &side)) s.margin = (int) side;
  int         read = 1;
  if (split) {
    split_check(&s);
    const mi_node *tax = mi_frame_value(f, "taxonomy");
    if (s.spec->absent && tax && tax->type == MI_T_LOGICAL && tax->n == 1 && tax->v.i[0] == 1) {
      mi_taxonomy_t of;   // (An object without one says so before all else.)
      mi_taxonomy_read(tax, x, NULL, 0, &of);
    }
    s.named = split_values(&s, &s.before);
    kept    = mi_na_rule(f, inputs, more_has(&s, "na_ok") ? alone : s.with, s.margin);   // (These may all be missing.)
    read    = mi_sample_scan(f, inputs, s.with, s.margin, &s.scan);
    split_values(&s, &s.levels);
  }
  else { split_check(&s); follow(&s, x); }
  int L = s.before.n_levels;

  // The arguments to pass on: those given.
  const mi_node *pw = mi_frame_value(f, "pairwise");
  int pairs = is_true(pw);
  for (int a = 0; a < f->n_args; a++) {
    const char *nm = f->table[a].name;
    if (!f->given[a] || strcmp(nm, "split") == 0 || strcmp(nm, "split_adjust") == 0) continue;
    if (strcmp(nm, "p_adjust") == 0 && !s.spec->p_always && !pairs) continue;
    if (strcmp(nm, "data") == 0 && in_words_of(s.spec->more, "alone") && !is_true(mi_frame_value(f, "incidence"))) continue;
    s.given[s.n_given++] = nm;
  }

  // What can't be read by sample is the function's to refuse (split_unread()).
  if (!read) {
    mi_node *args = mi_node_new(NULL, MI_T_LIST, (size_t) s.n_given);
    for (int k = 0; k < s.n_given; k++) mi_node_set(NULL, args, (size_t) k, s.given[k], (mi_node *) mi_frame_value(f, s.given[k]));
    mi_call(f->fn, args, mi_result_pool());
    mi_input_error("split", NULL, "The arguments that describe the samples can't be split: give one value per sample."); // # nocov
  }

  split_check_levels(L, s.before.n);

  if (split && split->type == MI_T_STRING && split->n == 1 && split->v.s[0] && s.scan.data.node && mi_data_column(s.scan.data.node, split->v.s[0]))
    s.by = split->v.s[0];
  s.what = s.by ? mi_text("'%s'", s.by) : "`split`";


  // A count table: its features, and `margin` as it was read.
  // (What reading an object's has set, too: R's functions pass that on.)
  const mi_node *made_of = mi_node_attr(x, ".object");
  if (made_of && !s.source) mi_frame_replace(f, "margin", mi_int(s.scan.xs[0].margin));
  // The table's own tree, which goes with its attributes.
  const mi_node *none = mi_frame_value(f, "tree"), *dm = mi_frame_value(f, "taxa_dm"), *tree = mi_node_attr(made_of ? x : mi_frame_value(f, input), "tree");
  if (none && none->type == MI_T_NULL && tree) {
    int k = 0;
    mi_frame_replace(f, "tree", tree);
    while (k < s.n_given && strcmp(s.given[k], "tree") != 0) k++;
    if (k == s.n_given && !(dm && dm->type != MI_T_NULL)) s.given[s.n_given++] = "tree";
  }
  if (s.spec->absent || s.source || made_of) {
    int k = 0;
    while (k < s.n_given && strcmp(s.given[k], "margin") != 0) k++;
    if (k == s.n_given) s.given[s.n_given++] = "margin";
  }
  if (s.spec->absent) read_features(&s);
  bias_names(&s);


  //--------------------------------------------------------
  // Each level's own run.
  //--------------------------------------------------------
  run_t       *runs = (run_t *) mi_alloc((size_t) L + 1, sizeof(run_t));
  const char **why  = (const char **) mi_alloc((size_t) L + 1, sizeof(char *));
  char        *keep = (char *) mi_alloc((size_t) s.scan.n + 1, 1);
  int          n_ok = 0, first = -1;
#define KEEP(l) for (int i = 0; i < s.scan.n; i++) keep[i] = s.levels.code[i] >= 0 && strcmp(s.levels.levels[s.levels.code[i]], s.before.levels[l]) == 0
  for (int l = 0; l < L; l++) {
    int n = 0;
    KEEP(l);
    for (int i = 0; i < s.scan.n; i++) n += keep[i];
    int gone = s.source && !mi_node_get(mi_node_attr(s.source, "fits"), s.before.levels[l]);
    if (gone) {   // (It had no result, for a reason that is told again.)
      const mi_node *was = mi_node_get(mi_node_attr(s.source, "split"), "levels");
      runs[l] = no_run(mi_node_get(was, "reason")->v.s[l], mi_node_get(was, "n_samples")->v.i[l]);
    }
    else runs[l] = n ? run_level(&s, keep, n, l) : no_run("None of its samples are left: each has a missing value.", 0);
    judge(&s, &runs[l]);
    if (runs[l].status == MI_OK) { n_ok++; if (first < 0) first = l; }
  }
  split_signal(&s, runs);
  if (!n_ok) split_stop(&s, runs);
  for (int l = 0; l < L; l++) {
    KEEP(l);
    why[l] = runs[l].status == MI_OK ? NULL : split_reason(&s, &runs[l], keep);
  }
#undef KEEP


  //--------------------------------------------------------
  // The tables, one level under the other.
  //--------------------------------------------------------
  const mi_node *kind = mi_node_get(mi_node_attr(runs[first].fit, ".mieco"), "kind");
  const char    *all  = NULL, *parts[MAX_PARTS + 1] = { s.spec->main, NULL };
  int            np   = 1, most = 0;
  s.made = mi_alloc((size_t) L * 16, sizeof(*s.made));
  for (size_t k = 0; k < kind->n && !all; k++) all = mi_words_of(MI_PARTS, kind->v.s[k]);
  for (int l = 0; l < L; l++) for (int k = 0; all && runs[l].fit && mi_word(all, k); k++) {
    const char *p = mi_word(all, k);
    if (np < MAX_PARTS && !in_words(parts, p) && part_of(&s, runs[l].fit, p)) { parts[np++] = p; parts[np] = NULL; }
  }

  const char *column = split_column(&s, runs, parts);
  mi_node    *tables[MAX_PARTS];
  for (int p = 0; p < np; p++) {
    const mi_node **tab = (const mi_node **) mi_alloc((size_t) L + 1, sizeof(mi_node *));
    for (int l = 0; l < L; l++) {
      tab[l] = runs[l].fit ? part_of(&s, runs[l].fit, parts[p]) : NULL;
      if (tab[l] && s.gone && !p) tab[l] = with_absent(&s, tab[l], s.taxonomy ? runs : NULL);
    }
    tables[p] = split_stack(&s, tab, column, why);
    for (int k = 0; mi_word(s.spec->tables, k); k++) {
      const char *w = mi_word(s.spec->tables, k), *family = strchr(w, ':') + 1;
      if (strlen(parts[p]) == (size_t) (family - 1 - w) && strncmp(w, parts[p], strlen(parts[p])) == 0) {
        // (`columns` of its row: more than one adjustment, or none of `reject`.)
        static const char *const COLUMNS[][3] = { { "p_value", "p_adjusted", "reject" }, { "phi_p_value", "phi_p_adjusted", "phi_reject" }, { "p_value", "p_adjusted", NULL } };
        static const char *const PERM[] = { "p_value_perm", "p_adjusted_perm", NULL };
        int phi = strcmp(f->fn, "corncob") == 0, plain = !phi && s.spec->absent && more_has(&s, "columns");
        const mi_node *alpha = mi_node_attr(runs[first].fit, "alpha");
        split_p_adjust(&s, tables[p], family, alpha, COLUMNS[plain ? 2 : 0]);
        if (phi) split_p_adjust(&s, tables[p], family, alpha, COLUMNS[1]);
        if (strncmp(f->fn, "ancombc", 7) == 0 && strcmp(s.scope, "all") == 0) decide_ancombc(&s, tables[p], runs, alpha->v.d[0]);
        if (strcmp(f->fn, "maaslin3") == 0 && strcmp(s.scope, "all") == 0) decide_maaslin3(&s, tables[p], alpha->v.d[0]);
        if (strcmp(f->fn, "dirmult_ttest") == 0 && strcmp(s.scope, "all") == 0) decide_dirmult_ttest(tables[p], alpha->v.d[0]);
        if (more_has(&s, "columns") && strcmp(parts[p], "pairwise") == 0) split_p_adjust(&s, tables[p], family, NULL, PERM);
        if (p && more_has(&s, "floor")) continue;   // (Its main table alone.)
        const mi_node *pv = column_of(tables[p], "p_value");
        int n = mi_df_rows(tables[p]), *by = families(tables[p], family), *m = (int *) mi_alloc((size_t) n + 1, sizeof(int));
        const int *test = tests_of(&s, tables[p]);
        memset(m, 0, ((size_t) n + 1) * sizeof(int));
        for (int i = 0; pv && i < n; i++) if ((!test || test[i] == i) && !mi_is_missing(pv, (size_t) i) && ++m[by[i]] > most) most = m[by[i]];
      }
    }
  }

  // (A level without a test still says which one it is.)
  if (strcmp(s.spec->main, "test") == 0) for (int c = 0; c < 2; c++) {
    static const char *const SAME[] = { "test", "stat_name" };
    const mi_node *of = column_of(part_of(&s, runs[first].fit, "test"), SAME[c]), *col = column_of(tables[0], SAME[c]);
    for (size_t i = 0; i < col->n; i++) col->v.s[i] = of->v.s[0];
    class_last(tables[0]);
  }

  // The levels, and what else split_level() and the plots read.
  int *one = (int *) mi_alloc((size_t) L + 1, sizeof(int)), total = 0;
  mi_node *n_samples = mi_node_new(mi_result_pool(), MI_T_INTEGER, (size_t) L), *tested = mi_node_new(mi_result_pool(), MI_T_LOGICAL, (size_t) L);
  for (int l = 0; l < L; l++) {
    one[l] = 1;
    total += n_samples->v.i[l] = runs[l].n;
    tested->v.i[l] = runs[l].status == MI_OK;
  }
  mi_node *levels = mi_df_new(L);
  mi_df_add(levels, column,      level_column(&s.before, one));
  mi_df_add(levels, "n_samples", n_samples);
  mi_df_add(levels, "tested",    tested);
  mi_df_add(levels, "reason",    mi_strings(why, L));
  mi_df_built(levels);

  // split_samples(). (Its attributes in the order that R's steps leave.)
  mi_factor_t samples = s.before;
  if (kept) {
    samples.code = (int *) mi_alloc((size_t) samples.n + 1, sizeof(int));
    for (int i = 0; i < samples.n; i++) samples.code[i] = kept[i] ? s.before.code[i] : -1;
  }
  if (!s.named) samples.names = NULL;
  mi_node *own = s.source ? mi_result_node(mi_node_get(mi_node_attr(s.source, "split"), "samples")) : mi_factor_node(&samples);
  if (!s.source && !s.named && s.before.names) {
    mi_node *cls = mi_node_attr(own, "class");
    if (kept) mi_node_set_attr(mi_result_pool(), own, "class", NULL);
    mi_set(own, "names", mi_result_node(s.before.names));
    mi_set(own, "class", cls);
  }
  mi_node *by   = s.by ? mi_string(s.by) : NULL;
  mi_node *info = mi_list(9, "fn", mi_string(f->fn), "by", by, "column", mi_string(column), "levels", levels,
    "adjust", s.scope ? mi_string(s.scope) : NULL, "p_adjust", s.method ? mi_string(s.method) : NULL,
    "orders", split_orders(&s.scan), "samples", own, "own", s.own ? mi_string(s.own) : NULL);
  if (!s.own) info->n = mi_node_attr(info, "names")->n = 8;
  if (s.spec->draws) floor_warning(&s, runs[first].fit, most);
  if (s.gone) { model_references(&s, runs); reference_warning(&s, runs); }


  //--------------------------------------------------------
  // The result: the kind's own table and attributes.
  //--------------------------------------------------------
  const mi_node *fit = runs[first].fit;
  mi_node       *out = tables[0];
  mi_set(out, "method",    mi_node_attr(fit, "method") ? mi_node_attr(fit, "method") : mi_string(f->fn));
  mi_set(out, "n_samples", mi_int(total));
  for (int k = 0; mi_word(s.spec->keep, k); k++) {   // ("correlation:method". A test's settings are elements of its list.)
    const char *w = mi_word(s.spec->keep, k), *from = strchr(w, ':') ? strchr(w, ':') + 1 : w;
    mi_node    *v = fit->type == MI_T_LIST && !mi_node_inherits(fit, "data.frame") ? mi_node_get(fit, from) : NULL;
    mi_set(out, mi_text("%.*s", (int) strcspn(w, ":"), w), v && v->type != MI_T_NULL ? v : mi_node_attr(fit, from));
  }
  // (The two groups that a level compares may be its own.)
  for (int l = 0; l < L; l++) {
    const mi_node *a = mi_node_attr(fit, "contrast"), *b = runs[l].fit ? mi_node_attr(runs[l].fit, "contrast") : a;
    if (a != b && !(a && b && mi_node_identical(a, b))) mi_node_set_attr(mi_result_pool(), out, "contrast", NULL);
  }
  if (s.method) mi_set(out, "p_adjust", mi_string(s.method));
  for (int p = 1; p < np; p++) mi_set(out, parts[p], tables[p]);
  mi_set(out, "split", info);

  // Each level's history says which level it is; the result's, how many
  // there were.
  mi_node *fits = mi_node_new(mi_result_pool(), MI_T_LIST, (size_t) n_ok);
  for (int l = 0, k = 0; l < L; l++) if (runs[l].fit) {
    mi_node *history = mi_node_get(mi_node_attr(runs[l].fit, ".mieco"), "history"), *step = history->v.list[history->n - 1];
    mi_node *more    = mi_node_new(mi_result_pool(), MI_T_LIST, step->n + 1);
    for (size_t j = 0; j < step->n; j++) mi_node_set(mi_result_pool(), more, j, mi_data_name(step, (int) j), step->v.list[j]);
    mi_node_set(mi_result_pool(), more, step->n, "split", mi_list(2, "by", by, "level", mi_string(s.before.levels[l])));
    history->v.list[history->n - 1] = more;
    mi_node_set(mi_result_pool(), fits, (size_t) k++, s.before.levels[l], runs[l].fit);
  }
  mi_set(out, "fits", fits);
  // (The order that alpha_clme() tested, where it is that of every level.)
  for (size_t k = 0; k < fits->n; k++) {
    const mi_node *history = mi_node_get(mi_node_attr(fits->v.list[k], ".mieco"), "history");
    mi_node       *lev     = mi_node_get(history->v.list[history->n - 1], "levels");
    if (!k) f->levels = lev;
    else if (f->levels && !(lev && mi_node_identical(lev, f->levels))) f->levels = NULL;
  }
  f->split = mi_list(5, "by", by, "n_levels", mi_int(L), "n_tested", mi_int(n_ok),
                     "adjust", s.scope ? mi_string(s.scope) : NULL, "p_adjust", s.method ? mi_string(s.method) : NULL);

  // The plots that the kind has for several levels: its own, and those of the
  // levels' results.
  static const char *const BASE[] = { "data.frame", NULL };
  const char *tiers = NULL, *plain = NULL;
  for (size_t k = 0; k < kind->n && !tiers; k++) if ((tiers = mi_words_of(MI_SPLIT_PLOTS, kind->v.s[k])) != NULL) plain = mi_words_of(MI_PLOTS, kind->v.s[k]);
  mi_names_t plots = { NULL, 0, 0 };
#define TIER(k)       (strchr(mi_word(tiers, k), ':') + 1)
#define TIER_PLOT(k)  mi_text("%.*s", (int) strcspn(mi_word(tiers, k), ":"), mi_word(tiers, k))
  for (int k = 0; mi_word(tiers, k); k++)
    if (strcmp(TIER(k), "none") != 0 && !in_words(words(plain, NULL, NULL), TIER_PLOT(k))) mi_names_add(&plots, TIER_PLOT(k));
  for (int l = 0; l < L; l++) {
    const mi_node *p = runs[l].fit ? mi_node_get(mi_node_attr(runs[l].fit, ".mieco"), "plots") : NULL;
    for (size_t j = 0; p && j < p->n; j++) for (int k = 0; mi_word(tiers, k); k++)
      if (strcmp(TIER_PLOT(k), p->v.s[j]) == 0 && strcmp(TIER(k), "none") != 0) mi_names_add(&plots, p->v.s[j]);
  }
#undef TIER
#undef TIER_PLOT
  const char **shown = (const char **) mi_alloc((size_t) plots.n + 1, sizeof(char *)), **kinds = (const char **) mi_alloc(kind->n + 2, sizeof(char *));
  for (int k = 0; k < plots.n; k++) shown[k] = plots.s[k];
  shown[plots.n] = NULL;
  for (size_t k = 0; k < kind->n; k++) kinds[k] = kind->v.s[k];
  kinds[kind->n]     = "split";
  kinds[kind->n + 1] = NULL;
  const mi_node *title = mi_node_get(mi_node_attr(fit, ".mieco"), "title");
  mi_stamp_t stamp = { kinds, BASE, NULL, title ? mi_text("%s%s", title->v.s[0], s.by ? mi_text(", Split by %s", s.by) : ", Split") : NULL, shown, NULL };
  mi_stamp(f, out, &stamp);
  return out;
}
