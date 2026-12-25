// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// `split`: a function run once within each level of a column, and the levels'
// results as one (frame_data.h). Ported from mieco's own R code (MIT, the
// owner's): split_run() and its helpers, R/split.r, and split_why(),
// R/split_reasons.r. Each part names the R function that it follows.

#include "frame_data.h"
#include "two_sample.h"
#include "call.h"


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

typedef struct {
  mi_frame_t          *f;
  const mi_split_fn_t *spec;
  const char *const   *vars;     // The per-sample arguments, without `split`,
  const char *const   *with;     // and with it.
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
static const char *split_scope (const mi_node *x) {
  if (x->type == MI_T_STRING && x->n == 2 && x->v.s[0] && x->v.s[1] && strcmp(x->v.s[0], "all") == 0 && strcmp(x->v.s[1], "level") == 0) return "all";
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

// split_values()
static int split_values (const split_t *s, mi_factor_t *g) {
  const char  *input = s->spec->input, *ref = mi_text("`%s`", input);
  mi_samples_t xs;
  if (!mi_samples_read(s->f, mi_frame_value(s->f, input), input, 0, &xs))
    mi_input_error(input, NULL, "`%s` can't be split: it must hold values of the samples.", input);
  const mi_node *v = mi_sample_values(s->f, "split", xs.labels, xs.n, ref);
  size_t k = 0;
  while (k < v->n && mi_is_missing(v, k)) k++;
  if (k == v->n) mi_input_error("split", NULL, "`split` has no values: all are missing (NA).");
  mi_factor_read(v, "split", g);
  int own  = g->names != NULL;
  g->names = xs.labels ? mi_strings(xs.labels, xs.n) : NULL;
  return own;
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
  return mi_factor_node(&g);
}

static run_t run_level (const split_t *s, const char *keep, int n) {

  mi_frame_t sub = *s->f;
  mi_sample_subset(&sub, &s->scan, keep);
  const mi_node *data = mi_frame_value(&sub, "data");
  if (data && mi_node_inherits(data, "data.frame"))
    for (size_t k = 0; k < data->n; k++)
      if (mi_names_find(&s->scan.columns, mi_data_name(data, (int) k)) >= 0) data->v.list[k] = (mi_node *) drop_levels(data->v.list[k]);
  for (int k = 0; k < s->scan.n_values; k++) mi_frame_replace(&sub, s->scan.value_of[k], drop_levels(mi_frame_value(&sub, s->scan.value_of[k])));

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

// The part `part` of a level's result, or NULL.
static const mi_node *part_of (const split_t *s, const mi_node *fit, const char *part) {
  if (strcmp(part, s->spec->main) == 0) return fit;
  const mi_node *t = mi_node_attr(fit, part);
  return t && mi_node_inherits(t, "data.frame") ? t : NULL;
}

static const mi_node *column_of (const mi_node *tb, const char *name) { return tb ? mi_node_get(tb, name) : NULL; }

// split_column(): the column's own name, or one that no table has.
static const char *split_column (const split_t *s, const run_t *runs, const char *const *parts) {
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
// result has a row of missing values for each of the others' units.
static mi_node *split_stack (const split_t *s, const run_t *runs, const char *part, const char *column, const char *const *why) {

  int L = s->before.n_levels;
  const mi_node **tab = (const mi_node **) mi_alloc((size_t) L + 1, sizeof(mi_node *)), *first = NULL;
  mi_names_t cols = { NULL, 0, 0 };
  for (int l = 0; l < L; l++) {
    tab[l] = runs[l].fit ? part_of(s, runs[l].fit, part) : NULL;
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
      if (!times[l]) continue;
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
  mi_df_built(out);
  return out;
}

// split_p_adjust(): `family`, the columns whose rows are adjusted together,
// "metric,term" (or none: all).
static void split_p_adjust (const split_t *s, mi_node *tb, const char *family) {

  const mi_node *p_col = column_of(tb, "p_value"), *own = column_of(tb, "p_adjusted");
  if (!p_col) return;
  int     n   = mi_df_rows(tb);
  double *p   = (double *) mi_alloc((size_t) n + 1, sizeof(double)), *adj = (double *) mi_alloc((size_t) n + 1, sizeof(double));
  const double *was = own ? mi_doubles(own) : NULL;
  memcpy(p, mi_doubles(p_col), (size_t) n * sizeof(double));

  if (strcmp(s->scope, "all") == 0) {
    int         *by   = NULL;
    const char **keys = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
    const char ***cols = (const char ***) mi_alloc(MI_MAX_VARS, sizeof(char **));
    int m = 0;
    for (const char *w = family; *w;) {
      size_t len = strcspn(w, ",");
      const mi_node *c = column_of(tb, mi_text("%.*s", (int) len, w));
      if (c) cols[m++] = mi_labels(c);
      w += len + (w[len] == ',');
    }
    for (int i = 0; i < n; i++) {
      const char *key = "";
      for (int k = 0; k < m; k++) key = mi_text("%s%s\r", key, cols[k][i] ? cols[k][i] : "NA");
      keys[i] = key;
      if (was && mi_isnan(was[i])) p[i] = MI_NA_REAL;
    }
    mi_match_names(keys, n, keys, n, &by);   // (The first row of its family.)
    mi_adjust_by(p, by, n, s->method, adj);
    for (int i = 0; i < n; i++) if (was && mi_isnan(p[i])) adj[i] = was[i];
  }
  else memcpy(adj, was ? was : p, (size_t) n * sizeof(double));

  mi_node *col = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) n);
  if (n) memcpy(col->v.d, adj, (size_t) n * sizeof(double));
  if (own) {
    mi_df_add(tb, "p_adjusted", col);
    mi_df_taken(tb);
    return;
  }

  // After the p-values.
  mi_node *names = mi_node_attr(tb, "names");
  size_t   at    = 0;
  mi_df_add(tb, "p_adjusted", col);
  while (strcmp(names->v.s[at], "p_value") != 0) at++;
  for (size_t k = tb->n - 1; k > at + 1; k--) {
    mi_node    *c  = tb->v.list[k];
    const char *nm = names->v.s[k];
    tb->v.list[k] = tb->v.list[k - 1]; names->v.s[k] = names->v.s[k - 1];
    tb->v.list[k - 1] = c;             names->v.s[k - 1] = nm;
  }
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
        several = one && strcmp(one, text[at]) != 0;
        one     = text[at];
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

mi_node *mi_split_run (mi_frame_t *f) {

  split_t s;
  memset(&s, 0, sizeof(s));
  s.f = f;
  for (int k = 0; MI_SPLIT_FNS[k].fn; k++) if (strcmp(MI_SPLIT_FNS[k].fn, f->fn) == 0) s.spec = &MI_SPLIT_FNS[k];
  if (!s.spec || s.spec->more || strcmp(s.spec->main, "tests") != 0)
    mi_not_native("split", "mieco's core can't split `%s()` yet: run it on the samples of each level, or use R's mieco.", f->fn);
  const char    *input = s.spec->input;
  const mi_node *x     = mi_frame_value(f, input), *split = mi_frame_value(f, "split");
  // (R's binding has evaluated a formula's left side, if anyone can.)
  if (x && x->type == MI_T_FORMULA)
    mi_not_native(input, "`%s` is a formula, whose variables only R can look up: give the values themselves.", input);

  if (s.spec->tables) {
    s.scope  = split_scope(mi_frame_value(f, "split_adjust"));
    s.method = mi_pairwise_method(f, 1, 1);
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
  split_check(&s);
  s.named = split_values(&s, &s.before);
  const char *const inputs[] = { input, NULL };
  const char *kept = mi_na_rule(f, inputs, s.with, 0);
  int         read = mi_sample_scan(f, inputs, s.with, 0, &s.scan);
  split_values(&s, &s.levels);
  int L = s.before.n_levels;

  // The arguments to pass on: those given.
  const mi_node *pw = mi_frame_value(f, "pairwise");
  int pairs = pw && pw->type == MI_T_LOGICAL && pw->n == 1 && pw->v.i[0] == 1;
  for (int a = 0; a < f->n_args; a++) {
    const char *nm = f->table[a].name;
    if (!f->given[a] || strcmp(nm, "split") == 0 || strcmp(nm, "split_adjust") == 0) continue;
    if (strcmp(nm, "p_adjust") == 0 && !s.spec->p_always && !pairs) continue;
    s.given[s.n_given++] = nm;
  }

  // What can't be read by sample is the function's to refuse (split_unread()).
  if (!read) {
    mi_node *args = mi_node_new(NULL, MI_T_LIST, (size_t) s.n_given);
    for (int k = 0; k < s.n_given; k++) mi_node_set(NULL, args, (size_t) k, s.given[k], (mi_node *) mi_frame_value(f, s.given[k]));
    mi_call(f->fn, args, mi_result_pool());
    mi_input_error("split", NULL, "The arguments that describe the samples can't be split: give one value per sample."); // # nocov
  }

  // split_check_levels()
  if (L >= 2 && L > s.before.n / 2.0)
    mi_input_error("split", NULL, "`split` has %d different values among %d samples, fewer than two samples each. Give a column of categories, "
                   "such as a body site (cut() makes them from numbers).", L, s.before.n);

  if (split->type == MI_T_STRING && split->n == 1 && split->v.s[0] && s.scan.data.node && mi_data_column(s.scan.data.node, split->v.s[0]))
    s.by = split->v.s[0];
  s.what = s.by ? mi_text("'%s'", s.by) : "`split`";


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
    runs[l] = n ? run_level(&s, keep, n) : no_run("None of its samples are left: each has a missing value.", 0);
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
  int            np   = 1;
  for (size_t k = 0; k < kind->n && !all; k++) all = mi_words_of(MI_PARTS, kind->v.s[k]);
  for (int l = 0; l < L; l++) for (int k = 0; all && runs[l].fit && mi_word(all, k); k++) {
    const char *p = mi_word(all, k);
    if (np < MAX_PARTS && !in_words(parts, p) && part_of(&s, runs[l].fit, p)) { parts[np++] = p; parts[np] = NULL; }
  }

  const char *column = split_column(&s, runs, parts);
  mi_node    *tables[MAX_PARTS];
  for (int p = 0; p < np; p++) {
    tables[p] = split_stack(&s, runs, parts[p], column, why);
    for (int k = 0; mi_word(s.spec->tables, k); k++) {
      const char *w = mi_word(s.spec->tables, k), *family = strchr(w, ':') + 1;
      if (strlen(parts[p]) == (size_t) (family - 1 - w) && strncmp(w, parts[p], strlen(parts[p])) == 0) split_p_adjust(&s, tables[p], family);
    }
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
  mi_node *own = mi_factor_node(&samples);
  if (!s.named && s.before.names) {
    mi_node *cls = mi_node_attr(own, "class");
    if (kept) mi_node_set_attr(mi_result_pool(), own, "class", NULL);
    mi_set(own, "names", mi_result_node(s.before.names));
    mi_set(own, "class", cls);
  }
  mi_node *by   = s.by ? mi_string(s.by) : NULL;
  mi_node *info = mi_list(8, "fn", mi_string(f->fn), "by", by, "column", mi_string(column), "levels", levels,
    "adjust", s.scope ? mi_string(s.scope) : NULL, "p_adjust", s.method ? mi_string(s.method) : NULL,
    "orders", split_orders(&s.scan), "samples", own);


  //--------------------------------------------------------
  // The result: the kind's own table and attributes.
  //--------------------------------------------------------
  const mi_node *fit = runs[first].fit;
  mi_node       *out = tables[0];
  mi_set(out, "method",    mi_node_attr(fit, "method"));
  mi_set(out, "n_samples", mi_int(total));
  for (int k = 0; mi_word(s.spec->keep, k); k++) mi_set(out, mi_word(s.spec->keep, k), mi_node_attr(fit, mi_word(s.spec->keep, k)));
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
