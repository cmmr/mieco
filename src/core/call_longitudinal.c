// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Samples of subjects over time, by name (plans/core_call.md, "Family B7, as
// built"): first_differences(), first_distances(), volatility(), nmit(),
// feature_volatility(), subject_summary(); and dysbiosis_score(). Ported from mieco's own R code (MIT, the owner's),
// R/longitudinal.r, R/feature_volatility.r, R/subject_summary.r and R/dysbiosis_score.r. The first two of these
// follow q2-longitudinal 2026.10.0, Copyright (c) 2017-2026, QIIME 2 development team,
// under the BSD-3 license that longitudinal.c gives.

#include "alpha_input.h"
#include "assoc.h"
#include "call.h"
#include "call_tables.h"
#include "eco.h"
#include "longitudinal.h"
#include "normalize.h"
#include "learn.h"
#include "random_forest.h"
#include "study_keys.h"
#include "stats.h"

static const char *const FRAME[] = { "data.frame", NULL }, *const LIST[] = { NULL };

static mi_node *bare (const mi_node *x) {   // Without its names.
  mi_node *y = mi_node_new(mi_result_pool(), MI_T_NULL, 0);
  *y = *x;
  y->n_attr = 0;
  for (int a = 0; a < x->n_attr; a++) if (strcmp(x->attr_name[a], "names") != 0) mi_node_set_attr(mi_result_pool(), y, x->attr_name[a], x->attr[a]);
  return y;
}


//======================================================
// The samples: long_x(), long_data(), long_var() and
// long_meta().
//======================================================
typedef struct {
  const mi_frame_t  *f;
  mi_samples_of_t    of;         // And their `data`.
  const double      *y;          // n x p values, by column,
  int                p;
  const char *const *features;   // of a table; NULL: of one variable,
  const char        *name;       // which is this column of `data`, or NULL.
} samples_t;

static void read_x (mi_frame_t *f, int table, samples_t *s) {

  const mi_node   *x    = mi_frame_value(f, "x"), *data = mi_frame_value(f, "data");
  mi_formula_err_t err  = { 0 };
  int              have = !IS_NULL(data), *all;
  memset(s, 0, sizeof(*s));
  s->f  = f;
  if (!x) mi_error("argument \"x\" is missing, with no default");   // (R's own words.)
  s->p   = 1;
  s->of.ref = "`x`";

  // A column of `data`: its rows are the samples.
  if (x->type == MI_T_STRING && x->n == 1 && have) {
    if (!mi_is_table(data)) mi_input_error("data", NULL, "`data` must be a data.frame.");
    if (mi_data_read(data, &s->of.data, &err)) mi_formula_raise(&err);
    const char    *name = x->v.s[0] ? x->v.s[0] : "NA";
    const mi_node *v    = x->v.s[0] ? mi_data_column(s->of.data.node, name) : NULL;
    if (!v) mi_input_error("x", NULL, "`x` must be the name of a column of `data`, but %s is not one.", mi_name_list(&name, 1));
    if (!mi_is_numeric(v)) mi_input_error("data", NULL, "`data` column %s must be numeric.", mi_name_list(&name, 1));
    s->of.n = s->of.data.n; s->of.labels = s->of.data.rows; s->of.ref = "`data`"; s->name = name; s->y = mi_doubles(v);
    s->of.rows = all = mi_int_alloc((size_t) s->of.n);
    for (int i = 0; i < s->of.n; i++) all[i] = i;
    return;
  }

  // A vector, one value per sample.
  if (IS_NULL(x) || (mi_is_atomic(x) && !mi_node_attr(x, "dim"))) {
    if (IS_NULL(x) || !mi_is_numeric(x))
      mi_input_error("x", NULL, "`x` must be a numeric vector with one value per sample%s%s.", have ? ", or the name of a numeric column of `data`" : "", table ? ", or a count table" : "");
    const mi_node *names = mi_node_attr(x, "names");
    int           *at, own = names != NULL;
    s->of.n = (int) x->n;
    if (own) mi_match_names(names->v.s, s->of.n, names->v.s, s->of.n, &at);
    for (int i = 0; i < s->of.n && own; i++) own = at[i] == i && *names->v.s[i];
    s->of.labels = own ? names->v.s : NULL;
    if (!s->of.n) mi_input_error("x", NULL, "`x` has no values.");
    s->y = mi_doubles(x);
    mi_samples_data(f, &s->of);
    return;
  }
  if (!table) mi_input_error("x", NULL, "`x` must be a numeric vector with one value per sample, or the name of a numeric column of `data`.");

  // A count table.
  static const mi_arg_t ARGS[] = { MI_ARG("counts"), MI_ARG("margin"), MI_ARG("norm"), MI_ARG("pseudocount"), MI_ARG_CPUS, MI_ARGS_END };
  const mi_node *value[] = { x, mi_frame_value(f, "margin"), mi_frame_value(f, "norm"), mi_frame_value(f, "pseudocount"), mi_int(1) };
  mi_frame_t     g = *f;
  g.table = ARGS; g.n_args = 5;
  for (int a = 0; a < 5; a++) { g.value[a] = value[a]; g.given[a] = 1; }
  mi_check_arg(&g, "counts");
  mi_check_arg(&g, "margin");
  const mi_node *ids = mi_table_names(&g.counts, g.margin), *own = mi_table_names(&g.counts, 3 - g.margin);
  s->of.n = mi_n_samples(&g); s->p = mi_n_features(&g);
  s->of.labels = ids ? ids->v.s : NULL;
  mi_table_t t;
  double    *y = dt_doubles((size_t) s->of.n * (size_t) s->p);
  mi_table_read(mi_normalize(&g), &t);
  f->kept = g.kept; f->kept_last = g.kept_last; f->said = g.said; f->norm = g.norm;
  init_n_ptrs(10);
  ecomatrix_dense(mi_table_matrix(&t, g.margin), 1, NULL, y);
  free_all();
  const char **features = (const char **) mi_alloc((size_t) s->p + 1, sizeof(char *));
  for (int j = 0; j < s->p; j++) features[j] = own ? own->v.s[j] : mi_text("%d", j + 1);
  s->y = y; s->features = features;
  mi_samples_data(f, &s->of);
}

// long_var(): one per-sample variable, without missing values, and its column.
static const mi_node *variable (const mi_node *v, const char *arg, const samples_t *s, const char **column) {
  const mi_node   *out;
  mi_formula_err_t err = { 0 };
  *column = NULL;
  if (IS_NULL(v)) mi_input_error(arg, NULL, "`%s` is required: one value per sample, or a column name of `data`.%s", arg, mi_no_key(s->f, arg));
  if (mi_per_sample(v, arg, &s->of.data, s->of.rows, s->of.labels, s->of.n, s->of.ref, &out, &err)) mi_formula_raise(&err);
  if (s->of.data.node && v->type == MI_T_STRING && v->n == 1 && v->v.s[0] && mi_data_column(s->of.data.node, v->v.s[0])) *column = v->v.s[0];

  // An exception to ?mieco_missing: a sample is compared with its subject's
  // other samples, so none is left out.
  int          m = 0, *at = mi_int_alloc((size_t) s->of.n);
  const char **who = (const char **) mi_alloc((size_t) s->of.n + 1, sizeof(char *));
  for (int i = 0; i < s->of.n; i++) if (mi_is_missing(out, (size_t) i)) { at[m] = i + 1; who[m++] = s->of.labels ? s->of.labels[i] : mi_text("%d", i + 1); }
  if (m) {
    const mi_node *names   = s->of.labels ? NULL : mi_node_attr(out, "names");
    mi_node       *samples = s->of.labels ? mi_strings(who, m) : mi_ints(at, m);
    if (names) { for (int k = 0; k < m; k++) at[k]--; mi_set(samples, "names", mi_take(names, at, m)); }
    mi_condition_t c = { mi_text("Missing values (NA) in %s for %d sample%s: %s. A longitudinal method pairs each sample with its subject's other samples, so it doesn't leave "
      "samples out: remove them from the input first, or fill in the values.", *column ? mi_text("`data` column %s", mi_name_list(column, 1)) : mi_text("`%s`", arg), m,
      m > 1 ? "s" : "", mi_name_list(who, m)), "mieco_na_error", *column ? "data" : arg, samples, mi_string(*column ? *column : arg), 0, 0 };
    mi_raise(&c);
  }
  return out;
}

typedef struct { const mi_node *subjects; const double *states; const char *column; } meta_t;
static void read_meta (const samples_t *s, const mi_node *subjects, const mi_node *states, int subjects_ok, meta_t *m) {
  const char *own;
  if (!IS_NULL(subjects) && !IS_NULL(states) && subjects->type == MI_T_STRING && states->type == MI_T_STRING && subjects->n == 1 && states->n == 1 && mi_node_identical(subjects, states))
    mi_input_error("subjects", NULL, "`subjects` and `states` must be different columns.");
  m->subjects = IS_NULL(subjects) && subjects_ok ? NULL : variable(subjects, "subjects", s, &own);
  const mi_node *v = variable(states, "states", s, &m->column);
  if (!mi_is_numeric(v)) mi_input_error("states", NULL, "`states` must be numeric, such as days or visit numbers.");
  int several = 0;
  m->states = mi_doubles(v);
  for (int i = 0; i < s->of.n; i++) if (!mi_isfinite(m->states[i])) mi_input_error("states", NULL, "`states` must be finite numbers.");
  for (int i = 1; i < s->of.n; i++) several |= m->states[i] != m->states[0];
  if (!several) mi_input_error("states", NULL, "`states` must have at least two distinct values (every sample has %s).", mi_format(m->states[0]));
}


//======================================================
// The pairs of samples (long_pairs()).
//======================================================
typedef struct { int n, *from, *to; const double *baseline; } pairs_t;

MI_NORET static void no_pairs (void) {
  mi_input_error("states", NULL, "No pairs of samples: no subject has samples at two states that are compared (or they were dropped as replicates, or their values are NA). Check "
                 "`subjects`, `states`, `baseline` and `replicates`.");
}

static void make_pairs (const mi_frame_t *f, const samples_t *s, const meta_t *m, int replicates, pairs_t *p) {

  enum { ERROR, DROP };
  const mi_node *base = mi_frame_value(f, "baseline");
  int            n = s->of.n, T, *ti = mi_int_alloc((size_t) n), first = -1, k = 0;
  double        *u = mi_sort_unique(m->states, n, &T, ti), b;
  p->baseline = NULL;
  if (!IS_NULL(base)) {
    if (!mi_one_number(base, &b) || !mi_isfinite(b)) mi_input_error("baseline", NULL, "`baseline` must be NULL or one of the states (a number).");
    for (int t = 0; t < T; t++) if (u[t] == b) first = t;
    if (first < 0) {
      const char *all = "";
      for (int t = 0; t < T; t++) all = mi_text("%s%s%s", all, t ? ", " : "", mi_format(u[t]));
      mi_input_error("baseline", NULL, "`baseline` must be one of the states: %s is not in %s.", mi_format(b), all);
    }
    p->baseline = &u[first];
  }

  // Each (subject, state) cell's samples, in input order.
  mi_factor_t g;
  mi_factor_read(m->subjects, "subjects", &g);
  int  S = g.n_levels, C = S * T, *cnt = mi_int_alloc((size_t) C + 1), *start = mi_int_alloc((size_t) C + 1), *in = mi_int_alloc((size_t) n);
  memset(cnt, 0, ((size_t) C + 1) * sizeof(int));
  for (int i = 0; i < n; i++) cnt[ti[i] * S + g.code[i]]++;
  start[0] = 0;
  for (int c = 0; c < C; c++) start[c + 1] = start[c] + cnt[c];
  for (int i = 0; i < n; i++) in[start[ti[i] * S + g.code[i]]++] = i;
  for (int c = 0; c < C; c++) {
    start[c] -= cnt[c];
    if (cnt[c] > 1 && replicates == ERROR)
      mi_input_error("replicates", NULL, "Detected replicate samples for subject %s at state %s (%d samples). Remove the replicate samples, or set `replicates` to \"drop\" or "
                     "\"random\" to select how replicates are handled.", g.levels[c % S], mi_format(u[c / S]), cnt[c]);
  }

  p->from = mi_int_alloc((size_t) S * (size_t) T); p->to = mi_int_alloc((size_t) S * (size_t) T);
  p->n    = 0;
  for (int t = 0; t < T; t++) {
    if (first >= 0 ? t == first : t == 0) continue;
    const int cell[2] = { (first >= 0 ? first : t - 1) * S, t * S };
    for (int i = 0; i < S; i++) {
      int a = cnt[cell[0] + i], c = cnt[cell[1] + i];
      if (replicates == DROP ? a != 1 || c != 1 : !a || !c) continue;
      for (int side = 0; side < 2; side++) {
        int at = cell[side] + i, m1 = cnt[at], one = 0;
        if (m1 > 1) {
          rng_t r;
          rng_seed(&r, (uint64_t) f->seed, ((uint64_t) k * (uint64_t) S + (uint64_t) i) * 2 + (uint64_t) side);
          one = (int) floor(rng_unif(&r) * m1);
          if (one >= m1) one = m1 - 1; // # nocov
        }
        (side ? p->to : p->from)[p->n] = in[start[at] + one];
      }
      p->n++;
    }
    k++;
  }
  if (!p->n) no_pairs();
}

// long_frame()
static mi_node *pair_frame (const samples_t *s, const meta_t *m, const pairs_t *p) {
  mi_node *df = mi_df_new(p->n), *st[2];
  int     *at = mi_int_alloc((size_t) p->n);
  const char **who = (const char **) mi_alloc((size_t) p->n + 1, sizeof(char *));
  for (int side = 0; side < 2; side++) {
    st[side] = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) p->n);
    for (int k = 0; k < p->n; k++) st[side]->v.d[k] = m->states[(side ? p->to : p->from)[k]];
  }
  for (int k = 0; k < p->n; k++) { at[k] = p->to[k] + 1; if (s->of.labels) who[k] = s->of.labels[p->to[k]]; }
  mi_df_add(df, "sample",     s->of.labels ? mi_strings(who, p->n) : mi_ints(at, p->n));
  mi_df_add(df, "subject",    mi_result_node(bare(mi_take(m->subjects, p->to, p->n))));
  mi_df_add(df, "state_from", st[0]);
  mi_df_add(df, "state",      st[1]);
  return df;
}

static mi_node *run_differences (const mi_node *args) {

  static const char *const KIND[] = { "first_differences", NULL };
  mi_frame_t f;
  samples_t  s;
  meta_t     m;
  pairs_t    p;
  int        k = 0;
  mi_frame_begin(&f, "first_differences", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  mi_check_arg(&f, "seed");
  int replicates = mi_word_start(&f, "replicates", "error drop random", '\'');
  read_x(&f, 1, &s);
  read_meta(&s, mi_frame_value(&f, "subjects"), mi_frame_value(&f, "states"), 0, &m);
  make_pairs(&f, &s, &m, replicates, &p);
  if (!s.features) {   // Those with both values.
    for (int i = 0; i < p.n; i++) if (!mi_isnan(s.y[p.to[i]] - s.y[p.from[i]])) { p.from[k] = p.from[i]; p.to[k++] = p.to[i]; }
    if (!k) no_pairs();
    p.n = k;
  }
  mi_node *out = pair_frame(&s, &m, &p);
  for (int j = 0; j < s.p; j++) {
    const double *y = s.y + (size_t) j * (size_t) s.of.n;
    mi_node      *d = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) p.n);
    for (int i = 0; i < p.n; i++) d->v.d[i] = y[p.to[i]] - y[p.from[i]];
    if (s.features && !s.features[j]) mi_error("missing value where TRUE/FALSE needed");   // (R's own words, of a column without a name.)
    mi_df_add(out, s.features ? s.features[j] : "difference", d);
  }
  mi_set(out, "baseline", p.baseline ? mi_dbl(*p.baseline) : NULL);
  mi_stamp_t stamp = { KIND, FRAME, NULL, NULL, NULL, s.features && f.norm != NORM_NONE ? mi_norm_id(f.norm) : NULL };
  mi_stamp(&f, out, &stamp);
  return out;
}

static const mi_arg_t ARGS_DIFFERENCES[] = {
  MI_ARG("x"), MI_ARG("subjects"), MI_ARG("states"), MI_ARG_NULL("data"), MI_ARG_NULL("baseline"), MI_ARG_STR("replicates", "error"), MI_ARG_INT("margin", 1),
  MI_ARG_STR("norm", "none"), MI_ARG_STR("pseudocount", "auto"), MI_ARG_INT("seed", 0), MI_ARG_NULL("split"), MI_ARGS_END };

static mi_node *run_distances (const mi_node *args) {

  static const char *const KIND[] = { "first_distances", NULL };
  mi_frame_t f;
  samples_t  s;
  meta_t     m;
  pairs_t    p;
  dt_dist_t  d;
  mi_frame_begin(&f, "first_distances", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  mi_check_arg(&f, "seed");
  int replicates = mi_word_start(&f, "replicates", "error drop random", '\'');
  dt_dm(&f, 2, &d);
  memset(&s, 0, sizeof(s));
  s.f = &f;
  s.of.n = d.n; s.of.labels = d.labels; s.of.ref = "`dm`";
  mi_samples_data(&f, &s.of);
  read_meta(&s, mi_frame_value(&f, "subjects"), mi_frame_value(&f, "states"), 0, &m);
  make_pairs(&f, &s, &m, replicates, &p);
  mi_node *out = pair_frame(&s, &m, &p), *v = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) p.n);
  for (int k = 0; k < p.n; k++) v->v.d[k] = d.dm[dt_pair(d.n, p.from[k], p.to[k])];
  mi_df_add(out, "distance", v);
  mi_set(out, "baseline", p.baseline ? mi_dbl(*p.baseline) : NULL);
  mi_stamp_t stamp = { KIND, FRAME, mi_title_of("First Distances", d.title), NULL, NULL, NULL };
  mi_stamp(&f, out, &stamp);
  return out;
}

static const mi_arg_t ARGS_DISTANCES[] = {
  MI_ARG("dm"), MI_ARG("subjects"), MI_ARG("states"), MI_ARG_NULL("data"), MI_ARG_NULL("baseline"), MI_ARG_STR("replicates", "error"), MI_ARG_INT("seed", 0),
  MI_ARG_NULL("split"), MI_ARGS_END };


//======================================================
// volatility()
//======================================================

// long_na_drop(): the samples with a missing value in one of `var` are left out.
static void drop_missing (samples_t *s, const mi_node **var) {
  static const char *const NAMES[] = { "subjects", "states", "groups" };
  const mi_node *v[3];
  mi_names_t     cols = { NULL, 0, 0 }, own = { NULL, 0, 0 };
  char          *miss = (char *) mi_alloc((size_t) s->of.n + 1, 1);
  int            m = 0, k = 0, *at = mi_int_alloc((size_t) s->of.n), *kept = mi_int_alloc((size_t) s->of.n);
  memset(miss, 0, (size_t) s->of.n + 1);
  for (int j = 0; j < 3; j++) {
    mi_formula_err_t err = { 0 };
    int              na  = 0;
    v[j] = NULL;
    if (IS_NULL(var[j]) || mi_per_sample(var[j], NAMES[j], &s->of.data, s->of.rows, s->of.labels, s->of.n, s->of.ref, &v[j], &err)) { v[j] = NULL; continue; }   // (variable() will say why.)
    for (int i = 0; i < s->of.n; i++) if (mi_is_missing(v[j], (size_t) i)) miss[i] = na = 1;
    if (!na) continue;
    if (s->of.data.node && var[j]->type == MI_T_STRING && var[j]->n == 1 && var[j]->v.s[0] && mi_data_column(s->of.data.node, var[j]->v.s[0])) mi_names_add(&cols, var[j]->v.s[0]);
    else mi_names_add(&own, NAMES[j]);
  }
  const char **who = (const char **) mi_alloc((size_t) s->of.n + 1, sizeof(char *));
  for (int i = 0; i < s->of.n; i++) if (miss[i]) { at[m] = i + 1; who[m++] = s->of.labels ? s->of.labels[i] : mi_text("%d", i + 1); } else kept[k++] = i;
  if (!m) return;
  mi_names_t  all = { NULL, 0, 0 };
  const char *where = cols.n ? mi_text("`data` column%s %s", cols.n > 1 ? "s" : "", mi_name_list(cols.s, cols.n)) : "";
  for (int j = 0; j < cols.n; j++) mi_names_add(&all, cols.s[j]);
  for (int j = 0; j < own.n; j++) { mi_names_add(&all, own.s[j]); where = mi_text("%s%s`%s`", where, *where ? " and " : "", own.s[j]); }
  mi_condition_t c = { NULL, "mieco_na_dropped", NULL, s->of.labels ? mi_strings(who, m) : mi_ints(at, m), mi_strings(all.s, all.n), m, k };
  if (!k) {
    c.text = mi_text("Every sample has a missing value (NA) in %s, so none are left to analyse. Fill in the missing values, or choose another variable.", where);
    c.cls  = "mieco_na_error";
    c.arg  = cols.n ? "data" : own.s[0];
    mi_raise(&c);
  }
  c.text = mi_text("%d sample%s with a missing value (NA) in %s %s left out: %s. %d sample%s remain%s.", m, m > 1 ? "s" : "", where, m > 1 ? "were" : "was", mi_name_list(who, m),
                   k, k != 1 ? "s" : "", k == 1 ? "s" : "");
  mi_warn(&c);

  double      *y = dt_doubles((size_t) k);
  const char **labels = s->of.labels ? (const char **) mi_alloc((size_t) k + 1, sizeof(char *)) : NULL;
  int         *rows = s->of.rows ? mi_int_alloc((size_t) k) : NULL;
  for (int i = 0; i < k; i++) { y[i] = s->y[kept[i]]; if (labels) labels[i] = s->of.labels[kept[i]]; if (rows) rows[i] = s->of.rows[kept[i]]; }
  s->y = y; s->of.labels = labels; s->of.rows = rows; s->of.n = k;
  for (int j = 0; j < 3; j++) if (!s->of.data.node && v[j]) {
    mi_node *x = bare(mi_take(v[j], kept, k));
    if (labels) mi_node_set_attr(NULL, x, "names", mi_strings(labels, k));
    var[j] = x;
  }
}

static mi_node *some_factor (const mi_factor_t *g, const int *at, int n) {
  mi_factor_t r = *g;
  r.n = n; r.ordered = 0; r.names = NULL;
  r.code = mi_int_alloc((size_t) n);
  for (int i = 0; i < n; i++) r.code[i] = at ? g->code[at[i]] : g->code[i];
  return mi_factor_node(&r);
}

static mi_node *run_volatility (const mi_node *args) {

  static const char *const KIND[] = { "volatility", NULL }, *const CLS[] = { "mieco", NULL };
  static const char *const GLOBAL[] = { "mean", "sd", "lower_3sd", "lower_2sd", "upper_2sd", "upper_3sd", NULL };
  mi_frame_t f;
  samples_t  s;
  meta_t     m;
  double     conf, boots;
  mi_frame_begin(&f, "volatility", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  mi_check_arg(&f, "seed");
  if (!mi_one_number(mi_frame_value(&f, "conf_level"), &conf) || conf <= 0 || conf >= 1) mi_input_error("conf_level", NULL, "`conf_level` must be a number strictly between 0 and 1.");
  if (!mi_one_number(mi_frame_value(&f, "n_bootstraps"), &boots) || !mi_isfinite(boots) || boots < 1 || floor(boots) != boots || boots > 1e7)
    mi_input_error("n_bootstraps", NULL, "`n_bootstraps` must be a whole number from 1 to 1e7.");
  read_x(&f, 0, &s);
  const mi_node *var[3] = { mi_frame_value(&f, "subjects"), mi_frame_value(&f, "states"), mi_frame_value(&f, "groups") };
  drop_missing(&s, var);
  read_meta(&s, var[0], var[1], 1, &m);
  const char *group = NULL;
  int         n = s.of.n, T;
  mi_factor_t g;
  mi_factor_read(IS_NULL(var[2]) ? mi_string("all") : variable(var[2], "groups", &s, &group), "groups", &g);
  if (IS_NULL(var[2])) { g.n = n; g.code = mi_int_alloc((size_t) n); memset(g.code, 0, ((size_t) n + 1) * sizeof(int)); }

  // Each group at each state, those that have samples: the mean of its values, in
  // the samples' order, how many, and Vega's bootstrap interval.
  int    *ti = mi_int_alloc((size_t) n);
  double *u  = mi_sort_unique(m.states, n, &T, ti), *vals = dt_doubles((size_t) n);
  int     C  = g.n_levels * T, *size = mi_int_alloc((size_t) C), *pos = mi_int_alloc((size_t) C + 1), *gi = mi_int_alloc((size_t) C), *si = mi_int_alloc((size_t) C), nc = 0, k = 0;
  memset(size, 0, ((size_t) C + 1) * sizeof(int));
  for (int i = 0; i < n; i++) size[g.code[i] * T + ti[i]]++;
  pos[0] = 0;
  for (int c = 0; c < C; c++) {
    if (!size[c]) continue;
    for (int i = 0; i < n; i++) if (g.code[i] * T + ti[i] == c && !mi_isnan(s.y[i])) vals[k++] = s.y[i];
    gi[nc] = c / T; si[nc] = c % T;
    pos[++nc] = k;
  }
  double  *ci = dt_doubles(2 * (size_t) nc);
  mi_node *means = mi_df_new(nc), *col[4], *count = mi_node_new(mi_result_pool(), MI_T_INTEGER, (size_t) nc);
  volatility_ci(nc, vals, pos, (int) boots, f.seed, 0, 1 - conf, ci);
  for (int c = 0; c < 4; c++) col[c] = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) nc);
  for (int c = 0; c < nc; c++) {
    int q = pos[c + 1] - pos[c];
    count->v.i[c]  = q;
    col[0]->v.d[c] = u[si[c]];
    col[1]->v.d[c] = q ? mi_sum(vals + pos[c], (size_t) q, 0) / q : MI_NA_REAL;
    col[2]->v.d[c] = ci[2 * c];
    col[3]->v.d[c] = ci[2 * c + 1];
  }
  mi_factor_t cells = g;
  cells.n = nc; cells.code = gi;
  static const char *const COLUMNS[] = { "state", "mean", "lower", "upper" };
  mi_df_add(means, "group", some_factor(&cells, NULL, nc));
  for (int c = 0; c < 4; c++) mi_df_add(means, COLUMNS[c], col[c]);
  mi_df_add(means, "n", count);
  mi_df_built(means);

  // The global mean and control limits.
  double *sq = dt_doubles((size_t) n), mean = MI_NA_REAL, sd = MI_NA_REAL;
  k = 0;
  for (int i = 0; i < n; i++) if (!mi_isnan(s.y[i])) vals[k++] = s.y[i];
  if (k) {
    mean = mi_sum(vals, (size_t) k, 0) / k;
    for (int i = 0; i < k; i++) sq[i] = (vals[i] - mean) * (vals[i] - mean);
    sd = k > 1 ? sqrt(mi_sum(sq, (size_t) k, 0) / (k - 1)) : 0;
  }
  const double limits[6] = { mean, sd, mean - 3 * sd, mean - 2 * sd, mean + 2 * sd, mean + 3 * sd };
  mi_node *global = dt_nums(limits, 6);
  mi_set(global, "names", mi_words(GLOBAL));

  // Each subject's trajectory.
  mi_node *traj = NULL;
  if (m.subjects) {
    mi_factor_t sub;
    mi_factor_read(m.subjects, "subjects", &sub);
    double  *code = dt_doubles((size_t) n);
    int     *o = mi_int_alloc((size_t) n), *place = mi_int_alloc((size_t) n);
    for (int i = 0; i < n; i++) code[i] = sub.code[i];
    mi_key_t keys[2] = { { code, NULL, 0 }, { m.states, NULL, 0 } };
    mi_order(keys, 2, n, o, mi_int_alloc((size_t) n));
    const char **who = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
    mi_node *st = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) n), *y = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) n);
    for (int i = 0; i < n; i++) { place[i] = o[i] + 1; if (s.of.labels) who[i] = s.of.labels[o[i]]; st->v.d[i] = m.states[o[i]]; y->v.d[i] = s.y[o[i]]; }
    traj = mi_df_new(n);
    mi_df_add(traj, "sample",  s.of.labels ? mi_strings(who, n) : mi_ints(place, n));
    mi_df_add(traj, "subject", mi_result_node(bare(mi_take(m.subjects, o, n))));
    mi_df_add(traj, "group",   some_factor(&g, o, n));
    mi_df_add(traj, "state",   st);
    mi_df_add(traj, "value",   y);
    mi_df_built(traj);
  }

  mi_node   *out   = mi_list(3, "means", means, "global", global, "trajectories", traj);
  mi_stamp_t stamp = { KIND, LIST, "Volatility", NULL, NULL, NULL };
  mi_set(out, "class",        mi_words(CLS));
  mi_set(out, "conf_level",   mi_result_node(mi_frame_value(&f, "conf_level")));
  mi_set(out, "n_bootstraps", mi_int((int) boots));
  mi_stamp(&f, out, &stamp);
  if (s.name)   mi_set_mieco(out, "ylab",   mi_string(s.name));
  if (m.column) mi_set_mieco(out, "xlab",   mi_string(m.column));
  if (group)    mi_set_mieco(out, "legend", mi_string(group));
  return out;
}

static const mi_arg_t ARGS_VOLATILITY[] = {
  MI_ARG("x"), MI_ARG("subjects"), MI_ARG("states"), MI_ARG_NULL("groups"), MI_ARG_NULL("data"), MI_ARG_DBL("conf_level", 0.95), MI_ARG_INT("n_bootstraps", 1000),
  MI_ARG_INT("seed", 0), MI_ARG_NULL("split"), MI_ARGS_END };


//======================================================
// nmit()
//======================================================
static mi_node *run_nmit (const mi_node *args) {

  static const char *const KIND[] = { "dist", NULL };
  static const int CODES[] = { NMIT_KENDALL, NMIT_PEARSON, NMIT_SPEARMAN };
  mi_frame_t  f;
  samples_t   s;
  const char *own;
  mi_frame_begin(&f, "nmit", args);
  int method = mi_word_start(&f, "method", "kendall pearson spearman", '\''), nuclear = mi_word_start(&f, "matrix_norm", "frobenius nuclear", '\'');
  static const char *const CHECKS[] = { "counts", "margin", "norm", "pseudocount", "clust", "cpus" };
  for (int k = 0; k < 6; k++) mi_check_arg(&f, CHECKS[k]);
  mi_check_values(&f, MI_V_FINITE | MI_V_SUMMED);
  const mi_node *ids = mi_table_names(&f.counts, f.margin);
  memset(&s, 0, sizeof(s));
  s.f = &f;
  s.of.n = mi_n_samples(&f); s.of.labels = ids ? ids->v.s : NULL; s.of.ref = "`counts`";
  mi_samples_data(&f, &s.of);
  mi_factor_t g;
  mi_factor_read(variable(mi_frame_value(&f, "subjects"), "subjects", &s, &own), "subjects", &g);
  int S = g.n_levels, *ns = mi_int_alloc((size_t) S), few = 0;
  if (S < 2) mi_input_error("subjects", NULL, "`subjects` must have at least 2 subjects.");
  memset(ns, 0, ((size_t) S + 1) * sizeof(int));
  for (int i = 0; i < s.of.n; i++) ns[g.code[i]]++;
  const char *list = "";
  for (int k = 0; k < S; k++) if (ns[k] < 3) list = mi_text("%s%s'%s' (%d)", list, few++ ? ", " : "", g.levels[k], ns[k]);
  if (few)
    dt_warning(mi_text("%d subject%s %s fewer than 3 samples, so %s correlations are only +/-1 or 0: %s.", few, few == 1 ? "" : "s", few == 1 ? "has" : "have", few == 1 ? "its" : "their", list));
  double D = mi_n_features(&f), mb = S * D * (D + 1) / 2 * 8 / 1e6;
  if (mb > 500) // # nocov start: needs gigabytes of correlations to test
    mi_warning("nmit() keeps every subject's correlations: %.0f MB for %d subjects and %d features. Consider filtering out rare features first.", mb, S, (int) D); // # nocov end

  double *d = dt_doubles((size_t) S * (size_t) (S - 1) / 2);
  init_n_ptrs(20);
  nmit_dist(mi_table_matrix(&f.counts, f.margin), f.norm, f.pseudocount, g.code, S, CODES[method], nuclear + 1, f.cpus, d);   // (Frees the table.)
  mi_node   *out   = mi_assoc_new("nmit", d, S, mi_strings(g.levels, S), 0);
  mi_stamp_t stamp = { KIND, KIND, "NMIT Distance", NULL, NULL, f.norm == NORM_NONE ? NULL : mi_norm_id(f.norm) };
  mi_stamp(&f, out, &stamp);
  mi_dist_clust(&f, out);
  return out;
}

static const mi_arg_t ARGS_NMIT[] = {
  MI_ARG("counts"), MI_ARG("subjects"), MI_ARG_NULL("data"), MI_ARG_STR("method", "kendall"), MI_ARG_STR("matrix_norm", "frobenius"), MI_ARG_INT("margin", 1),
  MI_ARG_STR("norm", "percent"), MI_ARG_STR("pseudocount", "auto"), MI_ARG_NULL("clust"), MI_ARG_CPUS, MI_ARGS_END };


//======================================================
// feature_volatility() (R/feature_volatility.r)
//======================================================
#define FV_SPLIT_STREAM 4611967493404098560.0   // 2^62 + 2^48

// fv_stats(): of n values `v`, the changes of their mean from state to state (codes
// `si`, of T), and their spread.
static void change_stats (const double *v, const int *si, int n, int T, double *work, double *out) {
  double *sm = dt_doubles((size_t) T), *d = dt_doubles((size_t) T), gm, gv;
  for (int t = 0; t < T; t++) {
    int m = 0;
    for (int i = 0; i < n; i++) if (si[i] == t) work[m++] = v[i];
    sm[t] = mi_sum(work, (size_t) m, 0) / m;
  }
  for (int up = 0; up < 2; up++) {
    int m = 0;
    for (int t = 1; t < T; t++) { double x = sm[t] - sm[t - 1]; if (up ? x > 0 : x < 0) d[m++] = x; }
    out[up] = mi_sum(d, (size_t) m, 0);
  }
  gm = mi_sum(v, (size_t) n, 0) / n;
  for (int i = 0; i < n; i++) work[i] = (gm - v[i]) * (gm - v[i]);
  gv = mi_sum(work, (size_t) n, 0) / (n - 1);
  out[2] = out[0] + out[1];
  out[3] = gv;
  out[4] = gm;
  out[5] = mi_median(v, n, 0, work);
  out[6] = sqrt(gv);
  out[7] = out[6] / gm;
}

static mi_node *run_feature_volatility (const mi_node *args) {

  static const char *const COUNTS[] = { "counts", NULL }, *const VARS[] = { "subjects", "states", "groups", NULL }, *const CHECKS[] = { "counts", "margin", "seed", "cpus" };
  static const char *const SETTINGS = "max_features min_samples_leaf min_samples_split max_depth criterion max_samples n_folds keep_forest";
  static const char *const KIND[] = { "feature_volatility", NULL };
  mi_frame_t f;
  samples_t  s;
  meta_t     m;
  mi_dims_t  d;
  mi_frame_begin(&f, "feature_volatility", args);
  mi_na_rule(&f, COUNTS, VARS, 0);
  for (int k = 0; k < 4; k++) mi_check_arg(&f, CHECKS[k]);

  // `...`: settings of the forest.
  size_t         n_dots = f.dots ? f.dots->n : 0;
  const mi_node *dn = f.dots ? mi_node_attr(f.dots, "names") : NULL;
  if (n_dots) {
    mi_names_t  bad = { NULL, 0, 0 }, all = { NULL, 0, 0 };
    const char *list = "";
    int         twice = 0;
    for (size_t k = 0; k < n_dots; k++) if (!dn || !dn->v.s[k] || !*dn->v.s[k]) mi_input_error(NULL, NULL, "Arguments in `...` must be named: they are settings of the forest.");
    for (size_t k = 0; k < n_dots; k++) {
      int known = 0;
      for (int w = 0; !known && mi_word(SETTINGS, w); w++) known = strcmp(mi_word(SETTINGS, w), dn->v.s[k]) == 0;
      if (!known) mi_names_add(&bad, dn->v.s[k]);
      if (mi_names_find(&all, dn->v.s[k]) >= 0) twice = 1;
      mi_names_add(&all, dn->v.s[k]);
    }
    for (int w = 0; mi_word(SETTINGS, w); w++) list = mi_text("%s%s`%s`", list, w ? ", " : "", mi_word(SETTINGS, w));
    if (bad.n) mi_input_error(NULL, NULL, "Unknown argument%s %s. `...` takes these settings of random_forest(): %s.", bad.n > 1 ? "s" : "", mi_name_list(bad.s, bad.n), list);
    if (twice) mi_input_error(NULL, NULL, "Arguments in `...` must not be repeated.");
  }

  double         most, size, step, folds = 0, conf, boots;
  const mi_node *x = mi_frame_value(&f, "n_features"), *rf = mi_frame_value(&f, "rfe"), *imp = mi_frame_value(&f, "importance"), *groups = mi_frame_value(&f, "groups");
  if (!mi_one_number(x, &most) || most < 1 || (mi_isfinite(most) && floor(most) != most)) mi_input_error("n_features", NULL, "`n_features` must be a whole number, at least 1, or `Inf`.");
  if (!mi_one_number(mi_frame_value(&f, "test_size"), &size) || size < 0 || size >= 1) mi_input_error("test_size", NULL, "`test_size` must be a number from 0 up to (not including) 1.");
  if (IS_NULL(rf) || rf->type != MI_T_LOGICAL || rf->n != 1 || rf->v.i[0] == MI_NA_INT) mi_input_error("rfe", NULL, "`rfe` must be TRUE or FALSE.");
  int rfe = rf->v.i[0];
  if (!mi_one_number(mi_frame_value(&f, "rfe_step"), &step) || !mi_isfinite(step) || step <= 0 || (step >= 1 && floor(step) != step)) mi_input_error("rfe_step", NULL, "`rfe_step` must be a fraction below 1 or a whole number of features.");
  int chosen = mi_is_auto(mi_frame_value(&f, "rfe_folds"));
  if (!chosen && (!mi_one_number(mi_frame_value(&f, "rfe_folds"), &folds) || !mi_isfinite(folds) || folds < 2 || floor(folds) != folds || folds > 63)) mi_input_error("rfe_folds", NULL, "`rfe_folds` must be a whole number from 2 to 63.");
  int how = imp && imp->type == MI_T_STRING && !mi_node_inherits(imp, "factor") && imp->n == 1 ? mi_one_of(imp, "impurity permutation", 0) : -1;
  if (how < 0) mi_input_error("importance", NULL, "`importance` must be 'impurity' or 'permutation'.");
  if (!mi_one_number(mi_frame_value(&f, "conf_level"), &conf) || conf <= 0 || conf >= 1) mi_input_error("conf_level", NULL, "`conf_level` must be a number strictly between 0 and 1.");
  if (!mi_one_number(mi_frame_value(&f, "n_bootstraps"), &boots) || !mi_isfinite(boots) || boots < 1 || floor(boots) != boots || boots > 1e7)
    mi_input_error("n_bootstraps", NULL, "`n_bootstraps` must be a whole number from 1 to 1e7.");

  // The samples' subjects, states and groups.
  mi_dims_read(&f, &d);
  int n = d.n, p = d.p, G = 1, T;
  if (n < 2) mi_input_error("counts", NULL, "`counts` must have at least two samples.");
  memset(&s, 0, sizeof(s));
  s.f = &f;
  s.of.n = n; s.of.labels = d.samples && d.samples->n ? d.samples->v.s : NULL; s.of.ref = "`counts`";
  mi_samples_data(&f, &s.of);
  read_meta(&s, mi_frame_value(&f, "subjects"), mi_frame_value(&f, "states"), 1, &m);
  const char *group = NULL;
  mi_factor_t g;
  mi_factor_read(IS_NULL(groups) ? mi_string("all") : variable(groups, "groups", &s, &group), "groups", &g);
  if (IS_NULL(groups)) { g.n = n; g.code = mi_int_alloc((size_t) n); memset(g.code, 0, ((size_t) n + 1) * sizeof(int)); }
  G = g.n_levels;
  const char **who = (const char **) mi_alloc((size_t) n + 1, sizeof(char *)), **feats = (const char **) mi_alloc((size_t) p + 1, sizeof(char *));
  for (int i = 0; i < n; i++) who[i] = s.of.labels ? s.of.labels[i] : mi_text("%d", i + 1);
  for (int j = 0; j < p; j++) feats[j] = d.features && d.features->n ? d.features->v.s[j] : mi_text("F%d", j + 1);

  // The split (scikit-learn's ShuffleSplit): the first ceil(test_size * n) of a
  // random permutation are held out.
  int n_test = (int) ceil(size * n), n_train = n - n_test, *perm = mi_int_alloc((size_t) n);
  if (n_train < 2) mi_input_error("test_size", NULL, "`test_size` (%s) leaves fewer than two of the %d samples to train on.", mi_format(size), n);
  for (int i = 0; i < n; i++) perm[i] = i;
  if (n_test) rf_shuffle(perm, n, (uint64_t) f.seed, (uint64_t) FV_SPLIT_STREAM);
  if (rfe && chosen) {
    int k = n_train / 2 < 5 ? n_train / 2 : 5;
    if (k < 2) k = 2;
    folds = k;
    mi_say_chosen(&f, "rfe_folds", mi_text("rfe_folds = %d%s.", k, k < 5 ? mi_text(": the training set has %d samples", n_train) : ""), mi_int(k));
  }

  // The forest, on the training samples: random_forest() with the arguments that
  // both have, those in `...`, and its own for a regression on the states.
  mi_frame_t      h = f;
  const mi_arg_t *takes = mi_fn_args("random_forest");
  h.dots   = NULL;
  h.table  = takes;
  for (h.n_args = 0; takes[h.n_args].name; h.n_args++) {
    const char    *nm = takes[h.n_args].name;
    const mi_node *v = mi_frame_value(&f, nm);
    if (strcmp(nm, "y") == 0) v = mi_node_wrap(NULL, MI_T_DOUBLE, m.states, (size_t) n);
    else if (strcmp(nm, "data") == 0) v = mi_node_null(NULL);
    else if (strcmp(nm, "max_features") == 0) v = mi_string("all");
    else if (strcmp(nm, "criterion") == 0) v = mi_string("squared_error");
    else if (strcmp(nm, "n_folds") == 0) v = mi_int(0);
    else if (!v) v = mi_arg_default(&takes[h.n_args]);
    for (size_t k = 0; k < n_dots; k++) if (strcmp(dn->v.s[k], nm) == 0) v = f.dots->v.list[k];
    h.value[h.n_args] = v;
    h.given[h.n_args] = 0;
  }
  mi_forest_opts_t o = { perm + n_test, n_train, (int) folds, rfe ? step : 0, 0, NULL, NULL, NULL };
  mi_node         *fit = mi_forest_run(&h, &o);
  f.kept = h.kept; f.kept_last = h.kept_last; f.said = h.said;

  // The most important features, and their relative abundances.
  const mi_node *tab = mi_node_get(fit, "importance"), *by = mi_node_get(tab, "feature"), *top = mi_node_get(tab, how ? "permutation" : "impurity");
  int           *of, *at = mi_int_alloc((size_t) p), *place = mi_int_alloc((size_t) p), J = 0;
  double        *imps = dt_doubles((size_t) p);
  mi_match_names(by->v.s, p, feats, p, &of);
  for (int j = 0; j < p && J < most; j++) {
    if (o.rfe && mi_node_get(o.rfe, "ranking")->v.i[of[j] < 0 ? 0 : of[j]] != 1) continue;
    imps[J] = top->v.d[j];
    at[J++] = of[j];
  }
  double *rel = dt_doubles((size_t) n * (size_t) J);
  memset(rel, 0, ((size_t) n * (size_t) J + 1) * sizeof(double));
  for (int j = 0; j < p; j++) place[j] = -1;
  const char **names = (const char **) mi_alloc((size_t) J + 1, sizeof(char *));
  for (int k = 0; k < J; k++) { if (at[k] >= 0) place[at[k]] = k; names[k] = at[k] < 0 ? NULL : feats[at[k]]; }
  init_n_ptrs(10);
  ecomatrix_t *em = mi_table_matrix(&f.counts, f.margin);
  normalize(em, NORM_PERCENT, f.cpus, 0, NULL);
  for (int i = 0; i < n; i++) for (int e = em->pos_vec[i]; e < em->pos_vec[i + 1]; e++) { int k = place[em->otu_vec[e]]; if (k >= 0) rel[(size_t) i + (size_t) k * n] = em->val_vec[e]; }
  free_all();

  int    *ti = mi_int_alloc((size_t) n);
  double *u  = mi_sort_unique(m.states, n, &T, ti), *st8 = dt_doubles(8 * (size_t) J), *work = dt_doubles((size_t) n);
  for (int k = 0; k < J; k++) { void *mark = mi_mark(); change_stats(rel + (size_t) k * n, ti, n, T, work, st8 + 8 * (size_t) k); mi_release(mark); }
  static const char *const STATS[] = { "cumulative_avg_decrease", "cumulative_avg_increase", "net_avg_change", "global_variance", "global_mean", "global_median", "global_sd", "global_cv" };
  mi_node *features = mi_df_new(J);
  mi_df_add(features, "feature",    mi_strings(names, J));
  mi_df_add(features, "importance", mi_numbers(imps, J, NULL));
  for (int c = 0; c < 8; c++) {
    mi_node *v = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) J);
    for (int k = 0; k < J; k++) v->v.d[k] = st8[8 * (size_t) k + c];
    mi_df_add(features, STATS[c], v);
  }
  mi_df_built(features);

  // The chart's means and intervals (long_vol_cells()): cell c of feature k draws
  // from stream 2^52 + k * cells + c.
  int C = G * T, *in = mi_int_alloc((size_t) C), *cell = mi_int_alloc((size_t) C), *start = mi_int_alloc((size_t) C + 1), *order = mi_int_alloc((size_t) n), nc = 0;
  memset(start, 0, ((size_t) C + 2) * sizeof(int));
  for (int i = 0; i < n; i++) start[g.code[i] * T + ti[i] + 1]++;
  for (int c = 0; c < C; c++) { if (start[c + 1]) cell[nc++] = c; start[c + 1] += start[c]; in[c] = start[c]; }
  for (int i = 0; i < n; i++) order[in[g.code[i] * T + ti[i]]++] = i;
  double rows = (double) nc * J;
  if (rows * n / nc > INT_MAX) mi_error("The table of the features' means would be too large."); // # nocov
  int     R = nc * J, *pos = mi_int_alloc((size_t) R + 1), *count = mi_int_alloc((size_t) R), *gi = mi_int_alloc((size_t) R);
  double *vals = dt_doubles((size_t) n * (size_t) J), *ci = dt_doubles(2 * (size_t) R);
  const char **variable_of = (const char **) mi_alloc((size_t) R + 1, sizeof(char *));
  pos[0] = 0;
  for (int k = 0, e = 0, r = 0; k < J; k++) for (int c = 0; c < nc; c++, r++) {
    for (int i = start[cell[c]]; i < start[cell[c] + 1]; i++) vals[e++] = rel[(size_t) order[i] + (size_t) k * n];
    pos[r + 1] = e;
    count[r]   = pos[r + 1] - pos[r];
    gi[r]      = cell[c] / T;
    variable_of[r] = names[k];
  }
  volatility_ci(R, vals, pos, (int) boots, f.seed, (uint64_t) 1 << 52, 1 - conf, ci);
  mi_node    *means = mi_df_new(R), *col[4];
  mi_factor_t cells = g;
  static const char *const COLUMNS[] = { "state", "mean", "lower", "upper" };
  for (int c = 0; c < 4; c++) col[c] = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) R);
  for (int r = 0; r < R; r++) {
    col[0]->v.d[r] = u[cell[r % nc] % T];
    col[1]->v.d[r] = mi_sum(vals + pos[r], (size_t) count[r], 0) / count[r];
    col[2]->v.d[r] = ci[2 * r];
    col[3]->v.d[r] = ci[2 * r + 1];
  }
  cells.n = R; cells.code = gi;
  mi_df_add(means, "feature", mi_strings(variable_of, R));
  mi_df_add(means, "group",   some_factor(&cells, NULL, R));
  for (int c = 0; c < 4; c++) mi_df_add(means, COLUMNS[c], col[c]);
  mi_df_add(means, "n", mi_ints(count, R));

  // Samples, held-out predictions and performance.
  const char **set = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
  for (int i = 0; i < n; i++) set[perm[i]] = i < n_test ? "test" : "train";
  mi_node *samples = mi_df_new(n), *predictions = NULL;
  mi_df_add(samples, "sample", mi_strings(who, n));
  if (m.subjects) mi_df_add(samples, "subject", mi_result_node(bare(m.subjects)));
  mi_df_add(samples, "group", some_factor(&g, NULL, n));
  mi_df_add(samples, "state", mi_numbers(m.states, n, NULL));
  mi_df_add(samples, "set",   mi_strings(set, n));
  static const char *const PERFORMANCE[] = { "mse", "r_squared", "slope", "intercept", "r", "oob_r_squared" };
  double perf[6];
  for (int e = 0; e < 5; e++) perf[e] = MI_NA_REAL;
  const mi_node *was = mi_node_get(fit, "performance");
  perf[5] = was->v.d[was->n - 1];
  if (o.n_out) {
    double      *obs = dt_doubles((size_t) o.n_out);
    const char **out = (const char **) mi_alloc((size_t) o.n_out + 1, sizeof(char *));
    for (int i = 0; i < o.n_out; i++) { obs[i] = m.states[o.out[i]]; out[i] = who[o.out[i]]; }
    predictions = mi_df_new(o.n_out);
    mi_df_add(predictions, "sample",    mi_strings(out, o.n_out));
    mi_df_add(predictions, "observed",  mi_numbers(obs, o.n_out, NULL));
    mi_df_add(predictions, "predicted", mi_numbers(o.value, o.n_out, NULL));
    mi_df_built(predictions);
    perf[0] = mi_mean_square(o.value, obs, o.n_out);
    perf[1] = mi_r_squared(obs, o.value, o.n_out);
    mi_line_fit(obs, o.value, o.n_out, &perf[2], &perf[3], &perf[4]);
  }

  const mi_node *ids = s.of.labels ? mi_strings(who, n) : NULL;
  mi_node *out = mi_list(8, "features", features, "means", means, "abundances", mi_named_matrix(rel, n, J, ids, mi_strings(names, J)), "samples", samples, "predictions", predictions,
                         "performance", mi_named_numbers(perf, PERFORMANCE, 6), "rfe", o.rfe, "forest", fit);
  mi_stamp_t stamp = { KIND, LIST, "Feature Volatility", NULL, NULL, h.norm == NORM_NONE ? NULL : mi_norm_id(h.norm) };
  mi_stamp(&f, out, &stamp);
  mi_set(out, "method",       mi_string("feature_volatility"));
  mi_set(out, "conf_level",   mi_result_node(mi_frame_value(&f, "conf_level")));
  mi_set(out, "n_bootstraps", mi_int((int) boots));
  mi_set(out, "test_size",    mi_result_node(mi_frame_value(&f, "test_size")));
  if (m.column) mi_set_mieco(out, "xlab",   mi_string(m.column));
  if (group)    mi_set_mieco(out, "legend", mi_string(group));
  mi_mieco_last(out);
  return out;
}

static const mi_arg_t ARGS_FEATURE_VOLATILITY[] = {
  MI_ARG("counts"), MI_ARG("subjects"), MI_ARG("states"), MI_ARG_NULL("groups"), MI_ARG_NULL("data"), MI_ARG_INT("n_features", 100), MI_ARG_DBL("test_size", 0.2), MI_ARG_LGL("rfe", 0),
  MI_ARG_DBL("rfe_step", 0.05), MI_ARG_STR("rfe_folds", "auto"), MI_ARG_STR("importance", "impurity"), MI_ARG_INT("margin", 1), MI_ARG_STR("norm", "percent"), MI_ARG_STR("pseudocount", "auto"),
  MI_ARG_INT("n_trees", 100), MI_ARG_DBL("conf_level", 0.95), MI_ARG_INT("n_bootstraps", 1000), MI_ARG_INT("seed", 0), MI_ARG_CPUS, MI_ARG("..."), MI_ARGS_END };


//======================================================
// dysbiosis_score()
//======================================================
static mi_node *run_dysbiosis (const mi_node *args) {

  static const char *const DM[] = { "dm", NULL }, *const VARS[] = { "groups", "subjects", NULL }, *const KIND[] = { "dysbiosis_score", "alpha", NULL };
  mi_frame_t f;
  dt_dist_t  d;
  mi_frame_begin(&f, "dysbiosis_score", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  double q       = mi_limits(&f, "quantile", 0, 1, 0);
  int    average = mi_word_start(&f, "average", "median mean", '\'');
  if (IS_NULL(mi_frame_value(&f, "groups"))) mi_input_error("groups", NULL, "`groups` is required: one value per sample, or a column name of `data`.");
  if (!mi_frame_value(&f, "control")) mi_input_error("control", NULL, "`control` is required: the value of `groups` that marks the control samples, such as \"healthy\".");
  mi_na_rule(&f, DM, VARS, 0);
  dt_dm(&f, 2, &d);

  int            n = d.n, has = 0, *is = mi_int_alloc((size_t) n), *sc = NULL;
  mi_variable_t  v;
  mi_factor_t    g, sub;
  mi_test_groups(&f, d.labels, n, "`dm`", &v);
  mi_factor_read(v.values, "groups", &g);
  const mi_node *subjects = mi_sample_values(&f, "subjects", d.labels, n, "`dm`"), *control = mi_frame_value(&f, "control");
  if (subjects) { mi_factor_read(subjects, "subjects", &sub); sc = sub.code; }

  // The controls.
  const char **text = mi_labels(v.values), *one = mi_is_atomic(control) && control->n == 1 && !mi_is_missing(control, 0) ? mi_labels(control)[0] : NULL;
  for (int i = 0; i < n; i++) has |= is[i] = one && text[i] && strcmp(text[i], one) == 0;
  if (!has) {
    const char **vals = (const char **) mi_alloc((size_t) g.n_levels + 1, sizeof(char *));
    memcpy(vals, g.levels, (size_t) g.n_levels * sizeof(char *));
    if (!mi_node_inherits(v.values, "factor")) qsort(vals, (size_t) g.n_levels, sizeof(char *), mi_cmp_text);
    mi_input_error("control", NULL, "`control` must be one of the values of `groups`: %s.", mi_name_list(vals, g.n_levels));
  }

  // ds_scores(): each sample's median (or mean) distance to the controls, without
  // itself and those of its own subject.
  double *score = dt_doubles((size_t) n), *own = dt_doubles((size_t) n), *work = dt_doubles((size_t) n), cutoff = MI_NA_REAL;
  int     m = 0;
  for (int i = 0; i < n; i++) {
    int k = 0;
    for (int j = 0; j < n; j++) if (is[j] && j != i && !(sc && sc[j] == sc[i])) own[k++] = d.dm[dt_pair(n, i, j)];
    score[i] = !k ? MI_NA_REAL : average ? mi_mean(own, (size_t) k, 0) : mi_median(own, k, 0, work);
  }
  for (int i = 0; i < n; i++) if (is[i] && !mi_isnan(score[i])) own[m++] = score[i];
  if (m) mi_quantile(own, m, &q, 1, &cutoff, work);
  else mi_warning("No control has a score, so the cut-off and `dysbiotic` are NA: a control's score needs a control %s", sc ? "of another subject." : "other than itself.");

  mi_node *out = dt_nums(score, (size_t) n), *names = d.labels ? mi_strings(d.labels, n) : NULL, *dys = mi_node_new(mi_result_pool(), MI_T_LOGICAL, (size_t) n), *grp;
  for (int i = 0; i < n; i++) dys->v.i[i] = mi_isnan(score[i]) || mi_isnan(cutoff) ? MI_NA_INT : score[i] > cutoff;
  if (mi_node_inherits(v.values, "factor")) grp = mi_result_node(bare(mi_factor_node(&g)));   // Without the levels that none has.
  else                                      grp = mi_result_node(bare(v.values));
  mi_set(out, "names", names);
  mi_set(dys, "names", names);
  mi_set(grp, "names", names);
  const char *base = mi_word("median mean", average);
  mi_set(out, "method",    mi_string("dysbiosis_score"));
  mi_set(out, "cutoff",    mi_node_double(mi_result_pool(), cutoff));
  mi_set(out, "quantile",  mi_result_node(mi_frame_value(&f, "quantile")));
  mi_set(out, "average",   mi_string(base));
  mi_set(out, "control",   mi_node_inherits(control, "factor") ? mi_string(one) : mi_result_node(control));
  mi_set(out, "groups",    grp);
  mi_set(out, "dysbiotic", dys);
  mi_stamp_t stamp = { KIND, LIST, mi_title_of("Dysbiosis Score", d.title), NULL, NULL, NULL };
  mi_stamp(&f, out, &stamp);
  return out;
}

// as.data.frame() of one.
const mi_node *mi_dysbiosis_table (const mi_node *fit) {
  const mi_node *names = mi_node_attr(fit, "names"), *grp = mi_node_attr(fit, "groups");
  int            n = (int) fit->n;
  const char   **id = (const char **) mi_alloc((size_t) n + 1, sizeof(char *)), **text = mi_labels(grp), *control = mi_labels(mi_node_attr(fit, "control"))[0];
  mi_node       *df = mi_df_new(n), *is = mi_node_new(mi_result_pool(), MI_T_LOGICAL, (size_t) n), *cut = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) n);
  for (int i = 0; i < n; i++) {
    id[i]       = names ? names->v.s[i] : mi_text("%d", i + 1);
    is->v.i[i]  = strcmp(text[i], control) == 0;
    cut->v.d[i] = mi_node_attr(fit, "cutoff")->v.d[0];
  }
  mi_df_add(df, "sample",          mi_strings(id, n));
  mi_df_add(df, "group",           mi_result_node(bare(grp)));
  mi_df_add(df, "control",         is);
  mi_df_add(df, "dysbiosis_score", dt_nums(fit->v.d, (size_t) n));
  mi_df_add(df, "dysbiotic",       mi_result_node(bare(mi_node_attr(fit, "dysbiotic"))));
  mi_df_add(df, "cutoff",          cut);   // (split_dysbiosis_columns())
  return df;
}

static const mi_arg_t ARGS_DYSBIOSIS[] = {
  MI_ARG("dm"), MI_ARG("groups"), MI_ARG("control"), MI_ARG_NULL("data"), MI_ARG_NULL("subjects"), MI_ARG_DBL("quantile", 0.9), MI_ARG_STR("average", "median"),
  MI_ARG_NULL("split"), MI_ARGS_END };


//======================================================
// subject_summary() (R/subject_summary.r)
//======================================================
enum { S_MEAN, S_SLOPE, S_AUC, S_CHANGE };

static double total (const double *x, int n) { return mi_sum(x, (size_t) n, 0); }

// One subject's n values y at the times t (`time`: t is there): their mean, or
// the slope, the area under them for each unit of time, or the change since
// `base` (NULL: the first time). `w`: 4 n.
static double summary_of (const double *y, const double *t, int n, int measure, const double *base, double *w) {
  double *a = w + n, *u = a + n, *v = u + n;
  if (!n) return MI_NA_REAL;
  if (measure == S_MEAN) return total(y, n) / n;
  int T, *at = mi_int_alloc((size_t) n);
  const double *times = mi_sort_unique(t, n, &T, at);
  if (measure == S_SLOPE) {
    if (T < 2) return MI_NA_REAL;
    double tm = total(t, n) / n, ym = total(y, n) / n;
    for (int i = 0; i < n; i++) { double c = t[i] - tm; w[i] = c * (y[i] - ym); a[i] = c * c; }
    return total(w, n) / total(a, n);
  }
  // Replicates at one time averaged, in time order.
  for (int k = 0; k < T; k++) {
    int m = 0;
    for (int i = 0; i < n; i++) if (at[i] == k) w[m++] = y[i];
    v[k] = total(w, m) / m;
  }
  if (measure == S_AUC) {
    if (T < 2) return MI_NA_REAL;
    for (int k = 1; k < T; k++) u[k - 1] = (times[k] - times[k - 1]) * (v[k] + v[k - 1]) / 2;
    return total(u, T - 1) / (times[T - 1] - times[0]);
  }
  int from = base ? -1 : 0;
  for (int k = 0; base && k < T; k++) if (times[k] == *base) from = k;
  return from < 0 || from == T - 1 ? MI_NA_REAL : v[T - 1] - v[from];
}

// Whether the values of column `v` are the same in all samples of each subject.
static int constant_within (const mi_node *v, const int *code, const int *first, int n) {
  for (int i = 0; i < n; i++) {
    size_t a = (size_t) i, b = (size_t) first[code[i]];
    int same = v->type == MI_T_DOUBLE ? v->v.d[a] == v->v.d[b] || (mi_isnan(v->v.d[a]) && mi_isnan(v->v.d[b]) && mi_is_na(v->v.d[a]) == mi_is_na(v->v.d[b]))
      : v->type == MI_T_STRING ? v->v.s[a] == v->v.s[b] || (v->v.s[a] && v->v.s[b] && strcmp(v->v.s[a], v->v.s[b]) == 0)
      : v->v.i[a] == v->v.i[b];
    if (!same) return 0;
  }
  return 1;
}

static mi_node *run_summary (const mi_node *args) {

  static const char *const X[] = { "x", NULL }, *const VARS[] = { "subjects", "states", NULL }, *const MEASURES[] = { "mean", "slope", "auc", "change" },
                    *const NEEDS[] = { "no values", "it needs two or more time points", "it needs two or more time points", "it needs a value at the baseline and at a later time point" };
  mi_frame_t   f;
  samples_t    s;
  mi_alpha_x_t x;
  double       base = 0;
  const char  *who, *when = NULL;
  mi_frame_begin(&f, "subject_summary", args);
  int            measure = mi_word_start(&f, "measure", "mean slope auc change", '\'');
  const mi_node *b = mi_frame_value(&f, "baseline");
  if (!IS_NULL(b)) {
    if (measure != S_CHANGE) mi_input_error("baseline", NULL, "`baseline` is for `measure = 'change'`.");
    if (!mi_one_number(b, &base) || !mi_isfinite(base)) mi_input_error("baseline", NULL, "`baseline` must be one number: one of the values of `states`.");
  }
  mi_na_rule(&f, X, VARS, 0);
  if (!mi_frame_value(&f, "x")) mi_error("argument \"x\" is missing, with no default");   // (R's own words.)
  mi_alpha_values(&f, &x);
  memset(&s, 0, sizeof(s));
  s.f = &f;
  s.of.n = x.n; s.of.labels = x.samples; s.of.ref = "`x`";
  mi_samples_data(&f, &s.of);

  int            n = x.n;
  const mi_node *subjects = variable(mi_frame_value(&f, "subjects"), "subjects", &s, &who), *states = mi_frame_value(&f, "states");
  const double  *t = NULL;
  if (IS_NULL(states)) {
    if (measure != S_MEAN) mi_input_error("states", NULL, "`states` is required for `measure = '%s'`: the time of each sample.%s", MEASURES[measure], mi_no_key(&f, "states"));
  }
  else {
    const mi_node *v = variable(states, "states", &s, &when);
    if (!mi_is_numeric(v)) mi_input_error("states", NULL, "`states` must be numeric, such as days or visit numbers.");
    int is = IS_NULL(b);
    t = mi_doubles(v);
    for (int i = 0; i < n; i++) if (!mi_isfinite(t[i])) mi_input_error("states", NULL, "`states` must be finite numbers.");
    if (who && when && strcmp(who, when) == 0) mi_input_error("subjects", NULL, "`subjects` and `states` must be different columns.");
    for (int i = 0; i < n; i++) is |= t[i] == base;
    if (!is) mi_input_error("baseline", NULL, "`baseline` must be one of the values of `states`: %s is not.", mi_format(base));
  }

  mi_factor_t g;
  mi_factor_read(subjects, "subjects", &g);
  int     S = g.n_levels, *first = mi_int_alloc((size_t) S), *size = mi_int_alloc((size_t) S), *start = mi_int_alloc((size_t) S), *in = mi_int_alloc((size_t) n), at = 0;
  double *y = dt_doubles((size_t) n), *u = dt_doubles((size_t) n), *w = dt_doubles(4 * (size_t) n);
  memset(size, 0, ((size_t) S + 1) * sizeof(int));
  for (int i = n - 1; i >= 0; i--) { first[g.code[i]] = i; size[g.code[i]]++; }
  for (int k = 0; k < S; k++) { start[k] = at; at += size[k]; }
  for (int i = 0; i < n; i++) in[start[g.code[i]]++] = i;   // Each subject's samples, in order: up to start[k], now.

  // Each subject's summary of each metric.
  mi_node **res = (mi_node **) mi_alloc((size_t) x.m + 1, sizeof(mi_node *));
  for (int j = 0; j < x.m; j++) {
    const double *v    = x.x + (size_t) j * (size_t) n;
    const char  **none = (const char **) mi_alloc((size_t) S + 1, sizeof(char *)), *name = mi_name_list(&x.metrics[j], 1);
    int           m = 0, n_none = 0;
    for (int i = 0; i < n; i++) m += mi_isnan(v[i]);
    if (m) mi_warning("Metric %s: %d sample%s with a missing or non-finite value (NA, NaN, or Inf) %s left out of %s summary.", name, m, m > 1 ? "s" : "", m > 1 ? "were" : "was",
                      m > 1 ? "their subjects'" : "its subject's");
    res[j] = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) S);
    for (int k = 0; k < S; k++) {
      void *mark = mi_mark();
      int   c    = 0;
      for (int a = start[k] - size[k]; a < start[k]; a++) if (!mi_isnan(v[in[a]])) { if (t) u[c] = t[in[a]]; y[c++] = v[in[a]]; }
      res[j]->v.d[k] = summary_of(y, u, c, measure, IS_NULL(b) ? NULL : &base, w);
      if (mi_isnan(res[j]->v.d[k])) none[n_none++] = g.levels[k];
      mi_release(mark);
    }
    if (n_none) mi_warning("Metric %s: %d subject%s too few values for `measure = '%s'` (%s), so %s summary is NA: %s.", name, n_none, n_none > 1 ? "s have" : " has",
                           MEASURES[measure], NEEDS[measure], n_none > 1 ? "their" : "its", mi_name_list(none, n_none));
  }

  // The table: the subject, `data`'s columns that are constant within each
  // subject, n_samples, the metrics.
  mi_node    *out = mi_df_new(S);
  mi_names_t  own = { NULL, 0, 0 }, twice = own;
  const char *scol = who ? who : "subject";
  mi_df_row_names(out, g.levels);
  if (mi_node_inherits(subjects, "factor")) {
    mi_factor_t each = g;
    int        *all  = mi_int_alloc((size_t) S);
    for (int k = 0; k < S; k++) all[k] = k;
    each.n = S; each.code = all; each.ordered = 0; each.names = NULL;
    mi_df_add(out, scol, mi_factor_node(&each));
  }
  else mi_df_add(out, scol, bare(mi_take(subjects, first, S)));
  mi_names_add(&own, scol);
  for (int j = -1; j < x.m; j++) {
    const char *nm = j < 0 ? "n_samples" : x.metrics[j];
    if (mi_names_find(&own, nm) >= 0) mi_names_add(&twice, nm); else mi_names_add(&own, nm);
  }
  if (twice.n) mi_input_error("x", NULL, "A metric of `x` has the name of another column of the result (%s): rename it.", mi_name_list(twice.s, twice.n));
  if (when) mi_names_add(&own, when);
  const mi_node *data = s.of.data.node;
  for (size_t k = 0; data && k < data->n; k++) {
    const char    *nm = mi_data_name(data, (int) k);
    const mi_node *v  = data->v.list[k];
    if (mi_names_find(&own, nm) >= 0) continue;
    mi_names_add(&own, nm);
    if (!mi_is_atomic(v) || mi_node_attr(v, "dim")) continue;
    v = mi_take(v, s.of.rows, n);
    if (constant_within(v, g.code, first, n)) mi_df_add(out, nm, bare(mi_take(v, first, S)));
  }
  mi_df_add(out, "n_samples", mi_ints(size, S));
  for (int j = 0; j < x.m; j++) mi_df_add(out, x.metrics[j], res[j]);
  mi_set(out, "measure",  mi_string(MEASURES[measure]));
  mi_set(out, "baseline", IS_NULL(b) ? NULL : mi_arg_node(&f, "baseline"));
  return out;
}

static const mi_arg_t ARGS_SUMMARY[] = {
  MI_ARG("x"), MI_ARG("subjects"), MI_ARG_NULL("states"), MI_ARG_NULL("data"), MI_ARG_STR("measure", "mean"), MI_ARG_NULL("baseline"), MI_ARGS_END };

const mi_fn_t FNS_LONGITUDINAL[] = {
  { "subject_summary", run_summary, ARGS_SUMMARY },
  { "first_differences", run_differences, ARGS_DIFFERENCES },
  { "first_distances",   run_distances,   ARGS_DISTANCES },
  { "volatility",        run_volatility,  ARGS_VOLATILITY },
  { "nmit",              run_nmit,        ARGS_NMIT },
  { "feature_volatility", run_feature_volatility, ARGS_FEATURE_VOLATILITY },
  { "dysbiosis_score",   run_dysbiosis,   ARGS_DYSBIOSIS },
  { NULL, NULL, NULL }
};
