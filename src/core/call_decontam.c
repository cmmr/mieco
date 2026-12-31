// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// decontam() and decontam_not() by name (plans/core_call.md, "Family B7, as
// built"): the arguments, the samples and the result, ported from mieco's own
// parts of R/decontam.r (MIT, the owner's). The sums and the scores, which
// are ported from decontam (Artistic License 2.0), are decontam.c's, with
// its notice. And plot_frequency(), the table that it draws (call_drawn.h; the lines
// are drawn by plot_fitted.c), from mieco's own R code too.

#include "assoc.h"
#include "call.h"
#include "call_drawn.h"
#include "call_tables.h"
#include "da_tests.h"
#include "decontam.h"
#include "dist.h"
#include "moxi_read.h"   // mi_is_category()
#include "normalize.h"
#include "study_keys.h"

enum { FREQUENCY = 1, PREVALENCE = 2 };

// What the two share.
typedef struct {
  mi_frame_t      f;
  mi_samples_of_t s;
  int             D, B, batched, n_neg, n_pos;
  mi_node        *table;          // Its first five columns.
  double         *p[2], *by[2];   // Of the two tests, a feature's and (B x D) its batches'.
  const char    **lev, **features;
} decontam_t;

static double na_of (double x) { return mi_isnan(x) ? MI_NA_REAL : x; }

// decontam_input()
static void read_input (decontam_t *d) {
  mi_frame_t *f = &d->f;
  mi_check_arg(f, "counts");
  mi_check_arg(f, "margin");
  if (strcmp(f->fn, "plot_frequency") == 0) f->cpus = 1; else mi_check_arg(f, "cpus");
  mi_check_values(f, MI_V_NUMERIC | MI_V_FINITE | MI_V_NONNEG);
  int norm = mi_one_of(mi_frame_value(f, "norm"), "percent none", 1);
  if (norm < 0) mi_input_error("norm", NULL, "`norm` must be \"percent\" or \"none\": both tests need non-negative relative abundances.");
  mi_frame_norm(f, norm ? NORM_NONE : NORM_PERCENT);
  mi_check_arg(f, "norm");

  const mi_node *samples = mi_table_names(&f->counts, f->margin), *own = mi_table_names(&f->counts, 3 - f->margin);
  d->D       = mi_n_features(f);
  d->s.n      = mi_n_samples(f);
  d->s.labels = samples ? samples->v.s : NULL;
  d->s.ref    = "`counts`";
  mi_samples_data(f, &d->s);
  d->features = (const char **) mi_alloc((size_t) d->D + 1, sizeof(char *));
  for (int j = 0; j < d->D; j++) d->features[j] = own ? own->v.s[j] : mi_text("%d", j + 1);
}

// decontam_threshold(): one number, or the two of "either" and "both".
static mi_node *read_threshold (const decontam_t *d, int two) {
  const mi_node *x = mi_frame_value(&d->f, "threshold");
  int            ok = mi_is_numeric(x) && x->n && !mi_any_missing(x);
  const double  *v  = ok ? mi_doubles(x) : NULL;
  for (size_t k = 0; ok && k < x->n; k++) ok = v[k] >= 0 && v[k] <= 1;
  if (!ok) mi_input_error("threshold", NULL, "`threshold` must be a number from 0 to 1.");
  if (two && x->n > 2) mi_input_error("threshold", NULL, "`threshold` must be one or two numbers (frequency, prevalence).");
  if (!two && x->n != 1) mi_input_error("threshold", NULL, "`threshold` must be a single number; two (frequency, prevalence) only with method \"either\" or \"both\".");
  const double t[2] = { v[0], v[x->n - 1] };
  return dt_nums(t, two ? 2 : 1);
}

// decontam_values(): a per-sample argument, and what to call it.
static const mi_node *read_values (const decontam_t *d, const char *arg, const char **what) {
  const mi_node   *v = mi_frame_value(&d->f, arg), *out;
  mi_formula_err_t err = { 0 };
  int column = d->s.data.node && v->type == MI_T_STRING && v->n == 1 && v->v.s[0] && mi_data_column(d->s.data.node, v->v.s[0]);
  *what = column ? mi_text("`data` column %s", mi_name_list(v->v.s, 1)) : mi_text("`%s`", arg);
  if (mi_per_sample(v, arg, &d->s.data, d->s.rows, d->s.labels, d->s.n, d->s.ref, &out, &err)) mi_formula_raise(&err);
  return out;
}

// decontam_samples(): the m samples `at`, in an error.
static const char *list_samples (const decontam_t *d, const int *at, int m, const char **who) {
  for (int k = 0; k < m; k++) who[k] = d->s.labels ? d->s.labels[at[k]] : mi_text("%d", at[k] + 1);
  return mi_text("%d sample%s: %s", m, m == 1 ? "" : "s", mi_name_list(who, m));
}

// decontam_core(): the tests, per batch, and the batches combined.
static void run_tests (decontam_t *d, int tests, int how) {

  int     n = d->s.n, D = d->D, B = 1, m = 0, *code = mi_int_alloc((size_t) n), *neg = mi_int_alloc((size_t) n), *at = mi_int_alloc((size_t) n), has_neg = 0;
  char   *keep = (char *) mi_alloc((size_t) n + 1, 1);
  const char **who = (const char **) mi_alloc((size_t) n + 1, sizeof(char *)), *what;
  double *logc = NULL;
  const mi_node *v;
  da_table_t tab;

  // Samples with no counts are left out, as decontam does.
  init_n_ptrs(10);
  da_table_set(mi_table_matrix(&d->f.counts, d->f.margin), NORM_NONE, 0, 1, &tab);
  free_all();
  memset(keep, 0, (size_t) n + 1);
  for (int e = 0; e < tab.fpos[D]; e++) if (tab.fval[e] > 0) keep[tab.fsam[e]] = 1;
  for (int s = 0; s < n; s++) m += keep[s];
  if (!m) mi_input_error(NULL, NULL, "Every sample in `counts` is empty (no counts).");
  if (m < n) mi_warning("Removed %d sample%s with zero total counts (or frequency).", n - m, n - m == 1 ? "" : "s");

  // Negative controls: 1, true samples: 0, unknown (NA): -1.
  memset(neg, 0, (size_t) n * sizeof(int));
  v = mi_frame_value(&d->f, "neg");
  if (!IS_NULL(v)) {
    has_neg = 1;
    v = read_values(d, "neg", &what);
    if (mi_is_category(v)) v = mi_category_negative(v);   // (MIxS's `samp_category`.)
    if (v->type != MI_T_LOGICAL) mi_input_error("neg", NULL, "%s must be logical: TRUE for a negative control, FALSE for a true sample.", what);
    for (int s = 0; s < n; s++) neg[s] = v->v.i[s] == MI_NA_INT ? -1 : v->v.i[s] != 0;
  }

  // log(conc), every sample > 0 (controls too, as decontam checks).
  if (tests & FREQUENCY) {
    v = read_values(d, "conc", &what);
    if (!mi_is_numeric(v)) mi_input_error("conc", NULL, "%s must be numeric: each sample's DNA concentration.", what);
    const double *c = mi_doubles(v);
    logc = dt_doubles((size_t) n);
    m    = 0;
    for (int s = 0; s < n; s++) {
      logc[s] = 0;
      if (!keep[s]) continue;
      if (!mi_isfinite(c[s]) || c[s] <= 0) at[m++] = s; else logc[s] = log(c[s]);
    }
    if (m) mi_input_error("conc", NULL, "%s must be finite and greater than 0, but is not for %s", what, list_samples(d, at, m, who));
  }

  // Batches, of the samples kept: each with at least 2 samples.
  static const char *ONE[] = { "1" };
  d->lev = ONE;
  v = d->batched ? mi_frame_value(&d->f, "batch") : NULL;
  d->batched = !IS_NULL(v);
  if (d->batched) {
    v = read_values(d, "batch", &what);
    m = 0;
    for (int s = 0; s < n; s++) if (keep[s] && mi_is_missing(v, (size_t) s)) at[m++] = s;
    if (m) {   // An exception to ?mieco_missing, as decontam.
      const char *list = list_samples(d, at, m, who);
      for (int k = 0; k < m; k++) at[k]++;
      const mi_node *own = d->s.labels ? NULL : mi_node_attr(v, "names");
      mi_node *bad = d->s.labels ? mi_strings(who, m) : mi_ints(at, m);
      if (own) { for (int k = 0; k < m; k++) at[k]--; mi_set(bad, "names", mi_take(own, at, m)); }
      mi_condition_t c = { mi_text("%s is missing (NA) for %s. Give every sample a batch.", what, list), "mieco_na_error", "batch", bad, NULL, 0, 0 };
      mi_raise(&c);
    }
    for (int s = 0; s < n; s++) if (keep[s]) at[m++] = s;
    mi_factor_t g;
    mi_factor_read(mi_take(v, at, m), "batch", &g);
    B = g.n_levels;
    int *size = mi_int_alloc((size_t) B), few[2] = { 0, 0 };
    const char **names[2] = { (const char **) mi_alloc((size_t) B + 1, sizeof(char *)), (const char **) mi_alloc((size_t) B + 1, sizeof(char *)) };
    memset(size, 0, ((size_t) B + 1) * sizeof(int));
    for (int k = 0; k < m; k++) size[g.code[k]]++;
    for (int b = 0; b < B; b++) { if (size[b] < 2) names[0][few[0]++] = g.levels[b]; if (size[b] <= 4) names[1][few[1]++] = g.levels[b]; }
    if (few[0]) mi_input_error("batch", NULL, "Every batch needs at least 2 samples, but %s %s fewer.", mi_name_list(names[0], few[0]), few[0] == 1 ? "has" : "have");
    if (few[1]) mi_warning("Some batches have very few (<= 4) samples: %s.", mi_name_list(names[1], few[1]));
    d->lev = g.levels;
    for (int s = 0; s < n; s++) code[s] = -1;
    for (int k = 0; k < m; k++) code[at[k]] = g.code[k];
  }
  else for (int s = 0; s < n; s++) code[s] = keep[s] ? 0 : -1;
  d->B = B;

  // The sums, and the scores of each batch.
  size_t   cells = (size_t) B * (size_t) D;
  double  *freq = dt_doubles((size_t) D), *ss0 = dt_doubles(cells), *ss1 = dt_doubles(cells);
  int     *prev = mi_int_alloc((size_t) D), *k = mi_int_alloc(cells), *a = mi_int_alloc(cells), *c = mi_int_alloc(cells), *n1 = mi_int_alloc((size_t) B), *n2 = mi_int_alloc((size_t) B), used = 0;
  if (d->f.norm != NORM_NONE) {
    init_n_ptrs(10);
    da_table_set(mi_table_matrix(&d->f.counts, d->f.margin), d->f.norm, 0, d->f.cpus, &tab);
    free_all();
  }
  decontam_sums(&tab, code, B, neg, logc, d->f.cpus, freq, prev, k, ss0, ss1, a, c);
  memset(n1, 0, (size_t) B * sizeof(int));
  memset(n2, 0, (size_t) B * sizeof(int));
  for (int s = 0; s < n; s++) if (code[s] >= 0) { used++; if (neg[s] == 1) n1[code[s]]++; else if (!neg[s]) n2[code[s]]++; }
  d->n_neg = d->n_pos = 0;
  for (int b = 0; b < B; b++) { d->n_neg += n1[b]; d->n_pos += n2[b]; }
  for (int t = 0; t < 2; t++) {
    d->by[t] = dt_doubles(cells);
    d->p[t]  = dt_doubles((size_t) D);
    for (size_t i = 0; i < cells; i++) d->by[t][i] = MI_NA_REAL;
    for (int j = 0; j < D; j++) d->p[t][j] = MI_NA_REAL;
  }
  for (size_t i = 0; i < cells; i++) {
    int b = (int) (i % (size_t) B);
    if ((tests & FREQUENCY) && k[i] > 1) d->by[0][i] = na_of(mi_pf(ss1[i] / ss0[i], k[i] - 1, k[i] - 1, 1, 0));
    if ((tests & PREVALENCE) && a[i] + c[i] > 1 && n1[b] && n2[b]) d->by[1][i] = decontam_prev_score(a[i], n1[b], c[i], n2[b]);
  }
  mi_node *pn = mi_node_new(mi_result_pool(), MI_T_INTEGER, (size_t) D), *pp = mi_node_new(mi_result_pool(), MI_T_INTEGER, (size_t) D);
  for (int j = 0; j < D; j++) {
    for (int t = 0; t < 2; t++) if (tests & (t ? PREVALENCE : FREQUENCY)) d->p[t][j] = decontam_combine(d->by[t] + (size_t) j * (size_t) B, B, how);
    freq[j]   /= used;
    pn->v.i[j] = pp->v.i[j] = has_neg ? 0 : MI_NA_INT;
    for (int b = 0; b < B && has_neg; b++) { pn->v.i[j] += a[b + (size_t) j * (size_t) B]; pp->v.i[j] += c[b + (size_t) j * (size_t) B]; }
  }
  d->table = mi_df_new(D);
  mi_df_add(d->table, "feature",  mi_strings(d->features, D));
  mi_df_add(d->table, "freq",     dt_nums(freq, (size_t) D));
  mi_df_add(d->table, "prev",     mi_ints(prev, D));
  mi_df_add(d->table, "prev_neg", pn);
  mi_df_add(d->table, "prev_pos", pp);
}

// decontam_result(): its plots are the scores, and the prevalences when there are
// negative controls and true samples to compare.
static mi_node *finish (const decontam_t *d) {
  static const char *const BASE[] = { "data.frame", NULL }, *const PLOTS[] = { "histogram", "scatter", NULL }, *const ONE[] = { "histogram", NULL };
  const char *const  kind[] = { d->f.fn, "features", NULL };
  mi_stamp_t         stamp  = { kind, BASE, NULL, NULL, d->n_neg > 0 && d->n_pos > 0 && mi_node_get(d->table, "prev_neg")->v.i[0] != MI_NA_INT ? PLOTS : ONE,
                                d->f.norm == NORM_NONE ? NULL : mi_norm_id(d->f.norm) };
  mi_stamp(&d->f, d->table, &stamp);
  return d->table;
}

static mi_node *run_decontam (const mi_node *args) {

  enum { AUTO, FREQ, PREV, COMBINED, MINIMUM, EITHER, BOTH };
  static const char METHODS[] = "auto frequency prevalence combined minimum either both", COMBINE[] = "minimum product fisher";
  decontam_t d;
  mi_frame_begin(&d.f, "decontam", args);
  int method = mi_word_start(&d.f, "method", METHODS, '"'), how = mi_word_start(&d.f, "batch_combine", COMBINE, '"');
  read_input(&d);
  int conc = !IS_NULL(mi_frame_value(&d.f, "conc")), neg = !IS_NULL(mi_frame_value(&d.f, "neg"));
  if (method == AUTO) {
    method = conc && !neg ? FREQ : !conc && neg ? PREV : COMBINED;
    const char *id = mi_word(METHODS, method);
    mi_say_chosen(&d.f, "method", mi_text("method = %s: %s.", id, method == FREQ ? "only `conc` is given" : method == PREV ? "only `neg` is given" : "`conc` and `neg` are given"), mi_string(id));
  }
  const char *id = mi_word(METHODS, method);
  if (method != FREQ && !neg)  mi_input_error("neg", NULL, "`neg` is required for the prevalence test (method \"%s\").%s", id, mi_no_key(&d.f, "neg"));
  if (method != PREV && !conc) mi_input_error("conc", NULL, "`conc` is required for the frequency test (method \"%s\").", id);
  int           two = method == EITHER || method == BOTH, tests = method == FREQ ? FREQUENCY : method == PREV ? PREVALENCE : FREQUENCY | PREVALENCE;
  mi_node      *threshold = read_threshold(&d, two);
  const double *t = threshold->v.d;
  d.batched = 1;
  run_tests(&d, tests, how);

  mi_node *p = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) d.D), *call = mi_node_new(mi_result_pool(), MI_T_LOGICAL, (size_t) d.D);
  for (int j = 0; j < d.D; j++) {
    double a = d.p[0][j], b = d.p[1][j], q = MI_NA_REAL;   // (A comparison with a missing one is false.)
    if (method == FREQ) q = a;
    if (method == PREV) q = b;
    if (method == MINIMUM  && !mi_isnan(a) && !mi_isnan(b)) q = b < a ? b : a;
    if (method == COMBINED && !mi_isnan(a) && !mi_isnan(b)) q = na_of(mi_pchisq(-2 * log(a * b), 4, 0, 0));
    p->v.d[j]    = q;
    call->v.i[j] = method == EITHER ? a < t[0] || b < t[1] : method == BOTH ? a < t[0] && b < t[1] : q < t[0];
  }
  mi_df_add(d.table, "p_freq",      dt_nums(d.p[0], (size_t) d.D));
  mi_df_add(d.table, "p_prev",      dt_nums(d.p[1], (size_t) d.D));
  mi_df_add(d.table, "p",           p);
  mi_df_add(d.table, "contaminant", call);
  mi_df_built(d.table);
  mi_set(d.table, "method",        mi_string("decontam"));
  mi_set(d.table, "test",          mi_string(id));
  mi_set(d.table, "threshold",     threshold);
  mi_set(d.table, "batch_combine", mi_string(mi_word(COMBINE, how)));
  mi_set(d.table, "n_neg",         mi_int(d.n_neg));
  mi_set(d.table, "n_pos",         mi_int(d.n_pos));
  for (int k = 0; k < 2; k++) {
    if (!d.batched || !(tests & (k ? PREVALENCE : FREQUENCY))) continue;
    mi_node *by = mi_matrix(NULL, d.B, d.D, mi_strings(d.lev, d.B), mi_strings(d.features, d.D));
    memcpy(by->v.d, d.by[k], (size_t) d.B * (size_t) d.D * sizeof(double));
    mi_set(d.table, k ? "p_prev_batch" : "p_freq_batch", by);
  }
  return finish(&d);
}

static mi_node *run_decontam_not (const mi_node *args) {
  decontam_t d;
  mi_frame_begin(&d.f, "decontam_not", args);
  read_input(&d);
  if (IS_NULL(mi_frame_value(&d.f, "neg"))) mi_input_error("neg", NULL, "`neg` is required: which samples are negative controls.%s", mi_no_key(&d.f, "neg"));
  mi_node *threshold = read_threshold(&d, 0), *call = mi_node_new(mi_result_pool(), MI_T_LOGICAL, (size_t) d.D);
  d.batched = 0;
  run_tests(&d, PREVALENCE, 0);
  for (int j = 0; j < d.D; j++) {
    d.p[1][j]    = na_of(1 - d.p[1][j]);
    call->v.i[j] = d.p[1][j] < threshold->v.d[0];
  }
  mi_df_add(d.table, "p_prev",          dt_nums(d.p[1], (size_t) d.D));
  mi_df_add(d.table, "p",               dt_nums(d.p[1], (size_t) d.D));
  mi_df_add(d.table, "not_contaminant", call);
  mi_df_built(d.table);
  mi_set(d.table, "method",    mi_string("decontam_not"));
  mi_set(d.table, "test",      mi_string("prevalence"));
  mi_set(d.table, "threshold", threshold);
  mi_set(d.table, "n_neg",     mi_int(d.n_neg));
  mi_set(d.table, "n_pos",     mi_int(d.n_pos));
  return finish(&d);
}


//======================================================
// plot_frequency(): each sample's abundance of the features
// chosen, beside its DNA concentration.
//======================================================
static mi_node *run_plot_frequency (const mi_node *args) {

  decontam_t  d;
  mi_frame_t *f = &d.f;
  mi_frame_begin(f, "plot_frequency", args);
  read_input(&d);
  (void) dw_legend(f);
  (void) mi_flag_arg(f, "models");
  (void) mi_flag_arg(f, "log");
  if (IS_NULL(mi_frame_value(f, "conc"))) mi_input_error("conc", NULL, "`conc` is required: each sample's DNA concentration.");
  const mi_node *own = mi_table_names(&f->counts, 3 - f->margin), *v;
  if (!mi_frame_value(f, "features")) mi_error("argument \"features\" is missing, with no default");   // (R's own words.)
  int            n = d.s.n, *feat, K = mi_feature_set(mi_frame_value(f, "features"), own, d.D, "features", &feat), m = 0, bad = 0, *at = mi_int_alloc((size_t) n);
  const char    *what, **who = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));

  // Samples with no counts are left out.
  double *total = mi_sample_sums(f);
  for (int s = 0; s < n; s++) if (total[s] > 0) at[m++] = s;
  if (!m) mi_input_error(NULL, NULL, "Every sample in `counts` is empty (no counts).");
  if (m < n) mi_warning("Removed %d sample%s with zero total counts (or frequency).", n - m, n - m == 1 ? "" : "s");

  v = read_values(&d, "conc", &what);
  if (!mi_is_numeric(v)) mi_input_error("conc", NULL, "%s must be numeric: each sample's DNA concentration.", what);
  const double *conc = mi_doubles(v);
  int          *odd  = mi_int_alloc((size_t) n);
  for (int k = 0; k < m; k++) if (!mi_isfinite(conc[at[k]]) || conc[at[k]] <= 0) odd[bad++] = at[k];
  if (bad) mi_input_error("conc", NULL, "%s must be finite and greater than 0, but is not for %s", what, list_samples(&d, odd, bad, who));

  const mi_node *neg = mi_frame_value(f, "neg");
  if (IS_NULL(neg)) neg = NULL;
  else {
    neg = read_values(&d, "neg", &what);
    if (mi_is_category(neg)) neg = mi_category_negative(neg);
    if (neg->type != MI_T_LOGICAL) mi_input_error("neg", NULL, "%s must be logical: TRUE for a negative control, FALSE for a true sample.", what);
  }

  // A row per feature and sample: the features' values are 0 where a table has none.
  mi_pool *pool = mi_result_pool();
  size_t   rows = (size_t) K * (size_t) m;
  mi_node *feature = mi_node_new(pool, MI_T_STRING, rows), *sample = mi_node_new(pool, d.s.labels ? MI_T_STRING : MI_T_INTEGER, rows);
  mi_node *c = mi_node_new(pool, MI_T_DOUBLE, rows), *g = mi_node_new(pool, MI_T_LOGICAL, rows), *a = mi_node_new(pool, MI_T_DOUBLE, rows);
  int     *to = mi_int_alloc((size_t) d.D), *row = mi_int_alloc((size_t) n);
  for (int j = 0; j < d.D; j++) to[j] = -1;
  for (int j = 0; j < K; j++) to[feat[j]] = j;
  for (int s = 0; s < n; s++) row[s] = -1;
  for (int k = 0; k < m; k++) row[at[k]] = k;
  for (int j = 0; j < K; j++) {
    const char *name = mi_pool_string(pool, d.features[feat[j]]);
    for (int k = 0; k < m; k++) {
      size_t r = (size_t) j * (size_t) m + (size_t) k;
      feature->v.s[r] = name;
      if (d.s.labels) sample->v.s[r] = j ? sample->v.s[k] : mi_pool_string(pool, d.s.labels[at[k]]); else sample->v.i[r] = at[k] + 1;
      c->v.d[r] = conc[at[k]];
      g->v.i[r] = neg ? neg->v.i[at[k]] : 0;
    }
  }
  init_n_ptrs(10);
  const ecomatrix_t *em = mi_table_matrix(&f->counts, f->margin);
  for (int s = 0; s < n; s++) for (int e = em->pos_vec[s]; row[s] >= 0 && e < em->pos_vec[s + 1]; e++)
    if (to[em->otu_vec[e]] >= 0) a->v.d[(size_t) to[em->otu_vec[e]] * (size_t) m + (size_t) row[s]] = f->norm == NORM_PERCENT ? em->val_vec[e] / total[s] : em->val_vec[e];
  free_all();

  mi_node *out = mi_df_new((int) rows);
  mi_df_add(out, "feature",   feature);
  mi_df_add(out, "sample",    sample);
  mi_df_add(out, "conc",      c);
  mi_df_add(out, "neg",       g);
  mi_df_add(out, "abundance", a);
  // (With one feature, rows are named as the values of `neg` are: data.frame()'s way.)
  const mi_node *nms = neg && K == 1 ? mi_node_attr(neg, "names") : NULL;
  if (nms && nms->type == MI_T_STRING) {
    for (int k = 0; k < m; k++) who[k] = nms->v.s[at[k]];
    if (mi_first_repeat(who, m) < 0) mi_df_row_names(out, who);
  }
  mi_df_built(out);
  mi_node *x = mi_node_copy(pool, out);
  mi_set(x, "norm", mi_string(f->norm == NORM_PERCENT ? "percent" : "none"));
  return dw_figure(out, x, "frequency", "frequency", dw_args(f, "models log legend"));
}

static const mi_arg_t ARGS_DECONTAM[] = {
  MI_ARG("counts"), MI_ARG_NULL("conc"), MI_ARG_NULL("neg"), MI_ARG_NULL("data"), MI_ARG_INT("margin", 1),
  MI_ARG_CHOICES("method", "auto frequency prevalence combined minimum either both"), MI_ARG_NULL("batch"), MI_ARG_CHOICES("batch_combine", "minimum product fisher"),
  MI_ARG_DBL("threshold", 0.1), MI_ARG_STR("norm", "percent"), MI_ARG_CPUS, MI_ARGS_END };
static const mi_arg_t ARGS_DECONTAM_NOT[] = {
  MI_ARG("counts"), MI_ARG("neg"), MI_ARG_NULL("data"), MI_ARG_INT("margin", 1), MI_ARG_DBL("threshold", 0.5), MI_ARG_STR("norm", "percent"), MI_ARG_CPUS, MI_ARGS_END };
static const mi_arg_t ARGS_PLOT_FREQUENCY[] = {
  MI_ARG("counts"), MI_ARG("features"), MI_ARG("conc"), MI_ARG_NULL("neg"), MI_ARG_NULL("data"), MI_ARG_INT("margin", 1), MI_ARG_STR("norm", "percent"),
  MI_ARG_LGL("models", 1), MI_ARG_LGL("log", 1), MI_ARG_STR("legend", "right"), MI_ARG("..."), MI_ARGS_END };

const mi_fn_t FNS_DECONTAM[] = {
  { "decontam",       run_decontam,       ARGS_DECONTAM },
  { "decontam_not",   run_decontam_not,   ARGS_DECONTAM_NOT },
  { "plot_frequency", run_plot_frequency, ARGS_PLOT_FREQUENCY },
  { NULL, NULL, NULL }
};
