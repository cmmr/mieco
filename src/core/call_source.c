// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Source tracking by name (plans/core_call.md, "Family B10, as built"):
// sourcetracker() and feast(). Ported from mieco's own R code (MIT, the
// owner's): R/sourcetracker.r and R/feast.r. The numbers are sourcetracker.c's
// and feast.c's.

#include "learn.h"
#include "call.h"
#include "call_tables.h"
#include "eco.h"
#include "stats.h"
#include "sourcetracker.h"
#include "feast.h"

static double *doubles (size_t n) { return (double *) mi_alloc(n + 1, sizeof(double)); }
static int    *ints    (size_t n) { return (int *) mi_alloc(n + 1, sizeof(int)); }
static int is_null (const mi_node *x) { return !x || x->type == MI_T_NULL; }


//======================================================
// What both read: the counts (source_counts()), each
// sample's source (source_labels()), and their errors.
//======================================================
typedef struct {
  mi_dims_t      d;
  const char *const *ids;       // The samples' names, or NULL.
  const mi_node *shown;         // ... or their numbers.
  int            E, *code;      // Each sample's source, from 0; -1: a sink.
  const char   **envs;
} input_t;

static void read_counts (mi_frame_t *f, input_t *in) {
  mi_check_arg(f, "counts");
  mi_check_arg(f, "margin");
  mi_check_arg(f, "cpus");
  mi_check_arg(f, "seed");
  mi_check_values(f, MI_V_NUMERIC | MI_V_FINITE | MI_V_NONNEG);
  mi_check_whole(f, " (integers).");
  mi_dims_read(f, &in->d);
  in->ids   = in->d.samples ? in->d.samples->v.s : NULL;
  in->shown = mi_strings(mi_names_or_numbers(in->d.samples, in->d.n), in->d.n);
}

static void read_sources (const mi_frame_t *f, input_t *in) {
  mi_rows_t        r;
  mi_formula_err_t err = { 0 };
  const mi_node   *v = mi_frame_value(f, "sources"), *x;
  int              n = in->d.n;
  mi_rows_read(f, in->ids, n, &r);
  if (is_null(v)) mi_input_error("sources", NULL, "`sources` is required: one value per sample (NA for sinks), or a column name of `data`.");
  if (mi_per_sample(v, "sources", &r.d, r.at, in->ids, n, "`counts`", &x, &err)) mi_formula_raise(&err);
  in->code = ints((size_t) n);
  if (mi_node_inherits(x, "factor")) {   // Its levels, those that occur.
    mi_factor_t g;
    mi_factor_read(x, "sources", &g);
    in->E    = g.n_levels;
    in->envs = g.levels;
    memcpy(in->code, g.code, (size_t) n * sizeof(int));
  }
  else {                                 // As text, in its order.
    const char **s = mi_labels(x), **own = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
    int         *o = ints((size_t) n), *of = ints((size_t) n), m = 0;
    for (int i = 0; i < n; i++) { in->code[i] = -1; if (s[i]) { of[m] = i; own[m++] = s[i]; } }
    mi_key_t key = { NULL, own, 0 };
    mi_order(&key, 1, m, o, ints((size_t) m));
    in->envs = (const char **) mi_alloc((size_t) m + 1, sizeof(char *));
    in->E    = 0;
    for (int k = 0; k < m; k++) {
      if (!in->E || strcmp(in->envs[in->E - 1], own[o[k]]) != 0) in->envs[in->E++] = own[o[k]];
      in->code[of[o[k]]] = in->E - 1;
    }
  }
  if (!in->E) mi_input_error("sources", NULL, "`sources` has no source samples: give each source sample its environment, and NA for sinks.");
}

static MI_NORET void unknown_source (const char *where) {
  mi_input_error("sources", NULL, "A source can't be called \"Unknown\": the result gives that name to the unknown source. Rename %s.", where);
}

static int named_unknown (const char *const *s, int n) {
  for (int k = 0; k < n; k++) if (s[k] && strcmp(s[k], "Unknown") == 0) return 1;
  return 0;
}

// The samples `at` of the table (from 0), by name or number.
static const mi_node *who (const input_t *in, const int *at, int n) {
  const char **s = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
  for (int k = 0; k < n; k++) s[k] = in->shown->v.s[at[k]];
  return mi_strings(s, n);
}

// warn_sinks_dropped()
static void sinks_dropped (const input_t *in, const int *at, int n, const char *why) {
  const mi_node *s = who(in, at, n);
  mi_condition_t c = { mi_text("%d sink%s %s %s, and %s left out: %s.", n, n == 1 ? "" : "s", n == 1 ? "has" : "have", why, n == 1 ? "was" : "were", mi_name_list(s->v.s, n)),
                       "mieco_sinks_dropped", NULL, s, NULL, 0, 0 };
  mi_warn(&c);
}

static MI_NORET void no_sinks (const input_t *in, const int *at, int n, const char *arg, const char *text) {
  mi_condition_t c = { text, NULL, arg, who(in, at, n), NULL, 0, 0 };
  mi_raise(&c);
}

// A result: samples (or sources) by sources and "Unknown".
static mi_node *shares_node (const double *x, int n, int k, const mi_node *rows, const char *const *cols) {
  const char **s = (const char **) mi_alloc((size_t) k + 1, sizeof(char *));
  for (int j = 0; j < k - 1; j++) s[j] = cols[j];
  s[k - 1] = "Unknown";
  return mi_named_matrix(x, n, k, rows, mi_strings(s, k));
}

static void end (const mi_frame_t *f, mi_node *x, const char *method) {
  static const char *const KIND[] = { "source", NULL }, *const BASE[] = { "matrix", "array", NULL };
  mi_set(x, "method", mi_string(method));
  mi_stamp_t s = { KIND, BASE, NULL, NULL, NULL, NULL };
  mi_stamp(f, x, &s);
}


//======================================================
// sourcetracker()
//======================================================
static double number (const mi_frame_t *f, const char *arg, int above, const char *what) {
  double v;
  if (!mi_one_number(mi_frame_value(f, arg), &v) || !mi_isfinite(v) || v < 0 || (above && v <= 0)) mi_input_error(arg, NULL, "`%s` must be %s.", arg, what);
  return v;
}

static int integer (const mi_frame_t *f, const char *arg, int min, int max) {
  double v;
  if (!mi_one_number(mi_frame_value(f, arg), &v) || !(v >= min && v <= max && floor(v) == v))
    mi_input_error(arg, NULL, "`%s` must be a single integer %s%s.", arg, min == 0 ? "of at least 0" : "greater than 0", max < INT_MAX ? mi_text(" and at most %d", max) : "");
  return (int) v;
}

static int depth_arg (const mi_frame_t *f, const char *arg) {   // 0: none
  double         v;
  const mi_node *x = mi_frame_value(f, arg);
  if (is_null(x)) return 0;
  if (!mi_one_number(x, &v) || !(v >= 1 && v <= INT_MAX && floor(v) == v)) mi_input_error(arg, NULL, "`%s` must be a single positive integer, or NULL for no rarefaction.", arg);
  return (int) v;
}

static int flag (const mi_frame_t *f, const char *arg) {
  const mi_node *x = mi_frame_value(f, arg);
  if (is_null(x) || x->type != MI_T_LOGICAL || x->n != 1 || x->v.i[0] == MI_NA_INT) mi_input_error(arg, NULL, "`%s` must be TRUE or FALSE.", arg);
  return x->v.i[0];
}

static mi_node *run_sourcetracker (const mi_node *args) {

  mi_frame_t f;
  input_t    in;
  mi_frame_begin(&f, "sourcetracker", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  read_counts(&f, &in);
  double alpha1 = number(&f, "alpha1", 0, "a single non-negative number"), alpha2 = number(&f, "alpha2", 1, "a single positive number"), beta = number(&f, "beta", 1, "a single positive number");
  int    n_restarts = integer(&f, "n_restarts", 1, (1 << 24) - 1), n_draws = integer(&f, "n_draws", 1, INT_MAX), n_burnin = integer(&f, "n_burnin", 0, INT_MAX), thin = integer(&f, "thin", 1, INT_MAX);
  int    depth = depth_arg(&f, "depth"), sink_depth = depth_arg(&f, "sink_depth"), loo = flag(&f, "loo"), features = flag(&f, "features"), n = in.d.n, F = in.d.p;
  double passes = n_burnin + (n_draws - 1.0) * thin + 1;
  if (passes > 1e8 || (double) n_restarts * n_draws > INT_MAX)   // (An integer a pass.)
    mi_input_error("n_burnin", NULL, "`n_burnin`, `n_draws`, `thin` and `n_restarts` give too many passes or draws.");
  int n_passes = (int) passes, *rec = ints((size_t) n_passes);
  for (int p = 0; p < n_passes; p++) rec[p] = p >= n_burnin && (p - n_burnin) % thin == 0;

  read_sources(&f, &in);
  int E = in.E, *sinks = ints((size_t) n), S = 0;
  if (named_unknown(in.envs, E)) unknown_source("it in `sources`");
  for (int i = 0; i < n; i++) if (in.code[i] < 0) sinks[S++] = i;
  if (!loo && !S) mi_input_error("sources", NULL, "`sources` has no sinks (NA values). Use `loo = TRUE` to track each environment against the others.");
  if ((double) (loo ? E : S) * n_restarts * n_draws * (E + 1) > 5e8) mi_input_error("n_restarts", NULL, "Too many sinks and draws: lower `n_restarts` or `n_draws`.");

  double *src = doubles((size_t) E * (size_t) F), *sums = doubles((size_t) E), least = INFINITY;
  init_n_ptrs(10);
  st_collapse(mi_table_matrix(&f.counts, f.margin), in.code, E, src);
  free_all();
  mi_row_sums(src, (size_t) E, (size_t) F, 0, 0, sums);
  const char **low = (const char **) mi_alloc((size_t) E + 1, sizeof(char *));
  int          m = 0, big = 0;
  for (int e = 0; e < E; e++) { big |= sums[e] > INT_MAX; if (sums[e] < least) least = sums[e]; if (sums[e] < depth) low[m++] = in.envs[e]; }
  if (big) mi_input_error(NULL, NULL, "A source environment has more than 2^31 - 1 reads after pooling.");
  if (depth > 0 && m)
    mi_input_error("depth", NULL, "%d source environment%s %s fewer than `depth` (%d) reads after pooling (the shallowest has %s): %s", m, m == 1 ? "" : "s", m == 1 ? "has" : "have",
                   depth, mi_format(least), mi_name_list(low, m));
  m = 0;
  for (int e = 0; e < E; e++) if (sums[e] == 0) low[m++] = in.envs[e];
  if (m && (loo || alpha1 == 0))
    mi_input_error("sources", NULL, "Source environment%s%s ha%s no reads after pooling%s.", m == 1 ? " " : "s ", mi_name_list(low, m), m == 1 ? "s" : "ve", loo ? "" : ", so `alpha1` must be positive");
  if (!loo) {
    const double *tot = mi_sample_sums(&f);
    int          *out = ints((size_t) S), left = 0;
    double        most = 0;
    for (int k = 0; k < S; k++) if (tot[sinks[k]] > most) most = tot[sinks[k]];
    if (most > INT_MAX) mi_input_error(NULL, NULL, "A sink has more than 2^31 - 1 reads.");
    m = 0;
    for (int k = 0; k < S; k++) if (sink_depth > 0 ? tot[sinks[k]] < sink_depth : tot[sinks[k]] == 0) out[m++] = sinks[k]; else sinks[left++] = sinks[k];
    if (m) {
      const char *why = sink_depth > 0 ? mi_text("fewer than `sink_depth` (%d) reads", sink_depth) : "no reads";
      if (!left) no_sinks(&in, out, m, "sink_depth", mi_text("Every sink has %s (the deepest has %s). Lower `sink_depth`, or give NULL not to rarefy them.", why, mi_format(most)));
      sinks_dropped(&in, out, m, why);
      S = left;
    }
  }

  int      V = loo ? E : E + 1, K = loo ? E : S, D = n_restarts * n_draws, *draws = ints((size_t) V * (size_t) D * (size_t) K);
  double **feat = features ? (double **) mi_alloc((size_t) K + 1, sizeof(double *)) : NULL;
  for (int j = 0; features && j < K; j++) feat[j] = doubles((size_t) V * (size_t) F);
  ecomatrix_t *em = NULL;
  if (!loo) {
    init_n_ptrs(10);
    em = mi_table_matrix(&f.counts, f.margin);
  }
  sourcetracker_in_t given = { em, loo ? NULL : sinks, K, E, F, depth, sink_depth, alpha1, alpha2, beta, n_restarts, rec, n_passes, loo, f.seed };
  sourcetracker_t    got = { draws, feat, NULL };
  sourcetracker(&given, f.cpus, src, &got);

  size_t         cells = (size_t) K * (size_t) (E + 1);
  double        *prop = doubles(cells), *sds = doubles(cells), *tot = doubles((size_t) D), *q = doubles((size_t) V * (size_t) D), *sq = doubles((size_t) V);
  const mi_node *rows = loo ? mi_strings(in.envs, E) : who(&in, sinks, K);
  memset(prop, 0, (cells + 1) * sizeof(double));
  memset(sds,  0, (cells + 1) * sizeof(double));
#define AT(j, v) (size_t) (j) + (size_t) (loo ? (v) == E - 1 ? E : (v) + ((v) >= (j)) : (v)) * (size_t) K
  for (int j = 0; j < K; j++) {
    const int *d = draws + (size_t) j * (size_t) V * (size_t) D;
    double     all = 0;
    for (int e = 0; e < D; e++) { tot[e] = 0; for (int v = 0; v < V; v++) tot[e] += d[v + (size_t) e * V]; all += tot[e]; }
    for (int v = 0; v < V; v++) {
      double s = 0;
      for (int e = 0; e < D; e++) s += d[v + (size_t) e * V];
      double mean = prop[AT(j, v)] = s / all;
      for (int e = 0; e < D; e++) { double r = d[v + (size_t) e * V] / tot[e] - mean; q[v + (size_t) e * V] = r * r; }
    }
    mi_row_sums(q, (size_t) V, (size_t) D, 0, 0, sq);
    for (int v = 0; v < V; v++) sds[AT(j, v)] = sqrt(sq[v] / D);
  }
  mi_node *out = shares_node(prop, K, E + 1, rows, in.envs);
  mi_set(out, "sd",      shares_node(sds, K, E + 1, rows, in.envs));
  mi_set(out, "n_draws", mi_int(D));
  if (features) {
    mi_node *each = mi_node_new(mi_result_pool(), MI_T_LIST, (size_t) K);
    const char **s = (const char **) mi_alloc((size_t) E + 1, sizeof(char *));
    for (int e = 0; e < E; e++) s[e] = in.envs[e];
    s[E] = "Unknown";
    const mi_node *states = mi_strings(s, E + 1);
    for (int j = 0; j < K; j++) {
      mi_node *x = each->v.list[j] = mi_named_matrix(NULL, E + 1, F, states, in.d.features);
      for (int g = 0; g < F; g++) for (int v = 0; v < V; v++) x->v.d[(loo ? v == E - 1 ? E : v + (v >= j) : v) + (size_t) g * (size_t) (E + 1)] = feat[j][v + (size_t) g * V] / D;
    }
    mi_set(each, "names",    mi_result_node(rows));
    mi_set(out,  "features", each);
  }
#undef AT
  end(&f, out, "sourcetracker");
  return out;
}


//======================================================
// feast()
//======================================================
static mi_node *run_feast (const mi_node *args) {

  mi_frame_t f;
  input_t    in;
  mi_frame_begin(&f, "feast", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  read_counts(&f, &in);
  int    pool = flag(&f, "environments"), depth = depth_arg(&f, "depth"), n = in.d.n;
  double iters, tol;
  if (!mi_one_number(mi_frame_value(&f, "max_iters"), &iters) || !(iters >= 1 && iters <= 1e8 && floor(iters) == iters)) mi_input_error("max_iters", NULL, "`max_iters` must be a single integer from 1 to 1e8.");
  if (!mi_one_number(mi_frame_value(&f, "tol"), &tol) || !mi_isfinite(tol) || tol <= 0) mi_input_error("tol", NULL, "`tol` must be a single positive number.");
  read_sources(&f, &in);

  int *sinks = ints((size_t) n), *of = ints((size_t) n), S = 0, K = 0, m = 0, left = 0, *at = ints((size_t) n);
  const char **cols = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
  for (int i = 0; i < n; i++) {
    of[i] = -1;
    if (in.code[i] < 0) sinks[S++] = i;
    else if (pool)      of[i] = in.code[i];
    else                { cols[K] = in.shown->v.s[i]; of[i] = K++; }
  }
  if (!S) mi_input_error("sources", NULL, "`sources` has no sinks (NA values): give each sink NA.");
  if (pool) { K = in.E; cols = in.envs; }
  if (named_unknown(cols, K)) unknown_source(pool ? "it in `sources`" : "the sample");

  double *sums = mi_sample_sums(&f), least = INFINITY, *by = doubles((size_t) K);
  for (int i = 0; i < n; i++) if (sums[i] > INT_MAX) mi_input_error("counts", NULL, "A sample has more than 2^31 - 1 reads.");
  mi_table_t table = f.counts;
  if (depth) {
    for (int i = 0; i < n; i++) if (in.code[i] >= 0 && sums[i] < depth) { at[m++] = i; if (sums[i] < least) least = sums[i]; }
    if (m)
      no_sinks(&in, at, m, "depth", mi_text("%d source sample%s %s fewer than `depth` (%d) reads (the shallowest has %s): %s", m, m == 1 ? "" : "s", m == 1 ? "has" : "have", depth, mi_format(least),
                                            mi_whose(at, m, in.shown)));
    mi_table_read(mi_rarefied(&f, &depth, 1, f.seed, 0), &table);
    for (int i = 0; i < n; i++) if (sums[i] > depth) sums[i] = depth;
  }
  memset(by, 0, ((size_t) K + 1) * sizeof(double));
  for (int i = 0; i < n; i++) if (of[i] >= 0) by[of[i]] += sums[i];
  const char **none = (const char **) mi_alloc((size_t) K + 1, sizeof(char *));
  m = 0;
  for (int k = 0; k < K; k++) if (by[k] == 0) none[m++] = cols[k];
  if (m) mi_input_error("sources", NULL, "Source%s%s%s no reads.", m == 1 ? " " : "s ", mi_name_list(none, m), m == 1 ? " has" : " have");

  m = 0;
  for (int k = 0; k < S; k++) if (depth ? sums[sinks[k]] < depth : sums[sinks[k]] == 0) at[m++] = sinks[k]; else sinks[left++] = sinks[k];
  if (m) {
    const char *why = depth ? mi_text("fewer than `depth` (%d) reads", depth) : "no reads";
    if (!left) no_sinks(&in, at, m, depth ? "depth" : "counts", mi_text("Every sink has %s.", why));
    sinks_dropped(&in, at, m, why);
    S = left;
  }

  feast_t out = { doubles((size_t) S * (size_t) (K + 1)), ints((size_t) S), ints((size_t) S), doubles((size_t) S), NULL };
  init_n_ptrs(10);
  feast(mi_table_matrix(&table, f.margin), of, K, sinks, S, (int) iters, tol, f.cpus, &out);

  const mi_node *rows = who(&in, sinks, S);
  mi_node       *x = shares_node(out.alpha, S, K + 1, rows, cols), *ok = mi_node_new(mi_result_pool(), MI_T_LOGICAL, (size_t) S);
  for (int k = 0; k < S; k++) ok->v.i[k] = out.converged[k];
  mi_set(ok, "names", mi_result_node(rows));
  mi_set(x, "n_iters",   mi_ints_named(out.n_iters, S, rows));
  mi_set(x, "converged", ok);
  mi_set(x, "log_lik",   mi_numbers(out.log_lik, S, rows));
  end(&f, x, "feast");
  return x;
}

// as.data.frame(x, part = part) of these results (R/as_data_frame.r), or NULL.
const mi_node *mi_source_table (const mi_node *x, const char *part) {
  if (strcmp(part, "proportions") == 0) return mi_id_frame(x, "sample");
  if (strcmp(part, "sd") == 0) return mi_node_attr(x, "sd") ? mi_id_frame(mi_node_attr(x, "sd"), "sample") : NULL;
  if (strcmp(part, "fit") != 0 || !mi_node_attr(x, "log_lik")) return NULL;
  static const char *const COLUMNS[] = { "n_iters", "converged", "log_lik" };
  const mi_node *rows = mi_node_attr(mi_node_attr(x, "n_iters"), "names");
  mi_node       *df = mi_df_new((int) rows->n);
  mi_df_add(df, "sample", mi_result_node(rows));
  for (int c = 0; c < 3; c++) {
    mi_node bare = *mi_node_attr(x, COLUMNS[c]);
    bare.n_attr = 0;
    mi_df_add(df, COLUMNS[c], mi_node_copy(mi_result_pool(), &bare));
  }
  return df;
}


//======================================================
// The functions.
//======================================================
static const mi_arg_t ARGS_SOURCETRACKER[] = {
  MI_ARG("counts"), MI_ARG("sources"), MI_ARG_NULL("data"), MI_ARG_INT("margin", 1), MI_ARG_INT("depth", 1000), MI_ARG_OF("sink_depth", "depth"), MI_ARG_DBL("alpha1", 1e-3), MI_ARG_DBL("alpha2", 0.1),
  MI_ARG_DBL("beta", 10), MI_ARG_INT("n_restarts", 10), MI_ARG_INT("n_draws", 1), MI_ARG_INT("n_burnin", 100), MI_ARG_INT("thin", 1), MI_ARG_LGL("loo", 0), MI_ARG_LGL("features", 0),
  MI_ARG_INT("seed", 0), MI_ARG_NULL("split"), MI_ARG_CPUS, MI_ARGS_END };
static const mi_arg_t ARGS_FEAST[] = {
  MI_ARG("counts"), MI_ARG("sources"), MI_ARG_NULL("data"), MI_ARG_INT("margin", 1), MI_ARG_LGL("environments", 0), MI_ARG_NULL("depth"), MI_ARG_INT("max_iters", 1000), MI_ARG_DBL("tol", 1e-6),
  MI_ARG_INT("seed", 0), MI_ARG_NULL("split"), MI_ARG_CPUS, MI_ARGS_END };

const mi_fn_t FNS_SOURCE[] = {
  { "sourcetracker", run_sourcetracker, ARGS_SOURCETRACKER },
  { "feast",         run_feast,         ARGS_FEAST },
  { NULL, NULL, NULL } };
