// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// random_forest() by name (plans/core_call.md, "Family B10, as built"), and the
// curves of how well a score tells two classes apart (learn.h). Ported from
// mieco's own R code (MIT, the owner's): R/random_forest.r. The numbers are
// random_forest.c's.

#include "learn.h"
#include "assoc.h"
#include "call.h"
#include "call_tables.h"
#include "dist_tests.h"
#include "eco.h"
#include "normalize.h"
#include "random_forest.h"
#include "stats.h"

static double *doubles (size_t n) { return (double *) mi_alloc(n + 1, sizeof(double)); }
static int    *ints    (size_t n) { return (int *) mi_alloc(n + 1, sizeof(int)); }
static double *cells   (int n, int p) { return doubles((size_t) n * (size_t) p); }
static int is_null (const mi_node *x) { return !x || x->type == MI_T_NULL; }


//======================================================
// Curves: rf_roc_curve(), rf_pr_curve() and their areas.
//======================================================

// The scores from the largest down: where each value ends (from 1), how many true
// ones are among those so far, and the value. Returns how many values.
static int steps (const double *truth, const double *score, int n, double *at, double *tps, double *value) {
  int     *o = ints((size_t) n), m = 0;
  mi_key_t key = { score, NULL, 1 };
  double   sum = 0;
  mi_order(&key, 1, n, o, ints((size_t) n));
  for (int i = 0; i < n; i++) {
    sum += truth[o[i]];
    double step = i < n - 1 ? score[o[i + 1]] - score[o[i]] : 1;
    if (step == 0 || mi_isnan(step)) continue;   // (Missing ones, last, are one value with the lowest.)
    at[m]      = i + 1;
    tps[m]     = sum;
    value[m++] = score[o[i]];
  }
  return m;
}

void mi_pr_curve (const double *truth, const double *score, int n, mi_curve_t *c) {
  double *at = doubles((size_t) n), *tps = doubles((size_t) n);
  c->a = doubles((size_t) n + 1);
  c->b = doubles((size_t) n + 1);
  c->threshold = doubles((size_t) n + 1);
  int    m  = steps(truth, score, n, at, tps, c->threshold + 1);
  double np = tps[m - 1];
  c->n = m + 1;
  c->a[0] = 0;
  c->b[0] = 1;
  c->threshold[0] = INFINITY;
  for (int i = 0; i < m; i++) { c->a[i + 1] = np > 0 ? tps[i] / np : MI_NA_REAL; c->b[i + 1] = tps[i] / at[i]; }
}

void mi_roc_curve (const double *truth, const double *score, int n, mi_curve_t *c) {
  double *at = doubles((size_t) n), *tps = doubles((size_t) n + 1), *fps = doubles((size_t) n + 1), *thr = doubles((size_t) n + 1);
  int     m = steps(truth, score, n, at, tps, thr), k = 1;
  for (int i = 0; i < m; i++) fps[i] = at[i] - tps[i];
  c->a = doubles((size_t) n + 1);
  c->b = doubles((size_t) n + 1);
  c->threshold = doubles((size_t) n + 1);
  c->a[0] = c->b[0] = 0;
  c->threshold[0] = INFINITY;
  for (int i = 0; i < m; i++) {   // (Not those on the line of their neighbours.)
    if (i && i < m - 1 && (fps[i + 1] - fps[i]) - (fps[i] - fps[i - 1]) == 0 && (tps[i + 1] - tps[i]) - (tps[i] - tps[i - 1]) == 0) continue;
    c->a[k] = fps[i];
    c->b[k] = tps[i];
    c->threshold[k++] = thr[i];
  }
  c->n = k;
  double nf = c->a[k - 1], nt = c->b[k - 1];
  for (int i = 0; i < k; i++) { c->a[i] = nf <= 0 ? MI_NA_REAL : c->a[i] / nf; c->b[i] = nt <= 0 ? MI_NA_REAL : c->b[i] / nt; }
}

static int any_nan (const double *x, int n) { for (int i = 0; i < n; i++) if (mi_isnan(x[i])) return 1; return 0; }

double mi_average_precision (const mi_curve_t *c) {
  if (any_nan(c->a, c->n)) return MI_NA_REAL;
  int     m = c->n - 1;
  double *v = doubles((size_t) m), s;
  for (int i = 0; i < m; i++) v[m - 1 - i] = (c->a[i + 1] - c->a[i]) * c->b[i + 1];
  s = mi_sum(v, (size_t) m, 0);
  return s > 0 ? s : 0;
}

double mi_roc_area (const mi_curve_t *c) {
  if (c->n < 2 || any_nan(c->a, c->n) || any_nan(c->b, c->n)) return MI_NA_REAL;
  double *v = doubles((size_t) c->n);
  for (int i = 0; i < c->n - 1; i++) v[i] = (c->a[i + 1] - c->a[i]) * (c->b[i + 1] + c->b[i]) / 2;
  return mi_sum(v, (size_t) c->n - 1, 0);
}

mi_node *mi_curves_node (const mi_curve_t *c, const char *const *names, int k, const char *one, const char *other) {
  int n = 0;
  for (int j = 0; j < k; j++) n += c[j].n;
  mi_node *df = mi_df_new(n), *of = mi_node_new(mi_result_pool(), MI_T_STRING, (size_t) n), *x[3];
  for (int e = 0; e < 3; e++) x[e] = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) n);
  for (int j = 0, at = 0; j < k; j++) {
    const char *nm = names[j] ? mi_pool_string(mi_result_pool(), names[j]) : NULL;
    for (int i = 0; i < c[j].n; i++, at++) {
      of->v.s[at]   = nm;
      x[0]->v.d[at] = c[j].a[i];
      x[1]->v.d[at] = c[j].b[i];
      x[2]->v.d[at] = c[j].threshold[i];
    }
  }
  mi_df_add(df, "class",     of);
  mi_df_add(df, one,         x[0]);
  mi_df_add(df, other,       x[1]);
  mi_df_add(df, "threshold", x[2]);
  return df;
}

mi_node *mi_named_numbers (const double *x, const char *const *names, int n) {
  mi_node *v = mi_numbers(x, n, NULL);
  mi_set(v, "names", mi_strings(names, n));
  return v;
}


//======================================================
// The settings (rf_settings()).
//======================================================
typedef struct {
  int           n_trees, min_split, max_depth, n_grid, *features, *leaf;   // each point of the grid
  int           criterion, balanced_sub, balanced;
  const char   *crit_name;
  double       *weight;        // by class, or NULL
  const mi_node *weight_label; // or NULL
  double        samples[2];
  int           has_samples;
} settings_t;

static int whole (const mi_frame_t *f, const char *arg, int lo) {
  double v;
  if (!mi_one_number(mi_frame_value(f, arg), &v) || !mi_isfinite(v) || v < lo || floor(v) != v) mi_input_error(arg, NULL, "`%s` must be a whole number, at least %d.", arg, lo);
  return v > INT_MAX ? INT_MAX : (int) v;
}

static MI_NORET void not_features (void) { mi_input_error("max_features", NULL, "`max_features` must be counts, fractions, 'sqrt', 'log2' or 'all'."); }

static int features_of (const mi_node *x, size_t k, int p) {
  double v;
  if (x->type == MI_T_STRING) {
    const char *s = x->v.s[k];
    if (strcmp(s, "sqrt") == 0) return (int) floor(sqrt(p)) > 1 ? (int) floor(sqrt(p)) : 1;
    if (strcmp(s, "log2") == 0) return (int) floor(log2(p)) > 1 ? (int) floor(log2(p)) : 1;
    if (strcmp(s, "all") == 0)  return p;
    char *end;
    v = strtod(s, &end);
    if (end == s) not_features();
    while (*end == ' ' || (*end >= '\t' && *end <= '\r')) end++;
    if (*end || mi_isnan(v)) not_features();
  }
  else v = x->type == MI_T_DOUBLE ? x->v.d[k] : x->v.i[k];
  if (!mi_isfinite(v) || v <= 0) mi_input_error("max_features", NULL, "`max_features` must be positive.");
  if (v < 1) { int m = (int) floor(v * p); return m > 1 ? m : 1; }
  if (v != floor(v)) mi_input_error("max_features", NULL, "`max_features` must be a whole number (a count), or a fraction below 1.");
  if (v > p) mi_input_error("max_features", NULL, "`max_features` (%d) must be at most the number of features (%d).", v > INT_MAX ? INT_MAX : (int) v, p);
  return (int) v;
}

static int once (int *x, int n) {
  int m = 0;
  for (int k = 0; k < n; k++) {
    int seen = 0;
    for (int j = 0; j < m; j++) seen |= x[j] == x[k];
    if (!seen) x[m++] = x[k];
  }
  return m;
}

// `quiet`: what "auto" chose has been said.
static void read_settings (mi_frame_t *f, int p, int cls, const char *const *classes, int k, int quiet, settings_t *s) {

  memset(s, 0, sizeof(*s));
  s->n_trees   = mi_at_most(whole(f, "n_trees", 1), "n_trees", 1000000);
  s->min_split = whole(f, "min_samples_split", 2);
  s->max_depth = is_null(mi_frame_value(f, "max_depth")) ? MI_NA_INT : whole(f, "max_depth", 1);
  const char    *what = cls ? "classification" : "regression";
  const mi_node *mf = mi_frame_value(f, "max_features"), *msl = mi_frame_value(f, "min_samples_leaf"), *crit = mi_frame_value(f, "criterion"), *cw = mi_frame_value(f, "class_weight"), *ms = mi_frame_value(f, "max_samples");
  if (is_null(mf) || mi_is_auto(mf)) {
    mf = mi_string(cls ? "sqrt" : "all");
    if (!quiet) mi_say_chosen(f, "max_features", mi_text("max_features = %s: %s.", mf->v.s[0], what), mi_result_node(mf));
  }
  if (!((mf->type == MI_T_STRING && !mi_node_inherits(mf, "factor")) || mi_is_numeric(mf)) || !mf->n || mi_any_missing(mf)) not_features();
  int *a = ints(mf->n), na, *b, nb, ok;
  for (size_t j = 0; j < mf->n; j++) a[j] = features_of(mf, j, p);
  na = once(a, (int) mf->n);
  ok = msl && mi_is_numeric(msl) && msl->n > 0;
  b  = ints(ok ? msl->n : 0);
  for (size_t j = 0; ok && j < msl->n; j++) {
    double v = msl->type == MI_T_DOUBLE ? msl->v.d[j] : msl->v.i[j] == MI_NA_INT ? MI_NA_REAL : msl->v.i[j];
    ok = mi_isfinite(v) && v >= 1 && floor(v) == v;
    b[j] = !ok ? 0 : v > INT_MAX ? INT_MAX : (int) v;
  }
  if (!ok) mi_input_error("min_samples_leaf", NULL, "`min_samples_leaf` must be whole numbers, at least 1.");
  nb = once(b, (int) msl->n);
  s->n_grid   = na * nb;
  s->features = ints((size_t) s->n_grid);
  s->leaf     = ints((size_t) s->n_grid);
  for (int j = 0, e = 0; j < nb; j++) for (int i = 0; i < na; i++, e++) { s->features[e] = a[i]; s->leaf[e] = b[j]; }

  if (is_null(crit) || mi_is_auto(crit)) {
    crit = mi_string(cls ? "gini" : "squared_error");
    if (!quiet) mi_say_chosen(f, "criterion", mi_text("criterion = %s: %s.", crit->v.s[0], what), mi_result_node(crit));
  }
  if (crit->type != MI_T_STRING || mi_node_inherits(crit, "factor") || crit->n != 1 || !crit->v.s[0]) mi_input_error("criterion", NULL, "`criterion` must be one string.");
  const char *c = crit->v.s[0];
  if (cls) {
    if (strcmp(c, "gini") != 0 && strcmp(c, "entropy") != 0) mi_input_error("criterion", NULL, "`criterion` must be 'gini' or 'entropy' for classification.");
    s->criterion = strcmp(c, "entropy") == 0;
    s->crit_name = s->criterion ? "entropy" : "gini";
  }
  else {
    if (strcmp(c, "mse") != 0 && strcmp(c, "squared_error") != 0) mi_input_error("criterion", NULL, "`criterion` must be 'squared_error' for regression.");
    s->criterion = 2;
    s->crit_name = "squared_error";
  }

  if (!is_null(cw)) {
    if (!cls) mi_input_error("class_weight", NULL, "`class_weight` is for classification only.");
    const mi_node *names = mi_node_attr(cw, "names");
    s->weight_label = cw;
    if (cw->type == MI_T_STRING && !mi_node_inherits(cw, "factor") && cw->n == 1 && cw->v.s[0] && (strcmp(cw->v.s[0], "balanced") == 0 || strcmp(cw->v.s[0], "balanced_subsample") == 0)) {
      s->balanced     = 1;
      s->balanced_sub = strcmp(cw->v.s[0], "balanced") != 0;
    }
    else {
      int good = mi_is_numeric(cw) && names && cw->n > 0;
      s->weight = doubles((size_t) k);
      for (int l = 0; l < k; l++) s->weight[l] = 1;
      double *v = doubles(cw->n);
      for (size_t j = 0; good && j < cw->n; j++) {
        v[j] = cw->type == MI_T_DOUBLE ? cw->v.d[j] : cw->v.i[j] == MI_NA_INT ? MI_NA_REAL : cw->v.i[j];
        good = mi_isfinite(v[j]) && v[j] > 0;
      }
      if (!good) mi_input_error("class_weight", NULL, "`class_weight` must be 'balanced', 'balanced_subsample', or a named vector of positive weights.");
      const char **bad = (const char **) mi_alloc(cw->n + 1, sizeof(char *));
      int          n_bad = 0;
      for (size_t j = 0; j < cw->n; j++) {
        int at = -1, seen = 0;
        for (int l = 0; l < k; l++) if (names->v.s[j] && strcmp(names->v.s[j], classes[l]) == 0) at = l;
        if (at >= 0) { s->weight[at] = v[j]; continue; }
        for (int l = 0; l < n_bad; l++) seen |= strcmp(bad[l], names->v.s[j] ? names->v.s[j] : "NA") == 0;
        if (!seen) bad[n_bad++] = names->v.s[j] ? names->v.s[j] : "NA";
      }
      if (n_bad) mi_input_error("class_weight", NULL, "`class_weight` names classes that `y` lacks: %s.", mi_name_list(bad, n_bad));
    }
  }
  if (!is_null(ms)) {
    double v;
    if (!mi_one_number(ms, &v) || !(v > 0 && v <= INT_MAX) || (v >= 1 && v != floor(v))) mi_input_error("max_samples", NULL, "`max_samples` must be a count, or a fraction below 1.");
    s->has_samples = 1;
    s->samples[0]  = v >= 1 ? 1 : 2;
    s->samples[1]  = v;
  }
}


//======================================================
// The table (rf_table()), and forests (rf_grow(), rf_oob()).
//======================================================
static void read_table (ecomatrix_t *em, int norm, double pseudocount, int dense, int cpus, rf_table_t *t) {   // (Frees `em`.)
  int logs = norm == NORM_CLR || norm == NORM_LOG, n = em->n_samples, p = em->n_otus;
  memset(t, 0, sizeof(*t));
  t->n = n;
  t->p = p;
  if (norm) normalize(em, norm, cpus, pseudocount, NULL);
  size_t  len;
  double *v;
  if (logs || dense) {
    len = (size_t) n * (size_t) p;
    t->dense = v = doubles(len);
    ecomatrix_dense(em, 1, logs ? em->clr_vec : NULL, v);
  }
  else {
    int *ptr = ints((size_t) p + 1), *row = ints((size_t) em->nnz), *at = ints((size_t) p);
    len = (size_t) em->nnz;
    v   = doubles(len);
    memset(ptr, 0, ((size_t) p + 2) * sizeof(int));
    for (size_t e = 0; e < len; e++) ptr[em->otu_vec[e] + 1]++;
    for (int j = 0; j < p; j++) { ptr[j + 1] += ptr[j]; at[j] = ptr[j]; }
    for (int i = 0; i < n; i++) for (int e = em->pos_vec[i]; e < em->pos_vec[i + 1]; e++) { int c = at[em->otu_vec[e]]++; row[c] = i; v[c] = em->val_vec[e]; }
    t->row = row;
    t->col_ptr = ptr;
    t->val = v;
  }
  free_all();
  for (size_t e = 0; e < len; e++) if (!mi_isfinite(v[e])) mi_stop("The normalized `counts` contain NA, NaN, or infinite values."); // # nocov
}

static rf_tree_t *kept_trees = NULL;   // grow()'s, while an error could leave them
static int        kept_n     = 0;

typedef struct {
  rf_forest_t   F;
  int           n_nodes, *off, *left, *right, *feature;
  double       *threshold, *value, *impurity, *weighted;
  double       *importance;   // Of a forest of some features alone (grow_some()): all p; else NULL.
  // Out of bag (rf_oob()): k x n, how many trees, the prediction (a class from 0).
  double       *oob, *pred, error, score;
  int          *used;
} forest_t;

static void grow (const rf_table_t *t, const int *rows, int n, const double *y, int k, const settings_t *s, int g, int seed, double stream, int cpus, forest_t *o) {
  double *cw = NULL;
  if ((s->balanced && !s->balanced_sub) || s->weight) {
    double *w = s->weight;
    cw = doubles((size_t) n);
    if (!w) {
      int *cnt = ints((size_t) k), kp = 0;
      memset(cnt, 0, ((size_t) k + 1) * sizeof(int));
      for (int i = 0; i < n; i++) cnt[(int) y[i]]++;
      for (int l = 0; l < k; l++) kp += cnt[l] > 0;
      w = doubles((size_t) k);
      for (int l = 0; l < k; l++) w[l] = n / ((double) kp * cnt[l]);
    }
    for (int i = 0; i < n; i++) cw[i] = w[(int) y[i]];
  }
  rf_params_t par = { k, s->n_trees, s->features[g], s->leaf[g], s->min_split, s->max_depth, s->criterion, s->balanced_sub, s->has_samples ? s->samples : NULL, cw, seed, (uint64_t) stream, NULL };
  int        *inbag = ints((size_t) n * (size_t) s->n_trees), one = k > 0 ? k : 1;
  // (rf_grow()'s trees are malloc()'s own. The arrays below may be refused, and
  // that error leaves from here: so the trees are kept in sight until they are
  // copied, and a call that never got that far has them freed by the next.)
  if (kept_trees) { rf_trees_free(kept_trees, kept_n); kept_trees = NULL; }
  rf_tree_t  *trees = rf_grow(t, rows, n, y, &par, cpus, inbag);
  kept_trees = trees; kept_n = s->n_trees;
  int         total = o->n_nodes = rf_trees_nodes(trees, s->n_trees);
  o->off       = ints((size_t) s->n_trees + 1);
  o->left      = ints((size_t) total);
  o->right     = ints((size_t) total);
  o->feature   = ints((size_t) total);
  o->threshold = doubles((size_t) total);
  o->value     = doubles((size_t) total * (size_t) one);
  o->impurity  = doubles((size_t) total);
  o->weighted  = doubles((size_t) total);
  rf_trees_copy(trees, s->n_trees, one, o->off, o->left, o->right, o->feature, o->threshold, o->value, o->impurity, ints((size_t) total), o->weighted);
  rf_trees_free(trees, s->n_trees);
  kept_trees = NULL;
  rf_forest_t F = { s->n_trees, one, o->off, o->left, o->right, o->feature, o->threshold, o->value, inbag, n };
  o->F   = F;
  o->oob = o->importance = NULL;
}

// ... on the m features `sel` alone (rf_grow()'s `sel`): as a forest of the whole
// table, whose importances are those among these features, and 0 for the others.
static void grow_some (const rf_table_t *t, const int *sel, int m, const int *rows, int n, const double *y, int k, const settings_t *s, int g, int seed, double stream, int cpus, forest_t *o) {
  if (!sel) { grow(t, rows, n, y, k, s, g, seed, stream, cpus, o); return; }
  rf_table_t part = *t;
  part.p = m;
  if (t->dense) {
    double *x = cells(t->n, m);
    for (int j = 0; j < m; j++) memcpy(x + (size_t) j * t->n, t->dense + (size_t) sel[j] * t->n, (size_t) t->n * sizeof(double));
    part.dense = x;
  }
  else {
    int *ptr = ints((size_t) m + 1), *row;
    ptr[0] = 0;
    for (int j = 0; j < m; j++) ptr[j + 1] = ptr[j] + t->col_ptr[sel[j] + 1] - t->col_ptr[sel[j]];
    double *val = doubles((size_t) ptr[m]);
    row = ints((size_t) ptr[m]);
    for (int j = 0; j < m; j++) {
      size_t len = (size_t) (ptr[j + 1] - ptr[j]);
      if (!len) continue;
      memcpy(row + ptr[j], t->row + t->col_ptr[sel[j]], len * sizeof(int));
      memcpy(val + ptr[j], t->val + t->col_ptr[sel[j]], len * sizeof(double));
    }
    part.col_ptr = ptr;
    part.row     = row;
    part.val     = val;
  }
  grow(&part, rows, n, y, k, s, g, seed, stream, cpus, o);
  double *imp = doubles((size_t) m);
  o->importance = doubles((size_t) t->p);
  for (int j = 0; j < t->p; j++) o->importance[j] = 0;
  rf_importance(&o->F, o->impurity, o->weighted, m, imp);
  for (int j = 0; j < m; j++) o->importance[sel[j]] = imp[j];
  for (int e = 0; e < o->n_nodes; e++) if (o->feature[e] >= 0) o->feature[e] = sel[o->feature[e]];
}

static void importance (const forest_t *o, int p, double *out) {
  if (o->importance) memcpy(out, o->importance, (size_t) p * sizeof(double));
  else rf_importance(&o->F, o->impurity, o->weighted, p, out);
}

double mi_r_squared (const double *obs, const double *pred, int n) {   // rf_r2()
  double *a = doubles((size_t) n), *b = doubles((size_t) n), m = mi_mean(obs, (size_t) n, 0), tot, res;
  for (int i = 0; i < n; i++) { double d = obs[i] - m, e = obs[i] - pred[i]; a[i] = d * d; b[i] = e * e; }
  tot = mi_sum(a, (size_t) n, 0);
  res = mi_sum(b, (size_t) n, 0);
  return tot == 0 ? (res == 0 ? 1 : 0) : 1 - res / tot;
}

double mi_mean_square (const double *a, const double *b, int n) {
  double *v = doubles((size_t) n);
  for (int i = 0; i < n; i++) { double d = a[i] - b[i]; v[i] = d * d; }
  return mi_mean(v, (size_t) n, 0);
}

void mi_line_fit (const double *x, const double *y, int n, double *slope, double *intercept, double *r) {   // rf_linregress()
  double *a = doubles((size_t) n), *b = doubles((size_t) n), *d = doubles((size_t) n), mx = mi_mean(x, (size_t) n, 0), my = mi_mean(y, (size_t) n, 0), xx, yy, xy;
  for (int i = 0; i < n; i++) { a[i] = (x[i] - mx) * (x[i] - mx); b[i] = (y[i] - my) * (y[i] - my); d[i] = (x[i] - mx) * (y[i] - my); }
  xx = mi_mean(a, (size_t) n, 0);
  yy = mi_mean(b, (size_t) n, 0);
  xy = mi_mean(d, (size_t) n, 0);
  *slope     = xx == 0 ? MI_NA_REAL : xy / xx;
  *intercept = my - *slope * mx;
  *r         = xx == 0 || yy == 0 ? 0 : xy / sqrt(xx * yy);
  if (*r > 1)  *r = 1;
  if (*r < -1) *r = -1;
}

// max.col() of one sample's k values, from 0.
static int top_of (const double *v, int k) { int b = 0; for (int l = 1; l < k; l++) if (v[l] > v[b]) b = l; return b; }

static void out_of_bag (const rf_table_t *t, const int *rows, int n, const double *y, int k, int cpus, forest_t *o) {
  int     one = k > 0 ? k : 1, m = 0, wrong = 0;
  double *yy = doubles((size_t) n), *pp = doubles((size_t) n);
  o->oob  = cells(one, n);
  o->used = ints((size_t) n);
  o->pred = doubles((size_t) n);
  rf_predict(&o->F, t, rows, n, 1, cpus, o->oob, o->used);
  for (int i = 0; i < n; i++) {
    double *v = o->oob + (size_t) i * one;
    if (!o->used[i]) {
      for (int l = 0; l < one; l++) v[l] = MI_NA_REAL;
      o->pred[i] = MI_NA_REAL;
      continue;
    }
    o->pred[i] = k > 0 ? top_of(v, k) : v[0];
    wrong += o->pred[i] != y[i];
    yy[m]   = y[i];
    pp[m++] = o->pred[i];
  }
  o->error = !m ? MI_NA_REAL : k > 0 ? wrong / (double) m : mi_mean_square(pp, yy, m);
  o->score = !m ? MI_NA_REAL : k > 0 ? 1 - o->error : mi_r_squared(yy, pp, m);
}


//======================================================
// The summaries (rf_summaries()).
//======================================================
static double sd_of (const double *x, int n) {   // sqrt(mean((x - mean(x))^2))
  double *m = doubles((size_t) n), mu = mi_mean(x, (size_t) n, 0);
  for (int i = 0; i < n; i++) m[i] = mu;
  return sqrt(mi_mean_square(x, m, n));
}

static double interp (double x, const mi_curve_t *c) {   // rf_interp()
  int n = c->n, j = 0;
  if (x >= c->a[n - 1]) return c->b[n - 1];
  while (j < n && c->a[j] <= x) j++;
  if (!j) return c->b[0]; // # nocov: the first is 0
  double slope = (c->b[j] - c->b[j - 1]) / (c->a[j] - c->a[j - 1]);
  return slope * (x - c->a[j - 1]) + c->b[j - 1];
}

// rf_roc() and rf_pr(): of n samples with codes `y` and chances `x` (k x n).
typedef struct { mi_node *roc, *pr; double *auc, *ap; } curves_t;   // auc, ap: by class, then micro and macro

static void read_curves (const double *y, const double *x, int n, int k, const char *const *classes, curves_t *o) {
  o->auc = doubles((size_t) k + 2);
  o->ap  = doubles((size_t) k + 2);
  for (int l = 0; l < k + 2; l++) o->auc[l] = o->ap[l] = MI_NA_REAL;
  if (!n) {
    o->roc = mi_curves_node(NULL, NULL, 0, "fpr", "tpr");
    o->pr  = mi_curves_node(NULL, NULL, 0, "recall", "precision");
    mi_set(o->pr, "prevalence", mi_named_numbers(NULL, NULL, 0));
    return;
  }
  mi_curve_t  *r = (mi_curve_t *) mi_alloc((size_t) k + 2, sizeof(mi_curve_t)), *q = (mi_curve_t *) mi_alloc((size_t) k + 2, sizeof(mi_curve_t));
  const char **names = (const char **) mi_alloc((size_t) k + 2, sizeof(char *));
  double      *bin = cells(k, n), *t = doubles((size_t) n), *v = doubles((size_t) n), *prev = doubles((size_t) k + 1);
  for (int i = 0; i < n; i++) for (int l = 0; l < k; l++) bin[l + (size_t) i * k] = y[i] == l;
  for (int l = 0; l < k; l++) {
    for (int i = 0; i < n; i++) { t[i] = bin[l + (size_t) i * k]; v[i] = x[l + (size_t) i * k]; }
    mi_roc_curve(t, v, n, &r[l]);
    mi_pr_curve(t, v, n, &q[l]);
    o->auc[l] = mi_roc_area(&r[l]);
    o->ap[l]  = mi_average_precision(&q[l]);
    prev[l]   = mi_mean(t, (size_t) n, 0);
    names[l]  = classes[l];
  }
  if (k == 2) {
    o->roc = mi_curves_node(r + 1, names + 1, 1, "fpr", "tpr");
    o->pr  = mi_curves_node(q + 1, names + 1, 1, "recall", "precision");
    mi_set(o->pr, "prevalence", mi_named_numbers(prev + 1, names + 1, 1));
    return;
  }
  names[k]     = "micro";
  names[k + 1] = "macro";
  mi_roc_curve(bin, x, n * k, &r[k]);
  mi_pr_curve(bin, x, n * k, &q[k]);
  // The mean of the classes' curves, at every rate that one of them has.
  int     m = 0, u = 0, *at;
  for (int l = 0; l < k; l++) m += r[l].n;
  double *all = doubles((size_t) m), *each = doubles((size_t) m), *mean = doubles((size_t) m);
  m = 0;
  for (int l = 0; l < k; l++) for (int i = 0; i < r[l].n; i++) if (!mi_isnan(r[l].a[i])) all[m++] = r[l].a[i];
  at = ints((size_t) m);
  mi_key_t key = { all, NULL, 0 };
  mi_order(&key, 1, m, at, ints((size_t) m));
  for (int i = 0; i < m; i++) if (!u || each[u - 1] != all[at[i]]) each[u++] = all[at[i]];
  for (int i = 0; i < u; i++) mean[i] = 0;
  for (int l = 0; l < k; l++) {
    // (R's own words, of findInterval(): samples of one class alone.)
    if (any_nan(r[l].a, r[l].n)) mi_error("'vec' must be sorted non-decreasingly and not contain NAs");
    for (int i = 0; i < u; i++) mean[i] += interp(each[i], &r[l]);
  }
  for (int i = 0; i < u; i++) { mean[i] /= k; all[i] = MI_NA_REAL; }
  r[k + 1].n = u;
  r[k + 1].a = each;
  r[k + 1].b = mean;
  r[k + 1].threshold = all;
  o->auc[k]     = mi_roc_area(&r[k]);
  o->auc[k + 1] = mi_roc_area(&r[k + 1]);
  o->ap[k]      = mi_average_precision(&q[k]);
  o->ap[k + 1]  = mi_mean(o->ap, (size_t) k, 0);
  prev[k]       = 1 / (double) k;
  o->roc = mi_curves_node(r, names, k + 2, "fpr", "tpr");
  o->pr  = mi_curves_node(q, names, k + 1, "recall", "precision");
  mi_set(o->pr, "prevalence", mi_named_numbers(prev, names, k + 1));
}

static mi_node *codes_node (const int *code, int n, const char **levels, int k) {
  mi_factor_t g = { n, (int *) code, k, levels, 0, NULL, -1 };
  return mi_factor_node(&g);
}

typedef struct {
  int               n, k, n_folds;
  const int        *fold;       // from 1
  const double     *y, *cv;     // cv: k x n (or 1 x n)
  const forest_t   *full;
  const mi_factor_t *g;
  const mi_node    *samples, *observed;
} summary_t;

// data.frame(sample = , observed = , predicted = , fold = , oob_predicted = ), whose rows have the names of `y`.
static mi_node *predictions (const summary_t *s, mi_node *cv, mi_node *oob) {
  mi_node       *df = mi_df_new(s->n), *fold = mi_node_new(mi_result_pool(), MI_T_INTEGER, (size_t) s->n), *own = mi_node_copy(mi_result_pool(), s->observed);
  const mi_node *names = mi_node_attr(s->observed, "names");
  mi_node_set_attr(mi_result_pool(), own, "names", NULL);
  for (int i = 0; i < s->n; i++) fold->v.i[i] = s->n_folds >= 2 ? s->fold[i] : MI_NA_INT;
  mi_df_add(df, "sample",        mi_result_node(s->samples));
  mi_df_add(df, "observed",      own);
  mi_df_add(df, "predicted",     cv);
  mi_df_add(df, "fold",          fold);
  mi_df_add(df, "oob_predicted", oob);
  if (names && names->n == (size_t) s->n) {
    int *at, ok = 1;
    for (int i = 0; i < s->n; i++) ok &= names->v.s[i] != NULL;
    if (ok) mi_match_names(names->v.s, s->n, names->v.s, s->n, &at);
    for (int i = 0; ok && i < s->n; i++) ok = at[i] == i;
    if (ok) mi_df_row_names(df, names->v.s);
  }
  return df;
}

static mi_node *classes_of (const summary_t *s) {

  int          n = s->n, k = s->k, has = s->n_folds >= 2, *cv = ints((size_t) n), *oob = ints((size_t) n), m = 0;
  const char **lev = s->g->levels;
  double       na = MI_NA_REAL;
  for (int i = 0; i < n; i++) {
    cv[i]  = has ? top_of(s->cv + (size_t) i * k, k) : -1;
    oob[i] = mi_isnan(s->full->pred[i]) ? -1 : (int) s->full->pred[i];
  }
  mi_node *pr = predictions(s, codes_node(cv, n, lev, k), codes_node(oob, n, lev, k));
  for (int l = 0; l < k; l++) {
    mi_node *v = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) n);
    for (int i = 0; i < n; i++) v->v.d[i] = s->cv[l + (size_t) i * k];
    mi_df_add(pr, mi_pool_string(mi_result_pool(), mi_text("prob_%s", lev[l] ? lev[l] : "NA")), v);
  }
  mi_df_built(pr);

  // The samples with a prediction, from the folds or else out of bag.
  const int    *use = has ? cv : oob;
  const double *px = has ? s->cv : s->full->oob;
  double       *yy = doubles((size_t) n), *xx = cells(k, n), *fold = doubles((size_t) s->n_folds), *recall = doubles((size_t) k);
  int          *size = ints((size_t) k), *hits = ints((size_t) k), *conf = ints((size_t) k * (size_t) k), right = 0, most = 0;
  memset(size, 0, ((size_t) k + 1) * sizeof(int));
  memset(hits, 0, ((size_t) k + 1) * sizeof(int));
  memset(conf, 0, ((size_t) k * (size_t) k + 1) * sizeof(int));
  for (int i = 0; i < n; i++) {
    int c = (int) s->y[i];
    size[c]++;
    if (has && cv[i] == c) { right++; hits[c]++; }
    if (use[i] < 0) continue;
    conf[c + (size_t) use[i] * k]++;
    yy[m] = c;
    memcpy(xx + (size_t) m++ * k, px + (size_t) i * k, (size_t) k * sizeof(double));
  }
  for (int l = 0; l < k; l++) { if (size[l] > most) most = size[l]; recall[l] = hits[l] / (double) size[l]; }
  for (int b = 1; has && b <= s->n_folds; b++) {
    int all = 0, ok = 0;
    for (int i = 0; i < n; i++) if (s->fold[i] == b) { all++; ok += cv[i] == (int) s->y[i]; }
    fold[b - 1] = ok / (double) all;
  }
  curves_t c;
  read_curves(yy, xx, m, k, lev, &c);
  double acc = has ? right / (double) n : na, base = most / (double) n, v[11];
  static const char *const FIRST[] = { "accuracy", "accuracy_fold_mean", "accuracy_fold_sd", "balanced_accuracy", "baseline_accuracy", "accuracy_ratio" },
                    *const MANY[] = { "auc_macro", "auc_micro", "auprc_macro", "auprc_micro" };
  const char *names[11];
  int         q = 6;
  for (int e = 0; e < 6; e++) names[e] = FIRST[e];
  v[0] = acc;
  v[1] = has ? mi_mean(fold, (size_t) s->n_folds, 0) : na;
  v[2] = has ? sd_of(fold, s->n_folds) : na;
  v[3] = has ? mi_mean(recall, (size_t) k, 0) : na;
  v[4] = base;
  v[5] = has ? acc / base : na;
  if (k == 2) {
    names[q] = "auc";   v[q++] = has ? c.auc[1] : na;
    names[q] = "auprc"; v[q++] = has ? c.ap[1] : na;
  }
  else {
    const double x[] = { c.auc[k + 1], c.auc[k], c.ap[k + 1], c.ap[k] };
    for (int e = 0; e < 4; e++) { names[q] = MANY[e]; v[q++] = has ? x[e] : na; }
  }
  names[q] = "oob_accuracy";
  v[q++]   = s->full->score;
  mi_node *cm = mi_int_matrix(conf, k, k, mi_strings(lev, k), mi_strings(lev, k)), *dn = mi_node_attr(cm, "dimnames");
  static const char *const SIDES[] = { "observed", "predicted", NULL };
  mi_set(dn, "names", mi_words(SIDES));
  return mi_list(5, "predictions", pr, "performance", mi_named_numbers(v, names, q), "confusion", cm, "roc", c.roc, "pr", c.pr);
}

static mi_node *numbers_of (const summary_t *s) {

  int     n = s->n, has = s->n_folds >= 2;
  double  na = MI_NA_REAL, *fold = doubles((size_t) s->n_folds), v[8];
  for (int e = 0; e < 8; e++) v[e] = na;
  mi_node *pr = predictions(s, mi_numbers(s->cv, n, NULL), mi_numbers(s->full->pred, n, NULL));
  mi_df_built(pr);
  if (has) {
    const double *x = s->y, *y = s->cv;
    double       *a = doubles((size_t) n), *b = doubles((size_t) n);
    for (int f = 1; f <= s->n_folds; f++) {
      int m = 0;
      for (int i = 0; i < n; i++) if (s->fold[i] == f) { a[m] = y[i]; b[m++] = x[i]; }
      fold[f - 1] = mi_mean_square(a, b, m);
    }
    v[0] = mi_mean_square(y, x, n);
    v[1] = mi_r_squared(x, y, n);
    v[2] = mi_mean(fold, (size_t) s->n_folds, 0);
    v[3] = sd_of(fold, s->n_folds);
    mi_line_fit(x, y, n, &v[4], &v[5], &v[6]);
  }
  v[7] = s->full->score;
  static const char *const NAMES[] = { "mse", "r_squared", "mse_fold_mean", "mse_fold_sd", "slope", "intercept", "r", "oob_r_squared" };
  return mi_list(2, "predictions", pr, "performance", mi_named_numbers(v, NAMES, 8));
}


//======================================================
// Recursive feature elimination (rf_rfe(), which has what
// it does): scikit-learn 1.9.1's RFECV (BSD-3,
// Copyright (c) 2007-2026 The scikit-learn developers),
// of regression forests.
//======================================================
typedef struct {
  mi_frame_t       *f;
  const rf_table_t *t;
  const int        *rows;
  const double     *y;
  int               n, step;
} rfe_t;

// sklearn's r2_score().
static double numpy_r2 (const double *obs, const double *pred, int n) {
  double *a = doubles((size_t) n), *b = doubles((size_t) n), mean = rf_sum(obs, n) / n, num, den;
  for (int i = 0; i < n; i++) { a[i] = (obs[i] - pred[i]) * (obs[i] - pred[i]); b[i] = (obs[i] - mean) * (obs[i] - mean); }
  num = rf_sum(a, n);
  den = rf_sum(b, n);
  return den != 0 ? 1 - num / den : num == 0 ? 1 : 0;
}

// one_rfe(): the features from all p down to `most`; trained on the samples whose
// `fold` isn't f (0: on all), and scored on the others after each round, into
// `score`, with how many features there were into `size`. Returns the rounds scored.
static int eliminate (const rfe_t *a, const int *fold, int f, int most, char *support, int *ranking, int *size, double *score) {
  int     p = a->t->p, left = p, rounds = 0, *tr = ints((size_t) a->n), *te = ints((size_t) a->n), nt = 0, ne = 0;
  double *y = doubles((size_t) a->n), *obs = doubles((size_t) a->n);
  for (int j = 0; j < p; j++) { support[j] = 1; ranking[j] = 1; }
  for (int i = 0; i < a->n; i++) if (!f || fold[i] != f) { tr[nt] = a->rows[i]; y[nt++] = a->y[i]; } else { te[ne] = a->rows[i]; obs[ne++] = a->y[i]; }
  for (int r = 0; left > most || (score && left == most); r++) {
    void      *mark = mi_mark();
    int       *sel = ints((size_t) left), *o = ints((size_t) left), m = 0;
    forest_t   fr;
    settings_t s;
    for (int j = 0; j < p; j++) if (support[j]) sel[m++] = j;
    read_settings(a->f, m, 0, NULL, 0, 1, &s);
    grow_some(a->t, sel, m, tr, nt, y, 0, &s, 0, a->f->seed, 288230376151711744.0 + (f * 1048576.0 + r) * 4294967296.0, a->f->cpus, &fr);   // 2^58 + (f 2^20 + r) 2^32
    if (score) {
      double *pred = doubles((size_t) ne);
      rf_predict(&fr.F, a->t, te, ne, 0, a->f->cpus, pred, ints((size_t) ne));
      size[rounds]    = m;
      score[rounds++] = numpy_r2(obs, pred, ne);
    }
    int drop = left - most < a->step ? left - most : a->step;
    if (drop > 0) {
      double  *sq = doubles((size_t) m);
      mi_key_t key = { sq, NULL, 0 };
      for (int j = 0; j < m; j++) sq[j] = fr.importance[sel[j]] * fr.importance[sel[j]];
      mi_order(&key, 1, m, o, ints((size_t) m));
      for (int j = 0; j < drop; j++) support[sel[o[j]]] = 0;
      for (int j = 0; j < p; j++) ranking[j] += !support[j];
    }
    mi_release(mark);
    if (drop < 1) break;
    left -= drop;
  }
  return rounds;
}

// The features kept, from 0 (NULL: all of them); `*m` how many.
static int *selected (const rfe_t *a, int folds, const char *const *feats, int *m, mi_node **out) {

  int   n = a->n, p = a->t->p, *fold = ints((size_t) n), rounds = 0, best = -1, *size = ints((size_t) p + 1), *ranking = ints((size_t) p), *sel = ints((size_t) p);
  char *support = (char *) mi_alloc((size_t) p + 1, 1);
  if (n / folds < 2)
    mi_input_error("rfe_folds", NULL, "Recursive feature elimination needs at least two samples in each of its %d folds, but the training set has %d samples.", folds, n);
  for (int b = 0, e = 0; b < folds; b++) for (int k = n / folds + (b < n % folds); k > 0; k--) fold[e++] = b + 1;
  double *sc = NULL, *one = doubles((size_t) p + 1);
  for (int b = 0; b < folds; b++) {
    rounds = eliminate(a, fold, b + 1, 1, support, ranking, size, one);
    if (!sc) sc = cells(rounds, folds);
    memcpy(sc + (size_t) b * rounds, one, (size_t) rounds * sizeof(double));
  }
  // The largest sum over the folds, of the fewest features where several have it.
  double *mean = doubles((size_t) rounds), *sd = doubles((size_t) rounds), *sq = cells(rounds, folds), top = 0;
  for (int r = rounds - 1; r >= 0; r--) {
    double tot = sc[r];
    for (int b = 1; b < folds; b++) tot += sc[r + (size_t) b * rounds];
    if (!mi_isnan(tot) && (best < 0 || tot > top)) { best = r; top = tot; }
  }
  if (best < 0) best = rounds - 1; // # nocov: scores are numbers
  eliminate(a, NULL, 0, size[best], support, ranking, NULL, NULL);
  mi_row_sums(sc, (size_t) rounds, (size_t) folds, 1, 0, mean);
  for (int b = 0; b < folds; b++) for (int r = 0; r < rounds; r++) { size_t e = r + (size_t) b * rounds; sq[e] = (sc[e] - mean[r]) * (sc[e] - mean[r]); }
  mi_row_sums(sq, (size_t) rounds, (size_t) folds, 1, 0, sd);
  mi_node *tab = mi_df_new(rounds), *of = mi_node_new(mi_result_pool(), MI_T_INTEGER, (size_t) rounds);
  for (int c = -2; c < folds; c++) {
    mi_node *v = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) rounds);
    for (int r = 0; r < rounds; r++) { int e = rounds - 1 - r; of->v.i[r] = size[e]; v->v.d[r] = c == -2 ? mean[e] : c == -1 ? sqrt(sd[e]) : sc[e + (size_t) c * rounds]; }
    if (c == -2) mi_df_add(tab, "n_features", of);
    mi_df_add(tab, c == -2 ? "mean" : c == -1 ? "sd" : mi_pool_string(mi_result_pool(), mi_text("fold_%d", c + 1)), v);
  }
  mi_node *rank = mi_ints(ranking, p);
  mi_set(rank, "names", mi_strings(feats, p));
  *out = mi_list(2, "ranking", rank, "scores", tab);
  *m   = 0;
  for (int j = 0; j < p; j++) if (support[j]) sel[(*m)++] = j;
  return *m < p ? sel : NULL;
}


//======================================================
// random_forest() (rf_run())
//======================================================
static mi_node *run_random_forest (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "random_forest", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  return mi_forest_run(&f, NULL);
}

mi_node *mi_forest_run (mi_frame_t *whole_frame, mi_forest_opts_t *opts) {

  static const char *const COUNTS[] = { "counts", NULL }, *const VARS[] = { "y", "folds", NULL }, *const ORDER[] = { "counts", "norm", "pseudocount", "margin", "cpus", "seed" };
  mi_frame_t       f = *whole_frame;
  mi_dims_t        d;
  mi_rows_t        r;
  mi_formula_err_t err = { 0 };
  mi_na_rule(&f, COUNTS, VARS, 0);
  for (int a = 0; a < 6; a++) mi_check_arg(&f, ORDER[a]);
  if (f.norm == NORM_CHISQ)
    mi_input_error("norm", NULL, "`norm = 'chisq'` scales by the whole table's feature totals, so new samples could not be scaled as the training ones; choose another `norm`.");
  if (f.norm >= NORM_CSS)
    mi_input_error("norm", NULL, "`norm = '%s'` computes each sample's size factor from the whole table, so new samples could not be scaled as the training ones; choose another `norm`.", mi_norm_id(f.norm));
  mi_check_values(&f, MI_V_FINITE);
  mi_dims_read(&f, &d);
  int n0 = d.n, p = d.p, n = 0;
  if (n0 < 2) mi_input_error("counts", NULL, "`counts` must have at least two samples.");
  const char *const *ids = d.samples ? d.samples->v.s : NULL;
  const char       **feats = (const char **) mi_alloc((size_t) p + 1, sizeof(char *));
  for (int j = 0; j < p; j++) feats[j] = d.features ? d.features->v.s[j] : mi_pool_string(mi_result_pool(), mi_text("F%d", j + 1));

  const mi_node *yn = mi_frame_value(&f, "y"), *fn = mi_frame_value(&f, "folds"), *yv, *fv = NULL;
  mi_rows_read(&f, ids, n0, &r);
  if (is_null(yn)) mi_input_error("y", NULL, "`y` is required: one value per sample, or a column name of `data`.");
  if (mi_per_sample(yn, "y", &r.d, r.at, ids, n0, "`counts`", &yv, &err)) mi_formula_raise(&err);
  if (!is_null(fn) && mi_per_sample(fn, "folds", &r.d, r.at, ids, n0, "`counts`", &fv, &err)) mi_formula_raise(&err);
  int *rows = ints((size_t) n0);
  if (opts) {   // The given samples, in their order.
    n = opts->n_train;
    memcpy(rows, opts->train, (size_t) n * sizeof(int));
    yv = mi_take(yv, rows, n);
    if (fv) fv = mi_take(fv, rows, n); // # nocov: feature_volatility() takes no `folds`
  }
  else for (int i = 0; i < n0; i++) if (!mi_is_missing(yv, (size_t) i)) rows[n++] = i;
  if (!opts && n < n0) {   // # nocov start: mi_na_rule() has left them out
    mi_warning("Left out %d sample%s whose `y` is NA.", n0 - n, n0 - n == 1 ? "" : "s");
    if (n < 2) mi_input_error(NULL, NULL, "Fewer than two samples have a `y`.");
    yv = mi_take(yv, rows, n);
    if (fv) fv = mi_take(fv, rows, n);
  }               // # nocov end
  const char **sams = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
  for (int i = 0; i < n; i++) sams[i] = ids ? ids[rows[i]] : mi_pool_string(mi_result_pool(), mi_text("%d", rows[i] + 1));

  // The outcome.
  int         k = 0, cls = mi_node_inherits(yv, "factor") || yv->type == MI_T_STRING || yv->type == MI_T_LOGICAL;
  double     *y = doubles((size_t) n);
  mi_factor_t g;
  mi_node    *observed;
  memset(&g, 0, sizeof(g));
  if (cls) {
    mi_factor_read(yv, "y", &g);
    if (mi_node_inherits(yv, "factor")) {
      const mi_node *lev = mi_node_attr(yv, "levels");
      const char   **gone = (const char **) mi_alloc(lev->n + 1, sizeof(char *));
      char          *seen = (char *) mi_alloc(lev->n + 1, 1);
      int            m = 0;
      memset(seen, 0, lev->n + 1);
      for (int i = 0; i < n; i++) seen[yv->v.i[i] - 1] = 1;
      for (size_t l = 0; l < lev->n; l++) if (!seen[l]) gone[m++] = lev->v.s[l];
      if (m) mi_warning("Dropped unused `y` level%s: %s.", m > 1 ? "s" : "", mi_name_list(gone, m));
    }
    k = g.n_levels;
    if (k < 2) mi_input_error("y", NULL, "`y` must have at least two classes.");
    for (int i = 0; i < n; i++) y[i] = g.code[i];
    observed = mi_factor_node(&g);
  }
  else {
    if (!mi_is_numeric(yv)) mi_input_error("y", NULL, "`y` must be a factor, character, logical or numeric vector.");
    for (int i = 0; i < n; i++) { y[i] = yv->type == MI_T_DOUBLE ? yv->v.d[i] : yv->v.i[i]; if (!mi_isfinite(y[i])) mi_input_error("y", NULL, "`y` must be finite."); }
    observed = mi_node_copy(mi_result_pool(), yv);
  }

  settings_t s;
  read_settings(&f, p, cls, g.levels, k, 0, &s);
  int            how  = dt_choice(&f, "importance", "impurity permutation both");
  const mi_node *kf   = mi_frame_value(&f, "keep_forest");
  if (is_null(kf) || kf->type != MI_T_LOGICAL || kf->n != 1 || kf->v.i[0] == MI_NA_INT) mi_input_error("keep_forest", NULL, "`keep_forest` must be TRUE or FALSE.");

  // The folds.
  int            K, *fold = NULL;
  const mi_node *nf = mi_frame_value(&f, "n_folds");
  if (fv) {
    mi_factor_t b;
    mi_factor_read(fv, "folds", &b);
    if (mi_node_inherits(fv, "factor") && (size_t) b.n_levels < mi_node_attr(fv, "levels")->n) mi_input_error("folds", NULL, "Every fold in `folds` must have samples.");
    K = b.n_levels;
    if (K < 2) mi_input_error("folds", NULL, "`folds` must have at least two folds.");
    fold = ints((size_t) n);
    for (int i = 0; i < n; i++) fold[i] = b.code[i] + 1;
  }
  else {
    if (is_null(nf) || mi_is_auto(nf)) K = mi_default_folds(&f, 5, cls ? g.code : NULL, n, k, "class");
    else {
      K = whole(&f, "n_folds", 0);
      if (K == 1) K = 0;
      if (K > n) mi_input_error("n_folds", NULL, "`n_folds` (%d) must be at most the number of samples (%d).", K, n);
    }
    if (K >= 2) { fold = ints((size_t) n); mi_folds_new(cls ? g.code : NULL, n, k, K, f.seed, fold); }
  }
  for (int b = 1; b <= K; b++) {
    int m = 0, first = -1, two = 0;
    for (int i = 0; i < n; i++) if (fold[i] != b) { m++; if (first < 0) first = (int) y[i]; two |= cls && (int) y[i] != first; }
    if (cls && !two) mi_input_error("n_folds", NULL, "The training samples of fold %d have only one class.", b);
    if (m < 2) mi_input_error("n_folds", NULL, "Fold %d leaves fewer than two training samples.", b); // # nocov
  }

  rf_table_t t;
  init_n_ptrs(10);
  read_table(mi_table_matrix(&f.counts, f.margin), f.norm, f.pseudocount, f.counts.form == MI_TABLE_DENSE, f.cpus, &t);

  // Recursive feature elimination: the forests then use the features `sel` only.
  int *sel = NULL, n_sel = p;
  if (opts && opts->rfe_step > 0) {
    if (s.n_grid > 1) mi_input_error("rfe", NULL, "With recursive feature elimination, `max_features` and `min_samples_leaf` must be single values.");
    double step = opts->rfe_step < 1 ? floor(opts->rfe_step * p) : opts->rfe_step;
    rfe_t  a    = { &f, &t, rows, y, n, step < 1 ? 1 : step > INT_MAX ? INT_MAX : (int) step };
    sel = selected(&a, opts->rfe_folds, feats, &n_sel, &opts->rfe);
    if (sel) read_settings(&f, n_sel, cls, g.levels, k, 1, &s);
  }

  // The forests: of all the samples, and without each fold.
  int       one = cls ? k : 1, sets = K + 1, n_tune = s.n_grid > 1 ? sets * s.n_grid : 0, *chosen = ints((size_t) sets), never = 0;
  forest_t *fr = (forest_t *) mi_alloc((size_t) sets, sizeof(forest_t));
  double   *oob_error = doubles((size_t) n_tune);
  int     **at = (int **) mi_alloc((size_t) sets, sizeof(int *)), *size = ints((size_t) sets);
  for (int b = 0; b < sets; b++) {
    int     m = 0, *pos = ints((size_t) n), have = 0;
    double *yy = doubles((size_t) n), least = INFINITY;
    for (int i = 0; i < n; i++) if (!b || fold[i] != b) { pos[m] = rows[i]; yy[m++] = y[i]; }
    at[b]   = pos;
    size[b] = m;
    for (int e = 0; e < s.n_grid; e++) {
      forest_t one_of;
      double   bad = MI_NA_REAL;
      grow_some(&t, sel, n_sel, pos, m, yy, k, &s, e, f.seed, b * 4294967296.0, f.cpus, &one_of);
      if (s.n_grid > 1 || !b) {
        out_of_bag(&t, pos, m, yy, k, f.cpus, &one_of);
        bad = one_of.error;
        if (n_tune) oob_error[b * s.n_grid + e] = bad;
      }
      if (!have || (!mi_isnan(bad) && bad < least)) { fr[b] = one_of; least = mi_isnan(bad) ? INFINITY : bad; chosen[b] = e; have = 1; }
    }
  }
  const forest_t *full = &fr[0];
  for (int i = 0; i < n; i++) never += !full->used[i];
  if (never)
    mi_warning("%d sample%s never out of bag: %s OOB prediction%s NA. Use more trees.", never, never == 1 ? " was" : "s were", never == 1 ? "its" : "their", never == 1 ? " is" : "s are");

  double *cv = cells(one, n), *imp = doubles((size_t) p), *mean = doubles((size_t) p), *sd = doubles((size_t) p);
  for (size_t e = 0; e < (size_t) one * (size_t) n; e++) cv[e] = MI_NA_REAL;
  for (int j = 0; j < p; j++) mean[j] = sd[j] = MI_NA_REAL;
  if (K >= 2) {
    double *each = cells(p, K);
    for (int b = 1; b <= K; b++) {
      int    *te = ints((size_t) n), *pos = ints((size_t) n), m = 0;
      for (int i = 0; i < n; i++) if (fold[i] == b) { te[m] = rows[i]; pos[m++] = i; }
      double *v = cells(one, m);
      rf_predict(&fr[b].F, &t, te, m, 0, f.cpus, v, ints((size_t) m));
      for (int i = 0; i < m; i++) memcpy(cv + (size_t) pos[i] * one, v + (size_t) i * one, (size_t) one * sizeof(double));
      importance(&fr[b], p, each + (size_t) (b - 1) * p);
    }
    mi_row_sums(each, (size_t) p, (size_t) K, 1, 0, mean);
    for (int b = 0; b < K; b++) for (int j = 0; j < p; j++) { double *e = each + j + (size_t) b * p; *e = (*e - mean[j]) * (*e - mean[j]); }
    mi_row_sums(each, (size_t) p, (size_t) K, 1, 0, sd);
    for (int j = 0; j < p; j++) sd[j] = sqrt(sd[j]);
  }
  importance(full, p, imp);

  // The features by falling importance.
  double *pm = doubles((size_t) p), *ps = doubles((size_t) p), *down = doubles((size_t) p);
  if (how) rf_permutation(&full->F, &t, rows, n, y, cls, f.seed, f.cpus, pm, ps);
  int     *o = ints((size_t) p);
  mi_key_t key = { down, NULL, 0 };
  for (int j = 0; j < p; j++) down[j] = -(how ? pm : imp)[j];
  mi_order(&key, 1, p, o, ints((size_t) p));
  static const char *const COLUMNS[] = { "impurity", "impurity_cv_mean", "impurity_cv_sd", "permutation", "permutation_sd" };
  const double  *const columns[] = { imp, mean, sd, pm, ps };
  const char   **by = (const char **) mi_alloc((size_t) p + 1, sizeof(char *));
  mi_node       *tab = mi_df_new(p);
  for (int j = 0; j < p; j++) by[j] = feats[o[j]];
  mi_df_add(tab, "feature", mi_strings(by, p));
  for (int c = 0; c < (how ? 5 : 3); c++) {
    mi_node *v = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) p);
    for (int j = 0; j < p; j++) v->v.d[j] = columns[c][o[j]];
    mi_df_add(tab, COLUMNS[c], v);
  }

  summary_t sm = { n, one, K, fold, y, cv, full, &g, mi_strings(sams, n), observed };
  mi_node  *parts = cls ? classes_of(&sm) : numbers_of(&sm), *names = mi_node_attr(parts, "names"), *out;
  int       m = 0, N = (int) parts->n + 1 + (n_tune > 0) + (kf->v.i[0] == 1);
  out = mi_node_new(mi_result_pool(), MI_T_LIST, (size_t) N);
  mi_node_set(mi_result_pool(), out, (size_t) m++, "importance", tab);
  for (size_t e = 0; e < parts->n; e++) mi_node_set(mi_result_pool(), out, (size_t) m++, names->v.s[e], parts->v.list[e]);
  if (n_tune) {
    mi_node *tune = mi_df_new(n_tune), *of = mi_node_new(mi_result_pool(), MI_T_STRING, (size_t) n_tune), *c[3];
    for (int e = 0; e < 3; e++) c[e] = mi_node_new(mi_result_pool(), e < 2 ? MI_T_INTEGER : MI_T_LOGICAL, (size_t) n_tune);
    for (int b = 0, e = 0; b < sets; b++) {
      const char *nm = b ? mi_pool_string(mi_result_pool(), mi_text("fold %d", b)) : "full";
      for (int q = 0; q < s.n_grid; q++, e++) { of->v.s[e] = nm; c[0]->v.i[e] = s.features[q]; c[1]->v.i[e] = s.leaf[q]; c[2]->v.i[e] = q == chosen[b]; }
    }
    mi_df_add(tune, "training_set",     of);
    mi_df_add(tune, "max_features",     c[0]);
    mi_df_add(tune, "min_samples_leaf", c[1]);
    mi_df_add(tune, "oob_error",        mi_numbers(oob_error, n_tune, NULL));
    mi_df_add(tune, "chosen",           c[2]);
    mi_node_set(mi_result_pool(), out, (size_t) m++, "tuning", tune);
  }
  if (kf->v.i[0] == 1) {
    mi_node  *none = mi_node_new(mi_result_pool(), MI_T_NULL, 0), *value = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) one * (size_t) full->n_nodes);
    const int dim[] = { one, full->n_nodes };
    memcpy(value->v.d, full->value, value->n * sizeof(double));
    mi_set(value, "dim", mi_ints(dim, 2));
    mi_node *trees = mi_list(10, "offsets", mi_ints(full->off, s.n_trees + 1), "left", mi_ints(full->left, full->n_nodes), "right", mi_ints(full->right, full->n_nodes),
                             "feature", mi_ints(full->feature, full->n_nodes), "threshold", mi_numbers(full->threshold, full->n_nodes, NULL), "value", value,
                             "impurity", none, "n_node_samples", none, "weighted_n_node_samples", none, "inbag", none);
    mi_node_set(mi_result_pool(), out, (size_t) m++, "forest", mi_list(6, "trees", trees, "classes", cls ? mi_strings(g.levels, k) : none, "features", mi_strings(feats, p),
                                                                        "norm", mi_string(mi_norm_id(f.norm)), "pseudocount", mi_dbl(f.pseudocount), "type", mi_string(cls ? "classification" : "regression")));
  }
  if (opts) {   // The other samples, by the forest of the training ones.
    char *in = (char *) mi_alloc((size_t) n0 + 1, 1);
    memset(in, 0, (size_t) n0 + 1);
    for (int i = 0; i < n; i++) in[rows[i]] = 1;
    opts->out   = ints((size_t) n0);
    opts->n_out = 0;
    for (int i = 0; i < n0; i++) if (!in[i]) opts->out[opts->n_out++] = i;
    opts->value = doubles((size_t) opts->n_out);
    if (opts->n_out) rf_predict(&full->F, &t, opts->out, opts->n_out, 0, f.cpus, opts->value, ints((size_t) opts->n_out));
  }
  static const char *const KIND[] = { "random_forest", "model", NULL }, *const BASE[] = { NULL };
  const char *plots[6];
  m = 0;
  plots[m++] = "bar";
  if (cls) { plots[m++] = "roc"; plots[m++] = "pr"; plots[m++] = "heatmap"; } else plots[m++] = "scatter";
  if (n_tune) plots[m++] = "curve";
  plots[m] = NULL;
  mi_stamp_t st = { KIND, BASE, NULL, NULL, plots, f.norm ? mi_norm_id(f.norm) : NULL };
  mi_stamp(&f, out, &st);
  mi_set(out, "method",           mi_string("random_forest"));
  mi_set(out, "type",             mi_string(cls ? "classification" : "regression"));
  mi_set(out, "n_trees",          mi_int(s.n_trees));
  mi_set(out, "max_features",     mi_int(s.features[chosen[0]]));
  mi_set(out, "min_samples_leaf", mi_int(s.leaf[chosen[0]]));
  mi_set(out, "criterion",        mi_string(s.crit_name));
  if (s.weight_label) mi_set(out, "class_weight", mi_result_node(s.weight_label));
  mi_set(out, "n_folds",          mi_int(K));
  *whole_frame = f;
  return out;
}

// as.data.frame(x, part = part) of such a result (R/as_data_frame.r), or NULL.
const mi_node *mi_forest_table (const mi_node *x, const char *part) {
  const mi_node *v = mi_node_get(x, part);
  if (!v || v->type == MI_T_NULL) return NULL;
  if (strcmp(part, "confusion") == 0) {   // cell_frame()
    const mi_node *lev = mi_node_attr(v, "dimnames")->v.list[0];
    int            k = (int) lev->n;
    const char   **s[2];
    for (int e = 0; e < 2; e++) {
      s[e] = (const char **) mi_alloc((size_t) k * (size_t) k + 1, sizeof(char *));
      for (int c = 0; c < k * k; c++) s[e][c] = lev->v.s[e ? c / k : c % k];
    }
    mi_node *df = mi_df_new(k * k);
    mi_df_add(df, "observed",  mi_strings(s[0], k * k));
    mi_df_add(df, "predicted", mi_strings(s[1], k * k));
    mi_df_add(df, "n",         mi_ints(v->v.i, k * k));
    return df;
  }
  if (strcmp(part, "performance") == 0) {   // one_row()
    const mi_node *names = mi_node_attr(v, "names");
    mi_node       *df = mi_df_new(1);
    for (size_t c = 0; c < v->n; c++) mi_df_add(df, names->v.s[c], mi_numbers(v->v.d + c, 1, NULL));
    return df;
  }
  // plain_rows()
  const mi_node *names = mi_node_attr(v, "names"), *rn = mi_node_attr(v, "row.names");
  mi_node       *df = mi_df_new(mi_df_rows(v));
  if (rn && rn->type == MI_T_STRING && !mi_node_get(v, "feature")) mi_df_add(df, "feature", mi_result_node(rn));
  for (size_t c = 0; c < v->n; c++) mi_df_add(df, names->v.s[c], v->v.list[c]);
  return df;
}


//======================================================
// predict() of a random_forest() result (predict_mieco_
// random_forest()): `.predict` calls it.
//======================================================

// The trees of a fit, checked: rf_predict() follows them where they lead.
static int read_trees (const mi_node *x, int p, int k, rf_forest_t *F) {
  static const char *const INTS[] = { "offsets", "left", "right", "feature" };
  const mi_node *v[4], *thr = mi_node_get(x, "threshold"), *value = mi_node_get(x, "value");
  for (int a = 0; a < 4; a++) { v[a] = mi_node_get(x, INTS[a]); if (!v[a] || v[a]->type != MI_T_INTEGER) return 0; }
  size_t N = v[1]->n;
  int    T = (int) v[0]->n - 1, ok = T >= 1 && v[2]->n == N && v[3]->n == N && thr && thr->type == MI_T_DOUBLE && thr->n == N && value && value->type == MI_T_DOUBLE && value->n == N * (size_t) k && v[0]->v.i[0] == 0 && (size_t) v[0]->v.i[T] == N;
  for (int t = 0; ok && t < T; t++) {
    int from = v[0]->v.i[t], len = v[0]->v.i[t + 1] - from;
    ok = len >= 1 && (size_t) from + (size_t) len <= N;
    for (int e = 0; ok && e < len; e++) {
      int l = v[1]->v.i[from + e], r = v[2]->v.i[from + e], g = v[3]->v.i[from + e];
      ok = l == RF_LEAF || (l > e && l < len && r > e && r < len && g >= 0 && g < p);
    }
  }
  if (!ok) return 0;
  rf_forest_t out = { T, k, v[0]->v.i, v[1]->v.i, v[2]->v.i, v[3]->v.i, thr->v.d, value->v.d, NULL, 0 };
  *F = out;
  return 1;
}

static mi_node *predict_random_forest (const mi_node *args) {

  mi_frame_t  f;
  mi_dims_t   d;
  rf_forest_t F;
  rf_table_t  t;
  mi_frame_begin(&f, ".predict_random_forest", args);
  const mi_node *fo = mi_node_get(mi_frame_value(&f, "object"), "forest");
  if (is_null(fo)) mi_input_error(NULL, NULL, "The forest was not kept: grow it with `keep_forest = TRUE`.");
  if (!mi_frame_value(&f, "counts")) mi_input_error("counts", NULL, "`counts` is required.");
  int type = dt_choice(&f, "type", "class prob");
  mi_check_arg(&f, "counts");
  mi_check_arg(&f, "margin");
  mi_check_arg(&f, "cpus");
  mi_check_values(&f, MI_V_FINITE);
  mi_dims_read(&f, &d);
  const mi_node *feats = mi_node_get(fo, "features"), *classes = mi_node_get(fo, "classes");
  int            p = feats ? (int) feats->n : 0, n = d.n, cls = !is_null(classes), k = cls ? (int) classes->n : 1, norm = mi_norm_code(mi_node_get(fo, "norm"));
  double         pc = 0;
  mi_one_number(mi_node_get(fo, "pseudocount"), &pc);
  if (!feats || feats->type != MI_T_STRING || !p || (cls && (classes->type != MI_T_STRING || !k)) || norm < 0 || norm >= NORM_CHISQ || !read_trees(mi_node_get(fo, "trees"), p, k, &F))
    mi_input_error("object", NULL, "`object` must be a random_forest() result.");
  int *col = mi_fit_columns(&d, feats, p, "forest");
  if (!col) mi_input_error("counts", NULL, "`counts` has no feature names, and %d features where the forest has %d.", d.p, p);
  read_table(mi_fit_table(&f, col, p), norm, pc, 0, f.cpus, &t);
  double *v = cells(k, n);
  int    *rows = ints((size_t) n), *best = ints((size_t) n);
  for (int i = 0; i < n; i++) rows[i] = i;
  rf_predict(&F, &t, rows, n, 0, f.cpus, v, ints((size_t) n));
  if (!cls) return mi_numbers(v, n, d.samples);
  if (type == 1) {
    double *x = cells(n, k);
    for (int i = 0; i < n; i++) for (int l = 0; l < k; l++) x[i + (size_t) l * n] = v[l + (size_t) i * k];
    return mi_named_matrix(x, n, k, d.samples, classes);
  }
  for (int i = 0; i < n; i++) best[i] = top_of(v + (size_t) i * k, k);
  return mi_classes_node(best, n, classes, d.samples);
}

static const mi_arg_t ARGS_PREDICT[] = { MI_ARG("object"), MI_ARG("counts"), MI_ARG_CHOICES("type", "class prob"), MI_ARG_INT("margin", 1), MI_ARG_CPUS, MI_ARGS_END };


//======================================================
// The function.
//======================================================
static const mi_arg_t ARGS_RANDOM_FOREST[] = {
  MI_ARG("counts"), MI_ARG("y"), MI_ARG_NULL("data"), MI_ARG_INT("margin", 1), MI_ARG_STR("norm", "percent"), MI_ARG_STR("pseudocount", "auto"), MI_ARG_INT("n_trees", 500), MI_ARG_STR("max_features", "auto"),
  MI_ARG_INT("min_samples_leaf", 1), MI_ARG_INT("min_samples_split", 2), MI_ARG_NULL("max_depth"), MI_ARG_STR("criterion", "auto"), MI_ARG_NULL("class_weight"), MI_ARG_NULL("max_samples"),
  MI_ARG_STR("importance", "impurity"), MI_ARG_STR("n_folds", "auto"), MI_ARG_NULL("folds"), MI_ARG_LGL("keep_forest", 1), MI_ARG_INT("seed", 0), MI_ARG_NULL("split"), MI_ARG_CPUS, MI_ARGS_END };

const mi_fn_t FNS_FOREST[] = {
  { "random_forest", run_random_forest, ARGS_RANDOM_FOREST },
  { ".predict_random_forest", predict_random_forest, ARGS_PREDICT },
  { NULL, NULL, NULL } };
