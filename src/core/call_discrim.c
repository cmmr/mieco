// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Discriminant analysis of a count table by name (plans/core_call.md, "Family
// B10, as built"): lda(), plsda(), oplsda(), splsda(), splsda_tune(); and what
// they share with other functions that learn groups (learn.h). Ported from
// mieco's own R code (MIT, the owner's): R/lda.r, R/plsda.r, R/oplsda.r,
// R/splsda.r, and the folds of R/random_forest.r. The numbers are lda.c's,
// plsda.c's, oplsda.c's and splsda.c's.

#include "learn.h"
#include "assoc.h"
#include "call.h"
#include "call_tables.h"
#include "ecomatrix.h"
#include "linalg.h"
#include "normalize.h"
#include "pca.h"
#include "random_forest.h"
#include "stats.h"
#include "lda.h"
#include "plsda.h"
#include "oplsda.h"
#include "splsda.h"

static double *doubles (size_t n) { return (double *) mi_alloc(n + 1, sizeof(double)); }
static int    *ints    (size_t n) { return (int *) mi_alloc(n + 1, sizeof(int)); }
static double *cells   (int n, int p) { return doubles((size_t) n * (size_t) p); }
static int is_null (const mi_node *x) { return !x || x->type == MI_T_NULL; }


//======================================================
// Arguments.
//======================================================
const char *const MI_PREDICTIONS[] = { "max", "centroids", "mahalanobis", NULL };
const char *const MI_MEASURES[]    = { "ber", "overall", NULL };

int mi_whole_least (const mi_frame_t *f, const char *arg, int lo) {
  double v;
  if (!mi_one_number(mi_frame_value(f, arg), &v) || !mi_isfinite(v) || floor(v) != v || v < lo)
    mi_input_error(arg, NULL, "`%s` must be a whole number of at least %d.", arg, lo);
  return v > INT_MAX ? INT_MAX : (int) v;
}

int *mi_n_features_read (const mi_node *x, int *n) {
  int  ok = x && mi_is_numeric(x) && x->n > 0;
  int *v  = ints(ok ? x->n : 0);
  for (size_t k = 0; ok && k < x->n; k++) {
    double d = x->type == MI_T_DOUBLE ? x->v.d[k] : x->v.i[k] == MI_NA_INT ? MI_NA_REAL : x->v.i[k];
    ok   = mi_isfinite(d) && floor(d) == d && d >= 1;
    v[k] = ok ? (d > INT_MAX ? INT_MAX : (int) d) : 0;
  }
  if (!ok) mi_input_error("n_features", NULL, "`n_features` must be whole numbers of at least 1.");
  *n = (int) x->n;
  return v;
}

int mi_match_word (const mi_frame_t *f, const char *arg, const char *const *choices) {
  const mi_node *x = mi_frame_value(f, arg);
  int id = -1, hits = 0, n = 0;
  while (choices[n]) n++;
  if (x && x->type == MI_T_STRING && !mi_node_inherits(x, "factor") && x->n == 1 && x->v.s[0] && *x->v.s[0]) {
    char *s = (char *) mi_text("%s", x->v.s[0]);
    for (char *c = s; *c; c++) if (*c >= 'A' && *c <= 'Z') *c = (char) (*c - 'A' + 'a');
    for (int k = 0; k < n; k++) {
      if (strcmp(choices[k], s) == 0) return k;
      if (strncmp(choices[k], s, strlen(s)) == 0) { id = k; hits++; }
    }
  }
  if (hits != 1) mi_input_error(arg, NULL, "`%s` must be one of %s.", arg, mi_name_list(choices, n));
  return id;
}

double mi_tol_above_0 (const mi_frame_t *f) {
  double v;
  if (!mi_one_number(mi_frame_value(f, "tol"), &v) || !mi_isfinite(v) || v <= 0) mi_input_error("tol", NULL, "`tol` must be a number greater than 0.");
  return v;
}

void mi_check_local_norm (int norm) {
  static const char *const OK[] = { "none", "percent", "chord", "hellinger", "binary", "clr", "rclr", "log" };
  const char *id = mi_norm_id(norm);
  for (int k = 0; k < 8; k++) if (strcmp(OK[k], id) == 0) return;
  mi_input_error("norm", NULL, "`norm = \"%s\"` depends on all the samples together, so new or held-out samples can't be normalized as the fit's; use one of %s.", id, mi_name_list(OK, 8));
}

void mi_learn_groups (const mi_frame_t *f, const char *const *ids, int n, int at_least_two, mi_factor_t *g) {
  mi_variable_t v;
  mi_test_groups(f, ids, n, "`counts`", &v);
  mi_factor_read(v.values, "groups", g);
  if (at_least_two && g->n_levels < 2) mi_input_error("groups", NULL, "`groups` must have at least two different values.");
}

mi_node *mi_groups_node (const mi_factor_t *g, const mi_node *samples) {
  mi_factor_t own = *g;
  own.names = NULL;
  mi_node *x = mi_factor_node(&own);
  if (samples) mi_set(x, "names", mi_result_node(samples));
  return x;
}

// The frame of these functions as far as `cpus`, and the table's samples.
static const char *const *begin (mi_frame_t *f, const char *const *vars, mi_dims_t *d) {
  static const char *const COUNTS[] = { "counts", NULL }, *const ORDER[] = { "counts", "norm", "pseudocount", "margin" };
  for (int a = 0; a < 4; a++) mi_check_arg(f, ORDER[a]);
  if (mi_na_rule(f, COUNTS, vars, 0)) {   // (Those of the samples kept.)
    mi_check_arg(f, "counts");
    mi_check_arg(f, "margin");
  }
  mi_check_arg(f, "cpus");
  mi_dims_read(f, d);
  return d->samples ? d->samples->v.s : NULL;
}


//======================================================
// Results.
//======================================================
double *mi_shares (const double *eig, int m, double total) {
  double *p = doubles((size_t) m);
  for (int j = 0; j < m; j++) p[j] = total > 0 ? eig[j] / total : eig[j];
  return p;
}

mi_node *mi_int_matrix (const int *x, int n, int p, const mi_node *rows, const mi_node *cols) {
  size_t   len = (size_t) n * (size_t) p;
  mi_node *m   = mi_node_new(mi_result_pool(), MI_T_INTEGER, len), *shape = mi_named_matrix(NULL, n, p, rows, cols);
  const int dim[] = { n, p };
  if (len) memcpy(m->v.i, x, len * sizeof(int));
  mi_set(m, "dim",      mi_ints(dim, 2));
  mi_set(m, "dimnames", mi_result_node(mi_node_attr(shape, "dimnames")));
  return m;
}

mi_node *mi_ints_named (const int *x, int n, const mi_node *names) {
  mi_node *v = mi_ints(x, n);
  if (names && names->n) mi_set(v, "names", mi_result_node(names));
  return v;
}

double *mi_group_means (const double *x, int n, int k, const int *code, int g) {
  double *out  = cells(g, k);
  int    *size = ints((size_t) g);
  memset(size, 0, ((size_t) g + 1) * sizeof(int));
  for (int i = 0; i < n; i++) size[code[i]]++;
  mi_group_sums(x, (size_t) n, (size_t) k, code, g, out);
  for (int a = 0; a < k; a++) for (int l = 0; l < g; l++) out[l + (size_t) a * g] /= size[l];
  return out;
}

// colSums(x^2).
static double *squares (const double *x, int n, int k) {
  size_t  len = (size_t) n * (size_t) k;
  double *s = doubles(len), *out = doubles((size_t) k);
  for (size_t e = 0; e < len; e++) s[e] = x[e] * x[e];
  mi_col_sums(s, (size_t) n, (size_t) k, 0, 0, out);
  return out;
}

// pls_vip(): of n samples' scores t (n x k), Y's loadings q (g x k) and weights w (p x k).
static double *vip_of (const double *t, int n, const double *q, int g, const double *w, int p, int k) {
  double *ssy = squares(t, n, k), *sq = squares(q, g, k), *total = doubles((size_t) k), *v = cells(p, k);
  for (int a = 0; a < k; a++) ssy[a] *= sq[a];
  mi_cumsum(ssy, (size_t) k, total);
  for (int a = 0; a < k; a++) for (int j = 0; j < p; j++) {
    size_t e = j + (size_t) a * p;
    v[e] = w[e] * w[e] * ssy[a];
    if (a) v[e] = v[e - p] + v[e];
  }
  for (int a = 0; a < k; a++) for (int j = 0; j < p; j++) { double *e = v + j + (size_t) a * p; *e = sqrt(p * (*e / total[a])); }
  return v;
}

mi_node *mi_selected (const double *w, int p, int k, const mi_node *features, const mi_node *axes) {
  mi_node *out = mi_node_new(mi_result_pool(), MI_T_LIST, (size_t) k);
  int     *at = ints((size_t) p), *o = ints((size_t) p), *work = ints((size_t) p);
  double  *size = doubles((size_t) p);
  for (int a = 0; a < k; a++) {
    int m = 0;
    for (int j = 0; j < p; j++) if (w[j + (size_t) a * p] != 0) { size[m] = -fabs(w[j + (size_t) a * p]); at[m++] = j; }
    mi_key_t key = { size, NULL, 0 };
    mi_order(&key, 1, m, o, work);
    mi_node *v = mi_node_new(mi_result_pool(), features ? MI_T_STRING : MI_T_INTEGER, (size_t) m);
    for (int e = 0; e < m; e++) {
      if (features) v->v.s[e] = features->v.s[at[o[e]]] ? mi_pool_string(mi_result_pool(), features->v.s[at[o[e]]]) : NULL;
      else          v->v.i[e] = at[o[e]] + 1;
    }
    out->v.list[a] = v;
  }
  if (axes) mi_set(out, "names", mi_result_node(axes));
  return out;
}


//======================================================
// Folds.
//======================================================

// The codes numbered in the order in which they first come, and how many.
static int by_first (const int *code, int n, int k, int *out) {
  int *of = ints((size_t) k), m = 0;
  for (int l = 0; l < k; l++) of[l] = -1;
  for (int i = 0; i < n; i++) { if (of[code[i]] < 0) of[code[i]] = m++; out[i] = of[code[i]]; }
  return m;
}

int mi_default_folds (mi_frame_t *f, int usual, const int *code, int n, int k, const char *what) {
  int         folds = usual < n ? usual : n;
  const char *why   = n < usual ? mi_text("there are %d samples", n) : NULL;
  if (code) {
    int *size = ints((size_t) k), small = INT_MAX;
    memset(size, 0, ((size_t) k + 1) * sizeof(int));
    for (int i = 0; i < n; i++) size[code[i]]++;
    for (int l = 0; l < k; l++) if (size[l] && size[l] < small) small = size[l];
    if (small < folds) {
      folds = small;
      why   = mi_text("the smallest %s has %d sample%s", what, small, small == 1 ? "" : "s");
    }
  }
  if (folds < 2) folds = 2;
  mi_say_chosen(f, "n_folds", mi_text("n_folds = %d%s%s.", folds, why ? ": " : "", why ? why : ""), mi_int(folds));
  return folds;
}

#define FOLD_STREAM 4611686018427387904.0   // 2^62

void mi_folds_new (const int *code, int n, int k, int n_folds, int seed, int *fold) {
  int *v = ints((size_t) n);
  if (!code) {
    for (int i = 0; i < n; i++) v[i] = i + 1;
    rf_shuffle(v, n, (uint64_t) seed, (uint64_t) FOLD_STREAM);
    for (int b = 0, e = 0; b < n_folds; b++) for (int m = n / n_folds + (b < n % n_folds); m > 0; m--) fold[v[e++] - 1] = b + 1;
    return;
  }
  int *enc = ints((size_t) n), kc = by_first(code, n, k, enc), *size = ints((size_t) kc), *sorted = ints((size_t) n), least = INT_MAX, most = 0;
  memset(size, 0, ((size_t) kc + 1) * sizeof(int));
  for (int i = 0; i < n; i++) size[enc[i]]++;
  for (int c = 0, e = 0; c < kc; c++) {
    if (size[c] < least) least = size[c];
    if (size[c] > most)  most  = size[c];
    for (int m = 0; m < size[c]; m++) sorted[e++] = c;
  }
  if (n_folds > most) mi_input_error("n_folds", NULL, "`n_folds` (%d) is larger than every class.", n_folds);
  if (n_folds > least)
    mi_warning("The smallest class in `y` has only %d sample%s, fewer than `n_folds` (%d).", least, least == 1 ? "" : "s", n_folds);
  for (int c = 0; c < kc; c++) {
    // Each fold's share of the class: every n_folds-th of the sorted labels.
    int m = 0;
    for (int b = 0; b < n_folds; b++) for (int i = b; i < n; i += n_folds) if (sorted[i] == c) v[m++] = b + 1;
    rf_shuffle(v, m, (uint64_t) seed, (uint64_t) (FOLD_STREAM + c));
    m = 0;
    for (int i = 0; i < n; i++) if (enc[i] == c) fold[i] = v[m++];
  }
}

// Column j of a matrix, or of a data frame as as.matrix() makes it one.
static const mi_node *folds_column (const mi_node *x, int numbers, int n, int j) {
  if (!mi_node_inherits(x, "data.frame")) {
    mi_node *v = mi_node_new(NULL, x->type, (size_t) n);
    size_t   at = (size_t) j * (size_t) n;
    if (x->type == MI_T_DOUBLE)      memcpy(v->v.d, x->v.d + at, (size_t) n * sizeof(double));
    else if (x->type == MI_T_STRING) for (int i = 0; i < n; i++) v->v.s[i] = x->v.s[at + (size_t) i];
    else                             memcpy(v->v.i, x->v.i + at, (size_t) n * sizeof(int));
    return v;
  }
  const mi_node *c = x->v.list[j];
  if (numbers || c->type == MI_T_STRING || c->type == MI_T_LOGICAL) return c;
  if (mi_node_inherits(c, "factor")) {   // as.vector()
    const mi_node *lev = mi_node_attr(c, "levels");
    mi_node       *v   = mi_node_new(NULL, MI_T_STRING, (size_t) n);
    for (int i = 0; i < n; i++) v->v.s[i] = c->v.i[i] == MI_NA_INT ? NULL : lev->v.s[c->v.i[i] - 1];
    return v;
  }
  // (Numbers beside text become text, whose order is theirs when they are whole and
  // not negative.)
  for (int i = 0; i < n && !mi_node_inherits(c, "Date"); i++) {
    double v = c->type == MI_T_DOUBLE ? c->v.d[i] : c->v.i[i];
    if (!(v >= 0 && v < 1e5 && floor(v) == v)) mi_not_native("folds", "`folds` as a data frame of text and of numbers that aren't whole");
  }
  return c;
}

int *mi_tune_folds (mi_frame_t *f, const mi_factor_t *g, const char *const *ids, int n, int *R) {

  const mi_node *x = mi_frame_value(f, "folds"), *dim = x ? mi_node_attr(x, "dim") : NULL;
  int           *fold, r = 1;
  if (!is_null(x)) {
    int frame = mi_node_inherits(x, "data.frame"), matrix = frame || (dim && dim->n == 2), numbers = 1;
    if (matrix) {
      mi_data_t        d;
      mi_formula_err_t err = { 0 };
      if (frame && mi_data_read(x, &d, &err)) mi_formula_raise(&err);
      int rows = frame ? d.n : dim->v.i[0];
      r = frame ? (int) x->n : dim->v.i[1];
      if (rows != n) mi_input_error("folds", NULL, "`folds` must have one row per sample (%d).", n);
      if (r < 1)     mi_input_error("folds", NULL, "`folds` must have at least one column.");
      if (frame) numbers = mi_df_matrix(x) != NULL;
    }
    fold = ints((size_t) n * (size_t) r);
    for (int j = 0; j < r; j++) {
      const mi_node *v = matrix ? folds_column(x, numbers, n, j) : mi_sample_values(f, "folds", ids, n, "`counts`");
      mi_factor_t    b;
      mi_factor_read(v, "folds", &b);
      if (b.n_levels < 2) mi_input_error("folds", NULL, "`folds` must have at least two folds.");
      for (int i = 0; i < n; i++) fold[i + (size_t) j * n] = b.code[i] + 1;
    }
  }
  else {
    const mi_node *a = mi_frame_value(f, "n_folds");
    int folds = is_null(a) || mi_is_auto(a) ? mi_default_folds(f, 5, g->code, n, g->n_levels, "group") : mi_whole_least(f, "n_folds", 2);
    r = mi_at_most(mi_whole_least(f, "n_repeats", 1), "n_repeats", 1000000);
    if (folds > n) mi_input_error("n_folds", NULL, "`n_folds` (%d) must be at most the number of samples (%d).", folds, n);
    if (folds == n) {
      r    = 1;
      fold = ints((size_t) n);
      for (int i = 0; i < n; i++) fold[i] = i + 1;
    }
    else {
      fold = ints((size_t) n * (size_t) r);
      for (int j = 0; j < r; j++) mi_folds_new(g->code, n, g->n_levels, folds, pair_seed(f->seed, j + 1), fold + (size_t) j * n);
    }
  }
  for (int j = 0; j < r; j++) {
    const int *b = fold + (size_t) j * n;
    int       *size = ints((size_t) n);
    memset(size, 0, ((size_t) n + 1) * sizeof(int));
    for (int i = 0; i < n; i++) size[b[i]]++;
    for (int i = 0; i < n; i++) if (n - size[b[i]] < 2) mi_input_error(NULL, NULL, "Fold %d leaves fewer than two training samples.", b[i]);
  }
  *R = r;
  return fold;
}

void mi_rows_table (const mi_table_t *t, int margin, mi_rows_table_t *out) {
  init_n_ptrs(10);
  const ecomatrix_t *em = mi_table_matrix(t, margin);
  size_t n = (size_t) em->n_samples + 1, m = (size_t) em->nnz;
  out->n   = em->n_samples;
  out->p   = em->n_otus;
  out->pos = ints(n);
  out->otu = ints(m);
  out->val = doubles(m);
  memcpy(out->pos, em->pos_vec, n * sizeof(int));
  if (m) {
    memcpy(out->otu, em->otu_vec, m * sizeof(int));
    memcpy(out->val, em->val_vec, m * sizeof(double));
  }
  free_all();
}

ecomatrix_t *mi_rows_of (const mi_rows_table_t *t, const int *rows, int m) {
  size_t nnz = 0, e = 0;
  for (int k = 0; k < m; k++) nnz += (size_t) (t->pos[rows[k] + 1] - t->pos[rows[k]]);
  int    *i = ints(nnz), *j = ints(nnz);
  double *x = doubles(nnz);
  for (int k = 0; k < m; k++) for (int c = t->pos[rows[k]]; c < t->pos[rows[k] + 1]; c++, e++) { i[e] = k; j[e] = t->otu[c]; x[e] = t->val[c]; }
  em_index_t  at = { i, nnz }, of = { j, nnz };
  em_values_t v  = { x, NULL };
  return ecomatrix_from_triplets(at, of, v, (int) nnz, 0, m, t->p, 1);
}


//======================================================
// The groups as numbers, and as they are predicted.
//======================================================
void mi_dummy (const int *code, int n, int g, int scale, mi_dummy_t *d) {
  size_t N = (size_t) n, G = (size_t) g;
  d->n      = n;
  d->g      = g;
  d->y      = doubles(N * G);
  d->center = doubles(G);
  d->scale  = doubles(G);
  for (size_t l = 0; l < G; l++) for (size_t i = 0; i < N; i++) d->y[i + l * N] = code[i] == (int) l;
  mi_col_sums(d->y, N, G, 1, 0, d->center);
  for (size_t l = 0; l < G; l++) { d->scale[l] = 1; for (size_t i = 0; i < N; i++) d->y[i + l * N] -= d->center[l]; }
  if (!scale) return;
  double *s = squares(d->y, n, g);
  for (size_t l = 0; l < G; l++) {
    double sd = sqrt(s[l] / (n - 1));
    if (sd > 0) d->scale[l] = sd;
    for (size_t i = 0; i < N; i++) d->y[i + l * N] /= d->scale[l];
  }
}

int mi_classify (const double *tn, int m, const double *tr, const double *q, int h, const int *code, const mi_dummy_t *ys, int how, int *out) {

  int n = ys->n, g = ys->g;
  if (how == MI_BY_MAX) {   // max.col() of the dummy matrix predicted
    double *yh = cells(m, g);
    la_tcrossprod(tn, m, h, q, g, yh);
    for (int l = 0; l < g; l++) for (int i = 0; i < m; i++) { double *y = yh + i + (size_t) l * m; *y = *y * ys->scale[l] + ys->center[l]; }
    for (int i = 0; i < m; i++) {
      int best = 0;
      for (int l = 0; l < g; l++) {
        if (mi_isnan(yh[i + (size_t) l * m])) { best = -1; break; }
        if (yh[i + (size_t) l * m] > yh[i + (size_t) best * m]) best = l;
      }
      out[i] = best;
    }
    return 1;
  }

  // The groups present (a training fold may lack some), and their centroids.
  int    *size = ints((size_t) g), *pg = ints((size_t) g), K = 0;
  memset(size, 0, ((size_t) g + 1) * sizeof(int));
  for (int i = 0; i < n; i++) size[code[i]]++;
  for (int l = 0; l < g; l++) if (size[l]) pg[K++] = l;
  double *cen = mi_group_means(tr, n, h, code, g), *d = cells(m, K);
#define CEN(k, a) cen[pg[k] + (size_t) (a) * g]
  if (how == MI_BY_CENTROIDS) {
    double *sq = cells(m, h);
    for (int k = 0; k < K; k++) {
      for (int a = 0; a < h; a++) for (int i = 0; i < m; i++) { double e = tn[i + (size_t) a * m] - CEN(k, a); sq[i + (size_t) a * m] = e * e; }
      mi_row_sums(sq, (size_t) m, (size_t) h, 0, 0, d + (size_t) k * m);
    }
    for (int i = 0; i < m; i++) {
      int best = -1;   // (None for a sample without scores.)
      for (int k = 0; k < K; k++) if (!mi_isnan(d[i + (size_t) k * m]) && (best < 0 || d[i + (size_t) k * m] < d[i + (size_t) best * m])) best = k;
      out[i] = best < 0 ? -1 : pg[best];
    }
    return 1;
  }

  // Mahalanobis: S, the pooled covariance within the groups.
  double *res = cells(n, h), *S = cells(h, h), *Si = cells(h, h), rcond, *D = cells(K, h), *DS = cells(K, h), *Q = cells(K, K), *sum = doubles((size_t) K);
  int     at;
  for (int a = 0; a < h; a++) for (int i = 0; i < n; i++) res[i + (size_t) a * n] = tr[i + (size_t) a * n] - cen[code[i] + (size_t) a * g];
  la_crossprod(res, n, h, res, h, S);
  for (int e = 0; e < h * h; e++) S[e] /= n;
  if (la_inverse(S, h, 2.220446049250313e-16, Si, &rcond, &at) != LA_OK) return 0;
  for (int i = 0; i < m; i++) {
    for (int a = 0; a < h; a++) for (int k = 0; k < K; k++) D[k + (size_t) a * K] = -(CEN(k, a) - tn[i + (size_t) a * m]);
    if (h == 1) for (int k = 0; k < K; k++) sum[k] = D[k] * D[k] / S[0];
    else {
      la_matmul(D, K, h, Si, h, DS);
      la_tcrossprod(DS, K, h, D, K, Q);
      for (int e = 0; e < K * K; e++) Q[e] *= Q[e];
      mi_row_sums(Q, (size_t) K, (size_t) K, 0, 0, sum);
    }
    double low = sum[0];
    int    hits = 0;
    for (int k = 1; k < K; k++) if (sum[k] < low || mi_isnan(sum[k])) low = sum[k];
    out[i] = -1;
    for (int k = 0; k < K; k++) if (sum[k] == low) { hits++; out[i] = pg[k]; }
    if (hits != 1) out[i] = -1;   // Ties: no group.
  }
#undef CEN
  return 1;
}

void mi_class_errors (const int *pred, const int *code, int n, int g, double *out) {
  int *size = ints((size_t) g), *wrong = ints((size_t) g);
  memset(size,  0, ((size_t) g + 1) * sizeof(int));
  memset(wrong, 0, ((size_t) g + 1) * sizeof(int));
  for (int i = 0; i < n; i++) { size[code[i]]++; wrong[code[i]] += pred[i] != code[i]; }
  for (int l = 0; l < g; l++) out[l] = wrong[l] / (double) size[l];
}

double mi_error_rate (const int *pred, const int *code, int n, int g, int measure) {
  if (measure) {
    int wrong = 0;
    for (int i = 0; i < n; i++) wrong += pred[i] != code[i];
    return wrong / (double) n;
  }
  double *by = doubles((size_t) g);
  mi_class_errors(pred, code, n, g, by);
  return mi_mean(by, (size_t) g, 0);
}

int mi_choose_axes (const double *err, int R, int H, double alpha) {
  if (R < 3) return MI_NA_INT;
  int     best = 0;
  double *d = doubles((size_t) R);
  for (int h = 1; h < H; h++) {
    for (int r = 0; r < R; r++) d[r] = err[r + (size_t) best * R] - err[r + (size_t) h * R];
    mi_test_t t;
    mi_t_test(d, R, NULL, 0, 0, 0, 0, MI_GREATER, 0.95, doubles((size_t) R), &t);
    double p = t.p_value;
    if (mi_isnan(p)) p = d[0] > 0 ? 0 : 1;   // Every repeat differs by as much.
    if (p < alpha) best = h;
  }
  return best + 1;
}

void mi_row_sd (const double *x, int n, int p, double *out) {
  double *row = doubles((size_t) p);
  for (int i = 0; i < n; i++) {
    for (int j = 0; j < p; j++) row[j] = x[i + (size_t) j * n];
    out[i] = mi_sd(row, (size_t) p, 0);
  }
}


//======================================================
// lda()
//======================================================
static MI_NORET void singular (int n, int p, int g) {
  mi_input_error(NULL, NULL, "The pooled within-group covariance is singular (%d samples, %d groups, %d features): LDA needs more samples than features plus "
                 "groups, and no feature that is constant within groups or collinear with others. Use fewer features, or capda(), which runs LDA on the "
                 "first few PCoA axes of the distances between samples.", n, g, p);
}

// lda_prior()
static double *prior_of (const mi_frame_t *f, const mi_factor_t *g) {
  const mi_node *x = mi_frame_value(f, "prior"), *names;
  int     G = g->n_levels;
  double *out = doubles((size_t) G), *v = doubles((size_t) G);
  memset(out, 0, ((size_t) G + 1) * sizeof(double));
  if (is_null(x)) {
    for (int i = 0; i < g->n; i++) out[g->code[i]]++;
    for (int l = 0; l < G; l++) out[l] /= g->n;
    return out;
  }
  int ok = mi_is_numeric(x) && !mi_node_attr(x, "dim") && x->n == (size_t) G;
  for (int l = 0; ok && l < G; l++) {
    v[l] = x->type == MI_T_DOUBLE ? x->v.d[l] : x->v.i[l] == MI_NA_INT ? MI_NA_REAL : x->v.i[l];
    ok   = mi_isfinite(v[l]) && v[l] > 0;
  }
  if (!ok) mi_input_error("prior", NULL, "`prior` must be %d positive numbers, one per group.", G);
  if ((names = mi_node_attr(x, "names")) != NULL) {
    double *own = doubles((size_t) G);
    for (int l = 0; l < G; l++) {
      int at = -1;
      for (int k = 0; k < G; k++) if (names->v.s[k] && strcmp(names->v.s[k], g->levels[l]) == 0) { at = at < 0 ? k : -2; if (at == -2) break; }
      if (at < 0) {
        const char *all = "";
        for (int k = 0; k < G; k++) all = mi_text("%s%s\"%s\"", all, k ? ", " : "", g->levels[k]);
        mi_input_error("prior", NULL, "`prior` names must be the groups: %s.", all);
      }
      own[l] = v[at];
    }
    v = own;
  }
  double total = mi_sum(v, (size_t) G, 0);
  if (fabs(total - 1) > 1e-5) mi_input_error("prior", NULL, "`prior` must add up to 1.");
  for (int l = 0; l < G; l++) out[l] = v[l] / total;
  return out;
}

static const char *const GROUPS[] = { "groups", NULL };

static mi_node *run_lda (const mi_node *args) {

  mi_frame_t  f;
  mi_dims_t   d;
  mi_factor_t g;
  mi_frame_begin(&f, "lda", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  const char *const *ids = begin(&f, GROUPS, &d);
  int k = is_null(mi_frame_value(&f, "n_axes")) ? 3 : mi_ord_axes(&f), n = d.n, p = d.p;
  mi_check_values(&f, MI_V_FINITE);
  mi_learn_groups(&f, ids, n, 1, &g);
  int G = g.n_levels;
  if (n <= G) mi_input_error("groups", NULL, "lda() needs more samples than groups: %d samples, %d groups.", n, G);
  double *prior = prior_of(&f, &g);
  if (p > n - G) singular(n, p, G);

  double *x = cells(n, p);
  init_n_ptrs(10);
  ecomatrix_t *em = mi_table_matrix(&f.counts, f.margin);
  if (f.norm) normalize(em, f.norm, f.cpus, f.pseudocount, NULL);
  ecomatrix_dense(em, 1, f.norm == NORM_CLR || f.norm == NORM_LOG ? em->clr_vec : NULL, x);
  free_all();
  for (size_t e = 0; e < (size_t) n * (size_t) p; e++) if (!mi_isfinite(x[e])) mi_stop("The normalized `counts` contain NA, NaN, or infinite values."); // # nocov

  lda_fit_t fit;
  if (lda_fit(x, n, p, g.code, G, prior, f.cpus, &fit) < p) singular(n, p, G);
  int r = fit.r;
  if (r == 0) mi_warning("the groups have the same means: there are no discriminant axes");
  if (k > r) k = r;
  double *scores = cells(n, r), *eig = doubles((size_t) k), *prop = doubles((size_t) k);
  lda_scores(x, n, p, &fit, f.cpus, scores);
  for (int a = 0; a < k; a++) {
    eig[a]  = fit.sv[a] * fit.sv[a];
    prop[a] = eig[a] / fit.sv_sum2;
    if (la_sign(scores + (size_t) a * n, n) < 0) {
      for (int i = 0; i < n; i++) scores[i + (size_t) a * n]      = -scores[i + (size_t) a * n];
      for (int j = 0; j < p; j++) fit.scaling[j + (size_t) a * p] = -fit.scaling[j + (size_t) a * p];
    }
  }
  const mi_node *axes = mi_axis_names("LD", k), *lev = mi_strings(g.levels, G);
  mi_node       *out  = mi_ord_new("lda", scores, n, k, d.samples, axes, eig, prop);
  mi_set(out, "scaling", mi_named_matrix(fit.scaling, p, k, d.features, axes));
  mi_set(out, "means",   mi_named_matrix(fit.means, G, p, lev, d.features));
  mi_set(out, "prior",   mi_numbers(prior, G, lev));
  mi_set(out, "groups",  mi_groups_node(&g, d.samples));
  mi_ord_end(&f, out, NULL, mi_norm_id(f.norm));
  return out;
}


//======================================================
// plsda(), oplsda() and splsda().
//======================================================
static mi_node *run_plsda (const mi_node *args) {

  mi_frame_t  f;
  mi_dims_t   d;
  mi_factor_t g;
  mi_frame_begin(&f, "plsda", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  const char *const *ids = begin(&f, GROUPS, &d);
  int k = mi_ord_axes(&f), scale = mi_flag_arg(&f, "scale"), n = d.n, p = d.p;
  mi_learn_groups(&f, ids, n, 1, &g);
  int        G = g.n_levels;
  mi_dummy_t y;
  mi_dummy(g.code, n, G, scale, &y);
  if (k > n - 1) k = n - 1;
  if (k > p)     k = p;

  pca_table_t t;
  pls_fit_t   fit;
  init_n_ptrs(10);
  double total = pca_table_set(mi_table_matrix(&f.counts, f.margin), f.norm, f.pseudocount, scale, f.cpus, &t);
  pls_fit(&t, y.y, G, k, f.cpus, &fit);
  free_all();
  if (fit.k < k) mi_warning("`n_axes` reduced from %d to %d: the rest of the table has no covariance with `groups`.", k, fit.k);
  k = fit.k;

  const mi_node *axes = mi_axis_names("PLSDA", k), *lev = mi_strings(g.levels, G);
  double         trace = total / (n - 1);
  mi_node       *out = mi_ord_new("plsda", fit.scores, n, k, d.samples, axes, fit.eig, mi_shares(fit.eig, k, trace));
  mi_set(out, "trace",      mi_dbl(trace));
  mi_set(out, "loadings",   mi_named_matrix(fit.loadings, p, k, d.features, axes));
  mi_set(out, "weights",    mi_named_matrix(fit.weights, p, k, d.features, axes));
  mi_set(out, "y_loadings", mi_named_matrix(fit.y_loadings, G, k, lev, axes));
  mi_set(out, "vip",        mi_named_matrix(vip_of(fit.scores, n, fit.y_loadings, G, fit.weights, p, k), p, k, d.features, axes));
  mi_set(out, "groups",     mi_groups_node(&g, d.samples));
  mi_set(out, "centroids",  mi_named_matrix(mi_group_means(fit.scores, n, k, g.code, G), G, k, lev, axes));
  mi_ord_end(&f, out, NULL, mi_norm_id(f.norm));
  return out;
}

static mi_node *run_oplsda (const mi_node *args) {

  mi_frame_t  f;
  mi_dims_t   d;
  mi_factor_t g;
  mi_frame_begin(&f, "oplsda", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  const char *const *ids = begin(&f, GROUPS, &d);
  int k = (int) mi_ord_arg(&f, "n_orthogonal", "`n_orthogonal` must be a whole number of at least 0.", 1, 0, INFINITY), scale = mi_flag_arg(&f, "scale"), n = d.n, p = d.p;
  mi_learn_groups(&f, ids, n, 0, &g);
  if (g.n_levels < 2) mi_input_error("groups", NULL, "`groups` must have two different values.");
  if (g.n_levels > 2) mi_input_error("groups", NULL, "`groups` has %d different values, but oplsda() takes exactly two; use plsda() for more.", g.n_levels);
  mi_dummy_t two;
  mi_dummy(g.code, n, 2, scale, &two);
  const double *y = two.y + n;
  if (k > n - 2) k = n - 2;
  if (k > p - 1) k = p - 1;
  if (k < 0)     k = 0;

  pca_table_t t;
  opls_fit_t  fit;
  init_n_ptrs(10);
  double total = pca_table_set(mi_table_matrix(&f.counts, f.margin), f.norm, f.pseudocount, scale, f.cpus, &t);
  int    found = opls_fit(&t, total, y, k, f.cpus, &fit);
  free_all();
  if (!found) mi_input_error("groups", NULL, "the table has no covariance with `groups` (for instance, every feature is constant).");
  int K = fit.k;
  if (K - 1 < k) mi_warning("`n_orthogonal` reduced from %d to %d: the rest of the table has no variation orthogonal to `groups`.", k, K - 1);

  mi_node *axes = mi_node_new(mi_result_pool(), MI_T_STRING, (size_t) K);
  for (int a = 0; a < K; a++) axes->v.s[a] = mi_pool_string(mi_result_pool(), a ? mi_text("o%d", a) : "p1");
  const mi_node *lev = mi_strings(g.levels, 2);
  double *vip = doubles((size_t) p), size = sqrt(squares(fit.loadings, p, 1)[0]), trace = total / (n - 1), *prop = mi_shares(fit.eig, K, trace);
  for (int j = 0; j < p; j++) vip[j] = sqrt(p) * fabs(fit.loadings[j]) / size;
  double r2y = squares(fit.scores, n, 1)[0] * (fit.y_loading * fit.y_loading) / squares(y, n, 1)[0];

  mi_node *out = mi_ord_new("oplsda", fit.scores, n, K, d.samples, axes, fit.eig, prop);
  mi_set(out, "trace",     mi_dbl(trace));
  mi_set(out, "r2x",       mi_dbl(mi_sum(prop, (size_t) K, 0)));
  mi_set(out, "r2y",       mi_dbl(r2y));
  mi_set(out, "loadings",  mi_named_matrix(fit.loadings, p, K, d.features, axes));
  mi_set(out, "weights",   mi_named_matrix(fit.weights, p, K, d.features, axes));
  mi_set(out, "y_loading", mi_dbl(fit.y_loading));
  mi_set(out, "vip",       mi_numbers(vip, p, d.features));
  mi_set(out, "groups",    mi_groups_node(&g, d.samples));
  mi_set(out, "centroids", mi_named_matrix(mi_group_means(fit.scores, n, K, g.code, 2), 2, K, lev, axes));
  mi_ord_end(&f, out, NULL, mi_norm_id(f.norm));
  return out;
}

void mi_not_converged (const int *converged, int k, int max_iters) {
  const char *which = "";
  int         m = 0;
  for (int a = 0; a < k; a++) if (!converged[a]) which = mi_text("%s%s%d", which, m++ ? ", " : "", a + 1);
  if (m) mi_warning("component%s %s did not converge in %d iterations (`max_iters`).", m > 1 ? "s" : "", which, max_iters);
}

static mi_node *run_splsda (const mi_node *args) {

  mi_frame_t  f;
  mi_dims_t   d;
  mi_factor_t g;
  int         n_nf;
  mi_frame_begin(&f, "splsda", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  const char *const *ids = begin(&f, GROUPS, &d);
  int *nf = mi_n_features_read(mi_frame_value(&f, "n_features"), &n_nf);
  int  k  = !mi_given(&f, "n_axes") && n_nf > 1 ? n_nf : mi_ord_axes(&f), n = d.n, p = d.p;
  if (n_nf != 1 && n_nf != k)
    mi_input_error("n_features", NULL, "`n_features` has %d values; give one, or one per component (`n_axes` = %d).", n_nf, k);
  int    scale = mi_flag_arg(&f, "scale"), max_iters = mi_whole_least(&f, "max_iters", 1);
  double tol   = mi_tol_above_0(&f);
  mi_learn_groups(&f, ids, n, 1, &g);
  int        G = g.n_levels;
  mi_dummy_t y;
  mi_dummy(g.code, n, G, scale, &y);
  if (k > n - 1) k = n - 1;
  if (k > p)     k = p;
  int *keep = ints((size_t) k);
  for (int a = 0; a < k; a++) keep[a] = nf[a % n_nf] < p ? nf[a % n_nf] : p;

  pca_table_t t;
  spls_fit_t  fit;
  double     *mu = doubles((size_t) p), *sd = doubles((size_t) p);
  init_n_ptrs(10);
  double total = pca_table_set(mi_table_matrix(&f.counts, f.margin), f.norm, f.pseudocount, scale, f.cpus, &t);
  splsda_fit(&t, y.y, G, keep, k, max_iters, tol, f.cpus, &fit);
  pca_table_stats(&t, mu, sd);
  free_all();
  if (fit.k < k) mi_warning("`n_axes` reduced from %d to %d: the rest of the table has no covariance with `groups`.", k, fit.k);
  k = fit.k;
  mi_not_converged(fit.converged, k, max_iters);
  for (int j = 0; j < p; j++) sd[j] = sd[j] > 0 ? 1 / sd[j] : 0;

  static const char *const KIND[] = { "splsda", "model", "ord", NULL };
  const mi_node *axes = mi_axis_names("sPLSDA", k), *lev = mi_strings(g.levels, G);
  double         trace = total / (n - 1);
  mi_node       *out = mi_ord_new("splsda", fit.scores, n, k, d.samples, axes, fit.eig, mi_shares(fit.eig, k, trace));
  mi_set(out, "trace",      mi_dbl(trace));
  mi_set(out, "loadings",   mi_named_matrix(fit.loadings, p, k, d.features, axes));
  mi_set(out, "weights",    mi_named_matrix(fit.weights, p, k, d.features, axes));
  mi_set(out, "y_loadings", mi_named_matrix(fit.y_loadings, G, k, lev, axes));
  mi_set(out, "vip",        mi_named_matrix(vip_of(fit.scores, n, fit.y_loadings, G, fit.weights, p, k), p, k, d.features, axes));
  mi_set(out, "groups",     mi_groups_node(&g, d.samples));
  mi_set(out, "centroids",  mi_named_matrix(mi_group_means(fit.scores, n, k, g.code, G), G, k, lev, axes));
  mi_set(out, "selected",   mi_selected(fit.weights, p, k, d.features, axes));
  mi_set(out, "n_iters",    mi_ints(fit.n_iters, k));
  mi_set(out, "center",     mi_numbers(mu, p, d.features));
  if (scale) mi_set(out, "scale", mi_numbers(sd, p, d.features));
  mi_set(out, "norm",       mi_string(mi_norm_id(f.norm)));
  mi_set(out, "pseudocount", mi_dbl(f.pseudocount));
  mi_ord_end_as(&f, out, KIND, NULL, mi_norm_id(f.norm));
  return out;
}


//======================================================
// splsda_tune()
//======================================================
typedef struct { int n, *v; } grid_t;

static int by_size (const void *a, const void *b) { int x = *(const int *) a, y = *(const int *) b; return (x > y) - (x < y); }

// sort(unique(pmin(x, p)))
static grid_t grid_of (const mi_node *x, int p) {
  grid_t g;
  int    m = 0;
  g.v = mi_n_features_read(x, &g.n);
  for (int k = 0; k < g.n; k++) if (g.v[k] > p) g.v[k] = p;
  qsort(g.v, (size_t) g.n, sizeof(int), by_size);
  for (int k = 0; k < g.n; k++) if (!k || g.v[k] != g.v[k - 1]) g.v[m++] = g.v[k];
  g.n = m;
  return g;
}

static mi_node *run_splsda_tune (const mi_node *args) {

  static const char *const VARS[] = { "groups", "folds", NULL };
  mi_frame_t  f;
  mi_dims_t   d;
  mi_factor_t g;
  mi_frame_begin(&f, "splsda_tune", args);
  const char *const *ids = begin(&f, VARS, &d);
  int how = mi_match_word(&f, "prediction", MI_PREDICTIONS), measure = mi_match_word(&f, "measure", MI_MEASURES), scale = mi_flag_arg(&f, "scale");
  mi_check_local_norm(f.norm);
  int    max_iters = mi_whole_least(&f, "max_iters", 1);
  double tol = mi_tol_above_0(&f), alpha;
  if (!mi_one_number(mi_frame_value(&f, "alpha"), &alpha) || !(alpha > 0 && alpha < 1)) mi_input_error("alpha", NULL, "`alpha` must be a number between 0 and 1.");
  mi_check_arg(&f, "seed");
  int n = d.n, p = d.p;
  mi_learn_groups(&f, ids, n, 1, &g);
  int G = g.n_levels;

  // Each component's grid. (As R: every one is read before their number is.)
  const mi_node *nf = mi_frame_value(&f, "n_features"), *na = mi_frame_value(&f, "n_axes");
  int            many = nf && nf->type == MI_T_LIST, n_grids = many ? (int) nf->n : 1, H;
  if (many && !n_grids) mi_input_error("n_features", NULL, "`n_features` must not be empty.");
  grid_t *grids = (grid_t *) mi_alloc((size_t) n_grids, sizeof(grid_t));
  for (int k = 0; k < n_grids; k++) grids[k] = grid_of(many ? nf->v.list[k] : nf, p);
  H = !is_null(na) ? mi_at_most(mi_whole_least(&f, "n_axes", 1), "n_axes", 1000000) : many ? n_grids : G;
  if (n_grids != 1 && n_grids != H) mi_input_error("n_features", NULL, "`n_features` has %d grids; give one, or one per component (`n_axes` = %d).", n_grids, H);

  int R, *fold = mi_tune_folds(&f, &g, ids, n, &R);
  mi_rows_table_t rows;
  mi_rows_table(&f.counts, f.margin, &rows);

  int     *chosen = ints((size_t) H), n_rows = 0;
  double  *err_rep = cells(R, H), *err_cls = cells(G, H);
  for (int h = 0; h < H; h++) n_rows += grids[n_grids == 1 ? 0 : h].n;
  mi_node *col[4], *df = mi_df_new(n_rows);
  for (int c = 0; c < 4; c++) col[c] = mi_node_new(mi_result_pool(), c < 2 ? MI_T_INTEGER : MI_T_DOUBLE, (size_t) n_rows);

  for (int h = 0, at = 0; h < H; h++) {
    const grid_t *cand = &grids[n_grids == 1 ? 0 : h];
    void         *mark = mi_mark();
    int           m = cand->n, *pred = ints((size_t) n * (size_t) m * (size_t) R), *te = ints((size_t) n), *trn = ints((size_t) n), *code = ints((size_t) n), *cls = ints((size_t) n);
    for (size_t e = 0; e < (size_t) n * (size_t) m * (size_t) R; e++) pred[e] = -1;

    for (int r = 0; r < R; r++) {
      const int *b = fold + (size_t) r * n;
      int        n_folds = 0;
      for (int i = 0; i < n; i++) if (b[i] > n_folds) n_folds = b[i];
      for (int q = 1; q <= n_folds; q++) {
        void *inner = mi_mark();
        int   nt = 0, nn = 0;
        for (int i = 0; i < n; i++) if (b[i] == q) te[nt++] = i; else { code[nn] = g.code[i]; trn[nn++] = i; }
        if (!nt) continue;   // # nocov
        mi_dummy_t  ys;
        spls_cv_t   cv;
        pca_table_t t;
        mi_dummy(code, nn, G, scale, &ys);
        cv.t_prev = cells(nn, h);
        cv.q_prev = cells(G, h);
        cv.t      = cells(nn, m);
        cv.q      = cells(G, m);
        cv.test   = doubles((size_t) nt * (size_t) (h + 1) * (size_t) m);
        cv.fitted = ints((size_t) m);
        init_n_ptrs(20);
        ecomatrix_t *test = mi_rows_of(&rows, te, nt);
        spls_new_table(test, f.norm, f.pseudocount, f.cpus);
        (void) pca_table_set(mi_rows_of(&rows, trn, nn), f.norm, f.pseudocount, scale, f.cpus, &t);
        (void) splsda_cv_fold(&t, test, ys.y, G, chosen, h, cand->v, m, max_iters, tol, f.cpus, &cv);
        free_all();

        double *tt = cells(nn, h + 1), *qq = cells(G, h + 1);
        memcpy(tt, cv.t_prev, (size_t) nn * (size_t) h * sizeof(double));
        memcpy(qq, cv.q_prev, (size_t) G  * (size_t) h * sizeof(double));
        for (int c = 0; c < m; c++) if (cv.fitted[c]) {
          memcpy(tt + (size_t) nn * (size_t) h, cv.t + (size_t) c * nn, (size_t) nn * sizeof(double));
          memcpy(qq + (size_t) G  * (size_t) h, cv.q + (size_t) c * G,  (size_t) G  * sizeof(double));
          if (!mi_classify(cv.test + (size_t) nt * (size_t) (h + 1) * (size_t) c, nt, tt, qq, h + 1, code, &ys, how, cls))
            mi_input_error("prediction", NULL, "The within-group covariance of the scores is singular, so `prediction = \"mahalanobis\"` is undefined; use fewer components or another `prediction`.");
          for (int i = 0; i < nt; i++) pred[te[i] + (size_t) n * ((size_t) c + (size_t) m * (size_t) r)] = cls[i];
        }
        mi_release(inner);
      }
    }

    double *e = cells(m, R), *me = doubles((size_t) m), *sd = doubles((size_t) m), *by = cells(G, R);
    int     best = 0;
    for (int c = 0; c < m; c++) for (int r = 0; r < R; r++) e[c + (size_t) r * m] = mi_error_rate(pred + (size_t) n * ((size_t) c + (size_t) m * (size_t) r), g.code, n, G, measure);
    mi_row_sums(e, (size_t) m, (size_t) R, 1, 0, me);
    for (int c = 1; c < m; c++) if (me[c] < me[best]) best = c;
    for (int c = 0; c < m; c++) sd[c] = MI_NA_REAL;
    if (R > 1) mi_row_sd(e, m, R, sd);
    for (int r = 0; r < R; r++) {
      err_rep[r + (size_t) h * R] = e[best + (size_t) r * m];
      mi_class_errors(pred + (size_t) n * ((size_t) best + (size_t) m * (size_t) r), g.code, n, G, by + (size_t) r * G);
    }
    mi_row_sums(by, (size_t) G, (size_t) R, 1, 0, err_cls + (size_t) h * G);
    chosen[h] = cand->v[best];
    for (int c = 0; c < m; c++, at++) {
      col[0]->v.i[at] = h + 1;
      col[1]->v.i[at] = cand->v[c];
      col[2]->v.d[at] = me[c];
      col[3]->v.d[at] = sd[c];
    }
    mi_release(mark);
  }
  static const char *const COLUMNS[] = { "component", "n_features", "error", "error_sd" }, *const KIND[] = { "splsda_tune", NULL }, *const BASE[] = { NULL };
  for (int c = 0; c < 4; c++) mi_df_add(df, COLUMNS[c], col[c]);

  const mi_node *axes = mi_axis_names("sPLSDA", H), *reps = mi_axis_names("repeat", R);
  mi_node *out = mi_list(6,
    "error",         df,
    "n_features",    mi_ints_named(chosen, H, axes),
    "n_axes",        mi_int(mi_choose_axes(err_rep, R, H, alpha)),
    "error_repeats", mi_named_matrix(err_rep, R, H, reps, axes),
    "error_class",   mi_named_matrix(err_cls, G, H, mi_strings(g.levels, G), axes),
    "folds",         mi_int_matrix(fold, n, R, d.samples, reps));
  mi_set(out, "method",     mi_string("splsda_tune"));
  mi_set(out, "prediction", mi_string(MI_PREDICTIONS[how]));
  mi_set(out, "measure",    mi_string(MI_MEASURES[measure]));
  mi_set(out, "alpha",      mi_result_node(mi_frame_value(&f, "alpha")));
  mi_stamp_t s = { KIND, BASE, NULL, NULL, NULL, f.norm ? mi_norm_id(f.norm) : NULL };
  mi_stamp(&f, out, &s);
  return out;
}


//======================================================
// The functions.
//======================================================
#define GROUPS_OF_COUNTS MI_ARG("counts"), MI_ARG("groups"), MI_ARG_NULL("data")
#define NORM_ARGS MI_ARG_INT("margin", 1), MI_ARG_STR("norm", "none"), MI_ARG_STR("pseudocount", "auto")
static const mi_arg_t ARGS_LDA[] = {
  GROUPS_OF_COUNTS, NORM_ARGS, MI_ARG_NULL("prior"), MI_ARG_NULL("n_axes"), MI_ARG_NULL("split"), MI_ARG_CPUS, MI_ARGS_END };
static const mi_arg_t ARGS_PLSDA[] = {
  GROUPS_OF_COUNTS, NORM_ARGS, MI_ARG_LGL("scale", 1), MI_ARG_INT("n_axes", 2), MI_ARG_NULL("split"), MI_ARG_CPUS, MI_ARGS_END };
static const mi_arg_t ARGS_OPLSDA[] = {
  GROUPS_OF_COUNTS, NORM_ARGS, MI_ARG_LGL("scale", 1), MI_ARG_INT("n_orthogonal", 1), MI_ARG_NULL("split"), MI_ARG_CPUS, MI_ARGS_END };
static const mi_arg_t ARGS_SPLSDA[] = {
  GROUPS_OF_COUNTS, MI_ARG_INT("n_features", 10), NORM_ARGS, MI_ARG_LGL("scale", 1), MI_ARG_INT("n_axes", 2), MI_ARG_INT("max_iters", 500),
  MI_ARG_DBL("tol", 1e-6), MI_ARG_NULL("split"), MI_ARG_CPUS, MI_ARGS_END };

static const mi_arg_t ARGS_SPLSDA_TUNE[] = {
  GROUPS_OF_COUNTS, MI_ARG_NUMBERS("n_features", "5 10 15 20 30 50"), NORM_ARGS, MI_ARG_LGL("scale", 1), MI_ARG_NULL("n_axes"), MI_ARG_STR("prediction", "max"),
  MI_ARG_STR("measure", "ber"), MI_ARG_STR("n_folds", "auto"), MI_ARG_NULL("folds"), MI_ARG_INT("n_repeats", 10), MI_ARG_DBL("alpha", 0.01),
  MI_ARG_INT("max_iters", 500), MI_ARG_DBL("tol", 1e-6), MI_ARG_INT("seed", 0), MI_ARG_CPUS, MI_ARGS_END };

const mi_fn_t FNS_DISCRIM[] = {
  { "lda",         run_lda,         ARGS_LDA },
  { "plsda",       run_plsda,       ARGS_PLSDA },
  { "oplsda",      run_oplsda,      ARGS_OPLSDA },
  { "splsda",      run_splsda,      ARGS_SPLSDA },
  { "splsda_tune", run_splsda_tune, ARGS_SPLSDA_TUNE },
  { NULL, NULL, NULL } };
