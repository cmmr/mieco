// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Community types by name (plans/core_call.md, "Family B10, as built"): dmm(),
// enterotype() and valencia(). Ported from mieco's own R code (MIT, the
// owner's): R/dmm.r, R/enterotype.r, R/valencia.r, R/community_types.r. The
// numbers are dmm.c's, pam.c's and valencia.c's.

#include "learn.h"
#include "call.h"
#include "call_tables.h"
#include "dist_tests.h"
#include "eco.h"
#include "stats.h"
#include "dmm.h"
#include "pam.h"
#include "valencia.h"

static double *doubles (size_t n) { return (double *) mi_alloc(n + 1, sizeof(double)); }
static int    *ints    (size_t n) { return (int *) mi_alloc(n + 1, sizeof(int)); }
static double *cells   (int n, int p) { return doubles((size_t) n * (size_t) p); }
static int is_null (const mi_node *x) { return !x || x->type == MI_T_NULL; }


//======================================================
// Results (new_mieco_types(), R/community_types.r).
//======================================================
static const mi_node *names_or_numbers (const mi_node *names, int n) { return mi_strings(mi_names_or_numbers(names, n), n); }

static mi_node *factor_of (const int *code, int n, const char **levels, int k) {
  mi_factor_t g = { n, (int *) code, k, levels, 0, NULL, -1 };
  return mi_factor_node(&g);
}

static const char **numbered (int k) {
  const char **s = (const char **) mi_alloc((size_t) k + 1, sizeof(char *));
  for (int l = 0; l < k; l++) s[l] = mi_pool_string(mi_result_pool(), mi_text("%d", l + 1));
  return s;
}

// types_top_feature(): of profiles k x p by column, or NULL.
static mi_node *top_features (const double *x, int k, int p, const mi_node *features) {
  const char **s = (const char **) mi_alloc((size_t) k + 1, sizeof(char *));
  for (int l = 0; l < k; l++) {
    int best = 0;
    for (int j = 1; x && j < p; j++) if (x[l + (size_t) j * k] > x[l + (size_t) best * k]) best = j;
    s[l] = !x ? NULL : features ? features->v.s[best] : mi_text("%d", best + 1);
  }
  return mi_strings(s, k);
}

static mi_node *whole (const int *x, int n) { return mi_ints(x, n); }
static mi_node *as_is (const double *x, int n) { return mi_numbers(x, n, NULL); }

static mi_node *flags (const int *x, int n) {
  mi_node *v = mi_node_new(mi_result_pool(), MI_T_LOGICAL, (size_t) n);
  for (int i = 0; i < n; i++) v->v.i[i] = x[i];
  return v;
}

// The samples as the rows' names; and the class, kind and title of a result.
static void named_rows (mi_node *df, const mi_node *samples, int n) {
  int          *at, m = 0;
  const char  **twice = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
  for (int i = 0; i < n; i++) if (!samples->v.s[i]) mi_input_error(NULL, NULL, "Every sample must have a name, or none.");
  mi_match_names(samples->v.s, n, samples->v.s, n, &at);
  for (int i = 0; i < n; i++) if (at[i] != i) {
    int seen = 0;
    for (int k = 0; k < m; k++) seen |= strcmp(twice[k], samples->v.s[i]) == 0;
    if (!seen) twice[m++] = samples->v.s[i];
  }
  if (m) mi_input_error(NULL, NULL, "The samples must have different names; repeated: %s.", mi_name_list(twice, m));
  mi_df_row_names(df, samples->v.s);
  mi_df_built(df);
}

static void end (const mi_frame_t *f, mi_node *x, const char *method, const char *title, const char *const *plots) {
  static const char *const BASE[] = { "data.frame", NULL };
  const char *kind[] = { method, "types", NULL };
  mi_set(x, "method", mi_string(method));
  mi_stamp_t s = { kind, BASE, title, NULL, plots, NULL };
  mi_stamp(f, x, &s);
}

// types_numbers(): `n_types` as given, sorted, each once.
static int *types_read (const mi_node *x, int *n) {
  int     ok = x && mi_is_numeric(x) && x->n > 0, m = 0;
  double *v  = doubles(ok ? x->n : 0);
  for (size_t k = 0; ok && k < x->n; k++) {
    v[k] = x->type == MI_T_DOUBLE ? x->v.d[k] : x->v.i[k] == MI_NA_INT ? MI_NA_REAL : x->v.i[k];
    ok   = mi_isfinite(v[k]) && floor(v[k]) == v[k];
    v[k] = v[k] < 0 ? 0 : v[k] > INT_MAX ? INT_MAX : v[k];
  }
  if (!ok) mi_input_error("n_types", NULL, "`n_types` must be whole numbers.");
  int     *o = ints(x->n), *out = ints(x->n);
  mi_key_t key = { v, NULL, 0 };
  mi_order(&key, 1, (int) x->n, o, ints(x->n));
  for (size_t k = 0; k < x->n; k++) if (!m || out[m - 1] != (int) v[o[k]]) out[m++] = (int) v[o[k]];
  *n = m;
  return out;
}

// What "auto" chose: from lo to hi, `most` at most.
static int *types_auto (mi_frame_t *f, int lo, int hi, int most, int samples, int *n) {
  int *v = ints((size_t) (hi - lo + 1));
  for (int k = lo; k <= hi; k++) v[k - lo] = k;
  *n = hi - lo + 1;
  mi_say_chosen(f, "n_types", mi_text("n_types = %d to %d%s.", lo, hi, hi < most ? mi_text(": there are %d samples", samples) : ""), mi_ints(v, *n));
  return v;
}

static int auto_given (const mi_frame_t *f, const char *arg) { const mi_node *x = mi_frame_value(f, arg); return is_null(x) || mi_is_auto(x); }

static const char *listed (const int *x, const int *keep, int n) {
  const char *all = "";
  for (int k = 0, m = 0; k < n; k++) if (keep[k]) all = mi_text("%s%s%d", all, m++ ? ", " : "", x[k]);
  return all;
}

static void nonnegative (const mi_frame_t *f) { mi_check_values(f, MI_V_NUMERIC | MI_V_FINITE | MI_V_NONNEG); }


//======================================================
// dmm()
//======================================================
static double positive (const mi_frame_t *f, const char *arg) {
  double v;
  if (!mi_one_number(mi_frame_value(f, arg), &v) || !mi_isfinite(v) || v <= 0) mi_input_error(arg, NULL, "`%s` must be a single positive number.", arg);
  return v;
}

static int count_arg (const mi_frame_t *f, const char *arg) {   // dmm_count()
  double v;
  if (!mi_one_number(mi_frame_value(f, arg), &v) || !(v >= 1 && v <= INT_MAX && floor(v) == v)) mi_input_error(arg, NULL, "`%s` must be a single positive whole number.", arg);
  return (int) v;
}

static mi_node *run_dmm (const mi_node *args) {

  mi_frame_t f;
  mi_dims_t  d;
  int        m;
  mi_frame_begin(&f, "dmm", args);
  static const char *const CRITERIA[] = { "laplace", "aic", "bic" };
  int crit = dt_choice(&f, "criterion", "laplace aic bic");
  mi_check_arg(&f, "counts");
  mi_check_arg(&f, "margin");
  mi_check_arg(&f, "cpus");
  nonnegative(&f);
  size_t        nv;
  const double *vals = mi_table_values(&f.counts, &nv);
  int           parts = 0;
  for (size_t k = 0; k < nv && !parts; k++) parts = floor(vals[k]) != vals[k];
  if (parts) mi_warning("`counts` has values that are not whole numbers. dmm() models raw counts: proportions or scaled values give a meaningless fit.");
  mi_dims_read(&f, &d);
  int            n = d.n, S = d.p;
  const mi_node *samples = names_or_numbers(d.samples, n), *features = names_or_numbers(d.features, S);
  if (n < 2) mi_input_error(NULL, NULL, "dmm() needs at least 2 samples.");
  if (S < 2) mi_input_error(NULL, NULL, "dmm() needs at least 2 features.");
  const double *tot = mi_sample_sums(&f);
  int          *at = ints((size_t) n), none = 0;
  for (int i = 0; i < n; i++) if (tot[i] <= 0) at[none++] = i;
  if (none) mi_input_error(NULL, NULL, "Every sample needs a positive total; these have none: %s.", mi_whose(at, none, samples));

  int *types;
  if (auto_given(&f, "n_types")) types = types_auto(&f, 1, n < 7 ? n : 7, 7, n, &m);
  else {
    types = types_read(mi_frame_value(&f, "n_types"), &m);
    if (types[0] < 1 || types[m - 1] > n) mi_input_error("n_types", NULL, "`n_types` must be between 1 and %d (the number of samples).", n);
  }
  int n_starts = mi_at_most(count_arg(&f, "n_starts"), "n_starts", 1000000), max_iters = count_arg(&f, "max_iters");
  mi_check_arg(&f, "seed");
  double tol;
  if (!mi_one_number(mi_frame_value(&f, "tol"), &tol) || !mi_isfinite(tol) || tol < 0) mi_input_error("tol", NULL, "`tol` must be a single non-negative number.");
  double eta = positive(&f, "eta"), nu = positive(&f, "nu");

  dmm_fit_t *fits = (dmm_fit_t *) mi_alloc((size_t) m + 1, sizeof(dmm_fit_t));
  init_n_ptrs(40);
  dmm_fit(mi_table_matrix(&f.counts, f.margin), types, m, n_starts, max_iters, tol, f.seed, eta, nu, NULL, f.cpus, fits);

  int *bad = ints((size_t) m), any = 0, best = -1;
  for (int t = 0; t < m; t++) any |= bad[t] = !fits[t].status;
  if (any) mi_input_error("n_types", NULL, "Could not start %s types: there are fewer distinct samples. Try smaller `n_types`.", listed(types, bad, m));

  double *by[3], *nle = doubles((size_t) m);
  int    *iters = ints((size_t) m), *done = ints((size_t) m), *chosen = ints((size_t) m);
  for (int c = 0; c < 3; c++) by[c] = doubles((size_t) m);
  for (int t = 0; t < m; t++) {
    double M = (double) types[t] * S + types[t] - 1;
    nle[t]   = fits[t].nle;
    iters[t] = fits[t].n_iters;
    done[t]  = fits[t].converged;
    by[0][t] = nle[t] + fits[t].log_det / 2 - M / 2 * log(2 * M_PI);
    by[1][t] = nle[t] + M;
    by[2][t] = nle[t] + M / 2 * log(n);
    if (!mi_isnan(by[crit][t]) && by[crit][t] < INFINITY && (best < 0 || by[crit][t] < by[crit][best])) best = t;
  }
  if (best < 0) best = 0; // # nocov
  for (int t = 0; t < m; t++) chosen[t] = t == best;
  mi_node *sel = mi_df_new(m);
  mi_df_add(sel, "n_types",   whole(types, m));
  mi_df_add(sel, "laplace",   as_is(by[0], m));
  mi_df_add(sel, "aic",       as_is(by[1], m));
  mi_df_add(sel, "bic",       as_is(by[2], m));
  mi_df_add(sel, "nle",       as_is(nle, m));
  mi_df_add(sel, "n_iters",   whole(iters, m));
  mi_df_add(sel, "converged", flags(done, m));
  mi_df_add(sel, "selected",  flags(chosen, m));

  any = 0;
  for (int t = 0; t < m; t++) any |= bad[t] = !done[t];
  if (any) mi_warning("EM did not converge within %d iterations for %s types.", max_iters, listed(types, bad, m));
  any = 0;
  for (int t = 0; t < m; t++) any |= bad[t] = mi_isnan(by[0][t]);
  if (any) mi_warning("The Laplace approximation is undefined (the Hessian is not positive definite) for %s types.", listed(types, bad, m));

  const dmm_fit_t *fit = &fits[best];
  int              K = types[best], *assign = ints((size_t) n), *size = ints((size_t) K), *codes = ints((size_t) K);
  const char     **labs = numbered(K);
  const mi_node   *lab = mi_strings(labs, K);
  double          *A = doubles((size_t) K), *prof = cells(K, S), *prob = doubles((size_t) n);
  mi_row_sums(fit->alpha, (size_t) K, (size_t) S, 0, 0, A);
  for (int j = 0; j < S; j++) for (int l = 0; l < K; l++) prof[l + (size_t) j * K] = fit->alpha[l + (size_t) j * K] / A[l];
  memset(size, 0, ((size_t) K + 1) * sizeof(int));
  for (int l = 0; l < K; l++) codes[l] = l;
  for (int i = 0; i < n; i++) {
    int b = 0;
    for (int l = 1; l < K; l++) if (fit->z[i + (size_t) l * n] > fit->z[i + (size_t) b * n]) b = l;
    assign[i] = b;
    prob[i]   = fit->z[i + (size_t) b * n];
    size[b]++;
  }
  mi_node *tp = mi_df_new(K), *df = mi_df_new(n);
  mi_df_add(tp, "type",        factor_of(codes, K, labs, K));
  mi_df_add(tp, "n_samples",   whole(size, K));
  mi_df_add(tp, "top_feature", top_features(prof, K, S, features));
  mi_df_add(tp, "weight",      as_is(fit->pi, K));
  mi_df_add(tp, "precision",   as_is(A, K));
  mi_df_built(tp);
  mi_df_add(df, "sample",      mi_result_node(samples));
  mi_df_add(df, "type",        factor_of(assign, n, labs, K));
  mi_df_add(df, "probability", as_is(prob, n));
  named_rows(df, samples, n);
  mi_set(df, "types",     tp);
  mi_set(df, "profiles",  mi_named_matrix(prof, K, S, lab, features));
  mi_set(df, "selection", sel);
  mi_set(df, "posterior", mi_named_matrix(fit->z, n, K, samples, lab));
  mi_set(df, "alpha",     mi_named_matrix(fit->alpha, K, S, lab, features));
  mi_set(df, "criterion", mi_string(CRITERIA[crit]));
  static const char *const PLOTS[] = { "bar", "curve", NULL };
  end(&f, df, "dmm", "Dirichlet-Multinomial Mixtures", PLOTS);
  return df;
}


//======================================================
// enterotype()
//======================================================

// types_proportions(): the samples' proportions, n x p by column.
typedef struct { int n, p; double *x; const mi_node *samples, *features; } share_t;

static void proportions (const mi_frame_t *f, const mi_node *x, share_t *out) {

  mi_node *args = mi_list(2, "counts", x, "margin", mi_int(f->margin));
  mi_frame_t b;
  mi_dims_t  d;
  mi_frame_begin(&b, "jensen", args);
  mi_check_arg(&b, "counts");
  mi_check_arg(&b, "margin");
  mi_dims_read(&b, &d);
  const mi_node *v  = b.counts.values;
  int            ok = v->type == MI_T_DOUBLE || v->type == MI_T_INTEGER, low = 0;
  for (size_t k = 0; ok && k < v->n; k++) {
    double e = v->type == MI_T_DOUBLE ? v->v.d[k] : v->v.i[k] == MI_NA_INT ? MI_NA_REAL : v->v.i[k];
    ok   = mi_isfinite(e);
    low |= e < 0;
  }
  if (!ok) mi_input_error(NULL, NULL, "The count table must hold finite numbers, with no NA.");
  int     n = out->n = d.n, p = out->p = d.p, none = 0, *at = ints((size_t) n);
  double *y = out->x = cells(n, p), *tot = doubles((size_t) n);
  out->samples  = d.samples;
  out->features = d.features;
  memset(y, 0, ((size_t) n * (size_t) p + 1) * sizeof(double));
  init_n_ptrs(10);
  const ecomatrix_t *em = mi_table_matrix(&b.counts, b.margin);
  for (int i = 0; i < n; i++) for (int e = em->pos_vec[i]; e < em->pos_vec[i + 1]; e++) y[i + (size_t) em->otu_vec[e] * n] = em->val_vec[e];
  free_all();
  if (low) {
    // (Of cells given twice, the sum.)
    low = 0;
    for (size_t e = 0; e < (size_t) n * (size_t) p; e++) low |= y[e] < 0;
    if (low) mi_input_error(NULL, NULL, "The count table must not contain negative values.");
  }
  mi_row_sums(y, (size_t) n, (size_t) p, 0, 0, tot);
  for (int i = 0; i < n; i++) if (tot[i] <= 0) at[none++] = i;
  if (none) {
    const char *all = "";
    for (int k = 0; k < none && k < 5; k++) {
      const char *nm = d.samples ? d.samples->v.s[at[k]] : mi_text("%d", at[k] + 1);
      all = mi_text("%s%s%s", all, k ? ", " : "", nm ? nm : "NA");
    }
    mi_input_error(NULL, NULL, "Every sample needs a positive total; these have none: %s", all);
  }
  for (int j = 0; j < p; j++) for (int i = 0; i < n; i++) y[i + (size_t) j * n] /= tot[i];
}

static mi_node *run_enterotype (const mi_node *args) {

  mi_frame_t f;
  mi_frame_begin(&f, "enterotype", args);
  int form = dt_choice(&f, "ch", "medoids centroids") == 0;
  mi_check_arg(&f, "margin");
  mi_check_arg(&f, "cpus");
  const mi_node *x = mi_frame_value(&f, "x"), *counts = mi_frame_value(&f, "counts"), *labels;
  if (!x) mi_error("argument \"x\" is missing, with no default");
  share_t   p;
  dt_dist_t dv;
  int       n, m;
  memset(&p, 0, sizeof(p));
  if (mi_node_inherits(x, "dist")) {
    dt_dist(x, "dm", &dv);
    n      = dv.n;
    labels = dv.labels ? mi_strings(dv.labels, n) : NULL;
    if (!is_null(counts)) {
      proportions(&f, counts, &p);
      if (p.n != n) mi_input_error("counts", NULL, "`counts` must have the same %d samples as the distances.", n);
      if (labels && p.samples) {
        int        *at, lost = mi_match_names(labels->v.s, n, p.samples->v.s, n, &at), k = 0;
        const char *all = "";
        for (int i = 0; lost && i < n && k < 5; i++) if (at[i] < 0) all = mi_text("%s%s%s", all, k++ ? ", " : "", labels->v.s[i] ? labels->v.s[i] : "NA");
        if (lost) mi_input_error("counts", NULL, "`counts` lacks samples in the distances: %s", all);
        double *y = cells(n, p.p);
        for (int j = 0; j < p.p; j++) for (int i = 0; i < n; i++) y[i + (size_t) j * n] = p.x[at[i] + (size_t) j * n];
        p.x = y;
      }
    }
  }
  else {
    if (!is_null(counts)) mi_input_error(NULL, NULL, "Give `counts` only with distances as `x`.");
    proportions(&f, x, &p);
    // (A table of mieco's keeps its record, by which jensen() knows what was done to it.)
    mi_node *y = mi_named_matrix(p.x, p.n, p.p, p.samples, p.features), *info = mi_node_attr(x, ".mieco");
    mi_node *call = mi_list(2, "counts", y, "cpus", mi_int(f.cpus));
    if (info) mi_set(y, ".mieco", mi_result_node(info));
    dt_dist(mi_call("jensen", call, NULL), "dm", &dv);
    n      = dv.n;
    labels = p.samples;
  }
  if (n < 3) mi_input_error(NULL, NULL, "enterotype() needs at least 3 samples.");
  int *types;
  if (auto_given(&f, "n_types")) types = types_auto(&f, 2, n - 1 < 10 ? n - 1 : 10, 10, n, &m);
  else {
    types = types_read(mi_frame_value(&f, "n_types"), &m);
    if (types[0] < 2 || types[m - 1] > n - 1) mi_input_error("n_types", NULL, "`n_types` must be between 2 and %d (the number of samples minus 1).", n - 1);
  }
  const mi_node *samples = names_or_numbers(labels, n);

  double *ch = doubles((size_t) m), *sil = cells(n, m), *mean = doubles((size_t) m), *obj = cells(2, m), *last = doubles((size_t) m);
  int    *cl = ints((size_t) n * (size_t) m), **med = (int **) mi_alloc((size_t) m, sizeof(int *)), *chosen = ints((size_t) m), best = -1;
  for (int t = 0; t < m; t++) {
    int k = types[t], *c = cl + (size_t) t * n;
    med[t] = ints((size_t) k);
    (void) pam_cluster(dv.dm, n, k, f.cpus, med[t], c, obj + 2 * t);
    silhouettes(dv.dm, n, c, k, f.cpus, sil + (size_t) t * n, ints((size_t) n));
    ch[t]   = calinski_harabasz(dv.dm, n, c, k, form, p.x, p.x ? p.p : 0);
    mean[t] = mi_mean(sil + (size_t) t * n, (size_t) n, 0);
    last[t] = obj[2 * t + 1];
    if (!mi_isnan(ch[t]) && (best < 0 || ch[t] > ch[best])) best = t;
  }
  if (best < 0) best = 0; // # nocov
  for (int t = 0; t < m; t++) chosen[t] = t == best;
  mi_node *sel = mi_df_new(m);
  mi_df_add(sel, "n_types",    whole(types, m));
  mi_df_add(sel, "ch",         as_is(ch, m));
  mi_df_add(sel, "silhouette", as_is(mean, m));
  mi_df_add(sel, "objective",  as_is(last, m));
  mi_df_add(sel, "selected",   flags(chosen, m));
  mi_df_built(sel);

  int          k = types[best], *code = ints((size_t) n), *size = ints((size_t) k), *codes = ints((size_t) k);
  const char **labs = numbered(k), **centre = (const char **) mi_alloc((size_t) k + 1, sizeof(char *));
  double      *own = sil + (size_t) best * n, *prof = NULL;
  memset(size, 0, ((size_t) k + 1) * sizeof(int));
  for (int i = 0; i < n; i++) { code[i] = cl[i + (size_t) best * n] - 1; size[code[i]]++; }
  for (int l = 0; l < k; l++) { codes[l] = l; centre[l] = samples->v.s[med[best][l] - 1]; }
  if (p.x) {   // types_profiles()
    double *part = cells(n, p.p), *mu = doubles((size_t) p.p);
    prof = cells(k, p.p);
    for (int l = 0; l < k; l++) {
      for (int j = 0; j < p.p; j++) for (int i = 0, e = 0; i < n; i++) if (code[i] == l) part[e++ + (size_t) j * size[l]] = p.x[i + (size_t) j * n];
      mi_col_sums(part, (size_t) size[l], (size_t) p.p, 1, 0, mu);
      for (int j = 0; j < p.p; j++) prof[l + (size_t) j * k] = mu[j];
    }
  }
  mi_node *tp = mi_df_new(k), *df = mi_df_new(n);
  mi_df_add(tp, "type",        factor_of(codes, k, labs, k));
  mi_df_add(tp, "n_samples",   whole(size, k));
  mi_df_add(tp, "top_feature", top_features(prof, k, p.p, p.features));
  mi_df_add(tp, "medoid",      mi_strings(centre, k));
  mi_df_add(tp, "silhouette",  as_is(mi_group_means(own, n, 1, code, k), k));
  mi_df_built(tp);
  mi_df_add(df, "sample",      mi_result_node(samples));
  mi_df_add(df, "type",        factor_of(code, n, labs, k));
  mi_df_add(df, "silhouette",  as_is(own, n));
  named_rows(df, samples, n);
  mi_set(df, "types", tp);
  if (prof) mi_set(df, "profiles", mi_named_matrix(prof, k, p.p, mi_strings(labs, k), p.features));
  mi_set(df, "selection", sel);
  static const char *const STEPS[] = { "build", "swap", NULL }, *const ALL[] = { "bar", "curve", NULL }, *const BARE[] = { "curve", NULL };
  mi_set(df, "objective", mi_numbers(obj + 2 * best, 2, mi_words(STEPS)));
  mi_set(df, "ch",        mi_string(form ? "medoids" : "centroids"));
  end(&f, df, "enterotype", mi_title_of("Enterotypes", dv.title), prof ? ALL : BARE);
  return df;
}


//======================================================
// valencia()
//======================================================

// VALENCIA_SUBCST: the reference samples' scores.
static const struct { const char *id; double mean, sd; } SUBCST[] = {
  { "I-A",   0.995678, 0.007615 }, { "I-B",   0.858443, 0.151048 }, { "II",    0.811734, 0.161987 }, { "III-A", 0.972983, 0.058698 },
  { "III-B", 0.810466, 0.133990 }, { "IV-A",  0.718100, 0.150829 }, { "IV-B",  0.659592, 0.162577 }, { "IV-C0", 0.321432, 0.137558 },
  { "IV-C1", 0.745991, 0.231891 }, { "IV-C2", 0.695203, 0.246322 }, { "IV-C3", 0.758735, 0.213653 }, { "IV-C4", 0.681502, 0.186462 },
  { "V",     0.734973, 0.140276 } };
#define N_SUBCST ((int) (sizeof(SUBCST) / sizeof(SUBCST[0])))

static const char *cst_of (const char *sub) {
  static const char *const IN[][2] = { { "I-A", "I" }, { "I-B", "I" }, { "III-A", "III" }, { "III-B", "III" }, { "IV-C0", "IV-C" }, { "IV-C1", "IV-C" },
                                       { "IV-C2", "IV-C" }, { "IV-C3", "IV-C" }, { "IV-C4", "IV-C" } };
  for (int k = 0; k < 9; k++) if (strcmp(IN[k][0], sub) == 0) return IN[k][1];
  return sub;
}

static int bad_names (const mi_node *names) {
  int *at, n = names ? (int) names->n : 0;
  if (!names || names->type != MI_T_STRING) return 1;
  for (int k = 0; k < n; k++) if (!names->v.s[k] || !*names->v.s[k]) return 1;
  mi_match_names(names->v.s, n, names->v.s, n, &at);
  for (int k = 0; k < n; k++) if (at[k] != k) return 1;
  return 0;
}

// valencia_centroid_matrix(): K x T, a node of doubles with its dimnames.
static mi_node *centroids_of (const mi_frame_t *f) {
  const mi_node *x = mi_frame_value(f, "centroids");
  if (!mi_given(f, "centroids"))
    mi_not_native("centroids", "VALENCIA's centroids come with mieco's R and Python packages and its program, not with the core: give them as `centroids`.");
  const mi_node *subs = NULL;
  if (mi_node_inherits(x, "data.frame")) {
    int             at = mi_data_column(x, "sub_CST") ? 0 : -1;
    const mi_node  *names = mi_node_attr(x, "names");
    for (int k = 0; at >= 0 && k < (int) names->n; k++) if (strcmp(names->v.s[k], "sub_CST") == 0) at = k;
    if (at >= 0) {   // The rows' names in a column.
      const mi_node *col = x->v.list[at];
      subs = mi_strings(mi_labels(col), (int) col->n);
      mi_node *rest = mi_df_new((int) col->n);
      for (int k = 0; k < (int) names->n; k++) if (k != at) mi_df_add(rest, names->v.s[k], x->v.list[k]);
      x = rest;
    }
    x = mi_df_matrix(x);
  }
  const mi_node *dim = x ? mi_node_attr(x, "dim") : NULL;
  int            ok = dim && dim->n == 2 && (mi_is_numeric(x) || x->type == MI_T_LOGICAL) && dim->v.i[0] > 0 && dim->v.i[1] > 0;
  if (!ok) mi_input_error("centroids", NULL, "`centroids` must be a numeric matrix: one row per sub-CST, one column per taxon.");
  const mi_node *dn = mi_node_attr(x, "dimnames"), *rows = subs ? subs : dn ? dn->v.list[0] : NULL, *cols = dn ? dn->v.list[1] : NULL;
  if (bad_names(rows)) mi_input_error("centroids", NULL, "`centroids` must have unique row names: the sub-CSTs.");
  if (bad_names(cols)) mi_input_error("centroids", NULL, "`centroids` must have unique column names: the taxa.");
  int      K = dim->v.i[0], T = dim->v.i[1], none = 0, *at = ints((size_t) K);
  size_t   N = (size_t) K * (size_t) T;
  mi_node *out = mi_named_matrix(NULL, K, T, rows, cols);
  double  *tot = doubles((size_t) K);
  for (size_t k = 0; k < N; k++) {
    double e = out->v.d[k] = x->type == MI_T_DOUBLE ? x->v.d[k] : x->v.i[k] == MI_NA_INT ? MI_NA_REAL : x->v.i[k];
    if (!mi_isfinite(e) || e < 0) mi_input_error("centroids", NULL, "`centroids` must hold finite, non-negative values.");
  }
  mi_row_sums(out->v.d, (size_t) K, (size_t) T, 0, 0, tot);
  for (int l = 0; l < K; l++) if (tot[l] <= 0) at[none++] = l;
  if (none) mi_input_error("centroids", NULL, "`centroids` has centroids of zeros: %s.", mi_whose(at, none, rows));
  return out;
}

// valencia_totals(): `totals`, one per sample; `tot`: the counts' own.
static double *totals_of (const mi_frame_t *f, const double *tot, const mi_node *labels, int n) {
  const mi_node *x = mi_frame_value(f, "totals"), *names = mi_node_attr(x, "names");
  int            ok = mi_is_numeric(x) && !mi_node_attr(x, "dim"), *at = ints((size_t) n), low = 0, m = 0;
  double        *v = doubles(x->n), *out = doubles((size_t) n);
  for (size_t k = 0; ok && k < x->n; k++) {
    v[k] = x->type == MI_T_DOUBLE ? x->v.d[k] : x->v.i[k] == MI_NA_INT ? MI_NA_REAL : x->v.i[k];
    ok   = mi_isfinite(v[k]);
  }
  if (!ok) mi_input_error("totals", NULL, "`totals` must be a numeric vector of finite values, one per sample.");
  if (x->n != (size_t) n) mi_input_error("totals", NULL, "`totals` must have one value per sample (%d).", n);
  if (names && labels) {
    int             *rows;
    mi_formula_err_t err = { 0 };
    if (mi_match_rows(labels->v.s, n, names->v.s, n, "`counts`", "`totals`", "value", &rows, &err)) mi_formula_raise(&err);
    for (int i = 0; i < n; i++) out[i] = v[rows[i]];
  }
  else memcpy(out, v, (size_t) n * sizeof(double));
  for (int i = 0; i < n; i++) if (out[i] < 0 || (out[i] <= 0 && tot[i] > 0)) at[low++] = i;
  if (low) mi_input_error("totals", NULL, "`totals` must be positive for samples with counts: %s.", mi_whose(at, low, labels));
  for (int i = 0; i < n; i++) if (out[i] < tot[i] * (1 - 1e-6)) at[m++] = i;
  if (m) mi_warning("`totals` is smaller than the sum of counts for %d sample%s: %s.", m, m == 1 ? "" : "s", mi_whose(at, m, labels));
  return out;
}

static mi_node *run_valencia (const mi_node *args) {

  mi_frame_t f;
  mi_dims_t  d;
  mi_frame_begin(&f, "valencia", args);
  const mi_node *x = mi_frame_value(&f, "counts");
  if (x && x->type != MI_T_LIST && x->type != MI_T_NULL && !mi_node_attr(x, "dim") && !mi_node_attr(x, "class") && mi_node_attr(x, "names")) {   // One sample.
    mi_node  *one = mi_node_copy(NULL, x);
    const int dim[] = { 1, (int) x->n };
    mi_node  *dn = mi_node_new(NULL, MI_T_LIST, 2);
    dn->v.list[0] = mi_node_new(NULL, MI_T_NULL, 0);
    dn->v.list[1] = mi_strings(mi_node_attr(x, "names")->v.s, (int) x->n);
    one->n_attr = 0;
    mi_node_set_attr(NULL, one, "dim",      mi_ints(dim, 2));
    mi_node_set_attr(NULL, one, "dimnames", dn);
    mi_frame_replace(&f, "counts", one);
    mi_frame_replace(&f, "margin", mi_int(1));
  }
  mi_check_arg(&f, "counts");
  mi_check_arg(&f, "margin");
  mi_check_arg(&f, "cpus");
  nonnegative(&f);
  mi_dims_read(&f, &d);
  int            n = d.n, p = d.p, bad = !d.features;
  const mi_node *samples = names_or_numbers(d.samples, n), *taxa = d.features;
  for (int j = 0; !bad && j < p; j++) bad = !taxa->v.s[j] || !*taxa->v.s[j];
  if (bad) mi_input_error("counts", NULL, "`counts` must name its features, as VALENCIA names its taxa (see ?valencia).");
  int         *first, m = 0;
  const char **twice = (const char **) mi_alloc((size_t) p + 1, sizeof(char *));
  mi_match_names(taxa->v.s, p, taxa->v.s, p, &first);
  char *seen = (char *) mi_alloc((size_t) p + 1, 1);
  memset(seen, 0, (size_t) p + 1);
  for (int j = 0; j < p; j++) if (first[j] != j && !seen[first[j]]) { seen[first[j]] = 1; twice[m++] = taxa->v.s[j]; }
  if (m) mi_input_error("counts", NULL, "`counts` has duplicated feature names: %s. Sum the features that share a name first.", mi_name_list(twice, m));

  mi_node           *cents = centroids_of(&f);
  const mi_node     *dn = mi_node_attr(cents, "dimnames"), *sub = dn->v.list[0], *of = dn->v.list[1];
  int                K = (int) sub->n, T = (int) of->n, *col, *best = ints((size_t) n), *at = ints((size_t) (n > T ? n : T));
  const double      *tot = mi_sample_sums(&f);
  double            *totals = is_null(mi_frame_value(&f, "totals")) ? NULL : totals_of(&f, tot, d.samples, n);
  double            *scores = cells(n, K), *matched = doubles((size_t) n), *own = doubles((size_t) n), *C = cells(K, T);
  mi_match_names(taxa->v.s, p, of->v.s, T, &col);
  for (int j = 0; j < p; j++) col[j]++;
  memcpy(C, cents->v.d, (size_t) K * (size_t) T * sizeof(double));
  init_n_ptrs(20);
  valencia(mi_table_matrix(&f.counts, f.margin), col, C, K, T, totals, f.cpus, scores, best, matched);
  free_all();

  // The sub-CSTs' CSTs, in the order in which they come.
  const char **subs = (const char **) sub->v.s, **csts = (const char **) mi_alloc((size_t) K + 1, sizeof(char *));
  int          L = 0, *cst = ints((size_t) K), *code = ints((size_t) n), *up = ints((size_t) n), *size = ints((size_t) K), *codes = ints((size_t) K);
  memset(size, 0, ((size_t) K + 1) * sizeof(int));
  for (int l = 0; l < K; l++) {
    const char *c = cst_of(subs[l]);
    int         k = 0;
    while (k < L && strcmp(csts[k], c) != 0) k++;
    if (k == L) csts[L++] = mi_pool_string(mi_result_pool(), c);
    cst[l]   = k;
    codes[l] = l;
  }
  for (int i = 0; i < n; i++) {
    int b = best[i] == MI_NA_INT ? -1 : best[i] - 1;
    code[i] = b;
    up[i]   = b < 0 ? -1 : cst[b];
    own[i]  = b < 0 ? NAN : scores[i + (size_t) b * n];
    if (b >= 0) size[b]++;
  }

  m = 0;
  for (int i = 0; i < n; i++) if (mi_isnan(matched[i])) at[m++] = i;
  if (m) mi_warning("%d sample%s no reads, so %s scores are NaN and type NA: %s.", m, m == 1 ? " has" : "s have", m == 1 ? "its" : "their", mi_whose(at, m, samples));
  m = 0;
  for (int i = 0; i < n; i++) if (!mi_isnan(matched[i]) && code[i] >= 0 && own[i] == 0) at[m++] = i;
  if (m) mi_warning("%d sample%s no taxa with the centroids, so %s 0 against every one and, as in VALENCIA, %s assigned to the first, %s: %s. Check the taxon names (see ?valencia).",
                    m, m == 1 ? " shares" : "s share", m == 1 ? "it scores" : "they score", m == 1 ? "is" : "are", subs[0], mi_whose(at, m, samples));
  // valencia_key_taxa(), of those that `counts` lacks.
  const char *lost = "";
  int         *has, *done = ints((size_t) T), n_lost = 0;
  mi_match_names(of->v.s, T, taxa->v.s, p, &has);
  memset(done, 0, ((size_t) T + 1) * sizeof(int));
  for (int l = 0; l < K; l++) {
    int top = 0;
    for (int j = 1; j < T; j++) if (cents->v.d[l + (size_t) j * K] > cents->v.d[l + (size_t) top * K]) top = j;
    if (!(cents->v.d[l + (size_t) top * K] >= 0.25) || done[top] || has[top] >= 0) continue;
    done[top] = 1;
    lost = mi_text("%s%s'%s'", lost, n_lost++ ? ", " : "", of->v.s[top]);
  }
  if (n_lost) dt_warning(mi_text("`counts` has no feature named %s%s some of the centroids. Check the taxon names (see ?valencia).", lost, n_lost == 1 ? ", which dominates" : ", which dominate"));

  double *mean = doubles((size_t) K), *ref[2], *v = doubles((size_t) n);
  for (int s = 0; s < 2; s++) ref[s] = doubles((size_t) K);
  for (int l = 0; l < K; l++) {
    int e = 0;
    for (int i = 0; i < n; i++) if (code[i] == l) v[e++] = own[i];
    mean[l] = e ? mi_mean(v, (size_t) e, 0) : MI_NA_REAL;
    ref[0][l] = ref[1][l] = MI_NA_REAL;
    for (int s = 0; s < N_SUBCST; s++) if (strcmp(SUBCST[s].id, subs[l]) == 0) { ref[0][l] = SUBCST[s].mean; ref[1][l] = SUBCST[s].sd; }
  }
  mi_node *tp = mi_df_new(K), *df = mi_df_new(n);
  mi_df_add(tp, "type",                 factor_of(codes, K, subs, K));
  mi_df_add(tp, "n_samples",            whole(size, K));
  mi_df_add(tp, "top_feature",          top_features(cents->v.d, K, T, of));
  mi_df_add(tp, "cst",                  factor_of(cst, K, csts, L));
  mi_df_add(tp, "score_mean",           as_is(mean, K));
  mi_df_add(tp, "reference_score_mean", as_is(ref[0], K));
  mi_df_add(tp, "reference_score_sd",   as_is(ref[1], K));
  mi_df_built(tp);
  mi_df_add(df, "sample",  mi_result_node(samples));
  mi_df_add(df, "type",    factor_of(code, n, subs, K));
  mi_df_add(df, "cst",     factor_of(up, n, csts, L));
  mi_df_add(df, "score",   as_is(own, n));
  mi_df_add(df, "matched", as_is(matched, n));
  named_rows(df, samples, n);
  mi_set(df, "types",    tp);
  mi_set(df, "profiles", cents);
  mi_set(df, "scores",   mi_named_matrix(scores, n, K, samples, sub));
  const char *plots[] = { "bar", NULL, NULL };
  for (int l = 0; l < K; l++) if (size[l]) plots[1] = "box";
  end(&f, df, "valencia", "VALENCIA Community State Types", plots);
  return df;
}


//======================================================
// The functions.
//======================================================
static const mi_arg_t ARGS_DMM[] = {
  MI_ARG("counts"), MI_ARG_STR("n_types", "auto"), MI_ARG_CHOICES("criterion", "laplace aic bic"), MI_ARG_INT("n_starts", 1), MI_ARG_INT("max_iters", 1000), MI_ARG_DBL("tol", 1e-10),
  MI_ARG_DBL("eta", 0.1), MI_ARG_DBL("nu", 0.1), MI_ARG_INT("seed", 0), MI_ARG_INT("margin", 1), MI_ARG_CPUS, MI_ARGS_END };
static const mi_arg_t ARGS_ENTEROTYPE[] = {
  MI_ARG("x"), MI_ARG_STR("n_types", "auto"), MI_ARG_CHOICES("ch", "medoids centroids"), MI_ARG_NULL("counts"), MI_ARG_INT("margin", 1), MI_ARG_CPUS, MI_ARGS_END };
static const mi_arg_t ARGS_VALENCIA[] = {
  MI_ARG("counts"), MI_ARG_NULL("centroids"), MI_ARG_NULL("totals"), MI_ARG_INT("margin", 1), MI_ARG_CPUS, MI_ARGS_END };

const mi_fn_t FNS_COMMUNITY[] = {
  { "dmm",        run_dmm,        ARGS_DMM },
  { "enterotype", run_enterotype, ARGS_ENTEROTYPE },
  { "valencia",   run_valencia,   ARGS_VALENCIA },
  { NULL, NULL, NULL } };
