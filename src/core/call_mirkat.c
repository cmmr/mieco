// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// mirkat() by name (plans/core_call.md). Ported from mieco's own R code (MIT,
// the owner's), R/mirkat.r, whose functions are named at each part; what that
// was written from is in mirkat.c, with the kernels of the permutations and of
// the mixture of chi-squared variables.

#include "dist_tests.h"
#include "call.h"
#include "linalg.h"
#include "stats.h"
#include "mirkat.h"
#include "select.h"

enum { DAVIES, LIU, MOMENT, PERMUTATION };

static const mi_arg_t ARGS_MIRKAT[] = {
  MI_ARG("dm"), MI_ARG("groups"), MI_ARG_NULL("data"), MI_ARG_NULL("formula"), MI_ARG_STR("p_method", "davies"), MI_ARG_STR("omnibus", "permutation"),
  MI_ARG_INT("permutations", 999), MI_ARG_NULL("strata"), MI_ARG_INT("seed", 0), MI_ARG_STR("p_adjust", "holm"), MI_ARG_NULL("split"),
  MI_ARG_CHOICES("split_adjust", "all level"), MI_ARG_CPUS, MI_ARGS_END };

// mirkat_choice(): one of `words`, in full.
static int choice (const mi_frame_t *f, const char *name, const char *words) {
  const mi_node *x = mi_frame_value(f, name);
  const char    *all = "", *w;
  for (int k = 0; (w = mi_word(words, k)) != NULL; k++) {
    if (x->type == MI_T_STRING && x->n == 1 && x->v.s[0] && strcmp(x->v.s[0], w) == 0) return k;
    all = mi_text("%s%s'%s'", all, k ? ", " : "", w);
  }
  mi_input_error(name, NULL, "`%s` must be %s.", name, all);
}


//======================================================
// The distance matrices (mirkat_dists()): of the same
// samples, in the first one's order, with a name each.
//======================================================
static const char *method_of (const mi_node *x) {
  const mi_node *m = mi_node_attr(x, "method");
  return m && m->type == MI_T_STRING && m->n == 1 ? (m->v.s[0] ? m->v.s[0] : "NA") : NULL;
}

static int read_all (const mi_node *x, dt_dist_t **out, const char *const **names) {

  static const char SAME[] = "The distance matrices in `dm` must all have the same samples.";
  const char **nm;
  if (!x) mi_error("argument \"dm\" is missing, with no default");   // (R's own words.)
  int one = mi_node_inherits(x, "dist") || mi_node_inherits(x, "data.frame") || mi_node_attr(x, "dim") || mi_node_get(x, "Dim"), m = one ? 1 : (int) x->n;
  if (!one && (x->type != MI_T_LIST || !m)) mi_input_error("dm", NULL, "`dm` must be a dist object or a symmetric matrix of distances, or a list of them.");
  dt_dist_t *d = *out = (dt_dist_t *) mi_alloc((size_t) m, sizeof(dt_dist_t));
  *names = nm = (const char **) mi_alloc((size_t) m, sizeof(char *));
  for (int k = 0; k < m; k++) dt_dist(one ? x : x->v.list[k], "dm", &d[k]);
  for (int k = 1; k < m; k++) if (d[k].n != d[0].n) mi_input_error(NULL, NULL, SAME);

  const mi_node *own = one ? NULL : mi_node_attr(x, "names");
  for (int k = 0; k < m; k++) {
    nm[k] = own && own->v.s[k] ? own->v.s[k] : "";
    if (!*nm[k]) nm[k] = method_of(one ? x : x->v.list[k]);
    if (!nm[k])  nm[k] = one ? "dm" : mi_text("dm%d", k + 1);
  }
  *names = mi_make_unique(nm, m);

  // By name, when both have names.
  int n = d[0].n;
  for (int k = 1; k < m; k++) {
    int *at, *own_at, same = d[0].labels && d[k].labels, bad = 0;
    if (!same) continue;
    for (int i = 0; i < n && same; i++) same = d[0].labels[i] && d[k].labels[i] && strcmp(d[0].labels[i], d[k].labels[i]) == 0;
    if (same) continue;
    bad = mi_match_names(d[0].labels, n, d[k].labels, n, &at);
    mi_match_names(d[0].labels, n, d[0].labels, n, &own_at);
    for (int i = 0; i < n; i++) bad |= own_at[i] != i;
    if (bad) mi_input_error(NULL, NULL, SAME);
    double *v = dt_doubles(d[k].N);
    size_t  q = 0;
    for (int j = 0; j < n; j++) for (int i = j + 1; i < n; i++) v[q++] = d[k].dm[dt_pair(n, at[i], at[j])];
    d[k].dm = v;
  }
  return m;
}


//======================================================
// The kernels and the null model.
//======================================================

// mirkat_kernel(), as MiRKAT::D2K(): Gower's centred matrix with its negative
// eigenvalues set to zero, as a factor B (n x *rank) with K = B B'.
static double *kernel_of (const double *dm, int n, int *rank) {
  size_t  S = (size_t) n;
  double *d2 = dt_doubles(S * S), *mean = dt_doubles(S), *val = dt_doubles(S), *vec = dt_doubles(S * S), all;
  for (size_t j = 0; j < S; j++) {
    d2[j * (S + 1)] = 0;
    for (size_t i = j + 1; i < S; i++) { double v = dm[dt_pair(n, (int) i, (int) j)]; d2[i + j * S] = d2[j + i * S] = v * v; }
  }
  mi_row_sums(d2, S, S, 1, 0, mean);
  all = mi_mean(mean, S, 0);
  for (size_t j = 0; j < S; j++) for (size_t i = 0; i < S; i++) d2[i + j * S] = -0.5 * (d2[i + j * S] - mean[i] - mean[j] + all);
  la_eigen(d2, n, val, vec, dt_doubles(S * S + 2 * S));
  int r = 0;
  for (size_t j = 0; j < S; j++) {
    if (!(val[j] > 0)) continue;
    double by = sqrt(val[j]);
    for (size_t i = 0; i < S; i++) vec[i + (size_t) r * S] = vec[i + j * S] * by;
    r++;
  }
  *rank = r;
  return vec;
}

typedef struct {
  int     n, d, binary;
  double *r, rss, s2;    // Residuals; of a continuous outcome, their variance.
  double *mu, *v;        // Of a binary one: fitted values, and their variances.
  double *q;             // The orthonormal basis of Z, or of V^1/2 Z.
} null_t;

static double *basis_of (const double *Z, int n, int d) {
  la_qr_t q;
  double *Q = dt_doubles((size_t) n * (size_t) d);
  la_qr_new(&q, Z, n, d, 1e-7);
  la_qr_q(&q, d, Q);
  return Q;
}

// x less its projection on the columns of `q`: x - q q'x (n x p), in place.
static void residuals (const null_t *null, double *x, int p) {
  double *c = dt_doubles((size_t) null->d * (size_t) p), *fit = dt_doubles((size_t) null->n * (size_t) p);
  la_crossprod(null->q, null->n, null->d, x, p, c);
  la_matmul(null->q, null->n, null->d, c, p, fit);
  for (size_t k = 0; k < (size_t) null->n * (size_t) p; k++) x[k] -= fit[k];
}

// mirkat_null(). Z: the intercept and covariates, of full rank.
static void null_model (const double *y, const double *Z, int n, int d, int binary, null_t *null) {
  size_t S = (size_t) n;
  memset(null, 0, sizeof(*null));
  null->n = n; null->d = d; null->binary = binary;
  null->r = dt_doubles(S);
  memcpy(null->r, y, S * sizeof(double));
  if (!binary) {
    null->q = basis_of(Z, n, d);
    residuals(null, null->r, 1);
  }
  else {
    la_glm_t g;
    memset(&g, 0, sizeof(g));
    g.family  = &la_binomial_logit;
    g.x       = Z;
    g.y       = y;
    g.n       = n;
    g.p       = d;
    g.epsilon = 1e-8;
    g.maxit   = 25;
    g.coef    = dt_doubles((size_t) d);
    g.mu      = null->mu = dt_doubles(S);
    g.eta     = dt_doubles(S);
    int status = la_glm_fit(&g, dt_doubles(la_glm_wlen(n, d)), (int *) mi_alloc((size_t) d + 1, sizeof(int)));
    if (status) mi_error("glm.fit: no fit (status %d)", status); // # nocov
    const char *why = !g.converged ? "algorithm did not converge" : g.boundary ? "algorithm stopped at boundary value"
      : g.fitted_01 ? "fitted probabilities numerically 0 or 1 occurred" : NULL;
    if (why) {
      mi_condition_t c = { mi_text("The logistic regression of the outcome on the covariates failed (%s): the groups may be completely separated by the "
                                   "covariates.", why), "mieco_error", NULL, NULL, NULL, 0, 0 };
      mi_raise(&c);
    }
    double *W = dt_doubles(S * (size_t) d);
    null->v = dt_doubles(S);
    for (size_t i = 0; i < S; i++) {
      null->v[i] = null->mu[i] * (1 - null->mu[i]);
      null->r[i] = y[i] - null->mu[i];
      for (size_t j = 0; j < (size_t) d; j++) W[i + j * S] = sqrt(null->v[i]) * Z[i + j * S];
    }
    null->q = basis_of(W, n, d);
  }
  null->rss = mi_dot(null->r, null->r, S);
  null->s2  = null->rss / (n - d);
}


//======================================================
// The p-values.
//======================================================

// mirkat_qf(): P(sum_j w_j X_j > 0), X_j ~ chi-squared with h_j degrees of
// freedom; 1 without terms (Q is 0, the test has nothing to go on).
static double p_davies (const double *lam, int m, double c, int df) {
  double *w = dt_doubles((size_t) m + 1), *h = dt_doubles((size_t) m + 1), top = 0;
  int     r = 0, ok;
  if (m > df) m = df;
  for (int k = 0; k <= m; k++) { w[k] = k < m ? lam[k] - c : -c; h[k] = k < m ? 1 : df - m; if (fabs(w[k]) > top) top = fabs(w[k]); }
  // (Distances too large to square have no `c`, and R's NA for each.)
  int none = mi_isnan(c);
  for (int k = 0; k <= m; k++) if (h[k] > 0 && (none || fabs(w[k]) > 1e-12 * top)) { w[r] = w[k]; h[r++] = none ? MI_NA_REAL : h[k]; }
  if (!r) return 1;
  double p = mirkat_qf(w, h, r, &ok);
  if (!ok) mi_warning("The p-value of the chi-squared mixture did not converge fully."); // # nocov
  return p;
}

// mirkat_liu(): Liu, Tang & Zhang (2009), from a chi-squared with the same
// skewness.
static double p_liu (double q, const double *lam, int m) {
  mi_sum_t c[3] = { { 0, 0 }, { 0, 0 }, { 0, 0 } };
  if (!m) return 1;
  for (int k = 0; k < m; k++) { mi_sum_add(&c[0], lam[k]); mi_sum_add(&c[1], lam[k] * lam[k]); mi_sum_add(&c[2], pow(lam[k], 3)); }
  double c1 = mi_sum_get(c[0]), c2 = mi_sum_get(c[1]), s1 = mi_sum_get(c[2]) / pow(c2, 1.5), l = 1 / (s1 * s1);
  return mi_pchisq((q - c1) / sqrt(2 * c2) * sqrt(2) / s1 + l, l, 0, 0);
}

// mirkat_moment_binary(): the small-sample method of Lee et al. (2012). `AV`
// (n x m): A times the eigenvectors kept, whose values are `lam`.
static double p_binary (double Q, const double *lam, double *AV, const double *mu, int n, int m) {
  if (!m) return 1;
  size_t  S = (size_t) n, M = (size_t) m;
  double *G = dt_doubles(S * M), *C = dt_doubles(M * M), *D = dt_doubles(M * M), *c = dt_doubles(M);
  for (size_t j = 0; j < M; j++) for (size_t i = 0; i < S; i++) {
    double u = AV[i + j * S] / sqrt(lam[j]);
    AV[i + j * S] = u * u;
    G[i + j * S]  = (3 * (mu[i] * mu[i]) - 3 * mu[i] + 1) / (mu[i] * (1 - mu[i])) * AV[i + j * S];
  }
  la_crossprod(AV, n, m, G,  m, C);
  la_crossprod(AV, n, m, AV, m, D);
  for (size_t k = 0; k < M * M; k++) C[k] = C[k] - 3 * D[k] + 1;
  for (size_t j = 0; j < M; j++) C[j * (M + 1)] += 2;
  double EQ = mi_sum(lam, M, 0), VQ;
  la_matmul(C, m, m, lam, 1, c);
  la_crossprod(lam, m, 1, c, 1, &VQ);
  VQ -= EQ * EQ;
  mi_sum_t s2 = { 0, 0 }, s4 = { 0, 0 };
  for (size_t j = 0; j < M; j++) {
    double l = lam[j] * sqrt((C[j * (M + 1)] - 1) / 2);
    mi_sum_add(&s2, l * l);
    mi_sum_add(&s4, pow(l, 4));
  }
  double df = mi_sum_get(s2) * mi_sum_get(s2) / mi_sum_get(s4);
  if (!(VQ > 0)) return 1; // # nocov (a degenerate Bernoulli model)
  return mi_pchisq((Q - EQ) * sqrt(2 * df) / sqrt(VQ) + df, df, 0, 0);
}

// mirkat_stat(): a kernel's statistic, and its p-value (NA for permutations).
static double statistic (const double *B, int rank, const null_t *null, int p_method, double *p) {

  int     n = null->n, d = null->d;
  size_t  S = (size_t) n, R = (size_t) rank;
  double *c = dt_doubles(R), *A = dt_doubles(S * R);
  la_crossprod(B, n, rank, null->r, 1, c);
  double raw = mi_dot(c, c, R), Q = null->binary ? raw : raw / null->s2;
  *p = MI_NA_REAL;
  if (p_method == PERMUTATION) return Q;

  // A: the kernel's factor on the residual space, so that the eigenvalues are
  // those of A A'.
  for (size_t j = 0; j < R; j++) for (size_t i = 0; i < S; i++) A[i + j * S] = null->binary ? sqrt(null->v[i]) * B[i + j * S] : B[i + j * S];
  residuals(null, A, rank);
  double *C = dt_doubles(R * R), *val = dt_doubles(R), *lam = dt_doubles(R), *vec = NULL, top = 0;
  int     vecs = p_method == MOMENT && null->binary, m = 0;
  la_crossprod(A, n, rank, A, rank, C);
  if (vecs) { vec = dt_doubles(R * R); if (rank) la_eigen(C, rank, val, vec, dt_doubles(R * R + 2 * R)); }
  else {
    double *own = dt_doubles(R * R);
    if (rank) memcpy(own, C, R * R * sizeof(double));
    if (rank) la_eigenvalues(own, rank, val, dt_doubles(la_eigenvalues_wlen(rank)));
  }
  for (size_t j = 0; j < R; j++) if (val[j] > top) top = val[j];
  for (size_t j = 0; j < R; j++) if (val[j] > 1e-10 * top) {
    if (vecs) memmove(vec + (size_t) m * R, vec + j * R, R * sizeof(double));
    lam[m++] = val[j];
  }

  if (p_method == DAVIES) *p = p_davies(lam, m, null->binary ? raw / n : raw / null->rss, n - d);
  else if (p_method == LIU) *p = p_liu(Q, lam, m);
  else if (vecs) {
    double *AV = dt_doubles(S * (size_t) m);
    la_matmul(A, n, rank, vec, m, AV);
    *p = p_binary(Q, lam, AV, null->mu, n, m);
  }
  else {
    double E = mi_sum(val, R, 0) / 2, eff = mi_dot(C, C, R * R) / 2 - E * E / ((n - d) / 2.0);
    *p = E > 0 && eff > 0 ? mi_pchisq(Q * E / eff, 2 * (E * E) / eff, 0, 0) : 1;
  }
  return Q;
}

// mirkat_rank_numer(): 2 + 2 #greater + #ties of each of the n values, within
// 1e-10 of the largest.
static void rank_numer (const double *x, int n, double *out) {
  double *s = dt_doubles((size_t) n), tol = 0;
  for (int k = 0; k < n; k++) { s[k] = x[k]; if (fabs(x[k]) > tol) tol = fabs(x[k]); }
  tol *= 1e-10;
  sort_values(s, n);
  for (int k = 0; k < n; k++) {
    int le = mi_find_interval(x[k] + tol, s, n, 0, 0, 0), lt = mi_find_interval(x[k] - tol, s, n, 1, 0, 0);
    out[k] = 2 * (1 + (double) n - le) + (le - lt - 1);
  }
}


//======================================================
// mirkat()
//======================================================
static mi_node *run_mirkat (const mi_node *args) {

  static const char *const VARS[] = { "groups", "formula", "strata", NULL }, *const DM[] = { "dm", NULL };
  mi_frame_t f;
  mi_frame_begin(&f, "mirkat", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  if (mi_given(&f, "p_adjust")) mi_input_error("p_adjust", NULL, "`p_adjust` is only used with `split`.");
  mi_check_arg(&f, "seed");
  mi_check_arg(&f, "cpus");
  double         count;
  const mi_node *perms = mi_frame_value(&f, "permutations"), *dim = mi_node_attr(perms, "dim");
  if (!(dim && dim->n == 2) && (!mi_one_number(perms, &count) || !mi_isfinite(count) || count < 0 || floor(count) != count))
    mi_input_error("permutations", NULL, "`permutations` must be a single whole number at least 0.");
  int p_method = choice(&f, "p_method", "davies liu moment permutation"), cauchy = choice(&f, "omnibus", "permutation cauchy");

  // The distance matrices.
  dt_dist_t         *d;
  const char *const *names;
  mi_na_rule(&f, DM, VARS, 0);
  int m = read_all(mi_frame_value(&f, "dm"), &d, &names), n = d[0].n;
  if (n < 3) mi_input_error("dm", NULL, "`dm` must have at least 3 samples.");

  // The outcome.
  mi_variable_t v;
  mi_factor_t   g;
  size_t        S = (size_t) n;
  double       *y = dt_doubles(S);
  mi_test_groups(&f, d[0].labels, n, "`dm`", &v);
  const int *strata = dt_strata(&f, &d[0]);
  int binary = mi_node_inherits(v.values, "factor") || v.values->type == MI_T_STRING || v.values->type == MI_T_LOGICAL;
  if (binary) {
    mi_factor_read(v.values, "groups", &g);
    if (g.n_levels != 2)
      mi_input_error("groups", NULL, "A categorical outcome must have two categories (a binary outcome); `groups` has %d. MiRKAT tests continuous and "
                     "binary outcomes only.", g.n_levels);
    for (int i = 0; i < n; i++) y[i] = g.code[i];
  }
  else if (mi_is_numeric(v.values)) {
    double lo = INFINITY, hi = -INFINITY, top = 0;
    memcpy(y, mi_doubles(v.values), S * sizeof(double));
    for (int i = 0; i < n; i++) {
      if (!mi_isfinite(y[i])) mi_input_error("groups", NULL, "`groups` must have finite values.");
      if (y[i] < lo) lo = y[i];
      if (y[i] > hi) hi = y[i];
      if (fabs(y[i]) > top) top = fabs(y[i]);
    }
    if (hi - lo <= 1e-12 * top) mi_input_error("groups", NULL, "The outcome (`groups`) is constant: there is nothing to test.");
    // Its unit makes no difference; in one of a power of 2 (which is exact)
    // that makes the largest value 1 to 2, its squares are numbers.
    int e;
    frexp(top, &e);
    e = e - 1 > 1000 ? 1000 : e - 1 < -1000 ? -1000 : e - 1;
    for (int i = 0; i < n; i++) y[i] *= ldexp(1, -e);
  }
  else
    mi_input_error("groups", NULL, "`groups` must be numeric (a continuous outcome), or a factor, character, or logical vector with two categories (a "
                   "binary outcome).");

  // The null model's design: the intercept and the covariates, without
  // redundant columns.
  const mi_node *fo = mi_frame_value(&f, "formula");
  double        *Z = dt_doubles(S), *full;
  int            p = 1;
  for (int i = 0; i < n; i++) Z[i] = 1;
  if (fo->type != MI_T_NULL) {
    if (mi_frame_value(&f, "data")->type == MI_T_NULL) mi_input_error("data", NULL, "`data` is required with `formula`: the sample metadata.");
    const char       *col, *text = fo->type == MI_T_FORMULA || (fo->type == MI_T_STRING && fo->n == 1 && fo->v.s[0]) ? fo->v.s[0] : NULL;
    const mi_node    *data = dt_data(&f, &d[0], &v, &col);
    mi_model_design_t des;
    mi_formula_err_t  err;
    if (!text) mi_input_error("formula", NULL, "`formula` must be a formula, such as `~ treatment + ph`.");
    if (mi_model_design(text, data, NULL, NULL, 0, 0, &des, &err)) mi_formula_raise(&err);
    p += des.x.p + (des.has_z ? des.z.p : 0);
    full = dt_doubles(S * (size_t) p);
    memcpy(full, Z, S * sizeof(double));
    if (des.x.p)   memcpy(full + S, des.x.x, S * (size_t) des.x.p * sizeof(double));
    if (des.has_z) memcpy(full + S * (size_t) (1 + des.x.p), des.z.x, S * (size_t) des.z.p * sizeof(double));
    Z = full;
  }
  la_qr_t qz;
  la_qr_new(&qz, Z, n, p, 1e-7);
  int rank = qz.rank;
  full = dt_doubles(S * (size_t) rank);
  for (int j = 0; j < rank; j++) memcpy(full + S * (size_t) j, Z + S * (size_t) qz.pivot[j], S * sizeof(double));
  if (n - rank < 2) mi_input_error("formula", NULL, "Too few samples (%d) for the null model's %d columns: at least %d are needed.", n, rank, rank + 2);
  null_t null;
  null_model(y, full, n, rank, binary, &null);

  // Each kernel's statistic and p-value.
  double **K = (double **) mi_alloc((size_t) m, sizeof(double *)), *Q = dt_doubles((size_t) m), *pk = dt_doubles((size_t) m);
  int     *kr = (int *) mi_alloc((size_t) m, sizeof(int));
  for (int k = 0; k < m; k++) K[k] = kernel_of(d[k].dm, n, &kr[k]);
  for (int k = 0; k < m; k++) Q[k] = statistic(K[k], kr[k], &null, p_method, &pk[k]);

  // Permutations of the residuals.
  dt_perm_t pm = { 0, NULL };
  if (p_method == PERMUTATION || (m > 1 && !cauchy)) dt_perm_matrix(&f, n, &pm);
  dt_not_both(&pm, strata);
  int     B = pm.n_perm, kept = 0;
  size_t  B1 = (size_t) B + 1, L = S * (S + 1) / 2;
  double *numer = NULL, *perm = NULL, two = 2 * ((double) B + 1);
  if (B > 0) {
    double *packed = dt_doubles(L * (size_t) m), *full_k = dt_doubles(S * S), *qp = dt_doubles(B1 * (size_t) m);
    size_t  q = 0;
    for (int k = 0; k < m; k++) {
      la_tcrossprod(K[k], n, kr[k], K[k], n, full_k);
      for (size_t j = 0; j < S; j++) for (size_t i = j; i < S; i++) packed[q++] = full_k[i + j * S];
    }
    perm_source_t ps = dt_source(&pm, n, strata, f.seed);
    mirkat_perm(n, m, packed, null.r, &ps, B, f.cpus, qp);
    numer = dt_doubles(B1 * (size_t) m);
    for (int k = 0; k < m; k++) {
      rank_numer(qp + (size_t) k * B1, (int) B1, numer + (size_t) k * B1);
      if (p_method == PERMUTATION) pk[k] = numer[(size_t) k * B1] / two;
    }
    // (On the scale of Q.)
    if (m == 1 && p_method == PERMUTATION) {
      perm = qp + 1;
      kept = B;
      for (int b = 0; b < B && !binary; b++) perm[b] /= null.s2;
    }
  }
  mi_node *kernels = mi_df_new(m);
  mi_df_add(kernels, "metric",  mi_strings(names, m));
  mi_df_add(kernels, "Q",       dt_nums(Q,  (size_t) m));
  mi_df_add(kernels, "p_value", dt_nums(pk, (size_t) m));
  mi_df_built(kernels);

  // One kernel: its result. Several: the omnibus test.
  dt_test_t t;
  memset(&t, 0, sizeof(t));
  t.kind  = "mirkat";
  t.title = "Microbiome Regression-based Kernel Association Test";
  t.z     = MI_NA_REAL;
  if (m == 1) {
    t.stat = "Q";
    t.value = Q[0];
    t.p     = pk[0];
    t.from  = d[0].title;
    if (kept) t.z = dt_perm_z(Q[0], perm, B);
  }
  else if (cauchy) {
    double *x = dt_doubles((size_t) m);
    for (int k = 0; k < m; k++) x[k] = tan((0.5 - pk[k]) * M_PI);
    t.stat  = "cauchy";
    t.value = mi_mean(x, (size_t) m, 0);
    t.p     = mi_isnan(t.value) ? MI_NA_REAL : mi_pcauchy(t.value, 0, 1, 0, 0);
  }
  else {
    t.stat  = "min_p";
    t.value = t.p = MI_NA_REAL;
    if (B) {
      double *min = dt_doubles(B1), less = 0, same = 0;
      for (size_t b = 0; b < B1; b++) {
        min[b] = numer[b];
        for (int k = 1; k < m; k++) if (numer[b + (size_t) k * B1] < min[b]) min[b] = numer[b + (size_t) k * B1];
        if (b) { less += min[b] < min[0]; same += min[b] == min[0]; }
      }
      t.value = min[0] / two;
      t.p     = (2 * (1 + less) + same) / two;
      perm    = min + 1;
      kept    = B;
      for (int b = 0; b < B; b++) perm[b] /= two;
    }
  }
  // One distance matrix tested by permutation draws its null distribution
  // first.
  t.plots       = m == 1 && B ? "null bar" : "bar null";
  t.n_perm      = B;
  t.n           = n;
  t.perm        = perm;
  t.n_kept      = kept;
  t.permutation = B ? dt_how(&pm, strata) : NULL;
  mi_node *omnibus = m > 1 ? mi_result_node(mi_frame_value(&f, "omnibus")) : mi_node_new(mi_result_pool(), MI_T_STRING, 1);
  return dt_result(&f, &t, mi_list(6, "outcome", mi_string(binary ? "binary" : "continuous"), "p_method", mi_result_node(mi_frame_value(&f, "p_method")), "omnibus", omnibus,
                                   "kernels", kernels, "n", mi_int(n), "n_covariates", mi_int(rank - 1)));
}


const mi_fn_t FNS_MIRKAT[] = {
  { "mirkat", run_mirkat, ARGS_MIRKAT },
  { NULL, NULL, NULL }
};
