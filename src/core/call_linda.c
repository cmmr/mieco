// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// linda() by name (plans/core_call.md, "Family B6, as built"). Ported from
// mieco's own R code (MIT, the owner's): linda_fit(), R/linda.r. The numbers are
// linda.c's.

#include "da_model.h"
#include "call.h"
#include "call_tables.h"
#include "da_tests.h"
#include "dist.h"
#include "feature_lmm.h"
#include "linalg.h"
#include "linda.h"

static double *doubles (size_t n) { return (double *) mi_alloc(n + 1, sizeof(double)); }

// How zeros are replaced; as linda_fit() of linda.c has them, from 1.
enum { ADAPTIVE, PSEUDOCOUNT, IMPUTATION, HALF_MIN };
static const char *const HANDLING[] = { "adaptive", "pseudocount", "imputation", "half_min" };

static mi_node *run_linda (const mi_node *args) {

  mi_frame_t    f;
  mi_da_input_t in;
  mi_da_model_t m;
  mi_da_rows_t  r;
  double        cut, pct, pc = 0;
  mi_frame_begin(&f, "linda", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  mi_lm_term(&f);
  mi_zeros_arg(&f);
  mi_frame_norm(&f, NORM_NONE);
  mi_da_input(&f, &in);
  mi_check_values(&f, MI_V_NONNEG | MI_V_SUMMED);
  if (in.D < 2) mi_input_error("counts", NULL, "`counts` must have at least two features.");
  size_t        n_vals;
  const double *vals = mi_table_values(&f.counts, &n_vals);
  int           count = 1, zh = ADAPTIVE;
  for (size_t k = 0; k < n_vals; k++) count &= vals[k] == nearbyint(vals[k]);

  const mi_node *how = mi_frame_value(&f, "zero_handling"), *given = mi_frame_value(&f, "pseudocount");
  while (zh < HALF_MIN && !(how->type == MI_T_STRING && how->n == 1 && how->v.s[0] && mi_starts(how->v.s[0], HANDLING[zh]))) zh++;
  if (zh == HALF_MIN) mi_input_error("zero_handling", NULL, "`zero_handling` must be 'adaptive', 'pseudocount', or 'imputation'.");
  MI_DA_NUMBER(&f, "corr_cut",    cut, cut >= 0 && cut < 1, "`corr_cut` must be a single number in [0, 1).");
  MI_DA_NUMBER(&f, "outlier_pct", pct, pct >= 0 && pct < 1, "`outlier_pct` must be a single number in [0, 1).");
  int standardize = mi_flag_arg(&f, "standardize"), is_auto = mi_is_auto(given);
  if (!is_auto) MI_DA_NUMBER(&f, "pseudocount", pc, mi_isfinite(pc) && pc >= 0, "`pseudocount` must be \"auto\" or a single non-negative number.");
  if (!is_auto) mi_pseudocount_fits(&f, pc);


  //--------------------------------------------------------
  // The design.
  //--------------------------------------------------------
  mi_da_formula(&f, 1, &m);
  m.lm.standardize = standardize;
  mi_da_model(&f, &in, "LinDA", 1, &m);
  int           n = in.n, D = in.D, P = m.P, K = 0;
  const char  **covs = (const char **) mi_alloc((size_t) P + 1, sizeof(char *));
  double       *Xk = doubles((size_t) n * (size_t) (P + 1));
  for (int i = 0; i < n; i++) Xk[i] = 1;
  for (int j = 0; j < P; j++) if (j != m.intercept) {
    covs[K++] = m.columns[j];
    memcpy(Xk + (size_t) K * (size_t) n, m.X + (size_t) j * (size_t) n, (size_t) n * sizeof(double));
  }
  if (!K) mi_input_error("formula", NULL, "`formula` must have at least one term besides the intercept.");
  int *codes = mi_da_random(&m, "A mixed model needs a design of full rank.");


  //--------------------------------------------------------
  // Winsorization, and how zeros are replaced.
  //--------------------------------------------------------
  da_table_t tab;
  double    *depth = doubles((size_t) n), *depth_w = doubles((size_t) n), *least = doubles((size_t) D), *logs = doubles((size_t) n);
  int       *zeros = (int *) mi_alloc((size_t) D + 1, sizeof(int)), empty = 0, empty_w = 0, any = 0;
  init_n_ptrs(10);
  da_table_set(mi_table_matrix(&f.counts, f.margin), NORM_NONE, 0, f.cpus, &tab);
  free_all();
  linda_prep(&tab, count, pct, f.cpus, depth, depth_w, least, zeros);
  for (int i = 0; i < n; i++) { empty |= depth[i] <= 0; empty_w |= depth_w[i] <= 0; }
  if (count) {
    if (empty) mi_input_error(NULL, NULL, "Every sample must have a positive total count.");
    if (zh == ADAPTIVE) {
      if (empty_w)
        mi_input_error("zero_handling", NULL, "A sample has no counts left after winsorization, so the adaptive zero handling can't test its total: give "
                       "`zero_handling`.");
      double p = INFINITY;
      for (int i = 0; i < n; i++) logs[i] = log(depth_w[i]);
      if (codes) {
        size_t  p1 = (size_t) K + 1;
        double *c = doubles(p1), *s = doubles(p1), *df = doubles(p1), th, sg, dev;
        feature_lmm_fits(n, K + 1, 1, Xk, logs, codes, NULL, c, s, df, &th, &sg, doubles(p1 * p1), &dev);
        for (int k = 1; k <= K; k++) {
          double pv = 2 * mi_pt(-fabs(c[k] / s[k]), df[k], 1, 0);
          if (pv < p) p = pv;
        }
      }
      else p = linda_lm_least_p(Xk, logs, n, K + 1);
      zh = p <= cut ? IMPUTATION : PSEUDOCOUNT;
    }
    if (zh == IMPUTATION) {
      pc = 0;
      if (empty_w) mi_input_error(NULL, NULL, "A sample has no counts left after winsorization, so its zeros can't be imputed.");
    }
    else {
      double lo = INFINITY;
      for (int j = 0; j < D; j++) { any |= zeros[j] > 0; if (least[j] > 0 && least[j] < lo) lo = least[j]; }
      if (is_auto && any) {
        pc = mi_fprec(lo / 2, 2);
        mi_say_auto(&f, "pseudocount", pc, "half the smallest value above zero", pc);
      }
      else if (!is_auto && pc == 0 && any)
        mi_input_error("counts", NULL, "`counts` has zeros, and `pseudocount = 0` leaves their logs undefined.");
    }
  }
  else {
    const char **none = (const char **) mi_alloc((size_t) D + 1, sizeof(char *));
    int          k    = 0;
    zh = HALF_MIN;
    pc = 0;
    for (int j = 0; j < D; j++) if (!mi_isfinite(least[j])) none[k++] = in.features[j];
    if (k)
      mi_input_error(NULL, NULL, "Feature%s with no non-zero value (after winsorization): %s. Their zeros can't be replaced; leave them out.",
                     k > 1 ? "s" : "", mi_name_list(none, k));
  }


  //--------------------------------------------------------
  // The fits, and the mode of each coefficient.
  //--------------------------------------------------------
  size_t  N = (size_t) D * (size_t) P, M = (size_t) D * (size_t) K;
  double *coef = doubles(N), *se = doubles(N), *rss = doubles((size_t) D), *mean = doubles((size_t) D), *theta = doubles((size_t) D), *vcov = doubles(N * (size_t) P);
  double *df = doubles(N), *mode = doubles((size_t) K), *t = doubles(M), *p = doubles(M);
  int     rank = linda_fit(&tab, count, pct, depth, depth_w, zh, pc, m.X, P, 1e-7, codes, f.cpus, coef, se, rss, mean,
                           codes ? df : NULL, codes ? theta : NULL, codes ? vcov : NULL);
  for (int j = 0, k = 0; j < P; j++) if (j != m.intercept) {
    if (j != k) {
      double *all[] = { coef, se, df };
      for (int a = 0; a < 3; a++) memmove(all[a] + (size_t) k * (size_t) D, all[a] + (size_t) j * (size_t) D, (size_t) D * sizeof(double));
    }
    k++;
  }
  linda_modes(coef, D, K, mode);
  for (int k = 0; k < K; k++) for (int j = 0; j < D; j++) {
    size_t i = (size_t) k * (size_t) D + (size_t) j;
    if (!codes) df[i] = n - rank;
    coef[i] -= mode[k];
    t[i]     = coef[i] / se[i];
    p[i]     = 2 * mi_pt(-fabs(t[i]), df[i], 1, 0);
  }
  mi_da_rows(&r, &in, covs, K);
  mi_da_add(&r, "log2_fc", coef);
  mi_da_add(&r, "se",      se);
  mi_da_add(&r, "t",       t);
  mi_da_add(&r, "dof",     df);
  mi_da_tests(&r, p, &in);
  mi_node *out = r.df;
  mi_df_built(out);

  // Each feature's covariance matrix: s^2 (X'X)^-1, or the mixed model's.
  double *sd = doubles((size_t) D), *random = doubles((size_t) D);
  if (!codes) {
    la_qr_t q;
    int     at;
    la_qr_new(&q, m.X, n, P, 1e-7);
    double *V = doubles((size_t) q.rank * (size_t) q.rank);
    la_chol2inv(q.qr, n, q.rank, V, &at);
    for (size_t i = 0; i < N * (size_t) P; i++) vcov[i] = NAN;
    for (int a = 0; a < q.rank; a++) for (int b = 0; b < q.rank; b++) for (int j = 0; j < D; j++)
      vcov[(size_t) j + (size_t) D * ((size_t) q.pivot[a] + (size_t) P * (size_t) q.pivot[b])] = rss[j] / (n - rank) * V[a + (size_t) b * (size_t) q.rank];
  }
  for (int j = 0; j < D; j++) {
    sd[j]     = codes ? rss[j] : sqrt(rss[j] / (n - rank));
    random[j] = theta[j] * sd[j];
  }

#define SET(name, value) mi_set(out, name, value)
  mi_da_set_model(&f, out, &m);
  SET("standardize",   mi_kept(&f, "standardize"));
  SET("zero_handling", mi_string(HANDLING[zh]));
  SET("pseudocount",   mi_dbl(pc));
  SET("outlier_pct",   mi_dbl(pct));
  SET("alpha",         mi_dbl(in.alpha));
  SET("p_adjust",      mi_string(in.p_adjust));
  SET("log_base",      mi_dbl(2));
  SET("bias",          mi_named_dbls(mode, K, covs));
  SET("vcov",          mi_da_covariances(vcov, &in, P, m.columns));
  SET("mean",          mi_da_by_feature(mean, &in));
  SET("resid_sd",      mi_da_by_feature(mi_da_nan(sd, D), &in));
  if (codes) {
    SET("random",      mi_string(m.lm.rnd.group));
    SET("random_sd",   mi_da_by_feature(mi_da_nan(random, D), &in));
  }
  SET("n_samples",     mi_int(n));
#undef SET
  mi_da_end(&f, out, f.fn, NULL);
  return out;
}

static const mi_arg_t ARGS_LINDA[] = {
  MI_ARG("counts"), MI_ARG_NULL("formula"), MI_ARG_NULL("data"), MI_ARG_NULL("groups"), MI_ARG_NULL("term"), MI_ARG_INT("margin", 1),
  MI_ARG_STR("zero_handling", "adaptive"), MI_ARG_STR("pseudocount", "auto"), MI_ARG_NULL("zeros"), MI_ARG_DBL("corr_cut", 0.1),
  MI_ARG_DBL("outlier_pct", 0.03), MI_ARG_LGL("standardize", 1), MI_ARG_DBL("alpha", 0.05), MI_ARG_STR("p_adjust", "BH"), MI_ARG_NULL("split"),
  MI_ARG_CHOICES("split_adjust", "all level"), MI_ARG_CPUS, MI_ARGS_END };

const mi_fn_t FNS_LINDA[] = {
  { "linda", run_linda, ARGS_LINDA },
  { NULL, NULL, NULL }
};
