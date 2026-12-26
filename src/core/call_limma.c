// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// limma() and limma_voom() by name (plans/core_call.md, "Family B6, as built").
// Ported from mieco's own R code (MIT, the owner's): R/limma.r. The numbers are
// limma.c's and ebayes.c's.

#include "da_model.h"
#include "call.h"
#include "dist.h"
#include "ebayes.h"
#include "limma.h"
#include "linalg.h"
#include "stats.h"

static double *doubles (size_t n) { return (double *) mi_alloc(n + 1, sizeof(double)); }

// The correlations of the design's coefficients (P x P; NaN for an aliased
// one's), and which are estimated.
static double *correlations (const mi_da_model_t *m, char *has) {
  int     P = m->P, at;
  la_qr_t q;
  la_qr_new(&q, m->X, m->n, P, 1e-7);
  int     k = q.rank;
  double *V = doubles((size_t) k * (size_t) k), *R = doubles((size_t) P * (size_t) P);
  la_chol2inv(q.qr, m->n, k, V, &at);
  memset(has, 0, (size_t) P + 1);
  for (int i = 0; i < P * P; i++) R[i] = i % (P + 1) ? NAN : 1;
  for (int i = 0; i < k; i++) {
    has[q.pivot[i]] = 1;
    for (int j = 0; j < k; j++) if (i != j) R[q.pivot[i] + q.pivot[j] * P] = V[i + j * k] / (sqrt(V[i + i * k]) * sqrt(V[j + j * k]));
  }
  return R;
}

typedef struct { const mi_frame_t *f; const mi_da_input_t *in; ysrc_t y; } source_t;
static void source (void *arg) { source_t *s = (source_t *) arg; mi_da_source(s->f, s->in, &s->y); }

static mi_node *fit (const char *fn, const mi_node *args, int voom) {

  mi_frame_t     f;
  mi_da_input_t  in;
  mi_da_model_t  m;
  mi_da_tested_t t;
  mi_da_rows_t   r;
  mi_da_prior_t  e;
  lim_prep_t     pp;
  voom_curve_t   cv;
  int            filter = 0, trend = 0;
  double         span = NAN;
  mi_frame_begin(&f, fn, args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  mi_lm_term(&f);
  if (voom) {
    mi_da_size_norm(&f);
    filter = mi_flag_arg(&f, "filter");
    if (!mi_is_auto(mi_frame_value(&f, "span")))
      MI_DA_NUMBER(&f, "span", span, span > 0 && span <= 1, "`span` must be \"auto\" or a single number in (0, 1].");
  }
  else {
    mi_zeros_arg(&f);
    trend = mi_flag_arg(&f, "trend");
  }
  mi_da_input(&f, &in);
  if (voom) mi_da_nonneg(&f);
  mi_da_formula(&f, 0, &m);
  mi_da_model(&f, &in, fn, 1, &m);
  mi_da_contrast_t ct;
  int              given = mi_da_contrast(&f, &m, &ct);


  //--------------------------------------------------------
  // The per-feature fits.
  //--------------------------------------------------------
  int        D = in.D, G = D, P = m.P;
  da_table_t tab;
  if (voom) {
    mi_da_prepare(&f, &in, m.X, P, filter, &pp);
    G = pp.G;
  }
  else {
    source_t s = { &f, &in, { 0 } };
    mi_da_try(source, &s, &in);
    tab     = s.y.tab;
    pp.keep = (int *) mi_alloc((size_t) D + 1, sizeof(int));
    for (int g = 0; g < D; g++) pp.keep[g] = 1;
  }
  size_t  N = (size_t) G * (size_t) P;
  double *coef = doubles(N), *sdu = doubles(N), *sigma = doubles((size_t) G), *df = doubles((size_t) G), *mean = doubles((size_t) G);
  if (voom) limma_voom_fit(&pp, m.X, P, span, f.cpus, coef, sdu, sigma, df, mean, NULL, &cv);
  else      limma_fit(&tab, m.X, P, f.cpus, coef, sdu, sigma, df, mean);
  if (voom && mi_isnan(span)) mi_say_auto(&f, "span", mi_fprec(cv.span, 3), mi_text("limma 4's rule for %d features", G), cv.span);


  //--------------------------------------------------------
  // Empirical Bayes: the original estimator when every
  // feature has the same residual df.
  //--------------------------------------------------------
  int    several = 0;
  double one = NAN;
  for (int g = 0; g < G; g++) {
    sigma[g] *= sigma[g];
    if (!mi_isfinite(df[g])) continue;
    several |= !mi_isnan(one) && df[g] != one;
    one = df[g];
  }
  mi_da_squeeze(G, sigma, df, trend ? mean : NULL, several ? EB_FIT_UNEQUAL_DF1 : EB_FIT_LEGACY, &e);
  char   *has  = (char *) mi_alloc((size_t) P + 1, 1);
  double *Rcor = correlations(&m, has);
  mi_da_tested(&f, &m, &t);
  int K = t.K, q = 0;
  if (given) {
    // contrasts.fit(): the contrast's coefficient and its unscaled SD, from
    // each feature's SDs and the design's correlations.
    double *c = doubles((size_t) G), *s = doubles((size_t) G);
    int     j[2], k = 0;
    for (int i = 0; i < P; i++) if (ct.vec[i] != 0) j[k++] = i;
    for (int g = 0; g < G; g++) {
      double S[2], sum[2];
      c[g] = 0;
      for (int a = 0; a < k; a++) {
        c[g] += coef[(size_t) j[a] * (size_t) G + (size_t) g] * ct.vec[j[a]];
        S[a]  = sdu[(size_t) j[a] * (size_t) G + (size_t) g] * ct.vec[j[a]];
      }
      for (int a = 0; a < k; a++) {
        double x = 0;
        for (int b = 0; b < k; b++) x += S[b] * Rcor[j[b] + j[a] * P];
        sum[a] = x * S[a];
      }
      s[g] = sqrt(mi_sum(sum, (size_t) k, 0));
    }
    coef = c;
    sdu  = s;
  }
  else {
    for (int k = 0; k < K; k++) if (t.col[k] != k) {
      memmove(coef + (size_t) k * (size_t) G, coef + (size_t) t.col[k] * (size_t) G, (size_t) G * sizeof(double));
      memmove(sdu  + (size_t) k * (size_t) G, sdu  + (size_t) t.col[k] * (size_t) G, (size_t) G * sizeof(double));
    }
    // The F-test's columns, without aliased ones.
    for (int k = 0; k < t.q; k++) if (has[t.col[t.term[k]]]) t.term[q++] = t.term[k];
    t.q = q;
  }

  size_t  M = (size_t) G * (size_t) K;
  double *stat = doubles(M), *dft = doubles((size_t) G), *F = doubles((size_t) G), *p = doubles(M), *lo = doubles(M), *hi = doubles(M);
  double *df2 = doubles((size_t) G), *pf = doubles((size_t) G);
  eb_moderated_t(G, K, coef, sdu, df, e.post, e.df, stat, dft);
  if (q) {
    double *L = doubles((size_t) q * (size_t) q), *lower = doubles((size_t) q * (size_t) q);
    int     at;
    for (int a = 0; a < q; a++) for (int b = 0; b < q; b++) L[a + b * q] = Rcor[t.col[t.term[a]] + t.col[t.term[b]] * P];
    la_chol(L, q, &at);
    for (int a = 0; a < q; a++) for (int b = 0; b < q; b++) lower[a + b * q] = L[b + a * q];
    eb_moderated_f_all(G, q, t.term, stat, lower, F);
    // limma's F-test uses df_prior + df_residual, not capped as df_total.
    for (int g = 0; g < G; g++) { df2[g] = e.df + df[g]; pf[g] = mi_pf(F[g], q, df2[g], 0, 0); }
  }
  for (int g = 0; g < G; g++) {
    double quant = mi_qt((1 + in.conf_level) / 2, dft[g], 1, 0);
    for (int k = 0; k < K; k++) {
      size_t i = (size_t) k * (size_t) G + (size_t) g;
      double by = sqrt(e.post[g]) * sdu[i] * quant;
      p[i]  = 2 * mi_pt(-fabs(stat[i]), dft[g], 1, 0);
      lo[i] = coef[i] - by;
      hi[i] = coef[i] + by;
    }
  }


  //--------------------------------------------------------
  // The result: every feature, filtered ones NaN.
  //--------------------------------------------------------
#define FULL(x, k)       mi_da_full(x, pp.keep, G, D, k)
#define BY_FEATURE(x)    mi_da_by_feature(FULL(x, 1), &in)
#define SET(name, value) mi_set(out, name, value)
  mi_da_rows(&r, &in, t.covs, K);
  mi_da_add(&r, voom ? "log2_fc" : "estimate", FULL(coef, K));
  mi_da_add(&r, "ci_lower",  FULL(lo, K));
  mi_da_add(&r, "ci_upper",  FULL(hi, K));
  mi_da_add(&r, "t",         FULL(stat, K));
  mi_da_each(&r, "df_total", FULL(dft, 1));
  mi_da_each(&r, "ave_expr", FULL(mean, 1));
  mi_da_tests(&r, FULL(p, K), &in);
  mi_node *out = r.df;
  mi_df_built(out);

  int logs = f.norm == NORM_CLR || f.norm == NORM_RCLR || f.norm == NORM_LOG;
  mi_da_set_model(&f, out, &m);
  SET("norm", mi_string(mi_norm_id(f.norm)));
  if (!voom) {
    SET("pseudocount", mi_dbl(f.pseudocount));
    SET("trend",       mi_kept(&f, "trend"));
  }
  else {
    mi_node     *xy = mi_df_new(cv.m), *line = mi_df_new(cv.m);
    const char **id = (const char **) mi_alloc((size_t) cv.m + 1, sizeof(char *));
    int         *kept = (int *) mi_alloc((size_t) G + 1, sizeof(int));
    for (int g = 0, k = 0; g < D; g++) if (pp.keep[g]) kept[k++] = g;
    for (int k = 0; k < cv.m; k++) id[k] = in.features[kept[cv.i[k] - 1]];
    mi_df_add(xy,   "feature", mi_strings(id, cv.m));
    mi_df_add(xy,   "x",       mi_dbls(cv.x, cv.m));
    mi_df_add(xy,   "y",       mi_dbls(cv.y, cv.m));
    mi_df_add(line, "x",       mi_dbls(cv.line_x, cv.m));
    mi_df_add(line, "y",       mi_dbls(cv.line_y, cv.m));
    mi_df_built(xy);
    mi_df_built(line);
    mi_da_set_library(out, &in, &pp);
    SET("span",      mi_dbl(cv.span));
    SET("voom_xy",   xy);
    SET("voom_line", line);
  }
  SET("df_prior",    mi_dbl(e.df));
  SET("s2_prior",    trend && G > 1 ? BY_FEATURE(e.prior) : mi_dbl(e.prior[0]));
  SET("s2_post",     BY_FEATURE(e.post));
  SET("df_residual", BY_FEATURE(df));
  SET("mean",        BY_FEATURE(mean));
  SET("f_test",      q ? mi_da_joint(&in, &t, "f", FULL(F, 1), "df1", "df2", FULL(df2, 1), FULL(pf, 1)) : NULL);
  SET("conf_level",  mi_dbl(in.conf_level));
  mi_da_set_last(out, &in, voom ? 2 : logs ? 2.71828182845904523536 : NAN);
#undef SET
#undef BY_FEATURE
#undef FULL
  mi_da_end(&f, out, fn, mi_norm_id(f.norm));
  return out;
}

static const mi_arg_t ARGS_VOOM[] = {
  MI_ARG("counts"), MI_ARG_NULL("formula"), MI_ARG_NULL("data"), MI_ARG_NULL("groups"), MI_ARG_NULL("term"), MI_ARG_NULL("contrast"),
  MI_ARG_INT("margin", 1), MI_ARG_STR("norm", "tmm"), MI_ARG_LGL("filter", 1), MI_ARG_STR("span", "auto"), MI_ARG_DBL("conf_level", 0.95),
  MI_ARG_DBL("alpha", 0.05), MI_ARG_STR("p_adjust", "BH"), MI_ARG_NULL("split"), MI_ARG_CHOICES("split_adjust", "all level"), MI_ARG_CPUS, MI_ARGS_END };

static const mi_arg_t ARGS_LIMMA[] = {
  MI_ARG("counts"), MI_ARG_NULL("formula"), MI_ARG_NULL("data"), MI_ARG_NULL("groups"), MI_ARG_NULL("term"), MI_ARG_NULL("contrast"),
  MI_ARG_INT("margin", 1), MI_ARG_STR("norm", "log"), MI_ARG_STR("pseudocount", "auto"), MI_ARG_NULL("zeros"), MI_ARG_LGL("trend", 0),
  MI_ARG_DBL("conf_level", 0.95), MI_ARG_DBL("alpha", 0.05), MI_ARG_STR("p_adjust", "BH"), MI_ARG_NULL("split"),
  MI_ARG_CHOICES("split_adjust", "all level"), MI_ARG_CPUS, MI_ARGS_END };

static mi_node *run_voom  (const mi_node *args) { return fit("limma_voom", args, 1); }
static mi_node *run_limma (const mi_node *args) { return fit("limma", args, 0); }

const mi_fn_t FNS_LIMMA[] = {
  { "limma_voom", run_voom,  ARGS_VOOM },
  { "limma",      run_limma, ARGS_LIMMA },
  { NULL, NULL, NULL }
};
