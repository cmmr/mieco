// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// edger(), edger_lrt() and edger_exact() by name (plans/core_call.md, "Family
// B6, as built"). Ported from mieco's own R code (MIT, the owner's):
// R/edger.r and R/edger_lrt.r. The numbers are edger.c's and edger_disp.c's.

#include "da_model.h"
#include "call.h"
#include "dist.h"
#include "ebayes.h"
#include "edger.h"
#include "edger_disp.h"
#include "limma.h"
#include "linalg.h"

#define LOG2 0.693147180559945309417232121458   // log(2)

static double *doubles (size_t n) { return (double *) mi_alloc(n + 1, sizeof(double)); }

static double *log2_fc (const double *coef, int G, int P, const mi_da_tested_t *t) {
  double *x = doubles((size_t) G * (size_t) t->K);
  la_matmul(coef, G, P, t->w, t->K, x);
  for (size_t i = 0; i < (size_t) G * (size_t) t->K; i++) x[i] /= LOG2;
  return x;
}

// The columns that every table begins with, and the attributes that every
// result has after its model.
static void begin_rows (mi_da_rows_t *r, const mi_da_input_t *in, const char *const *covs, int K, const lim_prep_t *pp, const double *lfc, const double *cpm) {
  mi_da_rows(r, in, covs, K);
  mi_da_add(r, "log2_fc",  mi_da_full(lfc, pp->keep, pp->G, pp->D, K));
  mi_da_each(r, "log_cpm", mi_da_full(cpm, pp->keep, pp->G, pp->D, 1));
}

static void set_table (const mi_frame_t *f, mi_node *out, const mi_da_input_t *in, const lim_prep_t *pp) {
  mi_set(out, "norm", mi_string(mi_norm_id(f->norm)));
  mi_da_set_library(out, in, pp);
}


//======================================================
// edger() (edger_fit()).
//======================================================
static mi_node *run_edger (const mi_node *args) {

  mi_frame_t     f;
  mi_da_input_t  in;
  mi_da_model_t  m;
  mi_da_tested_t t;
  mi_da_rows_t   r;
  mi_da_prior_t  e;
  lim_prep_t     pp;
  mi_frame_begin(&f, "edger", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  mi_lm_term(&f);
  mi_da_size_norm(&f);
  int filter = mi_flag_arg(&f, "filter"), trend = mi_flag_arg(&f, "abundance_trend"), robust = mi_flag_arg(&f, "robust");
  mi_da_input(&f, &in);
  mi_da_nonneg(&f);
  mi_da_formula(&f, 0, &m);
  mi_da_model(&f, &in, "edger", 0, &m);
  mi_da_full_rank(&m, "formula");
  m.X = mi_da_centred(m.X, m.n, m.P);
  mi_da_tested(&f, &m, &t);
  mi_da_prepare(&f, &in, m.X, m.P, filter, &pp);

  int            G = pp.G, D = pp.D, K = t.K, P = m.P, *p_red;
  const double **red;
  int            n_red = mi_da_reduced(&m, &t, &red, &p_red);
  edger_out_t    o;
  memset(&o, 0, sizeof(o));
  o.ave_log_cpm = doubles((size_t) G);
  o.s2          = doubles((size_t) G);
  o.df          = doubles((size_t) G);
  o.deviance    = doubles((size_t) G);
  o.coef        = doubles((size_t) G * (size_t) P);
  o.lr          = doubles((size_t) G * (size_t) n_red);
  edger_fit(&pp, m.X, P, n_red, red, p_red, MI_NA_REAL, f.cpus, &o);
  mi_da_squeeze(G, o.s2, o.df, trend ? o.ave_log_cpm : NULL, robust ? EB_FIT_UNEQUAL_DF1_ROBUST : EB_FIT_UNEQUAL_DF1, &e);

  // The F-tests: of each covariate, and of the term of interest.
  double *df = doubles((size_t) G), *stat = doubles((size_t) G * (size_t) n_red), *p = doubles((size_t) G * (size_t) n_red);
  for (int g = 0; g < G; g++) {
    double most = (double) G * (in.n - P);
    df[g] = (robust ? e.dfs[g] : e.df) + o.df[g];
    if (df[g] > most) df[g] = most;
  }
  for (int k = 0; k < n_red; k++) for (int g = 0; g < G; g++) {
    size_t i = (size_t) k * (size_t) G + (size_t) g;
    double lr = o.lr[i] < 0 ? 0 : o.lr[i];
    int    q  = k < K ? 1 : t.q;
    stat[i] = (k < K ? lr : lr / q) / e.post[g];
    p[i]    = mi_pf(stat[i], q, df[g], 0, 0);
  }
#define FULL(x, k) mi_da_full(x, pp.keep, G, D, k)
  double *dof = FULL(df, 1);
  begin_rows(&r, &in, t.covs, K, &pp, log2_fc(o.coef, G, P, &t), o.ave_log_cpm);
  mi_da_add(&r, "f", FULL(stat, K));
  mi_da_each(&r, "df_total", dof);
  mi_da_tests(&r, FULL(p, K), &in);

  mi_node *out = r.df;
  mi_df_built(out);
#define SET(name, value) mi_set(out, name, value)
#define BY_FEATURE(x)    mi_da_by_feature(FULL(x, 1), &in)
  mi_da_set_model(&f, out, &m);
  set_table(&f, out, &in, &pp);
  SET("dispersion",      mi_dbl(o.dispersion));
  SET("average_ql",      mi_dbl(o.average_ql));
  SET("df_prior",        robust ? BY_FEATURE(e.dfs) : mi_dbl(e.df));
  SET("df_outlier",      robust ? mi_dbl(e.outlier) : NULL);
  SET("s2_prior",        trend && G > 1 ? BY_FEATURE(e.prior) : mi_dbl(e.prior[0]));
  SET("s2",              BY_FEATURE(o.s2));
  SET("s2_post",         BY_FEATURE(e.post));
  SET("df_residual",     BY_FEATURE(o.df));
  SET("mean",            BY_FEATURE(o.ave_log_cpm));
  SET("f_test",          t.q > 1 ? mi_da_joint(&in, &t, "f", FULL(stat + (size_t) K * (size_t) G, 1), "df1", "df2", dof, FULL(p + (size_t) K * (size_t) G, 1)) : NULL);
  SET("abundance_trend", mi_kept(&f, "abundance_trend"));
  SET("robust",          mi_kept(&f, "robust"));
  mi_da_set_last(out, &in, 2);
  mi_da_end(&f, out, "edger", mi_norm_id(f.norm));
  return out;
}


//======================================================
// edger_lrt() and edger_exact() (edger_disp_fit()).
//======================================================
static mi_node *run_disp (const char *fn, const mi_node *args, int lrt) {

  mi_frame_t       f;
  mi_da_input_t    in;
  mi_da_model_t    m;
  mi_da_tested_t   t;
  mi_da_rows_t     r;
  mi_factor_t      g;
  lim_prep_t       pp;
  edger_disp_out_t o;
  int              pair[2], P, K = 1, n_red = 0, *p_red = NULL;
  const double    *X, **red = NULL;
  const char      *cov, *const *covs = &cov;
  memset(&t, 0, sizeof(t));
  memset(&o, 0, sizeof(o));
  mi_frame_begin(&f, fn, args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  if (lrt) mi_lm_term(&f);
  mi_da_size_norm(&f);
  int filter = mi_flag_arg(&f, "filter");
  mi_da_input(&f, &in);
  mi_da_nonneg(&f);

  if (lrt) {
    mi_da_formula(&f, 0, &m);
    mi_da_model(&f, &in, "edger_lrt", 0, &m);
    mi_da_full_rank(&m, "formula");
    m.X = mi_da_centred(m.X, m.n, m.P);
    mi_da_tested(&f, &m, &t);
    n_red = mi_da_reduced(&m, &t, &red, &p_red);
    X     = m.X;
    P     = m.P;
    K     = t.K;
    covs  = t.covs;
  }
  else {
    const char *name;
    mi_da_pair(&f, &in, &g, pair, &name);
    if (in.n <= g.n_levels) mi_input_error("groups", NULL, "edger_exact() needs replicates: more samples than groups.");
    P = g.n_levels;
    double *x = doubles((size_t) in.n * (size_t) P);
    for (int j = 0; j < P; j++) for (int i = 0; i < in.n; i++) x[(size_t) j * (size_t) in.n + (size_t) i] = !j || g.code[i] == j;
    X = x;
    cov = mi_text("%s: %s vs %s", name, g.levels[pair[1]], g.levels[pair[0]]);
  }

  mi_da_prepare(&f, &in, X, P, filter, &pp);
  int G = pp.G, D = pp.D;
  o.ave_log_cpm = doubles((size_t) G);
  o.trended     = doubles((size_t) G);
  o.tagwise     = doubles((size_t) G);
  o.used        = (int *) mi_alloc((size_t) G + 1, sizeof(int));
  if (lrt) {
    o.lr       = doubles((size_t) G * (size_t) n_red);
    o.coef     = doubles((size_t) G * (size_t) P);
    o.deviance = doubles((size_t) G);
  }
  else {
    o.p_value = doubles((size_t) G);
    o.log_fc  = doubles((size_t) G);
  }
  edger_disp(&pp, X, P, n_red, red, p_red, lrt ? NULL : g.code, lrt ? NULL : pair, f.cpus, &o);

  double *p = o.p_value;
  if (lrt) {
    p = doubles((size_t) G * (size_t) n_red);
    for (size_t i = 0; i < (size_t) G * (size_t) n_red; i++) p[i] = mi_pchisq(o.lr[i], i < (size_t) G * (size_t) K ? 1 : t.q, 0, 0);
  }
  begin_rows(&r, &in, covs, K, &pp, lrt ? log2_fc(o.coef, G, P, &t) : o.log_fc, o.ave_log_cpm);
  if (lrt) mi_da_add(&r, "lr", FULL(o.lr, K));
  mi_da_tests(&r, FULL(p, K), &in);

  mi_node *out = r.df;
  if (lrt) mi_da_set_model(&f, out, &m);
  else {
    const char **by = (const char **) mi_alloc((size_t) in.n + 1, sizeof(char *));
    for (int i = 0; i < in.n; i++) by[i] = g.levels[g.code[i]];
    mi_node *groups = mi_strings(by, in.n);
    if (in.samples) mi_set(groups, "names", mi_result_node(in.samples));
    SET("method",   mi_string(fn));
    SET("groups",   groups);
    SET("contrast", mi_da_sides(&g, pair));
  }
  set_table(&f, out, &in, &pp);
  SET("dispersion", mi_dbl(o.common));
  SET("trended",    BY_FEATURE(o.trended));
  SET("tagwise",    BY_FEATURE(o.tagwise));
  SET("mean",       BY_FEATURE(o.ave_log_cpm));
  SET("prior_df",   mi_dbl(o.prior_df));
  SET("prior_n",    mi_dbl(o.prior_n));
  SET("span",       mi_dbl(o.span));
  SET("lr_test",    t.q > 1 ? mi_da_joint(&in, &t, "lr", FULL(o.lr + (size_t) K * (size_t) G, 1), "df", NULL, NULL, FULL(p + (size_t) K * (size_t) G, 1)) : NULL);
  mi_da_set_last(out, &in, 2);
#undef SET
#undef BY_FEATURE
#undef FULL
  mi_da_end(&f, out, fn, mi_norm_id(f.norm));
  return out;
}

static mi_node *run_lrt   (const mi_node *args) { return run_disp("edger_lrt", args, 1); }
static mi_node *run_exact (const mi_node *args) { return run_disp("edger_exact", args, 0); }


//======================================================
// The arguments.
//======================================================
static const mi_arg_t ARGS_EDGER[] = {
  MI_ARG("counts"), MI_ARG_NULL("formula"), MI_ARG_NULL("data"), MI_ARG_NULL("groups"), MI_ARG_NULL("term"), MI_ARG_NULL("contrast"),
  MI_ARG_INT("margin", 1), MI_ARG_STR("norm", "tmm"), MI_ARG_LGL("filter", 1), MI_ARG_LGL("abundance_trend", 1), MI_ARG_LGL("robust", 0),
  MI_ARG_DBL("alpha", 0.05), MI_ARG_STR("p_adjust", "BH"), MI_ARG_NULL("split"), MI_ARG_CHOICES("split_adjust", "all level"), MI_ARG_CPUS, MI_ARGS_END };

static const mi_arg_t ARGS_LRT[] = {
  MI_ARG("counts"), MI_ARG_NULL("formula"), MI_ARG_NULL("data"), MI_ARG_NULL("groups"), MI_ARG_NULL("term"), MI_ARG_NULL("contrast"),
  MI_ARG_INT("margin", 1), MI_ARG_STR("norm", "tmm"), MI_ARG_LGL("filter", 1), MI_ARG_DBL("alpha", 0.05), MI_ARG_STR("p_adjust", "BH"),
  MI_ARG_NULL("split"), MI_ARG_CHOICES("split_adjust", "all level"), MI_ARG_CPUS, MI_ARGS_END };

static const mi_arg_t ARGS_EXACT[] = {
  MI_ARG("counts"), MI_ARG("groups"), MI_ARG_NULL("data"), MI_ARG_NULL("contrast"), MI_ARG_INT("margin", 1), MI_ARG_STR("norm", "tmm"),
  MI_ARG_LGL("filter", 1), MI_ARG_DBL("alpha", 0.05), MI_ARG_STR("p_adjust", "BH"), MI_ARG_NULL("split"), MI_ARG_CHOICES("split_adjust", "all level"),
  MI_ARG_CPUS, MI_ARGS_END };

const mi_fn_t FNS_EDGER[] = {
  { "edger",       run_edger, ARGS_EDGER },
  { "edger_lrt",   run_lrt,   ARGS_LRT },
  { "edger_exact", run_exact, ARGS_EXACT },
  { NULL, NULL, NULL }
};
