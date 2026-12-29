// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// metagenomeseq() and metagenomeseq_zig() by name (plans/core_call.md, "Family
// B6, as built"). Ported from mieco's own frame around its port of
// metagenomeSeq (MIT, the owner's: mgs_ffm_fit() and mgs_zig_fit(),
// R/metagenomeseq.r). The numbers are metagenomeseq.c's, whose notice is there.

#include "da_model.h"
#include "call.h"
#include "dist.h"
#include "ebayes.h"
#include "metagenomeseq.h"
#include "stats.h"

static double *doubles (size_t n) { return (double *) mi_alloc(n + 1, sizeof(double)); }
static int    *ints    (size_t n) { return (int *)    mi_alloc(n + 1, sizeof(int)); }

// mgs_input(): the table is not normalized, whatever `norm` says of its size factors.
static void read_input (mi_frame_t *f, mi_da_input_t *in) {
  mi_frame_norm(f, NORM_NONE);
  mi_da_input(f, in);
  mi_da_nonneg(f);
}


//======================================================
// metagenomeseq() (mgs_ffm_fit()).
//======================================================
static mi_node *run_ffm (const mi_node *args) {

  static const char *const NORMS = "css tmm rle rle_poscounts gmpr percent";
  static const int         CODES[] = { NORM_CSS, NORM_TMM, NORM_RLE, NORM_RLE_POSCOUNTS, NORM_GMPR, NORM_PERCENT };
  mi_frame_t    f;
  mi_da_input_t in;
  mi_factor_t   g;
  mi_da_rows_t  r;
  mgs_ffm_t     o;
  int           pair[2];
  mi_frame_begin(&f, "metagenomeseq", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  int         k    = mi_da_word(&f, "norm", NORMS, "`norm` must be one of 'css', 'tmm', 'rle', 'rle_poscounts', 'gmpr', or 'percent'.");
  const char *norm = mi_word(NORMS, k);
  int         spos = mi_flag_arg(&f, "shrink_positive"), szer = mi_flag_arg(&f, "shrink_zero");
  read_input(&f, &in);
  mi_da_pair(&f, &in, &g, pair, NULL);

  int          D = in.D, n = in.n, m = 0, size[2] = { 0, 0 }, *use = ints((size_t) n);
  double      *x = doubles((size_t) n);
  const char **ids = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
  for (int i = 0; i < n; i++) {
    int trt = g.code[i] == pair[1];
    use[i] = trt || g.code[i] == pair[0];
    if (!use[i]) continue;
    size[!trt]++;
    ids[m] = in.samples ? in.samples->v.s[i] : NULL;
    x[m++] = trt;
  }
  if (m < 4) mi_input_error("groups", NULL, "metagenomeseq() needs at least 4 samples in the two groups.");

  memset(&o, 0, sizeof(o));
  o.log_fc       = doubles((size_t) D);
  o.se           = doubles((size_t) D);
  o.adj_factor   = doubles((size_t) D);
  o.mean_log     = doubles((size_t) D);
  o.fitln        = doubles(4 * (size_t) D);
  o.fitzero      = doubles(5 * (size_t) D);
  o.n_pos        = ints(2 * (size_t) D);
  o.exclude      = ints((size_t) D);
  o.zero_exclude = ints((size_t) D);
  o.fallback     = ints((size_t) D);
  o.glm_warn     = ints((size_t) D);
  init_n_ptrs(10);
  metagenomeseq_ffm(mi_table_matrix(&f.counts, f.margin), CODES[k], m == n ? NULL : use, x, spos, szer, NULL, f.cpus, &o);
  mi_da_squeeze_warn(o.flags);

  double  *z = doubles((size_t) D), *p = doubles((size_t) D);
  int     *positive = ints((size_t) D);
  mi_node *flag = mi_node_new(mi_result_pool(), MI_T_STRING, (size_t) D);
  for (int j = 0; j < D; j++) {
    z[j]        = o.log_fc[j] / o.se[j];
    p[j]        = 2 * (1 - mi_pnorm(fabs(z[j]), 0, 1, 1, 0));
    positive[j] = o.n_pos[j] + o.n_pos[j + D];
    if (o.fallback[j]) o.adj_factor[j] = NAN;
    flag->v.s[j] = o.fallback[j] ? "fallback" : o.zero_exclude[j] ? "zero_exclude" : mi_isnan(o.se[j]) ? "singular" : NULL;
  }
  mi_da_rows(&r, &in, NULL, 1);
  mi_da_add(&r, "log_fc",     o.log_fc);
  mi_da_add(&r, "se",         o.se);
  mi_da_add(&r, "z",          z);
  mi_da_add(&r, "adj_factor", o.adj_factor);
  mi_da_tests(&r, p, &in);
  mi_node *out = r.df;
  mi_df_add(out, "n_positive", mi_ints(positive, D));
  mi_df_add(out, "flag",       flag);
  mi_df_built(out);

  static const char *const SIDES[] = { "treatment", "reference" }, *const PARTS[] = { "positive", "zero" };
  const double tau[] = { o.tau_pos, o.tau_zero }, smode[] = { o.smode_pos, o.smode_zero };
  const char *const *of = in.samples ? ids : NULL;
#define SET(name, value) mi_set(out, name, value)
  SET("method",       mi_string(f.fn));
  SET("contrast",     mi_da_sides(&g, pair));
  SET("n",            mi_named_ints(size, 2, SIDES));
  SET("norm",         mi_string(norm));
  SET("size_factors", mi_da_named(o.size_factors, m, of));
  SET("norm_factors", mi_da_named(o.norm_factors, m, of));
  SET("tau",          mi_named_dbls(tau, 2, PARTS));
  SET("df_prior",     mi_dbl(o.df_prior));
  SET("s2_prior",     mi_dbl(o.s2_prior));
  SET("smode",        mi_named_dbls(smode, 2, PARTS));
  SET("alpha",        mi_dbl(in.alpha));
  SET("p_adjust",     mi_string(in.p_adjust));
  SET("log_base",     mi_dbl(2.71828182845904523536));
  SET("mean",         mi_da_by_feature(mi_da_nan(o.mean_log, D), &in));
  SET("n_samples",    mi_int(n));
  mi_da_end(&f, out, f.fn, norm);
  return out;
}


//======================================================
// metagenomeseq_zig() (mgs_zig_fit()).
//======================================================
static mi_node *run_zig (const mi_node *args) {

  mi_frame_t    f;
  mi_da_input_t in;
  mi_da_model_t m;
  mi_da_prior_t e;
  mi_da_rows_t  r;
  mgs_zig_t     o;
  double        iters, tol;
  mi_frame_begin(&f, "metagenomeseq_zig", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  mi_lm_term(&f);
  int            css = mi_flag_arg(&f, "css_offset");
  const mi_node *how = mi_frame_value(&f, "df_method");
  int            modified = how->type == MI_T_STRING && how->n == 1 && how->v.s[0] && strcmp(how->v.s[0], "modified") == 0;
  if (!modified && !(how->type == MI_T_STRING && how->n == 1 && how->v.s[0] && strcmp(how->v.s[0], "default") == 0))
    mi_input_error("df_method", NULL, "`df_method` must be 'modified' or 'default'.");
  MI_DA_NUMBER(&f, "max_iters", iters, iters >= 1 && iters == nearbyint(iters) && iters <= INT_MAX, "`max_iters` must be a whole number, 1 or more.");
  MI_DA_NUMBER(&f, "tol", tol, tol >= 0, "`tol` must be a single number, 0 or more.");
  read_input(&f, &in);
  mi_da_formula(&f, 0, &m);
  mi_da_model(&f, &in, f.fn, 1, &m);

  int           n = in.n, D = in.D, P = m.P + css;
  double       *X = doubles((size_t) n * (size_t) P), *nf = NULL;
  int          *asg = ints((size_t) P);
  const char  **cols = (const char **) mi_alloc((size_t) P + 1, sizeof(char *));
  memcpy(X, m.X, (size_t) n * (size_t) m.P * sizeof(double));
  for (int j = 0; j < m.P; j++) { cols[j] = m.columns[j]; asg[j] = m.lm.d.x.assign[j]; }
  if (css) {
    mi_da_factors(&f, &in, NORM_CSS, &nf);
    double *nz = (double *) mi_alloc(2 * (size_t) n + 1, sizeof(double));
    memcpy(nz, nf, (size_t) n * sizeof(double));
    mi_snap(nz, n, 0, nz + n);   // (Factors that are all the same are no covariate, whatever their last bits.)
    for (int i = 0; i < n; i++) X[(size_t) n * (size_t) m.P + (size_t) i] = log2(nz[i] / 1000 + 1);
    cols[m.P] = "scalingFactor";
    asg[m.P]  = MI_NA_INT;
  }
  if (n <= P)
    mi_input_error("formula", NULL, "metagenomeseq_zig() needs more samples than design columns (%d%s).", P, css ? ", with the scaling factor" : "");

  size_t N = (size_t) D * (size_t) P;
  memset(&o, 0, sizeof(o));
  o.coef        = doubles(N);
  o.sdu         = doubles(N);
  o.sigma       = doubles((size_t) D);
  o.df          = doubles((size_t) D);
  o.amean       = doubles((size_t) D);
  o.n_effective = doubles((size_t) D);
  o.nll         = doubles((size_t) D);
  o.active      = ints((size_t) D);
  o.zero_coef   = doubles(2);
  o.lib_size    = doubles((size_t) n);
  init_n_ptrs(10);
  metagenomeseq_zig(mi_table_matrix(&f.counts, f.margin), in.samples ? in.samples->v.s : NULL, X, P, modified, (int) iters, tol, f.cpus, &o);
  for (int j = 0; j < D; j++) o.sigma[j] *= o.sigma[j];
  mi_da_squeeze(D, o.sigma, o.df, NULL, EB_FIT_LEGACY, &e);

  // The coefficients but the intercept's and the scaling factor's.
  int K = 0;
  for (int j = 0; j < m.P; j++) if (j != m.intercept) {
    if (j != K) {
      memmove(o.coef + (size_t) K * (size_t) D, o.coef + (size_t) j * (size_t) D, (size_t) D * sizeof(double));
      memmove(o.sdu  + (size_t) K * (size_t) D, o.sdu  + (size_t) j * (size_t) D, (size_t) D * sizeof(double));
    }
    K++;
  }
  if (!K) mi_input_error("formula", NULL, "`formula` must have at least one term besides the intercept.");
  const char **covs = (const char **) mi_alloc((size_t) K + 1, sizeof(char *));
  for (int j = 0, k = 0; j < m.P; j++) if (j != m.intercept) covs[k++] = cols[j];
  size_t  M = (size_t) D * (size_t) K;
  double *t = doubles(M), *dft = doubles((size_t) D), *p = doubles(M);
  eb_moderated_t(D, K, o.coef, o.sdu, o.df, e.post, e.df, t, dft);
  for (int k = 0; k < K; k++) for (int j = 0; j < D; j++) {
    size_t i = (size_t) k * (size_t) D + (size_t) j;
    p[i]      = 2 * mi_pt(-fabs(t[i]), dft[j], 1, 0);
    o.sdu[i] *= sqrt(e.post[j]);
  }
  mi_da_rows(&r, &in, covs, K);
  mi_da_add(&r, "log2_fc",      o.coef);
  mi_da_add(&r, "se",           o.sdu);
  mi_da_add(&r, "t",            t);
  mi_da_each(&r, "df_total",    dft);
  mi_da_tests(&r, p, &in);
  mi_da_each(&r, "n_effective", o.n_effective);
  mi_node *out = r.df;
  mi_df_built(out);

  static const char *const ZERO[] = { "(Intercept)", "log(lib_size)" };
  int *done = ints((size_t) D);
  for (int j = 0; j < D; j++) done[j] = !o.active[j];
  m.node = mi_matrix(X, n, P, in.samples, mi_strings(cols, P));
  mi_set(m.node, "assign", mi_ints(asg, P));
  mi_da_set_model(&f, out, &m);
  SET("norm_factors", css ? mi_da_by_sample(nf, &in) : NULL);
  SET("lib_size",     mi_da_by_sample(o.lib_size, &in));
  SET("zero_coef",    mi_named_dbls(o.zero_coef, 2, ZERO));
  SET("n_iters",      mi_int(o.n_iters));
  SET("converged",    mi_da_flags(done, &in));
  SET("df_prior",     mi_dbl(e.df));
  SET("s2_prior",     mi_dbl(e.prior[0]));
  SET("s2_post",      mi_da_by_feature(mi_da_nan(e.post, D), &in));
  SET("df_residual",  mi_da_by_feature(mi_da_nan(o.df, D), &in));
  SET("mean",         mi_da_by_feature(mi_da_nan(o.amean, D), &in));
  mi_da_set_last(out, &in, 2);
#undef SET
  mi_da_end(&f, out, f.fn, NULL);
  return out;
}

static const mi_arg_t ARGS_FFM[] = {
  MI_ARG("counts"), MI_ARG("groups"), MI_ARG_NULL("data"), MI_ARG_NULL("contrast"), MI_ARG_INT("margin", 1), MI_ARG_STR("norm", "css"),
  MI_ARG_LGL("shrink_positive", 1), MI_ARG_LGL("shrink_zero", 0), MI_ARG_DBL("alpha", 0.05), MI_ARG_STR("p_adjust", "BH"), MI_ARG_NULL("split"),
  MI_ARG_CHOICES("split_adjust", "all level"), MI_ARG_CPUS, MI_ARGS_END };

static const mi_arg_t ARGS_ZIG[] = {
  MI_ARG("counts"), MI_ARG_NULL("formula"), MI_ARG_NULL("data"), MI_ARG_NULL("groups"), MI_ARG_NULL("term"), MI_ARG_INT("margin", 1),
  MI_ARG_LGL("css_offset", 1), MI_ARG_STR("df_method", "modified"), MI_ARG_INT("max_iters", 10), MI_ARG_DBL("tol", 1e-4), MI_ARG_DBL("alpha", 0.05),
  MI_ARG_STR("p_adjust", "BH"), MI_ARG_NULL("split"), MI_ARG_CHOICES("split_adjust", "all level"), MI_ARG_CPUS, MI_ARGS_END };

const mi_fn_t FNS_METAGENOMESEQ[] = {
  { "metagenomeseq",     run_ffm, ARGS_FFM },
  { "metagenomeseq_zig", run_zig, ARGS_ZIG },
  { NULL, NULL, NULL }
};
