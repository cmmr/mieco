// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// corncob() by name (plans/core_call.md, "Family B6, as built"). Ported from
// mieco's own R code (MIT, the owner's): corncob_fit(), R/corncob.r. The
// numbers are corncob.c's and corncob_separated.c's.

#include "da_model.h"
#include "call.h"
#include "call_tables.h"
#include "corncob.h"
#include "da_tests.h"
#include "deseq2.h"
#include "dist.h"

static double *doubles (size_t n) { return (double *) mi_alloc(n + 1, sizeof(double)); }
static int    *ints    (size_t n) { return (int *)    mi_alloc(n + 1, sizeof(int)); }

static void one_design (mi_frame_t *f, const mi_da_input_t *in, const char *arg, mi_da_model_t *m) {
  mi_da_formula(f, 0, m);
  mi_da_model(f, in, "corncob", 0, m);
  mi_da_full_rank(m, arg);
}

static int intercept (const char *column) { return strcmp(column, "(Intercept)") == 0; }

static mi_node *run_corncob (const mi_node *args) {

  static const char *const COUNTS[] = { "counts", NULL }, *const VARS[] = { "groups", "formula", "phi_formula", NULL };
  mi_frame_t    f;
  mi_da_input_t in;
  mi_da_model_t m, own;
  mi_frame_begin(&f, "corncob", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  mi_lm_term(&f);
  memset(&in, 0, sizeof(in));
  mi_check_arg(&f, "counts");
  mi_check_arg(&f, "margin");
  mi_na_rule(&f, COUNTS, VARS, 0);
  mi_check_arg(&f, "cpus");
  mi_check_arg(&f, "seed");
  mi_check_arg(&f, "counts");   // (Those of the samples kept.)
  mi_check_arg(&f, "margin");
  mi_check_values(&f, MI_V_NUMERIC | MI_V_FINITE | MI_V_NONNEG);
  const mi_node *x = f.counts.values;
  for (size_t k = 0; k < x->n; k++) if (x->type == MI_T_DOUBLE && x->v.d[k] != nearbyint(x->v.d[k]))
    mi_input_error("counts", NULL, "corncob models counts: `counts` must be whole numbers (not proportions or normalized values).");
  mi_da_names(&f, &in);
  int    D = in.D, n = in.n, lrt = mi_flag_arg(&f, "lrt"), variability = mi_flag_arg(&f, "variability");
  double ctl[2], draws;
  MI_DA_NUMBER(&f, "alpha", in.alpha, in.alpha > 0 && in.alpha < 1, "`alpha` must be a single number strictly between 0 and 1.");
  in.p_adjust = mi_pairwise_method(&f, 1, 1);
#define WHOLE(arg, v, lo) MI_DA_NUMBER(&f, arg, v, mi_isfinite(v) && v >= lo && v == nearbyint(v) && v <= INT_MAX, "`" arg "` must be a single whole number of at least " #lo ".")
  WHOLE("n_draws", draws, 0);
  WHOLE("max_iters", ctl[0], 1);
#undef WHOLE
  MI_DA_NUMBER(&f, "tol", ctl[1], mi_isfinite(ctl[1]) && ctl[1] > 0, "`tol` must be a single positive number.");
  int n_draws = (int) draws;

  da_table_t   tab;
  double      *depth = doubles((size_t) n);
  const char **none  = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
  int          n_none = 0;
  init_n_ptrs(10);
  da_table_set(mi_table_matrix(&f.counts, f.margin), NORM_NONE, 0, f.cpus, &tab);
  free_all();
  deseq2_sample_totals(&tab, depth);
  for (int i = 0; i < n; i++) if (depth[i] == 0) none[n_none++] = in.samples ? in.samples->v.s[i] : mi_text("%d", i + 1);
  if (n_none)
    mi_input_error("counts", NULL, "Every sample needs counts, its total being what each count is out of: %s %s none.", mi_name_list(none, n_none), n_none == 1 ? "has" : "have");


  //--------------------------------------------------------
  // The designs, of the abundance and of its variability.
  //--------------------------------------------------------
  const mi_node *phi = mi_frame_value(&f, "phi_formula");
  mi_frame_t     g   = f;
  mi_da_input_t  bare = in;
  mi_da_formula(&f, 1, &m);
  mi_frame_replace(&g, "formula", phi);
  mi_frame_replace(&g, "groups",  mi_node_null(NULL));
  if (!m.lm.rnd.found) mi_da_formula(&g, 1, &own);
  if (m.lm.rnd.found || own.lm.rnd.found) mi_input_error("formula", NULL, "corncob() fits fixed effects only: its formulas must not have `(1 | ...)`.");
  one_design(&f, &in, "formula", &m);
  if (phi->type == MI_T_NULL) own = m;
  else {
    bare.samples = NULL;
    mi_frame_replace(&g, "data", m.lm.data);
    one_design(&g, &bare, "phi_formula", &own);
  }
  int p = m.P, q = own.P, T = 0, A = 0, R = 0, any_phi = 0;
  if (n <= p + q) mi_input_error("formula", NULL, "corncob needs more samples than the two designs have columns: %d samples, %d columns.", n, p + q);

  // The tests: each abundance coefficient, then each variability one; and the
  // rows, by the columns' names.
  int         *test = ints(2 * (size_t) (p + q)), *row = ints((size_t) (p + q));
  const char **covs = (const char **) mi_alloc((size_t) (p + q) + 1, sizeof(char *));
  for (int k = 0; k < p + q; k++) {
    const char *nm = k < p ? m.columns[k] : own.columns[k - p];
    int         r  = 0;
    if (intercept(nm)) continue;
    any_phi |= k >= p;
    if (k >= p && !variability) continue;
    while (r < R && strcmp(covs[r], nm) != 0) r++;
    if (r == R) covs[R++] = nm;
    row[T] = r;
    test[T++] = k;
    A += k < p;
  }
  if (!T) mi_input_error("formula", NULL, "`formula` must have at least one term besides the intercept.");
  if (variability && !any_phi)
    mi_input_error("phi_formula", NULL, "There is nothing to test in the model of variability: it has no term besides the intercept. Give `phi_formula` a term, "
                   "leave it out to use the abundance model, or turn off `variability`.");
  int *tests = ints(2 * (size_t) T);
  for (int t = 0; t < T; t++) { tests[t] = test[t] >= p; tests[T + t] = test[t] >= p ? test[t] - p : test[t]; }


  //--------------------------------------------------------
  // The fits, but of features that are zero everywhere, or
  // separated.
  //--------------------------------------------------------
  enum { FITTED, ZERO, SEPARATED, DIVERGED, BINOMIAL };
  int    *scan = ints((size_t) D), *skip = ints((size_t) D), *state = ints((size_t) D);
  double *w = doubles((size_t) n);
  corncob_scan(&tab, depth, m.X, p, own.X, q, f.cpus, scan);
  for (int j = 0; j < D; j++) {
    state[j] = scan[j] < 0 ? ZERO : FITTED;
    if (scan[j] > 0) {
      da_table_column(&tab, j, w);
      if (((scan[j] & 1) && corncob_separated(w, depth, m.X, n, p, 0)) || ((scan[j] & 2) && corncob_separated(w, depth, own.X, n, q, 1))) state[j] = SEPARATED;
    }
    skip[j] = state[j] != FITTED;
  }
  size_t        N = (size_t) D * (size_t) T, C = (size_t) D * (size_t) (p + q);
  corncob_fit_t o;
  memset(&o, 0, sizeof(o));
  o.coef       = doubles(C);
  o.se         = doubles(C);
  o.loglik     = doubles((size_t) D);
  o.converged  = ints((size_t) D);
  o.iters      = ints((size_t) D);
  o.stat       = doubles(N);
  o.converged0 = ints(N);
  if (n_draws) { o.n_ge = doubles(N); o.n_ok = doubles(N); }
  corncob_fit(&tab, depth, m.X, p, own.X, q, skip, T, tests, lrt, ctl, n_draws, f.seed, f.cpus, &o);

  static const char *const REASONS[] = { NULL, "zero", "separated", "not converged", "no over-dispersion" };
  double  *pval = doubles(N), *padj = doubles(N);
  mi_node *reason = mi_node_new(mi_result_pool(), MI_T_STRING, (size_t) D * (size_t) R);
  for (int j = 0; j < D; j++) {
    if (state[j] == FITTED && o.converged[j] != 1) state[j] = DIVERGED;
    int bad = state[j] != FITTED;
    for (int t = 0; t < T; t++) {
      size_t i = (size_t) t * (size_t) D + (size_t) j;
      if (bad) o.stat[i] = MI_NA_REAL;
      double z  = o.stat[i];
      int    ok = !bad && !mi_isnan(z) && (!(lrt || n_draws) || o.converged0[i] == 1) && (!n_draws || o.n_ok[i] > 0);
      pval[i] = !ok ? MI_NA_REAL : n_draws ? (o.n_ge[i] + 1) / (o.n_ok[i] + 1) : lrt ? mi_pchisq(z, 1, 0, 0) : 2 * mi_pnorm(-fabs(z), 0, 1, 1, 0);
      // (A test whose null fit failed: the feature has estimates, but no test.)
      // Or in the model of variability, it has none: logit(phi) has no finite coefficient.
      if (mi_isnan(pval[i]) && !bad && state[j] != DIVERGED)
        state[j] = tests[t] && o.converged[j] == 1 && mi_isnan(o.se[(size_t) test[t] * (size_t) D + (size_t) j]) && (!(lrt || n_draws) || o.converged0[i] == 1) ? BINOMIAL : DIVERGED;
    }
    for (int k = 0; k < p + q; k++) if (bad || mi_isnan(o.coef[(size_t) k * (size_t) D + (size_t) j]))
      o.coef[(size_t) k * (size_t) D + (size_t) j] = o.se[(size_t) k * (size_t) D + (size_t) j] = MI_NA_REAL;
    for (int r = 0; r < R; r++) reason->v.s[(size_t) j * (size_t) R + (size_t) r] = REASONS[state[j]];
  }
  mi_adjust_runs(pval, T, D, D, 1, in.p_adjust, padj);


  //--------------------------------------------------------
  // The table: a row per feature and covariate.
  //--------------------------------------------------------
  static const char *const COLUMNS[2][5] = { { "estimate", "se", "statistic", "p_value", "p_adjusted" },
                                             { "phi_estimate", "phi_se", "phi_statistic", "phi_p_value", "phi_p_adjusted" } };
  mi_da_rows_t r;
  mi_da_rows(&r, &in, covs, R);
  for (int phis = 0; phis <= variability; phis++) {
    double  *cell = NULL;
    mi_node *reject = mi_node_new(mi_result_pool(), MI_T_LOGICAL, (size_t) D * (size_t) R);
    for (int c = 0; c < 5; c++) {
      const double *from[] = { o.coef, o.se, o.stat, pval, padj };
      cell = doubles((size_t) D * (size_t) R);
      for (size_t i = 0; i < (size_t) D * (size_t) R; i++) cell[i] = MI_NA_REAL;
      for (int t = phis ? A : 0; t < (phis ? T : A); t++)
        memcpy(cell + (size_t) row[t] * (size_t) D, from[c] + (size_t) (c < 2 ? test[t] : t) * (size_t) D, (size_t) D * sizeof(double));
      mi_da_add_as(&r, COLUMNS[phis][c], cell);
    }
    for (int j = 0, i = 0; j < D; j++) for (int k = 0; k < R; k++) reject->v.i[i++] = cell[(size_t) k * (size_t) D + (size_t) j] < in.alpha;
    mi_df_add(r.df, phis ? "phi_reject" : "reject", reject);
  }
  mi_node *out = r.df;
  mi_df_add(out, "reason", reason);

  double  *lch = doubles((size_t) D), *mean = doubles((size_t) D);
  int     *done = ints((size_t) D);
  mi_node *features = mi_strings(in.features, D);
  corncob_summary(&tab, depth, lch, mean);
  for (int j = 0; j < D; j++) {
    done[j] = o.converged[j] == 1;
    lch[j]  = !done[j] ? MI_NA_REAL : o.loglik[j] + lch[j];   // (Of a fit that ended nowhere: of nothing.)
    mean[j] = mean[j] > 0 ? log10(mean[j]) : NAN;
  }
  const mi_node *seed = mi_frame_value(&f, "seed");
#define SET(name, value) mi_set(out, name, value)
  SET("method",      mi_string(f.fn));
  SET("formula",     mi_lm_formula_node(&m.lm));
  SET("phi_formula", mi_lm_formula_node(&own.lm));
  SET("term",        m.lm.groups ? mi_string(m.lm.groups) : NULL);
  SET("design",      m.node);
  SET("phi_design",  own.node);
  SET("test",        mi_string(lrt ? "lrt" : "wald"));
  SET("variability", mi_kept(&f, "variability"));
  SET("n_draws",     mi_int(n_draws));
  SET("seed",        seed->type == MI_T_INTEGER ? mi_kept(&f, "seed") : mi_int(f.seed));
  SET("alpha",       mi_dbl(in.alpha));
  SET("p_adjust",    mi_string(in.p_adjust));
  SET("log_base",    mi_dbl(MI_NA_REAL));
  SET("depth",       mi_da_by_sample(depth, &in));
  SET("loglik",      mi_da_by_feature(lch, &in));
  SET("converged",   mi_da_flags(done, &in));
  SET("coef_phi",    mi_matrix(o.coef + (size_t) p * (size_t) D, D, q, features, mi_strings(own.columns, q)));
  SET("se_phi",      mi_matrix(o.se   + (size_t) p * (size_t) D, D, q, features, mi_strings(own.columns, q)));
  SET("mean",        mi_da_by_feature(mean, &in));
  if (n_draws) {
    const char **of = (const char **) mi_alloc((size_t) T + 1, sizeof(char *));
    for (int t = 0; t < T; t++) of[t] = mi_text("%s%s", t < A ? "" : "phi:", covs[row[t]]);
    SET("n_draws_used", mi_matrix(o.n_ok, D, T, features, mi_strings(of, T)));
  }
  SET("n_samples",   mi_int(n));
#undef SET
  mi_da_end(&f, out, f.fn, NULL);
  return out;
}

static const mi_arg_t ARGS_CORNCOB[] = {
  MI_ARG("counts"), MI_ARG_NULL("formula"), MI_ARG_NULL("data"), MI_ARG_NULL("groups"), MI_ARG_NULL("term"), MI_ARG_NULL("phi_formula"),
  MI_ARG_LGL("lrt", 0), MI_ARG_LGL("variability", 0), MI_ARG_INT("n_draws", 0), MI_ARG_INT("margin", 1), MI_ARG_DBL("alpha", 0.05),
  MI_ARG_STR("p_adjust", "BH"), MI_ARG_INT("max_iters", 100), MI_ARG_DBL("tol", 1e-10), MI_ARG_INT("seed", 0), MI_ARG_NULL("split"),
  MI_ARG_CHOICES("split_adjust", "all level"), MI_ARG_CPUS, MI_ARGS_END };

const mi_fn_t FNS_CORNCOB[] = {
  { "corncob", run_corncob, ARGS_CORNCOB },
  { NULL, NULL, NULL }
};
