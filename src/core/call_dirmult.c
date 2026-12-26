// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// dirmult_ttest() and dirmult_lm() by name (plans/core_call.md, "Family B10,
// as built"). Ported from mieco's own R code (MIT, the owner's): R/dirmult_ttest.r
// and R/dirmult_lm.r. The numbers are dirmult.c's and dirmult_lm.c's.

#include "da_model.h"
#include "call.h"
#include "call_tables.h"
#include "dirmult.h"
#include "dirmult_lm.h"
#include "dist.h"
#include "linalg.h"
#include "stats.h"

static double *doubles (size_t n) { return (double *) mi_alloc(n + 1, sizeof(double)); }

// The table by sample, in the call's memory.
typedef struct { int *pos, *otu; double *val; } cells_t;

static void read_cells (const mi_frame_t *f, cells_t *c) {
  init_n_ptrs(10);
  const ecomatrix_t *em = mi_table_matrix(&f->counts, f->margin);
  size_t n = (size_t) em->n_samples + 1, m = (size_t) em->nnz;
  c->pos = (int *) mi_alloc(n, sizeof(int));
  c->otu = (int *) mi_alloc(m + 1, sizeof(int));
  c->val = doubles(m);
  memcpy(c->pos, em->pos_vec, n * sizeof(int));
  if (m) {
    memcpy(c->otu, em->otu_vec, m * sizeof(int));
    memcpy(c->val, em->val_vec, m * sizeof(double));
  }
  free_all();
}

// dirmult_input(), for "a Dirichlet-multinomial ..."; and the arguments that both
// functions have, in its order.
typedef struct { mi_da_input_t in; double pc, draws; } input_t;

static void read_seed_pc (mi_frame_t *f, const char *what, input_t *a) {
  static const char *const COUNTS[] = { "counts", NULL }, *const VARS[] = { "groups", "formula", "load", NULL };
  memset(a, 0, sizeof(*a));
  mi_check_arg(f, "counts");
  mi_check_arg(f, "margin");
  mi_na_rule(f, COUNTS, VARS, 0);
  mi_check_arg(f, "cpus");
  mi_check_arg(f, "counts");   // (Those of the samples kept.)
  mi_check_arg(f, "margin");
  mi_check_values(f, MI_V_NUMERIC | MI_V_FINITE | MI_V_NONNEG);
  mi_da_names(f, &a->in);
  if (a->in.D < 2) mi_input_error("counts", NULL, "`counts` must have at least 2 features for a Dirichlet-multinomial %s.", what);
  mi_check_arg(f, "seed");
  MI_DA_NUMBER(f, "pseudocount", a->pc, mi_isfinite(a->pc) && a->pc > 0, "`pseudocount` must be a single positive number.");
}

static double read_scale_sd (const mi_frame_t *f) {
  double sd;
  MI_DA_NUMBER(f, "scale_sd", sd, mi_isfinite(sd) && sd >= 0, "`scale_sd` must be a single non-negative number.");
  return sd;
}

static void read_draws (const mi_frame_t *f, input_t *a) {
  MI_DA_NUMBER(f, "n_draws", a->draws, a->draws >= 1 && a->draws <= INT_MAX && a->draws == nearbyint(a->draws), "`n_draws` must be a single positive integer.");
  (void) mi_at_most(a->draws, "n_draws", 1000000);
}

static mi_node *seed_node (const mi_frame_t *f) { return mi_frame_value(f, "seed")->type == MI_T_INTEGER ? mi_kept(f, "seed") : mi_int(f->seed); }

static mi_node *run_ttest (const mi_node *args) {

  mi_frame_t    f;
  input_t       a;
  mi_variable_t v;
  mi_factor_t   g;
  cells_t       c;
  mi_frame_begin(&f, "dirmult_ttest", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  read_seed_pc(&f, "t-test", &a);
  double sd = read_scale_sd(&f);
  read_draws(&f, &a);
  mi_da_input_t *in = &a.in;
  in->alpha      = mi_da_fraction(&f, "alpha");
  in->conf_level = mi_da_fraction(&f, "conf_level");
  in->p_adjust   = mi_pairwise_method(&f, 1, 1);

  int n = in->n, trt = 0, ref = -1, n_side[3] = { 0, 0, 0 }, *side = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  mi_test_groups(&f, in->samples ? in->samples->v.s : NULL, n, "`counts`", &v);
  mi_groups_read(v.values, "groups", &g);
  mi_contrast_sides(&g, mi_frame_value(&f, "contrast"), &trt, &ref, side);
  for (int i = 0; i < n; i++) n_side[side[i]]++;
  if (n_side[1] < 2 || n_side[2] < 2)
    mi_warning("The %s side of `contrast` has a single sample, so no variance: `t`, the p-values and the intervals are NaN.", n_side[1] < 2 ? "treatment" : "reference");

  size_t          D = (size_t) in->D;
  dirmult_ttest_t out;
  memset(&out, 0, sizeof(out));
  static const char *const NAMES[] = { "t", "log2_fc", "ci_lower", "ci_upper", "pooled_sd", "mean", "effect", "p_value" };
  double **to[] = { &out.t, &out.log2_fc, &out.ci_lower, &out.ci_upper, &out.pooled_sd, &out.mean, &out.effect, &out.p_value };
  for (int k = 0; k < 8; k++) *to[k] = doubles(D);
  out.shift = doubles((size_t) a.draws);
  read_cells(&f, &c);
  // (The shift is drawn for the earlier group against the later one, so that
  // reversing a pair mirrors the results.)
  dirmult_ttest(n, in->D, c.pos, c.otu, c.val, side, a.pc, (int) a.draws, (1 + in->conf_level) / 2, ref >= 0 && ref < trt ? sd * -1 : sd, f.seed, NULL, f.cpus, &out);

  double  *q = doubles(D);
  mi_node *x = mi_df_new(in->D), *reject = mi_node_new(mi_result_pool(), MI_T_LOGICAL, D);
  mi_p_adjust(out.p_value, in->D, mi_p_adjust_method(in->p_adjust), 0, q, doubles(mi_p_adjust_wlen(in->D)));
  for (size_t j = 0; j < D; j++) {
    double lo = out.ci_lower[j], hi = out.ci_upper[j];
    reject->v.i[j] = !mi_isnan(q[j]) && q[j] <= in->alpha && ((lo > 0 && hi > 0) || (lo < 0 && hi < 0));
  }
  mi_df_add(x, "feature", mi_strings(in->features, in->D));
  for (int k = 0; k < 8; k++) mi_df_add(x, NAMES[k], mi_da_named(*to[k], in->D, NULL));
  mi_df_add(x, "p_adjusted", mi_da_named(q, in->D, NULL));
  mi_df_add(x, "reject", reject);
  mi_df_built(x);

  static const char *const SIDES[] = { "treatment", "reference", NULL };
  const char *const two[] = { g.levels[trt], ref < 0 ? NULL : g.levels[ref] };
#define SET(name, value) mi_set(x, name, value)
  SET("method",      mi_string(f.fn));
  SET("contrast",    mi_strings(two, 2));
  mi_set(mi_node_attr(x, "contrast"), "names", mi_words(SIDES));
  SET("n",           mi_named_ints(n_side + 1, 2, SIDES));
  SET("n_draws",     mi_int((int) a.draws));
  SET("pseudocount", mi_dbl(a.pc));
  SET("scale_sd",    mi_dbl(sd));
  SET("alpha",       mi_dbl(in->alpha));
  SET("conf_level",  mi_dbl(in->conf_level));
  SET("p_adjust",    mi_string(in->p_adjust));
  SET("seed",        seed_node(&f));
  SET("log_base",    mi_dbl(2));
  SET("n_samples",   mi_int(n));
  mi_da_end(&f, x, f.fn, NULL);
  return x;
}


//======================================================
// dirmult_lm()
//======================================================

// match.arg(tolower(x[[1]]), words): which of them, or the error `msg`.
static int first_word (const mi_frame_t *f, const char *arg, const char *words, const char *msg) {
  const mi_node *x = mi_frame_value(f, arg);
  int hit = -1, hits = 0;
  if (x->type == MI_T_STRING && x->n && !mi_any_missing(x) && *x->v.s[0])
    for (int k = 0; mi_word(words, k); k++) if (mi_starts(x->v.s[0], mi_word(words, k))) {
      hits++;
      if (hit < 0 || strlen(mi_word(words, k)) == strlen(x->v.s[0])) hit = k;
      if (strlen(mi_word(words, k)) == strlen(x->v.s[0])) return k;
    }
  if (hits != 1) mi_input_error(arg, NULL, "%s", msg);
  return hit;
}

static mi_node *run_lm (const mi_node *args) {

  static const char *const SE[] = { "hc3", "hc0", "classical" }, *const SCALES[] = { "clr", "tss", "load" };
  mi_frame_t        f;
  input_t           a;
  mi_da_model_t     m;
  cells_t           c;
  mi_da_rows_t      r;
  dirmult_lm_args_t k;
  dirmult_lm_t      out;
  mi_frame_begin(&f, "dirmult_lm", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  mi_lm_term(&f);
  read_seed_pc(&f, "linear model", &a);
  read_draws(&f, &a);
  mi_da_input_t *in = &a.in;
  in->alpha    = mi_da_fraction(&f, "alpha");
  in->p_adjust = mi_pairwise_method(&f, 1, 1);
  int se = first_word(&f, "se_type", "hc3 hc0 classical", "`se_type` must be 'hc3', 'hc0', or 'classical'.");

  mi_da_formula(&f, 1, &m);
  mi_da_model(&f, in, "dirmult_lm()", 0, &m);
  int    n = in->n, P = m.P;
  size_t D = (size_t) in->D, N = D * (size_t) P;
  if (mi_da_rank(m.X, n, P) < P)
    mi_input_error("formula", NULL, "The design is rank deficient: some of its columns are combinations of others, so their coefficients are not unique. "
                   "Remove the redundant terms from `formula`.");
  memset(&k, 0, sizeof(k));
  k.groups = mi_da_random(&m, NULL);
  if (k.groups) {
    if (mi_given(&f, "se_type") && se != 2)
      mi_input_error("se_type", NULL, "`se_type = \"%s\"`: with a random intercept, the standard errors are the mixed model's (REML), not "
                     "heteroskedasticity-consistent ones.", SE[se]);
    se = 2;
  }

  // The scale model.
  const mi_node *load = mi_frame_value(&f, "load"), *lsd = mi_frame_value(&f, "load_sd");
  double         sd = MI_NA_REAL, *mu = NULL, *err = NULL;
  int            scale = 2;
  if (load->type != MI_T_NULL) {
    if (mi_given(&f, "scale_model") || mi_given(&f, "scale_sd"))
      mi_input_error(NULL, NULL, "With `load`, the scale model is the measured load and its error (`load_sd`): give `scale_model` and `scale_sd` only without `load`.");
    if (lsd->type == MI_T_NULL)
      mi_input_error("load_sd", NULL, "`load_sd` is required with `load`: the standard deviation of each log2 load's error, one value or one per sample.");
    const double *x = mi_load_read(&f);
    mu  = doubles((size_t) n);
    err = doubles((size_t) n);
    for (int i = 0; i < n; i++) mu[i] = log2(x[i]);
    if (lsd->type == MI_T_STRING || lsd->n != 1) lsd = mi_sample_values(&f, "load_sd", in->samples ? in->samples->v.s : NULL, n, "`counts`");
    int ok = mi_is_numeric(lsd) && lsd->n > 0;
    x = ok ? mi_doubles(lsd) : NULL;
    for (size_t i = 0; ok && i < lsd->n; i++) ok = mi_isfinite(x[i]) && x[i] >= 0;
    if (!ok) mi_input_error("load_sd", NULL, "`load_sd` must be non-negative numbers: one, or one per sample.");
    for (int i = 0; i < n; i++) err[i] = x[(size_t) i % lsd->n];
  }
  else {
    if (lsd->type != MI_T_NULL) mi_input_error("load_sd", NULL, "`load_sd` is only for `load`, which is not given.");
    scale = first_word(&f, "scale_model", "clr tss", "`scale_model` must be 'clr' or 'tss'.");
    sd    = read_scale_sd(&f);
  }
  if (se == 0) {   // The leverages.
    la_qr_t q;
    double *Q = doubles((size_t) n * (size_t) P), *h = doubles((size_t) n);
    int     one = 0;
    la_qr_new(&q, m.X, n, P, 1e-7);
    la_qr_q(&q, q.rank, Q);
    for (size_t i = 0; i < (size_t) n * (size_t) q.rank; i++) Q[i] *= Q[i];
    mi_row_sums(Q, (size_t) n, (size_t) q.rank, 0, 0, h);
    for (int i = 0; i < n; i++) one |= 1 - h[i] <= 1e-10;
    if (one)
      mi_warning("A sample has leverage 1 (such as the only sample of a group), so the HC3 standard errors are undefined: they and the p-values are NaN. "
                 "Use `se_type = \"classical\"`.");
  }

  read_cells(&f, &c);
  k.n = n;       k.D = in->D;       k.pos = c.pos;  k.otu = c.otu;  k.val = c.val;
  k.pc = a.pc;   k.n_draws = (int) a.draws;         k.X = m.X;      k.P = P;
  k.se_type = 2 - se;               k.mode = scale; k.gam = scale < 2 ? sd : 0;
  k.mu = mu;     k.lsd = err;       k.seed = f.seed;
  k.padj = mi_p_adjust_method(in->p_adjust);
  memset(&out, 0, sizeof(out));
  static const char *const NAMES[] = { "estimate", "se", "dof", "p_value", "p_adjusted" };
  double **to[] = { &out.estimate, &out.se, &out.df, &out.p_value, &out.p_adjusted };
  for (int j = 0; j < 5; j++) *to[j] = doubles(N);
  out.resid_sd = doubles(D);
  out.mean     = doubles(D);
  dirmult_lm(&k, f.cpus, &out);

  mi_da_rows(&r, in, m.columns, P);
  mi_node *x = r.df, *reject = mi_node_new(mi_result_pool(), MI_T_LOGICAL, N);
  for (int j = 0; j < 5; j++) mi_df_add(x, NAMES[j], mi_dbls(*to[j], (int) N));   // (By feature already.)
  for (size_t i = 0; i < N; i++) reject->v.i[i] = !mi_isnan(out.p_adjusted[i]) && out.p_adjusted[i] <= in->alpha;
  mi_df_add(x, "reject", reject);
  mi_df_built(x);
  mi_da_set_model(&f, x, &m);
  SET("random",      k.groups ? mi_string(m.lm.rnd.group) : NULL);
  SET("scale_model", mi_string(SCALES[scale]));
  SET("scale_sd",    mi_dbl(sd));
  SET("load_sd",     err ? mi_da_named(err, n, NULL) : NULL);
  SET("se_type",     mi_string(SE[se]));
  SET("n_draws",     mi_int(k.n_draws));
  SET("pseudocount", mi_dbl(a.pc));
  SET("alpha",       mi_dbl(in->alpha));
  SET("p_adjust",    mi_string(in->p_adjust));
  SET("seed",        seed_node(&f));
  SET("log_base",    mi_dbl(2));
  SET("mean",        mi_da_by_feature(out.mean, in));
  SET("resid_sd",    mi_da_by_feature(mi_da_nan(out.resid_sd, in->D), in));
  SET("n_samples",   mi_int(n));
#undef SET
  mi_da_end(&f, x, f.fn, NULL);
  return x;
}

static const mi_arg_t ARGS_TTEST[] = {
  MI_ARG("counts"), MI_ARG("groups"), MI_ARG_NULL("data"), MI_ARG_NULL("contrast"), MI_ARG_INT("margin", 1), MI_ARG_DBL("pseudocount", 0.5),
  MI_ARG_DBL("scale_sd", 0), MI_ARG_INT("n_draws", 128), MI_ARG_DBL("alpha", 0.05), MI_ARG_DBL("conf_level", 0.95), MI_ARG_STR("p_adjust", "BH"),
  MI_ARG_INT("seed", 0), MI_ARG_NULL("split"), MI_ARG_CHOICES("split_adjust", "all level"), MI_ARG_CPUS, MI_ARGS_END };

static const mi_arg_t ARGS_LM[] = {
  MI_ARG("counts"), MI_ARG_NULL("formula"), MI_ARG_NULL("data"), MI_ARG_NULL("groups"), MI_ARG_NULL("term"), MI_ARG_INT("margin", 1),
  MI_ARG_DBL("pseudocount", 0.5), MI_ARG_CHOICES("scale_model", "clr tss"), MI_ARG_DBL("scale_sd", 0.5), MI_ARG_NULL("load"), MI_ARG_NULL("load_sd"),
  MI_ARG_INT("n_draws", 1000), MI_ARG_CHOICES("se_type", "hc3 hc0 classical"), MI_ARG_DBL("alpha", 0.05), MI_ARG_STR("p_adjust", "BH"),
  MI_ARG_INT("seed", 0), MI_ARG_NULL("split"), MI_ARG_CHOICES("split_adjust", "all level"), MI_ARG_CPUS, MI_ARGS_END };

const mi_fn_t FNS_DIRMULT[] = {
  { "dirmult_ttest", run_ttest, ARGS_TTEST },
  { "dirmult_lm",    run_lm,    ARGS_LM },
  { NULL, NULL, NULL }
};
