// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The two-group tests of features by name (plans/core_call.md). Ported from
// mieco's own R code (MIT, the owner's): da_wilcoxon(), da_ttest(),
// da_input() and da_two_sample(), R/da_tests.r. The numbers are two_sample.c's
// and the kernels'.

#include "frame_data.h"
#include "call.h"
#include "two_sample.h"
#include "da_tests.h"

static const char *const BASE[] = { "data.frame", NULL };


//======================================================
// da_input(): the arguments that the tests of features
// share, checked in its order.
//======================================================
typedef struct {
  int            D, n;
  const char   **features;   // Their names, or numbers.
  const mi_node *samples;    // Their names, or NULL.
  double         alpha;
  double         conf_level; // NaN for a function without it.
  const char    *p_adjust;
} da_input_t;

// One of the norms that these tests take: every one but 'chisq'.
static int one_norm (const mi_node *x) {
  static const char *const NORMS[] = { "none", "percent", "chord", "hellinger", "binary", "clr", "rclr", "log",
                                       "css", "tmm", "rle", "rle_poscounts", "gmpr" };
  if (!x || x->type != MI_T_STRING || x->n != 1 || !x->v.s[0] || !*x->v.s[0]) return 0;
  char *s = (char *) mi_text("%s", x->v.s[0]);
  int   hits = 0;
  for (char *c = s; *c; c++) if (*c >= 'A' && *c <= 'Z') *c = (char) (*c - 'A' + 'a');
  for (size_t k = 0; k < sizeof(NORMS) / sizeof(NORMS[0]); k++) {
    if (strcmp(NORMS[k], s) == 0) return 1;
    hits += strncmp(NORMS[k], s, strlen(s)) == 0;
  }
  return hits == 1;
}

static double level (const mi_frame_t *f, const char *arg) {
  double v;
  if (!mi_one_number(mi_frame_value(f, arg), &v) || !(v > 0 && v < 1))
    mi_input_error(arg, NULL, "`%s` must be a single number strictly between 0 and 1.", arg);
  return v;
}

static void read_input (mi_frame_t *f, da_input_t *in) {

  static const char *const COUNTS[] = { "counts", NULL }, *const VARS[] = { "groups", "formula", "strata", "subjects", "subgroups", "load", NULL };
  mi_check_arg(f, "counts");
  mi_check_arg(f, "margin");
  mi_na_rule(f, COUNTS, VARS, 0);
  mi_check_arg(f, "cpus");
  mi_check_arg(f, "counts");   // (Those of the samples kept.)
  mi_check_arg(f, "margin");

  if (!one_norm(mi_frame_value(f, "norm")))
    mi_input_error("norm", NULL, "`norm` must be one of 'clr', 'log', 'rclr', 'percent', 'chord', 'hellinger', 'binary', 'css', 'tmm', 'rle', "
                   "'rle_poscounts', 'gmpr', or 'none'.");
  mi_assert_numeric_counts(f);
  const mi_node *x = f->counts.values;
  int finite = 1, negative = 0;
  for (size_t k = 0; k < x->n; k++) {
    if (x->type == MI_T_DOUBLE) { finite &= mi_isfinite(x->v.d[k]); negative |= x->v.d[k] < 0; }
    else                        { finite &= x->v.i[k] != MI_NA_INT; negative |= x->v.i[k] < 0; }
  }
  if (!finite) mi_input_error("counts", NULL, "`counts` must not contain NA, NaN, or infinite values.");
  if (negative && mi_norm_starting(mi_frame_value(f, "norm")) != NORM_NONE)
    mi_input_error("counts", NULL, "`counts` must not contain negative values (except with norm = 'none').");
  mi_check_arg(f, "norm");
  mi_check_arg(f, "pseudocount");

  in->alpha      = level(f, "alpha");
  in->conf_level = mi_frame_value(f, "conf_level") ? level(f, "conf_level") : NAN;
  in->p_adjust   = mi_pairwise_method(f, 1, 1);

  in->D = f->margin == 1 ? f->counts.n_cols : f->counts.n_rows;
  in->n = f->margin == 1 ? f->counts.n_rows : f->counts.n_cols;
  in->samples = mi_table_names(&f->counts, f->margin);
  const mi_node *features = mi_table_names(&f->counts, 3 - f->margin);
  in->features = (const char **) mi_alloc((size_t) in->D + 1, sizeof(char *));
  for (int j = 0; j < in->D; j++) in->features[j] = features ? features->v.s[j] : mi_text("%d", j + 1);
}

// da_source(): the normalized table, by feature. (Its own errors, of a norm
// that some sample can't have, come after those of the arguments.)
static void read_source (const mi_frame_t *f, const da_input_t *in, ysrc_t *src) {
  memset(src, 0, sizeof(*src));
  init_n_ptrs(10);
  da_table_set(mi_table_matrix(&f->counts, f->margin), f->norm, f->pseudocount, f->cpus, &src->tab);
  free_all();
  src->n = in->n;
  src->m = in->D;
}


//======================================================
// da_wilcoxon() and da_ttest() (da_two_sample()).
//======================================================
static mi_node *two_sample (mi_frame_t *f, int ttest) {

  da_input_t in;
  int        method, var_equal = 0, mode;
  mi_zeros_arg(f);
  mode = mi_two_sample_mode(f, &method);
  read_input(f, &in);

  const mi_node *probs = mi_frame_value(f, "gfc_probs");
  if (ttest) {
    var_equal = mi_flag_arg(f, "var_equal");
    if (mode == MI_PAIRED && var_equal)
      mi_input_error("var_equal", NULL, "`var_equal` is for two independent groups: a paired t-test has one variance, of the differences.");
  }
  else {
    const double *p  = mi_is_numeric(probs) ? mi_doubles(probs) : NULL;
    int           ok = p && probs->n > 0;
    for (size_t k = 0; ok && k < probs->n; k++) ok = p[k] >= 0 && p[k] <= 1;
    if (!ok) mi_input_error("gfc_probs", NULL, "`gfc_probs` must be a vector of probabilities, from 0 to 1.");
  }

  // The groups, and each sample's side.
  int n = in.n, m = in.D, trt = 0, ref = -1, n1 = 0, n2 = 0;
  const char *const *samples = in.samples ? in.samples->v.s : NULL;
  int *side = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  mi_variable_t v;
  mi_factor_t   g, extra;
  mi_test_groups(f, samples, n, "`counts`", &v);
  mi_groups_read(v.values, "groups", &g);
  mi_contrast_sides(&g, mi_frame_value(f, "contrast"), &trt, &ref, side);
  for (int i = 0; i < n; i++) { n1 += side[i] == 1; n2 += side[i] == 2; }
  const char *g1 = g.levels[trt], *g2 = ref < 0 ? NULL : g.levels[ref];

  if (ttest && mode == MI_UNPAIRED && !var_equal && (n1 < 2 || n2 < 2))
    mi_warning("The %s side of `contrast` has a single sample, so no variance: `t`, the p-values and the intervals are NaN.", n1 < 2 ? "treatment" : "reference");

  ysrc_t          src;
  mi_two_sample_t r;
  if (mode == MI_PAIRED) {
    int *i1 = (int *) mi_alloc((size_t) n + 1, sizeof(int)), *i2 = (int *) mi_alloc((size_t) n + 1, sizeof(int));
    mi_factor_read(mi_sample_values(f, "subjects", samples, n, "`counts`"), "subjects", &extra);
    n1 = n2 = mi_paired_index(side, &extra, g1, g2, i1, i2);
    read_source(f, &in, &src);
    if (ttest) mi_t_paired(&src, i1, i2, n1, in.conf_level, f->cpus, &r);
    else       mi_rank_paired(&src, NULL, i1, i2, n1, mi_doubles(probs), (int) probs->n, 0.95, f->cpus, &r);
  }
  else {
    if (mode == MI_STRATA) {
      mi_factor_read(mi_sample_values(f, "strata", samples, n, "`counts`"), "strata", &extra);
      mi_strata_check(side, &extra, g1, g2);
    }
    read_source(f, &in, &src);
    if (mode == MI_STRATA) mi_rank_strata(&src, side, extra.code, method, f->cpus, &r);
    else if (ttest) mi_t_unpaired(&src.tab, side, var_equal, in.conf_level, f->cpus, &r);
    else            mi_rank_unpaired(&src.tab, NULL, side, 0.95, f->cpus, &r);
    if (!ttest) da_gfc(&src, side, mi_doubles(probs), (int) probs->n, f->cpus, r.gfc);
  }

  // da_adjust()
  int     *family = (int *) mi_alloc((size_t) m + 1, sizeof(int));
  double  *q      = (double *) mi_alloc((size_t) m + 1, sizeof(double));
  mi_node *reject = mi_node_new(mi_result_pool(), MI_T_LOGICAL, (size_t) m);
  memset(family, 0, ((size_t) m + 1) * sizeof(int));
  mi_adjust_by(r.p_value, family, m, in.p_adjust, q);
  for (int j = 0; j < m; j++) reject->v.i[j] = !mi_isnan(q[j]) && q[j] <= in.alpha;

  mi_node *out = mi_df_new(m);
#define COL(name, field) mi_df_add(out, name, mi_dbls(r.field, m))
  mi_df_add(out, "feature", mi_strings(in.features, m));
  if (ttest) {
    COL("diff", diff); COL("ci_lower", ci_lower); COL("ci_upper", ci_upper); COL("t", stat); COL("dof", dof);
    COL(mode == MI_PAIRED ? "sd_diff" : "pooled_sd", sd);
  }
  else {
    COL(mode == MI_PAIRED ? "v" : "w", w);
    if (mode == MI_STRATA) COL("z", stat);
    if (mode != MI_PAIRED) COL("auc", auc);
    COL("median_diff", median_diff); COL("gfc", gfc);
  }
  COL("mean", mean); COL("p_value", p_value);
#undef COL
  mi_df_add(out, "p_adjusted", mi_dbls(q, m));
  mi_df_add(out, "reject", reject);

  static const char *const SIDES[] = { "treatment", "reference", NULL };
  const char *const two[]  = { g1, g2 };
  const int         size[] = { n1, n2 };
  mi_node *contrast = mi_strings(two, 2), *sizes = mi_ints(size, 2);
  mi_set(contrast, "names", mi_words(SIDES));
  mi_set(sizes,    "names", mi_words(SIDES));
  int logs = f->norm == NORM_CLR || f->norm == NORM_RCLR || f->norm == NORM_LOG;
  mi_set(out, "method",        mi_string(f->fn));
  mi_set(out, "contrast",      contrast);
  mi_set(out, "n",             sizes);
  mi_set(out, "paired",        mode == MI_PAIRED ? mi_flag(1) : NULL);
  mi_set(out, "strata_method", mode == MI_STRATA ? mi_string(MI_STRATA_METHODS[method]) : NULL);
  mi_set(out, "norm",          mi_string(mi_norm_id(f->norm)));
  mi_set(out, "pseudocount",   mi_dbl(f->pseudocount));
  if (!ttest) mi_set(out, "gfc_probs", mi_dbls(mi_doubles(probs), (int) probs->n));
  mi_set(out, "var_equal",     ttest && mode != MI_PAIRED ? mi_result_node(mi_frame_value(f, "var_equal")) : NULL);
  mi_set(out, "conf_level",    ttest ? mi_dbl(in.conf_level) : NULL);
  mi_set(out, "alpha",         mi_dbl(in.alpha));
  mi_set(out, "p_adjust",      mi_string(in.p_adjust));
  mi_set(out, "log_base",      mi_dbl(logs ? 2.71828182845904523536 : MI_NA_REAL));
  mi_set(out, "n_samples",     mi_int(n));

  const char *kind[] = { f->fn, "da", "features", NULL };
  mi_stamp_t s = { kind, BASE, NULL, mi_two_sample_name(ttest, mode, method), NULL, f->norm == NORM_NONE ? NULL : mi_norm_id(f->norm) };
  mi_stamp(f, out, &s);
  return out;
}

static const mi_arg_t ARGS_WILCOXON[] = {
  MI_ARG("counts"), MI_ARG("groups"), MI_ARG_NULL("data"), MI_ARG_NULL("contrast"), MI_ARG_NULL("subjects"), MI_ARG_NULL("strata"),
  MI_ARG_CHOICES("strata_method", "coin within van_elteren"), MI_ARG_INT("margin", 1), MI_ARG_STR("norm", "clr"), MI_ARG_STR("pseudocount", "auto"),
  MI_ARG_NULL("zeros"), MI_ARG_SEQ("gfc_probs", 0.1, 0.9, 0.05), MI_ARG_DBL("alpha", 0.05), MI_ARG_STR("p_adjust", "BH"), MI_ARG_NULL("split"),
  MI_ARG_CHOICES("split_adjust", "all level"), MI_ARG_CPUS, MI_ARGS_END };

static mi_node *run_wilcoxon (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "da_wilcoxon", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  return two_sample(&f, 0);
}

static const mi_arg_t ARGS_TTEST[] = {
  MI_ARG("counts"), MI_ARG("groups"), MI_ARG_NULL("data"), MI_ARG_NULL("contrast"), MI_ARG_NULL("subjects"), MI_ARG_INT("margin", 1),
  MI_ARG_STR("norm", "clr"), MI_ARG_STR("pseudocount", "auto"), MI_ARG_NULL("zeros"), MI_ARG_LGL("var_equal", 0), MI_ARG_DBL("conf_level", 0.95),
  MI_ARG_DBL("alpha", 0.05), MI_ARG_STR("p_adjust", "BH"), MI_ARG_NULL("split"), MI_ARG_CHOICES("split_adjust", "all level"), MI_ARG_CPUS, MI_ARGS_END };

static mi_node *run_ttest (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "da_ttest", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  return two_sample(&f, 1);
}

const mi_fn_t FNS_DA_TESTS[] = {
  { "da_wilcoxon", run_wilcoxon, ARGS_WILCOXON },
  { "da_ttest",    run_ttest,    ARGS_TTEST },
  { NULL, NULL, NULL }
};
