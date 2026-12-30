// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The batch corrections by name (plans/core_call.md, "Family B7, as built"):
// batch_correct() and its methods, combat(), combat_seq(), conqur() with
// conqur_tune(), mmuphin() and percentile_norm(). Ported from mieco's own R
// code (MIT, the owner's), R/batch_correct.r, R/batch_combat.r,
// R/batch_combat_seq.r, R/batch_conqur.r, R/batch_mmuphin.r and
// R/percentile_norm.r. The numbers are the kernels'. combat(), combat_seq() and
// mmuphin() follow sva and MMUPHin (Artistic License 2.0 and MIT, whose notices are in
// batch_combat.c, batch_combat_seq.c and batch_mmuphin.c).

#include "assoc.h"
#include "batch_combat.h"
#include "batch_combat_seq.h"
#include "batch_conqur.h"
#include "batch_mmuphin.h"
#include "call.h"
#include "call_tables.h"
#include "da_tests.h"
#include "linalg.h"
#include "normalize.h"
#include "percentile_norm.h"
#include "stats.h"
#include "study_keys.h"

typedef struct {
  mi_frame_t     f;
  int            n, D, B;
  const mi_node *samples, *features;   // Their names, or NULL.
  mi_factor_t    b;                    // The batches,
  int           *sizes;                // and each one's samples.
  int            p;                    // n x p: a column for each batch, then the covariates.
  double        *X;
  double        *adjusted;             // n x D
  double        *effect[4];            // D x B: gamma's and delta's estimates, hat and star; NULL: none.
  double        *before, *after;       // D x B means,
  double        *overall;              // and D.
  int           *keep;                 // D
} batch_t;

static const char NO_DATA[] = "`data` must be a data.frame of sample metadata.";
#define GIVE_ALL "A batch correction returns every sample of `counts`, so it doesn't leave samples out: give each sample a %s, or remove those samples first."

static size_t cells_of (const batch_t *d) { return (size_t) d->D * (size_t) d->B; }

// batch_input(). `norm`: what is done before the correction, or NULL.
static void read_table (batch_t *d, const char *fn, const mi_node *args, int nonneg, const char *norm) {
  mi_frame_t *f = &d->f;
  if (fn) mi_frame_begin(f, fn, args);
  mi_check_arg(f, "counts");
  if (norm) mi_step_gate(f, norm, mi_text("`norm = '%s'`", norm));
  mi_check_arg(f, "margin");
  mi_check_arg(f, "cpus");
  mi_check_values(f, MI_V_NUMERIC | MI_V_FINITE | MI_V_SUMMED | (nonneg ? MI_V_NONNEG : 0));
  d->n        = mi_n_samples(f);
  d->D        = mi_n_features(f);
  d->samples  = mi_table_names(&f->counts, f->margin);
  d->features = mi_table_names(&f->counts, 3 - f->margin);
}

static int all_whole (const batch_t *d) {
  size_t        n;
  const double *v = mi_table_values(&d->f.counts, &n);
  for (size_t k = 0; k < n; k++) if (v[k] != floor(v[k])) return 0;
  return 1;
}

static void by_feature (const batch_t *d, int norm, double pc, da_table_t *tab) {
  init_n_ptrs(10);
  da_table_set(mi_table_matrix(&d->f.counts, d->f.margin), norm, pc, d->f.cpus, tab);
  free_all();
}

// Where a kernel puts its results.
static void make_room (batch_t *d, int effects) {
  size_t cells = cells_of(d);
  d->adjusted = dt_doubles((size_t) d->n * (size_t) d->D);
  d->before   = dt_doubles(2 * cells + (size_t) d->D);
  d->after    = d->before + cells;
  d->overall  = d->after + cells;
  d->keep     = mi_int_alloc((size_t) d->D);
  for (int k = 0; k < 4; k++) d->effect[k] = effects ? dt_doubles(cells) : NULL;
}

static int flag (const batch_t *d, const char *name) {
  const mi_node *x = mi_frame_value(&d->f, name);
  if (x->type != MI_T_LOGICAL || x->n != 1 || x->v.i[0] == MI_NA_INT) mi_input_error(name, NULL, "`%s` must be TRUE or FALSE.", name);
  return x->v.i[0] != 0;
}

// batch_iter_args()
static void read_iter (const batch_t *d, double *tol, int *iters) {
  double m;
  if (!mi_one_number(mi_frame_value(&d->f, "tol"), tol) || !(*tol > 0) || !mi_isfinite(*tol)) mi_input_error("tol", NULL, "`tol` must be a single positive number.");
  if (!mi_one_number(mi_frame_value(&d->f, "max_iters"), &m) || m < 1 || floor(m) != m || m > 2147483647) mi_input_error("max_iters", NULL, "`max_iters` must be a single positive integer.");
  *iters = (int) m;
}


//======================================================
// The batches and the covariates: batch_design().
//======================================================
static int rank_of (const double *X, int n, int p) { la_qr_t q; la_qr_new(&q, X, n, p, 1e-7); return q.rank; }

static const char *level (const batch_t *d, int b) { return mi_name_list(&d->b.levels[b], 1); }   // From 0.
static const char *feature (const batch_t *d, int j) {   // From 1.
  const char *name = d->features ? d->features->v.s[j - 1] : mi_text("%d", j);
  return mi_name_list(&name, 1);
}

static void read_batches (batch_t *d) {
  const mi_node *v = mi_values_of(&d->f, "batch", NO_DATA);
  mi_none_missing(&d->f, v, "batch", "`batch`", mi_of_one(&d->f, "batch"), mi_text(GIVE_ALL, "batch"));
  mi_factor_read(v, "batch", &d->b);
  d->B     = d->b.n_levels;
  d->sizes = mi_int_alloc((size_t) d->B);
  memset(d->sizes, 0, ((size_t) d->B + 1) * sizeof(int));
  for (int s = 0; s < d->n; s++) d->sizes[d->b.code[s]]++;
}

static void read_design (batch_t *d, int min_size) {

  if (IS_NULL(mi_frame_value(&d->f, "batch"))) mi_input_error("batch", NULL, "`batch` is required: the batch of each sample, or the name of a column of `data`.%s", mi_no_key(&d->f, "batch"));
  read_batches(d);
  int n = d->n, B = d->B, m = 0;
  if (B < 2) mi_input_error("batch", NULL, "`batch` must have at least two batches; it has one: %s.", mi_name_list(d->b.levels, B));
  const char **small = (const char **) mi_alloc((size_t) B + 1, sizeof(char *));
  for (int b = 0; b < B; b++) if (d->sizes[b] < min_size) small[m++] = d->b.levels[b];
  if (m) mi_input_error("batch", NULL, "Each batch needs at least %d samples; %s fewer: %s.", min_size, m == 1 ? "this one has" : "these have", mi_name_list(small, m));

  // batch_covariates()
  const mi_node   *fo = mi_frame_value(&d->f, "formula");
  mi_design_t      x  = { 0 };
  mi_formula_err_t err = { 0 };
  if (!IS_NULL(fo)) {
    mi_samples_of_t s = { n, d->samples ? d->samples->v.s : NULL, "`counts`", { 0 }, NULL };
    if (!(fo->type == MI_T_FORMULA || (fo->type == MI_T_STRING && fo->n == 1 && fo->v.s[0]))) mi_input_error("formula", NULL, "`formula` must be a one-sided formula, such as `~ disease + age`.");
    mi_samples_data(&d->f, &s);
    if (mi_batch_covariates(fo->v.s[0], s.data.node, s.rows, s.rows ? n : 0, s.data.rows, &x, &err)) mi_formula_raise(&err);
  }
  d->p = B + x.p;
  d->X = dt_doubles((size_t) n * (size_t) d->p);
  memset(d->X, 0, (size_t) n * (size_t) B * sizeof(double));
  for (int s = 0; s < n; s++) d->X[s + (size_t) d->b.code[s] * (size_t) n] = 1;
  if (!x.p) return;
  memcpy(d->X + (size_t) n * (size_t) B, x.x, (size_t) n * (size_t) x.p * sizeof(double));
  if (rank_of(x.x, n, x.p) < x.p)
    mi_input_error("formula", NULL, "The covariates in `formula` are confounded: some of their columns are combinations of the others. Remove one or more of them.");
  if (rank_of(d->X, n, d->p) < d->p)
    mi_input_error("formula", NULL, "Covariates and batch are confounded: a covariate in `formula` is a combination of the batch indicators (for example, constant within each "
                   "batch), so its effect can't be told apart from the batches'. Remove it.");
}

// `ref_batch`, one of the batches: its place, or -1 for none given.
static int read_ref (const batch_t *d) {
  const mi_node *x = mi_frame_value(&d->f, "ref_batch");
  if (IS_NULL(x)) return -1;
  const char *id = mi_is_atomic(x) && x->n == 1 && !mi_is_missing(x, 0) ? mi_labels(x)[0] : NULL;
  for (int b = 0; id && b < d->B; b++) if (strcmp(d->b.levels[b], id) == 0) return b;
  mi_input_error("ref_batch", NULL, "`ref_batch` must be one of the batches: %s.", mi_name_list(d->b.levels, d->B));
}


//======================================================
// The result: batch_result(), of the features `at` (NULL:
// all). `attrs`: the method's own attributes, a list.
//======================================================
static mi_node *part_of (const double *x, const batch_t *d, const int *at, int m, int B, const mi_node *rows, const mi_node *cols) {
  mi_node *out = mi_matrix(NULL, m, B, rows, cols);
  for (int b = 0; b < B; b++) for (int k = 0; k < m; k++) out->v.d[k + (size_t) b * (size_t) m] = x[(at ? at[k] : k) + (size_t) b * (size_t) d->D];
  return out;
}

static mi_node *finish (const batch_t *d, const char *method, const int *at, int m, const mi_node *attrs, const char *norm) {

  int            n = d->n, B = d->B, margin = d->f.margin;
  const mi_node *names = at && d->features ? mi_take(d->features, at, m) : d->features, *own = mi_node_attr(d->f.counts.dimnames, "names");
  // (An object's table has its samples in rows: object_rows().)
  int            by_row = margin == 1 || mi_node_attr(mi_frame_value(&d->f, "counts"), ".object");
  mi_node       *lev = mi_strings(d->b.levels, B), *res = mi_matrix(NULL, by_row ? n : m, by_row ? m : n, NULL, NULL), *dn;
  mi_node       *adjusted = mi_node_new(mi_result_pool(), MI_T_LOGICAL, (size_t) m);
  for (int j = 0; j < m; j++) {
    int k = at ? at[j] : j;
    for (int s = 0; s < n; s++) res->v.d[by_row ? s + (size_t) j * (size_t) n : j + (size_t) s * (size_t) m] = d->adjusted[s + (size_t) k * (size_t) n];
    adjusted->v.i[j] = at ? 1 : d->keep[j] != 0;
  }
  dn = mi_tidy_names(mi_both_names(NULL, by_row ? 1 : 2, d->samples, names), 0);
  if (dn && own) {
    static const int BACK[2] = { 1, 0 };
    mi_set(dn, "names", by_row && margin == 2 ? mi_take(own, BACK, 2) : mi_result_node(own));
  }
  mi_set(res, "dimnames", dn);
  mi_set(res, "method",   mi_string(method));
  if (d->effect[0]) {
    static const char *const COLUMNS[] = { "gamma_hat", "gamma_star", "delta_hat", "delta_star" };
    mi_node     *df = mi_df_new(m * B), *id = mi_node_new(mi_result_pool(), names ? MI_T_STRING : MI_T_INTEGER, (size_t) m * (size_t) B);
    mi_factor_t  g  = d->b;
    g.n = m * B; g.code = mi_int_alloc((size_t) g.n); g.ordered = 0; g.names = NULL;
    for (int k = 0; k < g.n; k++) {
      if (names) id->v.s[k] = names->v.s[k % m]; else id->v.i[k] = k % m + 1;
      g.code[k] = k / m;
    }
    mi_df_add(df, "feature", id);
    mi_df_add(df, "batch",   mi_factor_node(&g));
    for (int c = 0; c < 4; c++) {
      mi_node *x = dt_nums(d->effect[c], (size_t) g.n);
      for (int k = 0; k < g.n; k++) if (mi_isnan(x->v.d[k])) x->v.d[k] = MI_NA_REAL;
      mi_df_add(df, COLUMNS[c], x);
    }
    mi_set(res, "batch_effects", df);
  }
  mi_set(res, "adjusted", mi_named(adjusted, names));
  for (size_t k = 0; attrs && k < attrs->n; k++) mi_set(res, mi_node_attr(attrs, "names")->v.s[k], attrs->v.list[k]);
  mi_set(res, "batch_means",          part_of(d->before, d, at, m, B, names, lev));
  mi_set(res, "batch_means_adjusted", part_of(d->after,  d, at, m, B, names, lev));
  mi_node *ov = part_of(d->overall, d, at, m, 1, NULL, NULL);
  mi_node_set_attr(mi_result_pool(), ov, "dim", NULL);
  mi_set(res, "overall_means",        mi_named(ov, names));
  static const char *const KIND[] = { "batch", NULL }, *const BASE[] = { "matrix", "array", NULL }, *const PLOTS[] = { "shrinkage", "means", NULL };
  mi_stamp_t st = { KIND, BASE, NULL, NULL, d->effect[0] ? PLOTS : PLOTS + 1, norm ? mi_text("%s batch", norm) : "batch" };
  mi_stamp(&d->f, res, &st);
  return res;
}

// A value for each batch, with its name.
static mi_node *of_batches (const batch_t *d, mi_node *x) { return mi_named(x, mi_strings(d->b.levels, d->B)); }


//======================================================
// combat()
//======================================================
static mi_node *run_combat (const mi_node *args) {

  batch_t d;
  double  tol, pc = 0;
  int     iters, chosen = 0, which[2];
  mi_frame_begin(&d.f, "combat", args);
  int code = mi_one_of(mi_frame_value(&d.f, "norm"), "none clr log", 1);
  if (code < 0) mi_input_error("norm", NULL, "`norm` must be \"none\", \"clr\" or \"log\".");
  const char *norm = code ? mi_word("none clr log", code) : NULL;
  read_table(&d, NULL, NULL, code != 0, norm);
  int parametric = flag(&d, "parametric"), mean_only = flag(&d, "mean_only");
  read_iter(&d, &tol, &iters);
  if (code) {
    const mi_node *given = mi_frame_value(&d.f, "pseudocount");
    pc     = mi_log_pseudocount(&d.f, given, code == 1 ? "CLR normalization" : "log normalization", 0);
    chosen = mi_is_auto(given) && pc > 0;
  }
  read_design(&d, 1);
  int          ref = read_ref(&d), m = 0;
  const char **one = (const char **) mi_alloc((size_t) d.B + 1, sizeof(char *));
  for (int b = 0; b < d.B; b++) if (d.sizes[b] == 1) one[m++] = d.b.levels[b];
  if (!mean_only && m) {
    mi_warning("A batch has a single sample, so only the batches' means are adjusted (`mean_only = TRUE`), as in sva: %s.", mi_name_list(one, m));
    mean_only = 1;
  }
  for (int s = 0; s < d.n && ref >= 0; s++) d.X[s + (size_t) ref * (size_t) d.n] = 1;   // The reference batch's column is all ones.

  da_table_t tab;
  mi_node   *n_iters = mi_node_new(mi_result_pool(), MI_T_INTEGER, (size_t) d.B);
  by_feature(&d, code == 1 ? NORM_CLR : code ? NORM_LOG : NORM_NONE, pc, &tab);
  make_room(&d, 1);
  batch_combat_in_t in  = { &tab, d.b.code, d.X, d.B, d.p, ref, parametric, mean_only, tol, iters };
  batch_combat_t    out = { d.adjusted, d.keep, d.effect[0], d.effect[1], d.effect[2], d.effect[3], n_iters->v.i, which, d.before, d.after, d.overall };
  switch (batch_combat(&in, d.f.cpus, &out)) {
    case 1: mi_input_error("batch", NULL, "Fewer than two features vary within every batch (of two or more samples), so the priors can't be estimated: ComBat needs at least two.");
    case 2: mi_stop("The shrinkage of batch %s's effects did not converge in %d iterations (`max_iters`).", level(&d, which[0] - 1), iters);
    case 3: mi_stop("The shrinkage of batch %s's effects gave NaN (sva stops here too, with \"missing value where TRUE/FALSE needed\"). Try `parametric = FALSE` or `mean_only = TRUE`.",
                    level(&d, which[0] - 1));
    case 4: mi_stop("The non-parametric estimate for feature %s in batch %s has no finite weight.", feature(&d, which[1]), level(&d, which[0] - 1));
    case 5: mi_input_error("formula", NULL, "The design is rank deficient."); // # nocov
  }
  mi_node *attrs = mi_node_new(mi_result_pool(), MI_T_LIST, 3);
  size_t   k = 0;
  mi_node_set(mi_result_pool(), attrs, k++, "mean_only", mi_flag(mean_only));
  if (chosen) mi_node_set(mi_result_pool(), attrs, k++, "pseudocount", mi_dbl(pc));
  if (parametric && !mean_only) mi_node_set(mi_result_pool(), attrs, k++, "n_iters", of_batches(&d, n_iters));
  attrs->n = k;
  return finish(&d, "combat", NULL, d.D, attrs, norm);
}


//======================================================
// combat_seq()
//======================================================
static mi_node *run_combat_seq (const mi_node *args) {

  batch_t d;
  double  sub = 0, grid[11];
  read_table(&d, "combat_seq", args, 1, NULL);
  if (!all_whole(&d)) mi_input_error("counts", NULL, "`counts` must be whole numbers: ComBat-seq models counts.");
  int shrink = flag(&d, "shrink"), shrink_disp = flag(&d, "shrink_disp");
  mi_check_arg(&d.f, "seed");
  const mi_node *x = mi_frame_value(&d.f, "n_shrink_features");
  if (!IS_NULL(x) && (!mi_one_number(x, &sub) || sub < 1 || floor(sub) != sub || sub > 2147483647))
    mi_input_error("n_shrink_features", NULL, "`n_shrink_features` must be NULL or a single positive integer.");
  read_design(&d, 2);

  // Each batch's design for its dispersions: the covariates with an intercept,
  // or (too few residual df, or rank deficient there, as sva) only the intercept.
  int            n = d.n, B = d.B, q = d.p - B, which = 0, *full = mi_int_alloc((size_t) B), *pb = mi_int_alloc((size_t) B);
  const double **des = (const double **) mi_alloc((size_t) B + 1, sizeof(double *));
  for (int b = 0; b < B; b++) {
    int     m = d.sizes[b], r = 0;
    double *z = dt_doubles((size_t) m * (size_t) (q + 1));
    for (int s = 0; s < n; s++) {
      if (d.b.code[s] != b) continue;
      z[r] = 1;
      for (int j = 0; j < q; j++) z[r + (size_t) (j + 1) * (size_t) m] = d.X[s + (size_t) (B + j) * (size_t) n];
      r++;
    }
    full[b] = m > q + 1 && rank_of(z, m, q + 1) == q + 1;
    pb[b]   = full[b] ? q + 1 : 1;
    des[b]  = z;
  }
  for (int k = 0; k < 11; k++) grid[k] = -6 + k * 1.2;

  da_table_t tab;
  mi_node   *common = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) B), *disp = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) d.D);
  by_feature(&d, NORM_NONE, 0, &tab);
  make_room(&d, 1);
  batch_combat_seq_in_t in  = { &tab, d.b.code, d.X, B, d.p, des, pb, full, grid, 11, shrink, shrink_disp, (int) sub, d.f.seed };
  batch_combat_seq_t    out = { d.adjusted, d.keep, d.effect[0], d.effect[1], d.effect[2], d.effect[3], disp->v.d, common->v.d, &which, d.before, d.after, d.overall, NULL };
  int status = batch_combat_seq(&in, d.f.cpus, &out), kept = 0;
  for (int j = 0; j < d.D; j++) kept += d.keep[j] != 0;
  if (status == 1) mi_input_error("batch", NULL, "No feature has a count above 0 in every batch, so none can be adjusted: ComBat-seq leaves features absent from a batch unchanged.");
  if (status == 2) mi_input_error("batch", NULL, "Batch %s has no feature with 5 or more counts, so its dispersion can't be estimated.", level(&d, which - 1));
  if (status == 3) mi_input_error("n_shrink_features", NULL, "`n_shrink_features` must be less than the number of features adjusted (%d).", kept);
  for (int j = 0; j < d.D; j++) if (mi_isnan(disp->v.d[j])) disp->v.d[j] = MI_NA_REAL;
  return finish(&d, "combat_seq", NULL, d.D, mi_list(2, "dispersion", mi_named(disp, d.features), "common_dispersion", of_batches(&d, common)), NULL);
}


//======================================================
// mmuphin()
//======================================================
static mi_node *run_mmuphin (const mi_node *args) {

  batch_t d;
  double  tol, pc, least = INFINITY;
  int     iters, which[2], below = 1, zeros, m = 0;
  size_t  n;
  read_table(&d, "mmuphin", args, 1, NULL);
  int inflated = flag(&d, "zero_inflation");
  read_iter(&d, &tol, &iters);
  const double *v = mi_table_values(&d.f.counts, &n);
  zeros = d.f.counts.form != MI_TABLE_DENSE && (double) n < (double) d.n * d.D;
  for (size_t k = 0; k < n; k++) { if (v[k] > 0 && v[k] < least) least = v[k]; below &= v[k] <= 1; zeros |= v[k] == 0; }
  if (!(least < INFINITY)) mi_input_error("counts", NULL, "`counts` contains only zeros.");
  int whole = !below && all_whole(&d);   // Counts in, counts out.

  // MMUPHin adds half the smallest value above zero whether or not there are zeros.
  const mi_node *given = mi_frame_value(&d.f, "pseudocount");
  int            chosen = mi_is_auto(given);
  if (chosen) mi_say_auto(&d.f, "pseudocount", mi_fprec(pc = least / 2, 3), "half the smallest value above zero", least / 2);
  else {
    if (!mi_one_number(given, &pc) || !mi_isfinite(pc) || pc < 0) mi_input_error("pseudocount", NULL, "`pseudocount` must be a single non-negative number.");
    mi_pseudocount_fits(&d.f, pc);
    if (pc == 0 && !inflated && zeros)
      mi_input_error("pseudocount", NULL, "`pseudocount = 0` needs `zero_inflation = TRUE`: otherwise the zeros are fitted, and their log is undefined.");
  }
  read_design(&d, 2);

  da_table_t tab;
  int        B = d.B, *ind = mi_int_alloc(cells_of(&d)), *bad = mi_int_alloc((size_t) B);
  mi_node   *n_iters = mi_node_new(mi_result_pool(), MI_T_INTEGER, (size_t) B);
  by_feature(&d, NORM_NONE, 0, &tab);
  make_room(&d, 1);
  batch_mmuphin_in_t in  = { &tab, d.b.code, d.X, B, d.p, inflated, pc, whole, tol, iters };
  batch_mmuphin_t    out = { d.adjusted, ind, d.effect[0], d.effect[1], d.effect[2], d.effect[3], n_iters->v.i, bad, which, d.before, d.after, d.overall };
  int          status = batch_mmuphin(&in, d.f.cpus, &out);
  const char **who    = (const char **) mi_alloc((size_t) B + 1, sizeof(char *));
  for (int b = 0; b < B && status == 2; b++) if (bad[b]) who[m++] = d.b.levels[b];
  if (status == 1) mi_input_error("batch", NULL, "No feature can be adjusted. With `zero_inflation = TRUE`, a feature needs non-zero values in at least two batches, and more of those "
                                  "samples than batches and covariate columns, with a full-rank design (MMUPHin: \"All features are single-batch-specific\").");
  if (status == 2) mi_input_error("batch", NULL, "These batches can't be adjusted: they have fewer than two features that are present in them and adjustable (non-zero in at least one "
                                  "other batch, with a full-rank design). Remove them before the correction: %s.", mi_name_list(who, m));
  if (status == 3) mi_stop("The shrinkage of batch %s's effects did not converge in %d iterations (`max_iters`).", level(&d, which[0] - 1), iters);
  if (status == 4) mi_stop("The shrinkage of batch %s's effects failed for feature %s: its standardised values in the batch all equal its shrunken location, "
                           "so its scale is undefined. MMUPHin stops here too.", level(&d, which[0] - 1), feature(&d, which[1]));
  for (int j = 0; j < d.D; j++) { d.keep[j] = 0; for (int b = 0; b < B; b++) d.keep[j] |= ind[j + (size_t) b * (size_t) d.D] != 0; }
  mi_node *iter = of_batches(&d, n_iters);
  return finish(&d, "mmuphin", NULL, d.D, chosen ? mi_list(2, "pseudocount", mi_dbl(pc), "n_iters", iter) : mi_list(1, "n_iters", iter), NULL);
}


//======================================================
// conqur() and conqur_tune()
//======================================================
enum { STANDARD, LASSO, COMPOSITE };
static const char TYPES[] = "standard lasso composite", LAMBDAS[] = "2p/n 2p/logn";

typedef struct { int ref, logistic, type, simple, lambda, interp; } strategy_t;
// (Of strategies, or reference batches, as good but for rounding, the first.)
#define TIE_R2 1e-11

typedef struct { int libsize, folds, K; double delta, *taus; } options_t;

// What conqur_options() checks whatever the strategy.
static void read_options (const batch_t *d, int tune, strategy_t *o, options_t *all) {

  const mi_frame_t *f = &d->f;
  double folds;
  if (!tune) {
    o->ref = read_ref(d);
    if (o->ref < 0) o->ref = 0;
    o->logistic = flag(d, "logistic_lasso");
    o->simple   = flag(d, "simple_match");
    o->interp   = flag(d, "interpolate");
  }
  all->libsize = flag(d, "libsize");
  if (!tune) {
    if ((o->type = mi_one_of(mi_frame_value(f, "quantile_type"), TYPES, 0)) < 0)
      mi_input_error("quantile_type", NULL, "`quantile_type` must be \"standard\", \"lasso\" or \"composite\".");
    if ((o->lambda = mi_one_of(mi_frame_value(f, "lambda_quantile"), LAMBDAS, 0)) < 0) mi_input_error("lambda_quantile", NULL, "`lambda_quantile` must be \"2p/n\" or \"2p/logn\".");
  }
  if (!mi_one_number(mi_frame_value(f, "delta"), &all->delta) || !(all->delta > 0 && all->delta < 0.5)) mi_input_error("delta", NULL, "`delta` must be a single number in (0, 0.5).");
  const mi_node *x  = mi_frame_value(f, "taus");
  int            ok = mi_is_numeric(x) && x->n && !mi_any_missing(x);
  const double  *v  = ok ? mi_doubles(x) : NULL;
  for (size_t k = 0; ok && k < x->n; k++) ok = v[k] > 0 && v[k] < 1;
  if (!ok) mi_input_error("taus", NULL, "`taus` must be quantile levels in (0, 1).");
  all->taus = mi_sort_unique(v, (int) x->n, &all->K, mi_int_alloc(x->n));
  int one = mi_one_number(mi_frame_value(f, "n_folds"), &folds);
  if (one && folds == INFINITY) mi_error("missing value where TRUE/FALSE needed");   // (R's own words, of Inf %% 1.)
  if (!one || folds < 3 || floor(folds) != folds) mi_input_error("n_folds", NULL, "`n_folds` must be a whole number, 3 or more.");
  all->folds = folds > 2147483647 ? MI_NA_INT : (int) folds;
}

// conqur_core(): the counts of `tab` corrected, n x J.
static void correct (const batch_t *d, const da_table_t *tab, const strategy_t *o, const options_t *all, double *out, int *fitted) {
  void   *mark = mi_mark();
  int     n = d->n, q = d->p - d->B, P = 1 + q + d->B - 1, nb = 0, *bcol = mi_int_alloc((size_t) d->B);
  size_t  cells = (size_t) n * (size_t) tab->D;
  double *X = dt_doubles((size_t) n * (size_t) P), *pio = dt_doubles(2 * cells);
  for (int s = 0; s < n; s++) X[s] = 1;
  memcpy(X + n, d->X + (size_t) n * (size_t) d->B, (size_t) n * (size_t) q * sizeof(double));
  for (int b = 0; b < d->B; b++) {
    if (b == o->ref) continue;
    memcpy(X + (size_t) n * (size_t) (1 + q + nb), d->X + (size_t) n * (size_t) b, (size_t) n * sizeof(double));
    bcol[nb] = 2 + q + nb;
    nb++;
  }
  const double      opts[6] = { o->simple ? -1 : o->type, o->interp, all->libsize, o->lambda, d->f.seed, all->folds };
  batch_conqur_in_t in = { tab, X, P, bcol, nb, all->taus, all->K, NULL, NULL, 0, opts, all->delta, NULL, NULL, NULL };
  conqur_presence(&in, o->logistic, pio, pio + cells);
  int status = batch_conqur(&in, d->f.cpus, pio, pio + cells, out, fitted);
  if (status > 0) mi_warning("%d taxa left unchanged: their quantile regressions could not be solved.", status); // # nocov
  else mi_release(mark);
}

// conqur_result()
static mi_node *conqur_result (batch_t *d, const da_table_t *tab, int ref) {
  double *y = dt_doubles((size_t) d->n), *part = dt_doubles((size_t) d->n);
  for (int j = 0; j < d->D; j++) {
    da_table_column(tab, j, y);
    d->overall[j] = mi_mean(y, (size_t) d->n, 0);
    for (int k = 0; k < 2; k++) {
      const double *x = k ? d->adjusted + (size_t) j * (size_t) d->n : y;
      for (int b = 0; b < d->B; b++) {
        int m = 0;
        for (int s = 0; s < d->n; s++) if (d->b.code[s] == b) part[m++] = x[s];
        (k ? d->after : d->before)[j + (size_t) b * (size_t) d->D] = mi_mean(part, (size_t) m, 0);
      }
    }
  }
  return finish(d, "conqur", NULL, d->D, mi_list(1, "ref_batch", mi_string(d->b.levels[ref])), NULL);
}

static void read_conqur (batch_t *d, const char *fn, const mi_node *args) {
  read_table(d, fn, args, 1, NULL);
  if (!all_whole(d)) mi_input_error("counts", NULL, "`counts` must be whole numbers: ConQuR models counts.");
  mi_check_arg(&d->f, "seed");
  read_design(d, 1);
}

static mi_node *run_conqur (const mi_node *args) {
  batch_t    d;
  strategy_t o;
  options_t  all;
  da_table_t tab;
  read_conqur(&d, "conqur", args);
  read_options(&d, 0, &o, &all);
  by_feature(&d, NORM_NONE, 0, &tab);
  make_room(&d, 0);
  correct(&d, &tab, &o, &all, d.adjusted, d.keep);
  for (int j = 0; j < d.D; j++) d.keep[j] = d.keep[j] == 1;   // (Other codes: not fitted.)
  return conqur_result(&d, &tab, o.ref);
}

// The table of `m` features of a dense one, n x D.
static void some_features (const double *y, int n, const int *cols, int m, double *sub, da_table_t *tab) {
  for (int k = 0; k < m; k++) memcpy(sub + (size_t) k * (size_t) n, y + (size_t) cols[k] * (size_t) n, (size_t) n * sizeof(double));
  if (!tab) return;
  init_n_ptrs(10);
  em_values_t v = { sub, NULL };
  da_table_set(ecomatrix_from_dense(v, n * m, n, m, 1), NORM_NONE, 0, 1, tab);
  free_all();
}

// R^2 of batch for a corrected sub-table: permanova(bray(x), batch)$r2, or NaN.
static double batch_r2 (const batch_t *d, const double *x, int m) {
  void   *mark = mi_mark();
  int n = d->n, r = 0, several = 0, *at = mi_int_alloc((size_t) n);
  for (int s = 0; s < n; s++) {
    int some = 0;
    for (int j = 0; j < m && !some; j++) some = x[s + (size_t) j * (size_t) n] != 0;
    if (some) { several |= d->b.code[s] != d->b.code[r ? at[0] : s]; at[r++] = s; }
  }
  if (r < 3 || !several) return MI_NA_REAL;
  mi_node    *tab = mi_matrix(NULL, r, m, NULL, NULL), *cpus = mi_int(d->f.cpus);
  mi_factor_t g   = d->b;
  g.n = r; g.names = NULL; g.code = mi_int_alloc((size_t) r);
  for (int k = 0; k < r; k++) { g.code[k] = d->b.code[at[k]]; for (int j = 0; j < m; j++) tab->v.d[k + (size_t) j * (size_t) r] = x[at[k] + (size_t) j * (size_t) n]; }
  mi_node     *dm, *fit;
  mi_outcome_t o[2];
  if (mi_call_apart("bray", mi_list(2, "counts", tab, "cpus", cpus), &dm, &o[0]) != MI_OK) mi_outcome_raise(&o[0]);
  mi_outcome_say(&o[0]);
  if (mi_call_apart("permanova", mi_list(4, "dm", dm, "groups", mi_factor_node(&g), "permutations", mi_int(0), "cpus", cpus), &fit, &o[1]) != MI_OK) mi_outcome_raise(&o[1]);
  mi_outcome_say(&o[1]);
  double r2 = mi_node_get(fit, "r2")->v.d[0];
  if (!o[0].said && !o[1].said) mi_release(mark);   // (What was said is in this memory.)
  return r2;
}

// `unique()` of an argument whose values must be among `words` ("FALSE TRUE" for
// flags): how many, and their places, in order.
static int several (const batch_t *d, const char *name, const char *words, const char *error, int *out) {
  const mi_node *x = mi_frame_value(&d->f, name);
  int            n = 0, ok = x->n && (words ? x->type == MI_T_STRING : x->type == MI_T_LOGICAL);
  for (size_t k = 0; ok && k < x->n; k++) {
    int v = words ? -1 : x->v.i[k], old = 0;
    for (int w = 0; words && x->v.s[k] && mi_word(words, w); w++) if (strcmp(mi_word(words, w), x->v.s[k]) == 0) v = w;
    ok = v >= 0;   // (A missing flag is below it too.)
    for (int i = 0; i < n; i++) old |= out[i] == v;
    if (ok && !old) out[n++] = v;
  }
  if (!ok) mi_input_error(name, NULL, "`%s` must be %s.", name, error);
  return n;
}

static mi_node *run_conqur_tune (const mi_node *args) {

  batch_t    d;
  options_t  all;
  da_table_t tab, part;
  read_conqur(&d, "conqur_tune", args);
  int            n = d.n, D = d.D, B = d.B, n_ref = 0, n_cand = 0, *refs = mi_int_alloc((size_t) B), ok;
  const mi_node *x = mi_frame_value(&d.f, "ref_batch");
  if (IS_NULL(x)) for (; n_ref < B; n_ref++) refs[n_ref] = n_ref;
  else {
    ok = mi_is_atomic(x) && x->n && !mi_any_missing(x);
    const char **id = ok ? mi_labels(x) : NULL;
    for (size_t k = 0; ok && k < x->n; k++) {
      int b = 0, old = 0;
      while (b < B && strcmp(d.b.levels[b], id[k]) != 0) b++;
      ok = b < B;
      for (int i = 0; i < n_ref; i++) old |= refs[i] == b;
      if (ok && !old) refs[n_ref++] = b;
    }
    if (!ok) mi_input_error("ref_batch", NULL, "`ref_batch` must be one or more of the batches: %s.", mi_name_list(d.b.levels, B));
  }
  static const char FLAGS[] = "TRUE, FALSE, or both";
  int ll[2], sm[2], it[2], qt[3], lq[2], n_ll = several(&d, "logistic_lasso", NULL, FLAGS, ll), n_sm = several(&d, "simple_match", NULL, FLAGS, sm), n_it = several(&d, "interpolate", NULL, FLAGS, it);
  int n_qt = several(&d, "quantile_type", TYPES, "one or more of \"standard\", \"lasso\" and \"composite\"", qt), n_lq = several(&d, "lambda_quantile", LAMBDAS, "one or both of \"2p/n\" and \"2p/logn\"", lq);
  x  = mi_frame_value(&d.f, "prevalence");
  ok = mi_is_numeric(x) && x->n >= 2 && !mi_any_missing(x);
  const double *cut = ok ? mi_doubles(x) : NULL;
  int           np  = (int) x->n;
  for (int k = 0; ok && k < np; k++) ok = cut[k] >= 0 && cut[k] <= 1 && (!k || cut[k] > cut[k - 1]);
  if (!ok) mi_input_error("prevalence", NULL, "`prevalence` must be two or more increasing values in [0, 1].");

  // The candidate strategies.
  strategy_t *cand = (strategy_t *) mi_alloc(2 * 3 * 2 * 2 + 1, sizeof(strategy_t));
  for (int a = 0; a < n_ll && !(n_sm == 1 && sm[0]); a++) for (int b = 0; b < n_qt; b++) for (int c = 0; c < n_it; c++) for (int e = 0; e < (qt[b] == STANDARD ? 1 : n_lq); e++)
    cand[n_cand++] = (strategy_t) { 0, ll[a], qt[b], 0, qt[b] == STANDARD ? 0 : lq[e], it[c] };
  if (n_sm == 2 || sm[0]) cand[n_cand++] = (strategy_t) { 0, 0, STANDARD, 1, 0, 0 };

  // Prevalence bands of the taxa; 0 for those outside.
  by_feature(&d, NORM_NONE, 0, &tab);
  int    *band = mi_int_alloc((size_t) D), *size = mi_int_alloc((size_t) np), *bands = mi_int_alloc((size_t) np), *cols = mi_int_alloc((size_t) D), *fitted = mi_int_alloc((size_t) D), nb = 0;
  size_t  cells = (size_t) n * (size_t) D;
  double  lowest = INFINITY, highest = -INFINITY;
  double *y = dt_doubles(cells), *now = dt_doubles(cells), *sub = dt_doubles(cells), *got = dt_doubles(cells), *pick = dt_doubles(cells);
  memset(size, 0, ((size_t) np + 1) * sizeof(int));
  for (int j = 0; j < D; j++) {
    int nnz = 0;
    da_table_column(&tab, j, y + (size_t) j * (size_t) n);
    for (int s = 0; s < n; s++) nnz += y[s + (size_t) j * (size_t) n] > 0;
    double share = (double) nnz / n;
    lowest  = fmin(lowest, share);
    highest = fmax(highest, share);
    band[j] = 0;
    for (int k = 0; k < np; k++) band[j] += cut[k] < share;
    if (share == cut[0]) band[j] = 1;
    if (band[j] >= np)   band[j] = 0;
    size[band[j]]++;
  }
  for (int k = 1; k < np; k++) if (size[k]) bands[nb++] = k;
  if (!nb) mi_input_error("prevalence", NULL, "No feature is in a band of `prevalence`, which goes from %g to %g: the features are present in %g to %g of the samples.",
                          cut[0], cut[np - 1], lowest, highest);

  make_room(&d, 0);
  mi_node *r2_refs = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) n_ref), *strat = NULL;
  const char **ref_names = (const char **) mi_alloc((size_t) n_ref + 1, sizeof(char *));
  double   best_r2 = INFINITY;
  int      best_ref = 0, read = 0;
  for (int r = 0; r < n_ref; r++) {
    ref_names[r] = d.b.levels[refs[r]];
    memcpy(now, y, cells * sizeof(double));
    const char **lab = (const char **) mi_alloc((size_t) nb + 1, sizeof(char *)), **chosen = (const char **) mi_alloc((size_t) nb + 1, sizeof(char *));
    int         *taxa = mi_int_alloc((size_t) nb);
    double      *r2 = dt_doubles(2 * (size_t) nb);
    for (int i = 0; i < nb; i++) {
      int m = 0;
      for (int j = 0; j < D; j++) if (band[j] == bands[i]) cols[m++] = j;
      some_features(y, n, cols, m, sub, &part);
      double r0 = batch_r2(&d, sub, m), best = r0;
      memcpy(pick, sub, (size_t) n * (size_t) m * sizeof(double));
      lab[i]    = mi_text("%g-%g", cut[bands[i] - 1], cut[bands[i]]);
      taxa[i]   = m;
      chosen[i] = "original";
      for (int c = 0; c < n_cand; c++) {
        strategy_t o = cand[c];
        o.ref = refs[r];
        if (!read++) read_options(&d, 1, NULL, &all);
        correct(&d, &part, &o, &all, got, fitted);
        double ri = batch_r2(&d, got, m);
        if (mi_isnan(ri) || !(mi_isnan(best) || ri < best - TIE_R2)) continue;
        best = ri;
        memcpy(pick, got, (size_t) n * (size_t) m * sizeof(double));
        chosen[i] = o.simple ? "simple_match" : mi_text("%s%s%s%s", o.logistic ? "logistic lasso + " : "", mi_word(TYPES, o.type),
                                                        o.type == STANDARD ? "" : mi_text(" (%s)", mi_word(LAMBDAS, o.lambda)), o.interp ? ", interpolated" : "");
      }
      r2[i]      = best;
      r2[nb + i] = r0;
      for (int k = 0; k < m; k++) memcpy(now + (size_t) cols[k] * (size_t) n, pick + (size_t) k * (size_t) n, (size_t) n * sizeof(double));
      mi_check_interrupt();
    }
    // Taxa outside the bands: the standard strategy.
    int m = 0;
    for (int j = 0; j < D; j++) if (!band[j]) cols[m++] = j;
    if (m) {
      const strategy_t o = { refs[r], 0, STANDARD, 0, 0, 0 };
      if (!read++) read_options(&d, 1, NULL, &all);
      some_features(y, n, cols, m, sub, &part);
      correct(&d, &part, &o, &all, got, fitted);
      for (int k = 0; k < m; k++) memcpy(now + (size_t) cols[k] * (size_t) n, got + (size_t) k * (size_t) n, (size_t) n * sizeof(double));
    }
    double rr = r2_refs->v.d[r] = batch_r2(&d, now, D);
    if (r && !mi_isnan(rr) && mi_isnan(best_r2)) mi_error("missing value where TRUE/FALSE needed");   // (R's own words.)
    if (r && !(rr < best_r2 - TIE_R2)) continue;
    memcpy(d.adjusted, now, cells * sizeof(double));
    best_r2  = rr;
    best_ref = refs[r];
    strat    = mi_df_new(nb);
    mi_df_add(strat, "band",               mi_strings(lab, nb));
    mi_df_add(strat, "taxa",               mi_ints(taxa, nb));
    mi_df_add(strat, "strategy",           mi_strings(chosen, nb));
    mi_df_add(strat, "r_squared",          dt_nums(r2, (size_t) nb));
    mi_df_add(strat, "r_squared_original", dt_nums(r2 + nb, (size_t) nb));
  }
  if (!read) read_options(&d, 1, NULL, &all);
  for (int j = 0; j < D; j++) d.keep[j] = 1;
  mi_node *out = conqur_result(&d, &tab, best_ref);
  mi_set(out, "strategies", strat);
  mi_set(out, "r_squared",  mi_named(r2_refs, mi_strings(ref_names, n_ref)));
  return out;
}


//======================================================
// percentile_norm()
//======================================================
static mi_node *run_percentile_norm (const mi_node *args) {

  batch_t d;
  mi_frame_begin(&d.f, "percentile_norm", args);
  const mi_node *groups = mi_frame_value(&d.f, "groups"), *control = mi_frame_value(&d.f, "control");
  if (!groups || groups->type == MI_T_NULL) mi_input_error("groups", NULL, "`groups` is required: one value per sample, or a column name of `data`.");
  if (!control) mi_input_error("control", NULL, "`control` is required: the value of `groups` that marks the control samples, such as \"healthy\".");
  read_table(&d, NULL, NULL, 1, NULL);
  mi_check_arg(&d.f, "seed");
  double share, least;
  if (!mi_one_number(mi_frame_value(&d.f, "min_prevalence"), &share) || share < 0 || share > 1)
    mi_input_error("min_prevalence", NULL, "`min_prevalence` must be a single number from 0 to 1.");
  if (!mi_one_number(mi_frame_value(&d.f, "min_controls"), &least) || !mi_isfinite(least) || floor(least) != least || least < 1)
    mi_input_error("min_controls", NULL, "`min_controls` must be a single whole number at least 1.");

  // The batches, and the controls: the samples of one group.
  int            n = d.n, D = d.D, batched = !IS_NULL(mi_frame_value(&d.f, "batch"));
  const mi_node *v;
  mi_factor_t    g;
  if (batched) read_batches(&d);
  else {
    static const char *ALL[] = { "all" };
    memset(&d.b, 0, sizeof(d.b));
    d.b.n = n; d.b.levels = ALL; d.b.na_level = -1;
    d.B   = d.b.n_levels = 1;
    d.b.code = mi_int_alloc((size_t) n);
    memset(d.b.code, 0, (size_t) n * sizeof(int));
  }
  v = mi_values_of(&d.f, "groups", NO_DATA);
  mi_none_missing(&d.f, v, "groups", "`groups`", mi_of_one(&d.f, "groups"), mi_text(GIVE_ALL, "group"));
  mi_groups_read(v, "groups", &g);

  const char *const *text = mi_labels(v), *who = mi_is_atomic(control) && control->n == 1 ? mi_labels(control)[0] : NULL;
  int *ctrl = mi_int_alloc((size_t) n), *nc = mi_int_alloc((size_t) d.B), n_ctrl = 0, B = d.B, m = 0;
  memset(nc, 0, (size_t) B * sizeof(int));
  for (int s = 0; s < n; s++) {
    ctrl[s] = who && text[s] && strcmp(text[s], who) == 0;
    n_ctrl += ctrl[s];
    nc[d.b.code[s]] += ctrl[s];
  }
  if (!n_ctrl) {
    mi_names_t all = { NULL, 0, 0 };
    if (mi_node_inherits(v, "factor")) for (size_t k = 0; k < mi_node_attr(v, "levels")->n; k++) mi_names_add(&all, mi_node_attr(v, "levels")->v.s[k]);
    else {
      const char **sorted = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
      for (int s = 0; s < n; s++) sorted[s] = text[s];
      qsort(sorted, (size_t) n, sizeof(char *), mi_cmp_text);
      for (int s = 0; s < n; s++) mi_names_add(&all, sorted[s]);
    }
    mi_input_error("control", NULL, "`control` must be one of the values of `groups`: %s.", mi_name_list(all.s, all.n));
  }
  if (n_ctrl == n) mi_input_error("groups", NULL, "Every sample is a control: `groups` must have cases too, samples whose group is not '%s'.", who);
  const char *few = "", *counts = "";
  for (int k = 0; k < B; k++) if (nc[k] < least) {
    if (m < 10) few = mi_text("%s%s'%s'", few, m ? ", " : "", d.b.levels[k]);
    counts = mi_text("%s%s%d", counts, m++ ? ", " : "", nc[k]);
  }
  if (m > 10) few = mi_text("%s, and %d more", few, m - 10);
  if (m) mi_input_error(batched ? "batch" : "groups", NULL, "Each batch needs at least %s controls (`min_controls`); %s fewer: %s (%s). Remove %s, or lower "
                        "`min_controls`: a percentile of few controls is coarse.", mi_as_character(least), m == 1 ? "this one has" : "these have", few, counts, m == 1 ? "it" : "them");

  // The kernel; and the features that any batch keeps.
  da_table_t tab;
  double    *ends = dt_doubles((size_t) B);
  mi_node   *kept = mi_node_new(mi_result_pool(), MI_T_LOGICAL, cells_of(&d));
  by_feature(&d, NORM_PERCENT, 0, &tab);
  make_room(&d, 0);
  percentile_norm(&tab, d.b.code, ctrl, B, share, (uint64_t) (int64_t) d.f.seed, NULL, d.f.cpus, d.adjusted, kept->v.i, d.before, d.after, d.overall, ends);
  int *at = mi_int_alloc((size_t) D), dims[2] = { D, B };
  m = 0;
  for (int j = 0; j < D; j++) for (int k = 0; k < B; k++) if (kept->v.i[j + (size_t) k * (size_t) D]) { at[m++] = j; break; }
  if (!m) mi_input_error("min_prevalence", NULL, "No feature is kept: none is non-zero in at least `min_prevalence` of a batch's controls or cases. Lower `min_prevalence`.");

  mi_set(kept, "dim", mi_ints(dims, 2));
  mi_set(kept, "dimnames", mi_two_names(d.features, mi_strings(d.b.levels, B)));
  return finish(&d, "percentile_norm", at, m, mi_list(4,
    "control", mi_node_inherits(control, "factor") ? mi_string(who) : mi_result_node(control),
    "groups",  mi_named(mi_node_copy(mi_result_pool(), v), d.samples),
    "batch",   mi_named(mi_factor_node(&d.b), d.samples),
    "kept",    kept), NULL);
}


//======================================================
// batch_correct()
//======================================================
static mi_node *run_batch_correct (const mi_node *args) {

  mi_frame_t f;
  mi_frame_begin(&f, "batch_correct", args);
  const mi_node *method = mi_frame_value(&f, "method"), *counts = mi_frame_value(&f, "counts"), *formula = mi_frame_value(&f, "formula");
  if (!method) mi_input_error("method", NULL, "`method` is required: the batch correction method, one of combat, combat_seq, conqur, mmuphin, percentile_norm.");
  const char *id    = mi_match_row(method, "method", "BATCH_CORRECTIONS", NULL);
  int         plain = strcmp(id, "percentile_norm") == 0;   // It keeps no covariates.
  if (plain && !IS_NULL(formula))
    mi_input_error("formula", NULL, "`formula` is not used by Percentile Normalization (`method = \"percentile_norm\"`), which keeps no covariates: leave it out.");
  size_t   n = 0, dots = f.dots ? f.dots->n : 0;
  mi_node *own = mi_node_new(NULL, MI_T_LIST, dots + 4);
  if (counts) mi_node_set(NULL, own, n++, "counts", (mi_node *) counts);
  mi_node_set(NULL, own, n++, "batch", (mi_node *) mi_frame_value(&f, "batch"));
  if (!plain) mi_node_set(NULL, own, n++, "formula", (mi_node *) formula);
  // (The method is given the metadata, though nobody gave this function any: `.found`.)
  const mi_node *data = mi_frame_value(&f, "data");
  if (data && mi_node_attr(data, ".found")) {
    mi_node *given = mi_node_wrap(NULL, data->type, data->v.any, data->n);
    for (int k = 0; k < data->n_attr; k++) if (strcmp(data->attr_name[k], ".found") != 0) mi_node_set_attr(NULL, given, data->attr_name[k], data->attr[k]);
    data = given;
  }
  mi_node_set(NULL, own, n++, "data", (mi_node *) data);
  for (size_t k = 0; k < dots; k++) mi_node_set(NULL, own, n++, mi_node_attr(f.dots, "names")->v.s[k], f.dots->v.list[k]);
  mi_node_attr(own, "names")->n = own->n = n;
  if (f.no_keys) mi_node_set_attr(NULL, own, ".no_keys", (mi_node *) f.no_keys);   // (For the error of a call without `batch`.)
  return mi_call(id, own, NULL);
}


//======================================================
// The functions' arguments, in R's order.
//======================================================
#define FIRST MI_ARG("counts"), MI_ARG("batch"), MI_ARG_NULL("formula"), MI_ARG_NULL("data")
static const mi_arg_t ARGS_CORRECT[] = {
  MI_ARG("counts"), MI_ARG("method"), MI_ARG_NULL("batch"), MI_ARG_NULL("formula"), MI_ARG_NULL("data"), MI_ARG("..."), MI_ARGS_END };

static const mi_arg_t ARGS_COMBAT[] = {
  FIRST, MI_ARG_INT("margin", 1), MI_ARG_STR("norm", "none"), MI_ARG_STR("pseudocount", "auto"), MI_ARG_LGL("parametric", 1), MI_ARG_LGL("mean_only", 0), MI_ARG_NULL("ref_batch"),
  MI_ARG_DBL("tol", 1e-4), MI_ARG_INT("max_iters", 1000), MI_ARG_CPUS, MI_ARGS_END };

static const mi_arg_t ARGS_COMBAT_SEQ[] = {
  FIRST, MI_ARG_INT("margin", 1), MI_ARG_LGL("shrink", 0), MI_ARG_LGL("shrink_disp", 0), MI_ARG_NULL("n_shrink_features"), MI_ARG_INT("seed", 0), MI_ARG_CPUS, MI_ARGS_END };

static const mi_arg_t ARGS_MMUPHIN[] = {
  FIRST, MI_ARG_INT("margin", 1), MI_ARG_LGL("zero_inflation", 1), MI_ARG_STR("pseudocount", "auto"), MI_ARG_DBL("tol", 1e-4), MI_ARG_INT("max_iters", 1000), MI_ARG_CPUS,
  MI_ARGS_END };

#define LAST MI_ARG_DBL("delta", 0.4999), MI_ARG_SEQ("taus", 0.005, 0.995, 0.005), MI_ARG_LGL("libsize", 0), MI_ARG_INT("n_folds", 10), MI_ARG_INT("seed", 0), MI_ARG_CPUS, MI_ARGS_END
static const mi_arg_t ARGS_CONQUR[] = {
  FIRST, MI_ARG_NULL("ref_batch"), MI_ARG_INT("margin", 1), MI_ARG_LGL("logistic_lasso", 0), MI_ARG_STR("quantile_type", "standard"), MI_ARG_LGL("simple_match", 0),
  MI_ARG_STR("lambda_quantile", "2p/n"), MI_ARG_LGL("interpolate", 0), LAST };

static const mi_arg_t ARGS_TUNE[] = {
  FIRST, MI_ARG_NULL("ref_batch"), MI_ARG_INT("margin", 1), MI_ARG_LGL("logistic_lasso", 0), MI_ARG_CHOICES("quantile_type", "standard lasso"), MI_ARG_FLAGS("simple_match"),
  MI_ARG_STR("lambda_quantile", "2p/n"), MI_ARG_LGL("interpolate", 0), MI_ARG_SEQ("prevalence", 0, 1, 0.1), LAST };

static const mi_arg_t ARGS_PERCENTILE[] = {
  MI_ARG("counts"), MI_ARG_NULL("batch"), MI_ARG("groups"), MI_ARG("control"), MI_ARG_NULL("data"), MI_ARG_DBL("min_prevalence", 0.3),
  MI_ARG_INT("min_controls", 10), MI_ARG_INT("margin", 1), MI_ARG_INT("seed", 0), MI_ARG_CPUS, MI_ARGS_END };

const mi_fn_t FNS_BATCH[] = {
  { "batch_correct",   run_batch_correct,   ARGS_CORRECT },
  { "combat",          run_combat,          ARGS_COMBAT },
  { "combat_seq",      run_combat_seq,      ARGS_COMBAT_SEQ },
  { "mmuphin",         run_mmuphin,         ARGS_MMUPHIN },
  { "conqur",          run_conqur,          ARGS_CONQUR },
  { "conqur_tune",     run_conqur_tune,     ARGS_TUNE },
  { "percentile_norm", run_percentile_norm, ARGS_PERCENTILE },
  { NULL, NULL, NULL }
};
