// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// deseq2() and deseq2_lrt() by name (plans/core_call.md, "Family B6, as
// built"). Ported from mieco's own R code (MIT, the owner's): R/deseq2.r, whose
// functions are named at each part. The numbers are deseq2.c's and
// deseq2_steps.c's.

#include "da_model.h"
#include "call.h"
#include "call_tables.h"
#include "da_tests.h"
#include "deseq2.h"
#include "dist.h"
#include "linalg.h"
#include "stats.h"

#define LOG2 0.693147180559945309417232121458   // log(2)

enum { TWO_SIDED, EQUIVALENCE, GREATER, LESS };

static double *doubles (size_t n) { return (double *) mi_alloc(n + 1, sizeof(double)); }
static int    *ints    (size_t n) { return (int *)    mi_alloc(n + 1, sizeof(int)); }

// The dispersions' gene-wise pass (C_deseq2_gene).
typedef struct { double *base_mean, *base_var, *disp; int *zero; } gene_t;

static void gene_pass (const deseq2_data_t *d, int cpus, gene_t *a) {
  size_t D = (size_t) d->tab->D;
  a->base_mean = doubles(D);
  a->base_var  = doubles(D);
  a->disp      = doubles(D);
  a->zero      = ints(D);
  deseq2_gene(d, cpus, a->base_mean, a->base_var, a->disp, a->zero, doubles(D), ints(D));
}

// The fits (C_deseq2_fit), of K contrasts and perhaps a reduced design.
static void fit_pass (const deseq2_data_t *d, const double *disp, const double *log_trend, const double *prior, const double *X0, int P0,
                      const double *C, int K, int cpus, deseq2_fit_t *o) {
  size_t D = (size_t) d->tab->D, P = (size_t) d->P;
  memset(o, 0, sizeof(*o));
  o->disp_map    = doubles(D);
  o->dispersion  = doubles(D);
  o->beta        = doubles(D * P);
  o->se          = doubles(D * P);
  o->contrast    = doubles(D * (size_t) K);
  o->contrast_se = doubles(D * (size_t) K);
  o->deviance    = doubles(D);
  o->max_cooks   = doubles(D);
  o->disp_outlier = ints(D);
  o->converged   = ints(D);
  o->iter        = ints(D);
  o->n_replace   = ints(D);
  o->iter_map    = ints(D);
  o->n_above     = ints(D);
  if (X0) { o->deviance0 = doubles(D); o->converged0 = ints(D); }
  if (prior[4] != 0) o->cooks = doubles(D * (size_t) d->tab->n);
  deseq2_fit(d, disp, log_trend, log_trend == NULL, prior, X0, P0, C, K, cpus, o);
}

// A dense table of n samples by m features as one by feature.
static void dense_table (const double *K, int n, int m, da_table_t *t) {
  t->n    = n;
  t->D    = m;
  t->fpos = ints((size_t) m + 1);
  t->fsam = ints((size_t) n * (size_t) m);
  t->fval = doubles((size_t) n * (size_t) m);
  t->z0   = doubles((size_t) n);
  int e = 0;
  for (int i = 0; i < n; i++) t->z0[i] = 0;
  for (int f = 0; f < m; f++) {
    t->fpos[f] = e;
    for (int i = 0; i < n; i++, K++) if (*K != 0) { t->fsam[e] = i; t->fval[e++] = *K; }
  }
  t->fpos[m] = e;
}

static double *logs (const double *x, int n) {
  double *y = doubles((size_t) n);
  for (int i = 0; i < n; i++) y[i] = log(x[i]);
  return y;
}


//======================================================
// The size factors.
//======================================================
// deseq2_iterate_sf(): from size factors of 1, alternately the dispersions of
// the intercept-only model (gene-wise, the trend, MAP) and an update of the
// size factors, until these change by less than 1e-7 in log, at most 30 times.
static double *iterate_factors (const da_table_t *tab, int mean, int cpus) {
  int     n = tab->n, D = tab->D;
  double *sf = doubles((size_t) n), *new = doubles((size_t) n), *X = doubles((size_t) n), *values = doubles((size_t) D), coef[2], v[2];
  deseq2_sample_totals(tab, sf);
  for (int i = 0; i < n; i++) if (sf[i] <= 0) mi_input_error("norm", NULL, "norm = 'iterate' needs every sample to have a non-zero count.");
  for (int i = 0; i < n; i++) sf[i] = X[i] = 1;
  const double  ctl[] = { 1e-8, n > 10 ? n : 10, 0.5, 1e-6 / (LOG2 * LOG2), 1e-8, 100, 1 };
  deseq2_data_t d     = { tab, sf, X, 1, ctl };
  for (int it = 0; it < 30; it++) {
    gene_t       a;
    deseq2_fit_t b;
    gene_pass(&d, cpus, &a);
    if (deseq2_trend(a.disp, a.base_mean, a.zero, D, mean, coef, values) == DESEQ2_TREND_NONE)
      mi_input_error(NULL, NULL, "Every gene-wise dispersion estimate is below 1e-7 (no counts vary more than Poisson): DESeq2 can't fit a trend.");
    deseq2_prior(a.disp, values, a.zero, D, n - 1, &v[0], &v[1]);
    const double prior[] = { v[1], 2 * sqrt(v[0]), INFINITY, INFINITY, 0, 0 };
    fit_pass(&d, a.disp, logs(values, D), prior, NULL, 0, NULL, 0, cpus, &b);
    for (int f = 0; f < D; f++) if (a.zero[f]) a.base_mean[f] = NAN;
    deseq2_iterate_sf(tab, sf, b.dispersion, a.base_mean, 0.95, new);
    double most = 0;
    for (int i = 0; i < n; i++) {
      double by = fabs(log(new[i]) - log(sf[i]));
      if (by > most) most = by;
      sf[i] = new[i];
    }
    if (most < 1e-7) break;
  }
  return sf;
}

// `norm`: size factors, or how to compute them. *name gets what a result calls
// it, `sf` the factors, but for "iterate" (NULL).
static double *size_factors (mi_frame_t *f, const mi_da_input_t *in, const char **name) {

  static const char *const MSG = "`norm` must be 'rle_poscounts', 'rle', 'css', 'tmm', 'gmpr', 'iterate', or a vector of size factors.";
  static const int         CODES[] = { NORM_RLE_POSCOUNTS, NORM_RLE, NORM_CSS, NORM_TMM, NORM_GMPR };
  const mi_node *x = mi_frame_value(f, "norm");
  if (mi_is_numeric(x)) {
    const double *v = mi_doubles(x);
    int ok = x->n == (size_t) in->n;
    for (int i = 0; i < in->n && ok; i++) ok = mi_isfinite(v[i]) && v[i] > 0;
    if (!ok) mi_input_error(NULL, NULL, "Size factors given as `norm` must be positive, one per sample.");
    *name = "given";
    return (double *) v;
  }
  int k = mi_da_word(f, "norm", "rle_poscounts rle css tmm gmpr iterate", MSG);
  *name = mi_word("rle_poscounts rle css tmm gmpr iterate", k);
  if (k == 5) return NULL;
  return mi_da_factors(f, in, CODES[k], NULL);
}


//======================================================
// The reduced design of a likelihood ratio test
// (deseq2_reduced(), deseq2_lrt_label(),
// deseq2_lrt_column()).
//======================================================
typedef struct { mi_design_t x; const char *label; int column; } reduced_t;

static void read_reduced (const mi_frame_t *f, const mi_da_model_t *m, reduced_t *r) {

  static const char *const MSG = "`reduced` must be a formula, such as `~ 1`.";
  const mi_node   *x = mi_frame_value(f, "reduced"), *data = m->lm.data;
  mi_formula_err_t err = { 0 };
  mi_formula_t     fo;
  if (x->type == MI_T_NULL) mi_input_error(NULL, NULL, "`deseq2_lrt()` needs `reduced`, a formula nested in `formula`, such as `~ 1`.");
  const char *text = NULL;
  if (x->type == MI_T_FORMULA) {
    char *s = (char *) mi_text("%s", x->v.s[0]);
    for (char *c = s; *c; c++) if (*c == '\n') *c = ' ';
    text = s;
    if (!mi_formula_parse(s, &fo, &err) && fo.lhs) { fo.lhs = NULL; text = mi_formula_text(&fo); }
  }
  else if (x->type == MI_T_STRING && x->n == 1 && x->v.s[0]) {
    if (mi_formula_read(x->v.s[0], data, MSG, &fo, &err)) {
      err.arg = "reduced";
      mi_formula_raise(&err);
    }
    text = mi_formula_text(&fo);
  }
  if (!text) mi_input_error("reduced", NULL, "%s", MSG);
  mi_da_matrix(text, data, "reduced", &r->x);

  int n = m->n, P = m->P, P0 = r->x.p;
  if (P0 >= P) mi_input_error("reduced", NULL, "`reduced` must have fewer design columns than `formula`.");
  if (mi_da_rank(r->x.x, n, P0) < P0) mi_input_error("reduced", NULL, "The reduced design is rank deficient.");
  double *both = doubles((size_t) n * (size_t) (P + P0));
  memcpy(both, m->X, (size_t) n * (size_t) P * sizeof(double));
  if (P0) memcpy(both + (size_t) n * (size_t) P, r->x.x, (size_t) n * (size_t) P0 * sizeof(double));
  if (mi_da_rank(both, n, P + P0) > P) mi_input_error("reduced", NULL, "`reduced` must be nested in `formula`.");

  // The last column not in the reduced design (DESeq2 reports the design's
  // last coefficient), and the terms that this drops.
  const mi_terms_t *all = &m->lm.d.terms;
  mi_terms_t        t;
  mi_formula_opts_t o;
  mi_formula_own(&o, NULL, 0);
  if (mi_formula_parse(text, &fo, &err) || mi_formula_terms(&fo, data, &o, &t, &err)) mi_formula_raise(&err); // # nocov: made above
  r->label = "";
  const char *cols = "";
  for (int j = 0; j < P; j++) {
    int k = 0;
    while (k < P0 && strcmp(r->x.columns[k], m->columns[j]) != 0) k++;
    if (k < P0) continue;
    r->column = j;
    cols      = mi_text("%s%s%s", cols, *cols ? " + " : "", m->columns[j]);
  }
  for (int j = 0; j < all->n_terms; j++) {
    int k = 0;
    while (k < t.n_terms && strcmp(t.terms[k].label, all->terms[j].label) != 0) k++;
    if (k == t.n_terms) r->label = mi_text("%s%s%s", r->label, *r->label ? " + " : "", all->terms[j].label);
  }
  if (!*r->label) r->label = cols;  // # nocov: a reparametrized term
}


//======================================================
// The tests.
//======================================================

// deseq2_wald(): statistics and p-values of estimates and standard errors
// (log2), against `t` with `alternative`.
static void wald (double est, double se, double t, int alternative, double *stat, double *p) {
#define UPPER(x) mi_pnorm(x, 0, 1, 0, 0)
#define LOWER(x) mi_pnorm(x, 0, 1, 1, 0)
#define MOST(a, b) (mi_isnan(a) || (a) > (b) ? (a) : (b))    // pmax(), pmin() of a
#define LEAST(a, b) (mi_isnan(a) || (a) < (b) ? (a) : (b))   // number and a constant
  double up = (est - t) / se, lo = (est + t) / se;
  if (t == 0 && alternative == TWO_SIDED) { *stat = est / se; *p = 2 * LOWER(-fabs(*stat)); }
  else if (alternative == TWO_SIDED) {
    double z = (fabs(est) - t) / se;
    *stat = (est > 0 ? 1 : est < 0 ? -1 : est) * MOST(z, 0);
    *p    = LEAST(2 * UPPER(z), 1);
  }
  else if (alternative == EQUIVALENCE) {
    double a = LOWER(up), b = UPPER(lo), z = LEAST(t - est, est + t) / se;
    *p    = MOST(a, b);
    *stat = MOST(z, 0);
  }
  else if (alternative == GREATER) { *stat = MOST(up, 0);  *p = UPPER(up); }
  else                             { *stat = LEAST(lo, 0); *p = LOWER(lo); }
#undef UPPER
#undef LOWER
#undef MOST
#undef LEAST
}

// deseq2_relevel(): the design with the contrast's variable releveled to its
// reference level, and the column of its treatment level.
static int relevel (const mi_da_model_t *m, const mi_da_contrast_t *ct, mi_design_t *x) {
  const mi_node *data = m->lm.data, *v = mi_data_column(data, ct->var), *lev = mi_node_attr(v, "levels");
  int            L = (int) lev->n, k = 1, *to = ints((size_t) L), *code = ints(v->n);
  const char   **levels = (const char **) mi_alloc((size_t) L + 1, sizeof(char *));
  levels[0] = ct->ref;
  for (int l = 0; l < L; l++) {
    int is_ref = lev->v.s[l] && strcmp(lev->v.s[l], ct->ref) == 0;
    to[l] = is_ref ? 0 : k;
    if (!is_ref) levels[k++] = lev->v.s[l];
  }
  for (size_t i = 0; i < v->n; i++) code[i] = v->v.i[i] == MI_NA_INT ? -1 : to[v->v.i[i] - 1];
  mi_factor_t g = { (int) v->n, code, L, levels, 0, NULL, -1 };
  mi_node    *own = mi_df_new(mi_df_rows(data));
  for (size_t c = 0; c < data->n; c++) mi_df_add(own, mi_data_name(data, (int) c), data->v.list[c]);
  mi_df_add(own, ct->var, mi_factor_node(&g));
  mi_da_matrix(m->lm.formula, own, "formula", x);
  const char *nm = mi_text("%s%s", mi_name_code(ct->var), ct->trt);
  int         j  = 0;
  while (j < x->p && strcmp(x->columns[j], nm) != 0) j++;
  return j;
}

// What the outliers' replacement changed: the features, and their counts.
typedef struct { int m, *at; double *K; } replaced_t;

static double *some_rows (const double *x, int D, int P, const replaced_t *r) {
  double *y = doubles((size_t) r->m * (size_t) P);
  for (int j = 0; j < P; j++) for (int k = 0; k < r->m; k++) y[(size_t) j * (size_t) r->m + (size_t) k] = x[(size_t) j * (size_t) D + (size_t) (r->at[k] - 1)];
  return y;
}
static void put_rows (double *x, int D, int P, const replaced_t *r, const double *y) {
  for (int j = 0; j < P; j++) for (int k = 0; k < r->m; k++) x[(size_t) j * (size_t) D + (size_t) (r->at[k] - 1)] = y[(size_t) j * (size_t) r->m + (size_t) k];
}
static void put_ints (int *x, const replaced_t *r, const int *y) { for (int k = 0; k < r->m; k++) x[r->at[k] - 1] = y[k]; }

// deseq2_shrink(): apeglm-style shrinkage of one table's coefficient `j` (-1:
// the contrast's, as the coefficient of the design releveled to its reference);
// refitted features use their replaced counts. Returns the prior's scale.
static double shrink (const deseq2_data_t *d, const double *est, const double *se, int j, const deseq2_fit_t *B, const mi_da_contrast_t *ct,
                      const mi_da_model_t *m, const replaced_t *r, int cpus, double *map, double *sd) {

  int     D = d->tab->D, P = d->P, n = m->n;
  double *b = doubles((size_t) D), *s = doubles((size_t) D), *beta = B->beta;
  for (int f = 0; f < D; f++) { b[f] = est[f] * LOG2; s[f] = se[f] * LOG2; }
  double        scale = deseq2_prior_scale(b, s, D);
  deseq2_data_t own   = *d;

  if (j < 0) {
    mi_design_t x;
    la_qr_t     q;
    double     *t = doubles((size_t) D * (size_t) P), *y = doubles((size_t) n * (size_t) D), *coef = doubles((size_t) P);
    j     = relevel(m, ct, &x);
    own.X = x.x;
    for (int k = 0; k < P; k++) for (int f = 0; f < D; f++) t[(size_t) f * (size_t) P + (size_t) k] = beta[(size_t) k * (size_t) D + (size_t) f];
    la_matmul(m->X, n, P, t, D, y);
    la_qr_new(&q, x.x, n, P, 1e-7);
    beta = doubles((size_t) D * (size_t) P);
    for (int f = 0; f < D; f++) {
      int ok = mi_isfinite(B->beta[f]);
      la_qr_coef(&q, y + (size_t) f * (size_t) n, MI_NA_REAL, coef);
      for (int k = 0; k < P; k++) beta[(size_t) k * (size_t) D + (size_t) f] = ok ? coef[k] : NAN;
    }
  }

  deseq2_shrink(&own, beta, B->dispersion, j + 1, scale, cpus, map, sd);
  if (r->m) {
    da_table_t t;
    double    *map2 = doubles((size_t) r->m), *sd2 = doubles((size_t) r->m);
    dense_table(r->K, n, r->m, &t);
    own.tab = &t;
    deseq2_shrink(&own, some_rows(beta, D, P, r), some_rows(B->dispersion, D, 1, r), j + 1, scale, cpus, map2, sd2);
    put_rows(map, D, 1, r, map2);
    put_rows(sd,  D, 1, r, sd2);
  }
  for (int f = 0; f < D; f++) { map[f] /= LOG2; sd[f] /= LOG2; }
  return scale;
}


//======================================================
// deseq2() and deseq2_lrt() (deseq2_fit()).
//======================================================
static mi_node *fit (mi_frame_t *f, int lrt) {

  static const char *const COUNTS[] = { "counts", NULL }, *const VARS[] = { "groups", "formula", NULL };
  mi_da_input_t in;
  memset(&in, 0, sizeof(in));
  mi_lm_term(f);
  mi_check_arg(f, "counts");
  mi_check_arg(f, "margin");
  mi_na_rule(f, COUNTS, VARS, 0);
  mi_check_arg(f, "cpus");
  mi_check_arg(f, "counts");   // (Those of the samples kept.)
  mi_check_arg(f, "margin");
  mi_check_values(f, MI_V_NUMERIC | MI_V_FINITE | MI_V_NONNEG);
  const mi_node *x = f->counts.values;
  int whole = 1, any = 0;
  for (size_t k = 0; k < x->n; k++) {
    if (x->type == MI_T_DOUBLE) { whole &= x->v.d[k] == nearbyint(x->v.d[k]); any |= x->v.d[k] != 0; }
    else any |= x->v.i[k] != 0;
  }
  if (!whole) mi_input_error(NULL, NULL, "DESeq2 models counts: `counts` must be whole numbers (not proportions or normalized values).");
  if (!any)   mi_input_error(NULL, NULL, "Every feature is zero in every sample.");
  mi_da_names(f, &in);
  int D = in.D, n = in.n;

  int    cooks = mi_flag_arg(f, "cooks"), refit = mi_flag_arg(f, "refit_outliers"), filter = mi_flag_arg(f, "independent_filter");
  double min_rep, thr = 0;
  MI_DA_NUMBER(f, "alpha", in.alpha, in.alpha > 0 && in.alpha < 1, "`alpha` must be a single number strictly between 0 and 1.");
  in.p_adjust  = mi_pairwise_method(f, 1, 1);
  int mean     = mi_da_word(f, "fit_type", "parametric mean", "`fit_type` must be 'parametric', 'mean'.");
  int alternative = lrt ? TWO_SIDED : mi_da_word(f, "alternative", "two.sided equivalence greater less",
                                                 "`alternative` must be 'two.sided', 'equivalence', 'greater', 'less'.");
  int shrunk   = mi_da_word(f, "shrink", "none apeglm", "`shrink` must be 'none', 'apeglm'.");
  MI_DA_NUMBER(f, "min_replicates", min_rep, min_rep >= 1 && (!mi_isfinite(min_rep) || min_rep == nearbyint(min_rep)),
               "`min_replicates` must be a whole number of at least 1, or Inf.");
  if (!lrt) MI_DA_NUMBER(f, "lfc_threshold", thr, mi_isfinite(thr) && thr >= 0, "`lfc_threshold` must be a single non-negative number.");
  if (alternative == EQUIVALENCE && thr == 0)
    mi_input_error("alternative", NULL, "`alternative = \"equivalence\"` needs a positive `lfc_threshold`.");


  //--------------------------------------------------------
  // The designs, and the size factors.
  //--------------------------------------------------------
  mi_da_model_t    m;
  mi_da_contrast_t ct;
  reduced_t        red;
  memset(&red, 0, sizeof(red));
  mi_da_formula(f, 1, &m);
  if (m.lm.rnd.found) mi_input_error("formula", NULL, "deseq2() fits fixed effects only: `formula` must not have `(1 | ...)`.");
  mi_da_model(f, &in, "DESeq2", 0, &m);
  int P = m.P;
  if (mi_da_rank(m.X, n, P) < P)
    mi_input_error("formula", NULL, "The design is rank deficient: some of its columns are combinations of others. Remove the redundant terms from `formula`.");

  // Each sample's cell: its distinct row of the design (deseq2_cells()).
  int *cell = ints((size_t) n), *cell_n = ints((size_t) n), n_cells = 0;
  for (int i = 0; i < n; i++) {
    int s = 0, same = 0;
    for (; s < i && !same; s++) {
      same = 1;
      for (int j = 0; j < P && same; j++) same = m.X[(size_t) j * (size_t) n + (size_t) i] == m.X[(size_t) j * (size_t) n + (size_t) s];
    }
    cell[i] = same ? cell[s - 1] : n_cells;
    if (!same) cell_n[n_cells++] = 0;
    cell_n[cell[i]]++;
  }

  if (lrt) read_reduced(f, &m, &red);
  int by_contrast = mi_da_contrast(f, &m, &ct);
  const char *norm;
  double     *sf = size_factors(f, &in, &norm);

  da_table_t tab;
  init_n_ptrs(10);
  da_table_set(mi_table_matrix(&f->counts, f->margin), NORM_NONE, 0, f->cpus, &tab);
  free_all();
  if (!sf) sf = iterate_factors(&tab, mean, f->cpus);
  const double  ctl[] = { 1e-8, n > 10 ? n : 10, 0.5, 1e-6 / (LOG2 * LOG2), 1e-8, 100, n_cells == P };
  deseq2_data_t d     = { &tab, sf, m.X, P, ctl };


  //--------------------------------------------------------
  // Gene-wise dispersions, the trend, the prior, the fits.
  //--------------------------------------------------------
  gene_t       A;
  deseq2_fit_t B;
  double       coef[2], var_log, prior_var, *values = doubles((size_t) D), cutoff = mi_qf(0.99, P, n - P, 1, 0);
  gene_pass(&d, f->cpus, &A);
  int type = deseq2_trend(A.disp, A.base_mean, A.zero, D, mean, coef, values);
  if (type == DESEQ2_TREND_NONE)
    mi_input_error(NULL, NULL, "Every gene-wise dispersion estimate is below 1e-7 (no counts vary more than Poisson): DESeq2 can't fit a trend.");
  if (type == DESEQ2_TREND_MEAN && !mean)
    mi_warning("The dispersions' trend on the mean isn't captured by a0 + a1 / mean: using fit_type = \"mean\" instead (DESeq2 uses a local fit here).");
  mean = type == DESEQ2_TREND_MEAN;
  if (n - P <= 3)
    mi_warning("With %d residual degree%s of freedom (samples less design columns), the prior variance of the log dispersions is estimated by maximum "
               "likelihood; DESeq2 estimates it by simulation, so the two differ slightly.", n - P, n - P > 1 ? "s" : "");
  deseq2_prior(A.disp, values, A.zero, D, n - P, &var_log, &prior_var);

  int replacing = 0;
  for (int c = 0; c < n_cells; c++) replacing |= refit && cell_n[c] >= min_rep;
  const double prior[] = { prior_var, 2 * sqrt(var_log), cutoff, min_rep, 0, replacing };
  const double *C = by_contrast ? ct.vec : NULL;
  int           K = by_contrast;
  fit_pass(&d, A.disp, logs(values, D), prior, red.x.x, red.x.p, C, K, f->cpus, &B);

  // Outliers: replace and refit.
  int       *refitted = ints((size_t) D);
  replaced_t r = { 0, ints((size_t) D), NULL };
  for (int g = 0; g < D; g++) refitted[g] = 0;
  if (replacing) for (int g = 0; g < D; g++) if (B.n_replace[g] > 0) { r.at[r.m++] = g + 1; refitted[g] = 1; }
  if (r.m) {
    const double  prior1[] = { 0, 0, cutoff, min_rep, 1, 1 };
    double       *y = doubles((size_t) n), *work = doubles((size_t) n), *lt = doubles((size_t) r.m), *at = doubles((size_t) r.m);
    da_table_t    t;
    gene_t        A2;
    deseq2_fit_t  B2;
    deseq2_data_t d2 = d;
    r.K = doubles((size_t) n * (size_t) r.m);
    deseq2_columns(&tab, r.at, r.m, r.K);
    dense_table(r.K, n, r.m, &t);
    d2.tab = &t;
    fit_pass(&d2, some_rows(B.dispersion, D, 1, &r), NULL, prior1, NULL, 0, NULL, 0, f->cpus, &B2);
    for (int k = 0; k < r.m; k++) {
      double *col = r.K + (size_t) k * (size_t) n;
      for (int i = 0; i < n; i++) y[i] = col[i] / sf[i];
      double tm = mi_mean_trim(y, n, 0.2, work);
      for (int i = 0; i < n; i++) if (B2.cooks[(size_t) k * (size_t) n + (size_t) i] > cutoff && cell_n[cell[i]] >= min_rep) col[i] = trunc(tm * sf[i]);
    }

    dense_table(r.K, n, r.m, &t);
    gene_pass(&d2, f->cpus, &A2);
    for (int k = 0; k < r.m; k++) {
      lt[k] = log(deseq2_trend_at(coef, mean, A2.base_mean[k]));
      at[k] = exp(lt[k]);
    }
    fit_pass(&d2, A2.disp, lt, prior, red.x.x, red.x.p, C, K, f->cpus, &B2);
    put_rows(values,       D, 1, &r, at);
    put_rows(A.base_mean,  D, 1, &r, A2.base_mean);
    put_rows(A.disp,       D, 1, &r, A2.disp);
    put_ints(A.zero, &r, A2.zero);
    put_rows(B.disp_map,   D, 1, &r, B2.disp_map);
    put_rows(B.dispersion, D, 1, &r, B2.dispersion);
    put_ints(B.disp_outlier, &r, B2.disp_outlier);
    put_ints(B.converged,    &r, B2.converged);
    put_rows(B.beta,        D, P, &r, B2.beta);
    put_rows(B.se,          D, P, &r, B2.se);
    put_rows(B.contrast,    D, K, &r, B2.contrast);
    put_rows(B.contrast_se, D, K, &r, B2.contrast_se);
    put_rows(B.deviance,    D, 1, &r, B2.deviance);
    if (lrt) put_rows(B.deviance0, D, 1, &r, B2.deviance0);
  }


  //--------------------------------------------------------
  // The tests: a table per covariate.
  //--------------------------------------------------------
  int         *cook_out = ints((size_t) D), *use = ints((size_t) n), *some = ints((size_t) D), *cols = ints((size_t) P), T = 0;
  const char **covs = (const char **) mi_alloc((size_t) P + 1, sizeof(char *));
  for (int g = 0; g < D; g++) cook_out[g] = cooks && B.max_cooks[g] > cutoff && B.n_above[g] < 3;
  if (by_contrast) {
    // A feature that is zero in every sample of both levels has log2_fc 0.
    const mi_node *v = mi_data_column(m.lm.data, ct.var);
    for (int i = 0; i < n; i++) { const char *l = mi_label(v, (size_t) i); use[i] = l && (strcmp(l, ct.trt) == 0 || strcmp(l, ct.ref) == 0); }
    deseq2_nonzero(&tab, use, some);
    cols[T] = -1;
    covs[T++] = lrt ? red.label : ct.label;
  }
  else if (lrt) { cols[T] = red.column; covs[T++] = red.label; }
  else for (int j = 0; j < P; j++) if (j != m.intercept) { cols[T] = j; covs[T++] = m.columns[j]; }
  if (!T) mi_input_error("formula", NULL, "`formula` must have at least one term besides the intercept.");

  size_t  N = (size_t) D * (size_t) T;
  double *est = doubles(N), *se = doubles(N), *stat = doubles(N), *p = doubles(N), *padj = doubles(N), *map = doubles(N), *sd = doubles(N);
  double *cut = doubles((size_t) T), *scale = doubles((size_t) T), theta[DESEQ2_THETAS], rej[DESEQ2_THETAS];
  for (int k = 0; k < T; k++) {
    size_t        o = (size_t) k * (size_t) D;
    const double *b = cols[k] < 0 ? B.contrast    : B.beta + (size_t) cols[k] * (size_t) D;
    const double *s = cols[k] < 0 ? B.contrast_se : B.se   + (size_t) cols[k] * (size_t) D;
    for (int g = 0; g < D; g++) {
      est[o + g] = cols[k] < 0 && !some[g] && !A.zero[g] ? 0 : b[g] / LOG2;
      se[o + g]  = s[g] / LOG2;
      if (lrt) {
        stat[o + g] = B.deviance0[g] - B.deviance[g];
        p[o + g]    = mi_pchisq(stat[o + g], P - red.x.p, 0, 0);
      }
      else wald(est[o + g], se[o + g], thr, alternative, &stat[o + g], &p[o + g]);
      if (A.zero[g] || cook_out[g]) p[o + g] = MI_NA_REAL;
      if (A.zero[g]) est[o + g] = se[o + g] = stat[o + g] = MI_NA_REAL;
    }
    cut[k] = MI_NA_REAL;
    int at;
    if (filter) deseq2_filter(p + o, A.base_mean, D, in.alpha, mi_p_adjust_method(in.p_adjust), padj + o, &cut[k], theta, rej, &at);
    else        mi_adjust_runs(p + o, 1, D, D, 1, in.p_adjust, padj + o);
    if (shrunk) scale[k] = shrink(&d, est + o, se + o, cols[k], &B, &ct, &m, &r, f->cpus, map + o, sd + o);
  }

  mi_da_rows_t rows;
  mi_da_rows(&rows, &in, covs, T);
  mi_da_each(&rows, "base_mean", A.base_mean);
  mi_da_add_na(&rows, "log2_fc",    est);
  mi_da_add_na(&rows, "lfc_se",     se);
  mi_da_add_na(&rows, "stat",       stat);
  mi_da_add_na(&rows, "p_value",    p);
  mi_da_add_na(&rows, "p_adjusted", padj);
  mi_node *reject = mi_node_new(mi_result_pool(), MI_T_LOGICAL, N), *out = rows.df;
  for (int g = 0, i = 0; g < D; g++) for (int k = 0; k < T; k++) reject->v.i[i++] = padj[(size_t) k * (size_t) D + (size_t) g] < in.alpha;
  mi_df_add(out, "reject", reject);
  if (shrunk) {
    mi_da_add_na(&rows, "log2_fc_shrunk", map);
    mi_da_add_na(&rows, "lfc_se_shrunk",  sd);
  }

  static const char *const COEFS[] = { "a0", "a1" }, *const MEAN[] = { "mean" };
  double *lm = doubles((size_t) D);
  for (int g = 0; g < D; g++) lm[g] = log2(A.base_mean[g]);
#define SET(name, value) mi_set(out, name, value)
  mi_da_set_model(f, out, &m);
  SET("norm",             mi_string(norm));
  SET("size_factors",     mi_da_by_sample(sf, &in));
  SET("fit_type",         mi_string(mean ? "mean" : "parametric"));
  SET("trend",            mi_named_dbls(coef, mean ? 1 : 2, mean ? MEAN : COEFS));
  SET("prior_var",        mi_dbl(prior_var));
  SET("shrink_scale",     shrunk ? mi_named_dbls(scale, T, covs) : NULL);
  SET("test",             mi_string(lrt ? "lrt" : "wald"));
  SET("alpha",            mi_dbl(in.alpha));
  SET("p_adjust",         mi_string(in.p_adjust));
  SET("filter_threshold", mi_named_dbls(cut, T, covs));
  SET("log_base",         mi_dbl(2));
  SET("dispersion",       mi_da_by_feature(B.dispersion, &in));
  SET("disp_gene",        mi_da_by_feature(A.disp, &in));
  SET("disp_trend",       mi_da_by_feature(values, &in));
  SET("disp_map",         mi_da_by_feature(B.disp_map, &in));
  SET("disp_outlier",     mi_da_flags(B.disp_outlier, &in));
  SET("cooks_outlier",    mi_da_flags(cook_out, &in));
  SET("refitted",         mi_da_flags(refitted, &in));
  SET("converged",        mi_da_flags(B.converged, &in));
  SET("mean",             mi_da_by_feature(lm, &in));
  SET("n_samples",        mi_int(n));
#undef SET
  mi_da_end(f, out, "deseq2", norm);
  return out;
}

static const mi_arg_t ARGS_DESEQ2[] = {
  MI_ARG("counts"), MI_ARG_NULL("formula"), MI_ARG_NULL("data"), MI_ARG_NULL("groups"), MI_ARG_NULL("term"), MI_ARG_NULL("contrast"),
  MI_ARG_INT("margin", 1), MI_ARG_STR("norm", "rle_poscounts"), MI_ARG_STR("fit_type", "parametric"), MI_ARG_LGL("cooks", 1), MI_ARG_LGL("refit_outliers", 1),
  MI_ARG_INT("min_replicates", 7), MI_ARG_LGL("independent_filter", 1), MI_ARG_DBL("alpha", 0.05), MI_ARG_STR("p_adjust", "BH"),
  MI_ARG_DBL("lfc_threshold", 0), MI_ARG_STR("alternative", "two.sided"), MI_ARG_STR("shrink", "none"), MI_ARG_NULL("split"),
  MI_ARG_CHOICES("split_adjust", "all level"), MI_ARG_CPUS, MI_ARGS_END };

static const mi_arg_t ARGS_LRT[] = {
  MI_ARG("counts"), MI_ARG_NULL("formula"), MI_ARG_NULL("data"), MI_ARG_NULL("groups"), MI_ARG_NULL("term"), MI_ARG_FORMULA("reduced", "~1"),
  MI_ARG_NULL("contrast"), MI_ARG_INT("margin", 1), MI_ARG_STR("norm", "rle_poscounts"), MI_ARG_STR("fit_type", "parametric"), MI_ARG_LGL("cooks", 1),
  MI_ARG_LGL("refit_outliers", 1), MI_ARG_INT("min_replicates", 7), MI_ARG_LGL("independent_filter", 1), MI_ARG_DBL("alpha", 0.05),
  MI_ARG_STR("p_adjust", "BH"), MI_ARG_STR("shrink", "none"), MI_ARG_NULL("split"), MI_ARG_CHOICES("split_adjust", "all level"), MI_ARG_CPUS, MI_ARGS_END };

static mi_node *run (const char *fn, const mi_node *args, int lrt) {
  mi_frame_t f;
  mi_frame_begin(&f, fn, args);
  return mi_split_given(&f) ? mi_split_run(&f) : fit(&f, lrt);
}
static mi_node *run_deseq2 (const mi_node *args) { return run("deseq2", args, 0); }
static mi_node *run_lrt    (const mi_node *args) { return run("deseq2_lrt", args, 1); }

const mi_fn_t FNS_DESEQ2[] = {
  { "deseq2",     run_deseq2, ARGS_DESEQ2 },
  { "deseq2_lrt", run_lrt,    ARGS_LRT },
  { NULL, NULL, NULL }
};
