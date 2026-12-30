// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The models of differential abundance by name: the design, its contrasts and
// the results' rows (da_model.h). Ported from mieco's own R code (MIT, the
// owner's): da_design() of R/da_design.r, deseq2_contrast() of R/deseq2.r,
// c_sample_error() of R/conditions.r, and what R/edger.r, R/limma.r and the
// like do to make their tables.

#include "da_model.h"
#include "call.h"
#include "call_tables.h"
#include "size_factors.h"
#include "dist.h"
#include "ebayes.h"
#include "limma.h"
#include "linalg.h"
#include "stats.h"


//======================================================
// The model.
//======================================================
void mi_da_formula (const mi_frame_t *f, int random, mi_da_model_t *m) {
  memset(m, 0, sizeof(*m));
  mi_lm_t *lm = &m->lm;
  if (random) { mi_lm_formula(f, 0, lm); return; }
  const mi_node *x = mi_frame_value(f, "formula");
  if (!x || x->type == MI_T_NULL) return;
  lm->given   = x;
  lm->is_text = x->type == MI_T_STRING;
  if ((!lm->is_text && x->type != MI_T_FORMULA) || x->n != 1 || !x->v.s[0]) return;
  char *s = (char *) mi_text("%s", x->v.s[0]);
  if (!lm->is_text) for (char *c = s; *c; c++) if (*c == '\n') *c = ' ';
  lm->formula = s;
  mi_formula_err_t err = { 0 };
  mi_formula_t     fo;
  if (lm->is_text || mi_formula_parse(s, &fo, &err) || !fo.lhs) return;
  fo.lhs      = NULL;
  lm->formula = mi_formula_text(&fo);
}

void mi_da_model (const mi_frame_t *f, const mi_da_input_t *in, const char *what, int warn, mi_da_model_t *m) {

  mi_pool *pool = mi_result_pool();
  mi_lm_data(f, in->samples ? in->samples->v.s : NULL, in->n, "`counts`", "`formula = ~ status + age` or `groups = \"status\"`", &m->lm);
  mi_lm_design(&m->lm, what, warn);

  const mi_design_t *x = &m->lm.d.x;
  const mi_terms_t  *t = &m->lm.d.terms;
  m->n         = x->n;
  m->P         = x->p;
  m->X         = x->x;
  m->columns   = x->columns;
  m->intercept = m->lm.d.intercept;

  mi_node *labels = mi_node_new(pool, MI_T_STRING, (size_t) t->n_terms);
  for (int k = 0; k < t->n_terms; k++) labels->v.s[k] = mi_pool_string(pool, t->terms[k].label);
  m->node = mi_design_node(pool, x);
  mi_node_attr(m->node, "dimnames")->v.list[0] = mi_strings(m->lm.rows, m->n);
  mi_set(m->node, "term.labels", labels);
  mi_set(m->node, "xlevels",     mi_lm_levels(&m->lm));
}

int *mi_da_random (const mi_da_model_t *m, const char *msg) {
  if (!m->lm.rnd.found) return NULL;
  const char    *v = m->lm.rnd.group;
  const mi_node *x = mi_lm_column(&m->lm, v);
  int           *codes, J;
  if (!x) mi_input_error("formula", NULL, "Not found in `data`: %s", mi_name_list(&v, 1));
  J = mi_lm_codes(x, v, &codes);
  if (J < 2) mi_input_error("formula", NULL, "The random intercept's `%s` must have at least two values.", v);
  if (J >= m->n)
    mi_input_error("formula", NULL, "The random intercept's `%s` must have fewer values than there are samples (%d values, %d samples).", v, J, m->n);
  if (msg && mi_da_rank(m->X, m->n, m->P) < m->P) mi_input_error("formula", NULL, "%s", msg);
  return codes;
}

int mi_da_rank (const double *x, int n, int p) {
  la_qr_t q;
  if (la_qr_new(&q, x, n, p, 1e-7) == LA_NOT_FINITE) mi_error("NA/NaN/Inf in a matrix to decompose");
  return q.rank;
}

void mi_da_full_rank (const mi_da_model_t *m, const char *arg) {
  la_qr_t q;
  if (la_qr_new(&q, m->X, m->n, m->P, 1e-7) == LA_NOT_FINITE) mi_error("NA/NaN/Inf in a matrix to decompose");
  if (q.rank == m->P) return;
  int          k   = m->P - q.rank;
  const char **bad = (const char **) mi_alloc((size_t) k, sizeof(char *));
  for (int j = 0; j < k; j++) bad[j] = m->columns[q.pivot[q.rank + j]];
  mi_input_error(arg, NULL, "The design of `%s` is rank deficient: %s %s of its other columns, so %s has no coefficient of its own. Remove the redundant terms.",
                 arg, mi_name_list(bad, k), k == 1 ? "is a combination" : "are combinations", k == 1 ? "it" : "each");
}

const double *mi_da_centred (const double *x, int n, int p) {
  size_t  N = (size_t) n;
  double *y = NULL;
  int     one = -1;
  for (int j = 0; j < p && one < 0; j++) {
    int i = 0;
    while (i < n && x[(size_t) i + N * (size_t) j] == 1) i++;
    if (i == n) one = j;
  }
  for (int j = 0; j < p && one >= 0; j++) {
    const double *v = x + N * (size_t) j;
    double mean = mi_mean(v, N, 0), far = 0;
    for (int i = 0; i < n; i++) far = fmax(far, fabs(v[i] - mean));
    if (j == one || !(far > 0 && fabs(mean) > 100 * far)) continue;
    if (!y) {
      y = (double *) mi_alloc(N * (size_t) p + 1, sizeof(double));
      memcpy(y, x, N * (size_t) p * sizeof(double));
    }
    for (int i = 0; i < n; i++) y[(size_t) i + N * (size_t) j] = v[i] - mean;
  }
  return y ? y : x;
}

void mi_da_matrix (const char *text, const mi_node *data, const char *arg, mi_design_t *d) {
  mi_formula_err_t  err = { 0 };
  mi_formula_opts_t o;
  mi_formula_t      f;
  mi_terms_t        t;
  mi_model_frame_t  mf;
  mi_formula_own(&o, NULL, 0);
  if (mi_formula_parse(text, &f, &err) || mi_formula_terms(&f, data, &o, &t, &err) || mi_model_frame(&t, data, &o, &mf, &err) ||
      mi_model_matrix(&t, &mf, &o, d, &err)) {
    mi_formula_say(&err, mi_text("`%s`", arg), arg);
    mi_formula_raise(&err);
  }
}

static int level_at (const mi_node *lev, const char *x) {
  for (size_t k = 0; k < lev->n; k++) if (lev->v.s[k] && strcmp(lev->v.s[k], x) == 0) return (int) k;
  return -1;
}

int mi_da_contrast (const mi_frame_t *f, const mi_da_model_t *m, mi_da_contrast_t *ct) {

  const mi_node *x = mi_frame_value(f, "contrast");
  if (x->type == MI_T_NULL) return 0;
  if (x->type != MI_T_STRING || x->n != 2 || !x->v.s[0] || !x->v.s[1] || strcmp(x->v.s[0], x->v.s[1]) == 0)
    mi_input_error("contrast", NULL, "`contrast` must be two different levels: c(treatment, reference).");

  const mi_node *all = mi_node_attr(m->node, "xlevels"), *lev = m->lm.groups ? mi_node_get(all, m->lm.groups) : NULL;
  ct->var = m->lm.groups;
  ct->trt = x->v.s[0];
  ct->ref = x->v.s[1];
  for (size_t k = 0; k < all->n && !lev; k++) if (level_at(all->v.list[k], ct->trt) >= 0 && level_at(all->v.list[k], ct->ref) >= 0) {
    ct->var = mi_data_name(all, (int) k);
    lev     = all->v.list[k];
  }
  if (!lev)
    mi_input_error("contrast", NULL, "`contrast` must name two levels of a categorical variable of `formula`: %s", mi_name_list(x->v.s, 2));
  if (level_at(lev, ct->trt) < 0 || level_at(lev, ct->ref) < 0)
    mi_input_error("contrast", NULL, "`contrast` must name two levels of `%s`: %s", ct->var, mi_name_list(lev->v.s, (int) lev->n));

  ct->vec = (double *) mi_alloc((size_t) m->P + 1, sizeof(double));
  for (int j = 0; j < m->P; j++) ct->vec[j] = 0;
  for (int k = 0; k < 2; k++) {
    const char *nm = mi_text("%s%s", mi_name_code(ct->var), x->v.s[k]);
    int j = 0;
    while (j < m->P && strcmp(m->columns[j], nm) != 0) j++;
    if (j < m->P) ct->vec[j] = k ? -1 : 1;
    else if (level_at(lev, x->v.s[k]) != 0)
      mi_input_error("contrast", NULL, "`contrast`: no design column for level `%s` of `%s`.", x->v.s[k], ct->var);
  }
  ct->label = mi_text("%s: %s vs %s", ct->var, ct->trt, ct->ref);
  return 1;
}


void mi_da_pair (const mi_frame_t *f, const mi_da_input_t *in, mi_factor_t *g, int *pair, const char **column) {

  mi_variable_t  v;
  const mi_node *ct = mi_frame_value(f, "contrast");
  mi_test_groups(f, in->samples ? in->samples->v.s : NULL, in->n, "`counts`", &v);
  mi_groups_read(v.values, "groups", g);
  if (ct->type == MI_T_NULL) {
    if (g->n_levels != 2)
      mi_input_error("contrast", NULL, "%s() compares two groups, and `groups` has %d: choose two with `contrast = c(treatment, reference)`.", f->fn, g->n_levels);
    pair[0] = 0;
    pair[1] = 1;
  }
  else {
    if (!mi_is_atomic(ct) || ct->n != 2 || mi_any_missing(ct))
      mi_input_error("contrast", NULL, "`contrast` must be two groups, c(treatment, reference).");
    const char **text = mi_labels(ct);
    for (int k = 0; k < 2; k++) {
      int l = 0;
      while (l < g->n_levels && strcmp(g->levels[l], text[k]) != 0) l++;
      if (l == g->n_levels) {
        const char *all = "";
        for (l = 0; l < g->n_levels; l++) all = mi_text("%s%s\"%s\"", all, l ? ", " : "", g->levels[l]);
        mi_input_error("contrast", NULL, "`contrast` group \"%s\" is not one of the groups in `groups`: %s.", text[k], all);
      }
      pair[1 - k] = l;
    }
    if (pair[0] == pair[1]) mi_input_error("contrast", NULL, "The two groups in `contrast` must be different.");
  }
  if (!column || (*column = v.column) != NULL) return;
  mi_data_t        d;
  mi_formula_err_t err = { 0 };
  *column = "group";
  if (!mi_data_read(mi_frame_value(f, "data"), &d, &err) && d.node) for (int k = 1; mi_data_column(d.node, *column); k++) *column = mi_text("group.%d", k);
}

mi_node *mi_da_sides (const mi_factor_t *g, const int *pair) {
  static const char *const SIDES[] = { "treatment", "reference", NULL };
  const char *two[] = { g->levels[pair[1]], g->levels[pair[0]] };
  mi_node    *x     = mi_strings(two, 2);
  mi_set(x, "names", mi_words(SIDES));
  return x;
}

void mi_da_tested (const mi_frame_t *f, const mi_da_model_t *m, mi_da_tested_t *t) {
  mi_da_contrast_t ct;
  size_t           P = (size_t) m->P;
  memset(t, 0, sizeof(*t));
  t->covs = (const char **) mi_alloc(P + 1, sizeof(char *));
  t->col  = (int *) mi_alloc(P + 1, sizeof(int));
  t->term = (int *) mi_alloc(P + 1, sizeof(int));
  if (mi_da_contrast(f, m, &ct)) {
    t->K       = 1;
    t->w       = ct.vec;
    t->covs[0] = ct.label;
    t->col[0]  = -1;
    return;
  }
  t->w = (double *) mi_alloc(P * P + 1, sizeof(double));
  for (size_t j = 0; j < P * P; j++) t->w[j] = 0;
  const mi_terms_t *terms = &m->lm.d.terms;
  const int        *asg   = m->lm.d.x.assign;
  int term = 0;
  for (int j = 0; j < m->P; j++) if (j != m->intercept) {
    if (!t->K || asg[j] < term) term = asg[j];
    t->w[(size_t) t->K * P + (size_t) j] = 1;
    t->covs[t->K]  = m->columns[j];
    t->col[t->K++] = j;
  }
  if (!t->K) mi_input_error("formula", NULL, "`formula` must have at least one term besides the intercept.");
  for (int k = terms->n_terms - 1; m->lm.groups && k >= 0; k--) if (strcmp(mi_label_column(terms->terms[k].label), m->lm.groups) == 0) term = k + 1;
  for (int k = 0; k < t->K; k++) if (asg[t->col[k]] == term) t->term[t->q++] = k;
}

int mi_da_reduced (const mi_da_model_t *m, const mi_da_tested_t *t, const double ***X, int **p) {
  int    n = m->n, P = m->P, all = t->K + (t->q > 1);
  size_t N = (size_t) n;
  *X = (const double **) mi_alloc((size_t) all, sizeof(double *));
  *p = (int *) mi_alloc((size_t) all, sizeof(int));
  for (int k = 0; k < all; k++) {
    double *x = (double *) mi_alloc(N * (size_t) P + 1, sizeof(double));
    int     c = 0;
    if (t->col[0] < 0) {   // The null space of the contrast.
      la_qr_t q;
      double *Q = (double *) mi_alloc((size_t) P * (size_t) P, sizeof(double));
      la_qr_new(&q, t->w, P, 1, 1e-7);
      la_qr_q(&q, P, Q);
      la_matmul(m->X, n, P, Q + P, P - 1, x);
      c = P - 1;
    }
    else for (int j = 0; j < P; j++) {
      int out = k < t->K && t->col[k] == j;
      for (int i = 0; k == t->K && i < t->q; i++) out |= t->col[t->term[i]] == j;
      if (!out) memcpy(x + (size_t) c++ * N, m->X + (size_t) j * N, N * sizeof(double));
    }
    (*X)[k] = x;
    (*p)[k] = c;
  }
  return all;
}

void mi_da_squeeze_warn (int flags) {
  if (flags & EB_WARN_HALF) mi_warning("More than half of the residual variances are exactly zero: the empirical Bayes moderation is unreliable.");
  else if (flags & EB_WARN_ZERO)
    mi_warning("Some residual variances are exactly zero; they were raised to 1e-5 times the median to estimate the prior (as limma does).");
}

void mi_da_squeeze (int G, const double *var, const double *df, const double *covariate, int method, mi_da_prior_t *e) {
  int flags;
  memset(e, 0, sizeof(*e));
  e->post  = (double *) mi_alloc((size_t) G + 1, sizeof(double));
  e->prior = (double *) mi_alloc((size_t) G + 1, sizeof(double));
  if (method == EB_FIT_UNEQUAL_DF1_ROBUST) {
    e->dfs = (double *) mi_alloc((size_t) G + 1, sizeof(double));
    flags  = eb_squeeze_var_robust(G, var, df, covariate, e->post, e->prior, e->dfs, &e->outlier);
  }
  else flags = eb_squeeze_var(G, var, df, covariate, method, e->post, e->prior, &e->df);
  mi_da_squeeze_warn(flags);
}


//======================================================
// Arguments, and errors.
//======================================================
const char *mi_da_log_input (mi_frame_t *f, const char *what, int zero_ok, mi_da_input_t *in) {
  static const char *const COUNTS[] = { "counts", NULL }, *const VARS[] = { "groups", "formula", NULL };
  memset(in, 0, sizeof(*in));
  const char *kept = mi_na_rule(f, COUNTS, VARS, 0);
  mi_check_arg(f, "counts");
  mi_check_arg(f, "margin");
  mi_check_arg(f, "cpus");
  mi_check_values(f, MI_V_NUMERIC | MI_V_FINITE);
  mi_da_names(f, in);
  if (in->D < 2) mi_input_error("counts", NULL, "`counts` must have at least 2 features for %s.", what);
  f->pseudocount = mi_log_pseudocount(f, mi_frame_value(f, "pseudocount"), what, MI_PC_CONSTANT | (zero_ok ? MI_PC_ZERO : 0));
  return kept;
}

double mi_da_fraction (const mi_frame_t *f, const char *arg) {
  double v;
  MI_DA_NUMBER(f, arg, v, v > 0 && v < 1, "`%s` must be a single number strictly between 0 and 1.", arg);
  return v;
}

void mi_da_names (const mi_frame_t *f, mi_da_input_t *in) {
  in->D = f->margin == 1 ? f->counts.n_cols : f->counts.n_rows;
  in->n = f->margin == 1 ? f->counts.n_rows : f->counts.n_cols;
  in->samples = mi_table_names(&f->counts, f->margin);
  const mi_node *features = mi_table_names(&f->counts, 3 - f->margin);
  in->features = (const char **) mi_alloc((size_t) in->D + 1, sizeof(char *));
  for (int j = 0; j < in->D; j++) in->features[j] = features ? features->v.s[j] : mi_text("%d", j + 1);
}

int mi_da_word (const mi_frame_t *f, const char *arg, const char *opts, const char *msg) {
  const mi_node *x = mi_frame_value(f, arg);
  if (x->type == MI_T_STRING && x->n == 1 && x->v.s[0])
    for (int k = 0; mi_word(opts, k); k++) if (strlen(x->v.s[0]) == strlen(mi_word(opts, k)) && mi_starts(x->v.s[0], mi_word(opts, k))) return k;
  if (!msg) {
    const char *all = "";
    for (int k = 0; mi_word(opts, k); k++) all = mi_text("%s%s%s'%s'", all, k ? ", " : "", k && !mi_word(opts, k + 1) ? "or " : "", mi_word(opts, k));
    msg = mi_text("`%s` must be %s.", arg, all);
  }
  mi_input_error(arg, NULL, "%s", msg);
}

void mi_da_size_norm (mi_frame_t *f) {
  static const char *const NORMS = "tmm none rle rle_poscounts css gmpr";
  int k = mi_da_word(f, "norm", NORMS, "`norm` must be one of 'tmm', 'none', 'rle', 'rle_poscounts', 'css', or 'gmpr'.");
  mi_frame_replace(f, "norm", mi_string(mi_word(NORMS, k)));
}

void mi_da_nonneg (const mi_frame_t *f) {
  if (f->norm == NORM_NONE) mi_check_values(f, MI_V_NONNEG);
}

typedef struct { const mi_frame_t *f; const double *X; int P, filter; lim_prep_t *pp; } prepare_t;

static void prepare (void *arg) {
  prepare_t *a = (prepare_t *) arg;
  init_n_ptrs(10);
  lim_prepare_table(mi_table_matrix(&a->f->counts, a->f->margin), a->f->norm, a->X, a->P, a->filter, a->f->cpus, a->pp);
  free_all();
}

void mi_da_prepare (const mi_frame_t *f, const mi_da_input_t *in, const double *X, int P, int filter, lim_prep_t *pp) {
  prepare_t a = { f, X, P, filter, pp };
  mi_da_try(prepare, &a, in);
}

void mi_da_try (void (*run)(void *arg), void *arg, const mi_da_input_t *in) {
  mi_outcome_t o;
  int status = mi_try(run, arg, &o);
  if (status == MI_OK) return;
  const char *m = o.error.text;
  char       *rest;
  if (in->samples && strncmp(m, "Sample ", 7) == 0 && m[7] >= '0' && m[7] <= '9') {
    long at = strtol(m + 7, &rest, 10);
    const char *name = at >= 1 && at <= in->n ? in->samples->v.s[at - 1] : NULL;
    if (name && *rest == ' ') mi_input_error(NULL, name, "Sample \"%s\"%s", name, rest);
  }
  const char *end = strncmp(m, "Sample '", 8) == 0 ? strchr(m + 8, '\'') : NULL;
  if (end && end > m + 8 && end[1] == ' ') mi_input_error(NULL, mi_text("%.*s", (int) (end - m) - 8, m + 8), "%s", m);
  if (status == MI_INPUT_ERROR) mi_raise(&o.error);
  mi_error("%s", m);
}


typedef struct { mi_frame_t *f; double *sf, *nf; } factors_t;

static void factors (void *arg) {
  factors_t *a = (factors_t *) arg;
  sf_info_t  info;
  memset(&info, 0, sizeof(info));
  init_n_ptrs(10);
  ecomatrix_t *em   = mi_table_matrix(&a->f->counts, a->f->margin);
  info.norm_factors = a->nf;
  info.lib_size     = (double *) mi_alloc((size_t) em->n_samples + 1, sizeof(double));
  sf_compute(em, a->f->norm, a->f->cpus, NULL, a->sf, &info);
  free_all();
}

double *mi_da_factors (const mi_frame_t *f, const mi_da_input_t *in, int norm, double **nf) {
  mi_frame_t    own     = *f;
  mi_da_input_t unnamed = *in;   // (size_factors() has no names to give.)
  size_t        n       = (size_t) in->n + 1;
  factors_t     a       = { &own, (double *) mi_alloc(n, sizeof(double)), (double *) mi_alloc(n, sizeof(double)) };
  mi_frame_norm(&own, norm);
  mi_check_arg(&own, "norm");
  unnamed.samples = NULL;
  mi_da_try(factors, &a, &unnamed);
  if (nf) *nf = a.nf;
  return a.sf;
}


//======================================================
// Results.
//======================================================
void mi_da_rows (mi_da_rows_t *r, const mi_da_input_t *in, const char *const *covs, int K) {
  r->D  = in->D;
  r->K  = K;
  r->df = mi_df_new(in->D * K);
  mi_node *x[2];
  for (int w = 0; w < (covs ? 2 : 1); w++) {
    x[w] = mi_node_new(mi_result_pool(), MI_T_STRING, (size_t) in->D * (size_t) K);
    const char **s = (const char **) mi_alloc((size_t) (w ? K : in->D) + 1, sizeof(char *));
    for (int i = 0; i < (w ? K : in->D); i++) s[i] = mi_pool_string(mi_result_pool(), w ? covs[i] : in->features[i]);
    for (int f = 0, i = 0; f < in->D; f++) for (int k = 0; k < K; k++) x[w]->v.s[i++] = s[w ? k : f];
    mi_df_add(r->df, w ? "covariate" : "feature", x[w]);
  }
}

static void add (const mi_da_rows_t *r, const char *name, const double *x, int each, double none) {
  mi_node *v = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) r->D * (size_t) r->K);
  for (int f = 0, i = 0; f < r->D; f++) for (int k = 0; k < r->K; k++, i++) {
    double a = x[(size_t) f + (each ? 0 : (size_t) k * (size_t) r->D)];
    v->v.d[i] = none != 0 && mi_isnan(a) ? none : a;
  }
  mi_df_add(r->df, name, v);
}

void mi_da_add    (const mi_da_rows_t *r, const char *name, const double *x) { add(r, name, x, 0, NAN); }
void mi_da_add_na (const mi_da_rows_t *r, const char *name, const double *x) { add(r, name, x, 0, MI_NA_REAL); }
void mi_da_add_as (const mi_da_rows_t *r, const char *name, const double *x) { add(r, name, x, 0, 0); }
void mi_da_each   (const mi_da_rows_t *r, const char *name, const double *x) { add(r, name, x, 1, NAN); }

void mi_da_tests (const mi_da_rows_t *r, const double *p, const mi_da_input_t *in) {
  size_t   N = (size_t) r->D * (size_t) r->K;
  double  *q = (double *) mi_alloc(N + 1, sizeof(double));
  mi_node *reject = mi_node_new(mi_result_pool(), MI_T_LOGICAL, N);
  mi_adjust_runs(p, r->K, r->D, r->D, 1, in->p_adjust, q);
  for (int f = 0, i = 0; f < r->D; f++) for (int k = 0; k < r->K; k++, i++) {
    double a = q[(size_t) f + (size_t) k * (size_t) r->D];
    reject->v.i[i] = !mi_isnan(a) && a <= in->alpha;
  }
  mi_da_add(r, "p_value",    p);
  mi_da_add(r, "p_adjusted", q);
  mi_df_add(r->df, "reject", reject);
}

mi_node *mi_da_joint (const mi_da_input_t *in, const mi_da_tested_t *t, const char *stat, const double *x, const char *df, const char *df2, const double *dof, const double *p) {
  mi_da_rows_t r;
  int         *q = (int *) mi_alloc((size_t) in->D + 1, sizeof(int));
  const char **s = (const char **) mi_alloc((size_t) t->q + 1, sizeof(char *));
  for (int f = 0; f < in->D; f++) q[f] = t->q;
  for (int k = 0; k < t->q; k++) s[k] = t->covs[t->term[k]];
  mi_da_rows(&r, in, NULL, 1);
  mi_da_add(&r, stat, x);
  mi_df_add(r.df, df, mi_ints(q, in->D));
  if (df2) mi_da_add(&r, df2, dof);
  mi_da_tests(&r, p, in);
  mi_df_built(r.df);
  mi_set(r.df, "covariates", mi_strings(s, t->q));
  return r.df;
}

double *mi_da_full (const double *x, const int *keep, int G, int D, int k) {
  double *out = (double *) mi_alloc((size_t) D * (size_t) k + 1, sizeof(double));
  for (int j = 0; j < k; j++) for (int f = 0, g = 0; f < D; f++) {
    double v = keep[f] ? x[(size_t) j * (size_t) G + (size_t) g++] : NAN;
    out[(size_t) j * (size_t) D + (size_t) f] = mi_isnan(v) ? NAN : v;
  }
  return out;
}

mi_node *mi_da_covariances (const double *x, const mi_da_input_t *in, int P, const char *const *cols) {
  const int dim[] = { in->D, P, P };
  mi_node  *v = mi_da_named(x, in->D * P * P, NULL), *dn = mi_node_new(mi_result_pool(), MI_T_LIST, 3);
  dn->v.list[0] = mi_strings(in->features, in->D);
  dn->v.list[1] = mi_strings(cols, P);
  dn->v.list[2] = mi_strings(cols, P);
  mi_set(v, "dim", mi_ints(dim, 3));
  mi_set(v, "dimnames", dn);
  return v;
}

mi_node *mi_da_by_feature (const double *x, const mi_da_input_t *in) { return mi_named_dbls(x, in->D, in->features); }

mi_node *mi_da_flags (const int *x, const mi_da_input_t *in) {
  mi_node *v = mi_node_new(mi_result_pool(), MI_T_LOGICAL, (size_t) in->D);
  for (int f = 0; f < in->D; f++) v->v.i[f] = x[f];
  mi_set(v, "names", mi_strings(in->features, in->D));
  return v;
}

mi_node *mi_da_by_sample (const double *x, const mi_da_input_t *in) { return mi_da_named(x, in->n, in->samples ? in->samples->v.s : NULL); }

mi_node *mi_da_named (const double *x, int n, const char *const *names) {
  return names ? mi_named_dbls(x, n, names) : mi_node_copy(mi_result_pool(), mi_node_wrap(NULL, MI_T_DOUBLE, x, (size_t) n));
}

double *mi_da_nan (double *x, int n) {
  for (int i = 0; i < n; i++) if (mi_isnan(x[i])) x[i] = NAN;
  return x;
}

mi_node *mi_da_bare_table (const mi_node *x) {
  mi_node *out = mi_node_new(mi_result_pool(), MI_T_NULL, 0);
  int      turned = mi_table_turned(x);
  *out = *x;
  out->n_attr = 0;
  for (int a = 0; a < x->n_attr; a++) {
    const char *nm = x->attr_name[a];
    if (strcmp(nm, ".given") != 0 && strcmp(nm, ".found") != 0 && strcmp(nm, ".object") != 0 && (turned || strcmp(nm, ".margin") != 0)) mi_node_set_attr(mi_result_pool(), out, nm, x->attr[a]);
  }
  return out;
}

mi_node *mi_da_with (mi_node *args, const char *name, const mi_node *value) {
  size_t   n    = args ? args->n : 0;
  mi_node *out  = mi_node_new(NULL, MI_T_LIST, n + 1), *names = args ? mi_node_attr(args, "names") : NULL;
  for (size_t k = 0; k < n; k++) mi_node_set(NULL, out, k, names->v.s[k], args->v.list[k]);
  mi_node_set(NULL, out, n, name, (mi_node *) value);
  return out;
}

mi_node *mi_kept (const mi_frame_t *f, const char *arg) { return mi_result_node(mi_frame_value(f, arg)); }

void mi_da_set_model (const mi_frame_t *f, mi_node *x, const mi_da_model_t *m) {
  mi_set(x, "method",   mi_string(f->fn));
  mi_set(x, "formula",  mi_lm_formula_node(&m->lm));
  mi_set(x, "term",     m->lm.groups ? mi_string(m->lm.groups) : NULL);
  mi_set(x, "contrast", mi_frame_value(f, "contrast") ? mi_kept(f, "contrast") : NULL);
  mi_set(x, "design",   m->node);
}

void mi_da_set_library (mi_node *x, const mi_da_input_t *in, const lim_prep_t *pp) {
  int *out = (int *) mi_alloc((size_t) pp->D + 1, sizeof(int));
  for (int g = 0; g < pp->D; g++) out[g] = !pp->keep[g];
  mi_set(x, "filtered",     mi_da_flags(out, in));
  mi_set(x, "lib_size",     mi_da_by_sample(pp->L, in));
  mi_set(x, "norm_factors", mi_da_by_sample(pp->nf, in));
}

void mi_da_set_last (mi_node *x, const mi_da_input_t *in, double log_base) {
  mi_set(x, "alpha",     mi_dbl(in->alpha));
  mi_set(x, "p_adjust",  mi_string(in->p_adjust));
  mi_set(x, "log_base",  mi_dbl(mi_isnan(log_base) ? MI_NA_REAL : log_base));
  mi_set(x, "n_samples", mi_int(in->n));
}

void mi_da_end (const mi_frame_t *f, mi_node *x, const char *kind, const char *norm) {
  static const char *const BASE[] = { "data.frame", NULL };
  const char *kinds[] = { kind, "da", "features", NULL };
  mi_stamp_t s = { kinds, BASE, NULL, NULL, NULL, norm && strcmp(norm, "none") == 0 ? NULL : mi_pool_string(mi_result_pool(), norm) };
  mi_stamp(f, x, &s);
}
