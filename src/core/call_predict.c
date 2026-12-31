// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What a fitted model says of new samples (plans/core_call.md, "Family B11, as
// built"): `.predict`, which every binding's predict() calls with the model as
// `object`, the new table as `counts`, and the arguments that the model's kind
// takes. Here are those of splsda(), elastic_net(), coda_lasso() and
// coda_lasso_pairwise(); call_forest.c and call_diablo.c have those of their
// functions. Ported from mieco's own R code (MIT, the owner's): the
// predict_mieco_*() of R/splsda.r, R/elastic_net.r and R/coda_lasso.r.
//
// `.predict_new` is the command `mieco predict`, for the two programs of that name: the
// same of a `model` and tables that were read from files, with the predictions as a table.

#include "learn.h"
#include "assoc.h"
#include "call.h"
#include "call_tables.h"
#include "dataset.h"
#include "dist_tests.h"
#include "linalg.h"
#include "normalize.h"
#include "splsda.h"

static double *doubles (size_t n) { return (double *) mi_alloc(n + 1, sizeof(double)); }
static int    *ints    (size_t n) { return (int *) mi_alloc(n + 1, sizeof(int)); }
static double *cells   (int n, int p) { return doubles((size_t) n * (size_t) p); }


//======================================================
// A fitted model's parts, whichever binding or file it is
// from: checked, for they are only as good as that.
//======================================================
int mi_norm_code (const mi_node *x) {
  if (x && x->type == MI_T_STRING && x->n == 1 && x->v.s[0])
    for (int k = NORM_NONE; k <= NORM_GMPR; k++) { const char *id = mi_norm_id(k); if (id && strcmp(id, x->v.s[0]) == 0) return k; }
  return -1;
}

const double *mi_fit_matrix (const mi_node *x, int *n, int *p, const mi_node **rows, const mi_node **cols) {
  const mi_node *dim = mi_node_attr(x, "dim"), *dn = mi_node_attr(x, "dimnames");
  if (rows) *rows = NULL;
  if (cols) *cols = NULL;
  if (!x || (x->type != MI_T_DOUBLE && x->type != MI_T_INTEGER) || !dim || dim->n != 2) return NULL;
  *n = mi_int_of(dim, 0);
  *p = mi_int_of(dim, 1);
  if (*n < 0 || *p < 0 || (size_t) *n * (size_t) *p != x->n) return NULL;
  if (dn && dn->type == MI_T_LIST && dn->n == 2) {
    if (rows && dn->v.list[0]->type == MI_T_STRING && dn->v.list[0]->n == (size_t) *n) *rows = dn->v.list[0];
    if (cols && dn->v.list[1]->type == MI_T_STRING && dn->v.list[1]->n == (size_t) *p) *cols = dn->v.list[1];
  }
  return x->n ? mi_doubles(x) : doubles(0);
}

static double number_attr (const mi_node *x, const char *name) {
  double v;
  return mi_one_number(mi_node_attr(x, name), &v) ? v : MI_NA_REAL;
}

int *mi_fit_columns (const mi_dims_t *d, const mi_node *feats, int p, const char *what) {
  int *col, lost = 0, *seen = ints((size_t) p);
  if (!feats || !d->features) {
    if (d->p != p) return NULL;
    col = ints((size_t) p);
    for (int j = 0; j < p; j++) col[j] = j;
    return col;
  }
  mi_match_names(d->features->v.s, d->p, feats->v.s, p, &col);
  memset(seen, 0, ((size_t) p + 1) * sizeof(int));
  for (int j = 0; j < d->p; j++) if (col[j] >= 0) seen[col[j]] = 1;
  for (int j = 0; j < p; j++) lost += !seen[j];
  if (lost == p) mi_input_error("counts", NULL, "`counts` has none of the %s's features.", what);
  if (lost) mi_warning("%d of the %s's %d features %s not in `counts`; taken as 0.", lost, what, p, lost == 1 ? "is" : "are");
  return col;
}

ecomatrix_t *mi_fit_table (const mi_frame_t *f, const int *col, int p) {
  mi_rows_table_t t;
  mi_rows_table(&f->counts, f->margin, &t);
  int     nnz = t.pos[t.n], *i = ints((size_t) nnz), *j = ints((size_t) nnz), m = 0;
  double *x = doubles((size_t) nnz);
  for (int s = 0; s < t.n; s++) for (int e = t.pos[s]; e < t.pos[s + 1]; e++) if (col[t.otu[e]] >= 0) { i[m] = s; j[m] = col[t.otu[e]]; x[m++] = t.val[e]; }
  em_index_t  at = { i, (size_t) m }, of = { j, (size_t) m };
  em_values_t v  = { x, NULL };
  init_n_ptrs(10);
  return ecomatrix_from_triplets(at, of, v, m, 0, t.n, p, 1);
}


//======================================================
// splsda(), and a block of diablo().
//======================================================
void mi_project_read (const mi_node *object, mi_projection_t *o) {
  int p = 0, k = 0;
  memset(o, 0, sizeof(*o));
  o->norm = mi_norm_code(mi_node_attr(object, "norm"));
  o->w    = mi_fit_matrix(mi_node_attr(object, "weights"), &o->p, &o->k, &o->features, NULL);
  o->load = mi_fit_matrix(mi_node_attr(object, "loadings"), &p, &k, NULL, NULL);
  o->tr   = mi_fit_matrix(object, &o->n, &k, NULL, &o->axes);
  o->q    = mi_fit_matrix(mi_node_attr(object, "y_loadings"), &o->g, &k, NULL, NULL);
  const mi_node *mu = mi_node_attr(object, "center"), *sd = mi_node_attr(object, "scale"), *g = mi_node_attr(object, "groups");
  o->ok = o->norm >= 0 && o->w && o->load && o->tr && o->q && p == o->p && k == o->k && mu && mu->type == MI_T_DOUBLE && mu->n == (size_t) p &&
          (IS_NULL(sd) || (sd->type == MI_T_DOUBLE && sd->n == (size_t) p)) && g && mi_node_inherits(g, "factor") && g->n == (size_t) o->n && mi_node_attr(g, "levels") &&
          mi_node_attr(g, "levels")->n == (size_t) o->g;
  if (!o->ok) return;
  o->mu     = mu->v.d;
  o->sd     = IS_NULL(sd) ? NULL : sd->v.d;
  o->levels = mi_node_attr(g, "levels");
  o->code   = ints((size_t) o->n);
  for (int i = 0; i < o->n; i++) { o->code[i] = g->v.i[i] - 1; if (o->code[i] < 0 || o->code[i] >= o->g) o->ok = 0; }
  o->pseudocount = number_attr(object, "pseudocount");
}

double *mi_project (const mi_frame_t *f, const mi_projection_t *o, int h) {

  mi_dims_t d;
  mi_dims_read(f, &d);
  int p = o->p, *col = mi_fit_columns(&d, o->features, p, "fit"), at;
  if (!col) mi_input_error("counts", NULL, "`counts` has %d features, but the fit has %d; give both feature names.", d.p, p);

  // W (P'W)^-1.
  double *pw = cells(h, h), *inv = cells(h, h), *ws = cells(p, h), *wf = doubles((size_t) p), *out = cells(d.n, h), rcond;
  la_crossprod(o->load, p, h, o->w, h, pw);
  if (la_inverse(pw, h, 2.220446049250313e-16, inv, &rcond, &at) != LA_OK) mi_error("The fit's components are linearly dependent."); // # nocov
  la_matmul(o->w, p, h, inv, h, ws);
  for (int j = 0; j < p; j++) wf[j] = !o->sd ? 1 : o->sd[j] > 0 ? 1 / o->sd[j] : 0;
  double      *work = doubles(((size_t) p + 2) * (size_t) h);
  ecomatrix_t *em = mi_fit_table(f, col, p);
  spls_new_table(em, o->norm, o->pseudocount, f->cpus);
  spls_project(em, o->mu, wf, ws, p, h, out, work);
  free_all();
  for (size_t e = 0; e < (size_t) d.n * (size_t) h; e++) if (!mi_isfinite(out[e])) mi_input_error(NULL, NULL, "The normalized `counts` contain NA, NaN, or infinite values.");
  return out;
}

int mi_project_axes (const mi_frame_t *f, int k) {
  if (!k) mi_input_error("object", NULL, "`object` has no components.");
  int h = IS_NULL(mi_frame_value(f, "n_axes")) ? k : mi_whole_least(f, "n_axes", 1);
  if (h > k) mi_input_error("n_axes", NULL, "`n_axes` (%d) is more than the fit's %d components.", h, k);
  return h;
}

mi_node *mi_dummy_predicted (const double *t, int n, int h, const mi_projection_t *o, const mi_dummy_t *ys, const mi_node *rows) {
  double *yh = cells(n, o->g);
  la_tcrossprod(t, n, h, o->q, o->g, yh);
  for (int l = 0; l < o->g; l++) for (int i = 0; i < n; i++) { double *y = yh + i + (size_t) l * n; *y = *y * ys->scale[l] + ys->center[l]; }
  return mi_named_matrix(yh, n, o->g, rows, o->levels);
}

mi_node *mi_classes_node (const int *cls, int n, const mi_node *levels, const mi_node *names) {
  mi_factor_t g = { n, (int *) cls, (int) levels->n, levels->v.s, 0, NULL, -1 };
  mi_node    *x = mi_factor_node(&g);
  if (names) mi_set(x, "names", mi_result_node(names));
  return x;
}

static void need_counts (const mi_frame_t *f) {
  if (!mi_frame_value(f, "counts")) mi_input_error("counts", NULL, "`counts` (the new samples) is required.");
}

static mi_node *predict_splsda (const mi_node *args) {

  static const char *const TYPES[] = { "class", "scores", "dummy", NULL };
  mi_frame_t      f;
  mi_dims_t       d;
  mi_projection_t o;
  mi_dummy_t      ys;
  mi_frame_begin(&f, ".predict_splsda", args);
  need_counts(&f);
  int how = mi_match_word(&f, "prediction", MI_PREDICTIONS), type = mi_match_word(&f, "type", TYPES);
  mi_check_arg(&f, "counts");
  mi_check_arg(&f, "margin");
  mi_check_arg(&f, "cpus");
  mi_project_read(mi_frame_value(&f, "object"), &o);
  if (!o.ok) mi_input_error("object", NULL, "`object` must be an splsda() result.");
  mi_check_local_norm(o.norm);
  int     h = mi_project_axes(&f, o.k);
  double *t = mi_project(&f, &o, h);
  mi_dims_read(&f, &d);
  if (type == 1) return mi_named_matrix(t, d.n, h, d.samples, o.axes ? mi_strings(o.axes->v.s, h) : NULL);
  mi_dummy(o.code, o.n, o.g, o.sd != NULL, &ys);
  if (type == 2) return mi_dummy_predicted(t, d.n, h, &o, &ys, d.samples);
  int *cls = ints((size_t) d.n);
  if (!mi_classify(t, d.n, o.tr, o.q, h, o.code, &ys, how, cls)) mi_input_error("prediction", NULL, "%s", MI_SINGULAR);
  return mi_classes_node(cls, d.n, o.levels, d.samples);
}

const char *const MI_SINGULAR = "The within-group covariance of the scores is singular, so `prediction = \"mahalanobis\"` is undefined; use fewer components or another `prediction`.";


//======================================================
// The penalized regressions.
//======================================================
typedef struct {
  int            p, m, *sel;   // The features, and those with a coefficient.
  const mi_node *features;
  double        *beta;         // Theirs.
  double         intercept, pseudocount;
} linear_t;

static void read_linear (const mi_node *object, const char *fn, linear_t *o) {
  const mi_node *b = mi_node_get(object, "coefficient");
  o->features = mi_node_get(object, "feature");
  int ok = b && b->type == MI_T_DOUBLE && o->features && o->features->type == MI_T_STRING && o->features->n == b->n;
  if (!ok) mi_input_error("object", NULL, "`object` must be a result of %s().", fn);
  o->p    = (int) b->n;
  o->m    = 0;
  o->sel  = ints(b->n);
  o->beta = doubles(b->n);
  for (int j = 0; j < o->p; j++) if (b->v.d[j] != 0 && !mi_isnan(b->v.d[j])) { o->sel[o->m] = j; o->beta[o->m++] = b->v.d[j]; }
  o->intercept   = number_attr(object, "intercept");
  o->pseudocount = number_attr(object, "pseudocount");
}

// What a column has, for a message.
static const char *type_words (const mi_node *x) {
  if (x->type == MI_T_STRING)   return "text";
  if (x->type == MI_T_LOGICAL)  return "true or false";
  return mi_node_attr(x, "levels") ? "categories" : "numbers";
}

// The covariates that have another type than in the fit, in an error that says of each what
// it is and what it was. The fit's categories are those in `xlevels`, with their levels; its
// others were numbers. (Of a number that is the name of a level, as "1" is, the type is right.)
static void check_types (const mi_terms_t *t, const mi_node *data, const char *arg, const mi_node *xlevels, const int *rows, int n) {
  mi_names_t  bad = { NULL, 0, 0 };
  const char *said = "";
  for (int v = 0; v < t->n_vars; v++) {
    const mi_var_t *var    = &t->vars[v];
    const char     *name   = var->kind == MI_V_COLUMN ? var->expr->name : var->text;
    const mi_node  *levels = mi_node_get(xlevels, name);
    mi_names_t      of     = { NULL, 0, 0 };
    if (levels && var->kind != MI_V_COLUMN) continue;   // (factor() makes categories of any.)
    mi_expr_names(var->expr, &of);
    for (int k = 0; k < of.n; k++) {
      const mi_node *x = mi_data_column(data, of.s[k]);
      const char    *was = "numbers";
      int            wrong;
      if (!x || !mi_data_flat(x)) continue;
      if (levels) {
        mi_formula_opts_t o;
        mi_formula_err_t  err;
        mi_column_t       c;
        int               known = 0, other = 0, flag = levels->n == 2 && levels->v.s[0] && levels->v.s[1] && strcmp(levels->v.s[0], "FALSE") == 0 && strcmp(levels->v.s[1], "TRUE") == 0;
        mi_formula_own(&o, rows, n);
        o.xlevels = xlevels;
        if (mi_column_read(x, name, &o, &c, &err)) continue; // # nocov
        for (int i = 0; i < n; i++) { known |= c.code[i] >= 0; other |= c.code[i] < -1; }
        was   = flag ? "true or false" : mi_text("categories (%s)", mi_name_list(levels->v.s, (int) levels->n));
        wrong = other && !known && (flag || x->type == MI_T_LOGICAL || (x->type != MI_T_STRING && !mi_node_attr(x, "levels")));
      }
      // (In log(x), true and false are numbers.)
      else wrong = x->type == MI_T_STRING || mi_node_attr(x, "levels") || (x->type == MI_T_LOGICAL && var->kind == MI_V_COLUMN);
      int before = bad.n;
      if (wrong) mi_names_add(&bad, of.s[k]);
      if (bad.n > before) said = mi_text("%s%s'%s' is %s, not %s", said, before ? "; " : "", of.s[k], type_words(x), was);
    }
  }
  if (!bad.n) return;
  mi_condition_t c = { mi_text("The covariates in `%s` must have the types that they had in the fit: %s.", arg, said), NULL, arg, NULL, mi_strings(bad.s, bad.n), 0, 0 };
  mi_raise(&c);
}

// cl_predict_given(): the covariates' part, added to `eta` of the n samples `samples`, to
// which the rows of the covariates are matched by name, as those of the fit were.
static void add_given (const mi_frame_t *f, const mi_node *object, int n, const mi_node *samples, double *eta) {

  const mi_node *gm = mi_node_attr(object, "given_model"), *cov = mi_node_attr(object, "covariates"), *names = mi_node_attr(cov, "names"), *text = mi_node_get(gm, "formula"), *fit = mi_node_get(gm, "fit");
  const mi_node *x = mi_frame_value(f, "given"), *xlevels = mi_node_get(gm, "xlevels");
  const char    *arg = "given";
  if (IS_NULL(gm)) return;
  if (IS_NULL(x)) { x = mi_frame_value(f, "data"); arg = "data"; }
  if (IS_NULL(x)) mi_input_error(NULL, NULL, "The fit adjusted for `given`; supply the new samples' %s.", IS_NULL(mi_node_get(gm, "cols")) ? "`data`" : "`given` (or `data`)");
  mi_data_t        d;
  mi_formula_err_t err = { 0 };
  mi_given_t       des;
  int             *rows, *at, q, status;
  if (mi_data_read(mi_sample_data(x), &d, &err) || mi_match_rows(samples ? samples->v.s : NULL, n, d.rows, d.n, "`counts`", mi_text("`%s`", arg), "row", &rows, &err)) {
    mi_formula_say_data(&err, arg);
    mi_formula_raise(&err);
  }
  if (!text || !text->n || (text->type != MI_T_STRING && text->type != MI_T_FORMULA) || !cov || cov->type != MI_T_DOUBLE || !names) mi_input_error("object", NULL, "`object` is damaged: its covariates can't be read.");
  status = mi_given_design(text->v.s[0], d.node, xlevels, rows, n, IS_NULL(fit) ? NULL : fit, &des, &err);
  q      = (int) cov->n;
  // (Without a sample that has them all, nothing can be said of any, whatever the columns are.)
  if (!status && !des.frame.n) { for (int i = 0; i < n; i++) eta[i] = MI_NA_REAL; return; }
  if (status || mi_match_names(names->v.s, q, des.x.columns, des.x.p, &at)) check_types(&des.terms, d.node, arg, xlevels, rows, n);
  if (status) {   // (The formula was right for the fit: what is wrong is the table.)
    mi_formula_say_data(&err, arg);
    mi_formula_say(&err, "`given`", arg);
    mi_formula_raise(&err);
  }
  double *z = cells(n, q), *add = doubles((size_t) n);
  if (mi_match_names(names->v.s, q, des.x.columns, des.x.p, &at)) mi_input_error("object", NULL, "`object` is damaged: its covariates can't be read."); // # nocov
  for (int c = 0; c < q; c++) memcpy(z + (size_t) c * n, des.x.x + (size_t) at[c] * n, (size_t) n * sizeof(double));
  la_matmul(z, n, q, cov->v.d, 1, add);
  for (int i = 0; i < n; i++) eta[i] += add[i];
}

static mi_node *finish_linear (const mi_frame_t *f, const mi_node *object, int type, int n, double *eta, const mi_node *names) {
  const mi_node *fam = mi_node_attr(object, "family");
  add_given(f, object, n, names, eta);
  if (type == 1 && fam && fam->type == MI_T_STRING && fam->n == 1 && fam->v.s[0] && strcmp(fam->v.s[0], "binomial") == 0)
    for (int i = 0; i < n; i++) eta[i] = mi_plogis(eta[i], 0, 1, 1, 0);
  return mi_numbers(eta, n, names);
}

// coda_lasso() and coda_lasso_pairwise(): a log-contrast of the counts.
static mi_node *predict_coda (const mi_node *args) {

  mi_frame_t f;
  mi_dims_t  d;
  linear_t   o;
  mi_frame_begin(&f, ".predict_coda_lasso", args);
  int type = dt_choice(&f, "type", "link response");
  need_counts(&f);
  mi_check_arg(&f, "counts");
  mi_check_arg(&f, "margin");
  const mi_node *object = mi_frame_value(&f, "object");
  read_linear(object, "coda_lasso", &o);
  mi_dims_read(&f, &d);
  int n = d.n, *at;
  if (!d.features) {
    if (d.p != o.p) mi_input_error("counts", NULL, "`counts` has no feature names and %d features; the fit has %d.", d.p, o.p);
    at = o.sel;
  }
  else {
    const char **want = (const char **) mi_alloc((size_t) o.m + 1, sizeof(char *)), **gone = (const char **) mi_alloc((size_t) o.m + 1, sizeof(char *));
    int          lost = 0;
    for (int j = 0; j < o.m; j++) want[j] = o.features->v.s[o.sel[j]];
    mi_match_names(want, o.m, d.features->v.s, d.p, &at);
    for (int j = 0; j < o.m; j++) if (at[j] < 0) gone[lost++] = want[j];
    if (lost) mi_input_error("counts", NULL, "`counts` lacks selected feature%s %s.", lost > 1 ? "s" : "", mi_name_list(gone, lost));
  }
  double *eta = doubles((size_t) n), *x = cells(n, o.m), *add = doubles((size_t) n);
  for (int i = 0; i < n; i++) eta[i] = o.intercept;
  if (o.m) {
    // (A feature of the table is that of one coefficient at most.)
    int *of = ints((size_t) d.p);
    for (int j = 0; j < d.p; j++) of[j] = -1;
    for (int j = 0; j < o.m; j++) of[at[j]] = j;
    for (size_t e = 0; e < (size_t) n * (size_t) o.m; e++) x[e] = 0;
    init_n_ptrs(10);
    const ecomatrix_t *em = mi_table_matrix(&f.counts, f.margin);
    for (int i = 0; i < n; i++) for (int e = em->pos_vec[i]; e < em->pos_vec[i + 1]; e++) if (of[em->otu_vec[e]] >= 0) x[i + (size_t) of[em->otu_vec[e]] * n] += em->val_vec[e];
    free_all();
    size_t len = (size_t) n * (size_t) o.m;
    for (size_t e = 0; e < len; e++) if (x[e] + o.pseudocount <= 0) mi_input_error("counts", NULL, "`counts` has zeros in selected features, and the fit used no pseudocount.");
    for (size_t e = 0; e < len; e++) if (!mi_isfinite(x[e])) mi_input_error("counts", NULL, "`counts` must not contain NA, NaN, or infinite values.");
    for (size_t e = 0; e < len; e++) x[e] = log(x[e] + o.pseudocount);
    la_matmul(x, n, o.m, o.beta, 1, add);
    for (int i = 0; i < n; i++) eta[i] += add[i];
  }
  return finish_linear(&f, object, type, n, eta, d.samples);
}

static mi_node *predict_elastic_net (const mi_node *args) {

  mi_frame_t f;
  mi_dims_t  d;
  linear_t   o;
  mi_frame_begin(&f, ".predict_elastic_net", args);
  int type = dt_choice(&f, "type", "link response");
  need_counts(&f);
  mi_check_arg(&f, "counts");
  mi_check_arg(&f, "margin");
  const mi_node *object = mi_frame_value(&f, "object");
  read_linear(object, "elastic_net", &o);
  int norm = mi_norm_code(mi_node_attr(object, "norm"));
  if (norm < 0 || norm >= NORM_CSS) mi_input_error("object", NULL, "`object` must be a result of elastic_net().");
  mi_dims_read(&f, &d);
  int n = d.n, p = o.p, *col = mi_fit_columns(&d, o.features, p, "fit"), logs = norm == NORM_LOG || norm == NORM_CLR;
  if (!col) mi_input_error("counts", NULL, "`counts` has no feature names and %d features; the fit has %d.", d.p, p);
  // (Of a table with a feature twice, the first.)
  if (d.features && o.features) {
    char *seen = (char *) mi_alloc((size_t) p + 1, 1);
    memset(seen, 0, (size_t) p + 1);
    for (int j = 0; j < d.p; j++) if (col[j] >= 0) { if (seen[col[j]]) col[j] = -1; else seen[col[j]] = 1; }
  }
  double *eta = doubles((size_t) n), *add = doubles((size_t) n);
  for (int i = 0; i < n; i++) eta[i] = o.intercept;
  if (o.m) {
    double      *x = cells(n, p), *xs = cells(n, o.m);
    ecomatrix_t *em = mi_fit_table(&f, col, p);
    ecomatrix_dense(em, 1, NULL, x);
    if (logs && o.pseudocount == 0) for (size_t e = 0; e < (size_t) n * (size_t) p; e++) if (x[e] <= 0) mi_input_error("counts", NULL, "`counts` has zeros, and the fit used no pseudocount.");
    if (norm) {
      normalize(em, norm, 1, o.pseudocount, NULL);
      ecomatrix_dense(em, 1, logs ? em->clr_vec : NULL, x);
    }
    free_all();
    for (int j = 0; j < o.m; j++) memcpy(xs + (size_t) j * n, x + (size_t) o.sel[j] * n, (size_t) n * sizeof(double));
    for (size_t e = 0; e < (size_t) n * (size_t) o.m; e++) if (!mi_isfinite(xs[e])) mi_input_error("counts", NULL, "The normalized `counts` contain NA, NaN, or infinite values.");
    la_matmul(xs, n, o.m, o.beta, 1, add);
    for (int i = 0; i < n; i++) eta[i] += add[i];
  }
  return finish_linear(&f, object, type, n, eta, d.samples);
}


//======================================================
// `.predict`: by the model's kind (mieco_method(), R/mieco.r).
//======================================================
static const char *method_for (const mi_node *object) {
  static const char *const BY_KIND[][2] = {
    { "random_forest", ".predict_random_forest" }, { "coda_lasso", ".predict_coda_lasso" }, { "coda_lasso_pairwise", ".predict_coda_lasso" }, { "elastic_net", ".predict_elastic_net" },
    { "splsda", ".predict_splsda" }, { "diablo", ".predict_diablo" }, { NULL, NULL } };
  const mi_node *kind = mi_node_get(mi_node_attr(object, ".mieco"), "kind");
  for (size_t j = 0; kind && kind->type == MI_T_STRING && j < kind->n; j++) for (int k = 0; BY_KIND[k][0]; k++)
    if (kind->v.s[j] && strcmp(kind->v.s[j], BY_KIND[k][0]) == 0) return BY_KIND[k][1];
  return NULL;
}

// The new samples' table, or several by name: of a study, its counts.
static const mi_node *counts_in (const mi_node *x) {
  const mi_dataset_t *d = mi_dataset_in(x);
  if (d) return d->part.counts;
  if (!x || x->type != MI_T_LIST || mi_node_inherits(x, "data.frame")) return x;
  mi_node *out = mi_node_new(NULL, MI_T_LIST, x->n);
  for (int k = 0; k < x->n_attr; k++) mi_node_set_attr(NULL, out, x->attr_name[k], x->attr[k]);
  for (size_t k = 0; k < x->n; k++) out->v.list[k] = mi_dataset_in(x->v.list[k]) ? (mi_node *) mi_dataset_in(x->v.list[k])->part.counts : x->v.list[k];
  return out;
}

// The new samples' covariates: of a study, its metadata.
static const mi_node *covariates_in (const mi_node *x) {
  const mi_dataset_t *d = mi_dataset_in(x);
  return !d ? x : d->part.data ? d->part.data : mi_node_null(NULL);
}

static mi_node *run_predict (const mi_node *args) {
  const char *fn = method_for(mi_node_get(args, "object"));
  if (!fn) mi_input_error("object", NULL, "This result is not a model: predict() is for results of random_forest(), coda_lasso(), elastic_net(), splsda() and diablo().");
  // (A study that a binding holds, in the place of its counts or of its metadata.)
  const mi_node *names = mi_node_attr(args, "names");
  mi_node       *out   = mi_node_new(NULL, MI_T_LIST, args->n);
  for (size_t k = 0; k < args->n; k++) {
    const mi_node *x = args->v.list[k];
    if (strcmp(names->v.s[k], "counts") == 0) x = counts_in(x);
    else if (strcmp(names->v.s[k], "data") == 0 || strcmp(names->v.s[k], "given") == 0) x = covariates_in(x);
    mi_node_set(NULL, out, k, names->v.s[k], (mi_node *) x);
  }
  return mi_call(fn, out, NULL);
}


//======================================================
// `.predict_new`: `mieco predict`.
//======================================================

// The predictions as a table: a row per sample (and per block, of a list of matrices), with
// its name as `sample`, and what is `predicted`, or the columns that there are. (A column can have
// any name, "sample" too.)
typedef struct { mi_node *df; size_t k; } columns_t;

static void put_column (columns_t *t, const char *name, mi_node *x) { mi_node_set(mi_result_pool(), t->df, t->k++, name, x); }

static mi_node *sample_names (const mi_node *names, int n, int times) {
  mi_node *out = mi_node_new(mi_result_pool(), MI_T_STRING, (size_t) n * (size_t) times);
  for (size_t e = 0; e < out->n; e++) out->v.s[e] = mi_pool_string(mi_result_pool(), names ? names->v.s[e % (size_t) n] : mi_text("%d", (int) (e % (size_t) n) + 1));
  return out;
}

static mi_node *predictions_table (const mi_node *x) {
  int            several = x->type == MI_T_LIST && !mi_node_inherits(x, "data.frame"), n, p = 1, B = several ? (int) x->n : 1;
  const mi_node *first = several ? x->v.list[0] : x, *rows = NULL, *cols = NULL, *own = mi_node_attr(x, "names");
  if (mi_node_inherits(x, "data.frame"))  { rows = mi_node_attr(x, "row.names"); n = (int) rows->n; p = (int) x->n; cols = own; }
  else if (mi_node_attr(first, "dim"))    (void) mi_fit_matrix(first, &n, &p, &rows, &cols);
  else                                    { rows = own; n = (int) x->n; }
  if (rows && rows->type != MI_T_STRING) rows = NULL;
  mi_pool  *pool = mi_result_pool();
  columns_t t    = { mi_node_new(pool, MI_T_LIST, (size_t) p + 2), 0 };
  size_t    all  = (size_t) n * (size_t) B;
  if (several) {
    mi_node *block = mi_node_new(pool, MI_T_STRING, all);
    for (size_t e = 0; e < all; e++) block->v.s[e] = mi_pool_string(pool, own->v.s[e / (size_t) n]);
    put_column(&t, "block", block);
  }
  put_column(&t, "sample", sample_names(rows, n, B));
  if (mi_node_inherits(x, "data.frame")) for (int j = 0; j < p; j++) put_column(&t, cols->v.s[j], mi_node_copy(pool, x->v.list[j]));
  else if (!mi_node_attr(first, "dim")) {
    mi_node *v = mi_node_copy(pool, x);
    mi_node_set_attr(pool, v, "names", NULL);
    put_column(&t, "predicted", v);
  }
  else for (int j = 0; j < p; j++) {
    mi_node *v = mi_node_new(pool, MI_T_DOUBLE, all);
    for (int b = 0; b < B; b++) memcpy(v->v.d + (size_t) b * (size_t) n, mi_doubles(several ? x->v.list[b] : x) + (size_t) j * (size_t) n, (size_t) n * sizeof(double));
    put_column(&t, cols ? cols->v.s[j] : mi_text("V%d", j + 1), v);
  }
  mi_node *number = mi_node_new(pool, MI_T_INTEGER, all);
  for (size_t e = 0; e < all; e++) number->v.i[e] = (int) e + 1;
  t.df->n = mi_node_attr(t.df, "names")->n = t.k;
  mi_node_set_attr(pool, t.df, "class",     mi_node_string(pool, "data.frame"));
  mi_node_set_attr(pool, t.df, "row.names", number);
  return t.df;
}

// list(value = what predict() gives, table = )
static mi_node *run_predict_new (const mi_node *args) {

  const mi_node *model = mi_node_get(args, "model"), *counts = mi_node_get(args, "counts"), *names = mi_node_attr(args, "names");
  const char    *fn    = method_for(model);
  if (!fn) mi_input_error("model", NULL, "`model` is not a fitted model: predict() is for the results of coda_lasso(), coda_lasso_pairwise(), diablo(), elastic_net(), random_forest() and splsda().");
  if (IS_NULL(counts)) mi_input_error("counts", NULL, "`counts` (the new samples) is required.");

  // A table for each block of diablo(), and one of any other.
  int blocks = strcmp(fn, ".predict_diablo") == 0, several = counts->type == MI_T_LIST && !mi_node_inherits(counts, "data.frame");
  const mi_node *own = blocks ? mi_node_attr(mi_node_get(model, "scores"), "names") : NULL;
  if (blocks && !several && own && own->type == MI_T_STRING)
    mi_input_error("counts", NULL, "`counts` must be a table for each block of the model, by its name, as in \"%s=<file>\": its blocks are %s.", own->n ? own->v.s[0] : "", mi_name_list(own->v.s, (int) own->n));
  if (!blocks && several) mi_input_error("counts", NULL, "`counts` must be one table: this model has no blocks.");

  const mi_dataset_t *study = mi_dataset_in(counts);
  const mi_arg_t     *table = mi_fn_args(fn);
  mi_node            *out   = mi_node_new(NULL, MI_T_LIST, args->n + 2);
  const mi_node      *data = NULL, *given = NULL;
  size_t              n    = 0;
  mi_node_set(NULL, out, n++, "object", (mi_node *) model);
  mi_node_set(NULL, out, n++, "counts", (mi_node *) counts_in(counts));
  for (size_t k = 0; k < args->n; k++) {
    const char    *nm = names->v.s[k];
    const mi_node *x  = args->v.list[k];
    int            a  = 0;
    if (strcmp(nm, "model") == 0 || strcmp(nm, "counts") == 0) continue;
    if (strcmp(nm, "data")  == 0) { data  = covariates_in(x); continue; }
    if (strcmp(nm, "given") == 0) { given = covariates_in(x); continue; }
    while (table[a].name && strcmp(table[a].name, nm) != 0) a++;
    if (!table[a].name && strcmp(nm, "cpus") == 0) continue;   // (Which every command takes.)
    mi_node_set(NULL, out, n++, nm, (mi_node *) x);
  }

  // The covariates of a fit that has them: the metadata of the study that the counts are from, where
  // none is given.
  if (!IS_NULL(mi_node_attr(model, "given_model"))) {
    if (IS_NULL(given) && IS_NULL(data) && study) data = study->part.data;
    if (!IS_NULL(data))  mi_node_set(NULL, out, n++, "data",  (mi_node *) data);
    if (!IS_NULL(given)) mi_node_set(NULL, out, n++, "given", (mi_node *) given);
  }
  out->n = mi_node_attr(out, "names")->n = n;
  mi_node *value = mi_call(fn, out, NULL);
  return mi_list(2, "value", value, "table", predictions_table(value));
}

static const mi_arg_t ARGS_SPLSDA[] = {
  MI_ARG("object"), MI_ARG("counts"), MI_ARG_INT("margin", 1), MI_ARG_NULL("n_axes"), MI_ARG_STR("prediction", "max"), MI_ARG_STR("type", "class"), MI_ARG_CPUS, MI_ARGS_END };
static const mi_arg_t ARGS_LINEAR[] = {
  MI_ARG("object"), MI_ARG("counts"), MI_ARG_NULL("data"), MI_ARG_NULL("given"), MI_ARG_INT("margin", 1), MI_ARG_CHOICES("type", "link response"), MI_ARGS_END };

// (Not listed among the functions: a binding's predict() is a method of a result.)
const mi_fn_t FNS_PREDICT[] = {
  { ".predict",             run_predict,         NULL },
  { ".predict_new",         run_predict_new,     NULL },
  { ".predict_splsda",      predict_splsda,      ARGS_SPLSDA },
  { ".predict_coda_lasso",  predict_coda,        ARGS_LINEAR },
  { ".predict_elastic_net", predict_elastic_net, ARGS_LINEAR },
  { NULL, NULL, NULL } };
