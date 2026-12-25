// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The ordinations with a model by name (plans/core_call.md): rda(), cca(),
// dbrda() and capscale(), whose formulas are the core's (formula.h), and
// capda(). Ported from mieco's own R code (MIT, the owner's): R/rda.r, R/cca.r,
// R/dbrda.r, R/capscale.r, R/capda.r and lda_flip() of R/lda.r, whose functions
// are named at each part.

#include "ord.h"
#include "call.h"
#include "linalg.h"
#include "stats.h"
#include "pca.h"
#include "cca.h"
#include "dbrda.h"
#include "pcoa.h"
#include "lda.h"
#include "capda.h"

static double *doubles (size_t n) { return (double *) mi_alloc(n + 1, sizeof(double)); }

static int is_formula (const mi_node *x) { return x && x->type == MI_T_FORMULA; }
static int is_null    (const mi_node *x) { return !x || x->type == MI_T_NULL; }


//======================================================
// The arguments that say the model.
//======================================================

// An argument that the function itself has set: missing() says no then.
static void set_arg (mi_frame_t *f, const char *name, const mi_node *value) {
  mi_frame_replace(f, name, value);
  for (int a = 0; a < f->n_args; a++) if (strcmp(f->table[a].name, name) == 0) f->given[a] = 1;
}

// The second argument takes a formula or, as shorthand, one variable (the same
// as `groups`).
static void second_arg (mi_frame_t *f) {
  const mi_node *x = mi_frame_value(f, "formula"), *data = mi_frame_value(f, "data");
  if (!mi_given(f, "formula") || is_formula(x) || (is_null(x) && mi_given(f, "groups"))) return;
  if (x->type == MI_T_STRING && x->n == 1 && x->v.s[0] && strchr(x->v.s[0], '~')) {
    mi_formula_t     fo;
    mi_formula_err_t err = { 0 };
    mi_data_t        d;
    memset(&d, 0, sizeof(d));
    if (mi_node_attr(data, "dim") || mi_node_inherits(data, "data.frame")) (void) mi_data_read(data, &d, &err);
    if (mi_formula_read(x->v.s[0], d.node, "`formula` must be a formula, such as `~ treatment + ph`.", &fo, &err)) mi_formula_raise(&err);
    // (As R writes it: a level's own history has it so.)
    mi_node *as = mi_node_new(mi_result_pool(), MI_T_FORMULA, 1);
    (void) mi_formula_parse(x->v.s[0], &fo, &err);
    as->v.s[0] = mi_pool_string(mi_result_pool(), mi_formula_text(&fo));
    set_arg(f, "formula", as);
    return;
  }
  if (mi_given(f, "groups")) mi_input_error(NULL, NULL, "Give `groups` or `formula`, not both.");
  set_arg(f, "groups",  x);
  set_arg(f, "formula", mi_node_null(NULL));
}

// ord_formula_check(): a formula in place of `data` or `groups`; and the table
// or distances given as a formula's left side (formula_dm(), split_lhs()),
// which the binding has evaluated: `.lhs` is that formula, and `.rhs` the one
// without its left side. Returns whether there was one.
static int left_side (mi_frame_t *f, const char *input, int split) {
  const mi_node *x = mi_frame_value(f, input), *rhs = mi_node_attr(x, ".rhs"), *groups = mi_frame_value(f, "groups");
  if (rhs && !is_null(groups) && is_null(mi_frame_value(f, "data")) && mi_node_inherits(groups, "data.frame")) {
    set_arg(f, "data",   groups);
    set_arg(f, "groups", mi_node_null(NULL));
  }
  if (!x && !split) mi_error("argument \"%s\" is missing, with no default", input);
  if (!split || rhs) if (is_formula(mi_frame_value(f, "data")) || is_formula(mi_frame_value(f, "groups")))
    mi_input_error(NULL, NULL, "The formula comes before the data: %s(%s, ~ a + b, data = meta), or one variable: %s(%s, groups = \"a\", data = meta).",
                   f->fn, input, f->fn, input);
  if (!rhs) return 0;
  if (!is_null(mi_frame_value(f, "formula"))) {
    if (!split && strcmp(input, "counts") == 0)
      mi_input_error(NULL, NULL, "Give either a formula with the table on its left-hand side, or `counts` and `formula`, not both.");
    mi_input_error(NULL, NULL, "Give either a formula with the distances on its left-hand side (`dm`), or `dm` and `formula`, not both.");
  }
  const mi_node *error = mi_node_attr(x, ".error");
  if (error) mi_error("%s", error->v.s[0]);
  set_arg(f, "formula", rhs);
  mi_node *bare = mi_node_new(mi_result_pool(), MI_T_NULL, 0);
  *bare = *x;
  bare->n_attr = 0;
  for (int a = 0; a < x->n_attr; a++) if (strcmp(x->attr_name[a], ".lhs") != 0 && strcmp(x->attr_name[a], ".rhs") != 0)
    mi_node_set_attr(mi_result_pool(), bare, x->attr_name[a], x->attr[a]);
  mi_frame_replace(f, input, bare);
  return 1;
}

// The design: the conditions' columns and then the constraints'.
typedef struct {
  int                n, pz, px;
  double            *x;       // n x (pz + px)
  const mi_node     *names;   // The columns', or NULL without any.
  mi_model_design_t  m;
} model_t;

// The groups as a table of one column, and the formula that names it
// (test_groups(), and ord_model()'s use of it).
static const mi_node *groups_table (const mi_variable_t *v, const mi_node *data, const char **formula) {
  const char *name = v->column;
  if (!name) {
    mi_data_t        d;
    mi_formula_err_t err = { 0 };
    name = "group";
    if (!mi_data_read(data, &d, &err) && d.node) for (int k = 1; mi_data_column(d.node, name); k++) name = mi_text("group.%d", k);
  }
  // (A factor's level NA is one like any other, by a name of its own.)
  mi_node       *col = mi_node_new(NULL, MI_T_NULL, 0), *df = mi_df_new((int) v->values->n);
  const mi_node *lev = mi_node_attr(v->values, "levels");
  *col = *v->values;
  col->n_attr = 0;
  for (int a = 0; a < v->values->n_attr; a++) if (strcmp(v->values->attr_name[a], "names") != 0) mi_node_set_attr(NULL, col, v->values->attr_name[a], v->values->attr[a]);
  if (lev && lev->type == MI_T_STRING && mi_any_missing(lev)) {
    mi_factor_t g;
    mi_factor_read(col, "groups", &g);
    col = mi_factor_node(&g);
  }
  mi_df_add(df, name, col);
  *formula = mi_text("~ %s", mi_name_code(name));
  return df;
}

// ord_model() and cord_design(), for the n samples `labels`.
static void read_model (const mi_frame_t *f, int no_groups, int n, const mi_node *labels, int optional, model_t *d) {

  const mi_node     *groups = mi_frame_value(f, "groups"), *formula = mi_frame_value(f, "formula"), *data = mi_frame_value(f, "data");
  const char *const *ids = labels && labels->n == (size_t) n ? labels->v.s : NULL;
  const char        *text;
  int               *rows = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  mi_formula_err_t err = { 0 };
  memset(d, 0, sizeof(*d));
  d->n = n;

  if (!is_null(groups)) {
    if (!is_null(formula)) mi_input_error(NULL, NULL, "Give `groups` or `formula`, not both.");
    mi_variable_t v;
    mi_test_groups(f, ids, n, "`dm`", &v);
    data = groups_table(&v, data, &text);
    for (int i = 0; i < n; i++) rows[i] = i;
  }
  else if (is_null(formula)) {
    if (optional && no_groups) { d->x = doubles(0); return; }
    mi_input_error(NULL, NULL, "%sOr give `data` and a `formula`, such as `formula = ~ a + b`.",
                   no_groups ? "`groups` is required: one value per sample, or a column name of `data`. "
                             : "`groups` is NULL (a misspelled column, such as meta$tretment?). ");
  }
  else {
    if (is_null(data)) mi_input_error("data", NULL, "`data` is required with `formula`: the sample metadata.");
    mi_data_t t;
    text = formula->v.s[0];
    if (mi_data_read(data, &t, &err)) mi_formula_raise(&err);
    data = t.node;
    if (mi_match_rows(ids, n, t.rows, t.n, "`dm`", "`data`", "row", &rows, &err)) mi_formula_raise(&err);
  }
  if (mi_model_design(text, data, NULL, rows, n, 1, &d->m, &err)) mi_formula_raise(&err);

  d->pz = d->m.has_z ? d->m.z.p : 0;
  d->px = d->m.x.p;
  d->x  = doubles((size_t) n * (size_t) (d->pz + d->px));
  if (d->pz) memcpy(d->x, d->m.z.x, (size_t) n * (size_t) d->pz * sizeof(double));
  if (d->px) memcpy(d->x + (size_t) n * (size_t) d->pz, d->m.x.x, (size_t) n * (size_t) d->px * sizeof(double));
  mi_node *names = mi_node_new(NULL, MI_T_STRING, (size_t) (d->pz + d->px));
  for (int j = 0; j < d->pz + d->px; j++) names->v.s[j] = j < d->pz ? d->m.z.columns[j] : d->m.x.columns[j - d->pz];
  if (names->n) d->names = names;
}


//======================================================
// The result (cord_result(), R/dbrda.r).
//======================================================

// Of fewer than 2 samples (cord_empty()).
static void empty_result (int n, const model_t *d, cord_result_t *r) {
  memset(r, 0, sizeof(*r));
  r->n         = n;
  r->p         = d->pz + d->px;
  r->n_biplot  = d->px;
  r->converged = 1;
  r->kept      = (int *) mi_alloc((size_t) r->p + 1, sizeof(int));
  for (int j = 0; j < r->p; j++) r->kept[j] = 1;
}

// cord_vif(): the variance inflation factors of the model's columns, with the
// samples' weights sqrt_w^2, or uniform.
static mi_node *inflation (const model_t *d, const int *kept, const double *sqrt_w) {
  int     n = d->n, p = d->pz + d->px, q = 0;
  double *out = doubles((size_t) p), *w = doubles((size_t) n), *xc = doubles((size_t) n * (size_t) p);
  for (int j = 0; j < p; j++) { out[j] = MI_NA_REAL; q += kept[j]; }
  if (n >= 2 && q) {
    for (int i = 0; i < n; i++) w[i] = sqrt_w ? sqrt_w[i] * sqrt_w[i] : 1.0 / n;
    double total = mi_sum(w, (size_t) n, 0), *work = doubles((size_t) n), mean;
    for (int i = 0; i < n; i++) w[i] /= total;
    int *of = (int *) mi_alloc((size_t) q, sizeof(int));
    for (int j = 0, a = 0; j < p; j++) if (kept[j]) {
      const double *x = d->x + (size_t) j * n;
      for (int i = 0; i < n; i++) work[i] = x[i] * w[i];
      mean = mi_sum(work, (size_t) n, 0);
      for (int i = 0; i < n; i++) xc[i + (size_t) a * n] = sqrt(w[i]) * (x[i] - mean);
      of[a++] = j;
    }
    la_qr_t f;
    la_qr_new(&f, xc, n, q, 1e-7);
    int     r = f.rank, zero;
    double *inv = doubles((size_t) r * (size_t) r), *row = doubles((size_t) r);
    memset(inv, 0, (size_t) r * (size_t) r * sizeof(double));
    for (int a = 0; a < r; a++) inv[a + (size_t) a * r] = 1;
    la_backsolve(f.qr, n, r, inv, r, r, 1, 0, &zero);
    for (int a = 0; a < r; a++) {
      for (int b = 0; b < r; b++) row[b] = inv[a + (size_t) b * r] * inv[a + (size_t) b * r];
      const double *x = xc + (size_t) f.pivot[a] * n;
      out[of[f.pivot[a]]] = mi_sum(row, (size_t) r, 0) * mi_dot(x, x, (size_t) n);
    }
  }
  return mi_numbers(out, p, d->names);
}

// dbrda_centroids(): the mean of `u` in each level of each category of the
// constraints, m columns of which the first kc are its, times `scale`; those
// near 0, and those that repeat an earlier one, left out. With `w`, cca()'s
// sqrt(r), weighted means of u / w. NULL without any.
static mi_node *centroids (const model_t *d, const cord_result_t *r, double scale, const mi_node *cols, const double *w) {

  int n = d->n, nu = r->n_u, m = 0, most = 0;
  if (!nu || !d->px) return NULL;
  const mi_model_frame_t *mf = &d->m.frame;
  const mi_terms_t       *t  = &d->m.terms;
  // (A logical column is a category of the model, but gets none.)
#define EACH_CATEGORY for (int v = 0; v < t->n_vars; v++) if (mf->col[v].category && !(mf->col[v].logical && t->vars[v].kind == MI_V_COLUMN))
  EACH_CATEGORY most += mf->col[v].n_levels;
  if (!most) return NULL;

  double      *all   = doubles((size_t) most * (size_t) nu), *y = doubles((size_t) n * (size_t) nu), *one = doubles((size_t) n), *row = doubles((size_t) nu);
  const char **names = (const char **) mi_alloc((size_t) most, sizeof(char *));
  for (int i = 0; i < n; i++) one[i] = w ? w[i] * w[i] : 1;
  for (int j = 0; j < nu; j++) for (int i = 0; i < n; i++) y[i + (size_t) j * n] = w ? r->u[i + (size_t) j * n] * w[i] : r->u[i + (size_t) j * n];

  EACH_CATEGORY {
    const mi_column_t *c = &mf->col[v];
    int     L = c->n_levels;
    double *size = doubles((size_t) L), *sum = doubles((size_t) L * (size_t) nu);
    char   *used = (char *) mi_alloc((size_t) L + 1, 1);
    memset(used, 0, (size_t) L + 1);
    for (int i = 0; i < n; i++) used[c->code[i]] = 1;
    mi_group_sums(one, (size_t) n, 1, c->code, L, size);
    mi_group_sums(y, (size_t) n, (size_t) nu, c->code, L, sum);
    for (int l = 0; l < L; l++) if (used[l]) {
      int same = 0;
      for (int j = 0; j < nu; j++) all[m + (size_t) j * most] = sum[l + (size_t) j * L] / size[l];
      for (int e = 0; e < m && !same; e++) {
        same = 1;
        for (int j = 0; j < nu && same; j++) same = all[e + (size_t) j * most] == all[m + (size_t) j * most];
      }
      names[m] = mi_text("%s%s", t->vars[v].code, c->levels[l] ? c->levels[l] : "NA");
      if (!same) m++;
    }
  }
#undef EACH_CATEGORY
  int k = 0;
  for (int e = 0; e < m; e++) {
    for (int j = 0; j < nu; j++) row[j] = all[e + (size_t) j * most] * all[e + (size_t) j * most];
    if (!(mi_sum(row, (size_t) nu, 0) > 1e-4)) continue;
    for (int j = 0; j < nu; j++) all[k + (size_t) j * most] = all[e + (size_t) j * most];
    names[k++] = names[e];
  }
  if (!k) return NULL;
  mi_node *out = mi_named_matrix(NULL, k, r->m, mi_strings(names, k), cols);
  for (int j = 0; j < r->n_con; j++) for (int e = 0; e < k; e++) out->v.d[e + (size_t) j * k] = all[e + (size_t) j * most] * scale;
  return out;
}

// dbrda_r_squared(), of p constraints and q conditions.
static void r_squared (const cord_result_t *r, int n, int p, int q, double *r2) {
#define ADJ(r, m) (1 - (1 - (r)) * (n - 1) / (n - (m) - 1))
  r2[0] = r2[1] = MI_NA_REAL;
  if (!(r->real > 0) || !(r->total > 0)) return;
  r2[0] = r->constrained / r->real;
  if (n - p - q - 1 <= 0) return;
  double rc = r->conditional / r->total;
  r2[1] = q == 0 ? ADJ(r2[0], p) : ADJ(r2[0] + rc, p + q) - ADJ(rc, q);
#undef ADJ
}

// `positive`: capscale(). `scale` NaN: rda()'s and dbrda()'s constant. `r2`:
// NULL, or the two that stand for r_squared()'s. `sqrt_w`: cca()'s.
static mi_node *constrained (const model_t *d, const cord_result_t *r, int k, const mi_node *labels, const char *method, const char *prefix,
                             const char *prefix_u, int positive, double scale, const double *r2, const double *sqrt_w) {

  int n = d->n, m = r->m, kc = r->n_con, want = k < n - 1 ? k : n - 1, qz = 0, qx = 0;
  const char *lost = "";
  for (int j = 0; j < r->p; j++) {
    if (r->kept[j]) { if (j < d->pz) qz++; else qx++; }
    else lost = mi_text("%s%s'%s'", lost, *lost ? ", " : "", d->names->v.s[j]);
  }
  if (*lost) {
    mi_message_t said = { mi_text("Dropped model columns that are linear combinations of the ones before them (or of the conditions): %s", lost), NULL, NULL, NULL, NULL, 0 };
    mi_message(&said);
  }
  if (mi_isnan(scale)) scale = sqrt(sqrt((n - 1) * r->total));   // vegan's scores() constant
  // Axes with eigenvalues that aren't positive have no coordinates.
  if (m < want) mi_axes_warning(m, want);

  mi_node *cols = NULL, *kept = mi_node_new(NULL, MI_T_STRING, (size_t) r->n_biplot);
  if (m) {
    cols = mi_node_new(mi_result_pool(), MI_T_STRING, (size_t) m);
    for (int j = 0; j < m; j++) cols->v.s[j] = mi_pool_string(mi_result_pool(), mi_text("%s%d", j < kc ? prefix : prefix_u, j < kc ? j + 1 : j - kc + 1));
  }
  for (int j = 0, a = 0; j < d->px && a < r->n_biplot; j++) if (r->kept[d->pz + j]) kept->v.s[a++] = d->names->v.s[d->pz + j];
  mi_node *biplot = mi_named_matrix(NULL, r->n_biplot, m, kept, cols);
  for (size_t e = 0; e < (size_t) r->n_biplot * (size_t) kc; e++) biplot->v.d[e] = r->biplot[e];

  // Rounding can leave a tiny negative remainder.
  static const char *const PARTS[] = { "conditional", "constrained", "unconstrained", "imaginary" };
  double rest = r->real - r->conditional - r->constrained;
  if (fabs(rest) < 1.4901161193847656e-08 * fabs(r->total)) rest = 0;
  const double inertia[] = { r->conditional, r->constrained, rest, r->imaginary };

  double own[2], *x = doubles((size_t) n * (size_t) m), *prop = doubles((size_t) m);
  if (!r2) { r_squared(r, n, qx, qz, own); r2 = own; }
  for (size_t e = 0; e < (size_t) n * (size_t) m; e++) x[e] = r->scores[e] * scale;
  for (int j = 0; j < m; j++) prop[j] = r->eig[j] / (r->real - r->conditional);

  mi_node *out = mi_ord_new(method, x, n, m, labels, cols, r->eig, prop);
  mi_set(out, "trace",           mi_dbl(r->total));
  mi_set(out, "inertia",         mi_numbers(inertia, 3 + positive, mi_strings(PARTS, 3 + positive)));
  mi_set(out, "constrained_eig", mi_numbers(r->con_eig, r->n_con_eig, NULL));
  mi_set(out, "r_squared",       mi_dbl(r2[0]));
  mi_set(out, "adj_r_squared",   mi_dbl(r2[1]));
  mi_set(out, "biplot",          biplot);
  mi_set(out, "centroids",       centroids(d, r, scale, cols, sqrt_w));
  if (d->px) mi_set(out, "vif",  inflation(d, r->kept, sqrt_w));
  return out;
}

static const mi_node *columns_of (const mi_node *x) {
  const mi_node *c = mi_node_attr(x, "dimnames")->v.list[1];
  return c->type == MI_T_STRING ? c : NULL;
}


//======================================================
// rda() and cca() (R/rda.r, R/cca.r).
//======================================================

// What the two do before their kernels: the arguments in R's order, `checks`
// those before the rule for missing metadata, and the model.
static mi_node *read_counts (mi_frame_t *f, const char *const *checks, int *k, mi_dims_t *d, model_t *m) {

  static const char *const COUNTS[] = { "counts", NULL }, *const VARS[] = { "groups", "formula", NULL };
  second_arg(f);
  if (mi_split_given(f)) { left_side(f, "counts", 1); return mi_split_run(f); }
  int no_groups = !mi_given(f, "groups");
  if (left_side(f, "counts", 0) && is_null(mi_frame_value(f, "groups"))) no_groups = 1;
  for (int j = 0; checks[j]; j++) mi_check_arg(f, checks[j]);
  if (mi_na_rule(f, COUNTS, VARS, 0)) { mi_check_arg(f, "counts"); mi_check_arg(f, "margin"); }
  if (mi_frame_value(f, "seed")) mi_check_arg(f, "seed");
  mi_check_arg(f, "cpus");
  *k = mi_ord_axes(f);
  int rda = strcmp(f->fn, "rda") == 0;
  if (rda) (void) mi_flag_arg(f, "scale");
  mi_dims_read(f, d);
  read_model(f, no_groups, d->n, d->samples, 1, m);
  return NULL;
}

static mi_node *run_rda (const mi_node *args) {

  static const char *const CHECKS[] = { "counts", "norm", "pseudocount", "margin", NULL };
  mi_frame_t    f;
  mi_dims_t     d;
  model_t       m;
  cord_result_t r;
  int           k;
  double       *load = NULL;
  mi_frame_begin(&f, "rda", args);
  mi_node *split = read_counts(&f, CHECKS, &k, &d, &m);
  if (split) return split;

  if (d.n < 2) empty_result(d.n, &m, &r);
  else {
    pca_table_t t;
    init_n_ptrs(10);
    double trace = pca_table_set(mi_table_matrix(&f.counts, f.margin), f.norm, f.pseudocount, mi_flag_arg(&f, "scale"), f.cpus, &t);
    rda_solve(&t, trace, m.x, m.pz + m.px, m.pz, k, f.cpus, &r);
    size_t cells = (size_t) d.p * (size_t) r.m;
    load = doubles(cells);
    rda_loadings(&t, &r, f.cpus, load);
    free_all();
    if (!r.converged) mi_warning("RDA did not converge; coordinates may be inexact."); // # nocov
    // vegan's species scores, scaling 2: v sqrt(eig / trace) const, with v =
    // Y'u / sqrt(eig) and const = ((n - 1) trace)^(1/4), Y the table divided by
    // sqrt(n - 1).
    double by = sqrt(sqrt((d.n - 1) * r.total)) / sqrt((d.n - 1) * r.total);
    for (size_t e = 0; e < cells; e++) load[e] *= by;
  }
  mi_node *out = constrained(&m, &r, k, d.samples, "rda", "RDA", "PC", 0, NAN, NULL, NULL);
  mi_set(out, "loadings", mi_named_matrix(load, d.p, r.m, d.features, columns_of(out)));
  mi_ord_end(&f, out, NULL, mi_norm_id(f.norm));
  return out;
}

// cca_r_squared()
static void weighted_r_squared (const cord_result_t *r, const double *perm, const double *perm_z, int n_perm, const model_t *d, double *r2) {
#define ADJ(r, m) (1 - (1 - (r)) / (1 - (m)))
  int rz = 0, rx = 0;
  r2[0] = r2[1] = MI_NA_REAL;
  if (!(r->total > 0)) return;
  for (int j = 0; j < r->p; j++) if (r->kept[j]) { if (j < d->pz) rz++; else rx++; }
  r2[0] = r->constrained / r->total;
  if (rx == 0) { r2[1] = 0; return; }
  if (n_perm == 0 || d->n - 1 - rz - rx <= 0) return;
  double mean = mi_mean(perm, (size_t) n_perm, 0) / r->total, rc = r->conditional / r->total;
  r2[1] = rz == 0 ? ADJ(r2[0], mean) : ADJ(r2[0] + rc, mean) - ADJ(rc, mi_mean(perm_z, (size_t) n_perm, 0) / r->total);
#undef ADJ
}

static mi_node *run_cca (const mi_node *args) {

  static const char *const CHECKS[] = { "counts", "margin", NULL };
  mi_frame_t    f;
  mi_dims_t     d;
  model_t       m;
  mi_perms_t    pm;
  cord_result_t r;
  int           k;
  double       *load = NULL, r2[2];
  mi_frame_begin(&f, "cca", args);
  mi_node *split = read_counts(&f, CHECKS, &k, &d, &m);
  if (split) return split;
  memset(&pm, 0, sizeof(pm));
  mi_perms_read(&f, d.n, &pm);
  int     n_perm = m.px ? pm.n : 0;
  double *w = doubles((size_t) d.n), *perm = doubles((size_t) n_perm), *perm_z = doubles((size_t) n_perm);
  for (int i = 0; i < d.n; i++) w[i] = 1;

  if (d.n < 2) {
    mi_check_one_sample(&f, &d, "CCA");
    empty_result(d.n, &m, &r);
  }
  else {
    int           n, p, *empty;
    double       *down;
    cord_design_t des;
    init_n_ptrs(10);
    double trace = cca_table_set(mi_table_matrix(&f.counts, f.margin), f.cpus, &n, &p, &empty, 0, &down);
    if (trace < 0) mi_empty_samples(empty, &d, "CCA");
    cca_solve(trace, n, m.x, m.pz + m.px, m.pz, k, f.cpus, &des, &r);
    load = doubles((size_t) p * (size_t) r.m);
    cca_loadings(&r, load);
    memcpy(w, cca_sqrt_r(), (size_t) n * sizeof(double));
    if (n_perm) {
      perm_source_t ps;
      mi_perms_source(&f, &pm, n, &ps);
      cca_perms(&des, m.x, 0, &ps, n_perm, perm, perm_z);
    }
    if (!r.converged) mi_warning("CCA did not converge; coordinates may be inexact."); // # nocov
  }
  weighted_r_squared(&r, perm, perm_z, n_perm, &m, r2);

  mi_node *out = constrained(&m, &r, k, d.samples, "cca", "CCA", "CA", 0, 1, r2, w);
  mi_set(out, "loadings", mi_named_matrix(load, d.p, r.m, d.features, columns_of(out)));
  for (int i = 0; i < d.n; i++) w[i] *= w[i];
  mi_set(out, "weights", mi_numbers(w, d.n, d.samples));
  mi_ord_end(&f, out, NULL, NULL);
  return out;
}


//======================================================
// dbrda() and capscale() (constrained_ord() and
// dbrda_core(), R/dbrda.r).
//======================================================
static mi_node *run_distances (const mi_node *args, const char *fn) {

  static const char *const DM[] = { "dm", NULL }, *const VARS[] = { "groups", "formula", NULL };
  int           positive = strcmp(fn, "capscale") == 0;
  mi_frame_t    f;
  mi_frame_begin(&f, fn, args);
  second_arg(&f);
  if (mi_split_given(&f)) { left_side(&f, "dm", 1); return mi_split_run(&f); }
  mi_check_arg(&f, "cpus");
  int k = mi_ord_axes(&f), no_groups = !mi_given(&f, "groups");
  if (left_side(&f, "dm", 0) && is_null(mi_frame_value(&f, "groups"))) no_groups = 1;
  mi_na_rule(&f, DM, VARS, 0);

  mi_distances_t d;
  model_t        m;
  cord_result_t  r;
  mi_dist_read(mi_frame_value(&f, "dm"), "dm", &d);
  const mi_node *labels = mi_dist_labels(&d);
  read_model(&f, no_groups, d.n, labels, 0, &m);

  // vegan divides distances by sqrt(n - 1) when any is 4 or more.
  double top = 0;
  for (size_t p = 0; p < (size_t) d.n_dist; p++) if (d.dm[p] > top) top = d.dm[p];
  if (d.n < 2) empty_result(d.n, &m, &r);
  else {
    dbrda_solve(d.dm, d.n, m.x, m.pz + m.px, m.pz, k, top >= 4 + 2.220446049250313e-16 ? 1.0 / (d.n - 1) : 1, positive, f.cpus, &r);
    if (!r.converged) mi_warning("%s did not converge; coordinates may be inexact.", positive ? "capscale" : "db-RDA"); // # nocov
  }
  mi_node *out = constrained(&m, &r, k, labels, fn, positive ? "CAP" : "dbRDA", "MDS", positive, NAN, NULL, NULL);
  mi_ord_end(&f, out, mi_own_title(mi_frame_value(&f, "dm")), NULL);
  return out;
}

static mi_node *run_dbrda    (const mi_node *args) { return run_distances(args, "dbrda"); }
static mi_node *run_capscale (const mi_node *args) { return run_distances(args, "capscale"); }


//======================================================
// capda() (R/capda.r).
//======================================================

// Each column divided by the root of its sum of squares.
static double *unit_columns (const double *x, int n, int p) {
  double *q = doubles((size_t) n * (size_t) p);
  for (int j = 0; j < p; j++) {
    double s = sqrt(mi_dot(x + (size_t) j * n, x + (size_t) j * n, (size_t) n));
    for (int i = 0; i < n; i++) q[i + (size_t) j * n] = x[i + (size_t) j * n] / s;
  }
  return q;
}

// capda_singular_from(): the first number of axes (from 1) at which the groups
// barely vary within them, or M + 1.
static int singular_from (const double *points, int n, int M, const mi_factor_t *g, const double *size) {
  size_t  P = (size_t) M, G = (size_t) g->n_levels;
  double *q = unit_columns(points, n, M), *s = doubles(G * P), *w = doubles(P * P), *b = doubles(P * P);
  mi_group_sums(q, (size_t) n, P, g->code, g->n_levels, s);
  for (size_t e = 0; e < G * P; e++) s[e] /= sqrt(size[e % G]);
  la_crossprod(q, n, M, q, M, w);
  la_crossprod(s, g->n_levels, M, s, M, b);
  for (size_t e = 0; e < P * P; e++) w[e] -= b[e];
  // The pivots of its Cholesky (LDL') factorization.
  double *L = doubles(P * P), *d = doubles(P), *t = doubles(P);
  for (int j = 0; j < M; j++) {
    for (int h = 0; h < j; h++) { double l = L[j + h * P]; t[h] = l * l * d[h]; }
    d[j] = w[j + j * P] - mi_sum(t, (size_t) j, 0);
    if (!(d[j] > 1e-8)) return j + 1;
    for (int i = j + 1; i < M; i++) {
      double a = 0;
      for (int h = 0; h < j; h++) a += L[j + h * P] * d[h] * L[i + h * P];
      L[i + j * P] = (w[i + j * P] - a) / d[j];
    }
  }
  return M + 1;
}

static int axes_arg (const mi_frame_t *f, const char *name) {
  if (is_null(mi_frame_value(f, name))) return 0;
  if (strcmp(name, "n_axes") == 0) return mi_ord_axes(f);
  return (int) mi_ord_arg(f, name, mi_text("`%s` must be a whole number of at least 1, or NULL.", name), 1, 1, INFINITY);
}

static mi_node *run_capda (const mi_node *args) {

  static const char *const DM[] = { "dm", NULL }, *const VARS[] = { "groups", "strata", NULL };
  mi_frame_t f;
  mi_frame_begin(&f, "capda", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  mi_only_with_split(&f);
  mi_check_arg(&f, "seed");
  mi_check_arg(&f, "cpus");
  int n_axes = axes_arg(&f, "n_axes"), n_pcoa = axes_arg(&f, "n_pcoa_axes"), most = axes_arg(&f, "max_pcoa_axes");
  if (!mi_frame_value(&f, "dm")) mi_error("argument \"dm\" is missing, with no default");
  mi_na_rule(&f, DM, VARS, 0);
  mi_distances_t dm;
  mi_dist_read(mi_frame_value(&f, "dm"), "dm", &dm);
  int                n      = dm.n;
  const mi_node     *labels = mi_dist_labels(&dm);
  const char *const *ids    = labels && labels->n == (size_t) n ? labels->v.s : NULL;

  // The groups, and the strata.
  mi_variable_t v;
  mi_factor_t   g;
  mi_perms_t    pm;
  memset(&pm, 0, sizeof(pm));
  mi_test_groups(&f, ids, n, "`dm`", &v);
  mi_perms_strata(&pm, mi_sample_values(&f, "strata", ids, n, "`dm`"));
  mi_factor_read(v.values, "groups", &g);
  int G = g.n_levels, k;
  if (G < 2) mi_input_error("groups", NULL, "`groups` must have at least two different values.");
  mi_perms_read(&f, n, &pm);
  perm_source_t ps;
  mi_perms_source(&f, &pm, n, &ps);

  // How many PCoA axes to compute.
  if (n_pcoa) {
    if (n_pcoa > n - G)
      mi_input_error("n_pcoa_axes", NULL, "`n_pcoa_axes` must be at most the number of samples minus the number of groups: %d - %d = %d.", n, G, n - G);
    k = n_pcoa;
  }
  else {
    if (n - G - 1 < 1)
      mi_input_error("n_pcoa_axes", NULL, "capda() needs at least two more samples than groups to choose `n_pcoa_axes` (%d samples, %d groups); or give `n_pcoa_axes`.", n, G);
    k = most ? most : 50;
    if (k > n - G - 1) k = n - G - 1;
  }

  // The PCoA axes with positive eigenvalues, as pcoa().
  int     steps, converged, M = 0;
  double *points = doubles((size_t) n * (size_t) k), *eig = doubles((size_t) k);
  (void) pcoa_axes(dm.dm, n, k, f.cpus, points, eig, doubles((size_t) k), &steps, &converged);
  if (!converged) mi_warning("PCoA did not converge; coordinates may be inexact."); // # nocov
  double low = 1.4901161193847656e-08 * eig[0];
  for (int j = 0; j < k; j++) M += eig[j] > (low > 0 ? low : 0);
  if (n_pcoa && M < n_pcoa)
    mi_input_error("n_pcoa_axes", NULL, "Only %d PCoA axes have positive eigenvalues: `n_pcoa_axes` must be at most %d.", M, M);
  if (M < 1) mi_input_error(NULL, NULL, "The distances have no PCoA axes with positive eigenvalues.");

  // Leave-one-out classification success for each number of axes; misclassified
  // from the first at which the groups barely vary within.
  double *size = doubles((size_t) G), *prior = doubles((size_t) G);
  int    *loo  = (int *) mi_alloc((size_t) n * (size_t) M, sizeof(int));
  for (int l = 0; l < G; l++) size[l] = 0;
  for (int i = 0; i < n; i++) size[g.code[i]]++;
  for (int l = 0; l < G; l++) prior[l] = size[l] / n;
  lda_loo(points, n, M, g.code, G, prior, f.cpus, loo, doubles((size_t) n * (size_t) G));
  int from = singular_from(points, n, M, &g, size), n_ms = n_pcoa ? 1 : M, m = 0, best = -1;
  for (size_t e = (size_t) (from - 1) * n; e < (size_t) n * (size_t) M; e++) loo[e] = MI_NA_INT;

  mi_node  *success = mi_df_new(n_ms), *ms = mi_node_new(mi_result_pool(), MI_T_INTEGER, (size_t) n_ms), *overall = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) n_ms);
  mi_node **by      = (mi_node **) mi_alloc((size_t) G, sizeof(mi_node *));
  for (int l = 0; l < G; l++) by[l] = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) n_ms);
  for (int a = 0; a < n_ms; a++) {
    int hits = 0, q = ms->v.i[a] = n_pcoa ? n_pcoa : a + 1;
    for (int i = 0; i < n; i++) if (loo[i + (size_t) (q - 1) * n] == g.code[i] + 1) { hits++; by[g.code[i]]->v.d[a]++; }
    overall->v.d[a] = hits / (double) n;
    if (hits > best) { best = hits; m = q; }
  }
  mi_df_add(success, "n_pcoa_axes", ms);
  mi_df_add(success, "overall",     overall);
  for (int l = 0; l < G; l++) {
    for (int a = 0; a < n_ms; a++) by[l]->v.d[a] /= size[l];
    // (success[[lev]]: a group called as a column that is there replaces it.)
    mi_df_add(success, g.levels[l], by[l]);
  }

  // The classes at that number, and the table of them by group.
  mi_factor_t cls = g;
  int         lost = 0;
  cls.ordered = 0;
  cls.names   = labels;
  cls.code    = (int *) mi_alloc((size_t) n, sizeof(int));
  for (int i = 0; i < n; i++) {
    int c = loo[i + (size_t) (m - 1) * n];
    cls.code[i] = c == MI_NA_INT ? -1 : c - 1;
    lost |= c == MI_NA_INT;
  }
  static const char *const SIDES[] = { "group", "loo_class", NULL }, *const TABLE[] = { "table", NULL };
  mi_node *tab = mi_node_new(mi_result_pool(), MI_T_INTEGER, (size_t) G * (size_t) (G + lost)), *dn = mi_node_new(mi_result_pool(), MI_T_LIST, 2);
  const int dim[] = { G, G + lost };
  for (int i = 0; i < n; i++) tab->v.i[g.code[i] + (size_t) (cls.code[i] < 0 ? G : cls.code[i]) * G]++;
  const char **shown = (const char **) mi_alloc((size_t) G + 1, sizeof(char *));
  memcpy(shown, g.levels, (size_t) G * sizeof(char *));
  shown[G] = NULL;
  dn->v.list[0] = mi_strings(shown, G);
  dn->v.list[1] = mi_strings(shown, G + lost);
  mi_set(dn,  "names",    mi_words(SIDES));
  mi_set(tab, "dim",      mi_ints(dim, 2));
  mi_set(tab, "dimnames", dn);
  mi_set(tab, "class",    mi_words(TABLE));

  // The discriminant analysis of the first m axes.
  lda_fit_t fit;
  if (m >= from || lda_fit(points, n, m, g.code, G, prior, f.cpus, &fit) < m)
    mi_input_error("n_pcoa_axes", NULL, "The pooled within-group covariance of the first %d PCoA axes is singular%s", m,
                   m > 1 ? ": give a smaller `n_pcoa_axes`." : ".");
  int     r = fit.r;
  double *scores = doubles((size_t) n * (size_t) r), *delta = doubles((size_t) r);
  lda_scores(points, n, m, &fit, f.cpus, scores);
  if (r == 0) mi_warning("the groups have the same means: there are no discriminant axes");
  // Squared canonical correlations, from the canonical F.
  for (int a = 0; a < r; a++) { double F = fit.sv[a] * fit.sv[a] * (G - 1); delta[a] = F / (F + (n - G)); }
  double total = mi_sum(delta, (size_t) r, 0), *prop = doubles((size_t) r);
  for (int a = 0; a < r; a++) prop[a] = delta[a] / total;
  int n_ax = n_axes ? n_axes : 3;
  if (n_ax > r) n_ax = r;
  for (int a = 0; a < n_ax; a++) if (la_sign(scores + (size_t) a * n, n) < 0) {
    for (int i = 0; i < n; i++) scores[i + (size_t) a * n]      = -scores[i + (size_t) a * n];
    for (int j = 0; j < m; j++) fit.scaling[j + (size_t) a * m] = -fit.scaling[j + (size_t) a * m];
  }

  // The trace statistic and its permutation test.
  double *trace = doubles((size_t) pm.n + 1);
  capda_trace(unit_columns(points, n, m), n, m, g.code, G, &ps, pm.n, f.cpus, trace);

  const mi_node *axes = mi_axis_names("CAP", n_ax);
  mi_node       *out  = mi_ord_new("capda", scores, n, n_ax, labels, axes, delta, prop);
  mi_node       *grp, *classes = mi_factor_node(&cls);
  g.names = NULL;
  grp     = mi_factor_node(&g);
  mi_node *both[] = { classes, grp };   // (Names given last.)
  for (int j = 0; j < 2 && labels; j++) {
    mi_node_set_attr(mi_result_pool(), both[j], "names", NULL);
    mi_set(both[j], "names", mi_result_node(labels));
  }
  mi_set(out, "n_pcoa_axes", mi_int(m));
  mi_set(out, "success",     success);
  mi_set(out, "loo_table",   tab);
  mi_set(out, "loo_class",   classes);
  mi_set(out, "trace_stat",  mi_dbl(trace[0]));
  mi_set(out, "p_value",     mi_dbl(mi_perm_p(trace[0], trace + 1, pm.n)));
  mi_set(out, "n_perm",      mi_int(pm.n));
  mi_set(out, "trace_perm",  mi_numbers(trace + 1, pm.n, NULL));
  mi_set(out, "scaling",     mi_named_matrix(fit.scaling, m, n_ax, mi_axis_names("PCoA", m), axes));
  mi_set(out, "groups",      grp);
  mi_ord_end(&f, out, mi_own_title(mi_frame_value(&f, "dm")), NULL);
  return out;
}


//======================================================
// The functions.
//======================================================
#define MODEL_ARGS MI_ARG_NULL("formula"), MI_ARG_NULL("data"), MI_ARG_NULL("groups")
static const mi_arg_t ARGS_RDA[] = {
  MI_ARG("counts"), MODEL_ARGS, MI_ARG_INT("margin", 1), MI_ARG_STR("norm", "none"), MI_ARG_STR("pseudocount", "auto"), MI_ARG_LGL("scale", 0),
  MI_ARG_INT("n_axes", 3), MI_ARG_NULL("split"), MI_ARG_CPUS, MI_ARGS_END };
static const mi_arg_t ARGS_CCA[] = {
  MI_ARG("counts"), MODEL_ARGS, MI_ARG_INT("margin", 1), MI_ARG_INT("n_axes", 3), MI_ARG_INT("permutations", 1000), MI_ARG_INT("seed", 0),
  MI_ARG_NULL("split"), MI_ARG_CPUS, MI_ARGS_END };
static const mi_arg_t ARGS_DBRDA[] = {
  MI_ARG("dm"), MODEL_ARGS, MI_ARG_INT("n_axes", 3), MI_ARG_NULL("split"), MI_ARG_CPUS, MI_ARGS_END };
static const mi_arg_t ARGS_CAPDA[] = {
  MI_ARG("dm"), MI_ARG("groups"), MI_ARG_NULL("data"), MI_ARG_NULL("n_pcoa_axes"), MI_ARG_NULL("max_pcoa_axes"), MI_ARG_NULL("n_axes"),
  MI_ARG_INT("permutations", 999), MI_ARG_NULL("strata"), MI_ARG_INT("seed", 0), MI_ARG_STR("p_adjust", "holm"), MI_ARG_NULL("split"),
  MI_ARG_CHOICES("split_adjust", "all level"), MI_ARG_CPUS, MI_ARGS_END };

const mi_fn_t FNS_ORD_MODEL[] = {
  { "capda",    run_capda,    ARGS_CAPDA },
  { "capscale", run_capscale, ARGS_DBRDA },
  { "cca",      run_cca,      ARGS_CCA },
  { "dbrda",    run_dbrda,    ARGS_DBRDA },
  { "rda",      run_rda,      ARGS_RDA },
  { NULL, NULL, NULL }
};
