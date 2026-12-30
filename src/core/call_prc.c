// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// principal_response_curves() by name (plans/core_call.md, "Family B7, as
// built"). Ported from mieco's own R code (MIT, the owner's),
// R/principal_response_curves.r. The partial RDA is rda()'s
// (call_ord_model.c), and the permutations' numbers the kernel's.

#include "assoc.h"
#include "call.h"
#include "call_tables.h"
#include "normalize.h"
#include "ord.h"
#include "pca.h"
#include "principal_response_curves.h"
#include "stats.h"
#include "study_keys.h"

// ord_scaling_arg(): 0 "sites", 1 "species", 2 "symmetric".
static int read_scaling (const mi_frame_t *f) {
  static const char *const NAMES[] = { "form", "covariance", "contribution", "symmetric", "sites", "species" };
  static const int  IS[] = { 0, 1, -1, 2, 0, 1 };
  const mi_node *x = mi_frame_value(f, "scaling");
  double         v;
  int            hit = -1, hits = 0;
  if (mi_one_number(x, &v) && (v == 1 || v == 2 || v == 3)) return (int) v - 1;
  if (x->type == MI_T_STRING && x->n == 1 && x->v.s[0] && *x->v.s[0]) for (int k = 0; k < 6; k++) if (mi_starts(x->v.s[0], NAMES[k])) { hit = k; hits++; }
  if (x->type != MI_T_NULL && hits != 1)
    mi_input_error("scaling", NULL, "`scaling` must be 'form', 'covariance', 'contribution' or 'symmetric', or vegan's scaling 1, 2 or 3 ('sites', 'species' or 'symmetric').");
  if (hit < 0 || IS[hit] < 0) mi_input_error("scaling", NULL, "`scaling` must be vegan's scaling 1, 2 or 3 ('sites', 'species' or 'symmetric').");
  return IS[hit];
}

// A category of every sample: the levels in use, sorted.
static void read_factor (const mi_frame_t *f, const mi_samples_of_t *s, const char *arg, mi_factor_t *g) {
  const mi_node   *v;
  mi_formula_err_t err = { 0 };
  if (mi_per_sample(mi_frame_value(f, arg), arg, &s->data, s->rows, s->labels, s->n, s->ref, &v, &err)) mi_formula_raise(&err);
  if (!v) mi_input_error(arg, NULL, "`%s` is NULL (a misspelled column, such as meta$tretment?).", arg);
  mi_factor_read(v, arg, g);
}

static const mi_node *read_values (const mi_frame_t *f, const mi_samples_of_t *s, const char *arg) {
  const mi_node   *v;
  mi_formula_err_t err = { 0 };
  if (mi_per_sample(mi_frame_value(f, arg), arg, &s->data, s->rows, s->labels, s->n, s->ref, &v, &err)) mi_formula_raise(&err);
  return v;
}

// The first k columns of a matrix, or the first k values, `times` `flip`.
static mi_node *first_axes (const mi_node *x, int k, const double *flip) {
  const mi_node *dim = mi_node_attr(x, "dim"), *dn = mi_node_attr(x, "dimnames"), *names = mi_node_attr(x, "names");
  int            n = dim ? mi_int_of(dim, 0) : 1, dims[2] = { n, k }, *at = mi_int_alloc((size_t) k);
  for (int a = 0; a < k; a++) at[a] = a;
  mi_node *out = dt_nums(x->v.d, (size_t) n * (size_t) k);
  for (int a = 0; a < k && flip; a++) for (int i = 0; i < n; i++) out->v.d[i + (size_t) a * (size_t) n] *= flip[a];
  if (dim)   mi_set(out, "dim", mi_ints(dims, 2));
  if (dn)    mi_set(out, "dimnames", mi_two_names(dn->v.list[0]->type == MI_T_NULL ? NULL : dn->v.list[0], dn->v.list[1]->type == MI_T_NULL ? NULL : mi_take(dn->v.list[1], at, k)));
  if (names) mi_set(out, "names", mi_take(names, at, k));
  return out;
}

// prc_plot_perms(): each plot's series moves to another plot, keeping its time
// points, and its one treatment.
static void whole_plots (const mi_node *plots, const mi_factor_t *trt, const mi_factor_t *tim, int seed, dt_perm_t *pm) {
  mi_factor_t g;
  mi_factor_read(plots, "plots", &g);
  int  n = g.n, np = g.n_levels, nt = tim->n_levels, B = pm->n_perm, ok = (double) n == (double) np * nt, *pos = mi_int_alloc((size_t) n), *to = mi_int_alloc((size_t) np);
  const char *how;
  for (int i = 0; i < n; i++) pos[i] = -1;
  for (int i = 0; ok && i < n; i++) { int c = g.code[i] + tim->code[i] * np; ok = pos[c] < 0; pos[c] = i; }
  if (!ok) mi_input_error("plots", NULL, "`plots` must give each plot one sample at each time point, so that whole plots can be permuted.");
  if (np >= 2 && dt_changed_within(mi_factor_node(trt), plots, &how) >= 0)
    mi_input_error("treatment", NULL, "With `plots`, whole plots are exchanged, so what is tested must be the same in all the samples of a plot. `treatment`%s. "
                   "Give every sample of a plot the plot's own treatment, those taken before it was applied too.", how);
  if (np < 2) mi_input_error("plots", NULL, "`plots` must have at least two plots to permute."); // # nocov: the fit fails first
  pm->perms = NULL;
  if (!B) return;
  int          *perms = mi_int_alloc((size_t) n * (size_t) B);
  perm_source_t ps;
  perm_source_set(&ps, np, NULL, NULL, seed);
  for (int b = 0; b < B; b++) {
    perm_source_get(&ps, b + 1, to);
    for (int j = 0; j < nt; j++) for (int i = 0; i < np; i++) perms[(size_t) b * (size_t) n + (size_t) pos[i + j * np]] = pos[to[i] + j * np];
  }
  pm->perms = perms;
}

// The columns of 0 and 1 that `code` gives (-1: in none), each less its mean.
static double *indicators (const int *code, int n, int m) {
  double *x = dt_doubles((size_t) n * (size_t) m), mean;
  for (int j = 0; j < m; j++) {
    double *c = x + (size_t) j * (size_t) n;
    for (int i = 0; i < n; i++) c[i] = code[i] == j;
    mi_col_sums(c, (size_t) n, 1, 1, 0, &mean);
    for (int i = 0; i < n; i++) c[i] -= mean;
  }
  return x;
}

static mi_node *run_prc (const mi_node *args) {

  static const char *const COUNTS[] = { "counts", NULL }, *const VARS[] = { "treatment", "time", "strata", "plots", NULL };
  static const char *const CHECKS[] = { "counts", "norm", "pseudocount", "margin" };
  static const char *const SCALINGS[] = { "sites", "species", "symmetric" }, *const KIND[] = { "prc", NULL }, *const LIST[] = { NULL };
  mi_frame_t      f;
  mi_samples_of_t s;
  mi_factor_t     trt, tim;
  dt_perm_t       pm;
  mi_frame_begin(&f, "principal_response_curves", args);
  if (!mi_frame_value(&f, "treatment")) mi_input_error("treatment", NULL, "`treatment` is required: one value per sample, or a column name of `data`.");
  if (!mi_frame_value(&f, "time"))      mi_input_error("time",      NULL, "`time` is required: one value per sample, or a column name of `data`.%s", mi_no_key(&f, "time"));
  for (int j = 0; j < 4; j++) mi_check_arg(&f, CHECKS[j]);
  if (mi_na_rule(&f, COUNTS, VARS, 0)) { mi_check_arg(&f, "counts"); mi_check_arg(&f, "margin"); }
  mi_check_arg(&f, "cpus");
  mi_check_arg(&f, "seed");
  int k = mi_ord_axes(&f), scaling = read_scaling(&f), n = mi_n_samples(&f);

  // Each sample's treatment, time, stratum and plot.
  const mi_node *labels = mi_table_names(&f.counts, f.margin);
  if (n < 3) mi_input_error("counts", NULL, "`counts` must have at least 3 samples.");
  s.n = n; s.labels = labels ? labels->v.s : NULL; s.ref = "`counts`";
  mi_samples_data(&f, &s);
  read_factor(&f, &s, "treatment", &trt);
  trt.ordered = 0;   // (An ordered one's levels, in their order.)
  read_factor(&f, &s, "time",      &tim);
  int            G = trt.n_levels, T = tim.n_levels, ctrl = 0;
  const mi_node *control = mi_frame_value(&f, "control");
  if (!IS_NULL(control)) {
    const char *id = mi_is_atomic(control) && control->n == 1 && !mi_is_missing(control, 0) ? mi_labels(control)[0] : NULL;
    for (ctrl = 0; id && ctrl < G && strcmp(trt.levels[ctrl], id) != 0; ) ctrl++;
    if (!id || ctrl == G) mi_input_error("control", NULL, "`control` must be one of the treatments: %s.", mi_name_list(trt.levels, G));
  }
  if (G < 2) mi_input_error("treatment", NULL, "`treatment` must have at least two values: the control and a treatment.");
  const mi_node *strata = read_values(&f, &s, "strata"), *plots = read_values(&f, &s, "plots");
  dt_perm_matrix(&f, n, &pm);
  int supplied = pm.perms != NULL;
  if ((strata != NULL) + (plots != NULL) + supplied > 1) mi_input_error(NULL, NULL, "Give only one of `strata`, `plots` and a `permutations` matrix.");

  // The partial RDA. Its formula's model matrix has more columns than its rank;
  // the aliased ones are dropped quietly.
  mi_node    *d = mi_df_new(n), *fo = mi_node_new(NULL, MI_T_FORMULA, 1), *fit;
  mi_factor_t first = trt, when = tim;
  int         own = s.labels != NULL, *hit;
  first.levels = (const char **) mi_alloc((size_t) G + 1, sizeof(char *)); first.code = mi_int_alloc((size_t) n); first.names = when.names = NULL;
  first.levels[0] = trt.levels[ctrl];
  for (int g = 0, j = 1; g < G; g++) if (g != ctrl) first.levels[j++] = trt.levels[g];
  for (int i = 0; i < n; i++) first.code[i] = trt.code[i] == ctrl ? 0 : trt.code[i] + (trt.code[i] < ctrl);
  mi_df_add(d, "treatment", mi_factor_node(&first));
  mi_df_add(d, "time",      mi_factor_node(&when));
  for (int i = 0; i < n && own; i++) own = s.labels[i] != NULL;
  if (own) { mi_match_names(s.labels, n, s.labels, n, &hit); for (int i = 0; i < n && own; i++) own = hit[i] == i; }
  if (own) mi_df_row_names(d, s.labels);
  fo->v.s[0] = T > 1 ? "~treatment:time + Condition(time)" : "~treatment";
  mi_outcome_t o;
  int status = mi_call_apart("rda", mi_list(8, "counts", mi_frame_value(&f, "counts"), "data", d, "formula", fo, "margin", mi_int(f.margin),
    "norm", mi_frame_value(&f, "norm"), "pseudocount", f.pseudocount == 0 ? mi_string("auto") : mi_dbl(f.pseudocount),
    "n_axes", mi_int(k), "cpus", mi_int(f.cpus)), &fit, &o);
  for (mi_said_t *w = o.said; w; w = w->next) {
    if (w->is_message ? strncmp(w->message.text, "Dropped model columns", 21) == 0 : strstr(w->warning.text, "(no eigenvalue above 0)") != NULL) continue;
    if (!w->is_message) mi_warn(&w->warning); else if (!w->message.arg || strcmp(w->message.arg, "pseudocount") != 0) mi_message(&w->message);   // (That was said above.)
  }
  if (status != MI_OK) mi_outcome_raise(&o);

  const mi_node *con = mi_node_attr(fit, "constrained_eig");
  int            n_con = con ? (int) con->n : 0;
  if (!n_con) mi_input_error(NULL, NULL, "The treatments explain none of the variation left by time: there are no response curves.");
  if (k > n_con) { mi_warning("`n_axes` reduced to %d, the number of constrained axes.", n_con); k = n_con; }
  const mi_node *axes = mi_axis_names("PRC", k);

  // Coefficients: each cell's mean site score less the control's at that time
  // point; a row for each time point of each treatment, the control first.
  int     R = G * T, *cnt = mi_int_alloc((size_t) R), m = 0;
  double *mean = dt_doubles((size_t) R * (size_t) k), *cf = dt_doubles((size_t) R * (size_t) k), *part = dt_doubles((size_t) n), *flip = dt_doubles((size_t) k);
  for (int r = 0; r < R; r++) for (int a = 0; a < k; a++) {
    cnt[r] = 0;
    for (int i = 0; i < n; i++) if (first.code[i] == r / T && tim.code[i] == r % T) part[cnt[r]++] = fit->v.d[i + (size_t) a * (size_t) n];
    mean[r + (size_t) a * (size_t) R] = MI_NA_REAL;
    if (cnt[r]) mi_col_sums(part, (size_t) cnt[r], 1, 1, 0, &mean[r + (size_t) a * (size_t) R]);
  }
  for (int a = 0; a < k; a++) {
    double *c = cf + (size_t) a * (size_t) R, *v = mean + (size_t) a * (size_t) R;
    int     top = 0;
    double  most = 0;
    for (int r = 0; r < R; r++) {
      c[r] = cnt[r] && cnt[r % T] ? v[r] - v[r % T] : MI_NA_REAL;
      if (!mi_isnan(c[r]) && fabs(c[r]) > most) most = fabs(c[r]);
    }
    while (top < R - 1 && !(fabs(c[top]) >= most * (1 - 1e-8))) top++;   // The first of them, as lz_sign_index() has it.
    flip[a] = c[top] < 0 ? -1 : 1;   // Each axis's largest coefficient is positive.
  }
  const char **gone = (const char **) mi_alloc((size_t) T + 1, sizeof(char *));
  for (int t = 0; t < T; t++) if (!cnt[t]) gone[m++] = tim.levels[t];
  if (m) mi_warning("No control samples at time %s: its coefficients are NA.", mi_name_list(gone, m));

  // The RDA's own first k axes, so turned: prc_keep_axes(), prc_flip().
  static const char *const PER_AXIS[] = { "eig", "prop", "biplot", "centroids", "loadings" };
  mi_node *ord = mi_node_copy(mi_result_pool(), fit), *kept = first_axes(fit, k, flip);
  ord->v = kept->v;
  ord->n = kept->n;
  mi_set(ord, "dim",      mi_node_attr(kept, "dim"));
  mi_set(ord, "dimnames", mi_node_attr(kept, "dimnames"));
  for (int j = 0; j < 5; j++) if (mi_node_attr(fit, PER_AXIS[j])) mi_set(ord, PER_AXIS[j], first_axes(mi_node_attr(fit, PER_AXIS[j]), k, j < 2 ? NULL : flip));

  // vegan's scalings, from the stored scaling 2.
  const double  *eig = mi_node_attr(ord, "eig")->v.d, trace = mi_node_attr(ord, "trace")->v.d[0];
  mi_node       *weights = mi_node_copy(mi_result_pool(), mi_node_attr(ord, "loadings")), *coef = mi_df_new(R);
  const mi_node *own_names = mi_node_attr(weights, "dimnames");
  int            D = mi_int_of(mi_node_attr(weights, "dim"), 0);
  mi_set(weights, "dimnames", mi_two_names(own_names && own_names->v.list[0]->type == MI_T_STRING ? own_names->v.list[0] : NULL, axes));
  mi_factor_t by_trt = trt, by_time = tim;
  by_trt.n = by_time.n = R; by_trt.names = by_time.names = NULL; by_trt.ordered = by_time.ordered = 0;
  by_trt.code = mi_int_alloc((size_t) R); by_time.code = mi_int_alloc((size_t) R);
  for (int r = 0; r < R; r++) { int g = r / T; by_trt.code[r] = !g ? ctrl : g - (g <= ctrl); by_time.code[r] = r % T; }
  mi_df_add(coef, "treatment", mi_factor_node(&by_trt));
  mi_df_add(coef, "time",      mi_factor_node(&by_time));
  for (int a = 0; a < k; a++) {
    double e = sqrt(eig[a] / trace), mul = scaling == 0 ? e : scaling == 1 ? 1 : sqrt(e), *c = cf + (size_t) a * (size_t) R;
    for (int r = 0; r < R; r++) c[r] = mi_isnan(c[r]) ? MI_NA_REAL : c[r] * flip[a] * mul;
    for (int j = 0; j < D; j++) weights->v.d[j + (size_t) a * (size_t) D] /= mul;
    mi_df_add(coef, axes->v.s[a], dt_nums(c, (size_t) R));
  }

  // prc_test(): the first axis and all axes. Conditions: time; constraints: each
  // cell in use but the control's.
  mi_basis_t     qz, q;
  int           *code = mi_int_alloc((size_t) n), *place = mi_int_alloc((size_t) R);
  const double  *z = NULL;
  m = 0;
  if (T > 1) { for (int i = 0; i < n; i++) code[i] = tim.code[i] - 1; z = indicators(code, n, T - 1); }
  mi_condition_basis(z, n, z ? T - 1 : 0, &qz);
  for (int g = 0; g < G; g++) for (int t = 0; t < T; t++) { int r = (g == ctrl ? 0 : g + (g < ctrl)) * T + t; place[r] = g != ctrl && cnt[r] ? m++ : -1; }
  for (int i = 0; i < n; i++) code[i] = place[first.code[i] * T + tim.code[i]];
  mi_design_basis(indicators(code, n, m), n, m, qz.rank ? &qz : NULL, &q);
  if (plots) whole_plots(plots, &trt, &tim, f.seed, &pm);
  pca_table_t   tbl;
  perm_source_t ps;
  int           B = pm.n_perm, df = n - 1 - qz.rank - q.rank;
  double       *stats = dt_doubles(2 * ((size_t) B + 1)), *F = dt_doubles(2 * ((size_t) B + 1)), ss_z, rss = 0;
  init_n_ptrs(10);
  double total = pca_table_set(mi_table_matrix(&f.counts, f.margin), f.norm, f.pseudocount, 0, f.cpus, &tbl);
  perm_source_set(&ps, n, pm.perms, strata ? dt_strata_codes(strata) : NULL, f.seed);
  ss_z = prc_perm(&tbl, q.cols, q.rank, qz.rank ? qz.cols : NULL, qz.rank, &ps, B, f.cpus, stats);
  for (int b = 0; b <= B; b++) {
    double r = total - ss_z - stats[2 * b + 1], den = df > 0 ? r / df : MI_NA_REAL;
    if (!b) rss = r;
    F[b]         = df > 0 ? stats[2 * b] / den : MI_NA_REAL;
    F[B + 1 + b] = df > 0 ? stats[2 * b + 1] / q.rank / den : MI_NA_REAL;
  }
  static const char *const ROWS[] = { "PRC1", "all", NULL };
  const int    dfs[2] = { 1, q.rank };
  const double var[2] = { stats[0] / (n - 1), stats[1] / (n - 1) }, stat[2] = { F[0], F[B + 1] };
  double       z2[2], p2[2];
  mi_node     *F_perm = mi_matrix(NULL, B, 2, NULL, mi_words(ROWS)), *test = mi_df_new(2);
  for (int a = 0; a < 2; a++) {
    const double *x = F + (size_t) a * ((size_t) B + 1) + 1;
    memcpy(F_perm->v.d + (size_t) a * (size_t) B, x, (size_t) B * sizeof(double));
    z2[a] = B ? dt_perm_z(stat[a], x, B) : MI_NA_REAL;
    p2[a] = B ? dt_perm_p(stat[a], x, B, DT_GREATER, DT_TOL) : MI_NA_REAL;
  }
  mi_df_add(test, "df",       mi_ints(dfs, 2));
  mi_df_add(test, "variance", dt_nums(var, 2));
  mi_df_add(test, "F",        dt_nums(stat, 2));
  mi_df_add(test, "z",        dt_nums(z2, 2));
  mi_df_add(test, "p_value",  dt_nums(p2, 2));
  mi_df_built(test);
  mi_df_row_names(test, ROWS);

  mi_node *out = mi_list(13, "coefficients", coef, "weights", weights, "eig", mi_named(dt_nums(eig, (size_t) k), axes), "prop", mi_named(dt_nums(mi_node_attr(ord, "prop")->v.d, (size_t) k), axes),
    "test", test, "df_residual", mi_int(df), "residual", mi_dbl(rss / (n - 1)), "F_perm", F_perm, "n_perm", mi_int(B),
    "permutation", mi_string(supplied ? "supplied matrix" : strata ? "within strata" : plots ? "whole plots" : "free"),
    "scaling", mi_string(SCALINGS[scaling]), "control", mi_string(trt.levels[ctrl]), "rda", ord);
  mi_stamp_t st = { KIND, LIST, NULL, NULL, NULL, f.norm == NORM_NONE ? NULL : mi_norm_id(f.norm) };
  mi_stamp(&f, out, &st);
  return out;
}

static const mi_arg_t ARGS_PRC[] = {
  MI_ARG("counts"), MI_ARG("treatment"), MI_ARG("time"), MI_ARG_NULL("data"), MI_ARG_NULL("control"), MI_ARG_INT("margin", 1), MI_ARG_STR("norm", "none"),
  MI_ARG_STR("pseudocount", "auto"), MI_ARG_INT("n_axes", 1), MI_ARG_STR("scaling", "symmetric"), MI_ARG_INT("permutations", 999), MI_ARG_NULL("strata"), MI_ARG_NULL("plots"),
  MI_ARG_INT("seed", 0), MI_ARG_CPUS, MI_ARGS_END };

const mi_fn_t FNS_PRC[] = { { "principal_response_curves", run_prc, ARGS_PRC }, { NULL, NULL, NULL } };
