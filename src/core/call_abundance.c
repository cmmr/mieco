// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// plot_abundance() by name: the features and samples of a heat map, their order and
// trees, the colours' scale and the bars of annotations (call_drawn.h; the figure is
// plot_table.c's). Ported from mieco's own R code (MIT, the owner's),
// R/abundance_heatmap.r.

#include "call_drawn.h"
#include "call.h"
#include "da_tests.h"
#include "feature_prevalence.h"
#include "mantel.h"
#include "ord.h"
#include "stats.h"

//======================================================
// The arguments.
//======================================================
// ah_choice(): one of these words, in full: its place.
static int choice (const mi_frame_t *f, const char *name, const char *words) {
  int         k   = mi_one_of(mi_frame_value(f, name), words, 0);
  const char *all = "";
  if (k >= 0) return k;
  for (k = 0; mi_word(words, k); k++) all = mi_text("%s%s\"%s\"", all, k ? ", " : "", mi_word(words, k));
  mi_input_error(name, NULL, "`%s` must be one of %s.", name, all);
}

enum { LOG, SQRT, LINEAR, CLR };                 // The scales,
enum { MEAN, MEDIAN, MAX, PREVALENCE };          // and what ranks the features.

// ah_zlim(): `zlim`, of `...`, or NULL.
static const double *limits_of (const mi_frame_t *f, int scale) {
  const mi_node *x = dw_dot(f, "zlim");
  if (!x) return NULL;
  const double *v  = mi_is_numeric(x) && x->n == 2 ? mi_doubles(x) : NULL;
  int           ok = v && mi_isfinite(v[0]) && mi_isfinite(v[1]) && v[0] < v[1];
  if (ok && (scale == LOG || scale == SQRT)) ok = v[0] >= 0;
  if (ok && scale == LOG) ok = v[0] > 0;
  if (!ok) mi_input_error("zlim", NULL, "`zlim` must be two increasing numbers%s.", scale == LOG ? ", the first above 0" : scale == SQRT ? ", at least 0" : "");
  return v;
}


//======================================================
// The order of samples, or of features, and its tree
// (ah_order()).
//======================================================
typedef struct { int n, *order, *merge; double *height; mi_node *hclust; } tree_t;   // order: from 1; hclust NULL: no tree.

// The distances `d` of n of them, whose names are `labels` (or NULL). `arg`: whose an error is.
static void find_order (const double *d, int n, const char *clust, int cpus, const mi_node *labels, const char *method, tree_t *t) {

  static const char *const ELEMENTS[] = { "hclust", NULL };
  int      tree = strcmp(clust, "pcoa") != 0;
  size_t   N    = (size_t) n * (size_t) (n - 1) / 2;
  mi_node *x    = dt_nums(d, N);
  t->n = n;
  t->hclust = NULL;
  // (Similarities, by 1 - x.)
  if (method && (mi_assoc_info(method) & MI_SIMILARITY)) for (size_t k = 0; k < N; k++) x->v.d[k] = 1 - x->v.d[k];
  mi_set(x, "Labels", labels ? mi_result_node(labels) : NULL);
  if (method) mi_set(x, "method", mi_string(method));
  mi_dist_finite_of(x, n, tree ? "dm" : "x");
  if (!tree) { t->order = dw_order(x->v.d, n, clust, cpus, NULL, NULL); return; }
  t->merge  = mi_int_alloc(2 * (size_t) (n - 1));
  t->height = dt_doubles((size_t) (n - 1));
  t->order  = dw_order(x->v.d, n, clust, cpus, t->merge, t->height);

  // As stats::hclust() has it, whose methods then take it.
  const int dim[2] = { n - 1, 2 };
  mi_node  *merge = mi_ints(t->merge, 2 * (n - 1)), *call = mi_node_new(mi_result_pool(), MI_T_LANGUAGE, 1);
  mi_set(merge, "dim", mi_ints(dim, 2));
  call->v.s[0] = mi_pool_string(mi_result_pool(), "stats::hclust(d = dd, method = clust)");
  t->hclust = mi_list(7, "merge", merge, "height", dt_nums(t->height, (size_t) (n - 1)), "order", mi_ints(t->order, n), "labels", labels ? mi_result_node(labels) : NULL,
                      "method", mi_string(clust), "call", call, "dist.method", method ? mi_string(method) : NULL);
  mi_set(t->hclust, "class", mi_words(ELEMENTS));
}

static const char *method_of (const mi_node *d) {
  const mi_node *m = mi_node_attr(d, "method");
  return m && m->type == MI_T_STRING && m->n == 1 ? m->v.s[0] : NULL;
}

// The tree as the figure has it: `leaf`, each one's place in the order, from 1.
static mi_node *drawn_tree (const tree_t *t) {
  if (!t->hclust) return NULL;
  int *leaf = mi_int_alloc((size_t) t->n);
  for (int k = 0; k < t->n; k++) leaf[t->order[k] - 1] = k + 1;
  return mi_list(3, "merge", mi_node_get(t->hclust, "merge"), "height", mi_node_get(t->hclust, "height"), "leaf", mi_ints(leaf, t->n));
}

// ah_metric(): the metric, which must need no tree.
static const char *metric_of (const mi_frame_t *f) {
  const char     *id = mi_match_metric(mi_frame_value(f, "metric"), "beta");
  const mi_arg_t *a  = mi_fn_args(id);
  for (; a->name; a++) if (strcmp(a->name, "tree") == 0 || strcmp(a->name, "taxa_dm") == 0)
    mi_input_error("metric", NULL, "`metric = \"%s\"` needs a tree: give its distances as `dm` instead, such as dm = %s(counts, tree).", id, id);
  return id;
}

// beta_div()'s distances. What it says of its pseudocount is of this function's, and is said once.
static const mi_node *distances_by (mi_frame_t *f, const char *id) {
  mi_outcome_t o;
  mi_node     *d;
  int          status = mi_call_apart("beta_div", mi_list(5, "counts", mi_frame_value(f, "counts"), "metric", mi_string(id), "margin", mi_int(f->margin), "pseudocount", mi_frame_value(f, "pseudocount"),
                                                          "cpus", mi_int(f->cpus)), &d, &o);
  mi_outcome_t rest = o;
  mi_said_t  **to   = &rest.said;
  for (mi_said_t *w = o.said; w; w = w->next) {
    int pc = w->is_message && w->message.arg && strcmp(w->message.arg, "pseudocount") == 0;
    if (pc && f->said) continue;
    if (w->is_message) w->message.fn = f->fn;
    *to = w;
    to  = &w->next;
  }
  *to = NULL;
  mi_outcome_say(&rest);
  if (status != MI_OK) mi_outcome_raise(&o);
  return d;
}

// ah_dm(): each of the m samples `keep` among those of `dm`, by name, else by place.
static int *in_distances (const mi_node *dm, const mi_samples_of_t *s, const int *keep, int m) {
  if (!mi_node_inherits(dm, "dist")) mi_input_error("dm", NULL, "`dm` must be a distance matrix (a `dist`).");
  const mi_node *lab = mi_node_attr(dm, "Labels"), *size = mi_node_attr(dm, "Size");
  int            n   = size ? mi_int_of(size, 0) : 0, *at = mi_int_alloc((size_t) m), *hit;
  if (mi_any_missing(dm)) mi_input_error("dm", NULL, "`dm` must not contain NA distances.");
  if (s->labels && !IS_NULL(lab)) {
    const char **own = pl_words(m), **bad = pl_words(m);
    int          b   = 0;
    for (int k = 0; k < m; k++) own[k] = s->labels[keep[k]];
    mi_match_names(own, m, mi_labels(lab), (int) lab->n, &hit);
    for (int k = 0; k < m; k++) { at[k] = hit[k]; if (hit[k] < 0) bad[b++] = own[k]; }
    if (b) mi_input_error(NULL, NULL, "%d sample%s of `counts` %s no distances in `dm`: %s", b, b == 1 ? "" : "s", b == 1 ? "has" : "have", mi_name_list(bad, b));
    return at;
  }
  if (n != s->n) mi_input_error("dm", NULL, "`dm` has %d samples, but `counts` has %d.", n, s->n);
  memcpy(at, keep, (size_t) m * sizeof(int));
  return at;
}


//======================================================
// Numbers as text.
//======================================================
// ah_fmt_tick(): "0.01", "0.1", "1", "10", "100".
static const char *tick_text (double v) {
  if (v == 0) return "0";
  const char *s = mi_text("%.5e", fabs(v));                  // Six digits, and never more after the point than there are.
  char        dig[8];
  int         e = atoi(strchr(s, 'e') + 1), n = 6;
  dig[0] = s[0];
  memcpy(dig + 1, s + 2, 5);
  dig[6] = '\0';
  while (n > 1 && dig[n - 1] == '0') dig[--n] = '\0';
  const char *sign = v < 0 ? "-" : "", *zeros = "";
  for (int k = e < 0 ? e + 1 : n - 1 - e; k < 0; k++) zeros = mi_text("%s0", zeros);
  if (e < 0)      return mi_text("%s0.%s%s", sign, zeros, dig);
  if (n <= e + 1) return mi_text("%s%s%s", sign, dig, zeros);
  return mi_text("%s%.*s.%s", sign, e + 1, dig, dig + e + 1);
}

// ah_fmt_cell(): two significant digits, "0.012", "3.2", "2.0", "46", "100"; and "0". A value
// that is exactly halfway between two, such as 0.125, which the C libraries round either way,
// is made the even one first.
static const char *cell_text (double v) {
  if (mi_isnan(v)) return "";
  if (v == 0)      return "0";
  if (!mi_isfinite(v)) return v > 0 ? "Inf" : "-Inf";
  const char *sign = v < 0 ? "-" : "";
  double      a = fabs(v);
  if (a >= 99.5) {
    double low = floor(a);
    if (a - low == 0.5) a = low + fmod(low, 2);
    return mi_text("%s%.0f", sign, a);
  }
  const char *s = mi_text("%.25e", a), *e = strchr(s, 'e');   // d.ddd...e-xx
  int         half = s[3] == '5';
  for (const char *c = s + 4; half && c < e; c++) half = *c == '0';
  if (half) { int two = 10 * (s[0] - '0') + (s[2] - '0'); a = strtod(mi_text("%d%s", two + two % 2, e), NULL) / 10; }
  s = mi_text("%.1e", a);
  int ex = atoi(strchr(s, 'e') + 1);
  if (ex >= 2)  return mi_text("%s%c%c%0*d", sign, s[0], s[2], ex - 1, 0);
  if (ex == 1)  return mi_text("%s%c%c", sign, s[0], s[2]);
  if (ex == 0)  return mi_text("%s%c.%c", sign, s[0], s[2]);
  return ex == -1 ? mi_text("%s0.%c%c", sign, s[0], s[2]) : mi_text("%s0.%0*d%c%c", sign, -ex - 1, 0, s[0], s[2]);
}


//======================================================
// The colours' scale (ah_scale()).
//======================================================
typedef struct { double lim[2], *at; const char **labels; int n, k; const char **col; const char *title; } scale_t;

static double larger_of (const double *v, size_t n, double least, int size) { for (size_t k = 0; k < n; k++) if (mi_isfinite(v[k])) least = fmax(least, size ? fabs(v[k]) : v[k]); return least; }

// `z`, the values on it, from `v`: a missing one is a 0 of the logarithmic scale.
static void make_scale (const double *v, size_t n, int kind, const double *given, const mi_node *col, double *z, scale_t *s) {

  int    m, k = 0;
  double lo, hi;
  s->col    = fig_scale(col, kind == CLR ? 65 : 64, kind == CLR ? "bluered" : "ylorrd", &s->k);
  s->title  = kind == CLR ? "clr" : "%";
  if (kind == LOG) {
    double least = INFINITY, most = 0;
    for (size_t j = 0; j < n; j++) if (mi_isfinite(v[j]) && v[j] > 0) { least = fmin(least, v[j]); most = fmax(most, v[j]); }
    lo = given ? given[0] : most > 0 ? pow(10, floor(log10(least))) : 0.1;
    hi = given ? given[1] : most > 0 ? most : 100;
    if (!(hi > lo)) hi = lo * 10;
    s->lim[0] = log10(lo);
    s->lim[1] = log10(hi);
    for (size_t j = 0; j < n; j++) z[j] = v[j] > 0 ? log10(v[j]) : MI_NA_REAL;
    // ah_log_ticks(): the powers of 10; or 1, 2 and 5 times these, where fewer than two fit.
    int     e0 = (int) floor(log10(lo)), e1 = (int) ceil(log10(hi));
    double *all = dt_doubles(3 * (size_t) (e1 - e0 + 1) + 2);
    for (int pass = 0; pass < 2 && k < 2; pass++) {
      k = 0;
      for (int e = e0; e <= e1; e++) for (int q = 0; q < (pass ? 3 : 1); q++) {
        double t = (q == 0 ? 1 : q == 1 ? 2 : 5) * pow(10, e);
        if (t >= lo * (1 - 1e-9) && t <= hi * (1 + 1e-9)) all[k++] = t;
      }
    }
    if (!k) { all[k++] = lo; all[k++] = hi; }
    s->at = all;
  }
  else {
    if (given) { lo = given[0]; hi = given[1]; }
    else if (kind == CLR) { hi = larger_of(v, n, 0, 1); if (!(hi > 0)) hi = 1; lo = -hi; }
    else { lo = 0; hi = larger_of(v, n, 0, 0); if (!(hi > 0)) hi = 1; }
    s->lim[0] = kind == SQRT ? sqrt(lo) : lo;
    s->lim[1] = kind == SQRT ? sqrt(hi) : hi;
    for (size_t j = 0; j < n; j++) z[j] = kind == SQRT ? sqrt(v[j]) : v[j];
    double *t = fig_pretty(lo, hi, 5, &m);
    s->at = dt_doubles((size_t) m);
    for (int j = 0; j < m; j++) if (t[j] >= lo && t[j] <= hi) s->at[k++] = t[j];
  }
  s->n      = k;
  s->labels = pl_words(k);
  for (int j = 0; j < k; j++) { s->labels[j] = tick_text(s->at[j]); s->at[j] = kind == LOG ? log10(s->at[j]) : kind == SQRT ? sqrt(s->at[j]) : s->at[j]; }
  for (size_t j = 0; j < n; j++) if (!mi_isnan(z[j])) z[j] = z[j] < s->lim[0] ? s->lim[0] : z[j] > s->lim[1] ? s->lim[1] : z[j];
}


//======================================================
// The bars of annotations.
//======================================================
// ah_strip(): of the m values `at` of `v`. `numbers`: a gradient, where they are such.
static mi_node *strip_of (const mi_node *v, int numbers, const char *title) {
  pl_groups_t g;
  pl_look_t   l;
  fig_dev_t   d;
  int         m = (int) v->n;
  memset(&g, 0, sizeof(g));
  memset(&d, 0, sizeof(d));
  if (numbers && mi_is_numeric(v) && !mi_node_inherits(v, "factor") && !mi_node_attr(v, "class")) { g.n = m; g.values = mi_doubles(v); }
  else pl_categories(v, title, &g);
  pl_used(&g, NULL, m);
  pl_look(&g, m, NULL, NULL, &d, &l);
  return mi_list(4, "col", mi_strings(l.color, m), "title", mi_string(title), "labels", l.legend ? mi_strings(l.legend, l.n_legend) : NULL, "legend_col", l.legend ? mi_strings(l.legend_color, l.n_legend) : NULL);
}

// Whether two values are one to unique(), which knows no -0.
static int same_value (const mi_node *v, int a, int b) {
  if (v->type == MI_T_DOUBLE && !mi_isnan(v->v.d[a]) && !mi_isnan(v->v.d[b])) return v->v.d[a] == v->v.d[b];
  return mi_node_identical(mi_take(v, &a, 1), mi_take(v, &b, 1));
}

// ah_annotations(): a bar per column, of the samples `at`, whose groups' runs are `len` (NULL: a
// value for each sample; else one for each run).
static void add_annotations (const mi_frame_t *f, const mi_samples_of_t *s, const int *at, int m, const int *len, const char *const *run, int n_run, mi_node **strip, int *n_strip) {

  const mi_node *a = mi_frame_value(f, "annotations"), *data = mi_frame_value(f, "data"), *df = a;
  mi_formula_err_t err = { 0 };
  mi_data_t      d;
  int           *rows, *row = mi_int_alloc((size_t) m);
  mi_names_t     use = { NULL, 0, 0 };
  int            n_use;
  const char *const *of, *const *said;                    // The columns, and what they are called: one that is named twice has a number.
  if (IS_NULL(a)) return;
  if (a->type == MI_T_STRING && !mi_node_attr(a, "dim") && !mi_node_attr(a, "class")) {
    if (IS_NULL(data)) mi_input_error("annotations", NULL, "`annotations` names columns, but `data` is not given.");
    if (!mi_is_table(data)) mi_input_error("data", NULL, "`data` must be a data.frame.");
    df = data;
  }
  else if (!mi_node_inherits(a, "data.frame")) mi_input_error("annotations", NULL, "`annotations` must be column names of `data`, or a data frame.");
  if (mi_data_read(df, &d, &err)) mi_formula_raise(&err);
  if (df == data) {
    mi_names_t bad = { NULL, 0, 0 };
    for (size_t k = 0; k < a->n; k++) mi_names_add(a->v.s[k] && mi_data_column(d.node, a->v.s[k]) ? &use : &bad, a->v.s[k] ? a->v.s[k] : "NA");
    if (bad.n) mi_input_error("annotations", NULL, "`annotations` names columns that are not in `data`: %s.", mi_name_list(bad.s, bad.n));
    of    = a->v.s;
    n_use = (int) a->n;
    said  = mi_make_unique(of, n_use);
  }
  else {
    for (size_t k = 0; k < d.node->n; k++) mi_names_add(&use, mi_data_name(d.node, (int) k));
    of    = said = (const char *const *) use.s;
    n_use = use.n;
  }
  if (!n_use) return;
  if (mi_match_rows(s->labels, s->n, d.rows, d.n, "`counts`", "`annotations`", "row", &rows, &err)) mi_formula_raise(&err);
  for (int k = 0; k < m; k++) row[k] = rows ? rows[at[k]] : at[k];

  for (int c = 0; c < n_use; c++) {
    const mi_node *v = mi_data_column(d.node, of[c]);
    if (!mi_is_atomic(v) || mi_node_attr(v, "dim")) mi_input_error(NULL, NULL, "Column %s of `annotations` must be a vector.", mi_name_list(&said[c], 1));
    mi_node *own = mi_take(v, row, m);
    if (len) {
      const char **odd = pl_words(n_run);
      int         *first = mi_int_alloc((size_t) n_run), b = 0;
      for (int r = 0, k = 0; r < n_run; k += len[r++]) {
        int same = 1;
        first[r] = k;
        for (int j = k + 1; j < k + len[r]; j++) same &= same_value(own, j, k);
        if (!same) odd[b++] = run[r];
      }
      if (b) mi_input_error(NULL, NULL, "With `group_means = TRUE`, each annotation needs one value per group, but %s varies within %s.", mi_name_list(&said[c], 1), mi_name_list(odd, b));
      own = mi_take(own, first, n_run);
    }
    strip[(*n_strip)++] = strip_of(own, 1, said[c]);
  }
}


//======================================================
// The columns' runs: of a group, or of a level.
//======================================================
typedef struct { int n, *len; const char **label; } runs_t;

static void add_run (runs_t *r, int new_one, const char *label) {
  if (new_one) { r->label[r->n] = label; r->len[r->n++] = 0; }
  r->len[r->n - 1]++;
}
static runs_t no_runs (int most) { runs_t r = { 0, mi_int_alloc((size_t) most), pl_words(most) }; return r; }

static mi_node *run_plot_abundance (const mi_node *args) {

  static const char *const VARS[] = { "groups", "annotations", "dm", NULL }, *const FLAGS[] = { "dendrogram", "group_means", "cell_values", "other", "key" };
  mi_frame_t         f;
  mi_samples_of_t    s;
  mi_split_samples_t sp;
  dw_means_t         mt;
  mi_frame_begin(&f, "plot_abundance", args);
  const mi_node *fg = mi_frame_value(&f, "feature_groups"), *split = mi_frame_value(&f, "split");
  if (!IS_NULL(fg) && mi_frame_value(&f, "counts")) fg = mi_feature_rank(fg, mi_frame_value(&f, "counts"));
  dw_table(&f, 1);
  mi_check_arg(&f, "clust");
  const char *clust = f.clust ? f.clust : "none";
  int         flag[5], divided = !IS_NULL(split), grouped = !IS_NULL(mi_frame_value(&f, "groups"));
  for (int k = 0; k < 5; k++) flag[k] = mi_flag_arg(&f, FLAGS[k]);
  int trees = flag[0], averaged = flag[1], cells = flag[2], other = flag[3];
  int by = choice(&f, "rank", "mean median max prevalence"), clr = choice(&f, "norm", "percent clr"), scale = choice(&f, "col_scale", "log sqrt linear");
  if (clr && mi_given(&f, "col_scale")) mi_input_error("col_scale", NULL, "`col_scale` is for norm = \"percent\"; norm = \"clr\" is drawn on a scale symmetric about 0.");
  if (clr && other) mi_input_error("other", NULL, "`other` is for norm = \"percent\": the remaining features have no single clr.");
  if (clr) scale = CLR;
  int side = dw_side(&f);
  if (!divided) dw_split_only(&f);
  if (dw_dot(&f, "shared_axes")) mi_input_error("shared_axes", NULL, "`shared_axes` is for plots with a panel per level: plot_abundance() draws one figure.");
  if (averaged && !grouped && !divided) mi_input_error("group_means", NULL, "`group_means = TRUE` needs `groups`.");
  if (averaged && !IS_NULL(mi_frame_value(&f, "dm")))
    mi_input_error("dm", NULL, "`dm` orders samples, but with `group_means = TRUE` the columns are groups, in their order.");
  const double  *zlim = limits_of(&f, scale);
  const mi_node *col  = mi_frame_value(&f, "col"), *names_given = mi_frame_value(&f, "n_features");
  if (IS_NULL(col)) col = NULL;
  int ramp = col && !(col->type == MI_T_STRING && col->n == 1 && fig_is_gradient(col->v.s[0]));
  if (ramp && ((col->type != MI_T_STRING && !(mi_is_numeric(col) && !mi_node_inherits(col, "factor"))) || col->n < 2))
    mi_input_error("col", NULL, "`col` must be a gradient's name (list_gradients()) or a vector of at least 2 colours.");
  int    by_name = names_given && names_given->type == MI_T_STRING;
  double most    = 0;
  if (by_name) { if (!names_given->n || mi_any_missing(names_given) || mi_first_repeat(names_given->v.s, (int) names_given->n) >= 0) mi_input_error("n_features", NULL, "`n_features` must be a number, or distinct feature names."); }
  else most = dw_at_least_one(&f, "n_features");
  memset(&sp, 0, sizeof(sp));
  if (divided) {
    mi_split_samples(&f, VARS, &sp);
    mi_check_arg(&f, "counts");
    mi_check_arg(&f, "margin");
  }
  mi_check_values(&f, MI_V_FINITE | MI_V_NONNEG);

  // The samples with counts, and the features to draw.
  dw_samples(&f, &s);
  dw_means(&f, &s, &mt);
  int                p = mi_n_features(&f), R = 0, m = mt.m, *keep = mt.keep, *feat, has_rest = 0;
  const char *const *fnames = dw_features(&f);
  const char        *notes[5] = { NULL, NULL, NULL, NULL, NULL }, *what;
  if (by_name) {
    const char **bad = pl_words((int) names_given->n);
    int          b   = 0;
    R = (int) names_given->n;
    mi_match_names(names_given->v.s, R, fnames, p, &feat);
    for (int k = 0; k < R; k++) if (feat[k] < 0) bad[b++] = names_given->v.s[k];
    if (b) mi_input_error("n_features", NULL, "`n_features` names features that are not in `counts`: %s.", mi_name_list(bad, b));
    notes[0] = mi_text("Features as named, of %d in all", p);
    what     = pl_plural(R, "Feature");
  }
  else {
    static const char *const SAY[] = { "mean relative abundance", "median relative abundance", "maximum relative abundance", "prevalence" };
    double  *stat = mt.means, *key = dt_doubles(2 * (size_t) p);
    mi_key_t keys[2];
    int     *at = mi_int_alloc((size_t) p), *work = mi_int_alloc((size_t) p);
    if (by != MEAN) {   // ah_rank_stat()
      static const double ZERO[] = { 0 };
      da_table_t tab;
      int       *in = mi_int_alloc((size_t) s.n), *present = mi_int_alloc((size_t) p), ng;
      double    *sum = dt_doubles((size_t) p), *median = dt_doubles((size_t) p), *top = dt_doubles((size_t) p);
      for (int i = 0; i < s.n; i++) in[i] = -1;
      for (int k = 0; k < m; k++) in[keep[k]] = 0;
      init_n_ptrs(20);
      da_table_set(mi_table_matrix(&f.counts, f.margin), NORM_PERCENT, 0, f.cpus, &tab);
      free_all();
      feature_prevalence(&tab, in, 1, ZERO, 1, ZERO, 0, f.cpus, &ng, present, sum, median, top, NULL);
      stat = by == MEDIAN ? median : top;
      if (by == PREVALENCE) for (int j = 0; j < p; j++) stat[j] = (double) present[j] / m;
    }
    memset(keys, 0, sizeof(keys));
    for (int j = 0; j < p; j++) { key[j] = -stat[j]; key[p + j] = -mt.means[j]; }
    keys[0].d = key;
    keys[1].d = key + p;
    mi_order(keys, by == PREVALENCE ? 2 : 1, p, at, work);
    feat = mi_int_alloc((size_t) p);
    for (int k = 0; k < p && R < most; k++) if (mt.means[at[k]] > 0) feat[R++] = at[k];
    if (R < p) notes[0] = mi_text("Top features by %s, of %d in all", SAY[by], p);
    what = mi_text("%s %s", R == p ? "All" : "Top", pl_plural(R, "Feature"));
  }
  int *seg = mi_int_alloc((size_t) p);
  for (int j = 0; j < p; j++) seg[j] = -1;
  for (int k = 0; k < R; k++) seg[feat[k]] = k;
  for (int j = 0; j < p; j++) has_rest |= other && seg[j] < 0 && mt.means[j] > 0;

  // The levels drawn, a block of columns each. (The features are chosen from the samples of all.)
  if (divided) {
    int          n_show, of, c = 0, none = 0;
    const int   *show = dw_panels(&f, &sp, &n_show, &of);
    const char **empty = pl_words(sp.n_levels);
    int         *in = mi_int_alloc((size_t) sp.n_levels), *has = mi_int_alloc((size_t) sp.n_levels);
    memset(in,  0, (size_t) sp.n_levels * sizeof(int));
    memset(has, 0, (size_t) sp.n_levels * sizeof(int));
    for (int k = 0; k < n_show; k++) in[show[k]] = 1;
    for (int k = 0; k < m; k++) if (in[sp.level[keep[k]]]) { has[sp.level[keep[k]]] = 1; keep[c++] = keep[k]; }
    m = c;
    for (int k = 0; k < n_show; k++) if (!has[show[k]]) empty[none++] = sp.levels[show[k]];
    if (!m) mi_input_error("panels", NULL, "None of these levels has a sample with counts above 0: %s.", mi_name_list(empty, none));
    if (n_show < of) notes[1] = mi_text("the first %d of %d levels of %s", n_show, of, sp.by ? sp.by : "split");
    if (none)        notes[2] = mi_text("No sample with counts: %s", mi_name_list(empty, none));
  }

  // Their values in each sample with counts: percent, or centred log ratios.
  double  pc = clr ? mi_log_pseudocount(&f, mi_frame_value(&f, "pseudocount"), "the clr", MI_PC_CONSTANT) : 0;
  int     K  = R + has_rest;
  double *share = dt_doubles((size_t) K * (size_t) m), *ratio = clr ? dt_doubles((size_t) R * (size_t) m) : NULL, *V = share;
  dw_segments(&f, seg, K, has_rest ? R : -1, keep, m, clr ? seg : NULL, R, pc, share, ratio);
  if (clr) {
    double *mean = dt_doubles((size_t) R);
    mi_row_sums(ratio, (size_t) R, (size_t) m, 1, 0, mean);
    for (int j = 0; j < m; j++) for (int r = 0; r < R; r++) ratio[r + (size_t) j * R] -= mean[r];
    V = ratio;
  }
  else for (size_t k = 0; k < (size_t) K * (size_t) m; k++) V[k] *= 100;

  // The samples' order: by `clust`, then by group and level.
  pl_groups_t    g;
  const mi_node *gv = NULL, *dm = mi_frame_value(&f, "dm"), *d = NULL;
  const char    *d_name = NULL;
  int           *in_d = NULL, *ord = mi_int_alloc((size_t) m);
  tree_t         ts, tf;
  memset(&ts, 0, sizeof(ts));
  memset(&tf, 0, sizeof(tf));
  grouped = dw_groups(&f, &s, 1, &g, &gv);
  if (!IS_NULL(dm)) { d = dm; in_d = in_distances(dm, &s, keep, m); d_name = pl_title(dm, "the given distances"); }
  for (int k = 0; k < m; k++) ord[k] = k;
  if (!averaged && strcmp(clust, "none") != 0 && m >= 3) {
    if (!d) { const char *id = metric_of(&f); d_name = mi_metric_name(id); d = distances_by(&f, id); in_d = keep; }
    const mi_node *lab = mi_node_attr(d, "Labels");
    find_order(dw_distances(d, in_d, m), m, clust, f.cpus, IS_NULL(lab) ? NULL : mi_take(lab, in_d, m), method_of(d), &ts);
    for (int k = 0; k < m; k++) ord[k] = ts.order[k] - 1;
  }
  int *code = mi_int_alloc((size_t) m), *level = mi_int_alloc((size_t) m);
  for (int k = 0; k < m; k++) { code[k] = grouped ? g.code[keep[k]] : 0; level[k] = divided ? sp.level[keep[k]] : 0; }
  if (grouped) dw_by_code(ord, m, code, g.n_levels);
  if (divided) dw_by_code(ord, m, level, sp.n_levels);
  // `cols`: the runs of a group within a level, which `group_means` averages; `blocks`: those
  // that are set apart, and named.
  runs_t cols = no_runs(m), blocks = no_runs(m);
  for (int j = 0; j < m; j++) {
    int         k = ord[j], q = j ? ord[j - 1] : -1, new_level = q < 0 || level[k] != level[q], next = new_level || code[k] != code[q];
    const char *lv = divided ? sp.levels[level[k]] : NULL, *gn = grouped ? (g.levels[code[k]] ? g.levels[code[k]] : "NA") : NULL;
    if (grouped || divided) add_run(&cols, next, grouped ? gn : lv);
    if (divided && averaged) { if (next) add_run(&blocks, new_level, lv); }
    else if (divided) add_run(&blocks, new_level, lv);
    else if (grouped) add_run(&blocks, next, gn);
  }
  if (averaged && !(divided && grouped)) blocks.n = 0;   // (A column per level or group, with its name.)

  mi_pool     *pool    = mi_result_pool();
  int         *samples = mi_int_alloc((size_t) m), M = m;
  double      *W       = dt_doubles((size_t) K * (size_t) m), *Z;
  const char **cnames  = pl_words(m);
  for (int j = 0; j < m; j++) {
    samples[j] = keep[ord[j]];
    cnames[j]  = s.labels ? s.labels[samples[j]] : mi_text("%d", samples[j] + 1);
    memcpy(W + (size_t) j * K, V + (size_t) ord[j] * K, (size_t) K * sizeof(double));
  }
  if (averaged) {
    double *mean = dt_doubles((size_t) K * (size_t) cols.n);
    for (int r = 0, j = 0; r < cols.n; j += cols.len[r++]) mi_row_sums(W + (size_t) j * K, (size_t) K, (size_t) cols.len[r], 1, 0, mean + (size_t) r * K);
    W      = mean;
    M      = cols.n;
    cnames = cols.label;
  }

  // The colours' scale, and the features' order on it.
  scale_t        sc;
  size_t         all  = (size_t) K * (size_t) M;
  const mi_node *inks = dw_colors(&f);
  Z = dt_doubles(all);
  make_scale(W, all, scale, zlim, inks, Z, &sc);
  int         *row   = mi_int_alloc((size_t) K);
  const char **rname = pl_words(K);
  for (int r = 0; r < K; r++) row[r] = r;
  if (strcmp(clust, "none") != 0 && R >= 3) {
    double      *zf = dt_doubles((size_t) R * (size_t) M), *e = dt_doubles((size_t) R * (size_t) (R - 1) / 2);
    const char **own = pl_words(R);
    for (int j = 0; j < M; j++) for (int r = 0; r < R; r++) { double z = Z[r + (size_t) j * K]; zf[r + (size_t) j * R] = mi_isnan(z) ? sc.lim[0] : z; }
    for (int r = 0; r < R; r++) own[r] = fnames[feat[r]];
    coord_dist(R, M, zf, e);
    find_order(e, R, clust, f.cpus, mi_strings(own, R), "euclidean", &tf);
    for (int r = 0; r < R; r++) row[r] = tf.order[r] - 1;
  }
  for (int r = 0; r < R; r++) rname[r] = fnames[feat[row[r]]];
  if (has_rest) { const char **with = pl_words(K); memcpy(with, rname, (size_t) R * sizeof(char *)); with[R] = "Other"; rname[R] = mi_make_unique(with, K)[R]; }
  mi_node *rows = mi_strings(rname, K), *heads = mi_strings(cnames, M), *values = mi_matrix(NULL, K, M, rows, heads), *zs = mi_matrix(NULL, K, M, rows, heads), *text = NULL;
  for (int j = 0; j < M; j++) for (int r = 0; r < K; r++) { values->v.d[r + (size_t) j * K] = W[row[r] + (size_t) j * K]; zs->v.d[r + (size_t) j * K] = Z[row[r] + (size_t) j * K]; }
  if (cells) { text = mi_node_new(pool, MI_T_STRING, all); for (size_t k = 0; k < all; k++) text->v.s[k] = mi_pool_string(pool, cell_text(values->v.d[k])); }

  // The bars: groups and annotations above, feature groups at the left.
  const mi_node *ann = mi_frame_value(&f, "annotations"), *data = mi_frame_value(&f, "data");
  size_t         n_ann = IS_NULL(ann) ? 0 : ann->n;
  mi_node      **strip = (mi_node **) mi_alloc(n_ann + 2, sizeof(mi_node *)), *fstrip = NULL, *bars;
  int            n_strip = 0;
  if (grouped) {
    const mi_node *gn = mi_frame_value(&f, "groups");
    int           *of = mi_int_alloc((size_t) M);
    pl_look_t      l;
    fig_dev_t      dev;
    pl_groups_t    own = g;
    memset(&dev, 0, sizeof(dev));
    for (int r = 0, j = 0; r < M; j += averaged ? cols.len[r] : 1, r++) of[r] = g.code[samples[j]];
    own.n    = M;
    own.code = of;
    pl_used(&own, NULL, M);
    pl_look(&own, M, NULL, NULL, &dev, &l);
    const char *title = !IS_NULL(data) && gn->type == MI_T_STRING && gn->n == 1 && gn->v.s[0] ? gn->v.s[0] : "Group";
    strip[n_strip++] = mi_list(4, "col", mi_strings(l.color, M), "title", mi_string(title), "labels", mi_strings(l.legend, l.n_legend), "legend_col", mi_strings(l.legend_color, l.n_legend));
  }
  add_annotations(&f, &s, samples, m, averaged ? cols.len : NULL, cols.label, cols.n, strip, &n_strip);
  bars = mi_node_new(pool, MI_T_LIST, (size_t) n_strip);
  for (int k = 0; k < n_strip; k++) bars->v.list[k] = strip[k];
  if (!IS_NULL(fg)) {
    dw_grouping_t of;
    dw_feature_groups(&f, fg, &of);
    int         *to = mi_int_alloc((size_t) of.n), n = 0;
    const char **lev = pl_words(of.n), **ink = pl_words(K), **pal;
    for (int q = 0; q < of.n; q++) { to[q] = -1; for (int r = 0; r < R && to[q] < 0; r++) if (of.of[feat[r]] == q) { to[q] = n; lev[n++] = of.name[q]; } }
    pal = fig_palette(n);
    for (int r = 0; r < R; r++) ink[r] = pal[to[of.of[feat[row[r]]]]];
    if (has_rest) ink[R] = NULL;
    fstrip = mi_list(4, "col", mi_strings(ink, K), "title", mi_string("Feature group"), "labels", mi_strings(lev, n), "legend_col", mi_strings(pal, n));
  }

  // What is said of it.
  if (averaged) notes[3] = grouped ? "columns are group means" : "columns are level means";
  else if (strcmp(clust, "none") != 0 && m >= 3) {
    const char *nm = d_name;
    size_t      n  = strlen(nm);
    if (n > 14 && strcmp(nm + n - 14, " Dissimilarity") == 0) nm = mi_text("%.*s", (int) n - 14, nm);
    else if (n > 9 && strcmp(nm + n - 9, " Distance") == 0)   nm = mi_text("%.*s", (int) n - 9, nm);
    notes[3] = mi_text("%s%s", strcmp(clust, "pcoa") == 0 ? mi_text("samples ordered by %s PCoA axis 1", nm) : mi_text("samples clustered by %s (%s linkage)", nm, clust),
                       grouped ? " within groups" : divided ? " within levels" : "");
  }
  const char    *title = mi_text("%s in %s%s%s", what, pl_plural(m, "Sample"), dw_by(&f), !divided ? "" : sp.by ? mi_text(", Split by %s", sp.by) : ", Split"), *caption = pl_capital(pl_join(notes, 4));
  const mi_node *own  = f.dots ? mi_node_attr(f.dots, "names") : NULL;
  for (size_t k = 0; own && k < own->n; k++) if (own->v.s[k] && strcmp(own->v.s[k], "main") == 0) { const mi_node *t = f.dots->v.list[k]; title = t->type == MI_T_STRING && t->n ? t->v.s[0] : NULL; }

  mi_node *drawn = mi_list(10, "z", zs, "cells", text,
    "scale", mi_list(6, "col", mi_strings(sc.col, sc.k), "range", dt_nums(sc.lim, 2), "at", dt_nums(sc.at, (size_t) sc.n), "labels", mi_strings(sc.labels, sc.n), "zero", mi_flag(scale == LOG), "title", mi_string(sc.title)),
    "runs", blocks.n ? mi_list(2, "lengths", mi_ints(blocks.len, blocks.n), "labels", mi_strings(blocks.label, blocks.n)) : NULL, "strips", bars, "fstrip", fstrip,
    "tree_samples", trees && !cols.n ? drawn_tree(&ts) : NULL, "tree_features", trees ? drawn_tree(&tf) : NULL, "title", title ? mi_string(title) : NULL, "caption", mi_string(caption ? caption : ""));

  // The result.
  double  *step   = dt_doubles((size_t) sc.k + 1), width = (sc.lim[1] - sc.lim[0]) / sc.k;
  for (int k = 0; k <= sc.k; k++) step[k] = k == sc.k ? sc.lim[1] : sc.lim[0] + k * width;
  mi_node *from = mi_node_new(pool, MI_T_INTEGER, (size_t) m), *out = mi_node_new(pool, MI_T_LIST, divided ? 9 : 7);
  for (int j = 0; j < m; j++) from->v.i[j] = (divided ? sp.kept[samples[j]] : samples[j]) + 1;
  mi_node *kept_col = ramp ? mi_node_copy(pool, col) : mi_strings(sc.col, sc.k);   // (The user's own, as they were given.)
  if (ramp) mi_node_set_attr(pool, kept_col, ".colors", NULL);
  mi_node_set(pool, out, 0, "values",          values);
  mi_node_set(pool, out, 1, "features",        mi_strings(rname, R));
  mi_node_set(pool, out, 2, "samples",         from);
  mi_node_set(pool, out, 3, "breaks",          dt_nums(step, (size_t) sc.k + 1));
  mi_node_set(pool, out, 4, "col",             kept_col);
  mi_node_set(pool, out, 5, "hclust_samples",  ts.hclust ? ts.hclust : mi_node_null(pool));
  mi_node_set(pool, out, 6, "hclust_features", tf.hclust ? tf.hclust : mi_node_null(pool));
  if (divided) {
    mi_factor_t lv;
    memset(&lv, 0, sizeof(lv));
    lv.n        = m;
    lv.code     = mi_int_alloc((size_t) m);
    lv.n_levels = sp.n_levels;
    lv.levels   = sp.levels;
    for (int j = 0; j < m; j++) lv.code[j] = sp.level[samples[j]];
    mi_node_set(pool, out, 7, "level", mi_factor_node(&lv));
    mi_node_set(pool, out, 8, "split", sp.info);
  }

  // The plot's arguments: those that are worked out here are in what is drawn.
  mi_node *given = dw_args(&f, "legend key"), *names = mi_node_attr(given, "names");
  size_t   n     = 0;
  if (!side) given->v.list[0] = mi_node_null(pool);
  for (size_t k = 0; k < given->n; k++) {
    if (*names->v.s[k] && pl_among(names->v.s[k], divided ? "main zlim useRaster panels max_panels shared_axes" : "main zlim useRaster")) continue;
    given->v.list[n]  = given->v.list[k];
    names->v.s[n++]   = names->v.s[k];
  }
  given->n = names->n = n;
  return dw_figure(out, drawn, "abundance", "abundance", given);
}

static const mi_arg_t ARGS_ABUNDANCE[] = {
  MI_ARG("counts"), MI_ARG_NULL("groups"), MI_ARG_NULL("data"), MI_ARG_NULL("annotations"), MI_ARG_NULL("feature_groups"), MI_ARG_DBL("n_features", 30), MI_ARG_STR("rank", "mean"),
  MI_ARG_STR("metric", "bray"), MI_ARG_NULL("dm"), MI_ARG_STR("clust", "average"), MI_ARG_STR("norm", "percent"), MI_ARG_STR("col_scale", "log"), MI_ARG_LGL("dendrogram", 1), MI_ARG_LGL("group_means", 0),
  MI_ARG_LGL("cell_values", 0), MI_ARG_LGL("other", 0), MI_ARG_INT("margin", 1), MI_ARG_STR("pseudocount", "auto"), MI_ARG_STR("legend", "right"), MI_ARG_NULL("col"), MI_ARG_LGL("key", 1),
  MI_ARG_NULL("split"), MI_ARG_CPUS, MI_ARG("..."), MI_ARGS_END };

const mi_fn_t FNS_ABUNDANCE[] = {
  { "plot_abundance", run_plot_abundance, ARGS_ABUNDANCE },
  { NULL, NULL, NULL }
};
