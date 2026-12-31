// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What the functions that make a table and draw it share (call_drawn.h). Ported from
// mieco's own R code (MIT, the owner's): R/plot.r, and what R/composition_barplot.r and
// R/ternary_plot.r had alike.

#include "call_drawn.h"
#include "call.h"
#include "clust.h"
#include "composition_barplot.h"
#include "hclust.h"

mi_node *dw_figure (mi_node *value, mi_node *x, const char *kind, const char *type, const mi_node *args) {
  mi_pool *pool = mi_result_pool();
  mi_node *info = mi_list(1, "kind", mi_string(kind)), *fig;
  mi_node_set_attr(pool, x, ".mieco", info);
  fig = mi_list(3, "x", x, "type", mi_string(type), "args", args);
  mi_node_set_attr(pool, value, ".figure", fig);
  return value;
}

mi_node *dw_args (const mi_frame_t *f, const char *names) {
  size_t         n    = 0, dots = f->dots ? f->dots->n : 0, own = 0;
  const mi_node *more = f->dots ? mi_node_attr(f->dots, "names") : NULL;
  while (mi_word(names, (int) own)) own++;
  mi_node *out = mi_node_new(mi_result_pool(), MI_T_LIST, own + dots), *nms = mi_node_new(mi_result_pool(), MI_T_STRING, own + dots);
  for (; n < own; n++) {
    const char    *nm = mi_word(names, (int) n);
    const mi_node *v  = mi_frame_value(f, nm);
    nms->v.s[n] = mi_pool_string(mi_result_pool(), nm);
    if (v) out->v.list[n] = mi_result_node(v);
  }
  for (size_t k = 0; k < dots; k++, n++) {
    nms->v.s[n]    = mi_pool_string(mi_result_pool(), more && more->v.s[k] ? more->v.s[k] : "");
    out->v.list[n] = mi_result_node(f->dots->v.list[k]);
  }
  if (n) mi_set(out, "names", nms);
  return out;
}

const mi_node *dw_dot (const mi_frame_t *f, const char *name) {
  const mi_node *x = f->dots ? mi_node_get(f->dots, name) : NULL;
  return IS_NULL(x) ? NULL : x;
}

const mi_node *dw_colors (const mi_frame_t *f) {
  const mi_node *col = mi_frame_value(f, "col");
  if (IS_NULL(col)) return NULL;
  if (!mi_is_atomic(col)) mi_input_error("col", NULL, "`col` must be a vector of colours.");
  if (!col->n) return NULL;
  const mi_node *own = mi_node_attr(col, ".colors");
  return own ? own : col;
}

void dw_table (mi_frame_t *f, int cpus) {
  mi_check_arg(f, "counts");
  mi_check_arg(f, "margin");
  if (cpus) mi_check_arg(f, "cpus"); else f->cpus = 1;
}

double dw_count (const mi_frame_t *f, const char *name) {
  const mi_node *v = mi_frame_value(f, name), *one;
  // (NULL, which pl_count_arg() takes for an argument that isn't there, is no number.)
  if (IS_NULL(v)) mi_input_error(name, NULL, "`%s` must be a number of at least 0, Inf, TRUE or FALSE.", name);
  one = mi_list(1, name, v);
  return pl_count_arg(one, name, 0);
}

int dw_legend (const mi_frame_t *f) { return pl_legend_arg(mi_frame_value(f, "legend")); }

void dw_samples (const mi_frame_t *f, mi_samples_of_t *s) {
  const mi_node *names = mi_table_names(&f->counts, f->margin);
  memset(s, 0, sizeof(*s));
  s->n      = mi_n_samples(f);
  s->labels = names ? names->v.s : NULL;
  s->ref    = "`counts`";
}

int dw_groups (const mi_frame_t *f, const mi_samples_of_t *s, int as, pl_groups_t *g, const mi_node **values) {
  const mi_node   *v = mi_frame_value(f, "groups"), *out;
  mi_samples_of_t  own = *s;
  mi_formula_err_t err = { 0 };
  memset(g, 0, sizeof(*g));
  if (IS_NULL(v)) return 0;
  mi_samples_data(f, &own);
  if (own.data.node && v->type == MI_T_STRING && v->n == 1 && v->v.s[0] && mi_data_column(own.data.node, v->v.s[0])) g->title = v->v.s[0];
  if (mi_per_sample(v, "groups", &own.data, own.rows, own.labels, own.n, own.ref, &out, &err)) mi_formula_raise(&err);
  if (values) *values = out;
  if (!as && mi_is_numeric(out) && !mi_node_inherits(out, "factor")) { g->n = (int) out->n; g->values = mi_doubles(out); }
  else { const char *title = g->title; pl_categories(out, "groups", g); g->title = title; }
  return 1;
}

const char *dw_whose (const mi_samples_of_t *s, const int *at, int m) {
  const char **who = (const char **) mi_alloc((size_t) m + 1, sizeof(char *));
  for (int k = 0; k < m; k++) who[k] = s->labels ? s->labels[at[k]] : mi_text("%d", at[k] + 1);
  return mi_name_list(who, m);
}

void dw_left_out (const mi_samples_of_t *s, const char *keep, const char *what) {
  int *at = mi_int_alloc((size_t) s->n), m = 0;
  for (int i = 0; i < s->n; i++) if (!keep[i]) at[m++] = i;
  if (m) mi_warning("Left out %d sample%s whose %s all zero: %s", m, m == 1 ? "" : "s", what, dw_whose(s, at, m));
}

const char *dw_by (const mi_frame_t *f) {
  const mi_node   *g = mi_frame_value(f, "groups"), *data = mi_frame_value(f, "data");
  mi_data_t        d;
  mi_formula_err_t err;
  if (IS_NULL(g) || g->type != MI_T_STRING || g->n != 1 || !g->v.s[0] || IS_NULL(data) || !mi_is_table(data)) return "";
  if (mi_data_read(data, &d, &err) || !d.node || !mi_data_column(d.node, g->v.s[0])) return "";
  return mi_text(" by %s", g->v.s[0]);
}


//======================================================
// What plot_composition() and plot_abundance() share.
//======================================================
int dw_side (const mi_frame_t *f) {
  const mi_node *x = mi_frame_value(f, "legend");
  if (IS_NULL(x) || (x->type == MI_T_LOGICAL && x->n == 1 && !x->n_attr && x->v.i[0] != 1)) return 0;
  const char *s = x->type == MI_T_STRING && x->n == 1 ? x->v.s[0] : NULL;
  if (s && strcmp(s, "right")  == 0) return 1;
  if (s && strcmp(s, "bottom") == 0) return 2;
  mi_input_error("legend", NULL, "`legend` must be \"right\", \"bottom\", or NULL for none.");
}

double dw_at_least_one (const mi_frame_t *f, const char *name) {
  double n = dw_count(f, name);
  if (n < 1) mi_input_error(name, NULL, "`%s` must be at least 1.", name);
  return n;
}

void dw_split_only (const mi_frame_t *f) {
  const mi_node *names = f->dots ? mi_node_attr(f->dots, "names") : NULL;
  for (size_t k = 0; names && k < names->n; k++)
    if (names->v.s[k] && *names->v.s[k] && pl_among(names->v.s[k], "panels max_panels shared_axes")) mi_input_error(names->v.s[k], NULL, "`%s` is only used with `split`.", names->v.s[k]);
}

const int *dw_panels (const mi_frame_t *f, const mi_split_samples_t *sp, int *n, int *of) {
  const mi_node *panels = dw_dot(f, "panels"), *most = dw_dot(f, "max_panels");
  return pl_panels(mi_list(2, "panels", panels, "max_panels", most ? most : mi_int(12)), sp->levels, sp->n_levels, sp->by, n, of);
}

void dw_means (const mi_frame_t *f, const mi_samples_of_t *s, dw_means_t *o) {
  double *total = dt_doubles((size_t) s->n);
  char   *keep  = (char *) mi_alloc((size_t) s->n + 1, 1);
  o->means = dt_doubles((size_t) mi_n_features(f));
  o->keep  = mi_int_alloc((size_t) s->n);
  o->m     = 0;
  init_n_ptrs(20);
  comp_bar_means(mi_table_matrix(&f->counts, f->margin), f->cpus, total, o->means);
  free_all();
  for (int i = 0; i < s->n; i++) if ((keep[i] = total[i] > 0) != 0) o->keep[o->m++] = i;
  if (!o->m) mi_input_error("counts", NULL, "`counts` has no sample with counts above 0, so there is nothing to draw.");
  dw_left_out(s, keep, "counts are");
}

void dw_segments (const mi_frame_t *f, int *seg, int n_seg, int other, int *at, int m, int *row, int n_rows, double pc, double *prop, double *clr) {
  init_n_ptrs(20);
  comp_bar_segments(mi_table_matrix(&f->counts, f->margin), seg, n_seg, other, at, m, row, n_rows, pc, f->cpus, prop, clr);
  free_all();
}

double *dw_distances (const mi_node *d, const int *at, int m) {
  int           n = mi_int_of(mi_node_attr(d, "Size"), 0);
  const double *v = mi_doubles(d);
  double       *o = dt_doubles((size_t) m * (size_t) (m > 0 ? m - 1 : 0) / 2);
  size_t        k = 0;
  for (int a = 0; a < m; a++) for (int b = a + 1; b < m; b++) o[k++] = at[a] == at[b] ? 0 : v[dt_pair(n, at[a], at[b])];
  return o;
}

// (Samples that are all alike have no axis, which it warns of, and keep their order.)
typedef struct { const double *d; int m, cpus, *order; } by_axis_t;
static void run_pcoa (void *arg) { by_axis_t *a = (by_axis_t *) arg; clust_by_pcoa(a->d, a->m, a->cpus, a->order); }

static void order_by_axis (const double *d, int m, int cpus, int *order) {
  by_axis_t    a = { d, m, cpus, order };
  mi_outcome_t o;
  if (mi_try(run_pcoa, &a, &o) != MI_OK) mi_outcome_raise(&o); // # nocov
  for (mi_said_t *w = o.said; w; w = w->next) if (!w->is_message && !strstr(w->warning.text, "(no eigenvalue above 0)")) mi_warn(&w->warning);
}

int *dw_order (const double *d, int m, const char *clust, int cpus, int *merge, double *height) {
  int *order = mi_int_alloc((size_t) m), status;
  if (m < 3) for (int k = 0; k < m; k++) order[k] = k + 1;
  else if (strcmp(clust, "pcoa") == 0) order_by_axis(d, m, cpus, order);
  else if (!merge) clust_by_linkage(d, m, clust, order);
  else if ((status = hclust_tree(d, m, hclust_method(clust), NULL, merge, height, order)) != HCLUST_OK) mi_error("%s", hclust_problem(status));
  return order;
}

const char *const *dw_features (const mi_frame_t *f) {
  const mi_node *names = mi_table_names(&f->counts, 3 - f->margin);
  int            p     = mi_n_features(f);
  const char   **s     = pl_words(p);
  for (int j = 0; j < p; j++) s[j] = !names ? mi_text("Feature %d", j + 1) : names->v.s[j] ? names->v.s[j] : "NA";
  return s;
}

void dw_feature_groups (const mi_frame_t *f, const mi_node *groups, dw_grouping_t *g) {
  const mi_node *names = mi_table_names(&f->counts, 3 - f->margin), *v = mi_feature_match(groups, names ? names->v.s : NULL, mi_n_features(f));
  const mi_node *lev   = mi_node_inherits(v, "factor") ? mi_node_attr(v, "levels") : NULL;
  int            p     = (int) v->n, *at;
  const char   **s     = pl_words(p), **own = mi_labels(v);
  mi_names_t     all   = { NULL, 0, 0 };
  g->name = pl_words(p);
  g->n    = 0;
  for (int j = 0; j < p; j++) s[j] = own[j] ? own[j] : "Unassigned";
  for (size_t k = 0; lev && k < lev->n; k++) if (lev->v.s[k]) mi_names_add(&all, lev->v.s[k]);
  for (int j = 0; j < p; j++) mi_names_add(&all, s[j]);
  // (The levels that no feature has are none.)
  for (int k = 0; k < all.n; k++) { int has = 0; for (int j = 0; j < p && !has; j++) has = strcmp(s[j], all.s[k]) == 0; if (has) g->name[g->n++] = all.s[k]; }
  mi_match_names(s, p, g->name, g->n, &at);
  g->of = at;
}

void dw_by_code (int *at, int m, const int *code, int n_codes) {
  int *to = mi_int_alloc((size_t) m), k = 0;
  for (int c = 0; c < n_codes; c++) for (int j = 0; j < m; j++) if (code[at[j]] == c) to[k++] = at[j];
  memcpy(at, to, (size_t) m * sizeof(int));
}
