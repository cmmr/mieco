// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What the functions of phylogeny and of community ecology share, as calls by
// name (eco.h). Ported from mieco's own R code (MIT, the owner's), whose
// functions are named at each part.

#include "eco.h"
#include "call.h"

double mi_num_arg (const mi_frame_t *f, const char *name, int whole, double lo, double hi, const char *what) {
  double v;
  if (!mi_one_number(mi_frame_value(f, name), &v) || !mi_isfinite(v) || v < lo || v > hi || (whole && floor(v) != v))
    mi_input_error(name, NULL, "`%s` must be %s.", name, what);
  return v;
}

double mi_limits (const mi_frame_t *f, const char *name, int flags, double lo, double hi) {
  const mi_node *x = mi_frame_value(f, name);
  double         v;
  if (((flags & MI_LIM_NULL) && x->type == MI_T_NULL) || ((flags & MI_LIM_AUTO) && mi_is_auto(x))) return NAN;
  int whole = flags & MI_LIM_WHOLE, above = flags & MI_LIM_ABOVE, below = flags & MI_LIM_BELOW, low = lo > -INFINITY, high = hi < INFINITY;
  if (mi_one_number(x, &v) && (!whole || (mi_isfinite(v) && v == nearbyint(v))) && (!low || (above ? v > lo : v >= lo)) && (!high || (below ? v < hi : v <= hi))) return v;
  const char *range = low && high && !above && !below ? mi_text(" from %s to %s", mi_as_character(lo), mi_as_character(hi))
    : mi_text("%s%s%s", low ? mi_text(" %s %s", above ? "greater than" : "at least", mi_as_character(lo)) : "", low && high ? " and" : "",
              high ? mi_text(" %s %s", below ? "less than" : "at most", mi_as_character(hi)) : "");
  mi_input_error(name, NULL, "`%s` must be %sa single %s%s.", name, flags & MI_LIM_NULL ? "NULL or " : "", whole ? "whole number" : "number", range);
}

mi_node *mi_kept_number (const mi_frame_t *f, const char *name) {
  const mi_node *x = mi_frame_value(f, name);
  return x->type == MI_T_INTEGER ? mi_int(x->v.i[0]) : mi_dbl(x->v.d[0]);
}

int mi_draws_arg (const mi_frame_t *f, int min) {
  return (int) mi_num_arg(f, "n_draws", 1, min, 1e8, mi_text("a whole number from %d to 1e8", min));
}

const char *mi_choice_key (const char *s) {
  char *t = (char *) mi_text("%s", s), *o = t;
  for (; *s; s++) if (!strchr("._ ", *s)) *o++ = *s >= 'A' && *s <= 'Z' ? (char) (*s - 'A' + 'a') : *s;
  *o = 0;
  return t;
}

int mi_same_text (const char *s, const char *id) {
  for (; *s; s++, id++) if ((*s >= 'A' && *s <= 'Z' ? *s - 'A' + 'a' : *s) != *id) return 0;
  return !*id;
}

int mi_choice_arg (const mi_frame_t *f, const char *name, const char *const *choices, int n, int n_all) {
  const mi_node *x   = mi_frame_value(f, name);
  const char    *own = x->type == MI_T_STRING && x->n == 1 ? x->v.s[0] : NULL, *all = "";
  for (int k = 0; k < n_all; k++) {
    if (own && strcmp(mi_choice_key(own), mi_choice_key(choices[k])) == 0) return k;
    if (k < n) all = mi_text("%s%s\"%s\"", all, k ? ", " : "", choices[k]);
  }
  mi_input_error(NULL, NULL, "`%s` must be one of %s%s", name, all, own ? mi_text(", not '%s'.", own) : ".");
}

mi_node *mi_arg_node (const mi_frame_t *f, const char *name) { return mi_result_node(mi_frame_value(f, name)); }

void mi_check_whole (const mi_frame_t *f, const char *why) {
  const mi_node *x = f->counts.values;
  for (size_t k = 0; x->type == MI_T_DOUBLE && k < x->n; k++)
    if (mi_isfinite(x->v.d[k]) && floor(x->v.d[k]) != x->v.d[k])
      mi_input_error("counts", NULL, "`counts` must be whole numbers%s", why);
}

void mi_count_values (const mi_table_t *t, const char *what, const char *whole) {
  const mi_node *x = t->values;
  int            finite = 1, negative = 0, part = 0;
  if (!mi_is_numeric(x) && !(x->type == MI_T_LOGICAL && t->form == MI_TABLE_DENSE)) mi_input_error(NULL, NULL, "%s must be numeric.", what);
  for (size_t k = 0; k < x->n; k++) {
    double v = x->type == MI_T_DOUBLE ? x->v.d[k] : x->v.i[k] == MI_NA_INT ? NAN : x->v.i[k];
    finite   &= mi_isfinite(v);
    negative |= v < 0;
    part     |= floor(v) != v;
  }
  if (!finite)       mi_input_error(NULL, NULL, "%s must not contain NA, NaN, or infinite values.", what);
  if (negative)      mi_input_error(NULL, NULL, "%s must not contain negative values.", what);
  if (whole && part) mi_input_error(NULL, NULL, "%s must be %s", what, whole);
}

const char *mi_big_number (double x) {
  const char *s = mi_text("%.0f", x), *out = "";
  for (size_t n = strlen(s), k = 0; k < n; k++) out = mi_text("%s%c%s", out, s[k], (n - k) % 3 == 1 && k + 1 < n ? "," : "");
  return out;
}

void mi_mieco_last (mi_node *x) {
  mi_node *info = mi_node_attr(x, ".mieco");
  mi_node_set_attr(mi_result_pool(), x, ".mieco", NULL);
  mi_node_set_attr(mi_result_pool(), x, ".mieco", info);
}

void mi_rows_read (const mi_frame_t *f, const char *const *labels, int n, mi_rows_t *r) {
  const mi_node   *data = mi_frame_value(f, "data"), *dim = mi_node_attr(data, "dim");
  mi_formula_err_t err  = { 0 };
  memset(r, 0, sizeof(*r));
  if (!data || data->type == MI_T_NULL) return;
  if (!mi_node_inherits(data, "data.frame") && !(dim && dim->n == 2)) mi_input_error("data", NULL, "`data` must be a data.frame.");
  if (mi_data_read(data, &r->d, &err) || mi_match_rows(labels, n, r->d.rows, r->d.n, "`counts`", "`data`", "row", &r->at, &err)) mi_formula_raise(&err);
}

int mi_empty_samples_out (const mi_frame_t *f, int n, const char *const *labels, const int *code, int zeros, char **empty) {
  int         *has = (int *) mi_alloc((size_t) n + 1, sizeof(int)), m = 0, left = 0;
  const char **who = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
  *empty = (char *) mi_alloc((size_t) n + 1, 1);
  mi_richness(f, n, has);
  for (int i = 0; i < n; i++) {
    int used    = !code || code[i] >= 0;
    (*empty)[i] = (char) (used && !has[i]);
    left += used && has[i];
    if ((*empty)[i]) who[m++] = labels ? labels[i] : mi_text("%d", i + 1);
  }
  if (!left) mi_input_error(NULL, NULL, "Every sample in `counts` is empty (%s).", zeros ? "all values are 0" : "no counts");
  if (m) mi_warning("Left out %d sample%s %s: %s.", m, m == 1 ? "" : "s", zeros ? "whose values are all 0" : "with no counts", mi_name_list(who, m));
  return m;
}

void mi_groups_of (const mi_frame_t *f, const char *arg, const mi_rows_t *r, const char *const *labels, int n, const char *empty, mi_factor_t *g) {
  const mi_node   *v;
  mi_formula_err_t err = { 0 };
  if (mi_per_sample(mi_frame_value(f, arg), arg, &r->d, r->at, labels, n, "`counts`", &v, &err)) mi_formula_raise(&err);
  mi_factor_read(v, arg, g);
  char *used = (char *) mi_alloc((size_t) g->n_levels + 1, 1);
  memset(used, 0, (size_t) g->n_levels + 1);
  for (int i = 0; i < n; i++) {
    if (empty && empty[i]) g->code[i] = -1;
    if (g->code[i] >= 0) used[g->code[i]] = 1;
  }
  mi_factor_keep(g, used, g);
}

const int *mi_ranks_of (const int *code, const int *idx, int m) {
  int *out = (int *) mi_alloc((size_t) m + 1, sizeof(int)), most = 0;
  for (int i = 0; i < m; i++) if (code[idx[i]] > most) most = code[idx[i]];
  int *rank = (int *) mi_alloc((size_t) most + 1, sizeof(int)), next = 0;
  memset(rank, 0, ((size_t) most + 1) * sizeof(int));
  for (int i = 0; i < m; i++)     rank[code[idx[i]]] = 1;
  for (int k = 0; k <= most; k++) if (rank[k]) rank[k] = next++;
  for (int i = 0; i < m; i++)     out[i] = rank[code[idx[i]]];
  return out;
}

void mi_richness (const mi_frame_t *f, int n, int *out) {
  init_n_ptrs(10);
  const ecomatrix_t *em = mi_table_matrix(&f->counts, f->margin);
  for (int i = 0; i < n; i++) {
    out[i] = 0;
    for (int k = em->pos_vec[i]; k < em->pos_vec[i + 1]; k++) out[i] += em->val_vec[k] > 0;
  }
  free_all();
}

const char *const *mi_names_or_numbers (const mi_node *names, int n) {
  if (names) return names->v.s;
  const char **s = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
  for (int i = 0; i < n; i++) s[i] = mi_text("%d", i + 1);
  return s;
}

static int cmp_double (const void *a, const void *b) {
  double x = *(const double *) a, y = *(const double *) b;
  return (x > y) - (x < y);
}

void mi_pairs_read (const mi_frame_t *f, int n, asm_pairs_t *pr) {
  double *at = f->pairs ? (double *) mi_alloc((size_t) f->n_pairs + 1, sizeof(double)) : NULL;
  int     P  = 0;
  for (int k = 0; k < f->n_pairs; k++) at[k] = f->pairs[k];
  if (at) qsort(at, (size_t) f->n_pairs, sizeof(double), cmp_double);
  for (int k = 0; k < f->n_pairs; k++) if (k == 0 || at[k] != at[P - 1]) at[P++] = at[k];
  assembly_pairs(at, P, n, pr);
}

mi_node *mi_pairs_dist (int n, const mi_node *samples) {
  static const char *const CLASS[] = { "mieco", "dist", NULL };
  size_t n_dist = (size_t) n * ((size_t) n - 1) / 2;
  if (n_dist > INT_MAX) mi_error("%d samples have too many pairs.", n); // # nocov
  mi_node *d = mi_node_new(mi_result_pool(), MI_T_DOUBLE, n_dist);
  mi_set(d, "Size",   mi_int(n));
  mi_set(d, "Labels", samples ? mi_result_node(samples) : NULL);
  mi_set(d, "Diag",   mi_flag(0));
  mi_set(d, "Upper",  mi_flag(0));
  mi_set(d, "class",  mi_words(CLASS));
  return d;
}

void mi_pair_groups (const mi_frame_t *f, const mi_dims_t *d, mi_pair_groups_t *g) {

  int           n    = d->n, all = 1, *own = NULL, *at;
  size_t        most = (size_t) n * ((size_t) n - 1) / 2;
  const mi_node *v   = mi_frame_value(f, "groups");
  mi_variable_t var;
  mi_factor_t   fac;
  memset(g, 0, sizeof(*g));
  if (v && v->type != MI_T_NULL) {
    all = 0;
    mi_test_groups(f, d->samples ? d->samples->v.s : NULL, n, "`counts`", &var);
    g->values = var.values;
    mi_factor_read(var.values, "groups", &fac);
    fac.names = NULL;
    if (mi_node_inherits(var.values, "factor")) g->values = mi_factor_node(&fac);
    else {
      mi_node *own = mi_node_copy(mi_result_pool(), var.values);
      mi_node_set_attr(mi_result_pool(), own, "names", NULL);
      g->values = own;
    }
    g->label = mi_labels(g->values);
    mi_match_names(g->label, n, g->label, n, &own);
  }
  g->pair = (int *) mi_alloc(most + 1, sizeof(int));
  g->i    = (int *) mi_alloc(most + 1, sizeof(int));
  g->j    = (int *) mi_alloc(most + 1, sizeof(int));
  g->of   = (int *) mi_alloc(most + 1, sizeof(int));
  for (int i = 0, k = 1; i < n; i++) for (int j = i + 1; j < n; j++, k++) {
    if (!all && own[i] != own[j]) continue;
    g->i[g->n_pairs]      = i;
    g->j[g->n_pairs]      = j;
    g->pair[g->n_pairs++] = k;
  }
  if (all) return;
  if (!g->n_pairs) mi_input_error("groups", NULL, "No group has two or more samples.");

  // The groups that have pairs: a factor's levels in order, others by their text.
  int          factor = mi_node_inherits(g->values, "factor"), m = factor ? fac.n_levels : n;
  const char **sorted = (const char **) mi_alloc((size_t) m + 1, sizeof(char *));
  g->level = (const char **) mi_alloc((size_t) m + 1, sizeof(char *));
  memcpy(sorted, factor ? fac.levels : g->label, (size_t) m * sizeof(char *));
  if (!factor) qsort(sorted, (size_t) m, sizeof(char *), mi_cmp_text);
  for (int l = 0; l < m; l++) {
    int used = 0;
    if (l && strcmp(sorted[l], sorted[l - 1]) == 0) continue;
    for (int i = 0; i < n; i++) used += strcmp(sorted[l], g->label[i]) == 0;
    if (used > 1) g->level[g->n_levels++] = sorted[l];
  }
  mi_match_names(g->label, n, g->level, g->n_levels, &at);
  for (int k = 0; k < g->n_pairs; k++) g->of[k] = at[g->i[k]];
}
