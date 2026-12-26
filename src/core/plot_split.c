// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The plots of split results (plot.h): the levels to draw, each one's result and
// samples, and a figure with a panel for each. Ported from mieco's own R code
// (R/split.r, plot_split() in R/plot_panels.r, split_ord_groups() in R/plot_ord.r).

#include "plot.h"
#include "call.h"

//======================================================
// The levels.
//======================================================
// panel_choice() and split_pick(): the levels to draw.
static const int *panels_of (const mi_node *args, const char *const *names, int n, const char *by, int *n_shown, int *of) {
  const mi_node *x = pl_given(args, "panels"), *m = mi_node_get(args, "max_panels");
  int           *at = (int *) mi_alloc((size_t) (x && x->n > (size_t) n ? x->n : (size_t) n) + 1, sizeof(int)), k = 0;
  double         most = 12;
  if (!x) for (; k < n; k++) at[k] = k;
  else {
    int bad = !mi_is_atomic(x) || !x->n || mi_any_missing(x), *hit = NULL;
    const double *num = !bad && mi_is_numeric(x) && !mi_node_attr(x, "class") ? mi_doubles(x) : NULL;
    if (!bad && mi_match_names(mi_labels(x), (int) x->n, names, n, &hit)) {
      bad = !num;
      for (size_t i = 0; num && i < x->n; i++) { bad |= !(num[i] >= 1 && num[i] <= n && num[i] == floor(num[i])); hit[i] = (int) num[i] - 1; }
    }
    if (bad) {
      const char *what = by ? by : "split", *all = "";
      for (int j = 0; j < n && j < 10; j++) all = mi_text("%s%s'%s'", all, j ? ", " : "", names[j]);
      if (n > 10) all = mi_text("%s, and %d more", all, n - 10);
      mi_input_error("panels", NULL, "`panels` must be levels of %s (%s), by name or by number.", mi_name_list(&what, 1), all);
    }
    for (size_t i = 0; i < x->n; i++) {
      int had = 0;
      for (int j = 0; j < k; j++) had |= at[j] == hit[i];
      if (!had) at[k++] = hit[i];
    }
  }
  if (m && (!mi_one_number(m, &most) || most < 1)) mi_input_error("max_panels", NULL, "`max_panels` must be a number of at least 1.");
  *of      = k;
  *n_shown = most < k ? (int) floor(most) : k;
  return at;
}

// panel_union(): the levels of several panels, in the first of `orders` that has
// the most of them.
int pl_union (const mi_node *const *own, int n, const mi_node *orders, const char ***out) {
  mi_names_t all = { NULL, 0, 0 };
  for (int k = 0; k < n; k++) for (size_t j = 0; own[k] && j < own[k]->n; j++) if (own[k]->v.s[j]) mi_names_add(&all, own[k]->v.s[j]);
  const char **s = pl_words(all.n);
  int          m = 0, best = 0;
  const mi_node *order = NULL;
  for (size_t k = 0; orders && orders->type == MI_T_LIST && k < orders->n; k++) {
    const mi_node *o = orders->v.list[k];
    int known = 0;
    for (int j = 0; o->type == MI_T_STRING && j < all.n; j++) for (size_t i = 0; i < o->n; i++) if (o->v.s[i] && strcmp(o->v.s[i], all.s[j]) == 0) { known++; break; }
    if (known > best) { best = known; order = o; }
  }
  for (size_t i = 0; order && i < order->n; i++) if (order->v.s[i] && mi_names_find(&all, order->v.s[i]) >= 0) s[m++] = order->v.s[i];
  for (int j = 0; j < all.n; j++) {
    int had = 0;
    for (int i = 0; i < m; i++) had |= strcmp(s[i], all.s[j]) == 0;
    if (!had) s[m++] = all.s[j];
  }
  *out = s;
  return m;
}

const char *pl_adjust_name (const char *m) {   // p_adjust_name()
  static const char *const NAMES[][2] = { { "holm", "Holm's method" }, { "hochberg", "Hochberg's method" }, { "hommel", "Hommel's method" },
    { "bonferroni", "Bonferroni" }, { "BH", "Benjamini-Hochberg" }, { "fdr", "Benjamini-Hochberg" }, { "BY", "Benjamini-Yekutieli" } };
  for (int k = 0; k < 7; k++) if (strcmp(NAMES[k][0], m) == 0) return NAMES[k][1];
  return m;
}

void pl_split_read (const mi_node *x, const mi_node *args, pl_split_t *s) {
  static const char *const LOST = "`x` has lost its `split` attribute: use the result as returned.";
  memset(s, 0, sizeof(*s));
  s->info = pl_attr(x, "split");
  s->fits = pl_attr(x, "fits");
  const mi_node *lev = s->info ? mi_node_get(s->info, "levels") : NULL;
  if (!lev || lev->type != MI_T_LIST || !lev->n || !s->fits) mi_input_error("x", NULL, "%s", LOST);
  const mi_node *tested = mi_node_get(lev, "tested"), *smp = mi_node_get(s->info, "samples");
  const mi_node *by = pl_given(s->info, "by"), *adjust = pl_given(s->info, "p_adjust"), *scope = pl_given(s->info, "adjust");
  int            n = (int) lev->v.list[0]->n, n_tested = 0;
  if (!tested || tested->type != MI_T_LOGICAL || (int) tested->n != n || !smp) mi_input_error("x", NULL, "%s", LOST);
  const mi_node *sn = mi_node_attr(smp, "names");
  s->n         = n;
  s->all       = (int) smp->n;
  s->tested    = tested->v.i;
  s->reason    = mi_node_get(lev, "reason");
  s->size      = mi_node_get(lev, "n_samples");
  s->sample_of = mi_labels(smp);
  s->labels    = sn && sn->type == MI_T_STRING ? sn->v.s : NULL;

  fig_levels_t *lv = &s->lv;
  lv->n        = n;
  lv->name     = mi_labels(lev->v.list[0]);
  lv->by       = by && by->type == MI_T_STRING ? by->v.s[0] : NULL;
  lv->untested = adjust ? "Not tested" : "No result";
  lv->shown    = panels_of(args, lv->name, n, lv->by, &lv->n_shown, &lv->of);
  s->shown     = (char *) mi_alloc((size_t) n + 1, 1);
  memset(s->shown, 0, (size_t) n + 1);
  for (int k = 0; k < lv->n_shown; k++) s->shown[lv->shown[k]] = 1;
  for (int k = 0; k < n; k++) n_tested += s->tested[k] == 1;
  if (adjust && adjust->type == MI_T_STRING && adjust->v.s[0]) {   // split_adjust_text()
    const char *m = adjust->v.s[0];
    if (strcmp(m, "none") == 0) lv->p_note = "p-values not adjusted";
    else if (pl_given(s->info, "own") && (pl_is(x, "mantel_correlogram") || pl_is(x, "phylo_signal")))
      lv->p_note = mi_text("p-values adjusted progressively, by %s within each level", pl_adjust_name(m));
    else if (scope && scope->type == MI_T_STRING && scope->v.s[0] && strcmp(scope->v.s[0], "level") == 0)
      lv->p_note = mi_text("p-values adjusted by %s within each level", pl_adjust_name(m));
    else lv->p_note = mi_text("p-values adjusted by %s over the %s%s", pl_adjust_name(m), n_tested != 1 ? mi_text("%d levels", n_tested) : "level", n_tested < n ? " tested" : "");
  }
}

// The user's `shared_axes`, or else `dflt`.
void pl_shared_axes (const mi_node *args, const char *dflt, fig_levels_t *lv) {
  const mi_node *x = pl_given(args, "shared_axes");
  const char    *s = !x ? dflt : x->type == MI_T_STRING && x->n == 1 ? x->v.s[0] : NULL;
  if (!pl_among(s, "both x y none")) mi_input_error("shared_axes", NULL, "`shared_axes` must be 'both', 'x', 'y' or 'none'.");
  lv->share_x = strcmp(s, "both") == 0 || strcmp(s, "x") == 0;
  lv->share_y = strcmp(s, "both") == 0 || strcmp(s, "y") == 0;
}

const mi_node *pl_split_own (const pl_split_t *s, int level) {
  const mi_node *fit = s->tested[level] == 1 ? mi_node_get(s->fits, s->lv.name[level]) : NULL;
  return fit && fit->type != MI_T_NULL ? fit : NULL;
}

const char *pl_split_why (const pl_split_t *s, int level) {
  return mi_text("%s: %s", s->lv.untested, s->reason && s->reason->type == MI_T_STRING && s->reason->v.s[level] ? s->reason->v.s[level] : "");
}

const char *pl_split_title (const char *title, const pl_split_t *s) {
  return s->lv.by ? mi_text("%s, Split by %s", title, s->lv.by) : mi_text("%s, Split", title);
}

int *pl_split_rows (const pl_split_t *s, int level, const char *const *own, int n) {
  int *rows = NULL;
  if (s->labels && own) (void) mi_match_names(own, n, s->labels, s->all, &rows);
  else {
    rows = (int *) mi_alloc((size_t) n + 1, sizeof(int));
    for (int i = 0; i < n; i++) rows[i] = -1;
    for (int i = 0, j = 0; i < s->all && j < n; i++) if (s->sample_of[i] && strcmp(s->sample_of[i], s->lv.name[level]) == 0) rows[j++] = i;
  }
  return rows;
}

void pl_split_groups (const pl_split_t *s, const mi_node *groups, const mi_node *data, pl_groups_t *g) {
  mi_formula_err_t err = { 0 }, two = { 0 };
  int              all = s->all, m = 0;
  if (!pl_groups(NULL, s->labels, all, groups, data, g, &err)) return;
  pl_groups_t  part;
  int         *kept = (int *) mi_alloc((size_t) all + 1, sizeof(int));
  const char **some = pl_words(all);
  for (int i = 0; i < all; i++) if (s->sample_of[i]) { if (s->labels) some[m] = s->labels[i]; kept[m++] = i; }
  if (m == all || pl_groups(NULL, s->labels ? some : NULL, m, groups, data, &part, &two)) mi_formula_raise(&err);
  *g   = part;
  g->n = all;
  double *v = part.values ? pl_doubles((size_t) all) : NULL;
  int    *c = part.code ? (int *) mi_alloc((size_t) all + 1, sizeof(int)) : NULL;
  for (int i = 0; i < all; i++) { if (v) v[i] = MI_NA_REAL; if (c) c[i] = 0; }
  for (int j = 0; j < m; j++) { if (v) v[kept[j]] = part.values[j]; if (c) c[kept[j]] = part.code[j]; }
  g->values = v;
  g->code   = c;
}


//======================================================
// A level's result with the p-values that the split
// result has for it (split_fit()): those of its tables'
// columns that the levels' adjustment made.
//======================================================
static const mi_node *with_adjusted (const mi_node *own, const mi_node *all, const char *level, int decided, int rejects) {
  if (!own || !all || !mi_node_inherits(own, "data.frame") || !mi_node_inherits(all, "data.frame") || !all->n) return own;
  const mi_node *names = mi_node_attr(all, "names");
  int           *at, n = pl_height(own), m = pl_rows(all, names->v.s[0], level, &at);
  mi_node       *out   = NULL;
  if (m < n) return own;
  for (size_t k = 1; k < all->n; k++) {
    const char *nm  = names->v.s[k];
    size_t      len = strlen(nm);
    int         yes = (len >= 10 && strcmp(nm + len - 10, "p_adjusted") == 0) || strcmp(nm, "p_adjusted_perm") == 0 || (strcmp(nm, "phi_reject") == 0) ||
                      (strcmp(nm, "reject") == 0 && rejects && pl_column(own, "reject")) ||
                      (decided && pl_among(nm, "reject reject_robust passed_ss q_abundance q_prevalence reject_abundance reject_prevalence") && (strcmp(nm, "reject") != 0 || pl_column(own, "reject")));
    if (!yes) continue;
    if (!out) {   // (A copy whose columns can be other ones.)
      out  = mi_node_new(mi_result_pool(), own->type, own->n);
      memcpy(out->v.list, own->v.list, own->n * sizeof(mi_node *));
      for (int j = 0; j < own->n_attr; j++) mi_node_set_attr(mi_result_pool(), out, own->attr_name[j], own->attr[j]);
      mi_set(out, "names", mi_node_copy(mi_result_pool(), mi_node_attr(own, "names")));
    }
    mi_df_add(out, nm, mi_take(all->v.list[k], at, n));
  }
  return out ? out : own;
}

const mi_node *pl_split_fit (const mi_node *x, const pl_split_t *s, int level) {
  static const char *const PARTS[] = { "pairwise", "constraints", "tests", "comparisons" };
  const mi_node *fit = pl_split_own(s, level), *fn = mi_node_get(s->info, "fn");
  if (!fit) return NULL;
  const char    *name = s->lv.name[level], *of = fn && fn->type == MI_T_STRING && fn->n ? fn->v.s[0] : "";
  int            decided = pl_among(of, "maaslin3 ancombc ancombc2 dirmult_ttest"), rejects = !pl_among(of, "fastancom lefse");
  const mi_node *out = with_adjusted(fit, x, name, decided, rejects);
  if (fit->type == MI_T_LIST && !mi_node_inherits(fit, "data.frame") && (pl_is(x, "test") || pl_is(x, "coinertia"))) {   // (Of tests, one p-value each.)
    int           *at;
    const mi_node *p = pl_column(x, "p_adjusted"), *names = mi_node_attr(x, "names"), *own = pl_column(fit, "kernels"), *all = pl_attr(x, "kernels");
    if (p && names && pl_rows(x, names->v.s[0], name, &at) > 0) out = pl_with(out, "p_adjusted", mi_take(p, at, 1));
    if (own && all) out = pl_with(out, "kernels", with_adjusted(own, all, name, decided, rejects));
    return out;
  }
  for (int k = 0; k < 4; k++) {
    const mi_node *all = pl_attr(x, PARTS[k]), *own = pl_attr(fit, PARTS[k]), *with = all && own ? with_adjusted(own, all, name, decided, rejects) : own;
    if (with == own) continue;
    mi_node *copy = (mi_node *) out;
    if (out == fit) {
      copy = mi_node_new(mi_result_pool(), fit->type, fit->n);
      if (fit->n) copy->v = fit->v;
      for (int j = 0; j < fit->n_attr; j++) mi_node_set_attr(mi_result_pool(), copy, fit->attr_name[j], fit->attr[j]);
      out = copy;
    }
    mi_set(copy, PARTS[k], (mi_node *) with);
  }
  return out;
}


//======================================================
// What every panel has.
//======================================================
static const char *const *of_all (mi_node *all, mi_node **own, const char *const *lev, int n, int *m) {
  *own = mi_strings(lev, n);
  *m   = all ? (int) all->n : n;
  return all ? all->v.s : lev;
}
const char *const *pl_keys (pl_ctx_t *k, const char *const *lev, int n, int *m)   { return of_all(k->keys,   &k->own_keys,   lev, n, m); }
const char *const *pl_places (pl_ctx_t *k, const char *const *lev, int n, int *m) { return of_all(k->places, &k->own_places, lev, n, m); }

double pl_least (pl_ctx_t *k, double v) {
  if (!k->one) return v;
  k->own_least = v;
  return fmin(v, k->least);
}


//======================================================
// The figure.
//======================================================
typedef struct { fig_chart_t *c; const mi_node **fit; const pl_groups_t *groups; pl_ctx_t *k; pl_make_t make; } levels_t;
static void draw_level (fig_t *f, int level, const fig_args_t *a, void *ctx) {
  const levels_t *s = (const levels_t *) ctx;
  if (!f->facet || !f->facet->plain || !s->k->one) { fig_chart_draw(f, &s->c[level], a); return; }
  // Only one of them has room, and is drawn as a plot of its own.
  pl_ctx_t    k = *s->k;
  fig_chart_t c;
  k.one    = 0;
  k.groups = s->groups ? &s->groups[level] : NULL;
  fig_chart_new(&c);
  s->make(s->fit[level], &k, &c);
  fig_chart_draw(f, &c, a);
}

// split_group_args(): the groups of the samples of each level, one colour for each
// in every panel; numbers are groups too.
static pl_groups_t *group_levels (const mi_node *x, const pl_split_t *s, const mi_node *args, const int *ok) {
  const mi_node *groups = pl_given(args, "groups"), *data = pl_given(args, "data");
  int            who = pl_is(x, "rarefaction_curve") ? 1 : pl_is(x, "cohesion") ? 2 : pl_is(x, "beta_partition") ? 3 : 0;
  if (!groups || !who) return NULL;
  pl_groups_t  g, *out = (pl_groups_t *) mi_alloc((size_t) s->n, sizeof(pl_groups_t));
  int        **rows  = (int **) mi_alloc((size_t) s->n, sizeof(int *)), *drawn = (int *) mi_alloc((size_t) s->all + 1, sizeof(int)), m = 0;
  memset(out, 0, (size_t) s->n * sizeof(pl_groups_t));
  pl_split_groups(s, groups, data, &g);
  for (int k = 0; k < s->n; k++) if (ok[k]) {
    const mi_node *fit = pl_split_own(s, k), *ids = NULL;
    if (who == 1) { const mi_node *t = pl_attr(fit, "totals"); ids = t ? mi_node_attr(t, "names") : NULL; out[k].n = t ? (int) t->n : 0; }
    if (who == 2) { ids = pl_column(fit, "sample"); out[k].n = ids ? (int) ids->n : 0; }
    if (who == 3) { ids = pl_attr(fit->v.list[2], "Labels"); out[k].n = (int) pl_number(fit->v.list[2], "Size"); }
    rows[k] = pl_split_rows(s, k, ids ? mi_labels(ids) : NULL, out[k].n);
    for (int i = 0; i < out[k].n; i++) if (m < s->all) drawn[m++] = rows[k][i];
  }
  if (g.values) {   // (Those of the samples that are drawn.)
    double *v = pl_doubles((size_t) s->all);
    const char *title = g.title;
    for (int i = 0; i < s->all; i++) v[i] = MI_NA_REAL;
    for (int j = 0; j < m; j++) if (drawn[j] >= 0) v[drawn[j]] = g.values[drawn[j]];
    g.values = v;
    pl_as_categories(&g);
    g.title = title;
  }
  pl_used(&g, drawn, m);
  for (int k = 0; k < s->n; k++) if (ok[k]) {
    int n = out[k].n;
    out[k]      = g;
    out[k].n    = n;
    out[k].code = (int *) mi_alloc((size_t) n + 1, sizeof(int));
    for (int i = 0; i < n; i++) out[k].code[i] = rows[k][i] >= 0 ? g.code[rows[k][i]] : 0;
  }
  return out;
}

mi_node *pl_plain (const fig_chart_t *c, const fig_args_t *a, fig_dev_t *d, const char *title, const char *p_note, const char *note) {
  fig_t       f;
  fig_facet_t facet;
  memset(&facet, 0, sizeof(facet));
  facet.plain  = 1;
  facet.title  = title;
  facet.p_note = p_note;
  facet.note   = note;
  fig_open(d, 0);
  fig_new(&f, d, d->width, d->height, d->cex);
  f.facet = f.seen = &facet;
  fig_chart_draw(&f, c, a);
  double   cell[4] = { 0, 0, d->width, d->height };
  mi_node *panel   = fig_panel(&f, "", cell);
  return fig_figure(d, f.title, &panel, 1, NULL);
}

const char *pl_merged_note (const mi_node *x, const mi_node *args, pl_split_t *s, int most) {
  if (most > 0 && !mi_node_get(args, "max_panels")) {
    mi_node *more = mi_node_new(mi_result_pool(), MI_T_LIST, (args ? args->n : 0) + 1);
    const mi_node *names = args ? mi_node_attr(args, "names") : NULL;
    for (size_t k = 0; args && k < args->n; k++) mi_node_set(mi_result_pool(), more, k, names->v.s[k], args->v.list[k]);
    mi_node_set(mi_result_pool(), more, more->n - 1, "max_panels", mi_dbl(most));
    args = more;
  }
  pl_split_read(x, args, s);
  const char **bad = pl_words(s->n), **all = pl_words(s->n), *notes[2];
  int          m = 0, n = s->lv.n_shown;
  for (int k = 0; k < n; k++) { all[k] = s->lv.name[s->lv.shown[k]]; if (s->tested[s->lv.shown[k]] != 1) bad[m++] = all[k]; }
  if (m == n) mi_input_error("panels", NULL, "None of these levels has a result to plot: %s.", mi_name_list(all, n));
  notes[0] = m ? mi_text("%s: %s", s->lv.untested, mi_name_list(bad, m)) : NULL;
  notes[1] = n < s->lv.of ? mi_text("the first %d of %d levels of %s", n, s->lv.of, s->lv.by ? s->lv.by : "split") : NULL;
  return pl_join(notes, 2);
}

mi_node *pl_figure (const mi_node *x, const char *kind, const char *type, const mi_node *args, const mi_node *device, pl_make_t make) {

  fig_dev_t  d;
  fig_args_t a;
  pl_ctx_t   k;
  fig_device(device, &d);
  fig_args_read(args, &d, &a);
  memset(&k, 0, sizeof(k));
  k.args  = args;
  k.a     = &a;
  k.d     = &d;
  k.type  = type;
  k.kind  = kind;
  k.least = k.own_least = INFINITY;
  if (!(pl_attr(x, "split") && pl_attr(x, "fits"))) {
    fig_chart_t c;
    fig_chart_new(&c);
    make(x, &k, &c);
    return fig_chart_figure(&c, &a, &d);
  }

  pl_split_t s;
  pl_split_read(x, args, &s);
  fig_levels_t   *lv   = &s.lv;
  int             free = pl_is(x, "envfit") || pl_is(x, "ord_surface"), n = s.n, *ok = (int *) mi_alloc((size_t) n, sizeof(int));
  const char    **why  = pl_words(n);
  const mi_node **fit  = (const mi_node **) mi_alloc((size_t) n, sizeof(mi_node *)), **keys = (const mi_node **) mi_alloc(2 * (size_t) n, sizeof(mi_node *)), **places = keys + n;
  fig_chart_t    *c    = (fig_chart_t *) mi_alloc((size_t) n, sizeof(fig_chart_t));
  pl_shared_axes(args, free ? "none" : pl_is(x, "power") ? "y" : strcmp(type, "null") == 0 ? "x" : strcmp(kind, "composition") == 0 ? "y" : "both", lv);
  lv->note = free ? "each panel is an ordination of its own, whose axes have an arbitrary direction" : NULL;
  for (int l = 0; l < n; l++) {
    fit[l] = s.shown[l] ? pl_split_fit(x, &s, l) : NULL;
    ok[l]  = fit[l] != NULL;
    why[l] = pl_split_why(&s, l);
    keys[l] = places[l] = NULL;
    const mi_node *plots = fit[l] ? mi_node_get(mi_node_attr(fit[l], ".mieco"), "plots") : NULL;
    if (plots && plots->type == MI_T_STRING && pl_find(plots->v.s, (int) plots->n, type) < 0) { ok[l] = 0; why[l] = "It has nothing to draw here."; }
  }
  const pl_groups_t *groups = group_levels(x, &s, args, ok);
  int model = pl_is(x, "da") && pl_column(x, "covariate");
  if (model || strcmp(kind, "neutral_model") == 0) {
    const char **skip = pl_words(n);
    k.covariate = (model ? pl_split_covariate : pl_split_group)(x, &s, args, skip);
    for (int l = 0; l < n; l++) if (ok[l] && skip[l]) { ok[l] = 0; why[l] = skip[l]; }
  }

  k.in_panel = 1;
  k.alone    = lv->n_shown == 1 && ok[lv->shown[0]];
  k.several  = lv->n_shown > 1;
  k.one      = !k.alone;
  // Once to see what each level has; and again when what all have matters.
  for (int pass = 0; pass < 2; pass++) {
    double least = INFINITY;
    for (int l = 0; l < n; l++) if (ok[l]) {
      k.own_keys = k.own_places = NULL;
      k.own_least = INFINITY;
      k.skip      = NULL;
      k.n_samples = s.size ? mi_int_of(s.size, (size_t) l) : NAN;
      k.groups    = groups ? &groups[l] : NULL;
      fig_chart_new(&c[l]);
      make(fit[l], &k, &c[l]);
      if (k.skip) { ok[l] = 0; why[l] = k.skip; continue; }
      keys[l]   = k.own_keys;
      places[l] = k.own_places;
      least     = fmin(least, k.own_least);
    }
    if (pass || k.alone) break;
    const mi_node *orders = mi_node_get(s.info, "orders");
    const char   **all;
    int            again = least < INFINITY, m;
    k.least = least;
    if ((m = pl_union(keys, n, orders, &all)) > 0)                  { k.keys = mi_strings(all, m); again = 1; }
    if (lv->share_x && (m = pl_union(places, n, orders, &all)) > 0) { k.places = mi_strings(all, m); again = 1; }
    if (!again) break;
  }
  lv->ok  = ok;
  lv->why = why;
  levels_t drawn = { c, fit, groups, &k, make };
  return fig_panels(&d, &a, lv, draw_level, &drawn);
}
