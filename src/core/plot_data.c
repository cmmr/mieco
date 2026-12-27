// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What the plots read of a result and of the user's arguments (plot.h). Ported
// from mieco's own R code (R/plot.r, plot_ord.r, plot_tables.r).

#include "plot.h"
#include "ord.h"
#include "call.h"

double *pl_doubles (size_t n) { return (double *) mi_alloc(n ? n : 1, sizeof(double)); }
const char **pl_words (int n) {   // (All NULL.)
  const char **s = (const char **) mi_alloc((size_t) (n > 0 ? n : 1), sizeof(char *));
  for (int k = 0; k < n; k++) s[k] = NULL;
  return s;
}

const mi_node *pl_attr (const mi_node *x, const char *name) {
  const mi_node *a = mi_node_attr(x, name);
  return a && a->type != MI_T_NULL ? a : NULL;
}
const char *pl_text (const mi_node *x, const char *name) {
  const mi_node *a = pl_attr(x, name);
  return a && a->type == MI_T_STRING && a->n == 1 ? a->v.s[0] : NULL;
}
double pl_number (const mi_node *x, const char *name) {
  const mi_node *a = pl_attr(x, name);
  const double  *v = a && a->n ? mi_doubles(a) : NULL;
  return v ? v[0] : NAN;
}
int pl_true (const mi_node *x, const char *name) {
  const mi_node *a = pl_attr(x, name);
  return a && a->type == MI_T_LOGICAL && a->n == 1 && a->v.i[0] == 1;
}

// A matrix of numbers among the attributes: its size, and row names or NULL.
int pl_matrix (const mi_node *a, pl_matrix_t *m) {
  memset(m, 0, sizeof(*m));
  const mi_node *dim = a ? mi_node_attr(a, "dim") : NULL, *dn = a ? mi_node_attr(a, "dimnames") : NULL;
  if (!dim || dim->n != 2 || !mi_is_numeric(a)) return 0;
  m->n = mi_int_of(dim, 0);
  m->p = mi_int_of(dim, 1);
  m->x = mi_doubles(a);
  if (dn && dn->type == MI_T_LIST && dn->n == 2 && dn->v.list[0]->type == MI_T_STRING) m->rows = dn->v.list[0]->v.s;
  return 1;
}


//======================================================
// The user's arguments.
//======================================================
const mi_node *pl_given (const mi_node *args, const char *name) {
  const mi_node *x = mi_node_get(args, name);
  return x && x->type != MI_T_NULL ? x : NULL;
}
int pl_flag (const mi_node *x) { return x && x->type == MI_T_LOGICAL && x->n == 1 && x->v.i[0] != MI_NA_INT ? x->v.i[0] : -1; }

int pl_flag_arg (const mi_node *args, const char *name, int dflt) {
  const mi_node *x = mi_node_get(args, name);
  if (!x) return dflt;
  if (pl_flag(x) < 0) mi_input_error(name, NULL, "`%s` must be TRUE or FALSE.", name);
  return pl_flag(x);
}

int pl_legend_arg (const mi_node *x) {
  static const char *const INSIDE[] = { "right", "left", "topleft", "top", "topright", "center", "bottom", "bottomright", "bottomleft" };
  if (!x) return 1;
  if (x->type == MI_T_NULL || pl_flag(x) == 0 || (x->type == MI_T_LOGICAL && x->n == 1 && x->v.i[0] == MI_NA_INT)) return 0;
  const char *s = x->type == MI_T_STRING && x->n == 1 ? x->v.s[0] : NULL;
  for (int k = 0; s && k < 9; k++) if (strcmp(s, INSIDE[k]) == 0) return k < 6 ? 1 : 2;
  mi_input_error("legend", NULL, "`legend` must be \"right\", \"bottom\", or NULL for none.");
}

//======================================================
// Columns of a data frame.
//======================================================
int pl_among (const char *s, const char *words) {
  size_t n = s ? strlen(s) : 0;
  for (const char *w = words; n && w && (w = strstr(w, s)) != NULL; w += n)
    if ((w == words || w[-1] == ' ') && (w[n] == ' ' || !w[n])) return 1;
  return 0;
}

int pl_is (const mi_node *x, const char *kind) {
  const mi_node *k = mi_node_get(mi_node_attr(x, ".mieco"), "kind");
  for (size_t i = 0; k && k->type == MI_T_STRING && i < k->n; i++) if (k->v.s[i] && strcmp(k->v.s[i], kind) == 0) return 1;
  return 0;
}

const char *pl_title (const mi_node *x, const char *dflt) {
  const char *own = mi_own_title(x);
  return own ? own : dflt;
}

const char *const *pl_columns (const mi_node *a) {
  const mi_node *dn = a ? mi_node_attr(a, "dimnames") : NULL;
  return dn && dn->type == MI_T_LIST && dn->n == 2 && dn->v.list[1]->type == MI_T_STRING ? dn->v.list[1]->v.s : NULL;
}

const mi_node *pl_column (const mi_node *df, const char *name) {
  const mi_node *c = df && df->type == MI_T_LIST ? mi_node_get(df, name) : NULL;
  return c && c->type != MI_T_NULL ? c : NULL;
}

mi_node *pl_with (const mi_node *x, const char *name, const mi_node *value) {
  const mi_node *nm  = mi_node_attr(x, "names");
  int            at  = nm && nm->type == MI_T_STRING ? pl_find(nm->v.s, (int) nm->n, name) : -1;
  size_t         n   = x->n + (at < 0);
  mi_node       *out = mi_node_new(mi_result_pool(), MI_T_LIST, n);
  const char   **s   = pl_words((int) n);
  for (size_t k = 0; k < x->n; k++) { out->v.list[k] = x->v.list[k]; s[k] = nm ? nm->v.s[k] : ""; }
  out->v.list[at < 0 ? x->n : (size_t) at] = (mi_node *) value;
  if (at < 0) s[x->n] = name;
  for (int j = 0; j < x->n_attr; j++) if (strcmp(x->attr_name[j], "names") != 0) mi_node_set_attr(mi_result_pool(), out, x->attr_name[j], x->attr[j]);
  mi_set(out, "names", mi_strings(s, (int) n));
  return out;
}

int pl_height (const mi_node *df) { return df && df->type == MI_T_LIST && df->n ? (int) df->v.list[0]->n : 0; }

const mi_node *pl_need (const mi_node *v, const char *name, int kind) {
  if (!v || !v->n || (kind == 1 && !mi_is_numeric(v)) || (kind == 2 && v->type != MI_T_LIST))
    mi_input_error("x", NULL, "`x` has lost its `%s`, which its plot needs: plot the result as returned.", name);
  return v;
}

// A column that a plot can't do without.
static const mi_node *needed (const mi_node *df, const char *name) {
  const mi_node *c = pl_column(df, name);
  if (!c) mi_input_error("x", NULL, "`x` has lost its column `%s`, which its plot needs: plot the result as returned.", name);
  return c;
}

double *pl_maybe (const mi_node *df, const char *name, const int *at, int n) {
  const mi_node *c = pl_column(df, name);
  if (!c || c->type == MI_T_STRING || c->type == MI_T_LIST) return NULL;
  const double *v   = c->type == MI_T_LOGICAL ? NULL : mi_doubles(c);
  double       *out = pl_doubles((size_t) n);
  for (int k = 0; k < n; k++) {
    size_t i = (size_t) (at ? at[k] : k);
    out[k] = i >= c->n ? MI_NA_REAL : v ? v[i] : c->v.i[i] == MI_NA_INT ? MI_NA_REAL : c->v.i[i];
  }
  return out;
}

double *pl_numbers (const mi_node *df, const char *name, const int *at, int n) {
  double *out = pl_maybe(df, name, at, n);
  if (!out) {
    (void) needed(df, name);
    mi_input_error("x", NULL, "`x` has a column `%s` that is not of numbers: plot the result as returned.", name);
  }
  return out;
}

const char **pl_strings (const mi_node *df, const char *name, const int *at, int n) {
  const mi_node *c = needed(df, name);
  const char   **s = mi_labels(c), **out = pl_words(n);
  for (int k = 0; k < n; k++) { size_t i = (size_t) (at ? at[k] : k); if (i < c->n) out[k] = s[i]; }
  return out;
}

int *pl_flags (const mi_node *df, const char *name, const int *at, int n) {
  const mi_node *c   = needed(df, name);
  int           *out = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  for (int k = 0; k < n; k++) {
    size_t i = (size_t) (at ? at[k] : k);
    out[k] = c->type != MI_T_LOGICAL || i >= c->n || c->v.i[i] == MI_NA_INT ? -1 : c->v.i[i];
  }
  return out;
}

int pl_rows (const mi_node *df, const char *name, const char *value, int **at) {
  const mi_node *c = pl_column(df, name);
  int            n = c ? (int) c->n : 0, m = 0;
  const char   **s = c ? mi_labels(c) : NULL;
  *at = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  for (int k = 0; k < n; k++) if (s[k] && strcmp(s[k], value) == 0) (*at)[m++] = k;
  return m;
}

int pl_find (const char *const *s, int n, const char *what) {
  for (int k = 0; what && k < n; k++) if (s[k] && strcmp(s[k], what) == 0) return k;
  return -1;
}

static int cmp_at (const void *a, const void *b) {
  const double *x = *(const double *const *) a, *y = *(const double *const *) b;
  int nx = mi_isnan(*x), ny = mi_isnan(*y);
  if (nx || ny) return nx != ny ? nx - ny : (x > y) - (x < y);
  return *x != *y ? (*x > *y) - (*x < *y) : (x > y) - (x < y);
}
// The places of v in ascending order, ties as they come, missing ones last.
int *pl_order (const double *v, int n) {
  const double **p = (const double **) mi_alloc((size_t) n + 1, sizeof(double *));
  int           *at = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  for (int k = 0; k < n; k++) p[k] = v + k;
  qsort(p, (size_t) n, sizeof(p[0]), cmp_at);
  for (int k = 0; k < n; k++) at[k] = (int) (p[k] - v);
  return at;
}

int pl_unique (const char *const *s, int n, const char ***out) {
  int        *first, m = 0;
  const char **u = pl_words(n);
  (void) mi_match_names(s, n, s, n, &first);
  for (int k = 0; k < n; k++) if (s[k] && first[k] == k) u[m++] = s[k];
  *out = u;
  return m;
}


//======================================================
// More of the user's arguments.
//======================================================
double pl_count_arg (const mi_node *args, const char *name, double dflt) {
  const mi_node *x = mi_node_get(args, name);
  double         v;
  if (!x) return dflt;
  if (pl_flag(x) >= 0) return pl_flag(x) ? INFINITY : 0;
  if (!mi_one_number(x, &v) || v < 0) mi_input_error(name, NULL, "`%s` must be a number of at least 0, Inf, TRUE or FALSE.", name);
  return floor(v);
}

double pl_limit_arg (const mi_node *args, const char *name, double lo, double hi, double dflt) {
  const mi_node *x = mi_node_get(args, name);
  double         v;
  if (!x) return dflt;
  if (!mi_one_number(x, &v) || !(v >= lo) || !(v <= hi))
    mi_input_error(name, NULL, mi_isfinite(hi) ? "`%s` must be a single number from %s to %s." : "`%s` must be a single number at least %s.", name, mi_as_character(lo), mi_as_character(hi));
  return v;
}

double pl_conf_arg (const mi_node *args, double dflt) {
  const mi_node *x = mi_node_get(args, "conf_level");
  double         v;
  if (!x) return dflt;
  if (!mi_one_number(x, &v) || !(v > 0 && v < 1)) mi_input_error("conf_level", NULL, "`conf_level` must be a single number strictly between 0 and 1.");
  return v;
}

const char *pl_choice_arg (const mi_node *args, const char *name, const char *choices, const char *dflt) {
  const mi_node *x = mi_node_get(args, name);
  const char    *all = "", *hit = NULL;
  int            hits = 0;
  if (!x) return dflt;
  const char *s = x->type == MI_T_STRING && x->n == 1 ? x->v.s[0] : NULL;
  for (int k = 0; mi_word(choices, k); k++) {
    const char *w = mi_word(choices, k);
    all = mi_text("%s%s\"%s\"", all, k ? ", " : "", w);
    if (s && *s && mi_starts(s, w)) {
      if (strlen(s) == strlen(w)) return w;
      hit = w;
      hits++;
    }
  }
  if (hits == 1) return hit;
  mi_input_error(name, NULL, "`%s` must be one of %s.", name, all);
}

int pl_which_arg (const mi_node *x, const char *const *names, int n, const char *arg, const char *words) {
  double v;
  int    at = -1;
  if (x->n == 1 && x->type == MI_T_STRING) at = pl_find(names, n, x->v.s[0]);
  else if (x->n == 1 && mi_one_number(x, &v) && v == floor(v) && v >= 1 && v <= n) at = (int) v - 1;
  else if (x->n == 1 && mi_node_inherits(x, "factor")) at = pl_find(names, n, mi_labels(x)[0]);
  if (at < 0) mi_input_error(arg, NULL, "%s", words);
  return at;
}


//======================================================
// The plots' words.
//======================================================
const char *pl_plural (int n, const char *word) { return mi_text("%d %s%s", n, word, n == 1 ? "" : "s"); }

const char *pl_capital (const char *s) {
  if (!fig_has_text(s) || s[0] < 'a' || s[0] > 'z') return s;
  return mi_text("%c%s", s[0] - 'a' + 'A', s + 1);
}

const char *pl_join (const char *const *parts, int n) {
  const char *out = NULL;
  for (int k = 0; k < n; k++) if (parts[k]) out = out ? mi_text("%s; %s", out, parts[k]) : parts[k];
  return out;
}

const char *pl_term (const char *s) {
  mi_text_t t = { NULL, 0, 0 };
  for (size_t k = 0; s && s[k]; k++) {
    const char *end = s[k] == '`' && (k == 0 || s[k - 1] == ':') ? strchr(s + k + 1, '`') : NULL;
    if (end && end > s + k + 1 && end[1] && end[1] != '`' && end[1] != ':') {
      mi_text_add(&t, s + k + 1, (size_t) (end - (s + k + 1)));
      mi_text_adds(&t, " = ");
      k = (size_t) (end - s);
    }
    else if (s[k] != '`') mi_text_add(&t, s + k, 1);
  }
  return mi_text_end(&t);
}

const char *pl_pct (double level) { return mi_isnan(level) ? "" : mi_text("%s%%", mi_format_to(100 * level, 6)); }

const char *pl_varpart_how (const mi_node *x) {   // varpart_how()
  const char *m = pl_text(x, "method"), *norm = pl_text(x, "norm");
  if (m && strcmp(m, "rda") == 0) return norm && strcmp(norm, "none") != 0 ? mi_text("RDA (%s)", norm) : "RDA";
  return m && strcmp(m, "cca") == 0 ? "CCA" : "db-RDA";
}

const char *pl_sign_color (double v) {
  static const char *const SCALE = "bluered";
  return fig_gradient(&SCALE, 1, 11)[v > 0 ? 9 : 1];
}

const char *pl_num (double v, int digits) {
  return mi_isnan(v) ? "NA" : mi_isfinite(v) ? mi_text("%.*g", digits, v) : v > 0 ? "Inf" : "-Inf";
}


//======================================================
// The samples' groups (draw_groups()).
//======================================================

void pl_used (pl_groups_t *g, const int *rows, int n) {
  if (g->code) {
    g->used = (char *) mi_alloc((size_t) g->n_levels + 1, 1);
    memset(g->used, 0, (size_t) g->n_levels + 1);
  }
  g->lo = INFINITY;
  g->hi = -INFINITY;
  for (int k = 0; k < n; k++) {
    int i = rows ? rows[k] : k;
    if (i < 0) continue;
    if (g->code) g->used[g->code[i]] = 1;
    else if (g->values && mi_isfinite(g->values[i])) { g->lo = fmin(g->lo, g->values[i]); g->hi = fmax(g->hi, g->values[i]); }
  }
}

void pl_categories (const mi_node *v, const char *what, pl_groups_t *g) {
  int missing = 0;
  g->n    = (int) v->n;
  g->code = (int *) mi_alloc(v->n + 1, sizeof(int));
  if (mi_node_inherits(v, "factor")) {   // (It keeps its unused levels, for their colours.)
    const mi_node *lev = mi_node_attr(v, "levels");
    g->n_levels = lev ? (int) lev->n : 0;
    g->levels   = pl_words(g->n_levels + 1);
    for (int k = 0; k < g->n_levels; k++) g->levels[k] = lev->v.s[k];
    for (int i = 0; i < g->n; i++) g->code[i] = v->v.i[i] == MI_NA_INT ? -1 : v->v.i[i] - 1;
  }
  else {
    mi_factor_t f;
    mi_factor_read(v, what, &f);
    g->n_levels = f.n_levels;
    g->levels   = pl_words(g->n_levels + 1);
    for (int k = 0; k < g->n_levels; k++) g->levels[k] = f.levels[k];
    for (int i = 0; i < g->n; i++) g->code[i] = f.code[i];
  }
  int na = g->n_levels;
  for (int k = 0; k < g->n_levels; k++) if (!g->levels[k]) na = k;
  for (int i = 0; i < g->n; i++) if (g->code[i] < 0) { g->code[i] = na; missing = 1; }
  if (missing && na == g->n_levels) g->levels[g->n_levels++] = NULL;
}

// `kept`, or NULL: the n samples among those that `labels` and `groups` are of.
int pl_groups (const mi_node *stored, const char *const *labels, int n, const mi_node *groups, const mi_node *data, pl_groups_t *g, mi_formula_err_t *err) {
  const mi_node *v = groups;
  memset(g, 0, sizeof(*g));
  if (!v) {
    if (!stored) return 0;
    v = stored;
  }
  else {
    mi_data_t d = { NULL, 0, NULL };
    int      *rows = NULL, bad;
    if (data) {
      if (!mi_node_inherits(data, "data.frame") && !mi_node_attr(data, "dim")) return mi_formula_fail(err, MI_F_DATA, "data", "`data` must be a data.frame.");
      if ((bad = mi_data_read(data, &d, err)) != 0) return bad;
      if ((bad = mi_match_rows(labels, n, d.rows, d.n, "`x`", "`data`", "row", &rows, err)) != 0) return bad;
      if (v->type == MI_T_STRING && v->n == 1 && v->v.s[0] && mi_node_get(d.node, v->v.s[0])) g->title = v->v.s[0];
    }
    if ((bad = mi_per_sample(v, "groups", &d, rows, labels, n, "`x`", &v, err)) != 0) return bad;
  }
  if (mi_is_numeric(v) && !mi_node_attr(v, "class")) { g->n = (int) v->n; g->values = mi_doubles(v); }
  else pl_categories(v, "groups", g);
  return 0;
}


//======================================================
// Colours and symbols of the points, and of the legend
// (ord_plot_look()).
//======================================================

static int shape_at (const mi_node *pch, size_t k, int dflt) {
  if (!pch || !pch->n) return dflt;
  k %= pch->n;
  if (pch->type == MI_T_STRING) return pch->v.s[k] && *pch->v.s[k] ? fig_code(pch->v.s[k]) : MI_NA_INT;
  double v = mi_doubles(pch) ? mi_doubles(pch)[k] : NAN;
  return v > -1 && v < 0x110000 ? (int) v : MI_NA_INT;
}

static const char *color_at (const mi_node *col, size_t k) {
  const char *s = col->type == MI_T_STRING ? col->v.s[k % col->n] : NULL, *c = fig_color(s);
  if (s && !c) mi_input_error("col", NULL, "`col` must be colours: \"%s\" is none.", s);
  return c;
}

void pl_look (const pl_groups_t *g, int n, const mi_node *u_col, const mi_node *u_pch, const fig_dev_t *d, pl_look_t *l) {
  memset(l, 0, sizeof(*l));
  const mi_node *col = u_col && u_col->n ? u_col : NULL, *pch = u_pch && u_pch->n ? u_pch : NULL;
  l->color = pl_words(n);
  l->shape = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  int plain = !g->code && !g->values;
  for (int i = 0; i < n; i++) l->shape[i] = shape_at(pch, (size_t) i, plain ? 1 : 16);

  if (plain) {
    for (int i = 0; i < n; i++) l->color[i] = col ? color_at(col, (size_t) i) : d->fg;
    l->one_color = col && col->n == 1;
    return;
  }

  // A gradient in 100 steps; its legend has a few round values in the range.
  if (g->values) {
    const char **ramp;
    static const char *const VIRIDIS = "viridis";
    if (!(g->hi >= g->lo)) { for (int i = 0; i < n; i++) l->color[i] = FIG_MUTED; return; }
    ramp = !col ? fig_gradient(&VIRIDIS, 1, 100) : col->type == MI_T_STRING ? fig_gradient(col->v.s, (int) col->n, 100) : NULL;
    if (!ramp) mi_input_error("col", NULL, "`col` must be the name of a gradient (list_gradients(): \"ylorrd\", \"ylgnbu\", \"blues\", \"viridis\", "
                              "\"acton\", \"bamako\", ...), with \"-\" before it to reverse it, or colours.");
    double wide = g->hi - g->lo;
    #define RAMP(v) ramp[(int) rint(99 * (wide > 0 ? ((v) - g->lo) / wide : 0.5))]
    for (int i = 0; i < n; i++) l->color[i] = mi_isfinite(g->values[i]) ? RAMP(g->values[i]) : FIG_MUTED;
    double ends[2] = { g->lo, g->hi }, *at = ends;
    int    m = 1;
    if (wide > 0) {
      int k, lo = 0;
      at = fig_pretty(g->lo, g->hi, 4, &k);
      while (lo < k && at[lo] < g->lo) lo++;
      while (k > lo && at[k - 1] > g->hi) k--;
      at += lo;
      m   = k - lo;
      if (m < 2) { at = ends; m = 2; }
    }
    l->n_legend     = m;
    l->legend       = fig_format(at, m);
    l->legend_color = pl_words(m);
    l->legend_shape = (int *) mi_alloc((size_t) m, sizeof(int));
    for (int k = 0; k < m; k++) { l->legend_color[k] = RAMP(at[k]); l->legend_shape[k] = shape_at(pch, 0, 16); }
    #undef RAMP
    return;
  }

  int k = g->n_levels, by_name = 0, *at = NULL, each = pch && (int) pch->n == k;
  const mi_node *nms = col ? mi_node_attr(col, "names") : NULL;
  if (nms && nms->type == MI_T_STRING) {
    by_name = 1;
    (void) mi_match_names(g->levels, k, nms->v.s, (int) nms->n, &at);
    for (int j = 0; j < k; j++) if (g->levels[j] && at[j] < 0) by_name = 0;
  }
  l->pal = col ? pl_words(k) : fig_palette(k);
  for (int j = 0; j < k; j++) {
    if (col) l->pal[j] = by_name ? (at[j] < 0 ? NULL : color_at(col, (size_t) at[j])) : color_at(col, (size_t) j);
    if (!l->pal[j]) l->pal[j] = FIG_MUTED;
  }
  for (int i = 0; i < n; i++) {
    l->color[i] = l->pal[g->code[i]];
    if (each) l->shape[i] = shape_at(pch, (size_t) g->code[i], 16);
  }
  l->legend       = pl_words(k);
  l->legend_color = pl_words(k);
  l->legend_shape = (int *) mi_alloc((size_t) k + 1, sizeof(int));
  for (int j = 0; j < k; j++) if (g->used[j]) {
    l->legend[l->n_legend]         = g->levels[j] ? g->levels[j] : "NA";
    l->legend_color[l->n_legend]   = l->pal[j];
    l->legend_shape[l->n_legend++] = shape_at(pch, each ? (size_t) j : 0, 16);
  }
}

const char *pl_thousands (int n) {
  const char *s = mi_text("%d", n % 1000);
  for (n /= 1000; n; n /= 1000) s = mi_text("%d,%0*d%s", n % 1000, 3, atoi(s), strchr(s, ',') ? strchr(s, ',') : "");
  return s;
}

double pl_named (const mi_node *x, const char *name) {
  const mi_node *names = x ? mi_node_attr(x, "names") : NULL;
  int            at    = names && names->type == MI_T_STRING ? pl_find(names->v.s, (int) names->n, name) : -1;
  if (at < 0) return NAN;
  const mi_node *v = x->type == MI_T_LIST ? x->v.list[at] : x;
  return mi_is_numeric(v) && v->n ? mi_doubles(v)[x->type == MI_T_LIST ? 0 : at] : NAN;
}

void pl_as_categories (pl_groups_t *g) {
  if (!g->values) return;
  const char *title = g->title;
  mi_node    *v     = fig_vec(g->values, g->n);
  pl_groups_t h;
  memset(&h, 0, sizeof(h));
  pl_categories(v, "groups", &h);
  h.title = title;
  *g = h;
  pl_used(g, NULL, g->n);
}

const char **pl_colors (const mi_node *col, int k) {
  if (!col || !col->n) return fig_palette(k);
  const char **out = pl_words(k);
  for (int j = 0; j < k; j++) out[j] = color_at(col, (size_t) j);
  return out;
}

void pl_legend (fig_chart_t *c, int side, const char *const *labels, int n, const char *const *color, const char *title) {
  c->has_legend    = side != 0;
  c->legend_right  = side == 1;
  c->legend.labels = labels;
  c->legend.n      = n;
  c->legend.color  = color;
  c->legend.title  = title;
}
