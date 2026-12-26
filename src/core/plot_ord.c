// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// plot_scatter() of an ordination as a figure (figure.h): the samples on two
// axes, coloured by group, with ellipses, hulls and spiders, the features or
// constraints as arrows, centroids, a Procrustes target; the strips of one
// axis; and a panel per level of a split result. Ported from mieco's own R code
// (plot_mieco_ord(), R/plot_ord.r; plot_mieco_procrustes_test(),
// R/plot_tests.r; plot_mieco_coinertia(), R/coinertia.r), whose functions are
// named here.

#include "figure.h"
#include "ord.h"
#include "stats.h"

static double *doubles (size_t n) { return (double *) mi_alloc(n ? n : 1, sizeof(double)); }
static const char **words (int n) { return (const char **) mi_alloc((size_t) (n > 0 ? n : 1), sizeof(char *)); }

static const mi_node *attr_of (const mi_node *x, const char *name) {
  const mi_node *a = mi_node_attr(x, name);
  return a && a->type != MI_T_NULL ? a : NULL;
}
static const char *text_attr (const mi_node *x, const char *name) {
  const mi_node *a = attr_of(x, name);
  return a && a->type == MI_T_STRING && a->n == 1 ? a->v.s[0] : NULL;
}
static double number_attr (const mi_node *x, const char *name) {
  const mi_node *a = attr_of(x, name);
  const double  *v = a && a->n ? mi_doubles(a) : NULL;
  return v ? v[0] : NAN;
}
static int true_attr (const mi_node *x, const char *name) {
  const mi_node *a = attr_of(x, name);
  return a && a->type == MI_T_LOGICAL && a->n == 1 && a->v.i[0] == 1;
}

// A matrix of numbers among the attributes: its size, and row names or NULL.
typedef struct { int n, p; const double *x; const char *const *rows; } matrix_t;
static int matrix_of (const mi_node *a, matrix_t *m) {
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
typedef struct {
  const mi_node *args;
  const mi_node *groups, *data, *col, *pch, *arrows, *links;
  double         loadings;
  int            few;             // Of the default, those with room (in a panel).
  int            biplot, centroids, target;
  int            legend;          // 0: none, 1: right, 2: bottom
  int            axes[2], axes_ok;
  int            scaling;         // 0: not given
  int            kind, hulls, spiders;   // spiders: 0, 1 (centroids), 2 (medians)
  double         conf_level, fill;
} opts_t;

enum { SC_NONE, SC_FORM, SC_COVARIANCE, SC_SYMMETRIC, SC_CONTRIBUTION };

static const mi_node *given (const mi_node *args, const char *name) {
  const mi_node *x = mi_node_get(args, name);
  return x && x->type != MI_T_NULL ? x : NULL;
}
static int flag_of (const mi_node *x) { return x && x->type == MI_T_LOGICAL && x->n == 1 && x->v.i[0] != MI_NA_INT ? x->v.i[0] : -1; }

static int flag_arg (const mi_node *args, const char *name, int dflt) {
  const mi_node *x = mi_node_get(args, name);
  if (!x) return dflt;
  if (flag_of(x) < 0) mi_input_error(name, NULL, "`%s` must be TRUE or FALSE.", name);
  return flag_of(x);
}

static int legend_arg (const mi_node *x) {
  static const char *const INSIDE[] = { "right", "left", "topleft", "top", "topright", "center", "bottom", "bottomright", "bottomleft" };
  if (!x) return 1;
  if (x->type == MI_T_NULL || flag_of(x) == 0 || (x->type == MI_T_LOGICAL && x->n == 1 && x->v.i[0] == MI_NA_INT)) return 0;
  const char *s = x->type == MI_T_STRING && x->n == 1 ? x->v.s[0] : NULL;
  for (int k = 0; s && k < 9; k++) if (strcmp(s, INSIDE[k]) == 0) return k < 6 ? 1 : 2;
  mi_input_error("legend", NULL, "`legend` must be \"right\", \"bottom\", or NULL for none.");
}

// ord_scaling_arg(): a name, its beginning, or vegan's number.
static int scaling_arg (const mi_node *x) {
  static const char *const NAMES[] = { "form", "covariance", "symmetric", "contribution", "sites", "species" };
  static const int         CODES[] = { SC_FORM, SC_COVARIANCE, SC_SYMMETRIC, SC_CONTRIBUTION, SC_FORM, SC_COVARIANCE };
  double v;
  if (!x) return SC_NONE;
  if (mi_one_number(x, &v) && (v == 1 || v == 2 || v == 3)) return (int) v;
  if (x->type == MI_T_STRING && x->n == 1 && x->v.s[0]) {
    int hits = 0, code = 0;
    for (int k = 0; k < 6; k++) if (mi_starts(x->v.s[0], NAMES[k])) { hits++; code = CODES[k]; if (strlen(NAMES[k]) == strlen(x->v.s[0])) return code; }
    if (hits == 1) return code;
  }
  mi_input_error("scaling", NULL, "`scaling` must be 'form', 'covariance', 'contribution' or 'symmetric', "
                 "or vegan's scaling 1, 2 or 3 ('sites', 'species' or 'symmetric').");
}

static void read_opts (const mi_node *args, opts_t *o) {
  const mi_node *x;
  double         v;
  memset(o, 0, sizeof(*o));
  o->args     = args;
  o->groups   = given(args, "groups");
  o->data     = given(args, "data");
  o->col      = given(args, "col");
  o->pch      = given(args, "pch");
  o->arrows   = given(args, "arrows");
  o->links    = given(args, "links");
  o->loadings = 10;
  if ((x = mi_node_get(args, "loadings")) != NULL) {
    if (flag_of(x) >= 0) v = flag_of(x) ? INFINITY : 0;
    else if (!mi_one_number(x, &v) || v < 0) mi_input_error("loadings", NULL, "`loadings` must be a number of at least 0, Inf, TRUE or FALSE.");
    o->loadings = floor(v);
  }
  else o->few = 1;
  o->kind = ov_kind(mi_node_get(args, "ellipses"), mi_node_get(args, "conf_level"), &o->conf_level);
  o->hulls = flag_arg(args, "hulls", 0);
  if ((x = mi_node_get(args, "spiders")) != NULL) {
    const char *s = x->type == MI_T_STRING && x->n == 1 ? x->v.s[0] : NULL;
    if (flag_of(x) >= 0) o->spiders = flag_of(x);
    else if (s && *s && strncmp(s, "centroid", strlen(s)) == 0) o->spiders = 1;
    else if (s && *s && strncmp(s, "median", strlen(s)) == 0) o->spiders = 2;
    else mi_input_error("spiders", NULL, "`spiders` must be TRUE, FALSE, \"centroid\" or \"median\".");
  }
  if ((x = mi_node_get(args, "fill")) != NULL) {
    if (flag_of(x) >= 0) o->fill = 0.25 * flag_of(x);
    else if (!mi_one_number(x, &o->fill) || o->fill < 0 || o->fill > 1)
      mi_input_error("fill", NULL, "`fill` must be TRUE, FALSE, or an opacity from 0 to 1.");
  }
  o->legend = legend_arg(mi_node_get(args, "legend"));
  if (given(args, "numerator") || given(args, "denominator"))
    mi_input_error("numerator", NULL, "`numerator` and `denominator` are for `type = \"rank\"`.");
  o->biplot    = flag_arg(args, "biplot",    1);
  o->centroids = flag_arg(args, "centroids", 1);
  o->target    = flag_arg(args, "target",    1);
  o->axes[0] = 0;
  o->axes[1] = 1;
  if ((x = mi_node_get(args, "axes")) != NULL && flag_of(x) != 0) {
    const double *a = mi_is_numeric(x) && x->n == 2 ? mi_doubles(x) : NULL;
    o->axes_ok = a && mi_isfinite(a[0]) && mi_isfinite(a[1]) && a[0] == floor(a[0]) && a[1] == floor(a[1]) && a[0] >= 1 && a[1] >= 1 && a[0] != a[1];
    for (int k = 0; k < 2 && o->axes_ok; k++) o->axes[k] = a[k] < 1e6 ? (int) a[k] - 1 : 1000000;
  }
  else o->axes_ok = 1;
}


//======================================================
// The samples' groups (draw_groups()): categories, with
// a missing value as the last of them; or numbers.
//======================================================
typedef struct {
  int                n, n_levels;
  int               *code;        // From 0; NULL: no categories.
  const char       **levels;      // NULL: the missing ones'.
  char              *used;        // By level: drawn in some panel.
  const double      *values;      // Numbers, for a gradient; or NULL.
  double             lo, hi;      // Their range, in every panel.
  const char        *title;
} groups_t;

static void set_used (groups_t *g, const int *rows, int n) {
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

static void categories (const mi_node *v, const char *what, groups_t *g) {
  int missing = 0;
  g->n    = (int) v->n;
  g->code = (int *) mi_alloc(v->n + 1, sizeof(int));
  if (mi_node_inherits(v, "factor")) {   // (It keeps its unused levels, for their colours.)
    const mi_node *lev = mi_node_attr(v, "levels");
    g->n_levels = lev ? (int) lev->n : 0;
    g->levels   = words(g->n_levels + 1);
    for (int k = 0; k < g->n_levels; k++) g->levels[k] = lev->v.s[k];
    for (int i = 0; i < g->n; i++) g->code[i] = v->v.i[i] == MI_NA_INT ? -1 : v->v.i[i] - 1;
  }
  else {
    mi_factor_t f;
    mi_factor_read(v, what, &f);
    g->n_levels = f.n_levels;
    g->levels   = words(g->n_levels + 1);
    for (int k = 0; k < g->n_levels; k++) g->levels[k] = f.levels[k];
    for (int i = 0; i < g->n; i++) g->code[i] = f.code[i];
  }
  int na = g->n_levels;
  for (int k = 0; k < g->n_levels; k++) if (!g->levels[k]) na = k;
  for (int i = 0; i < g->n; i++) if (g->code[i] < 0) { g->code[i] = na; missing = 1; }
  if (missing && na == g->n_levels) g->levels[g->n_levels++] = NULL;
}

// ctf_subject_groups(): the groups of a ctf() result's subjects, given per
// sample of its trajectories: each subject's first. NULL when they aren't.
static const mi_node *subject_groups (const mi_node *x, const char *const *subjects, int n, const opts_t *o) {
  const mi_node *tr = attr_of(x, "trajectories"), *s = tr ? mi_node_get(tr, "sample") : NULL, *u = tr ? mi_node_get(tr, "subject") : NULL;
  if (!s || !u || !o->groups || !subjects) return NULL;
  const char    **samples = mi_labels(s), **of = mi_labels(u);
  int             m = (int) s->n, *at, *first = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  const mi_node  *v = o->groups;
  if (o->data) {
    mi_data_t        d;
    mi_formula_err_t err = { 0 };
    if (mi_data_read(o->data, &d, &err) || !d.rows || !mi_match_names(subjects, n, d.rows, d.n, &at) || mi_match_names(samples, m, d.rows, d.n, &at)) return NULL;
    if (mi_per_sample(o->groups, "groups", &d, at, samples, m, "`x`", &v, &err)) mi_formula_raise(&err);
  }
  else {
    const mi_node *nms = mi_node_attr(v, "names");
    if (!mi_is_atomic(v) || mi_node_attr(v, "dim") || (int) v->n != m || m == n) return NULL;
    if (nms && nms->type == MI_T_STRING) {
      if (!mi_match_names(subjects, n, nms->v.s, m, &at)) return NULL;
      if (!mi_match_names(samples, m, nms->v.s, m, &at)) v = mi_take(v, at, m);
    }
  }
  (void) mi_match_names(subjects, n, of, m, &first);
  return mi_take(v, first, n);
}

// `kept`, or NULL: the n samples among those that `labels` and `groups` are of.
static int read_groups (const mi_node *stored, const char *const *labels, int n, const opts_t *o, groups_t *g, mi_formula_err_t *err) {
  const mi_node *v = o->groups;
  memset(g, 0, sizeof(*g));
  if (!v) {
    if (!stored) return 0;
    v = stored;
  }
  else {
    mi_data_t d = { NULL, 0, NULL };
    int      *rows = NULL, bad;
    if (o->data) {
      if (!mi_node_inherits(o->data, "data.frame") && !mi_node_attr(o->data, "dim")) return mi_formula_fail(err, MI_F_DATA, "data", "`data` must be a data.frame.");
      if ((bad = mi_data_read(o->data, &d, err)) != 0) return bad;
      if ((bad = mi_match_rows(labels, n, d.rows, d.n, "`x`", "`data`", "row", &rows, err)) != 0) return bad;
      if (v->type == MI_T_STRING && v->n == 1 && v->v.s[0] && mi_node_get(d.node, v->v.s[0])) g->title = v->v.s[0];
    }
    if ((bad = mi_per_sample(v, "groups", &d, rows, labels, n, "`x`", &v, err)) != 0) return bad;
  }
  if (mi_is_numeric(v) && !mi_node_attr(v, "class")) { g->n = (int) v->n; g->values = mi_doubles(v); }
  else categories(v, "groups", g);
  return 0;
}


//======================================================
// Colours and symbols of the points, and of the legend
// (ord_plot_look()).
//======================================================
typedef struct {
  const char **color;             // One per sample,
  int         *shape;             // likewise.
  const char **pal;               // By level; NULL without categories.
  int          n_legend;
  const char **legend, **legend_color;
  int         *legend_shape;
  int          one_color;         // The user gave one, without groups.
} look_t;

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

static void read_look (const groups_t *g, int n, const opts_t *o, const fig_dev_t *d, look_t *l) {
  memset(l, 0, sizeof(*l));
  const mi_node *col = o->col && o->col->n ? o->col : NULL, *pch = o->pch && o->pch->n ? o->pch : NULL;
  l->color = words(n);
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
    l->legend_color = words(m);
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
  l->pal = col ? words(k) : fig_palette(k);
  for (int j = 0; j < k; j++) {
    if (col) l->pal[j] = by_name ? (at[j] < 0 ? NULL : color_at(col, (size_t) at[j])) : color_at(col, (size_t) j);
    if (!l->pal[j]) l->pal[j] = FIG_MUTED;
  }
  for (int i = 0; i < n; i++) {
    l->color[i] = l->pal[g->code[i]];
    if (each) l->shape[i] = shape_at(pch, (size_t) g->code[i], 16);
  }
  l->legend       = words(k);
  l->legend_color = words(k);
  l->legend_shape = (int *) mi_alloc((size_t) k + 1, sizeof(int));
  for (int j = 0; j < k; j++) if (g->used[j]) {
    l->legend[l->n_legend]         = g->levels[j] ? g->levels[j] : "NA";
    l->legend_color[l->n_legend]   = l->pal[j];
    l->legend_shape[l->n_legend++] = shape_at(pch, each ? (size_t) j : 0, 16);
  }
}


//======================================================
// The texts: of the method, its fit and its settings.
//======================================================
static const char *method_title (const char *id) {   // ord_method_name()
  static const char *const MORE[][2] = {
    { "procrustes", "Procrustes Rotation" }, { "coinertia", "Co-inertia Analysis" },
    { "rpca_joint", "Joint Robust Aitchison PCA" }, { "ctf", "Compositional Tensor Factorization" } };
  if (!id) return NULL;
  for (const mi_registry_t *m = MI_METHODS; m->id; m++)
    if (strcmp(m->id, id) == 0 && (strcmp(m->div, "ORDINATIONS") == 0 || strcmp(m->div, "COUNT_ORDS") == 0)) return m->name;
  for (int k = 0; k < 4; k++) if (strcmp(MORE[k][0], id) == 0) return MORE[k][1];
  return id;
}

static const char **axis_labels (const mi_node *x, int k) {   // ord_axis_labels()
  const mi_node *dn = mi_node_attr(x, "dimnames"), *prop = attr_of(x, "prop");
  const mi_node *cols = dn && dn->type == MI_T_LIST && dn->n == 2 && dn->v.list[1]->type == MI_T_STRING ? dn->v.list[1] : NULL;
  const double  *p = prop && (int) prop->n == k ? mi_doubles(prop) : NULL;
  const char   **out = words(k);
  for (int j = 0; j < k; j++) {
    out[j] = cols ? cols->v.s[j] : mi_text("Axis %d", j + 1);
    if (p && !mi_isnan(p[j])) out[j] = mi_text("%s (%.1f%%)", out[j], 100 * p[j]);
  }
  return out;
}

static int is_method (const char *m, const char *among) {
  size_t n = m ? strlen(m) : 0;
  for (const char *s = among; n && (s = strstr(s, m)) != NULL; s += n)
    if ((s == among || s[-1] == ' ') && (s[n] == ' ' || !s[n])) return 1;
  return 0;
}

static const char *subtitle_of (const mi_node *x) {   // ord_subtitle()
  const char *m = text_attr(x, "method");
  if (is_method(m, "mds phate nmds")) return mi_text("Stress = %s", fig_num(number_attr(x, "stress")));
  if (is_method(m, "tsne"))           return mi_text("KL divergence = %s", fig_num(number_attr(x, "kl_divergence")));
  if (is_method(m, "dbrda capscale rda cca"))
    return attr_of(x, "constrained_eig") && attr_of(x, "constrained_eig")->n
      ? mi_text("R-squared = %s, adj. R-squared = %s", fig_num(number_attr(x, "r_squared")), fig_num(number_attr(x, "adj_r_squared"))) : NULL;
  if (is_method(m, "dca")) {
    const mi_node *len = attr_of(x, "axis_lengths");
    const double  *v   = len ? mi_doubles(len) : NULL;
    const char    *all = "";
    for (size_t k = 0; v && k < len->n; k++) all = mi_text("%s%s%.2f", all, k ? ", " : "", v[k]);
    return mi_text("Gradient lengths = %s SD", all);
  }
  if (is_method(m, "oplsda")) return mi_text("R2X = %s, R2Y = %s", fig_num(number_attr(x, "r2x")), fig_num(number_attr(x, "r2y")));
  if (is_method(m, "procrustes"))
    return mi_text("Procrustes sum of squares = %s%s", fig_num(number_attr(x, "ss")), true_attr(x, "symmetric") ? " (symmetric)" : "");
  if (is_method(m, "coinertia") && attr_of(x, "rv")) return mi_text("RV = %s", fig_num(number_attr(x, "rv")));
  return NULL;
}

static const char *caption_of (const mi_node *x) {   // ord_caption()
  const char *m = text_attr(x, "method");
  int nn = attr_of(x, "n_neighbors") ? (int) number_attr(x, "n_neighbors") : -1;
  const char *near = nn < 0 ? NULL : mi_text("%d nearest neighbours", nn);
  if (is_method(m, "pcoa")) {
    const char *c = text_attr(x, "correction");
    if (!c || strcmp(c, "none") == 0) return NULL;
    return mi_text("%c%s correction, constant %s", c[0] >= 'a' && c[0] <= 'z' ? c[0] - 32 : c[0], c + 1, fig_num(number_attr(x, "constant")));
  }
  if (is_method(m, "dca") && attr_of(x, "downweights")) return "Rare features downweighted";
  if (is_method(m, "coinertia")) {
    if (attr_of(x, "target")) return "Arrows: from each sample's place in the first table to its place in the second, at unit variance";
    return true_attr(x, "unit_variance") ? "Each sample's place in the first table, at unit variance" : NULL;
  }
  if (is_method(m, "isomap")) {
    double r = number_attr(x, "radius");
    return mi_isnan(r) ? near : mi_text("Neighbours within a radius of %s", fig_num(r));
  }
  if (is_method(m, "tsne largevis") && attr_of(x, "perplexity")) {
    const char *p = fig_num(number_attr(x, "perplexity"));
    return is_method(m, "tsne") ? mi_text("Perplexity = %s", p) : mi_text("Perplexity = %s, %s", p, near ? near : "");
  }
  if (is_method(m, "umap")) return near;
  if (is_method(m, "pacmap") && near)
    return mi_text("%s, %d mid-near and %d further pairs", near, (int) number_attr(x, "n_mid_near"), (int) number_attr(x, "n_further"));
  if (is_method(m, "phate") && near)
    return mi_text("%s, decay %s, %d diffusion steps", near, fig_num(number_attr(x, "decay")), (int) number_attr(x, "t"));
  return NULL;
}

// plot_overlay_caption()
static void overlay_notes (const opts_t *o, int weighted, const char *word, const char **out) {
  const char *kind = ov_kinds()[o->kind], *pct = ov_pct(o->conf_level);
  int         one  = mi_isnan(o->conf_level);
  out[0] = o->kind == OV_NONE ? NULL
    : o->kind == OV_EHULL  ? mi_text("enclosing %s", word)
    : o->kind == OV_DATA_T ? mi_text("%s robust data %s", pct, word)
    : one                  ? mi_text("1-%s %s", kind, word)
                           : mi_text("%s %s %s", pct, kind, word);
  out[1] = o->hulls ? "convex hulls" : NULL;
  out[2] = o->spiders ? (o->spiders == 1 ? "spiders to centroids" : "spiders to medians") : NULL;
  out[3] = weighted ? "weighted by sample totals" : NULL;
}

// term_label(): a term as R names it, for a plot: "`Body Site`gut" is "Body
// Site = gut".
static const char *term_text (const char *s) {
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

// ord_formula_vars(): the variables of the formula that a constrained
// ordination was fit with, from its history.
static void formula_vars (const mi_node *x, mi_names_t *vars) {
  const mi_node *info = attr_of(x, ".mieco"), *steps = info ? mi_node_get(info, "history") : NULL;
  for (size_t k = steps && steps->type == MI_T_LIST ? steps->n : 0; k-- > 0; ) {
    const mi_node *args = mi_node_get(steps->v.list[k], "args"), *f = args ? mi_node_get(args, "formula") : NULL;
    if (!f || f->n != 1 || (f->type != MI_T_STRING && f->type != MI_T_FORMULA) || !f->v.s[0]) continue;
    mi_formula_t     form;
    mi_formula_err_t err = { 0 };
    if (!strchr(f->v.s[0], '~')) mi_names_add(vars, f->v.s[0]);
    else if (mi_formula_parse(f->v.s[0], &form, &err) == MI_F_OK) {
      if (form.lhs) mi_expr_names(form.lhs, vars);
      mi_expr_names(form.rhs, vars);
    }
    return;
  }
}

// ord_centroid_labels(): the centroids of the plotted groups have the group's
// name and colour; others are "variable = level".
static void centroid_labels (const mi_node *x, const matrix_t *cen, const groups_t *g, const look_t *l, const char **lab, const char **color) {
  int   n = cen->n, any = 0, *at = NULL;
  char *done = (char *) mi_alloc((size_t) n + 1, 1);
  memset(done, 0, (size_t) n + 1);
  for (int i = 0; i < n; i++) { lab[i] = cen->rows ? cen->rows[i] : mi_text("%d", i + 1); color[i] = FIG_HIGHLIGHT; }
  for (int how = 0; how < 3 && g->code && !any; how++) {
    if (how && !g->title) break;
    const char **lev = words(g->n_levels);
    for (int k = 0; k < g->n_levels; k++)
      lev[k] = !how || !g->levels[k] ? g->levels[k] : mi_text(how == 1 ? "%s%s" : "`%s`%s", g->title, g->levels[k]);
    any = mi_match_names(lab, n, lev, g->n_levels, &at) < n;
  }
  if (any) for (int i = 0; i < n; i++) if (at[i] >= 0) { done[i] = 1; lab[i] = g->levels[at[i]]; color[i] = l->pal[at[i]]; }

  mi_names_t vars = { NULL, 0, 0 };
  formula_vars(x, &vars);
  for (int i = 0; i < n; i++) if (!done[i] && lab[i]) {
    int best = -1;   // The longest that fits.
    for (int k = 0; k < vars.n; k++) {
      size_t len = strlen(vars.s[k]);
      if (strncmp(lab[i], vars.s[k], len) == 0 && lab[i][len] && (best < 0 || len > strlen(vars.s[best]))) best = k;
    }
    if (best >= 0) lab[i] = mi_text("%s = %s", vars.s[best], lab[i] + strlen(vars.s[best]));
  }
  for (int i = 0; i < n; i++) lab[i] = term_text(lab[i]);
}


//======================================================
// Samples and features in the chosen scaling
// (ord_plot_scaling()).
//======================================================
enum { ST_ARROWS, ST_RAYS, ST_POINTS };
typedef struct {
  double      *rows;              // n x 2
  double       row_mul[2];
  int          n_cols;            // The features to draw, the most important first:
  double      *cols;              // n_cols x 2,
  const char **names;             // their names,
  int         *place;             // their rows of the loadings,
  const char **color;
  char        *label;             // and whether each is named.
  int          style;
  int          n_links, *from, *to;
  const char  *sub, *caption;
} biplot_t;

// plot_arrow_ext() and plot_arrow_mul(): the factor that scales arrows to 0.8 of
// the samples' extents, below and above the origin on each axis.
static void extents (const double *p, int n, double ext[4]) {
  memset(ext, 0, 4 * sizeof(double));
  for (int j = 0; j < 2; j++) for (int i = 0; i < n; i++) {
    double v = p[i + j * n];
    if (-v > ext[2 * j]) ext[2 * j] = -v;
    if (v > ext[2 * j + 1]) ext[2 * j + 1] = v;
  }
  for (int j = 0; j < 2; j++) {
    double least = fmax(ext[2 * j], ext[2 * j + 1]) / 3;
    ext[2 * j]     = fmax(ext[2 * j], least);
    ext[2 * j + 1] = fmax(ext[2 * j + 1], least);
  }
}
static double arrow_mul (const double *a, int n, const double ext[4]) {
  double top[4] = { 0, 0, 0, 0 }, m = INFINITY;
  for (int j = 0; j < 2; j++) for (int i = 0; i < n; i++) {
    top[2 * j]     = fmax(top[2 * j], -a[i + j * n]);
    top[2 * j + 1] = fmax(top[2 * j + 1], a[i + j * n]);
  }
  for (int k = 0; k < 4; k++) if (mi_isfinite(ext[k] / top[k]) && ext[k] / top[k] > 0) m = fmin(m, ext[k] / top[k]);
  return mi_isfinite(m) ? 0.8 * m : 1;
}

// m rounded down to 1, 2 or 5 times a power of 10 (ord_round_mult()).
static double round_mult (double m) {
  if (!mi_isfinite(m) || m <= 0) return 1;
  int    k = (int) floor(log10(m));
  double d = m / pow(10, k);
  return strtod(mi_text("%de%d", d >= 5 - 1e-9 ? 5 : d >= 2 - 1e-9 ? 2 : 1, k), NULL);
}

// ord_plot_arrows(): the features of ord_biplot(), or of any matrix of numbers.
static void read_arrows (const mi_node *a, const mi_node *x, const int axes[2], matrix_t *out, double **at) {
  const mi_node *m = mi_node_inherits(a, "data.frame") ? mi_df_matrix(a) : a;
  matrix_t       in;
  if (!m || !matrix_of(m, &in) || in.n == 0)
    mi_input_error("arrows", NULL, "`arrows` must be the result of ord_biplot() for this ordination: a numeric matrix of features by axes.");
  const mi_node *dn = mi_node_attr(m, "dimnames"), *own = mi_node_attr(x, "dimnames");
  const mi_node *cn = dn && dn->type == MI_T_LIST && dn->n == 2 && dn->v.list[1]->type == MI_T_STRING ? dn->v.list[1] : NULL;
  int            col[2] = { axes[0], axes[1] };
  if (cn && own && own->type == MI_T_LIST && own->v.list[1]->type == MI_T_STRING) {
    const char *want[2] = { own->v.list[1]->v.s[axes[0]], own->v.list[1]->v.s[axes[1]] }, *miss[2];
    int        *where, n_miss = 0;
    (void) mi_match_names(want, 2, cn->v.s, (int) cn->n, &where);
    for (int k = 0; k < 2; k++) { if (where[k] < 0) miss[n_miss++] = want[k]; else col[k] = where[k]; }
    if (n_miss) mi_input_error("arrows", NULL, "`arrows` has no column for the axes %s: give ord_biplot() this ordination, with those axes.", mi_name_list(miss, n_miss));
  }
  else if (in.p <= (axes[0] > axes[1] ? axes[0] : axes[1]))
    mi_input_error("arrows", NULL, "`arrows` must have a column for each axis of the ordination.");
  // Those with a place.
  const char **rows = words(in.n);
  double      *v = doubles(2 * (size_t) in.n);
  int          n = 0;
  for (int i = 0; i < in.n; i++) {
    double p = in.x[i + (size_t) col[0] * in.n], q = in.x[i + (size_t) col[1] * in.n];
    if (!mi_isfinite(p) || !mi_isfinite(q)) continue;
    v[n] = p;
    v[in.n + n] = q;
    rows[n++] = in.rows ? in.rows[i] : mi_text("%d", i + 1);
  }
  memmove(v + n, v + in.n, (size_t) n * sizeof(double));
  out->n = n;
  out->p = 2;
  out->x = v;
  out->rows = rows;
  *at = v;
}

// ord_link_pairs(): the pairs of features that `links` names; *n of them.
static int *link_pairs (const mi_node *links, const char *const *names, int p, int *n) {
  const mi_node *dim = mi_node_attr(links, "dim"), *x = links;
  int            is_mat = dim && dim->n == 2, bad = 0;
  if (mi_node_inherits(links, "data.frame")) {
    is_mat = 1;
    bad    = links->n != 2;
    if (!bad) {   // Its two columns, one under the other.
      const mi_node *a = links->v.list[0], *b = links->v.list[1];
      int            text = a->type == MI_T_STRING || mi_node_inherits(a, "factor");
      mi_node       *v = mi_node_new(NULL, text ? MI_T_STRING : MI_T_DOUBLE, a->n + b->n);
      for (int k = 0; k < 2 && a->n == b->n; k++) for (size_t i = 0; i < a->n; i++) {
        const mi_node *c = k ? b : a;
        if (text) v->v.s[k * a->n + i] = mi_label(c, i);
        else v->v.d[k * a->n + i] = mi_doubles(c) ? mi_doubles(c)[i] : NAN;
      }
      x   = v;
      bad = !a->n;
    }
  }
  else if (is_mat) bad = mi_int_of(dim, 1) != 2 || mi_int_of(dim, 0) == 0;
  int            text = x->type == MI_T_STRING || mi_node_inherits(x, "factor"), m = (int) x->n;
  const double  *num  = text ? NULL : mi_is_numeric(x) ? mi_doubles(x) : NULL;
  if (bad || (!text && !num) || mi_any_missing(x))
    mi_input_error("links", NULL, "`links` must be a vector of at least two features (names or positions in the loadings), or a two-column matrix of pairs of them.");
  const char **said = mi_labels(x), **not = words(m);
  int         *at, n_not = 0;
  if (text) (void) mi_match_names(said, m, names, p, &at);
  else {
    at = (int *) mi_alloc((size_t) m + 1, sizeof(int));
    for (int k = 0; k < m; k++) at[k] = num[k] == floor(num[k]) && num[k] >= 1 && num[k] <= p ? (int) num[k] - 1 : -1;
  }
  for (int k = 0; k < m; k++) if (at[k] < 0) {
    int had = 0;
    for (int j = 0; j < n_not; j++) had |= strcmp(not[j], said[k]) == 0;
    if (!had) not[n_not++] = said[k];
  }
  if (n_not) mi_input_error("links", NULL, "`links` names features not in the loadings: %s.", mi_name_list(not, n_not));
  int *pairs;
  if (is_mat) {
    pairs = at;
    *n    = m / 2;
  }
  else {
    int u = 0;
    for (int k = 0; k < m; k++) {
      int had = 0;
      for (int j = 0; j < u; j++) had |= at[j] == at[k];
      if (!had) at[u++] = at[k];
    }
    if (u < 2) mi_input_error("links", NULL, "`links` needs at least two features: every pair among them is linked.");
    *n    = u * (u - 1) / 2;
    pairs = (int *) mi_alloc(2 * (size_t) *n, sizeof(int));
    for (int a = 0, k = 0; a < u; a++) for (int b = a + 1; b < u; b++, k++) { pairs[k] = at[a]; pairs[*n + k] = at[b]; }
  }
  for (int k = 0; k < *n; k++) if (pairs[k] == pairs[*n + k]) mi_input_error("links", NULL, "`links` pairs a feature with itself.");
  return pairs;
}

// The warnings of what the links' lengths mean (ord_links_norm_msg()).
static void link_warnings (const mi_node *x, const char *method, double plane) {
  const char *norm = text_attr(x, "norm");
  int         scaled = true_attr(x, "scale");
  if (strcmp(method, "pca") == 0 && !(norm && strcmp(norm, "clr") == 0 && !scaled)) {
    if (!norm) mi_warning("links of this pca() result may not show standard deviations of log ratios.");
    else {
      const char *what = scaled ? mi_text("standardized %s values", norm) : strcmp(norm, "none") == 0 ? "the untransformed values"
        : strcmp(norm, "percent") == 0 ? "relative abundances" : strcmp(norm, "rclr") == 0 ? "rclr values, whose zeros stay 0" : mi_text("%s values", norm);
      mi_warning("links of `pca(norm = '%s'%s)` show standard deviations of differences of %s, not of log ratios.", norm, scaled ? ", scale = TRUE" : "", what);
    }
  }
  if (plane < 0.5)
    mi_warning("The two axes explain %s%% of the variance, so link lengths may greatly underestimate the log-ratio standard deviations.",
               mi_format(rint(100 * plane)));
}

static void read_biplot (const mi_node *x, const double *z, int n, const int axes[2], const opts_t *o, const mi_node *arrows, int ascii, biplot_t *b) {

  const char *method = text_attr(x, "method");
  int         s = o->scaling, was = s, pca = is_method(method, "pca rpca rpca_phylo"), veg = is_method(method, "rda cca ca");
  const char *fn = method ? mi_text("%s()", method) : "this one";
  memset(b, 0, sizeof(*b));

  if (was && !pca && !veg) mi_input_error("scaling", NULL, "`scaling` applies to the results of pca(), rpca(), rpca_phylo(), rda(), cca() and ca(), not %s.", fn);
  if (pca && s == SC_SYMMETRIC)
    mi_input_error("scaling", NULL, "`scaling = 'symmetric'` (vegan's 3) is for rda(), cca() and ca(). A %s biplot takes 'form', 'covariance' or 'contribution'.", fn);
  if (veg && s == SC_CONTRIBUTION)
    mi_input_error("scaling", NULL, "`scaling = 'contribution'` is for pca(), rpca() and rpca_phylo(). An %s result takes vegan's scaling 1, 2 or 3.", fn);
  if (o->links && arrows) mi_input_error("links", NULL, "`links` join the loadings, which `arrows` replace: give one or the other.");
  if (o->links && !pca) mi_input_error("links", NULL, "`links` are drawn only for the results of pca(), rpca() and rpca_phylo().");
  if (o->links && s != SC_COVARIANCE)
    mi_input_error("links", NULL, "`links` needs `scaling = 'covariance'`: only there do link lengths approximate the standard deviations of log ratios.");
  // What the result holds is vegan's scaling 2, or else a form biplot.
  if (!was) s = veg ? SC_COVARIANCE : SC_FORM;

  const mi_node *e = attr_of(x, "eig"), *pr = attr_of(x, "prop");
  int            top = axes[0] > axes[1] ? axes[0] : axes[1];
  double         eig[2] = { NAN, NAN }, plane = NAN, *mul = b->row_mul, cmul[2] = { 1, 1 };
  for (int j = 0; j < 2; j++) if (e && (size_t) top < e->n) eig[j] = mi_doubles(e)[axes[j]];
  if (pr && (size_t) top < pr->n) plane = mi_doubles(pr)[axes[0]] + mi_doubles(pr)[axes[1]];
  mul[0] = mul[1] = 1;
  for (int j = 0; j < 2; j++) {
    if (veg) {
      double f = sqrt(strcmp(method, "rda") == 0 ? eig[j] / number_attr(x, "trace") : eig[j]);
      mul[j]  = s == SC_FORM ? f : s == SC_COVARIANCE ? 1 : sqrt(f);
      cmul[j] = 1 / mul[j];
    }
    else if (pca && s == SC_COVARIANCE) { mul[j] = 1 / sqrt(eig[j]); cmul[j] = sqrt(eig[j]); }
  }
  b->rows = doubles(2 * (size_t) n);
  for (int j = 0; j < 2; j++) for (int i = 0; i < n; i++) b->rows[i + j * n] = z[i + (size_t) axes[j] * n] * mul[j];
  b->style = arrows ? ST_ARROWS : (veg && strcmp(method, "rda") != 0) || is_method(method, "dca") ? ST_POINTS : pca && s != SC_FORM ? ST_RAYS : ST_ARROWS;

  // The features: those furthest from the origin (or contributing most to the
  // plane), and those that `links` names.
  matrix_t load;
  double  *given_at;
  int      col[2] = { axes[0], axes[1] }, has = matrix_of(attr_of(x, "loadings"), &load) && load.n && load.p > top;
  if (arrows) {
    if (s == SC_CONTRIBUTION)
      mi_input_error("scaling", NULL, "`scaling = 'contribution'` draws the loadings' contributions, which `arrows` replace: use 'form' or 'covariance'.");
    read_arrows(arrows, x, axes, &load, &given_at);
    has = 1;
    col[0] = 0;
    col[1] = 1;
    for (int j = 0; j < 2; j++) cmul[j] = 1 / mul[j];
  }
  double mult = 1;
  if (has) {
    int           p = load.n, n_sel = 0, *order = (int *) mi_alloc(4 * (size_t) p + 4, sizeof(int)), *place = order + 2 * p, n_pairs = 0;
    const char  **names = words(p);
    double       *v = doubles(3 * (size_t) p), *score = v + 2 * (size_t) p;
    const int    *pairs;
    for (int i = 0; i < p; i++) names[i] = load.rows ? load.rows[i] : mi_text("%d", i + 1);
    pairs = o->links ? link_pairs(o->links, names, p, &n_pairs) : NULL;
    for (int j = 0; j < 2; j++) for (int i = 0; i < p; i++) v[i + j * (size_t) p] = load.x[i + (size_t) col[j] * p] * cmul[j];
    for (int i = 0; i < p; i++) {
      double a = v[i] * v[i], c = v[i + (size_t) p] * v[i + (size_t) p];
      score[i] = s == SC_CONTRIBUTION ? (a * eig[0] + c * eig[1]) / (eig[0] + eig[1]) : a + c;
    }
    mi_key_t key;
    memset(&key, 0, sizeof(key));
    key.d          = score;
    key.decreasing = 1;
    mi_order(&key, 1, p, order, order + p);
    n_sel = o->loadings < p ? (int) o->loadings : p;
    memcpy(place, order, (size_t) n_sel * sizeof(int));
    for (int k = 0; k < 2 * n_pairs; k++) {
      int had = 0;
      for (int j = 0; j < n_sel; j++) had |= place[j] == pairs[k];
      if (!had) place[n_sel++] = pairs[k];
    }
    b->n_cols = n_sel;
    b->place  = place;
    b->cols   = doubles(2 * (size_t) n_sel);
    b->names  = words(n_sel);
    b->color  = words(n_sel);
    b->label  = (char *) mi_alloc((size_t) n_sel + 1, 1);
    for (int k = 0; k < n_sel; k++) {
      b->cols[k]         = v[place[k]];
      b->cols[n_sel + k] = v[place[k] + (size_t) p];
      b->names[k]        = names[place[k]];
      b->color[k]        = FIG_MUTED;
      b->label[k]        = 1;
      if (s == SC_CONTRIBUTION && !arrows) {
        // Above the average contribution (1 / p) to either axis.
        double a = load.x[place[k] + (size_t) axes[0] * p], c = load.x[place[k] + (size_t) axes[1] * p];
        b->label[k] = a * a > 1.0 / p || c * c > 1.0 / p;
        if (b->label[k]) b->color[k] = FIG_HIGHLIGHT;
      }
    }
    if (n_sel && (b->style == ST_ARROWS || s == SC_CONTRIBUTION)) {
      double ext[4];
      extents(b->rows, n, ext);
      mult = arrow_mul(b->cols, n_sel, ext);
      if (s == SC_CONTRIBUTION) mult = round_mult(mult);
      for (int k = 0; k < 2 * n_sel; k++) b->cols[k] *= mult;
    }
    if (n_pairs) {
      b->n_links = n_pairs;
      b->from    = (int *) mi_alloc(2 * (size_t) n_pairs, sizeof(int));
      b->to      = b->from + n_pairs;
      for (int k = 0; k < 2 * n_pairs; k++) for (int j = 0; j < n_sel; j++) if (place[j] == pairs[k]) b->from[k] = j;
      link_warnings(x, method, plane);
    }
  }

  const char *cap = NULL;
  if (was && pca) {
    cap = s == SC_FORM ? "form biplot" : s == SC_COVARIANCE ? "covariance biplot"
      : mi_text("contribution biplot, feature coordinates %s %s", ascii ? "x" : "\xC3\x97",
                mult < 1e-4 || mult >= 1e5 ? mi_text("%.0e", mult) : mi_as_character(mult));
    if (s == SC_COVARIANCE && !mi_isnan(plane)) b->sub = mi_text("plane explains %s%% of the variance", mi_format(rint(100 * plane)));
  }
  else if (was && veg) cap = mi_text("scaling %d", s);
  const char *both[2] = { cap, arrows ? "arrows: features fitted to the axes" : NULL };
  b->caption = arrows ? fig_notes(both, 2) : cap;
}


//======================================================
// The groups' ellipses, hulls and spiders
// (plot_overlays()).
//======================================================
typedef struct {
  const char *name, *color;
  int         level;              // Of the groups; 0 without any.
  int         n, *rows;
  int         has_region, n_hull, has_center;
  ov_region_t region;
  double     *hull;               // n_hull x 2; on one axis, its range.
  double      center[2];
} group_t;

static group_t *read_overlays (const double *z, int n, int p, const groups_t *g, const look_t *l, const opts_t *o, const double *w, const fig_dev_t *d, int *n_out) {
  *n_out = 0;
  if (o->kind == OV_NONE && !o->hulls && !o->spiders) return NULL;
  if (g->values) {
    const char *nms[3] = { "", "", "" };
    int         m = 0;
    if (o->kind != OV_NONE) nms[m++] = "ellipses";
    if (o->hulls)   nms[m++] = "hulls";
    if (o->spiders) nms[m++] = "spiders";
    mi_warning("Numeric `groups` are drawn as a gradient, so no %s are drawn. Give factor(groups) for one per value.",
               m == 1 ? nms[0] : m == 2 ? mi_text("%s or %s", nms[0], nms[1]) : mi_text("%s, %s or %s", nms[0], nms[1], nms[2]));
    return NULL;
  }
  int          sets = g->code ? g->n_levels : 1, m = 0, n_none = 0;
  group_t     *out  = (group_t *) mi_alloc((size_t) sets, sizeof(group_t));
  const char **none = words(sets);
  for (int s = 0; s < sets; s++) {
    if (g->code && !g->levels[s]) continue;   // (The missing ones are no group.)
    group_t *q = &out[m];
    memset(q, 0, sizeof(*q));
    q->rows = (int *) mi_alloc((size_t) n + 1, sizeof(int));
    for (int i = 0; i < n; i++) if (!g->code || g->code[i] == s) q->rows[q->n++] = i;
    if (!q->n) continue;
    m++;
    q->level = s;
    q->name  = g->code ? g->levels[s] : "all";
    q->color = g->code ? l->pal[s] : l->one_color ? l->color[0] : d->fg;
    double *zi = doubles((size_t) q->n * (size_t) p), *wi = w ? doubles((size_t) q->n) : NULL;
    for (int k = 0; k < q->n; k++) {
      for (int j = 0; j < p; j++) zi[k + j * q->n] = z[q->rows[k] + j * n];
      if (w) wi[k] = w[q->rows[k]];
    }
    if (o->kind != OV_NONE) {
      q->has_region = p == 1 ? ov_interval(zi, q->n, o->kind, o->conf_level, wi, &q->region) : ov_ellipse(zi, q->n, o->kind, o->conf_level, wi, &q->region);
      if (!q->has_region) none[n_none++] = q->name;
    }
    if (o->hulls && p == 1 && q->n > 1) {
      q->hull   = doubles(2);
      q->n_hull = 2;
      q->hull[0] = q->hull[1] = zi[0];
      for (int k = 1; k < q->n; k++) { q->hull[0] = fmin(q->hull[0], zi[k]); q->hull[1] = fmax(q->hull[1], zi[k]); }
    }
    else if (o->hulls && p == 2) {
      int *at = (int *) mi_alloc((size_t) q->n + 2, sizeof(int));
      q->n_hull = ov_hull(zi, q->n, at);
      q->hull   = doubles(2 * (size_t) q->n_hull);
      for (int k = 0; k < q->n_hull; k++) { q->hull[k] = zi[at[k]]; q->hull[q->n_hull + k] = zi[q->n + at[k]]; }
    }
    if (o->spiders) q->has_center = ov_center(zi, q->n, p, o->spiders == 2, wi, q->center);
  }
  if (n_none)
    mi_warning("No %s for %s with fewer than %d samples or %s: %s.", p == 1 ? "interval" : "ellipse",
               n_none == 1 ? "1 group" : mi_text("%d groups", n_none), p == 1 ? 2 : 3, p == 1 ? "no spread" : "collinear points", mi_name_list(none, n_none));
  *n_out = m;
  return out;
}


//======================================================
// One plot: what is drawn, worked out before the device
// is opened, so that a mistake opens none.
//======================================================
typedef struct {
  const mi_node *x;
  int            n, k;            // Samples and axes.
  const double  *z;
  const opts_t  *o;
  int            axes[2];
  groups_t       g;
  look_t         l;
  const mi_node *cex, *lwd, *bg;
  const char    *main, *sub, *caption;
  int            shows_p, own_sub;   // own_sub: a test's, as it is.
  const char   **labels;          // Of the axes.
  double        *strip;           // One axis: each sample's strip, from 1.
  biplot_t       b;
  matrix_t       cen, con, tgt;   // Centroids, constraints and targets, on the axes.
  const char   **cen_labels, **cen_color;
  const char   **dash;            // Of the features' arrows, or NULL.
  int            n_groups;
  group_t       *group;
} plan_t;

// A matrix's two columns, times `mul` (or NULL).
static int on_axes (const mi_node *a, const int axes[2], const double *mul, matrix_t *out) {
  matrix_t m;
  if (!matrix_of(a, &m) || !m.n || m.p <= axes[0] || m.p <= axes[1]) { memset(out, 0, sizeof(*out)); return 0; }
  double *v = doubles(2 * (size_t) m.n);
  for (int j = 0; j < 2; j++) for (int i = 0; i < m.n; i++) v[i + j * m.n] = m.x[i + (size_t) axes[j] * m.n] * (mul ? mul[j] : 1);
  *out   = m;
  out->p = 2;
  out->x = v;
  return 1;
}

// ord_plot_biplot(): the constraints' arrows without those of factor levels
// whose centroids are drawn (vegan names both alike).
static void drop_levels (matrix_t *con, const matrix_t *cen) {
  double      *v = doubles(2 * (size_t) con->n);
  const char **rows = words(con->n);
  int          n = 0, *keep = (int *) mi_alloc((size_t) con->n + 1, sizeof(int));
  for (int i = 0; i < con->n; i++) {
    const char *nm = con->rows ? con->rows[i] : mi_text("%d", i + 1);
    mi_text_t   bare = { NULL, 0, 0 };
    for (const char *c = nm; *c; c++) if (*c != '`') mi_text_add(&bare, c, 1);
    mi_text_end(&bare);
    int drop = 0;
    for (int j = 0; j < cen->n && cen->rows; j++) drop |= strcmp(cen->rows[j], nm) == 0 || strcmp(cen->rows[j], bare.s) == 0;
    if (!drop) { keep[n] = i; rows[n++] = term_text(nm); }
  }
  for (int k = 0; k < n; k++) { v[k] = con->x[keep[k]]; v[n + k] = con->x[con->n + keep[k]]; }
  con->n    = n;
  con->x    = v;
  con->rows = rows;
}

// ord_plot_table_lty(): one line per table of rpca_joint(), and the caption that
// names them.
static const char *table_dashes (const mi_node *x, plan_t *p) {
  static const char *const DASH[] = { "solid", "dashed", "dotted", "dotdash", "longdash", "twodash" };
  const mi_node *load = attr_of(x, "loadings"), *tab = load ? attr_of(load, "table") : NULL, *lev = tab ? mi_node_attr(tab, "levels") : NULL;
  matrix_t       m;
  if (!lev || lev->n < 2 || tab->type != MI_T_INTEGER || !matrix_of(load, &m) || tab->n != (size_t) m.n) return NULL;
  char *seen = (char *) mi_alloc(lev->n, 1);
  memset(seen, 0, lev->n);
  p->dash = words(p->b.n_cols);
  for (int k = 0; k < p->b.n_cols; k++) {
    int t = tab->v.i[p->b.place[k]] - 1;
    p->dash[k] = DASH[t % 6];
    seen[t]    = 1;
  }
  const char *cap = "Arrows: ";
  int         any = 0;
  for (size_t t = 0; t < lev->n; t++) if (seen[t]) { cap = mi_text("%s%s%s (%s)", cap, any ? ", " : "", lev->v.s[t], DASH[t % 6]); any = 1; }
  return cap;
}

static void make_plan (const mi_node *x, const opts_t *o, const mi_node *arrows, const fig_dev_t *d, plan_t *p) {

  // The test samples of rpca_joint(): triangles, unless `pch` says otherwise.
  const mi_node *test = attr_of(x, "test");
  const char    *notes[12] = { caption_of(x) };
  int            n_test = 0;
  if (test && test->type == MI_T_LOGICAL && (int) test->n == p->n && !o->pch)
    for (int i = 0; i < p->n; i++) if (test->v.i[i] == 1) {
      n_test++;
      p->l.shape[i] = p->l.shape[i] == 1 ? 2 : p->l.shape[i] == 16 ? 17 : p->l.shape[i];
    }
  if (n_test) notes[1] = mi_text("Triangles: the %d test samples, projected on a scale of their own", n_test);

  if (!p->main) p->main = mi_own_title(x);
  if (!p->main) p->main = method_title(text_attr(x, "method"));
  if (!p->sub)  p->sub  = subtitle_of(x);
  p->labels = axis_labels(x, p->k);

  // The samples' weights (cca(), ca()): for the centres and covariances.
  const mi_node *w = attr_of(x, "weights");
  const double  *wt = w && mi_is_numeric(w) && (int) w->n == p->n && ((o->kind != OV_NONE && o->kind != OV_DATA_T && o->kind != OV_EHULL) || o->spiders) ? mi_doubles(w) : NULL;
  for (int i = 0; wt && i < p->n; i++) if (!mi_isfinite(wt[i]) || wt[i] <= 0) wt = NULL;

  if (p->k == 1) {
    int *place = (int *) mi_alloc((size_t) p->g.n_levels + 1, sizeof(int)), m = 0;
    for (int j = 0; j < p->g.n_levels; j++) if (p->g.used[j]) place[j] = ++m;
    p->strip = doubles((size_t) p->n);
    for (int i = 0; i < p->n; i++) p->strip[i] = p->g.code ? place[p->g.code[i]] : 1;
    p->group = read_overlays(p->z, p->n, 1, &p->g, &p->l, o, wt, d, &p->n_groups);
    for (int q = 0; q < p->n_groups; q++) p->group[q].level = p->g.code ? place[p->group[q].level] : 1;
    overlay_notes(o, wt != NULL, "intervals", notes + 2);
    p->caption = fig_notes(notes, 6);
    return;
  }

  read_biplot(x, p->z, p->n, p->axes, o, arrows, d->ascii, &p->b);
  p->group = read_overlays(p->b.rows, p->n, 2, &p->g, &p->l, o, wt, d, &p->n_groups);
  const char *subs[2] = { p->sub, p->b.sub };
  if (!p->own_sub) p->sub = fig_notes(subs, 2);
  notes[2] = p->b.caption;
  if (p->b.style == ST_ARROWS && p->b.n_cols && !arrows) notes[3] = table_dashes(x, p);
  overlay_notes(o, wt != NULL, "ellipses", notes + 4);
  p->caption = fig_notes(notes, 8);

  if (o->centroids && on_axes(attr_of(x, "centroids"), p->axes, p->b.row_mul, &p->cen)) {
    p->cen_labels = words(p->cen.n);
    p->cen_color  = words(p->cen.n);
    centroid_labels(x, &p->cen, &p->g, &p->l, p->cen_labels, p->cen_color);
  }
  if (o->biplot && on_axes(attr_of(x, "biplot"), p->axes, p->b.row_mul, &p->con)) {
    matrix_t cen;
    if (!o->centroids || !matrix_of(attr_of(x, "centroids"), &cen)) memset(&cen, 0, sizeof(cen));
    drop_levels(&p->con, &cen);
  }
  if (o->target) on_axes(attr_of(x, "target"), p->axes, NULL, &p->tgt);
}


//======================================================
// Drawing it.
//======================================================
static void widen (double r[2], const double *v, int n, double by) {
  for (int i = 0; v && i < n; i++) if (mi_isfinite(v[i] * by)) { r[0] = fmin(r[0], v[i] * by); r[1] = fmax(r[1], v[i] * by); }
}

static void draw_samples (fig_t *f, const plan_t *p, const double *x, const double *y) {
  const mi_node *cex = p->cex && mi_is_numeric(p->cex) ? p->cex : NULL, *lwd = p->lwd && mi_is_numeric(p->lwd) ? p->lwd : NULL;
  const char   **fill = NULL;
  if (p->bg && p->bg->type == MI_T_STRING && p->bg->n) {
    fill = words((int) p->bg->n);
    for (size_t k = 0; k < p->bg->n; k++) fill[k] = fig_color(p->bg->v.s[k]);
  }
  fig_mark(f, "points", "samples", FIG_DATA, 1, "x", fig_vec(x, p->n), "y", fig_vec(y, p->n),
           "shape", fig_ints(p->l.shape, p->n), "size", cex ? fig_dbls(mi_doubles(cex), (int) cex->n) : mi_dbl(1),
           "color", fig_strs(p->l.color, p->n), "fill", fill ? fig_strs(fill, (int) p->bg->n) : NULL,
           "width", lwd ? fig_dbls(mi_doubles(lwd), (int) lwd->n) : mi_dbl(1), NULL);
}

static void draw_polygon (fig_t *f, const char *role, const double *xy, int n, const char *color, const char *fill, double width) {
  fig_mark(f, "polygon", role, FIG_DATA, 1, "x", fig_vec(xy, n), "y", fig_vec(xy + n, n), "color", color ? mi_string(color) : NULL,
           "fill", fill ? mi_string(fill) : NULL, "width", mi_dbl(width), NULL);
}

static void draw_segments (fig_t *f, const char *role, int n, const double *x0, const double *y0, const double *x1, const double *y1,
                           const char *color, double width) {
  fig_mark(f, "segments", role, FIG_DATA, 1, "x", fig_vec(x0, n), "y", fig_vec(y0, n), "x1", fig_vec(x1, n), "y1", fig_vec(y1, n),
           "color", mi_string(color), "width", mi_dbl(width), NULL);
}

// Arrows of the rows `a` (n x 2) from `from`, or the origin; only those of at
// least 1/100 inch (plot_arrow_keep()). Returns how many, their places in `keep`.
static int long_enough (const fig_t *f, const double *from, const double *a, int n, int *keep) {
  int m = 0;
  for (int i = 0; i < n; i++) {
    double dx = fig_x(f, a[i]) - fig_x(f, from ? from[i] : 0), dy = fig_y(f, a[n + i]) - fig_y(f, from ? from[n + i] : 0);
    double len = sqrt(dx * dx + dy * dy);
    if (mi_isfinite(len) && len >= 0.01) keep[m++] = i;
  }
  return m;
}

static void draw_arrows (fig_t *f, const char *role, const double *from, const double *a, int n, const int *keep, int m,
                         const char *const *color, const char *const *dash, double head) {
  if (!m) return;
  double      *v = doubles(4 * (size_t) m);
  const char **c = words(m), **d = words(m);
  for (int k = 0; k < m; k++) {
    int i = keep[k];
    v[k]         = from ? from[i] : 0;
    v[m + k]     = from ? from[n + i] : 0;
    v[2 * m + k] = a[i];
    v[3 * m + k] = a[n + i];
    c[k] = color[i];
    if (dash) d[k] = dash[i];
  }
  fig_mark(f, "segments", role, FIG_DATA, 1, "x", from ? fig_vec(v, m) : fig_dbls(v, m), "y", from ? fig_vec(v + m, m) : fig_dbls(v + m, m),
           "x1", fig_vec(v + 2 * m, m), "y1", fig_vec(v + 3 * m, m), "color", fig_strs(c, m), "width", mi_dbl(1),
           "dash", dash ? fig_strs(d, m) : NULL, "head", mi_dbl(head), "head_angle", mi_dbl(30), "ends", mi_int(2), NULL);
}

// The features (ord_plot_loadings()): points, or arrows with their names, which
// clear the labels `taken`. With `few`, only those whose names have room: clear
// of the others, beside their arrows, and a fifth of the plot region between them.
static void draw_features (fig_t *f, const plan_t *p, const fig_boxes_t *taken, int few) {
  const biplot_t *b = &p->b;
  int n = b->n_cols, tips = b->style != ST_POINTS, m, l = 0, *keep = (int *) mi_alloc(2 * (size_t) n + 2, sizeof(int)), *named = keep + n + 1;
  if (tips) m = long_enough(f, NULL, b->cols, n, keep);
  else for (m = 0; m < n; m++) keep[m] = m;
  double      *v = doubles(2 * (size_t) n);
  const char **names = words(n), **color = words(n);
  for (int k = 0; k < m; k++) if (b->label[keep[k]]) named[l++] = keep[k];
  for (int k = 0; k < l; k++) { v[k] = b->cols[named[k]]; v[l + k] = b->cols[n + named[k]]; names[k] = b->names[named[k]]; color[k] = b->color[named[k]]; }
  fig_placed_t pl;
  fig_place(f, v, v + l, names, l, 0.8, 1, tips, taken, &pl);
  if (few) {
    double r[4], area = 0;
    char  *out = (char *) mi_alloc((size_t) n + 1, 1);
    int    j = 0;
    fig_region(f, r);
    memset(out, 0, (size_t) n + 1);
    for (int k = 0; k < l; k++) {
      int room = pl.clear[k] && !pl.far[k];
      if (room) area += (pl.box[k].x1 - pl.box[k].x0) * (pl.box[k].y1 - pl.box[k].y0);
      if (!room || !(area <= 0.2 * (r[1] - r[0]) * (r[3] - r[2]))) { out[named[k]] = 1; continue; }
      pl.px[j] = pl.px[k]; pl.py[j] = pl.py[k]; pl.x[j] = pl.x[k]; pl.y[j] = pl.y[k];
      pl.labels[j] = pl.labels[k]; pl.far[j] = pl.far[k]; color[j++] = color[k];
    }
    pl.n = j;
    j = 0;
    for (int k = 0; k < m; k++) if (!out[keep[k]]) keep[j++] = keep[k];
    m = j;
  }
  if (tips) draw_arrows(f, "features", NULL, b->cols, n, keep, m, b->color, p->dash, b->style == ST_RAYS ? 0.06 : 0.08);
  else if (m) {
    double      *w = doubles(2 * (size_t) m);
    const char **c = words(m);
    for (int k = 0; k < m; k++) { w[k] = b->cols[keep[k]]; w[m + k] = b->cols[n + keep[k]]; c[k] = b->color[keep[k]]; }
    fig_mark(f, "points", "features", FIG_DATA, 1, "x", fig_vec(w, m), "y", fig_vec(w + m, m), "shape", mi_int(4), "size", mi_dbl(1),
             "color", fig_strs(c, m), "width", mi_dbl(1), NULL);
  }
  if (pl.n) fig_draw_placed(f, "features", &pl, color);
}

static void draw_links (fig_t *f, const biplot_t *b) {
  int          m = b->n_links;
  double      *v = doubles(6 * (size_t) m);
  const char **lab = words(m), **color = words(m);
  for (int k = 0; k < m; k++) {
    double x0 = b->cols[b->from[k]], y0 = b->cols[b->n_cols + b->from[k]], x1 = b->cols[b->to[k]], y1 = b->cols[b->n_cols + b->to[k]];
    v[k] = x0; v[m + k] = y0; v[2 * m + k] = x1; v[3 * m + k] = y1;
    v[4 * m + k] = (x0 + x1) / 2;
    v[5 * m + k] = (y0 + y1) / 2;
    lab[k]   = mi_text("%.2g", sqrt((x0 - x1) * (x0 - x1) + (y0 - y1) * (y0 - y1)));
    color[k] = FIG_HIGHLIGHT;
  }
  fig_mark(f, "segments", "links", FIG_DATA, 1, "x", fig_vec(v, m), "y", fig_vec(v + m, m), "x1", fig_vec(v + 2 * m, m), "y1", fig_vec(v + 3 * m, m),
           "color", mi_string(FIG_HIGHLIGHT), "width", mi_dbl(1), "dash", mi_string("dashed"), NULL);
  fig_label(f, "links", v + 4 * m, v + 5 * m, lab, m, color, 0.75, 1);
}

// The groups' outlines: spiders, then hulls, then ellipses, over the points.
static void draw_groups (fig_t *f, const plan_t *p) {
  for (int q = 0; q < p->n_groups; q++) {
    const group_t *g = &p->group[q];
    if (!g->has_center) continue;
    double *v = doubles(2 * (size_t) g->n);
    for (int k = 0; k < g->n; k++) { v[k] = p->b.rows[g->rows[k]]; v[g->n + k] = p->b.rows[p->n + g->rows[k]]; }
    fig_mark(f, "segments", "spider", FIG_DATA, 1, "x", fig_vec(v, g->n), "y", fig_vec(v + g->n, g->n), "x1", mi_dbl(g->center[0]), "y1", mi_dbl(g->center[1]),
             "color", mi_string(g->color), "width", mi_dbl(1), NULL);
  }
  for (int q = 0; q < p->n_groups; q++) {
    const group_t *g = &p->group[q];
    if (g->n_hull >= 3) draw_polygon(f, "hull", g->hull, g->n_hull, g->color, NULL, 1);
    else if (g->n_hull == 2) draw_segments(f, "hull", 1, g->hull, g->hull + 2, g->hull + 1, g->hull + 3, g->color, 1);
  }
  for (int q = 0; q < p->n_groups; q++)
    if (p->group[q].has_region) draw_polygon(f, "ellipse", p->group[q].region.xy, OV_POINTS, p->group[q].color, NULL, 1.5);
}

// The same on one axis: boxes round the strips, lines to the centres, and bars
// beside them (plot_overlay_strips()).
static void draw_strips (fig_t *f, const plan_t *p) {
  for (int q = 0; q < p->n_groups; q++) {
    const group_t *g = &p->group[q];
    double         x = g->level;
    if (g->n_hull)
      fig_mark(f, "rect", "hull", FIG_DATA, 1, "x", mi_dbl(x - 0.12), "y", mi_dbl(g->hull[0]), "x1", mi_dbl(x + 0.12), "y1", mi_dbl(g->hull[1]),
               "color", mi_string(g->color), "fill", p->o->fill > 0 ? mi_string(fig_fade(g->color, p->o->fill)) : NULL, "width", mi_dbl(1), NULL);
    if (g->has_center) {
      double *v = doubles((size_t) g->n), y = g->center[0], x0 = x - 0.2, x1 = x + 0.2;
      for (int k = 0; k < g->n; k++) v[k] = p->z[g->rows[k]];
      fig_mark(f, "segments", "spider", FIG_DATA, 1, "x", mi_dbl(x), "y", fig_vec(v, g->n), "x1", mi_dbl(x), "y1", mi_dbl(y),
               "color", mi_string(g->color), "width", mi_dbl(1), NULL);
      draw_segments(f, "spider", 1, &x0, &y, &x1, &y, g->color, 2);
    }
    if (g->has_region) {
      const double *r = g->region.range;
      double        v[4][3] = { { x + 0.25, x + 0.21, x + 0.21 }, { r[0], r[0], r[1] }, { x + 0.25, x + 0.29, x + 0.29 }, { r[1], r[0], r[1] } };
      draw_segments(f, "ellipse", 3, v[0], v[1], v[2], v[3], g->color, 1.5);
    }
  }
}

static void draw_plan (fig_t *f, const plan_t *p, const fig_args_t *user) {

  const opts_t *o    = p->o;
  fig_args_t    a    = *user;
  const char   *text[FIG_N_TEXTS];
  fig_frame_t   fr;
  fig_legend_t  legend;
  double        xlim[2] = { INFINITY, -INFINITY }, ylim[2] = { INFINITY, -INFINITY };
  int           strips = p->k == 1, has_legend = 0;

  if (f->seen && p->shows_p) f->seen->seen_p = 1;
  // The legend, outside the plot: of the groups, or of a gradient's values. (The
  // strips of one axis name their groups themselves.)
  if (o->legend && ((p->g.code && !strips) || p->g.values)) {
    has_legend = fig_legend_layout(f, o->legend == 1, p->l.legend, p->l.n_legend, p->g.title, 0.8, &legend);
    legend.color   = p->l.legend_color;
    legend.shape   = p->l.legend_shape;
    legend.n_shape = p->l.n_legend;
    if (f->seen && !f->seen->plain) { f->seen->has_legend = has_legend; f->seen->legend = legend; has_legend = 0; }
  }
  double right = has_legend && legend.right ? legend.w : 0, bottom = has_legend && !legend.right ? legend.h : 0;

  text[FIG_MAIN]    = a.has[FIG_MAIN]    ? a.text[FIG_MAIN]    : p->main;
  text[FIG_SUB]     = a.has[FIG_SUB]     ? a.text[FIG_SUB]     : p->sub;
  text[FIG_CAPTION] = a.has[FIG_CAPTION] ? a.text[FIG_CAPTION] : p->caption;
  text[FIG_XLAB]    = a.has[FIG_XLAB]    ? a.text[FIG_XLAB]    : strips ? NULL : p->labels[p->axes[0]];
  text[FIG_YLAB]    = a.has[FIG_YLAB]    ? a.text[FIG_YLAB]    : p->labels[strips ? 0 : p->axes[1]];

  if (strips) {
    double     *at   = doubles((size_t) p->l.n_legend);
    fig_cats_t  cats = { at, p->l.legend, p->l.n_legend };
    for (int k = 0; k < cats.n; k++) at[k] = k + 1;
    xlim[0] = 0.5;
    xlim[1] = 1.5;
    for (int i = 0; i < p->n; i++) xlim[1] = fmax(xlim[1], p->strip[i] + 0.5);
    widen(ylim, p->z, p->n, 1);
    for (int q = 0; q < p->n_groups; q++) {
      if (p->group[q].has_region) widen(ylim, p->group[q].region.range, 2, 1);
      if (p->group[q].has_center) widen(ylim, p->group[q].center, 1, 1);
    }
    if (!(ylim[1] >= ylim[0])) mi_input_error("x", NULL, "`x` has no samples to plot.");
    if (!p->g.code) a.x_axis = 0;
    if (a.has_xlim) memcpy(xlim, a.xlim, sizeof(xlim));
    if (a.has_ylim) memcpy(ylim, a.ylim, sizeof(ylim));
    fig_frame(f, &a, text, xlim, ylim, p->g.code ? &cats : NULL, right, bottom, &fr);
    fig_window(f, xlim, ylim, a.has_asp ? a.asp : NAN);
    if (a.draw_points) draw_samples(f, p, p->strip, p->z);
    fig_axes(f, &a, &fr);
    fig_annotate(f, &fr);
    draw_strips(f, p);
    if (has_legend) fig_legend_draw(f, &legend);
    return;
  }

  // The plot holds the samples, centroids, targets, and the features drawn
  // where they are (rays with room for their names).
  const biplot_t *b = &p->b;
  double         *lim[2] = { xlim, ylim };
  for (int j = 0; j < 2; j++) {
    widen(lim[j], b->rows + j * p->n, p->n, 1);
    if (p->cen.n) widen(lim[j], p->cen.x + j * p->cen.n, p->cen.n, 1);
    if (p->tgt.n) widen(lim[j], p->tgt.x + j * p->tgt.n, p->tgt.n, 1);
    if (b->style != ST_ARROWS && b->n_cols) widen(lim[j], b->cols + j * b->n_cols, b->n_cols, b->style == ST_RAYS ? 1.1 : 1);
    for (int q = 0; q < p->n_groups; q++) {
      if (p->group[q].has_region) widen(lim[j], p->group[q].region.xy + j * OV_POINTS, OV_POINTS, 1);
      if (p->group[q].has_center) widen(lim[j], p->group[q].center + j, 1, 1);
    }
  }
  if (!(xlim[1] >= xlim[0]) || !(ylim[1] >= ylim[0])) mi_input_error("x", NULL, "`x` has no samples to plot.");
  // In a small panel, names above the highest points would reach its title.
  if (f->facet && (p->cen.n || b->n_cols || p->con.n)) ylim[1] += 0.12 * (ylim[1] - ylim[0]);
  if (a.has_xlim) memcpy(xlim, a.xlim, sizeof(xlim));
  if (a.has_ylim) memcpy(ylim, a.ylim, sizeof(ylim));

  fig_frame(f, &a, text, xlim, ylim, NULL, right, bottom, &fr);
  fig_window(f, xlim, ylim, a.has_asp ? a.asp : 1);
  int under = 0;   // Fills go under the points.
  for (int q = 0; q < p->n_groups; q++) under |= o->fill > 0 && (p->group[q].has_region || p->group[q].n_hull >= 3);
  if (a.draw_points && !under) draw_samples(f, p, b->rows, b->rows + p->n);
  fig_axes(f, &a, &fr);
  fig_annotate(f, &fr);
  if (under) {
    for (int q = 0; q < p->n_groups; q++) {
      const group_t *g = &p->group[q];
      const char    *c = fig_fade(g->color, o->fill);
      if (g->n_hull >= 3) draw_polygon(f, "hull", g->hull, g->n_hull, NULL, c, 1);
      if (g->has_region)  draw_polygon(f, "ellipse", g->region.xy, OV_POINTS, NULL, c, 1);
    }
    if (a.draw_points) draw_samples(f, p, b->rows, b->rows + p->n);
  }

  int *keep = (int *) mi_alloc((size_t) p->n + (size_t) p->con.n + 1, sizeof(int));
  if (p->tgt.n) {
    const char **c = words(p->n);
    for (int i = 0; i < p->n; i++) c[i] = FIG_MUTED;
    draw_arrows(f, "target", b->rows, p->tgt.x, p->n, keep, long_enough(f, b->rows, p->tgt.x, p->n, keep), c, NULL, 0.05);
  }
  draw_groups(f, p);

  // The names, each clear of the others: the centroids' first, then the
  // constraints', then the features', where these leave room.
  fig_boxes_t  taken = { NULL, 0, 0 };
  fig_placed_t cen, con;
  int          m = 0;
  double      *tip = doubles(2 * (size_t) p->con.n);
  if (p->cen.n) {
    fig_place(f, p->cen.x, p->cen.x + p->cen.n, p->cen_labels, p->cen.n, 0.85, 2, 0, NULL, &cen);
    for (int k = 0; k < cen.n; k++) fig_boxes_add(&taken, cen.box[k]);
    for (int k = 0; k < cen.n; k++) {
      double    x = fig_x(f, p->cen.x[k]), y = fig_y(f, p->cen.x[p->cen.n + k]);
      fig_box_t mark = { x - 0.06, x + 0.06, y - 0.06, y + 0.06 };
      fig_boxes_add(&taken, mark);
    }
  }
  if (p->con.n) {
    double ext[4];
    extents(b->rows, p->n, ext);
    double mul = arrow_mul(p->con.x, p->con.n, ext);
    for (int k = 0; k < 2 * p->con.n; k++) tip[k] = p->con.x[k] * mul;
    m = long_enough(f, NULL, tip, p->con.n, keep);
    double      *v = doubles(2 * (size_t) m);
    const char **names = words(m);
    for (int k = 0; k < m; k++) { v[k] = tip[keep[k]]; v[m + k] = tip[p->con.n + keep[k]]; names[k] = p->con.rows[keep[k]]; }
    fig_place(f, v, v + m, names, m, 0.8, 1, 1, &taken, &con);
    for (int k = 0; k < m; k++) fig_boxes_add(&taken, con.box[k]);
  }
  if (b->n_cols) draw_features(f, p, &taken, o->few && f->facet);
  if (b->n_links) draw_links(f, b);
  if (m) {
    const char **c = words(p->con.n);
    for (int k = 0; k < p->con.n; k++) c[k] = FIG_HIGHLIGHT;
    draw_arrows(f, "constraints", NULL, tip, p->con.n, keep, m, c, NULL, 0.08);
    fig_draw_placed(f, "constraints", &con, c);
  }
  if (p->cen.n) {
    fig_mark(f, "points", "centroids", FIG_DATA, 1, "x", fig_vec(p->cen.x, p->cen.n), "y", fig_vec(p->cen.x + p->cen.n, p->cen.n), "shape", mi_int(3),
             "size", mi_dbl(1.2), "color", fig_strs(p->cen_color, p->cen.n), "width", mi_dbl(2), NULL);
    fig_draw_placed(f, "centroids", &cen, p->cen_color);
  }
  if (has_legend) fig_legend_draw(f, &legend);
}


//======================================================
// What a result of each kind gives to draw.
//======================================================
typedef struct { const mi_node *x; const char *main, *sub; int shows_p; } source_t;

static const char *p_text (double p) {
  const char *t = fig_p(p);
  return t[0] == '<' ? t : mi_text("= %s", t);
}

// A coinertia() result: both tables' scores at unit variance, with the
// samples' weights, the second's as the target.
static void coinertia_source (const mi_node *x, double p_adjusted, source_t *s) {
  const mi_node *sx = mi_node_get(x, "x_scores"), *sy = mi_node_get(x, "y_scores"), *w = sx ? attr_of(sx, "weights") : NULL, *t = mi_node_get(x, "test");
  matrix_t       m[2];
  if (!sx || !sy || !matrix_of(sx, &m[0]) || !matrix_of(sy, &m[1])) mi_input_error("x", NULL, "`x` has lost its scores: use the result as returned.");
  mi_node *v[2];
  for (int k = 0; k < 2; k++) {
    int     n = m[k].n;
    double *z = doubles((size_t) n * (size_t) m[k].p);
    for (int j = 0; j < m[k].p; j++) {
      double sum = 0;
      for (int i = 0; i < n; i++) sum += (w ? mi_doubles(w)[i] : 1.0 / n) * (m[k].x[i + j * n] * m[k].x[i + j * n]);
      for (int i = 0; i < n; i++) z[i + j * n] = m[k].x[i + j * n] / sqrt(sum);
    }
    const mi_node *dn = mi_node_attr(k ? sy : sx, "dimnames");
    v[k] = mi_named_matrix(z, n, m[k].p, dn && dn->n == 2 ? dn->v.list[0] : NULL, dn && dn->n == 2 ? dn->v.list[1] : NULL);
  }
  mi_set(v[0], "method", mi_string("coinertia"));
  mi_set(v[0], "eig",  (mi_node *) attr_of(sx, "eig"));
  mi_set(v[0], "prop", (mi_node *) attr_of(sx, "prop"));
  mi_set(v[0], "target", v[1]);
  mi_set(v[0], "unit_variance", mi_flag(1));
  s->x    = v[0];
  s->main = mi_own_title(x);
  s->sub  = mi_text("RV = %s", fig_num(mi_node_get(x, "rv") ? mi_doubles(mi_node_get(x, "rv"))[0] : NAN));
  if (t && t->type == MI_T_LIST && t->n) {
    const mi_node *own = mi_node_get(t, "p_value");
    double         p   = !mi_isnan(p_adjusted) ? p_adjusted : own && own->n ? mi_doubles(own)[0] : NAN;
    s->sub     = mi_text("%s, p = %s", s->sub, fig_p(p));
    s->shows_p = 1;
  }
}

static double element (const mi_node *x, const char *name) {
  const mi_node *v = mi_node_get(x, name);
  return v && v->n && mi_doubles(v) ? mi_doubles(v)[0] : NAN;
}

static void source_of (const mi_node *x, double p_adjusted, source_t *s) {
  memset(s, 0, sizeof(*s));
  const mi_node *kind = mi_node_get(mi_node_attr(x, ".mieco"), "kind"), *stat;
  const char    *k    = kind && kind->type == MI_T_STRING && kind->n ? kind->v.s[0] : "ord";
  s->x = x;
  if (strcmp(k, "coinertia") == 0) coinertia_source(x, p_adjusted, s);
  else if (strcmp(k, "procrustes_test") == 0) {   // test_title(), test_subtitle()
    double p = mi_isnan(p_adjusted) ? element(x, "p_value") : p_adjusted, n_perm = element(x, "n_perm"), z = element(x, "z");
    s->x    = mi_node_get(x, "procrustes");
    s->main = mi_own_title(x) ? mi_own_title(x) : k;
    stat    = mi_node_get(x, "statistic");
    const mi_node *nm = stat ? mi_node_attr(stat, "names") : NULL;
    s->sub = mi_text("%s = %s", nm && nm->type == MI_T_STRING && nm->v.s[0] ? nm->v.s[0] : "", fig_num(element(x, "statistic")));
    if (n_perm > 0 || !mi_isnan(p)) { s->sub = mi_text("%s, p %s", s->sub, p_text(p)); s->shows_p = 1; }
    if (n_perm > 0 && !mi_isnan(z)) s->sub = mi_text("%s, z = %s", s->sub, fig_num(z));
  }
}

// What the plan of `s` needs before make_plan(): its coordinates.
static void read_source (const source_t *s, plan_t *p, const char *const **rows) {
  matrix_t m;
  if (!s->x || !matrix_of(s->x, &m)) mi_input_error("x", NULL, "`x` must be an ordination.");
  p->x = s->x;
  p->n = m.n;
  p->k = m.p;
  p->z = m.x;
  p->main    = s->main;
  p->sub     = s->sub;
  p->shows_p = s->shows_p;
  p->own_sub = s->sub != NULL;
  if (p->k == 0) mi_input_error("x", NULL, "`x` has no axes to plot.");
  *rows = m.rows;
}

static void check_axes (const opts_t *o, plan_t *p) {
  if (p->k > 1 && (!o->axes_ok || o->axes[0] >= p->k || o->axes[1] >= p->k))
    mi_input_error("axes", NULL, "`axes` must be two different axis numbers from 1 to %d.", p->k);
  p->axes[0] = o->axes[0];
  p->axes[1] = o->axes[1];
}


//======================================================
// A split result.
//======================================================
typedef struct { plan_t *plan; } split_t;

static void draw_level (fig_t *f, int level, const fig_args_t *a, void *ctx) {
  draw_plan(f, &((split_t *) ctx)->plan[level], a);
}

static const mi_node *only (const mi_node *x, const int *rows, int n, int all) {
  return x && (int) x->n == all && all > 1 ? mi_take(x, rows, n) : x;
}

// panel_choice() and split_pick(): the levels to draw.
static const int *panels_of (const mi_node *args, const char *const *names, int n, const char *by, int *n_shown, int *of) {
  const mi_node *x = given(args, "panels"), *m = mi_node_get(args, "max_panels");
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
static int union_of (const mi_node *const *own, int n, const mi_node *orders, const char ***out) {
  mi_names_t all = { NULL, 0, 0 };
  for (int k = 0; k < n; k++) for (size_t j = 0; own[k] && j < own[k]->n; j++) if (own[k]->v.s[j]) mi_names_add(&all, own[k]->v.s[j]);
  const char **s = words(all.n);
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

static const char *adjusted_by (const char *m) {   // p_adjust_name()
  static const char *const NAMES[][2] = { { "holm", "Holm's method" }, { "hochberg", "Hochberg's method" }, { "hommel", "Hommel's method" },
    { "bonferroni", "Bonferroni" }, { "BH", "Benjamini-Hochberg" }, { "fdr", "Benjamini-Hochberg" }, { "BY", "Benjamini-Yekutieli" } };
  for (int k = 0; k < 7; k++) if (strcmp(NAMES[k][0], m) == 0) return NAMES[k][1];
  return m;
}

static mi_node *split_scatter (const mi_node *x, opts_t *o, fig_dev_t *d) {

  const mi_node *info = attr_of(x, "split"), *fits = attr_of(x, "fits"), *lev = info ? mi_node_get(info, "levels") : NULL;
  if (!lev || lev->type != MI_T_LIST || !lev->n || !fits) mi_input_error("x", NULL, "`x` has lost its `split` attribute: use the result as returned.");
  const mi_node *tested = mi_node_get(lev, "tested"), *reason = mi_node_get(lev, "reason"), *size = mi_node_get(lev, "n_samples");
  const mi_node *smp = mi_node_get(info, "samples"), *by = given(info, "by"), *adjust = given(info, "p_adjust"), *scope = given(info, "adjust");
  int            n = (int) lev->v.list[0]->n, all = smp ? (int) smp->n : 0;
  if (!tested || tested->type != MI_T_LOGICAL || (int) tested->n != n || !smp) mi_input_error("x", NULL, "`x` has lost its `split` attribute: use the result as returned.");
  const char   **names = mi_labels(lev->v.list[0]), **sample_of = smp ? mi_labels(smp) : NULL;
  const mi_node *sn = smp ? mi_node_attr(smp, "names") : NULL;
  const char *const *labels = sn && sn->type == MI_T_STRING ? sn->v.s : NULL;

  fig_levels_t lv;
  memset(&lv, 0, sizeof(lv));
  lv.n        = n;
  lv.name     = names;
  lv.by       = by && by->type == MI_T_STRING ? by->v.s[0] : NULL;
  lv.untested = adjust ? "Not tested" : "No result";
  lv.note     = "each panel is an ordination of its own, whose axes have an arbitrary direction";
  lv.shown    = panels_of(o->args, names, n, lv.by, &lv.n_shown, &lv.of);
  const mi_node *share = given(o->args, "shared_axes");
  if (share) {
    const char *s = share->type == MI_T_STRING && share->n == 1 ? share->v.s[0] : NULL;
    if (!s || !is_method(s, "both x y none")) mi_input_error("shared_axes", NULL, "`shared_axes` must be 'both', 'x', 'y' or 'none'.");
    lv.share_x = strcmp(s, "both") == 0 || strcmp(s, "x") == 0;
    lv.share_y = strcmp(s, "both") == 0 || strcmp(s, "y") == 0;
  }
  int n_tested = 0;
  for (int k = 0; k < n; k++) n_tested += tested->v.i[k] == 1;
  if (adjust && adjust->type == MI_T_STRING && adjust->v.s[0]) {   // split_adjust_text()
    const char *m = adjust->v.s[0];
    if (strcmp(m, "none") == 0) lv.p_note = "p-values not adjusted";
    else if (scope && scope->type == MI_T_STRING && scope->v.s[0] && strcmp(scope->v.s[0], "level") == 0) lv.p_note = mi_text("p-values adjusted by %s within each level", adjusted_by(m));
    else lv.p_note = mi_text("p-values adjusted by %s over the %s%s", adjusted_by(m), n_tested != 1 ? mi_text("%d levels", n_tested) : "level", n_tested < n ? " tested" : "");
  }

  int                *ok     = (int *) mi_alloc((size_t) n, sizeof(int)), any = 0;
  const char        **why    = words(n);
  source_t           *source = (source_t *) mi_alloc((size_t) n, sizeof(source_t));
  int               **rows   = (int **) mi_alloc((size_t) n, sizeof(int *));
  const mi_node     **levels = (const mi_node **) mi_alloc((size_t) n, sizeof(mi_node *)), *padj = mi_node_get(x, "p_adjusted");
  split_t             ctx    = { (plan_t *) mi_alloc((size_t) n, sizeof(plan_t)) };
  int                *drawn  = (int *) mi_alloc((size_t) all + 1, sizeof(int)), n_drawn = 0, n_own = 0;
  char               *shown  = (char *) mi_alloc((size_t) n, 1);
  memset(shown, 0, (size_t) n);
  memset(ctx.plan, 0, (size_t) n * sizeof(plan_t));
  for (int k = 0; k < lv.n_shown; k++) shown[lv.shown[k]] = 1;

  for (int k = 0; k < n; k++) {
    const mi_node *fit = tested->v.i[k] == 1 ? mi_node_get(fits, names[k]) : NULL;
    plan_t        *p   = &ctx.plan[k];
    ok[k]     = fit && fit->type != MI_T_NULL && shown[k];
    levels[k] = NULL;
    why[k]    = mi_text("%s: %s", lv.untested, reason && reason->type == MI_T_STRING && reason->v.s[k] ? reason->v.s[k] : "");
    if (!ok[k]) continue;
    const char *const *own;
    source_of(fit, padj && padj->n == (size_t) n ? mi_doubles(padj)[k] : NAN, &source[k]);
    read_source(&source[k], p, &own);
    p->o = o;
    any |= p->k > 1;
    // Its samples among all of them, in its own order.
    if (labels && own) (void) mi_match_names(own, p->n, labels, all, &rows[k]);
    else {
      rows[k] = (int *) mi_alloc((size_t) p->n + 1, sizeof(int));
      for (int i = 0, j = 0; i < all && j < p->n; i++) if (sample_of[i] && strcmp(sample_of[i], names[k]) == 0) rows[k][j++] = i;
    }
    for (int i = 0; i < p->n; i++) if (n_drawn < all) drawn[n_drawn++] = rows[k][i];
    const mi_node *g = attr_of(p->x, "groups");
    if (g && mi_node_inherits(g, "factor")) { levels[k] = mi_node_attr(g, "levels"); n_own++; }
  }

  // The samples' groups: the user's, for every sample there was, or else for
  // those that the analysis used; or the method's own.
  groups_t g;
  memset(&g, 0, sizeof(g));
  mi_formula_err_t err = { 0 };
  if (o->groups) {
    if (read_groups(NULL, labels, all, o, &g, &err)) {
      mi_formula_err_t two = { 0 };
      groups_t         part;
      int             *kept = (int *) mi_alloc((size_t) all + 1, sizeof(int)), m = 0;
      const char     **some = words(all);
      for (int i = 0; i < all; i++) if (sample_of[i]) { if (labels) some[m] = labels[i]; kept[m++] = i; }
      if (m == all || read_groups(NULL, labels ? some : NULL, m, o, &part, &two)) mi_formula_raise(&err);
      g   = part;
      g.n = all;
      double *v = part.values ? doubles((size_t) all) : NULL;
      int    *c = part.code ? (int *) mi_alloc((size_t) all + 1, sizeof(int)) : NULL;
      for (int i = 0; i < all; i++) { if (v) v[i] = MI_NA_REAL; if (c) c[i] = 0; }
      for (int j = 0; j < m; j++) { if (v) v[kept[j]] = part.values[j]; if (c) c[kept[j]] = part.code[j]; }
      g.values = v;
      g.code   = c;
    }
  }
  else if (n_own) {
    g.n        = all;
    g.code     = (int *) mi_alloc((size_t) all + 1, sizeof(int));
    g.n_levels = union_of(levels, n, mi_node_get(info, "orders"), &g.levels);
    memset(g.code, 0, ((size_t) all + 1) * sizeof(int));
    for (int k = 0; k < n; k++) if (levels[k]) {
      int *at;
      (void) mi_match_names(levels[k]->v.s, (int) levels[k]->n, g.levels, g.n_levels, &at);
      const mi_node *own = attr_of(ctx.plan[k].x, "groups");
      for (int i = 0; i < ctx.plan[k].n; i++) if (own->v.i[i] != MI_NA_INT) g.code[rows[k][i]] = at[own->v.i[i] - 1];
    }
  }
  int grouped = g.code || g.values;
  if (grouped) set_used(&g, drawn, n_drawn);

  if (o->arrows && !attr_of(o->arrows, "split"))
    mi_input_error("arrows", NULL, "`arrows` must be the result of ord_biplot() for this split ordination: arrows for the axes of each level.");
  const mi_node *more = o->arrows ? attr_of(o->arrows, "fits") : NULL;

  fig_args_t a;
  fig_args_read(o->args, d, &a);
  for (int k = 0; k < n; k++) if (ok[k]) {
    plan_t *p = &ctx.plan[k];
    // (Of one axis each, every level is drawn as strips.)
    int need = o->axes[0] > o->axes[1] ? o->axes[0] : o->axes[1];
    if (any && o->axes_ok && p->k <= (need > 1 ? need : 1)) {
      why[k] = mi_text("Not drawn: its %d samples give %d ax%s.", size ? mi_int_of(size, (size_t) k) : p->n, p->k, p->k == 1 ? "is" : "es");
      ok[k]  = 0;
      continue;
    }
    check_axes(o, p);
    p->g = g;
    if (grouped) {
      p->g.n = p->n;
      if (g.code)   { p->g.code = (int *) mi_alloc((size_t) p->n + 1, sizeof(int)); for (int i = 0; i < p->n; i++) p->g.code[i] = g.code[rows[k][i]]; }
      if (g.values) { double *v = doubles((size_t) p->n); for (int i = 0; i < p->n; i++) v[i] = g.values[rows[k][i]]; p->g.values = v; }
    }
    opts_t own = *o;
    if (!grouped) { own.col = only(o->col, rows[k], p->n, all); own.pch = only(o->pch, rows[k], p->n, all); }
    p->cex = grouped ? a.cex : only(a.cex, rows[k], p->n, all);
    p->lwd = grouped ? a.lwd : only(a.lwd, rows[k], p->n, all);
    p->bg  = grouped ? a.bg  : only(a.bg,  rows[k], p->n, all);
    read_look(&p->g, p->n, &own, d, &p->l);
    make_plan(p->x, o, more ? given(more, names[k]) : NULL, d, p);
  }
  lv.ok  = ok;
  lv.why = why;
  return fig_panels(d, &a, &lv, draw_level, &ctx);
}


//======================================================
// plot_scatter().
//======================================================
mi_node *plot_ord_scatter (const mi_node *x, const mi_node *args, const mi_node *device) {

  fig_dev_t d;
  opts_t    o;
  fig_device(device, &d);
  read_opts(args, &o);
  if (attr_of(x, "split") && attr_of(x, "fits")) {
    o.scaling = scaling_arg(given(args, "scaling"));
    return split_scatter(x, &o, &d);
  }

  plan_t             p;
  source_t           s;
  const char *const *rows;
  memset(&p, 0, sizeof(p));
  source_of(x, NAN, &s);
  read_source(&s, &p, &rows);
  check_axes(&o, &p);
  o.scaling = scaling_arg(given(args, "scaling"));
  opts_t         own = o;
  const mi_node *sg  = subject_groups(p.x, rows, p.n, &o);
  if (sg) { own.groups = sg; own.data = NULL; }
  mi_formula_err_t err = { 0 };
  if (read_groups(attr_of(p.x, "groups"), rows, p.n, &own, &p.g, &err)) mi_formula_raise(&err);
  set_used(&p.g, NULL, p.n);

  fig_args_t a;
  fig_args_read(args, &d, &a);
  p.o   = &o;
  p.cex = a.cex;
  p.lwd = a.lwd;
  p.bg  = a.bg;
  read_look(&p.g, p.n, &o, &d, &p.l);
  make_plan(p.x, &o, o.arrows, &d, &p);

  fig_t f;
  fig_open(&d, 0);
  fig_new(&f, &d, d.width, d.height, d.cex);
  draw_plan(&f, &p, &a);
  double   cell[4] = { 0, 0, d.width, d.height };
  mi_node *panel   = fig_panel(&f, "", cell);
  return fig_figure(&d, f.title, &panel, 1, NULL);
}
