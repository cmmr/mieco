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
#include "plot.h"
#include "stats.h"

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
  o->groups   = pl_given(args, "groups");
  o->data     = pl_given(args, "data");
  o->col      = pl_given(args, "col");
  o->pch      = pl_given(args, "pch");
  o->arrows   = pl_given(args, "arrows");
  o->links    = pl_given(args, "links");
  o->loadings = 10;
  if ((x = mi_node_get(args, "loadings")) != NULL) {
    if (pl_flag(x) >= 0) v = pl_flag(x) ? INFINITY : 0;
    else if (!mi_one_number(x, &v) || v < 0) mi_input_error("loadings", NULL, "`loadings` must be a number of at least 0, Inf, TRUE or FALSE.");
    o->loadings = floor(v);
  }
  else o->few = 1;
  o->kind = ov_kind(mi_node_get(args, "ellipses"), mi_node_get(args, "conf_level"), &o->conf_level);
  o->hulls = pl_flag_arg(args, "hulls", 0);
  if ((x = mi_node_get(args, "spiders")) != NULL) {
    const char *s = x->type == MI_T_STRING && x->n == 1 ? x->v.s[0] : NULL;
    if (pl_flag(x) >= 0) o->spiders = pl_flag(x);
    else if (s && *s && strncmp(s, "centroid", strlen(s)) == 0) o->spiders = 1;
    else if (s && *s && strncmp(s, "median", strlen(s)) == 0) o->spiders = 2;
    else mi_input_error("spiders", NULL, "`spiders` must be TRUE, FALSE, \"centroid\" or \"median\".");
  }
  if ((x = mi_node_get(args, "fill")) != NULL) {
    if (pl_flag(x) >= 0) o->fill = 0.25 * pl_flag(x);
    else if (!mi_one_number(x, &o->fill) || o->fill < 0 || o->fill > 1)
      mi_input_error("fill", NULL, "`fill` must be TRUE, FALSE, or an opacity from 0 to 1.");
  }
  o->legend = pl_legend_arg(mi_node_get(args, "legend"));
  if (pl_given(args, "numerator") || pl_given(args, "denominator"))
    mi_input_error("numerator", NULL, "`numerator` and `denominator` are for `type = \"rank\"`.");
  o->biplot    = pl_flag_arg(args, "biplot",    1);
  o->centroids = pl_flag_arg(args, "centroids", 1);
  o->target    = pl_flag_arg(args, "target",    1);
  o->axes[0] = 0;
  o->axes[1] = 1;
  if ((x = mi_node_get(args, "axes")) != NULL && pl_flag(x) != 0) {
    const double *a = mi_is_numeric(x) && x->n == 2 ? mi_doubles(x) : NULL;
    o->axes_ok = a && mi_isfinite(a[0]) && mi_isfinite(a[1]) && a[0] == floor(a[0]) && a[1] == floor(a[1]) && a[0] >= 1 && a[1] >= 1 && a[0] != a[1];
    for (int k = 0; k < 2 && o->axes_ok; k++) o->axes[k] = a[k] < 1e6 ? (int) a[k] - 1 : 1000000;
  }
  else o->axes_ok = 1;
}


// ctf_subject_groups(): the groups of a ctf() result's subjects, given per
// sample of its trajectories: each subject's first. NULL when they aren't.
static const mi_node *subject_groups (const mi_node *x, const char *const *subjects, int n, const opts_t *o) {
  const mi_node *tr = pl_attr(x, "trajectories"), *s = tr ? mi_node_get(tr, "sample") : NULL, *u = tr ? mi_node_get(tr, "subject") : NULL;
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
  mi_node *out = mi_take(v, first, n);
  if (mi_node_attr(out, "names")) mi_set(out, "names", mi_strings(subjects, n));   // (Not of the samples.)
  return out;
}


//======================================================
// The texts: of the method, its fit and its settings.
//======================================================
const char *pl_ord_method (const char *id) {   // ord_method_name()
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
  const mi_node *dn = mi_node_attr(x, "dimnames"), *prop = pl_attr(x, "prop");
  const mi_node *cols = dn && dn->type == MI_T_LIST && dn->n == 2 && dn->v.list[1]->type == MI_T_STRING ? dn->v.list[1] : NULL;
  const double  *p = prop && (int) prop->n == k ? mi_doubles(prop) : NULL;
  const char   **out = pl_words(k);
  for (int j = 0; j < k; j++) {
    out[j] = cols ? cols->v.s[j] : mi_text("Axis %d", j + 1);
    if (p && !mi_isnan(p[j])) out[j] = mi_text("%s (%.1f%%)", out[j], 100 * p[j]);
  }
  return out;
}

static const char *subtitle_of (const mi_node *x) {   // ord_subtitle()
  const char *m = pl_text(x, "method");
  if (pl_among(m, "mds phate nmds")) return mi_text("Stress = %s", fig_num(pl_number(x, "stress")));
  if (pl_among(m, "tsne"))           return mi_text("KL divergence = %s", fig_num(pl_number(x, "kl_divergence")));
  if (pl_among(m, "dbrda capscale rda cca"))
    return pl_attr(x, "constrained_eig") && pl_attr(x, "constrained_eig")->n
      ? mi_text("R-squared = %s, adj. R-squared = %s", fig_num(pl_number(x, "r_squared")), fig_num(pl_number(x, "adj_r_squared"))) : NULL;
  if (pl_among(m, "dca")) {
    const mi_node *len = pl_attr(x, "axis_lengths");
    const double  *v   = len ? mi_doubles(len) : NULL;
    const char    *all = "";
    for (size_t k = 0; v && k < len->n; k++) all = mi_text("%s%s%.2f", all, k ? ", " : "", v[k]);
    return mi_text("Gradient lengths = %s SD", all);
  }
  if (pl_among(m, "oplsda")) return mi_text("R2X = %s, R2Y = %s", fig_num(pl_number(x, "r2x")), fig_num(pl_number(x, "r2y")));
  if (pl_among(m, "procrustes"))
    return mi_text("Procrustes sum of squares = %s%s", fig_num(pl_number(x, "ss")), pl_true(x, "symmetric") ? " (symmetric)" : "");
  if (pl_among(m, "coinertia") && pl_attr(x, "rv")) return mi_text("RV = %s", fig_num(pl_number(x, "rv")));
  return NULL;
}

static const char *caption_of (const mi_node *x, int target) {   // ord_caption()
  const char *m = pl_text(x, "method");
  int nn = pl_attr(x, "n_neighbors") ? (int) pl_number(x, "n_neighbors") : -1;
  const char *near = nn < 0 ? NULL : mi_text("%d nearest neighbours", nn);
  if (pl_among(m, "pcoa")) {
    const char *c = pl_text(x, "correction");
    if (!c || strcmp(c, "none") == 0) return NULL;
    return mi_text("%c%s correction, constant %s", c[0] >= 'a' && c[0] <= 'z' ? c[0] - 32 : c[0], c + 1, fig_num(pl_number(x, "constant")));
  }
  if (pl_among(m, "dca") && pl_attr(x, "downweights")) return "Rare features downweighted";
  if (pl_among(m, "coinertia")) {
    if (target && pl_attr(x, "target")) return "Arrows: from each sample's place in the first table to its place in the second, at unit variance";
    return pl_true(x, "unit_variance") ? "Each sample's place in the first table, at unit variance" : NULL;
  }
  if (pl_among(m, "isomap")) {
    double r = pl_number(x, "radius");
    return mi_isnan(r) ? near : mi_text("Neighbours within a radius of %s", fig_num(r));
  }
  if (pl_among(m, "tsne largevis") && pl_attr(x, "perplexity")) {
    const char *p = fig_num(pl_number(x, "perplexity"));
    return pl_among(m, "tsne") ? mi_text("Perplexity = %s", p) : mi_text("Perplexity = %s, %s", p, near ? near : "");
  }
  if (pl_among(m, "umap")) return near;
  if (pl_among(m, "pacmap") && near)
    return mi_text("%s, %d mid-near and %d further pairs", near, (int) pl_number(x, "n_mid_near"), (int) pl_number(x, "n_further"));
  if (pl_among(m, "phate") && near)
    return mi_text("%s, decay %s, %d diffusion steps", near, fig_num(pl_number(x, "decay")), (int) pl_number(x, "t"));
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

// ord_formula_vars(): the variables of the formula that a constrained
// ordination was fit with, from its history.
static void formula_vars (const mi_node *x, mi_names_t *vars) {
  const mi_node *info = pl_attr(x, ".mieco"), *steps = info ? mi_node_get(info, "history") : NULL;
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
static void centroid_labels (const mi_node *x, const pl_matrix_t *cen, const pl_groups_t *g, const pl_look_t *l, const char **lab, const char **color) {
  int   n = cen->n, any = 0, *at = NULL;
  char *done = (char *) mi_alloc((size_t) n + 1, 1);
  memset(done, 0, (size_t) n + 1);
  for (int i = 0; i < n; i++) { lab[i] = cen->rows ? cen->rows[i] : mi_text("%d", i + 1); color[i] = FIG_HIGHLIGHT; }
  for (int how = 0; how < 3 && g->code && !any; how++) {
    if (how && !g->title) break;
    const char **lev = pl_words(g->n_levels);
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
  for (int i = 0; i < n; i++) lab[i] = pl_term(lab[i]);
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

// plot_arrow_ext() and plot_pl_arrow_mul(): the factor that scales arrows to 0.8 of
// the samples' extents, below and above the origin on each axis.
void pl_extents (const double *p, int n, double ext[4]) {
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
double pl_arrow_mul (const double *a, int n, const double ext[4]) {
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
static void read_arrows (const mi_node *a, const mi_node *x, const int axes[2], pl_matrix_t *out, double **at) {
  const mi_node *m = mi_node_inherits(a, "data.frame") ? mi_df_matrix(a) : a;
  pl_matrix_t       in;
  if (!m || !pl_matrix(m, &in) || in.n == 0)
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
  const char **rows = pl_words(in.n);
  double      *v = pl_doubles(2 * (size_t) in.n);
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
  const char **said = mi_labels(x), **not = pl_words(m);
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
  const char *norm = pl_text(x, "norm");
  int         scaled = pl_true(x, "scale");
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

  const char *method = pl_text(x, "method");
  int         s = o->scaling, was = s, pca = pl_among(method, "pca rpca rpca_phylo"), veg = pl_among(method, "rda cca ca");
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

  const mi_node *e = pl_attr(x, "eig"), *pr = pl_attr(x, "prop");
  int            top = axes[0] > axes[1] ? axes[0] : axes[1];
  double         eig[2] = { NAN, NAN }, plane = NAN, *mul = b->row_mul, cmul[2] = { 1, 1 };
  for (int j = 0; j < 2; j++) if (e && (size_t) top < e->n) eig[j] = mi_doubles(e)[axes[j]];
  if (pr && (size_t) top < pr->n) plane = mi_doubles(pr)[axes[0]] + mi_doubles(pr)[axes[1]];
  mul[0] = mul[1] = 1;
  for (int j = 0; j < 2; j++) {
    if (veg) {
      double f = sqrt(strcmp(method, "rda") == 0 ? eig[j] / pl_number(x, "trace") : eig[j]);
      mul[j]  = s == SC_FORM ? f : s == SC_COVARIANCE ? 1 : sqrt(f);
      cmul[j] = 1 / mul[j];
    }
    else if (pca && s == SC_COVARIANCE) { mul[j] = 1 / sqrt(eig[j]); cmul[j] = sqrt(eig[j]); }
  }
  b->rows = pl_doubles(2 * (size_t) n);
  for (int j = 0; j < 2; j++) for (int i = 0; i < n; i++) b->rows[i + j * n] = z[i + (size_t) axes[j] * n] * mul[j];
  b->style = arrows ? ST_ARROWS : (veg && strcmp(method, "rda") != 0) || pl_among(method, "dca") ? ST_POINTS : pca && s != SC_FORM ? ST_RAYS : ST_ARROWS;

  // The features: those furthest from the origin (or contributing most to the
  // plane), and those that `links` names.
  pl_matrix_t load;
  double  *given_at;
  int      col[2] = { axes[0], axes[1] }, has = pl_matrix(pl_attr(x, "loadings"), &load) && load.n && load.p > top;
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
    const char  **names = pl_words(p);
    double       *v = pl_doubles(3 * (size_t) p), *score = v + 2 * (size_t) p;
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
    b->cols   = pl_doubles(2 * (size_t) n_sel);
    b->names  = pl_words(n_sel);
    b->color  = pl_words(n_sel);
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
      pl_extents(b->rows, n, ext);
      mult = pl_arrow_mul(b->cols, n_sel, ext);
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

static group_t *read_overlays (const double *z, int n, int p, const pl_groups_t *g, const pl_look_t *l, const opts_t *o, const double *w, const fig_dev_t *d, int *n_out) {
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
  const char **none = pl_words(sets);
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
    double *zi = pl_doubles((size_t) q->n * (size_t) p), *wi = w ? pl_doubles((size_t) q->n) : NULL;
    for (int k = 0; k < q->n; k++) {
      for (int j = 0; j < p; j++) zi[k + j * q->n] = z[q->rows[k] + j * n];
      if (w) wi[k] = w[q->rows[k]];
    }
    if (o->kind != OV_NONE) {
      q->has_region = p == 1 ? ov_interval(zi, q->n, o->kind, o->conf_level, wi, &q->region) : ov_ellipse(zi, q->n, o->kind, o->conf_level, wi, &q->region);
      if (!q->has_region) none[n_none++] = q->name;
    }
    if (o->hulls && p == 1 && q->n > 1) {
      q->hull   = pl_doubles(2);
      q->n_hull = 2;
      q->hull[0] = q->hull[1] = zi[0];
      for (int k = 1; k < q->n; k++) { q->hull[0] = fmin(q->hull[0], zi[k]); q->hull[1] = fmax(q->hull[1], zi[k]); }
    }
    else if (o->hulls && p == 2) {
      int *at = (int *) mi_alloc((size_t) q->n + 2, sizeof(int));
      q->n_hull = ov_hull(zi, q->n, at);
      q->hull   = pl_doubles(2 * (size_t) q->n_hull);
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
  pl_groups_t       g;
  pl_look_t         l;
  const mi_node *cex, *lwd, *bg;
  const char    *main, *sub, *caption;
  int            shows_p, own_sub;   // own_sub: a test's, as it is.
  const char   **labels;          // Of the axes.
  double        *strip;           // One axis: each sample's strip, from 1.
  biplot_t       b;
  pl_matrix_t       cen, con, tgt;   // Centroids, constraints and targets, on the axes.
  const char   **cen_labels, **cen_color;
  const char   **dash;            // Of the features' arrows, or NULL.
  int            n_groups;
  group_t       *group;
} plan_t;

// A matrix's two columns, times `mul` (or NULL).
static int on_axes (const mi_node *a, const int axes[2], const double *mul, pl_matrix_t *out) {
  pl_matrix_t m;
  if (!pl_matrix(a, &m) || !m.n || m.p <= axes[0] || m.p <= axes[1]) { memset(out, 0, sizeof(*out)); return 0; }
  double *v = pl_doubles(2 * (size_t) m.n);
  for (int j = 0; j < 2; j++) for (int i = 0; i < m.n; i++) v[i + j * m.n] = m.x[i + (size_t) axes[j] * m.n] * (mul ? mul[j] : 1);
  *out   = m;
  out->p = 2;
  out->x = v;
  return 1;
}

// ord_plot_biplot(): the constraints' arrows without those of factor levels
// whose centroids are drawn (vegan names both alike).
static void drop_levels (pl_matrix_t *con, const pl_matrix_t *cen) {
  double      *v = pl_doubles(2 * (size_t) con->n);
  const char **rows = pl_words(con->n);
  int          n = 0, *keep = (int *) mi_alloc((size_t) con->n + 1, sizeof(int));
  for (int i = 0; i < con->n; i++) {
    const char *nm = con->rows ? con->rows[i] : mi_text("%d", i + 1);
    mi_text_t   bare = { NULL, 0, 0 };
    for (const char *c = nm; *c; c++) if (*c != '`') mi_text_add(&bare, c, 1);
    mi_text_end(&bare);
    int drop = 0;
    for (int j = 0; j < cen->n && cen->rows; j++) drop |= strcmp(cen->rows[j], nm) == 0 || strcmp(cen->rows[j], bare.s) == 0;
    if (!drop) { keep[n] = i; rows[n++] = pl_term(nm); }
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
  const mi_node *load = pl_attr(x, "loadings"), *tab = load ? pl_attr(load, "table") : NULL, *lev = tab ? mi_node_attr(tab, "levels") : NULL;
  pl_matrix_t       m;
  if (!lev || lev->n < 2 || tab->type != MI_T_INTEGER || !pl_matrix(load, &m) || tab->n != (size_t) m.n) return NULL;
  char *seen = (char *) mi_alloc(lev->n, 1);
  memset(seen, 0, lev->n);
  p->dash = pl_words(p->b.n_cols);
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
  const mi_node *test = pl_attr(x, "test");
  const char    *notes[12] = { caption_of(x, o->target) };
  int            n_test = 0;
  if (test && test->type == MI_T_LOGICAL && (int) test->n == p->n && !o->pch)
    for (int i = 0; i < p->n; i++) if (test->v.i[i] == 1) {
      n_test++;
      p->l.shape[i] = p->l.shape[i] == 1 ? 2 : p->l.shape[i] == 16 ? 17 : p->l.shape[i];
    }
  if (n_test) notes[1] = mi_text("Triangles: the %d test samples, projected on a scale of their own", n_test);

  if (!p->main) p->main = mi_own_title(x);
  if (!p->main) p->main = pl_ord_method(pl_text(x, "method"));
  if (!p->sub)  p->sub  = subtitle_of(x);
  p->labels = axis_labels(x, p->k);

  // The samples' weights (cca(), ca()): for the centres and covariances.
  const mi_node *w = pl_attr(x, "weights");
  const double  *wt = w && mi_is_numeric(w) && (int) w->n == p->n && ((o->kind != OV_NONE && o->kind != OV_DATA_T && o->kind != OV_EHULL) || o->spiders) ? mi_doubles(w) : NULL;
  for (int i = 0; wt && i < p->n; i++) if (!mi_isfinite(wt[i]) || wt[i] <= 0) wt = NULL;

  if (p->k == 1) {
    int *place = (int *) mi_alloc((size_t) p->g.n_levels + 1, sizeof(int)), m = 0;
    for (int j = 0; j < p->g.n_levels; j++) if (p->g.used[j]) place[j] = ++m;
    p->strip = pl_doubles((size_t) p->n);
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

  if (o->centroids && on_axes(pl_attr(x, "centroids"), p->axes, p->b.row_mul, &p->cen)) {
    p->cen_labels = pl_words(p->cen.n);
    p->cen_color  = pl_words(p->cen.n);
    centroid_labels(x, &p->cen, &p->g, &p->l, p->cen_labels, p->cen_color);
  }
  if (o->biplot && on_axes(pl_attr(x, "biplot"), p->axes, p->b.row_mul, &p->con)) {
    pl_matrix_t cen;
    if (!o->centroids || !pl_matrix(pl_attr(x, "centroids"), &cen)) memset(&cen, 0, sizeof(cen));
    drop_levels(&p->con, &cen);
  }
  if (o->target) on_axes(pl_attr(x, "target"), p->axes, NULL, &p->tgt);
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
    fill = pl_words((int) p->bg->n);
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
int pl_long_enough (const fig_t *f, const double *from, const double *a, int n, int *keep) {
  int m = 0;
  for (int i = 0; i < n; i++) {
    double dx = fig_x(f, a[i]) - fig_x(f, from ? from[i] : 0), dy = fig_y(f, a[n + i]) - fig_y(f, from ? from[n + i] : 0);
    double len = sqrt(dx * dx + dy * dy);
    if (mi_isfinite(len) && len >= 0.01) keep[m++] = i;
  }
  return m;
}

void pl_draw_arrows (fig_t *f, const char *role, const double *from, const double *a, int n, const int *keep, int m,
                         const char *const *color, const char *const *dash, double head) {
  if (!m) return;
  double      *v = pl_doubles(4 * (size_t) m);
  const char **c = pl_words(m), **d = pl_words(m);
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
  if (tips) m = pl_long_enough(f, NULL, b->cols, n, keep);
  else for (m = 0; m < n; m++) keep[m] = m;
  double      *v = pl_doubles(2 * (size_t) n);
  const char **names = pl_words(n), **color = pl_words(n);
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
  if (tips) pl_draw_arrows(f, "features", NULL, b->cols, n, keep, m, b->color, p->dash, b->style == ST_RAYS ? 0.06 : 0.08);
  else if (m) {
    double      *w = pl_doubles(2 * (size_t) m);
    const char **c = pl_words(m);
    for (int k = 0; k < m; k++) { w[k] = b->cols[keep[k]]; w[m + k] = b->cols[n + keep[k]]; c[k] = b->color[keep[k]]; }
    fig_mark(f, "points", "features", FIG_DATA, 1, "x", fig_vec(w, m), "y", fig_vec(w + m, m), "shape", mi_int(4), "size", mi_dbl(1),
             "color", fig_strs(c, m), "width", mi_dbl(1), NULL);
  }
  if (pl.n) fig_draw_placed(f, "features", &pl, color);
}

static void draw_links (fig_t *f, const biplot_t *b) {
  int          m = b->n_links;
  double      *v = pl_doubles(6 * (size_t) m);
  const char **lab = pl_words(m), **color = pl_words(m);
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
    double *v = pl_doubles(2 * (size_t) g->n);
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
      double *v = pl_doubles((size_t) g->n), y = g->center[0], x0 = x - 0.2, x1 = x + 0.2;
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
    has_legend = fig_legend_layout(f, o->legend == 1, p->l.legend, p->l.n_legend, p->g.title, 0.8, 0, &legend);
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
    double     *at   = pl_doubles((size_t) p->l.n_legend);
    fig_cats_t  cats = { at, p->l.legend, p->l.n_legend, 0, 0, 0, NULL, 0 };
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
    fig_frame(f, &a, text, xlim, ylim, p->g.code ? &cats : NULL, NULL, right, bottom, &fr);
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

  fig_frame(f, &a, text, xlim, ylim, NULL, NULL, right, bottom, &fr);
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
    const char **c = pl_words(p->n);
    for (int i = 0; i < p->n; i++) c[i] = FIG_MUTED;
    pl_draw_arrows(f, "target", b->rows, p->tgt.x, p->n, keep, pl_long_enough(f, b->rows, p->tgt.x, p->n, keep), c, NULL, 0.05);
  }
  draw_groups(f, p);

  // The names, each clear of the others: the centroids' first, then the
  // constraints', then the features', where these leave room.
  fig_boxes_t  taken = { NULL, 0, 0 };
  fig_placed_t cen, con;
  int          m = 0;
  double      *tip = pl_doubles(2 * (size_t) p->con.n);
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
    pl_extents(b->rows, p->n, ext);
    double mul = pl_arrow_mul(p->con.x, p->con.n, ext);
    for (int k = 0; k < 2 * p->con.n; k++) tip[k] = p->con.x[k] * mul;
    m = pl_long_enough(f, NULL, tip, p->con.n, keep);
    double      *v = pl_doubles(2 * (size_t) m);
    const char **names = pl_words(m);
    for (int k = 0; k < m; k++) { v[k] = tip[keep[k]]; v[m + k] = tip[p->con.n + keep[k]]; names[k] = p->con.rows[keep[k]]; }
    fig_place(f, v, v + m, names, m, 0.8, 1, 1, &taken, &con);
    for (int k = 0; k < m; k++) fig_boxes_add(&taken, con.box[k]);
  }
  if (b->n_cols) draw_features(f, p, &taken, o->few && f->facet);
  if (b->n_links) draw_links(f, b);
  if (m) {
    const char **c = pl_words(p->con.n);
    for (int k = 0; k < p->con.n; k++) c[k] = FIG_HIGHLIGHT;
    pl_draw_arrows(f, "constraints", NULL, tip, p->con.n, keep, m, c, NULL, 0.08);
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
  const mi_node *sx = mi_node_get(x, "x_scores"), *sy = mi_node_get(x, "y_scores"), *w = sx ? pl_attr(sx, "weights") : NULL, *t = mi_node_get(x, "test");
  pl_matrix_t       m[2];
  if (!sx || !sy || !pl_matrix(sx, &m[0]) || !pl_matrix(sy, &m[1])) mi_input_error("x", NULL, "`x` has lost its scores: use the result as returned.");
  mi_node *v[2];
  for (int k = 0; k < 2; k++) {
    int     n = m[k].n;
    double *z = pl_doubles((size_t) n * (size_t) m[k].p);
    for (int j = 0; j < m[k].p; j++) {
      double sum = 0;
      for (int i = 0; i < n; i++) sum += (w ? mi_doubles(w)[i] : 1.0 / n) * (m[k].x[i + j * n] * m[k].x[i + j * n]);
      for (int i = 0; i < n; i++) z[i + j * n] = m[k].x[i + j * n] / sqrt(sum);
    }
    const mi_node *dn = mi_node_attr(k ? sy : sx, "dimnames");
    v[k] = mi_named_matrix(z, n, m[k].p, dn && dn->n == 2 ? dn->v.list[0] : NULL, dn && dn->n == 2 ? dn->v.list[1] : NULL);
  }
  mi_set(v[0], "method", mi_string("coinertia"));
  mi_set(v[0], "eig",  (mi_node *) pl_attr(sx, "eig"));
  mi_set(v[0], "prop", (mi_node *) pl_attr(sx, "prop"));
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
  pl_matrix_t m;
  if (!s->x || !pl_matrix(s->x, &m)) mi_input_error("x", NULL, "`x` must be an ordination.");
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

static mi_node *split_scatter (const mi_node *x, opts_t *o, fig_dev_t *d) {

  pl_split_t s;
  pl_split_read(x, o->args, &s);
  const mi_node     *info   = s.info;
  int                n      = s.n, all = s.all;
  const int         *tested = s.tested;
  const char       **names  = (const char **) s.lv.name;
  fig_levels_t       lv     = s.lv;
  lv.note = "each panel is an ordination of its own, whose axes have an arbitrary direction";
  if (pl_given(o->args, "shared_axes")) pl_shared_axes(o->args, "none", &lv);

  int                *ok     = (int *) mi_alloc((size_t) n, sizeof(int)), any = 0;
  const char        **why    = pl_words(n);
  source_t           *source = (source_t *) mi_alloc((size_t) n, sizeof(source_t));
  int               **rows   = (int **) mi_alloc((size_t) n, sizeof(int *));
  const mi_node     **levels = (const mi_node **) mi_alloc((size_t) n, sizeof(mi_node *)), *padj = mi_node_get(x, "p_adjusted");
  split_t             ctx    = { (plan_t *) mi_alloc((size_t) n, sizeof(plan_t)) };
  int                *drawn  = (int *) mi_alloc((size_t) all + 1, sizeof(int)), n_drawn = 0, n_own = 0;
  memset(ctx.plan, 0, (size_t) n * sizeof(plan_t));

  for (int k = 0; k < n; k++) {
    const mi_node *fit = tested[k] == 1 ? pl_split_own(&s, k) : NULL;
    plan_t        *p   = &ctx.plan[k];
    ok[k]     = fit && s.shown[k];
    levels[k] = NULL;
    why[k]    = pl_split_why(&s, k);
    if (!ok[k]) continue;
    const char *const *own;
    source_of(fit, padj && padj->n == (size_t) n ? mi_doubles(padj)[k] : NAN, &source[k]);
    read_source(&source[k], p, &own);
    p->o = o;
    any |= p->k > 1;
    rows[k] = pl_split_rows(&s, k, own, p->n);   // Its samples among all of them.
    for (int i = 0; i < p->n; i++) if (n_drawn < all) drawn[n_drawn++] = rows[k][i];
    const mi_node *g = pl_attr(p->x, "groups");
    if (g && mi_node_inherits(g, "factor")) { levels[k] = mi_node_attr(g, "levels"); n_own++; }
  }

  // The samples' groups: the user's, for every sample there was, or else for
  // those that the analysis used; or the method's own.
  pl_groups_t g;
  memset(&g, 0, sizeof(g));
  if (o->groups) pl_split_groups(&s, o->groups, o->data, &g);
  else if (n_own) {
    g.n        = all;
    g.code     = (int *) mi_alloc((size_t) all + 1, sizeof(int));
    g.n_levels = pl_union(levels, n, mi_node_get(info, "orders"), &g.levels);
    memset(g.code, 0, ((size_t) all + 1) * sizeof(int));
    for (int k = 0; k < n; k++) if (levels[k]) {
      int *at;
      (void) mi_match_names(levels[k]->v.s, (int) levels[k]->n, g.levels, g.n_levels, &at);
      const mi_node *own = pl_attr(ctx.plan[k].x, "groups");
      for (int i = 0; i < ctx.plan[k].n; i++) if (own->v.i[i] != MI_NA_INT) g.code[rows[k][i]] = at[own->v.i[i] - 1];
    }
  }
  int grouped = g.code || g.values;
  if (grouped) pl_used(&g, drawn, n_drawn);

  if (o->arrows && !pl_attr(o->arrows, "split"))
    mi_input_error("arrows", NULL, "`arrows` must be the result of ord_biplot() for this split ordination: arrows for the axes of each level.");
  const mi_node *more = o->arrows ? pl_attr(o->arrows, "fits") : NULL;

  fig_args_t a;
  fig_args_read(o->args, d, &a);
  for (int k = 0; k < n; k++) if (ok[k]) {
    plan_t *p = &ctx.plan[k];
    // (Of one axis each, every level is drawn as strips.)
    int need = o->axes[0] > o->axes[1] ? o->axes[0] : o->axes[1];
    if (any && o->axes_ok && p->k <= (need > 1 ? need : 1)) {
      why[k] = mi_text("Not drawn: its %d samples give %d ax%s.", s.size ? mi_int_of(s.size, (size_t) k) : p->n, p->k, p->k == 1 ? "is" : "es");
      ok[k]  = 0;
      continue;
    }
    check_axes(o, p);
    p->g = g;
    if (grouped) {
      p->g.n = p->n;
      if (g.code)   { p->g.code = (int *) mi_alloc((size_t) p->n + 1, sizeof(int)); for (int i = 0; i < p->n; i++) p->g.code[i] = g.code[rows[k][i]]; }
      if (g.values) { double *v = pl_doubles((size_t) p->n); for (int i = 0; i < p->n; i++) v[i] = g.values[rows[k][i]]; p->g.values = v; }
    }
    opts_t own = *o;
    if (!grouped) { own.col = only(o->col, rows[k], p->n, all); own.pch = only(o->pch, rows[k], p->n, all); }
    p->cex = grouped ? a.cex : only(a.cex, rows[k], p->n, all);
    p->lwd = grouped ? a.lwd : only(a.lwd, rows[k], p->n, all);
    p->bg  = grouped ? a.bg  : only(a.bg,  rows[k], p->n, all);
    pl_look(&p->g, p->n, own.col, own.pch, d, &p->l);
    make_plan(p->x, o, more ? pl_given(more, names[k]) : NULL, d, p);
  }
  lv.ok  = ok;
  lv.why = why;
  return fig_panels(d, &a, &lv, draw_level, &ctx);
}


//======================================================
// plot_scatter().
//======================================================
//======================================================
// plot_curve() of an ordination: the trajectories of
// ctf()'s subjects, or rpca_joint()'s cross-validation.
//======================================================
static void trajectories (const mi_node *x, const opts_t *o, pl_ctx_t *k, fig_chart_t *c) {   // ord_plot_trajectories()
  const mi_node     *tr = pl_attr(x, "trajectories"), *ax = mi_node_get(k->args, "axes"), *sl = pl_attr(x, "state_loadings"), *state = pl_column(tr, "state");
  const char *const *pcs = pl_columns(sl);
  pl_matrix_t        z, lm;
  double             at = 1;
  if (!pl_matrix(x, &z) || !pl_matrix(sl, &lm) || !z.rows || !lm.rows || !pcs || !state) mi_input_error("x", NULL, "`x` has no trajectories to draw.");
  if (ax) at = mi_is_numeric(ax) && ax->n ? mi_doubles(ax)[0] : NAN;
  if (!(at >= 1 && at <= lm.p) || at != floor(at)) mi_input_error("axes", NULL, "`axes` must be a component number from 1 to %d.", lm.p);
  const char      *pc = pcs[(int) at - 1], *title = pl_title(x, "CTF Subject Trajectories"), *old = strstr(title, "Compositional Tensor Factorization");
  opts_t           own = *o;
  const mi_node   *sg = subject_groups(x, z.rows, z.n, o);
  pl_groups_t      g;
  pl_look_t       *l = (pl_look_t *) mi_alloc(1, sizeof(pl_look_t));
  mi_formula_err_t err = { 0 };
  if (sg) { own.groups = sg; own.data = NULL; }
  if (pl_groups(pl_attr(x, "groups"), z.rows, z.n, own.groups, own.data, &g, &err)) mi_formula_raise(&err);
  pl_used(&g, NULL, z.n);
  pl_look(&g, z.n, o->col, NULL, k->d, l);
  if (g.code || g.values) {
    pl_legend(c, o->legend, l->legend, l->n_legend, l->legend_color, g.title);
    c->legend.shape   = l->legend_shape;
    c->legend.n_shape = l->n_legend;
  }
  int          n = pl_height(tr), number = mi_is_numeric(state) && !mi_node_inherits(state, "factor"), *of, *next = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  double      *xs, *ys = pl_numbers(tr, pc, NULL, n);
  const char **color = pl_words(n), **who = pl_strings(tr, "subject", NULL, n);
  if (number) xs = pl_numbers(tr, "state", NULL, n);
  else {
    int *code;
    (void) mi_match_names(pl_strings(tr, "state", NULL, n), n, lm.rows, lm.n, &code);
    xs = pl_doubles((size_t) n);
    for (int i = 0; i < n; i++) xs[i] = code[i] < 0 ? MI_NA_REAL : code[i] + 1;
    double     *place = pl_doubles((size_t) lm.n);
    fig_cats_t *cats  = (fig_cats_t *) mi_alloc(1, sizeof(fig_cats_t)), q = { place, lm.rows, lm.n, 0, 0, 0, NULL, 0 };
    for (int i = 0; i < lm.n; i++) place[i] = i + 1;
    *cats   = q;
    c->xcat = cats;
  }
  (void) mi_match_names(who, n, z.rows, z.n, &of);
  for (int i = 0; i < n; i++) color[i] = of[i] < 0 ? NULL : l->color[of[i]];
  fig_limits_none(c->xlim);
  fig_limits_none(c->ylim);
  fig_limits(c->xlim, xs, n);
  fig_limits(c->ylim, ys, n);
  c->las    = 1;
  c->framed = 1;
  c->text[FIG_MAIN]    = old ? mi_text("%.*sCTF Subject Trajectories%s", (int) (old - title), title, old + strlen("Compositional Tensor Factorization")) : title;
  c->text[FIG_CAPTION] = mi_text("One line per subject (%d), through its samples in order of state; component %s of the factorization, not the biplot's axis", z.n, pc);
  c->text[FIG_XLAB]    = "State";
  c->text[FIG_YLAB]    = mi_text("%s trajectory", pc);
  int    *first = (int *) mi_alloc((size_t) z.n + 1, sizeof(int)), *last = (int *) mi_alloc((size_t) z.n + 1, sizeof(int));
  double *v = pl_doubles(2 * (size_t) n), *w = v + n;
  for (int s = 0; s < z.n; s++) first[s] = -1;
  for (int i = 0; i < n; i++) { next[i] = -1; if (of[i] < 0) continue; if (first[of[i]] < 0) first[of[i]] = i; else next[last[of[i]]] = i; last[of[i]] = i; }
  for (int i = 0; i < n; i++) if (of[i] >= 0 && first[of[i]] == i) {
    int m = 0;
    for (int j = i; j >= 0; j = next[j]) {   // (In order of state, ties as they come.)
      int q = m++;
      for (; q > 0 && v[q - 1] > xs[j]; q--) { v[q] = v[q - 1]; w[q] = w[q - 1]; }
      v[q] = xs[j];
      w[q] = ys[j];
    }
    if (color[i]) fig_line_of(c, "subjects", v, w, m, color[i], 1, NULL);
  }
  fig_add(c, 0, "points", "samples", 1, "x", fig_vec(xs, n), "y", fig_vec(ys, n), "shape", mi_int(16), "size", mi_dbl(0.7), "color", fig_strs(color, n), "width", mi_dbl(1), NULL);
}

void plot_ord_curve (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  opts_t o;
  read_opts(k->args, &o);
  const mi_node *tr = pl_attr(x, "trajectories"), *cv = pl_attr(x, "cv_error");
  if (tr && mi_node_inherits(tr, "data.frame")) { trajectories(x, &o, k, c); return; }

  // ord_plot_cv()
  int n = cv && mi_node_inherits(cv, "data.frame") ? pl_height(cv) : 0, any = 0, m = 0;
  if (!n) mi_input_error("x", NULL, "plot_curve() draws the cross-validation error of rpca_joint(); this ordination has none.");
  double        *it = pl_numbers(cv, "iteration", NULL, n), *mean = pl_numbers(cv, "mean", NULL, n), *sd = pl_numbers(cv, "sd", NULL, n), *v = pl_doubles(3 * (size_t) n), *lo = v + n, *hi = lo + n;
  const mi_node *test = pl_attr(x, "test"), *load = pl_attr(x, "loadings"), *tab = load ? mi_node_attr(pl_attr(load, "table"), "levels") : NULL;
  pl_matrix_t    z;
  for (int i = 0; i < n; i++) if (mi_isfinite(mean[i])) any = i + 1;
  if (!any) mi_input_error("x", NULL, "There were no test samples, so there is no cross-validation error to draw.");
  (void) pl_matrix(x, &z);
  int n_tab = tab ? (int) tab->n : 0, n_test = 0;
  for (size_t i = 0; test && i < test->n; i++) n_test += test->type == MI_T_LOGICAL && test->v.i[i] == 1;
  fig_limits_none(c->xlim);
  fig_limits_none(c->ylim);
  fig_limits(c->xlim, it, n);
  for (int i = 0; i < n; i++) {
    double e = mi_isnan(sd[i]) ? 0 : sd[i], q[2] = { mean[i] - e, mean[i] + e };
    fig_limits(c->ylim, q, 2);
    if (mi_isfinite(q[0]) && mi_isfinite(q[1]) && q[1] > q[0]) { v[m] = it[i]; lo[m] = q[0]; hi[m++] = q[1]; }
  }
  c->las         = 1;
  c->no_ticks[0] = 1;
  c->text[FIG_MAIN]    = mi_text("Cross-validation error of %s", pl_title(x, "Joint-RPCA"));
  c->text[FIG_SUB]     = mi_text("After iteration %s: %s", mi_as_character(it[any - 1]), pl_num(mean[any - 1], 3));
  c->text[FIG_CAPTION] = mi_text("Root mean squared error of the test samples' reconstruction%s; %d test samples, %d axes",
                                 n_tab > 1 ? mi_text(", mean over %d tables with bars of 1 SD", n_tab) : "", n_test, z.p);
  c->text[FIG_XLAB]    = "Iteration";
  c->text[FIG_YLAB]    = "Cross-validation error";
  fig_style_t s = { mi_int(16), NULL, NULL, NULL, NULL };
  fig_args_t  a   = *k->a;
  pl_ctx_t    own_k = *k;
  a.col = a.pch = NULL;   // (Those are of the samples' groups.)
  own_k.a = &a;
  pl_points_joined(c, &own_k, it, mean, n, s);
  if (k->a->x_axis) fig_axis_at(c, 1, it, NULL, n);
  if (n_tab > 1 && m) pl_error_bars(c, "interval", v, lo, hi, m, FIG_MUTED);
}


typedef struct { opts_t o; plan_t p; fig_args_t a; } drawn_t;

void *plot_ord_plan (const mi_node *x, const mi_node *args, const fig_dev_t *d) {
  drawn_t           *w = (drawn_t *) mi_alloc(1, sizeof(drawn_t));
  opts_t            *o = &w->o;
  plan_t            *p = &w->p;
  source_t           s;
  const char *const *rows;
  memset(w, 0, sizeof(*w));
  read_opts(args, o);
  source_of(x, NAN, &s);
  read_source(&s, p, &rows);
  check_axes(o, p);
  o->scaling = scaling_arg(pl_given(args, "scaling"));
  opts_t         own = *o;
  const mi_node *sg  = subject_groups(p->x, rows, p->n, o);
  if (sg) { own.groups = sg; own.data = NULL; }
  mi_formula_err_t err = { 0 };
  if (pl_groups(pl_attr(p->x, "groups"), rows, p->n, own.groups, own.data, &p->g, &err)) mi_formula_raise(&err);
  pl_used(&p->g, NULL, p->n);
  fig_args_read(args, d, &w->a);
  p->o   = o;
  p->cex = w->a.cex;
  p->lwd = w->a.lwd;
  p->bg  = w->a.bg;
  pl_look(&p->g, p->n, o->col, o->pch, d, &p->l);
  make_plan(p->x, o, o->arrows, d, p);
  return w;
}

void plot_ord_draw (fig_t *f, const void *plan) {
  const drawn_t *w = (const drawn_t *) plan;
  draw_plan(f, &w->p, &w->a);
}

mi_node *plot_ord_scatter (const mi_node *x, const mi_node *args, const mi_node *device) {
  fig_dev_t d;
  fig_device(device, &d);
  if (pl_attr(x, "split") && pl_attr(x, "fits")) {
    opts_t o;
    read_opts(args, &o);
    o.scaling = scaling_arg(pl_given(args, "scaling"));
    return split_scatter(x, &o, &d);
  }
  void *plan = plot_ord_plan(x, args, &d);
  fig_t f;
  fig_open(&d, 0);
  fig_new(&f, &d, d.width, d.height, d.cex);
  plot_ord_draw(&f, plan);
  double   cell[4] = { 0, 0, d.width, d.height };
  mi_node *panel   = fig_panel(&f, "", cell);
  return fig_figure(&d, f.title, &panel, 1, NULL);
}
