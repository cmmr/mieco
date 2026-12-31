// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// plot_ternary() by name: the points of a ternary plot, and the regions round their
// groups (call_drawn.h; the figure is plot_coda.c's). Ported from mieco's own R code
// (MIT, the owner's), R/ternary_plot.r; the sums are ternary_plot.c's, the regions
// overlays.c's.

#include "call_drawn.h"
#include "call.h"
#include "stats.h"
#include "ternary_plot.h"

#define HIGH    0.86602540378443864676   // Of the triangle: sqrt(3) / 2.
#define SEGMENT 50                       // Points along a straight line of log ratios, which is a curve here.

static const mi_node *names_of (const mi_node *x) { return mi_node_attr(x, "names"); }

// What both modes give: the result, and what is drawn of it.
typedef struct {
  mi_node       *out;
  int            n;
  double        *x, *y;
  const char *const *vertex;
  const double  *center;                 // or NULL
  const char    *main, *caption[12];
  int            n_caption;
  mi_node       *color, *shape, *size;   // color NULL: the device's own.
  mi_node       *regions, *legend;
  int           *largest;                // The points in the order that they are drawn and named; NULL: as they are.
} points_t;

static const char *feature_name (const mi_node *features, int j) { return features ? features->v.s[j] : mi_text("Feature %d", j + 1); }

// data.frame(P, x, y, ...): columns of any name, two of one name among them.
static mi_node *table_of (mi_node *const *col, const char *const *name, int k, int n) {
  mi_node *df = mi_df_new(n);
  for (int j = 0; j < k; j++) mi_df_add(df, mi_text("%d", j), col[j]);
  mi_node_set_attr(mi_result_pool(), df, "names", mi_strings(name, k));
  mi_df_built(df);
  return df;
}

// tp_close(): rows of 3 that add up to 1.
static void close_rows (double *P, int n) {
  double *sum = dt_doubles((size_t) n);
  mi_row_sums(P, (size_t) n, 3, 0, 0, sum);
  for (int j = 0; j < 3; j++) for (int i = 0; i < n; i++) P[i + (size_t) j * n] /= sum[i];
}

// tp_xy()
static void places (const double *P, int n, double *x, double *y) {
  for (int i = 0; i < n; i++) { x[i] = P[i + (size_t) n] + P[i + 2 * (size_t) n] / 2; y[i] = HIGH * P[i + 2 * (size_t) n]; }
}


// The symbols `v`, whole numbers as they were given: as numbers of the type of `pch`
// (NULL, or text: mieco's own, doubles).
static mi_node *shapes (const mi_node *v, const mi_node *pch) {
  if (!v || (pch && pch->type == MI_T_INTEGER)) return (mi_node *) v;
  mi_node *x = mi_node_new(mi_result_pool(), MI_T_DOUBLE, v->n);
  for (size_t k = 0; k < v->n; k++) x->v.d[k] = v->v.i[k] == MI_NA_INT ? MI_NA_REAL : v->v.i[k];
  return x;
}


//======================================================
// `parts`: three sets of features, in the order given, and
// what they are called (tp_parts()).
//======================================================
typedef struct { int *at[3], n[3]; const char *const *label; } parts_t;

// The features that `x` selects, from 0, in its order.
static int pick (const mi_node *x, const mi_node *features, int D, const char *arg, int **out) {
  int *at, n = mi_feature_set(x, features, D, arg, &at);
  *out = at;
  if (x->type == MI_T_LOGICAL) return n;
  if (x->type == MI_T_STRING || mi_node_inherits(x, "factor")) mi_match_names(mi_labels(x), n, features->v.s, D, out);
  else for (int k = 0; k < n; k++) at[k] = (int) mi_doubles(x)[k] - 1;
  return n;
}

static void read_parts (const mi_node *x, const mi_node *features, int D, parts_t *p) {

  const char   **lab = pl_words(3);
  const mi_node *own = names_of(x);
  if (x->type == MI_T_LIST) {
    int  na = -1, n_na = 0, m = 0;
    if (x->n != 3) mi_input_error(NULL, NULL, "A list `parts` must have 3 elements, one per part (it has %d).", (int) x->n);
    for (int k = 0; k < 3; k++) { const mi_node *v = x->v.list[k]; if (v->n == 1 && mi_is_atomic(v) && mi_is_missing(v, 0)) { na = k; n_na++; } }
    if (n_na > 1) mi_input_error(NULL, NULL, "Only one element of `parts` may be NA (every feature in neither other part).");
    for (int k = 0; k < 3; k++) if (k != na) p->n[k] = pick(x->v.list[k], features, D, mi_text("parts[[%d]]", k + 1), &p->at[k]);

    // None in two of them.
    char      *seen = (char *) mi_alloc((size_t) D + 1, 1);
    mi_names_t dup  = { NULL, 0, 0 };
    memset(seen, 0, (size_t) D + 1);
    for (int k = 0; k < 3; k++) for (int i = 0; k != na && i < p->n[k]; i++) {
      int j = p->at[k][i];
      if (seen[j]) mi_names_add(&dup, features ? features->v.s[j] : mi_text("%d", j + 1));
      seen[j] = 1;
    }
    if (dup.n) {
      const char *all = "";
      for (int k = 0; k < dup.n && k < 5; k++) all = mi_text("%s%s%s", all, k ? ", " : "", dup.s[k]);
      mi_input_error("parts", NULL, "`parts` selects %s more than once: %s.", dup.n == 1 ? "a feature" : "features", features ? mi_name_list(dup.s, dup.n) : all);
    }
    if (na >= 0) {
      p->at[na] = mi_int_alloc((size_t) D);
      for (int j = 0; j < D; j++) if (!seen[j]) p->at[na][m++] = j;
      if (!m) mi_input_error(NULL, NULL, "`parts[[%d]]` is NA, for every feature in neither other part, but there are none.", na + 1);
      p->n[na] = m;
    }
    for (int k = 0; k < 3; k++) lab[k] = k == na ? "Other" : p->n[k] == 1 ? feature_name(features, p->at[k][0]) : mi_text("Part %d", k + 1);
  }
  else {
    int *at, n = pick(x, features, D, "parts", &at);
    if (n != 3) mi_input_error("parts", NULL, "`parts` must select exactly 3 features, or be a list of 3 sets of them (it selects %d).", n);
    for (int k = 0; k < 3; k++) { p->at[k] = at + k; p->n[k] = 1; lab[k] = feature_name(features, at[k]); }
    // (Of a logical vector, the names of those that it selects.)
    if (own && own->n != 3) own = mi_take(own, at, 3);
  }
  for (int k = 0; own && own->type == MI_T_STRING && k < 3; k++) if (own->v.s[k] && *own->v.s[k]) lab[k] = own->v.s[k];
  for (int k = 0; k < 3; k++) if (!lab[k]) lab[k] = "NA";
  p->label = mi_make_unique(lab, 3);
}


//======================================================
// Samples mode: the points, the centre and the regions
// (tp_samples()).
//======================================================

// The orthonormal basis of the log ratios, 2 x 3, rows adding up to 0: tp_basis().
static double basis (int i, int j) { return i ? (j < 2 ? 1 : -2) / sqrt(6) : (j == 0 ? 1 : j == 1 ? -1 : 0) / sqrt(2); }

// Points given by their log ratios (n x 2), as a matrix of the parts, x and y.
static mi_node *from_ratios (const double *E, int n, const double *center, const mi_node *columns) {
  mi_node *m = mi_matrix(NULL, n, 5, NULL, columns);
  double  *P = m->v.d;
  for (int j = 0; j < 3; j++) for (int i = 0; i < n; i++) P[i + (size_t) j * n] = exp(E[i] * basis(0, j) + E[i + (size_t) n] * basis(1, j));
  close_rows(P, n);
  if (center) {
    for (int j = 0; j < 3; j++) for (int i = 0; i < n; i++) P[i + (size_t) j * n] /= center[j];
    close_rows(P, n);
  }
  places(P, n, P + 3 * (size_t) n, P + 4 * (size_t) n);
  return m;
}

// tp_path(): the straight lines through the k points of `E`, SEGMENT points each; back to
// the first when `closed`, else to the last. How many.
static int path_of (const double *E, int k, int closed, double **out) {
  int     lines = closed ? k : k - 1, n = lines * SEGMENT + !closed;
  double *v     = *out = dt_doubles(2 * (size_t) n);
  for (int s = 0; s < lines; s++) for (int i = 0; i < SEGMENT; i++) for (int j = 0; j < 2; j++) {
    double t = i * 0.02;
    v[s * SEGMENT + i + j * n] = (1 - t) * E[s + j * k] + t * E[(s + 1) % k + j * k];
  }
  for (int j = 0; j < 2 && !closed; j++) v[n - 1 + j * n] = E[k - 1 + j * k];
  return n;
}

static mi_node *region_of (const char *kind, const char *color, const double *x, const double *y, int n, int closed) {
  return mi_list(5, "kind", mi_string(kind), "color", mi_string(color), "x", dt_nums(x, (size_t) n), "y", dt_nums(y, (size_t) n), "closed", mi_flag(closed));
}

// A list by the groups' names, of those that have one.
typedef struct { mi_node **v; const char **name; int n; } named_t;
static void add_named (named_t *l, const char *name, mi_node *v) { l->name[l->n] = name; l->v[l->n++] = v; }
static mi_node *named_list (const named_t *l) {
  mi_node *x = mi_node_new(mi_result_pool(), MI_T_LIST, (size_t) l->n);
  for (int k = 0; k < l->n; k++) x->v.list[k] = l->v[k];
  if (l->n) mi_set(x, "names", mi_strings(l->name, l->n));
  return x;
}

static void run_samples (mi_frame_t *f, const mi_samples_of_t *s, points_t *o) {

  const mi_node *features = mi_table_names(&f->counts, 3 - f->margin), *values = NULL, *ell_arg = mi_frame_value(f, "ellipses");
  int            n = s->n, D = mi_n_features(f), center = mi_flag_arg(f, "center"), hulls = mi_flag_arg(f, "hulls"), spiders = ov_spiders(mi_frame_value(f, "spiders")), m = 0;
  double         level;
  int            kind = ov_kind(ell_arg, mi_frame_value(f, "conf_level"), &level);
  parts_t        parts;
  read_parts(mi_frame_value(f, "parts"), features, D, &parts);
  int *part = mi_int_alloc((size_t) D);
  for (int j = 0; j < D; j++) part[j] = -1;
  for (int k = 0; k < 3; k++) for (int i = 0; i < parts.n[k]; i++) part[parts.at[k][i]] = k;

  pl_groups_t g;
  int         grouped = dw_groups(f, s, 0, &g, &values);

  // The samples with counts in the parts.
  double *Y = dt_doubles(3 * (size_t) n);
  init_n_ptrs(10);
  ternary_sums(mi_table_matrix(&f->counts, f->margin), part, Y);
  free_all();
  char *keep = (char *) mi_alloc((size_t) n + 1, 1);
  int  *at   = mi_int_alloc((size_t) n);
  for (int i = 0; i < n; i++) { keep[i] = Y[i] + Y[i + (size_t) n] + Y[i + 2 * (size_t) n] > 0; if (keep[i]) at[m++] = i; }
  if (!m) mi_input_error(NULL, NULL, "Every sample has 0 in all three parts, so there is nothing to draw.");
  dw_left_out(s, keep, "three parts are");
  if (g.code)   for (int k = 0; k < m; k++) g.code[k] = g.code[at[k]];
  if (g.values) { double *v = dt_doubles((size_t) m); for (int k = 0; k < m; k++) v[k] = g.values[at[k]]; g.values = v; }
  g.n = m;
  const mi_node *col = dw_colors(f), *pch = mi_frame_value(f, "pch");
  if (IS_NULL(pch) || !mi_is_atomic(pch) || !pch->n) pch = NULL;
  if (col && !grouped && (int) col->n == n) col = mi_take(col, at, m);
  if (pch && !g.code  && (int) pch->n == n) pch = mi_take(pch, at, m);

  // The pseudocount, where logs are taken; one that was given is checked in any case.
  int            logs = center || kind != OV_NONE || hulls || spiders;
  const mi_node *want = mi_frame_value(f, "pseudocount");
  double         pc   = logs || !mi_is_auto(want) ? mi_log_pseudocount(f, want, "the log ratios of a ternary plot", MI_PC_CONSTANT) : 0;
  if (!logs) pc = 0;

  mi_node *col3[6];
  double  *P = dt_doubles(3 * (size_t) m), *L = NULL, *mid = NULL;
  int      zero = 0;
  for (int j = 0; j < 3; j++) for (int k = 0; k < m; k++) P[k + (size_t) j * m] = Y[at[k] + (size_t) j * n] + pc;
  close_rows(P, m);
  for (int k = 0; k < 3 * m; k++) zero |= P[k] == 0;
  if (logs) {
    L = dt_doubles(3 * (size_t) m);
    for (int k = 0; k < 3 * m; k++) L[k] = log(P[k]);
  }
  if (center) {
    mid = dt_doubles(3);
    mi_col_sums(L, (size_t) m, 3, 1, 0, mid);
    for (int j = 0; j < 3; j++) mid[j] = exp(mid[j]);
    double sum = mi_sum(mid, 3, 0);
    for (int j = 0; j < 3; j++) mid[j] /= sum;
    for (int j = 0; j < 3; j++) for (int k = 0; k < m; k++) P[k + (size_t) j * m] /= mid[j];
    close_rows(P, m);
  }
  o->center = mid;

  // The regions of each group, or of all: worked out in log ratios.
  fig_dev_t dev;
  pl_look_t look;
  memset(&dev, 0, sizeof(dev));
  pl_used(&g, NULL, m);
  pl_look(&g, m, col, pch, &dev, &look);
  int         sets = g.code ? g.n_levels : 1, regions = 0, n_none = 0;
  named_t     list[3];
  mi_node   **region[3];
  const char *none_of = NULL, **none = pl_words(sets);
  for (int j = 0; j < 3; j++) {
    list[j].v    = (mi_node **) mi_alloc((size_t) sets + 1, sizeof(mi_node *));
    list[j].name = pl_words(sets);
    list[j].n    = 0;
    region[j]    = (mi_node **) mi_alloc((size_t) sets + 1, sizeof(mi_node *));
  }
  const char *const COLS[5] = { parts.label[0], parts.label[1], parts.label[2], "x", "y" };
  mi_node          *columns = mi_strings(COLS, 5);
  if ((kind != OV_NONE || hulls || spiders) && g.values) ov_no_groups(kind, hulls, spiders);
  else if (kind != OV_NONE || hulls || spiders) {
    double *Z = dt_doubles(2 * (size_t) m);
    for (int j = 0; j < 2; j++) for (int k = 0; k < m; k++) Z[k + (size_t) j * m] = L[k] * basis(j, 0) + L[k + (size_t) m] * basis(j, 1) + L[k + 2 * (size_t) m] * basis(j, 2);
    for (int q = 0; q < sets; q++) {
      const char *name  = !g.code ? "all" : g.levels[q] ? g.levels[q] : "NA", *color = !g.code ? (look.one_color ? look.color[0] : none_of) : look.pal[q];
      int         c = 0, *row = mi_int_alloc((size_t) m);
      for (int k = 0; k < m; k++) if (!g.code || g.code[k] == q) row[c++] = k;
      if (!c) continue;
      double *z = dt_doubles(2 * (size_t) c);
      for (int j = 0; j < 2; j++) for (int k = 0; k < c; k++) z[k + j * c] = Z[row[k] + (size_t) j * m];
      if (kind != OV_NONE) {
        ov_region_t r;
        if (!ov_ellipse(z, c, kind, level, NULL, &r)) none[n_none++] = name;
        else {
          mi_node *E = from_ratios(r.xy, OV_POINTS, mid, columns);
          region[2][list[2].n] = region_of("ellipse", color, E->v.d + 3 * OV_POINTS, E->v.d + 4 * OV_POINTS, OV_POINTS, 1);
          add_named(&list[2], name, E);
        }
      }
      if (hulls) {
        int    *corner = mi_int_alloc((size_t) c + 1), v = ov_hull(z, c, corner);
        double *h = dt_doubles(2 * (size_t) v), *path;
        for (int j = 0; j < 2; j++) for (int k = 0; k < v; k++) h[k + j * v] = z[corner[k] + j * c];
        if (v) {
          int      len = path_of(h, v, v >= 3, &path);
          mi_node *E   = from_ratios(path, len, mid, columns);
          region[1][list[1].n] = region_of("hull", color, E->v.d + 3 * (size_t) len, E->v.d + 4 * (size_t) len, len, v >= 3);
          add_named(&list[1], name, E);
        }
      }
      double heart[2];
      if (spiders && ov_center(z, c, 2, spiders == 2, NULL, heart)) {
        int     one = SEGMENT + 2, len = c * one;   // (A missing value ends each leg.)
        double *x = dt_doubles(2 * (size_t) len), *y = x + len, *path;
        for (int k = 0; k < c; k++) {
          double   leg[4] = { z[k], heart[0], z[k + c], heart[1] };
          int      np = path_of(leg, 2, 0, &path);
          mi_node *E  = from_ratios(path, np, mid, NULL);
          memcpy(x + k * one, E->v.d + 3 * (size_t) np, (size_t) np * sizeof(double));
          memcpy(y + k * one, E->v.d + 4 * (size_t) np, (size_t) np * sizeof(double));
          x[k * one + np] = y[k * one + np] = MI_NA_REAL;
        }
        region[0][list[0].n] = region_of("spider", color, x, y, len, 0);
        add_named(&list[0], name, from_ratios(heart, 1, mid, columns));
      }
    }
    if (n_none) mi_warning("No ellipse for %s with fewer than 3 samples or collinear log ratios: %s.", n_none == 1 ? "1 group" : mi_text("%d groups", n_none), mi_name_list(none, n_none));
  }
  for (int j = 0; j < 3; j++) regions += list[j].n;
  o->regions = mi_node_new(mi_result_pool(), MI_T_LIST, (size_t) regions);
  for (int j = 0, k = 0; j < 3; j++) for (int i = 0; i < list[j].n; i++) o->regions->v.list[k++] = region[j][i];

  // The table, a row per sample.
  o->n = m;
  o->x = dt_doubles((size_t) m);
  o->y = dt_doubles((size_t) m);
  places(P, m, o->x, o->y);
  for (int j = 0; j < 3; j++) col3[j] = dt_nums(P + (size_t) j * m, (size_t) m);
  col3[3] = dt_nums(o->x, (size_t) m);
  col3[4] = dt_nums(o->y, (size_t) m);
  o->out  = table_of(col3, COLS, 5, m);
  const char **rows = pl_words(m);
  for (int k = 0; k < m; k++) rows[k] = s->labels ? s->labels[at[k]] : mi_text("%d", at[k] + 1);
  dt_row_names(o->out, rows);
  if (grouped) {
    mi_node *v;
    if (g.values) v = dt_nums(g.values, (size_t) m);
    else {
      v = mi_node_new(mi_result_pool(), MI_T_INTEGER, (size_t) m);
      for (int k = 0; k < m; k++) v->v.i[k] = g.code[k] + 1;
      static const char *const PLAIN[] = { "factor", NULL }, *const ORDERED[] = { "ordered", "factor", NULL };
      mi_set(v, "levels", mi_strings(g.levels, g.n_levels));
      mi_set(v, "class", mi_words(mi_node_inherits(values, "ordered") ? ORDERED : PLAIN));
    }
    mi_df_add(o->out, "group", v);
    // (The class is last after a column was given to a data frame with `$<-`.)
    mi_node *cls = mi_node_attr(o->out, "class");
    mi_node_set_attr(mi_result_pool(), o->out, "class", NULL);
    mi_node_set_attr(mi_result_pool(), o->out, "class", cls);
  }
  mi_set(o->out, "mode", mi_string("samples"));
  if (mid) mi_set(o->out, "center", mi_named(dt_nums(mid, 3), mi_strings(parts.label, 3)));
  mi_set(o->out, "pseudocount", mi_dbl(pc));
  mi_set(o->out, "ellipses", named_list(&list[2]));
  mi_set(o->out, "hulls",    named_list(&list[1]));
  mi_set(o->out, "spiders",  named_list(&list[0]));

  // What is said of it.
  const char *notes[4];
  int         q = 0;
  if (mid) o->caption[q++] = mi_text("Centred: perturbed by the inverse of the geometric mean (%s, %s, %s)", fig_num(mid[0]), fig_num(mid[1]), fig_num(mid[2]));
  if (logs && pc > 0) o->caption[q++] = mi_text("pseudocount %s", fig_num(pc));
  if (!logs && zero)  o->caption[q++] = "zeros drawn on the edges";
  if (m < n)          o->caption[q++] = mi_text("%d sample%s with no counts in the parts left out", n - m, n - m == 1 ? "" : "s");
  ov_notes(kind, level, hulls, spiders, 0, "regions", notes);
  for (int k = 0; k < 3; k++) if (notes[k]) o->caption[q++] = notes[k];
  o->n_caption = q;
  o->vertex    = parts.label;
  o->main      = mi_text("Ternary plot of %s, %s, %s", parts.label[0], parts.label[1], parts.label[2]);

  // The points' look, and the legend's.
  o->color = grouped ? mi_strings(look.color, m) : col ? fig_colors(col, "col") : NULL;
  if (o->color && !grouped && o->color->n == 1 && !o->color->v.s[0]) o->color = mi_strings(look.color, 1);
  o->shape = g.code && (pch ? (int) pch->n : 1) == g.n_levels ? shapes(mi_ints(look.shape, m), pch) : pch ? shapes(fig_shapes(pch), pch) : mi_dbl(grouped ? 16 : 1);
  o->size  = mi_dbl(1);
  if (grouped) o->legend = mi_list(4, "labels", mi_strings(look.legend, look.n_legend), "color", mi_strings(look.legend_color, look.n_legend), "shape", mi_ints(look.legend_shape, look.n_legend),
                                   "title", g.title ? mi_string(g.title) : NULL);
}


//======================================================
// Features mode: each feature's share of the three groups'
// means (tp_features()).
//======================================================
MI_NORET static void one_each (int D) { mi_input_error(NULL, NULL, "In features mode, `col` must be one colour, one per feature (%d), or named by feature.", D); }

static void run_features (mi_frame_t *f, const mi_samples_of_t *s, points_t *o) {

  if (IS_NULL(mi_frame_value(f, "groups")))
    mi_input_error(NULL, NULL, "Give `parts` (3 features, or 3 sets of them) for samples mode, or `groups` with exactly 3 levels for features mode.");
  const mi_node *features = mi_table_names(&f->counts, 3 - f->margin);
  int            n = s->n, D = mi_n_features(f), K = 0, m = 0, *group = mi_int_alloc((size_t) n), *at = mi_int_alloc((size_t) (n > D ? n : D)), *to, size[3];
  pl_groups_t    g;
  (void) dw_groups(f, s, 1, &g, NULL);

  // The groups of the samples: a level without any is no corner.
  const char *lev[4] = { NULL, NULL, NULL, NULL };
  char       *has = (char *) mi_alloc((size_t) g.n_levels + 1, 1);
  to = mi_int_alloc((size_t) g.n_levels);
  memset(has, 0, (size_t) g.n_levels + 1);
  for (int i = 0; i < n; i++) has[g.code[i]] = 1;
  for (int j = 0; j < g.n_levels; j++) { to[j] = -1; if (has[j] && g.levels[j]) { if (K < 3) lev[K] = g.levels[j]; to[j] = K++; } }
  if (K != 3) mi_input_error("groups", NULL, "Without `parts`, `groups` must have exactly 3 levels (it has %d): each feature is placed by its mean abundance in the 3 groups.", K);
  for (int i = 0; i < n; i++) group[i] = to[g.code[i]];

  double *M = dt_doubles(3 * (size_t) D), *all = dt_doubles((size_t) D), *total = dt_doubles((size_t) n), *tot = dt_doubles((size_t) D);
  init_n_ptrs(10);
  ternary_means(mi_table_matrix(&f->counts, f->margin), group, M, all, total, size);
  free_all();
  const char *empty[3];
  int         none = 0;
  for (int k = 0; k < 3; k++) if (!size[k]) empty[none++] = lev[k];
  if (none) mi_input_error("groups", NULL, "%s no samples with counts above 0: %s.", none == 1 ? "Group has" : "Groups have", mi_name_list(empty, none));
  char *keep = (char *) mi_alloc((size_t) n + 1, 1);
  for (int i = 0; i < n; i++) keep[i] = group[i] < 0 || total[i] > 0;
  dw_left_out(s, keep, "counts are");

  mi_row_sums(M, (size_t) D, 3, 0, 0, tot);
  for (int j = 0; j < D; j++) if (tot[j] > 0) at[m++] = j;
  double      *P = dt_doubles(3 * (size_t) m), *ab = dt_doubles((size_t) m), *key = dt_doubles((size_t) m), most = 0;
  const char **name = pl_words(m), **color = pl_words(m), **pal = fig_palette(3);
  for (int k = 0; k < m; k++) {
    int top = 0;
    for (int j = 0; j < 3; j++) { P[k + (size_t) j * m] = M[at[k] + (size_t) j * D] / tot[at[k]]; if (P[k + (size_t) j * m] > P[k + (size_t) top * m]) top = j; }
    ab[k]    = all[at[k]];
    key[k]   = -ab[k];
    most     = fmax(most, ab[k]);
    name[k]  = feature_name(features, at[k]);
    color[k] = P[k + (size_t) top * m] >= 0.5 ? pal[top] : FIG_MUTED;   // The group's, where it holds at least half.
  }

  // The user's colours: one, one per feature, or some by name.
  const mi_node *given = mi_frame_value(f, "col"), *col = dw_colors(f), *own = col ? names_of(col) : NULL, *pch = mi_frame_value(f, "pch");
  if (col) {
    if (given->type != MI_T_STRING && !(mi_is_numeric(given) && !mi_node_inherits(given, "factor"))) mi_input_error("col", NULL, "`col` must be a vector of colours.");
    int named = own && own->type == MI_T_STRING;
    for (size_t k = 0; named && k < own->n; k++) named = own->v.s[k] && *own->v.s[k];
    if (!named && col->n != 1 && (int) col->n != D) one_each(D);
    mi_node *c = fig_colors(col, "col");
    if (!c) mi_input_error("col", NULL, "`col` must be a vector of colours.");
    if (named) {
      const char **every = pl_words(D);
      int         *hit;
      mi_names_t   bad = { NULL, 0, 0 };
      for (int j = 0; j < D; j++) every[j] = feature_name(features, j);
      mi_match_names(own->v.s, (int) own->n, every, D, &hit);
      for (size_t k = 0; k < own->n; k++) if (hit[k] < 0) mi_names_add(&bad, own->v.s[k]);
      if (bad.n) mi_input_error("col", NULL, "`col` names features not in `counts`: %s.", mi_name_list(bad.s, bad.n));
      mi_match_names(own->v.s, (int) own->n, name, m, &hit);
      for (size_t k = 0; k < own->n; k++) if (hit[k] >= 0) color[hit[k]] = c->v.s[k];
    }
    else for (int k = 0; k < m; k++) color[k] = c->v.s[c->n == 1 ? 0 : at[k]];
  }
  else {
    if (!IS_NULL(given)) one_each(D);   // (Of no colour at all.)
    const char *const LABELS[4] = { lev[0], lev[1], lev[2], "No majority" }, *const COLORS[4] = { pal[0], pal[1], pal[2], FIG_MUTED };
    static const int  SHAPE[4]  = { 16, 16, 16, 16 };
    o->legend = mi_list(4, "labels", mi_strings(LABELS, 4), "color", mi_strings(COLORS, 4), "shape", mi_ints(SHAPE, 4), "title", mi_string("Mostly in"));
  }
  if (!IS_NULL(pch) && mi_is_atomic(pch)) o->shape = shapes(fig_shapes((int) pch->n == D ? mi_take(pch, at, m) : pch), pch);
  if (!o->shape) o->shape = mi_dbl(16);

  // Largest first, so that small ones stay visible; sizes 0.4 to 3, by the root of the abundance.
  double      *size_of = dt_doubles((size_t) m);
  const char **ink     = pl_words(m);
  o->largest = pl_order(key, m);
  for (int k = 0; k < m; k++) { int j = o->largest[k]; size_of[k] = 0.4 + 2.6 * sqrt(ab[j] / most); ink[k] = color[j]; }
  if ((int) o->shape->n == m) o->shape = mi_take(o->shape, o->largest, m);
  o->size  = dt_nums(size_of, (size_t) m);
  o->color = mi_strings(ink, m);

  o->n = m;
  o->x = dt_doubles((size_t) m);
  o->y = dt_doubles((size_t) m);
  places(P, m, o->x, o->y);
  mi_node *col6[6];
  const char **corner = pl_words(3);
  memcpy(corner, lev, 3 * sizeof(char *));
  const char *const COLS[6] = { lev[0], lev[1], lev[2], "x", "y", "abundance" };
  for (int j = 0; j < 3; j++) col6[j] = dt_nums(P + (size_t) j * m, (size_t) m);
  col6[3] = dt_nums(o->x, (size_t) m);
  col6[4] = dt_nums(o->y, (size_t) m);
  col6[5] = dt_nums(ab, (size_t) m);
  o->out  = table_of(col6, COLS, 6, m);
  mi_df_row_names(o->out, mi_make_unique(name, m));
  mi_set(o->out, "mode",        mi_string("features"));
  mi_set(o->out, "pseudocount", mi_dbl(0));
  mi_set(o->out, "ellipses",    mi_node_new(mi_result_pool(), MI_T_LIST, 0));

  o->vertex     = corner;
  o->main       = mi_text("Mean relative abundance in %s, %s, %s", lev[0], lev[1], lev[2]);
  o->caption[0] = pl_plural(m, "feature");
  o->caption[1] = "size: mean relative abundance";
  if (m < D) o->caption[2] = mi_text("%d absent from all 3 groups left out", D - m);
  o->n_caption = 2 + (m < D);
}


static mi_node *run_plot_ternary (const mi_node *args) {

  mi_frame_t      f;
  mi_samples_of_t s;
  points_t        o;
  double          level;
  memset(&o, 0, sizeof(o));
  mi_frame_begin(&f, "plot_ternary", args);
  dw_table(&f, 0);
  int    center = mi_flag_arg(&f, "center"), grid = mi_flag_arg(&f, "grid"), kind = ov_kind(mi_frame_value(&f, "ellipses"), mi_frame_value(&f, "conf_level"), &level);
  int    hulls  = mi_flag_arg(&f, "hulls"), spiders = ov_spiders(mi_frame_value(&f, "spiders"));
  double fill   = ov_fill(mi_frame_value(&f, "fill")), labels = dw_count(&f, "labels");
  (void) dw_legend(&f);
  mi_check_values(&f, MI_V_NUMERIC | MI_V_FINITE | MI_V_NONNEG);
  dw_samples(&f, &s);

  if (IS_NULL(mi_frame_value(&f, "parts"))) {
    if (center) mi_input_error("center", NULL, "`center` applies to samples mode only (with `parts`): in features mode, group means are often 0.");
    if (kind != OV_NONE || hulls || spiders)
      mi_input_error("ellipses", NULL, "`ellipses`, `hulls` and `spiders` apply to samples mode only (with `parts`): in features mode, group means are often 0.");
    run_features(&f, &s, &o);
  }
  else run_samples(&f, &s, &o);

  // What is drawn, and which of the features are named: the largest.
  int      m = o.n, named = o.largest && labels > 0 ? (int) fmin(labels, m) : 0;
  double  *x = dt_doubles(2 * (size_t) m), *y = x + m;
  mi_node *at = NULL;
  for (int k = 0; k < m; k++) { int j = o.largest ? o.largest[k] : k; x[k] = o.x[j]; y[k] = o.y[j]; }
  if (named) {
    const mi_node *rows = mi_node_attr(o.out, "row.names");
    at = mi_list(4, "x", dt_nums(x, (size_t) named), "y", dt_nums(y, (size_t) named), "label", mi_take(rows, o.largest, named), "color", mi_strings(o.color->v.s, named));
  }
  mi_node *drawn = mi_list(14,
    "x", dt_nums(x, (size_t) m), "y", dt_nums(y, (size_t) m), "color", o.color, "shape", o.shape, "size", o.size, "vertex", mi_strings(o.vertex, 3), "center", o.center ? dt_nums(o.center, 3) : NULL,
    "grid", mi_flag(grid), "fill", mi_dbl(fill), "main", mi_string(o.main), "caption", mi_strings(o.caption, o.n_caption), "regions", o.regions ? o.regions : mi_node_new(mi_result_pool(), MI_T_LIST, 0),
    "labels", at, "legend", o.legend);
  return dw_figure(o.out, drawn, "ternary", "ternary", dw_args(&f, "legend"));
}

static const mi_arg_t ARGS_TERNARY[] = {
  MI_ARG("counts"), MI_ARG_NULL("parts"), MI_ARG_NULL("groups"), MI_ARG_NULL("data"), MI_ARG_INT("margin", 1), MI_ARG_STR("pseudocount", "auto"), MI_ARG_LGL("center", 0),
  MI_ARG_STR("ellipses", "none"), MI_ARG_DBL("conf_level", 0.95), MI_ARG_LGL("grid", 1), MI_ARG_DBL("labels", 10), MI_ARG_STR("legend", "right"), MI_ARG_NULL("col"), MI_ARG_NULL("pch"),
  MI_ARG_LGL("hulls", 0), MI_ARG_LGL("spiders", 0), MI_ARG_DBL("fill", 0), MI_ARG("..."), MI_ARGS_END };

const mi_fn_t FNS_TERNARY[] = {
  { "plot_ternary", run_plot_ternary, ARGS_TERNARY },
  { NULL, NULL, NULL }
};
