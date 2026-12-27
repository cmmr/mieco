// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Plots over an ordination's axes or a map (figure.h, plot.h): variables and
// surfaces fitted to an ordination, spatial eigenvectors, DIABLO's blocks, and the
// frequencies of plot_frequency(). Ported from mieco's own R code:
// plot_mieco_envfit() (R/plot_tables.r), plot_mieco_ord_surface() (R/ord_surface.r),
// plot_mieco_dbmem() (R/dbmem.r), plot_mieco_diablo() (R/diablo.r), plot_frequency()
// (R/decontam.r). The contours are found by marching squares (Lorensen & Cline 1987,
// in two dimensions), written from the description; where their labels go is of our own.

#include "plot.h"
#include "ord.h"
#include "stats.h"

//======================================================
// envfit()
//======================================================
typedef struct {
  int          n_arr, n_cen, add;
  double      *arr, *cen;          // n x 2, by column.
  const char **arr_name, **cen_name, **color;   // (A colour for each row, of either.)
  double       mul;
} envfit_t;

static void paint_envfit (fig_t *f, const void *ctx) {
  const envfit_t *e = (const envfit_t *) ctx;
  int             n = e->n_arr, m = e->n_cen, k = 0, *keep = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  const char    **ca = pl_words(n), **cc = pl_words(m);
  double         *a = pl_doubles(2 * (size_t) n), mul = e->mul;
  fig_boxes_t     taken = { NULL, 0, 0 };
  fig_placed_t    cen, arr;
  if (e->add && n) {   // Arrows to 80% of the way to the plot's nearest edge.
    const double *u = f->usr;
    double        ext[4];
    for (int j = 0; j < 2; j++) {
      double lo = u[2 * j], hi = u[2 * j + 1];
      ext[2 * j] = ext[2 * j + 1] = lo < 0 && hi > 0 ? fmin(-lo, hi) : (hi - lo) / 2;
    }
    mul = pl_arrow_mul(e->arr, n, ext);
  }
  for (int i = 0; i < 2 * n; i++) a[i] = e->arr[i] * mul;
  for (int i = 0; i < n; i++) ca[i] = e->color[i];
  for (int i = 0; i < m; i++) cc[i] = e->color[i];
  if (m) {
    fig_place(f, e->cen, e->cen + m, e->cen_name, m, 0.85, 2, 0, NULL, &cen);
    for (int i = 0; i < m; i++) fig_boxes_add(&taken, cen.box[i]);
    for (int i = 0; i < m; i++) {
      double    x = fig_x(f, e->cen[i]), y = fig_y(f, e->cen[m + i]);
      fig_box_t mark = { x - 0.06, x + 0.06, y - 0.06, y + 0.06 };
      fig_boxes_add(&taken, mark);
    }
  }
  k = pl_long_enough(f, NULL, a, n, keep);
  if (k) {
    double      *v = pl_doubles(2 * (size_t) k);
    const char **s = pl_words(k);
    for (int i = 0; i < k; i++) { v[i] = a[keep[i]]; v[k + i] = a[n + keep[i]]; s[i] = e->arr_name[keep[i]]; }
    pl_draw_arrows(f, "variables", NULL, a, n, keep, k, ca, NULL, 0.08);
    fig_place(f, v, v + k, s, k, 0.8, 1, 1, &taken, &arr);
    fig_draw_placed(f, "variables", &arr, ca);
  }
  if (m) {
    fig_mark(f, "points", "centroids", FIG_DATA, 1, "x", fig_vec(e->cen, m), "y", fig_vec(e->cen + m, m), "shape", mi_int(3), "size", mi_dbl(1.2),
             "color", fig_strs(cc, m), "width", mi_dbl(2), NULL);
    fig_draw_placed(f, "centroids", &cen, cc);
  }
}

static void make_envfit (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {

  const mi_node *names = mi_node_attr(x, "names"), *ax = pl_given(k->args, "axes"), *user = pl_given(k->args, "col"), *rn = mi_node_attr(x, "row.names");
  int            n = pl_height(x), n_axes = 0;
  const char   **cols = pl_words((int) x->n);
  c->over = pl_flag_arg(k->args, "add", 0);
  double p_max = pl_limit_arg(k->args, "p_max", 0, 1, 1);
  for (size_t j = 0; j < x->n; j++) if (!pl_among(names->v.s[j], "variable level r2 p_value p_adjusted z")) cols[n_axes++] = names->v.s[j];
  double at[2] = { 1, 2 };
  if (ax && mi_is_numeric(ax) && ax->n == 2) { at[0] = mi_doubles(ax)[0]; at[1] = mi_doubles(ax)[1]; }
  if (k->in_panel && !(ax && !mi_is_numeric(ax)) && n_axes < fmax(fmax(at[0], at[1]), 2)) {   // split_few_axes()
    k->skip = mi_text("Not drawn: its %d samples give %d ax%s.", (int) k->n_samples, n_axes, n_axes == 1 ? "is" : "es");
    return;
  }
  if (n_axes < 2) mi_input_error("x", NULL, "`x` has only one axis: there is nothing to draw in two dimensions.");
  int ok = !ax || (mi_is_numeric(ax) && ax->n == 2);
  for (int j = 0; j < 2 && ok; j++) ok = mi_isfinite(at[j]) && at[j] == floor(at[j]) && at[j] >= 1 && at[j] <= n_axes;
  if (!ok || at[0] == at[1]) mi_input_error("axes", NULL, "`axes` must be two different axis numbers from 1 to %d.", n_axes);

  // (A level of a split result has p-values adjusted over the levels.)
  double      *p = pl_numbers(x, pl_column(x, "p_adjusted") ? "p_adjusted" : "p_value", NULL, n), *r2 = pl_numbers(x, "r2", NULL, n);
  double      *v = pl_numbers(x, cols[(int) at[0] - 1], NULL, n), *w = pl_numbers(x, cols[(int) at[1] - 1], NULL, n);
  const char **level = pl_strings(x, "level", NULL, n), **row = mi_labels(rn);
  envfit_t    *e = (envfit_t *) mi_alloc(1, sizeof(envfit_t));
  int          repeated = 0;
  memset(e, 0, sizeof(*e));
  c->shows_p = p_max < 1;
  for (int i = 0; i < n; i++) for (int j = 0; j < i && level[i]; j++) repeated |= level[j] && strcmp(level[i], level[j]) == 0;
  char *keep = (char *) mi_alloc((size_t) n + 1, 1);
  for (int i = 0; i < n; i++) {
    keep[i] = p_max >= 1 || (!mi_isnan(p[i]) && p[i] <= p_max);
    if (keep[i]) { if (level[i]) e->n_cen++; else e->n_arr++; }
  }
  e->arr      = pl_doubles(2 * (size_t) e->n_arr);
  e->cen      = pl_doubles(2 * (size_t) e->n_cen);
  e->arr_name = pl_words(e->n_arr);
  e->cen_name = pl_words(e->n_cen);
  e->color    = pl_colors(user ? user : mi_string("#0000CD"), n);
  e->add      = c->over;
  for (int i = 0, a = 0, m = 0; i < n; i++) if (keep[i]) {
    if (level[i]) { e->cen[m] = v[i]; e->cen[e->n_cen + m] = w[i]; e->cen_name[m++] = repeated ? pl_term(row[i]) : level[i]; }
    else { double s = sqrt(r2[i]); e->arr[a] = v[i] * s; e->arr[e->n_arr + a] = w[i] * s; e->arr_name[a++] = row[i]; }
  }

  // Arrows to 80% of the furthest centroid, or their own lengths.
  double far = 0, lim[2] = { 0, 0 };
  for (int i = 0; i < 2 * e->n_cen; i++) far = fmax(far, fabs(e->cen[i]));
  double ext[4] = { far, far, far, far };
  e->mul = e->n_arr && e->n_cen ? pl_arrow_mul(e->arr, e->n_arr, ext) : 1;
  for (int i = 0; i < 2 * e->n_arr; i++) { double q = e->arr[i] * e->mul * 1.15; fig_limits(lim, &q, 1); }
  fig_limits(lim, e->cen, 2 * e->n_cen);
  if (k->in_panel) { double wide = 0.08 * (lim[1] - lim[0]); lim[0] -= wide; lim[1] += wide; }   // (Room for the names in a small panel.)
  memcpy(c->xlim, lim, sizeof(lim));
  memcpy(c->ylim, lim, sizeof(lim));
  c->asp               = 1;
  c->text[FIG_MAIN]    = pl_title(x, "Fitted variables");
  c->text[FIG_XLAB]    = cols[(int) at[0] - 1];
  c->text[FIG_YLAB]    = cols[(int) at[1] - 1];
  c->text[FIG_CAPTION] = mi_text("%d permutations", (int) pl_number(x, "n_perm"));
  if (!c->over) {
    fig_hline(c, "guide", 0, fig_color("grey70"), 1, "dotted");
    fig_vline(c, "guide", 0, fig_color("grey70"), 1, "dotted");
  }
  fig_paint(c, 0, paint_envfit, e);
}


//======================================================
// Contours of z (nx x ny) at one level: each grid edge that
// the level crosses has a point, and each cell joins its
// points in pairs. A cell with one corner missing is the
// triangle of the others, whose long side is an edge too.
//======================================================
typedef struct { int n, *start; double *x, *y; } paths_t;   // Path k: start[k] to start[k + 1].

static void contour_paths (const double *x, int nx, const double *y, int ny, const double *z, double level, paths_t *out) {
  size_t across = (size_t) (nx - 1) * ny, sides = across + (size_t) nx * (ny - 1), all = sides + (size_t) (nx - 1) * (ny - 1);
  // Along x first, from (i, j) to (i + 1, j); then along y. Each has at most two
  // neighbours: one in each cell beside it.
  int    *next = (int *) mi_alloc(2 * all + 1, sizeof(int)), n_points = 0;
  double *px = pl_doubles(2 * all), *py = px + all;
  char   *done = (char *) mi_alloc(all + 1, 1);
  memset(done, 0, all + 1);
  for (size_t k = 0; k < 2 * all; k++) next[k] = -1;
  #define Z(i, j) z[(i) + (size_t) (j) * nx]
  for (int j = 0; j < ny; j++) for (int i = 0; i < nx; i++) for (int up = 0; up < 2; up++) {
    if (up ? j + 1 >= ny : i + 1 >= nx) continue;
    double a = Z(i, j), b = up ? Z(i, j + 1) : Z(i + 1, j);
    if (!mi_isfinite(a) || !mi_isfinite(b) || (a >= level) == (b >= level)) continue;
    size_t e = up ? across + i + (size_t) j * nx : i + (size_t) j * (nx - 1);
    double t = (level - a) / (b - a);
    px[e] = up ? x[i] : x[i] + t * (x[i + 1] - x[i]);
    py[e] = up ? y[j] + t * (y[j + 1] - y[j]) : y[j];
    n_points++;
  }
  for (int j = 0; j + 1 < ny; j++) for (int i = 0; i + 1 < nx; i++) {
    double v[4] = { Z(i, j), Z(i + 1, j), Z(i + 1, j + 1), Z(i, j + 1) };   // Round the cell.
    int none = -1, n_none = 0;
    for (int s = 0; s < 4; s++) if (!mi_isfinite(v[s])) { none = s; n_none++; }
    if (n_none > 1) continue;
    size_t edge[4] = { i + (size_t) j * (nx - 1), across + i + 1 + (size_t) j * nx, i + (size_t) (j + 1) * (nx - 1), across + i + (size_t) j * nx };
    int    hit[4], m = 0;
    for (int s = 0; s < 4; s++) {
      int to = (s + 1) % 4;
      if (s == none) continue;
      if (to == none) {   // From the corner before the missing one to that after it.
        int    q = (s + 2) % 4, ci = i + (s == 1 || s == 2), cj = j + (s > 1), qi = i + (q == 1 || q == 2), qj = j + (q > 1);
        double t = (level - v[s]) / (v[q] - v[s]);
        if ((v[s] >= level) == (v[q] >= level)) continue;
        edge[s]     = sides + i + (size_t) j * (nx - 1);
        px[edge[s]] = x[ci] + t * (x[qi] - x[ci]);
        py[edge[s]] = y[cj] + t * (y[qj] - y[cj]);
        n_points++;
        hit[m++] = s;
      }
      else if ((v[s] >= level) != (v[to] >= level)) hit[m++] = s;
    }
    // (Four of them, at a saddle: the corners that are on the middle's side are joined.)
    int first = m == 4 && ((v[0] + v[1] + v[2] + v[3]) / 4 >= level) != (v[0] >= level);
    for (int s = 0; s < m; s += 2) {
      size_t a = edge[hit[(s + first) % m]], b = edge[hit[(s + first + 1) % m]];
      next[2 * a + (next[2 * a] >= 0)] = (int) b;
      next[2 * b + (next[2 * b] >= 0)] = (int) a;
    }
  }
  #undef Z
  out->x     = pl_doubles(2 * (size_t) (2 * n_points + 2));
  out->y     = out->x + 2 * n_points + 2;
  out->start = (int *) mi_alloc((size_t) n_points + 2, sizeof(int));
  out->n     = 0;
  int at = 0;
  for (int loops = 0; loops < 2; loops++) for (size_t e = 0; e < all; e++) {   // From an end; then those without.
    if (done[e] || next[2 * e] < 0 || (!loops && next[2 * e + 1] >= 0)) continue;
    out->start[out->n++] = at;
    for (int k = (int) e, was = -1; k >= 0; ) {
      out->x[at]   = px[k];
      out->y[at++] = py[k];
      if (done[k]) break;   // (Round, to where it began.)
      done[k] = 1;
      int to = next[2 * k] == was ? next[2 * k + 1] : next[2 * k];
      if (to >= 0 && done[to] && to != (int) e) break; // # nocov: each has two neighbours
      was = k;
      k   = to;
    }
  }
  out->start[out->n] = at;
}


//======================================================
// ord_surface()
//======================================================
typedef struct { const double *x, *y, *z, *level; int nx, ny, n_levels, labels; const char *color, *dash; double width, size; } surface_t;

// The label of a path goes on its straightest stretch, clear of the labels before
// it and of the region's edges; one shorter than two labels has none. Returns 1,
// with where the stretch begins and ends along the path (in inches of it).
static int label_place (const fig_t *f, const double *x, const double *y, const double *len, int n, double wide, double tall, fig_boxes_t *used, double *from, double *to) {
  double r[4], best = 0.9, all = len[n - 1];
  fig_region(f, r);
  if (all < 2 * wide) return 0;
  fig_box_t box = { 0, 0, 0, 0 };
  int       steps = 60, found = 0;
  for (int k = 0; k <= steps; k++) {
    double s = (all - wide) * k / steps, ends[2] = { s, s + wide }, p[2][2];
    for (int j = 0, i = 1; j < 2; j++) {
      while (i < n - 1 && len[i] < ends[j]) i++;
      double t = len[i] > len[i - 1] ? (ends[j] - len[i - 1]) / (len[i] - len[i - 1]) : 0;
      p[j][0] = x[i - 1] + t * (x[i] - x[i - 1]);
      p[j][1] = y[i - 1] + t * (y[i] - y[i - 1]);
    }
    double dx = p[1][0] - p[0][0], dy = p[1][1] - p[0][1], straight = sqrt(dx * dx + dy * dy) / wide;
    // (Of stretches as straight, the one nearest the middle.)
    straight -= 0.02 * fabs(2.0 * k / steps - 1);
    double    mx = (p[0][0] + p[1][0]) / 2, my = (p[0][1] + p[1][1]) / 2, hw = fabs(dx) / 2 + tall / 2, hh = fabs(dy) / 2 + tall / 2;
    fig_box_t b = { mx - hw, mx + hw, my - hh, my + hh };
    int       clear = b.x0 > r[0] && b.x1 < r[1] && b.y0 > r[2] && b.y1 < r[3];
    for (int j = 0; j < used->n && clear; j++) clear = used->b[j].x1 < b.x0 || used->b[j].x0 > b.x1 || used->b[j].y1 < b.y0 || used->b[j].y0 > b.y1;
    if (clear && straight > best) { best = straight; found = 1; *from = s; *to = s + wide; box = b; }
  }
  if (found) fig_boxes_add(used, box);
  return found;
}

static void paint_surface (fig_t *f, const void *ctx) {
  const surface_t *s = (const surface_t *) ctx;
  fig_boxes_t      used = { NULL, 0, 0 };
  double           size = s->size / f->cex;   // (Whatever par("cex") is, as contour() has it.)
  for (int l = 0; l < s->n_levels; l++) {
    paths_t p;
    contour_paths(s->x, s->nx, s->y, s->ny, s->z, s->level[l], &p);
    if (!p.n) continue;
    const char *said = mi_as_character(s->level[l]);
    double      wide = fig_width(f, mi_text(" %s ", said), size, 1), tall = f->d->cap * f->cex * size;
    int         all = p.start[p.n], m = 0, n_lab = 0;
    double     *v = pl_doubles(2 * (size_t) (all + 6 * p.n + 1)), *w = v + all + 6 * p.n + 1, *t = pl_doubles(3 * (size_t) p.n), *q = pl_doubles(3 * (size_t) all);
    for (int k = 0; k < p.n; k++) {
      int     a = p.start[k], n = p.start[k + 1] - a;
      double *ix = q, *iy = q + all, *len = iy + all, from = INFINITY, to = INFINITY;
      if (n < 2) continue;
      for (int i = 0; i < n; i++) {
        ix[i]  = fig_x(f, p.x[a + i]);
        iy[i]  = fig_y(f, p.y[a + i]);
        len[i] = i ? len[i - 1] + sqrt((ix[i] - ix[i - 1]) * (ix[i] - ix[i - 1]) + (iy[i] - iy[i - 1]) * (iy[i] - iy[i - 1])) : 0;
      }
      if (s->labels && label_place(f, ix, iy, len, n, wide, tall, &used, &from, &to)) {
        // The line on both sides of the label, which is turned as the line is there.
        double e[2][2];
        for (int i = 0, j = 0; i < n; i++) {
          while (i && j < 2 && len[i] >= (j ? to : from)) {
            double g = len[i] > len[i - 1] ? ((j ? to : from) - len[i - 1]) / (len[i] - len[i - 1]) : 0;
            e[j][0] = p.x[a + i - 1] + g * (p.x[a + i] - p.x[a + i - 1]);
            e[j][1] = p.y[a + i - 1] + g * (p.y[a + i] - p.y[a + i - 1]);
            if (j) { v[m] = w[m] = NAN; m++; }
            v[m]   = e[j][0];
            w[m++] = e[j][1];
            j++;
          }
          if (len[i] < from || len[i] > to) { v[m] = p.x[a + i]; w[m++] = p.y[a + i]; }
        }
        double dx = fig_x(f, e[1][0]) - fig_x(f, e[0][0]), dy = fig_y(f, e[1][1]) - fig_y(f, e[0][1]), turn = atan2(dy, dx) * 180 / M_PI;
        t[n_lab]             = (e[0][0] + e[1][0]) / 2;
        t[p.n + n_lab]       = (e[0][1] + e[1][1]) / 2;
        t[2 * p.n + n_lab++] = turn > 90 ? turn - 180 : turn <= -90 ? turn + 180 : turn;
      }
      else for (int i = 0; i < n; i++) { v[m] = p.x[a + i]; w[m++] = p.y[a + i]; }
      v[m] = w[m] = NAN;
      m++;
    }
    fig_mark(f, "lines", "contours", FIG_DATA, 1, "x", fig_vec(v, m), "y", fig_vec(w, m), "color", mi_string(s->color), "width", mi_dbl(s->width),
             "dash", s->dash && strcmp(s->dash, "solid") != 0 ? mi_string(s->dash) : NULL, NULL);
    for (int k = 0; k < n_lab; k++)
      fig_mark(f, "text", "contours", FIG_DATA, 1, "x", mi_dbl(t[k]), "y", mi_dbl(t[p.n + k]), "label", mi_string(said), "size", mi_dbl(size), "font", mi_int(1),
               "color", mi_string(s->color), "h", mi_dbl(0.5), "v", mi_dbl(0.5), "angle", mi_dbl(t[2 * p.n + k]), NULL);
  }
}

static const char *surface_caption (const mi_node *x, int flat) {
  static const char *const BASIS[][2] = { { "tp", "thin plate regression spline" }, { "ts", "thin plate spline with shrinkage" }, { "ds", "Duchon spline" },
    { "cr", "cubic regression spline" }, { "cs", "cubic regression spline with shrinkage" }, { "ps", "P-spline" } };
  const char    *bs = pl_text(x, "bs"), *basis = "", *model, *notes[3];
  const mi_node *kn = pl_attr(x, "n_knots");
  int            n_grid = (int) pl_number(x, "n_grid"), one = kn && kn->n == 1, k = kn ? mi_int_of(kn, 0) : 0;
  for (int j = 0; j < 6; j++) if (bs && strcmp(BASIS[j][0], bs) == 0) basis = BASIS[j][1];
  if (one && k <= 1) model = "linear trend surface";
  else if (one && k == 2) model = "quadratic trend surface";
  else {
    model = mi_text("%s%s, k = %d", pl_true(x, "isotropic") ? "" : "tensor product ", basis, k);
    for (size_t j = 1; kn && j < kn->n; j++) model = mi_text("%s x %d", model, mi_int_of(kn, j));
  }
  notes[0] = mi_text("GAM (%s, %s): %s", pl_text(x, "family"), pl_text(x, "method"), model);
  notes[1] = mi_text("%d x %d grid%s", n_grid, n_grid, pl_true(x, "hull") ? " within the samples' convex hull" : "");
  notes[2] = flat ? "the surface is flat: no contours" : NULL;
  return fig_notes(notes, 3);
}

static void make_surface (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {

  const mi_node *lev = pl_given(k->args, "levels"), *user = pl_given(k->args, "col"), *var = mi_node_get(k->args, "variable");
  double         n_levels = 10, v;
  c->over = pl_flag_arg(k->args, "add", 0);
  int labels = pl_flag_arg(k->args, "labels", 1), n = pl_height(x), i = 0;
  const mi_node *nl = mi_node_get(k->args, "n_levels");
  if (nl && (!mi_one_number(nl, &n_levels) || !mi_isfinite(n_levels) || n_levels < 1)) mi_input_error("n_levels", NULL, "`n_levels` must be a number of at least 1.");
  if (lev && (!mi_is_numeric(lev) || !lev->n || mi_any_missing(lev))) mi_input_error("levels", NULL, "`levels` must be numbers, or NULL.");
  const char **vars = pl_strings(x, "variable", NULL, n);
  if (var) {
    i = var->type == MI_T_STRING && var->n == 1 ? pl_find(vars, n, var->v.s[0]) : mi_one_number(var, &v) && v == floor(v) && v >= 1 && v <= n ? (int) v - 1 : -1;
    if (i < 0) mi_input_error("variable", NULL, "`variable` must be one of %s, or a number from 1 to %d.", mi_name_list(vars, n), n);
  }

  const mi_node *grid = pl_attr(x, "grid"), *g = grid && grid->type == MI_T_LIST && (size_t) i < grid->n ? grid->v.list[i] : NULL, *gx = g ? mi_node_get(g, "x") : NULL, *gy = g ? mi_node_get(g, "y") : NULL;
  pl_matrix_t    z, co;
  if (!gx || !gy || !pl_matrix(mi_node_get(g, "z"), &z) || z.n != (int) gx->n || z.p != (int) gy->n || !pl_matrix(pl_attr(x, "coords"), &co) || co.p < 2)
    mi_input_error("x", NULL, "`x` must be an ord_surface() result.");
  double lim[2] = { INFINITY, -INFINITY };
  fig_limits(lim, z.x, z.n * z.p);
  int flat = !(lim[1] >= lim[0]) || lim[1] - lim[0] <= 1e-12 * fmax(1, fmax(fabs(lim[0]), fabs(lim[1])));

  if (!c->over) {
    double     *row_f = pl_maybe(x, "F", NULL, n), *chi = pl_maybe(x, "chisq", NULL, n);
    const char *stat = row_f && !mi_isnan(row_f[i]) ? mi_text("F = %s", pl_num(row_f[i], 3)) : mi_text("chi-square = %s", pl_num(chi ? chi[i] : NAN, 3));
    // (A level of a split result has p-values adjusted over the levels.)
    const char *p = fig_p(pl_numbers(x, pl_column(x, "p_adjusted") ? "p_adjusted" : "p_value", NULL, n)[i]);
    const char *const *ax = pl_attr(x, "axes") ? pl_attr(x, "axes")->v.s : NULL;
    c->shows_p           = 1;
    c->text[FIG_SUB]     = mi_text("edf %s, %s, p %s, deviance explained %s%%", pl_num(pl_numbers(x, "edf", NULL, n)[i], 3), stat, p[0] == '<' ? p : mi_text("= %s", p),
                                   pl_num(100 * pl_numbers(x, "dev_explained", NULL, n)[i], 3));
    c->text[FIG_MAIN]    = n == 1 ? pl_title(x, mi_text("Surface of %s", vars[i])) : mi_text("Surface of %s", vars[i]);
    c->text[FIG_CAPTION] = surface_caption(x, flat);
    c->text[FIG_XLAB]    = ax ? ax[0] : NULL;
    c->text[FIG_YLAB]    = ax ? ax[1] : NULL;
    c->asp               = 1;
    fig_limits_none(c->xlim);
    fig_limits_none(c->ylim);
    fig_limits(c->xlim, co.x, co.n);
    fig_limits(c->ylim, co.x + co.n, co.n);
    fig_args_t  a = *k->a;
    fig_style_t s = { mi_int(1), NULL, mi_string(fig_color("grey55")), NULL, NULL };
    a.col = a.lwd = NULL;   // (The contours'.)
    fig_points(c, &a, co.x, co.x + co.n, co.n, s);
  }
  if (flat) return;
  surface_t *s = (surface_t *) mi_alloc(1, sizeof(surface_t));
  s->x      = mi_doubles(gx);
  s->y      = mi_doubles(gy);
  s->z      = z.x;
  s->nx     = z.n;
  s->ny     = z.p;
  s->labels = labels;
  s->color  = user ? pl_colors(user, 1)[0] : "#D55E00";
  s->width  = fig_user_number(k->a->lwd, 1);
  s->dash   = fig_dash(k->a->lty, "solid");
  s->size   = fig_user_number(mi_node_get(k->args, "labcex"), 0.6);
  if (lev) { s->level = mi_doubles(lev); s->n_levels = (int) lev->n; }
  else s->level = fig_pretty(lim[0], lim[1], n_levels > 1000 ? 1000 : (int) n_levels, &s->n_levels);
  fig_paint(c, 0, paint_surface, s);
}


//======================================================
// dbmem()'s maps
//======================================================
static mi_node *draw_map (const mi_node *x, const char *type, const mi_node *args, const mi_node *device) {

  const mi_node *co = pl_given(args, "coords"), *mems = pl_given(args, "mems");
  pl_matrix_t    m;
  const double  *xy[2] = { NULL, NULL };
  const char    *lab[2] = { NULL, NULL };
  int            rows = -1, n_num = 0, K;
  (void) type;
  if (!co) mi_input_error("coords", NULL, "plot_map() needs `coords`: the samples' coordinates, one row per sample of `x`, such as plot_map(x, coords).");
  if (!pl_matrix(x, &m) || !(K = m.p)) mi_input_error("x", NULL, "`x` has no MEMs to plot.");
  const mi_node *dim = mi_node_attr(co, "dim"), *names = mi_node_attr(co, "names");
  if (mi_node_inherits(co, "data.frame")) {
    rows = pl_height(co);
    for (size_t j = 0; j < co->n; j++) if (mi_is_numeric(co->v.list[j]) && !mi_node_inherits(co->v.list[j], "factor")) {
      if (n_num < 2) { xy[n_num] = mi_doubles(co->v.list[j]); lab[n_num] = names->v.s[j]; }
      n_num++;
    }
  }
  else if (dim && dim->n == 2) {
    const char *const *cn = pl_columns(co);
    rows  = mi_int_of(dim, 0);
    n_num = mi_is_numeric(co) ? mi_int_of(dim, 1) : 0;
    for (int j = 0; j < 2 && j < n_num; j++) { xy[j] = mi_doubles(co) + (size_t) j * rows; lab[j] = cn ? cn[j] : mi_text("V%d", j + 1); }
  }
  else mi_input_error("coords", NULL, "`coords` must be a matrix or data frame of the samples' coordinates.");
  if (n_num < 2 || rows != m.n) mi_input_error("coords", NULL, "`coords` must have one row per sample of `x` (%d) and at least two numeric columns.", m.n);
  for (int j = 0; j < 2; j++) for (int i = 0; i < rows; i++) if (!mi_isfinite(xy[j][i])) mi_input_error("coords", NULL, "`coords` must not contain NA, NaN, or infinite values.");

  const char *const *cn = pl_columns(x);
  const char       **nms = pl_words(K);
  int                n = mems ? (int) mems->n : K < 4 ? K : 4, *at = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  for (int j = 0; j < K; j++) nms[j] = cn ? cn[j] : mi_text("MEM%d", j + 1);
  if (mems && mems->type == MI_T_STRING) {
    const char **bad = pl_words(n);
    int          q = 0;
    for (int j = 0; j < n; j++) if ((at[j] = pl_find(nms, K, mems->v.s[j])) < 0) bad[q++] = mems->v.s[j];
    if (q) mi_input_error("mems", NULL, "`mems` names MEMs that are not in `x`: %s", mi_name_list(bad, q));
  }
  else for (int j = 0; j < n; j++) {
    double v = !mems ? j + 1 : mi_is_numeric(mems) ? mi_doubles(mems)[j] : NAN;
    if (!(v >= 1 && v <= K && v == floor(v))) n = 0; else at[j] = (int) v - 1;
  }
  if (!n) mi_input_error("mems", NULL, "`mems` must be column numbers or names of `x`, from 1 to %d.", K);

  fig_dev_t    d;
  fig_args_t   a;
  fig_device(device, &d);
  fig_args_read(args, &d, &a);
  fig_chart_t   *c = (fig_chart_t *) mi_alloc((size_t) n, sizeof(fig_chart_t));
  const mi_node *cex = a.cex && mi_is_numeric(a.cex) && a.cex->n ? a.cex : NULL;
  mi_node       *col = fig_colors(a.col, "col");
  const char    *title = "Moran's Eigenvector Maps";
  for (int j = 0; j < n; j++) {
    const double *v = m.x + (size_t) at[j] * m.n;
    double       *size = pl_doubles((size_t) m.n), most = DBL_MIN;
    int          *shape = (int *) mi_alloc((size_t) m.n + 1, sizeof(int));
    for (int i = 0; i < m.n; i++) most = fmax(most, fabs(v[i]));
    for (int i = 0; i < m.n; i++) { size[i] = (cex ? mi_doubles(cex)[(size_t) i % cex->n] : 2) * sqrt(fabs(v[i]) / most); shape[i] = v[i] >= 0 ? 15 : 0; }
    fig_chart_new(&c[j]);
    c[j].text[FIG_MAIN] = n == 1 ? mi_text("%s: %s", title, nms[at[j]]) : nms[at[j]];
    c[j].text[FIG_XLAB] = lab[0];
    c[j].text[FIG_YLAB] = lab[1];
    c[j].asp = 1;
    c[j].las = 1;
    fig_limits_none(c[j].xlim);
    fig_limits_none(c[j].ylim);
    fig_limits(c[j].xlim, xy[0], rows);
    fig_limits(c[j].ylim, xy[1], rows);
    fig_add(&c[j], 0, "points", "samples", 1, "x", fig_vec(xy[0], rows), "y", fig_vec(xy[1], rows), "shape", fig_ints(shape, m.n), "size", fig_dbls(size, m.n),
            "color", col ? col : mi_string("#000000"), "width", mi_dbl(1), NULL);
  }
  if (n == 1) return fig_chart_figure(c, &a, &d);
  static const double NONE[4] = { 0, 0, 0, 0 }, MAR[4] = { 2.5, 2.5, 2.5, 1 };
  fig_grid_t g;
  int        nr = (int) floor(sqrt(n)), nc = (n + nr - 1) / nr;
  mi_node  **panel = (mi_node **) mi_alloc((size_t) n, sizeof(mi_node *));
  d.mgp[0] = 1.5;
  d.mgp[1] = 0.5;
  d.mgp[2] = 0;
  fig_open(&d, 1);
  fig_grid(&g, &d, nr, nc, NONE, MAR);
  for (int j = 0; j < n; j++) {
    fig_t  f;
    double cell[4];
    fig_grid_cell(&g, j, &f, cell);
    fig_chart_draw(&f, &c[j], &a);
    panel[j] = fig_panel(&f, nms[at[j]], cell);
    memcpy(g.d.mai, f.grown, sizeof(f.grown));
  }
  return fig_figure(&g.d, title, panel, n, &g.page);
}


//======================================================
// diablo()
//======================================================
// The user's arguments but `not`, and `n` more: a name and a node each.
static mi_node *other_args (const mi_node *args, const char *not, int n, const char *const *name, mi_node *const *value) {
  const mi_node *names = args ? mi_node_attr(args, "names") : NULL;
  size_t         m = 0, k = 0;
  for (size_t j = 0; names && j < args->n; j++) m += !pl_among(names->v.s[j], not);
  mi_node *out = mi_node_new(NULL, MI_T_LIST, m + (size_t) n);
  for (int j = 0; j < n; j++) mi_node_set(NULL, out, k++, name[j], value[j]);
  for (size_t j = 0; names && j < args->n; j++) if (!pl_among(names->v.s[j], not)) mi_node_set(NULL, out, k++, names->v.s[j], args->v.list[j]);
  return out;
}

// plot_legend_outer_reserve() and _draw(): the page's legend in its outer margin.
int pl_page_legend (fig_grid_t *g, int side, const char *const *labels, int n, const char *const *color, const int *shape, const char *const *dash, fig_legend_t *l) {
  fig_t  one;
  double cell[4];
  fig_grid_cell(g, 0, &one, cell);
  memset(l, 0, sizeof(*l));
  if (!side || !fig_legend_layout(&one, side == 1, labels, n, NULL, 0.8, dash != NULL, l)) return 0;
  l->size   *= g->d.cex;
  l->color   = color;
  l->shape   = shape;
  l->n_shape = 1;
  l->dash    = dash;
  if (l->right) g->omi[3] += l->w + 0.1; else g->omi[0] += l->h;
  return 1;
}
void pl_outer_legend (fig_grid_t *g, const fig_legend_t *l) {
  if (l->right) fig_legend_at(&g->page, l, g->d.width - l->w - 0.05, g->d.height - g->omi[2]);
  else          fig_legend_at(&g->page, l, g->d.width / 2, 0.05);
}

static void paint_circles (fig_t *f, const void *ctx) {
  double v[4][200];
  (void) ctx;
  for (int k = 0; k < 200; k++) {
    double t = 2 * M_PI * k / 199;
    v[0][k] = cos(t);
    v[1][k] = sin(t);
    v[2][k] = 0.5 * v[0][k];
    v[3][k] = 0.5 * v[1][k];
  }
  fig_mark(f, "lines", "guide", FIG_DATA, 1, "x", fig_vec(v[0], 200), "y", fig_vec(v[1], 200), "color", mi_string(fig_color("grey60")), "width", mi_dbl(1), NULL);
  fig_mark(f, "lines", "guide", FIG_DATA, 1, "x", fig_vec(v[2], 200), "y", fig_vec(v[3], 200), "color", mi_string(fig_color("grey80")), "width", mi_dbl(1), "dash", mi_string("dashed"), NULL);
}

static mi_node *draw_diablo (const mi_node *x, const char *type, const mi_node *args, const mi_node *device) {

  static const int   DOT[] = { 16 }, SQUARE[] = { 15 };
  const mi_node     *sc = pl_need(mi_node_get(x, "scores"), "scores", 2), *blocks = pl_given(args, "blocks"), *user = pl_given(args, "col"), *axes = mi_node_get(args, "axes"), *one = pl_given(args, "axis");
  int                side = pl_legend_arg(mi_node_get(args, "legend")), B = (int) sc->n, n, scatter = strcmp(type, "scatter") == 0, pairs = strcmp(type, "diablo") == 0;
  const char *const *bn = mi_node_attr(sc, "names")->v.s;
  pl_matrix_t        m;
  if (!pl_matrix(sc->v.list[0], &m) || !m.p) mi_input_error("x", NULL, "`x` has no components to plot.");
  int  K = m.p, *use = (int *) mi_alloc((size_t) B + (blocks ? blocks->n : 0) + 1, sizeof(int));
  if (!blocks) for (n = 0; n < B; n++) use[n] = n;
  else {
    int ok = blocks->n > 0 && (blocks->type == MI_T_STRING || mi_is_numeric(blocks));
    n = 0;
    for (size_t j = 0; ok && j < blocks->n; j++) {
      double v  = blocks->type == MI_T_STRING ? pl_find(bn, B, blocks->v.s[j]) + 1 : mi_doubles(blocks)[j];
      int    at = v >= 1 && v <= B && v == floor(v) ? (int) v - 1 : -1, had = 0;
      if (at < 0) { ok = 0; break; }
      for (int i = 0; i < n; i++) had |= use[i] == at;
      if (!had) use[n++] = at;
    }
    if (!ok) mi_input_error("blocks", NULL, "`blocks` must name blocks of `x` (%s).", mi_name_list(bn, B));
  }
  const mi_node *grp = pl_attr(sc->v.list[0], "groups"), *lev = mi_node_attr(grp, "levels");
  int            G = (int) lev->n;
  double         ax[2] = { 1, 2 }, a = 1;
  fig_dev_t      d;
  fig_args_t     ga;
  fig_device(device, &d);
  fig_args_read(args, &d, &ga);
  const char *title = ga.text[FIG_MAIN] ? ga.text[FIG_MAIN] : pl_title(x, NULL), **said = pl_words(n);
  for (int j = 0; j < n; j++) said[j] = bn[use[j]];
  ga.has[FIG_MAIN] = 0;
  if (axes) {
    int bad = !mi_is_numeric(axes) || axes->n != 2;
    for (int j = 0; j < 2 && !bad; j++) { ax[j] = mi_doubles(axes)[j]; bad = !(ax[j] >= 1 && ax[j] <= K && ax[j] == floor(ax[j])); }
    if (bad && !pairs && K > 1 && !pl_among(type, "bar circos")) mi_input_error("axes", NULL, "`axes` must be two component numbers from 1 to %d.", K);
  }

  if (scatter) {
    static const char *const NAMES[] = { "axes", "legend", "col", "main" };
    static const double      OMA[4]  = { 0, 0, 2, 0 };
    const char             **col = user ? pl_colors(user, G) : NULL;
    void                   **plan = (void **) mi_alloc((size_t) n, sizeof(void *));
    for (int j = 0; j < n; j++) {
      mi_node *value[4] = { fig_vec(ax, 2), j || !side ? mi_node_null(NULL) : mi_string(side == 2 ? "bottom" : "right"), col ? mi_strings(col, G) : mi_node_null(NULL), mi_string(said[j]) };
      plan[j] = plot_ord_plan(sc->v.list[use[j]], other_args(args, "axes axis blocks cutoff legend col main type", 4, NAMES, value), &d);
    }
    int        nr, nc;
    fig_grid_t g;
    mi_node  **panel = (mi_node **) mi_alloc((size_t) n, sizeof(mi_node *));
    fig_type_t t = { 1.2, 2, d.fg };
    fig_grid_shape(n, &nr, &nc);
    fig_open(&d, 1);
    fig_grid(&g, &d, nr, nc, OMA, NULL);
    for (int j = 0; j < n; j++) {
      fig_t  f;
      double cell[4];
      fig_grid_cell(&g, j, &f, cell);
      plot_ord_draw(&f, plan[j]);
      panel[j] = fig_panel(&f, said[j], cell);
    }
    fig_grid_text(&g, 3, 0, 0.5, 0.5, title, t);
    return fig_figure(&g.d, title, panel, n, &g.page);
  }

  if (pairs) {
    if (one && (!mi_one_number(one, &a) || !(a >= 1 && a <= K && a == floor(a)))) mi_input_error("axis", NULL, "`axis` must be a component number from 1 to %d.", K);
    if (n < 2) mi_input_error("type", NULL, "plot_diablo() needs at least two blocks.");
    const mi_node *cor = pl_need(mi_node_get(x, "correlation"), "correlation", 1), *cd = cor ? mi_node_attr(cor, "dim") : NULL;
    const char   **pal = pl_colors(user, G), **color = pl_words(m.n);
    double         OMA[4] = { 1, 1, 3, 1 };
    static const double MAR[4] = { 1.5, 1.5, 0.5, 0.5 };
    fig_legend_t   l;
    fig_grid_t     g;
    for (int i = 0; i < m.n; i++) color[i] = grp->v.i[i] == MI_NA_INT ? NULL : pal[grp->v.i[i] - 1];
    fig_open(&d, 1);
    fig_grid(&g, &d, n, n, OMA, MAR);
    int has = pl_page_legend(&g, side, lev->v.s, G, pal, DOT, NULL, &l);
    mi_node **panel = (mi_node **) mi_alloc((size_t) n * (size_t) n, sizeof(mi_node *));
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) {
      fig_t       f;
      double      cell[4];
      fig_chart_t c;
      fig_grid_cell(&g, i * n + j, &f, cell);
      fig_chart_new(&c);
      if (i < j) {
        pl_matrix_t p, q;
        if (!pl_matrix(sc->v.list[use[j]], &p) || !pl_matrix(sc->v.list[use[i]], &q)) mi_input_error("x", NULL, "`x` has no components to plot."); // # nocov
        const double *v = p.x + (size_t) (a - 1) * p.n, *w = q.x + (size_t) (a - 1) * q.n;
        fig_limits_none(c.xlim);
        fig_limits_none(c.ylim);
        fig_limits(c.xlim, v, p.n);
        fig_limits(c.ylim, w, q.n);
        fig_args_t  b = ga;
        fig_style_t s = { mi_int(16), mi_dbl(0.8), fig_strs(color, m.n), NULL, NULL };
        b.col = NULL;
        fig_points(&c, &b, v, w, p.n, s);
        fig_chart_draw(&f, &c, &ga);
      }
      else {
        double r = i == j ? 0 : mi_doubles(cor)[use[i] + (size_t) use[j] * mi_int_of(cd, 0) + (size_t) (a - 1) * mi_int_of(cd, 0) * mi_int_of(cd, 1)];
        const char *s = i == j ? said[i] : mi_text("%.2f", r);
        static const double UNIT[2] = { 0, 1 };
        memcpy(f.mai, g.d.mai, sizeof(f.mai));
        fig_window(&f, UNIT, UNIT, NAN);
        fig_mark(&f, "text", "block", FIG_DATA, 1, "x", mi_dbl(0.5), "y", mi_dbl(0.5), "label", mi_string(s), "size", mi_dbl(i == j ? 1.3 : 1 + fabs(r)), "font", mi_int(i == j ? 2 : 1),
                 "color", mi_string(d.fg), "h", mi_dbl(0.5), "v", mi_dbl(MI_NA_REAL), "angle", mi_dbl(0), NULL);
      }
      panel[i * n + j] = fig_panel(&f, i == j ? said[i] : mi_text("%s, %s", said[i], said[j]), cell);
    }
    fig_type_t t = { 1.1, 2, d.fg };
    if (title) fig_grid_text(&g, 3, 0, 0.5, 0.5, mi_text("%s: component %d", title, (int) a), t);
    if (has) pl_outer_legend(&g, &l);
    return fig_figure(&g.d, title, panel, n * n, &g.page);
  }

  if (strcmp(type, "circos") == 0) {   // The features on a circle, those of different blocks that go together joined.
    static const char *const SIGN[] = { "positive", "negative" }, *const SOLID[] = { "solid", "solid" };
    const mi_node *cut = mi_node_get(args, "cutoff");
    double         cutoff = 0.7, *comp = pl_doubles((size_t) (one ? one->n : (size_t) K));
    int            C = 0, ok = 1, N = 0, most = 0;
    if (!one) for (; C < K; C++) comp[C] = C + 1;
    else {
      ok = mi_is_numeric(one);
      for (size_t j = 0; ok && j < one->n; j++) {
        double v = mi_doubles(one)[j];
        int    had = 0;
        ok = v >= 1 && v <= K && v == floor(v);
        for (int i = 0; i < C; i++) had |= comp[i] == v;
        if (ok && !had) comp[C++] = v;
      }
      if (!ok || !C) mi_input_error("axis", NULL, "`axis` must be component numbers from 1 to %d.", K);
    }
    if (cut && (!mi_one_number(cut, &cutoff) || !(cutoff >= 0 && cutoff <= 1))) mi_input_error("cutoff", NULL, "`cutoff` must be a number between 0 and 1.");
    // diablo_similarity(): the selected features' correlations with the components, multiplied.
    pl_matrix_t *cor = (pl_matrix_t *) mi_alloc((size_t) n, sizeof(pl_matrix_t));
    const char ***ids = (const char ***) mi_alloc((size_t) n, sizeof(char **));
    int          *size = (int *) mi_alloc((size_t) n, sizeof(int));
    for (int j = 0; j < n; j++) {
      const mi_node *s = sc->v.list[use[j]], *all = pl_need(pl_attr(s, "selected"), "selected", 2);
      int            any = 0;
      if (!pl_matrix(pl_attr(s, "feature_cor"), &cor[j]) || !cor[j].rows || cor[j].p < K || (int) all->n < K) mi_input_error("x", NULL, "`x` has lost the features of its components: plot the result as returned.");
      for (int h = 0; h < C; h++) any += (int) all->v.list[(int) comp[h] - 1]->n;
      const char **names = pl_words(any);
      any = 0;
      for (int h = 0; h < C; h++) { const mi_node *v = all->v.list[(int) comp[h] - 1]; const char **w = mi_labels(v); for (size_t i = 0; i < v->n; i++) names[any++] = w[i]; }
      size[j] = pl_unique(names, any, &ids[j]);
      N += size[j];
      if (size[j] > most) most = size[j];
    }
    int          *block = (int *) mi_alloc((size_t) N + 1, sizeof(int)), i = 0;
    double       *F = pl_doubles((size_t) N * (size_t) C), *turn = pl_doubles(5 * (size_t) N), *fx = turn + N, *fy = fx + N, *deg = fy + N, *h = deg + N;
    const char  **name = pl_words(N), **pal = user ? pl_colors(user, B) : fig_palette(G + B) + G;
    double        gap = 0.15, step = (2 * M_PI - n * gap) / N, from = M_PI / 2;
    fig_chart_t   c;
    fig_chart_new(&c);
    c.xlim[0] = c.ylim[0] = -1.3;
    c.xlim[1] = c.ylim[1] = 1.3;
    c.asp     = 1;
    c.no_axes = 1;
    c.text[FIG_MAIN] = title;
    c.text[FIG_XLAB] = c.text[FIG_YLAB] = "";
    for (int j = 0; j < n; j++) {   // The blocks in order, with a gap between them.
      double x50[50], y50[50], mid = from - size[j] * step / 2;
      for (int q = 0; q < size[j]; q++, i++) {
        int r = pl_find(cor[j].rows, cor[j].n, ids[j][q]);
        block[i] = j;
        name[i]  = ids[j][q];
        turn[i]  = from - (q + 0.5) * step;
        fx[i]    = 1.06 * cos(turn[i]);
        fy[i]    = 1.06 * sin(turn[i]);
        h[i]     = cos(turn[i]) < 0;
        deg[i]   = turn[i] * 180 / M_PI + (h[i] ? 180 : 0);
        for (int q2 = 0; q2 < C; q2++) F[i + (size_t) q2 * N] = r < 0 ? NAN : cor[j].x[r + (size_t) (comp[q2] - 1) * cor[j].n];
      }
      for (int q = 0; q < 50; q++) { double t = from - size[j] * step * q / 49; x50[q] = cos(t); y50[q] = sin(t); }
      double at[2] = { 1.22 * cos(mid), 1.22 * sin(mid) };
      fig_add(&c, 0, "lines", "blocks", 1, "x", fig_vec(x50, 50), "y", fig_vec(y50, 50), "color", mi_string(pal[use[j]]), "width", mi_dbl(8), "cap", mi_string("butt"), NULL);
      fig_add(&c, 0, "text", "blocks", 1, "x", mi_dbl(at[0]), "y", mi_dbl(at[1]), "label", mi_string(said[j]), "size", mi_dbl(1), "font", mi_int(2), "color", mi_string(pal[use[j]]),
              "h", mi_dbl(0.5), "v", mi_dbl(MI_NA_REAL), "angle", mi_dbl(0), NULL);
      from -= size[j] * step + gap;
    }
    if (N) fig_add(&c, 0, "text", "features", 1, "x", fig_vec(fx, N), "y", fig_vec(fy, N), "label", mi_strings(name, N), "size", mi_dbl(0.5), "font", mi_int(1), "color", mi_string(d.fg),
                   "h", fig_dbls(h, N), "v", mi_dbl(0.5), "angle", fig_dbls(deg, N), NULL);
    for (int b = 0; b < N; b++) for (int a2 = 0; a2 < b; a2++) if (block[a2] != block[b]) {
      double r = 0, px[3], py[3], cx[41], cy[41];
      for (int q = 0; q < C; q++) r += F[a2 + (size_t) q * N] * F[b + (size_t) q * N];
      if (!(fabs(r) >= cutoff)) continue;
      px[0] = 0.95 * cos(turn[a2]); px[1] = 0; px[2] = 0.95 * cos(turn[b]);
      py[0] = 0.95 * sin(turn[a2]); py[1] = 0; py[2] = 0.95 * sin(turn[b]);
      pl_curve_between(px, py, 41, cx, cy);
      fig_line_of(&c, "links", cx, cy, 41, pl_sign_color(r), 1 + 2 * (fabs(r) - cutoff) / fmax(1 - cutoff, 1e-9), NULL);
    }
    const char **ink = pl_words(2);
    ink[0] = pl_sign_color(1);
    ink[1] = pl_sign_color(-1);
    pl_legend(&c, side, SIGN, 2, ink, NULL);
    c.legend.dash  = SOLID;
    c.legend.shape = NULL;
    c.legend.width = 1;
    ga.col = NULL;
    return fig_chart_figure(&c, &ga, &d);
  }

  if (strcmp(type, "bar") == 0) {   // The features that component `axis` selects, by their weights.
    static const double OMA[4] = { 0, 0, 2, 0 }, MAR[4] = { 3, 7, 2, 1 };
    if (one && (!mi_one_number(one, &a) || !(a >= 1 && a <= K && a == floor(a)))) mi_input_error("axis", NULL, "`axis` must be a component number from 1 to %d.", K);
    const char  **pal = pl_colors(user, G);
    fig_chart_t  *c   = (fig_chart_t *) mi_alloc((size_t) n, sizeof(fig_chart_t));
    pl_ctx_t      k;
    int           nr, nc;
    fig_legend_t  l;
    fig_grid_t    g;
    ga.col = NULL;
    for (int j = FIG_SUB; j < FIG_N_TEXTS; j++) { ga.has[j] = 1; ga.text[j] = NULL; }
    memset(&k, 0, sizeof(k));
    k.a = &ga;
    k.d = &d;
    for (int j = 0; j < n; j++) {
      const mi_node *s = sc->v.list[use[j]], *all = pl_need(pl_attr(s, "selected"), "selected", 2), *sel = (int) all->n >= a ? all->v.list[(int) a - 1] : NULL;
      pl_matrix_t    w, gm;
      if (!sel || !pl_matrix(pl_attr(s, "weights"), &w) || w.p < a || !pl_matrix(pl_attr(s, "group_means"), &gm)) mi_input_error("x", NULL, "`x` has lost the weights of its components: plot the result as returned.");
      int            m = (int) sel->n;
      const char   **id = mi_labels(sel), **names = pl_words(m), **color = pl_words(m);
      double        *v = pl_doubles((size_t) m);
      for (int i = 0; i < m; i++) {   // (The first at the top.)
        int    r  = m - 1 - i, at = sel->type == MI_T_STRING ? w.rows ? pl_find(w.rows, w.n, id[r]) : -1 : mi_int_of(sel, (size_t) r) - 1, q = gm.rows ? pl_find(gm.rows, gm.n, id[r]) : -1, top = -1;
        for (int h = 0; q >= 0 && h < gm.p && h < G; h++) if (!mi_isnan(gm.x[q + (size_t) h * gm.n]) && (top < 0 || gm.x[q + (size_t) h * gm.n] > gm.x[q + (size_t) top * gm.n])) top = h;
        v[i]     = at >= 0 && at < w.n ? w.x[at + (size_t) (a - 1) * w.n] : MI_NA_REAL;
        names[i] = id[r];
        color[i] = top >= 0 ? pal[top] : NULL;
      }
      pl_bars_t b;
      memset(&b, 0, sizeof(b));
      b.v       = v;
      b.n       = 1;
      b.K       = m;
      b.names   = names;
      b.color   = color;
      b.n_color = m;
      b.horiz   = b.fitted = b.las = 1;
      b.size    = 0.7;
      fig_chart_new(&c[j]);
      pl_bars(&k, &c[j], &b);
      c[j].las            = 1;
      c[j].centered       = 1;
      c[j].text[FIG_MAIN] = said[j];
    }
    mi_node  **panel = (mi_node **) mi_alloc((size_t) n, sizeof(mi_node *));
    fig_grid_shape(n, &nr, &nc);
    fig_open(&d, 1);
    fig_grid(&g, &d, nr, nc, OMA, MAR);
    int has = pl_page_legend(&g, side, lev->v.s, G, pal, SQUARE, NULL, &l);
    for (int j = 0; j < n; j++) {
      fig_t  f;
      double cell[4];
      fig_grid_cell(&g, j, &f, cell);
      fig_chart_draw(&f, &c[j], &ga);
      panel[j] = fig_panel(&f, said[j], cell);
    }
    fig_type_t t = { 1.1, 2, d.fg };
    if (title) fig_grid_text(&g, 3, 0, 0.5, 0.5, mi_text("%s: component %d", title, (int) a), t);
    if (has) pl_outer_legend(&g, &l);
    return fig_figure(&g.d, title, panel, n, &g.page);
  }

  // The features' correlations with their block's components.
  if (K < 2) mi_input_error("type", NULL, "plot_variables() needs at least two components.");
  fig_chart_t  c;
  const char **pal, **used = pl_words(n), *const *cn = pl_columns(sc->v.list[0]);
  fig_chart_new(&c);
  if (user) pal = pl_colors(user, B);
  else { const char **all = fig_palette(G + B); pal = all + G; }
  for (int j = 0; j < n; j++) used[j] = pal[use[j]];
  c.xlim[0] = c.ylim[0] = -1;
  c.asp            = 1;
  c.centered       = 1;
  c.text[FIG_MAIN] = title;
  c.text[FIG_XLAB] = cn ? cn[(int) ax[0] - 1] : NULL;
  c.text[FIG_YLAB] = cn ? cn[(int) ax[1] - 1] : NULL;
  pl_legend(&c, side, said, n, used, NULL);
  c.legend.shape   = SQUARE;
  c.legend.n_shape = 1;
  fig_paint(&c, 0, paint_circles, NULL);
  fig_hline(&c, "guide", 0, fig_color("grey85"), 1, NULL);
  fig_vline(&c, "guide", 0, fig_color("grey85"), 1, NULL);
  for (int j = 0; j < n; j++) {
    pl_matrix_t f;
    if (!pl_matrix(pl_attr(sc->v.list[use[j]], "feature_cor"), &f) || !f.rows) continue;
    fig_add(&c, 0, "text", "features", 1, "x", fig_vec(f.x + (size_t) (ax[0] - 1) * f.n, f.n), "y", fig_vec(f.x + (size_t) (ax[1] - 1) * f.n, f.n), "label", mi_strings(f.rows, f.n),
            "size", mi_dbl(0.7), "font", mi_int(1), "color", mi_string(used[j]), "h", mi_dbl(0.5), "v", mi_dbl(MI_NA_REAL), "angle", mi_dbl(0), NULL);
  }
  ga.col = NULL;
  return fig_chart_figure(&c, &ga, &d);
}


//======================================================
// plot_frequency(): its table, with a row per sample of
// each feature; `norm` its attribute.
//======================================================
static mi_node *draw_frequency (const mi_node *x, const char *type, const mi_node *args, const mi_node *device) {

  int            models = pl_flag_arg(args, "models", 1), lg = pl_flag_arg(args, "log", 1), side = pl_legend_arg(mi_node_get(args, "legend")), all = pl_height(x);
  const char   **feature = pl_strings(x, "feature", NULL, all), **u, *norm = pl_text(x, "norm"), *control = fig_palette(2)[1];
  int            K = pl_unique(feature, all, &u);
  fig_dev_t      d;
  fig_args_t     a;
  (void) type;
  fig_device(device, &d);
  fig_args_read(args, &d, &a);
  a.log = NULL;
  fig_chart_t *c = (fig_chart_t *) mi_alloc((size_t) K, sizeof(fig_chart_t));
  for (int j = 0; j < K; j++) {
    int         *row, n = pl_rows(x, "feature", u[j], &row), *neg = pl_flags(x, "neg", row, n), m = 0, n_fit = 0, any_neg = 0;
    double      *conc = pl_numbers(x, "conc", row, n), *f = pl_numbers(x, "abundance", row, n), *v = pl_doubles(2 * (size_t) n), *w = v + n;
    const char **color = pl_words(n);
    double       a0 = 0, a1 = 0, lo = INFINITY, hi = -INFINITY, line[2][200];
    fig_chart_new(&c[j]);
    for (int i = 0; i < n; i++) {
      any_neg |= neg[i] == 1;
      lo = fmin(lo, conc[i]);
      hi = fmax(hi, conc[i]);
      if (neg[i] == 0 && f[i] > 0) n_fit++;
      if (lg && !(f[i] > 0)) continue;
      v[m]       = conc[i];
      w[m]       = f[i];
      color[m++] = neg[i] == 1 ? control : "#000000";
    }
    int lines = models && n_fit > 1;
    fig_limits_none(c[j].xlim);
    fig_limits_none(c[j].ylim);
    fig_limits(c[j].xlim, v, m);
    fig_limits(c[j].ylim, w, m);
    if (lines) {
      double *lf = pl_doubles(2 * (size_t) n_fit), *lc = lf + n_fit;
      for (int i = 0, q = 0; i < n; i++) if (neg[i] == 0 && f[i] > 0) { lf[q] = log(f[i]); lc[q] = lf[q] + log(conc[i]); q++; }
      a0 = mi_mean(lf, (size_t) n_fit, 0);
      a1 = mi_mean(lc, (size_t) n_fit, 0);
      double l0 = log(lo), l1 = log(hi), e = exp(a0);
      for (int i = 0; i < 200; i++) { line[0][i] = exp(i == 199 ? l1 : l0 + i * ((l1 - l0) / 199)); line[1][i] = exp(a1) / line[0][i]; }
      fig_limits(c[j].ylim, &e, 1);
      fig_limits(c[j].ylim, line[1], 200);
    }
    // Nothing to draw (no counts, on log axes): empty axes over the concentrations.
    if (!(c[j].ylim[1] >= c[j].ylim[0])) { c[j].ylim[0] = 0.1; c[j].ylim[1] = 1; c[j].xlim[0] = lo; c[j].xlim[1] = hi; }
    c[j].log[0] = c[j].log[1] = lg;
    c[j].las              = 1;
    c[j].text[FIG_MAIN]   = u[j];
    c[j].text[FIG_XLAB]   = "DNA concentration";
    c[j].text[FIG_YLAB]   = norm && strcmp(norm, "percent") == 0 ? "Frequency" : "Abundance";
    if (!j && (lines || any_neg)) {   // The legend, on the first panel, outside it.
      const char **labs = pl_words(4), **cols = pl_words(4), **dash = pl_words(4);
      int         *shape = (int *) mi_alloc(4, sizeof(int)), q = 0;
      if (any_neg) { labs[0] = "True sample"; labs[1] = "Negative control"; cols[0] = "#000000"; cols[1] = control; shape[0] = shape[1] = 16; q = 2; }
      if (lines) { labs[q] = "Contaminant model"; labs[q + 1] = "Non-contaminant model"; cols[q] = FIG_HIGHLIGHT; cols[q + 1] = "#000000"; dash[q] = "solid"; dash[q + 1] = "dashed";
                   shape[q] = shape[q + 1] = MI_NA_INT; q += 2; }
      pl_legend(&c[j], side, labs, q, cols, NULL);
      c[j].legend.shape   = shape;
      c[j].legend.n_shape = q;
      c[j].legend.dash    = lines ? dash : NULL;
      c[j].legend.width   = 2;
    }
    fig_style_t s = { mi_int(16), NULL, fig_strs(color, m), NULL, NULL };
    fig_points(&c[j], &a, v, w, m, s);
    if (lines) {
      fig_line_of(&c[j], "contaminant", line[0], line[1], 200, FIG_HIGHLIGHT, 2, NULL);
      fig_hline(&c[j], "non-contaminant", exp(a0), "#000000", 2, "dashed");
    }
  }
  if (K == 1) return fig_chart_figure(c, &a, &d);
  static const double NONE[4] = { 0, 0, 0, 0 };
  int        nr, nc;
  fig_grid_t g;
  mi_node  **panel = (mi_node **) mi_alloc((size_t) K, sizeof(mi_node *));
  fig_grid_shape(K, &nc, &nr);
  fig_open(&d, 1);
  fig_grid(&g, &d, nr, nc, NONE, NULL);
  for (int j = 0; j < K; j++) {
    fig_t  f;
    double cell[4];
    fig_grid_cell(&g, j, &f, cell);
    fig_chart_draw(&f, &c[j], &a);
    panel[j] = fig_panel(&f, u[j], cell);
    memcpy(g.d.mai, f.mai, sizeof(f.mai));   // (All with room for the legend, so that they are of one size.)
  }
  return fig_figure(&g.d, "Frequency", panel, K, &g.page);
}


const pl_plot_t PLOTS_FITTED[] = {
  { "envfit",      "envfit",                   make_envfit,  NULL },
  { "ord_surface", "contour",                  make_surface, NULL },
  { "dbmem",       "map",                      NULL,         draw_map },
  { "diablo",      "scatter diablo variables bar circos", NULL,         draw_diablo },
  { "frequency",   "frequency",                NULL,         draw_frequency },
  { NULL, NULL, NULL, NULL }
};
