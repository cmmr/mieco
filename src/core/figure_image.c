// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Grids of coloured cells, and what goes with them: keys of colours, dendrograms,
// names under the plot (figure.h). Ported from mieco's own R code (dist_plot_key(),
// R/plot_dist.r; heatmap_tree(), R/plot_heatmap.r; plot_draw_labels(),
// R/plot_layout.r). Which cell has which colour is as ?image has it.

#include "figure.h"
#include "call.h"

mi_node *fig_image_node (const char *role, int units, int clip, const double *x, int nx, const double *y, int ny, const int *cell,
                         const char *const *pal, int k, const char *border, double width) {
  mi_node *out[2] = { mi_node_new(mi_result_pool(), MI_T_INTEGER, (size_t) nx * (size_t) ny), border ? mi_string(border) : NULL };
  for (size_t i = 0; i < (size_t) nx * (size_t) ny; i++) out[0]->v.i[i] = cell[i] < 0 || cell[i] >= k ? MI_NA_INT : cell[i] + 1;
  fig_t f;   // (Only for its list of marks.)
  memset(&f, 0, sizeof(f));
  fig_mark(&f, "image", role, units, clip, "x", fig_vec(x, nx + 1), "y", fig_vec(y, ny + 1), "cells", out[0], "colors", mi_strings(pal, k),
           "border", out[1], "width", border ? mi_dbl(width) : NULL, NULL);
  return f.marks[0];
}

double *fig_edges (double from, int n) {
  double *v = (double *) mi_alloc((size_t) n + 1, sizeof(double));
  for (int k = 0; k <= n; k++) v[k] = from + k;
  return v;
}

int *fig_cells (const double *v, size_t n, double lo, double hi, int k, int mid) {
  int   *out = (int *) mi_alloc(n + 1, sizeof(int));
  double by  = (hi - lo) / (mid && k > 1 ? k - 1 : k), slack = 1e-9 * (hi - lo);
  for (size_t i = 0; i < n; i++) {
    double t = v[i];
    out[i] = -1;
    if (mi_isnan(t) || !(hi > lo)) { if (hi == lo && t == lo) out[i] = 0; continue; }
    if (mid) {
      if (t < lo - by / 2 || t > hi + by / 2) continue;
      double at = k > 1 ? floor((t - lo) / by + 0.5) : 0;
      out[i] = (int) fmin(fmax(at, 0), k - 1);
      continue;
    }
    if (t < lo - slack || t > hi + slack) continue;
    // (The step that a value on an edge is in: by the edges as they are computed.)
    int j = (int) fmin(fmax(floor((t - lo) / by), 0), k - 1);
    while (j > 0 && t <= lo + j * by) j--;
    while (j < k - 1 && t > lo + (j + 1) * by) j++;
    out[i] = j;
  }
  return out;
}

const char **fig_scale (const mi_node *col, int n, const char *name, int *k) {
  static const char *const BAD = "`col` must be the name of a gradient (list_gradients(): \"ylorrd\", \"ylgnbu\", \"blues\", \"viridis\", "
                                 "\"acton\", \"bamako\", ...), with \"-\" before it to reverse it, or colours.";
  if (!col || col->type == MI_T_NULL) { *k = n; return fig_gradient(&name, 1, n); }
  if (col->type != MI_T_STRING || !col->n) mi_input_error("col", NULL, "%s", BAD);
  if (col->n == 1 && fig_is_gradient(col->v.s[0])) { *k = n; return fig_gradient(col->v.s, 1, n); }
  const char **out = (const char **) mi_alloc(col->n, sizeof(char *));
  for (size_t j = 0; j < col->n; j++) if (!(out[j] = fig_color(col->v.s[j]))) mi_input_error("col", NULL, "%s", BAD);
  *k = (int) col->n;
  return out;
}


//======================================================
// A key of colours.
//======================================================
double fig_key_title (const fig_t *f) { return fig_line(f, 0.75) + 0.08; }

void fig_key (fig_t *f, const char *const *pal, int k, double lo, double hi, const char *title, const double b[4], const double *marks, int n_marks) {
  double  r[4], *y = (double *) mi_alloc((size_t) k + 1, sizeof(double)), x[2] = { b[0], b[2] };
  int    *cell = (int *) mi_alloc((size_t) k, sizeof(int)), n, first = 0;
  fig_region(f, r);
  double  w = r[1] - r[0];
  for (int j = 0; j <= k; j++) y[j] = b[1] + j * (b[3] - b[1]) / k;
  for (int j = 0; j < k; j++) cell[j] = j;
  fig_mark_add(f, fig_image_node("key", FIG_INCHES, 0, x, 1, y, k, cell, pal, k, NULL, 1));
  fig_mark(f, "rect", "key", FIG_INCHES, 0, "x", mi_dbl(b[0]), "y", mi_dbl(b[1]), "x1", mi_dbl(b[2]), "y1", mi_dbl(b[3]), "color", mi_string(f->d->fg), "width", mi_dbl(1), NULL);
  double *at = fig_pretty(lo, hi, 5, &n);
  while (first < n && at[first] < lo) first++;
  while (n > first && at[n - 1] > hi) n--;
  at += first;
  n  -= first;
  #define UP(v) (b[1] + ((v) - lo) / (hi - lo) * (b[3] - b[1]))
  double *v = (double *) mi_alloc((size_t) n + 1, sizeof(double)), x0 = b[2], x1 = b[2] + 0.01 * w;
  for (int j = 0; j < n; j++) v[j] = UP(at[j]);
  if (n) {
    fig_mark(f, "segments", "key", FIG_INCHES, 0, "x", fig_dbls(&x0, 1), "y", fig_vec(v, n), "x1", fig_dbls(&x1, 1), "y1", fig_vec(v, n), "color", mi_string(f->d->fg), "width", mi_dbl(1), NULL);
    fig_mark(f, "text", "key", FIG_INCHES, 0, "x", mi_dbl(b[2] + 0.015 * w), "y", fig_vec(v, n), "label", mi_strings(fig_format(at, n), n), "size", mi_dbl(0.7), "font", mi_int(1),
             "color", mi_string(f->d->fg), "h", mi_dbl(0), "v", mi_dbl(0.5), "angle", mi_dbl(0), NULL);
  }
  // (The title starts at the key's left edge, clear of the plot.)
  if (fig_has_text(title))
    fig_mark(f, "text", "key", FIG_INCHES, 0, "x", mi_dbl(b[0]), "y", mi_dbl(b[3]), "label", mi_string(title), "size", mi_dbl(0.75), "font", mi_int(1), "color", mi_string(f->d->fg),
             "h", mi_dbl(0), "v", mi_dbl(-0.6), "angle", mi_dbl(0), NULL);
  double *m = (double *) mi_alloc((size_t) n_marks + 1, sizeof(double));
  int     q = 0;
  for (int j = 0; j < n_marks; j++) if (marks[j] >= lo && marks[j] <= hi) m[q++] = UP(marks[j]);
  if (q) fig_mark(f, "segments", "key", FIG_INCHES, 0, "x", mi_dbl(b[0]), "y", fig_vec(m, q), "x1", mi_dbl(b[2]), "y1", fig_vec(m, q), "color", mi_string(f->d->fg), "width", mi_dbl(2), NULL);
  #undef UP
}


//======================================================
// A tree of leaves along an axis: each merge midway
// between its two branches, at its height.
//======================================================
void fig_tree (fig_t *f, const char *role, const int *merge, const double *height, int m, const double *leaf, double base, double size, int horiz) {
  int     K   = m - 1;
  double  top = 0, *at = (double *) mi_alloc((size_t) m, sizeof(double)), *v = (double *) mi_alloc(12 * (size_t) m, sizeof(double));
  double *a0 = v, *a1 = v + 3 * m, *h0 = a1 + 3 * m, *h1 = h0 + 3 * m;
  if (K < 1) return;
  for (int i = 0; i < K; i++) top = fmax(top, fabs(height[i]));
  if (!(top > 0)) top = 1;
  #define PLACE(e) ((e) < 0 ? leaf[-(e) - 1] : at[(e) - 1])
  #define UP(h) (base + size * (h) / top)
  for (int i = 0; i < K; i++) {
    int    a = merge[i], b = merge[i + K], s = 3 * i;
    double pa = PLACE(a), pb = PLACE(b);
    at[i] = (pa + pb) / 2;
    a0[s] = a1[s] = a0[s + 2] = pa;
    a0[s + 1] = a1[s + 1] = a1[s + 2] = pb;
    h0[s]     = UP(a < 0 ? 0 : height[a - 1]);
    h0[s + 1] = UP(b < 0 ? 0 : height[b - 1]);
    h0[s + 2] = h1[s] = h1[s + 1] = h1[s + 2] = UP(height[i]);
  }
  for (int i = 0; i < 3 * K; i++) { a0[i] = horiz ? fig_y(f, a0[i]) : fig_x(f, a0[i]); a1[i] = horiz ? fig_y(f, a1[i]) : fig_x(f, a1[i]); }
  fig_mark(f, "segments", role, FIG_INCHES, 0, "x", fig_vec(horiz ? h0 : a0, 3 * K), "y", fig_vec(horiz ? a0 : h0, 3 * K), "x1", fig_vec(horiz ? h1 : a1, 3 * K),
           "y1", fig_vec(horiz ? a1 : h1, 3 * K), "color", mi_string(f->d->fg), "width", mi_dbl(1), NULL);
  #undef PLACE
  #undef UP
}


void fig_labels_under (fig_t *f, const char *role, const double *at, const fig_fit_t *fit, int n, double offset, int font, const char *color) {
  double r[4], *x = (double *) mi_alloc((size_t) n + 1, sizeof(double));
  if (n < 1) return;
  fig_region(f, r);
  for (int k = 0; k < n; k++) x[k] = fig_x(f, at[k]);
  fig_mark(f, "text", role, FIG_INCHES, 0, "x", fig_vec(x, n), "y", mi_dbl(r[2] - offset), "label", mi_strings(fit->labels, n), "size", mi_dbl(fit->size), "font", mi_int(font),
           "color", mi_string(color), "h", mi_dbl(fit->angle ? 1 : 0.5), "v", mi_dbl(fit->angle == 90 ? 0.5 : 1), "angle", mi_dbl(fit->angle), NULL);
}
