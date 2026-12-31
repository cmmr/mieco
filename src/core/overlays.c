// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The regions drawn round groups of points: ellipses (or, on one axis,
// intervals), convex hulls and spiders (figure.h). Ported from mieco's own R
// code (R/plot_overlays.r, now tests/full/kernels/plot_overlays.r), which was written from Hotelling (1931), Friendly,
// Monette & Fox (2013), Kent, Tyler & Vardi (1994) and Titterington (1976), and
// from the documentation and outputs of vegan, ggplot2, MASS and cluster
// (plans/ord_ellipses.md). The convex hull is Andrew's (1979) monotone chain.

#include "figure.h"
#include "linalg.h"
#include "stats.h"
#include "permdisp.h"

static double *doubles (size_t n) { return (double *) mi_alloc(n ? n : 1, sizeof(double)); }

//======================================================
// Centres and scatters.
//======================================================

// sum(w (z - c)(z - c)') / by, w NULL: 1.
static void scatter (const double *z, int m, int p, const double *w, const double *c, double by, double *cov) {
  for (int a = 0; a < p; a++) for (int b = 0; b < p; b++) {
    double s = 0;
    for (int i = 0; i < m; i++) {
      double r = w ? sqrt(w[i]) : 1;
      s += (z[i + a * m] - c[a]) * r * ((z[i + b * m] - c[b]) * r);
    }
    cov[a + b * p] = s / by;
  }
}

static void weighted_mean (const double *z, int m, int p, const double *w, double sum, double *c) {
  for (int a = 0; a < p; a++) {
    double s = 0;
    for (int i = 0; i < m; i++) s += w[i] * z[i + a * m];
    c[a] = s / sum;
  }
}

static double plain_sum (const double *w, int m) {
  double s = 0;
  for (int i = 0; i < m; i++) s += w[i];
  return s;
}

void ov_moments (const double *z, int m, int p, const double *w, double *center, double *cov) {
  double *v = doubles((size_t) m * (size_t) p + (size_t) m);
  if (!w) {
    mi_col_sums(z, (size_t) m, (size_t) p, 1, 0, center);
    mi_cov_matrix(z, (size_t) m, (size_t) p, cov, v);
    return;
  }
  double sum = plain_sum(w, m), sq = 0;
  for (int i = 0; i < m; i++) { v[i] = w[i] / sum; sq += v[i] * v[i]; }
  weighted_mean(z, m, p, v, 1, center);
  scatter(z, m, p, v, center, 1 - sq, cov);
}

// The squared Mahalanobis distances from c.
static void distances (const double *z, int m, int p, const double *c, const double *cov, double *d2) {
  double inv[4] = { NAN, NAN, NAN, NAN }, rcond;
  int    at;
  (void) la_inverse(cov, p, DBL_EPSILON, inv, &rcond, &at);
  for (int i = 0; i < m; i++) {
    double s = 0;
    for (int b = 0; b < p; b++) {
      double t = 0;
      for (int a = 0; a < p; a++) t += (z[i + a * m] - c[a]) * inv[a + b * p];
      s += t * (z[i + b * m] - c[b]);
    }
    d2[i] = s;
  }
}

// From the mean and the covariance of divisor m, each step reweights the points
// by (nu + p) / (nu + d2); the scatter reported is the reweighted one about the
// centre before, of divisor m, and the next step's is about the new centre, of
// divisor sum(w).
void ov_trob (const double *z, int m, int p, double nu, double tol, int maxit, double *center, double *cov) {
  double *w = doubles(2 * (size_t) m), *d2 = w + m, V[4], c[2];
  mi_col_sums(z, (size_t) m, (size_t) p, 1, 0, center);
  scatter(z, m, p, NULL, center, m, V);
  for (int i = 0; i < m; i++) w[i] = 1;
  for (int it = 1; it <= maxit; it++) {
    double moved = 0;
    memcpy(c, center, (size_t) p * sizeof(double));
    distances(z, m, p, c, V, d2);
    for (int i = 0; i < m; i++) {
      double now = (nu + p) / (nu + d2[i]);
      if (fabs(now - w[i]) > moved) moved = fabs(now - w[i]);
      w[i] = now;
    }
    scatter(z, m, p, w, c, m, cov);
    double sum = plain_sum(w, m);
    weighted_mean(z, m, p, w, sum, center);
    if (it > 1 && moved < tol) break;
    scatter(z, m, p, w, center, sum, V);
  }
}

// Design weights u start equal; each step multiplies them by d2 / p, until the
// largest d2 is within `tol` of p.
void ov_ehull (const double *z, int m, int p, double tol, int maxit, double *center, double *cov) {
  double *u = doubles(2 * (size_t) m), *d2 = u + m;
  for (int i = 0; i < m; i++) u[i] = 1.0 / m;
  for (int it = 0; it <= maxit; it++) {
    double most = -INFINITY;
    weighted_mean(z, m, p, u, 1, center);
    scatter(z, m, p, u, center, 1, cov);
    distances(z, m, p, center, cov, d2);
    for (int i = 0; i < m; i++) if (d2[i] > most) most = d2[i];
    if (!(most - p > tol)) break;
    for (int i = 0; i < m; i++) u[i] = u[i] * d2[i] / p;
    if ((it & 255) == 255) mi_check_interrupt();
  }
}

// A covariance of two dimensions whose smaller eigenvalue is 1e-10 of its larger
// is that of points on a line.
static int usable (const double *cov, int p) {
  for (int k = 0; k < p * p; k++) if (!mi_isfinite(cov[k])) return 0;
  if (p == 1) return cov[0] > 0;
  double a[4], ev[2], *work = doubles(la_eigenvalues_wlen(2));
  memcpy(a, cov, sizeof(a));
  if (la_eigenvalues(a, 2, ev, work) != LA_OK) return 0; // # nocov
  return ev[0] > 0 && ev[1] > ev[0] * 1e-10;
}


//======================================================
// Ellipses and intervals.
//======================================================
double ov_radius2 (int m, int kind, double conf_level, int p, double sw2) {
  double M = m, P = p;
  int    one = mi_isnan(conf_level);
  switch (kind) {
    case OV_CONFIDENCE: return P * (M - 1) / (M * (M - P)) * mi_qf(conf_level, P, M - P, 1, 0);
    case OV_PREDICTION: return P * (M + 1) * (M - 1) / (M * (M - P)) * mi_qf(conf_level, P, M - P, 1, 0);
    case OV_DATA:
    case OV_DATA_T:     return P * mi_qf(conf_level, P, M - 1, 1, 0);
    case OV_SD:         return one ? 1 : mi_qchisq(conf_level, P, 1, 0);
    case OV_SE:         return sw2 * (one ? 1 : mi_qchisq(conf_level, P, 1, 0));
  }
  return P;   // OV_EHULL
}

static int region (const double *z, int m, int p, int kind, double conf_level, const double *w, ov_region_t *out) {
  memset(out, 0, sizeof(*out));
  if (m <= p) return 0;
  for (int a = 0; a < p; a++) {   // (Equal values have a weighted variance of rounding errors.)
    int same = 1;
    for (int i = 1; i < m && same; i++) same = z[i + a * m] == z[a * m];
    if (same) return 0;
  }
  if (kind == OV_DATA_T || kind == OV_EHULL) w = NULL;
  ov_moments(z, m, p, w, out->center, out->cov);
  if (!usable(out->cov, p)) return 0;
  double sw2 = 1.0 / m;
  if (w) {
    double sum = plain_sum(w, m);
    sw2 = 0;
    for (int i = 0; i < m; i++) sw2 += (w[i] / sum) * (w[i] / sum);
  }
  if (kind == OV_DATA_T) ov_trob(z, m, p, 5, 0.01, 25, out->center, out->cov);
  if (kind == OV_EHULL && p == 2) ov_ehull(z, m, p, 0.01, 5000, out->center, out->cov);
  out->r2 = ov_radius2(m, kind, conf_level, p, sw2);
  return 1;
}

int ov_ellipse (const double *z, int m, int kind, double conf_level, const double *w, ov_region_t *out) {
  if (!region(z, m, 2, kind, conf_level, w, out)) return 0;
  double R[4], r = sqrt(out->r2), step = 2 * M_PI / OV_POINTS;
  int    at;
  memcpy(R, out->cov, sizeof(R));
  if (la_chol(R, 2, &at) != LA_OK) return 0; // # nocov: usable() has seen it
  out->xy = doubles(2 * OV_POINTS);
  for (int k = 0; k < OV_POINTS; k++) {
    double x = r * cos(k * step), y = r * sin(k * step);
    out->xy[k]             = x * R[0] + y * R[1] + out->center[0];
    out->xy[k + OV_POINTS] = x * R[2] + y * R[3] + out->center[1];
  }
  return 1;
}

int ov_interval (const double *z, int m, int kind, double conf_level, const double *w, ov_region_t *out) {
  if (!region(z, m, 1, kind, conf_level, w, out)) return 0;
  if (kind == OV_EHULL) {   // On one axis, the range.
    out->range[0] = out->range[1] = z[0];
    for (int i = 1; i < m; i++) { out->range[0] = fmin(out->range[0], z[i]); out->range[1] = fmax(out->range[1], z[i]); }
    double half = (out->range[1] - out->range[0]) / 2;
    out->center[0] = (out->range[0] + out->range[1]) / 2;
    out->cov[0]    = half * half;
    out->r2        = 1;
    return 1;
  }
  double half = sqrt(out->r2 * out->cov[0]);
  out->range[0] = out->center[0] - half;
  out->range[1] = out->center[0] + half;
  return 1;
}


//======================================================
// Hulls.
//======================================================
int ov_hull (const double *z, int m, int *at) {
  const double *x = z, *y = z + m;
  if (m < 2) return 0;
  mi_key_t keys[2];
  int     *order = (int *) mi_alloc(4 * (size_t) m + 4, sizeof(int)), *h = order + 2 * m, n = 0;
  memset(keys, 0, sizeof(keys));
  keys[0].d = x;
  keys[1].d = y;
  mi_order(keys, 2, m, order, order + m);

  // Along the lower side to the right, and back along the upper one.
  #define TURN(a, b, c) ((x[b] - x[a]) * (y[c] - y[a]) - (y[b] - y[a]) * (x[c] - x[a]))
  for (int k = 0; k < m; k++) {
    while (n >= 2 && TURN(h[n - 2], h[n - 1], order[k]) <= 0) n--;
    h[n++] = order[k];
  }
  int lower = n + 1;
  for (int k = m - 2; k >= 0; k--) {
    while (n >= lower && TURN(h[n - 2], h[n - 1], order[k]) <= 0) n--;
    h[n++] = order[k];
  }
  #undef TURN
  n--;   // (The first point again.)

  double area = 0, x0 = x[0], x1 = x[0], y0 = y[0], y1 = y[0];
  for (int k = 0; k < n; k++) {
    int a = h[k], b = h[(k + 1) % n];
    area += x[a] * y[b] - x[b] * y[a];
  }
  for (int i = 1; i < m; i++) { x0 = fmin(x0, x[i]); x1 = fmax(x1, x[i]); y0 = fmin(y0, y[i]); y1 = fmax(y1, y[i]); }
  double ext = fmax(x1 - x0, y1 - y0);
  if (n >= 3 && fabs(area) / 2 > 1e-10 * ext * ext) {
    // The corners alone, from the leftmost (the lowest of those): of points
    // on one side, or level at the left, rounding alone would say which are
    // vertices and which is first, and that differs by platform and BLAS.
    double near = 1e-12 * fmax(ext, fmax(fmax(fabs(x0), fabs(x1)), fmax(fabs(y0), fabs(y1))));
    int    s = -1, c = 0;
    for (int k = 0; k < n; k++)
      if (x[h[k]] <= x0 + near && (s < 0 || y[h[k]] < y[h[s]])) s = k;
    for (int k = 0; k <= n; k++) {
      int p = h[(s + k) % n];
      while (c >= 2) {
        int    a = at[c - 2], b = at[c - 1];
        double dx = x[p] - x[a], dy = y[p] - y[a];
        if (dx * (y[b] - y[a]) - dy * (x[b] - x[a]) < -near * sqrt(dx * dx + dy * dy)) break;
        c--;
      }
      if (k < n) at[c++] = p;
    }
    return c;
  }

  // No area: the segment between the two furthest apart.
  double most = -1;
  for (int a = 0; a < (n > 0 ? n : 1); a++) for (int b = a; b < (n > 0 ? n : 1); b++) {
    double dx = x[h[a]] - x[h[b]], dy = y[h[a]] - y[h[b]], d = sqrt(dx * dx + dy * dy);
    if (d > most) { most = d; at[0] = h[a]; at[1] = h[b]; }
  }
  return 2;
}


//======================================================
// The centre that a spider joins.
//======================================================
int ov_center (const double *z, int m, int p, int median, const double *w, double *center) {
  if (m < 2) return 0;
  if (!median) {
    double cov[4];
    ov_moments(z, m, p, w, center, cov);
    return 1;
  }
  if (p == 2) { permdisp_median(z, w, m, p, center); return 1; }
  if (!w) { center[0] = mi_median(z, m, 0, doubles((size_t) m)); return 1; }
  // Weighted: the smallest value with half the weight at or below it, or the
  // midpoint to the next when that is exactly half.
  mi_key_t key;
  int     *order = (int *) mi_alloc(2 * (size_t) m, sizeof(int)), i = 0;
  double   sum = plain_sum(w, m), so_far = 0;
  memset(&key, 0, sizeof(key));
  key.d = z;
  mi_order(&key, 1, m, order, order + m);
  for (; i < m - 1; i++) { so_far += w[order[i]]; if (so_far / sum >= 0.5 - 1e-12) break; }
  center[0] = i < m - 1 && fabs(so_far / sum - 0.5) <= 1e-12 ? (z[order[i]] + z[order[i + 1]]) / 2 : z[order[i]];
  return 1;
}


//======================================================
// The arguments.
//======================================================
const char *const *ov_kinds (void) {
  static const char *const KINDS[] = { "none", "confidence", "prediction", "data", "data_t", "sd", "se", "ehull", NULL };
  return KINDS;
}

int ov_kind (const mi_node *x, const mi_node *conf_level, double *level) {
  const char *const *kinds = ov_kinds();
  const char *msg = "`ellipses` must be \"none\", \"confidence\", \"prediction\", \"data\", \"data_t\", \"sd\", \"se\" or \"ehull\".";
  int kind = -1, hits = 0;
  if (!x) kind = OV_NONE;
  else {
    const char *s = x->type == MI_T_STRING && x->n == 1 ? x->v.s[0] : NULL;
    if (!s || !*s) mi_input_error("ellipses", NULL, "%s", msg);
    mi_text_t could = { NULL, 0, 0 };
    for (int k = 0; kinds[k]; k++) if (strcmp(kinds[k], s) == 0) kind = k;
    for (int k = 0; kinds[k] && kind < 0; k++) if (strncmp(kinds[k], s, strlen(s)) == 0) {
      mi_text_adds(&could, mi_text("%s\"%s\"", hits++ ? " or " : "", kinds[k]));
    }
    if (hits > 1) mi_input_error("ellipses", NULL, "`ellipses = \"%s\"` is ambiguous: it could be %s.", s, mi_text_end(&could));
    for (int k = 0; kinds[k] && kind < 0; k++) if (strncmp(kinds[k], s, strlen(s)) == 0) kind = k;
    if (kind < 0) mi_input_error("ellipses", NULL, "%s", msg);
  }
  *level = 0.95;
  if (conf_level && conf_level->type == MI_T_NULL) {
    *level = NAN;
    if (kind != OV_NONE && kind != OV_SD && kind != OV_SE && kind != OV_EHULL)
      mi_input_error("conf_level", NULL, "`conf_level = NULL` (one standard deviation or error) is for `ellipses = \"sd\"` or `\"se\"`.");
  }
  else if (conf_level && (!mi_one_number(conf_level, level) || !(*level > 0 && *level < 1)))
    mi_input_error("conf_level", NULL, "`conf_level` must be a single number strictly between 0 and 1.");
  return kind;
}

const char *ov_pct (double level) {
  return mi_isnan(level) ? "" : mi_text("%s%%", mi_format_to(100 * level, 6));
}

// plot_spiders_arg(): 0 for none, 1 to the centroids, 2 to the medians.
int ov_spiders (const mi_node *x) {
  const char *s = x->type == MI_T_STRING && x->n == 1 ? x->v.s[0] : NULL;
  if (x->type == MI_T_LOGICAL && x->n == 1 && x->v.i[0] != MI_NA_INT) return x->v.i[0] != 0;
  if (s && *s && strncmp(s, "centroid", strlen(s)) == 0) return 1;
  if (s && *s && strncmp(s, "median", strlen(s)) == 0) return 2;
  mi_input_error("spiders", NULL, "`spiders` must be TRUE, FALSE, \"centroid\" or \"median\".");
}

// plot_fill_arg(): an opacity; TRUE: 0.25.
double ov_fill (const mi_node *x) {
  double v;
  if (x->type == MI_T_LOGICAL && x->n == 1 && x->v.i[0] != MI_NA_INT) return 0.25 * (x->v.i[0] != 0);
  if (!mi_one_number(x, &v) || v < 0 || v > 1) mi_input_error("fill", NULL, "`fill` must be TRUE, FALSE, or an opacity from 0 to 1.");
  return v;
}


//======================================================
// What is said of them.
//======================================================
// plot_overlay_caption(): the four notes, NULL for those that don't apply. `word`:
// "ellipses", "regions" (plot_ternary()) or "intervals" (one axis).
void ov_notes (int kind, double level, int hulls, int spiders, int weighted, const char *word, const char **out) {
  const char *name = ov_kinds()[kind], *pct = ov_pct(level);
  out[0] = kind == OV_NONE ? NULL
    : kind == OV_EHULL  ? mi_text("enclosing %s", word)
    : kind == OV_DATA_T ? mi_text("%s robust data %s", pct, word)
    : mi_isnan(level)   ? mi_text("1-%s %s", name, word)
                        : mi_text("%s %s %s", pct, name, word);
  out[1] = hulls ? "convex hulls" : NULL;
  out[2] = spiders ? (spiders == 1 ? "spiders to centroids" : "spiders to medians") : NULL;
  out[3] = weighted ? "weighted by sample totals" : NULL;
}

// The warning that numbers are drawn as a gradient, and so have none of them.
void ov_no_groups (int kind, int hulls, int spiders) {
  const char *nms[3] = { "", "", "" };
  int         m = 0;
  if (kind != OV_NONE) nms[m++] = "ellipses";
  if (hulls)   nms[m++] = "hulls";
  if (spiders) nms[m++] = "spiders";
  mi_warning("Numeric `groups` are drawn as a gradient, so no %s are drawn. Give factor(groups) for one per value.",
             m == 1 ? nms[0] : m == 2 ? mi_text("%s or %s", nms[0], nms[1]) : mi_text("%s, %s or %s", nms[0], nms[1], nms[2]));
}
