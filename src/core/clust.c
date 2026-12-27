// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The order of the samples that `clust` gives a distance matrix:
// dist_clust_order() and dist_reorder() of R/dist_clust.r.

#include "clust.h"
#include "hclust.h"
#include "pcoa.h"


//======================================================
// The leaf order of a hierarchical clustering.
//======================================================
void clust_by_linkage (const double *d, int n, const char *method, int *ord) {
  int code = hclust_method(method);
  if (code < 0) mi_error("invalid clustering method %s", method);
  int    *merge  = (int *)    mi_alloc(2 * (size_t) n, sizeof(int));
  double *height = (double *) mi_alloc((size_t) n, sizeof(double));
  int     status = hclust_tree(d, n, code, NULL, merge, height, ord);
  if (status != HCLUST_OK) mi_error("%s", hclust_problem(status));
}


typedef struct { double x; int i; } place_t;

static int cmp_place (const void *a, const void *b) {
  const place_t *p = (const place_t *) a, *q = (const place_t *) b;
  if (p->x != q->x) return p->x < q->x ? -1 : 1;
  return p->i - q->i;
}

static int cmp_input (const void *a, const void *b) {
  return ((const place_t *) a)->i - ((const place_t *) b)->i;
}


// Eigenvalues this close to the first, relative to it, are the first again.
#define CLUST_SAME 1e-8

// Up to this many axes can share the first eigenvalue.
#define CLUST_AXES 64

// Coordinates this close, relative to the largest, are the same; and by how
// much of trace / gap more, for the rounding errors that an eigenvector has
// (they grow as the eigenvalue after it comes near).
#define CLUST_TIE   1e-9
#define CLUST_NOISE 1e-13


//------------------------------------------------------
// The first axis of pcoa(d) into `axis` (length n, of any
// scale), when only the distances decide it. An eigenvalue
// that is there m times has no first axis: every direction
// in a space of m dimensions is as good, and which one
// Lanczos's method returns is up to rounding errors. (All
// distances equal, as of features in a network without
// edges, or of samples that share nothing, is such a case,
// with m = n - 1; so are groups that are equally far from
// each other.) Then it is the direction nearest to the
// input's own order: the projection of 1 .. n on that
// space, which is one whatever basis the space comes in.
//
// Returns what coordinates may differ by and be the same,
// relative to the largest; -1 when there is no axis (no
// variation), and 1, that is, all the same, when more than
// CLUST_AXES axes share the first eigenvalue.
//------------------------------------------------------
static double first_axis (const double *d, int n, int n_threads, double *axis) {
  
  int     most = n - 1 < CLUST_AXES + 1 ? n - 1 : CLUST_AXES + 1;
  double *x    = (double *) mi_alloc((size_t) n * (size_t) most, sizeof(double));
  double *eig  = (double *) mi_alloc((size_t) most, sizeof(double));
  double *res  = (double *) mi_alloc((size_t) most, sizeof(double)), trace;
  int     m    = 1, steps, converged;
  
  // As many axes as it takes to see one of another eigenvalue. (n >= 3)
  for (int k = 2; ; k = 4 * k < most ? 4 * k : most) {
    trace = pcoa_axes(d, n, k, n_threads, x, eig, res, &steps, &converged);
    if (!converged) mi_warning("PCoA did not converge; coordinates may be inexact."); // # nocov
    if (!(eig[0] > 0)) return -1;
    for (m = 1; m < k && eig[m] > eig[0] * (1 - CLUST_SAME); m++);
    if (m < k || k == most) break;
  }
  if (m > CLUST_AXES) return 1;
  
  if (m == 1) memcpy(axis, x, (size_t) n * sizeof(double));
  else {
    memset(axis, 0, (size_t) n * sizeof(double));
    for (int j = 0; j < m; j++) {
      const double *xj = x + (size_t) j * (size_t) n;
      double along = 0;
      for (int i = 0; i < n; i++) along += xj[i] * (i - (n - 1) / 2.0);
      for (int i = 0; i < n; i++) axis[i] += along / eig[j] * xj[i];
    }
  }
  
  // (Nothing is after the axes when they are all there are.)
  double top = 0, gap = m < n - 1 ? eig[0] - eig[m] : eig[0];
  for (int i = 0; i < n; i++) if (fabs(axis[i]) > top) top = fabs(axis[i]);
  if (m > 1 && !(top > 1e-6 * n)) return 1;   // (The input's order is at right angles to all of them.)
  double tie = CLUST_TIE + CLUST_NOISE * trace / gap;
  
  // As pcoa()'s: the first of the largest coordinates is positive. (The
  // projection has its own direction.)
  if (m == 1)
    for (int i = 0; i < n; i++)
      if (fabs(axis[i]) >= top * (1 - tie)) {
        if (axis[i] < 0) for (int k = 0; k < n; k++) axis[k] = -axis[k];
        break;
      }
  return tie < 1 ? tie : 1;
}


//======================================================
// The order along the first axis of pcoa(d), with its
// checks and warning (dist_vector() and ord_keep(),
// R/ord_utils.r); as they are when there is no axis.
// Samples at the same place on it (such as the features of
// a network that have no edges) stay in the input's order.
// Neither the axis nor what is the same place is left to
// rounding errors: see first_axis().
//======================================================
void clust_by_pcoa (const double *d, int n, int n_threads, int *ord) {
  
  size_t n_dist = (size_t) n * ((size_t) n - 1) / 2;
  double low = d[0], top = d[0];
  for (size_t k = 1; k < n_dist; k++) {
    if (d[k] < low) low = d[k];
    if (d[k] > top) top = d[k];
  }
  if (top > 1e150)
    mi_input_error("dm", NULL, "`dm` has distances too large to square (over 1e150); rescale them.");
  if (low < 0) {
    if (low < -1e-12 * (top > 0 ? top : 0)) mi_input_error("dm", NULL, "`dm` must not contain negative distances.");
    double *kept = (double *) mi_alloc(n_dist, sizeof(double));   // Rounding error.
    for (size_t k = 0; k < n_dist; k++) kept[k] = d[k] < 0 ? 0 : d[k];
    d = kept;
  }
  for (int i = 0; i < n; i++) ord[i] = i + 1;
  
  // (All the same: n - 1 axes of one eigenvalue, without looking for them.)
  if (top > 0 && top - low <= 1e-12 * top) return;
  
  double *axis = (double *) mi_alloc((size_t) n, sizeof(double)), tie = first_axis(d, n, n_threads, axis), big = 0;
  if (tie < 0) mi_warning("The result has no axes: there is no variation to show (no eigenvalue above 0).");
  if (tie < 0 || tie >= 1) return;
  
  place_t *place = (place_t *) mi_alloc((size_t) n, sizeof(place_t));
  for (int i = 0; i < n; i++) { place[i].x = axis[i]; place[i].i = i; if (fabs(axis[i]) > big) big = fabs(axis[i]); }
  qsort(place, (size_t) n, sizeof(place_t), cmp_place);
  for (int from = 0, to; from < n; from = to) {
    for (to = from + 1; to < n && place[to].x - place[to - 1].x <= tie * big; to++);
    if (to > from + 1) qsort(place + from, (size_t) (to - from), sizeof(place_t), cmp_input);
  }
  for (int i = 0; i < n; i++) ord[i] = place[i].i + 1;
}


//======================================================
// dist_reorder(): element (i, j) becomes what element
// (ord[i], ord[j]) was.
//======================================================
void clust_reorder (double *d, int n, const int *ord) {
  
  size_t  n_dist = (size_t) n * ((size_t) n - 1) / 2, k = 0;
  void   *mark   = mi_mark();
  double *was    = (double *) mi_alloc(n_dist ? n_dist : 1, sizeof(double));
  if (n_dist) memcpy(was, d, n_dist * sizeof(double));
  
  for (int i = 0; i < n - 1; i++)
    for (int j = i + 1; j < n; j++) {
      size_t lo = (size_t) (ord[i] < ord[j] ? ord[i] : ord[j]) - 1;
      size_t hi = (size_t) (ord[i] < ord[j] ? ord[j] : ord[i]) - 1;
      d[k++] = was[lo * (2 * (size_t) n - lo - 1) / 2 + hi - lo - 1];
    }
  mi_release(mark);
}
