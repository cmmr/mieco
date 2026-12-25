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

//======================================================
// The order along the first axis of pcoa(d), with its
// checks and warning (dist_vector() and ord_keep(),
// R/ord_utils.r); as they are when there is no axis.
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
  
  place_t *place = (place_t *) mi_alloc((size_t) n, sizeof(place_t));
  double  *axis  = (double *)  mi_alloc((size_t) n, sizeof(double));
  double   eig, res;
  int      steps, converged;
  pcoa_axes(d, n, 1, n_threads, axis, &eig, &res, &steps, &converged);
  if (!converged) mi_warning("PCoA did not converge; coordinates may be inexact."); // # nocov
  
  if (!(eig > 0)) {
    mi_warning("The result has no axes: there is no variation to show (no eigenvalue above 0).");
    for (int i = 0; i < n; i++) ord[i] = i + 1;
    return;
  }
  for (int i = 0; i < n; i++) { place[i].x = axis[i]; place[i].i = i; }
  qsort(place, (size_t) n, sizeof(place_t), cmp_place);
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
