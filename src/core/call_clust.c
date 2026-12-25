// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The argument `clust` of a call by name: dist_clust() of R/dist_clust.r,
// for the handlers whose result is a distance matrix.

#include "call.h"
#include "frame.h"
#include "clust.h"


// The name of sample i of `d`, or its place: "NA" for a missing name.
static const char *name_of (const mi_node *d, int i) {
  const mi_node *ids = mi_node_attr(d, "Labels");
  if (!ids) return mi_text("%d", i + 1);
  return ids->v.s[i] ? ids->v.s[i] : "NA";
}


//------------------------------------------------------
// dist_finite_check(): an error that names the samples
// of the first infinite distances.
//------------------------------------------------------
static void finite_check (const mi_node *d, int n) {
  
  size_t n_bad = 0;
  for (size_t k = 0; k < d->n; k++) n_bad += !mi_isfinite(d->v.d[k]);
  if (!n_bad) return;
  
  const char *text = "", *first = NULL;
  int         m = 0;
  size_t      k = 0;
  for (int i = 0; i < n - 1 && m < 3; i++)
    for (int j = i + 1; j < n; j++, k++) {
      if (mi_isfinite(d->v.d[k]) || m == 3) continue;
      if (!first) first = name_of(d, i);
      text = mi_text("%s%s'%s' and '%s'", text, m++ ? "; " : "", name_of(d, i), name_of(d, j));
    }
  if (n_bad > 3) text = mi_text("%s; and %d more", text, (int) n_bad - 3);
  
  mi_input_error(
    "clust", first, "The samples can't be clustered: %d %s not finite (NaN or infinite), between %s. %s may not be "
    "defined for these values: check its `norm`.", (int) n_bad, n_bad == 1 ? "distance is" : "distances are", text,
    mi_metric_name(mi_node_attr(d, "method")->v.s[0]) );
}


//======================================================
// `d`, a finished result, with its samples in the order
// that `clust` asks for: attribute `order` has the input
// place of each, and `.mieco` names the method.
//======================================================
void mi_dist_clust (const mi_frame_t *f, mi_node *d) {
  
  if (!f->clust) return;
  mi_pool       *pool  = mi_result_pool();
  const mi_node *given = mi_frame_value(f, "clust");
  int            n     = mi_node_attr(d, "Size")->v.i[0];
  
  // R's function knows 'none' and 'pcoa' by identical(), so with a name
  // (c(a = 'none')) either goes on to hclust(), whose error it is.
  int named = given->type == MI_T_STRING && given->n_attr > 0;
  
  if (named || strcmp(f->clust, "none") != 0) {
    
    for (size_t k = 0; k < d->n; k++)
      if (mi_isnan(d->v.d[k]))
        mi_input_error(
          "clust", NULL, "`clust` needs every distance, so it cannot be used with `pairs` (or distances that are NA)." );
    finite_check(d, n);
    
    mi_node *ord = mi_node_new(pool, MI_T_INTEGER, (size_t) n);
    if (n < 3)                                        for (int i = 0; i < n; i++) ord->v.i[i] = i + 1;
    else if (!named && strcmp(f->clust, "pcoa") == 0) clust_by_pcoa(d->v.d, n, f->cpus, ord->v.i);
    else                                              clust_by_linkage(d->v.d, n, f->clust, ord->v.i);
    clust_reorder(d->v.d, n, ord->v.i);
    
    // Samples without names are named by their places in the input.
    const mi_node *ids    = mi_node_attr(d, "Labels");
    mi_node       *labels = mi_node_new(pool, MI_T_STRING, (size_t) n);
    for (int i = 0; i < n; i++)
      labels->v.s[i] = ids ? ids->v.s[ord->v.i[i] - 1] : mi_pool_string(pool, mi_text("%d", ord->v.i[i]));
    
    mi_node *info = mi_node_attr(d, ".mieco");   // Stays the last.
    mi_node_set_attr(pool, d, ".mieco", NULL);
    mi_node_set_attr(pool, d, "Labels", labels);
    mi_node_set_attr(pool, d, "order",  ord);
    mi_node_set_attr(pool, d, ".mieco", info);
  }
  mi_set_mieco(d, "clust", named ? mi_result_node(given) : mi_node_string(pool, f->clust));
}
