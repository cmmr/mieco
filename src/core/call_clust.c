// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The argument `clust` of a call by name: dist_clust() of R/dist_clust.r,
// for the handlers whose result is a distance matrix.

#include "call.h"
#include "frame.h"
#include "clust.h"
#include "assoc.h"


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
void mi_dist_finite (const mi_node *d, int n) { mi_dist_finite_of(d, n, "clust"); }

void mi_dist_finite_of (const mi_node *d, int n, const char *arg) {

  size_t n_bad = 0;
  for (size_t k = 0; k < d->n; k++) n_bad += !mi_isfinite(d->v.d[k]);
  if (!n_bad) return;
  
  // (Its samples: the first of every pair, then the second, each once.)
  const char *text = "", **who = (const char **) mi_alloc(2 * (size_t) n + 1, sizeof(char *));
  char       *seen = (char *) mi_alloc((size_t) n + 1, 1);
  int         m = 0, n_who = 0;
  memset(seen, 0, (size_t) n + 1);
  for (int side = 0; side < 2; side++) {
    size_t k = 0;
    for (int i = 0; i < n - 1; i++)
      for (int j = i + 1; j < n; j++, k++) {
        if (mi_isfinite(d->v.d[k])) continue;
        int s = side ? j : i;
        if (!seen[s]) { seen[s] = 1; who[n_who++] = name_of(d, s); }
        if (!side && m < 3) text = mi_text("%s%s'%s' and '%s'", text, m++ ? "; " : "", name_of(d, i), name_of(d, j));
      }
  }
  if (n_bad > 3) text = mi_text("%s; and %d more", text, (int) n_bad - 3);
  
  const mi_node *id = mi_node_attr(d, "method");   // (stats::dist() can have none.)
  const char *metric = id && id->type == MI_T_STRING && id->n ? mi_metric_title(id->v.s[0]) : NULL;   // (NULL: of an association.)
  mi_condition_t c = {
    mi_text("The samples can't be clustered: %d %s not finite (NaN or infinite), between %s.%s", (int) n_bad, n_bad == 1 ? "distance is" : "distances are", text,
            metric ? mi_text(" %s may not be defined for these values: check its `norm`.", metric) : ""),
    NULL, arg, mi_strings(who, n_who), NULL, 0, 0 };
  mi_raise(&c);
}


// dist_reorder() of the attributes that hold a value for each distance
// (DIST_PARALLEL).
static void reorder_parallel (mi_node *d, int n, const int *ord) {
  static const char *const PARALLEL[] = { "p_value", "stability", "n_pairs", "beta_mntd", "null_mean", "null_sd", "bray", "shared" };
  for (size_t p = 0; p < sizeof(PARALLEL) / sizeof(PARALLEL[0]); p++) {
    mi_node *x = mi_node_attr(d, PARALLEL[p]);
    if (!x || x->n != d->n) continue;
    if (x->type == MI_T_DOUBLE) { clust_reorder(x->v.d, n, ord); continue; }
    double *v = (double *) mi_alloc(x->n + 1, sizeof(double));
    for (size_t k = 0; k < x->n; k++) v[k] = x->v.i[k];
    clust_reorder(v, n, ord);
    for (size_t k = 0; k < x->n; k++) x->v.i[k] = (int) v[k];
  }
}


// dist_reorder(), of a finished result, whose attribute `order` is then `ord`.
static void set_order (mi_node *d, int n, mi_node *ord) {
  mi_pool *pool = mi_result_pool();
  clust_reorder(d->v.d, n, ord->v.i);
  reorder_parallel(d, n, ord->v.i);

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

// The same samples' other distances `d`, in the order that `clust` gave to `by`.
void mi_dist_clust_as (const mi_frame_t *f, mi_node *d, const mi_node *by) {
  if (!f->clust) return;
  mi_node *ord = mi_node_attr(by, "order");
  if (ord) set_order(d, mi_node_attr(d, "Size")->v.i[0], ord);
  mi_set_mieco(d, "clust", mi_node_get(mi_node_attr(by, ".mieco"), "clust"));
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
    mi_dist_finite(d, n);
    
    // (Similarities, of features, by 1 - x.)
    const double *from = d->v.d;
    if (mi_assoc_info(mi_node_attr(d, "method")->v.s[0]) & MI_SIMILARITY) {
      double *less = (double *) mi_alloc(d->n + 1, sizeof(double));
      for (size_t k = 0; k < d->n; k++) less[k] = 1 - d->v.d[k];
      from = less;
    }
    mi_node *ord = mi_node_new(pool, MI_T_INTEGER, (size_t) n);
    if (n < 3)                                        for (int i = 0; i < n; i++) ord->v.i[i] = i + 1;
    else if (!named && strcmp(f->clust, "pcoa") == 0) clust_by_pcoa(from, n, f->cpus, ord->v.i);
    else                                              clust_by_linkage(from, n, f->clust, ord->v.i);
    set_order(d, n, ord);
  }
  mi_set_mieco(d, "clust", named ? mi_result_node(given) : mi_node_string(pool, f->clust));
}
