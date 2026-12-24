// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit

#include "mieco_core.h"
#include "ecotree.h"


/*
// Print ecotree_t for C-level debugging
static void print_ecotree(ecotree_t *et) {
  
  mi_printf("double edge_lengths_static[] = {\n");
  for (int i = 0; i < et->n_edges; i++) {
    mi_printf("  %g, // index %d\n", et->edge_lengths[i], i);
  }
  mi_printf("};\n\n");
  
  mi_printf("node_t node_vec_static[] = {\n");
  for (int i = 0; i < et->n_edges; i++) {
    node_t *node = et->node_vec + i;
    mi_printf("  { .edge = %d, .parent = %d, .length = %g }, // index %d\n", 
            node->edge, node->parent, node->length, i);
  }
  mi_printf("};\n\n");
  
  mi_printf("ecotree_t et_static = {\n");
  mi_printf("  .n_edges      = %d,\n", et->n_edges);
  mi_printf("  .edge_lengths = edge_lengths_static,\n");
  mi_printf("  .node_vec     = node_vec_static\n");
  mi_printf("};\n\n");
}
*/


// A tree of n_edges edges, n_internal of whose nodes are not tips:
// edge_mtx is n_edges x 2 (parent, child), 1-based, tips first, as ape's
// phylo. The lengths are kept, not copied. safe_malloc()ed, so free_all()
// frees it.
ecotree_t* ecotree_build(const int *edge_mtx, int n_edges, double *edge_lengths, int n_internal) {
  
  ecotree_t *et       = (ecotree_t*) safe_malloc(sizeof(ecotree_t));
  node_t    *node_vec = (node_t*)    safe_malloc(sizeof(node_t) * n_edges);
  
  
  et->node_vec     = node_vec;
  et->n_edges      = n_edges;
  et->edge_lengths = edge_lengths;
  
  
  int n_otus = n_edges + 1 - n_internal;
  
  // sort edge data by child node
  for (int edge = 0; edge < n_edges; edge++) {
    
    int parent = edge_mtx[0 * n_edges + edge] - 2;
    int child  = edge_mtx[1 * n_edges + edge] - 1;
    
    if (child  > n_otus) child--;
    if (parent < n_otus) parent = -1;
    
    node_vec[child].edge   = edge;
    node_vec[child].parent = parent;
    node_vec[child].length = edge_lengths[edge];
  }
  
  return et;
}
