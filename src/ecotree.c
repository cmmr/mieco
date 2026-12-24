// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/ecotree.c.

#include "mieco.h"
#include "ecotree.h"


// ecotree constructor
ecotree_t* new_ecotree(SEXP sexp_phylo_tree) {
  
  SEXP sexp_edge_mtx     = PROTECT(get(sexp_phylo_tree, "edge"));
  SEXP sexp_edge_lengths = PROTECT(get(sexp_phylo_tree, "edge.length"));
  SEXP sexp_nnode        = PROTECT(get(sexp_phylo_tree, "Nnode"));

  ecotree_t *et = ecotree_build(
    INTEGER(sexp_edge_mtx), nrows(sexp_edge_mtx), REAL(sexp_edge_lengths),
    asInteger(sexp_nnode) );
  
  UNPROTECT(3);
  return et;
}
