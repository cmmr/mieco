// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/read_tree.c.

#include "mieco.h"
#include "read_tree.h"


SEXP C_read_tree(SEXP sexp_tree_str, SEXP sexp_underscores) {

  if (!isString(sexp_tree_str) || XLENGTH(sexp_tree_str) != 1 ||
      STRING_ELT(sexp_tree_str, 0) == NA_STRING)
    Rf_error("Newick tree must be a single, non-NA character string."); // # nocov

  SEXP sexp_tree_chr = STRING_ELT(sexp_tree_str, 0);
  int  underscores   = asLogical(sexp_underscores) == TRUE;

  cetype_t ce = getCharCE(sexp_tree_chr); // also used for the output labels

  newick_t nw;
  newick_open(
    &nw, CHAR(sexp_tree_chr), (size_t) LENGTH(sexp_tree_chr),
    ce != CE_LATIN1 && ce != CE_BYTES );

  size_t n_nodes = nw.n_nodes, n_leafs = nw.n_leafs, n_edges = nw.n_edges;


  // Prepare a phylo-compatible data structure to return to R.
  SEXP sexp_result          = PROTECT(allocVector(VECSXP, 5));
  SEXP sexp_edge_mtx        = PROTECT(allocMatrix(INTSXP,  (int) n_edges, 2));
  SEXP sexp_edge_length_vec = PROTECT(allocVector(REALSXP, (R_xlen_t) n_edges));
  SEXP sexp_node_label_vec  = PROTECT(allocVector(STRSXP,  (R_xlen_t) n_nodes));
  SEXP sexp_leaf_label_vec  = PROTECT(allocVector(STRSXP,  (R_xlen_t) n_leafs));

  SET_VECTOR_ELT(sexp_result, 0, sexp_edge_mtx);
  SET_VECTOR_ELT(sexp_result, 1, ScalarInteger((int) n_nodes));
  SET_VECTOR_ELT(sexp_result, 2, sexp_leaf_label_vec);
  SET_VECTOR_ELT(sexp_result, 3, sexp_edge_length_vec);
  SET_VECTOR_ELT(sexp_result, 4, sexp_node_label_vec);

  newick_read(&nw, underscores, INTEGER(sexp_edge_mtx), REAL(sexp_edge_length_vec));

  // An empty label is "".
  for (size_t i = 0; i < n_nodes; i++) {
    newick_label_t lab = nw.node_label[i];
    SET_STRING_ELT(
      sexp_node_label_vec, i,
      lab.len > 0 ? mkCharLenCE(nw.text + lab.beg, lab.len, ce) : R_BlankString );
  }
  for (size_t i = 0; i < n_leafs; i++) {
    newick_label_t lab = nw.leaf_label[i];
    SET_STRING_ELT(
      sexp_leaf_label_vec, i,
      lab.len > 0 ? mkCharLenCE(nw.text + lab.beg, lab.len, ce) : R_BlankString );
  }

  UNPROTECT(5);
  return sexp_result;
}
