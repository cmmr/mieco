// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/rpca_phylo.c.

#include "mieco.h"
#include "rpca_phylo.h"


// A vector or matrix of R's, filled from x.
static SEXP copy_real(SEXP to, const double *x) {
  if (XLENGTH(to) > 0) memcpy(REAL(to), x, (size_t) XLENGTH(to) * sizeof(double));
  return to;
}


static SEXP copy_int(SEXP to, const int *x) {
  if (XLENGTH(to) > 0) memcpy(INTEGER(to), x, (size_t) XLENGTH(to) * sizeof(int));
  return to;
}


//======================================================
// `sexp_counts`/`sexp_margin`: the tip table, its
// features in the order of the tree's tips (as
// validate_tree() leaves it). `sexp_edge`,
// `sexp_edge_len`, `sexp_nnode`, `sexp_root_len`: the
// phylo object's edge matrix, edge lengths (NA counts
// as 0, as gemelli's missing lengths), number of
// internal nodes, and root length (0 if it has none;
// it only counts when the root has a single child).
// `sexp_min_depth`: gemelli's min_depth.
// `sexp_nc`: also return the node counts. The rest are
// as C_rpca()'s.
//
// Returns rpca_core()'s list, followed by:
//   samples:   the kept samples (1-based);
//   node_tip:  for each column, its tip (1-based) or 0;
//   node_par:  for each column, its parent column
//              (1-based), or 0 for the root;
//   node_len:  each column's branch length;
//   phy_edge:  the final tree's edge matrix in ape's
//              numbering (tips in preorder, then
//              internal nodes in preorder, root first),
//              rows in preorder;
//   phy_col:   for each ape node number, its column;
//   nc_pos, nc_idx, nc_val: the node counts as CSR
//              (samples x columns; with `sexp_nc`);
//   rclr_pos, rclr_idx, rclr: the observed values
//              as CSR (with `sexp_debug`).
//======================================================
SEXP C_rpca_phylo(
    SEXP sexp_counts,    SEXP sexp_margin,   SEXP sexp_edge,
    SEXP sexp_edge_len,  SEXP sexp_nnode,    SEXP sexp_root_len,
    SEXP sexp_k,         SEXP sexp_iters,    SEXP sexp_tol,
    SEXP sexp_msc,       SEXP sexp_mfc,      SEXP sexp_mff,
    SEXP sexp_min_depth, SEXP sexp_dm,       SEXP sexp_nc,
    SEXP sexp_debug,     SEXP sexp_step,     SEXP sexp_n_threads ) {

  int    k_req     = asInteger(sexp_k);
  int    max_iter  = asInteger(sexp_iters);
  double tol       = asReal(sexp_tol);
  double msc       = asReal(sexp_msc);
  double mfc       = asReal(sexp_mfc);
  double mff       = asReal(sexp_mff);
  int    min_depth = asInteger(sexp_min_depth);
  int    want_dm   = asLogical(sexp_dm);
  int    want_nc   = asLogical(sexp_nc);
  int    debug     = asLogical(sexp_debug);
  int    n_threads = asInteger(sexp_n_threads);
  double step      = asReal(sexp_step);
  double root_len  = asReal(sexp_root_len);
  int    n_int     = asInteger(sexp_nnode);

  if (k_req < 1 || max_iter < 1 || n_threads < 1 || !(step > 0) || min_depth < 0)
    error("Invalid arguments to C_rpca_phylo()."); // # nocov

  if (!isInteger(sexp_edge) || !isMatrix(sexp_edge) || ncols(sexp_edge) != 2 ||
      !isReal(sexp_edge_len) || n_int < 1 || n_int == NA_INTEGER)
    error("`tree` is not a valid phylo object.");

  int n_edges = nrows(sexp_edge);

  if (XLENGTH(sexp_edge_len) != n_edges)
    error("`tree` is not a valid phylo object: it has %d edges but %d edge lengths.",
          n_edges, (int) XLENGTH(sexp_edge_len));

  rpca_tree_t tree;
  rpca_phylo_tree(
    INTEGER(sexp_edge), REAL(sexp_edge_len), n_edges, n_int, root_len, &tree );

  init_n_ptrs(10);
  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);

  rpca_nodes_t tab;
  rpca_phylo_table(
    em, &tree, k_req, msc, mfc, mff, min_depth, want_nc, n_threads, &tab );
  int n = tab.n, K = tab.K, nnz = tab.rpos[n];

  // Before rpca_core(), which rescales the values.
  SEXP sexp_rclr = PROTECT(debug
    ? copy_real(allocVector(REALSXP, nnz), tab.rval) : R_NilValue );

  SEXP core = PROTECT(rpca_core(
    n, K, tab.rpos, tab.ridx, tab.rval, tab.r, max_iter, tol, want_dm, debug,
    step, n_threads,
    "There is no variation to ordinate: within each sample, every node's "
    "count times branch length is the same." ));

  const char *names[] = {
    "samples", "node_tip", "node_par", "node_len", "phy_edge", "phy_col",
    "nc_pos", "nc_idx", "nc_val", "rclr_pos", "rclr_idx", "rclr" };
  SEXP vals[12];
  for (int i = 0; i < 12; i++) vals[i] = R_NilValue;

  vals[0] = PROTECT(allocVector(INTSXP, n));
  for (int k = 0; k < n; k++) INTEGER(vals[0])[k] = tab.samples[k] + 1;
  vals[1] = PROTECT(copy_int(allocVector(INTSXP, K), tab.node_tip));
  vals[2] = PROTECT(copy_int(allocVector(INTSXP, K), tab.node_par));
  vals[3] = PROTECT(copy_real(allocVector(REALSXP, K), tab.node_len));
  vals[4] = PROTECT(copy_int(allocMatrix(INTSXP, K - 1, 2), tab.phy_edge));
  vals[5] = PROTECT(copy_int(allocVector(INTSXP, K), tab.phy_col));
  int nprot = 8;

  if (want_nc) {
    int nn = tab.nc_pos[n];
    vals[6] = PROTECT(copy_int(allocVector(INTSXP, n + 1), tab.nc_pos)); nprot++;
    vals[7] = PROTECT(copy_int(allocVector(INTSXP, nn), tab.nc_idx));    nprot++;
    vals[8] = PROTECT(copy_real(allocVector(REALSXP, nn), tab.nc_val));  nprot++;
  }

  if (debug) {
    vals[9]  = PROTECT(copy_int(allocVector(INTSXP, n + 1), tab.rpos)); nprot++;
    vals[10] = PROTECT(copy_int(allocVector(INTSXP, nnz), tab.ridx));   nprot++;
    vals[11] = sexp_rclr;
  }

  SEXP res = rpca_list_append(core, names, vals, 12);

  UNPROTECT(nprot);
  return res;
}
