// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/dbmem.c.

#include "mieco.h"
#include "dbmem.h"


// A vector or matrix of R's, filled from x.
static SEXP copy_real(SEXP to, const double *x) {
  if (XLENGTH(to) > 0) memcpy(REAL(to), x, (size_t) XLENGTH(to) * sizeof(double));
  return to;
}


//======================================================
// d:         packed lower triangle of the distances.
// n:         samples (n >= 3).
// threshold: the truncation threshold, or NA for the
//            minimum spanning tree's longest edge.
// autocor:   0 positive, 1 negative, 2 non-null, 3 all.
// n_threads: threads.
//
// Returns list(vectors, values, moran, threshold, mst,
// n_pairs, islands, converged). With no pair of
// neighbours, only threshold, mst and n_pairs (0).
//======================================================
SEXP C_dbmem(SEXP sexp_d, SEXP sexp_n, SEXP sexp_threshold, SEXP sexp_autocor, SEXP sexp_n_threads) {

  int    n         = asInteger(sexp_n);
  double threshold = asReal(sexp_threshold);
  int    autocor   = asInteger(sexp_autocor);
  int    n_threads = asInteger(sexp_n_threads);

  if (!isReal(sexp_d) || n < 3 || n_threads < 1 || autocor < 0 || autocor > 3 ||
      XLENGTH(sexp_d) != (R_xlen_t) n * (n - 1) / 2)
    error("Invalid arguments to C_dbmem()."); // # nocov

  dbmem_t mem;
  dbmem_maps(REAL(sexp_d), n, threshold, autocor, n_threads, &mem);

  if (mem.n_pairs == 0) {
    const char *names[] = { "threshold", "mst", "n_pairs", "" };
    SEXP res = PROTECT(mkNamed(VECSXP, names));
    SET_VECTOR_ELT(res, 0, ScalarReal(mem.threshold));
    SET_VECTOR_ELT(res, 1, ScalarReal(mem.mst));
    SET_VECTOR_ELT(res, 2, ScalarReal(0));
    UNPROTECT(1);
    return res;
  }

  SEXP sexp_vec    = PROTECT(copy_real(allocMatrix(REALSXP, n, mem.k), mem.vectors));
  SEXP sexp_values = PROTECT(copy_real(allocVector(REALSXP, mem.k), mem.values));
  SEXP sexp_moran  = PROTECT(copy_real(allocVector(REALSXP, mem.k), mem.moran));

  const char *names[] = {
    "vectors", "values", "moran", "threshold", "mst", "n_pairs", "islands", "converged", "" };
  SEXP res = PROTECT(mkNamed(VECSXP, names));
  SET_VECTOR_ELT(res, 0, sexp_vec);
  SET_VECTOR_ELT(res, 1, sexp_values);
  SET_VECTOR_ELT(res, 2, sexp_moran);
  SET_VECTOR_ELT(res, 3, ScalarReal(mem.threshold));
  SET_VECTOR_ELT(res, 4, ScalarReal(mem.mst));
  SET_VECTOR_ELT(res, 5, ScalarReal(mem.n_pairs));
  SET_VECTOR_ELT(res, 6, ScalarInteger(mem.islands));
  SET_VECTOR_ELT(res, 7, ScalarLogical(mem.converged));

  UNPROTECT(4);
  return res;
}
