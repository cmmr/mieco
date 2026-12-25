// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/feast.c.

#include "mieco.h"
#include "feast.h"


//======================================================
// R interface.
//
// sexp_counts, sexp_margin: the (rarefied) table.
// sexp_src:       Each sample's source, 0 .. K - 1, or -1
//                 (not a source). Samples with the same
//                 source are pooled (summed).
// sexp_n_src:     K.
// sexp_sink_rows: The sinks' samples (0-based).
// sexp_details:   Also return each sink's log-likelihood
//                 at every iteration (`trace`).
//
// Returns list(alpha (n_sinks x (K + 1)), n_iters,
// converged, log_lik, trace).
//======================================================
SEXP C_feast (
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_src, SEXP sexp_n_src,
    SEXP sexp_sink_rows, SEXP sexp_max_iters, SEXP sexp_tol,
    SEXP sexp_details, SEXP sexp_cpus ) {

  int K       = asInteger(sexp_n_src);
  int n_sinks = length(sexp_sink_rows);
  int n_thr   = asInteger(sexp_cpus);
  if (n_thr < 1) n_thr = 1;
  int max_iters = asInteger(sexp_max_iters);
  int details   = asLogical(sexp_details);

  init_n_ptrs(10);
  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);

  SEXP sexp_alpha = PROTECT(allocMatrix(REALSXP, n_sinks, K + 1));
  SEXP sexp_iters = PROTECT(allocVector(INTSXP,  n_sinks));
  SEXP sexp_conv  = PROTECT(allocVector(LGLSXP,  n_sinks));
  SEXP sexp_ll    = PROTECT(allocVector(REALSXP, n_sinks));
  SEXP sexp_trace = R_NilValue;
  if (details) sexp_trace = allocMatrix(REALSXP, max_iters + 1, n_sinks);
  PROTECT(sexp_trace);

  feast_t out = {
    REAL(sexp_alpha), INTEGER(sexp_iters), LOGICAL(sexp_conv), REAL(sexp_ll),
    details ? REAL(sexp_trace) : NULL
  };
  feast(
    em, INTEGER(sexp_src), K, INTEGER(sexp_sink_rows), n_sinks, max_iters,
    asReal(sexp_tol), n_thr, &out );

  SEXP sexp_res = PROTECT(allocVector(VECSXP, 5));
  SET_VECTOR_ELT(sexp_res, 0, sexp_alpha);
  SET_VECTOR_ELT(sexp_res, 1, sexp_iters);
  SET_VECTOR_ELT(sexp_res, 2, sexp_conv);
  SET_VECTOR_ELT(sexp_res, 3, sexp_ll);
  SET_VECTOR_ELT(sexp_res, 4, sexp_trace);
  SEXP nms = PROTECT(allocVector(STRSXP, 5));
  SET_STRING_ELT(nms, 0, mkChar("alpha"));
  SET_STRING_ELT(nms, 1, mkChar("n_iters"));
  SET_STRING_ELT(nms, 2, mkChar("converged"));
  SET_STRING_ELT(nms, 3, mkChar("log_lik"));
  SET_STRING_ELT(nms, 4, mkChar("trace"));
  setAttrib(sexp_res, R_NamesSymbol, nms);

  UNPROTECT(7);
  return sexp_res;
}
