// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/nmds.c.

#include "mieco.h"
#include "nmds.h"


/*======================================================
 * sexp_dist:  dm's packed lower triangle (double), with no
 *             NA, negative, or infinite values, and at least
 *             one value > 0.
 * sexp_init:  NULL, or n * k * m0 doubles: m0 given starting
 *             configurations, column-major, in the units of
 *             dm * dscale.
 * sexp_iopts: c(tries, seed, maxit, cpus, detail, primary,
 *             MiB for starts run at once, relax, metric,
 *             pairs of work between interrupt checks (and the
 *             most for running several starts at once),
 *             fewest pairs for threads within a start).
 *             `tries` random starts follow the m0 given ones.
 * sexp_dopts: c(eps, dscale).
 *
 * Returns list(points, stress, best, iters, converged,
 * stress_all, raw_all, iters_all, converged_all) and, if
 * `detail`, also x_all (n x k x m, unrotated, in the units
 * of dm * dscale), trace (maxit x m, NA after a start
 * stops), n_zero, n_groups.
 *====================================================*/
SEXP C_nmds(SEXP sexp_dist, SEXP sexp_n, SEXP sexp_k, SEXP sexp_init, SEXP sexp_iopts, SEXP sexp_dopts) {

  int  n         = asInteger(sexp_n);
  int  k         = asInteger(sexp_k);
  int *iopts     = INTEGER(sexp_iopts);
  int  tries     = iopts[0];
  int  maxit     = iopts[2];
  int  n_threads = iopts[3];
  int  detail    = iopts[4];
  int  metric    = iopts[8];
  double check   = iopts[9];
  int  m0        = isNull(sexp_init) ? 0 : (int) (XLENGTH(sexp_init) / ((R_xlen_t) n * k));
  int  m         = m0 + tries;

  if (n < 2 || (!metric && n > NMDS_MAX_N) || k < 1 || k > n - 1 || tries < 0 ||
      maxit < 0 || n_threads < 1 || m < 1 || XLENGTH(sexp_iopts) != 11 ||
      XLENGTH(sexp_dopts) != 2 || check < 1 ||
      XLENGTH(sexp_dist) != (R_xlen_t) n * (n - 1) / 2)
    error("Invalid arguments to C_nmds()."); // # nocov

  nmds_opts_t o = {
    .n         = n,
    .k         = k,
    .dist      = REAL(sexp_dist),
    .init      = isNull(sexp_init) ? NULL : REAL(sexp_init),
    .m0        = m0,
    .tries     = tries,
    .seed      = iopts[1],
    .maxit     = maxit,
    .n_threads = n_threads,
    .detail    = detail,
    .primary   = iopts[5],
    .par_mem   = iopts[6] * 1048576.0,
    .relax     = iopts[7],
    .metric    = metric,
    .check     = check,
    .par_min   = iopts[10],
    .eps       = REAL(sexp_dopts)[0],
    .dscale    = REAL(sexp_dopts)[1] };

  // The core has no sort of its own for these: R's.
  int     n_sample;
  double *sample = nmds_sample(o.dist, n, metric, &n_sample);
  if (n_sample > 0) R_qsort(sample, 1, n_sample);

  SEXP sexp_stress_all = PROTECT(allocVector(REALSXP, m));
  SEXP sexp_raw_all    = PROTECT(allocVector(REALSXP, m));
  SEXP sexp_iters_all  = PROTECT(allocVector(INTSXP,  m));
  SEXP sexp_conv_all   = PROTECT(allocVector(LGLSXP,  m));
  SEXP sexp_x_all      = PROTECT(detail ? alloc3DArray(REALSXP, n, k, m) : R_NilValue);
  SEXP sexp_trace      = PROTECT(detail ? allocMatrix(REALSXP, maxit, m) : R_NilValue);
  SEXP sexp_points     = PROTECT(allocMatrix(REALSXP, n, k));

  nmds_result_t res = {
    .points        = REAL(sexp_points),
    .stress_all    = REAL(sexp_stress_all),
    .raw_all       = REAL(sexp_raw_all),
    .iters_all     = INTEGER(sexp_iters_all),
    .converged_all = LOGICAL(sexp_conv_all),
    .x_all         = detail ? REAL(sexp_x_all) : NULL,
    .trace         = detail ? REAL(sexp_trace) : NULL };

  nmds_run(&o, sample, &res);
  int best = res.best;

  const char *names[] = {
    "points", "stress", "best", "iters", "converged",
    "stress_all", "raw_all", "iters_all", "converged_all",
    "x_all", "trace", "n_zero", "n_groups", "" };
  SEXP sexp_result = PROTECT(mkNamed(VECSXP, names));
  SET_VECTOR_ELT(sexp_result,  0, sexp_points);
  SET_VECTOR_ELT(sexp_result,  1, ScalarReal(REAL(sexp_stress_all)[best]));
  SET_VECTOR_ELT(sexp_result,  2, ScalarInteger(best));
  SET_VECTOR_ELT(sexp_result,  3, ScalarInteger(INTEGER(sexp_iters_all)[best]));
  SET_VECTOR_ELT(sexp_result,  4, ScalarLogical(LOGICAL(sexp_conv_all)[best]));
  SET_VECTOR_ELT(sexp_result,  5, sexp_stress_all);
  SET_VECTOR_ELT(sexp_result,  6, sexp_raw_all);
  SET_VECTOR_ELT(sexp_result,  7, sexp_iters_all);
  SET_VECTOR_ELT(sexp_result,  8, sexp_conv_all);
  SET_VECTOR_ELT(sexp_result,  9, sexp_x_all);
  SET_VECTOR_ELT(sexp_result, 10, sexp_trace);
  SET_VECTOR_ELT(sexp_result, 11, ScalarReal(res.n_zero));
  SET_VECTOR_ELT(sexp_result, 12, ScalarReal(res.n_groups));

  UNPROTECT(8);
  return sexp_result;
}
