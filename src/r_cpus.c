// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/cpus.c: the CPU limits, and environment variables.

#ifdef _WIN32
// For GetEnvironmentVariableA(). NOGDI: wingdi.h's ERROR macro clashes with
// R_ext/RS.h's.
#  define WIN32_LEAN_AND_MEAN
#  define NOMINMAX
#  define NOGDI
#  include <windows.h>
#endif

#include <stdlib.h> // getenv

#include "mieco.h"
#include "cpus.h"


//------------------------------------------------------
// An environment variable's value, or NA_STRING. On
// Windows, read from the process's environment block,
// which Sys.setenv() updates: the C runtime's getenv()
// takes microseconds there.
//------------------------------------------------------
static SEXP env_value(const char *name) {

  #ifdef _WIN32

    char  buf[256];
    DWORD len = GetEnvironmentVariableA(name, buf, sizeof(buf));
    if (len == 0)          return NA_STRING;
    if (len < sizeof(buf)) return mkChar(buf);

    // # nocov start (values of 256 bytes or more)
    char *big = malloc(len);
    if (!big) return NA_STRING;
    DWORD got = GetEnvironmentVariableA(name, big, len);
    SEXP  res = (got > 0 && got < len) ? mkChar(big) : NA_STRING;
    free(big);
    return res;
    // # nocov end

  #else

    const char *val = getenv(name);
    return val ? mkChar(val) : NA_STRING;

  #endif
}


//======================================================
// R interface. Returns list(
//   c(logical, physical, affinity, quota, forked, pthreads),
//   the values of the environment variables named in
//   `sexp_env` (NA when unset)
// ). `forked` is 1 in a process forked from the one that
// loaded mieco, e.g. by parallel::mclapply().
// Used by R code for `mieco::n_cpus()`.
//======================================================
SEXP C_cpu_info(SEXP sexp_env) {

  SEXP result = PROTECT(allocVector(VECSXP, 2));
  SEXP info   = allocVector(INTSXP, 6);
  SET_VECTOR_ELT(result, 0, info);
  cpu_info(INTEGER(info));

  // Environment variables, much faster than Sys.getenv().
  R_xlen_t n   = XLENGTH(sexp_env);
  SEXP     env = allocVector(STRSXP, n);
  SET_VECTOR_ELT(result, 1, env);
  for (R_xlen_t i = 0; i < n; i++)
    SET_STRING_ELT(env, i, env_value(CHAR(STRING_ELT(sexp_env, i))));
  setAttrib(env, R_NamesSymbol, sexp_env);

  UNPROTECT(1);
  return result;
}
