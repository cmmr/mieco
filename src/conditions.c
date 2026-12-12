// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit

#include "mieco.h"
#include <stdarg.h>


//======================================================
// A mieco input error from C: stop_input() of the
// package's namespace (class mieco_input_error, see
// ?mieco_conditions), with the argument at fault (`arg`,
// or NULL) and the sample (`sample`, its name or
// position, or NULL). For a problem with the user's data
// or arguments, where error() would raise a plain error.
// Like error(), it does not return: the caller frees its
// own memory first.
//======================================================
NORET void mieco_input_error(const char *arg, const char *sample, const char *fmt, ...) {
  char msg[1024];
  va_list ap;
  va_start(ap, fmt);
  vsnprintf(msg, sizeof(msg), fmt, ap);
  va_end(ap);

  SEXP ns   = PROTECT(R_FindNamespace(PROTECT(mkString("mieco"))));
  SEXP smsg = PROTECT(mkString(msg));
  SEXP sarg = PROTECT(arg    ? mkString(arg)    : R_NilValue);
  SEXP ssam = PROTECT(sample ? mkString(sample) : R_NilValue);
  SEXP call = PROTECT(lang4(install("stop_input"), smsg, sarg, ssam));
  SET_TAG(CDDR(call), install("arg"));
  SET_TAG(CDR(CDDR(call)), install("samples"));
  eval(call, ns);
  UNPROTECT(6);                           // # nocov start
  error("%s", msg);
}                                         // # nocov end
