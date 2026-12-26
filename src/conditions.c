// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit

#include "mieco.h"


//======================================================
// A mieco input error from C: stop_input() of the
// package's namespace (class mieco_input_error, see
// ?mieco_conditions, and `cls`, such as
// "mieco_norm_error", or NULL), with the argument at
// fault (`arg`, or NULL) and the sample (`sample`, its
// name or position, or NULL). For a problem with the
// user's data or arguments, where error() would raise a
// plain error. What mi_input_error() and mi_class_error()
// come to in R (r_hooks.c). Like error(), it does not
// return: the caller frees its own memory first.
//======================================================
NORET void mieco_class_error(const char *cls, const char *arg, const char *sample, const char *msg) {
  SEXP ns   = PROTECT(R_FindNamespace(PROTECT(mkString("mieco"))));
  SEXP smsg = PROTECT(mkString(msg));
  SEXP sarg = PROTECT(arg    ? mkString(arg)    : R_NilValue);
  SEXP ssam = PROTECT(sample ? mkString(sample) : R_NilValue);
  SEXP scls = PROTECT(cls    ? mkString(cls)    : R_NilValue);
  SEXP call = PROTECT(lang5(install("stop_input"), smsg, sarg, ssam, scls));
  SET_TAG(CDDR(call), install("arg"));
  SET_TAG(CDR(CDDR(call)), install("samples"));
  SET_TAG(CDDR(CDDR(call)), install("class"));
  eval(call, ns);
  UNPROTECT(7);                           // # nocov start
  error("%s", msg);
}                                         // # nocov end


//======================================================
// The core's other conditions with fields (r_hooks.c),
// each raised by a function of the package's namespace.
// The core's text is UTF-8.
//======================================================
static SEXP text_or_null (const char *s) {
  return s ? ScalarString(mkCharCE(s, CE_UTF8)) : R_NilValue;
}

// mi_not_native(): an error of class mieco_not_native (R/native_call.r).
NORET void mieco_not_native (const char *arg, const char *msg) {
  SEXP ns   = PROTECT(R_FindNamespace(PROTECT(mkString("mieco"))));
  SEXP smsg = PROTECT(text_or_null(msg));
  SEXP sarg = PROTECT(text_or_null(arg));
  SEXP call = PROTECT(lang3(install("stop_not_native"), smsg, sarg));
  eval(call, ns);
  UNPROTECT(5);                           // # nocov start
  error("%s", msg);
}                                         // # nocov end

// mi_error() in a call by name: a plain error, with the user's call
// (R/native_call.r).
NORET void mieco_plain_error (const char *msg) {
  SEXP ns   = PROTECT(R_FindNamespace(PROTECT(mkString("mieco"))));
  SEXP smsg = PROTECT(text_or_null(msg));
  SEXP call = PROTECT(lang2(install("native_stop"), smsg));
  eval(call, ns);
  UNPROTECT(4);                           // # nocov start
  error("%s", msg);
}                                         // # nocov end

// mi_class_warning(): a warning of class `cls`, with the samples it is about.
void mieco_class_warning (const char *cls, const char *const *samples, size_t n, const char *msg) {
  SEXP ns   = PROTECT(R_FindNamespace(PROTECT(mkString("mieco"))));
  SEXP smsg = PROTECT(text_or_null(msg));
  SEXP scls = PROTECT(text_or_null(cls));
  SEXP ssam = PROTECT(allocVector(STRSXP, (R_xlen_t) n));
  for (size_t k = 0; k < n; k++)
    SET_STRING_ELT(ssam, (R_xlen_t) k, samples[k] ? mkCharCE(samples[k], CE_UTF8) : NA_STRING);
  SEXP call = PROTECT(lang4(install("warn_classed"), smsg, scls, ssam));
  eval(call, ns);
  UNPROTECT(6);
}
