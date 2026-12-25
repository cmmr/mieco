// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/gzip.c, for the command-line program (R/cli_files.r):
// R's own gzfile() gives what comes before the damage in a file, and says
// nothing.

#include "mieco.h"
#include "gzip.h"


// sexp_raw: the bytes of a gzipped file. Returns what is in it, a raw vector,
// or NULL when the file is damaged.
SEXP C_gunzip (SEXP sexp_raw) {
  size_t      n;
  const char *s = mi_gunzip((const char *) RAW(sexp_raw), (size_t) XLENGTH(sexp_raw), &n);
  if (!s) return R_NilValue;
  SEXP out = PROTECT(allocVector(RAWSXP, (R_xlen_t) n));
  if (n) memcpy(RAW(out), s, n);
  UNPROTECT(1);
  return out;
}
