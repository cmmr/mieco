// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit

// moxi's routines that return a moxi file as R lists, for read_moxi(), in
// src/moxi/ (see moxi_lib.c). The comment at the top of moxi/moxi_r_read.c says
// what they return. init.c registers them, but for moxi_r_directory(), which
// C_moxi_directory() below calls.

#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Utils.h>

#include "moxi_hidden.h"
#include "moxi/moxi_r_read.c"


// moxi_validate() of moxi 0.1.0 also reads the fields that the records of the
// LEVEL table name after those of the last hierarchy. The format says that
// they are unused (its section 12), so opening the file doesn't check them,
// and moxi_validate() reads outside of its arrays when they aren't fields of
// text: R crashes. No writer makes such records; a file that has them is
// refused here first. Delete this when moxi's reader skips or checks them.
static void check_unused_levels(SEXP path) {

  SEXP       guard = PROTECT(mxr_guard());
  mxr_ctx   *x     = (mxr_ctx *)R_ExternalPtrAddr(guard);
  moxi_info  info;
  uint32_t   i, used = 0;

  mxr_open(x, path);
  moxi_get_info(x->file, &info);
  for (i = 0; i < info.n_hierarchies; i++) {
    moxi_hierarchy h;
    moxi_get_hierarchy(x->file, i, &h);
    used += h.n_levels;   // opening the file checked that the sum is at most n_levels
  }
  for (i = used; i < info.n_levels; i++) {
    moxi_level      level;
    moxi_field      field;
    moxi_array_info a;
    moxi_get_level(x->file, i, &level);
    if (moxi_get_field(x->file, level.field, &field) != MOXI_OK ||
        moxi_get_array(x->file, field.array, &a) != MOXI_OK ||
        (a.type != MOXI_STRING && a.logical != MOXI_L_ENUM))
      mxr_stop(x, "the file is not a valid moxi file: it has levels of no hierarchy, which are not fields of text (12)");
  }

  mxr_release(x);
  UNPROTECT(1);
}

SEXP C_moxi_directory(SEXP path, SEXP verify, SEXP arrays) {
  if (Rf_asLogical(verify) == TRUE) check_unused_levels(path);
  return moxi_r_directory(path, verify, arrays);
}
