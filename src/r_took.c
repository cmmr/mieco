// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// How long the calls took that made the last results, for the history of a file that one of them is
// written to (R/took.r). A result is known by its record, the list `.mieco`: not by its
// values but by the object itself, which the copies of a result share and no other result
// has, as long as it is kept here. Nothing is added to the result.

#include "mieco.h"
#include "step_ran.h"

#define KEPT 64

static SEXP   records = NULL;   // A list, as long as the package is loaded.
static double seconds[KEPT];
static int    next = 0;

SEXP C_seconds (void) { return ScalarReal(mi_seconds()); }

// C_took(record, NULL): the seconds that the call took which made it, or NULL; with a number, keeps it.
SEXP C_took (SEXP record, SEXP took) {
  if (!records) R_PreserveObject(records = allocVector(VECSXP, KEPT));
  if (TYPEOF(record) != VECSXP) return R_NilValue;
  if (!isNull(took)) {
    SET_VECTOR_ELT(records, next, record);
    seconds[next] = asReal(took);
    next = (next + 1) % KEPT;
    return R_NilValue;
  }
  for (int k = 0; k < KEPT; k++) if (VECTOR_ELT(records, (next + 2 * KEPT - 1 - k) % KEPT) == record) return ScalarReal(seconds[(next + 2 * KEPT - 1 - k) % KEPT]);
  return R_NilValue;
}
