// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit

// Tables in the BIOM format (biom-format.org), as JSON and as text, to and from
// moxi's: moxi/moxi_biom.c, unmodified (see moxi_lib.c).

#include "mieco_core.h"
#include "moxi_hidden.h"

// It writes numbers and dates with snprintf(). Here with the core's function,
// which writes exponents alike on every platform. (<stdio.h> first: MinGW's
// defines snprintf() itself. Messages of errors, by vsnprintf(), have none.)
#include <stdio.h>
// (Not declared as printf's kind: the compiler of R 3.6 on Windows doesn't know
// the formats of 64-bit numbers, and warns of each. moxi's own builds check them.)
static int write_text (char *out, size_t size, const char *fmt, ...) {
  va_list ap;
  va_start(ap, fmt);
  int n = mi_vsnprintf(out, size, fmt, ap);
  va_end(ap);
  return n;
}
#undef  snprintf
#define snprintf write_text

#include "moxi/moxi_biom.c"
