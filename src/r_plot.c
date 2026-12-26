// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/figure.h: the device that a figure is laid out for, and
// the widths of text on it, asked of R's graphics (R/plot_core.r).

#include "mieco.h"
#include "figure.h"

static SEXP call_mieco (SEXP call) {
  SEXP ns  = PROTECT(R_FindNamespace(PROTECT(mkString("mieco"))));
  SEXP res = eval(call, ns);
  UNPROTECT(2);
  return res;
}

static void r_open (double size[4], int page) {
  SEXP arg  = PROTECT(ScalarLogical(page));
  SEXP call = PROTECT(lang2(install("core_plot_open"), arg));
  SEXP res  = PROTECT(call_mieco(call));
  for (int k = 0; k < 4; k++) size[k] = REAL(res)[k];
  UNPROTECT(3);
}

static void r_widths (const char *const *s, int n, double size, int font, double *out) {
  SEXP text = PROTECT(allocVector(STRSXP, n));
  for (int k = 0; k < n; k++) SET_STRING_ELT(text, k, mkCharCE(s[k], CE_UTF8));
  SEXP cex  = PROTECT(ScalarReal(size)), face = PROTECT(ScalarInteger(font));
  SEXP call = PROTECT(lang4(install("core_plot_widths"), text, cex, face));
  SEXP res  = PROTECT(call_mieco(call));
  memcpy(out, REAL(res), (size_t) n * sizeof(double));
  UNPROTECT(5);
}

void init_plot_hooks (void) {
  const mi_plot_hooks_t h = { r_open, r_widths };
  mi_set_plot_hooks(&h);
}
