// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Text that the core writes and reads for files (plans/cli.md): where it
// goes, numbers, JSON strings, and the checks of a file's text. Ported from
// mieco's own R code (R/cli_files.r, R/cli_json.r).

#ifndef MIECO_TEXT_OUT_H
#define MIECO_TEXT_OUT_H

#include "mieco_core.h"

// Where text goes: the binding's, piece by piece, in order.
typedef struct {
  void (*put)(void *ctx, const char *s, size_t n);
  void  *ctx;
} mi_out_t;

void mi_out(const mi_out_t *out, const char *s);

// A double with the fewest of 15, 16 and 17 significant digits that
// strtod() reads back as the same double, or "NA", "NaN", "Inf", "-Inf".
// Returns the length.
#define MI_NUMBER_LEN 32
int  mi_number_text(double x, char buf[MI_NUMBER_LEN]);
void mi_out_number(const mi_out_t *out, double x);

// A string (or null, for NULL) as JSON has it, quotes and all.
void mi_out_json_string(const mi_out_t *out, const char *s);

// The file that a reader reads, for its errors: input errors of argument
// `arg`, which begin with `label` ("`counts`", "--counts").
typedef struct mi_source {
  const char *arg;
  const char *label;
  const char *file;
} mi_source_t;

// The text of a file, `n` bytes that end with a further NUL: checked to be
// UTF-8 without a NUL inside, and without the byte order mark that may
// begin it.
char *mi_text_check(char *bytes, size_t *n, const mi_source_t *src);

// 1 if the n bytes at `s` are UTF-8.
int mi_utf8_valid(const char *s, size_t n);

#endif
