// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Text for files (text_out.h).

#include "text_out.h"

#include <stdarg.h>

void mi_out (const mi_out_t *out, const char *s) {
  out->put(out->ctx, s, strlen(s));
}


//======================================================
// Numbers: number_text() (R/cli_json.r).
//======================================================
static int print_to (char *buf, const char *fmt, ...) {
  va_list ap;
  va_start(ap, fmt);
  int n = mi_vsnprintf(buf, MI_NUMBER_LEN, fmt, ap);
  va_end(ap);
  return n;
}

int mi_number_text (double x, char buf[MI_NUMBER_LEN]) {
  if (mi_isnan(x))     return print_to(buf, "%s", mi_is_na(x) ? "NA" : "NaN");
  if (!mi_isfinite(x)) return print_to(buf, "%s", x > 0 ? "Inf" : "-Inf");
  int n = print_to(buf, "%.15g", x);
  if (fabs(x) < 1e15 && x == floor(x)) return n;
  for (int digits = 16; digits <= 17 && strtod(buf, NULL) != x; digits++)
    n = print_to(buf, "%.*g", digits, x);
  return n;
}

void mi_out_number (const mi_out_t *out, double x) {
  char buf[MI_NUMBER_LEN];
  int  n = mi_number_text(x, buf);
  out->put(out->ctx, buf, (size_t) n);
}


//======================================================
// JSON strings: json_string() (R/cli_json.r).
//======================================================
void mi_out_json_string (const mi_out_t *out, const char *s) {

  if (!s) { mi_out(out, "null"); return; }
  mi_out(out, "\"");
  for (;;) {
    size_t n = 0;
    while ((unsigned char) s[n] >= 0x20 && s[n] != '"' && s[n] != '\\') n++;
    if (n) out->put(out->ctx, s, n);
    s += n;
    if (!*s) break;
    char        esc[8];
    const char *e = esc;
    switch (*s) {
      case '"':  e = "\\\""; break;
      case '\\': e = "\\\\"; break;
      case '\b': e = "\\b";  break;
      case '\t': e = "\\t";  break;
      case '\n': e = "\\n";  break;
      case '\f': e = "\\f";  break;
      case '\r': e = "\\r";  break;
      default: {
        static const char HEX[] = "0123456789abcdef";
        memcpy(esc, "\\u00", 4);
        esc[4] = HEX[(unsigned char) *s >> 4];
        esc[5] = HEX[*s & 15];
        esc[6] = '\0';
      }
    }
    mi_out(out, e);
    s++;
  }
  mi_out(out, "\"");
}


//======================================================
// The text of a file: cli_text() (R/cli_files.r).
//======================================================

// By the table of well-formed sequences in the Unicode Standard (3.9): no
// overlong form, no surrogate, nothing above U+10FFFF.
int mi_utf8_valid (const char *text, size_t n) {
  const unsigned char *s = (const unsigned char *) text;
  for (size_t i = 0; i < n; ) {
    unsigned char c = s[i];
    if (c < 0x80) { i++; continue; }
    size_t        more = c >= 0xC2 && c <= 0xDF ? 1 : (c & 0xF0) == 0xE0 ? 2 : c >= 0xF0 && c <= 0xF4 ? 3 : 0;
    unsigned char lo   = c == 0xE0 ? 0xA0 : c == 0xF0 ? 0x90 : 0x80;
    unsigned char hi   = c == 0xED ? 0x9F : c == 0xF4 ? 0x8F : 0xBF;
    if (!more || n - i <= more || s[i + 1] < lo || s[i + 1] > hi) return 0;
    for (size_t k = 2; k <= more; k++) if ((s[i + k] & 0xC0) != 0x80) return 0;
    i += more + 1;
  }
  return 1;
}

char *mi_text_check (char *bytes, size_t *n, const mi_source_t *src) {
  if (*n >= 3 && memcmp(bytes, "\xEF\xBB\xBF", 3) == 0) { bytes += 3; *n -= 3; }
  if (*n && memchr(bytes, 0, *n))
    mi_input_error(src->arg, NULL, "%s: the file \"%s\" is not a text file.", src->label, src->file);
  if (!mi_utf8_valid(bytes, *n))
    mi_input_error(src->arg, NULL, "%s: the file \"%s\" is not in UTF-8.", src->label, src->file);
  return bytes;
}
