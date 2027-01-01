// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// JSON (json.h).

#include "json.h"
#include "formula.h"   // mi_text_t
#include "frame.h"     // mi_match_names()


//======================================================
// Values.
//======================================================
mi_json_t *mi_json_new (int type) {
  mi_json_t *x = (mi_json_t *) mi_alloc(1, sizeof(mi_json_t));
  memset(x, 0, sizeof(*x));
  x->type = type;
  return x;
}

mi_json_t *mi_json_str (const char *s) {
  mi_json_t *x = mi_json_new(s ? MI_J_STRING : MI_J_NULL);
  x->v.s = s;
  return x;
}

mi_json_t *mi_json_num (double d) {
  mi_json_t *x = mi_json_new(MI_J_NUMBER);
  x->v.d = d;
  return x;
}

mi_json_t *mi_json_lgl (int value) {
  return mi_json_new(value ? MI_J_TRUE : MI_J_FALSE);
}

static void grow (mi_json_t *x) {
  if (x->n < x->cap) return;
  size_t     cap  = x->cap ? 2 * x->cap : 4;
  mi_json_t *item = (mi_json_t *) mi_alloc(cap, sizeof(mi_json_t));
  if (x->n) memcpy(item, x->v.item, x->n * sizeof(mi_json_t));
  x->v.item = item;
  if (x->type == MI_J_OBJECT) {
    const char **key = (const char **) mi_alloc(cap, sizeof(const char *));
    if (x->n) memcpy(key, x->key, x->n * sizeof(const char *));
    x->key = key;
  }
  x->cap = cap;
}

static size_t place_of (const mi_json_t *x, const char *key) {
  size_t k = 0;
  while (k < x->n && strcmp(x->key[k], key) != 0) k++;
  return k;
}

mi_json_t *mi_json_get (const mi_json_t *x, const char *key) {
  if (!x || x->type != MI_J_OBJECT) return NULL;
  size_t k = place_of(x, key);
  return k < x->n ? &x->v.item[k] : NULL;
}

void mi_json_set (mi_json_t *x, const char *key, const mi_json_t *value) {
  size_t    k = place_of(x, key);
  mi_json_t v = *value;
  if (k == x->n) { grow(x); x->key[x->n++] = key; }
  x->v.item[k] = v;
}

void mi_json_drop (mi_json_t *x, const char *key) {
  size_t k = place_of(x, key);
  if (k == x->n) return;
  for (; k + 1 < x->n; k++) { x->key[k] = x->key[k + 1]; x->v.item[k] = x->v.item[k + 1]; }
  x->n--;
}

void mi_json_add (mi_json_t *x, const mi_json_t *value) {
  mi_json_t v = *value;
  grow(x);
  x->v.item[x->n++] = v;
}

void mi_json_as_r (mi_json_t *x) {
  if (x->type != MI_J_ARRAY && x->type != MI_J_OBJECT) return;
  if (x->type == MI_J_ARRAY && x->n) {
    // A vector: all strings, all numbers, or all true and false; or null.
    int kind = MI_J_NULL, vector = 1;
    for (size_t k = 0; k < x->n && vector; k++) {
      int t = x->v.item[k].type;
      if (t == MI_J_TRUE) t = MI_J_FALSE;
      if (t == MI_J_NULL) continue;
      if (t >= MI_J_ARRAY || (kind != MI_J_NULL && t != kind)) vector = 0;
      kind = t;
    }
    if (vector && x->n == 1) { mi_json_t one = x->v.item[0]; *x = one; return; }
    x->list = !vector;
  }
  for (size_t k = 0; k < x->n; k++) mi_json_as_r(&x->v.item[k]);
}


//======================================================
// Reading.
//======================================================

// How deep values may be in one another: far more than a history of
// histories, and little of a thread's stack.
#define MAX_DEPTH 1000

typedef struct {
  char       *at, *end;
  const char *what;
} reader_t;

MI_NORET static void bad (const reader_t *r, const char *why) {
  mi_input_error(NULL, NULL, "%s is not valid JSON: %s", r->what, why);
}

// "unexpected <the token at `r->at`><after>"
MI_NORET static void unexpected (const reader_t *r, const char *after) {
  if (r->at == r->end) bad(r, "it ends too soon.");
  size_t n = 0, max = (size_t) (r->end - r->at);
  if (*r->at != '"') { while (n < max && !strchr(" \t\r\n{}[]:,\"", r->at[n])) n++; if (!n) n = 1; }
  else               { n = 1; while (n < max && n < 200 && r->at[n] != '"' && r->at[n] != '\n') n++; if (n < max && r->at[n] == '"') n++; }
  int cut = n > 30;
  if (cut) { n = 30; while (((unsigned char) r->at[n] & 0xC0) == 0x80) n--; }
  mi_input_error(NULL, NULL, "%s is not valid JSON: unexpected %.*s%s%s.", r->what, (int) n, r->at, cut ? "..." : "", after);
}

static void skip_space (reader_t *r) {
  while (r->at < r->end && (*r->at == ' ' || *r->at == '\t' || *r->at == '\r' || *r->at == '\n')) r->at++;
}

static int hex4 (const char *s, unsigned *out) {
  unsigned u = 0;
  for (int k = 0; k < 4; k++) {
    char c = s[k];
    int  d = c >= '0' && c <= '9' ? c - '0' : c >= 'a' && c <= 'f' ? c - 'a' + 10 : c >= 'A' && c <= 'F' ? c - 'A' + 10 : -1;
    if (d < 0) return 0;   // (The NUL at the end of the text among them.)
    u = 16 * u + (unsigned) d;
  }
  *out = u;
  return 1;
}

// The string whose opening quote is at r->at, decoded where it lies: no
// escape is shorter than what it stands for.
static const char *read_string (reader_t *r) {
  char *in = r->at + 1, *out = in, *beg = in;
  for (;;) {
    if (in >= r->end || (unsigned char) *in < 0x20) unexpected(r, "");
    if (*in == '"') break;
    if (*in != '\\') { *out++ = *in++; continue; }
    in++;
    unsigned u, lo;
    switch (*in) {
      case '"': case '\\': case '/': *out++ = *in++; break;
      case 'b': *out++ = '\b'; in++; break;
      case 'f': *out++ = '\f'; in++; break;
      case 'n': *out++ = '\n'; in++; break;
      case 'r': *out++ = '\r'; in++; break;
      case 't': *out++ = '\t'; in++; break;
      case 'u':
        if (!hex4(in + 1, &u)) bad(r, "a string has an escape that JSON has not.");
        in += 5;
        if (u >= 0xD800 && u <= 0xDBFF) {
          if (in[0] != '\\' || in[1] != 'u' || !hex4(in + 2, &lo) || lo < 0xDC00 || lo > 0xDFFF)
            bad(r, "a string has a \\u escape that is no character.");
          in += 6;
          u   = 0x10000 + ((u - 0xD800) << 10) + (lo - 0xDC00);
        }
        else if (u == 0 || (u >= 0xDC00 && u <= 0xDFFF)) bad(r, "a string has a \\u escape that is no character.");
        if      (u < 0x80)    { *out++ = (char) u; }
        else if (u < 0x800)   { *out++ = (char) (0xC0 | (u >> 6));  *out++ = (char) (0x80 | (u & 63)); }
        else if (u < 0x10000) { *out++ = (char) (0xE0 | (u >> 12)); *out++ = (char) (0x80 | ((u >> 6) & 63));  *out++ = (char) (0x80 | (u & 63)); }
        else                  { *out++ = (char) (0xF0 | (u >> 18)); *out++ = (char) (0x80 | ((u >> 12) & 63)); *out++ = (char) (0x80 | ((u >> 6) & 63)); *out++ = (char) (0x80 | (u & 63)); }
        break;
      default: bad(r, "a string has an escape that JSON has not.");
    }
  }
  r->at = in + 1;
  *out  = '\0';   // At the closing quote, or before it.
  return beg;
}

static int digits (const char **s) {
  const char *from = *s;
  while (**s >= '0' && **s <= '9') (*s)++;
  return *s > from;
}

// The end of the number that begins at `s`, or NULL if none does.
static const char *number_end (const char *s) {
  if (*s == '-') s++;
  if (*s == '0') s++; else if (!digits(&s)) return NULL;
  if (*s == '.') { s++; if (!digits(&s)) return NULL; }
  if (*s == 'e' || *s == 'E') {
    s++;
    if (*s == '+' || *s == '-') s++;
    if (!digits(&s)) return NULL;
  }
  return s;
}

// What may follow a word or a number.
static int ends_token (const reader_t *r, const char *at) {
  return at == r->end || strchr(" \t\r\n{}[]:,\"", *at) != NULL;
}

static int is_word (const reader_t *r, const char *word) {
  size_t n = strlen(word);
  return (size_t) (r->end - r->at) >= n && memcmp(r->at, word, n) == 0 && ends_token(r, r->at + n);
}

static void read_value (reader_t *r, mi_json_t *x, int depth) {

  memset(x, 0, sizeof(*x));
  if (depth > MAX_DEPTH) bad(r, "its values are too deep in one another.");
  skip_space(r);
  if (r->at == r->end) bad(r, "it ends too soon.");
  char c = *r->at;

  if (c == '"') { x->type = MI_J_STRING; x->v.s = read_string(r); return; }

  if (c == '[' || c == '{') {
    char close = c == '[' ? ']' : '}';
    x->type = c == '[' ? MI_J_ARRAY : MI_J_OBJECT;
    r->at++;
    skip_space(r);
    if (r->at < r->end && *r->at == close) { r->at++; return; }
    for (;;) {
      const char *key = NULL;
      if (x->type == MI_J_OBJECT) {
        skip_space(r);
        if (r->at == r->end || *r->at != '"') unexpected(r, " where a name should be");
        key = read_string(r);
        skip_space(r);
        if (r->at == r->end || *r->at != ':') bad(r, "a name in an object has no value.");
        r->at++;
      }
      mi_json_t item;
      read_value(r, &item, depth + 1);
      grow(x);
      if (key) x->key[x->n] = key;
      x->v.item[x->n++] = item;
      skip_space(r);
      if (r->at < r->end && *r->at == close) { r->at++; break; }
      if (r->at == r->end || *r->at != ',') unexpected(r, c == '[' ? " in an array" : " in an object");
      r->at++;
    }
    if (x->type == MI_J_OBJECT) {
      if (x->n > INT_MAX) bad(r, "an object has too many names."); // # nocov
      int *at;
      mi_match_names(x->key, (int) x->n, x->key, (int) x->n, &at);
      for (size_t k = 0; k < x->n; k++)
        if (at[k] != (int) k)
          mi_input_error(NULL, NULL, "%s is not valid JSON: the name %.40s is used twice in an object.", r->what, x->key[k]);
    }
    return;
  }

  if (is_word(r, "null"))  { x->type = MI_J_NULL;  r->at += 4; return; }
  if (is_word(r, "true"))  { x->type = MI_J_TRUE;  r->at += 4; return; }
  if (is_word(r, "false")) { x->type = MI_J_FALSE; r->at += 5; return; }

  const char *end = number_end(r->at);
  if (!end || !ends_token(r, end)) unexpected(r, "");
  x->type = MI_J_NUMBER;
  x->v.d  = strtod(r->at, NULL);
  r->at   = (char *) end;
}

mi_json_t *mi_json_parse (char *text, size_t n, const char *what) {
  reader_t r = { text, text + n, what };
  skip_space(&r);
  if (r.at == r.end) bad(&r, "it is empty.");
  mi_json_t *x = mi_json_new(MI_J_NULL);
  read_value(&r, x, 0);
  skip_space(&r);
  if (r.at < r.end) unexpected(&r, " after its end");
  return x;
}


//======================================================
// Writing.
//======================================================
static void new_line (const mi_out_t *out, int level) {
  mi_out(out, "\n");
  for (int k = 0; k < level; k++) mi_out(out, "  ");
}

static void write_value (const mi_out_t *out, const mi_json_t *x, int indent, int level) {
  switch (x->type) {
    case MI_J_NULL:   mi_out(out, "null");  return;
    case MI_J_TRUE:   mi_out(out, "true");  return;
    case MI_J_FALSE:  mi_out(out, "false"); return;
    case MI_J_STRING: mi_out_json_string(out, x->v.s); return;
    case MI_J_NUMBER:
      // (The numbers that JSON lacks are strings.)
      if (mi_is_na(x->v.d)) { mi_out(out, "null"); return; }
      if (!mi_isfinite(x->v.d)) mi_out(out, "\"");
      mi_out_number(out, x->v.d);
      if (!mi_isfinite(x->v.d)) mi_out(out, "\"");
      return;
  }
  int object = x->type == MI_J_OBJECT, lines = indent && x->n && (object || x->list);
  mi_out(out, object ? "{" : "[");
  for (size_t k = 0; k < x->n; k++) {
    if (k) mi_out(out, indent && !lines ? ", " : ",");
    if (lines) new_line(out, level + 1);
    if (object) { mi_out_json_string(out, x->key[k]); mi_out(out, indent ? ": " : ":"); }
    write_value(out, &x->v.item[k], indent, level + 1);
  }
  if (lines) new_line(out, level);
  mi_out(out, object ? "}" : "]");
}

void mi_out_json (const mi_out_t *out, const mi_json_t *x, int indent) {
  write_value(out, x, indent, 0);
}

static void add_text (void *ctx, const char *s, size_t n) { mi_text_add((mi_text_t *) ctx, s, n); }

const char *mi_json_text (const mi_json_t *x) {
  mi_text_t t   = { NULL, 0, 0 };
  mi_out_t  out = { add_text, &t };
  mi_out_json(&out, x, 0);
  return mi_text_end(&t);
}


//======================================================
// Nodes: json_text() of R's lists and vectors.
//======================================================
static void out_scalar (const mi_out_t *out, const mi_node *x, size_t k) {
  double d;
  switch (x->type) {
    case MI_T_LOGICAL: mi_out(out, x->v.i[k] == MI_NODE_NA_INT ? "null" : x->v.i[k] ? "true" : "false"); return;
    case MI_T_INTEGER: if (x->v.i[k] == MI_NODE_NA_INT) mi_out(out, "null"); else mi_out_number(out, x->v.i[k]); return;
    case MI_T_DOUBLE:
      d = x->v.d[k];
      if (mi_isfinite(d)) mi_out_number(out, d);
      else if (mi_is_na(d)) mi_out(out, "null");
      else { mi_out(out, "\""); mi_out_number(out, d); mi_out(out, "\""); }
      return;
  }
  mi_out_json_string(out, x->v.s[k]);
}

static void out_node (const mi_out_t *out, const mi_node *x, int indent, int level) {
  if (!x || x->type == MI_T_NULL) { mi_out(out, "null"); return; }
  if (x->type != MI_T_LIST) {
    if (x->n == 1) { out_scalar(out, x, 0); return; }
    mi_out(out, "[");
    for (size_t k = 0; k < x->n; k++) { if (k) mi_out(out, indent ? ", " : ","); out_scalar(out, x, k); }
    mi_out(out, "]");
    return;
  }
  const mi_node *names = mi_node_attr(x, "names");
  mi_out(out, names ? "{" : "[");
  for (size_t k = 0; k < x->n; k++) {
    if (k) mi_out(out, ",");
    if (indent) { mi_out(out, "\n"); for (int l = 0; l <= level; l++) mi_out(out, "  "); }
    if (names) { mi_out_json_string(out, names->v.s[k]); mi_out(out, indent ? ": " : ":"); }
    out_node(out, x->v.list[k], indent, level + 1);
  }
  if (indent && x->n) { mi_out(out, "\n"); for (int l = 0; l < level; l++) mi_out(out, "  "); }
  mi_out(out, names ? "}" : "]");
}

void mi_out_json_node (const mi_out_t *out, const mi_node *x, int indent) { out_node(out, x, indent, 0); }
