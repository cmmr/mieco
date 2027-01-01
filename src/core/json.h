// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// JSON (RFC 8259) as a tree of values: a strict reader, and a writer of the
// same text that mieco's R code gives (json_parse(), json_text(),
// R/cli_json.r, from which this was ported). Values are the call's own
// memory (mi_alloc()).

#ifndef MIECO_JSON_H
#define MIECO_JSON_H

#include "text_out.h"
#include "mieco_api.h"

enum { MI_J_NULL, MI_J_FALSE, MI_J_TRUE, MI_J_NUMBER, MI_J_STRING, MI_J_ARRAY, MI_J_OBJECT };

typedef struct mi_json mi_json_t;

struct mi_json {
  int     type;
  int     list;   // Of an array: 1 for one that R has as a list, not as a
                  // vector (mi_json_as_r()); written an element a line.
  size_t  n, cap; // Of an array and an object.
  union {
    double       d;
    const char  *s;
    mi_json_t   *item;
  } v;
  const char **key;   // Of an object.
};

// The value that `text` holds, `n` bytes that end with a further NUL. The
// text is written over, and the strings are in it. An input error, without
// an argument, begins with `what` ("--dm: the file \"x.json\"").
mi_json_t *mi_json_parse(char *text, size_t n, const char *what);

// The value as mieco's R code keeps one that it reads: an array of one
// string, number, or true or false is that value alone. A call record that
// is read and written again has them so.
void mi_json_as_r(mi_json_t *x);

// Making and changing values. mi_json_set() puts `value` under `key`, in the
// place of the one that is there or last; mi_json_drop() takes it out.
mi_json_t *mi_json_new(int type);
mi_json_t *mi_json_str(const char *s);   // `s` itself, not a copy
mi_json_t *mi_json_num(double d);
mi_json_t *mi_json_lgl(int value);
mi_json_t *mi_json_get(const mi_json_t *object, const char *key);   // NULL: none
void       mi_json_set(mi_json_t *object, const char *key, const mi_json_t *value);
void       mi_json_drop(mi_json_t *object, const char *key);
void       mi_json_add(mi_json_t *array, const mi_json_t *value);

// As text; with `indent`, a member a line and arrays of values on one line.
void mi_out_json(const mi_out_t *out, const mi_json_t *x, int indent);
const char *mi_json_text(const mi_json_t *x);   // On one line.

// A node as JSON: a list with names is an object, another an array; a vector is an
// array, or a value when it is of one; a missing value null, and an infinite one "Inf".
void mi_out_json_node(const mi_out_t *out, const mi_node *x, int indent);

#endif
