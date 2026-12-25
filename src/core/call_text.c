// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The readers and writers of files (text_table.h, json.h, result_file.h) by
// name, for every binding: text goes in and comes out as a string, so that a
// binding opens and closes its files itself. Their names begin with a dot, as
// those of the tests' functions do: they are no functions of mieco's.
// (The command-line program calls the readers themselves.)

#include "call.h"
#include "result_file.h"
#include "text_table.h"


//======================================================
// Arguments and text.
//======================================================
static const mi_source_t SRC = { "text", "`text`", "text" };

static const char *string_arg (const mi_node *args, const char *name, const char *other) {
  const mi_node *x = mi_node_get(args, name);
  if (!x || x->type == MI_T_NULL) return other;
  if (x->type != MI_T_STRING || x->n != 1 || !x->v.s[0]) mi_input_error(name, NULL, "`%s` must be a string.", name);
  return x->v.s[0];
}

static int flag_arg (const mi_node *args, const char *name) {
  const mi_node *x = mi_node_get(args, name);
  return x && x->type == MI_T_LOGICAL && x->n == 1 && x->v.i[0] == 1;
}

// A copy of the argument `text`, which the readers write over.
static char *text_arg (const mi_node *args, size_t *n) {
  const char *s = string_arg(args, "text", NULL);
  if (!s) mi_input_error("text", NULL, "`text` must be a string.");
  *n = strlen(s);
  char *out = (char *) mi_alloc(*n + 1, 1);
  memcpy(out, s, *n + 1);
  return mi_text_check(out, n, &SRC);
}

// Text that is written, in memory.
typedef struct { char *s; size_t n, cap; } buffer_t;

static void put (void *ctx, const char *s, size_t n) {
  buffer_t *b = (buffer_t *) ctx;
  if (b->cap - b->n <= n) {
    size_t cap = 2 * (b->n + n) + 256;
    char  *t   = (char *) mi_alloc(cap, 1);
    if (b->n) memcpy(t, b->s, b->n);
    b->s   = t;
    b->cap = cap;
  }
  memcpy(b->s + b->n, s, n);
  b->n      += n;
  b->s[b->n] = '\0';
}

static const mi_node *value_arg (const mi_node *args) {
  const mi_node *x = mi_node_get(args, "x");
  if (!x) mi_input_error("x", NULL, "`x` is missing.");
  return x;
}


//======================================================
// .read_table(text, as = "matrix" or "dist", part, turn)
// .read_tree(text, underscores)
// .read_result(text): list(value, call), the second text
// .read_json(text, indent): the same value, written again
// .write_table(x, square), .write_node(x)
//======================================================
static mi_node *run_read_table (const mi_node *args) {
  size_t           n;
  char            *text = text_arg(args, &n);
  mi_text_table_t *t    = mi_table_text_read(text, n, &SRC);
  return mi_result_node(strcmp(string_arg(args, "as", "matrix"), "dist") == 0
    ? mi_table_text_dist(t, string_arg(args, "part", NULL), &SRC)
    : mi_table_text_matrix(t, flag_arg(args, "turn"), &SRC) );
}

static mi_node *run_read_tree (const mi_node *args) {
  size_t n;
  char  *text = text_arg(args, &n);
  return mi_result_node(mi_tree_text_read(text, n, flag_arg(args, "underscores"), &SRC));
}

static mi_node *json_node (const mi_json_t *x, int indent) {
  buffer_t b   = { NULL, 0, 0 };
  mi_out_t out = { put, &b };
  mi_out_json(&out, x, indent);
  return mi_node_string(mi_result_pool(), b.s);
}

static mi_node *run_read_json (const mi_node *args) {
  size_t     n;
  char      *text = text_arg(args, &n);
  mi_json_t *x    = mi_json_parse(text, n, "`text`");
  mi_json_as_r(x);
  return json_node(x, flag_arg(args, "indent"));
}

static mi_node *run_read_result (const mi_node *args) {
  size_t           n;
  char            *text = text_arg(args, &n);
  const mi_json_t *call;
  mi_node *x   = mi_result_read(mi_json_parse(text, n, "`text`"), &SRC, &call);
  mi_node *res = mi_node_new(mi_result_pool(), MI_T_LIST, 2);
  mi_node_set(mi_result_pool(), res, 0, "value", mi_result_node(x));
  mi_node_set(mi_result_pool(), res, 1, "call",  call ? json_node(call, 0) : mi_node_null(mi_result_pool()));
  return res;
}

static mi_node *run_write_table (const mi_node *args) {
  buffer_t b   = { NULL, 0, 0 };
  mi_out_t out = { put, &b };
  if (!mi_out_result_table(&out, value_arg(args), flag_arg(args, "square")))
    mi_not_native("x", "The core has no table for this kind of result.");
  return mi_node_string(mi_result_pool(), b.s);
}

static mi_node *run_write_node (const mi_node *args) {
  buffer_t b   = { NULL, 0, 0 };
  mi_out_t out = { put, &b };
  mi_out_node(&out, value_arg(args));
  return mi_node_string(mi_result_pool(), b.s);
}

const mi_fn_t FNS_TEXT[] = {
  { ".read_table",  run_read_table,  NULL },
  { ".read_tree",   run_read_tree,   NULL },
  { ".read_json",   run_read_json,   NULL },
  { ".read_result", run_read_result, NULL },
  { ".write_table", run_write_table, NULL },
  { ".write_node",  run_write_node,  NULL },
  { NULL, NULL, NULL }
};
