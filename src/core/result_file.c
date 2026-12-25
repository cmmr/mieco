// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The nodes of result files (result_file.h).

#include "result_file.h"
#include "frame.h"   // mi_int_of()

// A vector of more doubles is written as base64, unless all are whole.
#define BASE64_ABOVE 1000

// No value of mieco's has nearly as many.
#define MAX_ATTRIBUTES 1000

static const char BASE64[] = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";


//======================================================
// Writing.
//======================================================
static void out_count (const mi_out_t *out, size_t n) {
  mi_out_number(out, (double) n);
}

static void out_int (const mi_out_t *out, int x) {
  if (x == MI_NA_INT) mi_out(out, "null"); else mi_out_number(out, x);
}

static void out_strings (const mi_out_t *out, const mi_node *x) {
  mi_out(out, "[");
  for (size_t k = 0; k < x->n; k++) {
    if (k) mi_out(out, ",");
    mi_out_json_string(out, x->v.s[k]);
  }
  mi_out(out, "]");
}

// ,"name":["...", ...]
static void out_member (const mi_out_t *out, const char *name, const mi_node *strings) {
  mi_out(out, ",\"");
  mi_out(out, name);
  mi_out(out, "\":");
  out_strings(out, strings);
}

static void out_base64 (const mi_out_t *out, const double *x, size_t n) {
  // Three doubles are 24 bytes, and 32 characters.
  char piece[32 * 128];
  mi_out(out, ",\"base64\":\"");
  for (size_t i = 0; i < n; ) {
    size_t len = 0;
    for (int g = 0; g < 128 && i < n; g++) {
      unsigned char b[26] = { 0 };
      size_t        m     = 0;
      for (; m < 24 && i < n; i++) {
        double   d = mi_is_na(x[i]) ? MI_NA_REAL : x[i];
        uint64_t u;
        memcpy(&u, &d, sizeof u);
        for (int k = 0; k < 8; k++) b[m++] = (unsigned char) (u >> (8 * k));
      }
      for (size_t k = 0; k < m; k += 3) {
        unsigned v = (unsigned) b[k] << 16 | (unsigned) b[k + 1] << 8 | b[k + 2];
        piece[len++] = BASE64[v >> 18];
        piece[len++] = BASE64[(v >> 12) & 63];
        piece[len++] = k + 1 < m ? BASE64[(v >> 6) & 63] : '=';
        piece[len++] = k + 2 < m ? BASE64[v & 63] : '=';
      }
    }
    out->put(out->ctx, piece, len);
  }
  mi_out(out, "\"");
}

// 1 for the integers 1, 2, ..., as a data frame's plain row numbers are.
static int counts_up (const mi_node *x) {
  if (x->type != MI_T_INTEGER) return 0;
  for (size_t k = 0; k < x->n; k++) if (x->v.i[k] != (int) (k + 1)) return 0;
  return 1;
}

void mi_out_node (const mi_out_t *out, const mi_node *x) {

  static const char *const TYPES[] = { "null", "logical", "integer", "double", "string", "list", "formula", "language" };
  if (x->type == MI_T_NULL) { mi_out(out, "{\"type\":\"null\"}"); return; }

  // The attributes with members of their own.
  const mi_node *own[6];
  static const char *const OWN[6] = { "class", "names", "row.names", "levels", "dim", "dimnames" };
  int text = x->type == MI_T_FORMULA || x->type == MI_T_LANGUAGE;
  for (int k = 0; k < 6; k++) own[k] = text && k ? NULL : mi_node_attr(x, OWN[k]);
  const mi_node *rows = own[2];
  if (rows    && rows->type   != MI_T_STRING && !counts_up(rows)) own[2] = NULL;
  if (own[3]  && own[3]->type != MI_T_STRING) own[3] = NULL;

  mi_out(out, "{\"type\":\"");
  mi_out(out, TYPES[x->type]);
  mi_out(out, "\"");
  if (own[0]) out_member(out, "class", own[0]);
  if (own[1]) out_member(out, "names", own[1]);
  if (own[2] && own[2]->type == MI_T_STRING) out_member(out, "row_names", own[2]);
  else if (own[2]) { mi_out(out, ",\"row_names\":"); out_count(out, own[2]->n); }
  if (own[3]) out_member(out, "levels", own[3]);
  if (own[4]) {
    mi_out(out, ",\"dim\":[");
    for (size_t k = 0; k < own[4]->n; k++) {
      if (k) mi_out(out, ",");
      if (own[4]->type == MI_T_DOUBLE) mi_out_number(out, own[4]->v.d[k]); else out_int(out, own[4]->v.i[k]);
    }
    mi_out(out, "]");
  }
  if (own[5]) {
    mi_out(out, ",\"dimnames\":[");
    for (size_t k = 0; k < own[5]->n; k++) {
      if (k) mi_out(out, ",");
      if (own[5]->v.list[k]->type == MI_T_STRING) out_strings(out, own[5]->v.list[k]); else mi_out(out, "null");
    }
    mi_out(out, "]");
    const mi_node *axes = mi_node_attr(own[5], "names");
    if (axes) out_member(out, "axes", axes);
  }

  if (text) {
    mi_out(out, ",\"text\":");
    mi_out_json_string(out, x->n ? x->v.s[0] : "");
  }
  else {
    int base64 = 0;
    if (x->type == MI_T_DOUBLE && x->n > BASE64_ABOVE)
      for (size_t k = 0; k < x->n && !base64; k++) base64 = !mi_isfinite(x->v.d[k]) || floor(x->v.d[k]) != x->v.d[k];
    if (base64) out_base64(out, x->v.d, x->n);
    else {
      mi_out(out, ",\"values\":[");
      for (size_t k = 0; k < x->n; k++) {
        if (k) mi_out(out, ",");
        switch (x->type) {
          case MI_T_LOGICAL: mi_out(out, x->v.i[k] == MI_NA_INT ? "null" : x->v.i[k] ? "true" : "false"); break;
          case MI_T_INTEGER: out_int(out, x->v.i[k]); break;
          case MI_T_STRING:  mi_out_json_string(out, x->v.s[k]); break;
          case MI_T_LIST:    mi_out_node(out, x->v.list[k]); break;
          default: {
            double d = x->v.d[k];
            if (mi_is_na(d)) { mi_out(out, "null"); break; }
            if (!mi_isfinite(d)) mi_out(out, "\"");
            mi_out_number(out, d);
            if (!mi_isfinite(d)) mi_out(out, "\"");
          }
        }
      }
      mi_out(out, "]");
    }
  }

  int more = 0;
  for (int a = 0; a < x->n_attr; a++) {
    int taken = 0;
    for (int k = 0; k < 6; k++) taken |= x->attr[a] == own[k];
    if (taken) continue;
    mi_out(out, more++ ? "," : ",\"attributes\":{");
    mi_out_json_string(out, x->attr_name[a]);
    mi_out(out, ":");
    mi_out_node(out, x->attr[a]);
  }
  mi_out(out, more ? "}}" : "}");
}


//======================================================
// Reading.
//======================================================
MI_NORET static void damaged (const char *why) {
  mi_input_error(NULL, NULL, "The result file is damaged: %s", why);
}

static const mi_json_t *array_of (const mi_json_t *x) {
  if (!x) return NULL;
  if (x->type != MI_J_ARRAY) damaged("a value has something else where an array should be.");
  return x;
}

static mi_node *strings_of (const mi_json_t *x) {
  mi_node *out = mi_node_new(NULL, MI_T_STRING, x->n);
  for (size_t k = 0; k < x->n; k++) {
    const mi_json_t *v = &x->v.item[k];
    if (v->type != MI_J_STRING && v->type != MI_J_NULL) damaged("a name or a text is something else.");
    out->v.s[k] = v->type == MI_J_STRING ? v->v.s : NULL;
  }
  return out;
}

static int int_of (const mi_json_t *v) {
  if (v->type == MI_J_NULL) return MI_NA_INT;
  if (v->type != MI_J_NUMBER || !(fabs(v->v.d) <= INT_MAX) || floor(v->v.d) != v->v.d) damaged("an integer is none.");
  return (int) v->v.d;
}

static mi_node *ints_of (const mi_json_t *x) {
  mi_node *out = mi_node_new(NULL, MI_T_INTEGER, x->n);
  for (size_t k = 0; k < x->n; k++) out->v.i[k] = int_of(&x->v.item[k]);
  return out;
}

static double double_of (const mi_json_t *v) {
  if (v->type == MI_J_NULL)   return MI_NA_REAL;
  if (v->type == MI_J_NUMBER) return v->v.d;
  if (v->type == MI_J_STRING) {
    if (strcmp(v->v.s, "NaN")  == 0) return NAN;
    if (strcmp(v->v.s, "Inf")  == 0) return INFINITY;
    if (strcmp(v->v.s, "-Inf") == 0) return -INFINITY;
  }
  damaged("a number is none.");
}

static mi_node *base64_of (const char *s) {
  size_t      len = strlen(s), pad = len && s[len - 1] == '=' ? (len > 1 && s[len - 2] == '=' ? 2 : 1) : 0;
  size_t      n   = len / 4 * 3 - pad;
  if (!len || len % 4 || n % 8) mi_input_error(NULL, NULL, "The result file has base64 text that does not hold doubles.");
  unsigned char key[256];
  memset(key, 255, sizeof key);
  for (int k = 0; k < 64; k++) key[(unsigned char) BASE64[k]] = (unsigned char) k;

  mi_node *out = mi_node_new(NULL, MI_T_DOUBLE, n / 8);
  uint64_t u   = 0;
  size_t   at  = 0;
  for (size_t k = 0; k < len; k += 4) {
    unsigned v = 0;
    for (size_t j = 0; j < 4; j++) {
      unsigned d = k + j >= len - pad ? 0 : key[(unsigned char) s[k + j]];
      if (d == 255) mi_input_error(NULL, NULL, "The result file has base64 text that does not hold doubles.");
      v = v << 6 | d;
    }
    for (int j = 0; j < 3 && at < n; j++, at++) {
      u |= (uint64_t) ((v >> (16 - 8 * j)) & 255) << (8 * (at % 8));
      if (at % 8 == 7) { memcpy(&out->v.d[at / 8], &u, sizeof u); u = 0; }
    }
  }
  return out;
}

mi_node *mi_json_node (const mi_json_t *x) {

  static const struct { const char *name; int type; } TYPES[] = {
    { "null", MI_T_NULL }, { "logical", MI_T_LOGICAL }, { "integer", MI_T_INTEGER }, { "double", MI_T_DOUBLE },
    { "string", MI_T_STRING }, { "list", MI_T_LIST }, { "formula", MI_T_FORMULA }, { "language", MI_T_LANGUAGE } };

  const mi_json_t *t = mi_json_get(x, "type");
  if (!t || t->type != MI_J_STRING) damaged("a value has no type.");
  int type = -1;
  for (size_t k = 0; k < sizeof(TYPES) / sizeof(TYPES[0]); k++) if (strcmp(TYPES[k].name, t->v.s) == 0) type = TYPES[k].type;
  if (type < 0) mi_input_error(NULL, NULL, "The result file is damaged: a value has the unknown type \"%.40s\".", t->v.s);
  if (type == MI_T_NULL) return mi_node_null(NULL);

  static const mi_json_t none = { MI_J_ARRAY, 0, 0, 0, { 0 }, NULL };
  const mi_json_t *values = array_of(mi_json_get(x, "values")), *base64 = mi_json_get(x, "base64");
  if (!values) values = &none;

  mi_node *out;
  switch (type) {
    case MI_T_FORMULA:
    case MI_T_LANGUAGE: {
      const mi_json_t *text = mi_json_get(x, "text");
      if (!text || text->type != MI_J_STRING) damaged("a formula can't be read.");
      out = mi_node_new(NULL, type, 1);
      out->v.s[0] = text->v.s;
      break;
    }
    case MI_T_LOGICAL:
      out = mi_node_new(NULL, type, values->n);
      for (size_t k = 0; k < values->n; k++) {
        int v = values->v.item[k].type;
        if (v != MI_J_NULL && v != MI_J_TRUE && v != MI_J_FALSE) damaged("a value that should be true or false is neither.");
        out->v.i[k] = v == MI_J_NULL ? MI_NA_INT : v == MI_J_TRUE;
      }
      break;
    case MI_T_INTEGER: out = ints_of(values);    break;
    case MI_T_STRING:  out = strings_of(values); break;
    case MI_T_DOUBLE:
      if (base64) {
        if (base64->type != MI_J_STRING) damaged("a number is none.");
        out = base64_of(base64->v.s);
        break;
      }
      out = mi_node_new(NULL, type, values->n);
      for (size_t k = 0; k < values->n; k++) out->v.d[k] = double_of(&values->v.item[k]);
      break;
    default:
      out = mi_node_new(NULL, MI_T_LIST, values->n);
      for (size_t k = 0; k < values->n; k++) out->v.list[k] = mi_json_node(&values->v.item[k]);
  }

  const mi_json_t *dim = array_of(mi_json_get(x, "dim")), *dn = array_of(mi_json_get(x, "dimnames"));
  if (dim) {
    mi_node *d    = ints_of(dim);
    double   size = 1;
    for (size_t k = 0; k < d->n; k++) { if (d->v.i[k] < 0) damaged("a table has no size."); size *= d->v.i[k]; }
    if (size != (double) out->n || !d->n) damaged("a table has the wrong number of values.");
    mi_node_set_attr(NULL, out, "dim", d);
    if (dn) {
      if (dn->n != d->n) damaged("a table's names don't fit its size.");
      mi_node *names = mi_node_new(NULL, MI_T_LIST, dn->n);
      for (size_t k = 0; k < dn->n; k++) {
        const mi_json_t *v = &dn->v.item[k];
        if (v->type == MI_J_NULL || (v->type == MI_J_ARRAY && !v->n)) continue;
        if (array_of(v)->n != (size_t) d->v.i[k]) damaged("a table's names don't fit its size.");
        names->v.list[k] = strings_of(v);
      }
      const mi_json_t *axes = array_of(mi_json_get(x, "axes"));
      if (axes) {
        if (axes->n != dn->n) damaged("a table's names don't fit its size.");
        mi_node_set_attr(NULL, names, "names", strings_of(axes));
      }
      mi_node_set_attr(NULL, out, "dimnames", names);
    }
  }
  const mi_json_t *names = array_of(mi_json_get(x, "names")), *levels = array_of(mi_json_get(x, "levels"));
  if (names) {
    if (names->n != out->n) damaged("the names and the values differ in number.");
    mi_node_set_attr(NULL, out, "names", strings_of(names));
  }
  if (levels) mi_node_set_attr(NULL, out, "levels", strings_of(levels));

  const mi_json_t *more = mi_json_get(x, "attributes");
  if (more) {
    if (more->type != MI_J_OBJECT) damaged("the attributes of a value are no object.");
    if (more->n > MAX_ATTRIBUTES)  damaged("a value has too many attributes.");
    for (size_t k = 0; k < more->n; k++) {
      // (Those with a member of their own are of the types that the core
      // takes them to be.)
      static const char *const OWN[] = { "class", "names", "dim", "dimnames" };
      for (int j = 0; j < 4; j++) if (strcmp(more->key[k], OWN[j]) == 0) damaged("an attribute is not where it should be.");
      mi_node_set_attr(NULL, out, more->key[k], mi_json_node(&more->v.item[k]));
    }
  }

  const mi_json_t *rows = mi_json_get(x, "row_names");
  if (rows && rows->type == MI_J_NUMBER) {
    int n = int_of(rows);
    if (n < 0 || (type == MI_T_LIST && out->n && out->v.list[0]->type != MI_T_LIST && !mi_node_attr(out->v.list[0], "dim") &&
                  out->v.list[0]->n != (size_t) n))
      damaged("a table has the wrong number of rows.");
    mi_node *r = mi_node_new(NULL, MI_T_INTEGER, (size_t) n);
    for (int k = 0; k < n; k++) r->v.i[k] = k + 1;
    mi_node_set_attr(NULL, out, "row.names", r);
  }
  else if (rows) mi_node_set_attr(NULL, out, "row.names", strings_of(array_of(rows)));

  const mi_json_t *cls = array_of(mi_json_get(x, "class"));
  if (cls) mi_node_set_attr(NULL, out, "class", strings_of(cls));
  return out;
}

// The record that a result carries (.mieco), of the types that the core
// reads in it.
static void check_mieco (const mi_node *info) {
  static const struct { const char *name; int type; } FIELDS[] = {
    { "fn", MI_T_STRING }, { "kind", MI_T_STRING }, { "title", MI_T_STRING }, { "plots", MI_T_STRING },
    { "norm", MI_T_STRING }, { "history", MI_T_LIST } };
  if (!info) return;
  if (info->type != MI_T_LIST) damaged("its record (.mieco) is no list.");
  for (size_t k = 0; k < sizeof(FIELDS) / sizeof(FIELDS[0]); k++) {
    const mi_node *x = mi_node_get(info, FIELDS[k].name);
    if (x && x->type != FIELDS[k].type) mi_input_error(NULL, NULL, "The result file is damaged: `%s` of its record (.mieco) is something else.", FIELDS[k].name);
  }
}

// A sparse table is as large as it says, however few values the file has: one
// without names for so many rows or columns is a file's fault, and not worth
// the memory.
#define MOST_UNNAMED 1000000

static void check_sparse (const mi_node *x) {
  const mi_node *dim = mi_node_get(x, "Dim"), *names = mi_node_get(x, "Dimnames");
  if (!names) names = mi_node_get(x, "dimnames");
  for (int k = 0; k < 2; k++) {
    int            size = dim ? mi_int_of(dim, (size_t) k) : mi_int_of(mi_node_get(x, k ? "ncol" : "nrow"), 0);
    const mi_node *own  = names && names->type == MI_T_LIST && names->n == 2 ? names->v.list[k] : NULL;
    if (size > MOST_UNNAMED && !(own && own->type == MI_T_STRING && own->n == (size_t) size)) damaged("a table's names don't fit its size.");
  }
}

mi_node *mi_result_read (const mi_json_t *doc, const mi_source_t *src, const mi_json_t **call) {
  const mi_json_t *version = mi_json_get(doc, "mieco_result"), *value = mi_json_get(doc, "value");
  if (!version || version->type == MI_J_NULL)
    mi_input_error(src->arg, NULL, "%s: the file \"%s\" is JSON, but not a result file of mieco.", src->label, src->file);
  if (version->type != MI_J_NUMBER || !(version->v.d <= MI_RESULT_VERSION)) {
    char v[MI_NUMBER_LEN] = "?";
    if (version->type == MI_J_NUMBER) mi_number_text(version->v.d, v);
    mi_input_error(
      src->arg, NULL, "%s: the result file \"%s\" has version %s of the format, which a later mieco wrote: this one reads version %d.",
      src->label, src->file, v, MI_RESULT_VERSION );
  }
  if (!value) damaged("it has no value.");
  *call = mi_json_get(doc, "call");
  if (*call && (*call)->type != MI_J_OBJECT) *call = NULL;
  mi_node *x = mi_json_node(value);
  check_mieco(mi_node_attr(x, ".mieco"));
  if (x->type == MI_T_LIST) check_sparse(x);
  return x;
}
