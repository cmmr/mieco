// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// A moxi file as text (moxi_text.h).

#include "moxi_text.h"
#include "frame.h"   // mi_text()

typedef struct {
  const mi_out_t *out;
  moxi_file      *f;
  int             plain;
  const uint8_t  *mieco;    // Of each step, whether it is mieco's, or NULL.
} dump_t;

static void text_out (const dump_t *d, moxi_str s) {
  char *own = (char *) mi_alloc((size_t) s.len + 1, 1);
  if (s.len) memcpy(own, s.ptr, s.len);
  own[s.len] = '\0';
  mi_out_json_string(d->out, own);
}

static void ok (const dump_t *d, int rc) {
  if (rc == MOXI_E_NOMEM) mi_no_memory("Insufficient memory."); // # nocov
  if (rc != MOXI_OK) mi_error("moxi: %s.", moxi_errmsg(d->f)); // # nocov: the file was checked
}

static void axis_out (const dump_t *d, uint32_t axis) {
  moxi_axis a;
  ok(d, moxi_get_axis(d->f, axis, &a));
  text_out(d, a.name);
}

// A whole number in digits. (Not "%lld": Windows' old runtime has none.)
static void whole_out (const dump_t *d, int negative, uint64_t v) {
  char buf[24], *at = buf + sizeof buf;
  *--at = '\0';
  do { *--at = (char) ('0' + (int) (v % 10)); v /= 10; } while (v);
  if (negative) *--at = '-';
  mi_out(d->out, at);
}

// Element i of an array of numbers.
static void number_out (const dump_t *d, uint8_t type, const void *x, uint64_t i) {
  switch (type) {
    case MOXI_BOOL:    mi_out(d->out, MOXI_BIT((const uint8_t *) x, i) ? "true" : "false"); return;
    case MOXI_FLOAT32: mi_out_number(d->out, ((const float *)  x)[i]); return;
    case MOXI_FLOAT64: mi_out_number(d->out, ((const double *) x)[i]); return;
    case MOXI_UINT64:  whole_out(d, 0, ((const uint64_t *) x)[i]); return;
  }
  long long v = type == MOXI_INT8 ? ((const int8_t *) x)[i] : type == MOXI_INT16 ? ((const int16_t *) x)[i] : type == MOXI_INT32 ? ((const int32_t *) x)[i]
              : type == MOXI_INT64 ? ((const int64_t *) x)[i] : type == MOXI_UINT8 ? ((const uint8_t *) x)[i] : type == MOXI_UINT16 ? ((const uint16_t *) x)[i]
              : (long long) ((const uint32_t *) x)[i];
  whole_out(d, v < 0, v < 0 ? (uint64_t) 0 - (uint64_t) v : (uint64_t) v);
}

// The type of an array, and its values. `hide`, a column of a history: of mieco's steps, only
// whether there is a value.
static void array_out (const dump_t *d, uint32_t number, int hide) {
  static const char *const LOGICAL[] = { "", " enum", " date", " datetime", " ref" };
  moxi_array      a;
  moxi_array_info info;
  ok(d, moxi_get_array(d->f, number, &info));
  ok(d, moxi_read_array(d->f, number, &a));
  mi_out(d->out, mi_text("%s%s%s", moxi_type_name(a.type), a.logical <= MOXI_L_REF ? LOGICAL[a.logical] : " ?", a.flags & MOXI_ARRAY_ORDERED ? " ordered" : ""));
  if (a.logical == MOXI_L_REF) { mi_out(d->out, " to "); axis_out(d, a.logical_param); }
  mi_out(d->out, ":");
  const uint64_t *off = (const uint64_t *) a.data;
  for (uint64_t i = 0; i < a.length; i++) {
    int there = MOXI_IS_VALID(&a, i);
    mi_out(d->out, i ? "\t" : " ");
    if (!there) mi_out(d->out, "-");
    else if (hide && d->mieco && d->mieco[i]) mi_out(d->out, "(some)");
    else if (a.type == MOXI_STRING) { moxi_str s; ok(d, moxi_array_string(&a, i, &s)); text_out(d, s); }
    else if (a.type == MOXI_LIST) mi_out(d->out, mi_text("[%.0f]", (double) (off[i + 1] - off[i])));
    else number_out(d, a.type, a.data, i);
  }
  uint32_t child = a.child_array;
  moxi_free_array(d->f, &a);
  if (info.child_array == MOXI_NONE) return;
  mi_out(d->out, a.type == MOXI_LIST ? "\n  of " : "\n  levels ");
  array_out(d, child, 0);
}

static void line_out (const dump_t *d, const char *what, uint32_t number, int hide) {
  if (number == MOXI_NONE) return;
  mi_out(d->out, what);
  array_out(d, number, hide);
  mi_out(d->out, "\n");
}

static void attrs_out (const dump_t *d, uint8_t owner_type, uint32_t owner) {
  uint32_t first, count;
  moxi_attrs_of(d->f, owner_type, owner, &first, &count);
  for (uint32_t k = first; k < first + count; k++) {
    moxi_attr a;
    moxi_get_attr(d->f, k, &a);
    if (d->plain && owner_type == MOXI_OWNER_FILE && a.key.len == 12 && memcmp(a.key.ptr, "file_written", 12) == 0) continue;
    mi_out(d->out, " attribute ");
    text_out(d, a.key);
    mi_out(d->out, a.flags & MOXI_ATTR_SCALAR ? " one " : " ");
    array_out(d, a.array, 0);
    mi_out(d->out, "\n");
  }
}

static void fields_out (const dump_t *d, uint8_t owner_type, uint32_t owner, const char *what) {
  static const char *const HIDDEN[] = { "time", "environment", "duration" };
  uint32_t first, count;
  moxi_fields_of(d->f, owner_type, owner, &first, &count);
  for (uint32_t k = first; k < first + count; k++) {
    moxi_field c;
    int        hide = 0;
    moxi_get_field(d->f, k, &c);
    for (int j = 0; j < 3; j++) hide |= d->plain && owner_type == MOXI_OWNER_HISTORY && c.name.len == strlen(HIDDEN[j]) && memcmp(c.name.ptr, HIDDEN[j], c.name.len) == 0;
    mi_out(d->out, what);
    text_out(d, c.name);
    mi_out(d->out, " ");
    array_out(d, c.array, hide);
    mi_out(d->out, "\n");
    line_out(d, "  reasons ", c.reason_array, 0);
    attrs_out(d, MOXI_OWNER_FIELD, k);
  }
}

// The stored cells of a matrix, by rows.
static void matrix_out (const dump_t *d, uint32_t number) {
  moxi_matrix m;
  moxi_sparse x;
  moxi_get_matrix(d->f, number, &m);
  mi_out(d->out, "matrix ");
  text_out(d, m.name);
  mi_out(d->out, mi_text(" %s %.0f by %.0f%s%s%s, ", moxi_type_name(m.elem_type), (double) m.n_rows, (double) m.n_cols, m.flags & MOXI_MATRIX_SPARSE ? " sparse" : "",
                         m.flags & MOXI_MATRIX_IMPLICIT_MISSING ? " implicit_missing" : "", m.flags & MOXI_MATRIX_SYMMETRIC ? " symmetric" : ""));
  axis_out(d, m.row_axis);
  mi_out(d->out, " by ");
  axis_out(d, m.col_axis);
  mi_out(d->out, "\n");
  line_out(d, " row_map ", m.row_map, 0);
  line_out(d, " col_map ", m.col_map, 0);
  memset(&x, 0, sizeof x);
  ok(d, moxi_read_matrix_sparse(d->f, number, 0, MOXI_ALL, &x));
  for (uint64_t r = 0; r < x.n_rows; r++) {
    mi_out(d->out, " ");
    for (uint64_t k = x.offsets[r]; k < x.offsets[r + 1]; k++) {
      mi_out(d->out, mi_text("%s%u:", k > x.offsets[r] ? "\t" : "", (unsigned) x.indices[k]));
      if (x.validity && !MOXI_BIT(x.validity, k)) mi_out(d->out, "-");
      else number_out(d, x.type == MOXI_BOOL ? MOXI_UINT8 : x.type, x.values, k);
    }
    mi_out(d->out, "\n");
  }
  moxi_free_sparse(d->f, &x);
  fields_out(d, MOXI_OWNER_MATRIX_ROWS, number, " row_field ");
  fields_out(d, MOXI_OWNER_MATRIX_COLS, number, " col_field ");
  attrs_out(d, MOXI_OWNER_MATRIX, number);
}

// Which steps of the history are mieco's; NULL: it doesn't say.
static const uint8_t *steps_of (const dump_t *d) {
  moxi_field c;
  moxi_array a;
  uint32_t   tool = moxi_find_field(d->f, MOXI_OWNER_HISTORY, 0, "tool", 4);
  if (tool == MOXI_NONE) return NULL;
  moxi_get_field(d->f, tool, &c);
  ok(d, moxi_read_array(d->f, c.array, &a));
  uint8_t *own = (uint8_t *) mi_alloc((size_t) a.length + 1, 1);
  for (uint64_t i = 0; i < a.length; i++) {
    moxi_str s = { NULL, 0 };
    if (a.type == MOXI_STRING) ok(d, moxi_array_string(&a, i, &s));
    own[i] = s.ptr && s.len == 5 && memcmp(s.ptr, "mieco", 5) == 0;
  }
  moxi_free_array(d->f, &a);
  return own;
}

void mi_moxi_text_out (const mi_out_t *out, moxi_file *f, int plain) {
  dump_t    d = { out, f, plain, NULL };
  moxi_info info;
  moxi_get_info(f, &info);
  d.mieco = steps_of(&d);
  mi_out(out, "file\n");
  attrs_out(&d, MOXI_OWNER_FILE, 0);
  for (uint32_t k = 0; k < info.n_axes; k++) {
    moxi_axis a;
    moxi_get_axis(f, k, &a);
    mi_out(out, "axis ");
    text_out(&d, a.name);
    mi_out(out, a.is_feature ? " of features\n" : "\n");
    line_out(&d, " ids ", a.ids_array, 0);
    fields_out(&d, MOXI_OWNER_AXIS, k, " field ");
    attrs_out(&d, MOXI_OWNER_AXIS, k);
  }
  for (uint32_t k = 0; k < info.n_matrices; k++) matrix_out(&d, k);
  for (uint32_t k = 0; k < info.n_trees; k++) {
    moxi_tree t;
    moxi_get_tree(f, k, &t);
    mi_out(out, "tree ");
    text_out(&d, t.name);
    mi_out(out, " of ");
    axis_out(&d, t.axis);
    mi_out(out, mi_text(", flags %u\n", (unsigned) t.flags));
    line_out(&d, " parents ",  t.parent_array,  0);
    line_out(&d, " lengths ",  t.length_array,  0);
    line_out(&d, " labels ",   t.label_array,   0);
    line_out(&d, " supports ", t.support_array, 0);
    attrs_out(&d, MOXI_OWNER_TREE, k);
  }
  for (uint32_t k = 0; k < info.n_hierarchies; k++) {
    moxi_hierarchy h;
    moxi_get_hierarchy(f, k, &h);
    mi_out(out, "classification ");
    text_out(&d, h.name);
    mi_out(out, " of ");
    axis_out(&d, h.axis);
    mi_out(out, "\n");
    for (uint32_t j = 0; j < h.n_levels; j++) {
      moxi_level l;
      moxi_field c;
      moxi_get_level(f, h.first_level + j, &l);
      moxi_get_field(f, l.field, &c);
      mi_out(out, " level ");
      text_out(&d, c.name);
      if (l.confidence_field != MOXI_NONE) { moxi_get_field(f, l.confidence_field, &c); mi_out(out, ", its confidence "); text_out(&d, c.name); }
      mi_out(out, "\n");
    }
    attrs_out(&d, MOXI_OWNER_HIERARCHY, k);
  }
  mi_out(out, "history\n");
  fields_out(&d, MOXI_OWNER_HISTORY, 0, " ");
}
