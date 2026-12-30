// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Results as moxi files (moxi_result.h).
//
// The namespace holds the nodes of the result, each before its elements and then
// its attributes, as columns:
//
//   mieco:node_type        what each is
//   mieco:node_length      its number of values
//   mieco:node_attributes  its number of attributes
//   mieco:node_name        of an attribute, its name; else missing
//   mieco:node_from        where its values are in the file, when that is among the
//                          file's own objects: a word and names, with tabs between;
//                          else missing: they are the next of
//   mieco:numbers, mieco:integers, mieco:texts
//                          the values of all others, one after another
//
// The words are `matrix` (the cells, column by column), `distances` (the lower
// triangle, column by column), `rows` and `columns` (names of those of a matrix),
// `entries` (names of those of an axis) and `field` (of an axis: the axis, the field).

#include "moxi_result.h"
#include "call.h"
#include "frame_data.h"

#define KEY(name) "mieco:" name
#define MOST_DEEP 200


//======================================================
// What there is in a dataset, by name.
//======================================================
static const char *copy_of (moxi_str s) {
  char *out = (char *) mi_alloc((size_t) s.len + 1, 1);
  if (s.len) memcpy(out, s.ptr, s.len);
  out[s.len] = '\0';
  return out;
}

// What reading an array or a matrix returned: a lack of memory ends the call here, and is
// no fault of the file's.
static int read_rc (int rc) {
  if (rc == MOXI_E_NOMEM) mi_no_memory("Insufficient memory."); // # nocov
  return rc;
}

// The text of an array, a node.
static mi_node *texts_of (moxi_file *f, uint32_t number) {
  moxi_array a;
  if (read_rc(moxi_read_array(f, number, &a)) != MOXI_OK) return NULL;
  if (a.type != MOXI_STRING || a.length > INT_MAX) { moxi_free_array(f, &a); return NULL; }
  mi_node *x = mi_node_new(NULL, MI_T_STRING, (size_t) a.length);
  for (uint64_t k = 0; k < a.length; k++) {
    moxi_str s;
    if (moxi_array_string(&a, k, &s) == MOXI_OK && s.ptr) x->v.s[k] = copy_of(s);
  }
  moxi_free_array(f, &a);
  return x;
}

static mi_node *entries_of (moxi_file *f, uint32_t axis) {
  moxi_axis a;
  return moxi_get_axis(f, axis, &a) == MOXI_OK ? texts_of(f, a.ids_array) : NULL;
}

// The values of the attribute `key` of an owner, or MOXI_NONE.
static uint32_t attr_array (const moxi_file *f, uint8_t owner_type, uint32_t owner, const char *key) {
  moxi_attr a;
  return moxi_get_attr(f, moxi_find_attr(f, owner_type, owner, key, strlen(key)), &a) == MOXI_OK ? a.array : MOXI_NONE;
}

static const char *file_text (moxi_file *f, const char *key) {
  uint32_t array = attr_array(f, MOXI_OWNER_FILE, 0, key);
  mi_node *x     = array == MOXI_NONE ? NULL : texts_of(f, array);
  return x && x->n == 1 ? x->v.s[0] : NULL;
}

int         mi_result_in     (const moxi_file *f) { return attr_array(f, MOXI_OWNER_FILE, 0, KEY("result")) != MOXI_NONE; }
const char *mi_result_call   (moxi_file *f)       { return file_text(f, KEY("call")); }
const char *mi_result_object (moxi_file *f)       { return file_text(f, KEY("object")); }

const char *mi_result_used (moxi_file *f, const char *matrix, int taken) {
  uint32_t    no;
  moxi_matrix m;
  if (taken) return mi_result_object(f);
  if (matrix) return matrix;
  return moxi_default_matrix(f, &no) == MOXI_OK && moxi_get_matrix(f, no, &m) == MOXI_OK ? copy_of(m.name) : NULL;
}

// Whether matrix k has samples on one side and features on the other.
static int is_counts (moxi_file *f, uint32_t k, moxi_matrix *m) {
  moxi_axis r, c;
  if (moxi_get_matrix(f, k, m) != MOXI_OK || moxi_get_axis(f, m->row_axis, &r) != MOXI_OK || moxi_get_axis(f, m->col_axis, &c) != MOXI_OK) return 0; // # nocov
  return (r.role == MOXI_ROLE_SAMPLE && c.role == MOXI_ROLE_FEATURE) || (r.role == MOXI_ROLE_FEATURE && c.role == MOXI_ROLE_SAMPLE);
}

int mi_result_alone (moxi_file *f) {
  const char *own = mi_result_object(f);
  moxi_info   info;
  moxi_get_info(f, &info);
  for (uint32_t k = 0; k < info.n_matrices; k++) {
    moxi_matrix m;
    if (is_counts(f, k, &m) && !(own && strcmp(own, copy_of(m.name)) == 0)) return 0;
  }
  return 1;
}

int mi_result_is (const mi_node *x, const char *kinds) {
  const mi_node *kind = mi_node_get(mi_node_attr(x, ".mieco"), "kind");
  for (size_t k = 0; kind && kind->type == MI_T_STRING && k < kind->n; k++) {
    size_t n = kind->v.s[k] ? strlen(kind->v.s[k]) : 0;
    for (const char *w = kinds; n && *w; w += *w == ' ') {
      size_t m = strcspn(w, " ");
      if (m == n && strncmp(w, kind->v.s[k], n) == 0) return 1;
      w += m;
    }
  }
  return 0;
}


//======================================================
// Writing: the objects.
//======================================================

// Where the values of a node are in the file.
typedef struct { const mi_node *x; const char *from; } place_t;

typedef struct {
  moxi_file   *s;          // The study: what is in it is numbered as in `w`.
  moxi_writer *w;
  int          n_axes;     // Of `w`: their names and entries.
  const char  *axis_name[64];
  mi_node     *entries[64];
  int          is_free[64];   // Of role "other", such as those that this result made,
  int          is_feature[64], is_subject[64];
  const char  *key[MI_N_KEYS];   // The file's keys: names of columns, which are bound by
                             // them in the tables of results, too; or NULL.
  mi_names_t   matrices, fields;   // Names taken: of matrices, and of fields of the samples.
  place_t     *place;
  int          n_places, cap;
  const char  *object;     // mi_result_object()'s
  const char **source;     // What the result was computed from: names of matrices.
  int          n_source;
} put_t;

static void set_place (put_t *p, const mi_node *x, const char *from) {
  if (p->n_places == p->cap) {
    int      cap  = 2 * p->cap + 16;
    place_t *more = (place_t *) mi_alloc((size_t) cap, sizeof(place_t));
    if (p->n_places) memcpy(more, p->place, (size_t) p->n_places * sizeof(place_t));
    p->place = more;
    p->cap   = cap;
  }
  p->place[p->n_places].x      = x;
  p->place[p->n_places++].from = from;
}

// `name`, or with _2, _3, ... when that is taken. Taken from now on.
static const char *own_name (mi_names_t *taken, const char *name) {
  const char *own = name;
  for (int k = 2; mi_names_find(taken, own) >= 0; k++) own = mi_text("%s_%d", name, k);
  mi_names_add(taken, own);
  return own;
}

static int has_tab (const char *s) { return strchr(s, '\t') != NULL; }

// 1 for text that can name the entries of an axis: there, and unlike each other.
static int can_name (const mi_node *x) {
  if (!x || x->type != MI_T_STRING || x->n > INT_MAX) return 0;
  for (size_t k = 0; k < x->n; k++) if (!x->v.s[k] || !*x->v.s[k]) return 0;
  int *first;
  mi_match_names(x->v.s, (int) x->n, x->v.s, (int) x->n, &first);
  for (size_t k = 0; k < x->n; k++) if (first[k] != (int) k) return 0;
  return 1;
}

static mi_node *numbered (int n) {
  mi_node *x = mi_node_new(NULL, MI_T_STRING, (size_t) n);
  for (int k = 0; k < n; k++) x->v.s[k] = mi_text("%d", k + 1);
  return x;
}

static void describe (put_t *p, uint8_t type, uint32_t owner, const char *method, const char *title) {
  if (title && *title && type != MOXI_OWNER_FIELD) mi_moxi_text(p->w, type, owner, "description", title);
  if (method && *method)                           mi_moxi_text(p->w, type, owner, "method", method);
  if (p->n_source && type != MOXI_OWNER_FIELD)     mi_moxi_texts(p->w, type, owner, "computed_from", p->source, (size_t) p->n_source);
}

// A new axis of the result's own, of role "other".
static int new_axis (put_t *p, const char *name, mi_node *entries) {
  mi_names_t taken = { NULL, 0, 0 };
  for (int k = 0; k < p->n_axes; k++) mi_names_add(&taken, p->axis_name[k]);
  if (p->n_axes == 64) mi_error("The result has too many tables for one file."); // # nocov
  name = own_name(&taken, name);
  uint32_t no;
  mi_moxi_ok(p->w, moxi_add_axis(p->w, name, strlen(name), MOXI_ROLE_OTHER, mi_moxi_strings(p->w, entries->v.s, entries->n), &no));
  p->axis_name[p->n_axes] = name;
  p->entries[p->n_axes]   = entries;
  p->is_free[p->n_axes]   = 1;
  return p->n_axes++;
}

// The axis whose entries have the n names of one side of a table, and which of them
// they are (*map; NULL: all, in order); a new one, called `name`, when there is none.
static int side_axis (put_t *p, const mi_node *names, int n, const char *name, uint32_t **map) {
  *map = NULL;
  if (can_name(names) && n)
    for (int k = 0; k < p->n_axes; k++) {
      int *at, in_order = p->entries[k]->n == (size_t) n;
      if (p->entries[k]->n < (size_t) n || p->entries[k]->n > INT_MAX) continue;
      if (mi_match_names(names->v.s, n, p->entries[k]->v.s, (int) p->entries[k]->n, &at)) continue;
      for (int i = 0; i < n; i++) in_order &= at[i] == i;
      if (in_order) return k;
      *map = (uint32_t *) mi_alloc((size_t) n, sizeof(uint32_t));
      for (int i = 0; i < n; i++) (*map)[i] = (uint32_t) at[i];
      return k;
    }
  return new_axis(p, name, can_name(names) ? (mi_node *) names : numbered(n));
}

static uint32_t add_map (put_t *p, const uint32_t *map, int n) {
  moxi_values v;
  uint32_t    no = MOXI_NONE;
  if (!map) return no;
  memset(&v, 0, sizeof v);
  v.data = map;
  v.type = v.store = MOXI_UINT32;
  mi_moxi_ok(p->w, moxi_add_values(p->w, &v, (uint64_t) n, MOXI_L_NONE, 0, &no));
  return no;
}

static moxi_values cells_of (const mi_node *x) {
  static const int na_int = MI_NA_INT;
  double          *na_real = (double *) mi_alloc(1, sizeof(double));
  moxi_values v;
  *na_real = MI_NA_REAL;
  memset(&v, 0, sizeof v);
  v.data    = x->v.any;
  v.type    = x->type == MI_T_DOUBLE ? MOXI_FLOAT64 : MOXI_INT32;
  v.store   = x->type == MI_T_LOGICAL ? MOXI_BOOL : 0;
  v.missing = x->type == MI_T_DOUBLE ? (const void *) na_real : (const void *) &na_int;
  return v;
}

// Distances: the lower triangle of a symmetric matrix over one axis.
static void put_dist (put_t *p, const mi_node *x, const char *name, const char *method, const char *title, int similar) {

  const mi_node *labels = mi_node_attr(x, "Labels");
  int            n      = mi_int_of(mi_node_attr(x, "Size"), 0);
  if (n < 1 || (double) n * (n - 1) / 2 != (double) x->n || x->type != MI_T_DOUBLE) return;
  if (labels && (labels->type != MI_T_STRING || labels->n != (size_t) n)) labels = NULL;
  uint32_t *map;
  int       axis = side_axis(p, labels, n, mi_text("%s_items", name), &map);

  // As compressed rows: row i has columns 0 .. i - 1, and nothing on the diagonal.
  uint64_t *off = (uint64_t *) mi_alloc((size_t) n + 1, sizeof(uint64_t));
  uint32_t *col = (uint32_t *) mi_alloc(x->n + 1, sizeof(uint32_t));
  double   *val = (double *)   mi_alloc(x->n + 1, sizeof(double));
  size_t    at  = 0;
  off[0] = 0;
  for (int i = 0; i < n; i++) {
    for (size_t j = 0; j < (size_t) i; j++, at++) {
      col[at] = (uint32_t) j;
      val[at] = x->v.d[j * (size_t) n - j * (j + 1) / 2 + (size_t) i - j - 1];
    }
    off[i + 1] = at;
  }
  const double     na = MI_NA_REAL;
  moxi_matrix_spec ms;
  moxi_cells       c;
  uint32_t         no;
  memset(&ms, 0, sizeof ms);
  memset(&c,  0, sizeof c);
  name = own_name(&p->matrices, name);
  ms.name      = name;
  ms.name_len  = strlen(name);
  ms.row_axis  = ms.col_axis = (uint32_t) axis;
  ms.row_map   = ms.col_map  = add_map(p, map, n);
  ms.n_rows    = ms.n_cols   = (uint64_t) n;
  ms.symmetric = 1;
  c.values.data    = val;
  c.values.type    = MOXI_FLOAT64;
  c.values.missing = &na;
  c.offsets        = off;
  c.offsets_type   = MOXI_UINT64;
  c.indices        = col;
  c.indices_type   = MOXI_UINT32;
  c.n_entries      = at;
  mi_moxi_ok(p->w, moxi_write_matrix(p->w, &ms, &c, &no));
  mi_moxi_text(p->w, MOXI_OWNER_MATRIX, no, "value_type", similar ? "similarity" : "distance");
  describe(p, MOXI_OWNER_MATRIX, no, method, title);
  if (has_tab(name)) return; // # nocov
  set_place(p, x, mi_text("distances\t%s", name));
  if (labels) set_place(p, labels, mi_text("rows\t%s", name));
  if (!p->object) p->object = name;
}

// The attributes that say what the cells of a table of the input's kind are, by the
// steps of its record (`norm`).
static void say_values (put_t *p, uint32_t no, const mi_node *x) {
  static const struct { const char *norm, *value_type, *normalization, *transform; } STEPS[] = {
    { "percent", "relative_abundance", "total_sum", NULL }, { "rarefy", "count", "rarefied", NULL }, { "css", NULL, "css", NULL }, { "tmm", NULL, "tmm", NULL },
    { "rle", NULL, "median_ratio", NULL }, { "rle_poscounts", NULL, "median_ratio", NULL }, { "gmpr", NULL, "other", NULL }, { "clr", NULL, NULL, "clr" },
    { "rclr", NULL, NULL, "clr" }, { "alr", NULL, NULL, "alr" }, { "ilr", NULL, NULL, "ilr" }, { "philr", NULL, NULL, "ilr" }, { "log", NULL, NULL, "log" },
    { "binary", "presence", NULL, NULL } };
  const mi_node *norm = mi_node_get(mi_node_attr(x, ".mieco"), "norm");
  if (!norm || norm->type != MI_T_STRING || norm->n != 1 || !norm->v.s[0]) return;
  for (size_t k = 0; k < sizeof(STEPS) / sizeof(STEPS[0]); k++) {
    if (strcmp(STEPS[k].norm, norm->v.s[0]) != 0) continue;
    if (STEPS[k].value_type)    mi_moxi_text(p->w, MOXI_OWNER_MATRIX, no, "value_type",    STEPS[k].value_type);
    if (STEPS[k].normalization) mi_moxi_text(p->w, MOXI_OWNER_MATRIX, no, "normalization", STEPS[k].normalization);
    if (STEPS[k].transform)     mi_moxi_text(p->w, MOXI_OWNER_MATRIX, no, "transform",     STEPS[k].transform);
  }
}

// A field of an axis from one value per entry, which are where the others are when
// `x` is not NULL and all of them are in order.
static void put_field (put_t *p, int axis, const char *name, const mi_node *x, const mi_node *values) {
  uint32_t array = mi_moxi_column(p->w, values);
  if (array == MOXI_NONE) return;
  mi_moxi_ok(p->w, moxi_add_field(p->w, MOXI_OWNER_AXIS, (uint32_t) axis, name, strlen(name), array, MOXI_NONE, NULL));
  if (x && !has_tab(name) && !has_tab(p->axis_name[axis])) set_place(p, x, mi_text("field\t%s\t%s", p->axis_name[axis], name));
}

// A matrix of numbers. `ord`: an ordination's scores, whose columns are components.
// Returns the axis of its columns, or -1.
static int put_matrix (put_t *p, const mi_node *x, const char *name, const char *method, const char *title, int ord) {

  const mi_node *dim = mi_node_attr(x, "dim"), *dn = mi_node_attr(x, "dimnames"), *side[2] = { NULL, NULL };
  if (!dim || dim->n != 2 || (x->type != MI_T_DOUBLE && x->type != MI_T_INTEGER && x->type != MI_T_LOGICAL)) return -1;
  int n[2], axis[2];
  uint32_t *map[2] = { NULL, NULL };
  for (int k = 0; k < 2; k++) {
    n[k] = mi_int_of(dim, (size_t) k);
    if (n[k] < 0) return -1; // # nocov
    if (dn && dn->type == MI_T_LIST && dn->n == 2 && dn->v.list[k]->type == MI_T_STRING && dn->v.list[k]->n == (size_t) n[k]) side[k] = dn->v.list[k];
  }
  if ((double) n[0] * n[1] != (double) x->n) return -1; // # nocov
  axis[0] = side_axis(p, side[0], n[0], mi_text("%s_rows", name), &map[0]);
  if (ord) axis[1] = new_axis(p, name, can_name(side[1]) ? (mi_node *) side[1] : numbered(n[1]));
  else     axis[1] = side_axis(p, side[1], n[1], mi_text("%s_columns", name), &map[1]);

  moxi_matrix_spec ms;
  moxi_cells       c;
  uint32_t         no;
  memset(&ms, 0, sizeof ms);
  memset(&c,  0, sizeof c);
  name = own_name(&p->matrices, name);
  ms.name     = name;
  ms.name_len = strlen(name);
  ms.row_axis = (uint32_t) axis[0];
  ms.col_axis = (uint32_t) axis[1];
  ms.row_map  = add_map(p, map[0], n[0]);
  ms.col_map  = add_map(p, map[1], n[1]);
  ms.n_rows   = (uint64_t) n[0];
  ms.n_cols   = (uint64_t) n[1];
  c.values    = cells_of(x);
  c.by_column = 1;
  mi_moxi_ok(p->w, moxi_write_matrix(p->w, &ms, &c, &no));
  if (ord) mi_moxi_text(p->w, MOXI_OWNER_MATRIX, no, "value_type", "coordinate");
  else     say_values(p, no, x);
  describe(p, MOXI_OWNER_MATRIX, no, method, title);
  if (has_tab(name)) return axis[1]; // # nocov
  set_place(p, x, mi_text("matrix\t%s", name));
  for (int k = 0; k < 2; k++)
    if (side[k]) set_place(p, side[k], mi_text("%s\t%s", k ? "columns" : "rows", name));
  if (!p->object) p->object = name;
  return axis[1];
}

// The numbers of the entries of an axis that text names, all of it: an array of
// references, or MOXI_NONE. `subjects`: of one of subjects.
static uint32_t as_refs (put_t *p, const mi_node *x, int subjects) {
  if (x->type != MI_T_STRING || !x->n || x->n > INT_MAX) return MOXI_NONE;
  size_t some = 0;
  for (size_t k = 0; k < x->n; k++) some += x->v.s[k] != NULL;
  for (int a = 0; some && a < p->n_axes; a++) {
    int *at;
    if (p->is_free[a] || !p->entries[a]->n || (subjects && !p->is_subject[a])) continue;
    if (mi_match_names(x->v.s, (int) x->n, p->entries[a]->v.s, (int) p->entries[a]->n, &at) != (int) (x->n - some)) continue;
    static const int none = -1;
    moxi_values v;
    uint32_t    no;
    memset(&v, 0, sizeof v);
    v.data    = at;
    v.type    = MOXI_INT32;
    v.missing = &none;
    mi_moxi_ok(p->w, moxi_add_values(p->w, &v, x->n, MOXI_L_REF, (uint32_t) a, &no));
    return no;
  }
  return MOXI_NONE;
}

// Whether column `x` of a table can have the name of the file's key k: subjects that are
// all known, times, or names of batches.
static int fits_key (const put_t *p, int k, const mi_node *x) {
  if (k == MI_KEY_TIME) return mi_moxi_key_fits(k, x);
  if (k == MI_KEY_BATCH) return x->type == MI_T_STRING || mi_node_inherits(x, "factor");
  for (int a = 0, *at; x->type == MI_T_STRING && x->n < INT_MAX && a < p->n_axes; a++) {
    if (!p->is_subject[a]) continue;
    int all = 1, some = 0;
    mi_match_names(x->v.s, (int) x->n, p->entries[a]->v.s, (int) p->entries[a]->n, &at);
    for (size_t j = 0; j < x->n; j++) { all &= at[j] >= 0 || !x->v.s[j]; some |= x->v.s[j] != NULL; }
    if (all && some) return 1;
  }
  return 0;
}

// A data frame: an axis with an entry per row, and its columns as fields.
static void put_table (put_t *p, const mi_node *x, const char *name, const char *method, const char *title) {

  const mi_node *names = mi_node_attr(x, "names"), *rows = mi_node_attr(x, "row.names");
  if (!names || names->type != MI_T_STRING || !rows) return;
  size_t n = rows->type == MI_T_INTEGER && rows->n == 2 && rows->v.i[0] == MI_NA_INT ? (size_t) abs(rows->v.i[1]) : rows->n;
  for (size_t j = 0; j < x->n; j++) if (mi_node_attr(x->v.list[j], "dim") || x->v.list[j]->n != n) return;
  if (n > INT_MAX) return; // # nocov
  // Its entries: the rows' names, or the first column's when it names them.
  mi_node *entries = can_name(rows) ? (mi_node *) rows : x->n && can_name(x->v.list[0]) ? x->v.list[0] : numbered((int) n);
  int      axis    = new_axis(p, name, entries);
  describe(p, MOXI_OWNER_AXIS, (uint32_t) axis, method, title);
  if (rows == entries && !has_tab(p->axis_name[axis])) set_place(p, rows, mi_text("entries\t%s", p->axis_name[axis]));
  mi_names_t taken = { NULL, 0, 0 };
  int        no_key[MI_N_KEYS] = { 0 };
  for (size_t j = 0; j < x->n; j++) {
    const mi_node *v    = x->v.list[j];
    const char    *name = names->v.s[j] && *names->v.s[j] ? names->v.s[j] : mi_text("V%d", (int) j + 1);
    int            key  = -1;
    // (A column called as the file calls its subjects or its times is of them, or the table
    // says that it has no such key.)
    for (int k = 0; k < MI_N_KEYS; k++) if (p->key[k] && strcmp(p->key[k], name) == 0) { if (fits_key(p, k, v)) key = k; else no_key[k] = 1; }
    const char    *own  = own_name(&taken, name);
    uint32_t       ref  = key == MI_KEY_TIME || key == MI_KEY_BATCH ? MOXI_NONE : as_refs(p, v, key == MI_KEY_SUBJECT);
    if (ref == MOXI_NONE) { put_field(p, axis, own, v, v); continue; }
    mi_moxi_ok(p->w, moxi_add_field(p->w, MOXI_OWNER_AXIS, (uint32_t) axis, own, strlen(own), ref, MOXI_NONE, NULL));
    if (!has_tab(own) && !has_tab(p->axis_name[axis])) set_place(p, v, mi_text("field\t%s\t%s", p->axis_name[axis], own));
  }
  for (int k = 0; k < MI_N_KEYS; k++) if (no_key[k]) mi_moxi_text(p->w, MOXI_OWNER_AXIS, (uint32_t) axis, MI_KEY_ATTR[k], NULL);
  if (!p->object) p->object = p->axis_name[axis];
}

// A value per sample: a field of the samples, missing for those that it has none of.
static void put_values (put_t *p, const mi_node *x, const char *name) {
  const mi_node *names = mi_node_attr(x, "names");
  if (!can_name(names) || !x->n) return;
  int *at, n = (int) p->entries[0]->n, same = names->n == (size_t) n;
  if (mi_match_names(names->v.s, (int) names->n, p->entries[0]->v.s, n, &at)) return;
  for (size_t k = 0; k < names->n; k++) same &= at[k] == (int) k;
  int *where = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  for (int k = 0; k < n; k++) where[k] = -1;
  for (size_t k = 0; k < names->n; k++) where[at[k]] = (int) k;
  mi_node bare = *x;
  bare.n_attr = 0;
  name = own_name(&p->fields, name);
  put_field(p, 0, name, same ? x : NULL, same ? &bare : mi_take(&bare, where, n));
  if (same && !has_tab(p->axis_name[0])) set_place(p, names, mi_text("entries\t%s", p->axis_name[0]));
}


//======================================================
// Writing: which objects a result has.
//======================================================
static const char *word_of (const mi_node *x) {
  return x && x->type == MI_T_STRING && x->n == 1 && x->v.s[0] && *x->v.s[0] ? x->v.s[0] : NULL;
}

static int is_dist   (const mi_node *x) { return mi_node_inherits(x, "dist"); }
static int is_frame  (const mi_node *x) { return x->type == MI_T_LIST && mi_node_inherits(x, "data.frame"); }
static int is_matrix (const mi_node *x) { const mi_node *d = mi_node_attr(x, "dim"); return d && d->n == 2 && x->type != MI_T_LIST && x->type != MI_T_STRING; }

static void put_one (put_t *p, const mi_node *x, const char *name, const char *method, const char *title) {
  if (is_dist(x))        put_dist(p, x, name, method, title, 0);
  else if (is_frame(x))  put_table(p, x, name, method, title);
  else if (is_matrix(x)) (void) put_matrix(p, x, name, method, title, 0);
}

static void put_result (put_t *p, const mi_node *x, const char *fn) {

  const mi_node *info   = mi_node_attr(x, ".mieco");
  const char    *method = word_of(mi_node_attr(x, "method")), *title = word_of(mi_node_get(info, "title"));
  const char    *name   = method && (mi_result_is(x, "dist alpha ord") || !fn) ? method : fn ? fn : "result";

  if (mi_result_is(x, "ord") && is_matrix(x)) {
    int axis = put_matrix(p, x, name, method ? method : fn, title, 1);
    if (axis < 0) return; // # nocov
    // Of the components: their eigenvalues and shares of the variance.
    static const char *const FIELDS[2][2] = { { "eig", "eigenvalue" }, { "prop", "variance_explained" } };
    size_t k = p->entries[axis]->n;
    mi_moxi_text(p->w, MOXI_OWNER_AXIS, (uint32_t) axis, "feature_type", "component");
    describe(p, MOXI_OWNER_AXIS, (uint32_t) axis, method ? method : fn, NULL);
    for (int j = 0; j < 2; j++) {
      const mi_node *v = mi_node_attr(x, FIELDS[j][0]);
      if (!v || v->type != MI_T_DOUBLE || v->n < k) continue;
      put_field(p, axis, FIELDS[j][1], v->n == k ? v : NULL, mi_node_wrap(NULL, MI_T_DOUBLE, v->v.d, k));
    }
    const mi_node *load = mi_node_attr(x, "loadings");
    if (load && is_matrix(load)) (void) put_matrix(p, load, mi_text("%s_loadings", name), method ? method : fn, NULL, 0);
    return;
  }
  if (is_dist(x) || is_frame(x) || is_matrix(x)) { put_one(p, x, name, method ? method : fn, title); return; }
  if (mi_is_atomic(x) && !mi_node_attr(x, "dim") && x->type != MI_T_STRING) { put_values(p, x, name); return; }

  // A tree: over the features of the study, or its own tips. (Its values stay in the
  // namespace: moxi's trees have no order of siblings.)
  if (mi_node_inherits(x, "phylo")) {
    const mi_node *tips = mi_node_get(x, "tip.label");
    int            axis = -1;
    for (int k = 0; k < p->n_axes; k++) if (p->is_feature[k]) { axis = k; break; }
    if (axis < 0 && can_name(tips)) {
      mi_moxi_ok(p->w, moxi_add_axis(p->w, "feature", 7, MOXI_ROLE_FEATURE, mi_moxi_strings(p->w, tips->v.s, tips->n), NULL));
      axis = p->n_axes++;
      p->axis_name[axis] = "feature";
      p->entries[axis]   = (mi_node *) tips;
    }
    if (axis < 0) return;
    mi_names_t taken = { NULL, 0, 0 };
    moxi_info  info;
    moxi_get_info(p->s, &info);
    for (uint32_t k = 0; k < info.n_trees; k++) { moxi_tree t; moxi_get_tree(p->s, k, &t); if (t.axis == (uint32_t) axis) mi_names_add(&taken, copy_of(t.name)); }
    uint32_t no = mi_moxi_add_tree(p->w, (uint32_t) axis, taken.n ? own_name(&taken, name) : "phylogeny", x, p->entries[axis]);
    if (no != MOXI_NONE) describe(p, MOXI_OWNER_TREE, no, fn, title);
    return;
  }

  // A list: its tables, each called by its name.
  const mi_node *names = x->type == MI_T_LIST ? mi_node_attr(x, "names") : NULL;
  for (size_t k = 0; names && names->type == MI_T_STRING && k < x->n; k++)
    if (names->v.s[k] && *names->v.s[k]) put_one(p, x->v.list[k], mi_text("%s_%s", name, names->v.s[k]), method ? method : fn, NULL);
}


//======================================================
// Writing: the nodes.
//======================================================
typedef struct {
  size_t       n, cap;           // Nodes
  int         *type, *length, *n_attr;
  const char **name, **from;
  size_t       at[3], room[3];   // Values: doubles, integers, texts
  double      *d;
  int         *i;
  const char **s;
  const put_t *put;              // NULL: no values are elsewhere.
} flat_t;

static void count_nodes (const mi_node *x, size_t *n, size_t room[3]) {
  ++*n;
  room[x->type == MI_T_DOUBLE ? 0 : x->type == MI_T_INTEGER || x->type == MI_T_LOGICAL ? 1 : 2] += x->type == MI_T_LIST || x->type == MI_T_NULL ? 0 : x->n;
  for (size_t k = 0; x->type == MI_T_LIST && k < x->n; k++) count_nodes(x->v.list[k], n, room);
  for (int k = 0; k < x->n_attr; k++) count_nodes(x->attr[k], n, room);
}

static void add_node (flat_t *f, const mi_node *x, const char *name) {
  size_t k = f->n++;
  f->type[k]   = x->type;
  f->length[k] = (int) x->n;
  f->n_attr[k] = x->n_attr;
  f->name[k]   = name;
  f->from[k]   = NULL;
  for (int j = 0; f->put && j < f->put->n_places; j++) if (f->put->place[j].x == x) { f->from[k] = f->put->place[j].from; break; }
  if (!f->from[k] && x->n) switch (x->type) {
    case MI_T_NULL: case MI_T_LIST: break;
    case MI_T_DOUBLE:
      memcpy(f->d + f->at[0], x->v.d, x->n * sizeof(double));
      f->at[0] += x->n;
      break;
    case MI_T_INTEGER: case MI_T_LOGICAL:
      memcpy(f->i + f->at[1], x->v.i, x->n * sizeof(int));
      f->at[1] += x->n;
      break;
    default:
      memcpy(f->s + f->at[2], x->v.s, x->n * sizeof(const char *));
      f->at[2] += x->n;
  }
  for (size_t j = 0; x->type == MI_T_LIST && j < x->n; j++) add_node(f, x->v.list[j], NULL);
  for (int j = 0; j < x->n_attr; j++) add_node(f, x->attr[j], x->attr_name[j]);
}

static void set_attr (moxi_writer *w, const char *key, uint32_t array) {
  mi_moxi_ok(w, moxi_add_attr(w, MOXI_OWNER_FILE, 0, key, strlen(key), array, 0));
}

static void add_nodes (moxi_writer *w, const mi_node *x, const put_t *put) {

  flat_t f;
  memset(&f, 0, sizeof f);
  f.put = put;
  count_nodes(x, &f.cap, f.room);
  if (f.cap > INT_MAX || f.room[0] > INT_MAX || f.room[1] > INT_MAX || f.room[2] > INT_MAX) mi_error("The result is too large for a file.");
  f.type   = (int *) mi_alloc(f.cap, sizeof(int));
  f.length = (int *) mi_alloc(f.cap, sizeof(int));
  f.n_attr = (int *) mi_alloc(f.cap, sizeof(int));
  f.name   = (const char **) mi_alloc(f.cap, sizeof(const char *));
  f.from   = (const char **) mi_alloc(f.cap, sizeof(const char *));
  f.d      = (double *) mi_alloc(f.room[0] + 1, sizeof(double));
  f.i      = (int *)    mi_alloc(f.room[1] + 1, sizeof(int));
  f.s      = (const char **) mi_alloc(f.room[2] + 1, sizeof(const char *));
  add_node(&f, x, NULL);

  static const char *const TYPES[] = { "null", "logical", "integer", "double", "string", "list", "formula", "language" };
  mi_node *type = mi_node_new(NULL, MI_T_INTEGER, f.n);
  for (size_t k = 0; k < f.n; k++) type->v.i[k] = f.type[k] + 1;
  mi_node_set_attr(NULL, type, "levels", mi_node_wrap(NULL, MI_T_STRING, TYPES, 8));
  mi_node_set_attr(NULL, type, "class",  mi_node_string(NULL, "factor"));
  set_attr(w, KEY("node_type"),       mi_moxi_column(w, type));
  set_attr(w, KEY("node_length"),     mi_moxi_column(w, mi_node_wrap(NULL, MI_T_INTEGER, f.length, f.n)));
  set_attr(w, KEY("node_attributes"), mi_moxi_column(w, mi_node_wrap(NULL, MI_T_INTEGER, f.n_attr, f.n)));
  set_attr(w, KEY("node_name"),       mi_moxi_strings(w, f.name, f.n));
  set_attr(w, KEY("node_from"),       mi_moxi_strings(w, f.from, f.n));
  set_attr(w, KEY("numbers"),         mi_moxi_column(w, mi_node_wrap(NULL, MI_T_DOUBLE,  f.d, f.at[0])));
  set_attr(w, KEY("integers"),        mi_moxi_column(w, mi_node_wrap(NULL, MI_T_INTEGER, f.i, f.at[1])));
  set_attr(w, KEY("texts"),           mi_moxi_strings(w, f.s, f.at[2]));
}


//======================================================
// Writing: the study, and the file.
//======================================================

// The samples of what was given, or of the result itself.
static const mi_node *samples_of (const mi_node *x) {
  const mi_node *names = NULL, *dn = mi_node_attr(x, "dimnames");
  if (is_dist(x))                                             names = mi_node_attr(x, "Labels");
  else if (is_matrix(x) && mi_result_is(x, "ord table batch")) names = dn && dn->type == MI_T_LIST && dn->n ? dn->v.list[0] : NULL;
  else if (mi_is_atomic(x) && mi_result_is(x, "alpha"))        names = mi_node_attr(x, "names");
  return can_name(names) ? names : NULL;
}

// The study as a dataset: the file that the call was given with what else it was, or
// that alone, or the samples of the result.
static moxi_file *study_of (const mi_node *x, const mi_result_from_t *from, mi_study_at_t *at) {

  moxi_writer      *w    = mi_moxi_new();
  const mi_study_t *s    = &from->study;
  const mi_node    *data = s->data;
  at->samples = 0;
  at->features = at->matrix = MOXI_NONE;

  if (!from->base) {
    mi_study_t own = *s;
    const mi_node *ids = s->counts ? NULL : from->dm ? samples_of(from->dm) : samples_of(x);
    if (!s->counts) {
      own.tree = own.taxonomy = NULL;
      // (Samples, with the metadata of these; else all that it has.)
      if (ids && !data) {
        data = mi_node_new(NULL, MI_T_LIST, 0);
        mi_node_set_attr(NULL, (mi_node *) data, "names", mi_node_new(NULL, MI_T_STRING, 0));
      }
      if (!data) {
        mi_moxi_ok(w, moxi_add_axis(w, "sample", 6, MOXI_ROLE_SAMPLE, mi_moxi_strings(w, NULL, 0), NULL));
        return mi_moxi_finish(w);
      }
      own.data    = data;
      own.samples = ids;
    }
    mi_moxi_add_study(w, &own, at);
    return mi_moxi_finish(w);
  }

  // What the file says of the result that it holds itself stays behind, and columns
  // that others take the place of. (A key of the samples that names one of the new columns
  // is said again, when that can be what the key says. When it can't, the samples have no
  // such key; the file's stays for its other tables that have a column of that name.)
  moxi_file   *b = from->base;
  moxi_info    info;
  moxi_change  change;
  uint32_t     first, count, m = 0;
  moxi_get_info(b, &info);
  moxi_attrs_of(b, MOXI_OWNER_FILE, 0, &first, &count);
  moxi_object *drop = (moxi_object *) mi_alloc((size_t) count + (data ? data->n : 0) + 2 * MI_N_KEYS + 1, sizeof(moxi_object));
  const char  *again[2][MI_N_KEYS] = { { NULL } }, *own[MI_N_KEYS] = { NULL };
  int          no_key[MI_N_KEYS] = { 0 };
  for (uint32_t k = first; k < first + count; k++) {
    moxi_attr a;
    moxi_get_attr(b, k, &a);
    if (a.key.len > 6 && memcmp(a.key.ptr, "mieco:", 6) == 0) { drop[m].kind = MOXI_ATTRIBUTE; drop[m++].number = k; }
  }
  const mi_node *names = data ? mi_node_attr(data, "names") : NULL;
  for (size_t j = 0; names && j < names->n; j++) {
    uint32_t k = names->v.s[j] ? moxi_find_field(b, MOXI_OWNER_AXIS, 0, names->v.s[j], strlen(names->v.s[j])) : MOXI_NONE;
    if (k != MOXI_NONE) { drop[m].kind = MOXI_OWNER_FIELD; drop[m++].number = k; }
  }
  for (int k = 0; names && k < MI_N_KEYS; k++)
    for (int axis = 1; axis >= 0; axis--) {
      uint8_t        owner = axis ? MOXI_OWNER_AXIS : MOXI_OWNER_FILE;
      uint32_t       array = attr_array(b, owner, 0, MI_KEY_ATTR[k]);
      const mi_node *key   = array == MOXI_NONE ? NULL : texts_of(b, array), *x = key && key->n == 1 && key->v.s[0] ? mi_node_get(data, key->v.s[0]) : NULL;
      if (!x) continue;
      int fits = mi_moxi_key_fits(k, x), others = 0;
      for (uint32_t j = 1; !axis && !fits && j < info.n_axes; j++) others |= moxi_find_field(b, MOXI_OWNER_AXIS, j, key->v.s[0], strlen(key->v.s[0])) != MOXI_NONE;
      if (!fits) no_key[k] |= axis ? attr_array(b, MOXI_OWNER_FILE, 0, MI_KEY_ATTR[k]) != MOXI_NONE : others && attr_array(b, MOXI_OWNER_AXIS, 0, MI_KEY_ATTR[k]) == MOXI_NONE;
      if (others) continue;
      drop[m].kind     = MOXI_ATTRIBUTE;
      drop[m++].number = moxi_find_attr(b, owner, 0, MI_KEY_ATTR[k], strlen(MI_KEY_ATTR[k]));
      if (!fits) continue;
      again[axis][k] = key->v.s[0];
      if (!own[k]) own[k] = key->v.s[0];
    }
  memset(&change, 0, sizeof change);
  change.drop   = drop;
  change.n_drop = m;
  mi_moxi_ok(w, moxi_add_dataset(w, b, &change));
  if (data) mi_moxi_add_data(w, 0, data, entries_of(b, 0), own, b);
  for (int k = 0; k < MI_N_KEYS; k++) {
    for (int axis = 0; axis < 2; axis++) if (again[axis][k]) mi_moxi_text(w, axis ? MOXI_OWNER_AXIS : MOXI_OWNER_FILE, 0, MI_KEY_ATTR[k], again[axis][k]);
    if (no_key[k]) mi_moxi_text(w, MOXI_OWNER_AXIS, 0, MI_KEY_ATTR[k], NULL);
  }
  if (s->tree && moxi_find_axis(b, "feature", 7) != MOXI_NONE) {
    uint32_t axis = moxi_find_axis(b, "feature", 7);
    int      has  = 0;
    for (uint32_t k = 0; k < info.n_trees; k++) { moxi_tree t; moxi_get_tree(b, k, &t); has |= t.axis == axis; }
    if (!has) (void) mi_moxi_add_tree(w, axis, "phylogeny", s->tree, entries_of(b, axis));
  }
  at->matrix = MOXI_NONE;
  return mi_moxi_finish(w);
}

// The arguments of a call as JSON: those of the record, or of the last step of the
// result's own history.
static const mi_json_t *plain_json (const mi_node *x) {
  mi_json_t *out;
  switch (x->type) {
    case MI_T_NULL: return mi_json_new(MI_J_NULL);
    case MI_T_FORMULA: case MI_T_LANGUAGE: return mi_json_str(x->v.s[0]);
    default: break;
  }
  const mi_node *names = mi_node_attr(x, "names");
  if (x->type == MI_T_LIST && names) {
    out = mi_json_new(MI_J_OBJECT);
    for (size_t k = 0; k < x->n; k++) mi_json_set(out, names->v.s[k] ? names->v.s[k] : "", plain_json(x->v.list[k]));
    return out;
  }
  const char **text = mi_node_inherits(x, "factor") ? mi_labels(x) : NULL;
  out = mi_json_new(MI_J_ARRAY);
  for (size_t k = 0; k < x->n; k++) {
    const mi_json_t *v = NULL;
    if (text)                        v = text[k] ? mi_json_str(text[k]) : NULL;
    else if (x->type == MI_T_LIST)   v = plain_json(x->v.list[k]);
    else if (x->type == MI_T_STRING) v = x->v.s[k] ? mi_json_str(x->v.s[k]) : NULL;
    else if (x->type == MI_T_DOUBLE) v = mi_is_na(x->v.d[k]) ? NULL : mi_isfinite(x->v.d[k]) ? mi_json_num(x->v.d[k]) : mi_json_str(mi_as_character(x->v.d[k]));
    else if (x->v.i[k] != MI_NA_INT) v = x->type == MI_T_LOGICAL ? mi_json_lgl(x->v.i[k]) : mi_json_num(x->v.i[k]);
    if (!v) v = mi_json_new(MI_J_NULL);
    if (x->n == 1 && x->type != MI_T_LIST) return v;
    mi_json_add(out, v);
  }
  return out;
}

typedef struct { char *s; size_t n, cap; } text_t;

static void put_text (void *ctx, const char *s, size_t n) {
  text_t *t = (text_t *) ctx;
  if (t->cap - t->n <= n) {
    size_t cap  = 2 * (t->n + n) + 256;
    char  *more = (char *) mi_alloc(cap, 1);
    if (t->n) memcpy(more, t->s, t->n);
    t->s   = more;
    t->cap = cap;
  }
  memcpy(t->s + t->n, s, n);
  t->n      += n;
  t->s[t->n] = '\0';
}

static const char *json_text (const mi_json_t *x) {
  text_t   t   = { NULL, 0, 0 };
  mi_out_t out = { put_text, &t };
  mi_out_json(&out, x, 0);
  return t.s;
}

static moxi_file *build (moxi_file *s, const mi_node *x, const mi_result_from_t *from, const mi_study_at_t *at, int objects) {

  moxi_info info;
  put_t     p;
  memset(&p, 0, sizeof p);
  p.s = s;
  p.w = mi_moxi_new();
  mi_moxi_ok(p.w, moxi_add_dataset(p.w, s, NULL));
  moxi_get_info(s, &info);
  for (uint32_t k = 0; k < info.n_axes && k < 64; k++) {
    moxi_axis a;
    moxi_get_axis(s, k, &a);
    p.axis_name[k] = copy_of(a.name);
    p.entries[k]   = entries_of(s, k);
    p.is_free[k]    = a.role == MOXI_ROLE_OTHER;
    p.is_feature[k] = a.role == MOXI_ROLE_FEATURE;
    p.is_subject[k] = a.role == MOXI_ROLE_SUBJECT;
    p.n_axes++;
  }
  for (uint32_t k = 0; k < info.n_matrices; k++) { moxi_matrix m; moxi_get_matrix(s, k, &m); mi_names_add(&p.matrices, copy_of(m.name)); }
  uint32_t first, count;
  moxi_fields_of(s, MOXI_OWNER_AXIS, 0, &first, &count);
  for (uint32_t k = first; k < first + count; k++) { moxi_field f; moxi_get_field(s, k, &f); mi_names_add(&p.fields, copy_of(f.name)); }
  for (int k = 0; k < MI_N_KEYS; k++) if ((p.key[k] = file_text(s, MI_KEY_ATTR[k])) != NULL) mi_names_add(&p.fields, p.key[k]);

  const mi_node *info_x = mi_node_attr(x, ".mieco");
  const char    *fn     = word_of(mi_node_get(info_x, "fn"));
  const mi_json_t *call_fn = mi_json_get(from->call, "fn"), *call_args = mi_json_get(from->call, "args");
  if (!fn && call_fn && call_fn->type == MI_J_STRING) fn = call_fn->v.s;

  // What it was computed from.
  const char *source[2];
  p.source = source;
  if (from->used) source[p.n_source++] = from->used;
  else if (at->matrix != MOXI_NONE) { moxi_matrix m; moxi_get_matrix(s, at->matrix, &m); source[p.n_source++] = copy_of(m.name); }
  if (from->dm) {
    int      n_was   = p.n_source;
    place_t *was     = p.place;
    int      n_place = p.n_places;
    p.n_source = 0;
    put_dist(&p, from->dm, "distances", NULL, NULL, 0);
    p.n_source = n_was;
    if (p.n_places > n_place) source[p.n_source++] = p.matrices.s[p.matrices.n - 1];
    p.place    = was;
    p.n_places = n_place;
    p.cap      = 0;
    p.object   = NULL;
  }
  // (The matrix that stands for the study's, now that there may be others.)
  uint32_t    main_no;
  moxi_matrix main_one;
  if (attr_array(s, MOXI_OWNER_FILE, 0, "default") == MOXI_NONE && moxi_default_matrix(s, &main_no) == MOXI_OK && is_counts(s, main_no, &main_one))
    mi_moxi_text(p.w, MOXI_OWNER_FILE, 0, "default", copy_of(main_one.name));

  put_result(&p, x, fn);

  // The namespace: what a program may want to know, and then the nodes.
  mi_moxi_ok(p.w, moxi_add_attr(p.w, MOXI_OWNER_FILE, 0, KEY("result"), strlen(KEY("result")), mi_moxi_column(p.w, mi_node_integer(NULL, MI_RESULT_VERSION)), 1));
  mi_moxi_text(p.w, MOXI_OWNER_FILE, 0, KEY("version"), mieco_version());
  if (fn) mi_moxi_text(p.w, MOXI_OWNER_FILE, 0, KEY("fn"), fn);
  const char *title = word_of(mi_node_get(info_x, "title"));
  if (title) mi_moxi_text(p.w, MOXI_OWNER_FILE, 0, KEY("title"), title);
  static const char *const SEVERAL[] = { "kind", "plots", "norm" };
  for (int k = 0; k < 3; k++) {
    const mi_node *v = mi_node_get(info_x, SEVERAL[k]);
    if (v && v->type == MI_T_STRING && v->n) mi_moxi_texts(p.w, MOXI_OWNER_FILE, 0, mi_text(KEY("%s"), SEVERAL[k]), v->v.s, v->n);
  }
  if (p.object) mi_moxi_text(p.w, MOXI_OWNER_FILE, 0, KEY("object"), p.object);
  if (from->call) mi_moxi_text(p.w, MOXI_OWNER_FILE, 0, KEY("call"), json_text(from->call));
  if (from->methods) {
    mi_moxi_text(p.w, MOXI_OWNER_FILE, 0, KEY("methods"), from->methods);
    const mi_node *keys = from->references ? mi_node_attr(from->references, "names") : NULL;
    if (keys && from->references->n) {
      mi_moxi_texts(p.w, MOXI_OWNER_FILE, 0, KEY("references"),     from->references->v.s, from->references->n);
      mi_moxi_texts(p.w, MOXI_OWNER_FILE, 0, KEY("reference_keys"), keys->v.s, keys->n);
    }
  }
  add_nodes(p.w, x, objects ? &p : NULL);

  // The history: a row for the call.
  const mi_node *steps = mi_node_get(info_x, "history"), *last = steps && steps->type == MI_T_LIST && steps->n ? steps->v.list[steps->n - 1] : NULL;
  if (fn) {
    int64_t   when = (int64_t) from->date;
    moxi_step step;
    memset(&step, 0, sizeof step);
    step.time    = &when;
    step.tool    = "mieco";
    step.version = mieco_version();
    step.action  = call_fn && call_fn->type == MI_J_STRING ? call_fn->v.s : fn;
    if (call_args) step.parameters = json_text(call_args);
    else if (last && mi_node_get(last, "args")) step.parameters = json_text(plain_json(mi_node_get(last, "args")));
    else step.parameters = "{}";
    mi_moxi_ok(p.w, moxi_add_step(p.w, &step));
  }
  return mi_moxi_finish(p.w);
}

// mi_node_identical(), but for the bits of a NaN and of a missing value, which say
// nothing, and the order of attributes, which here counts.
static int is_same (const mi_node *a, const mi_node *b) {
  if (a->type != b->type || a->n != b->n || a->n_attr != b->n_attr) return 0;
  if (a->type == MI_T_DOUBLE) {
    for (size_t k = 0; k < a->n; k++) {
      double x = a->v.d[k], y = b->v.d[k];
      if (memcmp(&x, &y, sizeof x) != 0 && !(mi_isnan(x) && mi_isnan(y) && mi_is_na(x) == mi_is_na(y))) return 0;
    }
  }
  else if (a->type == MI_T_LIST) {
    for (size_t k = 0; k < a->n; k++) if (!is_same(a->v.list[k], b->v.list[k])) return 0;
  }
  else {
    const mi_node p = { a->type, a->n, { (int *) a->v.any }, 0, NULL, NULL }, q = { b->type, b->n, { (int *) b->v.any }, 0, NULL, NULL };
    if (!mi_node_identical(&p, &q)) return 0;
  }
  for (int k = 0; k < a->n_attr; k++)
    if (strcmp(a->attr_name[k], b->attr_name[k]) != 0 || !is_same(a->attr[k], b->attr[k])) return 0;
  return 1;
}

moxi_file *mi_result_dataset (const mi_node *x, const mi_result_from_t *from) {
  mi_study_at_t at;
  mi_source_t   src = { "x", "`x`", "" };
  moxi_file    *s   = study_of(x, from, &at), *f = build(s, x, from, &at, 1);
  // The result is what is read back: when the file's own objects can't give it to
  // the bit (a zero with a sign, say), all of its values are in the namespace too.
  if (is_same(mi_result_take(f, &src), x)) return f;
  return build(s, x, from, &at, 0);
}


//======================================================
// Reading.
//======================================================
typedef struct {
  moxi_file         *f;
  const mi_source_t *src;
  const mi_node     *type, *length, *n_attr, *name, *from;
  const mi_node     *pool[3];
  size_t             at[3], node;
} get_t;

MI_NORET static void damaged (const get_t *g, const char *why) {
  mi_input_error(g->src->arg, NULL, "%s: the result in the file \"%s\" can't be read: %s", g->src->label, g->src->file, why);
}

// The values of a file's attribute, of type `type`.
static const mi_node *column_of (const get_t *g, const char *key, int type) {
  uint32_t   number = attr_array(g->f, MOXI_OWNER_FILE, 0, key);
  moxi_array a;
  mi_node   *x = NULL;
  if (number != MOXI_NONE && type == MI_T_STRING) x = texts_of(g->f, number);
  else if (number != MOXI_NONE && read_rc(moxi_read_array(g->f, number, &a)) == MOXI_OK) {
    int real = a.type == MOXI_FLOAT64;
    if (a.length <= INT_MAX && a.type != MOXI_STRING && a.type != MOXI_LIST && (type == MI_T_DOUBLE) == real) {
      x = mi_node_new(NULL, type, (size_t) a.length);
      if (real) {
        // (The bits as they are, a NaN's too.)
        const double *d = (const double *) a.data;
        for (size_t k = 0; k < x->n; k++) x->v.d[k] = MOXI_IS_VALID(&a, k) ? d[k] : MI_NA_REAL;
      }
      else {
        static const int na = MI_NA_INT;
        if (moxi_array_copy(&a, MOXI_INT32, x->v.i, &na) != MOXI_OK) x = NULL;
      }
    }
    moxi_free_array(g->f, &a);
  }
  if (!x) damaged(g, mi_text("it has no `%s`, or another than mieco writes.", key));
  return x;
}

// The names in `from`, after its first word.
static const char *next_name (const char **s) {
  const char *start = *s;
  if (!*start) return start;
  size_t      n     = strcspn(start, "\t");
  *s = start + n + (start[n] == '\t');
  return mi_text("%.*s", (int) n, start);
}

static uint32_t matrix_of (const get_t *g, const char *name, moxi_matrix *m) {
  uint32_t no = moxi_find_matrix(g->f, name, strlen(name));
  if (no == MOXI_NONE) damaged(g, mi_text("the matrix \"%s\" is not there any more.", name));
  moxi_get_matrix(g->f, no, m);
  return no;
}

static mi_node *entries_at (const get_t *g, uint32_t axis, uint32_t map) {
  mi_node *all = entries_of(g->f, axis);
  if (!all) damaged(g, "an axis has no names."); // # nocov
  if (map == MOXI_NONE) return all;
  moxi_array a;
  if (read_rc(moxi_read_array(g->f, map, &a)) != MOXI_OK) damaged(g, moxi_errmsg(g->f)); // # nocov
  mi_node *x = mi_node_new(NULL, MI_T_STRING, (size_t) a.length);
  for (size_t k = 0; k < x->n; k++) x->v.s[k] = all->v.s[((const uint32_t *) a.data)[k]];
  moxi_free_array(g->f, &a);
  return x;
}

static void read_cells (const get_t *g, uint32_t no, uint64_t first, uint64_t n, int by_column, mi_node *x, size_t at) {
  static const int na_int = MI_NA_INT;
  const double     na     = MI_NA_REAL;
  moxi_dense       d;
  memset(&d, 0, sizeof d);
  d.type      = x->type == MI_T_DOUBLE ? MOXI_FLOAT64 : MOXI_INT32;
  d.missing   = x->type == MI_T_DOUBLE ? (const void *) &na : (const void *) &na_int;
  d.by_column = by_column;
  d.data      = x->type == MI_T_DOUBLE ? (void *) (x->v.d + at) : (void *) (x->v.i + at);
  if (read_rc(moxi_read_matrix_dense(g->f, no, first, n, &d)) != MOXI_OK) damaged(g, moxi_errmsg(g->f));
}

// The n values that `from` leads to.
static mi_node *values_at (const get_t *g, const char *from, int type, size_t n) {

  const char *word = next_name(&from), *name = next_name(&from);
  moxi_matrix m;
  mi_node    *x = NULL;
#define CHANGED() damaged(g, mi_text("\"%s\" was changed after mieco wrote it.", name))
  if (strcmp(word, "matrix") == 0 && type != MI_T_STRING) {
    uint32_t no = matrix_of(g, name, &m);
    if (m.n_rows > INT_MAX || m.n_cols > INT_MAX || (size_t) m.n_rows * (size_t) m.n_cols != n || (type == MI_T_DOUBLE) != (m.elem_type >= MOXI_FLOAT32)) CHANGED();
    x = mi_node_new(NULL, type, n);
    if (n) read_cells(g, no, 0, MOXI_ALL, 1, x, 0);
  }
  else if (strcmp(word, "distances") == 0 && type == MI_T_DOUBLE) {
    uint32_t no = matrix_of(g, name, &m);
    size_t   N  = (size_t) m.n_rows;
    if (m.n_rows > 65536 || m.n_rows != m.n_cols || !(m.flags & MOXI_MATRIX_SYMMETRIC) || N * (N - (N > 0)) / 2 != n) CHANGED();
    x = mi_node_new(NULL, type, n);
    // The cells below the diagonal, from its compressed rows.
    const double na = MI_NA_REAL;
    moxi_sparse  s;
    memset(&s, 0, sizeof s);
    s.type      = MOXI_FLOAT64;
    s.missing   = &na;
    s.by_column = 1;
    if (read_rc(moxi_read_matrix_sparse(g->f, no, 0, MOXI_ALL, &s)) != MOXI_OK) damaged(g, moxi_errmsg(g->f));
    const double *v = (const double *) s.values;
    if (s.implicit_missing) for (size_t k = 0; k < n; k++) x->v.d[k] = na;   // (What isn't listed.)
    for (size_t c = 0, start = 0; c < N; start += N - 1 - c, c++)
      for (uint64_t k = s.offsets[c]; k < s.offsets[c + 1]; k++)
        if (s.indices[k] > c) x->v.d[start + s.indices[k] - c - 1] = v[k];
    moxi_free_sparse(g->f, &s);
  }
  else if (type == MI_T_STRING && (strcmp(word, "rows") == 0 || strcmp(word, "columns") == 0)) {
    matrix_of(g, name, &m);
    x = *word == 'r' ? entries_at(g, m.row_axis, m.row_map) : entries_at(g, m.col_axis, m.col_map);
  }
  else if (strcmp(word, "entries") == 0 || strcmp(word, "field") == 0) {
    uint32_t axis = moxi_find_axis(g->f, name, strlen(name));
    if (axis == MOXI_NONE) damaged(g, mi_text("the axis \"%s\" is not there any more.", name));
    if (*word == 'e') { if (type == MI_T_STRING) x = entries_at(g, axis, MOXI_NONE); }
    else {
      const char *own   = next_name(&from);
      uint32_t    field = moxi_find_field(g->f, MOXI_OWNER_AXIS, axis, own, strlen(own));
      moxi_field  fd;
      if (field == MOXI_NONE) damaged(g, mi_text("the field \"%s\" of \"%s\" is not there any more.", own, name));
      moxi_get_field(g->f, field, &fd);
      x = mi_moxi_values(g->f, fd.array, type);
    }
  }
  if (!x || x->n != n || x->type != type) CHANGED();
#undef CHANGED
  return x;
}

static mi_node *next_node (get_t *g, int deep) {

  size_t k = g->node++;
  if (k >= g->type->n || deep > MOST_DEEP) damaged(g, "its parts don't fit together.");
  int type = g->type->v.i[k], n = g->length->v.i[k], n_attr = g->n_attr->v.i[k];
  // (More than there can be: each has a node of its own.)
  if (type < 0 || type > MI_T_LANGUAGE || n < 0 || n_attr < 0 || (size_t) n_attr > g->type->n || (type == MI_T_LIST && (size_t) n > g->type->n))
    damaged(g, "its parts don't fit together.");
  int      own = type == MI_T_FORMULA || type == MI_T_LANGUAGE ? MI_T_STRING : type;
  mi_node *x;
  if (type == MI_T_NULL) x = mi_node_null(NULL);
  else if (type == MI_T_LIST) {
    x = mi_node_new(NULL, MI_T_LIST, (size_t) n);
    for (int j = 0; j < n; j++) x->v.list[j] = next_node(g, deep + 1);
  }
  else if (g->from->v.s[k]) {
    x = values_at(g, g->from->v.s[k], own, (size_t) n);
    x = mi_node_wrap(NULL, type, x->v.any, x->n);
  }
  else {
    int            which = own == MI_T_DOUBLE ? 0 : own == MI_T_STRING ? 2 : 1;
    const mi_node *pool  = g->pool[which];
    if ((size_t) n > pool->n - g->at[which]) damaged(g, "its parts don't fit together.");
    const void *at = which == 0 ? (const void *) (pool->v.d + g->at[0]) : which == 1 ? (const void *) (pool->v.i + g->at[1]) : (const void *) (pool->v.s + g->at[2]);
    x = mi_node_wrap(NULL, type, at, (size_t) n);
    g->at[which] += (size_t) n;
  }
  if ((type == MI_T_FORMULA || type == MI_T_LANGUAGE) && (n != 1 || !x->v.s[0])) damaged(g, "a formula has no text.");
  for (int j = 0; j < n_attr; j++) {
    const char *name = g->node < g->name->n ? g->name->v.s[g->node] : NULL;
    if (!name) damaged(g, "its parts don't fit together.");
    mi_node_set_attr(NULL, x, name, next_node(g, deep + 1));
  }
  if (x->n_attr != n_attr) damaged(g, "a value has an attribute twice.");
  return x;
}

// The attributes that the core reads without a look are what it takes them for.
static void check_node (const get_t *g, const mi_node *x) {
  static const char *const TEXTS[] = { "names", "class", "levels" };
  const mi_node *a, *dim = mi_node_attr(x, "dim");
  for (int k = 0; k < 3; k++) {
    if (!(a = mi_node_attr(x, TEXTS[k]))) continue;
    if (a->type != MI_T_STRING || (k == 0 && a->n != x->n)) damaged(g, mi_text("the %s of a value are none.", TEXTS[k]));
  }
  if (dim) {
    double size = 1;
    if (dim->type != MI_T_INTEGER || !dim->n) damaged(g, "a table has no size.");
    for (size_t k = 0; k < dim->n; k++) { if (dim->v.i[k] < 0) damaged(g, "a table has no size."); size *= dim->v.i[k]; }
    if (size != (double) x->n) damaged(g, "a table has the wrong number of values.");
  }
  if ((a = mi_node_attr(x, "dimnames"))) {
    if (!dim || a->type != MI_T_LIST || a->n != dim->n) damaged(g, "a table's names don't fit its size.");
    for (size_t k = 0; k < a->n; k++)
      if (a->v.list[k]->type != MI_T_NULL && (a->v.list[k]->type != MI_T_STRING || a->v.list[k]->n != (size_t) dim->v.i[k])) damaged(g, "a table's names don't fit its size.");
  }
  if (mi_node_inherits(x, "data.frame")) {
    a = mi_node_attr(x, "row.names");
    if (x->type != MI_T_LIST || !a || !mi_node_attr(x, "names")) damaged(g, "a table is none.");
    size_t n = a->type == MI_T_INTEGER && a->n == 2 && a->v.i[0] == MI_NA_INT ? (size_t) (a->v.i[1] == MI_NA_INT ? 0 : abs(a->v.i[1])) : a->n;
    for (size_t k = 0; k < x->n; k++)
      if (!mi_node_attr(x->v.list[k], "dim") && !mi_node_inherits(x->v.list[k], "data.frame") && x->v.list[k]->n != n) damaged(g, "a table has the wrong number of rows.");
  }
  for (size_t k = 0; x->type == MI_T_LIST && k < x->n; k++) check_node(g, x->v.list[k]);
  for (int k = 0; k < x->n_attr; k++) check_node(g, x->attr[k]);
}

mi_node *mi_result_take (moxi_file *f, const mi_source_t *src) {

  get_t g;
  memset(&g, 0, sizeof g);
  g.f   = f;
  g.src = src;
  const mi_node *version = column_of(&g, KEY("result"), MI_T_INTEGER);
  if (version->n != 1 || version->v.i[0] > MI_RESULT_VERSION || version->v.i[0] < 1)
    mi_input_error(src->arg, NULL, "%s: the result file \"%s\" has version %d of mieco's part of it, which a later mieco wrote: this one reads version %d.",
                   src->label, src->file, version->n == 1 ? version->v.i[0] : 0, MI_RESULT_VERSION);
  g.type    = column_of(&g, KEY("node_type"),       MI_T_INTEGER);
  g.length  = column_of(&g, KEY("node_length"),     MI_T_INTEGER);
  g.n_attr  = column_of(&g, KEY("node_attributes"), MI_T_INTEGER);
  g.name    = column_of(&g, KEY("node_name"),       MI_T_STRING);
  g.from    = column_of(&g, KEY("node_from"),       MI_T_STRING);
  g.pool[0] = column_of(&g, KEY("numbers"),         MI_T_DOUBLE);
  g.pool[1] = column_of(&g, KEY("integers"),        MI_T_INTEGER);
  g.pool[2] = column_of(&g, KEY("texts"),           MI_T_STRING);
  if (g.length->n != g.type->n || g.n_attr->n != g.type->n || g.name->n != g.type->n || g.from->n != g.type->n) damaged(&g, "its parts don't fit together.");
  mi_node *x = next_node(&g, 0);
  if (g.node != g.type->n) damaged(&g, "its parts don't fit together.");
  check_node(&g, x);

  // The record that it carries, of the types that the core reads in it.
  static const struct { const char *name; int type; } FIELDS[] = {
    { "fn", MI_T_STRING }, { "kind", MI_T_STRING }, { "title", MI_T_STRING }, { "plots", MI_T_STRING }, { "norm", MI_T_STRING }, { "history", MI_T_LIST } };
  const mi_node *info = mi_node_attr(x, ".mieco");
  if (info && info->type != MI_T_LIST) damaged(&g, "its record (.mieco) is no list.");
  for (size_t k = 0; info && k < sizeof(FIELDS) / sizeof(FIELDS[0]); k++) {
    const mi_node *v = mi_node_get(info, FIELDS[k].name);
    if (v && v->type != FIELDS[k].type) damaged(&g, mi_text("`%s` of its record (.mieco) is something else.", FIELDS[k].name));
  }
  return x;
}
