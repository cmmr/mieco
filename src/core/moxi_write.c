// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Studies as datasets of moxi's, and BIOM tables (moxi_write.h).

#include "moxi_write.h"
#include "call.h"        // mi_result_pool()
#include "frame_data.h"
#include "moxi/moxi_biom.h"
#include "version.h"

#include <stdio.h>   // snprintf()

const char *mi_program      (void) { return "mieco " MIECO_VERSION; }
const char *mi_moxi_program (void) { return "mieco " MIECO_VERSION " (moxi-c " MOXI_LIBRARY_VERSION ")"; }


//======================================================
// Writers.
//======================================================
moxi_writer *mi_moxi_writer (int check) {
  moxi_writer        *w;
  moxi_writer_options opt;
  moxi_writer_options_init(&opt);
  opt.allocator = mi_moxi_memory();
  opt.validate  = check;
  if (moxi_writer_open_dataset(&opt, &w) != MOXI_OK) mi_no_memory("Insufficient memory."); // # nocov
  return mi_moxi_keep_writer(w);
}

moxi_writer *mi_moxi_new (void) { return mi_moxi_writer(1); }

void mi_moxi_ok (moxi_writer *w, int rc) {
  if (rc == MOXI_OK) return;
  // (What the callers have checked can't fail; moxi's own words for the rest.)
  mi_error("moxi: %s.", moxi_writer_errmsg(w)); // # nocov
}

moxi_file *mi_moxi_finish (moxi_writer *w) {
  moxi_file *f;
  mi_moxi_ok(w, moxi_writer_finish_dataset(w, &f));
  return mi_moxi_keep(f);
}

uint32_t mi_moxi_strings (moxi_writer *w, const char *const *s, size_t n) {
  uint32_t no;
  mi_moxi_ok(w, moxi_add_strings(w, s, NULL, n, &no));
  return no;
}

void mi_moxi_texts (moxi_writer *w, uint8_t owner_type, uint32_t owner, const char *key, const char *const *value, size_t n) {
  mi_moxi_ok(w, moxi_add_attr(w, owner_type, owner, key, strlen(key), mi_moxi_strings(w, value, n), 0));
}

void mi_moxi_text (moxi_writer *w, uint8_t owner_type, uint32_t owner, const char *key, const char *value) {
  mi_moxi_ok(w, moxi_add_attr(w, owner_type, owner, key, strlen(key), mi_moxi_strings(w, &value, 1), 1));
}


//======================================================
// Columns.
//======================================================
static const int NO_INT = MI_NA_INT;

// Numbers of a node, with R's missing values. `store`: as moxi_values has it.
static moxi_values numbers_of (const mi_node *x, const double *na, uint8_t store) {
  moxi_values v;
  memset(&v, 0, sizeof v);
  int real  = x->type == MI_T_DOUBLE;
  v.data    = x->v.any;
  v.type    = real ? MOXI_FLOAT64 : MOXI_INT32;
  v.missing = real ? (const void *) na : (const void *) &NO_INT;
  v.store   = x->type == MI_T_LOGICAL && !store ? MOXI_BOOL : store;
  return v;
}

static uint32_t add_numbers (moxi_writer *w, const mi_node *x, uint8_t logical, uint8_t store) {
  const double na = MI_NA_REAL;
  uint32_t     no;
  moxi_values  v = numbers_of(x, &na, store);
  mi_moxi_ok(w, moxi_add_values(w, &v, x->n, logical, 0, &no));
  return no;
}

// 1 when all of the doubles are whole, or missing, and at most `most`; a zero with
// a sign is not.
static int all_whole (const mi_node *x, double most) {
  for (size_t k = 0; k < x->n; k++) {
    double d = x->v.d[k];
    if (mi_is_na(d)) continue;
    if (!(fabs(d) <= most) || d != floor(d) || (d == 0 && signbit(d))) return 0;
  }
  return 1;
}

// Doubles times `by`, rounded, as whole numbers of 64 bits.
static uint32_t add_times (moxi_writer *w, const mi_node *x, double by) {
  static const int64_t none = INT64_MIN;
  int64_t    *t = (int64_t *) mi_alloc(x->n + 1, sizeof(int64_t));
  moxi_values v;
  uint32_t    no;
  memset(&v, 0, sizeof v);
  for (size_t k = 0; k < x->n; k++) {
    double d = x->v.d[k] * by;
    t[k] = fabs(d) < 9e18 ? (int64_t) round(d) : none;   // (Not for a NaN, either.)
  }
  v.data    = t;
  v.type    = MOXI_INT64;
  v.missing = &none;
  mi_moxi_ok(w, moxi_add_values(w, &v, x->n, MOXI_L_DATETIME, 0, &no));
  return no;
}

static uint32_t add_factor (moxi_writer *w, const mi_node *x, const mi_node *levels) {
  int  *code = (int *) mi_alloc(x->n + 1, sizeof(int));
  int   L    = (int) levels->n, *first;
  const char **s = (const char **) mi_alloc(levels->n + 1, sizeof(const char *));
  for (int l = 0; l < L; l++) s[l] = levels->v.s[l] ? levels->v.s[l] : "NA";
  mi_match_names(s, L, s, L, &first);
  for (int l = 0; l < L; l++) if (first[l] != l) return MOXI_NONE;   // (A level "NA" beside the missing one.)
  for (size_t k = 0; k < x->n; k++) code[k] = x->v.i[k] == MI_NA_INT || x->v.i[k] < 1 || x->v.i[k] > L ? MI_NA_INT : x->v.i[k] - 1;
  moxi_values v;
  uint32_t    no;
  memset(&v, 0, sizeof v);
  v.data    = code;
  v.type    = MOXI_INT32;
  v.missing = &NO_INT;
  mi_moxi_ok(w, moxi_add_enum(w, &v, x->n, mi_moxi_strings(w, s, levels->n), mi_node_inherits(x, "ordered"), &no));
  return no;
}

// A list of vectors of one type, without attributes.
static uint32_t add_list (moxi_writer *w, const mi_node *x) {
  int       type = 0;
  size_t    n    = 0;
  uint64_t *off  = (uint64_t *) mi_alloc(x->n + 1, sizeof(uint64_t));
  uint8_t  *ok   = (uint8_t *)  mi_alloc(x->n / 8 + 1, 1);
  memset(ok, 0, x->n / 8 + 1);
  off[0] = 0;
  for (size_t k = 0; k < x->n; k++) {
    const mi_node *e = x->v.list[k];
    if (e->type != MI_T_NULL) {
      if ((type && e->type != type) || e->n_attr || !mi_is_atomic(e)) return MOXI_NONE;
      type = e->type;
      ok[k >> 3] |= (uint8_t) (1u << (k & 7));
      n += e->n;
    }
    off[k + 1] = n;
  }
  mi_node *all = mi_node_new(NULL, type ? type : MI_T_STRING, n);
  size_t   at  = 0, size = type == MI_T_DOUBLE ? sizeof(double) : type == MI_T_STRING ? sizeof(char *) : sizeof(int);
  for (size_t k = 0; k < x->n; k++) {
    const mi_node *e = x->v.list[k];
    if (e->type == MI_T_NULL || !e->n) continue;
    memcpy((char *) all->v.any + at * size, e->v.any, e->n * size);
    at += e->n;
  }
  moxi_array_spec s;
  uint32_t        no;
  memset(&s, 0, sizeof s);
  s.type        = MOXI_LIST;
  s.child_array = mi_moxi_column(w, all);
  s.length      = x->n;
  s.validity    = ok;
  s.data        = off;
  mi_moxi_ok(w, moxi_add_array(w, &s, &no));
  return no;
}

uint32_t mi_moxi_column (moxi_writer *w, const mi_node *x) {
  const mi_node *levels = mi_node_attr(x, "levels");
  if (mi_node_attr(x, "dim")) return MOXI_NONE;
  switch (x->type) {
    case MI_T_STRING:  return mi_moxi_strings(w, x->v.s, x->n);
    case MI_T_LOGICAL: return add_numbers(w, x, MOXI_L_NONE, 0);
    case MI_T_INTEGER:
      if (levels && levels->type == MI_T_STRING && levels->n < INT_MAX && mi_node_inherits(x, "factor")) return add_factor(w, x, levels);
      return add_numbers(w, x, MOXI_L_NONE, 0);
    case MI_T_DOUBLE:
      if (mi_node_inherits(x, "Date") && all_whole(x, INT_MAX)) return add_numbers(w, x, MOXI_L_DATE, 0);
      if (mi_node_inherits(x, "POSIXct")) return add_times(w, x, 1e6);
      return add_numbers(w, x, MOXI_L_NONE, 0);
    case MI_T_LIST:    return add_list(w, x);
  }
  return MOXI_NONE;
}


//======================================================
// A study.
//======================================================

// The names of the entries of an axis: `own`, or 1, 2, ..., n.
static const char *const *names_or_numbers (const mi_node *own, int n) {
  if (own) return own->v.s;
  const char **s = (const char **) mi_alloc((size_t) n + 1, sizeof(const char *));
  for (int k = 0; k < n; k++) s[k] = mi_text("%d", k + 1);
  return s;
}

static uint32_t add_axis (moxi_writer *w, const char *name, int is_feature, const char *const *ids, int n, const char *arg, const char *what) {
  int     *first;
  uint32_t no;
  for (int k = 0; k < n; k++) if (!ids[k] || !*ids[k]) mi_input_error(arg, NULL, "`%s` has a %s without a name, which a file can't hold.", arg, what);
  mi_match_names(ids, n, ids, n, &first);
  for (int k = 0; k < n; k++) if (first[k] != k) mi_input_error(arg, NULL, "`%s` has two %ss with the name \"%s\", which a file can't hold.", arg, what, ids[k]);
  mi_moxi_ok(w, moxi_add_axis(w, name, strlen(name), is_feature, mi_moxi_strings(w, ids, (size_t) n), &no));
  return no;
}

// Where each of the n entries `ids` is among the rows of `x` (from 0; -1:
// nowhere), by the rows' names, or in order.
static int *rows_for (const char *const *ids, int n, const mi_node *names, size_t n_rows, const char *arg, const char *what) {
  int *at;
  if (names && names->type == MI_T_STRING) {
    mi_match_names(ids, n, names->v.s, (int) names->n, &at);
    return at;
  }
  if (n_rows != (size_t) n) mi_input_error(arg, NULL, "`%s` has no row names, and %.0f rows for %d %ss.", arg, (double) n_rows, n, what);
  at = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  for (int k = 0; k < n; k++) at[k] = k;
  return at;
}

static void add_field (moxi_writer *w, uint32_t axis, const char *name, uint32_t array, uint32_t *no) {
  mi_moxi_ok(w, moxi_add_field(w, MOXI_OWNER_AXIS, axis, name, strlen(name), array, MOXI_NONE, no));
}

//======================================================
// The structural keys (moxi's specification, D15.3).
//======================================================
static const char *const KEY_NAMES[MI_N_KEYS] = { "subject", "time", "batch" };

MI_NORET static void same_column (const char *name, int a, int b) {
  mi_input_error("keys", NULL, "`keys`: the column \"%s\" can't be both the %s and the %s.", name, KEY_NAMES[a < b ? a : b], KEY_NAMES[a < b ? b : a]);
}

void mi_study_keys (const mi_node *keys, mi_study_t *s) {
  if (!keys || keys->type == MI_T_NULL) return;
  const mi_node *names = mi_node_attr(keys, "names");
  int            ok    = names && (keys->type == MI_T_STRING || keys->type == MI_T_LIST);
  for (size_t j = 0; ok && j < keys->n; j++) {
    const mi_node *v = keys->type == MI_T_LIST ? keys->v.list[j] : NULL;
    const char    *x = !v ? keys->v.s[j] : v->type == MI_T_STRING && v->n == 1 ? v->v.s[0] : NULL;
    int            k = 0;
    while (k < MI_N_KEYS && !(names->v.s[j] && strcmp(names->v.s[j], KEY_NAMES[k]) == 0)) k++;
    if (k == MI_N_KEYS || !x || !*x || s->key[k]) ok = 0; else s->key[k] = x;
  }
  if (!ok) mi_input_error("keys", NULL, "`keys` must be names of columns of `data`, called \"subject\", \"time\" and \"batch\", each once.");
  for (int a = 0; a < MI_N_KEYS; a++) for (int b = 0; b < a; b++) if (s->key[a] && s->key[b] && strcmp(s->key[a], s->key[b]) == 0) same_column(s->key[a], a, b);
}

int mi_moxi_key_fits (int key, const mi_node *x) {
  if (mi_node_attr(x, "dim")) return 0;
  if (x->type == MI_T_INTEGER || (key == MI_KEY_TIME && x->type == MI_T_DOUBLE)) return 1;
  return key != MI_KEY_TIME && (x->type == MI_T_STRING || (x->type == MI_T_DOUBLE && !mi_node_attr(x, "class")));
}

// Column `name` of `data`, or NULL.
static const mi_node *column_named (const mi_node *data, const char *name) {
  const mi_node *names = data ? mi_node_attr(data, "names") : NULL;
  for (size_t j = 0; name && names && j < names->n; j++) if (names->v.s[j] && strcmp(names->v.s[j], name) == 0) return data->v.list[j];
  return NULL;
}

// Ends the call when key k can't be column `name`, which is `x` (NULL: there is none).
static void check_key (int k, const char *name, const mi_node *x) {
  if (!x) mi_input_error("keys", NULL, "`keys`: the metadata of the samples has no column \"%s\".", name);
  if (mi_moxi_key_fits(k, x)) return;
  if (k == MI_KEY_SUBJECT) mi_input_error("keys", NULL, "`keys`: the column \"%s\" can't name subjects: it must be text, whole numbers or a factor.", name);
  if (k == MI_KEY_BATCH) mi_input_error("keys", NULL, "`keys`: the column \"%s\" can't name batches: it must be text, whole numbers or a factor.", name);
  mi_input_error("keys", NULL, "`keys`: the column \"%s\" has no times: it must be numbers, dates, or a factor whose levels are in order.", name);
}

// References to the entries `at` of an axis, from 0; -1 is a missing one.
static uint32_t add_refs (moxi_writer *w, const int *at, int n, uint32_t axis) {
  static const int none = -1;
  moxi_values v;
  uint32_t    no;
  memset(&v, 0, sizeof v);
  v.data    = at;
  v.type    = MOXI_INT32;
  v.missing = &none;
  mi_moxi_ok(w, moxi_add_values(w, &v, (uint64_t) n, MOXI_L_REF, axis, &no));
  return no;
}

// The field of the samples of `f` that is called so, or MOXI_NONE.
static uint32_t samples_field (moxi_file *f, const char *name) {
  return f ? moxi_find_field(f, MOXI_OWNER_AXIS, 0, name, strlen(name)) : MOXI_NONE;
}

// The column `x`, whose namesake in `from` refers to an axis (the site of each sample, say),
// as references to it, too; MOXI_NONE when that refers to none, or `x` has another value.
static uint32_t add_as_before (moxi_writer *w, const mi_node *x, const char *name, moxi_file *from) {
  static const mi_source_t src = { "data", "`data`", "" };
  uint32_t        no = samples_field(from, name);
  moxi_field      f;
  moxi_array_info of;
  moxi_axis       axis;
  if (no == MOXI_NONE || moxi_get_field(from, no, &f) != MOXI_OK || moxi_get_array(from, f.array, &of) != MOXI_OK || of.logical != MOXI_L_REF) return MOXI_NONE;
  if (x->type != MI_T_STRING && x->type != MI_T_INTEGER) return MOXI_NONE;
  moxi_get_axis(from, of.logical_param, &axis);
  const mi_node     *ids = mi_moxi_column_at(from, axis.ids_array, &src);
  const char *const *s   = mi_labels(x);
  int               *at, n = (int) x->n;
  mi_match_names(s, n, ids->v.s, (int) ids->n, &at);
  for (int i = 0; i < n; i++) if (at[i] < 0 && s[i] && *s[i]) return MOXI_NONE;
  return add_refs(w, at, n, of.logical_param);
}

// The n subjects `x` as references: to an axis of subjects of `from` that has all of them,
// else to a new one, in the order in which they come.
static uint32_t add_subjects (moxi_writer *w, const mi_node *x, moxi_file *from) {
  int                n = (int) x->n, *at = NULL, m = 0;
  const char *const *s = mi_labels(x);
  const char       **own = (const char **) mi_alloc((size_t) n + 1, sizeof(const char *));
  uint32_t           axis = MOXI_NONE;
  moxi_info          info;
  mi_names_t         taken = { NULL, 0, 0 };
  for (int i = 0; i < n; i++) own[i] = s[i] && *s[i] ? s[i] : NULL;
  if (from) moxi_get_info(from, &info);
  for (uint32_t a = 0; from && a < info.n_axes; a++) {
    static const mi_source_t src = { "data", "`data`", "" };
    moxi_axis r;
    moxi_get_axis(from, a, &r);
    mi_names_add(&taken, mi_text("%.*s", (int) r.name.len, r.name.ptr));
    if (axis != MOXI_NONE || !mi_moxi_is_subjects(from, a)) continue;
    const mi_node *ids = mi_moxi_column_at(from, r.ids_array, &src);
    int            all = 1;
    mi_match_names(own, n, ids->v.s, (int) ids->n, &at);
    for (int i = 0; i < n; i++) all &= at[i] >= 0 || !own[i];
    if (all) axis = a;
  }
  if (axis == MOXI_NONE) {
    const char **ids = (const char **) mi_alloc((size_t) n + 1, sizeof(const char *)), *name = "subject";
    int         *first, *entry = (int *) mi_alloc((size_t) n + 1, sizeof(int));
    mi_match_names(own, n, own, n, &first);
    at = (int *) mi_alloc((size_t) n + 1, sizeof(int));
    for (int i = 0; i < n; i++) {
      at[i] = -1;
      if (!own[i]) continue;
      if (first[i] == i) { entry[i] = m; ids[m++] = own[i]; }
      at[i] = entry[first[i]];
    }
    for (int k = 2; mi_names_find(&taken, name) >= 0; k++) name = mi_text("subject_%d", k);
    mi_moxi_ok(w, moxi_add_axis(w, name, strlen(name), 0, mi_moxi_strings(w, ids, (size_t) m), &axis));
  }
  else for (int i = 0; i < n; i++) if (!own[i]) at[i] = -1;
  return add_refs(w, at, n, axis);
}


//======================================================
// The metadata, the taxonomy and the tree.
//======================================================

// The values at `at`, with the class of a time, which mi_take() leaves out.
static mi_node *taken (const mi_node *x, const int *at, int n) {
  mi_node *out = mi_take(x, at, n);
  if (x->type == MI_T_DOUBLE && mi_node_inherits(x, "POSIXct")) mi_node_set_attr(mi_result_pool(), out, "class", mi_node_attr(x, "class"));
  return out;
}

// The names of batches: of whole numbers, a factor of these, in their order (a batch is a
// name in the format, too).
static const mi_node *batch_names (const mi_node *x) {
  if (mi_node_inherits(x, "factor") || !(x->type == MI_T_INTEGER || x->type == MI_T_DOUBLE)) return x;
  mi_factor_t g;
  mi_factor_read(x, "keys", &g);
  g.names = NULL;
  return mi_factor_node(&g);
}

// Whether column `name` is what key k of the study says.
static int is_key (const char *const key[MI_N_KEYS], int k, const char *name, const mi_node *x) {
  return key && key[k] && strcmp(name, key[k]) == 0 && mi_moxi_key_fits(k, x);
}

// An array of `f`, whose axes the writer has with the same numbers.
static uint32_t copy_array (moxi_writer *w, moxi_file *f, uint32_t number) {
  moxi_array      a;
  moxi_array_spec s;
  uint32_t        child = MOXI_NONE, no = MOXI_NONE;
  moxi_array_info info;
  moxi_get_array(f, number, &info);
  if (info.child_array != MOXI_NONE) child = copy_array(w, f, info.child_array);
  int rc = moxi_read_array(f, number, &a);
  if (rc == MOXI_E_NOMEM) mi_no_memory("Insufficient memory."); // # nocov
  if (rc != MOXI_OK) mi_error("moxi: %s.", moxi_errmsg(f)); // # nocov
  memset(&s, 0, sizeof s);
  s.type          = a.type;
  s.logical       = a.logical;
  s.flags         = a.flags;
  s.child_array   = child;
  s.logical_param = a.logical_param;
  s.length        = a.length;
  s.validity      = a.validity;
  s.data          = a.data;
  s.extra         = a.extra;
  rc = moxi_add_array(w, &s, &no);
  moxi_free_array(f, &a);
  mi_moxi_ok(w, rc);
  return no;
}

static void add_data (moxi_writer *w, uint32_t axis, const mi_node *data, const char *const *ids, int n, const char *const key[MI_N_KEYS], moxi_file *from) {
  const mi_node *names = mi_node_attr(data, "names"), *rows = mi_node_attr(data, "row.names");
  if (data->type != MI_T_LIST || !names || !data->n) return;
  size_t n_rows = data->v.list[0]->type == MI_T_LIST || !mi_node_attr(data->v.list[0], "dim") ? data->v.list[0]->n : rows ? rows->n : 0;
  int   *at     = rows_for(ids, n, rows, n_rows, "data", "sample");
  const char *const *unique = mi_make_unique(names->v.s, (int) data->n);
  for (size_t j = 0; j < data->n; j++) {
    const mi_node *x    = data->v.list[j];
    const char    *name = unique[j] && *unique[j] ? unique[j] : mi_text("V%d", (int) j + 1);
    uint32_t       no   = mi_node_attr(x, "dim") ? MOXI_NONE : add_as_before(w, taken(x, at, n), name, from), field;
    if (no == MOXI_NONE) no = mi_node_attr(x, "dim") ? MOXI_NONE
      : is_key(key, MI_KEY_SUBJECT, name, x) ? add_subjects(w, taken(x, at, n), from)
      : mi_moxi_column(w, taken(is_key(key, MI_KEY_BATCH, name, x) ? batch_names(x) : x, at, n));
    if (no == MOXI_NONE) { mi_warning("`data`: the column \"%s\" was left out: a file has no type for it.", name); continue; }
    add_field(w, axis, name, no, &field);
    // (The unit, the description: what the file says of the column that this one takes the place of.)
    uint32_t was = samples_field(from, name), first, count;
    if (was == MOXI_NONE) continue;
    moxi_attrs_of(from, MOXI_OWNER_FIELD, was, &first, &count);
    for (uint32_t k = first; k < first + count; k++) {
      moxi_attr a;
      moxi_get_attr(from, k, &a);
      mi_moxi_ok(w, moxi_add_attr(w, MOXI_OWNER_FIELD, field, a.key.ptr, a.key.len, copy_array(w, from, a.array), a.flags & MOXI_ATTR_SCALAR));
    }
  }
}

static void add_taxonomy (moxi_writer *w, uint32_t axis, const mi_node *tax, const char *const *ids, int n) {
  const mi_node *dim = mi_node_attr(tax, "dim"), *dn = mi_node_attr(tax, "dimnames");
  if (tax->type != MI_T_STRING || !dim || dim->n != 2) mi_input_error("taxonomy", NULL, "`taxonomy` must be a table of text, features by ranks.");
  int            rows = mi_int_of(dim, 0), p = mi_int_of(dim, 1);
  const mi_node *row  = dn ? dn->v.list[0] : NULL, *ranks = dn && dn->v.list[1]->type == MI_T_STRING ? dn->v.list[1] : NULL;
  int           *at   = rows_for(ids, n, row, (size_t) rows, "taxonomy", "feature");
  uint32_t      *field = (uint32_t *) mi_alloc((size_t) p + 1, sizeof(uint32_t));
  const char   **s     = (const char **) mi_alloc((size_t) n + 1, sizeof(const char *));
  if (!p) return;
  for (int j = 0; j < p; j++) {
    for (int i = 0; i < n; i++) {
      s[i] = at[i] < 0 ? NULL : tax->v.s[at[i] + (size_t) rows * (size_t) j];
      if (s[i] && !*s[i]) s[i] = NULL;
    }
    add_field(w, axis, ranks && ranks->v.s[j] && *ranks->v.s[j] ? ranks->v.s[j] : mi_text("Rank%d", j + 1), mi_moxi_strings(w, s, (size_t) n), &field[j]);
  }
  mi_moxi_ok(w, moxi_add_hierarchy(w, "taxonomy", 8, axis, field, NULL, (uint32_t) p, NULL));
}

// What a "phylo" has of a tree. NULL edges: it is none.
typedef struct {
  const int     *edge;      // E x 2, from 1
  const double  *length;    // Or NULL
  const mi_node *label;     // Of the inner nodes, or NULL
  double         root;      // The root's own length, or NaN
  const char   **tips;
  int            E, T, N;   // Edges, tips, inner nodes
} phylo_t;

static phylo_t phylo_of (const mi_node *tree) {
  phylo_t        p;
  const mi_node *edge = mi_node_get(tree, "edge"), *tip = mi_node_get(tree, "tip.label"), *len = mi_node_get(tree, "edge.length");
  const mi_node *root = mi_node_get(tree, "root.edge");
  memset(&p, 0, sizeof p);
  p.root = NAN;
  int inner = mi_int_of(mi_node_get(tree, "Nnode"), 0);
  if (!edge || !tip || !mi_integers(edge) || edge->n % 2 || edge->n / 2 >= INT_MAX || tip->n >= INT_MAX || inner < 1) return p;
  p.E    = (int) (edge->n / 2);
  p.T    = (int) tip->n;
  p.N    = inner;
  p.tips = mi_labels(tip);
  p.label = mi_node_get(tree, "node.label");
  if (p.label && p.label->n != (size_t) inner) p.label = NULL;
  if (len && len->n == (size_t) p.E) p.length = mi_doubles(len);
  if (root && root->n == 1 && mi_doubles(root)) p.root = mi_doubles(root)[0];
  if ((double) p.E != (double) p.T + p.N - 1) return p;
  p.edge = mi_integers(edge);
  return p;
}

// The tree over the axis of n entries, of which its tips are those at `at`: each node's
// parent, children before parents, as moxi numbers nodes. A tip that is no entry (-1) is left
// out, and with it the nodes that have no other below them; those with one branch left stay, so
// that all distances, those to the root among them, are as they were.
static uint32_t add_tree (moxi_writer *w, uint32_t axis, const char *name, const phylo_t *p, const int *at, int n) {

  int     all = p->T + p->N, *up = (int *) mi_alloc((size_t) all + 1, sizeof(int)), *over = (int *) mi_alloc((size_t) all + 1, sizeof(int));
  int    *left = (int *) mi_alloc((size_t) all + 1, sizeof(int)), *order = (int *) mi_alloc((size_t) all + 1, sizeof(int)), m = 0;
  for (int k = 0; k <= all; k++) { up[k] = -1; over[k] = -1; left[k] = 0; }
#define NOT_ONE() mi_input_error("tree", NULL, "`tree` is no tree that a file can hold: its edges don't join all of its nodes.")
  for (int e = 0; e < p->E; e++) {
    int a = p->edge[e], b = p->edge[e + p->E];
    if (a <= p->T || a > all || b < 1 || b > all || up[b] >= 0) NOT_ONE();
    up[b]   = a;
    over[b] = e;
    left[a]++;
  }
  // A node after all of its children: the inner ones, in the order in which they
  // are done, from the tips on.
  uint32_t *number = (uint32_t *) mi_alloc((size_t) all + 1, sizeof(uint32_t));
  for (int k = 0; k <= all; k++) number[k] = MOXI_NONE;
  for (int k = 1; k <= p->T; k++) if (at[k - 1] >= 0) number[k] = (uint32_t) at[k - 1];
  for (int k = 1; k <= p->T; k++)
    for (int b = up[k]; b > 0 && --left[b] == 0; b = up[b]) order[m++] = b;
  if (m != p->N) NOT_ONE();
#undef NOT_ONE
  int root = order[m - 1], n_below = 0;
  for (int k = 1; k <= p->T; k++) for (int b = at[k - 1] >= 0 ? up[k] : -1; b > 0 && number[b] == MOXI_NONE; b = up[b]) number[b] = 0;
  m = 0;
  for (int k = 0; k < p->N; k++) if (number[order[k]] == 0) { number[order[k]] = (uint32_t) (n + m); order[m++] = order[k]; }

  size_t       nodes  = (size_t) n + (size_t) m;
  const double na     = MI_NA_REAL;
  uint32_t    *parent = (uint32_t *) mi_alloc(nodes, sizeof(uint32_t));
  double      *length = (double *) mi_alloc(nodes, sizeof(double));
  for (size_t k = 0; k < nodes; k++) { parent[k] = MOXI_NONE; length[k] = na; }
  for (int k = 1; k <= all; k++) {
    if (number[k] == MOXI_NONE) continue;
    if (up[k] < 0) { if (!mi_isnan(p->root)) length[number[k]] = p->root; continue; }
    parent[number[k]] = number[up[k]];
    if (p->length) length[number[k]] = p->length[over[k]];
  }

  moxi_tree_spec t;
  moxi_values    v;
  memset(&t, 0, sizeof t);
  memset(&v, 0, sizeof v);
  t.name        = name;
  t.name_len    = strlen(t.name);
  t.axis        = axis;
  t.rooted      = 1;
  t.n_nodes     = nodes;
  t.length_array = t.label_array = t.support_array = MOXI_NONE;
  // (ape's rule: a root of three branches or more is none.)
  for (int e = 0; e < p->E; e++) n_below += p->edge[e] == root;
  if (n_below > 2 && mi_isnan(p->root)) t.rooted = 0;
  v.data = parent;
  v.type = v.store = MOXI_UINT32;
  mi_moxi_ok(w, moxi_add_values(w, &v, nodes, MOXI_L_NONE, 0, &t.parent_array));
  if (p->length || !mi_isnan(p->root)) {
    v.data    = length;
    v.type    = v.store = MOXI_FLOAT64;
    v.missing = &na;
    mi_moxi_ok(w, moxi_add_values(w, &v, nodes, MOXI_L_NONE, 0, &t.length_array));
  }
  if (p->label) {
    const char **own = mi_labels(p->label), **s = (const char **) mi_alloc((size_t) m, sizeof(const char *));
    for (int k = 0; k < m; k++) { s[k] = own[order[k] - p->T - 1]; if (s[k] && !*s[k]) s[k] = NULL; }
    t.label_array = mi_moxi_strings(w, s, (size_t) m);
  }
  uint32_t no;
  mi_moxi_ok(w, moxi_add_tree(w, &t, &no));
  return no;
}

// The cells of triplets in the order of compressed columns, those of one cell
// summed.
static void sort_triplets (const mi_table_t *t, int **offsets, int **rows, double **values, size_t *n) {
  size_t        N   = t->values->n, C = (size_t) t->n_cols, R = (size_t) t->n_rows;
  const int    *i   = t->i ? mi_integers(t->i) : NULL, *j = t->j ? mi_integers(t->j) : NULL;
  const double *x   = mi_doubles(t->values);
  size_t       *by  = (size_t *) mi_alloc(R + 2, sizeof(size_t)), *to = (size_t *) mi_alloc(C + 2, sizeof(size_t));
  size_t       *mid = (size_t *) mi_alloc(N + 1, sizeof(size_t)), *at = (size_t *) mi_alloc(N + 1, sizeof(size_t));
  memset(by, 0, (R + 2) * sizeof(size_t));
  memset(to, 0, (C + 2) * sizeof(size_t));
  if (!i || !j || !x || t->i->n != N || t->j->n != N) mi_input_error("counts", NULL, "`counts` is a sparse table whose parts don't fit each other.");
  for (size_t k = 0; k < N; k++) {
    int r = i[k] - t->base, c = j[k] - t->base;
    if (r < 0 || (size_t) r >= R || c < 0 || (size_t) c >= C) mi_input_error("counts", NULL, "`counts` is a sparse table with a cell outside of it.");
    by[r + 1]++;
    to[c + 1]++;
  }
  for (size_t r = 0; r < R; r++) by[r + 1] += by[r];
  for (size_t c = 0; c < C; c++) to[c + 1] += to[c];
  for (size_t k = 0; k < N; k++) mid[by[i[k] - t->base]++] = k;
  for (size_t k = 0; k < N; k++) at[to[j[mid[k]] - t->base]++] = mid[k];
  int    *p = (int *) mi_alloc(C + 1, sizeof(int)), *row = (int *) mi_alloc(N + 1, sizeof(int)), last_c = -1, last_r = -1;
  double *v = (double *) mi_alloc(N + 1, sizeof(double));
  size_t  m = 0;
  for (size_t c = 0; c <= C; c++) p[c] = 0;
  for (size_t k = 0; k < N; k++) {
    int r = i[at[k]] - t->base, c = j[at[k]] - t->base;
    if (r == last_r && c == last_c) { v[m - 1] += x[at[k]]; continue; }
    v[m]     = x[at[k]];
    row[m++] = r;
    p[c + 1]++;
    last_r = r;
    last_c = c;
  }
  for (size_t c = 0; c < C; c++) p[c + 1] += p[c];
  *offsets = p;
  *rows    = row;
  *values  = v;
  *n       = m;
}

static void add_counts (moxi_writer *w, const mi_study_t *s, const mi_table_t *t, int margin, uint32_t col_axis, const uint32_t *map, uint32_t *no) {

  const double     na = MI_NA_REAL;
  moxi_matrix_spec ms;
  moxi_cells       c;
  memset(&ms, 0, sizeof ms);
  memset(&c,  0, sizeof c);
  ms.name     = s->matrix;
  ms.name_len = strlen(s->matrix);
  ms.col_axis = col_axis;
  ms.row_map  = ms.col_map = MOXI_NONE;
  ms.n_rows   = (uint64_t) (margin == 1 ? t->n_rows : t->n_cols);
  ms.n_cols   = (uint64_t) (margin == 1 ? t->n_cols : t->n_rows);
  if (map) {
    moxi_values v;
    memset(&v, 0, sizeof v);
    v.data = map;
    v.type = v.store = MOXI_UINT32;
    mi_moxi_ok(w, moxi_add_values(w, &v, ms.n_cols, MOXI_L_NONE, 0, &ms.col_map));
  }

  c.by_column = margin == 1;
  int *p, *i;
  if (t->form == MI_TABLE_TRIPLETS) {
    double *x;
    size_t  n;
    sort_triplets(t, &p, &i, &x, &n);
    c.values.data    = x;
    c.values.type    = MOXI_FLOAT64;
    c.values.missing = &na;
    c.n_entries      = n;
    c.offsets        = p;
    c.indices        = i;
  }
  else {
    if (t->values->type != MI_T_DOUBLE && t->values->type != MI_T_INTEGER && t->values->type != MI_T_LOGICAL)
      mi_input_error("counts", NULL, "`counts` must be numeric.");
    c.values = numbers_of(t->values, &na, 0);
    if (t->form == MI_TABLE_CSC) {
      const int *own_p = t->p ? mi_integers(t->p) : NULL, *own_i = t->i ? mi_integers(t->i) : NULL;
      int        ok    = own_p && own_i && t->p->n == (size_t) t->n_cols + 1 && t->i->n == t->values->n && own_p[0] == 0 && (size_t) own_p[t->n_cols] == t->i->n;
      for (int k = 0; ok && k < t->n_cols; k++) ok = own_p[k] <= own_p[k + 1];
      if (!ok) mi_input_error("counts", NULL, "`counts` is a sparse table whose parts don't fit each other.");
      c.offsets   = own_p;
      c.indices   = own_i;
      c.n_entries = t->i->n;
    }
  }
  c.offsets_type = c.indices_type = MOXI_INT32;
  mi_moxi_ok(w, moxi_write_matrix(w, &ms, &c, no));
}

// 1 when the values are counts: whole, and none below 0.
static int are_counts (const mi_node *x) {
  if (x->type == MI_T_DOUBLE) {
    for (size_t k = 0; k < x->n; k++) if (!(x->v.d[k] >= 0 && x->v.d[k] == floor(x->v.d[k]))) return 0;
    return 1;
  }
  if (x->type != MI_T_INTEGER) return 0;
  for (size_t k = 0; k < x->n; k++) if (x->v.i[k] < 0) return 0;   // (NA, too.)
  return 1;
}

void mi_moxi_add_data (moxi_writer *w, uint32_t axis, const mi_node *data, const mi_node *ids, const char *const key[MI_N_KEYS], moxi_file *from) {
  add_data(w, axis, data, ids->v.s, (int) ids->n, key, from);
}

uint32_t mi_moxi_add_tree (moxi_writer *w, uint32_t axis, const char *name, const mi_node *tree, const mi_node *ids, mi_names_t *lost) {
  phylo_t p = phylo_of(tree);
  int    *tip, n = p.edge ? mi_match_names(p.tips, p.T, ids->v.s, (int) ids->n, &tip) : 0;
  if (!p.edge || n == p.T || (n && !lost)) return MOXI_NONE;
  for (int k = 0; n && k < p.T; k++) if (tip[k] < 0) mi_names_add(lost, p.tips[k]);
  return add_tree(w, axis, name, &p, tip, (int) ids->n);
}

void mi_moxi_add_taxonomy (moxi_writer *w, uint32_t axis, const mi_node *taxonomy, const mi_node *ids) { add_taxonomy(w, axis, taxonomy, ids->v.s, (int) ids->n); }

void mi_moxi_add_study (moxi_writer *w, const mi_study_t *s, mi_study_at_t *at) {

  at->samples = at->features = at->matrix = MOXI_NONE;
  mi_table_t         t;
  int                margin = 1, n = 0, D = 0;
  const char *const *ids = NULL, *const *features = NULL;
  memset(&t, 0, sizeof t);
  if (s->counts) {
    mi_table_read(s->counts, &t);
    if (t.form == MI_TABLE_NONE) mi_input_error("counts", NULL, "`counts` must be a table of numbers, with at least one sample and one feature.");
    margin   = t.margin ? t.margin : s->margin == 2 ? 2 : 1;
    n        = margin == 1 ? t.n_rows : t.n_cols;
    D        = margin == 1 ? t.n_cols : t.n_rows;
    ids      = names_or_numbers(mi_table_names(&t, margin), n);
    features = names_or_numbers(mi_table_names(&t, 3 - margin), D);
  }
  else if (s->data) {
    const mi_node *rows = mi_node_attr(s->data, "row.names");
    if (s->samples) rows = s->samples;
    n   = rows ? (int) rows->n : 0;
    ids = names_or_numbers(rows && rows->type == MI_T_STRING ? rows : NULL, n);
  }

  // The features, then the tips that the table lacks.
  phylo_t   p;
  int      *tip = NULL, all = D;
  uint32_t *map = NULL;
  memset(&p, 0, sizeof p);
  if (s->tree && s->counts) {
    p = phylo_of(s->tree);
    if (!p.edge) mi_input_error("tree", NULL, "`tree` is no tree that a file can hold.");
    mi_match_names(p.tips, p.T, features, D, &tip);
    for (int k = 0; k < p.T; k++) if (tip[k] < 0) tip[k] = all++;
    if (all > D) {
      const char **more = (const char **) mi_alloc((size_t) all, sizeof(const char *));
      memcpy(more, features, (size_t) D * sizeof(const char *));
      for (int k = 0; k < p.T; k++) if (tip[k] >= D) more[tip[k]] = p.tips[k];
      features = more;
      map = (uint32_t *) mi_alloc((size_t) D, sizeof(uint32_t));
      for (int k = 0; k < D; k++) map[k] = (uint32_t) k;
    }
  }

  at->samples = add_axis(w, "sample", 0, ids, n, s->counts ? "counts" : "data", "sample");
  for (int k = 0; k < MI_N_KEYS; k++) if (s->key[k]) check_key(k, s->key[k], column_named(s->data, s->key[k]));
  if (s->data) add_data(w, at->samples, s->data, ids, n, s->key, NULL);
  for (int k = 0; k < MI_N_KEYS; k++) if (s->key[k]) mi_moxi_text(w, MOXI_OWNER_FILE, 0, MI_KEY_ATTR[k], s->key[k]);
  if (!s->counts) return;
  at->features = add_axis(w, "feature", 1, features, all, map ? "tree" : "counts", "feature");
  if (s->taxonomy) add_taxonomy(w, at->features, s->taxonomy, features, all);
  add_counts(w, s, &t, margin, at->features, map, &at->matrix);
  if (are_counts(t.values)) mi_moxi_text(w, MOXI_OWNER_MATRIX, at->matrix, "value_type", "count");
  if (p.edge) (void) add_tree(w, at->features, "phylogeny", &p, tip, all);
}

// All of a file, with the keys that `s` gives. One is the file's own, unless that says
// something else already or another table has a column of this name: then it is the
// samples'.
moxi_file *mi_moxi_with_keys (moxi_file *f, const mi_study_t *s) {
  static const mi_source_t src = { "keys", "`keys`", "" };
  static const int NUMBER[MI_N_KEYS] = { MOXI_KEY_SUBJECT, MOXI_KEY_TIME, MOXI_KEY_BATCH };
  moxi_object    drop[3 * MI_N_KEYS];
  uint8_t        owner[MI_N_KEYS] = { MOXI_OWNER_FILE, MOXI_OWNER_FILE, MOXI_OWNER_FILE };
  const mi_node *subjects = NULL, *batches = NULL;
  moxi_change    change;
  moxi_info      info;
  uint32_t       n = 0;
  moxi_get_info(f, &info);
  for (int k = 0; k < MI_N_KEYS; k++) {
    const char *name = s->key[k];
    if (!name) continue;
    uint32_t       field = moxi_find_field(f, MOXI_OWNER_AXIS, 0, name, strlen(name)), a, other;
    moxi_field     fd;
    moxi_array_info of;
    const mi_node *x = NULL;
    if (field != MOXI_NONE) { moxi_get_field(f, field, &fd); x = mi_moxi_column_at(f, fd.array, &src); }
    check_key(k, name, x);
    for (int j = 0; j < MI_N_KEYS; j++) if (j != k && !s->key[j] && moxi_axis_key(f, 0, NUMBER[j], &other) == MOXI_OK && other == field) same_column(name, j, k);
    if ((a = moxi_find_attr(f, MOXI_OWNER_AXIS, 0, MI_KEY_ATTR[k], strlen(MI_KEY_ATTR[k]))) != MOXI_NONE) { drop[n].kind = MOXI_ATTRIBUTE; drop[n++].number = a; }
    if ((a = moxi_find_attr(f, MOXI_OWNER_FILE, 0, MI_KEY_ATTR[k], strlen(MI_KEY_ATTR[k]))) != MOXI_NONE) {
      moxi_attr      at;
      moxi_get_attr(f, a, &at);
      const mi_node *was = mi_moxi_values(f, at.array, MI_T_STRING);
      if (was && was->n == 1 && was->v.s[0] && strcmp(was->v.s[0], name) == 0) { drop[n].kind = MOXI_ATTRIBUTE; drop[n++].number = a; }
      else owner[k] = MOXI_OWNER_AXIS;
    }
    else for (uint32_t j = 1; j < info.n_axes; j++) if (moxi_find_field(f, MOXI_OWNER_AXIS, j, name, strlen(name)) != MOXI_NONE) owner[k] = MOXI_OWNER_AXIS;
    if (k == MI_KEY_BATCH && batch_names(x) != x) { batches = batch_names(x); drop[n].kind = MOXI_OWNER_FIELD; drop[n++].number = field; }
    // (A column that refers to an axis, whichever, stays as it is.)
    if (k == MI_KEY_SUBJECT && !(moxi_get_array(f, fd.array, &of) == MOXI_OK && of.logical == MOXI_L_REF)) { subjects = x; drop[n].kind = MOXI_OWNER_FIELD; drop[n++].number = field; }
  }
  moxi_writer *w = mi_moxi_new();
  memset(&change, 0, sizeof change);
  change.drop   = drop;
  change.n_drop = n;
  mi_moxi_ok(w, moxi_add_dataset(w, f, &change));
  if (subjects) add_field(w, 0, s->key[MI_KEY_SUBJECT], add_subjects(w, subjects, f), NULL);
  if (batches)  add_field(w, 0, s->key[MI_KEY_BATCH], mi_moxi_column(w, batches), NULL);
  for (int k = 0; k < MI_N_KEYS; k++) if (s->key[k]) mi_moxi_text(w, owner[k], 0, MI_KEY_ATTR[k], s->key[k]);
  return mi_moxi_finish(w);
}


//======================================================
// BIOM.
//======================================================
static int put_text (void *ctx, const void *buf, size_t n) {
  const mi_out_t *out = (const mi_out_t *) ctx;
  out->put(out->ctx, (const char *) buf, n);
  return 0;
}

void mi_biom_write (const mi_out_t *out, moxi_file *f, uint32_t matrix, int table, double date) {
  char              why[512] = "";
  int64_t           when     = (int64_t) date;
  moxi_biom_options opt;
  moxi_sink         sink = { put_text, (void *) out };
  memset(&opt, 0, sizeof opt);
  opt.allocator    = mi_moxi_memory();
  opt.errbuf       = why;
  opt.errbuf_size  = sizeof why;
  opt.form         = table ? MOXI_BIOM_TABLE : MOXI_BIOM_JSON;
  opt.generated_by = mi_program();
  opt.date         = &when;
  int rc = moxi_write_biom(f, matrix, &opt, &sink);
  if (rc == MOXI_E_NOMEM) mi_no_memory("Insufficient memory."); // # nocov
  if (rc != MOXI_OK) mi_input_error("counts", NULL, "The table can't be written as a BIOM file: %s.", why);
}


//======================================================
// moxi files.
//======================================================
void mi_moxi_save (const mi_out_t *out, const char *path, moxi_file *f, double date) {
  char                why[512] = "";
  moxi_writer        *w;
  moxi_sink           sink = { put_text, (void *) out };
  moxi_writer_options opt;
  moxi_writer_options_init(&opt);
  opt.allocator   = mi_moxi_memory();
  opt.errbuf      = why;
  opt.errbuf_size = sizeof why;
  int rc = out ? moxi_writer_open(&sink, &opt, &w) : moxi_writer_open_path(path, &opt, &w);
  if (rc != MOXI_OK) mi_error("\"%s\" can't be written: %s.", out ? "-" : path, why);
  mi_moxi_keep_writer(w);
  rc = moxi_add_dataset(w, f, NULL);
  if (rc == MOXI_OK) rc = moxi_set_file_written(w, (int64_t) date);
  if (rc == MOXI_OK) rc = moxi_set_file_writer(w, mi_moxi_program());
  if (rc == MOXI_OK) rc = moxi_writer_finish(w);
  if (rc != MOXI_OK) mi_error("\"%s\" can't be written: %s.", out ? "-" : path, moxi_writer_errmsg(w)); // # nocov
}
