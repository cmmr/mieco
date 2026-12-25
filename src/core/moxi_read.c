// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The parts of a moxi file (moxi_read.h). What an array's values become
// (numbers(), storage(), narrow(), read_array()) follows moxi's R package, r/src/
// moxi_r_read.c of github.com/cmmr/moxi (MIT, Copyright (c) 2026 moxi authors;
// its licence is in moxi/LICENSE.txt and inst/COPYRIGHTS); the rest is
// R/moxi_object.r's.

#include "moxi_read.h"
#include "frame.h"
#include "frame_data.h"
#include "moxi/moxi.h"

// The library's memory is safe_malloc()'s, a few blocks at a time, so that
// whatever ends the call frees it. Zstandard's own, a decoder, is freed when the
// file is closed, which bad() does before every error raised here.
#define MOST_BLOCKS 256

static void *lib_alloc   (void *ctx, size_t size) { (void) ctx; return safe_malloc(size ? size : 1); }
static void  lib_release (void *ctx, void *ptr)   { (void) ctx; free_one(ptr); }

typedef struct {
  moxi_file          *f;
  const mi_source_t  *src;
  moxi_info           info;
  moxi_matrix         m;
  uint32_t            number;     // The matrix's.
  uint32_t            axis[2];    // Of its rows and columns.
  const char        **ids[2];     // Their names,
  int                *entry[2];   // ... and where each is in its axis (NULL: in order).
  int                 n[2];
} reader_t;

// Closes the file and ends the call with an input error.
MI_NORET static void bad (const reader_t *r, const char *msg) {
  const char *arg = r->src->arg;
  moxi_close(r->f);
  mi_input_error(arg, NULL, "%s", msg);
}

#define NO_ROOM(r) bad(r, mi_text("Can't read %s (\"%s\"): it holds more than mieco can take.", (r)->src->label, (r)->src->file))

MI_NORET static void cant_read (const reader_t *r, int rc, const char *why) {
  const char *msg = mi_text("Can't read %s (\"%s\"): %s: %s.", r->src->label, r->src->file, moxi_strerror(rc), why);
  if (rc == MOXI_E_NOMEM) { moxi_close(r->f); mi_error("%s", msg); } // # nocov
  bad(r, msg);
}

static void ok (const reader_t *r, int rc) {
  if (rc != MOXI_OK) cant_read(r, rc, moxi_errmsg(r->f));
}

static int int_of (const reader_t *r, uint64_t n) {
  if (n > INT_MAX) NO_ROOM(r);
  return (int) n;
}

static const char *text_of (const reader_t *r, moxi_str s) {
  char *out = (char *) mi_alloc((size_t) s.len + 1, 1);
  if (s.len) memcpy(out, s.ptr, s.len);
  out[s.len] = '\0';
  if (strlen(out) != s.len) bad(r, mi_text("%s: the file \"%s\" has text with a NUL inside.", r->src->label, r->src->file));
  return out;
}


//======================================================
// Arrays as nodes: mxr_vector() of moxi's R package,
// without what mieco has no use for.
//======================================================
static mi_node *read_array (const reader_t *r, uint32_t number);

static mi_node *numbers (const reader_t *r, const moxi_array *a, int type) {
  static const int na_int = MI_NA_INT;
  const double     na     = MI_NA_REAL;
  int              n      = int_of(r, a->length);
  mi_node         *x      = mi_node_new(NULL, type, (size_t) n);
  int rc = type == MI_T_DOUBLE ? moxi_array_copy(a, MOXI_FLOAT64, x->v.d, &na) : moxi_array_copy(a, MOXI_INT32, x->v.i, &na_int);
  if (rc == MOXI_E_RANGE && type == MI_T_INTEGER) return numbers(r, a, MI_T_DOUBLE);
  ok(r, rc);
  return x;
}

// The type to try first for numbers of a type of the file's.
static int storage (uint8_t type) {
  if (type == MOXI_BOOL) return MI_T_LOGICAL;
  return type >= MOXI_FLOAT32 || type == MOXI_INT64 || type == MOXI_UINT64 ? MI_T_DOUBLE : MI_T_INTEGER;
}

// Doubles that were integers of 64 bits, as integers when all of them fit.
static mi_node *narrow (mi_node *x, uint8_t type) {
  if (type != MOXI_INT64 && type != MOXI_UINT64) return x;
  for (size_t k = 0; k < x->n; k++) if (x->v.d[k] <= INT_MIN || x->v.d[k] > INT_MAX) return x;
  mi_node *out = mi_node_new(NULL, MI_T_INTEGER, x->n);
  for (size_t k = 0; k < x->n; k++) out->v.i[k] = mi_isnan(x->v.d[k]) ? MI_NA_INT : (int) x->v.d[k];
  return out;
}

static mi_node *strings (const reader_t *r, const moxi_array *a) {
  int      n = int_of(r, a->length);
  mi_node *x = mi_node_new(NULL, MI_T_STRING, (size_t) n);
  for (int k = 0; k < n; k++) {
    moxi_str s;
    if (!MOXI_IS_VALID(a, (uint64_t) k)) continue;
    ok(r, moxi_array_string(a, (uint64_t) k, &s));
    x->v.s[k] = text_of(r, s);
  }
  return x;
}

static void set_class (mi_node *x, const char *a, const char *b) {
  mi_node *cls = mi_node_new(NULL, MI_T_STRING, b ? 2 : 1);
  cls->v.s[0] = a;
  if (b) cls->v.s[1] = b;
  mi_node_set_attr(NULL, x, "class", cls);
}

static mi_node *read_array (const reader_t *r, uint32_t number) {

  moxi_array a;
  mi_node   *x;
  ok(r, moxi_read_array(r->f, number, &a));
  int n = int_of(r, a.length);

  if (a.logical == MOXI_L_ENUM) {
    x = numbers(r, &a, MI_T_INTEGER);
    for (int k = 0; k < n; k++) if (x->v.i[k] != MI_NA_INT) x->v.i[k]++;
    mi_node_set_attr(NULL, x, "levels", read_array(r, a.child_array));
    if (a.flags & MOXI_ARRAY_ORDERED) set_class(x, "ordered", "factor"); else set_class(x, "factor", NULL);
  }
  else if (a.logical == MOXI_L_DATE) {
    x = numbers(r, &a, MI_T_DOUBLE);
    set_class(x, "Date", NULL);
  }
  else if (a.logical == MOXI_L_DATETIME) {
    const int64_t *us = (const int64_t *) a.data;
    x = mi_node_new(NULL, MI_T_DOUBLE, (size_t) n);
    for (int k = 0; k < n; k++) x->v.d[k] = MOXI_IS_VALID(&a, (uint64_t) k) ? (double) us[k] / 1e6 : MI_NA_REAL;
    set_class(x, "POSIXct", "POSIXt");
    mi_node_set_attr(NULL, x, "tzone", mi_node_string(NULL, "UTC"));
  }
  else if (a.logical == MOXI_L_REF) {
    // Numbers of entries of an axis, as the entries' names: moxi_value().
    moxi_axis axis;
    ok(r, moxi_get_axis(r->f, a.logical_param, &axis));
    mi_node *at = numbers(r, &a, MI_T_INTEGER), *ids = read_array(r, axis.ids_array);
    x = mi_node_new(NULL, MI_T_STRING, (size_t) n);
    for (int k = 0; k < n; k++)
      if (at->type == MI_T_INTEGER && at->v.i[k] != MI_NA_INT && at->v.i[k] >= 0 && (size_t) at->v.i[k] < ids->n) x->v.s[k] = ids->v.s[at->v.i[k]];
  }
  else if (a.type == MOXI_STRING) x = strings(r, &a);
  else if (a.type == MOXI_LIST) {
    const uint64_t *off   = (const uint64_t *) a.data;
    mi_node        *child = read_array(r, a.child_array);
    x = mi_node_new(NULL, MI_T_LIST, (size_t) n);
    for (int k = 0; k < n; k++) {
      if (!MOXI_IS_VALID(&a, (uint64_t) k)) continue;   // NULL
      int  m  = (int) (off[k + 1] - off[k]);
      int *at = (int *) mi_alloc((size_t) m + 1, sizeof(int));
      for (int j = 0; j < m; j++) at[j] = (int) off[k] + j;
      x->v.list[k] = mi_take(child, at, m);
    }
  }
  else x = narrow(numbers(r, &a, storage(a.type)), a.type);

  moxi_free_array(r->f, &a);
  return x;
}


//======================================================
// The file, and the matrix to use: moxi_matrix_name().
//======================================================
static const char *name_of (const reader_t *r, uint32_t number) {
  moxi_matrix m;
  moxi_get_matrix(r->f, number, &m);
  return text_of(r, m.name);
}

static const char *names_of (const reader_t *r) {
  const char *all = "";
  for (uint32_t k = 0; k < r->info.n_matrices; k++) all = mi_text("%s%s\"%s\"", all, k ? ", " : "", name_of(r, k));
  return all;
}

static void open_file (reader_t *r, const char *bytes, size_t n) {
  char              why[256] = "";
  moxi_open_options opt;
  memset(&opt, 0, sizeof opt);
  opt.allocator.alloc   = lib_alloc;
  opt.allocator.release = lib_release;
  opt.errbuf            = why;
  opt.errbuf_size       = sizeof why;
  int rc = bytes ? moxi_open_memory(bytes, n, &opt, &r->f) : moxi_open_path(r->src->file, &opt, &r->f);
  if (rc != MOXI_OK) cant_read(r, rc, why);
  ok(r, moxi_validate(r->f));
  moxi_get_info(r->f, &r->info);
}

static void choose_matrix (reader_t *r, const char *matrix) {

  const mi_source_t *src = r->src;
  if (matrix) {
    r->number = moxi_find_matrix(r->f, matrix, strlen(matrix));
    if (r->number == MOXI_NONE)
      bad(r, mi_text("%s has no matrix \"%s\". %s%s%s", src->label, matrix, r->info.n_matrices ? "It has: " : "It has none.",
                     r->info.n_matrices ? names_of(r) : "", r->info.n_matrices ? "." : ""));
  }
  else if (!r->info.n_matrices) bad(r, mi_text("%s: the file \"%s\" has no matrices.", src->label, src->file));
  else if (moxi_default_matrix(r->f, &r->number) != MOXI_OK)
    bad(r, mi_text("%s: the file \"%s\" has %u matrices and names none to use: %s. Name one, as in \"%s::%s\".",
                   src->label, src->file, (unsigned) r->info.n_matrices, names_of(r), src->file, name_of(r, 0)));
  ok(r, moxi_get_matrix(r->f, r->number, &r->m));
}


//======================================================
// The metadata: moxi_data().
//======================================================
typedef struct {
  const char **name;
  mi_node    **x;
  int          n;
} columns_t;

// The fields of an owner, the values of the entries `at` (NULL: all).
static void add_fields (const reader_t *r, uint8_t owner_type, uint32_t owner, const int *at, int n, const char *prefix, columns_t *c) {
  uint32_t first, count;
  moxi_fields_of(r->f, owner_type, owner, &first, &count);
  int before = c->n;
  for (uint32_t k = first; k < first + count; k++) {
    moxi_field f;
    ok(r, moxi_get_field(r->f, k, &f));
    const char *name = text_of(r, f.name);
    mi_node    *x    = read_array(r, f.array);
    if (at) x = mi_take(x, at, n);
    for (int j = 0; j < before && prefix; j++) if (strcmp(c->name[j], name) == 0) { name = mi_text("%s.%s", prefix, name); break; }
    c->name[c->n] = name;
    c->x[c->n++]  = x;
  }
}

static int is_taken (const columns_t *c, int n, const char *name) {
  for (int k = 0; k < n; k++) if (strcmp(c->name[k], name) == 0) return 1;
  return 0;
}

static mi_node *read_data (const reader_t *r, const char *matrix, int side) {

  uint8_t   own_type = side == 0 ? MOXI_OWNER_MATRIX_ROWS : MOXI_OWNER_MATRIX_COLS;
  uint32_t  first, shared, own;
  columns_t c = { NULL, NULL, 0 };
  moxi_fields_of(r->f, MOXI_OWNER_AXIS, r->axis[side], &first, &shared);
  moxi_fields_of(r->f, own_type, r->number, &first, &own);
  if (!shared && !own) return NULL;
  c.name = (const char **) mi_alloc((size_t) shared + own + 1, sizeof(const char *));
  c.x    = (mi_node **)    mi_alloc((size_t) shared + own + 1, sizeof(mi_node *));
  add_fields(r, MOXI_OWNER_AXIS, r->axis[side], r->entry[side], r->n[side], NULL, &c);
  add_fields(r, own_type, r->number, NULL, r->n[side], matrix, &c);

  // make.unique(): a name that is there already gets .1, .2, ...
  for (int k = 0; k < c.n; k++) {
    if (!is_taken(&c, k, c.name[k])) continue; // # nocov start: a name that has a matrix's name and a point in it
    const char *name = c.name[k];
    c.name[k] = "";
    for (int j = 1; !*c.name[k]; j++) {
      const char *next = mi_text("%s.%d", name, j);
      if (!is_taken(&c, c.n, next)) c.name[k] = next;
    }
  } // # nocov end

  mi_node *df = mi_node_new(NULL, MI_T_LIST, (size_t) c.n);
  for (int k = 0; k < c.n; k++) df->v.list[k] = c.x[k];
  mi_node_set_attr(NULL, df, "names",     mi_node_wrap(NULL, MI_T_STRING, c.name, (size_t) c.n));
  mi_node_set_attr(NULL, df, "row.names", mi_node_wrap(NULL, MI_T_STRING, r->ids[side], (size_t) r->n[side]));
  mi_node_set_attr(NULL, df, "class",     mi_node_string(NULL, "data.frame"));
  return df;
}


//======================================================
// The cells: moxi_counts().
//======================================================
static mi_node *read_counts (const reader_t *r, int margin) {

  if ((double) r->n[0] * r->n[1] > INT_MAX) NO_ROOM(r);
  size_t           cells = (size_t) r->n[0] * (size_t) r->n[1];
  static const int na_int = MI_NA_INT;
  const double     na     = MI_NA_REAL;
  int              type   = storage(r->m.elem_type) == MI_T_DOUBLE ? MI_T_DOUBLE : MI_T_INTEGER, rc;
  mi_node         *x;
  for (;;) {
    x = mi_node_new(NULL, type, cells);
    moxi_dense d;
    memset(&d, 0, sizeof d);
    d.type      = type == MI_T_DOUBLE ? MOXI_FLOAT64 : MOXI_INT32;
    d.missing   = type == MI_T_DOUBLE ? (const void *) &na : (const void *) &na_int;
    d.data      = x->v.any;
    d.by_column = 1;
    rc = moxi_read_matrix_dense(r->f, r->number, 0, MOXI_ALL, &d);
    if (rc != MOXI_E_RANGE || type == MI_T_DOUBLE) break;
    type = MI_T_DOUBLE;   // An integer that an int doesn't hold.
  }
  ok(r, rc);
  x = narrow(x, r->m.elem_type);

  mi_node *dim = mi_node_new(NULL, MI_T_INTEGER, 2), *dn = mi_node_new(NULL, MI_T_LIST, 2);
  for (int k = 0; k < 2; k++) {
    dim->v.i[k] = r->n[k];
    if (r->n[k]) dn->v.list[k] = mi_node_wrap(NULL, MI_T_STRING, r->ids[k], (size_t) r->n[k]);
  }
  mi_node_set_attr(NULL, x, "dim", dim);
  mi_node_set_attr(NULL, x, "dimnames", dn);
  mi_node_set_attr(NULL, x, ".margin", mi_node_integer(NULL, margin));
  return x;
}


//======================================================
// Trees and classifications: moxi_pick(). The one of the
// axis with the usual name, else the only one.
//======================================================
static uint32_t pick (const reader_t *r, uint32_t axis, int trees, const char **several) {
  const char  *usual = trees ? "phylogeny" : "taxonomy";
  uint32_t     n     = trees ? r->info.n_trees : r->info.n_hierarchies, hit = MOXI_NONE;
  int          found = 0;
  const char **names = (const char **) mi_alloc((size_t) n + 1, sizeof(const char *));
  *several = NULL;
  for (uint32_t k = 0; k < n; k++) {
    moxi_tree      t;
    moxi_hierarchy h;
    if (trees) moxi_get_tree(r->f, k, &t); else moxi_get_hierarchy(r->f, k, &h);
    if ((trees ? t.axis : h.axis) != axis) continue;
    const char *name = text_of(r, trees ? t.name : h.name);
    if (strcmp(name, usual) == 0) return k;
    names[found++] = name;
    hit = k;
  }
  if (found <= 1) return hit;
  *several = mi_text("The features have %d %ss and none is named \"%s\", so none was used: %s.", found, trees ? "tree" : "classification", usual, mi_name_list(names, found));
  return MOXI_NONE;
}

static mi_node *read_taxonomy (const reader_t *r, int side, const char **several) {

  uint32_t k = pick(r, r->axis[side], 0, several);
  if (k == MOXI_NONE) return NULL;
  moxi_hierarchy h;
  ok(r, moxi_get_hierarchy(r->f, k, &h));
  int          n     = r->n[side], p = int_of(r, h.n_levels);
  const char **ranks = (const char **) mi_alloc((size_t) p + 1, sizeof(const char *));
  if ((double) n * p > INT_MAX) NO_ROOM(r);
  mi_node *out = mi_node_new(NULL, MI_T_STRING, (size_t) n * (size_t) p);
  for (int j = 0; j < p; j++) {
    moxi_level level;
    moxi_field f;
    ok(r, moxi_get_level(r->f, h.first_level + (uint32_t) j, &level));
    ok(r, moxi_get_field(r->f, level.field, &f));
    ranks[j] = text_of(r, f.name);
    const char **text = mi_labels(read_array(r, f.array));
    for (int i = 0; i < n; i++) out->v.s[i + (size_t) n * (size_t) j] = text[r->entry[side] ? r->entry[side][i] : i];
  }
  mi_node *dim = mi_node_new(NULL, MI_T_INTEGER, 2), *dn = mi_node_new(NULL, MI_T_LIST, 2);
  dim->v.i[0]   = n;
  dim->v.i[1]   = p;
  dn->v.list[0] = mi_node_wrap(NULL, MI_T_STRING, r->ids[side], (size_t) n);
  dn->v.list[1] = mi_node_wrap(NULL, MI_T_STRING, ranks, (size_t) p);
  mi_node_set_attr(NULL, out, "dim", dim);
  mi_node_set_attr(NULL, out, "dimnames", dn);
  return out;
}


//======================================================
// A stored tree as read_tree() numbers its trees:
// moxi_phylo(). The edges in preorder, the tips 1 .. K
// and the inner nodes K + 1 .. in the order of their
// edges. The file has each node's parent alone, and no
// order of siblings: they come in the order of their
// first tips among the entries of the axis.
//======================================================
typedef struct { int node, parent, first; } child_t;

static int by_parent (const void *a, const void *b) {
  const child_t *x = (const child_t *) a, *y = (const child_t *) b;
  if (x->parent != y->parent) return x->parent > y->parent ? -1 : 1;
  return x->first < y->first ? -1 : x->first > y->first;
}

// Doubles of an array that may be absent.
static const double *doubles_or_null (const reader_t *r, uint32_t number) {
  return number == MOXI_NONE ? NULL : mi_doubles(read_array(r, number));
}

static mi_node *read_tree_of (const reader_t *r, int side, const char **several) {

  uint32_t k = pick(r, r->axis[side], 1, several);
  if (k == MOXI_NONE) return NULL;
  moxi_tree t;
  moxi_axis axis;
  ok(r, moxi_get_tree(r->f, k, &t));
  ok(r, moxi_get_axis(r->f, t.axis, &axis));
  int n = int_of(r, axis.length), nodes = int_of(r, t.n_nodes), root = nodes - 1;
  if (nodes <= n) return NULL;   // No entry is in the tree.

  moxi_array a;
  size_t     N      = (size_t) nodes;
  int       *parent = (int *) mi_alloc(N, sizeof(int)), *first = (int *) mi_alloc(N, sizeof(int)), *size = (int *) mi_alloc(N, sizeof(int));
  int       *row    = (int *) mi_alloc(N, sizeof(int)), *last  = (int *) mi_alloc(N, sizeof(int)), *number = (int *) mi_alloc(N, sizeof(int));
  int       *at     = (int *) mi_alloc(N, sizeof(int));
  ok(r, moxi_read_array(r->f, t.parent_array, &a));
  for (int i = 0; i < nodes; i++) {
    uint32_t p = ((const uint32_t *) a.data)[i];
    parent[i] = p == MOXI_NONE ? -1 : (int) p;
  }
  moxi_free_array(r->f, &a);

  // Children before parents: each clade's first tip, and its number of edges,
  // its own included.
  int E = 0;
  for (int i = 0; i < nodes; i++) { first[i] = i < n ? i : nodes; size[i] = 1; last[i] = 0; row[i] = 0; }
  for (int i = 0; i < nodes; i++) {
    int p = parent[i];
    if (p < 0) continue;
    if (first[i] < first[p]) first[p] = first[i];
    size[p] += size[i];
    E++;
  }

  // Parents before children: each edge's row, so that a clade's edges are a run
  // of rows after its own. `last`: the last row used so far in a clade.
  child_t *child = (child_t *) mi_alloc((size_t) E + 1, sizeof(child_t));
  E = 0;
  for (int i = 0; i < nodes; i++) if (parent[i] >= 0) { child_t c = { i, parent[i], first[i] }; child[E++] = c; }
  qsort(child, (size_t) E, sizeof(child_t), by_parent);
  for (int c = 0; c < E; c++) {
    int i = child[c].node, p = child[c].parent;
    row[i]   = last[i] = last[p] + 1;
    last[p] += size[i];
    at[row[i] - 1] = i;
  }

  int tips = 0, inner = 0;
  for (int e = 0; e < E; e++) tips += at[e] < n;
  number[root] = tips + ++inner;
  for (int e = 0, tip = 0; e < E; e++) number[at[e]] = at[e] < n ? ++tip : tips + ++inner;

  const double *len   = doubles_or_null(r, t.length_array), *support = NULL;
  mi_node      *label = t.label_array == MOXI_NONE ? NULL : read_array(r, t.label_array);
  if (!label) support = doubles_or_null(r, t.support_array);
  const char  **ids   = (const char **) read_array(r, axis.ids_array)->v.s;

  mi_node *edge = mi_node_new(NULL, MI_T_INTEGER, 2 * (size_t) E), *dim = mi_node_new(NULL, MI_T_INTEGER, 2);
  mi_node *tip  = mi_node_new(NULL, MI_T_STRING, (size_t) tips), *length = mi_node_new(NULL, MI_T_DOUBLE, (size_t) E);
  mi_node *node = mi_node_new(NULL, MI_T_STRING, (size_t) inner);
  int      has_length = 0, has_label = 0;
  dim->v.i[0] = E;
  dim->v.i[1] = 2;
  mi_node_set_attr(NULL, edge, "dim", dim);
#define LENGTH(i) (mi_isnan(len[i]) ? 0 : len[i])
  for (int e = 0; e < E; e++) {
    int i = at[e];
    edge->v.i[e]     = number[parent[i]];
    edge->v.i[e + E] = number[i];
    if (i < n) tip->v.s[number[i] - 1] = ids[i];
    if (len) { length->v.d[e] = LENGTH(i); has_length |= length->v.d[e] != 0; }
  }
  for (int i = n; i < nodes; i++) {
    const char *s = label ? label->v.s[i - n] : support && !mi_isnan(support[i - n]) ? mi_as_character(support[i - n]) : NULL;
    if (s && *s) has_label = 1;
    if (i == root || parent[i] >= 0) node->v.s[number[i] - tips - 1] = s ? s : "";
  }

  int      has_root = len && LENGTH(root) != 0;
  size_t   m    = 0;
  mi_node *tree = mi_node_new(NULL, MI_T_LIST, (size_t) (3 + has_length + has_label + has_root));
  mi_node_set(NULL, tree, m++, "edge",      edge);
  mi_node_set(NULL, tree, m++, "Nnode",     mi_node_integer(NULL, inner));
  mi_node_set(NULL, tree, m++, "tip.label", tip);
  if (has_length) mi_node_set(NULL, tree, m++, "edge.length", length);
  if (has_label)  mi_node_set(NULL, tree, m++, "node.label",  node);
  if (has_root)   mi_node_set(NULL, tree, m++, "root.edge",   mi_node_double(NULL, LENGTH(root)));
#undef LENGTH
  mi_node_set_attr(NULL, tree, "class", mi_node_string(NULL, "phylo"));
  mi_node_set_attr(NULL, tree, "order", mi_node_string(NULL, "cladewise"));
  return tree;
}


//======================================================
// moxi_part().
//======================================================
void mi_moxi_read (const char *bytes, size_t n, const char *matrix, int want, const mi_source_t *src, mi_moxi_t *out) {

  reader_t r;
  memset(&r,  0, sizeof r);
  memset(out, 0, sizeof *out);
  r.src = src;
  init_n_ptrs(MOST_BLOCKS);
  open_file(&r, bytes, n);
  choose_matrix(&r, matrix);
  out->matrix = name_of(&r, r.number);

  int         samples[2];
  const char *axis_name[2];
  r.axis[0] = r.m.row_axis;
  r.axis[1] = r.m.col_axis;
  for (int k = 0; k < 2; k++) {
    moxi_axis a;
    ok(&r, moxi_get_axis(r.f, r.axis[k], &a));
    samples[k]   = a.role == MOXI_ROLE_SAMPLE;
    axis_name[k] = text_of(&r, a.name);
  }
  if (samples[0] == samples[1])
    bad(&r, mi_text("%s: the matrix \"%s\" is a table of \"%s\" by \"%s\". It must have the samples on one side, and only on one. "
                   "Name another matrix, as in \"%s::name\".", src->label, out->matrix, axis_name[0], axis_name[1], src->file));
  out->margin = samples[0] ? 1 : 2;

  // The names of the rows and columns: all of the axis, or those of a map.
  r.n[0] = int_of(&r, r.m.n_rows);
  r.n[1] = int_of(&r, r.m.n_cols);
  for (int k = 0; k < 2; k++) {
    moxi_axis a;
    uint32_t  map = k ? r.m.col_map : r.m.row_map;
    ok(&r, moxi_get_axis(r.f, r.axis[k], &a));
    const mi_node *all = read_array(&r, a.ids_array);
    r.ids[k] = (const char **) all->v.s;
    if (map == MOXI_NONE) continue;
    moxi_array at;
    ok(&r, moxi_read_array(r.f, map, &at));
    r.ids[k]   = (const char **) mi_alloc((size_t) r.n[k] + 1, sizeof(const char *));
    r.entry[k] = (int *) mi_alloc((size_t) r.n[k] + 1, sizeof(int));
    for (int i = 0; i < r.n[k]; i++) {
      uint32_t e = ((const uint32_t *) at.data)[i];   // (Below the axis's length: moxi_validate().)
      r.entry[k][i] = (int) e;
      r.ids[k][i]   = all->v.s[e];
    }
    moxi_free_array(r.f, &at);
  }

  int side = out->margin - 1;
  if (want & MI_MOXI_COUNTS)   out->counts   = read_counts(&r, out->margin);
  if (want & MI_MOXI_DATA)     out->data     = read_data(&r, out->matrix, side);
  if (want & MI_MOXI_TREE)     out->tree     = read_tree_of(&r, 1 - side, &out->more_trees);
  if (want & MI_MOXI_TAXONOMY) out->taxonomy = read_taxonomy(&r, 1 - side, &out->more_taxonomies);

  moxi_close(r.f);
  free_all();
}
