// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Files made from others (moxi_derive.h).

#include "moxi_derive.h"
#include "frame_data.h"
#include "json.h"
#include "moxi_result.h"
#include "version.h"

static const mi_source_t FILE_OF = { "counts", "`counts`", "" };

static const char *text_of (moxi_str s) { return mi_text("%.*s", (int) s.len, s.ptr); }

static int is_in (const mi_names_t *names, const char *name) { return mi_names_find(names, name) >= 0; }

static void add_new (mi_names_t *names, const char *name) { if (!is_in(names, name)) mi_names_add(names, name); }

// 'a', 'b', ... after the word for one or for several.
static const char *listed (const mi_names_t *x, const char *one, const char *several) {
  return mi_text("%s %s", x->n == 1 ? one : several, mi_name_list(x->s, x->n));
}

// The same, all of them, for the list of what a file has no place for.
static const char *listed_all (const mi_names_t *x, const char *one, const char *several) {
  mi_text_t t = { NULL, 0, 0 };
  mi_text_adds(&t, x->n == 1 ? one : several);
  for (int k = 0; k < x->n; k++) { mi_text_adds(&t, k ? ", '" : " '"); mi_text_adds(&t, x->s[k]); mi_text_adds(&t, "'"); }
  return mi_text_end(&t);
}

// The attribute `key` of the file or of an axis, or MOXI_NONE; its values, when they are text.
static uint32_t attr_of (moxi_file *f, uint8_t owner_type, const char *key) { return moxi_find_attr(f, owner_type, 0, key, strlen(key)); }

static const mi_node *attr_texts (moxi_file *f, uint8_t owner_type, const char *key) {
  moxi_attr a;
  return moxi_get_attr(f, attr_of(f, owner_type, key), &a) == MOXI_OK ? mi_moxi_values(f, a.array, MI_T_STRING) : NULL;
}

static const char *attr_text (moxi_file *f, uint8_t owner_type, const char *key) {
  const mi_node *x = attr_texts(f, owner_type, key);
  return x && x->n == 1 ? x->v.s[0] : NULL;
}

static const mi_node *entries_of (moxi_file *f, uint32_t axis) {
  moxi_axis a;
  moxi_get_axis(f, axis, &a);
  return mi_moxi_column_at(f, a.ids_array, &FILE_OF);
}


//======================================================
// The files that one comes from: their hashes, and their
// histories.
//======================================================
void mi_parents_add (mi_parents_t *p, moxi_file *f, const char *name) {
  moxi_file  **more  = (moxi_file **) mi_alloc((size_t) p->n + 1, sizeof(moxi_file *));
  const char **names = (const char **) mi_alloc((size_t) p->n + 1, sizeof(const char *));
  for (int k = 0; k < p->n; k++) { more[k] = p->f[k]; names[k] = p->name[k]; }
  more[p->n]  = f;
  names[p->n] = name;
  p->f    = more;
  p->name = names;
  p->n++;
}

static int in_memory (const moxi_file *f) {
  moxi_info info;
  moxi_get_info(f, &info);
  return !info.file_size;
}

// The hash of a file; of a dataset in memory, which has none, those of the files that it
// came from. 1: one of them is new.
static int add_hashes (mi_names_t *all, moxi_file *f) {
  int was = all->n;
  if (in_memory(f)) {
    const mi_node *from = attr_texts(f, MOXI_OWNER_FILE, "derived_from");
    for (size_t k = 0; from && k < from->n; k++) if (from->v.s[k]) add_new(all, from->v.s[k]);
  }
  else {
    moxi_info info;
    char      text[65];
    moxi_get_info(f, &info);
    moxi_sha256_text(info.sha256, text);
    add_new(all, mi_text("%s", text));
  }
  return all->n > was;
}

static mi_names_t hashes_of (moxi_file *f, const mi_parents_t *others) {
  mi_names_t all = { NULL, 0, 0 };
  if (f) add_hashes(&all, f);
  for (int k = 0; others && k < others->n; k++) add_hashes(&all, others->f[k]);
  return all;
}

// The registered columns of a history: texts, then lists of text, then numbers.
enum { H_TOOL, H_VERSION, H_ACTION, H_PARAMETERS, H_ENVIRONMENT, H_CITATIONS, H_INPUTS, H_TIME, H_DURATION, N_H };
static const char *const H_NAMES[N_H] = { "tool", "version", "action", "parameters", "environment", "citations", "inputs", "time", "duration" };

typedef struct {
  const mi_node *col[N_H];   // Or NULL.
  int            n;
} history_t;

// `own`, when it is not NULL, gets the names of the columns that the format doesn't know.
static history_t history_of (moxi_file *f, mi_names_t *own) {
  history_t h;
  uint32_t  first, count;
  memset(&h, 0, sizeof h);
  moxi_fields_of(f, MOXI_OWNER_HISTORY, 0, &first, &count);
  for (uint32_t k = first; k < first + count; k++) {
    moxi_field c;
    moxi_get_field(f, k, &c);
    const char *name = text_of(c.name);
    int         j    = 0;
    while (j < N_H && strcmp(H_NAMES[j], name) != 0) j++;
    if (j == N_H) { if (own) add_new(own, name); continue; }
    h.col[j] = mi_moxi_column_at(f, c.array, &FILE_OF);
    h.n      = (int) h.col[j]->n;
  }
  return h;
}

// What column j says of step i: a node of one value or a list's element, or NULL.
static const mi_node *step_value (const history_t *h, int j, int i) {
  const mi_node *x = h->col[j];
  if (!x) return NULL;
  if (x->type == MI_T_LIST) return x->v.list[i]->type == MI_T_NULL ? NULL : x->v.list[i];
  const int at = i;
  mi_node  *v  = mi_take(x, &at, 1);
  v->n_attr = 0;
  if (v->type == MI_T_STRING ? !v->v.s[0] : v->type == MI_T_DOUBLE ? mi_isnan(v->v.d[0]) : v->v.i[0] == MI_NA_INT) return NULL;
  return v;
}

static int same_step (const history_t *a, int i, const history_t *b, int k) {
  for (int j = 0; j < N_H; j++) {
    const mi_node *x = step_value(a, j, i), *y = step_value(b, j, k);
    if (!x != !y) return 0;
    if (!x) continue;
    if (x->type == MI_T_INTEGER || y->type == MI_T_INTEGER) { if (mi_doubles(x)[0] != mi_doubles(y)[0]) return 0; }
    else if (!mi_node_identical(x, y)) return 0;
  }
  return 1;
}

static void carry_step (moxi_writer *w, const history_t *h, int i) {
  const mi_node *v[N_H];
  moxi_step      step;
  int64_t        time;
  double         duration;
  memset(&step, 0, sizeof step);
  for (int j = 0; j < N_H; j++) v[j] = step_value(h, j, i);
  const char **const TEXTS[] = { &step.tool, &step.version, &step.action, &step.parameters, &step.environment };
  for (int j = H_TOOL; j <= H_ENVIRONMENT; j++) if (v[j]) *TEXTS[j] = v[j]->v.s[0];
  if (v[H_CITATIONS]) { step.citations = v[H_CITATIONS]->v.s; step.n_citations = (uint32_t) v[H_CITATIONS]->n; }
  if (v[H_INPUTS])    { step.inputs    = v[H_INPUTS]->v.s;    step.n_inputs    = (uint32_t) v[H_INPUTS]->n; }
  if (v[H_TIME])      { time     = (int64_t) round(v[H_TIME]->v.d[0] * 1e6); step.time     = &time; }
  if (v[H_DURATION])  { duration = mi_doubles(v[H_DURATION])[0];             step.duration = &duration; }
  mi_moxi_ok(w, moxi_add_step(w, &step));
}

void mi_moxi_join (moxi_writer *w, moxi_file *f, const mi_parents_t *others) {
  mi_names_t all = hashes_of(f, others);
  // (Right after what the file has, where a dataset that was loaded from it, such as Python's, has it,
  // too: the arrays of both are then in one order.)
  if (all.n && !(f && in_memory(f) && !(others && others->n))) mi_moxi_texts(w, MOXI_OWNER_FILE, 0, "derived_from", all.s, (size_t) all.n);
  if (!others || !others->n) return;
  all.n = 0;
  history_t *h   = (history_t *) mi_alloc((size_t) others->n + 1, sizeof(history_t));
  int        n_h = 0;
  if (f) { add_hashes(&all, f); h[n_h++] = history_of(f, NULL); }
  for (int k = 0; k < others->n; k++) {
    mi_names_t own = { NULL, 0, 0 };
    if (!add_hashes(&all, others->f[k])) continue;
    int carried = 0;
    h[n_h] = history_of(others->f[k], &own);
    for (int i = 0; i < h[n_h].n; i++) {
      int there = 0;
      for (int a = 0; a < n_h; a++) for (int b = 0; b < h[a].n && !there; b++) there = same_step(&h[n_h], i, &h[a], b);
      if (!there) { carry_step(w, &h[n_h], i); carried = 1; }
    }
    n_h++;
    if (own.n && carried) mi_note("The history of the file of `%s`: %s left out, as only the format's own columns can be joined to another history.", others->name[k],
                       mi_text("%s %s", listed(&own, "its column", "its columns"), own.n == 1 ? "was" : "were"));
  }
}

void mi_moxi_step (moxi_writer *w, moxi_file *f, const mi_parents_t *others, const char *action, const char *parameters, const mi_node *citations, mi_ran_t ran) {
  static const char *const NONE[] = { "" };   // (No pointer is "not known".)
  mi_names_t from = hashes_of(f, others);
  ran = mi_ran_told(ran);
  int64_t    when = (int64_t) ran.date;
  moxi_step  step;
  memset(&step, 0, sizeof step);
  step.time       = &when;
  step.tool       = "mieco";
  step.version    = MIECO_VERSION;
  step.action     = action;
  step.parameters = parameters;
  step.environment = ran.environment;
  if (!mi_isnan(ran.duration)) step.duration = &ran.duration;
  if (f || (others && others->known)) { step.inputs    = from.n ? from.s : NONE;             step.n_inputs    = (uint32_t) from.n; }
  if (citations)                      { step.citations = citations->n ? citations->v.s : NONE; step.n_citations = (uint32_t) citations->n; }
  mi_moxi_ok(w, moxi_add_step(w, &step));
}


//======================================================
// A file with other parts.
//======================================================
typedef struct { moxi_object *x; uint32_t n; } drops_t;

static void drop (drops_t *d, uint8_t kind, uint32_t number) {
  for (uint32_t k = 0; k < d->n; k++) if (d->x[k].kind == kind && d->x[k].number == number) return;
  d->x[d->n].kind     = kind;
  d->x[d->n++].number = number;
}

// The side of a matrix that has the samples: 0, its rows, or 1; -1: neither, or both.
static int side_of_samples (moxi_file *f, uint32_t number, moxi_matrix *m) {
  if (number == MOXI_NONE || moxi_get_matrix(f, number, m) != MOXI_OK || (m->row_axis == 0) == (m->col_axis == 0)) return -1;
  return m->row_axis != 0;
}

// The axis of features that a tree, or a taxonomy, with the names `ids` is over: that of the matrix
// that is used; without one, of the file's axes of features the one with most of the names.
// MOXI_NONE: there is none.
static uint32_t features_of (moxi_file *f, uint32_t number, const mi_node *ids) {
  moxi_matrix m;
  moxi_info   info;
  moxi_axis   a;
  uint32_t    best = MOXI_NONE;
  int         side = side_of_samples(f, number, &m), most = -1, *at;
  if (side >= 0) return side ? m.row_axis : m.col_axis;
  moxi_get_info(f, &info);
  for (uint32_t k = 1; k < info.n_axes; k++) {
    moxi_get_axis(f, k, &a);
    if (!a.is_feature) continue;
    const mi_node *own = entries_of(f, k);
    int            n   = ids && ids->type == MI_T_STRING ? (int) ids->n - mi_match_names(ids->v.s, (int) ids->n, own->v.s, (int) own->n, &at) : 0;
    if (n > most) { most = n; best = k; }
  }
  return best;
}

// Metadata without names of samples, a row for each of the matrix's: with their names.
static const mi_node *with_names (moxi_file *f, uint32_t number, const mi_node *data) {
  const mi_node *rows = mi_node_attr(data, "row.names"), *col = data->type == MI_T_LIST && data->n ? data->v.list[0] : NULL;
  moxi_matrix    m;
  int            side = side_of_samples(f, number, &m);
  if ((rows && rows->type == MI_T_STRING) || !col || side < 0 || col->n != (side ? m.n_cols : m.n_rows)) return data;
  uint32_t map = side ? m.col_map : m.row_map;
  if (map == MOXI_NONE) return data;
  const mi_node *at = mi_moxi_column_at(f, map, &FILE_OF), *ids = entries_of(f, 0);
  mi_node *names = mi_node_new(NULL, MI_T_STRING, at->n), *out = mi_node_wrap(NULL, data->type, data->v.any, data->n);
  for (size_t k = 0; k < at->n; k++) names->v.s[k] = ids->v.s[(size_t) mi_doubles(at)[k]];
  for (int k = 0; k < data->n_attr; k++) if (strcmp(data->attr_name[k], "row.names") != 0) mi_node_set_attr(NULL, out, data->attr_name[k], data->attr[k]);
  mi_node_set_attr(NULL, out, "row.names", names);
  return out;
}

// Whether column `x`, as it was read, says no more and nothing else than `was`, that of the file:
// text may be the names of an enum's levels or of the entries of an axis, and numbers be of
// another type.
static int says_same (const mi_node *x, const mi_node *was) {
  if (x->n != was->n || mi_node_attr(x, "dim")) return 0;
  if (x->type == MI_T_STRING) {
    if (was->type != MI_T_STRING && !mi_node_inherits(was, "factor")) return 0;
    const char *const *a = mi_labels(x), *const *b = mi_labels(was);
    for (size_t k = 0; k < x->n; k++) if (!a[k] != !b[k] || (a[k] && strcmp(a[k], b[k]) != 0)) return 0;
    return 1;
  }
  int plain = !mi_node_attr(x, "class") && !mi_node_attr(was, "class");
  if (!plain || (x->type != MI_T_DOUBLE && x->type != MI_T_INTEGER) || (was->type != MI_T_DOUBLE && was->type != MI_T_INTEGER)) return mi_node_identical(x, was);
  const double *a = mi_doubles(x), *b = mi_doubles(was);
  for (size_t k = 0; k < x->n; k++) if (mi_isnan(a[k]) ? !mi_isnan(b[k]) : a[k] != b[k]) return 0;
  return 1;
}

// The metadata without the columns that say what the file says already, whose names `kept` gets: those
// stay as they are, with the reasons for their missing values and all else that only a file can say.
static const mi_node *only_new (moxi_file *f, uint32_t number, const mi_node *data, const mi_names_t *cols, mi_names_t *kept) {
  const mi_node *rows = mi_node_attr(data, "row.names"), *ids = entries_of(f, 0);
  moxi_matrix    m;
  uint32_t       first, count;
  int            side = side_of_samples(f, number, &m), *at;
  if (!rows || rows->type != MI_T_STRING || data->type != MI_T_LIST || !data->n) return data;
  mi_match_names(ids->v.s, (int) ids->n, rows->v.s, (int) rows->n, &at);
  for (int own = 0; own < 2; own++) {
    if (own) {
      uint32_t map = side < 0 ? MOXI_NONE : side ? m.col_map : m.row_map;
      if (side < 0) break;
      if (map != MOXI_NONE) {
        const double *entry = mi_doubles(mi_moxi_column_at(f, map, &FILE_OF));
        size_t        n     = (size_t) (side ? m.n_cols : m.n_rows);
        int          *to    = (int *) mi_alloc(n + 1, sizeof(int));
        for (size_t k = 0; k < n; k++) to[k] = at[(size_t) entry[k]];
        at = to;
      }
    }
    moxi_fields_of(f, !own ? MOXI_OWNER_AXIS : side ? MOXI_OWNER_MATRIX_COLS : MOXI_OWNER_MATRIX_ROWS, own ? number : 0, &first, &count);
    for (uint32_t k = first; k < first + count; k++) {
      moxi_field c;
      moxi_get_field(f, k, &c);
      const char *name = text_of(c.name);
      if (own && moxi_find_field(f, MOXI_OWNER_AXIS, 0, name, strlen(name)) != MOXI_NONE) name = mi_text("%.*s.%s", (int) m.name.len, m.name.ptr, name);
      int j = mi_names_find(cols, name);
      if (j < 0) continue;
      const mi_node *was = mi_moxi_column_at(f, c.array, &FILE_OF), *x = data->v.list[j];
      if (mi_node_attr(x, "dim") || x->n != rows->n) continue;
      mi_node *taken = mi_take(x, at, (int) was->n);
      if (mi_node_inherits(x, "POSIXct")) mi_node_set_attr(NULL, taken, "class", mi_node_attr(x, "class"));   // (What mi_take() leaves out.)
      if (mi_node_inherits(x, "POSIXct") && mi_node_attr(was, "tzone")) mi_node_set_attr(NULL, taken, "tzone", mi_node_attr(was, "tzone"));
      if (says_same(taken, was)) mi_names_add(kept, name);
    }
  }
  if (!kept->n) return data;
  mi_node *out = mi_node_new(NULL, MI_T_LIST, data->n);
  size_t   n   = 0;
  for (size_t j = 0; j < data->n; j++) if (!is_in(kept, cols->s[j])) mi_node_set(NULL, out, n++, cols->s[j], data->v.list[j]);
  out->n = n;
  if (n) mi_node_attr(out, "names")->n = n; else mi_node_set_attr(NULL, out, "names", mi_node_new(NULL, MI_T_STRING, 0));
  mi_node_set_attr(NULL, out, "row.names", (mi_node *) rows);
  mi_node_set_attr(NULL, out, "class", mi_node_string(NULL, "data.frame"));
  return out;
}

static void say_rows (const mi_node *data, const mi_node *ids) {
  const mi_node *rows = mi_node_attr(data, "row.names");
  mi_names_t     lost = { NULL, 0, 0 };
  int           *at;
  if (!rows || rows->type != MI_T_STRING) return;
  mi_match_names(rows->v.s, (int) rows->n, ids->v.s, (int) ids->n, &at);
  for (size_t k = 0; k < rows->n; k++) if (at[k] < 0 && rows->v.s[k]) mi_names_add(&lost, rows->v.s[k]);
  if (lost.n) mi_note("`data`: %s that the file doesn't have, and %s left out: %s.", lost.n == 1 ? "1 row is of a sample" : mi_text("%d rows are of samples", lost.n),
                      lost.n == 1 ? "was" : "were", mi_name_list(lost.s, lost.n));
}

// The names of the keys and of the classifications that `f` has for its samples.
static const int KEY_NUMBER[MI_N_KEYS] = { MOXI_KEY_SUBJECT, MOXI_KEY_TIME, MOXI_KEY_BATCH };

static void say_lost (moxi_file *f, moxi_file *out, const char *const given[MI_N_KEYS]) {
  moxi_info  info;
  mi_names_t lost = { NULL, 0, 0 };
  for (int k = 0; k < MI_N_KEYS; k++) {
    uint32_t   was, is;
    moxi_field c;
    if (given[k] || moxi_axis_key(f, 0, KEY_NUMBER[k], &was) != MOXI_OK || was == MOXI_NONE) continue;
    if (moxi_axis_key(out, 0, KEY_NUMBER[k], &is) == MOXI_OK && is != MOXI_NONE) continue;
    moxi_get_field(f, was, &c);
    const char *name = text_of(c.name);
    mi_note("The samples have no `%s` any more: `data` has no column \"%s\" that can be one.", MI_KEY_ATTR[k], name);
  }
  moxi_get_info(f, &info);
  for (uint32_t k = 0; k < info.n_hierarchies; k++) {
    moxi_hierarchy h;
    moxi_info      now;
    int            there = 0;
    moxi_get_hierarchy(f, k, &h);
    if (h.axis != 0) continue;
    moxi_get_info(out, &now);
    for (uint32_t j = 0; j < now.n_hierarchies; j++) {
      moxi_hierarchy g;
      moxi_get_hierarchy(out, j, &g);
      there |= g.axis == 0 && g.name.len == h.name.len && memcmp(g.name.ptr, h.name.ptr, h.name.len) == 0 && g.n_levels == h.n_levels;
    }
    if (!there) mi_names_add(&lost, text_of(h.name));
  }
  if (lost.n) mi_note("%s of the samples %s left out: %s levels were columns that `data` takes the place of.", listed(&lost, "The classification", "The classifications"),
                      lost.n == 1 ? "was" : "were", lost.n == 1 ? "its" : "their");
}

moxi_file *mi_moxi_revise (moxi_file *f, const mi_study_t *s, const mi_revise_t *how) {

  moxi_info   info;
  moxi_change change;
  moxi_matrix used;
  drops_t     d;
  uint32_t    first, count;
  int         side = side_of_samples(f, how->matrix, &used), drop_result = how->drop_result;
  moxi_get_info(f, &info);
  d.x = (moxi_object *) mi_alloc((size_t) info.n_fields + info.n_attrs + info.n_trees + info.n_hierarchies + 1, sizeof(moxi_object));
  d.n = 0;

  // The columns that others take the place of: those of the samples, and those of the
  // matrix's own, by the names that mi_moxi_parts() gives them.
  const mi_node *given = s->data ? with_names(f, how->matrix, s->data) : NULL, *data = given, *names = data ? mi_node_attr(data, "names") : NULL;
  mi_names_t     cols = { NULL, 0, 0 }, kept = { NULL, 0, 0 };
  const char    *again[2][MI_N_KEYS] = { { NULL } }, *own[MI_N_KEYS] = { NULL };
  int            no_key[MI_N_KEYS] = { 0 };
  if (names) {
    const char *const *unique = mi_make_unique(names->v.s, (int) names->n);
    for (size_t j = 0; j < names->n; j++) mi_names_add(&cols, unique[j] && *unique[j] ? unique[j] : mi_text("V%d", (int) j + 1));
    data = only_new(f, how->matrix, data, &cols, &kept);
    if (data != given) {
      cols.n = 0;
      names  = mi_node_attr(data, "names");
      for (size_t j = 0; j < names->n; j++) mi_names_add(&cols, names->v.s[j]);
    }
  }
  if (data) {
    mi_names_t shared = { NULL, 0, 0 };
    moxi_axis  samples;
    moxi_get_axis(f, 0, &samples);
    moxi_fields_of(f, MOXI_OWNER_AXIS, 0, &first, &count);
    for (uint32_t k = first; k < first + count; k++) {
      moxi_field c;
      moxi_get_field(f, k, &c);
      const char *name = text_of(c.name);
      mi_names_add(&shared, name);
      if (is_in(&kept, name) || (!how->whole && !is_in(&cols, name))) continue;
      drop(&d, MOXI_OWNER_FIELD, k);
      if (!drop_result && mi_result_refers(f, text_of(samples.name), name)) {
        mi_note("The result in the file was left out: its values were the column \"%s\" of the samples, which `data` takes the place of.", name);
        drop_result = 1;
      }
    }
    moxi_fields_of(f, side ? MOXI_OWNER_MATRIX_COLS : MOXI_OWNER_MATRIX_ROWS, side < 0 ? 0 : how->matrix, &first, &count);
    for (uint32_t k = first; side >= 0 && k < first + count; k++) {
      moxi_field c;
      moxi_get_field(f, k, &c);
      const char *name = text_of(c.name);
      if (is_in(&cols, is_in(&shared, name) ? mi_text("%.*s.%s", (int) used.name.len, used.name.ptr, name) : name)) drop(&d, MOXI_OWNER_FIELD, k);
    }

    // (A key of the samples that names one of the new columns is said again, when that can be
    // what the key says. When it can't, the samples have no such key; the file's stays for its
    // other tables that have a column of that name.)
    for (int k = 0; k < MI_N_KEYS; k++)
      for (int axis = 1; axis >= 0; axis--) {
        uint8_t        owner = axis ? MOXI_OWNER_AXIS : MOXI_OWNER_FILE;
        const char    *key   = attr_text(f, owner, MI_KEY_ATTR[k]);
        int            at    = key ? mi_names_find(&cols, key) : -1, others = 0;
        const mi_node *x     = at < 0 ? NULL : data->v.list[at];
        if (!x) continue;
        int fits = mi_moxi_key_fits(k, x);
        for (uint32_t j = 1; !axis && !fits && j < info.n_axes; j++) others |= moxi_find_field(f, MOXI_OWNER_AXIS, j, key, strlen(key)) != MOXI_NONE;
        if (!fits) no_key[k] |= axis ? attr_of(f, MOXI_OWNER_FILE, MI_KEY_ATTR[k]) != MOXI_NONE : others && attr_of(f, MOXI_OWNER_AXIS, MI_KEY_ATTR[k]) == MOXI_NONE;
        if (others) continue;
        drop(&d, MOXI_ATTRIBUTE, attr_of(f, owner, MI_KEY_ATTR[k]));
        if (!fits) continue;
        again[axis][k] = key;
        if (!own[k]) own[k] = key;
      }
  }

  // The tree and the taxonomy.
  const mi_node *tree = s->tree, *tips = tree ? mi_node_get(tree, "tip.label") : NULL;
  if (tips) tips = mi_node_wrap(NULL, MI_T_STRING, mi_labels(tips), tips->n);
  uint32_t    features = tree || s->taxonomy ? features_of(f, how->matrix, tips) : MOXI_NONE, old;
  const char *several;
  if (tree) {
    const mi_node *ids = features == MOXI_NONE ? NULL : entries_of(f, features);
    int           *at, fits = tips && tips->n && (!ids || mi_match_names(tips->v.s, (int) tips->n, ids->v.s, (int) ids->n, &at) < (int) tips->n);
    // (A result is written in any case.)
    if (!fits && how->whole) mi_input_error("tree", NULL, "`tree` is no tree that a file can hold, or none of its tips is a feature of the file.");
    if (!fits) { mi_note("`tree` is not in the file of the result: none of its tips is a feature of the study."); tree = NULL; }
  }
  if (tree && features != MOXI_NONE && (old = mi_moxi_pick(f, features, 1, &several)) != MOXI_NONE) drop(&d, MOXI_OWNER_TREE, old);
  if (s->taxonomy && features != MOXI_NONE) {
    const mi_node *dn = mi_node_attr(s->taxonomy, "dimnames"), *ranks = dn && dn->n == 2 ? dn->v.list[1] : NULL;
    if ((old = mi_moxi_pick(f, features, 0, &several)) != MOXI_NONE) {
      moxi_hierarchy h;
      moxi_get_hierarchy(f, old, &h);
      for (uint32_t k = 0; k < h.n_levels; k++) {
        moxi_level l;
        moxi_get_level(f, h.first_level + k, &l);
        drop(&d, MOXI_OWNER_FIELD, l.field);
        if (l.confidence_field != MOXI_NONE) drop(&d, MOXI_OWNER_FIELD, l.confidence_field);
      }
      drop(&d, MOXI_OWNER_HIERARCHY, old);
    }
    for (size_t k = 0; ranks && ranks->type == MI_T_STRING && k < ranks->n; k++) {
      uint32_t c = ranks->v.s[k] ? moxi_find_field(f, MOXI_OWNER_AXIS, features, ranks->v.s[k], strlen(ranks->v.s[k])) : MOXI_NONE;
      if (c != MOXI_NONE) drop(&d, MOXI_OWNER_FIELD, c);
    }
  }

  // What the file says of itself.
  uint32_t    is_default;
  const char *to_default = NULL;
  if (how->choose && how->matrix != MOXI_NONE && !(moxi_default_matrix(f, &is_default) == MOXI_OK && is_default == how->matrix)) {
    moxi_get_matrix(f, how->matrix, &used);
    to_default = text_of(used.name);
    if (attr_of(f, MOXI_OWNER_FILE, "default") != MOXI_NONE) drop(&d, MOXI_ATTRIBUTE, attr_of(f, MOXI_OWNER_FILE, "default"));
  }
  if (how->others && how->others->n && in_memory(f) && attr_of(f, MOXI_OWNER_FILE, "derived_from") != MOXI_NONE) drop(&d, MOXI_ATTRIBUTE, attr_of(f, MOXI_OWNER_FILE, "derived_from"));
  moxi_attrs_of(f, MOXI_OWNER_FILE, 0, &first, &count);
  for (uint32_t k = first; drop_result && k < first + count; k++) {
    moxi_attr a;
    moxi_get_attr(f, k, &a);
    if (a.key.len > 6 && memcmp(a.key.ptr, "mieco:", 6) == 0) drop(&d, MOXI_ATTRIBUTE, k);
  }

  // (What is as it was has been checked.)
  int          more = data || tree || s->taxonomy;
  moxi_writer *w    = mi_moxi_writer(more);
  memset(&change, 0, sizeof change);
  change.drop   = d.x;
  change.n_drop = d.n;
  mi_moxi_ok(w, moxi_add_dataset(w, f, &change));
  mi_moxi_join(w, f, how->others);
  if (data) {
    const mi_node *ids = entries_of(f, 0);
    if (how->whole) say_rows(given, ids);   // (Of a result's study, as every function takes only the rows of its samples.)
    mi_moxi_add_data(w, 0, data, ids, own, f);
  }
  for (int k = 0; k < MI_N_KEYS; k++) {
    for (int axis = 0; axis < 2; axis++) if (again[axis][k]) mi_moxi_text(w, axis ? MOXI_OWNER_AXIS : MOXI_OWNER_FILE, 0, MI_KEY_ATTR[k], again[axis][k]);
    if (no_key[k]) mi_moxi_text(w, MOXI_OWNER_AXIS, 0, MI_KEY_ATTR[k], NULL);
  }
  if (to_default) mi_moxi_text(w, MOXI_OWNER_FILE, 0, "default", to_default);
  if (s->taxonomy && features != MOXI_NONE) mi_moxi_add_taxonomy(w, features, s->taxonomy, entries_of(f, features));
  if (tree) {
    const mi_node *ids = features == MOXI_NONE ? tips : entries_of(f, features);
    mi_names_t     lost = { NULL, 0, 0 };
    if (features == MOXI_NONE && tips) {   // (A file without features, such as distances: then the tree's own.)
      const char *name = "feature";
      for (int k = 2; moxi_find_axis(f, name, strlen(name)) != MOXI_NONE; k++) name = mi_text("feature_%d", k);
      mi_moxi_ok(w, moxi_add_axis(w, name, strlen(name), 1, mi_moxi_strings(w, tips->v.s, tips->n), &features));
    }
    if (!ids || mi_moxi_add_tree(w, features, "phylogeny", tree, ids, &lost) == MOXI_NONE)
      mi_input_error("tree", NULL, "`tree` is no tree that a file can hold.");
    if (lost.n) mi_note("`tree`: %s of its %d tips %s no feature of the file, and %s left out: %s.", lost.n == 1 ? "1" : mi_text("%d", lost.n), (int) tips->n,
                        lost.n == 1 ? "is" : "are", lost.n == 1 ? "was" : "were", mi_name_list(lost.s, lost.n));
  }
  moxi_file *out = mi_moxi_finish(w);
  if (data) say_lost(f, out, s->key);
  return out;
}


//======================================================
// A study in another form.
//======================================================

// What the call gave, for the history.
static const char *parameters_of (const mi_study_t *s, const char *matrix) {
  static const char *const KEYS[MI_N_KEYS] = { "subject", "time", "batch" };
  mi_json_t     *out   = mi_json_new(MI_J_OBJECT), *keys = mi_json_new(MI_J_OBJECT);
  const mi_node *names = s->data ? mi_node_attr(s->data, "names") : NULL;
  if (matrix) mi_json_set(out, "default", mi_json_str(matrix));
  if (s->data) {
    mi_json_t *cols = mi_json_new(MI_J_ARRAY);
    for (size_t k = 0; names && k < names->n; k++) mi_json_add(cols, mi_json_str(names->v.s[k] ? names->v.s[k] : ""));
    mi_json_set(out, "data", cols);
  }
  if (s->taxonomy) mi_json_set(out, "taxonomy", mi_json_lgl(1));
  if (s->tree)     mi_json_set(out, "tree", mi_json_lgl(1));
  for (int k = 0; k < MI_N_KEYS; k++) if (s->key[k]) mi_json_set(keys, KEYS[k], mi_json_str(s->key[k]));
  if (keys->n) mi_json_set(out, "keys", keys);
  return mi_json_text(out);
}

void mi_study_convert (const mi_study_t *s, const mi_convert_t *how, moxi_file **out, uint32_t *number) {

  moxi_file   *f    = how->f;
  const char  *used = how->matrix, *changed = NULL;
  int          keys = 0;
  uint32_t     is_default;
  moxi_matrix  m;
  mi_revise_t  r;
  if (f && how->taken && !(used = mi_result_counts(f)) && !how->moxi) f = NULL;
  for (int k = 0; k < MI_N_KEYS; k++) keys |= s->key[k] != NULL;
  memset(&r, 0, sizeof r);
  r.matrix = MOXI_NONE;
  r.whole  = 1;
  r.others = how->others;

  if (!f) {
    mi_study_at_t at;
    moxi_writer  *w = mi_moxi_new();
    mi_moxi_add_study(w, s, &at);
    mi_moxi_join(w, NULL, how->others);
    *out     = mi_moxi_finish(w);
    r.matrix = at.matrix;
  }
  else {
    // (A matrix that is named, or written as a table, is to be one of samples by features.)
    int has = moxi_default_matrix(f, &is_default) == MOXI_OK;
    if (used || !how->moxi) {
      mi_moxi_t x;
      mi_moxi_parts(f, used, 0, how->src, &x);
      r.matrix = moxi_find_matrix(f, x.matrix, strlen(x.matrix));
      r.choose = !(has && is_default == r.matrix);
      if (r.choose) changed = x.matrix;
    }
    else if (has && side_of_samples(f, is_default, &m) >= 0) r.matrix = is_default;
    *out = how->moxi || s->data || s->tree || s->taxonomy ? mi_moxi_revise(f, s, &r) : f;
    if (keys) *out = mi_moxi_with_keys(*out, s);
  }
  *number = r.matrix;
  if (!how->moxi || !hashes_of(f, how->others).n) return;
  moxi_writer   *w   = mi_moxi_writer(0);
  const mi_ran_t ran = { how->date, mi_seconds() - how->began, how->environment };
  mi_moxi_ok(w, moxi_add_dataset(w, *out, NULL));
  mi_moxi_step(w, f, how->others, "convert", parameters_of(s, changed), mi_node_new(NULL, MI_T_STRING, 0), ran);
  *out = mi_moxi_finish(w);
}


//======================================================
// What a BIOM table has no place for.
//======================================================
void mi_biom_leaves (moxi_file *f, uint32_t matrix, int table, const mi_node *more) {

  moxi_info   info;
  moxi_matrix m;
  mi_names_t  matrices = { NULL, 0, 0 }, trees = matrices, tables = matrices, classes = matrices, keys = matrices, all = matrices;
  uint32_t    first, count, taxonomy = MOXI_NONE, n_reasons = 0, n_result = 0;
  int         side = side_of_samples(f, matrix, &m);
  if (side < 0) return; // # nocov: it is no such table, which moxi says
  uint32_t features = side ? m.row_axis : m.col_axis;
  moxi_get_info(f, &info);
  for (uint32_t k = 0; k < info.n_matrices; k++) { moxi_matrix x; moxi_get_matrix(f, k, &x); if (k != matrix) mi_names_add(&matrices, text_of(x.name)); }
  for (uint32_t k = 0; k < info.n_trees; k++)    { moxi_tree   x; moxi_get_tree(f, k, &x);   mi_names_add(&trees, text_of(x.name)); }
  for (uint32_t k = 1; k < info.n_axes; k++)     { moxi_axis   x; moxi_get_axis(f, k, &x);   if (k != features) mi_names_add(&tables, text_of(x.name)); }
  // (The one that is written: that of the features called "taxonomy", or their first.)
  for (uint32_t k = 0; k < info.n_hierarchies; k++) {
    moxi_hierarchy h;
    moxi_get_hierarchy(f, k, &h);
    if (h.axis == features && (taxonomy == MOXI_NONE || strcmp(text_of(h.name), "taxonomy") == 0)) taxonomy = k;
  }
  for (uint32_t k = 0; k < info.n_hierarchies; k++) { moxi_hierarchy h; moxi_get_hierarchy(f, k, &h); if (k != taxonomy) mi_names_add(&classes, text_of(h.name)); }

  // The columns of the two sides, and the attributes of all that is written.
  mi_names_t columns[2] = { { NULL, 0, 0 }, { NULL, 0, 0 } };
  for (int of = 0; of < 2; of++)
    for (int own = 0; own < 2; own++) {
      int rows = of == side;   // (`of` 0: the samples.)
      moxi_fields_of(f, own ? (rows ? MOXI_OWNER_MATRIX_ROWS : MOXI_OWNER_MATRIX_COLS) : MOXI_OWNER_AXIS, own ? matrix : of ? features : 0, &first, &count);
      for (uint32_t k = first; k < first + count; k++) {
        moxi_field c;
        int        level = 0;
        uint32_t   a, n;
        moxi_get_field(f, k, &c);
        n_reasons += c.reason_array != MOXI_NONE;
        if (taxonomy != MOXI_NONE) {
          moxi_hierarchy h;
          moxi_get_hierarchy(f, taxonomy, &h);
          for (uint32_t j = 0; j < h.n_levels; j++) { moxi_level l; moxi_get_level(f, h.first_level + j, &l); level |= l.field == k; }
        }
        if (!level) mi_names_add(&columns[of], text_of(c.name));
        moxi_attrs_of(f, MOXI_OWNER_FIELD, k, &a, &n);
        for (uint32_t j = a; (!table || level) && j < a + n; j++) { moxi_attr t; moxi_get_attr(f, j, &t); add_new(&keys, text_of(t.key)); }
      }
    }
  for (uint32_t k = 0; k < info.n_attrs; k++) {
    moxi_attr t;
    moxi_get_attr(f, k, &t);
    if (!(t.owner_type == MOXI_OWNER_FILE || (t.owner_type == MOXI_OWNER_AXIS && (t.owner == 0 || t.owner == features)) || (t.owner_type == MOXI_OWNER_MATRIX && t.owner == matrix) ||
          (t.owner_type == MOXI_OWNER_HIERARCHY && t.owner == taxonomy))) continue;
    const char *key = text_of(t.key);
    if (t.owner_type == MOXI_OWNER_FILE) {
      if (strncmp(key, "mieco:", 6) == 0) { n_result++; continue; }
      if (strncmp(key, "file_", 5) == 0 || strcmp(key, "derived_from") == 0 || strcmp(key, "default") == 0) continue;
      if (!table && (strcmp(key, "identifier") == 0 || strcmp(key, "comment") == 0)) continue;
    }
    if (t.owner_type == MOXI_OWNER_AXIS && t.owner == features && !table && strcmp(key, "feature_type") == 0) continue;
    if (t.owner_type == MOXI_OWNER_MATRIX && strcmp(key, "value_type") == 0) {   // (A count is what a BIOM table is of.)
      const mi_node *v = mi_moxi_values(f, t.array, MI_T_STRING);
      if (v && v->n == 1 && v->v.s[0] && strcmp(v->v.s[0], "count") == 0) continue;
    }
    add_new(&keys, key);
  }

  if (matrices.n) mi_names_add(&all, listed_all(&matrices, "the matrix", "the matrices"));
  if (trees.n)    mi_names_add(&all, listed_all(&trees, "the tree", "the trees"));
  if (tables.n)   mi_names_add(&all, listed_all(&tables, "the table", "the tables"));
  if (classes.n)  mi_names_add(&all, listed_all(&classes, "the classification", "the classifications"));
  if (table && columns[0].n) mi_names_add(&all, listed_all(&columns[0], "the samples' column", "the samples' columns"));
  if (table && columns[1].n) mi_names_add(&all, listed_all(&columns[1], "the features' column", "the features' columns"));
  for (int of = 0; of < 2; of++) {
    moxi_axis a;
    moxi_get_axis(f, of ? features : 0, &a);
    uint64_t out = a.length - (of == side ? m.n_rows : m.n_cols);
    if (out) mi_names_add(&all, mi_text("%.0f %s%s that the matrix doesn't have", (double) out, of ? "feature" : "sample", out == 1 ? "" : "s"));
  }
  if (n_reasons)  mi_names_add(&all, "the reasons for missing values");
  if (keys.n)     mi_names_add(&all, listed_all(&keys, "the attribute", "the attributes"));
  if (n_result)   mi_names_add(&all, "the result of mieco's");
  moxi_fields_of(f, MOXI_OWNER_HISTORY, 0, &first, &count);
  if (count)      mi_names_add(&all, "the history");
  for (size_t k = 0; more && more->type == MI_T_STRING && k < more->n; k++) if (more->v.s[k]) mi_names_add(&all, more->v.s[k]);
  if (!all.n) return;
  mi_text_t t = { NULL, 0, 0 };
  mi_text_adds(&t, mi_text("Left out, as a BIOM table%s has no place for it: ", table ? " of text" : ""));
  for (int k = 0; k < all.n; k++) { if (k) mi_text_adds(&t, "; "); mi_text_adds(&t, all.s[k]); }
  mi_text_adds(&t, ".");
  mi_message_t note = { mi_text_end(&t), NULL, NULL, NULL, NULL, 0 };   // (Of any length.)
  mi_message(&note);
}
