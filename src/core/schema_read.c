// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The schema's entries, from their text (schema_data.c; the form of the text is
// in tests/full/schema/core.r) to nodes; and the registries' methods by their
// names, as match_metric(), match_norm(), match_da_test() and the like (R/) take
// them.

#include "mi_schema.h"
#include "frame.h"
#include "frame_data.h"
#include "text_table.h"

#include <limits.h>

struct mi_schema {
  mi_pool  *pool;
  mi_node **fns, **args, **rows;   // Those that were read; else NULL.
  mi_node **commands;
  int       n_rows;
};

mi_schema_t *mi_schema_open (mi_pool *pool) {
  int n_fns = 0, n_rows = 0, n_cmds = 0;
  while (MI_SCHEMA_FNS[n_fns].name)   n_fns++;
  while (MI_SCHEMA_ROWS[n_rows].from) n_rows++;
  while (MI_SCHEMA_COMMANDS[n_cmds].name) n_cmds++;
  size_t       all = (size_t) n_fns + (size_t) n_rows + (size_t) MI_SCHEMA_N_ARGS + (size_t) n_cmds + 1;
  mi_schema_t *s   = (mi_schema_t *) mi_alloc(1, sizeof(mi_schema_t));
  s->pool   = pool;
  s->fns    = (mi_node **) mi_alloc(all, sizeof(mi_node *));
  s->rows   = s->fns  + n_fns;
  s->args   = s->rows + n_rows;
  s->commands = s->args + MI_SCHEMA_N_ARGS;
  s->n_rows = n_rows;
  memset(s->fns, 0, all * sizeof(mi_node *));
  return s;
}


//======================================================
// The reader.
//======================================================
typedef struct {
  mi_schema_t *s;
  int          k;         // The string that is read,
  const char  *p;         // and the place in it.
  mi_node    **node;      // Values that are read, of the lists that are open.
  const char **name;
  size_t       n, cap;
  char        *text;      // A string on the way.
  size_t       text_cap;
} reader_t;

static mi_node *read_value (reader_t *r);
static mi_node *read_at (mi_schema_t *s, int at);

static char peek (reader_t *r) {
  if (!*r->p) r->p = MI_SCHEMA_TEXT[++r->k];
  return *r->p;
}

static char next (reader_t *r) {
  char c = peek(r);
  r->p++;
  return c;
}

static void push (reader_t *r, mi_node *x, const char *name) {
  if (r->n == r->cap) {
    size_t       cap  = r->cap ? 2 * r->cap : 256;
    mi_node    **node = (mi_node **)    mi_alloc(cap, sizeof(mi_node *));
    const char **nms  = (const char **) mi_alloc(cap, sizeof(char *));
    if (r->n) { memcpy(node, r->node, r->n * sizeof(mi_node *)); memcpy(nms, r->name, r->n * sizeof(char *)); }
    r->node = node;
    r->name = nms;
    r->cap  = cap;
  }
  r->node[r->n]   = x;
  r->name[r->n++] = name;
}

static void put_char (reader_t *r, size_t n, char c) {
  if (n >= r->text_cap) {
    size_t cap  = r->text_cap ? 2 * r->text_cap : 512;
    char  *text = (char *) mi_alloc(cap, 1);
    if (n) memcpy(text, r->text, n);
    r->text     = text;
    r->text_cap = cap;
  }
  r->text[n] = c;
}

// The letters up to one of `end`, in r->text.
static void read_word (reader_t *r, const char *end) {
  size_t n = 0;
  while (!strchr(end, peek(r))) put_char(r, n++, next(r));
  put_char(r, n, '\0');
}

static const char *read_string (reader_t *r) {
  size_t n = 0;
  next(r);
  for (;;) {
    char c = next(r);
    if (c == '\'') { if (peek(r) != '\'') break; next(r); }
    put_char(r, n++, c);
  }
  put_char(r, n, '\0');
  return mi_pool_string(r->s->pool, r->text);
}

// The names of a list that was read, from r->name[from].
static mi_node *names_node (reader_t *r, size_t from) {
  mi_node *x = mi_node_new(r->s->pool, MI_T_STRING, r->n - from);
  for (size_t k = 0; k < x->n; k++) x->v.s[k] = r->name[from + k];
  return x;
}

static mi_node *read_list (reader_t *r, int named) {
  size_t from = r->n;
  next(r);
  while (peek(r) != (named ? '}' : ']')) {
    const char *name = NULL;
    if (*r->p == ' ') { next(r); continue; }
    if (named) { read_word(r, ":"); name = mi_pool_string(r->s->pool, r->text); next(r); }
    mi_node *x = read_value(r);
    push(r, x, name);
  }
  next(r);
  mi_node *out = mi_node_new(r->s->pool, MI_T_LIST, r->n - from);
  if (out->n) memcpy(out->v.list, r->node + from, out->n * sizeof(mi_node *));
  if (named) mi_node_set_attr(r->s->pool, out, "names", names_node(r, from));
  r->n = from;
  return out;
}

// Values of one type, as one.
static mi_node *read_vector (reader_t *r) {
  size_t from = r->n;
  int    none = MI_T_NULL;
  next(r);
  switch (peek(r)) {
    case 'l': none = MI_T_LOGICAL; break;
    case 'i': none = MI_T_INTEGER; break;
    case 'd': none = MI_T_DOUBLE;  break;
    case 's': none = MI_T_STRING;  break;
  }
  if (none != MI_T_NULL) { next(r); next(r); return mi_node_new(r->s->pool, none, 0); }
  while (peek(r) != ')') {
    if (*r->p == ' ') { next(r); continue; }
    mi_node *x = read_value(r);
    push(r, x, NULL);
  }
  next(r);
  mi_node *out = mi_node_new(r->s->pool, r->node[from]->type, r->n - from);
  for (size_t k = 0; k < out->n; k++) {
    const mi_node *x = r->node[from + k];
    if (out->type == MI_T_STRING) out->v.s[k] = x->v.s[0];
    else if (out->type == MI_T_DOUBLE) out->v.d[k] = x->v.d[0];
    else out->v.i[k] = x->v.i[0];
  }
  r->n = from;
  return out;
}

static const mi_schema_row_t *rows_of (const char *from, int *n) {
  const mi_schema_row_t *r = MI_SCHEMA_ROWS;
  while (r->from && strcmp(r->from, from) != 0) r++;
  *n = 0;
  while (r[*n].from && strcmp(r[*n].from, from) == 0) (*n)++;
  return r;
}

static mi_node *row_at (mi_schema_t *s, const mi_schema_row_t *row) {
  int k = (int) (row - MI_SCHEMA_ROWS);
  if (!s->rows[k]) s->rows[k] = read_at(s, row->at);
  return s->rows[k];
}

// The rows of a registry, or those of the numbers that follow.
static mi_node *read_rows (reader_t *r) {
  int all;
  next(r);
  read_word(r, " (}])");
  const mi_schema_row_t *row = rows_of(r->text, &all);
  if (peek(r) != '(') {
    mi_node *out = mi_node_new(r->s->pool, MI_T_LIST, (size_t) all);
    for (int k = 0; k < all; k++) out->v.list[k] = row_at(r->s, row + k);
    return out;
  }
  size_t base = r->n;
  next(r);
  while (peek(r) != ')') {
    if (*r->p == ' ') { next(r); continue; }
    read_word(r, " )");
    mi_node *x = row_at(r->s, row + atoi(r->text) - 1);
    push(r, x, NULL);
  }
  next(r);
  mi_node *out = mi_node_new(r->s->pool, MI_T_LIST, r->n - base);
  memcpy(out->v.list, r->node + base, out->n * sizeof(mi_node *));
  r->n = base;
  return out;
}

static mi_node *read_value (reader_t *r) {
  mi_pool *pool = r->s->pool;
  switch (peek(r)) {
    case '{':  return read_list(r, 1);
    case '[':  return read_list(r, 0);
    case '(':  return read_vector(r);
    case '#':  return read_rows(r);
    case '_':  next(r); return mi_node_null(pool);
    case 'T':  next(r); return mi_node_logical(pool, 1);
    case 'F':  next(r); return mi_node_logical(pool, 0);
    case 'N':
      next(r);
      if (peek(r) != 's') return mi_node_logical(pool, MI_NODE_NA_INT);
      next(r);
      return mi_node_new(pool, MI_T_STRING, 1);
    case '\'': {
      mi_node *x = mi_node_new(pool, MI_T_STRING, 1);
      x->v.s[0] = read_string(r);
      return x;
    }
    case '@': {
      next(r);
      read_word(r, " }])");
      int k = atoi(r->text);
      if (!r->s->args[k]) r->s->args[k] = read_at(r->s, MI_SCHEMA_ARGS[k]);
      return r->s->args[k];
    }
  }
  read_word(r, " }])");
  size_t n = strlen(r->text);
  if (r->text[n - 1] == 'L') return mi_node_integer(pool, atoi(r->text));
  return mi_node_double(pool, strcmp(r->text, "Inf") == 0 ? INFINITY : strcmp(r->text, "-Inf") == 0 ? -INFINITY : mi_number_of_text(r->text));
}

static mi_node *read_at (mi_schema_t *s, int at) {
  reader_t r = { s, at, MI_SCHEMA_TEXT[at], NULL, NULL, 0, 0, NULL, 0 };
  return read_value(&r);
}


//======================================================
// Entries, rows, arguments.
//======================================================
const mi_schema_fn_t *mi_schema_fn (const char *fn) {
  int lo = 0, hi = 0;
  if (!fn) return NULL;
  while (MI_SCHEMA_FNS[hi].name) hi++;
  while (lo < hi) {
    int mid = (lo + hi) / 2, c = strcmp(fn, MI_SCHEMA_FNS[mid].name);
    if (c == 0) return &MI_SCHEMA_FNS[mid];
    if (c < 0) hi = mid; else lo = mid + 1;
  }
  for (const mi_schema_fn_t *f = MI_SCHEMA_COMMANDS; f->name; f++) if (strcmp(fn, f->name) == 0) return f;
  return NULL;
}

const mi_node *mi_schema_entry (mi_schema_t *s, const char *fn) {
  const mi_schema_fn_t *f = mi_schema_fn(fn);
  if (!f) return NULL;
  mi_node **at = NULL;
  for (int k = 0; MI_SCHEMA_COMMANDS[k].name; k++) if (f == &MI_SCHEMA_COMMANDS[k]) at = &s->commands[k];
  if (!at)  at  = &s->fns[f - MI_SCHEMA_FNS];
  if (!*at) *at = read_at(s, f->at);
  return *at;
}

const mi_node *mi_schema_row (mi_schema_t *s, const char *from, const char *id) {
  int                    n;
  const mi_schema_row_t *r = rows_of(from, &n);
  for (int k = 0; k < n; k++) if (strcmp(r[k].id, id) == 0) return row_at(s, r + k);
  return NULL;
}

static const mi_node *named_in (const mi_node *args, const char *name) {
  for (size_t k = 0; args && k < args->n; k++) if (strcmp(mi_node_get(args->v.list[k], "name")->v.s[0], name) == 0) return args->v.list[k];
  return NULL;
}

const mi_node *mi_schema_arg (mi_schema_t *s, const char *fn, const char *name) {
  static const char DRAWER[] = "plot_mieco_";
  const mi_node *e = mi_schema_entry(s, fn);
  if (e) return named_in(mi_node_get(e, "params"), name);
  if (strncmp(fn, DRAWER, sizeof DRAWER - 1) != 0) return NULL;
  for (const mi_schema_fn_t *f = MI_SCHEMA_FNS; f->name; f++) {
    if (strncmp(f->name, "plot_", 5) != 0) continue;
    const mi_node *kinds = mi_node_get(mi_schema_entry(s, f->name), "kinds"), *kind = kinds ? mi_node_get(kinds, fn + sizeof DRAWER - 1) : NULL;
    const mi_node *arg   = kind ? named_in(mi_node_get(kind, "args"), name) : NULL;
    if (arg) return arg;
  }
  return NULL;
}


//======================================================
// Methods by name.
//======================================================
#define MAX_ROWS 200

typedef struct { const char *id, *name, *more; const char *const *digits; int n_digits; } known_t;

// The rows of a registry with their names: `more`, the others, words of letters, and
// `digits`, those with digits.
static int known_as (mi_schema_t *s, const char *from, known_t *out) {
  int                    n;
  const mi_schema_row_t *r = rows_of(from, &n);
  if (n > MAX_ROWS) n = MAX_ROWS; // # nocov
  for (int k = 0; k < n; k++) {
    const mi_node *row = row_at(s, r + k), *name = mi_node_get(row, "name"), *also = mi_node_get(row, "aliases");
    const char    *more = "";
    known_t        x = { r[k].id, name && name->type == MI_T_STRING && name->n && name->v.s[0] ? name->v.s[0] : "", NULL, NULL, 0 };
    const char   **digits = (const char **) mi_alloc(also ? also->n + 1 : 1, sizeof(char *));
    for (size_t j = 0; also && also->type == MI_T_STRING && j < also->n; j++) {
      if (strpbrk(also->v.s[j], "0123456789")) digits[x.n_digits++] = also->v.s[j];
      else more = mi_text("%s%s%s", more, *more ? " " : "", also->v.s[j]);
    }
    x.more   = more;
    x.digits = digits;
    out[k]   = x;
  }
  return n;
}

// The normalizations that `x` names, their ids into `hits`: how many.
static int match_norm (const known_t *rows, int n, const char *x, const char **hits) {
  const char *needle = mi_letters(x, strlen(x));
  size_t      l      = strlen(needle);
  int         m      = 0;
  if (!l) return 0;
  // A whole name of one of them, else the start of one's.
  for (int whole = 1; whole >= 0; whole--) {
    m = 0;
    for (int r = 0; r < n; r++) {
      const char *names[2] = { mi_letters(rows[r].id, strlen(rows[r].id)), mi_letters(rows[r].name, strlen(rows[r].name)) };
      int         here     = 0;
      for (int k = 0; k < 2; k++) here |= whole ? strcmp(names[k], needle) == 0 : strncmp(names[k], needle, l) == 0;
      for (const char *w = rows[r].more; *w; ) {
        size_t len = strcspn(w, " ");
        here |= (whole ? len == l : len >= l) && memcmp(w, needle, l) == 0;
        w += len;
        w += strspn(w, " ");
      }
      if (here) hits[m++] = rows[r].id;
    }
    if (m == 1) return 1;
  }
  return m;
}

int mi_schema_norms (const char *x, const char ***hits) {
  known_t *rows = (known_t *) mi_alloc(MAX_ROWS, sizeof(known_t));
  int      n    = known_as(mi_schema_open(NULL), "norms", rows);
  *hits = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
  for (int k = 0; k < n; k++) if (strcmp(rows[k].id, x) == 0) { (*hits)[0] = rows[k].id; return 1; }
  return match_norm(rows, n, x, *hits);
}

// The letters and digits of `s`, in lower case.
static const char *with_digits (const char *s) {
  char *out = (char *) mi_alloc(strlen(s) + 1, 1), *to = out;
  for (; *s; s++) {
    char c = *s >= 'A' && *s <= 'Z' ? (char) (*s + 32) : *s;
    if ((c >= 'a' && c <= 'z') || (c >= '0' && c <= '9')) *to++ = c;
  }
  *to = '\0';
  return out;
}

// A test of differential abundance by its name with the digits: "ANCOM-BC2". 1, and
// *id, NULL for one that is none ("MaAsLin 4"); 0 to go on by its letters. match_da_test()
static int match_digits (const known_t *rows, int n, const char *x, const char **id) {
  const char *digits = with_digits(x);
  int         hits   = 0;
  *id = NULL;
  if (strncmp(digits, "maaslin", 7) == 0 && digits[7] && strchr("01456789", digits[7])) return 1;
  for (int k = 0; k < n; k++) {
    int here = strcmp(with_digits(rows[k].name), digits) == 0 || strcmp(with_digits(rows[k].id), digits) == 0;
    for (int j = 0; j < rows[k].n_digits; j++) here |= strcmp(with_digits(rows[k].digits[j]), digits) == 0;
    if (here) { *id = rows[k].id; hits++; }
  }
  if (hits == 1) return 1;
  // (Without its digit it names both.)
  const char *letters = mi_letters(x, strlen(x));
  *id = NULL;
  return *letters && strncmp("maaslin", letters, strlen(letters)) == 0;
}

static const char *lower (const char *s) {
  char *out = (char *) mi_alloc(strlen(s) + 1, 1);
  size_t k = 0;
  for (; s[k]; k++) out[k] = s[k] >= 'A' && s[k] <= 'Z' ? (char) (s[k] + 32) : s[k];
  out[k] = '\0';
  return out;
}

const char *mi_schema_match (const char *from, const char *x) {

  if (strncmp(from, "metrics:", 8) == 0) return mi_metric_match(x, from + 8);
  int                    n;
  const mi_schema_row_t *r = rows_of(from, &n);
  for (int k = 0; k < n; k++) if (strcmp(r[k].id, x) == 0) return r[k].id;
  if (strcmp(from, "wrappers") == 0) return NULL;
  if (strcmp(from, "gradients") == 0) {
    x = lower(x);
    for (int k = 0; k < n; k++) if (strcmp(r[k].id, x) == 0) return r[k].id;
    return NULL;
  }
  if (strcmp(from, "norms") == 0) {
    const char **norms;
    return mi_schema_norms(x, &norms) == 1 ? norms[0] : NULL;
  }
  known_t *rows = (known_t *) mi_alloc(MAX_ROWS, sizeof(known_t));
  n = known_as(mi_schema_open(NULL), from, rows);
  const char *id;
  if (strcmp(from, "da_tests") == 0 && match_digits(rows, n, x, &id)) return id;
  const char *needle = mi_letters(x, strlen(x));
  if (!*needle) return NULL;

  // A test's name that is another wrapper's is none here.
  static const char *const TESTS[] = { "dist_tests", "alpha_tests", "da_tests" }, *const OWN[] = { "DIST_TESTS", "ALPHA_TESTS", "DA_TESTS" };
  static const char *const OTHERS[] = { "DIST_TESTS", "ALPHA_TESTS", "DA_TESTS", "COUNT_ORDS", "ORDINATIONS" };
  for (int t = 0; t < 3; t++) {
    if (strcmp(from, TESTS[t]) != 0 || mi_is_method(OWN[t], needle)) continue;
    for (int k = 0; k < 5; k++) if (strcmp(OTHERS[k], OWN[t]) != 0 && mi_is_method(OTHERS[k], needle)) return NULL;
  }
  mi_registry_t *reg  = (mi_registry_t *) mi_alloc((size_t) n + 1, sizeof(mi_registry_t));
  const char    *hits[MAX_ROWS + 1];
  for (int k = 0; k < n; k++) { mi_registry_t one = { rows[k].id, from, rows[k].name, *rows[k].more ? rows[k].more : NULL }; reg[k] = one; }
  return mi_match_name(reg, n, needle, from, hits) == 1 ? hits[0] : NULL;
}
