// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Tables and trees of text (text_table.h).

#include "text_table.h"
#include "frame.h"       // mi_match_names(), mi_label()
#include "frame_data.h"  // MI_PARTS, MI_SPLIT_FNS
#include "read_tree.h"


//======================================================
// Reading a table: cli_table_read().
//======================================================
#define BAD(...) bad(src, mi_text(__VA_ARGS__))

MI_NORET static void bad (const mi_source_t *src, const char *why) {
  mi_input_error(src->arg, NULL, "%s: the table \"%s\" %s", src->label, src->file, why);
}

typedef struct {
  char   *s;
  size_t  n;     // Bytes, without the end of the line.
  double  no;    // Its number in the file, from 1.
} line_t;

static size_t n_fields (const line_t *l) {
  size_t n = 1;
  for (const char *p = l->s, *end = l->s + l->n; (p = (const char *) memchr(p, '\t', (size_t) (end - p))) != NULL; p++) n++;
  return n;
}

// The next line that is not empty, from *at; 0 at the end.
static int next_line (char **at, char *end, double *no, line_t *l) {
  while (*at < end) {
    char *nl = (char *) memchr(*at, '\n', (size_t) (end - *at));
    l->s = *at;
    l->n = (size_t) ((nl ? nl : end) - *at);
    l->no = ++*no;
    *at = nl ? nl + 1 : end;
    if (l->n && l->s[l->n - 1] == '\r') l->n--;
    if (l->n) return 1;
  }
  return 0;
}

// The fields of a line, one after another where the line was, each ending in
// a NUL: a field wholly in double quotes loses them, and "" in it is ".
static void split_line (line_t *l) {
  char *in = l->s, *end = l->s + l->n, *out = l->s;
  for (;;) {
    char *tab = (char *) memchr(in, '\t', (size_t) (end - in)), *stop = tab ? tab : end;
    if (stop - in > 1 && *in == '"' && stop[-1] == '"') {
      for (in++; in < stop - 1; in++) {
        *out++ = *in;
        if (*in == '"' && in + 1 < stop - 1 && in[1] == '"') in++;
      }
    }
    else { memmove(out, in, (size_t) (stop - in)); out += stop - in; }
    // (At most where the tab was, or the end of the line, which nothing
    // reads again.)
    *out++ = '\0';
    if (!tab) return;
    in = tab + 1;
  }
}

static const char *next_field (const char *s) {
  return s + strlen(s) + 1;
}

static int is_any (const char *s, const char *a, const char *b) {
  for (int k = 0; k < 2; k++) {
    const char *t = k ? b : a, *p = s;
    while (*p && (*p >= 'A' && *p <= 'Z' ? *p + 32 : *p) == *t) { p++; t++; }
    if (!*p && !*t) return 1;
  }
  return 0;
}

static int is_taxonomy (const char *name) {
  return is_any(name, "taxonomy", "consensus lineage");
}

MI_NORET static void no_columns (const mi_text_table_t *t, const mi_source_t *src) {
  BAD("has no column but its taxonomy, \"%s\".", t->columns[0]);
}

// Names that are there, and unlike each other.
static void check_names (const char *const *x, int n, const char *what, const char *name, const mi_source_t *src) {
  for (int k = 0; k < n; k++)
    if (!*x[k]) BAD("has %s without a%s %s.", what, *name == 'i' ? "n" : "", name);
  int *first;
  mi_match_names(x, n, x, n, &first);
  for (int k = 0; k < n; k++)
    if (first[k] != k) BAD("has two %s with the %s \"%s\".", what, name, x[k]);
}

mi_text_table_t *mi_table_text_read (char *text, size_t n, const mi_source_t *src) {

  char  *end = text + n, *at = text;
  double no  = 0;
  line_t head, l;

  // The header: the first line that isn't a comment.
  int some;
  while ((some = next_line(&at, end, &no, &head)) && *head.s == '#' && !memchr(head.s, '\t', head.n)) {}
  if (!some) BAD("is empty.");

  // The rows' lines.
  char  *body   = at;
  double before = no, n_lines = 0, first_no = 0;
  size_t p = 0;
  while (next_line(&at, end, &no, &l)) {
    size_t k = n_fields(&l);
    if (!n_lines++) {
      size_t n_head = n_fields(&head);
      p        = k;
      first_no = l.no;
      if (n_head != p && n_head + 1 != p) BAD("has %.0f fields in line %.0f, but %.0f in its header.", (double) p, l.no, (double) n_head);
    }
    else if (k != p) BAD("has %.0f fields in line %.0f, but %.0f in line %.0f.", (double) k, l.no, (double) p, first_no);
  }
  if (!n_lines) BAD("has a header and no rows.");
  if (p < 2)    BAD("has one column: is it separated by tabs?");
  if (n_lines >= INT_MAX || p >= INT_MAX) BAD("is too large.");

  mi_text_table_t *t = (mi_text_table_t *) mi_alloc(1, sizeof(mi_text_table_t));
  memset(t, 0, sizeof(*t));
  t->n_cols  = (int) p - 1;
  t->columns = (const char **) mi_alloc(p, sizeof(const char *));
  t->ids     = (const char **) mi_alloc((size_t) n_lines, sizeof(const char *));
  t->cells   = (const char **) mi_alloc((size_t) n_lines, sizeof(const char *));

  // A header one field short has no name for the first column.
  size_t n_head = n_fields(&head);
  split_line(&head);
  const char *f = head.s;
  t->corner = "";
  if (n_head == p) { t->corner = f; f = next_field(f); }
  for (int j = 0; j < t->n_cols; j++) { t->columns[j] = f; if (j + 1 < t->n_cols) f = next_field(f); }

  at = body;
  no = before;
  while (next_line(&at, end, &no, &l)) {
    split_line(&l);
    const char *cells = next_field(l.s);
    // QIIME 2's directive, a row of the columns' types.
    if (!t->n_rows && !t->types && strcmp(l.s, "#q2:types") == 0) {
      t->types = (const char **) mi_alloc(p, sizeof(const char *));
      for (int j = 0; j < t->n_cols; j++) { t->types[j] = cells; if (j + 1 < t->n_cols) cells = next_field(cells); }
      continue;
    }
    t->ids[t->n_rows]     = l.s;
    t->cells[t->n_rows++] = cells;
  }

  if (!t->n_rows) BAD("has a header and no rows.");

  // A BIOM table as text: features in rows, and perhaps their taxonomy last.
  t->biom = strcmp(t->corner, "#OTU ID") == 0 || strcmp(t->corner, "#OTUID") == 0;
  if (t->biom && is_taxonomy(t->columns[t->n_cols - 1])) {
    if (t->n_cols == 1) no_columns(t, src);
    t->n_cols--;
  }

  // One row per pair, as a table of distances is written: its ids repeat.
  t->pairs = strcmp(t->corner, "item1") == 0 && strcmp(t->columns[0], "item2") == 0;

  if (!t->pairs) check_names(t->ids, t->n_rows, "rows", "id", src);
  check_names(t->columns, t->n_cols, "columns", "name", src);
  return t;
}


//======================================================
// Cells as numbers: CLI_NUMBER, cli_numbers().
//======================================================
enum { CELL_MISSING, CELL_INTEGER, CELL_NUMBER, CELL_TEXT };

static int cell_kind (const char *s) {
  if (!*s || strcmp(s, "NA") == 0) return CELL_MISSING;
  if (strcmp(s, "NaN") == 0)       return CELL_NUMBER;
  if (*s == '+' || *s == '-') s++;
  if (strcmp(s, "Inf") == 0) return CELL_NUMBER;
  int before = 0, after = 0, whole = 1;
  while (*s >= '0' && *s <= '9') { s++; before = 1; }
  if (*s == '.') { s++; whole = 0; while (*s >= '0' && *s <= '9') { s++; after = 1; } }
  if (!before && !after) return CELL_TEXT;
  if (*s == 'e' || *s == 'E') {
    whole = 0;
    s++;
    if (*s == '+' || *s == '-') s++;
    if (!(*s >= '0' && *s <= '9')) return CELL_TEXT;
    while (*s >= '0' && *s <= '9') s++;
  }
  return *s ? CELL_TEXT : whole ? CELL_INTEGER : CELL_NUMBER;
}

static double cell_number (const char *s) {
  if (strcmp(s, "NaN") == 0) return NAN;
  double sign = *s == '-' ? -1 : 1;
  if (strcmp(*s == '+' || *s == '-' ? s + 1 : s, "Inf") == 0) return sign * INFINITY;
  return strtod(s, NULL);
}

// # nocov start: the command-line program's (src/cli/)
int mi_is_number_text (const char *s) {
  int kind = cell_kind(s);
  return kind == CELL_INTEGER || kind == CELL_NUMBER;
}

double mi_number_of_text (const char *s) {
  return cell_number(s);
}
// # nocov end

// The numbers of columns `from` to `to` - 1, column by column, as integers or
// doubles, or row by row (`turn`: the matrix the other way round); an error
// for the first cell, column by column, that is no number.
static mi_node *numbers_of (const mi_text_table_t *t, int from, int to, int turn, const mi_source_t *src) {

  int    whole = 1, bad_row = 0, bad_col = to;
  size_t rows  = (size_t) t->n_rows, cols = (size_t) (to - from);
  for (int i = 0; i < t->n_rows; i++) {
    const char *s = t->cells[i];
    for (int j = 0; j < to; j++) {
      if (j) s = next_field(s);
      if (j < from) continue;
      if (j >= bad_col) break;
      int kind = cell_kind(s);
      if (kind == CELL_TEXT) { bad_row = i; bad_col = j; break; }
      if (kind == CELL_NUMBER || (kind == CELL_INTEGER && whole && !(fabs(strtod(s, NULL)) <= INT_MAX))) whole = 0;
    }
  }
  if (bad_col < to) {
    const char *s = t->cells[bad_row];
    for (int j = 0; j < bad_col; j++) s = next_field(s);
    BAD("has \"%s\", which is not a number, in column \"%s\" of \"%s\".", s, t->columns[bad_col], t->ids[bad_row]);
  }

  if (cols && rows > SIZE_MAX / sizeof(double) / cols) BAD("is too large."); // # nocov
  mi_node *x = mi_node_new(NULL, whole ? MI_T_INTEGER : MI_T_DOUBLE, rows * cols);
  for (size_t i = 0; i < rows; i++) {
    const char *s = t->cells[i];
    for (int j = 0; j < to; j++) {
      if (j) s = next_field(s);
      if (j < from) continue;
      size_t k  = turn ? (size_t) (j - from) + cols * i : i + rows * (size_t) (j - from);
      int    na = cell_kind(s) == CELL_MISSING;
      if (whole) x->v.i[k] = na ? MI_NA_INT  : (int) strtod(s, NULL);
      else       x->v.d[k] = na ? MI_NA_REAL : cell_number(s);
    }
  }
  return x;
}

mi_node *mi_table_text_matrix (const mi_text_table_t *t, int turn, const mi_source_t *src) {
  mi_node *x   = numbers_of(t, 0, t->n_cols, turn, src);
  mi_node *dim = mi_node_new(NULL, MI_T_INTEGER, 2), *dn = mi_node_new(NULL, MI_T_LIST, 2);
  dim->v.i[turn != 0] = t->n_rows;
  dim->v.i[turn == 0] = t->n_cols;
  // (No rows, or no columns, have no names in R.)
  if (t->n_rows) dn->v.list[turn != 0] = mi_node_wrap(NULL, MI_T_STRING, t->ids,     (size_t) t->n_rows);
  if (t->n_cols) dn->v.list[turn == 0] = mi_node_wrap(NULL, MI_T_STRING, t->columns, (size_t) t->n_cols);
  mi_node_set_attr(NULL, x, "dim", dim);
  mi_node_set_attr(NULL, x, "dimnames", dn);
  return x;
}


mi_node *mi_table_text_counts (const mi_text_table_t *t, int columns, const mi_source_t *src) {
  mi_text_table_t own = *t;
  int             p   = t->n_cols - 1;
  if (!t->biom && is_taxonomy(t->columns[p])) {
    if (columns) {
      if (!p) no_columns(t, src);
      own.n_cols--;
    }
    for (int i = 0; i < t->n_rows && !columns; i++) {
      const char *s = t->cells[i];
      for (int j = 0; j < p; j++) s = next_field(s);
      if (cell_kind(s) == CELL_TEXT)
        BAD("has text in its last column, \"%s\", where --samples rows says that the counts of a feature are: \"%s\" of \"%s\". Take the column out; "
            "or, if the samples are in columns, leave out --samples rows: a taxonomy is then left out.", t->columns[p], s, t->ids[i]);
    }
  }
  return mi_table_text_matrix(&own, columns, src);
}


//======================================================
// Sample metadata: cli_frame().
//======================================================
static int among (const char *s, const char *const *words, int n) {
  for (int k = 0; k < n; k++) if (strcmp(words[k], s) == 0) return k;
  return -1;
}

// A factor of the column's values, `level` of each (from 0; -1: missing).
static mi_node *factor_of (const int *level, int n, const char *const *levels, int n_levels) {
  mi_node *x = mi_node_new(NULL, MI_T_INTEGER, (size_t) n);
  for (int i = 0; i < n; i++) x->v.i[i] = level[i] < 0 ? MI_NA_INT : level[i] + 1;
  mi_node_set_attr(NULL, x, "levels", mi_node_wrap(NULL, MI_T_STRING, levels, (size_t) n_levels));
  mi_node_set_attr(NULL, x, "class",  mi_node_string(NULL, "factor"));
  return x;
}

static mi_node *numbers_in (const char *const *x, const char *na, int n) {
  int ints = 1;
  for (int i = 0; i < n && ints; i++)
    if (!na[i]) ints = cell_kind(x[i]) == CELL_INTEGER && fabs(strtod(x[i], NULL)) <= INT_MAX;
  mi_node *out = mi_node_new(NULL, ints ? MI_T_INTEGER : MI_T_DOUBLE, (size_t) n);
  for (int i = 0; i < n; i++) {
    if (ints) out->v.i[i] = na[i] ? MI_NA_INT  : (int) strtod(x[i], NULL);
    else      out->v.d[i] = na[i] ? MI_NA_REAL : cell_number(x[i]);
  }
  return out;
}

// Whether a goes after b as numbers, NaN after all others.
static int goes_after (double a, double b) {
  return mi_isnan(a) ? !mi_isnan(b) : !mi_isnan(b) && a > b;
}

typedef struct { double x; int at; } place_t;

static int by_number (const void *a, const void *b) {
  const place_t *p = (const place_t *) a, *q = (const place_t *) b;
  return goes_after(p->x, q->x) ? 1 : goes_after(q->x, p->x) ? -1 : p->at - q->at;
}

// Column j, whose values are `x`: `na` says which are missing.
static mi_node *column_of (const mi_text_table_t *t, int j, const char *const *x, char *na, const mi_column_types_t *say, const mi_source_t *src) {

  static const char *const NA[] = { "NA" };
  const char        *name = t->columns[j];
  const char *const *none = say && say->missing.n ? say->missing.s : NA;
  int                n    = t->n_rows, n_none = say && say->missing.n ? say->missing.n : 1, *at;
  int all_num = 1, all_na = 1, all_lgl = 1, first_text = -1;
  for (int i = 0; i < n; i++) {
    na[i] = !*x[i] || among(x[i], none, n_none) >= 0;
    if (na[i]) continue;
    int kind = cell_kind(x[i]);
    all_na   = 0;
    if (kind != CELL_INTEGER && kind != CELL_NUMBER) { all_num = 0; if (first_text < 0) first_text = i; }
    all_lgl &= strcmp(x[i], "TRUE") == 0 || strcmp(x[i], "True") == 0 || strcmp(x[i], "true") == 0 ||
               strcmp(x[i], "FALSE") == 0 || strcmp(x[i], "False") == 0 || strcmp(x[i], "false") == 0;
  }

  for (int k = 0; say && k < say->n_levels; k++) {
    const mi_strs_t *lev = &say->levels[k].levels;
    if (strcmp(say->levels[k].column, name) != 0 || !lev->n) continue;
    mi_match_names(lev->s, lev->n, lev->s, lev->n, &at);
    for (int l = 0; l < lev->n; l++)
      if (at[l] != l) mi_input_error(src->arg, NULL, "%s: column \"%s\" is given the level \"%s\" twice.", src->label, name, lev->s[l]);
    mi_match_names(x, n, lev->s, lev->n, &at);
    for (int i = 0; i < n; i++) {
      if (na[i]) { at[i] = -1; continue; }
      if (at[i] < 0)
        mi_input_error(src->arg, NULL, "%s: column \"%s\" has the value \"%s\", which is not among the levels given for it.", src->label, name, x[i]);
    }
    return factor_of(at, n, lev->s, lev->n);
  }

  int categorical = say && among(name, say->categorical.s, say->categorical.n) >= 0;
  int numeric     = !categorical && say && among(name, say->numeric.s, say->numeric.n) >= 0;
  if (!categorical && !numeric && t->types) {
    categorical = is_any(t->types[j], "categorical", "categorical");
    numeric     = is_any(t->types[j], "numeric",     "numeric");
  }
  if (numeric && !all_num)
    mi_input_error(src->arg, NULL, "%s: column \"%s\" has \"%s\", which is not a number. If it means a missing value, say so with --data.missing.",
                   src->label, name, x[first_text]);
  if (numeric || (!categorical && all_num && !all_na)) return numbers_in(x, na, n);

  if (!categorical && all_lgl && !all_na) {
    mi_node *out = mi_node_new(NULL, MI_T_LOGICAL, (size_t) n);
    for (int i = 0; i < n; i++) out->v.i[i] = na[i] ? MI_NA_INT : *x[i] == 'T' || *x[i] == 't';
    return out;
  }

  // Categories that are numbers are in the order of the numbers.
  if (categorical && all_num && !all_na) {
    mi_match_names(x, n, x, n, &at);
    place_t *lev = (place_t *) mi_alloc((size_t) n, sizeof(place_t));
    int      m   = 0, *rank = (int *) mi_alloc((size_t) n, sizeof(int));
    for (int i = 0; i < n; i++) if (!na[i] && at[i] == i) { lev[m].x = cell_number(x[i]); lev[m++].at = i; }
    qsort(lev, (size_t) m, sizeof(place_t), by_number);
    const char **levels = (const char **) mi_alloc((size_t) m, sizeof(const char *));
    for (int k = 0; k < m; k++) { levels[k] = x[lev[k].at]; rank[lev[k].at] = k; }
    for (int i = 0; i < n; i++) at[i] = na[i] ? -1 : rank[at[i]];
    return factor_of(at, n, levels, m);
  }

  mi_node *out = mi_node_new(NULL, MI_T_STRING, (size_t) n);
  for (int i = 0; i < n; i++) out->v.s[i] = na[i] ? NULL : x[i];
  return out;
}

static const char *names_text (const char *const *s, int n) {
  size_t len = 1;
  for (int k = 0; k < n; k++) len += strlen(s[k]) + 2;
  char *out = (char *) mi_alloc(len, 1), *at = out;
  for (int k = 0; k < n; k++) { if (k) { *at++ = ','; *at++ = ' '; } size_t m = strlen(s[k]); memcpy(at, s[k], m); at += m; }
  *at = '\0';
  return out;
}

// The columns from `from` to `to` - 1.
static mi_node *columns_of (const mi_text_table_t *t, int from, int to, const mi_column_types_t *say, const mi_source_t *src) {
  int          n   = t->n_rows;
  const char **at  = (const char **) mi_alloc((size_t) n, sizeof(const char *));
  const char **x   = (const char **) mi_alloc((size_t) n, sizeof(const char *));
  char        *na  = (char *) mi_alloc((size_t) n, 1);
  mi_node     *out = mi_node_new(NULL, MI_T_LIST, (size_t) (to - from));
  for (int i = 0; i < n; i++) at[i] = t->cells[i];
  for (int j = 0; j < to; j++) {
    for (int i = 0; i < n; i++) {
      if (j) at[i] = next_field(at[i]);
      x[i] = at[i];
    }
    if (j >= from) out->v.list[j - from] = column_of(t, j, x, na, say, src);
  }
  return out;
}

mi_node *mi_table_text_data (const mi_text_table_t *t, const mi_column_types_t *say, const mi_source_t *src) {

  // (One set of types serves every metadata table of a call.)
  for (int k = 0; say && k < say->categorical.n + say->numeric.n + say->n_levels; k++) {
    int         j    = k - say->categorical.n, l = j - say->numeric.n;
    const char *name = j < 0 ? say->categorical.s[k] : l < 0 ? say->numeric.s[j] : say->levels[l].column;
    if (among(name, t->columns, t->n_cols) < 0)
      BAD("has no column \"%s\", whose type is given. Its columns: %s.", name, names_text(t->columns, t->n_cols));
  }
  mi_node *df = columns_of(t, 0, t->n_cols, say, src);
  mi_node_set_attr(NULL, df, "names",     mi_node_wrap(NULL, MI_T_STRING, t->columns, (size_t) t->n_cols));
  mi_node_set_attr(NULL, df, "row.names", mi_node_wrap(NULL, MI_T_STRING, t->ids, (size_t) t->n_rows));
  mi_node_set_attr(NULL, df, "class",     mi_node_string(NULL, "data.frame"));
  return df;
}

mi_node *mi_table_text_values (const mi_text_table_t *t, const char *part, const mi_source_t *src) {
  int j = part ? among(part, t->columns, t->n_cols) : t->n_cols == 1 ? 0 : -1;
  if (j < 0)
    mi_input_error(src->arg, NULL, "%s: %s. Its columns: %s.", src->label,
                   part ? mi_text("the table \"%s\" has no column \"%s\"", src->file, part)
                        : mi_text("name the column to use, as in \"@%s::%s\"", src->file, t->columns[0]),
                   names_text(t->columns, t->n_cols));
  mi_node *x = columns_of(t, j, j + 1, NULL, src)->v.list[0];
  mi_node_set_attr(NULL, x, "names", mi_node_wrap(NULL, MI_T_STRING, t->ids, (size_t) t->n_rows));
  return x;
}


//======================================================
// Distances: cli_dist().
//======================================================
static double at_of (const mi_node *x, size_t k) {
  if (x->type == MI_T_DOUBLE) return x->v.d[k];
  return x->v.i[k] == MI_NA_INT ? MI_NA_REAL : x->v.i[k];
}

// The place of the pair i > j in the lower triangle of n, column by column.
static size_t pair_at (size_t n, size_t i, size_t j) {
  return n * j - j * (j + 1) / 2 + i - j - 1;
}

static mi_node *dist_node (double *d, size_t n, const char **labels) {
  mi_node *x    = mi_node_wrap(NULL, MI_T_DOUBLE, d, n ? n * (n - 1) / 2 : 0);
  mi_node *size = mi_node_integer(NULL, (int) n);
  mi_node_set_attr(NULL, x, "Size",   size);
  if (n) mi_node_set_attr(NULL, x, "Labels", mi_node_wrap(NULL, MI_T_STRING, labels, n));
  mi_node_set_attr(NULL, x, "Diag",   mi_node_logical(NULL, 0));
  mi_node_set_attr(NULL, x, "Upper",  mi_node_logical(NULL, 0));
  mi_node_set_attr(NULL, x, "class",  mi_node_string(NULL, "dist"));
  return x;
}

static mi_node *dist_from_pairs (const mi_text_table_t *t, const char *part, const mi_source_t *src) {

  int j = -1;
  if (part)                { for (int k = 0; k < t->n_cols && j < 0; k++) if (strcmp(t->columns[k], part) == 0) j = k; }
  else if (t->n_cols == 2) j = 1;
  if (j < 1) {
    const char *all = "";
    for (int k = 1; k < t->n_cols; k++) all = mi_text("%s%s%s", all, k > 1 ? ", " : "", t->columns[k]);
    BAD("has a row per pair, with the values %s: name one of them, as in \"%s::%s\".", all, src->file, t->columns[t->n_cols - 1]);
  }

  // The items, in the order that they come in, and each row's two.
  if (t->n_rows > INT_MAX / 2) BAD("is too large."); // # nocov
  int          m     = 2 * t->n_rows, n = 0, *item;
  const char **names = (const char **) mi_alloc((size_t) m + 1, sizeof(const char *));
  for (int i = 0; i < t->n_rows; i++) { names[2 * i] = t->ids[i]; names[2 * i + 1] = t->cells[i]; }
  mi_match_names(names, m, names, m, &item);
  const char **labels = (const char **) mi_alloc((size_t) m + 1, sizeof(const char *));
  for (int k = 0; k < m; k++) {
    if (item[k] == k) { labels[n] = names[k]; item[k] = n++; }
    else              item[k] = item[item[k]];   // (Numbered already: it came before.)
  }

  size_t size = (size_t) n, all = size * (size - 1) / 2;
  if (n < 2) all = 0;
  char *seen = NULL;
  int   ok   = all == (size_t) t->n_rows;
  if (ok) { seen = (char *) mi_alloc(all + 1, 1); memset(seen, 0, all + 1); }
  for (int i = 0; i < t->n_rows && ok; i++) {
    int a = item[2 * i], b = item[2 * i + 1];
    if (a == b) { ok = 0; break; }
    size_t k = a > b ? pair_at(size, (size_t) a, (size_t) b) : pair_at(size, (size_t) b, (size_t) a);
    if (seen[k]) ok = 0;
    seen[k] = 1;
  }
  if (!ok) BAD("must have every pair of its %d items in one row, and only one.", n);

  mi_node *x = numbers_of(t, j, j + 1, 0, src);
  double  *d = (double *) mi_alloc(all + 1, sizeof(double));
  for (int i = 0; i < t->n_rows; i++) {
    int a = item[2 * i], b = item[2 * i + 1];
    d[a > b ? pair_at(size, (size_t) a, (size_t) b) : pair_at(size, (size_t) b, (size_t) a)] = at_of(x, (size_t) i);
  }
  return dist_node(d, size, labels);
}

mi_node *mi_table_text_dist (const mi_text_table_t *t, const char *part, const mi_source_t *src) {

  if (t->pairs) return dist_from_pairs(t, part, src);

  int *col;
  if (t->n_rows != t->n_cols || mi_match_names(t->ids, t->n_rows, t->columns, t->n_cols, &col))
    BAD("is not a table of distances: its rows and its columns have different names.");
  mi_node *x = numbers_of(t, 0, t->n_cols, 0, src);
  size_t   n = (size_t) t->n_rows;
#define CELL(i, j) at_of(x, (i) + n * (size_t) col[j])

  for (size_t i = 0; i < n; i++)
    if (!(CELL(i, i) == 0)) BAD("is not a table of distances: its diagonal is not 0.");
  double *d = (double *) mi_alloc(n * (n + 1) / 2 + 1, sizeof(double));
  for (size_t j = 0, k = 0; j < n; j++)
    for (size_t i = j + 1; i < n; i++, k++) {
      double lower = CELL(i, j), upper = CELL(j, i), off = fabs(lower - upper);
      if (off > 1e-8 * fmax(1, fabs(lower)) || off > 1e-8 * fmax(1, fabs(upper)))
        BAD("is not a table of distances: it is not symmetric.");
      d[k] = lower;
    }
#undef CELL
  return dist_node(d, n, t->ids);
}


//======================================================
// Trees: read_tree() (R/read_tree.r).
//======================================================
static mi_node *label_node (const newick_t *nw, const newick_label_t *lab, size_t n) {
  mi_node *x = mi_node_new(NULL, MI_T_STRING, n);
  for (size_t k = 0; k < n; k++) {
    char *s = (char *) mi_alloc((size_t) lab[k].len + 1, 1);
    memcpy(s, nw->text + lab[k].beg, (size_t) lab[k].len);
    s[lab[k].len] = '\0';
    x->v.s[k]     = s;
  }
  return x;
}

mi_node *mi_tree_text_read (const char *text, size_t n, int underscores, const mi_source_t *src) {

  if (n > INT_MAX && !src) mi_input_error(NULL, NULL, "Invalid Newick string: it is too large for a tree.");
  if (n > INT_MAX) mi_input_error(src->arg, NULL, "%s: the file \"%s\" is too large for a tree.", src->label, src->file);
  newick_t nw;
  newick_open_from(&nw, text, n, 1, src);

  mi_node *edge = mi_node_new(NULL, MI_T_INTEGER, 2 * nw.n_edges), *dim = mi_node_new(NULL, MI_T_INTEGER, 2);
  mi_node *size = mi_node_new(NULL, MI_T_DOUBLE, nw.n_edges);
  dim->v.i[0]   = (int) nw.n_edges;
  dim->v.i[1]   = 2;
  mi_node_set_attr(NULL, edge, "dim", dim);
  newick_read(&nw, underscores, edge->v.i, size->v.d);

  // Neither lengths that are all 0 nor inner nodes without a name are kept.
  int lengths = 0, labels = 0;
  for (size_t k = 0; k < nw.n_edges; k++) lengths |= !mi_isnan(size->v.d[k]) && size->v.d[k] != 0;
  for (size_t k = 0; k < nw.n_nodes; k++) labels  |= nw.node_label[k].len > 0;

  size_t   m    = 0;
  mi_node *tree = mi_node_new(NULL, MI_T_LIST, (size_t) (3 + lengths + labels));
  mi_node_set(NULL, tree, m++, "edge",      edge);
  mi_node_set(NULL, tree, m++, "Nnode",     mi_node_integer(NULL, (int) nw.n_nodes));
  mi_node_set(NULL, tree, m++, "tip.label", label_node(&nw, nw.leaf_label, nw.n_leafs));
  if (lengths) mi_node_set(NULL, tree, m++, "edge.length", size);
  if (labels)  mi_node_set(NULL, tree, m++, "node.label",  label_node(&nw, nw.node_label, nw.n_nodes));
  mi_node_set_attr(NULL, tree, "class", mi_node_string(NULL, "phylo"));
  mi_node_set_attr(NULL, tree, "order", mi_node_string(NULL, "cladewise"));
  return tree;
}


//======================================================
// Results as tables: cli_table_text() of as.data.frame().
//======================================================

// Text without a tab or a line's end; NA for a missing one.
static void out_plain (const mi_out_t *out, const char *s) {
  if (!s) { mi_out(out, "NA"); return; }
  for (;;) {
    size_t n = strcspn(s, "\t\r\n");
    if (n) out->put(out->ctx, s, n);
    s += n;
    if (!*s++) return;
    mi_out(out, " ");
  }
}

// Name k of `names`, or its number where there are none.
static void out_name (const mi_out_t *out, const mi_node *names, size_t k) {
  if (names) out_plain(out, names->v.s[k]); else mi_out_number(out, (double) k + 1);
}

static void out_value (const mi_out_t *out, const mi_node *x, size_t k) {
  if (x->type == MI_T_DOUBLE)            mi_out_number(out, x->v.d[k]);
  else if (x->v.i[k] == MI_NA_INT)       mi_out(out, "NA");
  else                                   mi_out_number(out, x->v.i[k]);
}

static const mi_node *text_attr (const mi_node *x, const char *name, size_t n) {
  const mi_node *a = mi_node_attr(x, name);
  return a && a->type == MI_T_STRING && a->n == n ? a : NULL;
}

// A data frame, but for one whose rows have names of their own.
static int out_frame (const mi_out_t *out, const mi_node *x) {

  const mi_node *rows = mi_node_attr(x, "row.names"), *names = mi_node_attr(x, "names");
  if (!rows || rows->type != MI_T_INTEGER || !names) return 0;
  size_t        n    = (size_t) mi_df_rows(x);
  const char ***text = (const char ***) mi_alloc(x->n + 1, sizeof(char **));
  for (size_t j = 0; j < x->n; j++) {
    const mi_node *c = x->v.list[j];
    if (c->n != n || c->type == MI_T_LIST || c->type == MI_T_NULL) return 0;
    text[j] = mi_is_numeric(c) ? NULL : mi_labels(c);
  }
  for (size_t j = 0; j < x->n; j++) { if (j) mi_out(out, "\t"); out_plain(out, names->v.s[j]); }
  mi_out(out, "\n");
  for (size_t i = 0; i < n; i++) {
    for (size_t j = 0; j < x->n; j++) {
      if (j) mi_out(out, "\t");
      if (text[j]) out_plain(out, text[j][i]); else out_value(out, x->v.list[j], i);
    }
    mi_out(out, "\n");
  }
  return 1;
}

static int is_frame (const mi_node *x) {
  return x && x->type == MI_T_LIST && mi_node_inherits(x, "data.frame");
}

// result_parts(), and as.data.frame()'s choice of one.
const mi_node *mi_result_part (const mi_node *x, const char *part) {

  if (!part || !is_frame(x) || strcmp(part, "matrix") == 0) return x;
  const mi_node *info = mi_node_attr(x, ".mieco"), *kind = mi_node_get(info, "kind"), *fn = mi_node_get(info, "fn"), *split = NULL;
  const char    *can = NULL, *main = NULL, *all = "";
  for (size_t k = 0; kind && kind->type == MI_T_STRING && k < kind->n; k++) {
    if (!can) can = mi_words_of(MI_PARTS, kind->v.s[k]);
    if (strcmp(kind->v.s[k], "split") == 0) split = mi_node_attr(x, "split");
  }
  for (size_t k = 0; split && fn && fn->type == MI_T_STRING && MI_SPLIT_FNS[k].fn; k++)
    if (strcmp(MI_SPLIT_FNS[k].fn, fn->v.s[0]) == 0) main = MI_SPLIT_FNS[k].main;
  if (!main && can) main = mi_word(can, 0);

  // The own table, those among the attributes, and the levels of a split.
  int            n   = 0;
  const mi_node *hit = NULL;
  for (int k = -1; k < 0 || (can && mi_word(can, k)); k++) {
    const char    *name = k < 0 ? main : mi_word(can, k);
    const mi_node *own  = k < 0 ? x : mi_node_attr(x, name);
    if (!name || !is_frame(own) || (k >= 0 && main && strcmp(name, main) == 0)) continue;
    all = mi_text("%s%s\"%s\"", all, n++ ? ", " : "", name);
    if (strcmp(name, part) == 0) hit = own;
  }
  if (split) {
    all = mi_text("%s%s\"levels\"", all, n++ ? ", " : "");
    if (strcmp(part, "levels") == 0) hit = mi_node_get(split, "levels");
  }
  if (hit) return hit;
  if (n > 1) mi_input_error("part", NULL, "This result has no part \"%s\". Its parts: %s.", part, all);
  mi_input_error("part", NULL, "This result has one table, so it has no part \"%s\": leave `part` out.", part);
}

int mi_out_result_table (const mi_out_t *out, const mi_node *x, const char *part) {

  int square = part && strcmp(part, "matrix") == 0;
  if (is_frame(x) && !square) return out_frame(out, x);
  if (x->type != MI_T_DOUBLE && x->type != MI_T_INTEGER) return 0;
  const mi_node *kind   = mi_node_get(mi_node_attr(x, ".mieco"), "kind"), *method = text_attr(x, "method", 1);
  const char    *what   = kind && kind->type == MI_T_STRING && kind->n ? kind->v.s[0] : NULL;
  const char    *metric = method ? method->v.s[0] : NULL;
  if (!what) return 0;

  if (strcmp(what, "alpha") == 0 && !square) {
    const mi_node *names = text_attr(x, "names", x->n);
    mi_out(out, "sample\t");
    out_plain(out, metric ? metric : "value");
    mi_out(out, "\n");
    for (size_t k = 0; k < x->n; k++) {
      out_name(out, names, k);
      mi_out(out, "\t");
      out_value(out, x, k);
      mi_out(out, "\n");
    }
    return 1;
  }

  if (strcmp(what, "dist") != 0) return 0;
  int size = mi_int_of(mi_node_attr(x, "Size"), 0);
  if (size < 0 || (double) size * (size - 1.0) / 2 != (double) x->n) return 0;
  size_t         n      = (size_t) size;
  const mi_node *labels = text_attr(x, "Labels", n);

  if (square) {
    for (size_t j = 0; j < n; j++) { mi_out(out, "\t"); out_name(out, labels, j); }
    mi_out(out, "\n");
    for (size_t i = 0; i < n; i++) {
      out_name(out, labels, i);
      for (size_t j = 0; j < n; j++) {
        mi_out(out, "\t");
        if (i == j) mi_out(out, "0"); else out_value(out, x, i > j ? pair_at(n, i, j) : pair_at(n, j, i));
      }
      mi_out(out, "\n");
    }
    return 1;
  }

  // The other values that the result holds per pair.
  // (`order` is of the items, of which three have as many as they have pairs.)
  static const char *const OTHER[] = { "Size", "Labels", "Diag", "Upper", "method", "call", "order", "class", ".mieco" };
  const char *name = metric && strcmp(metric, "item1") != 0 && strcmp(metric, "item2") != 0 ? metric : "distance";
  int        *more = (int *) mi_alloc((size_t) x->n_attr + 1, sizeof(int)), n_more = 0;
  for (int a = 0; a < x->n_attr && n >= 2; a++) {
    int own = strcmp(x->attr_name[a], name) == 0;
    for (int k = 0; k < 9; k++) own |= strcmp(x->attr_name[a], OTHER[k]) == 0;
    const mi_node *v = x->attr[a];
    if (!own && mi_is_numeric(v) && !mi_node_attr(v, "dim") && v->n == x->n) more[n_more++] = a;
  }
  mi_out(out, "item1\titem2\t");
  out_plain(out, name);
  for (int k = 0; k < n_more; k++) { mi_out(out, "\t"); out_plain(out, x->attr_name[more[k]]); }
  mi_out(out, "\n");
  for (size_t j = 0, k = 0; j < n; j++)
    for (size_t i = j + 1; i < n; i++, k++) {
      out_name(out, labels, j);
      mi_out(out, "\t");
      out_name(out, labels, i);
      mi_out(out, "\t");
      out_value(out, x, k);
      for (int e = 0; e < n_more; e++) { mi_out(out, "\t"); out_value(out, x->attr[more[e]], k); }
      mi_out(out, "\n");
    }
  return 1;
}
