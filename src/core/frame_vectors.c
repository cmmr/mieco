// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Vectors, factors and data frames as nodes (frame_data.h): what a handler
// takes samples of, and what it builds its result from. alpha_factor() is
// ported from R/alpha_tests.r (MIT, the owner's); the rest is written for this.

#include "frame_data.h"
#include "call.h"
#include "select.h"


//======================================================
// Vectors.
//======================================================
int mi_is_atomic (const mi_node *x) {
  return x && x->type >= MI_T_LOGICAL && x->type <= MI_T_STRING;
}

int mi_is_missing (const mi_node *x, size_t k) {
  switch (x->type) {
    case MI_T_LOGICAL:
    case MI_T_INTEGER: return x->v.i[k] == MI_NA_INT;
    case MI_T_DOUBLE:  return mi_isnan(x->v.d[k]);
    case MI_T_STRING:  return x->v.s[k] == NULL;
    case MI_T_LIST:    return x->v.list[k]->n == 1 && x->v.list[k]->type != MI_T_LIST && mi_is_missing(x->v.list[k], 0);
  }
  return 0;
}

// Values `at` (from 0, or -1) of x, without attributes.
static mi_node *take_values (const mi_node *x, const int *at, size_t n) {
  mi_node *out = mi_node_new(mi_result_pool(), x->type, n);
  for (size_t k = 0; k < n; k++) {
    int i = at[k], ok = i >= 0 && (size_t) i < x->n;
    switch (x->type) {
      case MI_T_LOGICAL:
      case MI_T_INTEGER: out->v.i[k] = ok ? x->v.i[i] : MI_NA_INT;  break;
      case MI_T_DOUBLE:  out->v.d[k] = ok ? x->v.d[i] : MI_NA_REAL; break;
      case MI_T_STRING:  out->v.s[k] = ok ? mi_pool_string(mi_result_pool(), x->v.s[i]) : NULL; break;
      case MI_T_LIST:    if (ok) out->v.list[k] = mi_result_node(x->v.list[i]); break;
    }
  }
  return out;
}

// The classes whose vectors stay what they are when some values are taken,
// with the attributes that say what the values mean.
static void keep_class (const mi_node *x, mi_node *out) {
  static const char *const CLASSES[] = { "factor", "Date", "POSIXct", "difftime", "AsIs", NULL };
  static const char *const KEPT[]    = { "levels", "units", "class", "tzone", ".order", NULL };
  int k = 0;
  while (CLASSES[k] && !mi_node_inherits(x, CLASSES[k])) k++;
  if (!CLASSES[k] && !mi_node_attr(x, ".order")) return;
  for (int a = 0; KEPT[a]; a++) {
    const mi_node *v = mi_node_attr(x, KEPT[a]);
    if (v) mi_node_set_attr(mi_result_pool(), out, KEPT[a], mi_result_node(v));
  }
}

mi_node *mi_take (const mi_node *x, const int *at, int n) {
  mi_node       *out   = take_values(x, at, (size_t) n);
  const mi_node *names = mi_node_attr(x, "names");
  if (names) mi_node_set_attr(mi_result_pool(), out, "names", take_values(names, at, (size_t) n));
  keep_class(x, out);
  return out;
}

mi_node *mi_take_rows (const mi_node *x, const int *at, int n, int margin) {

  mi_pool *pool = mi_result_pool();
  const mi_node *dim = mi_node_attr(x, "dim"), *names = mi_node_attr(x, "dimnames");
  int  nr = mi_int_of(dim, 0), nc = mi_int_of(dim, 1);
  int  or = margin == 2 ? nr : n, oc = margin == 2 ? n : nc;
  int *cell = (int *) mi_alloc((size_t) or * (size_t) oc + 1, sizeof(int));
  for (int j = 0; j < oc; j++)
    for (int i = 0; i < or; i++) {
      int r = margin == 2 ? i : at[i], c = margin == 2 ? at[j] : j;
      cell[(size_t) j * (size_t) or + (size_t) i] = r + c * nr;
    }
  mi_node *out = take_values(x, cell, (size_t) or * (size_t) oc);
  mi_node *d   = mi_node_new(pool, MI_T_INTEGER, 2);
  d->v.i[0] = or;
  d->v.i[1] = oc;
  mi_node_set_attr(pool, out, "dim", d);
  if (names && names->type == MI_T_LIST && names->n == 2) {
    mi_node *dn = mi_node_new(pool, MI_T_LIST, 2);
    for (int m = 0; m < 2; m++) {
      const mi_node *s = names->v.list[m];
      dn->v.list[m] = s->type == MI_T_NULL || m != margin - 1 ? mi_result_node(s) : take_values(s, at, (size_t) n);
    }
    if (mi_node_attr(names, "names")) mi_node_set_attr(pool, dn, "names", mi_result_node(mi_node_attr(names, "names")));
    mi_node_set_attr(pool, out, "dimnames", dn);
  }
  return out;
}

mi_node *mi_strings (const char *const *s, int n) {
  mi_node *x = mi_node_new(mi_result_pool(), MI_T_STRING, (size_t) n);
  for (int k = 0; k < n; k++) x->v.s[k] = mi_pool_string(mi_result_pool(), s[k]);
  return x;
}

mi_node *mi_ints (const int *v, int n) {
  mi_node *x = mi_node_new(mi_result_pool(), MI_T_INTEGER, (size_t) n);
  if (n) memcpy(x->v.i, v, (size_t) n * sizeof(int));
  return x;
}

mi_node *mi_dbls (const double *v, int n) {
  mi_node *x = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) n);
  for (int k = 0; k < n; k++) x->v.d[k] = mi_isnan(v[k]) ? NAN : v[k];
  return x;
}

mi_node *mi_string (const char *s) { return mi_node_string(mi_result_pool(), s); }
mi_node *mi_int    (int v)         { return mi_node_integer(mi_result_pool(), v); }
mi_node *mi_dbl    (double v)      { return mi_node_double(mi_result_pool(), v); }
mi_node *mi_flag   (int v)         { return mi_node_logical(mi_result_pool(), v); }

mi_node *mi_words (const char *const *s) {
  int n = 0;
  while (s[n]) n++;
  return mi_strings(s, n);
}

mi_node *mi_matrix (const double *x, int n, int p, const mi_node *rows, const mi_node *cols) {
  mi_pool *pool = mi_result_pool();
  mi_node *m = mi_node_new(pool, MI_T_DOUBLE, (size_t) n * (size_t) p), *dim = mi_node_new(pool, MI_T_INTEGER, 2);
  if (x && m->n) memcpy(m->v.d, x, m->n * sizeof(double));
  dim->v.i[0] = n;
  dim->v.i[1] = p;
  mi_node_set_attr(pool, m, "dim", dim);
  if (rows || cols) {
    mi_node *dn = mi_node_new(pool, MI_T_LIST, 2);
    if (rows) dn->v.list[0] = mi_result_node(rows);
    if (cols) dn->v.list[1] = mi_result_node(cols);
    mi_node_set_attr(pool, m, "dimnames", dn);
  }
  return m;
}

mi_node *mi_list (int n, ...) {
  mi_pool *pool = mi_result_pool();
  mi_node *x    = mi_node_new(pool, MI_T_LIST, (size_t) n);
  va_list  ap;
  va_start(ap, n);
  for (int k = 0; k < n; k++) {
    const char *name  = va_arg(ap, const char *);
    mi_node    *value = va_arg(ap, mi_node *);
    mi_node_set(pool, x, (size_t) k, name, value ? value : mi_node_null(pool));
  }
  va_end(ap);
  return x;
}

void mi_set (mi_node *x, const char *name, mi_node *value) {
  if (value && value->type != MI_T_NULL) mi_node_set_attr(mi_result_pool(), x, name, value);
}


//======================================================
// Factors.
//======================================================

// "2020-02-29", of days since 1970 (the Gregorian calendar, from its rules).
const char *mi_date_text (double days) {
  long long z = (long long) floor(days) + 719468;             // From 0000-03-01.
  long long era = (z >= 0 ? z : z - 146096) / 146097;         // 400 years each.
  int doe = (int) (z - era * 146097);
  int yoe = (doe - doe / 1460 + doe / 36524 - doe / 146096) / 365;
  int doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
  int mp  = (5 * doy + 2) / 153, day = doy - (153 * mp + 2) / 5 + 1, month = mp < 10 ? mp + 3 : mp - 9;
  // (The year as an int: Windows' old runtime has no %lld.)
  return mi_text("%04d-%02d-%02d", (int) (era * 400 + yoe + (month <= 2)), month, day);
}

// 1 for a vector that R's sort() and as.character() take as the values that
// the node has; else the name of its class.
static const char *odd_class (const mi_node *x) {
  static const char *const PLAIN[] = { "factor", "ordered", "Date", "AsIs", "mieco", "numeric", "integer", "character", "logical" };
  const mi_node *cls = mi_node_attr(x, "class");
  if (!cls || cls->type != MI_T_STRING) return NULL;
  for (size_t k = 0; k < cls->n; k++) {
    size_t j = 0;
    while (j < sizeof(PLAIN) / sizeof(PLAIN[0]) && strcmp(PLAIN[j], cls->v.s[k]) != 0) j++;
    if (j == sizeof(PLAIN) / sizeof(PLAIN[0])) return cls->v.s[k];
  }
  return NULL;
}

void mi_factor_keep (const mi_factor_t *g, const char *keep, mi_factor_t *out) {
  mi_factor_t r = *g;
  int *to = (int *) mi_alloc((size_t) g->n_levels + 1, sizeof(int));
  r.levels   = (const char **) mi_alloc((size_t) g->n_levels + 1, sizeof(char *));
  r.code     = (int *) mi_alloc((size_t) g->n + 1, sizeof(int));
  r.n_levels = 0;
  for (int j = 0; j < g->n_levels; j++) {
    to[j] = keep[j] ? r.n_levels : -1;
    if (keep[j]) r.levels[r.n_levels++] = g->levels[j];
  }
  r.na_level = g->na_level >= 0 ? to[g->na_level] : -1;
  for (int i = 0; i < g->n; i++) r.code[i] = g->code[i] < 0 ? -1 : to[g->code[i]];
  *out = r;
}

static int has_level (const char *const *s, size_t n, const char *x) {
  for (size_t k = 0; k < n; k++) if (s[k] && strcmp(s[k], x) == 0) return 1;
  return 0;
}

// The text of the value `v` of an object that only its binding can read
// (`.order`: its values in order, `values`, with their `labels`).
static const char *ordered_label (const mi_node *order, double v) {
  const mi_node *all = mi_node_get(order, "values");
  const double  *s   = mi_doubles(all);
  size_t lo = 0, hi = all->n;
  while (lo < hi) { size_t mid = lo + (hi - lo) / 2; if (s[mid] < v) lo = mid + 1; else hi = mid; }
  return lo < all->n ? mi_node_get(order, "labels")->v.s[lo] : NULL;
}

// `merge`: numbers of one text are one level (alpha_factor()).
static void read_factor (const mi_node *x, const char *what, int merge, mi_factor_t *g) {

  const char    *odd   = mi_is_atomic(x) ? odd_class(x) : NULL;
  const mi_node *order = odd ? mi_node_attr(x, ".order") : NULL;
  if (odd && !order)
    mi_not_native(what, "`%s` has values of the class \"%s\", which only R's mieco can put in order. Give them as numbers, as text or as a factor.", what, odd);
  if (!mi_is_atomic(x))
    mi_input_error(what, NULL, "`%s` must have one number, text or logical value per sample.", what);
  memset(g, 0, sizeof(*g));
  g->na_level = -1;
  g->n     = (int) x->n;
  g->names = mi_node_attr(x, "names");

  // Text, true and false, and factors: as a formula reads them.
  if (x->type == MI_T_STRING || x->type == MI_T_LOGICAL || mi_node_inherits(x, "factor")) {
    mi_column_t      c;
    mi_formula_err_t err;
    if (mi_column_read(x, what, NULL, &c, &err)) mi_formula_raise(&err); // # nocov: a vector has no such error
    g->code     = (int *) c.code;
    g->n_levels = c.n_levels;
    g->levels   = c.levels;
    g->ordered  = c.ordered;
    // The level NA (addNA()), by a name of its own.
    for (int j = 0; j < g->n_levels; j++) if (!g->levels[j]) {
      const char *name = "NA";
      for (int k = 1; has_level(g->levels, (size_t) g->n_levels, name); k++) name = mi_text("NA.%d", k);
      g->levels[j] = name;
      g->na_level  = j;
    }
  }

  // Numbers, in their order; those of one text are one level.
  else {
    int     whole = x->type == MI_T_INTEGER, date = mi_node_inherits(x, "Date"), m = 0;
    double *v = (double *) mi_alloc(x->n + 1, sizeof(double)), *s = (double *) mi_alloc(x->n + 1, sizeof(double));
    int    *of = (int *) mi_alloc(x->n + 1, sizeof(int));
    for (int i = 0; i < g->n; i++) {
      v[i] = whole ? (x->v.i[i] == MI_NA_INT ? NAN : x->v.i[i]) : x->v.d[i];
      if (!mi_isnan(v[i])) s[m++] = v[i];
    }
    sort_values(s, m);
    int u = 0;
    for (int k = 0; k < m; k++) if (!u || s[u - 1] != s[k]) s[u++] = s[k];
    g->levels = (const char **) mi_alloc((size_t) u + 1, sizeof(char *));
    for (int k = 0; k < u; k++) {
      const char *t = order ? ordered_label(order, s[k]) : date ? mi_date_text(s[k]) : whole ? mi_text("%.0f", s[k]) : mi_as_character(s[k]);
      int at = g->n_levels - 1;
      // (An hour of autumn comes twice, by the clock.)
      for (int j = order && merge ? at - 1 : -1; j >= 0; j--) if (strcmp(g->levels[j], t) == 0) { at = j; break; }
      if (!merge || at < 0 || strcmp(g->levels[at], t) != 0) { at = g->n_levels; g->levels[g->n_levels++] = t; }
      of[k] = at;
    }
    g->code = (int *) mi_alloc(x->n + 1, sizeof(int));
    for (int i = 0; i < g->n; i++) {
      int lo = 0, hi = u;   // The first that is not below v[i].
      while (lo < hi) { int mid = lo + (hi - lo) / 2; if (s[mid] < v[i]) lo = mid + 1; else hi = mid; }
      g->code[i] = mi_isnan(v[i]) ? -1 : of[lo];
    }
  }

  // Without the levels that no value has.
  char *used = (char *) mi_alloc((size_t) g->n_levels + 1, 1);
  memset(used, 0, (size_t) g->n_levels + 1);
  for (int i = 0; i < g->n; i++) if (g->code[i] >= 0) used[g->code[i]] = 1;
  mi_factor_keep(g, used, g);
}

void mi_factor_read (const mi_node *x, const char *what, mi_factor_t *g) { read_factor(x, what, 1, g); }
void mi_groups_read (const mi_node *x, const char *what, mi_factor_t *g) { read_factor(x, what, 0, g); }

mi_node *mi_factor_node (const mi_factor_t *g) {
  static const char *const PLAIN[] = { "factor", NULL }, *const ORDERED[] = { "ordered", "factor", NULL };
  mi_pool *pool = mi_result_pool();
  mi_node *x    = mi_node_new(pool, MI_T_INTEGER, (size_t) g->n);
  for (int i = 0; i < g->n; i++) x->v.i[i] = g->code[i] < 0 ? MI_NA_INT : g->code[i] + 1;
  if (g->names) mi_node_set_attr(pool, x, "names", mi_result_node(g->names));
  mi_node_set_attr(pool, x, "levels", mi_strings(g->levels, g->n_levels));
  mi_node_set_attr(pool, x, "class",  mi_words(g->ordered ? ORDERED : PLAIN));
  return x;
}

void mi_contrast_sides (const mi_factor_t *g, const mi_node *contrast, int *trt, int *ref, int *side) {

  if (g->n_levels < 2) mi_input_error("groups", NULL, "`groups` must have at least two different values.");

  if (contrast && contrast->type != MI_T_NULL) {
    int ok = mi_is_atomic(contrast) && contrast->n == 2;
    const char **s = ok ? mi_labels(contrast) : NULL;
    if (!ok || mi_is_missing(contrast, 0) || !s[0])
      mi_input_error("contrast", NULL, "`contrast` must be two groups, c(treatment, reference), or c(treatment, NA) to compare with all other samples.");
    int at[2] = { -1, -1 };
    for (int k = 0; k < 2; k++) {
      if (k && (mi_is_missing(contrast, 1) || !s[1])) break;
      while (++at[k] < g->n_levels) if (strcmp(g->levels[at[k]], s[k]) == 0) break;
      if (at[k] < g->n_levels) continue;
      const char *all = "";
      for (int j = 0; j < g->n_levels; j++) all = mi_text("%s%s\"%s\"", all, j ? ", " : "", g->levels[j]);
      mi_input_error("contrast", NULL, "`contrast` group \"%s\" is not one of the groups in `groups` (with samples): %s.", s[k], all);
    }
    if (at[0] == at[1]) mi_input_error("contrast", NULL, "The two groups in `contrast` must be different.");
    *trt = at[0];
    *ref = at[1];
  }
  for (int i = 0; i < g->n; i++)
    side[i] = g->code[i] == *trt ? 1 : g->code[i] == *ref || *ref < 0 ? 2 : 0;
}


//======================================================
// Data frames.
//======================================================
mi_node *mi_df_new (int n_rows) {
  static const char *const CLASS[] = { "data.frame", NULL };
  mi_pool *pool = mi_result_pool();
  mi_node *df = mi_node_new(pool, MI_T_LIST, 0), *rows = mi_node_new(pool, MI_T_INTEGER, (size_t) n_rows);
  for (int i = 0; i < n_rows; i++) rows->v.i[i] = i + 1;
  mi_node_set_attr(pool, df, "names", mi_node_new(pool, MI_T_STRING, 0));
  mi_node_set_attr(pool, df, "row.names", rows);
  mi_node_set_attr(pool, df, "class", mi_words(CLASS));
  return df;
}

int mi_df_rows (const mi_node *df) {
  return (int) mi_node_attr(df, "row.names")->n;
}

void mi_df_row_names (mi_node *df, const char *const *names) {
  mi_node_set_attr(mi_result_pool(), df, "row.names", mi_strings(names, mi_df_rows(df)));
}

void mi_df_built (mi_node *df) {
  mi_node *rows = mi_node_attr(df, "row.names");
  mi_node_set_attr(mi_result_pool(), df, "row.names", NULL);
  mi_node_set_attr(mi_result_pool(), df, "row.names", rows);
}

// The place of a column, or a new one after the last.
static size_t df_place (mi_node *df, const char *name) {
  mi_pool *pool  = mi_result_pool();
  mi_node *names = mi_node_attr(df, "names");
  for (size_t k = 0; k < df->n; k++) if (names->v.s[k] && strcmp(names->v.s[k], name) == 0) return k;
  mi_node    **cols = (mi_node **)    mi_pool_alloc(pool, df->n + 1, sizeof(mi_node *));
  const char **nms  = (const char **) mi_pool_alloc(pool, df->n + 1, sizeof(char *));
  if (df->n) {
    memcpy(cols, df->v.list, df->n * sizeof(mi_node *));
    memcpy(nms,  names->v.s, df->n * sizeof(char *));
  }
  nms[df->n]  = mi_pool_string(pool, name);
  df->v.list  = cols;
  names->v.s  = nms;
  names->n    = df->n + 1;
  return df->n++;
}

void mi_df_add (mi_node *df, const char *name, mi_node *column) {
  if (column->n != (size_t) mi_df_rows(df)) mi_error("Internal error: the column `%s` has %d values for %d rows.", name, (int) column->n, mi_df_rows(df)); // # nocov
  size_t k = df_place(df, name);
  df->v.list[k] = column;
}

void mi_df_bind (mi_node *df, const mi_node *more) {
  for (size_t k = 0; k < more->n; k++) mi_df_add(df, mi_data_name(more, (int) k), more->v.list[k]);
}

// The columns `x` (n of them) as one: of the first's type, but for one of
// missing values alone, which is of any. Factors get the levels of all.
static mi_node *stack_columns (const mi_node *const *x, int n) {

  mi_pool *pool = mi_result_pool();
  size_t   m = 0, at = 0;
  int      type = MI_T_LOGICAL, first = 0;
  for (int k = n - 1; k >= 0; k--) { m += x[k]->n; if (x[k]->type != MI_T_LOGICAL) { type = x[k]->type; first = k; } }
  mi_node   *out = mi_node_new(pool, type, m);
  int        fac = mi_node_inherits(x[first], "factor");
  mi_names_t lev = { NULL, 0, 0 };
  if (fac) for (int k = 0; k < n; k++) {
    const mi_node *l = mi_node_attr(x[k], "levels");
    if (l) for (size_t j = 0; j < l->n; j++) mi_names_add(&lev, l->v.s[j] ? l->v.s[j] : "NA");
  }
  for (int k = 0; k < n; k++) {
    // (Where each level of this one is among those of all.)
    const mi_node *l  = fac ? mi_node_attr(x[k], "levels") : NULL;
    int           *to = (int *) mi_alloc(l ? l->n + 1 : 1, sizeof(int));
    for (size_t j = 0; l && j < l->n; j++) to[j] = mi_names_find(&lev, l->v.s[j] ? l->v.s[j] : "NA") + 1;
    for (size_t i = 0; i < x[k]->n; i++, at++) {
      int same = x[k]->type == type;
      switch (type) {
        case MI_T_LOGICAL:
        case MI_T_INTEGER: {
          int v = same ? x[k]->v.i[i] : MI_NA_INT;
          out->v.i[at] = !fac ? v : l && v >= 1 && (size_t) v <= l->n ? to[v - 1] : MI_NA_INT;
          break;
        }
        case MI_T_DOUBLE: out->v.d[at] = !same ? MI_NA_REAL : x[k]->v.d[i]; break;
        case MI_T_STRING: out->v.s[at] = !same ? NULL : x[k]->v.s[i];       break;
        case MI_T_LIST:   if (same) out->v.list[at] = x[k]->v.list[i];      break;
      }
    }
  }
  if (fac) {
    mi_node_set_attr(pool, out, "levels", mi_strings(lev.s, lev.n));
    mi_node_set_attr(pool, out, "class",  mi_result_node(mi_node_attr(x[first], "class")));
  }
  else if (n && mi_node_inherits(x[0], "Date")) mi_node_set_attr(pool, out, "class", mi_node_string(pool, "Date"));
  return out;
}

mi_node *mi_df_stack (const mi_node *const *tables, int n) {
  int rows = 0;
  for (int k = 0; k < n; k++) rows += mi_df_rows(tables[k]);
  mi_node *df = mi_df_new(rows);
  const mi_node **x = (const mi_node **) mi_alloc((size_t) n + 1, sizeof(mi_node *));
  for (size_t c = 0; n && c < tables[0]->n; c++) {
    for (int k = 0; k < n; k++) x[k] = tables[k]->v.list[c];
    mi_df_add(df, mi_data_name(tables[0], (int) c), stack_columns(x, n));
  }
  return df;
}

mi_node *mi_df_by_row (const mi_node *const *tables, int n) {
  mi_node *all = mi_df_stack(tables, n), *df = mi_df_new(mi_df_rows(all));
  int      m   = n ? mi_df_rows(tables[0]) : 0;
  int     *at  = (int *) mi_alloc((size_t) m * (size_t) n + 1, sizeof(int));
  for (int i = 0; i < m; i++) for (int k = 0; k < n; k++) at[i * n + k] = k * m + i;
  for (size_t c = 0; c < all->n; c++) mi_df_add(df, mi_data_name(all, (int) c), mi_take(all->v.list[c], at, m * n));
  return df;
}


//======================================================
// The registries (frame_tables.c), and titles.
//======================================================
const char *mi_words_of (const mi_words_t *table, const char *name) {
  for (; table->name; table++) if (strcmp(table->name, name) == 0) return table->words;
  return NULL;
}

const char *mi_word (const char *words, int k) {
  if (!words) return NULL;
  for (; k > 0 && *words; k--) {
    words += strcspn(words, " ");
    words += strspn(words, " ");
  }
  return *words ? mi_text("%.*s", (int) strcspn(words, " "), words) : NULL;
}

const char *mi_title_of (const char *what, const char *from) {
  return from && *from ? mi_text("%s of %s", what, from) : what;
}

static mi_node *limits_node (void) {
  int n = 0;
  while (MI_LIMITS[n].name) n++;
  mi_node *name = mi_node_new(mi_result_pool(), MI_T_STRING, (size_t) n), *lo = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) n),
          *hi   = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) n);
  for (int k = 0; k < n; k++) { name->v.s[k] = MI_LIMITS[k].name; lo->v.d[k] = MI_LIMITS[k].min; hi->v.d[k] = MI_LIMITS[k].max; }
  return mi_list(3, "name", name, "min", lo, "max", hi);
}

// As a list: the words of each name.
static mi_node *words_node (const mi_words_t *t) {
  size_t n = 0;
  while (t[n].name) n++;
  mi_node *out = mi_node_new(mi_result_pool(), MI_T_LIST, n);
  for (size_t k = 0; k < n; k++) {
    int m = 0;
    while (mi_word(t[k].words, m)) m++;
    mi_node *x = mi_node_new(mi_result_pool(), MI_T_STRING, (size_t) m);
    for (int j = 0; j < m; j++) x->v.s[j] = mi_pool_string(mi_result_pool(), mi_word(t[k].words, j));
    mi_node_set(mi_result_pool(), out, k, t[k].name, x);
  }
  return out;
}

mi_node *mi_frame_limits (void) { return limits_node(); }

mi_node *mi_frame_registries (void) {

  size_t n = 0, m = 0;
  while (MI_TITLES[n].fn) n++;
  while (MI_SPLIT_FNS[m].fn) m++;
  mi_node *titles = mi_node_new(mi_result_pool(), MI_T_STRING, n), *names = mi_node_new(mi_result_pool(), MI_T_STRING, n);
  for (size_t k = 0; k < n; k++) { titles->v.s[k] = MI_TITLES[k].title; names->v.s[k] = MI_TITLES[k].fn; }
  mi_set(titles, "names", names);

  mi_node *split = mi_node_new(mi_result_pool(), MI_T_LIST, m);
  for (size_t k = 0; k < m; k++) {
    const mi_split_fn_t *s = &MI_SPLIT_FNS[k];
    const mi_words_t w[] = { { "input", s->input }, { "vars", s->vars }, { "main", s->main }, { "unit", s->unit },
                             { "tables", s->tables }, { "keep", s->keep }, { "draws", s->draws }, { "more", s->more }, { NULL, NULL } };
    mi_node_set(mi_result_pool(), split, k, s->fn, words_node(w));
  }
  size_t   q = 0;
  while (MI_COUNT_LIMITS[q].fn) q++;
  mi_node *counts = mi_df_new((int) q), *of = mi_node_new(mi_result_pool(), MI_T_STRING, q), *arg = mi_node_new(mi_result_pool(), MI_T_STRING, q), *most = mi_node_new(mi_result_pool(), MI_T_DOUBLE, q);
  for (size_t k = 0; k < q; k++) { of->v.s[k] = MI_COUNT_LIMITS[k].fn; arg->v.s[k] = MI_COUNT_LIMITS[k].arg; most->v.d[k] = MI_COUNT_LIMITS[k].most; }
  mi_df_add(counts, "fn", of);
  mi_df_add(counts, "arg", arg);
  mi_df_add(counts, "most", most);
  size_t   v = 0;
  while (MI_DA_SETTINGS[v].id) v++;
  mi_node *varied = mi_node_new(mi_result_pool(), MI_T_STRING, v);
  for (size_t k = 0; k < v; k++) {
    const mi_da_setting_t *d = &MI_DA_SETTINGS[k];
    varied->v.s[k] = mi_pool_string(mi_result_pool(), mi_text("%s %s %s %s: %s", d->id, d->setting, d->number ? "number" : "name", d->by_default ? "TRUE" : "FALSE", d->values));
  }
  return mi_list(8, "counts", counts, "da_effects", words_node(MI_DA_EFFECTS), "da_settings", varied, "titles", titles, "plots", words_node(MI_PLOTS), "parts", words_node(MI_PARTS),
                 "split_plots", words_node(MI_SPLIT_PLOTS), "split", split);
}

const char *mi_value_title (const char *label) {
  const char *name = mi_metric_title(label);
  if (name) return name;
  for (int k = 0; label && MI_TITLES[k].fn; k++)
    if (MI_TITLES[k].values && strcmp(MI_TITLES[k].fn, label) == 0) return MI_TITLES[k].title;
  return label;
}
