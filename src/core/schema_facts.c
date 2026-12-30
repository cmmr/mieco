// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What a request's check knows of the data: a data frame of sample metadata, or
// a summary of the data. Ported from mieco's own R code: schema_data(),
// data_column() (R/mieco_resolve.r). And the nodes as R's functions look at them.

#include "schema_ask.h"
#include "study_keys.h"

#include <limits.h>


//======================================================
// Nodes.
//======================================================
const mi_node *ask_get (const mi_node *list, const char *name) {
  return list && name && list->type == MI_T_LIST ? mi_node_get(list, name) : NULL;
}

const char *ask_one (const mi_node *x) {
  return x && x->type == MI_T_STRING && x->n == 1 ? x->v.s[0] : NULL;
}

const char *ask_text (const mi_node *list, const char *name) {
  return ask_one(ask_get(list, name));
}

int ask_true (const mi_node *list, const char *name) {
  const mi_node *x = ask_get(list, name);
  return x && x->type == MI_T_LOGICAL && x->n == 1 && x->v.i[0] == 1;
}

int ask_number (const mi_node *list, const char *name, double *x) {
  return mi_one_number(ask_get(list, name), x);
}

size_t ask_length (const mi_node *x) {
  if (is_null(x)) return 0;
  if (x->type == MI_T_FORMULA) return x->v.s[0] && x->v.s[0][0] == '~' ? 2 : 3;
  return x->n;
}

int ask_has (const mi_node *x, const char *word) {
  for (size_t k = 0; word && x && x->type == MI_T_STRING && k < x->n; k++) if (same(x->v.s[k], word)) return 1;
  return 0;
}

int ask_among (const char *word, const char *words) {
  size_t n = strlen(word);
  for (const char *w = words; w && n; ) {
    size_t len = strcspn(w, " ");
    if (len == n && memcmp(w, word, n) == 0) return 1;
    w = w[len] ? w + len + 1 : NULL;
  }
  return 0;
}

int ask_is_vector (const mi_node *x) { return mi_is_atomic(x) && x->n; }

int ask_flat (const mi_node *x) {
  if (!x || x->type != MI_T_LIST) return 0;
  for (size_t k = 0; k < x->n; k++) if (!mi_is_atomic(x->v.list[k]) || x->v.list[k]->n != 1) return 0;
  return 1;
}

static void leaves (const mi_node *x, size_t *n, int *type, mi_node *out) {
  if (x->type == MI_T_LIST) { for (size_t k = 0; k < x->n; k++) leaves(x->v.list[k], n, type, out); return; }
  if (!mi_is_atomic(x)) return;
  // (A factor gives its labels, as one alone doesn't in R, but as several of other levels do.)
  int own = mi_node_inherits(x, "factor") ? MI_T_STRING : x->type;
  if (own > *type && !out) *type = own;
  const char **s = out && out->type == MI_T_STRING ? mi_labels(x) : NULL;
  for (size_t k = 0; out && k < x->n; k++) {
    if (s) out->v.s[*n + k] = s[k];
    else if (out->type == MI_T_DOUBLE) out->v.d[*n + k] = x->type == MI_T_DOUBLE ? x->v.d[k] : x->v.i[k] == MI_NA_INT ? MI_NA_REAL : x->v.i[k];
    else out->v.i[*n + k] = x->v.i[k];
  }
  *n += x->n;
}

const mi_node *ask_unlist (const mi_node *x) {
  if (!x || x->type != MI_T_LIST) return x;
  size_t n    = 0;
  int    type = MI_T_NULL;
  leaves(x, &n, &type, NULL);
  if (type == MI_T_NULL) return NULL;
  mi_node *out = mi_node_new(NULL, type, n);
  n = 0;
  leaves(x, &n, &type, out);
  return out;
}

const char *const *ask_strings (const mi_node *x) {
  x = ask_unlist(x);
  return x ? mi_labels(x) : NULL;
}

const mi_node *ask_words (const char *const *s, int n) {
  return mi_node_wrap(NULL, MI_T_STRING, s, (size_t) n);
}

const mi_node *ask_word (const char *s) { return mi_node_string(NULL, s); }


//======================================================
// One variable: data_column().
//======================================================
static int cmp_text (const void *a, const void *b) { return strcmp(*(const char *const *) a, *(const char *const *) b); }

static int cmp_number (const void *a, const void *b) {
  double x = *(const double *) a, y = *(const double *) b;
  return (x > y) - (x < y);
}

static int count_sorted (const double *x, int n) {
  int k = n > 0;
  for (int i = 1; i < n; i++) k += x[i] != x[i - 1];
  return k;
}

void ask_describe (const mi_node *x, facts_t *f) {

  int n = 0;
  f->n_levels   = f->n_constant = NONE;
  f->n_distinct = NONE;
  f->n_missing  = 0;
  for (size_t k = 0; k < x->n; k++) f->n_missing += mi_is_missing(x, k);

  if (mi_is_numeric(x)) {
    const double *d = mi_doubles(x);
    double       *v = (double *) mi_alloc(x->n + 1, sizeof(double));
    for (size_t k = 0; k < x->n; k++) if (!mi_isnan(d[k])) v[n++] = d[k];
    qsort(v, (size_t) n, sizeof(double), cmp_number);
    f->cls        = OF_NUMBERS;
    f->n_distinct = count_sorted(v, n);
    return;
  }

  f->cls    = OF_CATEGORIES;
  f->factor = mi_node_inherits(x, "factor");
  if (f->factor) {
    const mi_node *lev  = mi_node_attr(x, "levels");
    int            m    = lev && lev->type == MI_T_STRING ? (int) lev->n : 0;
    double        *size = (double *) mi_alloc((size_t) m + 1, sizeof(double));
    memset(size, 0, ((size_t) m + 1) * sizeof(double));
    for (size_t k = 0; x->type == MI_T_INTEGER && k < x->n; k++) if (x->v.i[k] >= 1 && x->v.i[k] <= m) size[x->v.i[k] - 1]++;
    f->levels   = m ? lev->v.s : NULL;
    f->n_levels = m;
    f->size     = size;
    return;
  }

  const char *const *s   = mi_is_atomic(x) ? mi_labels(x) : NULL;
  const char       **all = (const char **) mi_alloc(x->n + 1, sizeof(char *));
  for (size_t k = 0; s && k < x->n; k++) if (s[k]) all[n++] = s[k];
  qsort(all, (size_t) n, sizeof(char *), cmp_text);
  double *size = (double *) mi_alloc((size_t) n + 1, sizeof(double));
  int     m    = 0;
  for (int k = 0; k < n; k++) {
    if (m && strcmp(all[m - 1], all[k]) == 0) { size[m - 1]++; continue; }
    size[m]  = 1;
    all[m++] = all[k];
  }
  f->levels   = all;
  f->n_levels = m;
  f->size     = size;
}


//======================================================
// The columns.
//======================================================
int ask_column_at (const info_t *info, const char *name) {
  for (int k = 0; name && k < info->n_columns; k++) if (same(info->names[k], name)) return k;
  return -1;
}

const facts_t *ask_column (const info_t *info, const char *name) {
  int k = ask_column_at(info, name);
  if (k < 0) return NULL;
  facts_t *f = &info->column[k];
  if (f->cls == OF_UNKNOWN) ask_describe(f->x, f);
  return f;
}

// Whether column k is of numbers.
static int of_numbers (const info_t *info, int k) {
  return info->column[k].cls ? info->column[k].cls == OF_NUMBERS : mi_is_numeric(info->column[k].x);
}

const mi_node *ask_columns_node (info_t *info) {
  if (!info->has_columns) return NULL;
  if (info->kinds_of) return info->kinds_of;
  mi_node *out = mi_node_new(NULL, MI_T_LIST, (size_t) info->n_columns);
  for (int k = 0; k < info->n_columns; k++) out->v.list[k] = mi_node_new(NULL, of_numbers(info, k) ? MI_T_DOUBLE : MI_T_STRING, 0);
  mi_node_set_attr(NULL, out, "names", (mi_node *) ask_words(info->names, info->n_columns));
  return info->kinds_of = out;
}

static void frame_columns (const mi_node *data, info_t *info) {
  const mi_node *names = mi_node_attr(data, "names");
  int            n, p;
  mi_data_dim(data, &n, &p);
  info->has_columns = 1;
  info->n_columns   = (int) data->n;
  info->names       = names ? names->v.s : NULL;
  info->n_samples   = n;
  info->frame       = data;
  info->column      = (facts_t *) mi_alloc(data->n + 1, sizeof(facts_t));
  for (size_t k = 0; k < data->n; k++) {
    facts_t f = { NULL, OF_UNKNOWN, NULL, NONE, NULL, NONE, NONE, NONE, NULL, NONE, NONE, data->v.list[k] };
    f.name          = info->names[k];
    f.n_samples     = n;
    info->column[k] = f;
  }
}


//======================================================
// A summary, as a list: schema_data().
//======================================================
static const char *const FIELDS[] = { "columns", "features", "tips", "ranks", "n_samples", "n_features", "tree", "values", "keys", NULL };

static int is_one_of (const char *s, const char *const *words) {
  for (int k = 0; words[k]; k++) if (same(s, words[k])) return 1;
  return 0;
}

// The value of a field when it is one number (which may be missing), else 0.
static int one_number (const mi_node *x, double *out) {
  x = ask_unlist(x);
  if (!mi_is_numeric(x) || x->n != 1) return 0;
  *out = x->type == MI_T_DOUBLE ? x->v.d[0] : x->v.i[0] == MI_NA_INT ? MI_NA_REAL : x->v.i[0];
  return 1;
}

#define COLUMN(field, what) mi_text("`data$columns$%s$" field "` " what, name)

static const char *read_column (const char *name, const mi_node *k, facts_t *f) {

  static const facts_t NOTHING = { NULL, OF_UNKNOWN, NULL, NONE, NULL, NONE, NONE, NONE, NULL, NONE, NONE, NULL };
  const char    *cls = ask_text(k, "class");
  const mi_node *x;
  *f      = NOTHING;
  f->name = name;
  if (!same(cls, "numeric") && !same(cls, "categorical")) return COLUMN("class", "must be \"numeric\" or \"categorical\".");
  f->cls = same(cls, "numeric") ? OF_NUMBERS : OF_CATEGORIES;

  if (!is_null(x = ask_get(k, "levels"))) {
    x = ask_unlist(x);
    f->n_levels = x ? (int) x->n : 0;
    f->levels   = x ? mi_labels(x) : NULL;
  }
  if (!is_null(x = ask_get(k, "n"))) {
    x = ask_unlist(x);
    const double *n  = mi_is_numeric(x) ? mi_doubles(x) : NULL;
    int           ok = (n || !x) && (int) (x ? x->n : 0) == (f->n_levels < 0 ? 0 : f->n_levels);
    for (int l = 0; ok && l < f->n_levels; l++) ok = !mi_isnan(n[l]);
    if (!ok) return COLUMN("n", "must give the samples of each of its `levels`.");
    f->size = n;
  }
  if (!is_null(x = ask_get(k, "n_missing"))  && !one_number(x, &f->n_missing)) return COLUMN("n_missing", "must be a number.");
  if (!is_null(x = ask_get(k, "n_distinct")) && !(one_number(x, &f->n_distinct) && f->n_distinct >= 0)) return COLUMN("n_distinct", "must be a number.");
  if (!is_null(x = ask_get(k, "constant"))) {
    x = ask_unlist(x);
    f->n_constant = x ? (int) x->n : 0;
    f->constant   = x ? mi_labels(x) : NULL;
  }
  if (!is_null(x = ask_get(k, "factor"))) {
    x = ask_unlist(x);
    if (!x || x->type != MI_T_LOGICAL || x->n != 1 || x->v.i[0] == MI_NA_INT) return COLUMN("factor", "must be TRUE or FALSE.");
    f->factor = x->v.i[0];
  }
  return NULL;
}

const char *ask_data (const mi_node *data, info_t *info) {

  static const info_t NOTHING = { 0, 0, NULL, NULL, NULL, NULL, NONE, NONE, NONE, NULL, NULL, NULL, NULL };
  const mi_node      *x;
  double              d;
  *info = NOTHING;
  if (is_null(data)) return NULL;
  if ((x = mi_node_attr(data, ".error")) != NULL) return x->v.s[0];   // (What the binding found.)
  if (mi_node_inherits(data, "data.frame") && data->type == MI_T_LIST) {
    frame_columns(mi_sample_data(data), info);
    info->keys = mi_node_attr(data, ".keys");   // (Of a study's metadata, by the binding.)
    return NULL;
  }

  const mi_node *names = data->type == MI_T_LIST ? mi_node_attr(data, "names") : NULL;
  int            ok    = names != NULL;
  for (size_t k = 0; ok && k < names->n; k++) ok = is_one_of(names->v.s[k], FIELDS);
  if (!ok) return "`data` must be NULL, a data frame of sample metadata, or a list with `columns`, `features`, `tips`, `ranks`, `n_samples`, `n_features`, `tree`, `values` and `keys`.";

  info_t         out  = NOTHING;
  const mi_node *cols = ask_get(data, "columns");
  if (!is_null(cols)) {
    const mi_node *nms = cols->type == MI_T_LIST ? mi_node_attr(cols, "names") : NULL;
    if (cols->type != MI_T_LIST || (cols->n && !nms)) return "`data$columns` must be a list named by column.";
    out.has_columns = 1;
    out.n_columns   = (int) cols->n;
    out.names       = nms ? nms->v.s : NULL;
    out.column      = (facts_t *) mi_alloc(cols->n + 1, sizeof(facts_t));
    for (size_t k = 0; k < cols->n; k++) {
      const char *why = read_column(out.names[k] ? out.names[k] : "NA", cols->v.list[k], &out.column[k]);
      if (why) return why;
    }
  }
  if (!is_null(x = ask_get(data, "values"))) {
    static const char *const VALUES[] = { "counts", "proportions", "abundances", NULL };
    out.values = ask_one(ask_unlist(x));
    if (!is_one_of(out.values, VALUES)) return "`data$values` must be one of: counts, proportions, abundances.";
  }
  if (!is_null(x = ask_get(data, "tree"))) {
    x = ask_unlist(x);
    if (!x || x->type != MI_T_LOGICAL || x->n != 1 || x->v.i[0] == MI_NA_INT) return "`data$tree` must be TRUE or FALSE.";
    out.tree = x->v.i[0];
  }
  else if (!is_null(ask_get(data, "tips"))) out.tree = 1;
  if (!is_null(x = ask_get(data, "features"))) out.features = ask_words(ask_strings(x), ask_unlist(x) ? (int) ask_unlist(x)->n : 0);
  if (!is_null(x = ask_get(data, "ranks")))    out.ranks    = ask_words(ask_strings(x), ask_unlist(x) ? (int) ask_unlist(x)->n : 0);
  if (!is_null(x = ask_get(data, "n_samples"))) {
    if (!one_number(x, &d) || !(d >= 0) || d > INT_MAX) return "`data$n_samples` must be a number.";
    out.n_samples = (int) d;
  }
  if (!is_null(x = ask_get(data, "n_features"))) {
    if (!one_number(x, &d) || !(d >= 0) || d > INT_MAX) return "`data$n_features` must be a number.";
    out.n_features = (int) d;
  }
  else if (out.features) out.n_features = (int) out.features->n;
  if (!is_null(x = ask_get(data, "keys"))) {
    // (From JSON, a list of a text each.)
    const mi_node *nms = mi_node_attr(x, "names");
    mi_node       *all = mi_node_new(NULL, MI_T_STRING, x->n);
    int            good = !x->n || (nms && (x->type == MI_T_STRING || x->type == MI_T_LIST));
    for (size_t k = 0; good && k < x->n; k++) {
      all->v.s[k] = x->type == MI_T_STRING ? x->v.s[k] : ask_one(ask_unlist(x->v.list[k]));
      good = all->v.s[k] && mi_key_named(nms->v.s[k]);
    }
    if (!good) return "`data$keys` must name columns, by \"subject\", \"time\", \"batch\" and \"controls\".";
    if (x->n) mi_node_set_attr(NULL, all, "names", (mi_node *) nms);
    out.keys = all;
  }
  for (int k = 0; k < out.n_columns; k++) out.column[k].n_samples = out.n_samples;
  *info = out;
  return NULL;
}
