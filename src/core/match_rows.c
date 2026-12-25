// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Which row of a table holds each sample: match_rows() of R/design.r (MIT,
// the owner's), from which this is ported, for every binding.

#include "formula.h"

#include <stdio.h>   // snprintf


static uint32_t hash_text (const char *s) {
  uint32_t h = 2166136261u;
  for (; s && *s; s++) { h ^= (unsigned char) *s; h *= 16777619u; }
  return h ^ h >> 15;
}

static int same (const char *a, const char *b) { return a == b || (a && b && strcmp(a, b) == 0); }

// The first place of each of n strings (NULL is one too), by open
// addressing.
typedef struct {
  const char *const *s;
  int               *at;
  uint32_t           mask;
} index_t;

static int look_up (const index_t *x, const char *s) {
  uint32_t k = hash_text(s) & x->mask;
  for (; x->at[k] >= 0; k = (k + 1) & x->mask) if (same(x->s[x->at[k]], s)) return x->at[k];
  return -1;
}

// *twice gets those that are there more than once, each once.
static index_t index_of (const char *const *s, int n, mi_names_t *twice) {
  index_t x;
  size_t  size = 16;
  while (size < 2 * (size_t) n) size *= 2;
  x.s    = s;
  x.mask = (uint32_t) (size - 1);
  x.at   = (int *) mi_alloc(size, sizeof(int));
  for (size_t k = 0; k < size; k++) x.at[k] = -1;
  for (int i = 0; i < n; i++) {
    if (look_up(&x, s[i]) >= 0) { mi_names_add(twice, s[i] ? s[i] : "NA"); continue; }
    uint32_t k = hash_text(s[i]) & x.mask;
    while (x.at[k] >= 0) k = (k + 1) & x.mask;
    x.at[k] = i;
  }
  return x;
}

static int is_number (const char *s) {
  if (!s || !*s) return 0;
  for (; *s; s++) if (*s < '0' || *s > '9') return 0;
  return 1;
}

static const char *paste (const char *first, ...) {
  mi_text_t t = { NULL, 0, 0 };
  va_list   ap;
  va_start(ap, first);
  for (const char *s = first; s; s = va_arg(ap, const char *)) mi_text_adds(&t, s);
  va_end(ap);
  return mi_text_end(&t);
}

static const char *count (int k, const char *what) {
  char s[16];
  snprintf(s, sizeof(s), "%d ", k);
  return paste(s, what, k == 1 ? "" : "s", NULL);
}

// `what` without its backticks when it is one name: the argument at fault.
static const char *argument (const char *what) {
  size_t n = strlen(what);
  if (n < 3 || what[0] != '`' || what[n - 1] != '`') return NULL;
  mi_text_t t = { NULL, 0, 0 };
  mi_text_add(&t, what + 1, n - 2);
  const char *s = mi_text_end(&t);
  for (const char *c = s; *c; c++) {
    int letter = (*c >= 'a' && *c <= 'z') || (*c >= 'A' && *c <= 'Z') || *c == '_' || *c == '.';
    if (!letter && (c == s || *c < '0' || *c > '9')) return NULL;
  }
  return s;
}

int mi_match_rows (const char *const *labels, int n, const char *const *names, int n_rows,
                   const char *ref, const char *what, const char *unit, int **rows, mi_formula_err_t *err) {

  static const char MATCH[] = "mieco_match_error";
  int       *idx   = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  mi_names_t twice = { NULL, 0, 0 }, two = { NULL, 0, 0 };
  index_t    in    = { NULL, NULL, 0 };
  int        named = labels && names;
  *rows = idx;

  if (named) {
    in = index_of(names, n_rows, &twice);
    int numbers = 1;
    for (int k = 0; k < n_rows && numbers; k++) numbers = is_number(names[k]);
    for (int i = 0; i < n && numbers && named; i++) named = look_up(&in, labels[i]) >= 0;
  }

  if (!named) {
    if (n_rows != n) {
      const char *hint = "";
      if (labels) hint = strcmp(unit, "value") == 0
        ? paste("\nName the values of ", what, " to match them to the samples by name.", NULL)
        : paste("\nGive ", what, " ", unit, " names to match its ", unit, "s to the samples by name.", NULL);
      mi_formula_fail(err, MI_F_DATA, argument(what),
                      paste(what, " has ", count(n_rows, unit), ", but ", ref, " has ", count(n, "sample"), ".", hint, NULL));
      err->cls = MATCH;
      return MI_F_DATA;
    }
    for (int i = 0; i < n; i++) idx[i] = i;
    return MI_F_OK;
  }

  (void) index_of(labels, n, &two);
  if (two.n) {
    mi_formula_fail(err, MI_F_DATA, argument(what), paste(ref, " has duplicate sample names, so ", what, " cannot be matched to them.", NULL));
    err->cls       = MATCH;
    err->samples   = two.s;
    err->n_samples = two.n;
    return MI_F_DATA;
  }
  if (twice.n) {
    mi_formula_fail(err, MI_F_DATA, argument(what), paste(what, " has duplicate ", unit, " names: ", mi_name_list(twice.s, twice.n), ".", NULL));
    err->cls = MATCH;
    return MI_F_DATA;
  }

  int          m    = 0;
  const char **lost = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
  for (int i = 0; i < n; i++) if ((idx[i] = look_up(&in, labels[i])) < 0) lost[m++] = labels[i];
  if (m) {
    mi_formula_fail(err, MI_F_DATA, argument(what),
                    paste(count(m, "sample"), " in ", ref, m == 1 ? " has" : " have", " no ", unit, " in ", what, ": ", mi_name_list(lost, m), NULL));
    err->cls       = MATCH;
    err->samples   = lost;
    err->n_samples = m;
    return MI_F_DATA;
  }
  return MI_F_OK;
}
