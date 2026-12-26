// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// pairwise_letters() by name: the compact letter display of any result with
// pairwise comparisons, of a table, a matrix or a vector of p-values. Ported
// from mieco's own R code (MIT, the owner's), R/pairwise_letters.r, which was
// written from Piepho (2004), and split_fit(), R/split.r. Each part names the
// R function that it follows.

#include "frame_data.h"
#include "call.h"
#include "stats.h"


//======================================================
// One test: its groups, and which pairs differ.
//======================================================
typedef struct {
  int             k;
  const char    **groups;    // In their own order; NULL: a name that is missing.
  char           *differs;   // k x k
  mi_names_t      missing;   // Pairs without a value: "a-b".
  int             n_keys;    // What tells it from the others: columns of one
  const char    **key;       // value each.
  const mi_node **key_value;
  const char     *label;     // The same as text, or NULL.
  int             n_values;  // The tested values and their groups, for the
  const double   *y;         // tests that keep them; y NULL: none.
  const char    **g;
  const char     *column;    // What decided, or NULL for logical input.
} cld_test_t;

typedef struct {
  cld_test_t *t;
  int         n, room;
} cld_tests_t;

static cld_test_t *add_test (cld_tests_t *all, const cld_test_t *t) {
  if (all->n == all->room) {
    all->room = all->room ? 2 * all->room : 16;
    cld_test_t *more = (cld_test_t *) mi_alloc((size_t) all->room, sizeof(cld_test_t));
    if (all->n) memcpy(more, all->t, (size_t) all->n * sizeof(cld_test_t));
    all->t = more;
  }
  all->t[all->n] = *t;
  return &all->t[all->n++];
}

static int same (const char *a, const char *b) { return a && b ? strcmp(a, b) == 0 : a == b; }

static const char *shown (const char *s) { return s ? s : "NA"; }

// cld_list(): the first of them, and how many more.
static const char *cld_list (const char *const *s, int n) {
  const char *all = "";
  int most = n > 6 ? 5 : n;
  for (int k = 0; k < most; k++) all = mi_text("%s%s%s", all, k ? ", " : "", shown(s[k]));
  return n > 6 ? mi_text("%s, and %d more", all, n - 5) : all;
}

// Those of the n values that `on` marks, each once, and no more than `most`
// of them.
static const char *some_of (const char *const *s, const char *on, int n, int most, int once) {
  const char **out = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
  int m = 0;
  for (int i = 0; i < n && m < most; i++) {
    if (!on[i]) continue;
    int seen = 0;
    for (int j = 0; j < m && once; j++) seen |= same(out[j], s[i]);
    if (!seen) out[m++] = s[i];
  }
  return cld_list(out, m);
}

// cld_label()
static const char *key_label (const cld_test_t *t) {
  const char *all = "";
  for (int k = 0; k < t->n_keys; k++) all = mi_text("%s%s%s %s", all, k ? ", " : "", t->key[k], shown(mi_labels(t->key_value[k])[0]));
  return all;
}

// The keys of `t` after one more.
static void key_before (cld_test_t *t, const char *name, const mi_node *value) {
  const char    **key = (const char **) mi_alloc((size_t) t->n_keys + 1, sizeof(char *));
  const mi_node **val = (const mi_node **) mi_alloc((size_t) t->n_keys + 1, sizeof(mi_node *));
  key[0] = name;
  val[0] = value;
  for (int k = 0; k < t->n_keys; k++) { key[k + 1] = t->key[k]; val[k + 1] = t->key_value[k]; }
  t->key       = key;
  t->key_value = val;
  t->n_keys++;
  t->label = key_label(t);
}


//======================================================
// cld_pairs_test(): a test from its n pairs, which
// differ (1), don't (0), or have no value (NA).
//======================================================
static cld_test_t pairs_test (const char *const *g1, const char *const *g2, const int *differs, int n, const mi_names_t *groups, int skip_na) {

  cld_test_t t;
  memset(&t, 0, sizeof(t));
  char *on = (char *) mi_alloc((size_t) n + 1, 1);
  int   any = 0;
  for (int i = 0; i < n; i++) any |= on[i] = (char) (g1[i] && same(g1[i], g2[i]));
  if (any) mi_input_error("x", NULL, "A group is compared with itself (%s).", some_of(g1, on, n, n, 1));

  // The groups: as given, or in the order in which they come.
  int most = groups ? groups->n : 2 * n;
  t.groups = (const char **) mi_alloc((size_t) most + 1, sizeof(char *));
  if (groups) { t.k = groups->n; for (int j = 0; j < t.k; j++) t.groups[j] = groups->s[j]; }
  int *a = (int *) mi_alloc((size_t) n + 1, sizeof(int)), *b = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  for (int side = 0; side < 2; side++) {
    const char *const *g = side ? g2 : g1;
    int               *at = side ? b : a, *hit;
    mi_match_names(g, n, t.groups, t.k, &hit);
    for (int i = 0; i < n; i++) {
      at[i] = hit[i];
      for (int j = 0; j < t.k && at[i] < 0; j++) if (same(t.groups[j], g[i])) at[i] = j;
      if (at[i] < 0) { t.groups[t.k] = g[i]; at[i] = t.k++; }
    }
  }
  int k = t.k;
  if (k < 2) mi_input_error("x", NULL, "`x` compares fewer than two groups.");

  // The pairs, each of which may be given twice.
  size_t K = (size_t) k;
  int   *value = (int *) mi_alloc(K * K + 1, sizeof(int)), *first = (int *) mi_alloc(K * K + 1, sizeof(int));
  char  *odd   = (char *) mi_alloc(K * K + 1, 1);
  memset(odd, 0, K * K + 1);
  for (size_t c = 0; c < K * K; c++) { value[c] = MI_NA_INT; first[c] = -1; }
  size_t *order = (size_t *) mi_alloc((size_t) n + 1, sizeof(size_t)), n_twice = 0;
  char   *twice = (char *) mi_alloc(K * K + 1, 1);
  memset(twice, 0, K * K + 1);
  for (int i = 0; i < n; i++) {
    if (skip_na && differs[i] == MI_NA_INT) continue;
    int    lo = a[i] < b[i] ? a[i] : b[i], hi = a[i] < b[i] ? b[i] : a[i];
    size_t c  = (size_t) lo * K + (size_t) hi;
    if (first[c] >= 0) {
      if (!twice[c]) { twice[c] = 1; order[n_twice++] = c; }
      odd[c] |= (char) (differs[i] != differs[first[c]]);
    }
    else first[c] = i;
    value[c] = value[(size_t) hi * K + (size_t) lo] = differs[i];
  }
  for (size_t q = 0; q < n_twice; q++) if (odd[order[q]])
    mi_input_error("x", NULL, "The pair %s-%s is given twice, with different results.", shown(t.groups[order[q] / K]), shown(t.groups[order[q] % K]));

  t.differs = (char *) mi_alloc(K * K + 1, 1);
  for (size_t i = 0; i < K; i++) for (size_t j = 0; j < K; j++) t.differs[i + j * K] = i != j && value[i * K + j] == 1;
  for (int i = 0; i < k; i++) for (int j = i + 1; j < k; j++) if (value[(size_t) i * K + (size_t) j] == MI_NA_INT) {
    // (Two of one text are two: added as they are.)
    const char **more = (const char **) mi_alloc((size_t) t.missing.n + 1, sizeof(char *));
    if (t.missing.n) memcpy(more, t.missing.s, (size_t) t.missing.n * sizeof(char *));
    more[t.missing.n++] = mi_text("%s-%s", shown(t.groups[i]), shown(t.groups[j]));
    t.missing.s = more;
  }
  return t;
}


//======================================================
// cld_table_tests(): a table of pairs (group1, group2,
// the deciding column), a test for each combination of
// the columns `keys`.
//======================================================
static const char *const *column_text (const mi_node *x) { return x ? mi_labels(x) : NULL; }

static void table_tests (cld_tests_t *all, const mi_node *df, const mi_node *group1, const mi_node *group2, const char *const *keys, int n_keys,
                         const char *column, double alpha) {

  mi_data_t        d;
  mi_formula_err_t err;
  if (mi_data_read(df, &d, &err)) mi_formula_raise(&err); // # nocov
  int n = d.n;
  if (!column) {
    column = mi_node_get(df, "p_adjusted") ? "p_adjusted" : mi_node_get(df, "p_value") ? "p_value" : NULL;
    if (!column) mi_input_error("column", NULL, "The pairs have no `p_adjusted` or `p_value` column: name one with `column`.");
  }
  // (The groups may be of the caller's making, and are columns too.)
  const mi_node *v = strcmp(column, "group1") == 0 ? group1 : strcmp(column, "group2") == 0 ? group2 : mi_node_get(df, column);
  if (!v) {
    const char *names = "";
    if (group1 != mi_node_get(df, "group1")) names = mi_node_get(df, "comparison") ? "" : "\"group1\", \"group2\", ";
    for (size_t c = 0; c < df->n; c++) names = mi_text("%s%s\"%s\"", names, c ? ", " : "", shown(mi_data_name(df, (int) c)));
    if (group1 != mi_node_get(df, "group1") && mi_node_get(df, "comparison")) names = mi_text("%s, \"group1\", \"group2\"", names);
    mi_input_error("column", NULL, "`column = \"%s\"` is not a column of the pairs: %s.", column, names);
  }

  int *differs = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  if (v->type == MI_T_LOGICAL) {
    memcpy(differs, v->v.i, (size_t) n * sizeof(int));
    column = NULL;
  }
  else {
    const double *p  = mi_is_numeric(v) ? mi_doubles(v) : NULL;
    int           ok = p != NULL;
    for (int i = 0; i < n && ok; i++) {
      if (p[i] < 0 || p[i] > 1) ok = 0;
      differs[i] = mi_isnan(p[i]) ? MI_NA_INT : p[i] <= alpha;
    }
    if (!ok) mi_input_error("column", NULL, "`%s` must hold p-values (between 0 and 1) or logicals.", column);
  }

  const char *const *g1 = column_text(group1), *const *g2 = column_text(group2);
  for (int i = 0; i < n; i++) if (!g1[i] || !g2[i])
    mi_input_error("x", NULL, "Every pair needs two groups (`group1` and `group2` without NA).");

  // The tests, in the order in which they first appear. (Rows without a value
  // of a key are of none, as split() has it.)
  const char        **by  = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
  const mi_node     **col = (const mi_node **) mi_alloc((size_t) n_keys + 1, sizeof(mi_node *));
  for (int i = 0; i < n; i++) by[i] = "";
  for (int k = 0; k < n_keys; k++) {
    col[k] = mi_node_get(df, keys[k]);
    const char *const *s = column_text(col[k]);
    for (int i = 0; i < n; i++) by[i] = by[i] && s[i] ? mi_text("%s%s\r", by[i], s[i]) : NULL;
  }
  int *of, *next = (int *) mi_alloc((size_t) n + 1, sizeof(int)), *last = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  mi_match_names(by, n, by, n, &of);
  for (int i = 0; i < n; i++) {
    next[i] = -1;
    last[i] = i;
    if (of[i] >= 0 && of[i] != i) { next[last[of[i]]] = i; last[of[i]] = i; }
  }
  const char **h1 = (const char **) mi_alloc((size_t) n + 1, sizeof(char *)), **h2 = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
  int         *h  = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  for (int i = 0; i < n; i++) {
    if (of[i] != i) continue;
    int m = 0;
    for (int r = i; r >= 0; r = next[r]) { h1[m] = g1[r]; h2[m] = g2[r]; h[m++] = differs[r]; }
    cld_test_t t = pairs_test(h1, h2, h, m, NULL, 0);
    for (int k = n_keys - 1; k >= 0; k--) {
      mi_node *one = mi_take(col[k], &i, 1);
      mi_node_set_attr(mi_result_pool(), one, "names", NULL);
      key_before(&t, keys[k], mi_node_inherits(one, "factor") ? mi_string(mi_labels(one)[0]) : one);
    }
    t.column = column;
    add_test(all, &t);
  }
}


//======================================================
// The kinds of input (cld_tests()).
//======================================================
static int in_list (const char *const *s, const char *x) {
  for (int k = 0; s[k]; k++) if (same(s[k], x)) return 1;
  return 0;
}

static int is_kind (const mi_node *x, const char *kind) {
  const mi_node *k = mi_node_get(mi_node_attr(x, ".mieco"), "kind");
  if (k && k->type == MI_T_STRING) for (size_t j = 0; j < k->n; j++) if (same(k->v.s[j], kind)) return 1;
  return 0;
}

static int is_frame (const mi_node *x) { return x && x->type == MI_T_LIST && mi_node_inherits(x, "data.frame"); }

// The names of the columns that aren't in `own`: of the values that `at` sets.
static const char **other_columns (const mi_node *df, const char *first, const char *const *own, int *n) {
  const char **keys = (const char **) mi_alloc(df->n + 2, sizeof(char *));
  *n = 0;
  keys[(*n)++] = first;
  for (size_t c = 0; own && c < df->n; c++) if (!in_list(own, mi_data_name(df, (int) c))) keys[(*n)++] = mi_data_name(df, (int) c);
  return keys;
}

// cld_alpha_tests()
static void alpha_tests (cld_tests_t *all, const mi_node *x, const char *column, double alpha) {

  static const char *const OWN[] = { "metric", "group1", "group2", "n1", "n2", "estimate", "se", "dof", "t", "z", "ci_lower", "ci_upper",
                                     "cohen_d", "p_value", "p_adjusted", NULL };
  const mi_node *method = mi_node_attr(x, "method");
  const char    *id = method && method->type == MI_T_STRING && method->n ? shown(method->v.s[0]) : "";
  if (strcmp(id, "alpha_cor") == 0) mi_input_error("x", NULL, "`x` is a correlation: it has no groups to compare.");
  int            two = strcmp(id, "alpha_wilcoxon") == 0 || strcmp(id, "alpha_ttest") == 0;
  const mi_node *df  = two ? x : mi_node_attr(x, "pairwise"), *g2 = mi_node_get(df, "group2");
  if (!is_frame(df) || !mi_df_rows(df) || !mi_node_get(df, "group1") || !g2)
    mi_input_error("x", NULL, "`x` has no pairwise comparisons: run %s() with `pairwise = TRUE`%s.", id, two ? " or on two groups" : "");
  if (mi_any_missing(g2))
    mi_input_error("x", NULL, "`x` compares one group with all the others together, not pairs of groups: run %s() with `pairwise = TRUE`.", id);

  int          n_keys, first = all->n;
  int          at   = strcmp(id, "alpha_lm") == 0 || strcmp(id, "alpha_gam") == 0;
  const char **keys = other_columns(df, "metric", at ? OWN : NULL, &n_keys);
  table_tests(all, df, mi_node_get(df, "group1"), g2, keys, n_keys, column, alpha);

  // The values tested, and which of their columns is each metric's.
  const mi_node *values = mi_node_attr(x, "values"), *v = mi_node_get(values, "x"), *groups = mi_node_get(values, "groups");
  const mi_node *dn = mi_node_attr(v, "dimnames"), *names = dn && dn->n == 2 && dn->v.list[1]->type == MI_T_STRING ? dn->v.list[1] : NULL;
  const char   **g  = groups && groups->type != MI_T_NULL ? mi_labels(groups) : NULL;
  const char *const *metric = column_text(mi_node_get(df, "metric"));
  int one = n_keys == 1;
  for (int i = 1; i < mi_df_rows(df); i++) one &= same(metric[i], metric[0]);
  for (int k = first; k < all->n; k++) {
    cld_test_t *t = &all->t[k];
    const char *m = mi_labels(t->key_value[0])[0];
    size_t      j = 0;
    while (names && j < names->n && !same(names->v.s[j], m)) j++;
    if (g && names && j < names->n) {
      t->n_values = mi_int_of(mi_node_attr(v, "dim"), 0);
      t->y        = mi_doubles(v) + j * (size_t) t->n_values;
      t->g        = g;
    }
    if (one) { t->n_keys = 0; t->label = NULL; }
  }
}

// strsplit(s, sep, fixed = TRUE)[[1]]: how many parts, the first two of them.
static int split_fixed (const char *s, const char *sep, const char **part) {
  int n = 0;
  part[0] = part[1] = NULL;
  while (*s) {
    const char *end = strstr(s, sep);
    size_t      len = end ? (size_t) (end - s) : strlen(s);
    if (n < 2) part[n] = mi_text("%.*s", (int) len, s);
    n++;
    s += len + (end ? strlen(sep) : 0);
  }
  return n;
}

// cld_combn_levels(): the levels behind the labels "a-b" of every pair, in
// order.
static const char **combn_levels (const char *const *labs, int m, int *n_levels) {

  int k = 2;
  while ((double) k * (k - 1) / 2 < m) k++;
  if (m < 1 || k * (k - 1) / 2 != m) mi_input_error("x", NULL, "The pairwise table's rows are not one per pair of groups.");
  const char **found = NULL, **lev = (const char **) mi_alloc((size_t) k + 1, sizeof(char *));
  int          n_found = 0;
  for (const char *dash = strchr(labs[0], '-'); dash; dash = strchr(dash + 1, '-')) {
    lev[0] = mi_text("%.*s", (int) (dash - labs[0]), labs[0]);
    lev[1] = dash + 1;
    size_t pre = strlen(lev[0]) + 1;
    int    ok  = 1, at = 0;
    for (int t = 1; t < k - 1 && ok; t++) {
      ok = strncmp(labs[t], labs[0], pre) == 0;
      lev[t + 1] = labs[t] + (ok ? pre : 0);
    }
    for (int a = 0; a < k && ok; a++) for (int b = a + 1; b < k && ok; b++)
      ok = strcmp(lev[a], lev[b]) != 0 && strcmp(mi_text("%s-%s", lev[a], lev[b]), labs[at++]) == 0;
    if (!ok) continue;
    n_found++;
    found = (const char **) mi_alloc((size_t) k + 1, sizeof(char *));
    memcpy(found, lev, (size_t) k * sizeof(char *));
  }
  if (n_found != 1)
    mi_input_error("x", NULL, "Can't tell the groups apart in the pairwise table's row names (%s): give it as a data frame with `group1` and "
                   "`group2` columns.", cld_list(labs, m < 3 ? m : 3));
  *n_levels = k;
  return found;
}

// cld_beta_tests()
static void beta_tests (cld_tests_t *all, const mi_node *x, const mi_node *df, const char *column, double alpha) {
  const mi_node *lev = mi_node_attr(mi_node_get(x, "dispersions"), "names");
  if (!lev) lev = mi_node_attr(mi_node_get(x, "class_n"), "names");
  int                n = mi_df_rows(df), k = lev ? (int) lev->n : 0;
  const char *const *s = lev ? lev->v.s : NULL;
  if (!lev) s = combn_levels(mi_labels(mi_node_attr(df, "row.names")), n, &k);
  if (n != k * (k - 1) / 2) mi_error("The pairwise table has %d rows, not one per pair of %d groups.", n, k); // # nocov
  mi_node *g1 = mi_node_new(NULL, MI_T_STRING, (size_t) n), *g2 = mi_node_new(NULL, MI_T_STRING, (size_t) n);
  for (int a = 0, r = 0; a < k; a++) for (int b = a + 1; b < k; b++, r++) { g1->v.s[r] = s[a]; g2->v.s[r] = s[b]; }
  table_tests(all, df, g1, g2, NULL, 0, column, alpha);
}

// cld_ancombc_tests(): comparisons "b - a".
static void ancombc_tests (cld_tests_t *all, const mi_node *x, const char *column, double alpha) {
  static const char *const KEYS[] = { "feature" };
  int                n = mi_df_rows(x), any = 0;
  const char *const *s = column_text(mi_node_get(x, "comparison"));
  char              *bad = (char *) mi_alloc((size_t) n + 1, 1);
  mi_node *g1 = mi_node_new(NULL, MI_T_STRING, (size_t) n), *g2 = mi_node_new(NULL, MI_T_STRING, (size_t) n);
  for (int i = 0; i < n; i++) {
    const char *part[2] = { NULL, NULL };
    any |= bad[i] = (char) (!s[i] || split_fixed(s[i], " - ", part) != 2);
    g1->v.s[i] = part[1];
    g2->v.s[i] = part[0];
  }
  if (any) mi_input_error("x", NULL, "`x` has comparisons that are not pairs of groups (%s).", some_of(s, bad, n, 3, 1));
  table_tests(all, x, g1, g2, KEYS, 1, column, alpha);
}

// cld_da_lm_tests()
static void da_lm_tests (cld_tests_t *all, const mi_node *x, const char *column, double alpha) {
  static const char *const OWN[] = { "feature", "group1", "group2", "estimate", "se", "dof", "t", "z", "ci_lower", "ci_upper", "cohen_d", "p_value",
                                     "p_adjusted", "reject", NULL };
  const mi_node *df = mi_node_attr(x, "pairwise");
  if (!is_frame(df) || !mi_df_rows(df)) mi_input_error("x", NULL, "`x` has no pairwise comparisons: run da_lm() with `pairwise = TRUE`.");
  int          n_keys;
  const char **keys = other_columns(df, "feature", OWN, &n_keys);
  table_tests(all, df, mi_node_get(df, "group1"), mi_node_get(df, "group2"), keys, n_keys, column, alpha);
}

// cld_matrix_test(), of the values of `x` (r x c).
static void matrix_test (cld_tests_t *all, const mi_node *x, int nr, int nc, const char *const *rn, const char *const *cn, double alpha) {

  if (nr == nc && !cn) cn = rn;
  if (nr == nc && !rn) rn = cn;
  if (!rn || !cn) mi_input_error("x", NULL, "A matrix `x` needs the groups' names on its rows and columns.");
  int logical = x->type == MI_T_LOGICAL;
  if (!logical && !mi_is_numeric(x)) mi_input_error("x", NULL, "A matrix `x` must hold p-values or logicals.");
  const double *p = logical ? NULL : mi_doubles(x);
  for (size_t k = 0; k < x->n && p; k++) if (p[k] < 0 || p[k] > 1)
    mi_input_error("x", NULL, "A matrix `x` of numbers must hold p-values, between 0 and 1.");

  const char **g1 = (const char **) mi_alloc(x->n + 1, sizeof(char *)), **g2 = (const char **) mi_alloc(x->n + 1, sizeof(char *));
  int         *d  = (int *) mi_alloc(x->n + 1, sizeof(int)), n = 0;
  for (int j = 0; j < nc; j++) for (int i = 0; i < nr; i++) {
    size_t c = (size_t) j * (size_t) nr + (size_t) i;
    if (!rn[i] || !cn[j] || strcmp(rn[i], cn[j]) == 0) continue;
    g1[n]  = rn[i];
    g2[n]  = cn[j];
    d[n++] = logical ? x->v.i[c] : mi_isnan(p[c]) ? MI_NA_INT : p[c] <= alpha;
  }
  mi_names_t groups = { (const char **) mi_alloc((size_t) nr + (size_t) nc + 1, sizeof(char *)), 0, 0 };
  for (int q = 0; q < nc + nr; q++) {
    const char *s = q < nc ? cn[q] : rn[q - nc];
    int j = 0;
    while (j < groups.n && !same(groups.s[j], s)) j++;
    if (j == groups.n) groups.s[groups.n++] = s;
  }
  cld_test_t t = pairs_test(g1, g2, d, n, &groups, 1);
  add_test(all, &t);
}

// cld_vector_test(): names "a-b".
static void vector_test (cld_tests_t *all, const mi_node *x, double alpha) {
  const mi_node *nm = mi_node_attr(x, "names");
  int            n  = (int) x->n, any = 0;
  if (!nm || mi_any_missing(nm)) mi_input_error("x", NULL, "A vector `x` needs names, the pairs: \"a-b\".");
  const char **g1 = (const char **) mi_alloc((size_t) n + 1, sizeof(char *)), **g2 = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
  char *bad = (char *) mi_alloc((size_t) n + 1, 1);
  int  *d   = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  for (int i = 0; i < n; i++) {
    const char *part[2], *s = nm->v.s[i];
    int         parts = split_fixed(s, "-", part);
    size_t      len   = strlen(s);
    bad[i] = (char) (parts != 2 || (len && s[len - 1] == '-'));
    any   |= bad[i];
    for (int k = 0; k < 2; k++) any |= part[k] && !*part[k];
    g1[i]  = part[0];
    g2[i]  = part[1];
  }
  if (any)
    mi_input_error("x", NULL, "The names of a vector `x` must be pairs \"a-b\" with one \"-\" each (%s): give group names with \"-\" as a data frame with "
                   "`group1` and `group2`.", some_of(nm->v.s, bad, n, 3, 0));
  const double *p = x->type == MI_T_LOGICAL ? NULL : mi_doubles(x);
  for (int i = 0; i < n && p; i++) if (p[i] < 0 || p[i] > 1)
    mi_input_error("x", NULL, "A vector `x` of numbers must hold p-values, between 0 and 1.");
  for (int i = 0; i < n; i++) d[i] = !p ? x->v.i[i] : mi_isnan(p[i]) ? MI_NA_INT : p[i] <= alpha;
  cld_test_t t = pairs_test(g1, g2, d, n, NULL, 0);
  add_test(all, &t);
}


//======================================================
// split_fit(): a level's own result with the p-values
// that the split result `x` has for it, adjusted over
// the levels.
//======================================================
static mi_node *with_columns (const mi_node *own, const mi_node *tb, const char *column, const char *level) {
  // The columns that an adjustment over the levels makes again.
  static const char *const DONE[] = { "p_adjusted", "reject", "p_adjusted_perm" };
  mi_pool *pool = mi_result_pool();
  mi_node *out  = mi_node_copy(pool, own);
  int      n = mi_df_rows(own), m = 0, N = mi_df_rows(tb), *at = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  const char *const *lev = column_text(mi_node_get(tb, column));
  for (int i = 0; i < n; i++) at[i] = -1;
  // (The features that the level lacks are rows after its own.)
  for (int i = 0; i < N && m < n; i++) if (same(lev[i], level)) at[m++] = i;
  for (size_t k = 0; k < sizeof(DONE) / sizeof(DONE[0]); k++) {
    const mi_node *from = mi_node_get(tb, DONE[k]);
    if (from && (strcmp(DONE[k], "reject") != 0 || mi_node_get(own, DONE[k]))) mi_df_add(out, DONE[k], mi_take(from, at, n));
  }
  return out;
}

static const mi_node *split_fit (const mi_node *x, const mi_node *info, const char *level) {
  mi_pool       *pool   = mi_result_pool();
  const mi_node *fit    = mi_node_get(mi_node_attr(x, "fits"), level), *fn = mi_node_get(info, "fn"), *column = mi_node_get(info, "column");
  const mi_split_fn_t *spec = NULL;
  for (int k = 0; MI_SPLIT_FNS[k].fn; k++) if (fn && same(MI_SPLIT_FNS[k].fn, fn->v.s[0])) spec = &MI_SPLIT_FNS[k];
  if (!fit || !spec || !column) mi_error("Internal error: a split result without its levels."); // # nocov
  int frame = is_frame(fit);
  for (int k = 0; mi_word(spec->tables, k); k++) {
    const char    *w = mi_word(spec->tables, k), *p = mi_text("%.*s", (int) strcspn(w, ":"), w);
    int            main = strcmp(p, spec->main) == 0;
    const mi_node *tb   = main ? x : mi_node_attr(x, p), *own = main ? fit : frame ? mi_node_attr(fit, p) : mi_node_get(fit, p);
    // (The one row of a test's own table has no letters.)
    if (!is_frame(tb) || !is_frame(own)) continue;
    mi_node *made = with_columns(own, tb, column->v.s[0], level);
    if (main) { fit = made; continue; }
    mi_node *out = mi_node_copy(pool, fit);
    if (frame) mi_node_set_attr(pool, out, p, made);
    else for (size_t j = 0; j < out->n; j++) if (same(mi_data_name(out, (int) j), p)) out->v.list[j] = made;
    fit = out;
  }
  return fit;
}


//======================================================
// cld_tests()
//======================================================
static void read_tests (cld_tests_t *all, const mi_node *x, const char *column, double alpha) {

  int first = all->n;

  // A split result: the letters of each level.
  if (is_kind(x, "split")) {
    const mi_node *info = mi_node_attr(x, "split");
    if (!info || info->type != MI_T_LIST)
      mi_input_error("x", NULL, "`x` has lost its `split` attribute: use the result as returned.");
    const mi_node *levels = mi_node_get(info, "levels"), *tested = mi_node_get(levels, "tested");
    const char *const *name = column_text(levels->v.list[0]);
    // (The table has columns "group" and "letters" of its own.)
    const char *by = mi_node_get(info, "column")->v.s[0];
    if (strcmp(by, "group") == 0 || strcmp(by, "letters") == 0) by = mi_text("split_%s", by);
    for (size_t l = 0; l < tested->n; l++) {
      if (tested->v.i[l] != 1) continue;
      first = all->n;
      read_tests(all, split_fit(x, info, name[l]), column, alpha);
      for (int k = first; k < all->n; k++) key_before(&all->t[k], by, mi_string(name[l]));
    }
    return;
  }

  if (is_kind(x, "alpha_test"))       { alpha_tests(all, x, column, alpha);   return; }
  if (is_kind(x, "ancombc_pairwise")) { ancombc_tests(all, x, column, alpha); return; }
  if (is_kind(x, "da_lm"))            { da_lm_tests(all, x, column, alpha);   return; }
  if (is_kind(x, "test") || is_kind(x, "da")) {
    const mi_node *pairs = x->type == MI_T_LIST ? mi_node_get(x, "pairwise") : NULL;
    if (is_kind(x, "test") && pairs && pairs->type != MI_T_NULL) { beta_tests(all, x, pairs, column, alpha); return; }
    mi_input_error("x", NULL, "`x` has no pairwise comparisons%s.", is_kind(x, "test") ? ": run the test with `pairwise = TRUE`" : "");
  }

  if (mi_node_inherits(x, "pairwise.htest")) x = mi_node_get(x, "p.value");
  if (!x) x = mi_node_null(NULL);
  const mi_node *dim = mi_node_attr(x, "dim"), *cls = mi_node_attr(x, "class");
  int            is_dist = mi_node_inherits(x, "dist"), matrix = is_dist || (dim && dim->n == 2);

  if (is_frame(x)) {
    static const char *const METRIC[] = { "metric" };
    if (!mi_node_get(x, "group1") || !mi_node_get(x, "group2"))
      mi_input_error("x", NULL, "A data frame `x` needs columns `group1` and `group2`, and the p-values.");
    table_tests(all, x, mi_node_get(x, "group1"), mi_node_get(x, "group2"), METRIC, mi_node_get(x, "metric") ? 1 : 0, column, alpha);
    return;
  }

  // Several, by name or number.
  if (x->type == MI_T_LIST && !cls && !is_dist) {
    const mi_node *names = mi_node_attr(x, "names");
    for (size_t i = 0; i < x->n; i++) {
      const mi_node *el = x->v.list[i];
      const char    *nm = names ? shown(names->v.s[i]) : "";
      if (el->type == MI_T_LIST && !mi_node_attr(el, "class")) mi_input_error("x", NULL, "`x` must be a list of results, not a list of lists.");
      first = all->n;
      read_tests(all, el, column, alpha);
      for (int k = first; k < all->n; k++) key_before(&all->t[k], "test", mi_string(*nm ? nm : mi_text("%d", (int) i + 1)));
    }
    return;
  }

  if (column) mi_input_error("column", NULL, "`column` is for tables of pairs; `x` is a %s.", matrix ? "matrix" : "vector");

  if (is_dist) {
    // as.matrix()
    const mi_node *size = mi_node_attr(x, "Size"), *lab = mi_node_attr(x, "Labels");
    int            n    = mi_int_of(size, 0);
    if (n == MI_NA_INT || (double) x->n != (double) n * (n - 1) / 2) mi_input_error("x", NULL, "A matrix `x` must hold p-values or logicals."); // # nocov
    mi_node     *m = mi_matrix(NULL, n, n, NULL, NULL);
    const char **s = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
    const double *d = mi_is_numeric(x) || x->type == MI_T_INTEGER || x->type == MI_T_DOUBLE ? mi_doubles(x) : NULL;
    size_t c = 0;
    for (int j = 0; j < n; j++) {
      s[j] = lab && lab->type == MI_T_STRING ? lab->v.s[j] : mi_text("%d", j + 1);
      for (int i = j + 1; i < n; i++, c++) m->v.d[i + (size_t) j * (size_t) n] = m->v.d[j + (size_t) i * (size_t) n] = d ? d[c] : NAN;
    }
    matrix_test(all, m, n, n, s, s, alpha);
    return;
  }
  if (matrix && x->type != MI_T_LIST) {
    const mi_node *dn = mi_node_attr(x, "dimnames"), *rn = dn && dn->n == 2 ? dn->v.list[0] : NULL, *cn = dn && dn->n == 2 ? dn->v.list[1] : NULL;
    matrix_test(all, x, mi_int_of(dim, 0), mi_int_of(dim, 1), rn && rn->type == MI_T_STRING ? rn->v.s : NULL, cn && cn->type == MI_T_STRING ? cn->v.s : NULL, alpha);
    return;
  }
  if (!dim && (mi_is_numeric(x) || x->type == MI_T_LOGICAL)) { vector_test(all, x, alpha); return; }

  mi_input_error("x", NULL, "`x` must be a mieco result with pairwise comparisons, a list of them, a data frame with `group1` and `group2`, a matrix of "
                 "p-values, or a named vector of them.");
}


//======================================================
// `order_by`: checked (cld_order_check()), and the
// places of a test's groups in the order that names the
// letters (cld_group_order()).
//======================================================
enum { BY_OWN, BY_MEAN, BY_MEDIAN, BY_NAMES, BY_VALUES };
typedef struct {
  int                how;
  int                n;
  const char *const *names;
  const double      *values;
} cld_order_t;

static cld_order_t read_order (const mi_node *x, const cld_tests_t *all) {

  cld_order_t o;
  memset(&o, 0, sizeof(o));
  if (!x || x->type == MI_T_NULL) return o;
  mi_names_t groups = { NULL, 0, 0 };
  int        none = 0;   // (Of a group whose name is missing.)
  for (int k = 0; k < all->n; k++) for (int j = 0; j < all->t[k].k; j++) {
    if (all->t[k].groups[j]) mi_names_add(&groups, all->t[k].groups[j]); else none = 1;
  }
  int text = x->type == MI_T_STRING || mi_node_inherits(x, "factor");

  if (x->type == MI_T_STRING && x->n == 1 && x->v.s[0] && (strcmp(x->v.s[0], "mean") == 0 || strcmp(x->v.s[0], "median") == 0) &&
      mi_names_find(&groups, x->v.s[0]) < 0) {
    for (int k = 0; k < all->n; k++) if (!all->t[k].y)
      mi_input_error("order_by", NULL, "`order_by = \"%s\"` needs the tested values, which only the tests of alpha diversity values keep: give the groups' "
                     "order, or values to rank them by.", x->v.s[0]);
    o.how = strcmp(x->v.s[0], "mean") == 0 ? BY_MEAN : BY_MEDIAN;
    return o;
  }

  const mi_node *names = mi_node_attr(x, "names");
  if (text) {
    o.how   = BY_NAMES;
    o.names = mi_labels(x);
    int *at, bad = mi_match_names(o.names, (int) x->n, o.names, (int) x->n, &at);
    for (size_t k = 0; k < x->n; k++) bad |= at[k] != (int) k;
    if (bad) mi_input_error("order_by", NULL, "`order_by` must name each group at most once.");
  }
  else if (mi_is_numeric(x) && names) {
    o.how    = BY_VALUES;
    o.names  = names->v.s;
    o.values = mi_doubles(x);
  }
  else mi_input_error("order_by", NULL, "`order_by` must be NULL, \"mean\", \"median\", group names, or a named numeric vector.");
  o.n = (int) x->n;

  char *bad = (char *) mi_alloc((size_t) o.n + 1, 1);
  int   any = 0;
  for (int k = 0; k < o.n; k++) any |= bad[k] = (char) (o.names[k] ? mi_names_find(&groups, o.names[k]) < 0 : !none);
  if (any) mi_input_error("order_by", NULL, "`order_by` names groups that `x` doesn't compare: %s.", some_of(o.names, bad, o.n, o.n, 1));
  return o;
}

static void group_order (const cld_test_t *t, const cld_order_t *o, int decreasing, int *ord) {

  int k = t->k;
  for (int j = 0; j < k; j++) ord[j] = j;
  if (o->how == BY_OWN) return;
  if (o->how == BY_NAMES) {
    int   m    = 0;
    char *done = (char *) mi_alloc((size_t) k + 1, 1);
    memset(done, 0, (size_t) k + 1);
    for (int q = 0; q < o->n; q++) for (int j = 0; j < k; j++) if (same(t->groups[j], o->names[q])) { ord[m++] = j; done[j] = 1; break; }
    for (int j = 0; j < k; j++) if (!done[j]) ord[m++] = j;
    return;
  }
  double *key = (double *) mi_alloc((size_t) k + 1, sizeof(double)), *y = (double *) mi_alloc((size_t) t->n_values + 1, sizeof(double)),
         *work = (double *) mi_alloc((size_t) t->n_values + 1, sizeof(double));
  for (int j = 0; j < k; j++) {
    key[j] = NAN;
    if (o->how == BY_VALUES) {
      for (int q = 0; q < o->n; q++) if (t->groups[j] && *t->groups[j] && same(o->names[q], t->groups[j])) { key[j] = o->values[q]; break; }
    }
    else {
      int m = 0;
      for (int i = 0; i < t->n_values; i++) if (t->g[i] && same(t->g[i], t->groups[j]) && !mi_isnan(t->y[i])) y[m++] = t->y[i];
      if (m) key[j] = o->how == BY_MEAN ? mi_mean(y, (size_t) m, 0) : mi_median(y, m, 0, work);
    }
    if (decreasing) key[j] = -key[j];
  }
  const mi_key_t by   = { key, NULL, 0 };
  int           *spare = (int *) mi_alloc((size_t) k + 1, sizeof(int));
  mi_order(&by, 1, k, ord, spare);
}


//======================================================
// The letters (Piepho's insert-absorb algorithm, and its
// sweep): cld_matrix(), cld_absorb() and cld_sort(). M is
// k groups x n letters, by letter.
//======================================================
typedef struct { int k, n; char *m; } letters_t;

static letters_t new_letters (int k, int n) {
  letters_t L = { k, n, (char *) mi_alloc((size_t) k * (size_t) n + 1, 1) };
  return L;
}

// Letters by their groups in order: the one with the first group first.
static int letter_before (const char *a, const char *b, int k) {
  for (int i = 0; i < k; i++) if (a[i] != b[i]) return a[i] > b[i];
  return 0;
}

static void sort_letters (letters_t *L) {
  size_t k   = (size_t) L->k;
  char  *one = (char *) mi_alloc(k + 1, 1);
  for (int j = 1; j < L->n; j++) {
    int at = j;
    memcpy(one, L->m + (size_t) j * k, k);
    while (at > 0 && letter_before(one, L->m + (size_t) (at - 1) * k, L->k)) {
      memcpy(L->m + (size_t) at * k, L->m + (size_t) (at - 1) * k, k);
      at--;
    }
    memcpy(L->m + (size_t) at * k, one, k);
  }
}

// Without the letters whose groups all have another one too (of two that are
// equal, the later).
static void absorb (letters_t *L) {
  size_t k    = (size_t) L->k;
  int   *size = (int *) mi_alloc((size_t) L->n + 1, sizeof(int)), m = 0;
  char  *drop = (char *) mi_alloc((size_t) L->n + 1, 1);
  for (int a = 0; a < L->n; a++) {
    size[a] = 0;
    for (size_t i = 0; i < k; i++) size[a] += L->m[(size_t) a * k + i];
  }
  for (int a = 0; a < L->n; a++) {
    const char *A = L->m + (size_t) a * k;
    drop[a] = 0;
    for (int b = 0; b < L->n && !drop[a]; b++) {
      if (b == a || !(size[b] > size[a] || (size[b] == size[a] && b < a))) continue;
      const char *B = L->m + (size_t) b * k;
      size_t      i = 0;
      while (i < k && (!A[i] || B[i])) i++;
      drop[a] = i == k;
    }
  }
  for (int a = 0; a < L->n; a++) if (!drop[a]) { if (m != a) memmove(L->m + (size_t) m * k, L->m + (size_t) a * k, k); m++; }
  L->n = m;
}

static letters_t letter_matrix (const char *D, int k, int sweep) {

  size_t    K = (size_t) k;
  letters_t L = new_letters(k, 1);
  memset(L.m, 1, K);

  // Insert and absorb, pair by pair.
  for (int j = 1; j < k; j++) for (int i = 0; i < j; i++) {
    if (!D[(size_t) i + (size_t) j * K]) continue;
    int hits = 0, at = 0;
    for (int c = 0; c < L.n; c++) hits += L.m[(size_t) c * K + (size_t) i] && L.m[(size_t) c * K + (size_t) j];
    letters_t M = new_letters(k, L.n + hits);
    for (int part = 0; part < 3; part++) for (int c = 0; c < L.n; c++) {
      const char *own = L.m + (size_t) c * K;
      int         hit = own[i] && own[j];
      if (hit != (part > 0)) continue;
      char *to = M.m + (size_t) at++ * K;
      memcpy(to, own, K);
      if (part) to[part == 1 ? i : j] = 0;
    }
    absorb(&M);
    L = M;
  }
  sort_letters(&L);
  if (!sweep) return L;

  for (int c = 0; c < L.n; c++) {
    char *own = L.m + (size_t) c * K;
    for (int g = 0; g < k; g++) {
      if (!own[g]) continue;
      // Does every other group with this letter share another one with g?
      int others = 0, needed = 0, more = 0;
      for (int e = 0; e < L.n; e++) more |= e != c && L.m[(size_t) e * K + (size_t) g];
      for (int o = 0; o < k && !needed; o++) {
        if (o == g || !own[o]) continue;
        others = 1;
        int shared = 0;
        for (int e = 0; e < L.n && !shared; e++) shared = e != c && L.m[(size_t) e * K + (size_t) g] && L.m[(size_t) e * K + (size_t) o];
        needed = !shared;
      }
      if (others ? !needed : more) own[g] = 0;
    }
  }
  int m = 0;
  for (int c = 0; c < L.n; c++) {
    int any = 0;
    for (size_t i = 0; i < K; i++) any |= L.m[(size_t) c * K + i];
    if (any) { if (m != c) memmove(L.m + (size_t) m * K, L.m + (size_t) c * K, K); m++; }
  }
  L.n = m;
  sort_letters(&L);
  return L;
}

// The name of letter c (cld_symbols()): a-z, A-Z, .a, .b, ...
static void add_symbol (mi_text_t *t, int c) {
  char s = (char) (c % 52 < 26 ? 'a' + c % 52 : 'A' + c % 52 - 26);
  for (int q = 0; q < c / 52; q++) mi_text_adds(t, ".");
  mi_text_add(t, &s, 1);
}


//======================================================
// pairwise_letters()
//======================================================

// The values `x` (n of them, one of each) as one column, as rbind() makes it of
// different types: numbers, or text where one is.
static mi_node *stacked (const mi_node *const *x, const int *times, int n) {
  int type = MI_T_LOGICAL, total = 0;
  const mi_node *first = NULL;
  for (int k = 0; k < n; k++) {
    total += times[k];
    if (x[k] && !first && x[k]->type != MI_T_LOGICAL) first = x[k];
    if (x[k] && !mi_is_missing(x[k], 0) && x[k]->type > type) type = x[k]->type;
    if (x[k] && x[k]->type != MI_T_LOGICAL && x[k]->type > type) type = x[k]->type;
  }
  mi_node *out = mi_node_new(mi_result_pool(), type, (size_t) total);
  for (int k = 0, r = 0; k < n; k++) for (int i = 0; i < times[k]; i++, r++) switch (type) {
    case MI_T_LOGICAL:
    case MI_T_INTEGER: out->v.i[r] = x[k] ? x[k]->v.i[0] : MI_NA_INT; break;
    case MI_T_DOUBLE:  out->v.d[r] = !x[k] ? MI_NA_REAL : x[k]->type == MI_T_DOUBLE ? x[k]->v.d[0] : x[k]->v.i[0] == MI_NA_INT ? MI_NA_REAL : x[k]->v.i[0]; break;
    default:           out->v.s[r] = x[k] ? mi_pool_string(mi_result_pool(), mi_labels(x[k])[0]) : NULL;
  }
  if (first && first->type == type && mi_node_attr(first, "class")) mi_set(out, "class", mi_result_node(mi_node_attr(first, "class")));
  return out;
}

const char **mi_pair_letters (const char *const *g1, const char *const *g2, const int *differs, int n, const char *const *groups, int k) {
  mi_names_t   own = { NULL, 0, 0 };
  const char **out = (const char **) mi_alloc((size_t) k + 1, sizeof(char *));
  for (int j = 0; j < k; j++) mi_names_add(&own, groups[j]);
  cld_test_t t = pairs_test(g1, g2, differs, n, &own, 0);
  letters_t  L = letter_matrix(t.differs, t.k, 1);
  for (int j = 0; j < k; j++) {
    mi_text_t s = { NULL, 0, 0 };
    mi_text_adds(&s, "");
    for (int c = 0; c < L.n; c++) if (L.m[(size_t) c * (size_t) t.k + (size_t) j]) add_symbol(&s, c);
    out[j] = mi_text_end(&s);
  }
  return out;
}

static const mi_arg_t ARGS_LETTERS[] = {
  MI_ARG("x"), MI_ARG_DBL("alpha", 0.05), MI_ARG_NULL("column"), MI_ARG_NULL("order_by"), MI_ARG_LGL("decreasing", 1), MI_ARG_LGL("sweep", 1), MI_ARGS_END };

static mi_node *run_letters (const mi_node *args) {

  mi_frame_t f;
  double     alpha;
  mi_frame_begin(&f, "pairwise_letters", args);
  if (!mi_one_number(mi_frame_value(&f, "alpha"), &alpha) || alpha <= 0 || alpha >= 1)
    mi_input_error("alpha", NULL, "`alpha` must be a single number between 0 and 1.");
  const mi_node *cn = mi_frame_value(&f, "column"), *x = mi_frame_value(&f, "x");
  if (cn->type != MI_T_NULL && (cn->type != MI_T_STRING || cn->n != 1 || !cn->v.s[0]))
    mi_input_error("column", NULL, "`column` must be NULL or a single column name.");
  int decreasing = mi_flag_arg(&f, "decreasing"), sweep = mi_flag_arg(&f, "sweep");
  // (R's own words, of an argument that is missing.)
  if (!x) mi_error("argument \"x\" is missing, with no default");

  cld_tests_t all = { NULL, 0, 0 };
  read_tests(&all, x, cn->type == MI_T_NULL ? NULL : cn->v.s[0], alpha);
  if (!all.n) mi_input_error("x", NULL, "`x` has no pairwise comparisons.");
  cld_order_t by = read_order(mi_frame_value(&f, "order_by"), &all);
  for (int k = 0; k < all.n; k++) if (all.t[k].missing.n)
    mi_warning("%s%sno p-value for %s, taken as not significant.", all.t[k].label ? all.t[k].label : "", all.t[k].label ? ": " : "",
               cld_list(all.t[k].missing.s, all.t[k].missing.n));

  // Each test's groups, and their letters.
  int *times = (int *) mi_alloc((size_t) all.n + 1, sizeof(int)), total = 0;
  for (int k = 0; k < all.n; k++) total += times[k] = all.t[k].k;
  mi_node *group = mi_node_new(mi_result_pool(), MI_T_STRING, (size_t) total), *letters = mi_node_new(mi_result_pool(), MI_T_STRING, (size_t) total);
  for (int k = 0, r = 0; k < all.n; k++) {
    const cld_test_t *t = &all.t[k];
    size_t K   = (size_t) t->k;
    int   *ord = (int *) mi_alloc(K + 1, sizeof(int));
    char  *D   = (char *) mi_alloc(K * K + 1, 1);
    group_order(t, &by, decreasing, ord);
    for (size_t i = 0; i < K; i++) for (size_t j = 0; j < K; j++) D[i + j * K] = t->differs[(size_t) ord[i] + (size_t) ord[j] * K];
    letters_t L = letter_matrix(D, t->k, sweep);
    for (int i = 0; i < t->k; i++) {
      mi_text_t s = { NULL, 0, 0 };
      mi_text_adds(&s, "");
      for (int c = 0; c < L.n; c++) if (L.m[(size_t) c * K + (size_t) i]) add_symbol(&s, c);
      group->v.s[r + ord[i]]   = mi_pool_string(mi_result_pool(), t->groups[ord[i]]);
      letters->v.s[r + ord[i]] = mi_pool_string(mi_result_pool(), mi_text_end(&s));
    }
    r += t->k;
  }

  // What tells the tests apart, then these.
  mi_names_t keys = { NULL, 0, 0 };
  for (int k = 0; k < all.n; k++) for (int q = 0; q < all.t[k].n_keys; q++) mi_names_add(&keys, all.t[k].key[q]);
  mi_node *out = mi_df_new(total);
  const mi_node **one = (const mi_node **) mi_alloc((size_t) all.n + 1, sizeof(mi_node *));
  for (int q = 0; q < keys.n; q++) {
    for (int k = 0; k < all.n; k++) {
      one[k] = NULL;
      for (int e = 0; e < all.t[k].n_keys; e++) if (strcmp(all.t[k].key[e], keys.s[q]) == 0) one[k] = all.t[k].key_value[e];
    }
    mi_df_add(out, keys.s[q], stacked(one, times, all.n));
  }
  // (A key of one of these names comes first, and stands for both, as R has it.)
  const mi_node *twice = mi_node_get(out, "group");
  mi_df_add(out, twice ? "group.1" : "group", twice ? (mi_node *) twice : group);
  twice = mi_node_get(out, "letters");
  mi_df_add(out, twice ? "letters.1" : "letters", twice ? (mi_node *) twice : letters);

  // unique() of the columns, one of which may be none (NA).
  const char *which = NULL;
  for (int k = 0, n = 0; k < all.n; k++) {
    int before = 0;
    for (int e = 0; e < k && !before; e++) before = same(all.t[e].column, all.t[k].column);
    if (before) continue;
    which = n++ ? mi_text("%s, %s", shown(which), shown(all.t[k].column)) : all.t[k].column;
  }
  mi_node *column = mi_node_new(mi_result_pool(), MI_T_STRING, 1);
  column->v.s[0]  = mi_pool_string(mi_result_pool(), which);
  mi_set(out, "alpha",  mi_result_node(mi_frame_value(&f, "alpha")));
  mi_set(out, "column", column);
  mi_set(out, "sweep",  mi_result_node(mi_frame_value(&f, "sweep")));

  // mieco_title(): one that isn't a default.
  static const char *const KIND[] = { "pairwise_letters", NULL }, *const BASE[] = { "data.frame", NULL };
  const mi_node *info = mi_node_attr(x, ".mieco"), *title = mi_node_get(info, "title"), *own = mi_node_get(info, "auto_title");
  const char    *from = title && title->type == MI_T_STRING && title->n == 1 && !(own && mi_node_identical(title, own)) ? title->v.s[0] : NULL;
  mi_stamp_t s = { KIND, BASE, mi_title_of("Compact Letter Display", from), NULL, NULL, NULL };
  mi_stamp(&f, out, &s);
  return out;
}

const mi_fn_t FNS_LETTERS[] = {
  { "pairwise_letters", run_letters, ARGS_LETTERS },
  { NULL, NULL, NULL }
};
