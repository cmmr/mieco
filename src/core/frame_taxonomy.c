// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The taxonomy of a table's features in a call by name (frame_data.h).
// Ported from mieco's own R code (MIT, the owner's): taxonomy_table() of
// R/taxonomy_tree.r; feature_groups_rank(), match_feature_groups() and
// rollup_groups() of R/count_rollup.r.

#include "frame_data.h"
#include "call.h"


//======================================================
// taxonomy_table()
//======================================================
static int is_space (char c) { return c == ' ' || c == '\t' || c == '\r' || c == '\n'; }

// Lineages, split on ";", each name without the spaces around it.
static void read_lineages (const mi_node *x, mi_taxonomy_t *t) {
  const char   **s  = mi_labels(x);
  const mi_node *nm = mi_node_attr(x, "names");
  t->n       = (int) x->n;
  t->n_ranks = 1;
  if (!t->n) mi_input_error("taxonomy", NULL, "`taxonomy` has no features.");
  // (As many names as there are ";", and one more unless nothing follows.)
  for (int i = 0; i < t->n; i++) {
    int r = 0;
    for (const char *c = s[i]; c && *c; r++) { c += strcspn(c, ";"); if (*c) c++; }
    if (r > t->n_ranks) t->n_ranks = r;
  }
  t->name = (const char **) mi_alloc((size_t) t->n * (size_t) t->n_ranks + 1, sizeof(char *));
  for (size_t k = 0; k < (size_t) t->n * (size_t) t->n_ranks; k++) t->name[k] = NULL;
  for (int i = 0; i < t->n; i++) {
    int r = 0;
    for (const char *c = s[i]; c && *c; r++) {
      const char *end = c + strcspn(c, ";"), *a = c, *b = end;
      while (a < b && is_space(*a)) a++;
      while (b > a && is_space(b[-1])) b--;
      t->name[(size_t) r * (size_t) t->n + (size_t) i] = mi_text("%.*s", (int) (b - a), a);
      c = *end ? end + 1 : end;
    }
  }
  // (A factor's names are lost as it becomes text, as in R.)
  if (nm && nm->type == MI_T_STRING && nm->n == x->n && x->type == MI_T_STRING) t->features = nm->v.s;
}

void mi_taxonomy_read (const mi_node *x, const mi_node *counts, const char *const *features, int D, mi_taxonomy_t *t) {

  static const char *const ARG = "taxonomy";
  memset(t, 0, sizeof(*t));

  if (x->type == MI_T_LOGICAL && x->n == 1 && x->v.i[0] == 1) {
    x = mi_node_attr(counts, ".taxonomy");
    const mi_node *dim = mi_node_attr(x, "dim");
    if (!x || !x->n || x->type == MI_T_LOGICAL || (dim && !mi_int_of(dim, 1)))
      mi_input_error(ARG, NULL, "`taxonomy = TRUE` needs a taxonomy table in `counts` (a phyloseq, rbiom, TreeSummarizedExperiment or moxi object with one).");
  }

  const mi_node *dim = mi_node_attr(x, "dim"), *cn = NULL;
  if (!dim && (x->type == MI_T_STRING || mi_node_inherits(x, "factor"))) read_lineages(x, t);

  else if (mi_node_inherits(x, "data.frame")) {
    mi_data_t        d;
    mi_formula_err_t err;
    if (mi_data_read(x, &d, &err)) mi_formula_raise(&err); // # nocov
    size_t first = 0;
    t->n        = d.n;
    t->features = d.rows;
    cn          = mi_node_attr(x, "names");
    // (rbiom's, whose features are its first column.)
    if (x->n && strcmp(mi_data_name(x, 0) ? mi_data_name(x, 0) : "", ".otu") == 0) {
      t->features = mi_labels(x->v.list[0]);
      first = 1;
    }
    t->n_ranks = (int) (x->n - first);
    t->name    = (const char **) mi_alloc((size_t) t->n * (size_t) t->n_ranks + 1, sizeof(char *));
    for (int r = 0; r < t->n_ranks; r++) {
      const char **s = mi_labels(x->v.list[first + (size_t) r]);
      for (int i = 0; i < t->n; i++) t->name[(size_t) r * (size_t) t->n + (size_t) i] = s[i];
    }
    if (cn) {
      const char **s = (const char **) mi_alloc((size_t) t->n_ranks + 1, sizeof(char *));
      for (int r = 0; r < t->n_ranks; r++) s[r] = cn->v.s[first + (size_t) r];
      t->ranks = s;
    }
  }

  else if (dim && dim->n == 2 && x->type <= MI_T_STRING) {
    const mi_node *dn = mi_node_attr(x, "dimnames");
    t->n       = mi_int_of(dim, 0);
    t->n_ranks = mi_int_of(dim, 1);
    t->name    = mi_labels(x);
    if (dn && dn->type == MI_T_LIST && dn->n == 2) {
      if (dn->v.list[0]->type == MI_T_STRING) t->features = dn->v.list[0]->v.s;
      if (dn->v.list[1]->type == MI_T_STRING) t->ranks    = dn->v.list[1]->v.s;
    }
  }
  else mi_input_error(ARG, NULL, "`taxonomy` must be a matrix or data frame with one column per rank, a character vector of \";\"-separated lineages, or TRUE.");

  if (!t->n || !t->n_ranks) mi_input_error(ARG, NULL, "`taxonomy` must have at least one row and one column.");
  if (!t->ranks) {
    const char **s = (const char **) mi_alloc((size_t) t->n_ranks + 1, sizeof(char *));
    for (int r = 0; r < t->n_ranks; r++) s[r] = mi_text("Rank%d", r + 1);
    t->ranks = s;
  }

  // The rows of the features: by name, else in their order. A name that is
  // empty is missing.
  int *at = (int *) mi_alloc((size_t) (D > t->n ? D : t->n) + 1, sizeof(int)), n = features ? D : t->n, *twice;
  for (int i = 0; i < n; i++) at[i] = i;
  if (features) {
    int *hit, lost = t->features ? mi_match_names(features, D, t->features, t->n, &hit) : D;
    if (!lost && t->features) {
      mi_match_names(t->features, t->n, t->features, t->n, &twice);
      for (int i = 0; i < t->n; i++) if (twice[i] != i && twice[i] >= 0) mi_input_error(ARG, NULL, "`taxonomy` has duplicated row names.");
      at = hit;
    }
    else if (t->n != D) {
      const char *miss = "";
      int m = 0;
      if (t->features) {
        mi_names_t seen = { NULL, 0, 0 };
        for (int i = 0; i < D; i++) if (hit[i] < 0) mi_names_add(&seen, features[i] ? features[i] : "NA");
        for (m = 0; m < seen.n; m++) if (m < 5) miss = mi_text("%s%s\"%s\"", miss, m ? ", " : ", and these features have no row: ", seen.s[m]);
        if (m > 5) miss = mi_text("%s, ...", miss);
      }
      mi_input_error(ARG, NULL, "`taxonomy` has %d rows, but `counts` has %d features%s.", t->n, D, miss);
    }
    t->features = features;
  }
  const char **out = (const char **) mi_alloc((size_t) n * (size_t) t->n_ranks + 1, sizeof(char *));
  for (int r = 0; r < t->n_ranks; r++) for (int i = 0; i < n; i++) {
    const char *s = t->name[(size_t) r * (size_t) t->n + (size_t) at[i]];
    out[(size_t) r * (size_t) n + (size_t) i] = s && *s ? s : NULL;
  }
  t->name = out;
  t->n    = n;
}


//======================================================
// `feature_groups`
//======================================================

// tolower(): of the Latin letters, the Greek and the Cyrillic ones.
static const char *lower (const char *s) {
  char *out = (char *) mi_alloc(strlen(s) + 1, 1), *o = out;
  for (const unsigned char *c = (const unsigned char *) s; *c;) {
    if ((*c & 0xE0) != 0xC0 || (c[1] & 0xC0) != 0x80) {
      *o++ = (char) (*c >= 'A' && *c <= 'Z' ? *c + 32 : *c);
      c++;
      continue;
    }
    int u = (*c & 0x1F) << 6 | (c[1] & 0x3F);
    if      ((u >= 0xC0 && u <= 0xDE && u != 0xD7) || (u >= 0x391 && u <= 0x3A9 && u != 0x3A2) || (u >= 0x410 && u <= 0x42F)) u += 32;
    else if (u >= 0x400 && u <= 0x40F) u += 80;
    else if (u == 0x178) u = 0xFF;
    else if ((u >= 0x100 && u <= 0x137 && u != 0x130) || (u >= 0x14A && u <= 0x177)) u |= 1;
    else if ((u >= 0x139 && u <= 0x148) || (u >= 0x179 && u <= 0x17E)) u += u & 1;
    *o++ = (char) (0xC0 | u >> 6);
    *o++ = (char) (0x80 | (u & 0x3F));
    c += 2;
  }
  *o = '\0';
  return out;
}

typedef struct { const char *lower, *s; } word_t;
static int cmp_word (const void *a, const void *b) {
  const word_t *x = (const word_t *) a, *y = (const word_t *) b;
  int c = strcmp(x->lower, y->lower);
  return c ? c : strcmp(x->s, y->s);
}

static const char *const ARG = "feature_groups";

const mi_node *mi_feature_rank (const mi_node *x, const mi_node *counts) {
  const mi_node *tax = mi_node_attr(counts, ".taxonomy"), *dim = mi_node_attr(tax, "dim");
  if (!tax || x->type != MI_T_STRING || x->n != 1 || !x->v.s[0] || mi_node_attr(x, "names")) return x;
  if (!tax->n || tax->type == MI_T_LOGICAL || (dim && !mi_int_of(dim, 1)))
    mi_input_error(ARG, NULL, "`feature_groups` names a rank (\"%s\"), but `counts` holds no taxonomy.", x->v.s[0]);
  mi_taxonomy_t t;
  mi_taxonomy_read(tax, NULL, NULL, 0, &t);
  int         r   = 0;
  const char *all = "", *want = lower(x->v.s[0]);
  while (r < t.n_ranks && strcmp(lower(t.ranks[r]), want) != 0) r++;
  if (r == t.n_ranks) {
    for (r = 0; r < t.n_ranks; r++) all = mi_text("%s%s\"%s\"", all, r ? ", " : "", t.ranks[r]);
    mi_input_error(ARG, NULL, "`feature_groups` must name a rank of the taxonomy in `counts` (%s), not \"%s\".", all, x->v.s[0]);
  }
  if (!t.features) mi_input_error(ARG, NULL, "The taxonomy in `counts` has no feature names to match `feature_groups` by.");
  mi_node *v = mi_node_wrap(NULL, MI_T_STRING, t.name + (size_t) r * (size_t) t.n, (size_t) t.n);
  mi_node_set_attr(NULL, v, "names", mi_node_wrap(NULL, MI_T_STRING, t.features, (size_t) t.n));
  return v;
}

// match_feature_groups(): one value per feature: by name, when every feature has one, else in order.
mi_node *mi_feature_match (const mi_node *x, const char *const *features, int D) {
  const mi_node *names = mi_node_attr(x, "names");
  if (!mi_is_atomic(x) || mi_node_attr(x, "dim") || !x->n)
    mi_input_error(ARG, NULL, "`feature_groups` must be a vector with one value per feature of `counts`.");
  int *at = NULL, *hit, named = features && names && names->type == MI_T_STRING && names->n == x->n;
  if (named && !mi_match_names(names->v.s, (int) x->n, names->v.s, (int) x->n, &hit)) {
    int k = 0;
    while (k < (int) x->n && hit[k] == k) k++;
    if (k == (int) x->n && !mi_match_names(features, D, names->v.s, (int) x->n, &hit)) at = hit;
  }
  if (!at) {
    if (x->n != (size_t) D)
      mi_input_error(ARG, NULL, "`feature_groups` has %d value%s, but `counts` has %d feature%s.%s", (int) x->n, x->n == 1 ? "" : "s", D, D == 1 ? "" : "s",
                     features && names ? "\nName its values by feature to match them to the features by name." : "");
    at = (int *) mi_alloc((size_t) D + 1, sizeof(int));
    for (int i = 0; i < D; i++) at[i] = i;
  }
  return mi_take(x, at, D);
}

void mi_feature_groups (const mi_node *x, const mi_node *counts, const char *const *features, int D, mi_feature_groups_t *g) {

  x = mi_feature_match(mi_feature_rank(x, counts), features, D);
  memset(g, 0, sizeof(*g));

  // The groups in the output's order: a factor's levels, all of them; numbers
  // by size; text by its letters, whatever their case.
  mi_factor_t f;
  if (mi_node_inherits(x, "factor")) {
    const mi_node *lev = mi_node_attr(x, "levels");
    f.n_levels = (int) lev->n;
    f.levels   = lev->v.s;
    f.code     = (int *) mi_alloc((size_t) D + 1, sizeof(int));
    for (int i = 0; i < D; i++) f.code[i] = x->v.i[i] == MI_NA_INT ? -1 : x->v.i[i] - 1;
  }
  else {
    if (mi_is_numeric(x)) mi_groups_read(x, ARG, &f); else mi_factor_read(x, ARG, &f);
    if (!mi_is_numeric(x)) {
      word_t *w  = (word_t *) mi_alloc((size_t) f.n_levels + 1, sizeof(word_t));
      int    *to = (int *) mi_alloc((size_t) f.n_levels + 1, sizeof(int)), *of;
      const char **s = (const char **) mi_alloc((size_t) f.n_levels + 1, sizeof(char *));
      for (int j = 0; j < f.n_levels; j++) { w[j].s = f.levels[j]; w[j].lower = lower(w[j].s); }
      qsort(w, (size_t) f.n_levels, sizeof(word_t), cmp_word);
      for (int j = 0; j < f.n_levels; j++) s[j] = w[j].s;
      mi_match_names(f.levels, f.n_levels, s, f.n_levels, &of);
      memcpy(to, of, (size_t) f.n_levels * sizeof(int));
      for (int i = 0; i < D; i++) if (f.code[i] >= 0) f.code[i] = to[f.code[i]];
      f.levels = s;
    }
  }

  // Those without a group.
  int none = 0, k = 0;
  for (int i = 0; i < D; i++) none |= f.code[i] < 0;
  g->labels = (const char **) mi_alloc((size_t) f.n_levels + 2, sizeof(char *));
  for (k = 0; k < f.n_levels; k++) g->labels[k] = f.levels[k];
  g->n_groups = f.n_levels;
  if (none) {
    k = 0;
    while (k < g->n_groups && !(g->labels[k] && strcmp(g->labels[k], "Unassigned") == 0)) k++;
    if (k == g->n_groups) g->labels[g->n_groups++] = "Unassigned";
    for (int i = 0; i < D; i++) if (f.code[i] < 0) f.code[i] = k;
  }
  g->index = f.code;
}
