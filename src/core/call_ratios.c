// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Log ratios of two sets of features, and what a table's log ratios and zeros
// look like, by name (plans/core_call.md, "Ratios and zeros, as built"):
// log_ratio(), balance(), log_ratio_features(), variation_array() and
// zero_pattern(). Ported from mieco's own R code (MIT, the owner's):
// R/log_ratio.r, rank_source() and da_rank_covariate() of R/plot_rank.r,
// da_term_covariate() of R/da_plots.r, and R/coda_diagnostics.r. The kernels
// are log_ratio.c's, proportionality.c's and coda_diagnostics.c's.

#include "assoc.h"
#include "call.h"
#include "call_tables.h"
#include "coda_diagnostics.h"
#include "log_ratio.h"
#include "proportionality.h"
#include "stats.h"

static const char *plural (int n, const char *one, const char *more) { return n == 1 ? one : more; }

// new_mieco() of a result of one kind, called `kind` as its method's plots are.
static mi_node *finish (const mi_frame_t *f, mi_node *x, const char *kind, const char *title, const char *const *base) {
  const char *const KIND[] = { kind, NULL };
  const mi_stamp_t  s = { KIND, base, title, NULL, NULL, NULL };
  mi_stamp(f, x, &s);
  return x;
}


//======================================================
// log_ratio() and balance()
//======================================================
typedef struct { int *num, *den, n_num, n_den; const mi_node *samples, *features; } parts_t;

// ratio_args_given(): both sides of a ratio are required.
static void sides_given (const mi_frame_t *f) {
  int num = mi_frame_value(f, "numerator") != NULL;
  if (num && mi_frame_value(f, "denominator")) return;
  mi_input_error(NULL, NULL, "`%s` is required: the features on the %s of the ratio, as names, indices, or a logical vector.",
                 num ? "denominator" : "numerator", num ? "bottom" : "top");
}

// ratio_parts(): the features of each side, from 0; none in both.
static void read_parts (const mi_frame_t *f, parts_t *p) {
  int D = mi_n_features(f), i = 0, j = 0;
  p->samples  = mi_table_names(&f->counts, f->margin);
  p->features = mi_table_names(&f->counts, 3 - f->margin);
  p->n_num    = mi_feature_set(mi_frame_value(f, "numerator"),   p->features, D, "numerator",   &p->num);
  p->n_den    = mi_feature_set(mi_frame_value(f, "denominator"), p->features, D, "denominator", &p->den);
  mi_names_t both = { NULL, 0, 0 };
  while (i < p->n_num && j < p->n_den) {
    if      (p->num[i] < p->den[j]) i++;
    else if (p->num[i] > p->den[j]) j++;
    else { mi_names_add(&both, p->features ? mi_label(p->features, (size_t) p->num[i]) : mi_text("%d", p->num[i] + 1)); i++; j++; }
  }
  if (both.n)
    mi_input_error("numerator", NULL, "`numerator` and `denominator` must not share features, but they share %s: %s.",
                   both.n == 1 ? "1 feature" : mi_text("%d features", both.n), mi_name_list(both.s, both.n));
}

static int count_na (const mi_node *x) {
  int n = 0;
  for (size_t k = 0; k < x->n; k++) n += mi_isnan(x->v.d[k]);
  return n;
}

// The samples without a value: "2 samples ('a', 'b') have"; NULL: none.
static const char *na_samples (const mi_node *x, const mi_node *samples) {
  int n = count_na(x), m = 0;
  if (!n) return NULL;
  const char **who = (const char **) mi_alloc((size_t) n, sizeof(char *));
  for (size_t k = 0; k < x->n; k++) if (mi_isnan(x->v.d[k])) {
    const char *name = samples ? mi_label(samples, k) : mi_text("%d", (int) k + 1);
    who[m++] = name ? name : "NA";
  }
  return mi_text("%d %s (%s) %s", n, plural(n, "sample", "samples"), mi_name_list(who, n), plural(n, "has", "have"));
}

// The features of one side as the result has them: names, or numbers from 1.
static mi_node *side (const parts_t *p, const int *at, int n) {
  if (p->features) return mi_take(p->features, at, n);
  mi_node *x = mi_node_new(mi_result_pool(), MI_T_INTEGER, (size_t) n);
  for (int k = 0; k < n; k++) x->v.i[k] = at[k] + 1;
  return x;
}

// ratio_result()
static mi_node *ratio_result (const mi_frame_t *f, mi_node *out, const char *id, const parts_t *p, double pc) {
  static const char *const NONE[] = { NULL };
  if (p->samples) mi_set(out, "names", mi_result_node(p->samples));
  mi_set(out, "method",      mi_string(id));
  mi_set(out, "numerator",   side(p, p->num, p->n_num));
  mi_set(out, "denominator", side(p, p->den, p->n_den));
  mi_set(out, "pseudocount", mi_dbl(pc));
  return finish(f, out, "log_ratio", NULL, NONE);
}

static void ratios (const mi_frame_t *f, const parts_t *p, double pc, double *out) {
  init_n_ptrs(10);
  log_ratio(mi_table_matrix(&f->counts, f->margin), p->num, p->n_num, p->den, p->n_den, pc, out);
  free_all();
}

static mi_node *run_log_ratio (const mi_node *args) {

  static const char *const WHAT = "a log ratio";
  mi_frame_t f;
  parts_t    p;
  mi_frame_begin(&f, "log_ratio", args);
  sides_given(&f);
  // "auto": none, unless a sample's numerator or denominator sums to 0; the
  // table is checked as for a given 0.
  const mi_node *given = mi_frame_value(&f, "pseudocount");
  int            automatic = mi_is_auto(given);
  mi_log_ratio_table(&f, "log_ratio", "a log ratio", WHAT);
  double pc = mi_log_pseudocount(&f, automatic ? mi_dbl(0) : given, WHAT, MI_PC_CONSTANT | MI_PC_ZERO);
  read_parts(&f, &p);

  mi_node *out = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) mi_n_samples(&f));
  ratios(&f, &p, pc, out->v.d);
  int zero = count_na(out);
  if (automatic && !zero) mi_record_auto(&f, "pseudocount", mi_dbl(0));
  if (automatic && zero) {
    // Then the shared rule's, of the whole table, for every sample.
    size_t        n;
    const double *v = mi_table_values(&f.counts, &n);
    double        least = INFINITY;
    for (size_t k = 0; k < n; k++) if (v[k] > 0 && v[k] < least) least = v[k];
    pc = mi_fprec(least / 2, 2);
    mi_say_auto(&f, "pseudocount", pc, mi_text("half the smallest value above zero; %d of %d samples %s a zero sum", zero, (int) out->n, plural(zero, "has", "have")), pc);
    ratios(&f, &p, pc, out->v.d);
  }

  const char *who = na_samples(out, p.samples);
  int         one = who && count_na(out) == 1;
  if (who)
    mi_warning("%s a numerator or denominator that sums to 0, so %s NA. A positive `pseudocount` gives %s a value.", who,
               one ? "its log ratio is" : "their log ratios are", one ? "it" : "them");
  return ratio_result(&f, out, "log_ratio", &p, pc);
}

static mi_node *run_balance (const mi_node *args) {

  mi_frame_t f;
  parts_t    p;
  mi_frame_begin(&f, "balance", args);
  sides_given(&f);
  mi_log_ratio_table(&f, "log_ratio", "a log ratio", "a balance");
  double pc = mi_log_pseudocount(&f, mi_frame_value(&f, "pseudocount"), "a balance", MI_PC_CONSTANT | MI_PC_ZERO);
  read_parts(&f, &p);

  // The balance's row of sbp_basis(), as ilr()'s (call_log_ratio.c).
  int     nf = p.n_num + p.n_den, i = 0, j = 0, *feat = mi_int_alloc((size_t) nf);
  double *coef = dt_doubles((size_t) nf), pos = p.n_num, neg = p.n_den;
  for (int k = 0; k < nf; k++) {
    int up = j == p.n_den || (i < p.n_num && p.num[i] < p.den[j]);
    feat[k] = up ? p.num[i++] : p.den[j++];
    coef[k] = up ? sqrt(pow(neg / pos, 1) / (pos + neg)) : -sqrt(pow(neg / pos, -1) / (pos + neg));
  }
  mi_node *out = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) mi_n_samples(&f));
  init_n_ptrs(10);
  log_ratio_balance(mi_table_matrix(&f.counts, f.margin), feat, coef, nf, pc, out->v.d);
  free_all();

  const char *who = na_samples(out, p.samples);
  int         one = who && count_na(out) == 1;
  if (who)
    mi_warning("%s a zero in a numerator or denominator feature, so %s NA. Use `pseudocount = \"auto\"`, or replace_zeros() first, to give %s a value.", who,
               one ? "its balance is" : "their balances are", one ? "it" : "them");
  return ratio_result(&f, out, "balance", &p, pc);
}


//======================================================
// log_ratio_features()
//======================================================

// The ranking that a result defines (rank_source()): an effect for each
// feature, and the features, names or numbers from 1.
typedef struct { int n; const double *effect; mi_node *feature; } ranking_t;

// The column of effects of each method whose effect has a direction
// (DA_TESTS, R/da_test.r; the tests compare them).
static const struct { const char *id, *effect; } EFFECTS[] = {
  { "ancombc", "log_fc" },          { "ancombc2", "log_fc" },          { "dirmult_ttest", "log2_fc" },     { "dirmult_lm", "estimate" },
  { "da_wilcoxon", "median_diff" }, { "da_ttest", "diff" },            { "da_lm", "estimate" },            { "fastancom", "log2_fc" },
  { "linda", "log2_fc" },           { "maaslin2", "coef" },            { "maaslin3", "coef_abundance" },   { "deseq2", "log2_fc" },
  { "deseq2_lrt", "log2_fc" },      { "limma_voom", "log2_fc" },       { "limma", "estimate" },            { "edger", "log2_fc" },
  { "edger_lrt", "log2_fc" },       { "edger_exact", "log2_fc" },      { "metagenomeseq", "log_fc" },      { "metagenomeseq_zig", "log2_fc" },
  { "corncob", "estimate" },        { "rademu", "estimate" } };

static const char NOT_RANKED[] = "`x` must be the result of a differential abundance method (see list_da_tests()), an ordination with loadings, or a named numeric vector.";

static const mi_node *text_attr (const mi_node *x, const char *name) {
  const mi_node *a = mi_node_attr(x, name);
  return a && a->type == MI_T_STRING ? a : NULL;
}

static int is_kind (const mi_node *x, const char *kind) {
  const mi_node *k = mi_node_get(mi_node_attr(x, ".mieco"), "kind");
  if (k && k->type == MI_T_STRING) for (size_t i = 0; i < k->n; i++) if (k->v.s[i] && strcmp(k->v.s[i], kind) == 0) return 1;
  return 0;
}

static int is_method (const mi_node *x, const char *id) {
  const mi_node *m = text_attr(x, "method");
  return m && m->n == 1 && m->v.s[0] && strcmp(m->v.s[0], id) == 0;
}

static mi_node *numbers_to (int n) {
  mi_node *x = mi_node_new(mi_result_pool(), MI_T_INTEGER, (size_t) n);
  for (int k = 0; k < n; k++) x->v.i[k] = k + 1;
  return x;
}

// Numbers of any type (as.double()), their missing ones too.
static const double *effects_of (const mi_node *x) {
  mi_node y = *x;
  if (y.type == MI_T_LOGICAL) y.type = MI_T_INTEGER;
  return mi_doubles(&y);
}

static void rank_ordination (const mi_frame_t *f, const mi_node *x, ranking_t *r) {
  const mi_node *load = mi_node_attr(x, "loadings"), *axes = mi_frame_value(f, "axes"), *dim = load ? mi_node_attr(load, "dim") : NULL;
  if (!IS_NULL(mi_frame_value(f, "covariate")))
    mi_input_error("covariate", NULL, "`covariate` is for differential abundance results; give `axes` for an ordination.");
  if (!dim || dim->n != 2 || mi_int_of(dim, 0) == 0)
    mi_input_error(NULL, NULL, "This ordination has no feature loadings to rank: ranks need an ordination of a count table with a `loadings` attribute, such as "
                   "pca(), rpca(), rpca_phylo() or rda().");
  int    n = mi_int_of(dim, 0), p = mi_int_of(dim, 1);
  double a = mi_is_numeric(axes) && axes->n ? mi_doubles(axes)[0] : NAN;
  if (!mi_isfinite(a) || a != floor(a) || a < 1 || a > p) mi_input_error("axes", NULL, "`axes` must be an axis number from 1 to %d.", p);

  const mi_node *dn = mi_node_attr(load, "dimnames"), *rows = dn && dn->type == MI_T_LIST && dn->n ? dn->v.list[0] : NULL;
  r->n       = n;
  r->effect  = effects_of(load) + (size_t) (a - 1) * (size_t) n;
  r->feature = !IS_NULL(rows) ? mi_result_node(rows) : numbers_to(n);
  if (!is_method(x, "splsda")) return;

  // The weights of the features that the component keeps.
  const double *w  = effects_of(mi_node_attr(x, "weights")) + (size_t) (a - 1) * (size_t) n;
  int          *at = mi_int_alloc((size_t) n), m = 0;
  double       *e  = dt_doubles((size_t) n);
  for (int k = 0; k < n; k++) if (!mi_isnan(w[k]) && w[k] != 0) { e[m] = w[k]; at[m++] = k; }
  r->n       = m;
  r->effect  = e;
  r->feature = mi_take(r->feature, at, m);
}

// The labels of the model's terms, as names of columns: the design's, or its
// formula's; and da_term_covariate() with them: the first column of the term of
// interest, or the first that isn't the intercept.
static const char *term_covariate (const mi_node *x, const mi_names_t *covs) {
  const mi_node *g = text_attr(x, "term"), *design = mi_node_attr(x, "design"), *formula = mi_node_attr(x, "formula");
  const mi_node *assign = design ? mi_node_attr(design, "assign") : NULL, *labels = design ? text_attr(design, "term.labels") : NULL;
  const mi_node *dn = design ? mi_node_attr(design, "dimnames") : NULL, *cols = dn && dn->type == MI_T_LIST && dn->n == 2 ? dn->v.list[1] : NULL;
  if (g && g->n == 1 && g->v.s[0] && assign && !IS_NULL(cols)) {
    int               term = 0, n = 0;
    const char *const *lab = NULL;
    if (labels) { lab = labels->v.s; n = (int) labels->n; }
    else if (formula && (formula->type == MI_T_FORMULA || formula->type == MI_T_STRING) && formula->n == 1 && formula->v.s[0]) {
      mi_formula_t      fo;
      mi_formula_err_t  err;
      mi_formula_opts_t own;
      mi_terms_t        t;
      mi_formula_own(&own, NULL, 0);
      if (!mi_formula_read(formula->v.s[0], NULL, "", &fo, &err) && !mi_formula_terms(&fo, NULL, &own, &t, &err)) {
        const char **s = (const char **) mi_alloc((size_t) t.n_terms + 1, sizeof(char *));
        for (int k = 0; k < t.n_terms; k++) s[k] = t.terms[k].label;
        lab = s; n = t.n_terms;
      }
    }
    for (int k = 0; k < n && !term; k++) if (lab[k] && strcmp(mi_label_column(lab[k]), g->v.s[0]) == 0) term = k + 1;
    for (size_t j = 0; term && j < cols->n && j < assign->n; j++) if (mi_int_of(assign, j) == term && cols->v.s[j])
      for (int c = 0; c < covs->n; c++) if (strcmp(covs->s[c], cols->v.s[j]) == 0) return covs->s[c];
  }
  for (int c = 0; c < covs->n; c++) if (strcmp(covs->s[c], "(Intercept)") != 0) return covs->s[c];
  return covs->n ? covs->s[0] : NULL;
}

static void rank_table (const mi_frame_t *f, const mi_node *x, ranking_t *r) {

  const mi_node *method = text_attr(x, "method"), *by = text_attr(x, "by"), *given = mi_frame_value(f, "covariate");
  const char    *id = method && method->n && method->v.s[0] ? method->v.s[0] : "", *effect = NULL;
  int            known = 0;
  for (const mi_registry_t *m = MI_METHODS; m->id; m++) known |= strcmp(m->div, "DA_TESTS") == 0 && strcmp(m->id, id) == 0;
  if (!known) mi_input_error("x", NULL, "%s", NOT_RANKED);
  if (is_method(x, "da_lm") && by && !(by->n == 1 && by->v.s[0] && strcmp(by->v.s[0], "onedf") == 0))
    mi_input_error(NULL, NULL, "A ranking of features needs coefficients, with a direction: this da_lm() result has %s (`by = '%s'`). Fit it again with `by = 'onedf'`.",
                   mi_node_get(x, "f") ? "F-tests" : "tests of whole terms", by->n && by->v.s[0] ? by->v.s[0] : "NA");
  for (size_t k = 0; k < sizeof(EFFECTS) / sizeof(EFFECTS[0]); k++) if (strcmp(EFFECTS[k].id, id) == 0) effect = EFFECTS[k].effect;
  const mi_node *e = effect ? mi_node_get(x, effect) : NULL, *cov = mi_node_get(x, "covariate"), *feature = mi_node_get(x, "feature");
  if (!e) mi_input_error(NULL, NULL, "%s() results have no signed effect, so they rank no features into a reference frame.", id);

  int n = (int) e->n, m = 0, *at = mi_int_alloc((size_t) n);
  if (cov) {
    // da_rank_covariate(): the one given, or that of interest.
    const char **c = mi_labels(cov), *want = NULL;
    mi_names_t   covs = { NULL, 0, 0 };
    for (int k = 0; k < n; k++) mi_names_add(&covs, c[k] ? c[k] : "NA");
    if (IS_NULL(given)) {
      if (is_method(x, "ancombc") || is_method(x, "ancombc2")) {
        want = covs.n ? covs.s[0] : NULL;
        for (int k = covs.n - 1; k >= 0; k--) if (strcmp(covs.s[k], "(Intercept)") != 0) want = covs.s[k];
      }
      else want = term_covariate(x, &covs);
    }
    else if (given->type == MI_T_STRING && given->n == 1 && given->v.s[0])
      for (int k = 0; k < covs.n; k++) if (strcmp(covs.s[k], given->v.s[0]) == 0) want = covs.s[k];
    if (!want) mi_input_error("covariate", NULL, "`covariate` must be one of %s.", mi_name_list(covs.s, covs.n));
    for (int k = 0; k < n; k++) if (c[k] && strcmp(c[k], want) == 0) at[m++] = k;
  }
  else {
    if (!IS_NULL(given)) mi_input_error("covariate", NULL, "`covariate` is for model results (with a `covariate` column); %s() results have none.", id);
    for (m = 0; m < n; m++) at[m] = m;
  }
  const double *all  = effects_of(e);
  double       *v    = dt_doubles((size_t) m);
  const char  **name = feature ? mi_labels(feature) : NULL;
  r->feature = mi_node_new(mi_result_pool(), MI_T_STRING, (size_t) m);
  for (int k = 0; k < m; k++) { v[k] = all[at[k]]; r->feature->v.s[k] = name && name[at[k]] ? mi_pool_string(mi_result_pool(), name[at[k]]) : NULL; }
  r->n      = m;
  r->effect = v;
}

static void read_ranking (const mi_frame_t *f, ranking_t *r) {
  const mi_node *x = mi_frame_value(f, "x");
  if (x && is_kind(x, "ord")) { rank_ordination(f, x, r); return; }
  if (mi_given(f, "axes")) mi_input_error("axes", NULL, "`axes` is for ordinations; for a differential abundance result, give `covariate`.");
  if (x && mi_node_inherits(x, "data.frame")) { rank_table(f, x, r); return; }
  if (!x || !mi_is_numeric(x) || mi_node_attr(x, "dim") || mi_node_attr(x, "class")) mi_input_error("x", NULL, "%s", NOT_RANKED);
  if (!IS_NULL(mi_frame_value(f, "covariate"))) mi_input_error("covariate", NULL, "`covariate` is for differential abundance results.");
  const mi_node *names = mi_node_attr(x, "names");
  r->n       = (int) x->n;
  r->effect  = effects_of(x);
  r->feature = names ? mi_result_node(names) : numbers_to(r->n);
}

// Places by their effects, increasing; equal ones in their order.
typedef struct { double v; int at; } placed_t;
static int by_effect (const void *a, const void *b) {
  const placed_t *x = (const placed_t *) a, *y = (const placed_t *) b;
  return x->v < y->v ? -1 : x->v > y->v ? 1 : (x->at > y->at) - (x->at < y->at);
}

static mi_node *run_features (const mi_node *args) {

  mi_frame_t f;
  ranking_t  r;
  mi_frame_begin(&f, "log_ratio_features", args);
  read_ranking(&f, &r);
  const mi_node *x = mi_frame_value(&f, "x"), *n_arg = mi_frame_value(&f, "n");

  // rpca_phylo(): only the tips are columns of the count table.
  placed_t *o = (placed_t *) mi_alloc((size_t) r.n + 1, sizeof(placed_t));
  int       m = 0, inner = 0, *tip = NULL;
  const mi_node *tips = is_kind(x, "ord") && is_method(x, "rpca_phylo") ? mi_node_get(mi_node_attr(x, "tree"), "tip.label") : NULL;
  if (tips) mi_match_names(mi_labels(r.feature), r.n, tips->v.s, (int) tips->n, &tip);
  for (int k = 0; k < r.n; k++) if (mi_isfinite(r.effect[k])) {
    if (tip && tip[k] < 0) { inner++; continue; }
    o[m++] = (placed_t) { r.effect[k], k };
  }
  if (inner) mi_note("Ranking the %d tips only: the %d internal nodes of rpca_phylo() aren't features of the count table.", m, inner);

  double n;
  if (mi_is_auto(n_arg)) {
    int k = m / 2 < 5 ? m / 2 : 5;
    n = k < 1 ? 1 : k;
    if (2 * n <= m) {
      mi_node *chosen = mi_int((int) n);
      mi_set(chosen, ".record", mi_node_null(mi_result_pool()));   // (Not in a history: the result has none.)
      mi_say_chosen(&f, "n", k < 5 ? mi_text("n = %d: %d features are ranked.", k, m) : "n = 5.", chosen);
    }
  }
  else if (!mi_one_number(n_arg, &n) || !mi_isfinite(n) || n != floor(n) || n < 1) mi_input_error("n", NULL, "`n` must be a whole number of at least 1.");
  if (2 * n > m)
    mi_input_error("n", NULL, "`n` must be at most %d: %d %s ranked, and `2 * n` must not exceed that.", m / 2, m, plural(m, "feature is", "features are"));

  qsort(o, (size_t) m, sizeof(placed_t), by_effect);
  int N = (int) n, *up = mi_int_alloc((size_t) N), *down = mi_int_alloc((size_t) N);
  for (int k = 0; k < N; k++) { up[k] = o[m - 1 - k].at; down[k] = o[k].at; }
  return mi_list(2, "numerator", mi_take(r.feature, up, N), "denominator", mi_take(r.feature, down, N));
}


//======================================================
// variation_array()
//======================================================
static mi_node *run_variation (const mi_node *args) {

  static const char *const WHAT = "the variation array", *const BASE[] = { "matrix", "array", NULL };
  mi_frame_t f;
  mi_frame_begin(&f, "variation_array", args);
  mi_check_arg(&f, "clust");
  mi_log_ratio_table(&f, "log_ratio", "a log ratio", WHAT);
  double pc = mi_log_pseudocount(&f, mi_frame_value(&f, "pseudocount"), WHAT, MI_PC_CONSTANT | MI_PC_ZERO);
  int    n  = mi_n_samples(&f), D = mi_n_features(&f);
  size_t d  = (size_t) D;
  if (n < 2) mi_input_error("counts", NULL, "`counts` must have at least 2 samples for %s.", WHAT);
  if (D > 2000) mi_warning("The result is a dense %d x %d matrix (%.2f GB). Filter out rare features first.", D, D, (double) D * D * 8 / 1e9);
  const mi_node *own = mi_table_names(&f.counts, 3 - f.margin);
  mi_node       *labels = own ? mi_result_node(own) : mi_node_new(mi_result_pool(), MI_T_STRING, d);
  if (!own) for (int j = 0; j < D; j++) labels->v.s[j] = mi_pool_string(mi_result_pool(), mi_text("%d", j + 1));

  // vlr()'s worker, with each feature's mean log.
  double *tau = dt_doubles(d * (d - 1) / 2), *mean = dt_doubles(d), *full = dt_doubles(d * d), *sums = dt_doubles(d);
  int    *keep = mi_int_alloc(d), *ord = mi_int_alloc(d);
  for (int j = 0; j < D; j++) keep[j] = ord[j] = j;
  init_n_ptrs(10);
  ecomatrix_t *em = mi_table_matrix(&f.counts, f.margin);
  if (pc == 0 && (double) em->nnz < (double) n * D)
    mi_error("`counts` has zeros, and `pseudocount = 0` leaves their logs undefined. Use `pseudocount = NULL` or a positive pseudocount, or replace_zeros() first.");
  proportionality(em, PROP_VARIATION, pc, NULL, D, keep, D, f.cpus, mean, tau);
  free_all();

  // The order that `clust` gives the features, by sqrt(tau).
  mi_node *order = NULL, *clust = NULL;
  if (f.clust) {
    mi_node *dist = mi_assoc_new("vlr", tau, D, labels, 0);
    for (size_t k = 0; k < dist->n; k++) dist->v.d[k] = sqrt(tau[k]);
    mi_assoc_end(&f, dist, "vlr", NULL, NULL, NULL);
    order = mi_node_attr(dist, "order");
    clust = mi_node_get(mi_node_attr(dist, ".mieco"), "clust");
    if (order) for (int j = 0; j < D; j++) ord[j] = order->v.i[j] - 1;
  }

  size_t at = 0;
  for (int j = 0; j < D; j++) {
    full[(size_t) j * d + (size_t) j] = 0;
    for (int i = j + 1; i < D; i++) { full[(size_t) j * d + (size_t) i] = full[(size_t) i * d + (size_t) j] = tau[at++]; }
  }
  // Each feature's clr variance, from the row sums of tau.
  mi_row_sums(full, d, d, 0, 0, sums);
  double total = mi_sum(full, d * d, 0) / (2 * D);

  mi_node *out = mi_matrix(NULL, D, D, mi_take(labels, ord, D), mi_take(labels, ord, D)), *var = mi_node_new(mi_result_pool(), MI_T_DOUBLE, d);
  for (int j = 0; j < D; j++) for (int i = 0; i < D; i++)
    out->v.d[(size_t) j * d + (size_t) i] = i == j ? MI_NA_REAL : i > j ? mean[ord[i]] - mean[ord[j]] : full[(size_t) ord[j] * d + (size_t) ord[i]];
  for (int j = 0; j < D; j++) var->v.d[j] = (sums[ord[j]] - total) / D;
  mi_set(var, "names", mi_take(labels, ord, D));
  mi_set(out, "clr_var",     var);
  mi_set(out, "total_var",   mi_dbl(total));
  mi_set(out, "pseudocount", mi_dbl(pc));
  mi_set(out, "n",           mi_int(n));
  if (order) mi_set(out, "order", mi_result_node(order));
  mi_set(out, "method",      mi_string("variation_array"));
  finish(&f, out, "variation_array", "Variation Array", BASE);
  if (clust) mi_set_mieco(out, "clust", mi_result_node(clust));
  return out;
}


//======================================================
// zero_pattern()
//======================================================
static mi_node *run_zeros (const mi_node *args) {

  static const char *const NONE[] = { NULL };
  mi_frame_t f;
  mi_frame_begin(&f, "zero_pattern", args);
  mi_check_arg(&f, "counts");
  mi_check_arg(&f, "margin");
  mi_check_values(&f, MI_V_NUMERIC | MI_V_FINITE | MI_V_NONNEG);
  int n = mi_n_samples(&f), D = mi_n_features(&f), *group = mi_int_alloc((size_t) n), *nonzero = mi_int_alloc((size_t) D), *first;
  const mi_node *samples = mi_table_names(&f.counts, f.margin), *features = mi_table_names(&f.counts, 3 - f.margin);

  init_n_ptrs(10);
  ecomatrix_t *em = mi_table_matrix(&f.counts, f.margin);
  int          P  = zero_pattern(em, group, nonzero, &first), *was = mi_int_alloc((size_t) P * (size_t) D), *size = mi_int_alloc((size_t) P);
  zero_pattern_table(em, P, first, was);
  free_all();

  // The most frequent first, ties by first sample (the kernel's numbering).
  placed_t *o  = (placed_t *) mi_alloc((size_t) P + 1, sizeof(placed_t));
  int      *id = mi_int_alloc((size_t) P), dim[2] = { P, D };
  for (int k = 0; k < P; k++) size[k] = 0;
  for (int i = 0; i < n; i++) size[group[i] - 1]++;
  for (int k = 0; k < P; k++) o[k] = (placed_t) { -size[k], k };
  qsort(o, (size_t) P, sizeof(placed_t), by_effect);

  mi_node *pat = mi_node_new(mi_result_pool(), MI_T_LOGICAL, (size_t) P * (size_t) D), *names = mi_node_new(mi_result_pool(), MI_T_STRING, (size_t) P);
  mi_node *out = mi_node_new(mi_result_pool(), MI_T_INTEGER, (size_t) n), *count = mi_node_new(mi_result_pool(), MI_T_INTEGER, (size_t) P);
  mi_node *zeros = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) D);
  for (int k = 0; k < P; k++) {
    int from = o[k].at;
    id[from]       = k + 1;
    count->v.i[k]  = size[from];
    names->v.s[k]  = mi_pool_string(mi_result_pool(), mi_text("%d", k + 1));
    for (int j = 0; j < D; j++) pat->v.i[k + (size_t) j * (size_t) P] = was[from + (size_t) j * (size_t) P];
  }
  mi_set(pat, "dim",      mi_ints(dim, 2));
  mi_set(pat, "dimnames", mi_two_names(names, features));
  for (int i = 0; i < n; i++) out->v.i[i] = id[group[i] - 1];
  for (int j = 0; j < D; j++) zeros->v.d[j] = (double) (n - nonzero[j]) / n;
  if (features) mi_set(zeros, "names", mi_result_node(features));
  if (samples)  mi_set(out, "names", mi_result_node(samples));
  mi_set(out, "patterns",  pat);
  mi_set(out, "n_samples", count);
  mi_set(out, "zeros",     zeros);
  mi_set(out, "n",         mi_int(n));
  mi_set(out, "D",         mi_int(D));
  return finish(&f, out, "zero_pattern", NULL, NONE);
}


static const mi_arg_t ARGS_RATIO[] = {
  MI_ARG("counts"), MI_ARG("numerator"), MI_ARG("denominator"), MI_ARG_INT("margin", 1), MI_ARG_STR("pseudocount", "auto"), MI_ARGS_END };
static const mi_arg_t ARGS_FEATURES[] = { MI_ARG("x"), MI_ARG_STR("n", "auto"), MI_ARG_NULL("covariate"), MI_ARG_INT("axes", 1), MI_ARGS_END };
static const mi_arg_t ARGS_VARIATION[] = {
  MI_ARG("counts"), MI_ARG_INT("margin", 1), MI_ARG_STR("pseudocount", "auto"), MI_ARG_NULL("clust"), MI_ARG_CPUS, MI_ARGS_END };
static const mi_arg_t ARGS_ZEROS[] = { MI_ARG("counts"), MI_ARG_INT("margin", 1), MI_ARGS_END };

const mi_fn_t FNS_RATIOS[] = {
  { "log_ratio",          run_log_ratio, ARGS_RATIO },
  { "balance",            run_balance,   ARGS_RATIO },
  { "log_ratio_features", run_features,  ARGS_FEATURES },
  { "variation_array",    run_variation, ARGS_VARIATION },
  { "zero_pattern",       run_zeros,     ARGS_ZEROS },
  { NULL, NULL, NULL }
};
