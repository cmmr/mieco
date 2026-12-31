// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The metrics by name: mieco's own METRICS, how match_metric() and the like match a
// name (R code of mieco's until 2026-12-31), and the two functions that run any metric
// by its name, alpha_div() (R/alpha_div.r) and beta_div() (R/beta_div.r).

#include "call.h"
#include "frame_data.h"


//======================================================
// METRICS (R/metrics.r), row by row in its order, which
// a match by the start of a name depends on. A test of
// the R package compares the two.
//======================================================
static const mi_registry_t METRICS[] = {
  { "ace",                         "alpha", "Abundance-based Coverage Estimator (ACE)",              NULL },
  { "weighted_beta_mntd",          "beta",  "Abundance-Weighted Beta Mean Nearest Taxon Distance",   "wbmntd" },
  { "weighted_beta_mpd",           "beta",  "Abundance-Weighted Beta Mean Pairwise Distance",        "wbmpd" },
  { "weighted_mntd",               "alpha", "Abundance-Weighted Mean Nearest Taxon Distance",        "wmntd" },
  { "weighted_mpd",                "alpha", "Abundance-Weighted Mean Pairwise Distance",             "wmpd raoq raosquadraticentropy quadraticentropy" },
  { "aitchison",                   "beta",  "Aitchison Distance",                                    "clrdistance clreuclidean" },
  { "alt_gower",                   "beta",  "Alternative Gower Distance",                            "altgower modifiedmeancharacterdifference" },
  { "beta_mntd",                   "beta",  "Beta Mean Nearest Taxon Distance (betaMNTD)",           "bmntd" },
  { "beta_mpd",                    "beta",  "Beta Mean Pairwise Distance (betaMPD)",                 "bmpd" },
  { "bwpd",                        "alpha", "Balance-Weighted Phylogenetic Diversity (BWPD)",        NULL },
  { "berger",                      "alpha", "Berger-Parker Index",                                   "bergerparkerd" },
  { "bhattacharyya",               "beta",  "Bhattacharyya Distance",                                NULL },
  { "binomial_deviance",           "beta",  "Binomial Deviance Dissimilarity",                       "binomial" },
  { "bray_gradient",               "beta",  "Bray-Curtis Abundance Gradient",                        "bcgra braygra" },
  { "bray_balanced",               "beta",  "Bray-Curtis Balanced Variation",                        "bcbal braybal" },
  { "bray",                        "beta",  "Bray-Curtis Dissimilarity",                             "braycurtis bc braycurtisdissimilarity" },
  { "brillouin",                   "alpha", "Brillouin Index",                                       "brillouind" },
  { "canberra",                    "beta",  "Canberra Distance",                                     NULL },
  { "cao",                         "beta",  "Cao Dissimilarity (CYd)",                               "cyd cydissimilarity" },
  { "chao1",                       "alpha", "Chao1",                                                 NULL },
  { "chao_jaccard",                "beta",  "Chao-Jaccard Dissimilarity",                            "chao" },
  { "chebyshev",                   "beta",  "Chebyshev Distance",                                    NULL },
  { "chisq_distance",              "beta",  "Chi-Square Distance",                                   "chisq chisquare" },
  { "chord",                       "beta",  "Chord Distance",                                        NULL },
  { "clark",                       "beta",  "Clark's Divergence Distance",                           NULL },
  { "sorensen",                    "beta",  "Dice-Sorensen Dissimilarity",                           NULL },
  { "divergence",                  "beta",  "Divergence",                                            NULL },
  { "euclidean",                   "beta",  "Euclidean Distance",                                    NULL },
  { "faith",                       "alpha", "Faith's Phylogenetic Diversity",                        "faithpd faithspd phylogeneticdiversity pd" },
  { "fisher",                      "alpha", "Fisher's Alpha",                                        "fisheralpha" },
  { "generalized_unifrac",         "beta",  "Generalized UniFrac (GUniFrac)",                        "gunifrac" },
  { "gini",                        "alpha", "Gini Index",                                            NULL },
  { "simpson",                     "alpha", "Gini-Simpson Index",                                    "ginisimpson" },
  { "goods_coverage",              "alpha", "Good's Coverage",                                       "goods good" },
  { "gower",                       "beta",  "Gower Distance",                                        NULL },
  { "hamming",                     "beta",  "Hamming Distance",                                      NULL },
  { "heip",                        "alpha", "Heip's Evenness",                                       "heipe" },
  { "hellinger",                   "beta",  "Hellinger Distance",                                    NULL },
  { "hill",                        "alpha", "Hill Number",                                           "hillnumber" },
  { "horn",                        "beta",  "Horn-Morisita Dissimilarity",                           NULL },
  { "inv_simpson",                 "alpha", "Inverse Simpson Index",                                 "enspie inversesimpson invsimpson" },
  { "jaccard",                     "beta",  "Jaccard Distance",                                      NULL },
  { "jaccard_nestedness",          "beta",  "Jaccard Nestedness",                                    "betajne" },
  { "jaccard_turnover",            "beta",  "Jaccard Turnover",                                      "betajtu" },
  { "jensen",                      "beta",  "Jensen-Shannon Distance",                               NULL },
  { "jsd",                         "beta",  "Jensen-Shannon Divergence (JSD)",                       NULL },
  { "kulczynski",                  "beta",  "Kulczynski Dissimilarity",                              "kulczynskicody" },
  { "lorentzian",                  "beta",  "Lorentzian Distance",                                   NULL },
  { "mahalanobis_distance",        "beta",  "Mahalanobis Distance",                                  "mahalanobis" },
  { "manhattan",                   "beta",  "Manhattan Distance",                                    NULL },
  { "margalef",                    "alpha", "Margalef's Richness Index",                             NULL },
  { "matusita",                    "beta",  "Matusita Distance",                                     NULL },
  { "mcintosh",                    "alpha", "McIntosh Index",                                        "mcintoshd" },
  { "mcintosh_evenness",           "alpha", "McIntosh's Evenness",                                   "mcintoshe" },
  { "mntd",                        "alpha", "Mean Nearest Taxon Distance (MNTD)",                    "mnnd" },
  { "mpd",                         "alpha", "Mean Pairwise Distance (MPD)",                          NULL },
  { "menhinick",                   "alpha", "Menhinick's Richness Index",                            NULL },
  { "minkowski",                   "beta",  "Minkowski Distance",                                    NULL },
  { "morisita",                    "beta",  "Morisita Dissimilarity",                                NULL },
  { "motyka",                      "beta",  "Motyka Dissimilarity",                                  NULL },
  { "mountford",                   "beta",  "Mountford Dissimilarity",                               NULL },
  { "normalized_unifrac",          "beta",  "Normalized Weighted UniFrac",                           "nunifrac" },
  { "observed",                    "alpha", "Observed Features",                                     "otus asvs sobs observedfeatures richness speciesrichness" },
  { "ochiai",                      "beta",  "Otsuka-Ochiai Dissimilarity",                           NULL },
  { "philr_distance",              "beta",  "PhILR Distance",                                        "philr phylogeneticilr" },
  { "shannon_phylo",               "alpha", "Phylogenetic Entropy (Allen)",                          "phyloentropy allenh allen" },
  { "hill_phylo",                  "alpha", "Phylogenetic Hill Number",                              "qpd" },
  { "pielou",                      "alpha", "Pielou's Evenness",                                     "pieloue pielouj pielousevenness" },
  { "psym_chisq",                  "beta",  "Probabilistic Symmetric Chi-Squared Distance",          NULL },
  { "raup_crick",                  "beta",  "Raup-Crick Dissimilarity",                              "raup raupcrick" },
  { "robust_aitchison",            "beta",  "Robust Aitchison Distance",                             "raitchison rclrdistance" },
  { "renyi",                       "alpha", "Renyi Entropy",                                         NULL },
  { "soergel_gradient",            "beta",  "Ruzicka Abundance Gradient",                            "ruzickagradient ruzgra" },
  { "soergel_balanced",            "beta",  "Ruzicka Balanced Variation",                            "ruzickabalanced ruzbal" },
  { "shannon",                     "alpha", "Shannon Diversity Index",                               "shannonwiener shannonweaver shannonentropy" },
  { "sorensen_turnover",           "beta",  "Simpson Dissimilarity (Sorensen Turnover)",             "simpsondissimilarity betasim" },
  { "dominance",                   "alpha", "Simpson's Dominance Index",                             "simpsond" },
  { "simpson_evenness",            "alpha", "Simpson's Evenness",                                    "simpsone" },
  { "soergel",                     "beta",  "Soergel Distance",                                      NULL },
  { "sorensen_nestedness",         "beta",  "Sorensen Nestedness",                                   "betasne" },
  { "squared_chisq",               "beta",  "Squared Chi-Squared Distance",                          NULL },
  { "squared_chord",               "beta",  "Squared Chord Distance",                                NULL },
  { "squared_euclidean",           "beta",  "Squared Euclidean Distance",                            NULL },
  { "squares",                     "alpha", "Squares Richness Estimator",                            NULL },
  { "strong",                      "alpha", "Strong's Dominance Index",                              NULL },
  { "topsoe",                      "beta",  "Topsoe Distance",                                       NULL },
  { "tsallis",                     "alpha", "Tsallis Entropy",                                       NULL },
  { "unweighted_unifrac",          "beta",  "Unweighted UniFrac",                                    "uunifrac unifrac" },
  { "variance_adjusted_unifrac",   "beta",  "Variance-Adjusted Weighted UniFrac",                    "vunifrac" },
  { "wave_hedges",                 "beta",  "Wave Hedges Distance",                                  NULL },
  { "weighted_unifrac",            "beta",  "Weighted UniFrac",                                      "wunifrac" },
};
#define N_METRICS ((int) (sizeof(METRICS) / sizeof(METRICS[0])))

const char *mi_metric_title (const char *id) {
  for (int k = 0; id && k < N_METRICS; k++)
    if (strcmp(METRICS[k].id, id) == 0) return METRICS[k].name;
  return NULL;
}

const char *mi_metric_name (const char *id) {
  const char *name = mi_metric_title(id);
  if (name) return name;
  mi_error("Internal error: no metric \"%s\".", id); // # nocov
}

mi_node *mi_frame_metrics (void) {
  static const char *const COLUMN[] = { "id", "name", "div", "alt_ids" };
  mi_pool *pool = mi_result_pool();
  mi_node *res  = mi_node_new(pool, MI_T_LIST, 4);
  for (size_t c = 0; c < 4; c++) {
    mi_node *x = mi_node_new(pool, MI_T_STRING, (size_t) N_METRICS);
    for (int k = 0; k < N_METRICS; k++) {
      const mi_registry_t *m = &METRICS[k];
      x->v.s[k] = c == 0 ? m->id : c == 1 ? m->name : c == 2 ? m->div : m->alt_ids;
    }
    mi_node_set(pool, res, c, COLUMN[c], x);
  }
  return res;
}


//======================================================
// A metric by its name, id or alias, or by the start of
// one: match_metric().
//======================================================

// The letters of the first `n` bytes of `s`, in lower case: gsub('[^a-z]',
// '', tolower(s)). (Two letters beyond ASCII have an ASCII lower case, the
// Kelvin sign and the dotted capital I.)
const char *mi_letters (const char *s, size_t n) {
  char *out = (char *) mi_alloc(n + 1, 1);
  size_t m  = 0;
  for (size_t k = 0; k < n; k++) {
    char c = s[k];
    if      (c >= 'a' && c <= 'z') out[m++] = c;
    else if (c >= 'A' && c <= 'Z') out[m++] = (char) (c - 'A' + 'a');
    else if (strncmp(s + k, "\xe2\x84\xaa", 3) == 0) out[m++] = 'k';
    else if (strncmp(s + k, "\xc4\xb0", 2) == 0)     out[m++] = 'i';
  }
  out[m] = '\0';
  return out;
}

// Its letters and digits, the letters in lower case.
const char *mi_letters_digits (const char *s) {
  char *out = (char *) mi_alloc(strlen(s) + 1, 1), *to = out;
  for (; *s; s++) {
    char c = *s >= 'A' && *s <= 'Z' ? (char) (*s - 'A' + 'a') : *s;
    if ((c >= 'a' && c <= 'z') || (c >= '0' && c <= '9')) *to++ = c;
  }
  *to = '\0';
  return out;
}

// The names of metric `m`, as letters, each once: its name, id and aliases.
// Returns how many.
#define MAX_NAMES 16

static int names_of (const mi_registry_t *m, const char **out) {
  int n = 0;
  const char *s = m->alt_ids ? m->alt_ids : "";
  for (int k = 0; k < 2 || *s; k++) {
    size_t      len = k < 2 ? strlen(k ? m->id : m->name) : strcspn(s, " ");
    const char *x   = mi_letters(k == 0 ? m->name : k == 1 ? m->id : s, len);
    if (k >= 2) { s += len; s += strspn(s, " "); }
    int seen = 0;
    for (int j = 0; j < n; j++) if (strcmp(out[j], x) == 0) seen = 1;
    if (seen) continue;
    if (n == MAX_NAMES) mi_error("Internal error: \"%s\" has too many names.", m->id); // # nocov
    out[n++] = x;
  }
  return n;
}

int mi_is_name (const mi_registry_t *row, const char *needle) {
  const char *names[MAX_NAMES];
  int         n = names_of(row, names);
  for (int k = 0; k < n; k++) if (strcmp(names[k], needle) == 0) return 1;
  return 0;
}

int mi_is_metric_name (const char *needle) {
  for (int k = 0; k < N_METRICS; k++) if (mi_is_name(&METRICS[k], needle)) return 1;
  return 0;
}

static int cmp_text (const void *a, const void *b) {
  return strcmp(*(const char *const *) a, *(const char *const *) b);
}

int mi_match_name (const mi_registry_t *reg, int n_rows, const char *given, const char *div, const char **hits) {

  // A row's own name or id, with its digits: "Chao1", which by its letters is also
  // an alias of chao_jaccard.
  const char *whole = mi_letters_digits(given);
  int         n_own = 0;
  for (int k = 0; k < n_rows; k++)
    if (strcmp(reg[k].div, div) == 0 && (strcmp(mi_letters_digits(reg[k].id), whole) == 0 || strcmp(mi_letters_digits(reg[k].name), whole) == 0)) hits[n_own++] = reg[k].id;
  if (n_own == 1) return 1;

  const char  *needle = mi_letters(given, strlen(given));
  const char **names = (const char **) mi_alloc((size_t) n_rows * MAX_NAMES, sizeof(const char *));
  int         *n     = (int *) mi_alloc((size_t) n_rows, sizeof(int));
  int          n_hit = 0;

  for (int k = 0; k < n_rows; k++) {
    n[k] = names_of(&reg[k], names + k * MAX_NAMES);
    if (strcmp(reg[k].div, div) != 0) continue;
    for (int j = 0; j < n[k]; j++)
      if (strcmp(names[k * MAX_NAMES + j], needle) == 0) { hits[n_hit++] = reg[k].id; break; }
  }
  if (n_hit == 1) return 1;

  // make_haystack(): every name but one that begins another that is already
  // there, each metric's longest first.
  const char **hay = (const char **) mi_alloc((size_t) n_rows * MAX_NAMES, sizeof(const char *));
  int          m   = 0;
  n_hit = 0;
  for (int k = 0; k < n_rows; k++) {
    const char **own = names + k * MAX_NAMES;
    for (int a = 1; a < n[k]; a++)
      for (int b = a; b > 0 && strlen(own[b]) > strlen(own[b - 1]); b--) {
        const char *t = own[b]; own[b] = own[b - 1]; own[b - 1] = t;
      }
    int hit = 0;
    for (int j = 0; j < n[k]; j++) {
      int begins = 0;
      for (int h = 0; h < m && !begins; h++) begins = strncmp(hay[h], own[j], strlen(own[j])) == 0;
      if (begins) continue;
      hay[m++] = own[j];
      if (strncmp(own[j], needle, strlen(needle)) == 0) hit = 1;
    }
    if (hit && strcmp(reg[k].div, div) == 0) hits[n_hit++] = reg[k].id;
  }
  return n_hit;
}

// # nocov start: the command-line program's (src/cli/)
const char *mi_metric_match (const char *metric, const char *div) {
  for (int k = 0; k < N_METRICS; k++)
    if (strcmp(METRICS[k].id, metric) == 0 && strcmp(METRICS[k].div, div) == 0) return METRICS[k].id;
  const char **ids = (const char **) mi_alloc((size_t) N_METRICS, sizeof(const char *));
  return *mi_letters(metric, strlen(metric)) && mi_match_name(METRICS, N_METRICS, metric, div, ids) == 1 ? ids[0] : NULL;
}
// # nocov end

const char *mi_match_metric (const mi_node *x, const char *div) {
  mi_names_t of = { NULL, 0, 0 };
  for (int k = 0; k < N_METRICS; k++) if (strcmp(METRICS[k].div, div) == 0) mi_names_add(&of, METRICS[k].id);
  return mi_match_metric_of(x, &of);
}

const char *mi_match_metric_of (const mi_node *x, const mi_names_t *of) {

  // (R's own words, of an argument that is missing.)
  if (!x)                    mi_error("argument \"metric\" is missing, with no default");
  if (x->type != MI_T_STRING) mi_input_error("metric", NULL, "`metric` must be a character vector");
  if (x->n != 1)             mi_input_error("metric", NULL, "`metric` must be length 1");

  // (R's own words, of a comparison with NA.)
  const char *metric = x->v.s[0];
  if (!metric) mi_error("missing value where TRUE/FALSE needed");

  mi_registry_t *rows = (mi_registry_t *) mi_alloc((size_t) N_METRICS, sizeof(mi_registry_t));
  for (int k = 0; k < N_METRICS; k++) {
    rows[k]     = METRICS[k];
    rows[k].div = mi_names_find(of, METRICS[k].id) < 0 ? "" : "here";   // (The others' names count still: mi_match_name().)
    if (*rows[k].div && strcmp(rows[k].id, metric) == 0) return rows[k].id;
  }

  if (!*mi_letters(metric, strlen(metric))) mi_input_error("metric", NULL, "`metric` must contain alphabetic characters");

  const char **ids  = (const char **) mi_alloc((size_t) N_METRICS, sizeof(const char *));
  int          n    = mi_match_name(rows, N_METRICS, metric, "here", ids);
  const char  *list = "";
  if (n == 1) return ids[0];
  if (n > 1) {
    qsort(ids, (size_t) n, sizeof(const char *), cmp_text);
    for (int k = 0; k < n; k++) list = mi_text("%s%s%s", list, k ? ", " : "", ids[k]);
    mi_input_error("metric", NULL, "`metric = \"%s\"` matches multiple options: %s", metric, list);
  }

  // Every id, in lines of less than 72 characters (R's strwrap(), at its
  // default width).
  for (int k = 0; k < N_METRICS; k++) if (*rows[k].div) ids[n++] = rows[k].id;
  qsort(ids, (size_t) n, sizeof(const char *), cmp_text);
  size_t line = 0;
  for (int k = 0; k < n; k++) {
    const char *comma = k < n - 1 ? "," : "";
    size_t      len   = strlen(ids[k]) + strlen(comma);
    int         wrap  = k > 0 && line + 1 + len >= 72;
    list = mi_text("%s%s%s%s", list, k == 0 ? "" : wrap ? "\n" : " ", ids[k], comma);
    line = k == 0 || wrap ? len : line + 1 + len;
  }
  mi_input_error("metric", NULL, "`metric = \"%s\"` does not match any option: \n%s", metric, list);
}


//======================================================
// alpha_div() and beta_div(): the metric's function, with
// those of the wrapper's arguments that it takes. The
// result, its history included, is that function's.
//======================================================
static mi_node *run_metric (const mi_node *args, const char *fn, const char *div) {

  mi_frame_t f;
  mi_frame_begin(&f, fn, args);
  const char     *id    = mi_match_metric(mi_frame_value(&f, "metric"), div);
  const mi_arg_t *table = mi_fn_args(id);

  size_t n = 0;
  for (int a = 0; table[a].name; a++) n += mi_frame_value(&f, table[a].name) != NULL;
  mi_node *own = mi_node_new(NULL, MI_T_LIST, n);
  n = 0;
  for (int a = 0; table[a].name; a++) {
    const mi_node *x = mi_frame_value(&f, table[a].name);
    if (x) mi_node_set(NULL, own, n++, table[a].name, (mi_node *) x);
  }
  mi_node_set_attr(NULL, own, ".caller", mi_node_string(NULL, fn));
  return mi_call(id, own, NULL);
}

static mi_node *run_alpha_div (const mi_node *args) { return run_metric(args, "alpha_div", "alpha"); }
static mi_node *run_beta_div  (const mi_node *args) { return run_metric(args, "beta_div",  "beta"); }

static const mi_arg_t ARGS_ALPHA_DIV[] = {
  MI_ARG("counts"), MI_ARG("metric"), MI_ARG_STR("norm", "percent"), MI_ARG_INT("cutoff", 10), MI_ARG_INT("digits", 3),
  MI_ARG_NULL("tree"), MI_ARG_INT("margin", 1), MI_ARG_DBL("q", 2), MI_ARG_LGL("bias_corrected", 1), MI_ARG_CPUS,
  MI_ARG_NULL("taxa_dm"), MI_ARG_DBL("theta", 0.5), MI_ARGS_END };

static const mi_arg_t ARGS_BETA_DIV[] = {
  MI_ARG("counts"), MI_ARG("metric"), MI_ARG_INT("margin", 1), MI_ARG_STR("norm", "none"), MI_ARG_STR("pseudocount", "auto"),
  MI_ARG_DBL("power", 1.5), MI_ARG_DBL("alpha", 0.5), MI_ARG_NULL("tree"), MI_ARG_NULL("taxa_dm"), MI_ARG_NULL("pairs"),
  MI_ARG_NULL("clust"), MI_ARG_CPUS, MI_ARGS_END };

const mi_fn_t FNS_BY_METRIC[] = {
  { "alpha_div", run_alpha_div, ARGS_ALPHA_DIV },
  { "beta_div",  run_beta_div,  ARGS_BETA_DIV },
  { NULL, NULL, NULL }
};
