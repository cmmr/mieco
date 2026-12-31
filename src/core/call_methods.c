// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// methods_text(): what a result's history says, as a paragraph for a manuscript.
// Ported from mieco's own R code (MIT, the owner's), R/methods_text.r as it was on
// 2026-12-30, whose functions are named here.
//
// A new function that returns a result: give it a sentence in SENTENCES. A method
// of a wrapper has one by its registry's row. (tests/full/build/test-methods_text.r
// checks that every one has, and that its help page cites the references.)

#include "call.h"
#include "dist_tests.h"   // dt_choice()
#include "mi_schema.h"
#include "plot.h"         // pl_adjust_name()
#include "references.h"
#include "two_sample.h"
#include "version.h"


//======================================================
// The sentences: of each function its lead, its
// references (from those that its help page cites), and
// the arguments whose values the call always shows,
// given or not: the method's key settings. A NULL lead,
// and the references BY_ARGS, depend on the arguments:
// lead_by_args(), keys_by_args().
//======================================================
typedef struct { const char *fn, *lead, *keys, *show; } sentence_t;

static const char BY_ARGS[] = "by its arguments";

static const sentence_t SENTENCES[] = {

  // Transformations.
  { "rarefy", NULL,
    BY_ARGS, NULL },
  { "qmp_rarefy", "Counts were rarefied to an even sampling intensity and scaled to absolute abundances (quantitative microbiome profiling)",
    "vandeputte2017", NULL },
  { "qmp_scale", "Counts were scaled to the microbial load of each sample (quantitative microbiome profiling)",
    "vandeputte2017", NULL },
  { "alr", "Counts were transformed to additive log ratios",
    "aitchison1986", "pseudocount" },
  { "ilr", "Counts were transformed to isometric log ratios",
    "egozcue2003", "pseudocount" },
  { "philr", "Counts were transformed to phylogenetic isometric log ratios (PhILR)",
    "silverman2017 egozcue2016", "part_weights ilr_weights" },
  { "count_rollup", "The counts of the features in each group were summed",
    NULL, NULL },
  { "filter_features", NULL,
    NULL, NULL },
  { "log_ratio", "The log ratio of the summed abundances of two sets of features was computed for each sample",
    "morton2019 fedarko2020", "pseudocount" },
  { "balance", "The isometric log-ratio balance between two sets of features was computed for each sample",
    "egozcue2005", "pseudocount" },
  { "variation_array", "The variance of the log ratio of every pair of features was summarized in a variation array",
    "aitchison1986 pawlowskyglahn2011", NULL },
  { "zero_pattern", "The patterns of zeros among the samples were tabulated",
    "palareaalbaladejo2015", NULL },
  // Diversity and sampling.
  { "alpha_div_rarefied", "Alpha diversity was averaged over repeated rarefactions",
    "schloss2024", "metric times average" },
  { "beta_div_rarefied", "Dissimilarities between samples were averaged over repeated rarefactions",
    "schloss2024", "metric times average" },
  { "rarefaction_curve", "Rarefaction curves of alpha diversity against sequencing depth were drawn",
    "hurlbert1971 heck1975", "metric times" },
  { "hill_extrapolation", "Hill numbers were interpolated and extrapolated over sequencing depths, with bootstrap confidence intervals",
    "chao2014b hsieh2016", "q n_bootstraps" },
  { "hill_standardize", NULL,
    "chao2012 chao2014b hsieh2016", "q n_bootstraps" },
  { "species_accumulation", "Species accumulation curves were computed",
    BY_ARGS, "method" },
  { "species_pool", "The total richness of the species pool was estimated by nonparametric estimators",
    "colwell1994 chao1987 burnham1978", "small_sample" },
  { "species_pool_accumulation", "Estimates of the total richness of the species pool were accumulated over samples",
    "colwell1994 chao1987 burnham1978", "permutations" },
  { "beta_partition", "Dissimilarities between samples were partitioned into turnover and nestedness (or balanced variation and abundance gradient) components",
    "baselga2010 baselga2013", "index" },
  { "beta_partition_multi", "The multiple-site dissimilarity of the samples was partitioned into turnover and nestedness (or balanced variation and abundance gradient) components",
    "baselga2010 baselga2017", "index" },
  { "nodf", "Nestedness was measured by NODF",
    "almeidaneto2008", NULL },
  { "weighted_nodf", "Nestedness was measured by weighted NODF (WNODF)",
    "almeidaneto2011", NULL },
  { "nodf_test", "Nestedness was tested against null models",
    "ulrich2009 strona2014", "weighted null_model n_draws" },
  { "core_features", "Core features were identified by their prevalence at or above a detection limit",
    "shade2012 neu2021", "detection prevalence" },
  { "core_abundance", "The total relative abundance of the core features (those at or above a detection limit in a given number or share of samples) was computed for each sample",
    "shade2012 neu2021", "detection prevalence" },
  { "shared_features", "The features shared between groups of samples were counted",
    "lex2014 conway2017", "detection prevalence" },
  { "abundance_classes", NULL,
    "dai2016 chen2019", "abundant rare" },
  { "core_occupancy", NULL,
    "shade2019 stopnisek2021", "rule increase max_rank" },
  { "niche_breadth", "The niche breadth of each feature was measured",
    BY_ARGS, "index" },
  { "niche_breadth_test", "Features were classed as generalists or specialists by comparing their niche breadth with null tables of fixed margins",
    "levins1968 pandit2009 logares2013", "index null_model n_draws" },
  { "neutral_model", "Sloan's neutral community model was fitted to the occurrence frequencies of the features",
    "sloan2006 burns2016", NULL },
  { "valencia", "Vaginal community state types were assigned with VALENCIA",
    "france2020 yue2005", NULL },
  // Phylogenetic structure and community assembly.
  { "mpd_ses", "Phylogenetic structure was tested by the standardized effect size of the mean pairwise distance (net relatedness index)",
    "webb2002 kembel2009", "null_model n_draws" },
  { "mntd_ses", "Phylogenetic structure was tested by the standardized effect size of the mean nearest taxon distance (nearest taxon index)",
    "webb2002 kembel2009", "null_model n_draws" },
  { "beta_nti", "Phylogenetic turnover between samples was measured by the beta nearest taxon index (betaNTI)",
    "stegen2012 stegen2013", "weighted n_draws" },
  { "raup_crick_bray", "Raup-Crick dissimilarities on Bray-Curtis were computed from null communities",
    "chase2011 stegen2013", "n_draws" },
  { "raup_crick_null", "The Bray-Curtis dissimilarities of null communities were drawn for the Raup-Crick dissimilarity",
    "chase2011 stegen2013", "n_draws" },
  { "assembly_processes", "The community assembly process behind each pair of samples was estimated by quantitative process estimation (QPEN)",
    "stegen2013 stegen2015", "nti_threshold rc_threshold" },
  { "stochasticity_ratio", NULL,
    "ning2019 liang2020", "metric null_model abundance_weighted n_draws" },
  { "icamp", "The relative importance of selection, dispersal and drift in the turnover between samples was estimated by phylogenetic bin-based null model analysis (iCAMP), with betaMPD against taxa shuffled within each bin and Bray-Curtis against null communities",
    "ning2020 stegen2015", "max_distance min_bin_size index n_draws" },
  // Associations and networks.
  { "assoc_network", "An association network of the features was built and its centralities, hubs and clusters analysed",
    "peschel2021 clauset2004 guimera2005", "threshold alpha clusters hubs" },
  { "assoc_pairs", "The pairs of features with the strongest associations were listed",
    NULL, "threshold alpha" },
  { "assoc_network_compare", "The association networks of two groups were compared",
    "peschel2021", "permutations" },
  { "assoc_network_diff", "Differential associations between two groups were tested by Fisher's z test",
    NULL, "alpha p_adjust" },
  { "assoc_network_robustness", "The robustness of the association network to the removal of features was measured",
    "montesinosnavarro2017 yuan2021", "removal n_draws" },
  { "assoc_network_vulnerability", "The vulnerability of the association network was measured by the loss of global efficiency when each feature is removed",
    "latora2001 yuan2021", NULL },
  { "assoc_rmt", "The cutoff of the association network was chosen by random matrix theory, as the first at which the nearest-neighbour spacings of the eigenvalues of the thresholded matrix followed the Poisson distribution (chi-square test)",
    "luo2007 deng2012", "unfold alpha" },
  { "assoc_network_random", NULL,
    BY_ARGS, "n_random model" },
  { "assoc_cohesion", "Positive and negative cohesion were computed for each sample",
    "herren2017", "null_model n_draws" },
  { "cross_assoc", "Features were correlated with the variables of a second table",
    BY_ARGS, "method p_adjust" },
  { "halla", "Blocks of associated features between the two tables were found by hierarchical all-against-all association testing (HAllA): every pair of features was correlated, each table's features were clustered hierarchically, and the two trees were descended together to the blocks in which the share of significant pairs reached 1 - FNR",
    "ghazi2022 benjamini1995", "method alpha fnr linkage max_freq" },
  // Ordination, regression and tests on distances.
  { "envfit", "Variables were fitted onto the ordination, with permutation tests",
    "dargie1984", NULL },
  { "ord_surface", "Smooth surfaces of variables over the ordination were fitted with generalized additive models (thin plate regression splines)",
    "wood2003 wood2011", "family method" },
  { "ord_biplot", "The features of a table were fitted onto the axes of the ordination by least squares, for the arrows of a biplot",
    "legendre1998 dargie1984", NULL },
  { "ctf", "The subjects were ordinated by compositional tensor factorization (CTF) of their samples, arranged by subject, feature and state, with zeros and missing samples treated as missing values",
    "martino2021 martino2019a", "n_axes max_iters" },
  { "rpca_joint", NULL,
    "cordazzovargas2026 martino2019a", "n_axes max_iters" },
  { "procrustes", "One ordination was rotated onto the other by Procrustes analysis",
    "gower1975 peresneto2001", "symmetric" },
  { "procrustes_test", "The agreement of two ordinations was tested by a Procrustes randomization test (PROTEST)",
    "jackson1995 peresneto2001", NULL },
  { "coinertia", NULL,
    "doledec1994 dray2003 robert1976", "x_method y_method" },
  { "bioenv", "The subset of environmental variables that best matches the community dissimilarities was found by BIOENV",
    "clarke1993b", "method metric" },
  { "forward_select", "Explanatory variables were selected by forward selection with a double stopping criterion",
    "blanchet2008", "alpha" },
  { "backward_select", "Model terms were selected by backward elimination, the random term first, by a likelihood ratio test, then the fixed terms",
    "kuznetsova2017", "criterion alpha alpha_random" },
  { "varpart", "Variation was partitioned among sets of explanatory variables",
    "borcard1992 peresneto2006", NULL },
  { "varpart_hierarchical", "The explained variation was partitioned hierarchically among sets of explanatory variables",
    "chevan1991 lai2022", NULL },
  { "vif", "Collinearity among the explanatory variables was assessed by variance inflation factors",
    "gross2003 borcard2018", NULL },
  { "mantel_correlogram", "Community similarity against distance was described by a Mantel correlogram",
    "oden1986 legendre2012_s13_1", "method p_adjust" },
  { "phylo_signal", "Phylogenetic signal in the taxa's niche preferences was tested by a Mantel correlogram of the differences between their abundance-weighted environmental optima against classes of phylogenetic distance",
    "stegen2012 stegen2013 legendre2012_s13_1", "n_classes method p_adjust" },
  { "mantel_regression", "Dissimilarities were regressed on several distance matrices by multiple regression on distance matrices (MRM)",
    "legendre1994 lichstein2007", "method" },
  { "distance_decay", NULL,
    BY_ARGS, "model permutations" },
  { "moran_i", "Spatial autocorrelation was tested by Moran's I",
    "moran1950 cliff1981", "style alternative" },
  { "dbmem", "Spatial predictors were made by distance-based Moran's eigenvector maps (dbMEM)",
    "borcard2002 dray2006", NULL },
  { "geo_dist", NULL,
    BY_ARGS, "method" },
  { "principal_response_curves", "Treatment effects over time were summarized by principal response curves (PRC)",
    "brink1999", "scaling" },
  { "simper", "The contribution of each feature to the Bray-Curtis dissimilarity between groups was measured by similarity percentages (SIMPER)",
    "clarke1993a", "p_adjust" },
  { "titan", "Change points of each feature, and of the community, along the gradient were found by threshold indicator taxa analysis (TITAN), with bootstrap purity and reliability",
    "baker2010 baker2013", "permutations n_bootstraps" },
  // Presentation.
  { "pairwise_letters", "Pairwise comparisons were summarized by compact letter displays (groups that share a letter do not differ), built by Piepho's insert-absorb algorithm",
    "piepho2004", "alpha sweep" },
  // Power.
  { "alpha_power", "The power of tests of alpha diversity was estimated",
    "cohen1988 rahman2023", "test alpha" },
  { "composition_power", "The power to detect differences in mean composition was estimated by simulating Dirichlet-multinomial counts",
    "larosa2012", "alpha n_draws" },
  { "permanova_power", "The power of PERMANOVA was estimated by subsampling the pilot distances",
    "kelly2015", "alpha n_draws" },
  // Differential abundance, beyond the tests themselves.
  { "ancombc_global", "Global tests across the levels of a variable were run on the ANCOM-BC fit",
    "lin2024", NULL },
  { "ancombc_pairwise", "Pairwise comparisons of the levels of a variable were run on the ANCOM-BC fit, with mixed directional false discovery rate control",
    "lin2024 guo2010", NULL },
  { "ancombc_dunnett", "Each level of a variable was compared with the reference level by Dunnett-type tests on the ANCOM-BC fit, with mixed directional false discovery rate control",
    "lin2024 guo2010", "n_bootstraps" },
  { "ancombc_trend", "Trend tests across the ordered levels of a variable were run on the ANCOM-BC fit",
    "lin2024", "n_bootstraps" },
  { "da_sensitivity", "The sensitivity of the differential abundance calls to settings without a right value (the pseudocount, the treatment of zeros, the normalization or the assumed variation in total load) was assessed by rerunning the test",
    "nixon2025 mcgovern2023", "test" },
  { "decontam", "Contaminant features were identified with decontam",
    "davis2018", "method threshold" },
  { "decontam_not", "Non-contaminant features were identified with decontam's prevalence method",
    "davis2018", "threshold" },
  { "sourcetracker", "The sources of each sink community were estimated with SourceTracker",
    "knights2011", "depth sink_depth n_restarts" },
  { "feast", "The sources of each sink community were estimated with FEAST",
    "shenhav2019", "environments depth" },
  { "conqur_tune", "The reference batch and fitting strategy of ConQuR were chosen by tuning",
    "ling2022", NULL },
  // Community types.
  { "dmm", "Samples were clustered into community types by Dirichlet-multinomial mixtures",
    "holmes2012", "criterion" },
  { "enterotype", "Samples were clustered into enterotypes by partitioning around medoids of Jensen-Shannon distances",
    "arumugam2011 calinski1974", "ch" },
  // Prediction.
  { "random_forest", "A random forest was trained, with cross-validation",
    "breiman2001 pedregosa2011", "n_trees n_folds" },
  { "coda_lasso", "Features were selected by a log-contrast elastic net with coefficients summing to zero",
    "lin2014 altenbuchinger2017", "l1_ratio select" },
  { "coda_lasso_pairwise", "Features were selected by an elastic net on pairwise log ratios",
    "calle2023 susin2020", "l1_ratio select" },
  { "elastic_net", "Features were selected by a penalized (lasso or elastic-net) regression on the normalized features, with cross-validation",
    "zou2005 friedman2010", "norm l1_ratio select" },
  { "splsda_tune", "The numbers of features and components of sPLS-DA were chosen by repeated cross-validation",
    "rohart2017", "n_folds n_repeats" },
  { "diablo", NULL,
    "singh2019 tenenhaus2014", "design" },
  { "diablo_tune", "The numbers of features and components of DIABLO were chosen by repeated cross-validation",
    "singh2019 rohart2017", "n_folds n_repeats" },
  // Longitudinal.
  { "first_differences", "Changes within subjects between time points were computed as first differences",
    "bokulich2018a", "baseline" },
  { "first_distances", "Distances within subjects between time points were computed as first distances",
    "bokulich2018a", "baseline" },
  { "dysbiosis_score", NULL,
    "lloydprice2019", "quantile average" },
  { "volatility", "The volatility of a variable over time was summarized, with bootstrap confidence intervals",
    "bokulich2018a", "n_bootstraps" },
  { "feature_volatility", "The features that change most predictably over time were ranked by a random-forest regression on time",
    "bokulich2018a breiman2001", "n_features n_trees" },
  { "nmit", "Subjects were compared by the nonparametric microbial interdependence test (NMIT)",
    "zhang2017", "method matrix_norm" },
  // The order that was tested (alpha_clme()).
  // A test's own permutations (varpart_hierarchical()), when it ran one.
  // A list (varpart()'s sets): list(env = c('ph', 'temp'), space = ~ x + y).

  { NULL, NULL, NULL, NULL }
};

// The leads of the wrappers' methods, "<lead> <method's name>", and each wrapper's
// registry, in the order in which a function's is looked for.
static const char *const WRAPPER_LEADS[][3] = {
  { "alpha_div",     "metrics:alpha",     "Alpha diversity was measured by" },
  { "beta_div",      "metrics:beta",      "Dissimilarities between samples were measured by" },
  { "normalize",     "norms",             "Counts were transformed by" },
  { "replace_zeros", "zero_replacements", "Zeros were replaced by" },
  { "batch_correct", "batch_corrections", "Batch effects were removed by" },
  { "feature_assoc", "feature_assocs",    "Associations between features were measured by" },
  { "dist_ord",      "dist_ords",         "Samples were ordinated by" },
  { "count_ord",     "count_ords",        "Samples were ordinated by" },
  { "dist_test",     "dist_tests",        "Dissimilarities were tested by" },
  { "alpha_test",    "alpha_tests",       "Alpha diversity was tested by" },
  { "da_test",       "da_tests",          "Differential abundance of the features was tested by" }
};
#define N_WRAPPERS 11


//======================================================
// Steps of a history.
//======================================================

// Backticks that a user wrote (in the name of a column) are "\002" until the paragraph
// is whole, for methods_text() reads the others as code.
static const char *kept_ticks (const char *s) {
  char *out = (char *) mi_alloc(strlen(s) + 1, 1);
  strcpy(out, s);
  for (char *c = out; *c; c++) if (*c == '`') *c = '\002';
  return out;
}

static const mi_node *of (const mi_node *list, const char *name) {
  const mi_node *x = list && list->type == MI_T_LIST ? mi_node_get(list, name) : NULL;
  return x && x->type != MI_T_NULL ? x : NULL;
}

static const char *text_in (const mi_node *list, const char *name) {
  const mi_node *x = of(list, name);
  return x && x->type == MI_T_STRING && x->n == 1 ? x->v.s[0] : NULL;
}

static int is_word (const mi_node *list, const char *name, const char *word) {
  const char *s = text_in(list, name);
  return s && strcmp(s, word) == 0;
}

static int has (const mi_node *words, const char *word) {
  for (size_t k = 0; words && words->type == MI_T_STRING && k < words->n; k++) if (words->v.s[k] && strcmp(words->v.s[k], word) == 0) return 1;
  return 0;
}

static int is_false (const mi_node *list, const char *name) {
  const mi_node *x = of(list, name);
  return x && x->type == MI_T_LOGICAL && x->n == 1 && x->v.i[0] == 0;
}

static int is_true (const mi_node *list, const char *name) {
  const mi_node *x = of(list, name);
  return x && x->type == MI_T_LOGICAL && x->n == 1 && x->v.i[0] == 1;
}

// methods_given(): whether the argument was given a value that isn't NULL, small (in
// `args`) or not (named in `omitted`: a vector of groups).
static int given (const mi_node *step, const char *name) {
  const mi_node *args = of(step, "args");
  if (of(args, name)) return 1;
  return has(of(step, "omitted"), name) && !(args && mi_node_get(args, name));
}

// methods_list(): "a", "a and b", "a, b and c"
static const char *listed (const char *const *x, int n) {
  const char *out = n ? x[0] : "";
  for (int k = 1; k < n; k++) out = mi_text("%s%s%s", out, k == n - 1 ? " and " : ", ", x[k]);
  return out;
}

// methods_names(): names that a user chose, quoted, for they can hold commas and full stops.
static const char *quoted (const char *s) { return mi_text("\"%s\"", kept_ticks(s ? s : "NA")); }

static const char *quoted_all (const char *const *x, int n) {
  const char **q = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
  for (int k = 0; k < n; k++) q[k] = quoted(x[k]);
  return listed(q, n);
}

static const char *quoted_node (const mi_node *x) {
  return x && x->type == MI_T_STRING ? quoted_all(x->v.s, (int) x->n) : "";
}

// methods_tables(): "The tables "taxa" and "metabolites" were"
static const char *tables_were (const mi_node *step, const char *what) {
  const mi_node *t = of(step, "tables");
  return t && t->type == MI_T_STRING && t->n > 1 ? mi_text("The %s %s were", what, quoted_node(t)) : mi_text("The %s were", what);
}

// Whether the text argument `name` is the start of `word`, and of no other of `words`.
static int starts_as (const mi_node *args, const char *name, const char *word, const char *words) {
  const char *s = text_in(args, name), *w;
  int         k = 0;
  if (!s || !*s || strncmp(word, s, strlen(s)) != 0) return 0;
  for (int j = 0; (w = mi_word(words, j)) != NULL; j++) k += strncmp(w, s, strlen(s)) == 0;
  return k == 1 || strcmp(s, word) == 0;
}

static const char *lead_by_args (const char *fn, const mi_node *step) {
  const mi_node *a = of(step, "args");
#define IS(name) (strcmp(fn, name) == 0)
  if (IS("rarefy")) return of(a, "coverage") ? "Counts were rarefied to an even sample coverage" : "Counts were rarefied to an even sampling depth";
  if (IS("filter_features")) {
    double total;
    return of(a, "total") && mi_one_number(of(a, "total"), &total) && total > 0 ? "Features were kept by their abundance, prevalence and total abundance"
           : "Features were kept by their abundance and prevalence";
  }
  if (IS("hill_standardize")) return mi_text("Hill numbers were standardized to a common %s by interpolation and extrapolation, with bootstrap confidence intervals",
                                             of(a, "depth") && !of(a, "coverage") ? "sequencing depth" : "sample coverage");
  if (IS("abundance_classes")) return is_word(a, "rule", "mean") ? "Features were classed as abundant, moderate or rare by their mean relative abundance"
                                      : "Features were classed as always or conditionally abundant or rare by their relative abundance in each sample";
  if (IS("core_occupancy")) {
    const char *rule = text_in(a, "rule");
    char       *low  = (char *) mi_alloc(rule ? strlen(rule) + 1 : 1, 1);
    size_t      n    = 0;
    for (; rule && rule[n]; n++) low[n] = rule[n] >= 'A' && rule[n] <= 'Z' ? (char) (rule[n] + 32) : rule[n];
    low[n] = '\0';
    return mi_text("Core features were prioritized by %s and selected by their contribution to the Bray-Curtis dissimilarity between samples (%s)",
                   given(step, "groups") ? "their occupancy within and across groups" : "their occupancy",
                   n && strncmp("elbow", low, n) == 0 ? "the elbow of the curve" : "the last increase of the dissimilarity");
  }
  if (IS("stochasticity_ratio")) return mi_text("The stochasticity of community assembly was estimated by the normalized and modified stochasticity ratios (NST, MST) against null communities%s",
                                                is_false(a, "compare") ? "" : ", with bootstrap comparisons of the groups");
  if (IS("assoc_network_random")) return mi_text("The properties of the association network were compared with those of random networks with the same numbers of nodes and edges%s",
                                                 is_word(a, "model", "gnm") ? " (Erdos-Renyi)" : ", rewired with every node's degree kept");
  if (IS("rpca_joint")) return mi_text("%s ordinated together by joint robust Aitchison PCA (Joint-RPCA), with the cross-validated reconstruction error of held-out test samples",
                                       tables_were(step, "tables"));
  if (IS("coinertia")) {
    double n;
    return mi_text("The structure shared by the two tables was analysed by co-inertia analysis%s",
                   of(a, "permutations") && mi_one_number(of(a, "permutations"), &n) && n == 0 ? "" : ", with a permutation test of the RV coefficient");
  }
  if (IS("distance_decay")) return mi_text("The distance decay of community similarity was fitted, with permutation tests of its slope%s",
                                           given(step, "groups") && !is_false(a, "compare") ? " and comparisons of the groups' slopes by a site-block bootstrap (Z_dep)" : "");
  if (IS("geo_dist")) return starts_as(a, "method", "geodesic", "haversine geodesic") ? "Geographic distances between sites were computed along geodesics of the WGS84 ellipsoid"
                             : "Great-circle distances between sites were computed by the haversine formula";
  if (IS("diablo")) return mi_text("%s integrated by DIABLO (multi-block sPLS-DA)", tables_were(step, "data blocks"));
  if (IS("dysbiosis_score")) return mi_text("Each sample's dysbiosis score, its %s dissimilarity to the control samples, was computed, and samples scoring above a quantile of the controls' scores were called dysbiotic",
                                            is_word(a, "average", "mean") ? "mean" : "median");
  mi_error("Internal error: methods_text() has no sentence of %s().", fn); // # nocov
}

static const char *keys_by_args (const char *fn, const mi_node *step) {
  const mi_node *a = of(step, "args");
  const char    *s;
  if (IS("rarefy")) return of(a, "coverage") ? "chao2012 chao2014b" : "";
  if (IS("species_accumulation")) {
    static const char *const BY[][2] = { { "exact", "chiarucci2008" }, { "random", "gotelli2001b" }, { "coleman", "coleman1982" }, { "rarefaction", "hurlbert1971" } };
    s = of(a, "method") ? text_in(a, "method") : "exact";
    for (int k = 0; s && k < 4; k++) if (strcmp(BY[k][0], s) == 0) return BY[k][1];
    return "";
  }
  if (IS("niche_breadth")) {   // (Of one index, or of several.)
    const mi_node *x = of(a, "index");
    int            n = x && x->type == MI_T_STRING ? (int) x->n : 0, h = has(x, "hurlbert"), g = has(x, "feinsinger");
    return mi_text("%s%s%s", !n || n > h + g ? "levins1968 " : "", h ? "hurlbert1978 " : "", g ? "feinsinger1981 " : "");
  }
  if (IS("assoc_network_random")) return is_word(a, "model", "gnm") ? "erdos1959 humphries2008" : "maslov2002 humphries2008";
  if (IS("cross_assoc")) return is_word(a, "method", "kendall") ? "kendall1970" : is_word(a, "method", "pearson") ? "" : "spearman1904";
  if (IS("distance_decay")) return given(step, "groups") && !is_false(a, "compare") ? "nekola1999 martindevasa2022 martinezsantalla2022" : "nekola1999";
  if (IS("geo_dist")) return starts_as(a, "method", "geodesic", "haversine geodesic") ? "karney2013" : "sinnott1984";
  mi_error("Internal error: methods_text() has no references of %s().", fn); // # nocov
#undef IS
}

static const sentence_t *sentence_of (const char *fn) {
  for (const sentence_t *s = SENTENCES; s->fn; s++) if (strcmp(s->fn, fn) == 0) return s;
  return NULL;
}


//======================================================
// The functions' arguments: the core's table of them,
// or, of one that only R runs, the schema's.
//======================================================
typedef struct { mi_schema_t *schema; } ctx_t;

// The place of argument `name` of `fn`, or -1; and *dflt its default, or NULL for
// none, or none that is a value.
static int argument (const ctx_t *c, const char *fn, const char *name, const mi_node **dflt) {
  const mi_arg_t *a = mi_fn_args(fn);
  if (dflt) *dflt = NULL;
  if (a) {
    for (int k = 0; a[k].name; k++) {
      if (strcmp(a[k].name, name) != 0) continue;
      if (dflt && a[k].def != MI_DEF_OF && a[k].def != MI_DEF_OF_FIRST && a[k].def != MI_DEF_LIST && a[k].def != MI_DEF_NULL) *dflt = mi_arg_default(&a[k]);
      return k;
    }
    return -1;
  }
  const mi_node *entry = mi_schema_entry(c->schema, fn), *args = of(entry, "params");
  for (size_t k = 0; args && k < args->n; k++) if (is_word(args->v.list[k], "name", name)) {
    if (dflt) *dflt = of(args->v.list[k], "default");
    return (int) k;
  }
  return -1;
}

// methods_value(): a value as code. A string that holds a formula is bare.
static const char *value_code (const mi_node *x) {
  if (!x || x->type == MI_T_NULL) return "NULL";
  const mi_node *names = mi_node_attr(x, "names");
  mi_text_t      t     = { NULL, 0, 0 };
  int            many  = x->type == MI_T_LIST || x->n != 1 || names != NULL;
  if (x->type != MI_T_LIST && !many && x->type >= MI_T_STRING && x->v.s[0] && strchr(x->v.s[0], '~')) return x->v.s[0];
  if (many) mi_text_adds(&t, x->type == MI_T_LIST ? "list(" : "c(");
  for (size_t k = 0; k < x->n; k++) {
    if (k) mi_text_adds(&t, ", ");
    const char *nm = names ? names->v.s[k] ? names->v.s[k] : "NA" : NULL;
    if (nm) mi_text_adds(&t, mi_text("%s = ", x->type == MI_T_LIST ? mi_name_code(nm) : nm));
    switch (x->type) {
      case MI_T_LIST: {
        // (Without its names, which are of its own values.)
        const mi_node *v = x->v.list[k];
        mi_text_adds(&t, value_code(v->type == MI_T_NULL ? v : mi_node_wrap(NULL, v->type, v->v.any, v->n)));
        break;
      }
      case MI_T_LOGICAL: mi_text_adds(&t, x->v.i[k] == MI_NA_INT ? "NA" : x->v.i[k] ? "TRUE" : "FALSE"); break;
      case MI_T_INTEGER: mi_text_adds(&t, x->v.i[k] == MI_NA_INT ? "NA" : mi_text("%d", x->v.i[k])); break;
      case MI_T_DOUBLE:  mi_text_adds(&t, mi_format(x->v.d[k])); break;
      default:           mi_text_adds(&t, x->v.s[k] ? mi_text("'%s'", x->v.s[k]) : "NA");
    }
  }
  if (many) mi_text_adds(&t, ")");
  return mi_text_end(&t);
}

// The call as code: with those of `show` that were not given at their defaults
// (methods_shown()), and then in the function's order. `margin` says how the input is
// laid out, not how the method was run: it isn't there.
static const char *call_code (const ctx_t *c, const char *fn, const mi_node *step, const char *show) {
  const mi_node  *args  = of(step, "args"), *names = args ? mi_node_attr(args, "names") : NULL;
  size_t          cap   = names ? args->n : 0, n = 0;
  int             most  = 0;
  while (show && mi_word(show, most)) most++;
  const char    **name  = (const char **)    mi_alloc(cap + (size_t) most + 1, sizeof(char *));
  const mi_node **value = (const mi_node **) mi_alloc(cap + (size_t) most + 1, sizeof(mi_node *));
  for (size_t k = 0; k < cap; k++) {
    const char *nm = names->v.s[k] ? names->v.s[k] : "NA";
    if (strcmp(nm, "margin") == 0) continue;
    name[n]    = nm;
    value[n++] = args->v.list[k];
  }
  int known = mi_fn_args(fn) || mi_schema_fn(fn);
  for (int k = 0; known && k < most; k++) {
    const char    *nm = mi_word(show, k);
    const mi_node *dflt;
    if ((args && mi_node_get(args, nm)) || argument(c, fn, nm, &dflt) < 0 || !dflt) continue;
    if (dflt->type == MI_T_STRING && dflt->n > 1) dflt = mi_string(dflt->v.s[0]);
    name[n]    = nm;
    value[n++] = dflt;
  }
  int *used = (int *) mi_alloc(n + 1, sizeof(int));
  memset(used, 0, (n + 1) * sizeof(int));
  mi_text_t t = { NULL, 0, 0 };
  mi_text_adds(&t, mi_text("%s(", fn));
  for (size_t j = 0; j < n; j++) {
    // (Those that it doesn't have come last.)
    size_t next = n;
    int    best = 0;
    for (size_t k = 0; k < n; k++) {
      if (used[k]) continue;
      int at = known && most ? argument(c, fn, name[k], NULL) : 0;
      if (at < 0) at = 1000;
      if (next == n || at < best) { next = k; best = at; }
    }
    used[next] = 1;
    mi_text_adds(&t, mi_text("%s%s = %s", j ? ", " : "", name[next], value_code(value[next])));
  }
  mi_text_adds(&t, ")");
  return mi_text_end(&t);
}

// methods_permutations(): how many, given or by default; NULL when there are none.
static const char *permutations (const ctx_t *c, const char *fn, const mi_node *step) {
  static const char *const NAMES[] = { "test_permutations", "permutations" };
  const mi_node *args = of(step, "args");
  for (int k = 0; k < 2; k++) {
    const mi_node *x;
    double         n;
    if (argument(c, fn, NAMES[k], &x) < 0) continue;
    // varpart() and varpart_hierarchical() permute for CCA only.
    if (k && argument(c, fn, "chisquare", NULL) >= 0 && !is_true(args, "chisquare")) return NULL;
    if (k && is_false(args, "adjusted")) return NULL;
    if (args && mi_node_get(args, NAMES[k])) x = of(args, NAMES[k]);
    if (!x || !mi_one_number(x, &n) || mi_isnan(n) || n < 1) continue;
    return mi_isfinite(n) && n == floor(n) ? mi_text("%.0f", n) : mi_format(n);
  }
  return NULL;
}

// methods_plots(): what was permuted, when it is not samples: with `plots` whole
// subjects, cages or ponds.
static const char *whole_plots (const mi_node *step) {
  const mi_node *args = of(step, "args");
  const char    *col  = text_in(args, "plots");
  if (!(args && mi_node_get(args, "plots")) && !has(of(step, "omitted"), "plots")) return "";
  if (col) return mi_text(" that exchanged whole plots, keeping together the samples with the same %s", quoted(col));
  return " that exchanged whole plots, keeping the samples of each together";
}

// methods_split(): the levels that the analysis was run in, and what the adjustment of
// the p-values spans; or, for one level's result, which level it is.
static const char *split_text (const mi_node *s) {
  const mi_node *one = of(s, "level");
  const char    *by = text_in(s, "by"), *adjust = text_in(s, "p_adjust"), *level = one && mi_is_atomic(one) && one->n ? mi_labels(one)[0] : NULL;
  double         n = 0, tested = 0;
  if (one) return mi_text(", in the samples %s%s", by ? mi_text("whose %s is ", quoted(by)) : "of the group ", quoted(level));
  if (of(s, "n_levels")) (void) mi_one_number(of(s, "n_levels"), &n);
  if (of(s, "n_tested")) (void) mi_one_number(of(s, "n_tested"), &tested);
  const char *some  = tested < n ? mi_text(" (%.0f %s)", tested, adjust ? "could be tested" : "of which could be analysed") : "";
  const char *spans = !adjust ? "" : strcmp(adjust, "none") == 0 ? ", with p-values not adjusted"
                      : mi_text(", with p-values adjusted by %s%s", pl_adjust_name(adjust), is_word(s, "adjust", "all") ? " over all the levels" : " within each level");
  return mi_text(", separately in each of %.0f level%s of %s%s%s", n, n != 1 ? "s" : "", by ? quoted(by) : "a grouping of the samples", some, spans);
}

// methods_lead(): a test of alpha_test() of the values of a function that are not a
// diversity (of the kind `alpha`, not a metric: dysbiosis_score()) names them by their
// results' title: "Dysbiosis Score was tested by".
static const char *method_lead (int wrapper, const char *prev) {
  if (strcmp(WRAPPER_LEADS[wrapper][0], "alpha_test") == 0 && prev && !mi_metric_title(prev) && !strstr(" alpha_div alpha_div_rarefied ", mi_text(" %s ", prev)))
    for (const mi_title_t *t = MI_TITLES; t->fn; t++) if (t->values && strcmp(t->fn, prev) == 0) return mi_text("%s was tested by", t->title);
  return WRAPPER_LEADS[wrapper][2];
}

// methods_variant(): a method's name as its arguments ran it: the two-sample tests with
// `subjects` are the paired tests, and with `strata` the stratified ones.
static const char *method_name (const char *fn, const mi_node *step, const char *name) {
  static const char *const TESTS[] = { "alpha_wilcoxon", "alpha_ttest", "da_wilcoxon", "da_ttest" };
  const mi_node *args = of(step, "args"), *more = of(step, "omitted");
  int            k    = 0, method = 0, mode = MI_UNPAIRED;
  while (k < 4 && strcmp(TESTS[k], fn) != 0) k++;
  if (k == 4) return name;
  if ((args && mi_node_get(args, "subjects")) || has(more, "subjects")) mode = MI_PAIRED;
  else if ((args && mi_node_get(args, "strata")) || has(more, "strata")) mode = MI_STRATA;
  for (int j = 1; j < 3; j++) if (is_word(args, "strata_method", MI_STRATA_METHODS[j])) method = j;
  const char *own = mi_two_sample_name(k % 2, mode, method);
  return own ? own : name;
}


//======================================================
// The steps in the order to describe them
// (methods_flatten()): before each step, those of its
// further inputs; each distinct step once.
//======================================================
typedef struct {
  const mi_node *step;
  const char    *fn;
  const char    *prev;     // The function of the step before it in its own history, or NULL;
  mi_names_t     tables;   // and the tables of a list that it prepared.
} said_t;

typedef struct { said_t *all; int n, cap; } steps_t;

static void add_steps (steps_t *s, const mi_node *history, const char *table) {
  const char *last = NULL;
  for (size_t h = 0; history && history->type == MI_T_LIST && h < history->n; h++) {
    const mi_node *step = history->v.list[h], *fn = of(step, "fn");
    if (!fn || fn->type != MI_T_STRING || !fn->n || !fn->v.s[0]) continue;
    const mi_node *inputs = of(step, "inputs"), *names = inputs ? mi_node_attr(inputs, "names") : NULL;
    for (size_t i = 0; inputs && inputs->type == MI_T_LIST && i < inputs->n; i++) {
      const char *nm = names ? names->v.s[i] : NULL;
      add_steps(s, inputs->v.list[i], nm && has(of(step, "tables"), nm) ? nm : table);
    }
    int k = 0;
    while (k < s->n && !mi_node_identical(s->all[k].step, step)) k++;
    if (k == s->n) {
      if (s->n == s->cap) {
        int     cap = s->cap ? 2 * s->cap : 16;
        said_t *all = (said_t *) mi_alloc((size_t) cap, sizeof(said_t));
        if (s->n) memcpy(all, s->all, (size_t) s->n * sizeof(said_t));
        s->all = all;
        s->cap = cap;
      }
      said_t one = { step, fn->v.s[0], last, { NULL, 0, 0 } };
      s->all[s->n++] = one;
    }
    if (table) mi_names_add(&s->all[k].tables, table);
    last = fn->v.s[0];
  }
}


//======================================================
// A step's sentence (methods_sentence()).
//======================================================

// The row of the method that a function is, and *wrapper its place; or NULL.
static const mi_node *method_row (const ctx_t *c, const char *fn, const mi_node *step, int *wrapper) {
  // (normalize() names its method in `norm`; no row says that nothing was done.)
  if (strcmp(fn, "normalize") == 0) {
    const mi_node *norm = of(of(step, "args"), "norm");
    const char    *word = norm && norm->type == MI_T_STRING && norm->n ? norm->v.s[0] : NULL, *id = word ? mi_schema_match("norms", word) : NULL;
    *wrapper = 2;
    return id && strcmp(id, "none") != 0 ? mi_schema_row(c->schema, "norms", id) : NULL;
  }
  for (*wrapper = 0; *wrapper < N_WRAPPERS; ++*wrapper) {
    if (*wrapper == 2) continue;
    const char    *from = WRAPPER_LEADS[*wrapper][1], *id = fn;
    if (*wrapper == 3) { if (strncmp(fn, "replace_zeros_", 14) != 0) continue; id = fn + 14; }
    const mi_node *row = mi_schema_row(c->schema, from, id);
    if (row) return row;
  }
  return NULL;
}

typedef struct { const char *lead, *call, *tail; const mi_reference_t **refs; int n_refs; } parts_t;

static parts_t sentence (const ctx_t *c, const said_t *s) {

  const mi_node    *step = s->step, *inputs = of(step, "inputs");
  const char       *fn = s->fn, *keys = "", *w;
  const sentence_t *own  = NULL;
  parts_t           out;
  int               wrapper, n = 0;
  const mi_node    *row = method_row(c, fn, step, &wrapper);
  memset(&out, 0, sizeof out);

  if (row) {
    out.lead = mi_text("%s %s", method_lead(wrapper, s->prev), method_name(fn, step, text_in(row, "name")));
    keys     = text_in(row, "citation");
  }
  else if ((own = sentence_of(fn)) != NULL) {
    out.lead = own->lead ? own->lead : lead_by_args(fn, step);
    keys     = own->keys == BY_ARGS ? keys_by_args(fn, step) : own->keys;
  }
  else {
    const char *title = mi_words_of(MI_HELP_TITLES, fn);
    out.lead = title ? mi_text("The step \"%s\" was run", title) : "A further step was run";
  }
  while (keys && mi_word(keys, n)) n++;
  out.refs = (const mi_reference_t **) mi_alloc((size_t) n + 1, sizeof(mi_reference_t *));
  for (int k = 0; keys && (w = mi_word(keys, k)) != NULL; k++) if ((out.refs[out.n_refs] = mi_reference(w)) != NULL) out.n_refs++;
  out.call = call_code(c, fn, step, own ? own->show : NULL);

  // A step that prepared tables of a list says which; the step that takes the list
  // doesn't repeat it.
  mi_text_t t = { NULL, 0, 0 };
  if (s->tables.n) mi_text_adds(&t, mi_text(", for the table%s %s", s->tables.n > 1 ? "s" : "", quoted_all(s->tables.s, s->tables.n)));
  const mi_node *names = inputs && inputs->type == MI_T_LIST ? mi_node_attr(inputs, "names") : NULL;
  int            from  = 0;
  for (size_t i = 0; names && i < inputs->n; i++) {
    const mi_node *h  = inputs->v.list[i];
    const char    *nm = names->v.s[i], *last = h->type == MI_T_LIST && h->n ? text_in(h->v.list[h->n - 1], "fn") : NULL;
    if (!last || !nm || has(of(step, "tables"), nm)) continue;
    mi_text_adds(&t, mi_text("%s%s from `%s()`", from++ ? " and " : ", with ", strncmp(nm, "..", 2) == 0 ? "an input" : mi_text("`%s`", nm), last));
  }

  // The order that was tested (alpha_clme()).
  const mi_node *levels = of(step, "levels");
  if (levels && levels->type == MI_T_LIST && levels->n)
    mi_text_adds(&t, mi_text(", with the levels of %s in the order %s", quoted_node(mi_node_attr(levels, "names")), quoted_node(levels->v.list[0])));

  const char *drawn = permutations(c, fn, step);
  if (drawn) mi_text_adds(&t, mi_text(", with %s permutations%s", drawn, whole_plots(step)));
  if (of(step, "split") && of(step, "split")->type == MI_T_LIST) mi_text_adds(&t, split_text(of(step, "split")));
  out.tail = mi_text_end(&t);
  return out;
}


//======================================================
// The paragraph.
//======================================================
static int by_key (const void *a, const void *b) {
  return strcmp((*(const mi_reference_t *const *) a)->key, (*(const mi_reference_t *const *) b)->key);
}

// The call as code. One with backticks of its own (a column whose name is not
// syntactic: ~ `Body Site`) is marked with double ones in markdown.
static const char *as_code (const char *call, int markdown) {
  if (!markdown) return kept_ticks(call);
  return strchr(call, '`') ? mi_text("`` %s ``", kept_ticks(call)) : mi_text("`%s`", call);
}

static mi_node *run_methods_text (const mi_node *args) {

  static const char *const KIND[] = { "methods_text", NULL };
  mi_frame_t f;
  ctx_t      c = { NULL };
  steps_t    s = { NULL, 0, 0 };
  mi_frame_begin(&f, "methods_text", args);
  const mi_node *x = mi_frame_value(&f, "x");
  if (!x) mi_error("argument \"x\" is missing, with no default");   // (R's own words.)

  int            markdown = dt_choice(&f, "format", "text markdown");
  const mi_node *history = of(mi_node_attr(x, ".mieco"), "history");
  if (!history || history->type != MI_T_LIST || !history->n)
    mi_input_error("x", NULL, "`x` has no history: it is not a mieco result, or it was changed outside mieco (see ?mieco).");
  c.schema = mi_schema_open(NULL);
  add_steps(&s, history, NULL);

  // Every reference once, as they come.
  parts_t *p     = (parts_t *) mi_alloc((size_t) s.n + 1, sizeof(parts_t));
  int      n_all = 0, n = 0;
  for (int k = 0; k < s.n; k++) { p[k] = sentence(&c, &s.all[k]); n_all += p[k].n_refs; }
  const mi_reference_t **refs  = (const mi_reference_t **) mi_alloc((size_t) n_all + 1, sizeof(mi_reference_t *));
  const char           **label = (const char **) mi_alloc((size_t) n_all + 1, sizeof(char *));
  for (int k = 0; k < s.n; k++) for (int j = 0; j < p[k].n_refs; j++) {
    int i = 0;
    while (i < n && refs[i] != p[k].refs[j]) i++;
    if (i == n) refs[n++] = p[k].refs[j];
  }
  qsort(refs, (size_t) n, sizeof(mi_reference_t *), by_key);

  // As the text cites them: two with the same label take their key's letter
  // (methods_cite()).
  const char **bare = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
  for (int k = 0; k < n; k++) bare[k] = label[k] = mi_reference_label(refs[k]);
  for (int k = 0; k < n; k++) {
    size_t len  = strlen(refs[k]->key);
    int    same = 0;
    for (int j = 0; j < n; j++) same |= j != k && strcmp(bare[j], bare[k]) == 0;
    char   last = refs[k]->key[len - 1], before = len > 1 ? refs[k]->key[len - 2] : ' ';
    if (same && last >= 'a' && last <= 'z' && before >= '0' && before <= '9') label[k] = mi_text("%s%c", bare[k], last);
  }

  mi_text_t t = { NULL, 0, 0 };
  for (int k = 0; k < s.n; k++) {
    // A lead that ends in a parenthesis, "... (SIMPER)", takes the call inside it:
    // "... (SIMPER; `simper()`; Clarke 1993)".
    size_t len    = strlen(p[k].lead);
    int    inside = len && p[k].lead[len - 1] == ')';
    for (size_t j = 0; j < len - (size_t) inside; j++) if (markdown || p[k].lead[j] != '`') mi_text_add(&t, p[k].lead + j, 1);
    mi_text_adds(&t, inside ? "; " : " (");
    mi_text_adds(&t, as_code(p[k].call, markdown));
    for (int j = 0; j < p[k].n_refs; j++) {
      int i = 0;
      while (refs[i] != p[k].refs[j]) i++;
      mi_text_adds(&t, mi_text("; %s", label[i]));
    }
    mi_text_adds(&t, ")");
    for (const char *q = p[k].tail; *q; q++) if (markdown || *q != '`') mi_text_add(&t, q, 1);
    mi_text_adds(&t, ". ");
  }
  // (Who ran it: `.software`, what the binding says of itself.)
  const mi_node *by = mi_node_attr(args, ".software");
  mi_text_adds(&t, mi_text("Analyses were run with %s.", by && by->type == MI_T_STRING && by->n == 1 && by->v.s[0] ? by->v.s[0] : "mieco (version " MIECO_VERSION ")"));
  char *text = (char *) mi_text_end(&t);
  for (char *q = text; *q; q++) if (*q == '\002') *q = '`';

  mi_pool *pool = mi_result_pool();
  mi_node *out  = mi_node_new(pool, MI_T_STRING, (size_t) n + 1), *names = mi_node_new(pool, MI_T_STRING, (size_t) n + 1);
  out->v.s[0]   = mi_pool_string(pool, text);
  names->v.s[0] = mi_pool_string(pool, "text");
  for (int k = 0; k < n; k++) {
    out->v.s[k + 1]   = mi_pool_string(pool, mi_reference_text(refs[k]->text, markdown));
    names->v.s[k + 1] = mi_pool_string(pool, refs[k]->key);
  }
  mi_node_set_attr(pool, out, "names", names);
  mi_node_set_attr(pool, out, "class", mi_string("mieco"));
  mi_node_set_attr(pool, out, ".mieco", mi_list(2, "fn", mi_string("methods_text"), "kind", mi_words(KIND)));
  return out;
}

// For the tests, and data-raw/references.r: the functions with a sentence of their own,
// their references (every one that a sentence can have) and what their call shows.
static mi_node *run_sentences (const mi_node *args) {
  (void) args;
  int n = 0;
  while (SENTENCES[n].fn) n++;
  mi_node *cols[4];
  for (int j = 0; j < 4; j++) cols[j] = mi_node_new(mi_result_pool(), MI_T_STRING, (size_t) n);
  for (int k = 0; k < n; k++) {
    const sentence_t *s = &SENTENCES[k];
    cols[0]->v.s[k] = s->fn;
    cols[1]->v.s[k] = s->lead;
    cols[2]->v.s[k] = s->keys == BY_ARGS ? NULL : s->keys ? s->keys : "";
    cols[3]->v.s[k] = s->show ? s->show : "";
  }
  return mi_list(4, "fn", cols[0], "lead", cols[1], "keys", cols[2], "show", cols[3]);
}

static const mi_arg_t ARGS_METHODS_TEXT[] = { MI_ARG("x"), MI_ARG_CHOICES("format", "text markdown"), MI_ARGS_END };

const mi_fn_t FNS_METHODS[] = {
  { "methods_text",       run_methods_text, ARGS_METHODS_TEXT },
  { ".methods_sentences", run_sentences,    NULL },
  { NULL, NULL, NULL }
};
