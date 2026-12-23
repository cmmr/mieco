# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


#' A Methods Paragraph for a Result
#'
#' Describes how a result was made, as text for the methods section of a
#' manuscript: one sentence per mieco function in the result's history
#' (see [mieco]), each with the method's name, the call with the arguments
#' that were given a value other than the default, and the method's
#' references, followed by those references in full.
#'
#' The text is a draft to edit, not a finished paragraph. It can only say
#' what the history holds:
#'
#' * Count tables, metadata, trees and other large arguments are not in
#'   the history, so the text does not say what they were.
#' * For a function of several tables ([rpca_joint()], [diablo()]), the text
#'   names them, in quotes, and says which table each step before it
#'   prepared.
#' * The sentence of [alpha_clme()] gives the levels in the order tested.
#' * What was done to the data outside mieco, or before a result passed
#'   through another package, is not in it either.
#' * Arguments left at their defaults are not shown, apart from the number
#'   of permutations and each method's key settings (such as the orders
#'   `q` of [hill_extrapolation()]), which are shown whether given or not.
#' * Methods that [list_methods()] lists are named and cited from their
#'   registry rows. Every other function that returns a result has a
#'   sentence of its own, citing the method's main references from its
#'   help page (that page may cite more).
#'
#' @param x  A mieco result (or a count table that mieco transformed).
#' @param format  `"text"` (the default) for plain text, or `"markdown"`,
#'        which marks code with backticks, sets journal names in italics
#'        and writes DOIs as links.
#'
#' @return A character vector of class `mieco` (kind `methods_text`). Its
#'   first value, named `text`, is the paragraph. The others are the
#'   references it cites, in full, sorted and named by their keys in
#'   [list_references()]. `print()` wraps it to the width of the console;
#'   `writeLines()` writes one value per line.
#'
#' @seealso [mieco] for the history, [list_references()].
#' @export
#' @examples
#'     counts <- rarefy(ex_counts, seed = 1)
#'     dm     <- bray(counts)
#'     meta   <- data.frame(
#'       row.names = rownames(ex_counts),
#'       depth     = rowSums(ex_counts) )
#'
#'     methods_text(pcoa(dm))
#'
#'     test <- permanova(dm ~ depth, meta, permutations = 199, seed = 1)
#'     txt  <- methods_text(test, format = 'markdown')
#'     txt[['text']]
#'     names(txt)
#'
methods_text <- function (x, format = c('text', 'markdown')) {

  format  <- match.arg(format)
  stop_if_data(x)
  history <- get_mieco(x, 'history')
  if (!is.list(history) || !length(history))
    stop_input(
      '`x` has no history: it is not a mieco result, or it was changed ',
      'outside mieco (see ?mieco).', arg = 'x' )

  steps <- methods_flatten(history)
  parts <- Map(methods_sentence, steps, attr(steps, 'prev'), attr(steps, 'tables'))
  keys  <- unique(unlist(lapply(parts, `[[`, 'keys')))
  cites <- methods_cite(keys)

  # The call as code. One with backticks of its own (a column whose name
  # is not syntactic: ~ `Body Site`) keeps them, as "\002", and is marked
  # with double backticks in markdown.
  code <- function (s) {
    if (!grepl('`', s, fixed = TRUE)) return (paste0('`', s, '`'))
    paste0('`` ', gsub('`', '\002', s, fixed = TRUE), ' ``')
  }
  text <- vapply(parts, function (p) {
    cite <- if (length(p$keys)) paste0('; ', paste(cites[p$keys], collapse = '; ')) else ''
    # A lead that ends in a parenthesis, "... (SIMPER)", takes the call
    # inside it: "... (SIMPER; `simper()`; Clarke 1993)".
    if (endsWith(p$lead, ')'))
      return (paste0(substr(p$lead, 1L, nchar(p$lead) - 1L), '; ', code(p$call), cite, ')', p$tail, '.'))
    paste0(p$lead, ' (', code(p$call), cite, ')', p$tail, '.')
  }, '')

  text <- c(text, sprintf(
    'Analyses were run with the R package mieco (version %s) in R %s.',
    as.character(utils::packageVersion('mieco')),
    paste(R.version$major, R.version$minor, sep = '.') ))
  text <- paste(text, collapse = ' ')
  if (format == 'text') text <- gsub('`', '', gsub('`` | ``', '', text), fixed = TRUE)
  text <- gsub('\002', '`', text, fixed = TRUE)

  keys <- sort(keys)
  refs <- if (length(keys)) methods_reference(unname(REFERENCES[keys]), format) else character(0)
  out  <- c(text, refs)
  names(out) <- c('text', keys)

  new_mieco(out, 'methods_text', step = list())
}


# Leads of the sentences. A method of a wrapper: "<lead> <method's name>".
METHODS_WRAPPER_LEADS <- c(
  alpha_div     = 'Alpha diversity was measured by',
  beta_div      = 'Dissimilarities between samples were measured by',
  normalize     = 'Counts were transformed by',
  replace_zeros = 'Zeros were replaced by',
  batch_correct = 'Batch effects were removed by',
  feature_assoc = 'Associations between features were measured by',
  dist_ord      = 'Samples were ordinated by',
  count_ord     = 'Samples were ordinated by',
  dist_test     = 'Dissimilarities were tested by',
  alpha_test    = 'Alpha diversity was tested by',
  da_test       = 'Differential abundance of the features was tested by' )

# Every other function that returns a result: its sentence's `lead` (a
# string, or a function of the step's arguments), its references (`keys`,
# from those its help page cites; a function of the arguments, or empty),
# and `show`, the arguments whose values the call always shows, given or
# not: the method's key settings. tests/full/build/test-methods_text.r checks
# that every export that returns a result is here or in a registry, and
# that each key is one that the function's help page cites.
mf <- function (lead, keys = character(0), show = character(0))  # nocov start: run when the package is built
  list(lead = lead, keys = keys, show = show)                     # nocov end

# For a lead or keys function: whether argument `nm` was given a value
# that isn't NULL, small (in `a`) or not (named in the step's `omitted`,
# such as a vector of groups).
methods_given <- function (a, nm) {
  !is.null(a[[nm]]) || nm %in% setdiff(attr(a, 'given', exact = TRUE), names(a))
}

# Names that a user chose (of tables, columns or levels) in a sentence:
# quoted, as they can hold commas and full stops. (A backtick is kept from
# methods_text(), which reads those as code.)
methods_names <- function (nms) methods_list(paste0('"', gsub('`', '\002', nms, fixed = TRUE), '"'))

# "The tables "taxa" and "metabolites" were", from a step's `tables` (in `a`).
methods_tables <- function (a, what) {
  nms <- attr(a, 'tables', exact = TRUE)
  if (length(nms) < 2L) return (paste('The', what, 'were'))
  paste('The', what, methods_names(nms), 'were')
}

METHODS_FNS <- list(

  # Transformations.
  rarefy       = mf(function (a) if (!is.null(a$coverage)) 'Counts were rarefied to an even sample coverage'
                                 else 'Counts were rarefied to an even sampling depth',
                    keys = function (a) if (!is.null(a$coverage)) c('chao2012', 'chao2014b') else character(0)),
  qmp_rarefy   = mf('Counts were rarefied to an even sampling intensity and scaled to absolute abundances (quantitative microbiome profiling)', 'vandeputte2017'),
  qmp_scale    = mf('Counts were scaled to the microbial load of each sample (quantitative microbiome profiling)', 'vandeputte2017'),
  alr          = mf('Counts were transformed to additive log ratios', 'aitchison1986', 'pseudocount'),
  ilr          = mf('Counts were transformed to isometric log ratios', 'egozcue2003', 'pseudocount'),
  philr        = mf('Counts were transformed to phylogenetic isometric log ratios (PhILR)', c('silverman2017', 'egozcue2016'), c('part_weights', 'ilr_weights')),
  count_rollup = mf('The counts of the features in each group were summed'),
  filter_features = mf(function (a) if (is.numeric(a$total) && isTRUE(a$total > 0))
                         'Features were kept by their abundance, prevalence and total abundance'
                       else 'Features were kept by their abundance and prevalence'),
  log_ratio    = mf('The log ratio of the summed abundances of two sets of features was computed for each sample', c('morton2019', 'fedarko2020'), 'pseudocount'),
  balance      = mf('The isometric log-ratio balance between two sets of features was computed for each sample', 'egozcue2005', 'pseudocount'),
  variation_array = mf('The variance of the log ratio of every pair of features was summarized in a variation array', c('aitchison1986', 'pawlowskyglahn2011')),
  zero_pattern = mf('The patterns of zeros among the samples were tabulated', 'palareaalbaladejo2015'),

  # Diversity and sampling.
  alpha_div_rarefied = mf('Alpha diversity was averaged over repeated rarefactions', 'schloss2024', c('metric', 'times', 'average')),
  beta_div_rarefied  = mf('Dissimilarities between samples were averaged over repeated rarefactions', 'schloss2024', c('metric', 'times', 'average')),
  rarefaction_curve  = mf('Rarefaction curves of alpha diversity against sequencing depth were drawn', c('hurlbert1971', 'heck1975'), c('metric', 'times')),
  hill_extrapolation = mf('Hill numbers were interpolated and extrapolated over sequencing depths, with bootstrap confidence intervals', c('chao2014b', 'hsieh2016'), c('q', 'n_bootstraps')),
  hill_standardize   = mf(function (a) paste0(
                            'Hill numbers were standardized to a common ',
                            if (!is.null(a$depth) && is.null(a$coverage)) 'sequencing depth' else 'sample coverage',
                            ' by interpolation and extrapolation, with bootstrap confidence intervals'),
                          c('chao2012', 'chao2014b', 'hsieh2016'), c('q', 'n_bootstraps')),
  species_accumulation = mf('Species accumulation curves were computed', function (a) {
                            m <- if (is.null(a$method)) 'exact' else a$method
                            switch(m, exact = 'chiarucci2008', random = 'gotelli2001b', coleman = 'coleman1982',
                                   rarefaction = 'hurlbert1971', character(0)) }, 'method'),
  species_pool  = mf('The total richness of the species pool was estimated by nonparametric estimators', c('colwell1994', 'chao1987', 'burnham1978'), 'small_sample'),
  species_pool_accumulation = mf('Estimates of the total richness of the species pool were accumulated over samples', c('colwell1994', 'chao1987', 'burnham1978'), 'permutations'),
  beta_partition = mf('Dissimilarities between samples were partitioned into turnover and nestedness (or balanced variation and abundance gradient) components', c('baselga2010', 'baselga2013'), 'index'),
  beta_partition_multi = mf('The multiple-site dissimilarity of the samples was partitioned into turnover and nestedness (or balanced variation and abundance gradient) components', c('baselga2010', 'baselga2017'), 'index'),
  nodf          = mf('Nestedness was measured by NODF', 'almeidaneto2008'),
  weighted_nodf = mf('Nestedness was measured by weighted NODF (WNODF)', 'almeidaneto2011'),
  nodf_test     = mf('Nestedness was tested against null models', c('ulrich2009', 'strona2014'), c('weighted', 'null_model', 'n_draws')),
  core_features = mf('Core features were identified by their prevalence at or above a detection limit', c('shade2012', 'neu2021'), c('detection', 'prevalence')),
  core_abundance = mf('The total relative abundance of the core features (those at or above a detection limit in a given number or share of samples) was computed for each sample', c('shade2012', 'neu2021'), c('detection', 'prevalence')),
  shared_features = mf('The features shared between groups of samples were counted', c('lex2014', 'conway2017'), c('detection', 'prevalence')),
  abundance_classes = mf(function (a) if (identical(a$rule, 'mean')) 'Features were classed as abundant, moderate or rare by their mean relative abundance'
                                      else 'Features were classed as always or conditionally abundant or rare by their relative abundance in each sample',
                         c('dai2016', 'chen2019'), c('abundant', 'rare')),
  core_occupancy = mf(function (a) paste0(
                         'Core features were prioritized by ',
                         if (!methods_given(a, 'groups')) 'their occupancy' else 'their occupancy within and across groups',
                         ' and selected by their contribution to the Bray-Curtis dissimilarity between samples (',
                         if (is.character(a$rule) && identical(pmatch(tolower(a$rule), c('last_increase', 'elbow')), 2L))
                           'the elbow of the curve' else 'the last increase of the dissimilarity', ')'),
                       c('shade2019', 'stopnisek2021'), c('rule', 'increase', 'max_rank')),
  niche_breadth = mf('The niche breadth of each feature was measured', function (a) {
                       i <- if (is.null(a$index)) 'levins_std' else a$index
                       switch(i, hurlbert = 'hurlbert1978', feinsinger = 'feinsinger1981', 'levins1968') }, 'index'),
  niche_breadth_test = mf('Features were classed as generalists or specialists by comparing their niche breadth with null tables of fixed margins', c('levins1968', 'pandit2009', 'logares2013'), c('index', 'null_model', 'n_draws')),
  neutral_model = mf('Sloan\'s neutral community model was fitted to the occurrence frequencies of the features', c('sloan2006', 'burns2016')),
  valencia      = mf('Vaginal community state types were assigned with VALENCIA', c('france2020', 'yue2005')),

  # Phylogenetic structure and community assembly.
  mpd_ses  = mf('Phylogenetic structure was tested by the standardized effect size of the mean pairwise distance (net relatedness index)', c('webb2002', 'kembel2009'), c('null_model', 'n_draws')),
  mntd_ses = mf('Phylogenetic structure was tested by the standardized effect size of the mean nearest taxon distance (nearest taxon index)', c('webb2002', 'kembel2009'), c('null_model', 'n_draws')),
  beta_nti = mf('Phylogenetic turnover between samples was measured by the beta nearest taxon index (betaNTI)', c('stegen2012', 'stegen2013'), c('weighted', 'n_draws')),
  raup_crick_bray = mf('Raup-Crick dissimilarities on Bray-Curtis were computed from null communities', c('chase2011', 'stegen2013'), 'n_draws'),
  raup_crick_null = mf('The Bray-Curtis dissimilarities of null communities were drawn for the Raup-Crick dissimilarity', c('chase2011', 'stegen2013'), 'n_draws'),
  assembly_processes = mf('The community assembly process behind each pair of samples was estimated by quantitative process estimation (QPEN)', c('stegen2013', 'stegen2015'), c('nti_threshold', 'rc_threshold')),
  stochasticity_ratio = mf(function (a) paste0(
                             'The stochasticity of community assembly was estimated by the normalized and modified stochasticity ratios (NST, MST) against null communities',
                             if (!isFALSE(a$compare)) ', with bootstrap comparisons of the groups'),
                           keys = c('ning2019', 'liang2020'),
                           show = c('metric', 'null_model', 'abundance_weighted', 'n_draws')),
  icamp    = mf('The relative importance of selection, dispersal and drift in the turnover between samples was estimated by phylogenetic bin-based null model analysis (iCAMP), with betaMPD against taxa shuffled within each bin and Bray-Curtis against null communities', c('ning2020', 'stegen2015'), c('max_distance', 'min_bin_size', 'index', 'n_draws')),

  # Associations and networks.
  assoc_network = mf('An association network of the features was built and its centralities, hubs and clusters analysed', c('peschel2021', 'clauset2004', 'guimera2005'), c('threshold', 'alpha', 'clusters', 'hubs')),
  assoc_pairs   = mf('The pairs of features with the strongest associations were listed', show = c('threshold', 'alpha')),
  assoc_network_compare = mf('The association networks of two groups were compared', 'peschel2021', 'permutations'),
  assoc_network_diff = mf('Differential associations between two groups were tested by Fisher\'s z test', show = c('alpha', 'p_adjust')),
  assoc_network_robustness = mf('The robustness of the association network to the removal of features was measured', c('montesinosnavarro2017', 'yuan2021'), c('removal', 'n_draws')),
  assoc_network_vulnerability = mf('The vulnerability of the association network was measured by the loss of global efficiency when each feature is removed', c('latora2001', 'yuan2021')),
  assoc_rmt     = mf('The cutoff of the association network was chosen by random matrix theory, as the first at which the nearest-neighbour spacings of the eigenvalues of the thresholded matrix followed the Poisson distribution (chi-square test)', c('luo2007', 'deng2012'), c('unfold', 'alpha')),
  assoc_network_random = mf(function (a) paste0(
                           'The properties of the association network were compared with those of random networks with the same numbers of nodes and edges',
                           if (identical(a$model, 'gnm')) ' (Erdos-Renyi)' else ', rewired with every node\'s degree kept'),
                         keys = function (a) c(if (identical(a$model, 'gnm')) 'erdos1959' else 'maslov2002', 'humphries2008'),
                         show = c('n_random', 'model')),
  assoc_cohesion = mf('Positive and negative cohesion were computed for each sample', 'herren2017', c('null_model', 'n_draws')),
  cross_assoc   = mf('Features were correlated with the variables of a second table', function (a) {
                       m <- if (is.null(a$method)) 'spearman' else a$method
                       switch(m, kendall = 'kendall1970', pearson = character(0), 'spearman1904') }, c('method', 'p_adjust')),
  halla         = mf('Blocks of associated features between the two tables were found by hierarchical all-against-all association testing (HAllA): every pair of features was correlated, each table\'s features were clustered hierarchically, and the two trees were descended together to the blocks in which the share of significant pairs reached 1 - FNR', c('ghazi2022', 'benjamini1995'), c('method', 'alpha', 'fnr', 'linkage', 'max_freq')),

  # Ordination, regression and tests on distances.
  envfit        = mf('Variables were fitted onto the ordination, with permutation tests', 'dargie1984'),
  ord_surface   = mf('Smooth surfaces of variables over the ordination were fitted with generalized additive models (thin plate regression splines)', c('wood2003', 'wood2011'), c('family', 'method')),
  ord_biplot    = mf('The features of a table were fitted onto the axes of the ordination by least squares, for the arrows of a biplot', c('legendre1998', 'dargie1984')),
  ctf           = mf('The subjects were ordinated by compositional tensor factorization (CTF) of their samples, arranged by subject, feature and state, with zeros and missing samples treated as missing values', c('martino2021', 'martino2019a'), c('n_axes', 'max_iters')),
  rpca_joint    = mf(function (a) paste0(methods_tables(a, 'tables'), ' ordinated together by joint robust Aitchison PCA (Joint-RPCA), with the cross-validated reconstruction error of held-out test samples'), c('cordazzovargas2026', 'martino2019a'), c('n_axes', 'max_iters')),
  procrustes    = mf('One ordination was rotated onto the other by Procrustes analysis', c('gower1975', 'peresneto2001'), 'symmetric'),
  procrustes_test = mf('The agreement of two ordinations was tested by a Procrustes randomization test (PROTEST)', c('jackson1995', 'peresneto2001')),
  coinertia     = mf(function (a) paste0(
                       'The structure shared by the two tables was analysed by co-inertia analysis',
                       if (!identical(a$permutations, 0) && !identical(a$permutations, 0L)) ', with a permutation test of the RV coefficient'),
                     keys = c('doledec1994', 'dray2003', 'robert1976'),
                     show = c('x_method', 'y_method')),
  bioenv        = mf('The subset of environmental variables that best matches the community dissimilarities was found by BIOENV', 'clarke1993b', c('method', 'metric')),
  forward_select = mf('Explanatory variables were selected by forward selection with a double stopping criterion', 'blanchet2008', 'alpha'),
  backward_select = mf('Model terms were selected by backward elimination, the random term first, by a likelihood ratio test, then the fixed terms', 'kuznetsova2017', c('criterion', 'alpha', 'alpha_random')),
  varpart       = mf('Variation was partitioned among sets of explanatory variables', c('borcard1992', 'peresneto2006')),
  varpart_hierarchical = mf('The explained variation was partitioned hierarchically among sets of explanatory variables', c('chevan1991', 'lai2022')),
  vif           = mf('Collinearity among the explanatory variables was assessed by variance inflation factors', c('gross2003', 'borcard2018')),
  mantel_correlogram = mf('Community similarity against distance was described by a Mantel correlogram', c('oden1986', 'legendre2012_s13_1'), c('method', 'p_adjust')),
  phylo_signal  = mf('Phylogenetic signal in the taxa\'s niche preferences was tested by a Mantel correlogram of the differences between their abundance-weighted environmental optima against classes of phylogenetic distance',
                     c('stegen2012', 'stegen2013', 'legendre2012_s13_1'), c('n_classes', 'method', 'p_adjust')),
  mantel_regression = mf('Dissimilarities were regressed on several distance matrices by multiple regression on distance matrices (MRM)', c('legendre1994', 'lichstein2007'), 'method'),
  distance_decay = mf(function (a) paste0(
                         'The distance decay of community similarity was fitted, with permutation tests of its slope',
                         if (methods_given(a, 'groups') && !isFALSE(a$compare)) ' and comparisons of the groups\' slopes by a site-block bootstrap (Z_dep)'),
                       keys = function (a) c('nekola1999', if (methods_given(a, 'groups') && !isFALSE(a$compare)) c('martindevasa2022', 'martinezsantalla2022')),
                       show = c('model', 'permutations')),
  moran_i       = mf('Spatial autocorrelation was tested by Moran\'s I', c('moran1950', 'cliff1981'), c('style', 'alternative')),
  dbmem         = mf('Spatial predictors were made by distance-based Moran\'s eigenvector maps (dbMEM)', c('borcard2002', 'dray2006')),
  geo_dist      = mf(function (a) if (geo_is_geodesic(a$method))
                         'Geographic distances between sites were computed along geodesics of the WGS84 ellipsoid'
                       else 'Great-circle distances between sites were computed by the haversine formula',
                     keys = function (a) if (geo_is_geodesic(a$method)) 'karney2013' else 'sinnott1984',
                     show = 'method'),
  principal_response_curves = mf('Treatment effects over time were summarized by principal response curves (PRC)', 'brink1999', 'scaling'),
  simper        = mf('The contribution of each feature to the Bray-Curtis dissimilarity between groups was measured by similarity percentages (SIMPER)', 'clarke1993a', 'p_adjust'),
  titan         = mf('Change points of each feature, and of the community, along the gradient were found by threshold indicator taxa analysis (TITAN), with bootstrap purity and reliability', c('baker2010', 'baker2013'), c('permutations', 'n_bootstraps')),

  # Presentation.
  pairwise_letters = mf('Pairwise comparisons were summarized by compact letter displays (groups that share a letter do not differ), built by Piepho\'s insert-absorb algorithm', 'piepho2004', c('alpha', 'sweep')),

  # Power.
  alpha_power   = mf('The power of tests of alpha diversity was estimated', c('cohen1988', 'rahman2023'), c('test', 'alpha')),
  composition_power = mf('The power to detect differences in mean composition was estimated by simulating Dirichlet-multinomial counts', 'larosa2012', c('alpha', 'n_draws')),
  permanova_power = mf('The power of PERMANOVA was estimated by subsampling the pilot distances', 'kelly2015', c('alpha', 'n_draws')),

  # Differential abundance, beyond the tests themselves.
  ancombc_global   = mf('Global tests across the levels of a variable were run on the ANCOM-BC fit', 'lin2024'),
  ancombc_pairwise = mf('Pairwise comparisons of the levels of a variable were run on the ANCOM-BC fit, with mixed directional false discovery rate control', c('lin2024', 'guo2010')),
  ancombc_dunnett  = mf('Each level of a variable was compared with the reference level by Dunnett-type tests on the ANCOM-BC fit, with mixed directional false discovery rate control', c('lin2024', 'guo2010'), 'n_bootstraps'),
  ancombc_trend    = mf('Trend tests across the ordered levels of a variable were run on the ANCOM-BC fit', 'lin2024', 'n_bootstraps'),
  da_sensitivity   = mf('The sensitivity of the differential abundance calls to settings without a right value (the pseudocount, the treatment of zeros, the normalization or the assumed variation in total load) was assessed by rerunning the test', c('nixon2025', 'mcgovern2023'), 'test'),
  decontam         = mf('Contaminant features were identified with decontam', 'davis2018', c('method', 'threshold')),
  decontam_not     = mf('Non-contaminant features were identified with decontam\'s prevalence method', 'davis2018', 'threshold'),
  sourcetracker    = mf('The sources of each sink community were estimated with SourceTracker', 'knights2011', c('depth', 'sink_depth', 'n_restarts')),
  feast            = mf('The sources of each sink community were estimated with FEAST', 'shenhav2019', c('environments', 'depth')),
  conqur_tune      = mf('The reference batch and fitting strategy of ConQuR were chosen by tuning', 'ling2022'),

  # Community types.
  dmm        = mf('Samples were clustered into community types by Dirichlet-multinomial mixtures', 'holmes2012', 'criterion'),
  enterotype = mf('Samples were clustered into enterotypes by partitioning around medoids of Jensen-Shannon distances', c('arumugam2011', 'calinski1974'), 'ch'),

  # Prediction.
  random_forest = mf('A random forest was trained, with cross-validation', c('breiman2001', 'pedregosa2011'), c('n_trees', 'n_folds')),
  coda_lasso    = mf('Features were selected by a log-contrast elastic net with coefficients summing to zero', c('lin2014', 'altenbuchinger2017'), c('l1_ratio', 'select')),
  coda_lasso_pairwise = mf('Features were selected by an elastic net on pairwise log ratios', c('calle2023', 'susin2020'), c('l1_ratio', 'select')),
  elastic_net   = mf('Features were selected by a penalized (lasso or elastic-net) regression on the normalized features, with cross-validation', c('zou2005', 'friedman2010'), c('norm', 'l1_ratio', 'select')),
  splsda_tune   = mf('The numbers of features and components of sPLS-DA were chosen by repeated cross-validation', 'rohart2017', c('n_folds', 'n_repeats')),
  diablo        = mf(function (a) paste0(methods_tables(a, 'data blocks'), ' integrated by DIABLO (multi-block sPLS-DA)'), c('singh2019', 'tenenhaus2014'), 'design'),
  diablo_tune   = mf('The numbers of features and components of DIABLO were chosen by repeated cross-validation', c('singh2019', 'rohart2017'), c('n_folds', 'n_repeats')),

  # Longitudinal.
  first_differences = mf('Changes within subjects between time points were computed as first differences', 'bokulich2018a', 'baseline'),
  first_distances   = mf('Distances within subjects between time points were computed as first distances', 'bokulich2018a', 'baseline'),
  dysbiosis_score   = mf(function (a) paste0('Each sample\'s dysbiosis score, its ', if (identical(a$average, 'mean')) 'mean' else 'median', ' dissimilarity to the control samples, was computed, and samples scoring above a quantile of the controls\' scores were called dysbiotic'), 'lloydprice2019', c('quantile', 'average')),
  volatility    = mf('The volatility of a variable over time was summarized, with bootstrap confidence intervals', 'bokulich2018a', 'n_bootstraps'),
  feature_volatility = mf('The features that change most predictably over time were ranked by a random-forest regression on time', c('bokulich2018a', 'breiman2001'), c('n_features', 'n_trees')),
  nmit          = mf('Subjects were compared by the nonparametric microbial interdependence test (NMIT)', 'zhang2017', c('method', 'matrix_norm'))
)

# The functions whose lead is a whole sentence (kept for callers).
METHODS_FN_LEADS <- vapply(METHODS_FNS, function (m) if (is.character(m$lead)) m$lead else NA_character_, '')
METHODS_FN_LEADS <- METHODS_FN_LEADS[!is.na(METHODS_FN_LEADS)]


# The steps of `history` in the order to describe them: before each step,
# the steps of its further inputs (`inputs`); each distinct step once.
# Attribute `prev`: for each step, the function of the step before it in
# its own history (the one that made its first input), or NA. `tables`: for
# each step, the names of the tables of a list (a step's `tables`) that it
# prepared, none for the other steps.
methods_flatten <- function (history) {
  out  <- list()
  prev <- character(0)
  tabs <- list()
  add <- function (steps, table = character(0)) {
    last <- NA_character_
    for (s in steps) {
      if (!is.list(s) || !is.character(s$fn)) next
      for (i in seq_along(s$inputs)) {
        nm <- names(s$inputs)[i]
        add(s$inputs[[i]], if (length(nm) && nm %in% s$tables) nm else table)
      }
      k <- which(vapply(out, identical, logical(1), s))
      if (!length(k)) {
        k <- length(out) + 1L
        out[[k]]  <<- s
        prev[[k]] <<- last
        tabs[[k]] <<- character(0)
      }
      tabs[[k]] <<- union(tabs[[k]], table)
      last <- s$fn
    }
  }
  add(history)
  attr(out, 'prev')   <- prev
  attr(out, 'tables') <- tabs
  out
}


# Names in a sentence: "a", "a and b", "a, b and c".
methods_list <- function (x) {
  n <- length(x)
  if (n < 2L) x else paste(paste(x[-n], collapse = ', '), 'and', x[[n]])
}


# Every method that a wrapper runs, by the name of its function: `wrapper`,
# `id`, `name` and `citation` (keys, space separated). Norms, which have no
# functions of their own, are named "normalize:<id>".
methods_registry <- function () {

  if (!is.null(SCHEMA_CACHE$methods_registry)) return (SCHEMA_CACHE$methods_registry)

  rows <- lapply(names(WRAPPER_REGISTRY), function (w) {
    df <- list_methods(w)
    fn <- vapply(df$id, function (id) registry_fn(WRAPPER_REGISTRY[[w]], id), '', USE.NAMES = FALSE)
    if (w == 'normalize') fn <- paste0('normalize:', df$id)
    data.frame(
      fn = fn, wrapper = w, id = df$id, name = df$name, citation = df$citation,
      stringsAsFactors = FALSE )
  })
  reg <- do.call(rbind, rows)
  reg <- reg[!is.na(reg$fn) & !duplicated(reg$fn), , drop = FALSE]
  rownames(reg) <- reg$fn

  SCHEMA_CACHE$methods_registry <- reg
  reg
}


# One step's sentence, in parts: `lead` (the text before the parenthesis),
# `call` (the call, as code), `keys` (its references) and `tail` (the text
# after the parenthesis). `prev`: the function of the step before it in its
# history, or NA; `tables`: the tables of a list that it prepared.
methods_sentence <- function (step, prev = NA_character_, tables = character(0)) {

  fn  <- step$fn
  reg <- methods_registry()
  key <- fn

  # normalize() names its method in `norm`.
  if (identical(fn, 'normalize')) {
    norm <- step$args$norm
    if (is.null(norm)) norm <- tryCatch(eval(formals(normalize)$norm), error = function (e) NULL)  # nocov: `norm` is required
    id   <- tryCatch(match_norm(norm[[1L]])$id, error = function (e) NA_character_)
    key  <- paste0('normalize:', id)
  }

  keys <- character(0)
  if (key %in% rownames(reg)) {
    row  <- reg[key, ]
    lead <- paste(methods_lead(row$wrapper, prev), methods_variant(fn, step, row$name))
    keys <- strsplit(trimws(row$citation), '\\s+')[[1L]]
    keys <- keys[nzchar(keys) & keys %in% names(REFERENCES)]
  }
  else if (fn %in% names(METHODS_FNS)) {
    m    <- METHODS_FNS[[fn]]
    a    <- if (is.null(step$args)) list() else step$args
    attr(a, 'given')  <- c(names(step$args), step$omitted)   # for methods_given()
    attr(a, 'tables') <- step$tables
    lead <- if (is.function(m$lead)) m$lead(a) else m$lead
    keys <- if (is.function(m$keys)) m$keys(a) else m$keys
    keys <- keys[keys %in% names(REFERENCES)]
    step$args <- methods_shown(fn, step$args, m$show)
  }
  else {
    title <- methods_title(fn)
    lead  <- if (is.null(title)) 'A further step was run'
             else paste0('The step "', title, '" was run')
  }

  # `margin` says how the input is laid out, not how the method was run:
  # not shown (the history keeps it).
  step$args <- step$args[setdiff(names(step$args), 'margin')]
  args <- vapply(step$args, methods_value, '')
  if (length(args)) args <- paste(names(step$args), '=', args)
  call <- paste0(fn, '(', paste(args, collapse = ', '), ')')

  # A step that prepared tables of a list says which; the step that takes
  # the list doesn't repeat it.
  tail <- if (length(tables)) paste0(', for the table', if (length(tables) > 1L) 's', ' ', methods_names(tables)) else ''
  from <- vapply(step$inputs[setdiff(names(step$inputs), step$tables)], function (h) {
    last <- h[[length(h)]]$fn
    if (is.character(last)) paste0(last, '()') else NA_character_
  }, '')
  from <- from[!is.na(from)]
  if (length(from))
    tail <- paste0(tail, ', with ', paste0(
      ifelse(startsWith(names(from), '..'), 'an input', paste0('`', names(from), '`')),
      ' from `', from, '`', collapse = ' and '))

  # The order that was tested (alpha_clme()).
  if (is.list(step$levels))
    tail <- paste0(tail, ', with the levels of ', methods_names(names(step$levels)), ' in the order ',
                   methods_names(step$levels[[1L]]))

  n <- methods_permutations(step)
  if (!is.null(n)) tail <- paste0(tail, ', with ', n, ' permutations', methods_plots(step))
  if (is.list(step$split)) tail <- paste0(tail, methods_split(step$split))

  list(lead = lead, call = call, keys = keys, tail = tail)
}


# What was permuted, when it is not samples: with `plots` (permanova(),
# principal_response_curves()), whole subjects, cages or ponds.
methods_plots <- function (step) {
  if (!'plots' %in% c(names(step$args), step$omitted)) return ('')
  col <- step$args$plots
  if (is.character(col) && length(col) == 1L)
    return (paste0(' that exchanged whole plots, keeping together the samples with the same ', methods_names(col)))
  ' that exchanged whole plots, keeping the samples of each together'
}


# What a sentence says of a step's `split` (R/split.r): the levels that the
# analysis was run in, and what the adjustment of the p-values spans; or,
# for one level's result, which level it is.
methods_split <- function (s) {
  quote_name <- function (v) paste0('"', gsub('`', '\002', v, fixed = TRUE), '"')
  if (!is.null(s$level))
    return (paste0(', in the samples ', if (is.null(s$by)) 'of the group ' else paste('whose', quote_name(s$by), 'is '), quote_name(s$level)))
  paste0(
    ', separately in each of ', s$n_levels, ' level', if (s$n_levels != 1L) 's', ' of ',
    if (is.null(s$by)) 'a grouping of the samples' else quote_name(s$by),
    if (s$n_tested < s$n_levels) paste0(' (', s$n_tested, if (is.null(s$p_adjust)) ' of which could be analysed)' else ' could be tested)'),
    if (is.null(s$p_adjust)) ''
    else if (s$p_adjust == 'none') ', with p-values not adjusted'
    else paste0(', with p-values adjusted by ', p_adjust_name(s$p_adjust), if (s$adjust == 'all') ' over all the levels' else ' within each level') )
}


# The lead of a wrapper's method. A test of alpha_test() of the values of a
# function that are not a diversity (kind `alpha`, not a metric:
# dysbiosis_score(), core_abundance()) names them by their results' title:
# "Dysbiosis Score was tested by".
methods_lead <- function (wrapper, prev = NA_character_) {
  lead <- METHODS_WRAPPER_LEADS[[wrapper]]
  if (identical(wrapper, 'alpha_test') && is.character(prev) && length(prev) == 1L && !is.na(prev) &&
      !prev %in% c(METRICS$id, 'alpha_div', 'alpha_div_rarefied') && prev %in% kind_fns('alpha') &&
      !is.null(RESULT_TITLES[[prev]]))
    lead <- paste(RESULT_TITLES[[prev]], 'was tested by')
  lead
}


# A registry method's name as its arguments ran it: the two-sample tests
# with `subjects` are the paired tests, and with `strata` the stratified
# ones (two_sample_name()); else the registry's `name`.
methods_variant <- function (fn, step, name) {
  if (!fn %in% c('alpha_wilcoxon', 'alpha_ttest', 'da_wilcoxon', 'da_ttest')) return (name)
  given <- c(names(step$args), step$omitted)
  sm    <- step$args$strata_method
  sm    <- if (is.character(sm) && length(sm) == 1L) match(sm, STRATA_METHODS) - 1L else 0L
  if (is.na(sm)) sm <- 0L
  type  <- if ('subjects' %in% given) 'paired' else if ('strata' %in% given) 'strata' else 'unpaired'
  out   <- two_sample_name(fn, list(type = type, method = sm))
  if (is.null(out)) name else out
}


# The step's arguments, with those of `show` that were not given at their
# defaults (when the default is a value), in the order of the function's
# formals.
methods_shown <- function (fn, args, show) {
  f <- get0(fn, envir = ENV, mode = 'function', inherits = FALSE)
  if (is.null(f) || !length(show)) return (args)
  fmls <- formals(f)
  for (nm in setdiff(intersect(show, names(fmls)), names(args))) {
    d <- fmls[[nm]]
    if (!is_literal(d) || is.null(d)) next
    v <- tryCatch(literal_value(d), error = function (e) NULL)
    if (is.null(v)) next  # nocov: no shown argument's literal default fails or is NULL
    if (is.character(v) && length(v) > 1L) v <- v[[1L]]
    args[nm] <- list(v)
  }
  if (!length(args)) return (args)
  args[order(match(names(args), names(fmls)))]
}


# The number of permutations of a step whose function takes them, as
# given or by default; NULL when there are none.
methods_permutations <- function (step) {
  f <- get0(step$fn, envir = ENV, mode = 'function', inherits = FALSE)
  if (is.null(f)) return (NULL)
  given <- function (nm) if (nm %in% names(step$args)) step$args[[nm]] else formals(f)[[nm]]
  # A test's own permutations (varpart_hierarchical()), when it ran one.
  if ('test_permutations' %in% names(formals(f))) {
    n <- given('test_permutations')
    if (is.numeric(n) && length(n) == 1L && !is.na(n) && n >= 1)
      return (format(n, scientific = FALSE, trim = TRUE))
  }
  if (!'permutations' %in% names(formals(f))) return (NULL)
  # varpart() and varpart_hierarchical() permute for CCA only.
  if ('chisquare' %in% names(formals(f)) && !isTRUE(step$args$chisquare)) return (NULL)
  if (isFALSE(step$args$adjusted)) return (NULL)
  n <- given('permutations')
  if (!is.numeric(n) || length(n) != 1L || is.na(n) || n < 1) return (NULL)
  format(n, scientific = FALSE, trim = TRUE)
}


# The title of the help page of `fn`, or NULL.
methods_title <- function (fn) {
  rd <- rd_pages()[[fn]]
  if (is.null(rd)) return (NULL)
  tags  <- vapply(rd, function (x) paste0('', attr(x, 'Rd_tag')), '')
  title <- rd[tags == '\\title']
  if (!length(title)) return (NULL)
  title <- trimws(gsub('\\s+', ' ', paste(rd_text(title[[1L]]), collapse = ' ')))
  if (nzchar(title)) title
}


# An argument's value as code. A string that holds a formula is shown bare.
methods_value <- function (val) {
  if (is.null(val)) return ('NULL')
  # A list (varpart()'s sets): list(env = c('ph', 'temp'), space = ~ x + y).
  if (is.list(val)) {
    txt <- vapply(val, function (v) methods_value(unname(v)), '')
    if (!is.null(names(val))) txt <- paste(name_code(names(val)), '=', txt)
    return (paste0('list(', paste(txt, collapse = ', '), ')'))
  }
  if (is.character(val) && length(val) == 1L && is.null(names(val)) &&
      !is.na(val) && grepl('~', val, fixed = TRUE))
    return (val)
  txt <- if (is.character(val)) ifelse(is.na(val), 'NA', paste0("'", val, "'"))
         else vapply(val, function (v) format(v, digits = 7L, trim = TRUE), '')
  if (!is.null(names(val))) txt <- paste(names(val), '=', txt)
  if (length(val) != 1L || !is.null(names(val))) txt <- paste0('c(', paste(txt, collapse = ', '), ')')
  txt
}


# References as cited in the text, named by key: "Bray & Curtis 1957",
# "Zhao et al. 2015". Two with the same label take their key's letter.
methods_cite <- function (keys) {

  if (!length(keys)) return (character(0))
  refs <- list_references(keys)

  label <- vapply(seq_along(keys), function (i) {
    authors <- refs$authors[[i]]
    if (is.na(authors) || is.na(refs$year[[i]])) return (keys[[i]])
    parts   <- strsplit(authors, '(?<=\\.),\\s+(?:&\\s+)?|,?\\s+&\\s+', perl = TRUE)[[1L]]
    et_al   <- grepl('^et al', parts)
    names   <- trimws(sub(',.*$', '', parts[!et_al]))
    who     <- if (any(et_al) || length(names) > 2L) paste(names[[1L]], 'et al.')
               else paste(names, collapse = ' & ')
    paste(who, refs$year[[i]])
  }, '')

  same <- label %in% label[duplicated(label)] & grepl('[0-9][a-z]$', keys)
  label[same] <- paste0(label[same], substring(keys[same], nchar(keys[same])))

  names(label) <- keys
  label
}


# The references' texts (markdown, with Rd's \doi{} and \url{}) as plain
# text or as markdown.
methods_reference <- function (text, format) {
  if (format == 'markdown') {
    text <- gsub('\\\\doi\\{([^}]*)\\}', '<https://doi.org/\\1>', text)
    text <- gsub('\\\\url\\{([^}]*)\\}', '<\\1>', text)
  } else {
    text <- gsub('\\\\doi\\{([^}]*)\\}', 'https://doi.org/\\1', text)
    text <- gsub('\\\\url\\{([^}]*)\\}', '\\1', text)
    text <- gsub('*', '', text, fixed = TRUE)
  }
  text
}


# The paragraph, wrapped, then the references with a hanging indent.
print_mieco_methods_text <- function (x, width = NULL, ...) {
  if (is.null(width)) width <- getOption('width', 80L)
  txt  <- unclass(mieco_plain(x))
  refs <- txt[-1L]
  writeLines(strwrap(txt[[1L]], width = width))
  if (length(refs)) {
    writeLines(c('', 'References', ''))
    for (r in refs) writeLines(strwrap(r, width = width, exdent = 4L))
  }
  invisible(x)
}
