# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit



#------------------------------------------------------------------------------
# What a program needs to know to offer a method, beyond its registry's own
# columns (plans/fn_schema.md, Part B). One row per method of every wrapper
# (list_methods()); tests/full/{build,validation}/test-method_info.r checks that every method
# has exactly one, and that `input` still describes what the function does.
#
#   input     What values the method takes:
#               'counts'       whole-number counts only (it refuses other
#                              values, or it models counts);
#               'abundances'   any non-negative values, read as they are;
#               'proportions'  any non-negative values, of which only each
#                              sample's relative abundances matter (the
#                              result is the same when a sample is scaled);
#               'absolute'     absolute abundances, whose totals matter
#                              (none of the registered methods, so far);
#               'distances'    a distance matrix (dist_ord(), dist_test());
#               'values'       alpha diversity values (alpha_test()).
#             Observed by data-raw/method_input.r.
#   cost      How run time grows with the samples (n) and the features (p),
#             such as "n^2 p". From the timings of data-raw/method_cost.r
#             (data-raw/method_cost.csv), rounded to whole powers; where a
#             timing fell between two (cache effects at the largest sizes),
#             or could not be taken (lda() and mahalanobis_distance() need
#             more samples than features), the algorithm decides. Methods
#             of distances have no p. A method that takes permutations or
#             draws also grows linearly with them (`draws`).
#   citation  The method's own references: keys of list_references(),
#             space separated; empty for textbook statistics.
#
# The listers add these, and columns computed from the functions themselves,
# so that they can't drift (method_info_cols()).
#------------------------------------------------------------------------------
METHOD_INFO <- utils::read.csv(
  quote            = "",
  strip.white      = TRUE,
  stringsAsFactors = FALSE,
  na.strings       = "",
  colClasses       = "character",
  text             = "
    wrapper,       id,                        input,       cost,       citation
    alpha_div,     ace,                       counts,      n p, chao1992
    alpha_div,     weighted_mntd,             proportions, n p, webb2002
    alpha_div,     weighted_mpd,              proportions, n p, webb2002 rao1982
    alpha_div,     bwpd,                      proportions, n p, mccoy2013
    alpha_div,     berger,                    proportions, n p, berger1970
    alpha_div,     brillouin,                 counts,      n p, brillouin1956
    alpha_div,     chao1,                     counts,      n p, chao1984
    alpha_div,     faith,                     proportions, n p, faith1992
    alpha_div,     fisher,                    counts,      n p, fisher1943
    alpha_div,     gini,                      proportions, n p, gini1912 wittebolle2009
    alpha_div,     simpson,                   proportions, n p, simpson1949
    alpha_div,     goods_coverage,            counts,      n p, good1953
    alpha_div,     heip,                      proportions, n p, heip1974a
    alpha_div,     hill,                      proportions, n p, hill1973
    alpha_div,     inv_simpson,               proportions, n p, simpson1949
    alpha_div,     margalef,                  counts,      n p, margalef1958
    alpha_div,     mcintosh,                  counts,      n p, mcintosh1967
    alpha_div,     mcintosh_evenness,         counts,      n p, heip1974b
    alpha_div,     mntd,                      proportions, n p, webb2002
    alpha_div,     mpd,                       proportions, n p, webb2002
    alpha_div,     menhinick,                 counts,      n p, menhinick1964
    alpha_div,     observed,                  proportions, n p, 
    alpha_div,     shannon_phylo,             proportions, n p, allen2009
    alpha_div,     hill_phylo,                proportions, n p, chao2010
    alpha_div,     pielou,                    proportions, n p, pielou1966
    alpha_div,     renyi,                     proportions, n p, renyi1961
    alpha_div,     shannon,                   proportions, n p, shannon1948
    alpha_div,     dominance,                 proportions, n p, simpson1949
    alpha_div,     simpson_evenness,          proportions, n p, smith1996
    alpha_div,     squares,                   counts,      n p, alroy2018
    alpha_div,     strong,                    proportions, n p, strong2002
    alpha_div,     tsallis,                   proportions, n p, tsallis1988
    beta_div,      weighted_beta_mntd,        proportions, n^2 p, webb2008 stegen2012
    beta_div,      weighted_beta_mpd,         proportions, n^2 p, webb2008
    beta_div,      aitchison,                 proportions, n^2 p, aitchison1986
    beta_div,      alt_gower,                 abundances,  n^2 p, anderson2006b
    beta_div,      beta_mntd,                 proportions, n^2 p, webb2008 stegen2012
    beta_div,      beta_mpd,                  proportions, n^2 p, webb2008
    beta_div,      bhattacharyya,             proportions, n^2 p, bhattacharyya1943
    beta_div,      binomial_deviance,         abundances,  n^2 p, anderson2004
    beta_div,      bray_gradient,             abundances,  n^2 p, baselga2013
    beta_div,      bray_balanced,             abundances,  n^2 p, baselga2013
    beta_div,      bray,                      abundances,  n^2 p, bray1957
    beta_div,      canberra,                  abundances,  n^2 p, lance1966
    beta_div,      cao,                       abundances,  n^2 p, cao1997
    beta_div,      chao_jaccard,              counts,      n^2 p, chao2005
    beta_div,      chebyshev,                 abundances,  n^2 p, cantrell2000
    beta_div,      chisq_distance,            abundances,  n^2 p, legendre2001
    beta_div,      chord,                     proportions, n^2 p, orloci1967
    beta_div,      clark,                     abundances,  n^2 p, clark1952
    beta_div,      sorensen,                  proportions, n^2 p, sorensen1948 dice1945
    beta_div,      divergence,                proportions, n^2 p, cha2007
    beta_div,      euclidean,                 abundances,  n^2 p, legendre2012
    beta_div,      generalized_unifrac,       proportions, n^2 p, chen2012
    beta_div,      gower,                     abundances,  n^2 p, gower1971
    beta_div,      hamming,                   proportions, n^2 p, hamming1950
    beta_div,      hellinger,                 proportions, n^2 p, rao1995
    beta_div,      horn,                      proportions, n^2 p, horn1966
    beta_div,      jaccard,                   proportions, n^2 p, jaccard1912
    beta_div,      jaccard_nestedness,        proportions, n^2 p, baselga2012a
    beta_div,      jaccard_turnover,          proportions, n^2 p, baselga2012a
    beta_div,      jensen,                    proportions, n^2 p, endres2003
    beta_div,      jsd,                       proportions, n^2 p, lin1991
    beta_div,      kulczynski,                abundances,  n^2 p, kulczynski1927
    beta_div,      lorentzian,                abundances,  n^2 p, cha2007
    beta_div,      mahalanobis_distance,      abundances,  n^2 p, mahalanobis1936
    beta_div,      manhattan,                 abundances,  n^2 p, krause1987
    beta_div,      matusita,                  proportions, n^2 p, matusita1955
    beta_div,      minkowski,                 abundances,  n^2 p, minkowski1896
    beta_div,      morisita,                  counts,      n^2 p, morisita1959
    beta_div,      motyka,                    abundances,  n^2 p, motyka1947
    beta_div,      mountford,                 proportions, n^2 p, mountford1962
    beta_div,      normalized_unifrac,        proportions, n^2 p, lozupone2007
    beta_div,      ochiai,                    proportions, n^2 p, ochiai1957
    beta_div,      philr_distance,            abundances,  n^2 p, silverman2017
    beta_div,      psym_chisq,                proportions, n^2 p, cha2007
    beta_div,      raup_crick,                proportions, n^2 p, raup1979 chase2011
    beta_div,      robust_aitchison,          proportions, n^2 p, martino2019a
    beta_div,      soergel_gradient,          abundances,  n^2 p, baselga2013
    beta_div,      soergel_balanced,          abundances,  n^2 p, baselga2013
    beta_div,      sorensen_turnover,         proportions, n^2 p, baselga2010
    beta_div,      soergel,                   abundances,  n^2 p, cha2007
    beta_div,      sorensen_nestedness,       proportions, n^2 p, baselga2010
    beta_div,      squared_chisq,             proportions, n^2 p, cha2007
    beta_div,      squared_chord,             proportions, n^2 p, legendre2012
    beta_div,      squared_euclidean,         abundances,  n^2 p, legendre2012
    beta_div,      topsoe,                    proportions, n^2 p, topsoe2000
    beta_div,      unweighted_unifrac,        proportions, n^2 p, lozupone2005
    beta_div,      variance_adjusted_unifrac, abundances,  n^2 p, chang2011
    beta_div,      wave_hedges,               abundances,  n^2 p, cha2007
    beta_div,      weighted_unifrac,          proportions, n^2 p, lozupone2007
    normalize,     percent,                   proportions, n p, 
    normalize,     chord,                     proportions, n p, orloci1967
    normalize,     hellinger,                 proportions, n p, rao1995
    normalize,     binary,                    proportions, n p, 
    normalize,     clr,                       proportions, n p, aitchison1986
    normalize,     rclr,                      proportions, n p, martino2019a
    normalize,     log,                       proportions, n p, 
    normalize,     chisq,                     abundances,  n p, legendre2001
    normalize,     css,                       proportions, n p, paulson2013
    normalize,     tmm,                       abundances,  n p, robinson2010b
    normalize,     rle,                       abundances,  n p, anders2010
    normalize,     rle_poscounts,             abundances,  n p, love2014
    normalize,     gmpr,                      abundances,  n^2 p, chen2018
    replace_zeros, mult,                      proportions, n p, martinfernandez2003
    replace_zeros, czm,                       proportions, n p, martinfernandez2015
    replace_zeros, gbm,                       proportions, n p, martinfernandez2015
    replace_zeros, sq,                        proportions, n p, martinfernandez2015
    replace_zeros, bl,                        proportions, n p, martinfernandez2015
    batch_correct, mmuphin,                   abundances,  n p, ma2022
    batch_correct, combat,                    abundances,  n p, johnson2007
    batch_correct, combat_seq,                counts,      n p, zhang2020
    batch_correct, conqur,                    counts,      n p, ling2022
    batch_correct, percentile_norm,           proportions, n p, gibbons2018
    feature_assoc, vlr,                       proportions, n p^2, aitchison1986 lovell2015
    feature_assoc, rho_p,                     proportions, n p^2, erb2016 lovell2015
    feature_assoc, phi_s,                     proportions, n p^2, lovell2015
    feature_assoc, sparcc,                    abundances,  n p^2, friedman2012
    feature_assoc, spiec_easi_mb,             proportions, n p^2, kurtz2015
    feature_assoc, spiec_easi_glasso,         proportions, n p^3, kurtz2015
    feature_assoc, secom_pearson,             abundances,  n p^2, lin2022
    feature_assoc, secom_spearman,            abundances,  n p^2, lin2022
    feature_assoc, secom_dcor,                abundances,  n p^2, lin2022 szekely2007
    feature_assoc, assoc_spearman,            proportions, n p^2, spearman1904
    feature_assoc, assoc_pearson,             proportions, n p^2, pearson1896
    count_ord,     ca,                        abundances,  n p, greenacre2007
    count_ord,     cca,                       abundances,  n p, braak1986
    count_ord,     dca,                       abundances,  n p, hill1980
    count_ord,     dpcoa,                     abundances,  n p, pavoine2004
    count_ord,     lda,                       abundances,  n p^2, fisher1936
    count_ord,     oplsda,                    abundances,  n p, trygg2002
    count_ord,     pca,                       abundances,  n p, pearson1901
    count_ord,     plsda,                     abundances,  n p, barker2003
    count_ord,     rda,                       abundances,  n p, rao1964
    count_ord,     rpca,                      proportions, n p, martino2019a
    count_ord,     rpca_phylo,                proportions, n p, martino2022
    count_ord,     splsda,                    abundances,  n p, cao2011
    da_test,       ancom,                     proportions, n p^2, mandal2015
    da_test,       ancombc,                   abundances,  n p, lin2020
    da_test,       ancombc2,                  abundances,  n p, lin2024
    da_test,       dirmult_ttest,             counts,      n p, fernandes2013 fernandes2014
    da_test,       dirmult_lm,                counts,      n p, mcgovern2026
    da_test,       da_wilcoxon,               proportions, n p, 
    da_test,       da_ttest,                  proportions, n p, 
    da_test,       da_lm,                     proportions, n p, 
    da_test,       fastancom,                 proportions, n p^2, zhou2022a
    da_test,       linda,                     abundances,  n p, zhou2022b
    da_test,       maaslin2,                  proportions, n p, mallick2021
    da_test,       maaslin3,                  counts,      n p, nickols2026
    da_test,       deseq2,                    counts,      n p, love2014
    da_test,       deseq2_lrt,                counts,      n p, love2014
    da_test,       limma_voom,                counts,      n p, law2014
    da_test,       limma,                     proportions, n p, smyth2004
    da_test,       edger,                     counts,      n p, chen2025
    da_test,       edger_lrt,                 counts,      n p, mccarthy2012
    da_test,       edger_exact,               counts,      n p, robinson2008
    da_test,       lefse,                     abundances,  n p, segata2011
    da_test,       indicator_species,         counts,      n p, dufrene1997 decaceres2010
    da_test,       metagenomeseq,             counts,      n p, paulson2013
    da_test,       metagenomeseq_zig,         counts,      n p, paulson2013
    da_test,       corncob,                   counts,      n p, martin2020
    da_test,       rademu,                    counts,      n p^3, clausen2026
    dist_ord,      capda,                     distances,   n^2, anderson2003
    dist_ord,      capscale,                  distances,   n^3, legendre1999
    dist_ord,      dbrda,                     distances,   n^2, mcardle2001 legendre1999
    dist_ord,      diffusion_map,             distances,   n, coifman2006
    dist_ord,      isomap,                    distances,   n^2, tenenbaum2000
    dist_ord,      largevis,                  distances,   n, tang2016
    dist_ord,      mds,                       distances,   n^2, leeuw1977
    dist_ord,      nmds,                      distances,   n^2, kruskal1964
    dist_ord,      pacmap,                    distances,   n, wang2021
    dist_ord,      pcoa,                      distances,   n^2, gower1966
    dist_ord,      phate,                     distances,   n^3, moon2019
    dist_ord,      tsne,                      distances,   n^2, maaten2008
    dist_ord,      umap,                      distances,   n, mcinnes2018
    dist_test,     anosim,                    distances,   n^2, clarke1993a
    dist_test,     mantel,                    distances,   n^2, mantel1967
    dist_test,     mantel_partial,            distances,   n^2, smouse1986
    dist_test,     mirkat,                    distances,   n^3, zhao2015
    dist_test,     mrpp,                      distances,   n^2, mielke1976
    dist_test,     permanova,                 distances,   n^2, anderson2001 mcardle2001
    dist_test,     permdisp,                  distances,   n^2, anderson2006a
    alpha_test,    alpha_wilcoxon,            values,      n, hollander2014
    alpha_test,    alpha_kruskal,             values,      n, kruskal1952 dunn1964
    alpha_test,    alpha_ttest,               values,      n, 
    alpha_test,    alpha_lm,                  values,      n, kuznetsova2017
    alpha_test,    alpha_gam,                 values,      n, wood2011 wood2017
    alpha_test,    alpha_clme,                values,      n, jelsema2016 farnan2014
    alpha_test,    alpha_cor,                 values,      n, 
  " )



# The columns that every lister adds to its registry's own, for `wrapper`'s
# methods `ids`:
#
#   input, cost, citation  From METHOD_INFO.
#   continuous   Whether the method takes a numeric variable to test or
#                constrain by (`groups` of class numeric or any, in the
#                schema; a test registry's `groups` column).
#   covariates   Whether it adjusts for covariates (`design` "model").
#   blocked      Whether it takes blocks of samples: permutations within
#                `strata`, or `subjects`.
#   random       Random effects in its `formula`: "none", "intercept" or
#                "slopes" (the schema's `model`).
#   draws        Whether it takes permutations, draws or bootstraps, which
#                its run time grows with linearly.
#   cpus         Whether it takes `cpus`.
#   tier, use_when  From METHOD_GUIDE (R/method_guide.r).
method_info_cols <- function (df, wrapper) {

  info <- METHOD_INFO[METHOD_INFO$wrapper == wrapper, , drop = FALSE]
  i    <- match(df$id, info$id)
  from <- WRAPPER_REGISTRY[[wrapper]]
  design <- if (is.null(df$design)) rep('none', nrow(df)) else df$design
  groups <- if (is.null(df$groups)) rep(NA_character_, nrow(df)) else df$groups

  # The computed columns depend only on the functions, so each method's
  # are worked out once per session.
  key    <- paste('info', wrapper, df$id, design, groups)
  cached <- lapply(key, function (k) SCHEMA_CACHE[[k]])
  if (any(miss <- vapply(cached, is.null, logical(1)))) {
    new <- method_info_computed(df[miss, , drop = FALSE], from, design[miss], groups[miss])
    for (j in seq_len(nrow(new))) SCHEMA_CACHE[[key[miss][[j]]]] <- new[j, , drop = FALSE]
    cached <- lapply(key, function (k) SCHEMA_CACHE[[k]])
  }
  comp <- do.call(rbind, cached)

  df$input      <- info$input[i]
  df$continuous <- comp$continuous
  df$covariates <- comp$covariates
  df$blocked    <- comp$blocked
  df$random     <- comp$random
  df$cost       <- info$cost[i]
  df$draws      <- comp$draws
  df$cpus       <- comp$cpus
  df$citation   <- ifelse(is.na(info$citation[i]), '', info$citation[i])

  guide <- METHOD_GUIDE[METHOD_GUIDE$wrapper == wrapper, , drop = FALSE]
  j     <- match(df$id, guide$id)
  df$tier     <- guide$tier[j]
  df$use_when <- guide$use_when[j]
  df
}


# The columns method_info_cols() reads from the functions and the schema.
method_info_computed <- function (df, from, design, groups, spec_of = schema_spec) {

  fn   <- vapply(df$id, function (id) registry_fn(from, id), '', USE.NAMES = FALSE)
  fmls <- lapply(fn, function (f) if (is.na(f)) character(0) else names(formals(get(f, ENV))))
  spec <- function (f, arg) if (is.na(f) || !arg %in% names(formals(get(f, ENV)))) NULL else spec_of(f, arg)

  continuous <- mapply(function (f, d, g) {
    if (d == 'none') return (FALSE)
    if (!is.na(g)) return (grepl('numeric', g, fixed = TRUE))
    s <- spec(f, 'groups')
    !is.null(s) && !identical(s$class, 'categorical')
  }, fn, design, groups, USE.NAMES = FALSE)

  random <- vapply(fn, function (f) {
    s <- spec(f, 'formula')
    if (is.null(s$model$random)) 'none' else s$model$random
  }, '', USE.NAMES = FALSE)

  draws <- vapply(fmls, function (p)
    any(c('permutations', 'n_draws', 'n_bootstraps', 'times', 'n_starts') %in% p), logical(1))

  data.frame(
    continuous = continuous,
    covariates = design == 'model',
    blocked    = vapply(fmls, function (p) any(c('strata', 'subjects') %in% p), logical(1)),
    random     = random,
    draws      = draws,
    cpus       = vapply(fmls, function (p) 'cpus' %in% p, logical(1)),
    stringsAsFactors = FALSE )
}

METHOD_INFO_COLS <- c('input', 'continuous', 'covariates', 'blocked', 'random',
                      'cost', 'draws', 'cpus', 'citation', 'tier', 'use_when')

# Each wrapper's registry, as the schema names it.
WRAPPER_REGISTRY <- c(
  alpha_div = 'metrics:alpha', beta_div = 'metrics:beta', normalize = 'norms',
  replace_zeros = 'zero_replacements', batch_correct = 'batch_corrections',
  feature_assoc = 'feature_assocs', dist_ord = 'dist_ords', count_ord = 'count_ords',
  dist_test = 'dist_tests', alpha_test = 'alpha_tests', da_test = 'da_tests' )
