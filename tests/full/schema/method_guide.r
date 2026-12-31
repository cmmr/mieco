# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit



#------------------------------------------------------------------------------
# For a newcomer choosing a method: each registered method's tier and one
# sentence on when to use it (plans/fn_schema.md, Part B). Approved by the
# owner on 2026-12-03, as proposed on the review page (the reasons for each
# tier are there and in the plan). method_info_cols() adds them to every
# lister; tests/full/{build,validation}/test-method_info.r checks that every method has both.
#
#   tier      'recommended': a good first choice, widely used and well
#             understood; 'standard': established, for when its particular
#             property is wanted; 'specialist': for a particular question,
#             or kept for comparison with other software and older studies.
#   use_when  One plain sentence: what the method is for.
#------------------------------------------------------------------------------
guide_row <- function (wrapper, id, tier, use_when)
  list(wrapper = wrapper, id = id, tier = tier, use_when = use_when)

METHOD_GUIDE <- list(

  # alpha_div
  guide_row('alpha_div', 'faith', 'recommended', "Measure richness as the total branch length of a phylogeny that a sample's features span."),
  guide_row('alpha_div', 'hill', 'recommended', "Compare samples on one scale of effective numbers, from richness (q = 0) to the dominant features only (q = 2)."),
  guide_row('alpha_div', 'observed', 'recommended', "Count how many features each sample has, the simplest measure of richness."),
  guide_row('alpha_div', 'shannon', 'recommended', "Measure diversity counting both how many features there are and how evenly they are spread."),
  guide_row('alpha_div', 'simpson', 'recommended', "Measure diversity as the chance that two reads drawn at random belong to different features, weighting the common ones."),
  guide_row('alpha_div', 'ace', 'standard', "Estimate total richness from the rare features, as an alternative to Chao1."),
  guide_row('alpha_div', 'berger', 'standard', "Measure dominance as the share of the most abundant feature."),
  guide_row('alpha_div', 'chao1', 'standard', "Estimate total richness including unseen features, when singletons are counted reliably (not after denoising)."),
  guide_row('alpha_div', 'dominance', 'standard', "Measure dominance as the chance that two reads drawn at random belong to the same feature."),
  guide_row('alpha_div', 'goods_coverage', 'standard', "Check how completely each sample was sequenced before comparing diversity."),
  guide_row('alpha_div', 'hill_phylo', 'standard', "Compare phylogenetic diversity as effective numbers of lineages, across orders q."),
  guide_row('alpha_div', 'inv_simpson', 'standard', "Express Simpson diversity as an effective number of equally common features."),
  guide_row('alpha_div', 'mntd', 'standard', "Measure how closely related each feature is to its nearest relative in the sample."),
  guide_row('alpha_div', 'mpd', 'standard', "Measure how distantly related a sample's features are, on average, on a phylogeny."),
  guide_row('alpha_div', 'pielou', 'standard', "Measure how evenly reads are spread over the observed features, apart from how many there are."),
  guide_row('alpha_div', 'simpson_evenness', 'standard', "Measure evenness as inverse Simpson diversity divided by richness."),
  guide_row('alpha_div', 'weighted_mpd', 'standard', "Measure phylogenetic diversity weighted by abundance (Rao's quadratic entropy)."),
  guide_row('alpha_div', 'brillouin', 'specialist', "Measure diversity of a fully censused collection, where every individual was counted."),
  guide_row('alpha_div', 'bwpd', 'specialist', "Measure phylogenetic diversity weighted by how balanced each branch's abundances are."),
  guide_row('alpha_div', 'fisher', 'specialist', "Estimate diversity with Fisher's log-series model, as in older ecological surveys."),
  guide_row('alpha_div', 'gini', 'specialist', "Measure inequality of abundances, with the Gini index known from economics."),
  guide_row('alpha_div', 'heip', 'specialist', "Measure evenness by Heip's index, which stays sensitive when few features are present."),
  guide_row('alpha_div', 'margalef', 'specialist', "Compare richness corrected for sample size by a logarithm, as in classical ecology."),
  guide_row('alpha_div', 'mcintosh', 'specialist', "Measure diversity by McIntosh's Euclidean index, for comparison with studies that report it."),
  guide_row('alpha_div', 'mcintosh_evenness', 'specialist', "Measure evenness by McIntosh's index, for comparison with studies that report it."),
  guide_row('alpha_div', 'menhinick', 'specialist', "Compare richness corrected for sample size by a square root, as in classical ecology."),
  guide_row('alpha_div', 'renyi', 'specialist', "Report diversity as Renyi entropy of a chosen order, when a study needs the entropy scale."),
  guide_row('alpha_div', 'shannon_phylo', 'specialist', "Measure phylogenetic entropy, Shannon's index over the branches of a tree."),
  guide_row('alpha_div', 'squares', 'specialist', "Estimate total richness with Alroy's squares estimator, which handles uneven samples better than Chao1."),
  guide_row('alpha_div', 'strong', 'specialist', "Measure dominance as the largest gap between the observed and an even distribution."),
  guide_row('alpha_div', 'tsallis', 'specialist', "Report diversity as Tsallis entropy of a chosen order, when a study needs it."),
  guide_row('alpha_div', 'weighted_mntd', 'specialist', "Measure abundance-weighted nearest-relative distances, for community assembly analyses."),

  # beta_div
  guide_row('beta_div', 'aitchison', 'recommended', "Compare compositions by their log ratios, so that sequencing depth and closure don't matter."),
  guide_row('beta_div', 'bray', 'recommended', "Compare samples' compositions by abundance, the most common choice in microbial ecology."),
  guide_row('beta_div', 'jaccard', 'recommended', "Compare samples by which features they share, ignoring abundance."),
  guide_row('beta_div', 'unweighted_unifrac', 'recommended', "Compare samples by the phylogenetic branches they share, ignoring abundance."),
  guide_row('beta_div', 'weighted_unifrac', 'recommended', "Compare samples by phylogenetic branches weighted by abundance."),
  guide_row('beta_div', 'canberra', 'standard', "Compare samples giving rare features as much weight as common ones."),
  guide_row('beta_div', 'chisq_distance', 'standard', "Measure the chi-square distance that correspondence analysis preserves."),
  guide_row('beta_div', 'chord', 'standard', "Compare samples' profiles regardless of their totals."),
  guide_row('beta_div', 'euclidean', 'standard', "Measure straight-line distances on a table already transformed (for example clr or Hellinger)."),
  guide_row('beta_div', 'generalized_unifrac', 'standard', "Balance between unweighted and weighted UniFrac, giving moderately abundant lineages more weight."),
  guide_row('beta_div', 'gower', 'standard', "Compare samples with each feature rescaled to its range."),
  guide_row('beta_div', 'hellinger', 'standard', "Compare compositions after a square-root transform, which damps the most abundant features."),
  guide_row('beta_div', 'horn', 'standard', "Compare compositions with the Morisita-Horn index, little affected by sampling depth."),
  guide_row('beta_div', 'jensen', 'standard', "Use the square root of the Jensen-Shannon divergence, a true metric."),
  guide_row('beta_div', 'jsd', 'standard', "Compare samples' relative abundance profiles as probability distributions."),
  guide_row('beta_div', 'kulczynski', 'standard', "Compare compositions with Kulczynski's quantitative index, which works well on gradients."),
  guide_row('beta_div', 'manhattan', 'standard', "Sum the absolute differences between samples' values."),
  guide_row('beta_div', 'normalized_unifrac', 'standard', "Use weighted UniFrac scaled to lie between 0 and 1."),
  guide_row('beta_div', 'ochiai', 'standard', "Compare samples by shared features with the Ochiai (cosine) index."),
  guide_row('beta_div', 'robust_aitchison', 'standard', "Compare compositions by log ratios of the non-zero values only, for sparse tables."),
  guide_row('beta_div', 'soergel', 'standard', "Compare compositions with the Ruzicka index, the quantitative Jaccard."),
  guide_row('beta_div', 'sorensen', 'standard', "Compare samples by shared features, counting shared ones twice (Dice-Sorensen)."),
  guide_row('beta_div', 'alt_gower', 'specialist', "Use Anderson's modified Gower distance on log-transformed abundances."),
  guide_row('beta_div', 'beta_mntd', 'specialist', "Compare samples by nearest-relative phylogenetic distances, as in Stegen's framework."),
  guide_row('beta_div', 'beta_mpd', 'specialist', "Compare samples by the average phylogenetic distance between their features, for assembly analyses."),
  guide_row('beta_div', 'bhattacharyya', 'specialist', "Compare samples' profiles as probability distributions by Bhattacharyya's distance."),
  guide_row('beta_div', 'binomial_deviance', 'specialist', "Compare samples with a binomial deviance, suited to counts of unequal totals."),
  guide_row('beta_div', 'bray_balanced', 'specialist', "Separate the part of Bray-Curtis due to features that rise in one sample and fall in the other."),
  guide_row('beta_div', 'bray_gradient', 'specialist', "Separate the part of Bray-Curtis due to one sample having more of everything."),
  guide_row('beta_div', 'cao', 'specialist', "Compare samples with Cao's index, designed for strongly uneven abundances."),
  guide_row('beta_div', 'chao_jaccard', 'specialist', "Compare samples by shared features, correcting for shared features not yet seen."),
  guide_row('beta_div', 'chebyshev', 'specialist', "Measure the largest single-feature difference between samples."),
  guide_row('beta_div', 'clark', 'specialist', "Compare samples with Clark's coefficient of divergence."),
  guide_row('beta_div', 'divergence', 'specialist', "Use the divergence distance of the information-theory literature."),
  guide_row('beta_div', 'hamming', 'specialist', "Count the features present in one sample but not the other."),
  guide_row('beta_div', 'jaccard_nestedness', 'specialist', "Separate how much of the difference comes from one sample holding a subset of the other's features."),
  guide_row('beta_div', 'jaccard_turnover', 'specialist', "Separate how much of the difference between samples is replacement of features (turnover)."),
  guide_row('beta_div', 'lorentzian', 'specialist', "Compare samples with the Lorentzian distance from the distance-measure literature."),
  guide_row('beta_div', 'mahalanobis_distance', 'specialist', "Measure distances that account for correlated features, with more samples than features."),
  guide_row('beta_div', 'matusita', 'specialist', "Compare profiles with Matusita's distance, related to Hellinger's."),
  guide_row('beta_div', 'minkowski', 'specialist', "Use a Minkowski distance of a chosen power, generalising Manhattan and Euclidean."),
  guide_row('beta_div', 'morisita', 'specialist', "Compare samples with Morisita's overlap index on raw counts."),
  guide_row('beta_div', 'motyka', 'specialist', "Compare samples with Motyka's index, half the quantitative Sorensen."),
  guide_row('beta_div', 'mountford', 'specialist', "Compare presence and absence with Mountford's index, robust to differing sample sizes."),
  guide_row('beta_div', 'philr_distance', 'specialist', "Compare compositions in phylogenetic balances (PhILR), a tree-aware log-ratio distance."),
  guide_row('beta_div', 'psym_chisq', 'specialist', "Compare samples with the probabilistic symmetric chi-square distance."),
  guide_row('beta_div', 'raup_crick', 'specialist', "Ask whether two samples share more or fewer features than chance would give."),
  guide_row('beta_div', 'soergel_balanced', 'specialist', "Separate the balanced-variation part of the Ruzicka dissimilarity."),
  guide_row('beta_div', 'soergel_gradient', 'specialist', "Separate the abundance-gradient part of the Ruzicka dissimilarity."),
  guide_row('beta_div', 'sorensen_nestedness', 'specialist', "Separate how much of the difference comes from one sample holding a subset of the other's features."),
  guide_row('beta_div', 'sorensen_turnover', 'specialist', "Separate how much of the difference between samples is replacement of features (turnover)."),
  guide_row('beta_div', 'squared_chisq', 'specialist', "Compare samples with the squared chi-square distance."),
  guide_row('beta_div', 'squared_chord', 'specialist', "Use the squared chord distance, common in palynology."),
  guide_row('beta_div', 'squared_euclidean', 'specialist', "Use squared Euclidean distances, as some methods expect."),
  guide_row('beta_div', 'topsoe', 'specialist', "Compare profiles with Topsoe's symmetric divergence."),
  guide_row('beta_div', 'variance_adjusted_unifrac', 'specialist', "Use weighted UniFrac with each branch weighted by its sampling variance."),
  guide_row('beta_div', 'wave_hedges', 'specialist', "Compare samples with the Wave Hedges distance from the distance-measure literature."),
  guide_row('beta_div', 'weighted_beta_mntd', 'specialist', "Compute abundance-weighted beta MNTD, the input to beta NTI."),
  guide_row('beta_div', 'weighted_beta_mpd', 'specialist', "Compare samples by abundance-weighted phylogenetic distances between their features."),

  # normalize
  guide_row('normalize', 'clr', 'recommended', "Take centred log ratios, the standard transform for compositional analyses."),
  guide_row('normalize', 'percent', 'recommended', "Turn counts into relative abundances, so samples of different depths can be compared."),
  guide_row('normalize', 'binary', 'standard', "Reduce counts to presence and absence."),
  guide_row('normalize', 'chord', 'standard', "Scale each sample to unit length before linear methods."),
  guide_row('normalize', 'css', 'standard', "Scale samples by cumulative-sum scaling (metagenomeSeq), robust to a few dominant features."),
  guide_row('normalize', 'hellinger', 'standard', "Take square roots of relative abundances before linear methods such as PCA or RDA."),
  guide_row('normalize', 'log', 'standard', "Take logs of relative abundances, with a pseudocount for zeros."),
  guide_row('normalize', 'rclr', 'standard', "Take centred log ratios of the non-zero values only, for sparse tables (as robust Aitchison PCA does)."),
  guide_row('normalize', 'rle', 'standard', "Scale samples by DESeq2's median of ratios, when no feature has zeros in every sample."),
  guide_row('normalize', 'rle_poscounts', 'standard', "Scale samples by DESeq2's median of ratios over positive counts, which tolerates zeros."),
  guide_row('normalize', 'tmm', 'standard', "Scale samples by trimmed means of log ratios (edgeR's TMM)."),
  guide_row('normalize', 'chisq', 'specialist', "Apply the chi-square transform, so Euclidean methods reproduce correspondence analysis."),
  guide_row('normalize', 'gmpr', 'specialist', "Scale samples by geometric means of pairwise ratios, designed for zero-heavy microbiome tables."),

  # replace_zeros
  guide_row('replace_zeros', 'gbm', 'recommended', "Replace zeros before log ratios with a Bayesian-multiplicative estimate (the usual zCompositions choice)."),
  guide_row('replace_zeros', 'czm', 'standard', "Replace zeros with a fraction of a detection limit."),
  guide_row('replace_zeros', 'mult', 'standard', "Replace zeros with a small fixed proportion, keeping the other ratios unchanged."),
  guide_row('replace_zeros', 'bl', 'specialist', "Replace zeros with Bayes-Laplace estimates, for very sparse features."),
  guide_row('replace_zeros', 'sq', 'specialist', "Replace zeros with the square-root Bayesian-multiplicative estimate."),

  # batch_correct
  guide_row('batch_correct', 'conqur', 'recommended', "Remove batch effects from counts while keeping their zeros and distributions (quantile regression)."),
  guide_row('batch_correct', 'mmuphin', 'recommended', "Remove study or batch effects from microbiome tables before pooling them (meta-analysis)."),
  guide_row('batch_correct', 'combat', 'standard', "Remove batch effects from continuous values, such as log-transformed abundances."),
  guide_row('batch_correct', 'combat_seq', 'standard', "Remove batch effects from counts with a negative binomial model."),
  guide_row('batch_correct', 'percentile_norm', 'specialist', "Pool case-control studies without a model, as percentiles of each study's own controls, for a rank test of cases against controls."),

  # feature_assoc
  guide_row('feature_assoc', 'sparcc', 'recommended', "Estimate correlations between features' underlying abundances from relative data."),
  guide_row('feature_assoc', 'spiec_easi_mb', 'recommended', "Build a sparse network of direct associations between features (neighbourhood selection)."),
  guide_row('feature_assoc', 'assoc_spearman', 'standard', "Build the common Spearman co-occurrence network, with a p-value for every pair (Hmisc's rcorr() recipe)."),
  guide_row('feature_assoc', 'rho_p', 'standard', "Find features whose ratio stays constant across samples (proportionality)."),
  guide_row('feature_assoc', 'secom_pearson', 'standard', "Estimate correlations after removing each sample's sequencing bias (SECOM)."),
  guide_row('feature_assoc', 'spiec_easi_glasso', 'standard', "Build a sparse network of direct associations with the graphical lasso."),
  guide_row('feature_assoc', 'assoc_pearson', 'specialist', "Correlate features' clr-transformed values with Pearson's r and a p-value for every pair."),
  guide_row('feature_assoc', 'phi_s', 'specialist', "Measure proportionality with the symmetric phi statistic."),
  guide_row('feature_assoc', 'secom_dcor', 'specialist', "Detect nonlinear dependence between features after removing sequencing biases (SECOM)."),
  guide_row('feature_assoc', 'secom_spearman', 'specialist', "Estimate rank correlations after removing sequencing biases (SECOM)."),
  guide_row('feature_assoc', 'vlr', 'specialist', "Measure how much each pair of features' log ratio varies."),

  # dist_ord
  guide_row('dist_ord', 'dbrda', 'recommended', "Show how much of the distances metadata explain, on axes constrained by them."),
  guide_row('dist_ord', 'nmds', 'recommended', "Show samples so that their rank order of distances is preserved, for any distance."),
  guide_row('dist_ord', 'pcoa', 'recommended', "Show samples in a few axes that preserve their beta diversity distances."),
  guide_row('dist_ord', 'capda', 'standard', "Find axes of distances that best separate known groups, and test the separation."),
  guide_row('dist_ord', 'capscale', 'standard', "Run a constrained ordination of distances, as vegan's capscale()."),
  guide_row('dist_ord', 'mds', 'standard', "Show samples with metric MDS (SMACOF), keeping the distances themselves."),
  guide_row('dist_ord', 'tsne', 'standard', "Show local clusters of samples in two dimensions, for exploration only."),
  guide_row('dist_ord', 'umap', 'standard', "Show clusters and some global structure in two dimensions, for exploration."),
  guide_row('dist_ord', 'diffusion_map', 'specialist', "Show samples along continuous trajectories, such as development over time."),
  guide_row('dist_ord', 'isomap', 'specialist', "Show samples along a curved gradient, by distances along their neighbour graph."),
  guide_row('dist_ord', 'largevis', 'specialist', "Show clusters in two dimensions as earlier work with LargeVis did; UMAP has replaced it."),
  guide_row('dist_ord', 'pacmap', 'specialist', "Show both local and global structure in two dimensions, for exploration."),
  guide_row('dist_ord', 'phate', 'specialist', "Show branching trajectories and gradients in two dimensions, with noise smoothed away."),

  # count_ord
  guide_row('count_ord', 'pca', 'recommended', "Show the main axes of variation in a transformed table, such as clr (Aitchison PCA), with biplots."),
  guide_row('count_ord', 'rda', 'recommended', "Show how much of the table metadata explain, on axes constrained by them."),
  guide_row('count_ord', 'rpca', 'recommended', "Show compositional variation in sparse tables, with feature loadings (robust Aitchison PCA)."),
  guide_row('count_ord', 'ca', 'standard', "Show samples and features together along unimodal gradients."),
  guide_row('count_ord', 'dca', 'specialist', "Measure how long the main gradient is, to choose between linear and unimodal methods."),
  guide_row('count_ord', 'cca', 'standard', "Relate a count table to environmental variables along unimodal gradients."),
  guide_row('count_ord', 'lda', 'standard', "Find the linear combinations of features that best separate groups, with more samples than features."),
  guide_row('count_ord', 'plsda', 'standard', "Find axes of the features that separate known groups, for classification."),
  guide_row('count_ord', 'splsda', 'standard', "Find a few features whose axes separate known groups."),
  guide_row('count_ord', 'dpcoa', 'specialist', "Show samples and phylogenetic lineages together (double principal coordinates)."),
  guide_row('count_ord', 'oplsda', 'specialist', "Separate two groups with one predictive axis and remove variation unrelated to them."),
  guide_row('count_ord', 'rpca_phylo', 'specialist', "Run robust Aitchison PCA on phylogenetically summed counts."),

  # dist_test
  guide_row('dist_test', 'permanova', 'recommended', "Test whether groups or variables explain differences in beta diversity."),
  guide_row('dist_test', 'permdisp', 'recommended', "Test whether groups differ in how spread out their samples are, to read PERMANOVA correctly."),
  guide_row('dist_test', 'anosim', 'standard', "Test whether distances within groups are smaller than between them, by ranks."),
  guide_row('dist_test', 'mantel', 'standard', "Test whether two distance matrices are correlated, such as community and geographic distances."),
  guide_row('dist_test', 'mantel_partial', 'standard', "Test a correlation between distances while controlling for a third distance matrix."),
  guide_row('dist_test', 'mrpp', 'standard', "Test whether groups are more homogeneous than random, by mean within-group distances."),
  guide_row('dist_test', 'mirkat', 'specialist', "Test an outcome against several distance matrices at once, with covariates (kernel association test)."),

  # alpha_test
  guide_row('alpha_test', 'alpha_kruskal', 'recommended', "Compare alpha diversity among three or more groups without assuming normality."),
  guide_row('alpha_test', 'alpha_lm', 'recommended', "Model alpha diversity with several variables, covariates, or repeated measures."),
  guide_row('alpha_test', 'alpha_wilcoxon', 'recommended', "Compare alpha diversity between two groups without assuming normality."),
  guide_row('alpha_test', 'alpha_cor', 'standard', "Test whether alpha diversity rises or falls with a numeric variable."),
  guide_row('alpha_test', 'alpha_gam', 'standard', "Fit smooth curves of alpha diversity over time or a gradient, their smoothness chosen from the data (mgcv)."),
  guide_row('alpha_test', 'alpha_ttest', 'standard', "Compare mean alpha diversity between two groups."),
  guide_row('alpha_test', 'alpha_clme', 'specialist', "Test whether alpha diversity rises, falls or peaks across ordered groups, such as doses or stages (one-sided, CLME)."),

  # da_test
  guide_row('da_test', 'ancombc2', 'recommended', "Find differentially abundant features with bias correction, covariates and repeated measures."),
  guide_row('da_test', 'da_lm', 'recommended', "Fit a linear model to each feature's transformed values, with covariates or random effects."),
  guide_row('da_test', 'da_wilcoxon', 'recommended', "Compare each feature between two groups with a simple rank test of transformed values."),
  guide_row('da_test', 'linda', 'recommended', "Find differentially abundant features fast with linear models of log ratios, with random effects."),
  guide_row('da_test', 'maaslin2', 'recommended', "Find features associated with several metadata variables at once."),
  guide_row('da_test', 'ancom', 'standard', "Find features whose log ratios to most others differ between groups, without effect sizes."),
  guide_row('da_test', 'ancombc', 'standard', "Find differentially abundant features with bias correction (the original ANCOM-BC)."),
  guide_row('da_test', 'corncob', 'standard', "Test each feature's counts for differences in abundance and in variability, with beta-binomial models."),
  guide_row('da_test', 'da_ttest', 'standard', "Compare each feature's mean transformed value between two groups."),
  guide_row('da_test', 'deseq2', 'standard', "Test raw counts with negative binomial models, as in RNA-seq."),
  guide_row('da_test', 'dirmult_lm', 'standard', "Model features with Dirichlet-multinomial uncertainty and a scale model (ALDEx3)."),
  guide_row('da_test', 'dirmult_ttest', 'standard', "Compare two groups while accounting for sampling uncertainty (ALDEx2-style)."),
  guide_row('da_test', 'edger', 'standard', "Test raw counts with negative binomial quasi-likelihood models."),
  guide_row('da_test', 'fastancom', 'standard', "Run ANCOM quickly on large tables, with log fold changes."),
  guide_row('da_test', 'indicator_species', 'standard', "Find features characteristic of a group or combination of groups."),
  guide_row('da_test', 'lefse', 'standard', "Find biomarkers that distinguish classes and rank them by effect size (LDA score)."),
  guide_row('da_test', 'limma', 'standard', "Test transformed values with moderated t-tests, stable with few samples."),
  guide_row('da_test', 'limma_voom', 'standard', "Test counts with linear models weighted by their mean-variance trend."),
  guide_row('da_test', 'maaslin3', 'standard', "Find associations with both abundance and prevalence of each feature."),
  guide_row('da_test', 'deseq2_lrt', 'specialist', "Test whether a whole term of a negative binomial model matters, with likelihood ratios."),
  guide_row('da_test', 'edger_exact', 'specialist', "Compare two groups of counts with edgeR's exact test."),
  guide_row('da_test', 'edger_lrt', 'specialist', "Test negative binomial models with likelihood ratio tests."),
  guide_row('da_test', 'metagenomeseq', 'specialist', "Test features with a zero-inflated log-normal model."),
  guide_row('da_test', 'metagenomeseq_zig', 'specialist', "Test features with a zero-inflated Gaussian mixture model."),
  guide_row('da_test', 'rademu', 'specialist', "Estimate fold differences relative to the typical feature, without pseudocounts, with robust score tests (radEmu; slow).")
)
METHOD_GUIDE <- data.frame(
  wrapper  = vapply(METHOD_GUIDE, `[[`, '', 'wrapper'),
  id       = vapply(METHOD_GUIDE, `[[`, '', 'id'),
  tier     = vapply(METHOD_GUIDE, `[[`, '', 'tier'),
  use_when = vapply(METHOD_GUIDE, `[[`, '', 'use_when'),
  stringsAsFactors = FALSE )
rm(guide_row)
