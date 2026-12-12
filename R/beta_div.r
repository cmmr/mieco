# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


# Integer IDs for C code.
BDIV_BHATTACHARYYA <-  1L
BDIV_BRAY          <-  2L
BDIV_CANBERRA      <-  3L
BDIV_CHEBYSHEV     <-  4L
BDIV_CLARK         <-  6L
BDIV_DIVERGENCE    <-  7L
BDIV_EUCLIDEAN     <-  8L
BDIV_GOWER         <-  9L
BDIV_HAMMING       <- 10L
BDIV_HORN          <- 11L
BDIV_JACCARD       <- 12L
BDIV_JSD           <- 13L
BDIV_LORENTZIAN    <- 14L
BDIV_MANHATTAN     <- 15L
BDIV_MINKOWSKI     <- 16L
BDIV_MORISITA      <- 17L
BDIV_MOTYKA        <- 18L
BDIV_OCHIAI        <- 19L
BDIV_SOERGEL       <- 20L
BDIV_SORENSEN      <- 21L
BDIV_SQUARED_CHISQ <- 22L
BDIV_SQUARED_CHORD <- 23L
BDIV_WAVE_HEDGES   <- 24L
BDIV_KULCZYNSKI    <- 33L
BDIV_MOUNTFORD     <- 34L
BDIV_RAUP_CRICK    <- 35L
BDIV_BINOMIAL      <- 36L
BDIV_CHAO_JACCARD  <- 37L
BDIV_CAO           <- 38L
BDIV_MAHALANOBIS   <- 39L
BDIV_ALT_GOWER     <- 40L

U_UNIFRAC <- 1L
W_UNIFRAC <- 2L
N_UNIFRAC <- 3L
G_UNIFRAC <- 4L
V_UNIFRAC <- 5L



#' Beta Diversity Wrapper Function
#' 
#' @inherit documentation
#' @inherit pseudocount_section
#' 
#' @name beta_div
#'        
#' @param counts   A numeric matrix of count data (samples \eqn{\times} features). 
#'        Typically contains absolute abundances (integer counts), though 
#'        proportions are also accepted by some diversity metrics.
#' 
#' @param metric   The name of a beta diversity metric. One of `c('aitchison',
#'   'alt_gower', 'beta_mntd', 'beta_mpd', 'bhattacharyya',
#'   'binomial_deviance', 'bray',
#'   'bray_balanced', 'bray_gradient', 'canberra', 'cao', 'chao_jaccard',
#'   'chebyshev', 'chisq_distance', 'chord', 'clark', 'divergence',
#'   'euclidean', 'generalized_unifrac', 'gower', 'hamming', 'hellinger',
#'   'horn', 'jaccard', 'jaccard_nestedness', 'jaccard_turnover', 'jensen',
#'   'jsd', 'kulczynski', 'lorentzian', 'mahalanobis_distance', 'manhattan',
#'   'matusita', 'minkowski', 'morisita', 'motyka', 'mountford',
#'   'normalized_unifrac', 'ochiai', 'philr_distance', 'psym_chisq',
#'   'raup_crick', 'robust_aitchison', 'soergel', 'soergel_balanced',
#'   'soergel_gradient', 'sorensen', 'sorensen_nestedness',
#'   'sorensen_turnover', 'squared_chisq', 'squared_chord',
#'   'squared_euclidean', 'topsoe', 'unweighted_unifrac',
#'   'variance_adjusted_unifrac', 'wave_hedges', 'weighted_beta_mntd',
#'   'weighted_beta_mpd', 'weighted_unifrac')`. Flexible
#'   matching is supported (see below). Programmatic access via
#'   `list_metrics('beta')`.
#'   
#' @param power   Only used when `metric = 'minkowski'`. Scaling factor for the 
#'        magnitude of differences between communities (\eqn{p}). Default: `1.5`
#' 
#' @param alpha   Only used when `metric = 'generalized_unifrac'`. How much 
#'        weight to give to relative abundances; a value between 0 and 1, 
#'        inclusive. Setting `alpha=1` is equivalent to `normalized_unifrac()`.
#' 
#' @param tree   Only used by phylogeny-aware metrics. A `phylo`-class object 
#'        representing the phylogenetic tree for the OTUs in `counts`. The OTU 
#'        identifiers given by `colnames(counts)` must be present in `tree`. Can 
#'        be omitted if a tree is embedded with the `counts` object or as 
#'        `attr(counts, 'tree')`. For [faith()] and the UniFrac variants other
#'        than [weighted_unifrac()], the result depends on where the tree is
#'        rooted; root an unrooted tree first, e.g. with [root_midpoint()].
#' 
#' @param taxa_dm   For [beta_mpd()], [beta_mntd()], [weighted_beta_mpd()]
#'   and [weighted_beta_mntd()] only: dissimilarities among the taxa,
#'   instead of `tree` (see [beta_mpd()]).
#' 
#' @return A distance matrix: a `dist` object with one distance per pair of
#'   samples (the packed lower triangle), labelled with the sample names, as
#'   [stats::dist()] returns. It is a mieco result of kind `dist`, with
#'   class `c("mieco", "dist")` (see [mieco]), so that `plot()` draws it as
#'   a heatmap (see [dist_plots]); every function for `dist` objects, such
#'   as `as.matrix()`, works on it as before. Each metric's own function,
#'   such as [bray()], returns the same.
#'
#'   Besides `dist`'s `Size`, `Labels`, `Diag` and `Upper`, it has
#'   attributes `method`, the metric's ID (such as `"bray"`), as
#'   [stats::dist()] sets it; with `clust`, `order` (see `clust`); and
#'   `.mieco` (see [mieco]), which holds its title, the metric's display
#'   name (such as `"Bray-Curtis Dissimilarity"`), which ordinations and
#'   tests of the matrix name in theirs; its `norm`, when one was given;
#'   and with `clust`, the clustering method.
#' 
#' 
#' @details
#' 
#' **List of Beta Diversity Metrics**
#' 
#' | Option / Function Name      | Metric Name                                      |
#' | :-------------------------- | :----------------------------------------------- |
#' | `aitchison`                 | Aitchison distance                               |
#' | `alt_gower`                 | Alternative Gower distance                       |
#' | `beta_mntd`                 | Beta mean nearest taxon distance (betaMNTD)      |
#' | `beta_mpd`                  | Beta mean pairwise distance (betaMPD)            |
#' | `bhattacharyya`             | Bhattacharyya distance                           |
#' | `binomial_deviance`         | Binomial deviance dissimilarity                  |
#' | `bray`                      | Bray-Curtis dissimilarity                        |
#' | `bray_balanced`             | Bray-Curtis balanced variation                   |
#' | `bray_gradient`             | Bray-Curtis abundance gradient                   |
#' | `canberra`                  | Canberra distance                                |
#' | `cao`                       | Cao dissimilarity (CYd)                          |
#' | `chao_jaccard`              | Chao-Jaccard dissimilarity                       |
#' | `chebyshev`                 | Chebyshev distance                               |
#' | `chisq_distance`            | Chi-square distance                              |
#' | `chord`                     | Chord distance                                   |
#' | `clark`                     | Clark's divergence distance                      |
#' | `divergence`                | Divergence                                       |
#' | `euclidean`                 | Euclidean distance                               |
#' | `generalized_unifrac`       | Generalized UniFrac (GUniFrac)                   |
#' | `gower`                     | Gower distance                                   |
#' | `hamming`                   | Hamming distance                                 |
#' | `hellinger`                 | Hellinger distance                               |
#' | `horn`                      | Horn-Morisita dissimilarity                      |
#' | `jaccard`                   | Jaccard distance                                 |
#' | `jaccard_nestedness`        | Jaccard nestedness                               |
#' | `jaccard_turnover`          | Jaccard turnover                                 |
#' | `jensen`                    | Jensen-Shannon distance                          |
#' | `jsd`                       | Jesen-Shannon divergence (JSD)                   |
#' | `kulczynski`                | Kulczynski dissimilarity                         |
#' | `lorentzian`                | Lorentzian distance                              |
#' | `mahalanobis_distance`      | Mahalanobis distance                             |
#' | `manhattan`                 | Manhattan distance                               |
#' | `matusita`                  | Matusita distance                                |
#' | `minkowski`                 | Minkowski distance                               |
#' | `morisita`                  | Morisita dissimilarity                           |
#' | `motyka`                    | Motyka dissimilarity                             |
#' | `mountford`                 | Mountford dissimilarity                          |
#' | `normalized_unifrac`        | Normalized Weighted UniFrac                      |
#' | `ochiai`                    | Otsuka-Ochiai dissimilarity                      |
#' | `philr_distance`            | PhILR distance                                   |
#' | `psym_chisq`                | Probabilistic Symmetric Chi-Squared distance     |
#' | `raup_crick`                | Raup-Crick dissimilarity                         |
#' | `soergel`                   | Soergel distance                                 |
#' | `soergel_balanced`          | Ruzicka (Soergel) balanced variation             |
#' | `soergel_gradient`          | Ruzicka (Soergel) abundance gradient             |
#' | `sorensen`                  | Dice-Sorensen dissimilarity                      |
#' | `sorensen_nestedness`       | Sorensen nestedness                              |
#' | `sorensen_turnover`         | Simpson dissimilarity (Sorensen turnover)        |
#' | `squared_chisq`             | Squared Chi-Squared distance                     |
#' | `squared_chord`             | Squared Chord distance                           |
#' | `squared_euclidean`         | Squared Euclidean distance                       |
#' | `topsoe`                    | Topsoe distance                                  |
#' | `unweighted_unifrac`        | Unweighted UniFrac                               |
#' | `variance_adjusted_unifrac` | Variance-Adjusted Weighted UniFrac (VAW-UniFrac) |
#' | `wave_hedges`               | Wave Hedges distance                             |
#' | `weighted_beta_mntd`        | Abundance-weighted beta MNTD                     |
#' | `weighted_beta_mpd`         | Abundance-weighted beta MPD                      |
#' | `weighted_unifrac`          | Weighted UniFrac                                 |
#' 
#' 
#' 
#' **Flexible name matching**
#' 
#' Case insensitive and partial matching. Any runs of non-alpha characters are
#' converted to underscores. E.g. `metric = 'Weighted UniFrac` selects
#' `weighted_unifrac`.
#' 
#' UniFrac names can be shortened to the first letter plus "unifrac". E.g. 
#' `uunifrac`, `w_unifrac`, or `V UniFrac`. These also support partial matching.
#' 
#' Finished code should always use the full primary option name to avoid
#' ambiguity with future additions to the metrics list.
#' 
#' **vegan's `vegdist()`**
#' 
#' Every method of vegan's `vegdist()` has a metric here. Most have the
#' same name; the others are `"jaccard"` (quantitative): [soergel()];
#' `"binomial"`: [binomial_deviance()]; `"chao"`: [chao_jaccard()];
#' `"raup"`: [raup_crick()]; `"altGower"`: [alt_gower()]; `"mahalanobis"`:
#' [mahalanobis_distance()]; `"chisq"`: [chisq_distance()]; and
#' `"robust.aitchison"`: [robust_aitchison()]. vegan's `binary = TRUE` is
#' `norm = 'binary'`, and `vegdist(x, "jaccard", binary = TRUE)` is
#' [jaccard()]. As `metric`, vegan's names `"binomial"`, `"chao"`,
#' `"raup"`, `"altGower"`, `"mahalanobis"`, `"chisq"` and
#' `"robust.aitchison"` find their metrics; `"jaccard"` finds mieco's
#' (binary) [jaccard()].
#' 
#' The turnover / nestedness and balanced / gradient components are
#' Baselga's partition of `sorensen`, `jaccard`, `bray` and `soergel`; see
#' [sorensen_turnover()], [bray_balanced()] and [beta_partition()].
#' 
#' 
#' @export
#' @examples
#'     # Example counts matrix
#'     ex_counts
#'     
#'     # Bray-Curtis distances
#'     dm <- beta_div(ex_counts, 'bray')
#'     dm
#'
#'     # As a heatmap.
#'     plot(dm)
#'     
#'     # Generalized UniFrac distances
#'     beta_div(ex_counts, 'GUniFrac', tree = ex_tree)
#'     
beta_div <- function (
    counts, 
    metric, 
    margin      = 1L, 
    norm        = 'none', 
    pseudocount = 'auto', 
    power       = 1.5, 
    alpha       = 0.5, 
    tree        = NULL, 
    taxa_dm     = NULL, 
    pairs       = NULL, 
    clust       = NULL, 
    cpus        = n_cpus() ) {
  mieco_begin('beta_div')
  
  metric <- match_metric(metric, div = 'beta')
  args   <- mget(metric$params, environment())
  
  do.call(metric$func, args)
}


#' Aitchison distance
#' 
#' Calculates the Euclidean distance between centered log-ratio (CLR) transformed abundances.
#' 
#' @inherit documentation
#' 
#' @family Abundance metrics
#' @seealso `beta_div()`, `vignette('bdiv')`, `vignette('bdiv_guide')`
#' 
#' @details
#' The Aitchison distance is defined as:
#' \deqn{\sqrt{\sum_{i=1}^{n} [(\ln{X_i} - X_L) - (\ln{Y_i} - Y_L)]^2}}
#' 
#' Where:
#' * \eqn{X_i}, \eqn{Y_i} : Absolute counts for the \eqn{i}-th feature.
#' * \eqn{X_L}, \eqn{Y_L} : Mean log of abundances. \eqn{X_L = \frac{1}{n}\sum_{i=1}^{n} \ln{X_i}}.
#' * \eqn{n} : The number of features.
#' 
#' Base R Equivalent: 
#' ```r
#' x <- log((x + pseudocount) / exp(mean(log(x + pseudocount))))
#' y <- log((y + pseudocount) / exp(mean(log(y + pseudocount))))
#' sqrt(sum((x-y)^2)) # Euclidean distance
#' ```
#'  
#' @section Pseudocount:
#' 
#'   Zeros are undefined in the Aitchison (CLR) transformation. If
#'   \code{pseudocount} is \code{"auto"} (the default) and zeros are
#'   detected, the function uses half the smallest value above zero, to two
#'   significant digits (\code{signif(min(x[x > 0]) / 2, 2)}, 0.5 for
#'   counts), and says so in one line (a message of class \code{mieco_auto};
#'   see \code{\link{mieco_conditions}}).
#'   
#'   To choose it yourself, give a value (e.g., \code{1}).
#'   
#'   **Why this matters:** The choice of pseudocount is not neutral; it acts as
#'   a weighting factor that can significantly distort downstream results, 
#'   especially for sparse datasets. See Gloor et al. (2017) and Kaul et al. 
#'   (2017) for open-access discussions on the mathematical implications, or 
#'   Costea et al. (2014) for the impact on community clustering.
#' 
#' @references
#' `r mieco_refs('aitchison1986', 'aitchison1982', 'costea2014', 'gloor2017', 'kaul2017')`
#'
#' @export
#' @examples
#'     aitchison(ex_counts, pseudocount = 1)
aitchison <- function (counts, margin = 1L, pseudocount = 'auto', pairs = NULL, clust = NULL, cpus = n_cpus()) {
  mieco_begin('aitchison')
  
  norm <- 'clr'
  validate_args()
  
  dist_result(.Call(C_beta_div, BDIV_EUCLIDEAN, counts, margin, norm, pairs, cpus, pseudocount, NULL), 'aitchison')
}


#' Bhattacharyya distance
#' 
#' Measures the similarity of two probability distributions.
#' 
#' @inherit documentation
#' @inherit bdiv_percent_normalized
#' 
#' @family Abundance metrics
#' @seealso `beta_div()`, `vignette('bdiv')`, `vignette('bdiv_guide')`
#' 
#' @details
#' The Bhattacharyya distance is defined as:
#' \deqn{-\ln{\sum_{i=1}^{n}\sqrt{P_{i}Q_{i}}}}
#' 
#' Where:
#' * \eqn{P_i}, \eqn{Q_i} : Proportional abundances of the \eqn{i}-th feature.
#' * \eqn{n} : The number of features.
#' 
#' Base R Equivalent: 
#' ```r
#' x <- ex_counts[1,]; p <- x / sum(x)
#' y <- ex_counts[2,]; q <- y / sum(y)
#' -log(sum(sqrt(p * q)))
#' ```
#'
#' Two samples that share no feature are infinitely far apart (the log of
#' 0), which no ordination or clustering can use: that is an error, which
#' names them.
#' 
#' @references
#' `r mieco_refs('bhattacharyya1943')`
#'
#' @export
#' @examples
#'     bhattacharyya(ex_counts)
bhattacharyya <- function (counts, margin = 1L, pairs = NULL, clust = NULL, cpus = n_cpus()) {
  mieco_begin('bhattacharyya')
  
  norm <- 'percent'
  validate_args()
  
  d <- .Call(C_beta_div, BDIV_BHATTACHARYYA, counts, margin, norm, pairs, cpus, 0, NULL)
  bhattacharyya_finite(d)
  dist_result(d, 'bhattacharyya')
}


# Two samples that share no feature have an infinite Bhattacharyya distance
# (-log(0)), which ordinations and clustering can't use (stats::hclust()
# stops with "NA/NaN/Inf in foreign function call").
bhattacharyya_finite <- function (d) {
  k <- which(is.infinite(d))
  if (!length(k)) return (invisible())
  n   <- attr(d, 'Size')
  lab <- attr(d, 'Labels')
  if (is.null(lab)) lab <- as.character(seq_len(n))
  ij  <- which(lower.tri(matrix(FALSE, n, n)), arr.ind = TRUE)[k[[1L]], ]
  stop_input(
    'Samples ', name_list(lab[c(ij[[2L]], ij[[1L]])]), ' share no feature, so their Bhattacharyya ',
    'distance is infinite', if (length(k) > 1L) paste0(' (and ', length(k) - 1L, ' more pairs)') else '',
    ': choose another metric, such as hellinger, or leave out samples that share nothing.',
    arg = 'counts' )
}


#' Bray-Curtis dissimilarity
#' 
#' A standard ecological metric quantifying the dissimilarity between communities.
#' 
#' @inherit documentation
#' @inherit pseudocount_section
#' 
#' @family Abundance metrics
#' @seealso `beta_div()`, `vignette('bdiv')`, `vignette('bdiv_guide')`
#' 
#' @details
#' The Bray-Curtis dissimilarity is defined as:
#' \deqn{\frac{\sum_{i=1}^{n} |X_i - Y_i|}{\sum_{i=1}^{n} (X_i + Y_i)}}
#' 
#' Where:
#' * \eqn{X_i}, \eqn{Y_i} : Absolute abundances of the \eqn{i}-th feature.
#' * \eqn{n} : The number of features.
#' 
#' Base R Equivalent: 
#' ```r
#' x <- ex_counts[1,]
#' y <- ex_counts[2,]
#' sum(abs(x-y)) / sum(x+y)
#' ```
#' 
#' @references
#' `r mieco_refs('bray1957')`
#'
#' @export
#' @examples
#'     bray(ex_counts)
bray <- function (counts, margin = 1L, norm = 'none', pseudocount = 'auto', pairs = NULL, clust = NULL, cpus = n_cpus()) {
  mieco_begin('bray')
  
  validate_args()
  metric_values_check('bray')
  dist_result(.Call(C_beta_div, BDIV_BRAY, counts, margin, norm, pairs, cpus, pseudocount, NULL), 'bray')
}


#' Canberra distance
#' 
#' A weighted version of the Manhattan distance, sensitive to differences when both values are small.
#' 
#' @inherit documentation
#' @inherit pseudocount_section
#' 
#' @family Abundance metrics
#' @seealso `beta_div()`, `vignette('bdiv')`, `vignette('bdiv_guide')`
#' 
#' @details
#' The Canberra distance is defined as:
#' \deqn{\sum_{i=1}^{n} \frac{|X_i - Y_i|}{X_i + Y_i}}
#' 
#' Where:
#' * \eqn{X_i}, \eqn{Y_i} : Absolute abundances of the \eqn{i}-th feature.
#' * \eqn{n} : The number of features.
#' 
#' Base R Equivalent: 
#' ```r
#' x <- ex_counts[1,]
#' y <- ex_counts[2,]
#' sum(abs(x-y) / (x+y))
#' ```
#' 
#' @references
#' `r mieco_refs('lance1966')`
#'
#' @export
#' @examples
#'     canberra(ex_counts)
canberra <- function (counts, margin = 1L, norm = 'none', pseudocount = 'auto', pairs = NULL, clust = NULL, cpus = n_cpus()) {
  mieco_begin('canberra')
  
  validate_args()
  metric_values_check('canberra')
  dist_result(.Call(C_beta_div, BDIV_CANBERRA, counts, margin, norm, pairs, cpus, pseudocount, NULL), 'canberra')
}


#' Chebyshev distance
#' 
#' The maximum difference between any single feature across two samples.
#' 
#' @inherit documentation
#' @inherit pseudocount_section
#' 
#' @family Abundance metrics
#' @seealso `beta_div()`, `vignette('bdiv')`, `vignette('bdiv_guide')`
#' 
#' @details
#' The Chebyshev distance is defined as:
#' \deqn{\max(|X_i - Y_i|)}
#' 
#' Where:
#' * \eqn{X_i}, \eqn{Y_i} : Absolute abundances of the \eqn{i}-th feature.
#' 
#' Base R Equivalent: 
#' ```r
#' x <- ex_counts[1,]
#' y <- ex_counts[2,]
#' max(abs(x-y))
#' ```
#' 
#' @references
#' `r mieco_refs('cantrell2000')`
#'
#' @export
#' @examples
#'     chebyshev(ex_counts)
chebyshev <- function (counts, margin = 1L, norm = 'none', pseudocount = 'auto', pairs = NULL, clust = NULL, cpus = n_cpus()) {
  mieco_begin('chebyshev')
  
  validate_args()
  dist_result(.Call(C_beta_div, BDIV_CHEBYSHEV, counts, margin, norm, pairs, cpus, pseudocount, NULL), 'chebyshev')
}


#' Chord distance
#' 
#' Euclidean distance between normalized vectors.
#' 
#' @inherit documentation
#' 
#' @family Abundance metrics
#' @seealso `beta_div()`, `vignette('bdiv')`, `vignette('bdiv_guide')`
#' 
#' @details
#' The Chord distance is defined as:
#' \deqn{\sqrt{\sum_{i=1}^{n} \left(\frac{X_i}{\sqrt{\sum_{j=1}^{n} X_j^2}} - \frac{Y_i}{\sqrt{\sum_{j=1}^{n} Y_j^2}}\right)^2}}
#' 
#' Where:
#' * \eqn{X_i}, \eqn{Y_i} : Absolute counts of the \eqn{i}-th feature.
#' * \eqn{n} : The number of features.
#' 
#' Base R Equivalent: 
#' ```r
#' x <- ex_counts[1,]
#' y <- ex_counts[2,]
#' sqrt(sum(((x / sqrt(sum(x ^ 2))) - (y / sqrt(sum(y ^ 2))))^2))
#' ```
#' 
#' @references
#' `r mieco_refs('orloci1967')`
#'
#' @export
#' @examples
#'     chord(ex_counts)
chord <- function (counts, margin = 1L, pairs = NULL, clust = NULL, cpus = n_cpus()) {
  mieco_begin('chord')
  
  norm <- 'chord'
  validate_args()
  
  dist_result(.Call(C_beta_div, BDIV_EUCLIDEAN, counts, margin, norm, pairs, cpus, 0, NULL), 'chord')
}


#' Clark's divergence distance
#' 
#' Also known as the coefficient of divergence.
#' 
#' @inherit documentation
#' @inherit pseudocount_section
#' 
#' @family Abundance metrics
#' @seealso `beta_div()`, `vignette('bdiv')`, `vignette('bdiv_guide')`
#' 
#' @details
#' Clark's divergence distance is defined as:
#' \deqn{\sqrt{\sum_{i=1}^{n}\left(\frac{X_i - Y_i}{X_i + Y_i}\right)^{2}}}
#' 
#' Where:
#' * \eqn{X_i}, \eqn{Y_i} : Absolute abundances of the \eqn{i}-th feature.
#' * \eqn{n} : The number of features.
#' 
#' Base R Equivalent: 
#' ```r
#' x <- ex_counts[1,]
#' y <- ex_counts[2,]
#' sqrt(sum((abs(x - y) / (x + y)) ^ 2))
#' ```
#' 
#' @references
#' `r mieco_refs('clark1952')`
#'
#' @export
#' @examples
#'     clark(ex_counts)
clark <- function (counts, margin = 1L, norm = 'none', pseudocount = 'auto', pairs = NULL, clust = NULL, cpus = n_cpus()) {
  mieco_begin('clark')
  
  validate_args()
  metric_values_check('clark')
  dist_result(.Call(C_beta_div, BDIV_CLARK, counts, margin, norm, pairs, cpus, pseudocount, NULL), 'clark')
}


#' Divergence
#' 
#' A probabilistic divergence metric.
#' 
#' @inherit documentation
#' @inherit bdiv_percent_normalized
#' @inherit pseudocount_section
#' 
#' @family Abundance metrics
#' @seealso `beta_div()`, `vignette('bdiv')`, `vignette('bdiv_guide')`
#' 
#' @details
#' Divergence is defined as:
#' \deqn{2\sum_{i=1}^{n} \frac{(P_i - Q_i)^2}{(P_i + Q_i)^2}}
#' 
#' Where:
#' * \eqn{P_i}, \eqn{Q_i} : Proportional abundances of the \eqn{i}-th feature.
#' * \eqn{n} : The number of features.
#' 
#' Base R Equivalent: 
#' ```r
#' x <- ex_counts[1,]; p <- x / sum(x)
#' y <- ex_counts[2,]; q <- y / sum(y)
#' 2 * sum((p - q)^2 / (p + q)^2)
#' ```
#' 
#' @references
#' `r mieco_refs('cha2007')`
#'
#' @export
#' @examples
#'     divergence(ex_counts)
divergence <- function (counts, margin = 1L, norm = 'none', pseudocount = 'auto', pairs = NULL, clust = NULL, cpus = n_cpus()) {
  mieco_begin('divergence')
  
  # Unused (the proportions are compared), but a value given must be one.
  check_limits(pseudocount, 'pseudocount', 'divergence', auto_ok = TRUE)
  norm <- 'percent'
  validate_args()
  metric_values_check('divergence')
  
  dist_result(.Call(C_beta_div, BDIV_DIVERGENCE, counts, margin, norm, pairs, cpus, pseudocount, NULL), 'divergence')
}


#' Euclidean distance
#' 
#' The straight-line distance between two points in multidimensional space.
#' 
#' @inherit documentation
#' @inherit pseudocount_section
#' 
#' @family Abundance metrics
#' @seealso `beta_div()`, `vignette('bdiv')`, `vignette('bdiv_guide')`
#' 
#' @details
#' The Euclidean distance is defined as:
#' \deqn{\sqrt{\sum_{i=1}^{n} (X_i - Y_i)^2}}
#' 
#' Where:
#' * \eqn{X_i}, \eqn{Y_i} : Absolute abundances of the \eqn{i}-th feature.
#' * \eqn{n} : The number of features.
#' 
#' Base R Equivalent: 
#' ```r
#' x <- ex_counts[1,]
#' y <- ex_counts[2,]
#' sqrt(sum((x-y)^2))
#' ```
#' 
#' @references
#' `r mieco_refs('legendre2012')`
#'
#' @export
#' @examples
#'     euclidean(ex_counts)
euclidean <- function (counts, margin = 1L, norm = 'none', pseudocount = 'auto', pairs = NULL, clust = NULL, cpus = n_cpus()) {
  mieco_begin('euclidean')
  
  validate_args()
  dist_result(.Call(C_beta_div, BDIV_EUCLIDEAN, counts, margin, norm, pairs, cpus, pseudocount, NULL), 'euclidean')
}


#' Gower distance
#' 
#' A distance metric that normalizes differences by the range of the feature.
#' 
#' @inherit documentation
#' @inherit pseudocount_section
#' 
#' @family Abundance metrics
#' @seealso `beta_div()`, `vignette('bdiv')`, `vignette('bdiv_guide')`
#' 
#' @details
#' The Gower distance is defined as:
#' \deqn{\frac{1}{n}\sum_{i=1}^{n}\frac{|X_i - Y_i|}{R_i}}
#' 
#' Where:
#' * \eqn{X_i}, \eqn{Y_i} : Absolute abundances of the \eqn{i}-th feature.
#' * \eqn{R_i} : The range of the \eqn{i}-th feature across all samples (max - min).
#' * \eqn{n} : The number of features.
#' 
#' Base R Equivalent: 
#' ```r
#' x <- ex_counts[1,]
#' y <- ex_counts[2,]
#' r <- abs(x - y)
#' n <- length(x)
#' sum(abs(x-y) / r) / n
#' ```
#' 
#' @references
#' `r mieco_refs('gower1971')`
#'
#' @export
#' @examples
#'     gower(ex_counts)
gower <- function (counts, margin = 1L, norm = 'none', pseudocount = 'auto', pairs = NULL, clust = NULL, cpus = n_cpus()) {
  mieco_begin('gower')
  
  validate_args()
  
  # range_vec <- apply(counts, 2L, function (x) diff(range(x)))
  
  dist_result(.Call(C_beta_div, BDIV_GOWER, counts, margin, norm, pairs, cpus, pseudocount, NULL), 'gower')
}


#' Hellinger distance
#' 
#' A distance metric related to the Bhattacharyya distance, often used for community data with many zeros.
#' 
#' @inherit documentation
#' @inherit bdiv_percent_normalized
#' 
#' @family Abundance metrics
#' @seealso `beta_div()`, `vignette('bdiv')`, `vignette('bdiv_guide')`
#' 
#' @details
#' The Hellinger distance is defined as:
#' \deqn{\sqrt{\sum_{i=1}^{n}(\sqrt{P_i} - \sqrt{Q_i})^{2}}}
#' 
#' Where:
#' * \eqn{P_i}, \eqn{Q_i} : Proportional abundances of the \eqn{i}-th feature.
#' * \eqn{n} : The number of features.
#' 
#' Base R Equivalent: 
#' ```r
#' x <- ex_counts[1,]; p <- x / sum(x)
#' y <- ex_counts[2,]; q <- y / sum(y)
#' sqrt(sum((sqrt(p) - sqrt(q)) ^ 2))
#' ```
#' 
#' @references
#' `r mieco_refs('rao1995', 'hellinger1909')`
#'
#' @export
#' @examples
#'     hellinger(ex_counts)
hellinger <- function (counts, margin = 1L, pairs = NULL, clust = NULL, cpus = n_cpus()) {
  mieco_begin('hellinger')
  
  norm <- 'percent'
  validate_args()
  
  sqc <- .Call(C_beta_div, BDIV_SQUARED_CHORD, counts, margin, norm, pairs, cpus, 0, NULL)
  
  dist_result(sqrt(sqc), 'hellinger')
}


#' Horn-Morisita dissimilarity
#' 
#' A similarity index based on Simpson's diversity index, suitable for abundance data.
#' 
#' @inherit documentation
#' @inherit pseudocount_section
#' 
#' @family Abundance metrics
#' @seealso `beta_div()`, `vignette('bdiv')`, `vignette('bdiv_guide')`
#' 
#' @details
#' The Horn-Morisita dissimilarity is defined as:
#' \deqn{1 - \frac{2\sum_{i=1}^{n}P_{i}Q_{i}}{\sum_{i=1}^{n}P_i^2 + \sum_{i=1}^{n}Q_i^2}}
#' 
#' Where:
#' * \eqn{P_i}, \eqn{Q_i} : Proportional abundances of the \eqn{i}-th feature.
#' * \eqn{n} : The number of features.
#' 
#' Base R Equivalent: 
#' ```r
#' x <- ex_counts[1,]
#' y <- ex_counts[2,]
#' z <- sum(x^2) / sum(x)^2 + sum(y^2) / sum(y)^2
#' 1 - ((2 * sum(x * y)) / (z * sum(x) * sum(y)))
#' ```
#' 
#' @references
#' `r mieco_refs('horn1966')`
#'
#' @export
#' @examples
#'     horn(ex_counts)
horn <- function (counts, margin = 1L, norm = 'none', pseudocount = 'auto', pairs = NULL, clust = NULL, cpus = n_cpus()) {
  mieco_begin('horn')
  
  validate_args()
  metric_values_check('horn')
  dist_result(.Call(C_beta_div, BDIV_HORN, counts, margin, norm, pairs, cpus, pseudocount, NULL), 'horn')
}


#' Jensen-Shannon distance
#' 
#' The square root of the Jensen-Shannon divergence.
#' 
#' @inherit documentation
#' @inherit bdiv_percent_normalized
#' 
#' @family Abundance metrics
#' @seealso `beta_div()`, `vignette('bdiv')`, `vignette('bdiv_guide')`
#' 
#' @details
#' The Jensen-Shannon distance is defined as:
#' \deqn{\sqrt{\frac{1}{2}\left[\sum_{i=1}^{n}P_i\ln\left(\frac{2P_i}{P_i + Q_i}\right) + \sum_{i=1}^{n}Q_i\ln\left(\frac{2Q_i}{P_i + Q_i}\right)\right]}}
#' 
#' Where:
#' * \eqn{P_i}, \eqn{Q_i} : Proportional abundances of the \eqn{i}-th feature.
#' * \eqn{n} : The number of features.
#' 
#' Base R Equivalent: 
#' ```r
#' x <- ex_counts[1,]; p <- x / sum(x)
#' y <- ex_counts[2,]; q <- y / sum(y)
#' sqrt(sum(p * log(2 * p / (p+q)), q * log(2 * q / (p+q))) / 2)
#' ```
#' 
#' @references
#' `r mieco_refs('endres2003')`
#'
#' @export
#' @examples
#'     jensen(ex_counts)
jensen <- function (counts, margin = 1L, pairs = NULL, clust = NULL, cpus = n_cpus()) {
  mieco_begin('jensen')
  
  norm <- 'percent'
  validate_args()
  
  jsd <- .Call(C_beta_div, BDIV_JSD, counts, margin, norm, pairs, cpus, 0, NULL)
  
  dist_result(sqrt(jsd), 'jensen')
}


#' Jensen-Shannon divergence (JSD)
#' 
#' A symmetrized and smoothed version of the Kullback-Leibler divergence.
#' 
#' @inherit documentation
#' @inherit bdiv_percent_normalized
#' 
#' @family Abundance metrics
#' @seealso `beta_div()`, `vignette('bdiv')`, `vignette('bdiv_guide')`
#' 
#' @details
#' The Jensen-Shannon divergence (JSD) is defined as:
#' \deqn{\frac{1}{2}\left[\sum_{i=1}^{n}P_i\ln\left(\frac{2P_i}{P_i + Q_i}\right) + \sum_{i=1}^{n}Q_i\ln\left(\frac{2Q_i}{P_i + Q_i}\right)\right]}
#' 
#' Where:
#' * \eqn{P_i}, \eqn{Q_i} : Proportional abundances of the \eqn{i}-th feature.
#' * \eqn{n} : The number of features.
#' 
#' Base R Equivalent: 
#' ```r
#' x <- ex_counts[1,]; p <- x / sum(x)
#' y <- ex_counts[2,]; q <- y / sum(y)
#' sum(p * log(2 * p / (p+q)), q * log(2 * q / (p+q))) / 2
#' ```
#' 
#' @references
#' `r mieco_refs('lin1991')`
#'
#' @export
#' @examples
#'     jsd(ex_counts)
jsd <- function (counts, margin = 1L, pairs = NULL, clust = NULL, cpus = n_cpus()) {
  mieco_begin('jsd')
  
  norm <- 'percent'
  validate_args()
  
  dist_result(.Call(C_beta_div, BDIV_JSD, counts, margin, norm, pairs, cpus, 0, NULL), 'jsd')
}


#' Lorentzian distance
#' 
#' A log-based distance metric that is robust to outliers.
#' 
#' @inherit documentation
#' @inherit pseudocount_section
#' 
#' @family Abundance metrics
#' @seealso `beta_div()`, `vignette('bdiv')`, `vignette('bdiv_guide')`
#' 
#' @details
#' The Lorentzian distance is defined as:
#' \deqn{\sum_{i=1}^{n}\ln{(1 + |X_i - Y_i|)}}
#' 
#' Where:
#' * \eqn{X_i}, \eqn{Y_i} : Absolute abundances of the \eqn{i}-th feature.
#' * \eqn{n} : The number of features.
#' 
#' Base R Equivalent: 
#' ```r
#' x <- ex_counts[1,]
#' y <- ex_counts[2,]
#' sum(log(1 + abs(x - y)))
#' ```
#' 
#' @references
#' `r mieco_refs('cha2007')`
#'
#' @export
#' @examples
#'     lorentzian(ex_counts)
lorentzian <- function (counts, margin = 1L, norm = 'none', pseudocount = 'auto', pairs = NULL, clust = NULL, cpus = n_cpus()) {
  mieco_begin('lorentzian')
  
  validate_args()
  dist_result(.Call(C_beta_div, BDIV_LORENTZIAN, counts, margin, norm, pairs, cpus, pseudocount, NULL), 'lorentzian')
}


#' Manhattan distance
#' 
#' The sum of absolute differences, also known as the taxicab geometry.
#' 
#' @inherit documentation
#' @inherit pseudocount_section
#' 
#' @family Abundance metrics
#' @seealso `beta_div()`, `vignette('bdiv')`, `vignette('bdiv_guide')`
#' 
#' @details
#' The Manhattan distance is defined as:
#' \deqn{\sum_{i=1}^{n} |X_i - Y_i|}
#' 
#' Where:
#' * \eqn{X_i}, \eqn{Y_i} : Absolute abundances of the \eqn{i}-th feature.
#' * \eqn{n} : The number of features.
#' 
#' Base R Equivalent: 
#' ```r
#' x <- ex_counts[1,]
#' y <- ex_counts[2,]
#' sum(abs(x-y))
#' ```
#' 
#' @references
#' `r mieco_refs('krause1987')`
#'
#' @export
#' @examples
#'     manhattan(ex_counts)
manhattan <- function (counts, margin = 1L, norm = 'none', pseudocount = 'auto', pairs = NULL, clust = NULL, cpus = n_cpus()) {
  mieco_begin('manhattan')
  
  validate_args()
  dist_result(.Call(C_beta_div, BDIV_MANHATTAN, counts, margin, norm, pairs, cpus, pseudocount, NULL), 'manhattan')
}


#' Matusita distance
#' 
#' A distance measure closely related to the Hellinger distance.
#' 
#' @inherit documentation
#' @inherit bdiv_percent_normalized
#' 
#' @family Abundance metrics
#' @seealso `beta_div()`, `vignette('bdiv')`, `vignette('bdiv_guide')`
#' 
#' @details
#' The Matusita distance is defined as:
#' \deqn{\sqrt{\sum_{i=1}^{n}\left(\sqrt{P_i} - \sqrt{Q_i}\right)^2}}
#' 
#' Where:
#' * \eqn{P_i}, \eqn{Q_i} : Proportional abundances of the \eqn{i}-th feature.
#' * \eqn{n} : The number of features.
#' 
#' Base R Equivalent: 
#' ```r
#' x <- ex_counts[1,]; p <- x / sum(x)
#' y <- ex_counts[2,]; q <- y / sum(y)
#' sqrt(sum((sqrt(p) - sqrt(q)) ^ 2))
#' ```
#' 
#' @references
#' `r mieco_refs('matusita1955')`
#'
#' @export
#' @examples
#'     matusita(ex_counts)
matusita <- function (counts, margin = 1L, pairs = NULL, clust = NULL, cpus = n_cpus()) {
  mieco_begin('matusita')
  
  norm <- 'percent'
  validate_args()
  
  sqc <- .Call(C_beta_div, BDIV_SQUARED_CHORD, counts, margin, norm, pairs, cpus, 0, NULL)
  
  dist_result(sqrt(sqc), 'matusita')
}


#' Minkowski distance
#' 
#' A generalized metric that includes Euclidean and Manhattan distance as special cases.
#' 
#' @inherit documentation
#' @inherit pseudocount_section
#' 
#' @family Abundance metrics
#' @seealso `beta_div()`, `vignette('bdiv')`, `vignette('bdiv_guide')`
#' 
#' @details
#' The Minkowski distance is defined as:
#' \deqn{\sqrt[p]{\sum_{i=1}^{n} (X_i - Y_i)^p}}
#' 
#' Where:
#' * \eqn{X_i}, \eqn{Y_i} : Absolute abundances of the \eqn{i}-th feature.
#' * \eqn{n} : The number of features.
#' * \eqn{p} : The geometry of the space (power parameter).
#' 
#' **Parameter: power**
#' 
#' The `power` parameter (default 1.5) determines the value of \eqn{p} in the equation.
#' 
#' **Special Cases**
#' 
#' * **Manhattan distance**: When \eqn{p = 1}, the formula reduces to the sum of absolute differences.
#' * **Euclidean distance**: When \eqn{p = 2}, the formula reduces to the standard straight-line distance.
#' * **Chebyshev distance**: When \eqn{p \to \infty}, the formula reduces to the maximum absolute difference.
#'
#' Base R Equivalent: 
#' ```r
#' p <- 1.5
#' x <- ex_counts[1,]
#' y <- ex_counts[2,]
#' sum(abs(x - y)^p) ^ (1/p)
#' ```
#' 
#' @references
#' `r mieco_refs('deza2009', 'minkowski1896')`
#'
#' @export
#' @examples
#'     minkowski(ex_counts, power = 2) # Equivalent to Euclidean
minkowski <- function (counts, margin = 1L, power = 1.5, norm = 'none', pseudocount = 'auto', pairs = NULL, clust = NULL, cpus = n_cpus()) {
  mieco_begin('minkowski')
  
  validate_args()
  dist_result(.Call(C_beta_div, BDIV_MINKOWSKI, counts, margin, norm, pairs, cpus, pseudocount, power), 'minkowski')
}


#' Morisita dissimilarity
#' 
#' A measure of overlap between samples that is independent of sample size. Requires integer counts.
#' 
#' @inherit documentation
#' @inherit bdiv_assert_integer
#' 
#' @family Abundance metrics
#' @seealso `beta_div()`, `vignette('bdiv')`, `vignette('bdiv_guide')`
#' 
#' @details
#' The Morisita dissimilarity is defined as:
#' \deqn{1 - \frac{2\sum_{i=1}^{n}X_{i}Y_{i}}{\left(\frac{\sum_{i=1}^{n}X_i(X_i - 1)}{X_T(X_T - 1)} + \frac{\sum_{i=1}^{n}Y_i(Y_i - 1)}{Y_T(Y_T - 1)}\right)X_{T}Y_{T}}}
#' 
#' Where:
#' * \eqn{X_i}, \eqn{Y_i} : Absolute counts of the \eqn{i}-th feature.
#' * \eqn{X_T}, \eqn{Y_T} : Total counts in each sample. \eqn{X_T = \sum_{i=1}^{n} X_i}.
#' * \eqn{n} : The number of features.
#' 
#' Base R Equivalent: 
#' ```r
#' x <- ex_counts[1,]
#' y <- ex_counts[2,]
#' simpson_x <- sum(x * (x - 1)) / (sum(x) * (sum(x) - 1))
#' simpson_y <- sum(y * (y - 1)) / (sum(y) * (sum(y) - 1))
#' 1 - ((2 * sum(x * y)) / ((simpson_x + simpson_y) * sum(x) * sum(y)))
#' ```
#' 
#' @references
#' `r mieco_refs('morisita1959')`
#'
#' @export
#' @examples
#'     morisita(ex_counts)
morisita <- function (counts, margin = 1L, pairs = NULL, clust = NULL, cpus = n_cpus()) {
  mieco_begin('morisita')
  
  norm <- 'none'
  validate_args()
  
  assert_integer_counts()
  
  dist_result(.Call(C_beta_div, BDIV_MORISITA, counts, margin, norm, pairs, cpus, 0, NULL), 'morisita')
}


#' Motyka dissimilarity
#' 
#' Also known as the Bray-Curtis dissimilarity when applied to abundance data, but formulated slightly differently.
#' 
#' @inherit documentation
#' @inherit pseudocount_section
#' 
#' @family Abundance metrics
#' @seealso `beta_div()`, `vignette('bdiv')`, `vignette('bdiv_guide')`
#' 
#' @details
#' The Motyka dissimilarity is defined as:
#' \deqn{\frac{\sum_{i=1}^{n} \max(X_i, Y_i)}{\sum_{i=1}^{n} (X_i + Y_i)}}
#' 
#' Where:
#' * \eqn{X_i}, \eqn{Y_i} : Absolute abundances of the \eqn{i}-th feature.
#' * \eqn{n} : The number of features.
#' 
#' Base R Equivalent: 
#' ```r
#' x <- ex_counts[1,]
#' y <- ex_counts[2,]
#' sum(pmax(x, y)) / sum(x, y)
#' ```
#' 
#' @references
#' `r mieco_refs('motyka1947')`
#'
#' @export
#' @examples
#'     motyka(ex_counts)
motyka <- function (counts, margin = 1L, norm = 'none', pseudocount = 'auto', pairs = NULL, clust = NULL, cpus = n_cpus()) {
  mieco_begin('motyka')
  
  validate_args()
  metric_values_check('motyka')
  dist_result(.Call(C_beta_div, BDIV_MOTYKA, counts, margin, norm, pairs, cpus, pseudocount, NULL), 'motyka')
}


#' Probabilistic Symmetric Chi-Squared distance
#' 
#' A chi-squared based distance metric for comparing probability distributions.
#' 
#' @inherit documentation
#' @inherit bdiv_percent_normalized
#' 
#' @family Abundance metrics
#' @seealso `beta_div()`, `vignette('bdiv')`, `vignette('bdiv_guide')`
#' 
#' @details
#' The Probabilistic Symmetric \eqn{\chi^2} distance is defined as:
#' \deqn{2\sum_{i=1}^{n}\frac{(P_i - Q_i)^2}{P_i + Q_i}}
#' 
#' Where:
#' * \eqn{P_i}, \eqn{Q_i} : Proportional abundances of the \eqn{i}-th feature.
#' * \eqn{n} : The number of features.
#' 
#' Base R Equivalent: 
#' ```r
#' x <- ex_counts[1,]; p <- x / sum(x)
#' y <- ex_counts[2,]; q <- y / sum(y)
#' 2 * sum((p - q)^2 / (p + q))
#' ```
#' 
#' @references
#' `r mieco_refs('cha2007')`
#'
#' @export
#' @examples
#'     psym_chisq(ex_counts)
psym_chisq <- function (counts, margin = 1L, pairs = NULL, clust = NULL, cpus = n_cpus()) {
  mieco_begin('psym_chisq')
  
  norm <- 'percent'
  validate_args()
  
  scs <- .Call(C_beta_div, BDIV_SQUARED_CHISQ, counts, margin, norm, pairs, cpus, 0, NULL)
  
  dist_result(2 * scs, 'psym_chisq')
}


#' Robust Aitchison distance
#' 
#' Calculates the pairwise Robust Aitchison distance for compositional data. 
#' This method is specifically engineered for sparse datasets - such as microbiome 
#' OTU/ASV tables - by calculating distances based only on observed positive 
#' abundances, avoiding the need for pseudo-counts.
#' 
#' @inherit documentation
#' 
#' @family Abundance metrics
#' @seealso `beta_div()`, `aitchison()`
#' @seealso `vignette('bdiv')`, `vignette('bdiv_guide')`
#' 
#' @details
#' The Robust Aitchison distance is defined as:
#' \deqn{\sqrt{\sum_{i=1}^{n} (X^*_i - Y^*_i)^2}}
#' 
#' Where:
#' * \eqn{X^*_i}, \eqn{Y^*_i} : The rclr-transformed counts for the \eqn{i}-th feature.
#'   For a given sample \eqn{X}, \eqn{X^*_i = \ln(X_i) - X_L} if \eqn{X_i > 0}, and \eqn{0} otherwise.
#' * \eqn{X_L}, \eqn{Y_L} : Mean log of strictly positive abundances. 
#'   \eqn{X_L = \frac{1}{|P_X|}\sum_{j \in P_X} \ln{X_j}}, where \eqn{P_X} is the set of indices where \eqn{X > 0}.
#' * \eqn{|P_X|}, \eqn{|P_Y|} : The number of strictly positive features in the respective samples.
#' * \eqn{n} : The total number of features.
#' 
#' Base R Equivalent: 
#' ```r
#' x <- ifelse(x > 0, log(x) - mean(log(x[x > 0])), 0)
#' y <- ifelse(y > 0, log(y) - mean(log(y[y > 0])), 0)
#' sqrt(sum((x-y)^2)) # Euclidean distance
#' ```
#' 
#' **Sequencing depth.** It uses the same robust clr as [rpca()], so the
#' caveat about sequencing depth there applies too: an inference, since
#' Schloss (2026) benchmarked robust Aitchison PCA, not this distance alone.
#' See "Sequencing depth" in [rpca()] for a check, and
#' [beta_div_rarefied()] for a rarefied alternative.
#' 
#' @references
#' `r mieco_refs('martino2019a', 'schloss2026')`
#'
#' @export
#' @examples
#'     robust_aitchison(ex_counts)
robust_aitchison <- function (counts, margin = 1L, pairs = NULL, clust = NULL, cpus = n_cpus()) {
  mieco_begin('robust_aitchison')
  
  norm <- 'rclr'
  validate_args()
  
  dist_result(.Call(C_beta_div, BDIV_EUCLIDEAN, counts, margin, norm, pairs, cpus, 0, NULL), 'robust_aitchison')
}


#' Soergel distance
#' 
#' A distance metric related to the Bray-Curtis and Jaccard indices.
#' 
#' @inherit documentation
#' @inherit pseudocount_section
#' 
#' @family Abundance metrics
#' @seealso `beta_div()`, `vignette('bdiv')`, `vignette('bdiv_guide')`
#' 
#' @details
#' The Soergel distance is defined as:
#' \deqn{\frac{\sum_{i=1}^{n} |X_i - Y_i|}{\sum_{i=1}^{n} \max(X_i, Y_i)}}
#' 
#' Where:
#' * \eqn{X_i}, \eqn{Y_i} : Absolute abundances of the \eqn{i}-th feature.
#' * \eqn{n} : The number of features.
#' 
#' Base R Equivalent: 
#' ```r
#' x <- ex_counts[1,]
#' y <- ex_counts[2,]
#' sum(abs(x - y)) / sum(pmax(x, y))
#' ```
#' 
#' It is also the Ruzicka dissimilarity, \eqn{1 - \sum \min(X_i, Y_i) /
#' \sum \max(X_i, Y_i)}, and vegan's quantitative Jaccard,
#' `vegan::vegdist(x, "jaccard")` (\eqn{2B / (1 + B)}, with \eqn{B} the
#' Bray-Curtis dissimilarity). mieco's [jaccard()] is the binary form,
#' `vegdist(x, "jaccard", binary = TRUE)`.
#' 
#' @references
#' `r mieco_refs('cha2007')`
#'
#' @export
#' @examples
#'     soergel(ex_counts)
soergel <- function (counts, margin = 1L, norm = 'none', pseudocount = 'auto', pairs = NULL, clust = NULL, cpus = n_cpus()) {
  mieco_begin('soergel')
  
  validate_args()
  metric_values_check('soergel')
  dist_result(.Call(C_beta_div, BDIV_SOERGEL, counts, margin, norm, pairs, cpus, pseudocount, NULL), 'soergel')
}


#' Squared Chi-Squared distance
#' 
#' The squared version of the Chi-Squared distance.
#' 
#' @inherit documentation
#' @inherit bdiv_percent_normalized
#' 
#' @family Abundance metrics
#' @seealso `beta_div()`, `vignette('bdiv')`, `vignette('bdiv_guide')`
#' 
#' @details
#' The Squared \eqn{\chi^2} distance is defined as:
#' \deqn{\sum_{i=1}^{n}\frac{(P_i - Q_i)^2}{P_i + Q_i}}
#' 
#' Where:
#' * \eqn{P_i}, \eqn{Q_i} : Proportional abundances of the \eqn{i}-th feature.
#' * \eqn{n} : The number of features.
#' 
#' Base R Equivalent: 
#' ```r
#' x <- ex_counts[1,]; p <- x / sum(x)
#' y <- ex_counts[2,]; q <- y / sum(y)
#' sum((p - q)^2 / (p + q))
#' ```
#' 
#' @references
#' `r mieco_refs('cha2007')`
#'
#' @export
#' @examples
#'     squared_chisq(ex_counts)
squared_chisq <- function (counts, margin = 1L, pairs = NULL, clust = NULL, cpus = n_cpus()) {
  mieco_begin('squared_chisq')
  
  norm <- 'percent'
  validate_args()
  
  dist_result(.Call(C_beta_div, BDIV_SQUARED_CHISQ, counts, margin, norm, pairs, cpus, 0, NULL), 'squared_chisq')
}


#' Squared Chord distance
#' 
#' The squared version of the Chord distance.
#' 
#' @inherit documentation
#' @inherit bdiv_percent_normalized
#' 
#' @family Abundance metrics
#' @seealso `beta_div()`, `vignette('bdiv')`, `vignette('bdiv_guide')`
#' 
#' @details
#' The Squared Chord distance is defined as:
#' \deqn{\sum_{i=1}^{n}\left(\sqrt{P_i} - \sqrt{Q_i}\right)^2}
#' 
#' Where:
#' * \eqn{P_i}, \eqn{Q_i} : Proportional abundances of the \eqn{i}-th feature.
#' * \eqn{n} : The number of features.
#' 
#' Base R Equivalent: 
#' ```r
#' x <- ex_counts[1,]; p <- x / sum(x)
#' y <- ex_counts[2,]; q <- y / sum(y)
#' sum((sqrt(x) - sqrt(y)) ^ 2)
#' ```
#' 
#' @references
#' `r mieco_refs('legendre2012')`
#'
#' @export
#' @examples
#'     squared_chord(ex_counts)
squared_chord <- function (counts, margin = 1L, pairs = NULL, clust = NULL, cpus = n_cpus()) {
  mieco_begin('squared_chord')
  
  norm <- 'percent'
  validate_args()
  
  dist_result(.Call(C_beta_div, BDIV_SQUARED_CHORD, counts, margin, norm, pairs, cpus, 0, NULL), 'squared_chord')
}


#' Squared Euclidean distance
#' 
#' The squared Euclidean distance between two vectors.
#' 
#' @inherit documentation
#' @inherit pseudocount_section
#' 
#' @family Abundance metrics
#' @seealso `beta_div()`, `vignette('bdiv')`, `vignette('bdiv_guide')`
#' 
#' @details
#' The Squared Euclidean distance is defined as:
#' \deqn{\sum_{i=1}^{n} (X_i - Y_i)^2}
#' 
#' Where:
#' * \eqn{X_i}, \eqn{Y_i} : Absolute abundances of the \eqn{i}-th feature.
#' * \eqn{n} : The number of features.
#' 
#' Base R Equivalent: 
#' ```r
#' x <- ex_counts[1,]
#' y <- ex_counts[2,]
#' sum((x-y)^2)
#' ```
#' 
#' @references
#' `r mieco_refs('legendre2012')`
#'
#' @export
#' @examples
#'     squared_euclidean(ex_counts)
squared_euclidean <- function (counts, margin = 1L, norm = 'none', pseudocount = 'auto', pairs = NULL, clust = NULL, cpus = n_cpus()) {
  mieco_begin('squared_euclidean')
  
  validate_args()
  
  euc <- .Call(C_beta_div, BDIV_EUCLIDEAN, counts, margin, norm, pairs, cpus, pseudocount, NULL)
  
  dist_result(euc ^ 2, 'squared_euclidean')
}


#' Topsoe distance
#' 
#' A symmetric divergence measure based on the Jensen-Shannon divergence.
#' 
#' @inherit documentation
#' @inherit bdiv_percent_normalized
#' 
#' @family Abundance metrics
#' @seealso `beta_div()`, `vignette('bdiv')`, `vignette('bdiv_guide')`
#' 
#' @details
#' The Topsoe distance is defined as:
#' \deqn{\sum_{i=1}^{n}P_i\ln\left(\frac{2P_i}{P_i + Q_i}\right) + \sum_{i=1}^{n}Q_i\ln\left(\frac{2Q_i}{P_i + Q_i}\right)}
#' 
#' Where:
#' * \eqn{P_i}, \eqn{Q_i} : Proportional abundances of the \eqn{i}-th feature.
#' * \eqn{n} : The number of features.
#' 
#' Base R Equivalent: 
#' ```r
#' x <- ex_counts[1,]; p <- x / sum(x)
#' y <- ex_counts[2,]; q <- y / sum(y)
#' sum(p * log(2 * p / (p+q)), q * log(2 * y / (p+q)))
#' ```
#' 
#' @references
#' `r mieco_refs('topsoe2000')`
#'
#' @export
#' @examples
#'     topsoe(ex_counts)
topsoe <- function (counts, margin = 1L, pairs = NULL, clust = NULL, cpus = n_cpus()) {
  mieco_begin('topsoe')
  
  norm <- 'percent'
  validate_args()
  
  jsd <- .Call(C_beta_div, BDIV_JSD, counts, margin, norm, pairs, cpus, 0, NULL)
  
  dist_result(2 * jsd, 'topsoe')
}


#' Wave Hedges distance
#' 
#' A distance metric derived from the Hedges' distance.
#' 
#' @inherit documentation
#' @inherit pseudocount_section
#' 
#' @family Abundance metrics
#' @seealso `beta_div()`, `vignette('bdiv')`, `vignette('bdiv_guide')`
#' 
#' @details
#' The Wave Hedges distance is defined as:
#' \deqn{\sum_{i=1}^{n}\frac{|X_i - Y_i|}{\max(X_i, Y_i)}}
#' 
#' Where:
#' * \eqn{X_i}, \eqn{Y_i} : Absolute abundances of the \eqn{i}-th feature.
#' * \eqn{n} : The number of features.
#' 
#' Base R Equivalent: 
#' ```r
#' x <- ex_counts[1,]
#' y <- ex_counts[2,]
#' sum(abs(x - y) / pmax(x, y))
#' ```
#' 
#' @references
#' `r mieco_refs('cha2007')`
#'
#' @export
#' @examples
#'     wave_hedges(ex_counts)
wave_hedges <- function (counts, margin = 1L, norm = 'none', pseudocount = 'auto', pairs = NULL, clust = NULL, cpus = n_cpus()) {
  mieco_begin('wave_hedges')
  
  validate_args()
  metric_values_check('wave_hedges')
  dist_result(.Call(C_beta_div, BDIV_WAVE_HEDGES, counts, margin, norm, pairs, cpus, pseudocount, NULL), 'wave_hedges')
}




# Presence/Absence -----------


#' Hamming distance
#' 
#' Measures the minimum number of substitutions required to change one string into the other.
#' 
#' @inherit documentation
#' @inherit bdiv_binary_normalized
#' 
#' @family Presence/Absence metrics
#' @seealso `beta_div()`, `vignette('bdiv')`, `vignette('bdiv_guide')`
#' 
#' @details
#' The Hamming distance is defined as:
#' \deqn{(A + B) - 2J}
#' 
#' Where:
#' * \eqn{A}, \eqn{B} : Number of features in each sample.
#' * \eqn{J} : Number of features in common (intersection).
#' 
#' Base R Equivalent: 
#' ```r
#' x <- ex_counts[1,]
#' y <- ex_counts[2,]
#' sum(xor(x, y))
#' ```
#' 
#' @references
#' `r mieco_refs('hamming1950')`
#'
#' @export
#' @examples
#'     hamming(ex_counts)
hamming <- function (counts, margin = 1L, pairs = NULL, clust = NULL, cpus = n_cpus()) {
  mieco_begin('hamming')
  
  norm <- 'none'
  validate_args()
  
  dist_result(.Call(C_beta_div, BDIV_HAMMING, counts, margin, norm, pairs, cpus, 0, NULL), 'hamming')
}


#' Jaccard distance
#' 
#' Measures dissimilarity between sample sets.
#' 
#' @inherit documentation
#' @inherit bdiv_binary_normalized
#' 
#' @family Presence/Absence metrics
#' @seealso `beta_div()`, `vignette('bdiv')`, `vignette('bdiv_guide')`
#' 
#' @details
#' The Jaccard distance is defined as:
#' \deqn{1 - \frac{J}{(A + B - J)}}
#' 
#' Where:
#' * \eqn{A}, \eqn{B} : Number of features in each sample.
#' * \eqn{J} : Number of features in common (intersection).
#' 
#' Base R Equivalent: 
#' ```r
#' x <- ex_counts[1,]
#' y <- ex_counts[2,]
#' 1 - sum(x & y) / sum(x | y)
#' ```
#' 
#' It is vegan's `vegdist(x, "jaccard", binary = TRUE)`. vegan's
#' `vegdist(x, "jaccard")` without `binary` is the quantitative form,
#' mieco's [soergel()] (the Ruzicka dissimilarity).
#' 
#' @references
#' `r mieco_refs('jaccard1912', 'jaccard1908')`
#'
#' @export
#' @examples
#'     jaccard(ex_counts)
jaccard <- function (counts, margin = 1L, pairs = NULL, clust = NULL, cpus = n_cpus()) {
  mieco_begin('jaccard')
  
  norm <- 'none'
  validate_args()
  
  dist_result(.Call(C_beta_div, BDIV_JACCARD, counts, margin, norm, pairs, cpus, 0, NULL), 'jaccard')
}


#' Otsuka-Ochiai dissimilarity
#' 
#' Also known as the cosine similarity for binary data.
#' 
#' @inherit documentation
#' @inherit bdiv_binary_normalized
#' 
#' @family Presence/Absence metrics
#' @seealso `beta_div()`, `vignette('bdiv')`, `vignette('bdiv_guide')`
#' 
#' @details
#' The Otsuka-Ochiai dissimilarity is defined as:
#' \deqn{1 - \frac{J}{\sqrt{AB}}}
#' 
#' Where:
#' * \eqn{A}, \eqn{B} : Number of features in each sample.
#' * \eqn{J} : Number of features in common (intersection).
#' 
#' Base R Equivalent: 
#' ```r
#' x <- ex_counts[1,]
#' y <- ex_counts[2,]
#' 1 - sum(x & y) / sqrt(sum(x>0) * sum(y>0)) 
#' ```
#' 
#' @references
#' `r mieco_refs('ochiai1957')`
#'
#' @export
#' @examples
#'     ochiai(ex_counts)
ochiai <- function (counts, margin = 1L, pairs = NULL, clust = NULL, cpus = n_cpus()) {
  mieco_begin('ochiai')
  
  norm <- 'none'
  validate_args()
  
  dist_result(.Call(C_beta_div, BDIV_OCHIAI, counts, margin, norm, pairs, cpus, 0, NULL), 'ochiai')
}


#' Dice-Sorensen dissimilarity
#' 
#' A statistic used for comparing the similarity of two samples.
#' 
#' @inherit documentation
#' @inherit bdiv_binary_normalized
#' 
#' @family Presence/Absence metrics
#' @seealso `beta_div()`, `vignette('bdiv')`, `vignette('bdiv_guide')`
#' 
#' @details
#' The Dice-Sorensen dissimilarity is defined as:
#' \deqn{1 - \frac{2J}{(A + B)}}
#' 
#' Where:
#' * \eqn{A}, \eqn{B} : Number of features in each sample.
#' * \eqn{J} : Number of features in common (intersection).
#' 
#' Base R Equivalent: 
#' ```r
#' x <- ex_counts[1,]
#' y <- ex_counts[2,]
#' 1 - 2 * sum(x & y) / sum(x>0, y>0)
#' ```
#' 
#' @references
#' `r mieco_refs('sorensen1948', 'dice1945')`
#'
#' @export
#' @examples
#'     sorensen(ex_counts)
sorensen <- function (counts, margin = 1L, pairs = NULL, clust = NULL, cpus = n_cpus()) {
  mieco_begin('sorensen')
  
  norm <- 'none'
  validate_args()
  
  dist_result(.Call(C_beta_div, BDIV_SORENSEN, counts, margin, norm, pairs, cpus, 0, NULL), 'sorensen')
}




# UniFrac Family -----------

#' Unweighted UniFrac
#' 
#' A phylogenetic distance metric that accounts for the presence/absence of lineages.
#' 
#' @inherit documentation
#' @inherit bdiv_binary_normalized
#' 
#' @family Phylogenetic metrics
#' @seealso `beta_div()`, `vignette('bdiv')`, `vignette('bdiv_guide')`
#' 
#' @details
#' The Unweighted UniFrac distance is defined as:
#' \deqn{\frac{1}{n}\sum_{i=1}^{n} L_i|A_i - B_i|}
#' 
#' Where:
#' * \eqn{n} : The number of branches in the tree.
#' * \eqn{L_i} : The length of the \eqn{i}-th branch.
#' * \eqn{A_i}, \eqn{B_i} : Binary values (0 or 1) indicating if descendants of branch \eqn{i} are present in sample A or B.
#' 
#' @references
#' `r mieco_refs('lozupone2005')`
#'
#' @export
#' @examples
#'     unweighted_unifrac(ex_counts, tree = ex_tree)
unweighted_unifrac <- function (counts, tree = NULL, margin = 1L, pairs = NULL, clust = NULL, cpus = n_cpus()) {
  mieco_begin('unweighted_unifrac')
  
  validate_args()
  warn_unrooted(tree)
  
  dist_result(.Call(C_unifrac, U_UNIFRAC, counts, tree, margin, pairs, cpus, NULL), 'unweighted_unifrac')
}


#' Weighted UniFrac
#' 
#' A phylogenetic distance metric that accounts for the relative abundance of lineages.
#' 
#' @inherit documentation
#' @inherit bdiv_percent_normalized
#' 
#' @family Phylogenetic metrics
#' @seealso `beta_div()`, `vignette('bdiv')`, `vignette('bdiv_guide')`
#' 
#' @details
#' The Weighted UniFrac distance is defined as:
#' \deqn{\sum_{i=1}^{n} L_i|P_i - Q_i|}
#' 
#' Where:
#' * \eqn{n} : The number of branches in the tree.
#' * \eqn{L_i} : The length of the \eqn{i}-th branch.
#' * \eqn{P_i}, \eqn{Q_i} : The proportion of the community descending from branch \eqn{i} in sample P and Q.
#' 
#' @references
#' `r mieco_refs('lozupone2007')`
#'
#' @export
#' @examples
#'     weighted_unifrac(ex_counts, tree = ex_tree)
weighted_unifrac <- function (counts, tree = NULL, margin = 1L, pairs = NULL, clust = NULL, cpus = n_cpus()) {
  mieco_begin('weighted_unifrac')
  
  validate_args()
  
  dist_result(.Call(C_unifrac, W_UNIFRAC, counts, tree, margin, pairs, cpus, NULL), 'weighted_unifrac')
}


#' Normalized Weighted UniFrac
#' 
#' Weighted UniFrac normalized by the tree length to allow comparison between trees.
#' 
#' @inherit documentation
#' @inherit bdiv_percent_normalized
#' 
#' @family Phylogenetic metrics
#' @seealso `beta_div()`, `vignette('bdiv')`, `vignette('bdiv_guide')`
#' 
#' @details
#' The Normalized Weighted UniFrac distance is defined as:
#' \deqn{\frac{\sum_{i=1}^{n} L_i|P_i - Q_i|}{\sum_{i=1}^{n} L_i(P_i + Q_i)}}
#' 
#' Where:
#' * \eqn{n} : The number of branches in the tree.
#' * \eqn{L_i} : The length of the \eqn{i}-th branch.
#' * \eqn{P_i}, \eqn{Q_i} : The proportion of the community descending from branch \eqn{i} in sample P and Q.
#' 
#' @references
#' `r mieco_refs('lozupone2007')`
#'
#' @export
#' @examples
#'     normalized_unifrac(ex_counts, tree = ex_tree)
normalized_unifrac <- function (counts, tree = NULL, margin = 1L, pairs = NULL, clust = NULL, cpus = n_cpus()) {
  mieco_begin('normalized_unifrac')
  
  validate_args()
  warn_unrooted(tree)
  
  dist_result(.Call(C_unifrac, N_UNIFRAC, counts, tree, margin, pairs, cpus, NULL), 'normalized_unifrac')
}


#' Generalized UniFrac (GUniFrac)
#' 
#' A unified UniFrac distance that balances the weight of abundant and rare lineages.
#' 
#' @inherit documentation
#' @inherit bdiv_percent_normalized
#' 
#' @family Phylogenetic metrics
#' @seealso `beta_div()`, `vignette('bdiv')`, `vignette('bdiv_guide')`
#' 
#' @details
#' The Generalized UniFrac distance is defined as:
#' \deqn{\frac{\sum_{i=1}^{n} L_i(P_i + Q_i)^{\alpha}\left|\frac{P_i - Q_i}{P_i + Q_i}\right|}{\sum_{i=1}^{n} L_i(P_i + Q_i)^{\alpha}}}
#' 
#' Where:
#' * \eqn{n} : The number of branches in the tree.
#' * \eqn{L_i} : The length of the \eqn{i}-th branch.
#' * \eqn{P_i}, \eqn{Q_i} : The proportion of the community descending from branch \eqn{i} in sample P and Q.
#' * \eqn{\alpha} : A scalable weighting factor.
#' 
#' **Parameter: alpha**
#' 
#' The `alpha` parameter controls the weight given to abundant lineages. \eqn{\alpha = 1} corresponds to Weighted UniFrac, while \eqn{\alpha = 0} corresponds to Unweighted UniFrac.
#' 
#' @references
#' `r mieco_refs('chen2012')`
#'
#' @export
#' @examples
#'     generalized_unifrac(ex_counts, tree = ex_tree, alpha = 0.5)
generalized_unifrac <- function (counts, tree = NULL, alpha = 0.5, margin = 1L, pairs = NULL, clust = NULL, cpus = n_cpus()) {
  mieco_begin('generalized_unifrac')
  
  validate_args()
  warn_unrooted(tree)
  
  dist_result(.Call(C_unifrac, G_UNIFRAC, counts, tree, margin, pairs, cpus, alpha), 'generalized_unifrac')
}


#' Variance-Adjusted Weighted UniFrac
#' 
#' A weighted UniFrac that adjusts for the expected variance of the metric.
#' 
#' @inherit documentation
#' @inherit bdiv_percent_normalized
#' 
#' @family Phylogenetic metrics
#' @seealso `beta_div()`, `vignette('bdiv')`, `vignette('bdiv_guide')`
#' 
#' @details
#' The Variance-Adjusted Weighted UniFrac distance is defined as:
#' \deqn{\frac{\sum_{i=1}^{n} L_i\frac{|P_i - Q_i|}{\sqrt{(P_i + Q_i)(2 - P_i - Q_i)}} }{\sum_{i=1}^{n} L_i\frac{P_i + Q_i}{\sqrt{(P_i + Q_i)(2 - P_i - Q_i)}} }}
#' 
#' Where:
#' * \eqn{n} : The number of branches in the tree.
#' * \eqn{L_i} : The length of the \eqn{i}-th branch.
#' * \eqn{P_i}, \eqn{Q_i} : The proportion of the community descending from branch \eqn{i} in sample P and Q.
#' 
#' @references
#' `r mieco_refs('chang2011')`
#'
#' @export
#' @examples
#'     variance_adjusted_unifrac(ex_counts, tree = ex_tree)
variance_adjusted_unifrac <- function (counts, tree = NULL, margin = 1L, pairs = NULL, clust = NULL, cpus = n_cpus()) {
  mieco_begin('variance_adjusted_unifrac')
  
  validate_args()
  warn_unrooted(tree)
  
  dist_result(.Call(C_unifrac, V_UNIFRAC, counts, tree, margin, pairs, cpus, NULL), 'variance_adjusted_unifrac')
}
