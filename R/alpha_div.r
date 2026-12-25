# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# The metrics dominance(), gini(), goods_coverage(), heip(), hill(),
# mcintosh_evenness(), pielou(), renyi(), simpson_evenness(), strong() and
# tsallis(), and chao1()'s bias correction, follow skbio.diversity.alpha
# (scikit-bio 0.7.4), whose formulas and edge cases src/core/alpha_div.c ports;
# bwpd() is a modified port of scikit-bio 0.7.4's _phydiv()
# (skbio/diversity/alpha/_pd.py), always unrooted, with `theta` for its
# `weight` (see plans/phylo_hill.md). Both under this licence:
#
# Copyright (c) 2013--, scikit-bio development team.
# All rights reserved.
#
# Redistribution and use in source and binary forms, with or without
# modification, are permitted provided that the following conditions are
# met:
#
# * Redistributions of source code must retain the above copyright notice,
#   this list of conditions and the following disclaimer.
#
# * Redistributions in binary form must reproduce the above copyright
#   notice, this list of conditions and the following disclaimer in the
#   documentation and/or other materials provided with the distribution.
#
# * Neither the names scikit-bio, skbio, or biocore nor the names of its
#   contributors may be used to endorse or promote products derived from
#   this software without specific prior written permission.
#
# THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS
# IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO,
# THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR
# PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR
# CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL,
# EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO,
# PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR
# PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF
# LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING
# NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
# SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.


# Integer IDs for C code.
ADIV_ACE         <-  1L
ADIV_BERGER      <-  2L
ADIV_BRILLOUIN   <-  3L
ADIV_CHAO1       <-  4L
ADIV_FAITH       <-  5L
ADIV_FISHER      <-  6L
ADIV_INV_SIMPSON <-  7L
ADIV_MARGALEF    <-  8L
ADIV_MCINTOSH    <-  9L
ADIV_MENHINICK   <- 10L
ADIV_OBSERVED    <- 11L
ADIV_SHANNON     <- 12L
ADIV_SIMPSON     <- 13L
ADIV_SQUARES     <- 14L
ADIV_DOMINANCE   <- 15L
ADIV_GINI        <- 16L
ADIV_GOODS       <- 17L
ADIV_HEIP        <- 18L
ADIV_HILL        <- 19L
ADIV_MCINTOSH_E  <- 20L
ADIV_PIELOU      <- 21L
ADIV_RENYI       <- 22L
ADIV_SIMPSON_E   <- 23L
ADIV_STRONG      <- 24L
ADIV_TSALLIS     <- 25L
ADIV_HILL_PHYLO  <- 26L
ADIV_SHANNON_PHYLO <- 27L
ADIV_BWPD        <- 28L


#' Alpha Diversity Wrapper Function
#' 
#' @inherit documentation
#' @name alpha_div
#' 
#' @param metric   The name of an alpha diversity metric. One of `c('ace',
#'   'berger', 'brillouin', 'bwpd', 'chao1', 'dominance', 'faith', 'fisher',
#'   'gini', 'goods_coverage', 'heip', 'hill', 'hill_phylo', 'inv_simpson',
#'   'margalef', 'mcintosh', 'mcintosh_evenness', 'menhinick', 'mntd',
#'   'mpd', 'observed', 'pielou', 'renyi', 'shannon', 'shannon_phylo',
#'   'simpson', 'simpson_evenness', 'squares', 'strong', 'tsallis',
#'   'weighted_mntd', 'weighted_mpd')`. Case-insensitive and partial name
#'   matching is supported, as are scikit-bio's names (such as
#'   `'pielou_e'`, `'simpson_d'`, `'observed_features'` and `'enspie'`),
#'   and aliases such as `'raoq'` (Rao's quadratic entropy, which is
#'   [weighted_mpd()]). Programmatic access via `list_metrics('alpha')`.
#' 
#' @param taxa_dm   For [mpd()], [mntd()], [weighted_mpd()] and
#'   [weighted_mntd()] only: dissimilarities among the taxa, instead of
#'   `tree` (see [mpd()]).
#' 
#' @return A numeric vector, one value per sample, named by the samples.
#'   To compute several metrics, call `alpha_div()` once for each (see the
#'   examples).
#' 
#' @details
#' 
#' ## Integer Count Requirements
#' 
#' A frequent and critical error in alpha diversity analysis is providing the
#' wrong type of data to a metric's formula. Some indices are mathematically
#' defined based on counts of individuals and require raw, integer abundance
#' data. Others are based on proportional abundances and can accept either
#' integer counts (which are then converted to proportions) or pre-normalized
#' proportional data. Using proportional data with a metric that requires
#' integer counts will return an error message.
#' 
#' ### Requires Integer Counts Only
#' 
#' * Chao1  
#' * ACE
#' * Squares Richness Estimator
#' * Margalef's Index
#' * Menhinick's Index
#' * Fisher's Alpha
#' * Brillouin Index
#' * McIntosh Index
#' * McIntosh's Evenness
#' * Good's Coverage
#' 
#' ### Can Use Proportional Data
#' 
#' * Observed Features
#' * Shannon Index
#' * Gini-Simpson Index
#' * Inverse Simpson Index
#' * Hill Numbers, Rényi and Tsallis Entropies
#' * Pielou's, Heip's and Simpson's Evenness
#' * Berger-Parker Index
#' * Simpson's and Strong's Dominance Indices
#' * Gini Index
#' * Faith's PD
#' * MPD and MNTD, and their abundance-weighted forms (weighted MPD is Rao's
#'   quadratic entropy)
#' * Phylogenetic Hill numbers, phylogenetic entropy and BWPD
#' 
#' 
#' ## Differences from scikit-bio
#' 
#' The metrics follow `skbio.diversity.alpha` (scikit-bio 0.7.4), which
#' QIIME 2's `diversity alpha` runs, with these differences:
#' 
#' * Logarithms are natural. scikit-bio's `shannon()`, `pielou_e()` and
#'   `renyi()` take a `base`; divide mieco's [shannon()] and [renyi()] by
#'   `log(base)` instead. Pielou's evenness doesn't depend on the base.
#' * No `finite` option for [simpson()], [dominance()] and [inv_simpson()]
#'   (scikit-bio's estimator without replacement).
#' * The [gini()] index is computed by rectangles only (scikit-bio's default
#'   `method = "rectangles"`, not `"trapezoids"`).
#' * A sample with no observations is `NA` for every metric. scikit-bio
#'   gives `nan` for most metrics, but `0` for `chao1()` and `gini_index()`.
#' * `chao1(bias_corrected = FALSE)` is the classic formula, falling back on
#'   the bias-corrected one when a sample has no singletons or no doubletons,
#'   exactly as scikit-bio does.
#' 
#' 
#' @export
#' @examples
#'     # Example counts matrix
#'     ex_counts
#'     
#'     # Shannon diversity values
#'     alpha_div(ex_counts, 'Shannon')
#'     
#'     # Chao1 diversity values
#'     alpha_div(ex_counts, 'c')
#'     
#'     # Faith PD values
#'     alpha_div(ex_counts, 'faith', tree = ex_tree)
#'     
#'     # Hill number of order 1 (the exponential of Shannon's entropy)
#'     alpha_div(ex_counts, 'hill', q = 1)
#'     
#'     # Several metrics: one call each
#'     sapply(c('observed', 'shannon', 'pielou'), alpha_div, counts = ex_counts)
#'     
#'     
alpha_div <- function (
    counts, 
    metric, 
    norm   = 'percent', 
    cutoff = 10L, 
    digits = 3L, 
    tree   = NULL, 
    margin = 1L,
    q      = 2,
    bias_corrected = TRUE,
    cpus   = n_cpus(),
    taxa_dm = NULL,
    theta  = 0.5 ) {
  mieco_begin('alpha_div')
  
  metric <- match_metric(metric, div = 'alpha')
  args   <- mget(metric$params, environment())
  
  do.call(metric$func, args)
}


#' Abundance-based Coverage Estimator (ACE)
#' 
#' A non-parametric estimator of species richness that separates features into abundant and rare groups.
#' 
#' @inherit documentation
#' @inherit adiv_assert_integer
#' 
#' @family Richness metrics
#' @seealso `alpha_div()`, `vignette('adiv')`
#' 
#' @details
#' The ACE metric separates features into "abundant" and "rare" groups based on a cutoff (usually 10 counts). It assumes that the presence of abundant species is certain, while the true number of rare species must be estimated.
#' 
#' **Equations:**
#' 
#' \deqn{C_{ace} = 1 - \frac{F_1}{X_{rare}}}
#' 
#' \deqn{\gamma_{ace}^2 = \max\left[\frac{F_{rare} \sum_{i=1}^{r}i(i-1)F_i}{C_{ace}X_{rare}(X_{rare} - 1)} - 1, 0\right]}
#' 
#' \deqn{D_{ace} = F_{abund} + \frac{F_{rare}}{C_{ace}} + \frac{F_1}{C_{ace}}\gamma_{ace}^2}
#' 
#' Where:
#' * \eqn{r} : Rare cutoff (default 10). Features with \eqn{\le r} counts are considered rare.
#' * \eqn{F_i} : Number of features with exactly \eqn{i} counts.
#' * \eqn{F_1} : Number of features where \eqn{X_i = 1} (singletons).
#' * \eqn{F_{rare}} : Number of rare features where \eqn{X_i \le r}.
#' * \eqn{F_{abund}} : Number of abundant features where \eqn{X_i > r}.
#' * \eqn{X_{rare}} : Total counts belonging to rare features.
#' * \eqn{C_{ace}} : The sample abundance coverage estimator.
#' * \eqn{\gamma_{ace}^2} : The estimated coefficient of variation.
#' 
#' **Parameter: cutoff**
#' The integer threshold distinguishing rare from abundant species. Standard practice is to use 10.
#' 
#' @references
#' `r mieco_refs('chao1992')`
#'
#' @export
#' @examples
#'     ace(ex_counts)
ace <- function (counts, cutoff = 10L, margin = 1L, cpus = n_cpus()) {
  mieco_begin('ace')
  
  norm <- 'none'
  validate_args()
  assert_integer_counts()
  
  alpha_values_result(.Call(C_alpha_div, ADIV_ACE, counts, margin, norm, cpus, cutoff), 'ace')
}


#' Berger-Parker Index
#' 
#' A measure of the numerical importance of the most abundant species.
#' 
#' @inherit documentation
#' @inherit adiv_percent_normalized
#' 
#' @family Dominance metrics
#' @seealso `alpha_div()`, `vignette('adiv')`
#' 
#' @details
#' The Berger-Parker index is defined as the proportional abundance of the most dominant feature:
#' \deqn{\max(P_i)}
#' 
#' Where:
#' * \eqn{P_i} : Proportional abundance of the \eqn{i}-th feature.
#' 
#' **Base R Equivalent:**
#' ```r
#' x <- ex_counts[1,]
#' p <- x / sum(x)
#' max(p)
#' ```
#' 
#' @references
#' `r mieco_refs('berger1970')`
#'
#' @export
#' @examples
#'     berger(ex_counts)
berger <- function (counts, margin = 1L, cpus = n_cpus()) {
  mieco_begin('berger')
  
  norm <- 'percent'
  validate_args()
  
  alpha_values_result(.Call(C_alpha_div, ADIV_BERGER, counts, margin, norm, cpus, NULL), 'berger')
}


#' Brillouin Index
#' 
#' A diversity index derived from information theory, appropriate for fully censused communities.
#' 
#' @inherit documentation
#' @inherit adiv_assert_integer
#' 
#' @family Diversity metrics
#' @seealso `alpha_div()`, `vignette('adiv')`
#' 
#' @details
#' The Brillouin index is defined as:
#' \deqn{\frac{\ln{[(\sum_{i = 1}^{n} X_i)!]} - \sum_{i = 1}^{n} \ln{(X_i!)}}{\sum_{i = 1}^{n} X_i}}
#' 
#' Where:
#' * \eqn{n} : The number of features.
#' * \eqn{X_i} : Integer count of the \eqn{i}-th feature.
#' 
#' **Base R Equivalent:**
#' ```r
#' x <- ex_counts[1,]
#' # note: lgamma(x + 1) == log(x!)
#' (lgamma(sum(x) + 1) - sum(lgamma(x + 1))) / sum(x)
#' ```
#' 
#' @references
#' `r mieco_refs('brillouin1956')`
#'
#' @export
#' @examples
#'     brillouin(ex_counts)
brillouin <- function (counts, margin = 1L, cpus = n_cpus()) {
  mieco_begin('brillouin')
  
  norm <- 'none'
  validate_args()
  assert_integer_counts()
  
  alpha_values_result(.Call(C_alpha_div, ADIV_BRILLOUIN, counts, margin, norm, cpus, NULL), 'brillouin')
}


#' Chao1 Richness Estimator
#' 
#' A non-parametric estimator of the lower bound of species richness.
#' 
#' @inherit documentation
#' @inherit adiv_assert_integer
#' 
#' @family Richness metrics
#' @seealso `alpha_div()`, `vignette('adiv')`
#' 
#' @details
#' The Chao1 estimator uses the ratio of singletons to doubletons to
#' estimate the number of missing species. By default it is the
#' bias-corrected form (Chao 1987), as in scikit-bio and QIIME 2:
#' \deqn{n + \frac{F_1 (F_1 - 1)}{2 (F_2 + 1)}}
#' 
#' With `bias_corrected = FALSE`, it is the classic form (Chao 1984):
#' \deqn{n + \frac{(F_1)^2}{2 F_2}}
#' which is infinite when there are no doubletons. So, as scikit-bio's
#' `chao1(bias_corrected = False)`, the classic form is used only when
#' \eqn{F_1 > 0} and \eqn{F_2 > 0}, and the bias-corrected form otherwise.
#' 
#' Where:
#' * \eqn{n} : The number of observed features.
#' * \eqn{F_1} : Number of features observed once (singletons).
#' * \eqn{F_2} : Number of features observed twice (doubletons).
#' 
#' `vegan::estimateR()` and iNEXT multiply the bias-corrected term by
#' \eqn{(N - 1)/N}, where \eqn{N} is the number of observations, so their
#' estimates are slightly smaller than these for shallow samples with
#' singletons.
#' 
#' ecodive, the predecessor of mieco, used the classic form without the fallback,
#' which gave `Inf` without doubletons and `NaN` without singletons and
#' doubletons.
#' 
#' **Base R Equivalent:**
#' ```r
#' x  <- ex_counts[1,]
#' F1 <- sum(x == 1)
#' F2 <- sum(x == 2)
#' sum(x > 0) + F1 * (F1 - 1) / (2 * (F2 + 1))
#' ```
#' 
#' @references
#' `r mieco_refs('chao1984', 'chao1987')`
#'
#' @export
#' @examples
#'     chao1(ex_counts)
#'     
#'     # The classic form
#'     chao1(ex_counts, bias_corrected = FALSE)
chao1 <- function (counts, bias_corrected = TRUE, margin = 1L, cpus = n_cpus()) {
  mieco_begin('chao1')
  
  norm <- 'none'
  validate_args()
  assert_integer_counts()
  
  alpha_values_result(.Call(C_alpha_div, ADIV_CHAO1, counts, margin, norm, cpus, bias_corrected), 'chao1')
}


#' Faith's Phylogenetic Diversity (PD)
#' 
#' Calculates the sum of the branch lengths for all species present in a sample.
#' 
#' @inherit documentation
#' @inherit adiv_binary_normalized
#' 
#' @family Phylogenetic metrics
#' @seealso `alpha_div()`, `vignette('adiv')`
#' 
#' @details
#' Faith's PD is defined as:
#' \deqn{\sum_{i = 1}^{n} L_i A_i}
#' 
#' Where:
#' * \eqn{n} : The number of branches in the phylogenetic tree.
#' * \eqn{L_i} : The length of the \eqn{i}-th branch.
#' * \eqn{A_i} : A binary value (1 if any descendants of branch \eqn{i} are present in the sample, 0 otherwise).
#' 
#' @references
#' `r mieco_refs('faith1992')`
#'
#' @export
#' @examples
#'     faith(ex_counts, tree = ex_tree)
faith <- function (counts, tree = NULL, margin = 1L, cpus = n_cpus()) {
  mieco_begin('faith')
  
  norm <- 'none'
  validate_args()
  warn_unrooted(tree)
  
  alpha_values_result(.Call(C_alpha_div, ADIV_FAITH, counts, margin, norm, cpus, tree), 'faith')
}


#' Fisher's Alpha
#' 
#' A parametric diversity index assuming species abundances follow a log-series distribution.
#' 
#' @inherit documentation
#' @inherit adiv_assert_integer
#' 
#' @family Diversity metrics
#' @seealso `alpha_div()`, `vignette('adiv')`
#' 
#' @details
#' Fisher's Alpha (\eqn{\alpha}) is the parameter in the equation:
#' \deqn{\frac{n}{\alpha} = \ln{\left(1 + \frac{X_T}{\alpha}\right)}}
#' 
#' Where:
#' * \eqn{n} : The number of features.
#' * \eqn{X_T} : Total of all counts (sequencing depth).
#' 
#' The value of \eqn{\alpha} is solved for iteratively.
#' 
#' **Parameter: digits**
#' 
#' The precision (number of decimal places) to use when solving the equation.
#' 
#' @references
#' `r mieco_refs('fisher1943')`
#'
#' @export
#' @examples
#'     fisher(ex_counts)
fisher <- function (counts, digits = 3L, margin = 1L, cpus = n_cpus()) {
  mieco_begin('fisher')
  
  norm <- 'none'
  validate_args()
  assert_integer_counts()
  
  alpha_values_result(.Call(C_alpha_div, ADIV_FISHER, counts, margin, norm, cpus, digits), 'fisher')
}


#' Inverse Simpson Index
#' 
#' A transformation of the Simpson index that represents the "effective number of species".
#' 
#' @inherit documentation
#' @inherit adiv_percent_normalized
#' 
#' @family Diversity metrics
#' @seealso `alpha_div()`, `vignette('adiv')`
#' 
#' @details
#' The Inverse Simpson index is defined as:
#' \deqn{1 / \sum_{i = 1}^{n} P_i^2}
#' 
#' Where:
#' * \eqn{n} : The number of features.
#' * \eqn{P_i} : Proportional abundance of the \eqn{i}-th feature.
#' 
#' **Base R Equivalent:**
#' ```r
#' x <- ex_counts[1,]
#' p <- x / sum(x)
#' 1 / sum(p ** 2)
#' ```
#' 
#' @references
#' `r mieco_refs('simpson1949')`
#'
#' @export
#' @examples
#'     inv_simpson(ex_counts)
inv_simpson <- function (counts, margin = 1L, cpus = n_cpus()) {
  mieco_begin('inv_simpson')
  
  norm <- 'percent'
  validate_args()
  
  alpha_values_result(.Call(C_alpha_div, ADIV_INV_SIMPSON, counts, margin, norm, cpus, NULL), 'inv_simpson')
}


#' Margalef's Richness Index
#' 
#' A richness metric that normalizes the number of species by the log of the total sample size.
#' 
#' @inherit documentation
#' @inherit adiv_assert_integer
#' 
#' @family Richness metrics
#' @seealso `alpha_div()`, `vignette('adiv')`
#' 
#' @details
#' Margalef's index is defined as:
#' \deqn{\frac{n - 1}{\ln{X_T}}}
#' 
#' Where:
#' * \eqn{n} : The number of features.
#' * \eqn{X_T} : Total of all counts (sequencing depth).
#' 
#' **Base R Equivalent:**
#' ```r
#' x <- ex_counts[1,]
#' (sum(x > 0) - 1) / log(sum(x))
#' ```
#' 
#' @references
#' `r mieco_refs('margalef1958', 'gamito2010')`
#'
#' @export
#' @examples
#'     margalef(ex_counts)
margalef <- function (counts, margin = 1L, cpus = n_cpus()) {
  mieco_begin('margalef')
  
  norm <- 'none'
  validate_args()
  assert_integer_counts()
  
  alpha_values_result(.Call(C_alpha_div, ADIV_MARGALEF, counts, margin, norm, cpus, NULL), 'margalef')
}


#' McIntosh Index
#' 
#' A dominance index based on the Euclidean distance from the origin.
#' 
#' @inherit documentation
#' @inherit adiv_assert_integer
#' 
#' @family Dominance metrics
#' @seealso `alpha_div()`, `vignette('adiv')`
#' 
#' @details
#' The McIntosh index is defined as:
#' \deqn{\frac{X_T - \sqrt{\sum_{i = 1}^{n} (X_i)^2}}{X_T - \sqrt{X_T}}}
#' 
#' Where:
#' * \eqn{n} : The number of features.
#' * \eqn{X_i} : Integer count of the \eqn{i}-th feature.
#' * \eqn{X_T} : Total of all counts.
#' 
#' **Base R Equivalent:**
#' ```r
#' x <- ex_counts[1,]
#' (sum(x) - sqrt(sum(x^2))) / (sum(x) - sqrt(sum(x)))
#' ```
#' 
#' @references
#' `r mieco_refs('mcintosh1967')`
#'
#' @export
#' @examples
#'     mcintosh(ex_counts)
mcintosh <- function (counts, margin = 1L, cpus = n_cpus()) {
  mieco_begin('mcintosh')
  
  norm <- 'none'
  validate_args()
  assert_integer_counts()
  
  alpha_values_result(.Call(C_alpha_div, ADIV_MCINTOSH, counts, margin, norm, cpus, NULL), 'mcintosh')
}


#' Menhinick's Richness Index
#' 
#' A richness metric that normalizes the number of species by the square root of the total sample size.
#' 
#' @inherit documentation
#' @inherit adiv_assert_integer
#' 
#' @family Richness metrics
#' @seealso `alpha_div()`, `vignette('adiv')`
#' 
#' @details
#' Menhinick's index is defined as:
#' \deqn{\frac{n}{\sqrt{X_T}}}
#' 
#' Where:
#' * \eqn{n} : The number of features.
#' * \eqn{X_T} : Total of all counts.
#' 
#' **Base R Equivalent:**
#' ```r
#' x <- ex_counts[1,]
#' sum(x > 0) / sqrt(sum(x))
#' ```
#' 
#' @references
#' `r mieco_refs('menhinick1964')`
#'
#' @export
#' @examples
#'     menhinick(ex_counts)
menhinick <- function (counts, margin = 1L, cpus = n_cpus()) {
  mieco_begin('menhinick')
  
  norm <- 'none'
  validate_args()
  assert_integer_counts()
  
  alpha_values_result(.Call(C_alpha_div, ADIV_MENHINICK, counts, margin, norm, cpus, NULL), 'menhinick')
}


#' Observed Features
#' 
#' The count of unique features (richness) in a sample.
#' 
#' @inherit documentation
#' @inherit adiv_binary_normalized
#' 
#' @family Richness metrics
#' @seealso `alpha_div()`, `vignette('adiv')`
#' 
#' @details
#' Observed features is defined simply as the number of features with non-zero abundance:
#' \deqn{n}
#' 
#' **Base R Equivalent:**
#' ```r
#' x <- ex_counts[1,]
#' sum(x > 0)
#' ```
#' 
#' @export
#' @examples
#'     observed(ex_counts)
observed <- function (counts, margin = 1L, cpus = n_cpus()) {
  mieco_begin('observed')
  
  norm <- 'none'
  validate_args()
  
  alpha_values_result(.Call(C_alpha_div, ADIV_OBSERVED, counts, margin, norm, cpus, NULL), 'observed')
}


#' Shannon Diversity Index
#' 
#' A commonly used diversity index accounting for both abundance and evenness.
#' 
#' @inherit documentation
#' @inherit adiv_percent_normalized
#' 
#' @family Diversity metrics
#' @seealso `alpha_div()`, `vignette('adiv')`
#' 
#' @details
#' The Shannon index (entropy) is defined as:
#' \deqn{-\sum_{i = 1}^{n} P_i \times \ln(P_i)}
#' 
#' Where:
#' * \eqn{n} : The number of features.
#' * \eqn{P_i} : Proportional abundance of the \eqn{i}-th feature.
#' 
#' **Base R Equivalent:**
#' ```r
#' x <- ex_counts[1,]
#' p <- x / sum(x)
#' -sum(p * log(p))
#' ```
#' 
#' @references
#' `r mieco_refs('shannon1948', 'shannon1949')`
#'
#' @export
#' @examples
#'     shannon(ex_counts)
shannon <- function (counts, margin = 1L, cpus = n_cpus()) {
  mieco_begin('shannon')
  
  norm <- 'percent'
  validate_args()
  
  alpha_values_result(.Call(C_alpha_div, ADIV_SHANNON, counts, margin, norm, cpus, NULL), 'shannon')
}


#' Gini-Simpson Index
#' 
#' The probability that two entities taken at random from the dataset represent different types.
#' 
#' @inherit documentation
#' @inherit adiv_percent_normalized
#' 
#' @family Diversity metrics
#' @seealso `alpha_div()`, `vignette('adiv')`
#' 
#' @details
#' The Gini-Simpson index is defined as:
#' \deqn{1 - \sum_{i = 1}^{n} P_i^2}
#' 
#' Where:
#' * \eqn{n} : The number of features.
#' * \eqn{P_i} : Proportional abundance of the \eqn{i}-th feature.
#' 
#' **Base R Equivalent:**
#' ```r
#' x <- ex_counts[1,]
#' p <- x / sum(x)
#' 1 - sum(p ** 2)
#' ```
#' 
#' @references
#' `r mieco_refs('simpson1949')`
#'
#' @export
#' @examples
#'     simpson(ex_counts)
simpson <- function (counts, margin = 1L, cpus = n_cpus()) {
  mieco_begin('simpson')
  
  norm <- 'percent'
  validate_args()
  
  alpha_values_result(.Call(C_alpha_div, ADIV_SIMPSON, counts, margin, norm, cpus, NULL), 'simpson')
}


#' Squares Richness Estimator
#' 
#' A richness estimator based on the concept of "squares" (counts of species observed once or twice).
#' 
#' @inherit documentation
#' @inherit adiv_assert_integer
#' 
#' @family Richness metrics
#' @seealso `alpha_div()`, `vignette('adiv')`
#' 
#' @details
#' The Squares estimator is defined as:
#' \deqn{n + \frac{(F_1)^2 \sum_{i=1}^{n} (X_i)^2}{X_T^2 - nF_1}}
#' 
#' Where:
#' * \eqn{n} : The number of observed features.
#' * \eqn{X_T} : Total of all counts.
#' * \eqn{F_1} : Number of features observed once (singletons).
#' * \eqn{X_i} : Integer count of the \eqn{i}-th feature.
#' 
#' **Base R Equivalent:**
#' ```r
#' x  <- ex_counts[1,]
#' N  <- sum(x)      # sampling depth
#' S  <- sum(x > 0)  # observed features
#' F1 <- sum(x == 1) # singletons
#' S + ((sum(x^2) * (F1^2)) / ((N^2) - F1 * S))
#' ```
#' 
#' @references
#' `r mieco_refs('alroy2018')`
#'
#' @export
#' @examples
#'     squares(ex_counts)
squares <- function (counts, margin = 1L, cpus = n_cpus()) {
  mieco_begin('squares')
  
  norm <- 'none'
  validate_args()
  assert_integer_counts()
  
  alpha_values_result(.Call(C_alpha_div, ADIV_SQUARES, counts, margin, norm, cpus, NULL), 'squares')
}


#' Simpson's Dominance Index
#' 
#' The probability that two entities taken at random (with replacement) are
#' of the same type.
#' 
#' @inherit documentation
#' @inherit adiv_percent_normalized
#' 
#' @family Dominance metrics
#' @seealso `alpha_div()`, `vignette('adiv')`
#' 
#' @details
#' Simpson's dominance index \eqn{D} is defined as:
#' \deqn{\sum_{i = 1}^{n} P_i^2}
#' 
#' Where:
#' * \eqn{n} : The number of features.
#' * \eqn{P_i} : Proportional abundance of the \eqn{i}-th feature.
#' 
#' It is `1 - simpson()` (the Gini-Simpson index) and `1 / inv_simpson()`.
#' scikit-bio calls it `dominance()` and `simpson_d()`; both names are
#' aliases in [alpha_div()].
#' 
#' **Base R Equivalent:**
#' ```r
#' x <- ex_counts[1,]
#' p <- x / sum(x)
#' sum(p ** 2)
#' ```
#' 
#' @section Same names in other packages:
#' scikit-bio's `dominance()` is the same index.
#' 
#' @references
#' `r mieco_refs('simpson1949')`
#'
#' @export
#' @examples
#'     dominance(ex_counts)
dominance <- function (counts, margin = 1L, cpus = n_cpus()) {
  mieco_begin('dominance')
  
  norm <- 'percent'
  validate_args()
  
  alpha_values_result(.Call(C_alpha_div, ADIV_DOMINANCE, counts, margin, norm, cpus, NULL), 'dominance')
}


#' Gini Index
#' 
#' The inequality of the features' abundances: 0 when all features of the
#' table are equally abundant, approaching 1 when one feature has them all.
#' 
#' @inherit documentation
#' @inherit adiv_percent_normalized
#' 
#' @family Dominance metrics
#' @seealso `alpha_div()`, `vignette('adiv')`
#' 
#' @details
#' The Gini index is computed from the Lorenz curve of all \eqn{K} features
#' of the table, by rectangles, as scikit-bio's `gini_index()`:
#' \deqn{\max\left(0,\ 1 - \frac{2}{K} \sum_{j = 1}^{K} L_j\right)}
#' 
#' Where:
#' * \eqn{K} : The number of features in the table, including those absent
#'   from the sample.
#' * \eqn{L_j} : The Lorenz curve: the share of the sample's total held by
#'   the \eqn{j} least abundant features, \eqn{\sum_{i \le j} X_{(i)} / X_T},
#'   with \eqn{X_{(1)} \le \ldots \le X_{(K)}} the sorted abundances.
#' 
#' **The Gini index depends on how many features the table has,** including
#' features the sample lacks: each absent feature makes the sample look less
#' even. Filtering features out of a table (or adding all-zero ones)
#' changes it, so compare samples only from the same table. A sample of one
#' table with \eqn{K} features, all equally abundant, has index 0; a sample
#' with all its counts in one feature has index \eqn{1 - 2/K} (by
#' rectangles, the Lorenz curve's area is overestimated by \eqn{1/(2K)}).
#' 
#' `alpha_div(counts, 'gini')` is this index; the Gini-Simpson index is
#' `'simpson'`.
#' 
#' **Base R Equivalent:**
#' ```r
#' x <- ex_counts[1,]
#' L <- cumsum(sort(x)) / sum(x)
#' max(0, 1 - 2 * sum(L) / length(x))
#' ```
#' 
#' @section Same names in other packages:
#' scikit-bio's `gini_index()` is the same index (with its default
#' `method = "rectangles"`).
#' 
#' @references
#' `r mieco_refs('gini1912', 'wittebolle2009')`
#'
#' @export
#' @examples
#'     gini(ex_counts)
gini <- function (counts, margin = 1L, cpus = n_cpus()) {
  mieco_begin('gini')
  
  norm <- 'none'
  validate_args()
  
  alpha_values_result(.Call(C_alpha_div, ADIV_GINI, counts, margin, norm, cpus, NULL), 'gini')
}


#' Good's Coverage
#' 
#' The estimated fraction of a community's individuals that belong to the
#' features observed in the sample: a check that sequencing was deep
#' enough.
#' 
#' @inherit documentation
#' @inherit adiv_assert_integer
#' 
#' @family Coverage metrics
#' @seealso `alpha_div()`, `vignette('adiv')`
#' 
#' @details
#' Good's coverage is defined as:
#' \deqn{1 - \frac{F_1}{X_T}}
#' 
#' Where:
#' * \eqn{F_1} : Number of features observed once (singletons).
#' * \eqn{X_T} : Total of all counts (sequencing depth).
#' 
#' It is Good's (1953) estimate of the sample coverage: the probability
#' that the next individual drawn belongs to a feature already seen. A
#' sample of only singletons has coverage 0. Chao & Jost (2012) give a less
#' biased estimator, which uses doubletons too.
#' 
#' **Base R Equivalent:**
#' ```r
#' x <- ex_counts[1,]
#' 1 - sum(x == 1) / sum(x)
#' ```
#' 
#' @section Same names in other packages:
#' scikit-bio's `goods_coverage()` is the same estimate.
#' 
#' @references
#' `r mieco_refs('good1953', 'chao2012')`
#'
#' @export
#' @examples
#'     goods_coverage(ex_counts)
goods_coverage <- function (counts, margin = 1L, cpus = n_cpus()) {
  mieco_begin('goods_coverage')
  
  norm <- 'none'
  validate_args()
  assert_integer_counts()
  
  alpha_values_result(.Call(C_alpha_div, ADIV_GOODS, counts, margin, norm, cpus, NULL), 'goods_coverage')
}


#' Heip's Evenness
#' 
#' An evenness index derived from the exponential of Shannon's entropy.
#' 
#' @inherit documentation
#' @inherit adiv_percent_normalized
#' 
#' @family Evenness metrics
#' @seealso `alpha_div()`, `vignette('adiv')`
#' 
#' @details
#' Heip's evenness is defined as:
#' \deqn{\frac{e^H - 1}{n - 1}}
#' 
#' Where:
#' * \eqn{H} : Shannon's entropy, `shannon()`.
#' * \eqn{n} : The number of observed features.
#' 
#' A sample with one feature has evenness 1, as in scikit-bio.
#' 
#' **Base R Equivalent:**
#' ```r
#' x <- ex_counts[1,]
#' p <- x[x > 0] / sum(x)
#' (exp(-sum(p * log(p))) - 1) / (length(p) - 1)
#' ```
#' 
#' @references
#' `r mieco_refs('heip1974a')`
#'
#' @export
#' @examples
#'     heip(ex_counts)
heip <- function (counts, margin = 1L, cpus = n_cpus()) {
  mieco_begin('heip')
  
  norm <- 'percent'
  validate_args()
  
  alpha_values_result(.Call(C_alpha_div, ADIV_HEIP, counts, margin, norm, cpus, NULL), 'heip')
}


#' Hill Numbers
#' 
#' The effective number of species of order \eqn{q}: how many equally
#' abundant features would give the same diversity.
#' 
#' @inherit documentation
#' @inherit adiv_percent_normalized
#' 
#' @family Diversity metrics
#' @seealso `alpha_div()`, `renyi()`, `tsallis()`, `vignette('adiv')`
#' 
#' @details
#' The Hill number of order \eqn{q} is defined as:
#' \deqn{{}^qD = \left(\sum_{i = 1}^{n} P_i^q\right)^{1/(1-q)}}
#' 
#' with its limits \eqn{{}^1D = e^H} (\eqn{H}: Shannon's entropy) and
#' \eqn{{}^\infty D = 1 / \max(P_i)}.
#' 
#' Where:
#' * \eqn{n} : The number of features.
#' * \eqn{P_i} : Proportional abundance of the \eqn{i}-th feature.
#' 
#' The order sets how much weight abundant features get. The Hill numbers
#' are a profile that unifies the common indices:
#' * \eqn{q = 0}: richness, `observed()`.
#' * \eqn{q = 1}: the exponential of Shannon's entropy, `exp(shannon())`,
#'   which weighs every feature by its frequency (Jost 2006).
#' * \eqn{q = 2}: the inverse Simpson index, `inv_simpson()`.
#' * \eqn{q = \infty}: the inverse Berger-Parker index, `1 / berger()`.
#' 
#' The default order, 2, is scikit-bio's, which makes `hill()` equal to
#' `inv_simpson()`; give `q` for any other order.
#' [renyi()] is `log(hill())`, and [tsallis()] is another function of it.
#' 
#' Observed Hill numbers grow with sequencing depth, most for small
#' \eqn{q}; compare samples at equal depth, for instance with
#' [alpha_div_rarefied()].
#' 
#' **Base R Equivalent:**
#' ```r
#' x <- ex_counts[1,]
#' q <- 2
#' p <- x[x > 0] / sum(x)
#' sum(p ** q) ** (1 / (1 - q))
#' ```
#' 
#' @section Same names in other packages:
#' scikit-bio's `hill()` is the same (its `order` is `q`).
#' `vegan::renyi(x, scales, hill = TRUE)` gives a profile of Hill numbers
#' over several orders.
#' 
#' @references
#' `r mieco_refs('hill1973', 'jost2006')`
#'
#' @export
#' @examples
#'     hill(ex_counts)
#'     
#'     # Richness, exp(Shannon), inverse Simpson
#'     sapply(c(0, 1, 2), function (q) hill(ex_counts, q = q))
hill <- function (counts, q = 2, margin = 1L, cpus = n_cpus()) {
  mieco_begin('hill')
  
  norm <- 'percent'
  validate_args()
  
  alpha_values_result(.Call(C_alpha_div, ADIV_HILL, counts, margin, norm, cpus, as.double(q)), 'hill', paste('q =', format(q)))
}


#' McIntosh's Evenness
#' 
#' An evenness index derived from the McIntosh index.
#' 
#' @inherit documentation
#' @inherit adiv_assert_integer
#' 
#' @family Evenness metrics
#' @seealso `alpha_div()`, `mcintosh()`, `vignette('adiv')`
#' 
#' @details
#' McIntosh's evenness is defined as:
#' \deqn{\frac{\sqrt{\sum_{i = 1}^{n} (X_i)^2}}{\sqrt{(X_T - n + 1)^2 + n - 1}}}
#' 
#' Where:
#' * \eqn{n} : The number of observed features.
#' * \eqn{X_i} : Integer count of the \eqn{i}-th feature.
#' * \eqn{X_T} : Total of all counts.
#' 
#' This follows scikit-bio's `mcintosh_e()` (Heip & Engels 1974).
#' 
#' **Base R Equivalent:**
#' ```r
#' x <- ex_counts[1,]
#' n <- sum(x > 0)
#' sqrt(sum(x^2)) / sqrt((sum(x) - n + 1)^2 + n - 1)
#' ```
#' 
#' @references
#' `r mieco_refs('heip1974b')`
#'
#' @export
#' @examples
#'     mcintosh_evenness(ex_counts)
mcintosh_evenness <- function (counts, margin = 1L, cpus = n_cpus()) {
  mieco_begin('mcintosh_evenness')
  
  norm <- 'none'
  validate_args()
  assert_integer_counts()
  
  alpha_values_result(.Call(C_alpha_div, ADIV_MCINTOSH_E, counts, margin, norm, cpus, NULL), 'mcintosh_evenness')
}


#' Pielou's Evenness
#' 
#' Shannon's entropy relative to its largest possible value for the number
#' of observed features.
#' 
#' @inherit documentation
#' @inherit adiv_percent_normalized
#' 
#' @family Evenness metrics
#' @seealso `alpha_div()`, `shannon()`, `vignette('adiv')`
#' 
#' @details
#' Pielou's evenness \eqn{J} is defined as:
#' \deqn{\frac{H}{\ln n}}
#' 
#' Where:
#' * \eqn{H} : Shannon's entropy, `shannon()`.
#' * \eqn{n} : The number of observed features.
#' 
#' It is one of the alpha diversity outputs of QIIME 2's `core-metrics`
#' (`evenness_vector`). It doesn't depend on the base of the logarithm.
#' 
#' A sample with one feature has evenness 1, as in scikit-bio (where
#' `vegan::diversity(x) / log(vegan::specnumber(x))` gives `NaN`).
#' 
#' **Base R Equivalent:**
#' ```r
#' x <- ex_counts[1,]
#' p <- x[x > 0] / sum(x)
#' -sum(p * log(p)) / log(length(p))
#' ```
#' 
#' @references
#' `r mieco_refs('pielou1966')`
#'
#' @export
#' @examples
#'     pielou(ex_counts)
pielou <- function (counts, margin = 1L, cpus = n_cpus()) {
  mieco_begin('pielou')
  
  norm <- 'percent'
  validate_args()
  
  alpha_values_result(.Call(C_alpha_div, ADIV_PIELOU, counts, margin, norm, cpus, NULL), 'pielou')
}


#' Rényi Entropy
#' 
#' The generalized entropy of order \eqn{q}: the logarithm of the Hill
#' number of the same order.
#' 
#' @inherit documentation
#' @inherit adiv_percent_normalized
#' 
#' @family Diversity metrics
#' @seealso `alpha_div()`, `hill()`, `tsallis()`, `vignette('adiv')`
#' 
#' @details
#' Rényi's entropy of order \eqn{q} is defined as:
#' \deqn{{}^qH = \frac{1}{1 - q} \ln \sum_{i = 1}^{n} P_i^q}
#' 
#' with its limits \eqn{{}^1H = H} (Shannon's entropy) and
#' \eqn{{}^\infty H = -\ln \max(P_i)}; \eqn{{}^0H} is the log of the number
#' of observed features.
#' 
#' Where:
#' * \eqn{n} : The number of features.
#' * \eqn{P_i} : Proportional abundance of the \eqn{i}-th feature.
#' 
#' It is `log(hill(counts, q))`. A sample with one feature has entropy 0.
#' Logarithms are natural; for another base \eqn{b}, divide by `log(b)`.
#' The default order, 2, is scikit-bio's.
#' 
#' **Base R Equivalent:**
#' ```r
#' x <- ex_counts[1,]
#' q <- 2
#' p <- x[x > 0] / sum(x)
#' log(sum(p ** q)) / (1 - q)
#' ```
#' 
#' @section Same names in other packages:
#' scikit-bio's `renyi()` is the same (its `order` is `q`).
#' `vegan::renyi()` gives a profile over several orders (`scales`).
#' 
#' @references
#' `r mieco_refs('renyi1961')`
#'
#' @export
#' @examples
#'     renyi(ex_counts)
#'     renyi(ex_counts, q = 1) # Shannon's entropy
renyi <- function (counts, q = 2, margin = 1L, cpus = n_cpus()) {
  mieco_begin('renyi')
  
  norm <- 'percent'
  validate_args()
  
  alpha_values_result(.Call(C_alpha_div, ADIV_RENYI, counts, margin, norm, cpus, as.double(q)), 'renyi', paste('q =', format(q)))
}


#' Simpson's Evenness
#' 
#' The inverse Simpson index relative to the number of observed features.
#' 
#' @inherit documentation
#' @inherit adiv_percent_normalized
#' 
#' @family Evenness metrics
#' @seealso `alpha_div()`, `inv_simpson()`, `vignette('adiv')`
#' 
#' @details
#' Simpson's evenness is defined as:
#' \deqn{\frac{1}{n \sum_{i = 1}^{n} P_i^2}}
#' 
#' Where:
#' * \eqn{n} : The number of observed features.
#' * \eqn{P_i} : Proportional abundance of the \eqn{i}-th feature.
#' 
#' It is `inv_simpson() / observed()`.
#' 
#' **Base R Equivalent:**
#' ```r
#' x <- ex_counts[1,]
#' p <- x[x > 0] / sum(x)
#' 1 / (length(p) * sum(p ** 2))
#' ```
#' 
#' @references
#' `r mieco_refs('smith1996')`
#'
#' @export
#' @examples
#'     simpson_evenness(ex_counts)
simpson_evenness <- function (counts, margin = 1L, cpus = n_cpus()) {
  mieco_begin('simpson_evenness')
  
  norm <- 'percent'
  validate_args()
  
  alpha_values_result(.Call(C_alpha_div, ADIV_SIMPSON_E, counts, margin, norm, cpus, NULL), 'simpson_evenness')
}


#' Strong's Dominance Index
#' 
#' The largest gap between the cumulative share of the most abundant
#' features and the share they would have if all were equally abundant.
#' 
#' @inherit documentation
#' @inherit adiv_percent_normalized
#' 
#' @family Dominance metrics
#' @seealso `alpha_div()`, `vignette('adiv')`
#' 
#' @details
#' Strong's dominance index is defined as:
#' \deqn{\max_{i} \left( \frac{c_i}{X_T} - \frac{i}{n} \right)}
#' 
#' Where:
#' * \eqn{n} : The number of observed features.
#' * \eqn{c_i} : The sum of the \eqn{i} largest counts.
#' * \eqn{X_T} : Total of all counts.
#' 
#' **Base R Equivalent:**
#' ```r
#' x <- ex_counts[1,]
#' x <- sort(x[x > 0], decreasing = TRUE)
#' max(cumsum(x) / sum(x) - seq_along(x) / length(x))
#' ```
#' 
#' @section Same names in other packages:
#' scikit-bio's `strong()` is the same index.
#' 
#' @references
#' `r mieco_refs('strong2002')`
#'
#' @export
#' @examples
#'     strong(ex_counts)
strong <- function (counts, margin = 1L, cpus = n_cpus()) {
  mieco_begin('strong')
  
  norm <- 'none'
  validate_args()
  
  alpha_values_result(.Call(C_alpha_div, ADIV_STRONG, counts, margin, norm, cpus, NULL), 'strong')
}


#' Tsallis Entropy
#' 
#' The non-additive generalized entropy of order \eqn{q}.
#' 
#' @inherit documentation
#' @inherit adiv_percent_normalized
#' 
#' @family Diversity metrics
#' @seealso `alpha_div()`, `hill()`, `renyi()`, `vignette('adiv')`
#' 
#' @details
#' Tsallis's entropy of order \eqn{q} is defined as:
#' \deqn{{}^qS = \frac{1}{q - 1} \left(1 - \sum_{i = 1}^{n} P_i^q\right)}
#' 
#' with its limits \eqn{{}^1S = H} (Shannon's entropy) and
#' \eqn{{}^\infty S = 0}.
#' 
#' Where:
#' * \eqn{n} : The number of features.
#' * \eqn{P_i} : Proportional abundance of the \eqn{i}-th feature.
#' 
#' At \eqn{q = 0} it is the number of observed features minus 1, and at
#' \eqn{q = 2} the Gini-Simpson index, `simpson()`. A sample with one
#' feature has entropy 0. The default order, 2, is scikit-bio's.
#' 
#' **Base R Equivalent:**
#' ```r
#' x <- ex_counts[1,]
#' q <- 2
#' p <- x[x > 0] / sum(x)
#' (1 - sum(p ** q)) / (q - 1)
#' ```
#' 
#' @section Same names in other packages:
#' scikit-bio's `tsallis()` is the same (its `order` is `q`).
#' 
#' @references
#' `r mieco_refs('tsallis1988')`
#'
#' @export
#' @examples
#'     tsallis(ex_counts)
tsallis <- function (counts, q = 2, margin = 1L, cpus = n_cpus()) {
  mieco_begin('tsallis')
  
  norm <- 'percent'
  validate_args()
  
  alpha_values_result(.Call(C_alpha_div, ADIV_TSALLIS, counts, margin, norm, cpus, as.double(q)), 'tsallis', paste('q =', format(q)))
}


#' Phylogenetic Hill Numbers
#' 
#' Phylogenetic diversity of order \eqn{q} (Chao, Chiu & Jost 2010): the
#' total branch length of a sample, with each branch counted by how much of
#' the sample's abundance lies below it. Order 0 is Faith's PD; higher
#' orders discount branches that lead only to rare features.
#' 
#' @inherit documentation
#' @inherit adiv_percent_normalized
#' 
#' @param q   The order: a single number of at least 0, where `Inf` is
#'        allowed. `0` gives [faith()], `1` a transform of
#'        [shannon_phylo()], and `2` a transform of Rao's quadratic entropy
#'        ([weighted_mpd()]). Default: `2`, as [hill()].
#' 
#' @family Phylogenetic metrics
#' @seealso `alpha_div()`, [hill()], [shannon_phylo()], [bwpd()],
#'   [root_midpoint()], `vignette('adiv')`
#' 
#' @details
#' For one sample, let \eqn{L_b} be the length of branch \eqn{b} (the edge
#' above a node of the tree), and \eqn{a_b} the proportion of the sample's
#' abundance found in the tips below it. Over the branches \eqn{B} with
#' \eqn{a_b > 0} (the branches from the sample's features up to the root,
#' Faith's set), the **mean base change** is
#' \deqn{\bar{T} = \sum_{b \in B} L_b a_b,}
#' the abundance-weighted mean distance from a feature to the root, and the
#' phylogenetic Hill number of order \eqn{q} is
#' \deqn{{}^qPD(\bar{T}) = \bar{T} \cdot {}^q\bar{D}(\bar{T}), \quad
#'   {}^q\bar{D}(\bar{T}) = \left(\sum_{b \in B} \frac{L_b}{\bar{T}}
#'   a_b^q\right)^{1/(1-q)},}
#' with the limits \eqn{{}^1\bar{D} = \exp(H_p / \bar{T})}, where
#' \eqn{H_p} is Allen's phylogenetic entropy ([shannon_phylo()]), and
#' \eqn{{}^\infty\bar{D} = 1 / \max a_b} (over branches of positive
#' length).
#' 
#' \eqn{{}^q\bar{D}} is the **effective number of lineages**: the number of
#' equally abundant, equally long lineages, each of length \eqn{\bar{T}},
#' that would have the same diversity. `hill_phylo()` returns
#' \eqn{{}^qPD}, in branch-length units; divide it by \eqn{\bar{T}} for
#' \eqn{{}^q\bar{D}}, with \eqn{\bar{T} = \sum_j p_j h_j} (\eqn{p_j} the
#' features' proportions, \eqn{h_j} their distances to the root, as from
#' `ape::node.depth.edgelength(tree)[1:Ntip]`).
#' 
#' Special values:
#' * \eqn{q = 0}: \eqn{\sum_{b \in B} L_b}, exactly [faith()].
#' * \eqn{q = 1}: \eqn{\bar{T} \exp(H_p / \bar{T})}.
#' * \eqn{q = 2}: \eqn{\bar{T}^2 / (\bar{T} - Q/2)}, where \eqn{Q} is Rao's
#'   quadratic entropy over patristic distances, [weighted_mpd()]: since
#'   \eqn{\sum_b L_b a_b^2 = \bar{T} - Q/2}.
#' * One feature: its distance to the root.
#' * A star tree whose branches all have length \eqn{L}: \eqn{L} times
#'   [hill()].
#' 
#' Values decrease as \eqn{q} grows. A sample whose features all sit at the
#' root (\eqn{\bar{T} = 0}) is `NA` for \eqn{q > 0}.
#' 
#' 
#' **The root and the time scale**
#' 
#' \eqn{\bar{T}} and the branch proportions are measured from the root, as
#' for [faith()], so the values depend on where the tree is rooted. Root an
#' unrooted tree (for example from FastTree) first, e.g. with
#' [root_midpoint()]; [bwpd()] doesn't depend on the root.
#' 
#' On an ultrametric tree, \eqn{\bar{T}} is the root's age, the same for
#' every sample. On other trees (most microbiome trees) each sample has its
#' own \eqn{\bar{T}}, as Chao, Chiu & Jost (2010) propose, which keeps
#' \eqn{q = 0} equal to Faith's PD. iNEXT.3D instead uses one reference
#' time for every sample (`PDreftime`, by default the age of the root), and
#' lengthens a sample's root path until its deepest feature reaches it, so
#' the two agree on ultrametric trees, and otherwise for the samples that
#' hold a feature as deep as the reference time.
#' 
#' 
#' **Other packages**
#' 
#' * entropart's `ChaoPD(Ps, q, PhyloTree, Normalize = FALSE)` is
#'   \eqn{{}^qPD}, and its default `Normalize = TRUE` is \eqn{{}^q\bar{D}}.
#' * iNEXT.3D's `ObsAsy3D(diversity = "PD", method = "Observed", PDtype =
#'   "PD")` is \eqn{{}^qPD} on an ultrametric tree (see above for other
#'   trees), and `PDtype = "meanPD"` is \eqn{{}^qPD} divided by its
#'   reference time.
#' * hilldiv's `hill_div(count, qvalue, tree)` (ultrametric trees only) is
#'   \eqn{{}^q\bar{D}}, \eqn{{}^qPD / T}. Its \eqn{q = 1} differs from the
#'   limit by about \eqn{3 \times 10^{-6}} (relative).
#' 
#' None of these function names is the same as mieco's.
#' 
#' @references
#' `r mieco_refs('chao2010', 'chao2014a', 'alberdi2019')`
#'
#' @export
#' @examples
#'     hill_phylo(ex_counts, tree = ex_tree)
#'     
#'     # Order 0 is Faith's PD
#'     hill_phylo(ex_counts, tree = ex_tree, q = 0)
#'     faith(ex_counts, tree = ex_tree)
#'     
#'     # A profile over orders
#'     sapply(c(0, 1, 2, Inf), function (q) hill_phylo(ex_counts, ex_tree, q = q))
hill_phylo <- function (counts, tree = NULL, q = 2, margin = 1L, cpus = n_cpus()) {
  mieco_begin('hill_phylo')
  
  norm <- 'none'
  validate_args()
  warn_unrooted(tree)
  
  alpha_values_result(.Call(C_alpha_div, ADIV_HILL_PHYLO, counts, margin, norm, cpus, list(tree, q)), 'hill_phylo', paste('q =', format(q)))
}


#' Phylogenetic Entropy
#' 
#' Allen et al.'s (2009) phylogenetic generalisation of Shannon's entropy:
#' each branch of the tree contributes its length times the Shannon term of
#' the proportion of the sample's abundance below it.
#' 
#' @inherit documentation
#' @inherit adiv_percent_normalized
#' 
#' @family Phylogenetic metrics
#' @seealso `alpha_div()`, [shannon()], [hill_phylo()], [root_midpoint()],
#'   `vignette('adiv')`
#' 
#' @details
#' With \eqn{L_b} the length of branch \eqn{b} and \eqn{a_b} the proportion
#' of the sample's abundance in the tips below it,
#' \deqn{H_p = -\sum_{b} L_b \, a_b \ln a_b}
#' (natural logarithms), over the branches with \eqn{a_b > 0}. Branches
#' between the sample's features and the root (\eqn{a_b = 1}) contribute 0.
#' 
#' * One feature: 0.
#' * A star tree whose branches all have length \eqn{L}: \eqn{L} times
#'   [shannon()].
#' * It gives the phylogenetic Hill number of order 1:
#'   \eqn{{}^1PD = \bar{T} \exp(H_p / \bar{T})}, with \eqn{\bar{T}} the
#'   abundance-weighted mean distance from the features to the root (see
#'   [hill_phylo()]).
#' 
#' \eqn{a_b} is measured from the root, so the values depend on where the
#' tree is rooted (as for [faith()]); root an unrooted tree first, e.g. with
#' [root_midpoint()].
#' 
#' entropart's `AllenH(Ps, q = 1, PhyloTree, Normalize = FALSE)` gives the
#' same values (its default, `Normalize = TRUE`, divides by \eqn{\bar{T}}
#' on an ultrametric tree). No other package's function has this name.
#' 
#' @references
#' `r mieco_refs('allen2009')`
#'
#' @export
#' @examples
#'     shannon_phylo(ex_counts, tree = ex_tree)
shannon_phylo <- function (counts, tree = NULL, margin = 1L, cpus = n_cpus()) {
  mieco_begin('shannon_phylo')
  
  norm <- 'none'
  validate_args()
  warn_unrooted(tree)
  
  alpha_values_result(.Call(C_alpha_div, ADIV_SHANNON_PHYLO, counts, margin, norm, cpus, list(tree, 0)), 'shannon_phylo')
}


#' Balance-Weighted Phylogenetic Diversity (BWPD)
#' 
#' McCoy & Matsen's (2013) abundance-weighted, unrooted phylogenetic
#' diversity: each branch counts by how evenly the sample's abundance is
#' split across it. It doesn't depend on where (or whether) the tree is
#' rooted, and depends less on sequencing depth than Faith's PD, because
#' rare features add little.
#' 
#' @inherit documentation
#' @inherit adiv_percent_normalized
#' 
#' @param theta   How strongly the balance weights count: a single number
#'        between 0 and 1. `0` ignores abundances (the unrooted PD), `1`
#'        weights each branch by its full balance. Default: `0.5`, among the
#'        values McCoy & Matsen (2013) found to separate community states
#'        best.
#' 
#' @family Phylogenetic metrics
#' @seealso `alpha_div()`, [faith()], [hill_phylo()], `vignette('adiv')`
#' 
#' @details
#' With \eqn{L_b} the length of branch \eqn{b}, and \eqn{a_b} the
#' proportion of the sample's abundance on one side of it,
#' \deqn{\text{BWPD}_\theta = \sum_{b : 0 < a_b < 1} L_b
#'   \big(2 \min(a_b, 1 - a_b)\big)^{\theta}.}
#' A branch with the whole sample on one side (between the sample's
#' features and the root, or leading only to absent features) contributes
#' nothing, so the root never matters, and a branch that splits the sample
#' in half counts fully.
#' 
#' * \eqn{\theta = 0}: the **unrooted PD** (Pardi & Goldman 2007), the
#'   total length of the smallest subtree that connects the sample's
#'   features, ignoring abundances.
#' * \eqn{\theta = 1}: the fully balance-weighted PD (guppy `fpd`'s `bwpd`
#'   column).
#' * One feature: 0.
#' 
#' scikit-bio's `phydiv(counts, taxa, tree, rooted = False, weight =
#' theta)` computes the same; it names the variants \eqn{\text{uPD}}
#' (\eqn{\theta = 0}), \eqn{\text{uPD}_w} (\eqn{\theta = 1}) and
#' \eqn{\text{uPD}_{w\theta}}.
#' 
#' 
#' **Differences from scikit-bio**
#' 
#' * `theta` is scikit-bio's `weight`.
#' * Always unrooted. scikit-bio's `phydiv()` computes the rooted variant
#'   when the tree's root has two children and `rooted` is not given.
#' * A sample with no observations is `NA` (scikit-bio gives 0).
#' 
#' No other package's function has this name.
#' 
#' @references
#' `r mieco_refs('mccoy2013', 'pardi2007')`
#'
#' @export
#' @examples
#'     bwpd(ex_counts, tree = ex_tree)
#'     
#'     # The unrooted PD, and fully weighted
#'     bwpd(ex_counts, tree = ex_tree, theta = 0)
#'     bwpd(ex_counts, tree = ex_tree, theta = 1)
bwpd <- function (counts, tree = NULL, theta = 0.5, margin = 1L, cpus = n_cpus()) {
  mieco_begin('bwpd')
  
  norm <- 'none'
  validate_args()
  
  alpha_values_result(.Call(C_alpha_div, ADIV_BWPD, counts, margin, norm, cpus, list(tree, theta)), 'bwpd', if (!isTRUE(all.equal(theta, 0.5))) paste('theta =', format(theta)))
}
