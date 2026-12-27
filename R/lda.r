# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit



#' Linear Discriminant Analysis (LDA)
#'
#' Supervised ordination of samples from a few features: Fisher's linear
#' discriminants, the axes along which known groups are furthest apart
#' relative to the variation within them. Gives the same scores,
#' coefficients and proportion of trace as `MASS::lda()`, and, up to a
#' constant factor, the same scores as scikit-learn's
#' `LinearDiscriminantAnalysis`.
#'
#' @inherit pseudocount_section
#' @inheritParams plsda
#' @inheritParams split_ordination
#'
#' @param counts  A numeric matrix of feature values (samples \eqn{\times}
#'        features), or any of the table types listed under "Input Types".
#'        It needs more samples than features: at least the number of
#'        features plus the number of groups (see "Singular tables").
#'
#' @param prior   The prior probability of each group: a numeric vector
#'        with one positive value per group, named by group or else in the
#'        order of the groups (a factor's levels, otherwise sorted), adding
#'        up to 1. It weights each group's mean in the centre of the scores
#'        and in the between-group variance, as in `MASS::lda()`. Default:
#'        `NULL`, the proportion of samples in each group.
#'
#' @param n_axes   The number of discriminant axes to return. Default:
#'        `NULL`, which means as many as there are, up to 3. There are at
#'        most \eqn{g - 1} for \eqn{g} groups, and no more than the
#'        number of features; a larger `n_axes` is reduced to that.
#'
#' @return A numeric matrix with one row per sample and one column per
#'   discriminant axis, named `"LD1"`, `"LD2"`, etc., as described in
#'   "Ordination result" below. The values are the discriminant scores, as
#'   `predict(MASS::lda(...))$x` gives them. Attributes:
#'
#'   * `method`: `"lda"`.
#'   * `eig`: The ratio of the between-group to the within-group variance
#'     (mean squares) of the scores on each axis: `MASS::lda()`'s `svd`,
#'     squared (the "canonical F statistics").
#'   * `prop`: Each axis's proportion of the sum of `eig` over all the
#'     discriminant axes: `MASS::lda()`'s "proportion of trace", and
#'     scikit-learn's `explained_variance_ratio_`.
#'   * `scaling`: The coefficients of the discriminants: one row per
#'     feature and one column per axis (`MASS::lda()`'s `scaling`). The
#'     scores are the table, minus `prior %*% means`, times `scaling`.
#'   * `means`: The mean of each feature in each group: one row per group
#'     and one column per feature.
#'   * `prior`: The prior probabilities, named by group.
#'   * `groups`: Each sample's group, as a factor whose levels are the
#'     groups, in the order of the rows of `means`.
#'
#' @details
#'
#' **Method**
#'
#' Let \eqn{X} be the normalized table, \eqn{m_k} the mean of group \eqn{k}
#' (of \eqn{n_k} samples, with prior \eqn{\pi_k}), and
#' \eqn{\bar{x} = \sum_k \pi_k m_k}{xbar = sum(pi_k m_k)}. With \eqn{W}
#' the pooled within-group covariance (each sample minus its group's mean,
#' divisor \eqn{n - g}) and \eqn{B} the between-group covariance
#' \eqn{\sum_k n \pi_k (m_k - \bar{x})(m_k - \bar{x})^T / (g - 1)}{sum(n pi_k (m_k - xbar)(m_k - xbar)') / (g - 1)}
#' (with the default priors, \eqn{n \pi_k = n_k}), the discriminant axes
#' \eqn{a} maximize \eqn{a^T B a / a^T W a}, the ratio of the
#' between-group to the within-group variance of the scores (Fisher 1936).
#' They are the eigenvectors of \eqn{W^{-1} B}, and the ratios its
#' eigenvalues, `eig`. Each axis is scaled so that the pooled within-group
#' variance of its scores is 1, and the scores are
#' \eqn{(x - \bar{x})^T a}{(x - xbar)' a}, for every sample \eqn{x}.
#'
#' As in scikit-learn's `"svd"` solver, \eqn{W} and \eqn{B} are never
#' formed: the axes come from the SVD of the within-group residuals (each
#' feature scaled by its within-group standard deviation), which spheres
#' \eqn{W}, then the SVD of the weighted group means in that sphered
#' space. Axes whose singular value is below \eqn{10^{-4}} times the first
#' are dropped, as both references do.
#'
#'
#' **Singular tables**
#'
#' LDA needs \eqn{W} to be invertible: more samples than features plus
#' groups, and no feature that is constant within every group or a linear
#' combination of others within groups (as relative abundances that add up
#' to 1 are). Otherwise `lda()` stops with an error (scikit-learn and
#' `MASS::lda()` drop the null directions with a warning, but the axes
#' they then report depend on rounding). Microbiome tables have far more
#' taxa than samples, so use [capda()] instead: canonical analysis of
#' principal coordinates (Anderson & Willis 2003) runs LDA on the first
#' few axes of [pcoa()], choosing how many by how well they classify the
#' samples, and tests the separation of the groups by permutation.
#' `capda(dm, groups, n_pcoa_axes = 5)` gives the same scores as
#' `lda(pcoa(dm, n_axes = 5), groups)`. A few axes of [pca()] also work.
#'
#'
#' **Validate the separation**
#'
#' LDA is supervised: it looks for the directions that separate the
#' groups, so its plots separate them, if not as readily as [plsda()]'s,
#' even when the groups don't differ. Don't read the plot as evidence of a
#' difference. Test it with a permutation test of the distances, such as
#' [permanova()], or estimate the error rate of classifying new samples by
#' cross-validation.
#'
#'
#' **Matching MASS and scikit-learn**
#'
#' `lda()` gives the same scores, `scaling`, group means and proportion of
#' trace as `MASS::lda()` and its `predict()`, up to the sign of each axis,
#' and `eig` is the square of its `svd`. scikit-learn's
#' `LinearDiscriminantAnalysis(solver = "svd")` divides the within-group
#' covariance by \eqn{n} rather than \eqn{n - g}, so its `transform()`
#' scores and `scalings_` are larger by \eqn{\sqrt{n / (n - g)}}{sqrt(n / (n - g))};
#' its `explained_variance_ratio_` is `prop`. Its priors that don't add up
#' to 1 are rescaled with a warning; here they are an error.
#'
#'
#' **Same names in other packages**
#'
#' `MASS::lda()` shares its name with mieco's `lda()`, and MASS is often
#' attached: whichever package was attached last masks the other's. Write
#' `mieco::lda()`, or use [count_ord()], which always runs mieco's, to
#' be sure. Elsewhere, "LDA" also means latent Dirichlet allocation (topic
#' models), and LEfSe's "LDA score" is an effect size from this method.
#'
#'
#' **Axis signs and reproducibility**
#'
#' An axis's sign is arbitrary, so different software can return mirror
#' images of the same axis. `lda()` flips each axis so that its largest
#' score in absolute value is positive, and flips its column of `scaling`
#' with it. Results are identical from run to run and for any number of
#' `cpus`.
#'
#' @references
#' `r mieco_refs('fisher1936', 'anderson2003', 'venables2002', 'pedregosa2011')`
#'
#' @inheritSection ordination_section Ordination result
#' @inheritSection documentation Input Types
#'
#' @inheritSection mieco_split Splitting an ordination
#'
#' @seealso [capda()], [plsda()], [pca()], [pcoa()], [permanova()], [count_ord()]
#'
#' @export
#' @examples
#'     # LDA of iris: three groups, so two discriminant axes.
#'     ord <- lda(iris[, 1:4], 'Species', iris)
#'     plot(ord)
#'     attr(ord, 'prop')
#'     attr(ord, 'scaling')
#'
#'     # Microbiome tables have more taxa than samples: use a few PCoA axes,
#'     # or capda(), which chooses how many.
#'     grp <- rep(c('a', 'b'), length.out = nrow(ex_counts))
#'     pc  <- pcoa(bray(ex_counts), n_axes = 2)
#'     lda(pc, grp)
#'
#'     # Supervised: always validate the separation, e.g. with PERMANOVA.
#'     permanova(bray(ex_counts), grp, permutations = 99)
#'
lda <- function (
    counts, groups, data = NULL, margin = 1L, norm = 'none',
    pseudocount = 'auto', prior = NULL, n_axes = NULL, split = NULL,
    cpus = n_cpus() ) {
  native_fn('lda')
}
