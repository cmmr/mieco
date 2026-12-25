# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# dca() is written from published descriptions of the method (Hill & Gauch
# 1980), the documentation of vegan's decorana() and of CANOCO, and
# experiments on decorana()'s outputs. No source of DECORANA's or vegan's
# was read. The computations are in src/core/dca.c.



#' Detrended Correspondence Analysis (DCA)
#'
#' Unconstrained ordination of samples from their feature abundances: a
#' correspondence analysis whose second and later axes have the arch that a
#' long gradient leaves there flattened out, and whose axes are stretched
#' to units of species turnover (Hill & Gauch 1980). Its first axis's
#' **gradient length** is still widely used to choose between linear and
#' unimodal methods. Gives the same results as `vegan::decorana()`.
#'
#' **Prefer NMDS for showing samples.** DCA is offered for the gradient
#' length, and for comparison with published work. Detrending removes any
#' second gradient that happens to depend on the first along with the
#' arch, and it can add shapes of its own, typically a triangle or a
#' diamond. In simulations of communities with known gradients, non-metric
#' multidimensional scaling recovered them more reliably (Minchin 1987).
#' Use [nmds()] on a [bray()] distance matrix instead, or [ca()] to see
#' the arch.
#'
#' @inheritParams ca
#' @inheritParams split_ordination
#'
#' @param n_segments   How many segments the earlier axes are cut into to
#'        detrend a later one: a whole number from 10 to 46. More segments
#'        follow a sharper arch, and remove more besides. The same as `mk`
#'        in `vegan::decorana()`. Default: `26`
#'
#' @param n_rescales   How many times to rescale each axis, so that species
#'        turnover is even along it: a whole number from 0 to 20. With `0`,
#'        axes are neither stretched nor in units of turnover, though their
#'        average scale is. The same as `iresc` in `vegan::decorana()`.
#'        Default: `4`
#'
#' @param downweight   Give rare features less weight? Features that are
#'        less than a fifth as frequent as the commonest have their
#'        abundances reduced in proportion (see "Rare features" below). The
#'        same as `iweigh` in `vegan::decorana()`. Default: `FALSE`
#'
#' @return A numeric matrix with one row per sample and one column per axis,
#'   named `"DCA1"`, `"DCA2"`, etc., as described in "Ordination result"
#'   below. The values are what `vegan::scores(vegan::decorana(counts))`
#'   returns, in units of species turnover (SD), with 0 at the samples'
#'   weighted mean. Its attributes are:
#'
#'   * `method`: `"dca"`.
#'   * `eig`: The eigenvalue of each axis, from the averaging that finds it,
#'     detrended but not yet rescaled: `vegan`'s "Decorana values".
#'   * `prop`: `NA`. The axes don't divide up the table's inertia, so there
#'     is no proportion explained.
#'   * `axis_lengths`: **The gradient lengths**, in SD units: the range of
#'     the sample scores on each axis (`vegan`'s "Axis lengths"). `NA` for
#'     an axis that only separates samples that share no features.
#'   * `loadings`: The species scores: one row per feature and one column
#'     per axis, on the same scale as the samples:
#'     `vegan::scores(x, display = "species")`. A sample's score is the
#'     weighted mean of its features'. Features with no observations get
#'     `0`.
#'   * `dispersion`: The weighted variance of the sample scores over that of
#'     the species scores, on the finished axes: what `vegan` prints as
#'     "Eigenvalues". The same as `eig` for the first axis when
#'     `n_rescales = 0`.
#'   * `origin`: How far each axis's origin is from its first sample. Add it
#'     to an axis for DECORANA's own scale, on which the lowest sample score
#'     is 0.
#'   * `weights`: Each sample's weight, its share of the table's grand
#'     total (summing to 1), named by sample. [plot()][ord_plots] uses them
#'     for the centres and covariances of its group `ellipses` and
#'     `spiders`.
#'   * `downweights`: With `downweight = TRUE`, what each feature's
#'     abundances were multiplied by.
#'
#'   `as.data.frame(x, part = "axes")` has the eigenvalues, dispersions and
#'   gradient lengths in one table.
#'
#' @details
#'
#' **Gradient length: a linear or a unimodal method?**
#'
#' An axis's length says how much the community turns over along it. A
#' species that rises and falls along the gradient as a normal curve has a
#' standard deviation of about 1, so it appears, peaks and disappears again
#' within about 4 units, and samples 4 units apart have hardly any species
#' in common. A common rule of thumb looks at the longest axis, usually the
#' first (Leps & Smilauer 2003):
#'
#' * **More than 4 SD**: species peak and vanish along the gradient, so
#'   unimodal methods suit: [cca()], [ca()].
#' * **Less than 3 SD**: species mostly just increase or decrease, so linear
#'   methods suit: [rda()], [pca()].
#' * **In between**, either will do.
#'
#' It is a rule for choosing between those two families, and no test of
#' anything. Linear methods on Hellinger-transformed counts
#' (`rda(counts, norm = "hellinger")`), and distance-based ones ([dbrda()])
#' work for long gradients too (Legendre & Gallagher 2001).
#'
#' ```r
#' attr(dca(counts), 'axis_lengths')
#' ```
#'
#'
#' **Method**
#'
#' Correspondence analysis averages back and forth: a sample's score is the
#' weighted mean of its species' scores, and a species' the weighted mean of
#' its samples', until neither changes but for a constant factor, the
#' eigenvalue. DCA changes two things.
#'
#' *Detrending.* For the second and later axes, each round of averaging
#' first removes from the sample scores any trend along the axes already
#' found. An axis is cut into `n_segments` equal segments. The weighted mean
#' score is taken over every three neighbouring segments, then the mean of
#' every three neighbouring means, and that is subtracted from the scores of
#' the samples in the middle segment. For a third axis, this is done along
#' the first axis, the second, and the first again, and so on.
#'
#' *Rescaling.* The axis found is then stretched where samples hold species
#' of similar scores, and shrunk where theirs are spread out, until the
#' variance of the species' scores within a sample is about 1 all along. In
#' each round, the axis is cut into five segments per unit of its length
#' (at least 10, at most 45). A segment's within-sample variance is that of
#' its samples, corrected for how few species they have, and smoothed over
#' the segments around it; with \eqn{v} that variance and \eqn{L} the
#' axis's length, the segment's length is divided by
#' \eqn{\sqrt{v + 0.2 / L}}. Before and after each round, the whole axis
#' is scaled so that the variance averages 1.
#'
#' For given earlier axes, an axis is the leading eigenvector of a fixed
#' matrix (not a symmetric one), so `dca()` finds it by Arnoldi iteration,
#' from products with the table's non-zero values alone. A sparse table is
#' never made dense.
#'
#'
#' **Rare features**
#'
#' `downweight = TRUE` measures how frequent a feature is by its effective
#' number of samples, \eqn{(\sum x)^2 / \sum x^2} over its abundances
#' \eqn{x}: the number of samples it is in, if equally abundant in each.
#' Features with less than a fifth of the largest such number have their
#' abundances multiplied by their share of that fifth (Hill 1979), as
#' `vegan::downweight()` does.
#'
#'
#' **Matching vegan**
#'
#' `dca()` gives the same sample and species scores, decorana values,
#' eigenvalues (`dispersion`) and axis lengths as `vegan::decorana()`, which
#' is DECORANA with the corrections of Oksanen & Minchin (1997), signs of
#' the axes included. The decorana values agree to 10 digits or more, and the
#' scores to between 5 and 9, which is as far as `decorana()`'s own iteration
#' goes before it stops; `dca()` goes on to rounding. The differences:
#'
#' * `n_axes` can be any number; `decorana()` always gives 4 axes. Axes with
#'   an eigenvalue of 0, common with few samples, are left out with a
#'   warning, where `decorana()` returns zeros.
#' * `ira = 1`, basic reciprocal averaging, is [ca()]. The piecewise
#'   transformation of the abundances (`before`, `after`) and the shortest
#'   gradient to rescale (`short`) are not offered.
#' * **Samples with a single feature** have no variance within them, and how
#'   far `decorana()` smooths around them depends on rounding, and on the
#'   units of the table: it can give other results for `counts / 100`.
#'   `dca()` gives the same results in any units, and usually `decorana()`'s
#'   for tables of large counts.
#' * **Samples that share no features** with the others make a first axis that
#'   only tells the groups apart, with an eigenvalue of 1 and nothing to
#'   scale it by. `dca()` warns, and gives the axis no length. With three
#'   groups or more, that axis isn't unique. Analyse such groups on their
#'   own.
#'
#' Hill's original program could differ in the last decimals, and with the
#' order of the samples (Oksanen & Minchin 1997).
#'
#'
#' **Same names in other packages**
#'
#' `vegan` calls this method `decorana()`, so nothing is masked.
#'
#'
#' **Axis signs and reproducibility**
#'
#' An eigenvector's sign is arbitrary, and DCA's rescaling is not quite the
#' same from either end. `dca()` puts the species furthest from the centre
#' on the positive side, before rescaling, as `decorana()` does. Results are
#' identical from run to run and for any number of `cpus`.
#'
#' @references
#' `r mieco_refs('hill1980', 'hill1979', 'minchin1987', 'oksanen1997', 'leps2003', 'legendre2001')`
#'
#' @inheritSection ordination_section Ordination result
#' @inheritSection documentation Input Types
#'
#' @inheritSection mieco_split Splitting an ordination
#'
#' @seealso [ca()], [cca()], [rda()], [nmds()], [count_ord()]
#'
#' @export
#' @examples
#'     counts <- round(iris[, 1:4] * 10)
#'     ord    <- dca(counts)
#'     ord
#'
#'     # The gradient lengths, in SD units: far below 3, so a linear method
#'     # (rda() or pca()) suits these data.
#'     attr(ord, 'axis_lengths')
#'     as.data.frame(ord, part = 'axes')
#'
#'     plot(ord, 'Species', iris)
#'
dca <- function (
    counts, margin = 1L, n_axes = 3L, n_segments = 26L, n_rescales = 4L,
    downweight = FALSE, data = NULL, split = NULL, cpus = n_cpus() ) {
  mieco_begin('dca')
  if (!is.null(split)) return (split_run(environment()))

  validate_counts()
  validate_margin()
  validate_cpus()

  k          <- ord_k(n_axes)
  n_segments <- ord_arg(
    n_segments, '`n_segments` must be a whole number from 10 to 46.',
    whole = TRUE, lo = 10, hi = 46 )
  n_rescales <- ord_arg(
    n_rescales, '`n_rescales` must be a whole number from 0 to 20.',
    whole = TRUE, lo = 0, hi = 20 )
  if (!isTRUE(downweight) && !isFALSE(downweight))
    stop_input('`downweight` must be TRUE or FALSE.', arg = 'downweight')

  dims <- cca_dims(counts, margin)
  n    <- dims$n
  p    <- dims$p
  dn   <- dims$dn

  if (n < 2) {
    if (n == 1 && p > 0) cca_empty_check(counts, margin, dn[[1]], 'DCA')
    none <- numeric(0)
    res  <- list(
      scores = matrix(none, n, 0), loadings = matrix(none, p, 0),
      eig = none, eig_final = none, origin = none, length = none, w = rep(1, n),
      v = if (downweight) rep(1, p) )
  }
  else {
    res <- .Call(C_dca, counts, margin, k, n_segments, n_rescales, downweight, cpus)

    if (!is.null(res$empty))
      stop_input(cca_empty_msg(res$empty, dn[[1]], 'DCA'))

    if (!res$converged) # nocov start
      warning('DCA did not converge; coordinates may be inexact.', call. = FALSE)
    # nocov end
  }

  m <- ncol(res$scores)
  if (m < min(k, n - 1L))
    axes_warning(m, min(k, n - 1L))

  axes <- if (m > 0) paste0('DCA', seq_len(m))
  if (anyNA(res$length))
    warning(
      paste(axes[is.na(res$length)], collapse = ', '), ' only separates groups of samples that ',
      'share no features, and has no gradient length. Analyse the groups on their own.',
      call. = FALSE )

  dimnames(res$loadings) <- list(dn[[2]], axes)
  per_axis <- function (x) stats::setNames(x, axes)

  ord_result(
    res$scores, 'dca', dn[[1]], prefix = 'DCA',
    eig          = res$eig,
    axis_lengths = per_axis(res$length),
    loadings     = res$loadings,
    dispersion   = per_axis(res$eig_final),
    origin       = per_axis(res$origin),
    weights      = cca_row_weights(res$w, dn[[1]]),
    downweights  = if (!is.null(res$v)) stats::setNames(res$v, dn[[2]]) )
}
