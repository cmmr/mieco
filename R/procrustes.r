# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# The rotation follows scipy.linalg.orthogonal_procrustes(), and the
# symmetric statistic scipy.spatial.procrustes(), from SciPy 1.18.1
# (BSD-3-Clause; see src/core/procrustes.c and inst/COPYRIGHTS).



#' Procrustes Rotation of One Ordination onto Another
#'
#' Rotates, reflects, and optionally dilates (uniformly scales) one
#' ordination, `ord`, to fit another of the same samples, `target`, as
#' closely as possible, and reports how close the fit is: the Procrustes sum
#' of squares, \eqn{m^2}. Use it to ask how similar two pictures of the same
#' samples are: the same samples under two beta diversity metrics, say, or
#' from 16S and from shotgun metagenomics. Gives the same results as
#' `vegan::procrustes()`. [procrustes_test()] tests whether the fit is better
#' than chance (PROTEST).
#'
#' @inheritParams documentation
#'
#' @param ord  The ordination to rotate onto `target`: a numeric matrix (or
#'        data frame) with one row per sample and one column per axis, such
#'        as from [pcoa()], [nmds()], [pca()], or [umap()]; or a `dist`
#'        object, such as from [beta_div()], which is first ordinated with
#'        [pcoa()].
#'
#' @param target  The ordination that `ord` is fitted to, in any of the
#'        forms `ord` takes. When both `ord` and `target` have sample (row)
#'        names, `target`'s rows are matched to `ord`'s by name; otherwise
#'        they must be in the same order.
#'
#' @param axes  Which axes (columns) of `ord` and `target` to use: whole
#'        numbers, as in [envfit()]. When one of the two has fewer columns
#'        than asked for, it is padded with columns of zeros, as in
#'        `vegan::procrustes()`. Default: `NULL`, the first
#'        `min(ncol(ord), ncol(target))` axes.
#'
#' @param n_axes  When `ord` or `target` is a `dist` object, the number of
#'        PCoA axes to compute from it, as in [pcoa()]. Ignored otherwise.
#'        Default: `3`.
#'
#' @param symmetric  Use the symmetric Procrustes statistic: scale both `ord`
#'        and `target` to unit sum of squares first, so that \eqn{m^2} is
#'        between 0 and 1 and is the same whichever of the two is rotated.
#'        As `vegan::procrustes()`'s `symmetric`. Default: `FALSE`.
#'
#' @param dilate  Allow a uniform dilation (scaling) of `ord`, as well as the
#'        rotation and reflection. `vegan::procrustes()`'s `scale`, renamed
#'        because `scale` means "standardise each feature" elsewhere in
#'        mieco. Default: `TRUE`.
#'
#' @param data  Only for `split`: a data frame of sample metadata with the column
#'        that it names, whose rows are matched to the samples by row name
#'        (else in their order).
#'
#' @param split  To rotate the ordination separately within each level of a column
#'        of `data` (each body site, say), on that level's samples alone: its
#'        name, or one value per sample. Give distances, which are ordinated
#'        within each level; an ordination of all the samples is divided as it
#'        is. The plot has a panel per level. See "Splitting other analyses"
#'        below, and [mieco_split]. `NULL` (the default) for one analysis of
#'        all the samples.
#'
#' @return The rotated `ord`: a numeric matrix, a mieco result of kind `ord`
#'   (see [mieco]), with
#'   one row per sample and one column per axis (named for `target`'s axes),
#'   as `vegan::procrustes()`'s `Yrot`. It is centred, and in `target`'s
#'   frame: `target`'s centred coordinates (scaled to unit sum of squares, if
#'   `symmetric`) are attribute `target`. Its attributes:
#'
#'   * `method`: `'procrustes'`.
#'   * `eig`, `prop`: `NA` for each axis, as Procrustes rotation has no
#'     eigenvalues.
#'   * `ss`: The Procrustes sum of squares, \eqn{m^2}: the sum of squared
#'     distances between `target` and the rotated `ord`. vegan's `ss`.
#'   * `rotation`: The \eqn{k \times k} orthogonal matrix that rotates (and
#'     possibly reflects) the centred `ord` onto `target`. vegan's
#'     `rotation`.
#'   * `translation`: The shift that takes the centroid of the rotated and
#'     dilated `ord` to that of `target`, one value per axis, so that
#'     `dilation * ord %*% rotation + translation` (adding `translation` to
#'     each row of the uncentred `ord`) gives the fitted coordinates. Zero
#'     when `symmetric`, as both are centred first. vegan's `translation`.
#'   * `dilation`: The dilation factor applied to `ord`: 1 when `dilate =
#'     FALSE`. vegan's `scale`.
#'   * `residuals`: Each sample's distance between `target` and the rotated
#'     `ord`, as `residuals()` of a `vegan::procrustes()` result.
#'   * `symmetric`: Whether the symmetric statistic was used.
#'   * `target`: `target`'s coordinates as fitted: centred, scaled to unit
#'     sum of squares if `symmetric`, and padded with zeros to the same
#'     axes. vegan's `X`.
#'
#' @details
#'
#' **Method**
#'
#' Procrustes analysis (Gower 1975; Gower & Dijksterhuis 2004) centres `ord`
#' (\eqn{Y}) and `target` (\eqn{X}), both \eqn{n \times k}, and finds the
#' orthogonal matrix \eqn{A} (a rotation, possibly with a reflection) and
#' the dilation \eqn{c} that minimise
#' \deqn{m^2 = \| X - c Y A \|^2}
#' (the sum of squared differences). With \eqn{X^\top Y = U \Sigma V^\top}
#' (singular value decomposition), \eqn{A = V U^\top}, as in SciPy's
#' `orthogonal_procrustes()`, and
#' \eqn{c = \mathrm{tr}(\Sigma) / \mathrm{tr}(Y^\top Y)}, or 1 when
#' `dilate = FALSE`.
#'
#' The ordinary (non-symmetric) \eqn{m^2} depends on the scales of `ord`
#' and `target`, and on which one is rotated. With `symmetric = TRUE`, both
#' are first scaled to unit sum of squares, so that
#' \eqn{m^2 = 1 - \mathrm{tr}(\Sigma)^2} lies between 0 and 1 and is the
#' same either way round: SciPy's `scipy.spatial.procrustes()` "disparity".
#' [procrustes_test()] reports \eqn{r = \sqrt{1 - m^2}}, this symmetric
#' Procrustes correlation.
#'
#' Rotation can't make up for a different number of axes: compare the same
#' number from each ordination, as the default `axes` does.
#'
#'
#' **Differences from vegan::procrustes()**
#'
#' * The argument order: `procrustes(ord, target)` rotates `ord` onto
#'   `target`, as `vegan::procrustes(target, ord)` (vegan's `procrustes(X,
#'   Y)` rotates `Y` onto `X`).
#' * `dilate` is vegan's `scale`.
#' * By default, the axes both have in common are used; vegan pads the one
#'   with fewer axes with zeros. Give `axes` to do the same.
#' * `ord` and `target` may be `dist` objects, and their samples are
#'   matched by name.
#' * The result is the rotated ordination itself, with the rest as
#'   attributes. `plot()` draws it with an arrow from each sample to its
#'   place in `target` (see [ord_plots]); there is no `fitted()`
#'   method.
#'
#'
#' **Same names in other packages**
#'
#' `vegan::procrustes()` takes its arguments the other way round (see
#' above). When both packages are attached, the one attached last masks the
#' other: call `mieco::procrustes()` to be sure.
#'
#' @inheritSection mieco_split Splitting other analyses
#'
#' @references
#' `r mieco_refs('gower1975', 'gower2004', 'peresneto2001')`
#'
#' @seealso [procrustes_test()], [pcoa()], [nmds()], [mantel()]
#'
#' @export
#' @examples
#'     # The same samples under two beta diversity metrics: 30 samples
#'     # along a gradient that favours some genera at one end and others
#'     # at the other.
#'     set.seed(1)
#'     grad   <- seq(-2, 2, length.out = 30)
#'     counts <- sapply(1:20, function (j) rpois(30, 5 * exp(grad * (j - 10.5) / 5)))
#'     rownames(counts) <- paste0('S', 1:30)
#'
#'     bc <- pcoa(bray(counts), n_axes = 2)
#'     jc <- pcoa(jaccard(counts), n_axes = 2)
#'
#'     fit <- procrustes(jc, bc)
#'     fit
#'     attr(fit, 'ss')
#'     attr(fit, 'residuals')
#'
#'     # Each sample's arrow points to where it lies in the target.
#'     plot(fit)
#'
#'     # Symmetric: m^2 between 0 and 1.
#'     attr(procrustes(jc, bc, symmetric = TRUE), 'ss')
#'
#'     # Distances are ordinated with pcoa() first.
#'     attr(procrustes(jaccard(counts), bray(counts), n_axes = 2), 'ss')
#'
procrustes <- function (
    ord, target, axes = NULL, symmetric = FALSE, dilate = TRUE,
    n_axes = 3L, data = NULL, split = NULL, cpus = n_cpus() ) {
  native_fn('procrustes')
}



#' Procrustes Randomization Test (PROTEST)
#'
#' Tests whether two ordinations of the same samples agree better than
#' chance: PROTEST (Jackson 1995; Peres-Neto & Jackson 2001). The statistic
#' is the symmetric Procrustes correlation, \eqn{r = \sqrt{1 - m^2}}, from
#' [procrustes()] with `symmetric = TRUE`, and its p-value comes from
#' permutations of `ord`'s samples. Gives the same statistic as
#' `vegan::protest()`, and the same p-values for the same permutations,
#' computed in parallel C.
#'
#' @inheritParams procrustes
#' @inheritParams mantel
#'
#' @param strata  Permute samples only within these groups (blocks), for
#'        designs such as repeated measures: a vector with one value per
#'        sample, matched to `ord`'s samples by name when it has names,
#'        otherwise in the same order. Default: `NULL` (free permutation).
#'
#' @param p_adjust  With `split`, how to adjust the levels' p-values: any method of
#'        [stats::p.adjust()]. Giving it without `split` is an error. Default:
#'        `'holm'`.
#'
#' @param data  Only for `split`: a data frame of sample metadata with the column
#'        that it names, whose rows are matched to the samples by row name
#'        (else in their order).
#'
#' @param split  To test the agreement separately within each level of a column of
#'        `data` (each body site, say), on that level's samples alone: its
#'        name, or one value per sample. Give distances, which are ordinated
#'        within each level; an ordination of all the samples is divided as it
#'        is. The result is then a row per level, and a chart of them. See
#'        "Splitting" below, and [mieco_split]. `NULL` (the default) for one
#'        analysis of all the samples.
#'
#' @param split_adjust  With `split`: `'all'` (the default) adjusts the p-values by
#'        `p_adjust` over all the levels together, `'level'` within each level
#'        alone.
#'
#' @return A list, a mieco result of kind `c("procrustes_test", "test")`
#'   (see [mieco_kinds]), with:
#'
#'   * `statistic`: The symmetric Procrustes correlation, `c(r = ...)`:
#'     \eqn{\sqrt{1 - m^2}}. `vegan::protest()`'s `t0`.
#'   * `p_value`: The permutation p-value: the proportion of permutations,
#'     counting the observed one, with \eqn{r} at least as large.
#'   * `z`: The standardized effect size, `(r - mean(r_perm)) / sd(r_perm)`.
#'   * `n_perm`: The number of permutations.
#'   * `ss`: The symmetric Procrustes sum of squares, \eqn{m^2}.
#'     `vegan::protest()`'s `ss`.
#'   * `n`: The number of samples.
#'   * `n_axes`: The number of axes compared (after any zero-padding).
#'   * `procrustes`: The fit: [procrustes()]'s result (an ordination), with
#'     `symmetric = TRUE`, which [plot_scatter()] draws.
#'   * `permutation`: How samples were permuted: `'free'`, `'within strata'`,
#'     or `'supplied matrix'`.
#'
#'   Attribute `r_perm` is a vector of the statistics of the permutations, as
#'   `vegan::protest()`'s `t`. `as.data.frame()` gives the main results as
#'   one row.
#'
#' @details
#'
#' **Method**
#'
#' Both configurations are centred and scaled to unit sum of squares. The
#' rows of `ord` are then permuted, and the symmetric Procrustes correlation
#' recomputed: the sum of the singular values of the \eqn{k \times k}
#' cross-product of the two. The p-value is
#' \eqn{(1 + \#\{r_{perm} \ge r\}) / (1 + permutations)}, where, as in
#' vegan, permuted statistics within `sqrt(.Machine$double.eps)` of the
#' observed one count as ties.
#'
#' The test is the same whichever of `ord` and `target` is permuted, and,
#' because the statistic is symmetric, whichever is rotated.
#'
#'
#' **Speed and reproducibility**
#'
#' Each permutation is one pass over the samples, \eqn{O(n k^2)}, and a
#' \eqn{k \times k} singular value decomposition; permutations run in
#' parallel. They come from `seed`, not from R's random number generator, so
#' p-values are identical from run to run and for any number of `cpus`, and
#' agree with `vegan::protest()`'s exactly when the same `permutations`
#' matrix is given to both.
#'
#'
#' **Differences from vegan::protest()**
#'
#' * The name: `procrustes_test()`, not `protest()`, so that it sorts beside
#'   [procrustes()].
#' * The argument order, as for [procrustes()]: `procrustes_test(ord,
#'   target)` is `vegan::protest(target, ord)`. The statistic and p-value
#'   are the same either way round.
#' * The default `axes`, as for [procrustes()].
#'
#' @inheritSection mieco_split Splitting
#'
#' @references
#' `r mieco_refs('jackson1995', 'peresneto2001')`
#'
#' @seealso [procrustes()], [mantel()]
#'
#' @export
#' @examples
#'     # 30 samples along a gradient that favours some genera at one end
#'     # and others at the other.
#'     set.seed(1)
#'     grad   <- seq(-2, 2, length.out = 30)
#'     counts <- sapply(1:20, function (j) rpois(30, 5 * exp(grad * (j - 10.5) / 5)))
#'     rownames(counts) <- paste0('S', 1:30)
#'
#'     bc <- pcoa(bray(counts), n_axes = 2)
#'     jc <- pcoa(jaccard(counts), n_axes = 2)
#'
#'     # Do the Bray-Curtis and Jaccard PCoAs agree?
#'     res <- procrustes_test(jc, bc)
#'     res
#'     plot(res)
#'     plot(res, type = 'null')
#'
procrustes_test <- function (
    ord, target, axes = NULL, n_axes = 3L, permutations = 999L,
    strata = NULL, seed = 0L, p_adjust = 'holm', data = NULL,
    split = NULL, split_adjust = c('all', 'level'), cpus = n_cpus() ) {
  native_fn('procrustes_test')
}



#------------------------------------------------------------------------------
# Lines added to print_mieco_test()'s printout.
#------------------------------------------------------------------------------
test_details_mieco_procrustes_test <- function (x, digits) {
  c(
    paste0('Symmetric Procrustes sum of squares (m^2): ',
           formatC(x$ss, digits = digits, format = 'g')),
    paste0('Samples: ', x$n, ', axes: ', x$n_axes) )
}
