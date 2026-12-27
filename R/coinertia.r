# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# Clean room: written from Doledec & Chessel (1994), Dray, Chessel &
# Thioulouse (2003) and Robert & Escoufier (1976), and from ade4's
# documentation; ade4 (GPL) was run for its outputs only. The RV
# coefficient is hoggorm's RVcoeff() (BSD-2), and the co-inertia of two
# centred PCAs is scikit-learn's PLSSVD (BSD-3): see plans/coinertia.md.


# The analyses coinertia() applies to each table, and their names.
COINERTIA_METHODS <- c(
  pca        = 'PCA',
  pca_scaled = 'scaled PCA',
  ca         = 'CA',
  pcoa       = 'PCoA' )


#' Co-inertia Analysis of Two Tables of the Same Samples
#'
#' Finds the axes along which two tables of the same samples vary
#' together: taxa and metabolites, say, or a community and its
#' environment, or the same samples under two distance metrics. Co-inertia
#' analysis (Dolédec & Chessel 1994; Dray et al. 2003) analyses each table
#' on its own (a PCA, a correspondence analysis, or a PCoA of distances),
#' then finds pairs of axes, one in each table's space, whose sample scores
#' have the largest covariance. The RV coefficient (Robert & Escoufier 1976)
#' measures how much structure the two tables share overall, from 0 (none)
#' to 1, and a permutation test asks whether it is more than chance. Gives
#' the same eigenvalues, scores, loadings and RV coefficient as
#' `ade4::coinertia()`.
#'
#' @inheritParams documentation
#'
#' @param x  The first table: a numeric matrix or data frame with one row
#'        per sample (a count table, or other measurements such as
#'        metabolites or environmental variables), any table type that
#'        [bray()] takes (see **Input Types** there), a `dist` object such
#'        as from [beta_div()], or an ordination such as from [pcoa()] or
#'        [umap()], whose coordinates are used as a table. A numeric vector,
#'        one value per sample, is a table of one column.
#'
#' @param y  The second table, of the same samples: any of the types `x`
#'        may be. Or, with `data`, the names of columns of `data` (numeric
#'        or logical, `TRUE` as 1). When both tables have sample names,
#'        `y`'s samples are matched to `x`'s by name; otherwise they must be
#'        in the same order.
#'
#' @param data  A data frame of sample metadata, with one row per sample,
#'        for `y` given as the names of its columns. Rows are matched to
#'        `x`'s samples by name when it has row names, otherwise taken in
#'        the same order. Default: `NULL`.
#'
#' @param x_method,y_method  The analysis of each table, which gives it
#'        its row and column weights:
#'        * `'pca'`: principal component analysis of the centred table.
#'        * `'pca_scaled'`: the same, with each column scaled to unit
#'          variance first, for measurements in different units (such as
#'          environmental variables). Constant columns are left at zero.
#'        * `'ca'`: correspondence analysis, for counts. Its samples'
#'          weights (their shares of the table's total) are used for both
#'          tables, so the other table's PCA is weighted by them; only one
#'          table can be analysed by CA.
#'        * `'pcoa'`: principal coordinates analysis, for a `dist` object.
#'
#'        Default: `NULL`, `'pcoa'` for a `dist` object and `'pca'`
#'        otherwise. An ordination takes `'pca'` or `'pca_scaled'`.
#'
#' @param n_axes  The number of co-inertia axes to return. Fewer are
#'        returned when the tables share fewer dimensions. Default: `3`.
#'
#' @param permutations  The number of permutations for the RV test, or `0`
#'        for no test. Default: `999`. Alternatively, a matrix with one
#'        permutation of `1:n` per row, to use instead of random ones.
#'
#' @param seed  An integer seed for the random permutations. The same seed
#'        gives the same p-value. Default: `0`.
#'
#' @param p_adjust  With `split`, how to adjust the levels' p-values: any method of
#'        [stats::p.adjust()]. Giving it without `split` is an error. Default:
#'        `'holm'`.
#'
#' @param split  To analyse the two tables separately within each level of a column
#'        of `data` (each body site, say), on that level's samples alone: its
#'        name, or one value per sample. The result is then a row per level
#'        with its RV coefficient and p-value, and a chart of them. See
#'        "Splitting" below, and [mieco_split]. `NULL` (the default) for one
#'        analysis of all the samples.
#'
#' @param split_adjust  With `split`: `'all'` (the default) adjusts the p-values by
#'        `p_adjust` over all the levels together, `'level'` within each level
#'        alone.
#'
#' @return A list, a mieco result of kind `"coinertia"` (see [mieco]),
#'   with:
#'
#'   * `x_scores`, `y_scores`: The samples' scores on the co-inertia axes
#'     (`CoIA1`, `CoIA2`, ...) from each table: ordinations (kind `ord`),
#'     `ade4::coinertia()`'s `lX` and `lY`. Each has attributes `eig` and
#'     `prop` (as the whole result's, for its axes), `loadings` (the
#'     table's loadings below), `rv` and `analysis` (`x_method` or
#'     `y_method`), so that `plot(res$x_scores)` draws a biplot of the
#'     samples and the table's features.
#'   * `x_loadings`, `y_loadings`: The co-inertia axes in each table's
#'     space, one row per column of the table (or PCoA axis, for
#'     distances), each of unit length in the table's column weights:
#'     `ade4::coinertia()`'s `c1` and `l1`. A table's scores are its
#'     centred (and weighted) table times these.
#'   * `axes`: A data frame, one row per returned axis: `axis`,
#'     `eigenvalue` (the squared covariance of the two scores), `proportion`
#'     (of the total co-inertia), `covariance`, `sd_x` and `sd_y` (the
#'     scores' standard deviations, weighted), `correlation` (between the
#'     two scores), and `x_inertia_ratio` and `y_inertia_ratio`: the
#'     variance of each table's scores on axes 1 to this one, as a share
#'     of the most its own analysis gives on as many axes. As
#'     `summary(ade4::coinertia())`.
#'   * `eig`, `prop`: Every non-zero eigenvalue of the co-inertia, and its
#'     share of their sum (the total co-inertia).
#'   * `rv`: The RV coefficient.
#'   * `test`: The RV test, a mieco result of kind `c("rv_test", "test")`
#'     (see [mieco_kinds]): `statistic` (`c(RV = ...)`), `p_value`, `z`,
#'     `n_perm`, `n_samples`, `permutation`, and attribute `rv_perm`, the
#'     permuted values. `NULL` with `permutations = 0`.
#'   * `x_method`, `y_method`: The analyses used.
#'   * `n`: The number of samples.
#'
#'   `as.data.frame()` gives the `axes`, and with `part`, `"x_scores"`,
#'   `"y_scores"`, `"x_loadings"`, `"y_loadings"` or `"test"`. `plot()`
#'   draws [plot_scatter()] (see [coinertia_plots]).
#'
#' @details
#'
#' **Method**
#'
#' Each table is analysed as a triplet: the table \eqn{X} (centred, and
#' scaled or transformed by its analysis), its column weights \eqn{Q} and
#' the samples' weights \eqn{D}, which the two tables share (Dray et al.
#' 2003). A PCA has \eqn{Q = I} and \eqn{D = I/n}; a CA of counts
#' \eqn{P = N / N_{++}} has the table \eqn{p_{ij} / (p_{i+} p_{+j}) - 1},
#' \eqn{Q} the columns' shares \eqn{p_{+j}} and \eqn{D} the samples'
#' shares \eqn{p_{i+}}; a PCoA has the principal coordinates of all the
#' positive eigenvalues of the doubly centred matrix
#' \eqn{-\frac12 \Delta^2}, centred with weights \eqn{D}.
#'
#' The co-inertia axes come from the singular value decomposition
#' \deqn{Q_y^{1/2} Y^\top D X Q_x^{1/2} = U \Sigma V^\top.}
#' The loadings are \eqn{Q_x^{-1/2} V} and \eqn{Q_y^{-1/2} U}, the
#' scores \eqn{X Q_x} and \eqn{Y Q_y} times them, and the eigenvalues the
#' squared singular values: each is the squared covariance (weighted by
#' \eqn{D}) of the two tables' scores on its axis, the largest possible
#' for axes orthogonal to those before. With two centred PCAs this is
#' Tucker's inter-battery analysis, scikit-learn's `PLSSVD`.
#'
#' The RV coefficient is
#' \deqn{RV = \frac{\mathrm{tr}(W_x D W_y D)}{\sqrt{\mathrm{tr}((W_x D)^2)\,
#'   \mathrm{tr}((W_y D)^2)}}, \qquad W = X Q X^\top,}
#' the sum of the eigenvalues over the geometric mean of the tables' own
#' total squared inertias. With uniform weights it is hoggorm's
#' `RVcoeff()` and FactoMineR's `coeffRV()`.
#'
#' The test permutes the samples of `y`'s weighted table (its rows of
#' \eqn{D^{1/2} Y Q_y^{1/2}}) and recomputes the RV coefficient, as
#' `ade4::RV.rtest()` does for two PCAs. The p-value is
#' \eqn{(1 + \#\{RV_{perm} \ge RV\}) / (1 + permutations)}. With a CA's
#' weights this is a test of the two weighted cross-product matrices, as
#' a Mantel test is of two distance matrices.
#'
#'
#' **Speed and reproducibility**
#'
#' Each table is reduced to at most \eqn{n} dimensions first, by a
#' singular value decomposition (or, for distances, an eigendecomposition
#' of the \eqn{n \times n} matrix), so large tables of thousands of
#' features cost \eqn{O(n^2 p)}. Each permutation then costs
#' \eqn{O(n\, r_x r_y)} for tables of ranks \eqn{r_x} and \eqn{r_y}, or
#' \eqn{O(n^2)} when that is less; permutations run in parallel. They
#' come from `seed`, not from R's random number generator, so p-values
#' are identical from run to run and for any number of `cpus`.
#'
#'
#' **Differences from ade4::coinertia()**
#'
#' * One call takes the two tables and their analyses: ade4 takes two
#'   `dudi` objects made beforehand, with the same row weights.
#' * The default analysis of a table is an unscaled PCA, as
#'   `dudi.pca(scale = FALSE)`; ade4's `dudi.pca()` scales by default
#'   (`'pca_scaled'` here).
#' * With a CA, the other table's analysis takes its samples' weights
#'   (in ade4, `dudi.pca(row.w = coa$lw)`).
#' * Each axis's signs are chosen so that the sample with the largest
#'   score from `x` on it has a positive score (ade4's are arbitrary).
#' * The RV test is part of the result, with its permutations from `seed`.
#'
#'
#' **Same names in other packages**
#'
#' `ade4::coinertia()` takes two `dudi` objects (see above). When both
#' packages are attached, the one attached last masks the other: call
#' `mieco::coinertia()` to be sure.
#'
#' @inheritSection mieco_split Splitting
#'
#' @references
#' `r mieco_refs('doledec1994', 'dray2003', 'robert1976')`
#'
#' @seealso [coinertia_plots], [procrustes()], [procrustes_test()],
#'   [cross_assoc()], [diablo()]
#'
#' @seealso [mieco_seed], on seeds and random numbers.
#'
#' @export
#' @examples
#'     # 30 samples: 12 taxa and 5 metabolites, two of which follow the
#'     # first taxa.
#'     set.seed(1)
#'     taxa  <- matrix(rpois(30 * 12, 10), 30, 12,
#'                     dimnames = list(paste0('S', 1:30), paste0('taxon', 1:12)))
#'     metab <- matrix(rnorm(30 * 5), 30, 5,
#'                     dimnames = list(paste0('S', 1:30), paste0('m', 1:5)))
#'     metab[, 1] <- metab[, 1] + taxa[, 1] / 3
#'     metab[, 2] <- metab[, 2] - taxa[, 2] / 3
#'
#'     res <- coinertia(normalize(taxa, 'clr'), metab, y_method = 'pca_scaled')
#'     res
#'     res$rv
#'     as.data.frame(res, part = 'x_loadings')
#'
#'     # Each sample's arrow joins its places in the two tables.
#'     plot(res)
#'     plot(res$y_scores)
#'
#'     # The second table as columns of the sample metadata.
#'     coinertia(taxa, c('m1', 'm2'), data = as.data.frame(metab), permutations = 0)
#'
#'     # A CA of the counts, or a PCoA of their distances.
#'     coinertia(taxa, metab, x_method = 'ca', y_method = 'pca_scaled')
#'     coinertia(bray(taxa), metab, y_method = 'pca_scaled', permutations = 0)
#'
coinertia <- function (
    x, y, data = NULL, x_method = NULL, y_method = NULL, n_axes = 3L,
    permutations = 999L, seed = 0L, p_adjust = 'holm', split = NULL,
    split_adjust = c('all', 'level'), cpus = n_cpus() ) {
  native_fn('coinertia')
}


#------------------------------------------------------------------------------
# print(), as.data.frame() and plot().
#------------------------------------------------------------------------------

print_mieco_coinertia <- function (x, digits = 4L, ...) {

  fmt <- function (v) format(signif(v, digits))
  nx  <- nrow(x$x_loadings)
  ny  <- nrow(x$y_loadings)
  what <- function (method, p) {
    if (method == 'pcoa') sprintf('%d PCoA axes', p)
    else sprintf('%d column%s (%s)', p, if (p == 1) '' else 's', COINERTIA_METHODS[[method]])
  }

  cat(sprintf('%s: %d samples\n', mieco_title(x), x$n))
  cat(sprintf('x: %s; y: %s\n', what(x$x_method, nx), what(x$y_method, ny)))
  cat(sprintf('RV coefficient: %s', fmt(x$rv)))
  t <- x$test
  if (!is.null(t))
    cat(sprintf(', p = %s (%d permutations), z = %s',
                format.pval(t$p_value, digits = 3L), t$n_perm, fmt(t$z)))
  cat('\n')
  cat(sprintf('Total co-inertia: %s, over %d axes\n\n', fmt(sum(x$eig)), length(x$eig)))

  tab <- x$axes
  for (nm in names(tab)[-1]) tab[[nm]] <- signif(tab[[nm]], digits)
  print(tab, row.names = FALSE)

  invisible(x)
}


as_data_frame_mieco_coinertia <- function (x, part = 'axes', ...) {
  v <- unclass(mieco_plain(x))
  switch(
    part,
    axes       = v$axes,
    x_scores   = id_frame(unclass(mieco_plain(v$x_scores)), 'sample'),
    y_scores   = id_frame(unclass(mieco_plain(v$y_scores)), 'sample'),
    x_loadings = id_frame(v$x_loadings, 'feature'),
    y_loadings = id_frame(v$y_loadings, 'feature'),
    test       = as.data.frame(v$test) )
}
has_parts_mieco_coinertia <- function (x, part) part != 'test' || !is.null(x$test)


#' Plots of a Co-inertia Analysis
#'
#' `plot()` of a [coinertia()] result draws [plot_scatter()]: the samples on
#' two co-inertia axes, each with an arrow from its place in `x` to its place
#' in `y`, as `ade4`'s plot of `coinertia()` matches them. Both tables'
#' scores are scaled to unit variance (`ade4::coinertia()`'s `mX` and
#' `mY`), so short arrows are samples on which the two tables agree.
#' [plot_null()] draws the RV test's permuted values (see [test_plots]).
#'
#' Each table's scores, with its features' loadings, are an ordination of
#' their own: `plot(res$x_scores)` and `plot(res$y_scores)` draw them as
#' biplots, and [plot_rank()] their loadings on one axis (see
#' [ord_plots]).
#'
#' @section Arguments:
#' Given to `plot()` or to the `plot_*()` function, after `x`:
#'
#' * `groups`, `data`, `axes`, `legend`, `col`, `pch`, `ellipses`,
#'   `conf_level`, `hulls`, `spiders`, `fill`: As for an ordination (see
#'   [ord_plots]), for the samples' places in `x`.
#' * `target`: Whether to draw an arrow from each sample's place in `x` to
#'   its place in `y`. Default: `TRUE`; without them, the samples' places in
#'   `x` alone are drawn.
#' * `...`: Passed on to [graphics::plot.default()], such as `main`, `sub`
#'   or `xlim`; and `caption`, which replaces the caption.
#'
#' @details
#' The title names both inputs when both have titles (such as two distance
#' matrices); the subtitle gives the RV coefficient and, with a test, its
#' p-value.
#'
#' @return `x`, invisibly.
#'
#' @seealso [coinertia()], [mieco_plots]
#'
#' @name coinertia_plots
#' @examples
#'     set.seed(1)
#'     taxa  <- matrix(rpois(30 * 12, 10), 30, 12,
#'                     dimnames = list(paste0('S', 1:30), paste0('taxon', 1:12)))
#'     metab <- matrix(rnorm(30 * 5), 30, 5,
#'                     dimnames = list(paste0('S', 1:30), paste0('m', 1:5)))
#'     metab[, 1] <- metab[, 1] + taxa[, 1] / 3
#'
#'     res <- coinertia(normalize(taxa, 'clr'), metab, y_method = 'pca_scaled')
#'     plot(res, groups = rep(c('a', 'b'), 15))
#'     plot_null(res)
NULL


plot_combined_mieco_coinertia <- function (x, ...) plot_combined_mieco_test(x, ...)

plot_mieco_coinertia <- function (
    x, type = c('scatter', 'null'), groups = NULL, data = NULL, axes = c(1, 2),
    target = TRUE, legend = 'right', col = NULL, pch = NULL, ellipses = 'none',
    conf_level = 0.95, hulls = FALSE, spiders = FALSE, fill = 0, ... ) {

  if (is.null(x$test))
    stop_input('There is no RV test to plot: run coinertia() with `permutations` above 0.', arg = 'x')
  test <- x$test
  test['p_adjusted'] <- list(x$p_adjusted)  # (of a split, over the levels)
  do.call(test_plot_null, c(list(test), null_plot_args(col, axes), list(...)))
  invisible(x)
}
