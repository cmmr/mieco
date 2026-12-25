# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit



#' Biplot Arrows of a Feature Table on Any Ordination
#'
#' Fits the features of a table, such as taxa, onto the axes of a finished
#' ordination, so that they can be drawn as arrows over its samples:
#' `plot(ord, arrows = ord_biplot(ord, counts))`. The table need not be the
#' one the ordination was made from: an ordination of OTUs can carry arrows
#' for genera (`count_rollup(counts, "Genus")`) without being computed
#' again.
#'
#' @inherit pseudocount_section
#' @inheritParams documentation
#' @inheritSection documentation Input Types
#'
#' @param ord   An ordination of samples: a result of [pcoa()] (with any
#'        `correction`), [mds()],
#'        [nmds()], [dbrda()], [capscale()], [capda()], [pca()], [rpca()],
#'        [rpca_phylo()], [rda()], [cca()], [ca()], [dca()], [dpcoa()], [lda()],
#'        [plsda()], [oplsda()], [splsda()] or [procrustes()] (or of
#'        [dist_ord()] or [count_ord()] with one of those methods), or a
#'        numeric matrix with one row per sample and one column per axis.
#'        One made with `split` ([mieco_split]) has the features fitted to each
#'        level's axes: a split result, for the `arrows` of its plot.
#'        Not [tsne()], [umap()], [pacmap()], [phate()], [largevis()], [isomap()] or
#'        [diffusion_map()]: see **Embeddings** below.
#'
#' @param counts   A table of the samples in `ord` (samples \eqn{\times}
#'        features when `margin = 1`): the features to draw, such as the
#'        ordination's own table summed to genera with [count_rollup()], or
#'        environmental variables. Any of the forms described in "Input
#'        Types" below. Must not contain `NA`s.
#'
#' @param norm   How to transform each sample's values before fitting them:
#'
#'   * `'none'`: As given, as in scikit-bio.
#'   * `'percent'`: Relative abundance (sample abundances sum to 1).
#'   * `'chord'`: Each sample scaled to unit length (Euclidean norm 1).
#'   * `'hellinger'`: Square root of relative abundance (the Hellinger
#'     transformation).
#'   * `'binary'`: Presence/absence (each count is either 0 or 1).
#'   * `'clr'`: Centered log ratio.
#'   * `'rclr'`: Robust centered log ratio. Zeros stay 0.
#'   * `'log'`: Log relative abundance (log-TSS), with `pseudocount` added
#'     to every value first.
#'   * `'chisq'`: The chi-square transformation, which uses the feature
#'     totals of the samples that match `ord` (see [normalize()]).
#'   * `'css'`, `'tmm'`, `'rle'`, `'rle_poscounts'`, `'gmpr'`: Library-size
#'     normalizations (cumulative-sum scaling, trimmed mean of M-values,
#'     relative log expression, and geometric mean of pairwise ratios):
#'     each sample divided by its size factor, computed from the samples
#'     that match `ord` (see [size_factors()] and [normalize()]).
#'
#'   Default: `'none'`. See **Which table to use** below.
#'
#' @param axes  Which axes of `ord` to fit onto: indices or column names.
#'        Default `NULL`: every axis.
#'
#' @return A numeric matrix with one row per feature, named after the
#'   features, and one column per axis fitted, named as `ord`'s columns
#'   (`"PCoA1"`, `"PCoA2"`, ...): each row is the tip of the feature's
#'   arrow. A mieco result (see [mieco]) of kind `ord_biplot`, for the
#'   `arrows` of [plot_scatter()] (see [ord_plots]). Its attribute
#'   `r2` holds each feature's \eqn{R^2}: the share of its variance that
#'   the axes fitted explain.
#'
#' @details
#'
#' **Method**
#'
#' Each feature \eqn{v} (after `norm`), centered, is regressed on the
#' centered coordinates \eqn{X} of the axes fitted, by least squares:
#' \eqn{v \approx X \beta}. Its arrow is \eqn{\beta}, the direction in which
#' the feature increases fastest across the plane, and as long as the rate
#' at which it does, in the units of `counts` (after `norm`) per unit along
#' the axes. These are the regressions of [envfit()], whose arrows are
#' \eqn{\beta} scaled to unit length (with \eqn{r^2} and permutation tests
#' beside them); `ord_biplot()` keeps the lengths, and runs no
#' permutations.
#'
#' Where the axes are uncorrelated, as those of [pcoa()], [pca()],
#' [rpca()] and [nmds()] (which mieco rotates to principal axes), each
#' coefficient is the slope of the feature on that axis alone, so the
#' arrows on any two axes are the same whether or not the other axes are
#' fitted.
#'
#' **A PCoA: scikit-bio's `pcoa_biplot()`**
#'
#' For a [pcoa()] result the arrows are computed as scikit-bio's
#' `pcoa_biplot()` computes its scores, and equal them: Legendre and
#' Legendre's (1998) equations 9.44 and 9.55. With \eqn{Y} the table
#' (\eqn{n} samples by \eqn{p} features) with each feature centered,
#' \eqn{Z} the PCoA coordinates with each axis standardized (centered and
#' divided by its standard deviation), and \eqn{\lambda_j} axis \eqn{j}'s
#' eigenvalue (`attr(ord, 'eig')`),
#' \deqn{S = \frac{1}{n-1} Y^T Z, \qquad
#'       U_{proj} = \sqrt{n-1}\, S\, \mathrm{diag}(\lambda_j^{-1/2})}{S = Y' Z / (n - 1),   U_proj = sqrt(n - 1) S diag(lambda_j^(-1/2))}
#'
#' A PCoA axis \eqn{x_j} has \eqn{\|x_j\|^2 = \lambda_j}, so this is
#' \eqn{Y^T x_j / \lambda_j}, the least-squares slope of the feature on the
#' axis: the regression above. The work is \eqn{O(\mathrm{nnz} \times
#' k)}{O(nnz * k)} for a table with \eqn{\mathrm{nnz}}{nnz} non-zero values
#' and \eqn{k} axes: sparse tables stay sparse, features are processed in
#' parallel, and the results are identical for any number of `cpus` and
#' for dense and sparse versions of the same table. Axes that [pcoa()]
#' dropped (eigenvalues that aren't positive, after any `correction`) are
#' absent; scikit-bio returns columns of zeros for them. Differences from
#' scikit-bio:
#'
#' * scikit-bio adds the scores to its ordination object; `ord_biplot()`
#'   returns them as a result of their own, with each feature's \eqn{R^2}.
#' * scikit-bio multiplies the uncentered table. The two are the same in
#'   exact arithmetic (the columns of \eqn{Z} sum to 0); centering keeps
#'   rounding error proportional to each feature's spread rather than to its
#'   mean, and a feature with the same value in every sample scores exactly
#'   0.
#' * `norm` optionally transforms the table first; scikit-bio uses it as
#'   given.
#' * scikit-bio replaces `NaN` scores (from `NaN`s in the table) with 0;
#'   here a table with `NA`, `NaN`, or infinite values is an error.
#' * As in scikit-bio, an axis whose coordinates have zero standard
#'   deviation is divided by 1.
#'
#' This function was `pcoa_biplot()` in earlier versions of mieco, for
#' PCoA only.
#'
#' **Which table to use**
#'
#' Pass the table in the form the ordination saw: the rarefied table if the
#' distances came from one (see [rarefy()]), and the `norm` the distances
#' or the method used. Raw counts give long arrows to abundant taxa, while
#' `norm = 'percent'` or `'clr'` put taxa on a more even footing. With a
#' phylogenetic metric, such as UniFrac, the axes reflect the tree as well
#' as the counts; the arrows still show how each feature varies along the
#' axes, but not how much it contributes to the distances. Environmental
#' variables in different units should be standardized first, e.g. with
#' `scale()`.
#'
#' **What the arrows mean**
#'
#' The arrows say which features change along the axes, and which way: a
#' feature's arrow points where the samples that have more of it lie. They
#' describe the ordination; they do not change it, nor say why the samples
#' lie where they do. Nor are they, in general, the `loadings` of [pca()],
#' [rpca()], [rpca_phylo()] and the other methods that have them (the
#' features' own weights in the axes, which the ordination was computed
#' from). Only for the very table a [pca()] decomposed, with its `norm`
#' (and `scale = FALSE`), are the two the same: the regression of a
#' column on the scores gives back its loadings exactly. Arrows of another
#' table, such as genera over an ordination of OTUs, or of the counts
#' under [rpca()] (whose loadings are of its completed rclr table), are
#' fits of that table to the axes, which only resemble loadings where the
#' tables agree.
#'
#' The axes of a constrained ordination ([dbrda()], [capscale()], [rda()],
#' [cca()]) or a supervised one ([lda()], [plsda()], [capda()], ...) can
#' be correlated: then each arrow is the feature's multiple regression on
#' all the axes fitted, and those of two axes depend on which others are
#' fitted (`axes`). The regression is unweighted, also for [cca()] and
#' [ca()], whose samples have weights.
#'
#' **Embeddings**
#'
#' [tsne()], [umap()], [pacmap()], [phate()], [largevis()], [isomap()] and [diffusion_map()] place
#' samples by their neighbours, along curved, stretched axes whose
#' directions mean nothing across the plot: a straight arrow would show a
#' trend the embedding doesn't have. They are refused. Colour the samples
#' by a feature's abundance instead.
#'
#' **Samples**
#'
#' Samples are matched by name, as in [envfit()]:
#' `counts` must have every sample of `ord`, in any order; others are
#' ignored. If either has no sample names, they are matched by position,
#' and must be equal in number. Samples with missing coordinates (`NA`)
#' are left out, with a warning of class `mieco_na_dropped`.
#'
#' @references
#' `r mieco_refs('legendre1998', 'scikitbio', 'dargie1984')`
#'
#' @seealso [envfit()], [ord_plots], [count_rollup()], [pcoa()]
#'
#' @aliases pcoa_biplot
#' @export
#' @examples
#'     ord <- pcoa(bray(ex_counts))
#'     arr <- ord_biplot(ord, ex_counts, norm = 'percent')
#'     arr
#'     plot(ord, arrows = arr)
#'
#'     # The same for a robust Aitchison PCA: not its loadings.
#'     ord <- rpca(ex_counts)
#'     plot(ord, arrows = ord_biplot(ord, ex_counts, norm = 'clr', pseudocount = 1))
#'
ord_biplot <- function (
    ord, counts, margin = 1L, norm = 'none', pseudocount = 'auto', axes = NULL,
    cpus = n_cpus() ) {
  mieco_begin('ord_biplot')
  if (is_mieco(ord, 'split')) return (split_run(environment()))

  validate_cpus()

  method <- attr(ord, 'method', exact = TRUE)
  method <- if (is.character(method) && length(method) == 1L) method else ''
  if (method %in% ORD_BIPLOT_EMBEDDINGS)
    stop_input(
      'ord_biplot() fits straight arrows, which mislead on a ', method, '() ',
      'embedding: its axes are not linear. Colour the samples by a ',
      'feature instead.', arg = 'ord' )
  if (is_mieco(ord) && !is_mieco(ord, 'ord'))
    stop_input('`ord` must be an ordination, such as a result of pcoa() or pca().', arg = 'ord')

  x <- envfit_ord(ord, axes)

  # A pcoa() result: the internal pcoa_biplot()'s scores, which match
  # scikit-bio's.
  if (method == 'pcoa' && !anyNA(x)) {
    full <- pcoa_biplot(
      ord, counts, margin = margin, norm = norm, pseudocount = pseudocount,
      cpus = cpus )
    colnames(full) <- colnames(envfit_ord(ord, NULL))  # (Those without a name have one in `x`.)
    out <- full[, colnames(x), drop = FALSE]
    r2  <- ord_biplot_r2(x, counts, margin, norm, pseudocount, cpus)
  }
  else {
    fit <- ord_biplot_fit(x, counts, margin, norm, pseudocount, cpus)
    out <- fit$coef
    r2  <- fit$r2
  }

  attributes(out) <- list(dim = dim(out), dimnames = dimnames(out))
  attr(out, 'method') <- 'ord_biplot'
  attr(out, 'r2')     <- stats::setNames(as.vector(r2), rownames(out))

  new_mieco(
    out, 'ord_biplot',
    title = title_of(RESULT_TITLES$ord_biplot, mieco_title(ord)),
    norm  = if (!identical(tolower(norm), 'none')) match.arg(tolower(norm), NORM_NAMES) )
}


# The embeddings that ord_biplot() refuses: their axes are not linear.
ORD_BIPLOT_EMBEDDINGS <- c('tsne', 'umap', 'pacmap', 'phate', 'largevis', 'isomap', 'diffusion_map')


# envfit()'s regressions of the features of `counts` on the axes `x` (from
# envfit_ord()), with no permutations: list(coef, r2), the coefficients
# (features x axes) and each feature's r2. Samples with missing
# coordinates are left out, with a warning.
ord_biplot_fit <- function (x, counts, margin, norm, pseudocount, cpus) {

  keep <- stats::complete.cases(x)
  if (!any(keep))
    stop_input('Every sample has a missing coordinate (NA) in `ord`.', arg = 'ord')
  if (!all(keep))
    na_drop_warning(!keep, rownames(x), '`ord`', 'ord')
  n0  <- nrow(x)
  lab <- rownames(x)
  x   <- x[keep, , drop = FALSE]
  n   <- nrow(x)
  if (n < 2) stop_input('At least 2 samples are needed.')

  xc <- x - rep(core_col_means(x), each = n)
  attributes(xc) <- list(dim = dim(x))
  qx <- la_qr(xc)
  if (qx$rank == 0)
    stop_input('All samples have the same coordinates in `ord`.', arg = 'ord')

  fit <- list(
    x = x, xc = xc, q = la_qr_q(qx), qx = qx,
    pm = list(n_perm = 0L, perms = NULL), strata = NULL, seed = 0L, cpus = cpus )
  res <- envfit_fit(envfit_table(counts, lab, n0, keep, margin, norm, pseudocount), fit)

  coef <- res$coef
  rownames(coef) <- res$rn
  list(coef = coef, r2 = res$out$r2)
}


# Each feature's r2 on the axes `x`, for a pcoa() result's arrows, whose
# pcoa_biplot() has already said what an "auto" pseudocount chose.
ord_biplot_r2 <- function (x, counts, margin, norm, pseudocount, cpus) {
  withCallingHandlers(
    ord_biplot_fit(x, counts, margin, norm, pseudocount, cpus)$r2,
    mieco_auto = function (m) invokeRestart('muffleMessage') )
}
