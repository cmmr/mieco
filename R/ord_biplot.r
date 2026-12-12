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
#' @param ord   An ordination of samples: a result of [pcoa()], [mds()],
#'        [nmds()], [dbrda()], [capscale()], [capda()], [pca()], [rpca()],
#'        [rpca_phylo()], [rda()], [cca()], [ca()], [dpcoa()], [lda()],
#'        [plsda()], [oplsda()], [splsda()] or [procrustes()] (or of
#'        [dist_ord()] or [count_ord()] with one of those methods), or a
#'        numeric matrix with one row per sample and one column per axis.
#'        Not [tsne()], [umap()], [pacmap()], [isomap()] or
#'        [diffusion_map()]: see **Embeddings** below.
#'
#' @param counts   A table of the samples in `ord` (samples \eqn{\times}
#'        features when `margin = 1`): the features to draw, such as the
#'        ordination's own table summed to genera with [count_rollup()], or
#'        environmental variables. Any of the forms described in "Input
#'        Types" below. Must not contain `NA`s.
#'
#' @param norm   How to transform each sample's values before fitting them,
#'   as in [pcoa_biplot()]: `'none'` (the default), `'percent'`,
#'   `'chord'`, `'hellinger'`, `'binary'`, `'clr'`, `'rclr'`, `'log'`,
#'   `'chisq'`, or a library-size normalization (`'css'`, `'tmm'`, `'rle'`,
#'   `'rle_poscounts'` or `'gmpr'`; see [size_factors()]), whose factors
#'   come from the samples that match `ord`.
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
#' fitted. For a [pcoa()] result, the arrows are those of [pcoa_biplot()],
#' which is called for them: the scores of `pcoa_biplot()` in scikit-bio
#' (Legendre and Legendre 1998).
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
#' [tsne()], [umap()], [pacmap()], [isomap()] and [diffusion_map()] place
#' samples by their neighbours, along curved, stretched axes whose
#' directions mean nothing across the plot: a straight arrow would show a
#' trend the embedding doesn't have. They are refused. Colour the samples
#' by a feature's abundance instead.
#'
#' **Samples**
#'
#' Samples are matched by name, as in [envfit()] and [pcoa_biplot()]:
#' `counts` must have every sample of `ord`, in any order; others are
#' ignored. If either has no sample names, they are matched by position,
#' and must be equal in number. Samples with missing coordinates (`NA`)
#' are left out, with a warning of class `mieco_na_dropped`.
#'
#' @references
#' `r mieco_refs('legendre1998', 'dargie1984')`
#'
#' @seealso [pcoa_biplot()], [envfit()], [ord_plots], [count_rollup()]
#'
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

  # A pcoa() result: pcoa_biplot()'s scores, which match scikit-bio's.
  if (method == 'pcoa' && !anyNA(x)) {
    full <- pcoa_biplot(
      ord, counts, margin = margin, norm = norm, pseudocount = pseudocount,
      cpus = cpus )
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
ORD_BIPLOT_EMBEDDINGS <- c('tsne', 'umap', 'pacmap', 'isomap', 'diffusion_map')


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

  xc <- x - rep(colMeans(x), each = n)
  attributes(xc) <- list(dim = dim(x))
  qx <- qr(xc, tol = 1e-7)
  if (qx$rank == 0)
    stop_input('All samples have the same coordinates in `ord`.', arg = 'ord')

  fit <- list(
    x = x, xc = xc, q = qr.Q(qx)[, seq_len(qx$rank), drop = FALSE], qx = qx,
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
