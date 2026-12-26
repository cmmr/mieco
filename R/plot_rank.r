# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


# Rank plots (`type = "rank"` of the DA and ordination plot methods) and the
# rankings behind them, which log_ratio_features() also reads. Qurro's
# display rules (Fedarko et al. 2020; Qurro 0.9.0, BSD-3), not its code:
# features sorted ascending by their differential or loading, one bar each,
# with the numerator and denominator of a log ratio highlighted.


# The ranking that a result defines: one effect per feature. Returns
# list(effect, feature, reject (or NULL), what (the comparison or axis, for
# a subtitle), kind ('da' or 'ord'), axis (an ordination's axis name)).
#
#   * DA results: the effect column that DA_TESTS names for the result's
#     `method`, if it is `signed`, for one covariate of a model result (`covariate`, by
#     da_rank_covariate()'s default); `reject` from the result.
#   * Ordinations: column `axes` of the `loadings` attribute.
#   * A numeric vector: itself.
#
# `effect` keeps every feature, non-finite ones included; `feature` is the
# features' names, or their indices when unnamed.
rank_source <- function (x, covariate = NULL, axes = 1L, has_cov = !is.null(covariate), has_axes = FALSE) {

  if (is_mieco(x, 'split')) stop_split_input(x, 'x')

  # Ordinations: a column of the loadings.
  if (is_mieco(x, 'ord')) {
    if (has_cov)
      stop_input('`covariate` is for differential abundance results; give `axes` for an ordination.', arg = 'covariate')
    load <- attr(x, 'loadings', exact = TRUE)
    if (is.null(load) || !is.matrix(load) || nrow(load) == 0L)
      stop_input(
        'This ordination has no feature loadings to rank: ranks need an ',
        'ordination of a count table with a `loadings` attribute, such as ',
        'pca(), rpca(), rpca_phylo() or rda().' )
    axis <- rank_axis(axes, ncol(load))
    nm   <- colnames(load)[axis]
    if (is.null(nm) || is.na(nm) || !nzchar(nm)) nm <- colnames(x)[axis]
    if (is.null(nm) || is.na(nm) || !nzchar(nm)) nm <- paste('Axis', axis)
    feat <- rownames(load)
    if (is.null(feat)) feat <- seq_len(nrow(load))
    eff  <- unname(as.double(load[, axis]))
    # splsda(): the weights of the features the component keeps.
    if (identical(attr(x, 'method', exact = TRUE), 'splsda')) {
      w    <- attr(x, 'weights', exact = TRUE)[, axis]
      keep <- which(w != 0)
      feat <- feat[keep]
      eff  <- unname(as.double(w[keep]))
    }
    return (list(
      effect = eff, feature = feat, reject = NULL,
      what = nm, kind = 'ord', axis = nm ))
  }

  if (has_axes)
    stop_input('`axes` is for ordinations; for a differential abundance result, give `covariate`.', arg = 'axes')

  # DA results: the registry's effect column.
  if (is.data.frame(x)) {
    method <- attr(x, 'method', exact = TRUE)
    i      <- match(paste0('', method), DA_TESTS$id)
    if (is.na(i))
      stop_input(
        '`x` must be the result of a differential abundance method (see ',
        'list_da_tests()), an ordination with loadings, or a named numeric ',
        'vector.', arg = 'x' )
    da_need_coef(x, 'A ranking of features')
    col <- DA_TESTS$effect[[i]]
    if (is.na(col) || !isTRUE(DA_TESTS$signed[[i]]) || !col %in% names(x))
      stop_input(
        method, '() results have no signed effect, so they rank no features ',
        'into a reference frame.' )
    r   <- x
    cov <- NULL
    if ('covariate' %in% names(x)) {
      cov <- da_rank_covariate(x, covariate)
      r   <- x[x$covariate == cov, , drop = FALSE]
    }
    else if (has_cov)
      stop_input(
        '`covariate` is for model results (with a `covariate` column); ',
        method, '() results have none.', arg = 'covariate' )
    return (list(
      effect = as.double(r[[col]]), feature = as.character(r$feature),
      reject = if ('reject' %in% names(r)) r$reject %in% TRUE,
      what = if (is.null(cov)) da_rank_contrast(x) else cov, kind = 'da',
      axis = NULL ))
  }

  # A vector of effects.
  if (is.numeric(x) && is.null(dim(x)) && !is.object(x)) {
    if (has_cov)
      stop_input('`covariate` is for differential abundance results.', arg = 'covariate')
    feat <- names(x)
    if (is.null(feat)) feat <- seq_along(x)
    return (list(
      effect = unname(as.double(x)), feature = feat, reject = NULL,
      what = NULL, kind = 'vector', axis = NULL ))
  }

  stop_input(
    '`x` must be the result of a differential abundance method (see ',
    'list_da_tests()), an ordination with loadings, or a named numeric ',
    'vector.', arg = 'x' )
}


# A DA result's comparison for a subtitle ("a (n = 6) vs b (n = 6)"), when
# it has one, else NULL.
da_rank_contrast <- function (x) {
  ct <- attr(x, 'contrast', exact = TRUE)
  n  <- attr(x, 'n', exact = TRUE)
  if (length(ct) == 2L && length(n) == 2L) da_plot_contrast(x) else NULL
}


# Checks `axes`, one axis number from 1 to `n`, for a ranking.
rank_axis <- function (axes, n) {
  ok <- is.numeric(axes) && length(axes) >= 1L && is.finite(axes[[1]]) &&
    axes[[1]] == floor(axes[[1]]) && axes[[1]] >= 1 && axes[[1]] <= n
  if (!ok)
    stop_input(sprintf('`axes` must be an axis number from 1 to %d.', n), arg = 'axes')
  as.integer(axes[[1]])
}


# The covariate of a model DA result (with a `covariate` column) to plot or
# rank: `covariate` if given, checked; else ANCOM-BC's first covariate that
# isn't the intercept, or for the others the first column of the term of
# interest (da_term_covariate()).
da_rank_covariate <- function (x, covariate) {
  covs <- unique(as.character(x$covariate))
  if (is.null(covariate)) {
    if (isTRUE(attr(x, 'method', exact = TRUE) %in% c('ancombc', 'ancombc2'))) {
      covariate <- setdiff(covs, '(Intercept)')
      covariate <- if (length(covariate)) covariate[[1]] else covs[[1]]
    }
    else covariate <- da_term_covariate(x)
  }
  if (!is.character(covariate) || length(covariate) != 1 || !covariate %in% covs)
    stop_input('`covariate` must be one of ', name_list(covs), '.', arg = 'covariate')
  covariate
}


# `numerator` and `denominator` are only for rank plots.
rank_only <- function (type, num, den) {
  if (!identical(type, 'rank') && (!is.null(num) || !is.null(den)))
    stop_input('`numerator` and `denominator` are for `type = "rank"`.', arg = 'numerator')
  invisible()
}
