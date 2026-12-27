# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit



#' Fit Variables or Taxa onto an Ordination
#'
#' Finds the direction in an ordination along which each numeric variable
#' (or taxon) increases fastest, and how strongly it correlates with the
#' ordination (\eqn{r^2}); and, for each factor, the centroid of each of its
#' levels and how well the factor separates the samples. Permutation tests
#' give p-values. Gives the same arrows, centroids, and \eqn{r^2} as
#' `vegan::envfit()`, and the same p-values for the same permutations, but
#' runs in parallel C, so that fitting thousands of taxa with 999
#' permutations each takes seconds. Use it for the arrows and labels of a
#' biplot.
#'
#' @inheritParams documentation
#'
#' @param ord  An ordination: a numeric matrix with one row per sample and
#'        one column per axis, such as from [pcoa()], [pca()], [nmds()],
#'        [dbrda()], [tsne()], or [umap()]. A data frame of numeric columns
#'        also works. An ordination made with `split` ([mieco_split]) has the
#'        variables fitted within each level, to that level's axes: a split
#'        result, without the split column among the variables.
#'
#' @param data  Sample metadata to fit: a data frame with one row per
#'        sample. Numeric columns are fitted as vectors (arrows), and factor,
#'        character, and logical columns as factors (centroids). Rows are
#'        matched to the samples in `ord` by row name, and rows for other
#'        samples are ignored; without row names, they must be in the same
#'        order as `ord`. A matrix, or a single vector or factor (named
#'        `group`), is also accepted. Without `formula`, columns that can't
#'        say anything about the samples are left out (see `formula`).
#'
#' @param counts  A feature table to fit, such as taxa abundances: each
#'        feature is fitted as a vector. Accepts the same objects as
#'        [beta_div()]: a numeric matrix (samples in rows, or in columns with
#'        `margin = 2`), a sparse matrix from \pkg{Matrix} or \pkg{slam}, or
#'        a `phyloseq`, `rbiom`, `SummarizedExperiment` or `moxi` object. Sparse
#'        tables are never made dense. Samples are matched by name to `ord`'s
#'        row names, and samples not in `ord` are ignored; without names,
#'        they must be in the same order as `ord`. Give `data`, `counts`, or
#'        both.
#'
#' @param axes  Which columns of `ord` to fit onto: indices or column names.
#'        The default, `NULL`, uses every column. `vegan::envfit()` uses the
#'        first two by default (its `choices = c(1, 2)`), so give `axes =
#'        1:2` to compare with it.
#'
#' @param formula  Which variables of `data` to fit: a one-sided formula
#'        (`~ pH + site`, with transformations such as `log(depth)`), its
#'        text, or column names (`c('pH', 'Body Site')`). Each is then fitted,
#'        whatever it holds. See [mieco_formula] for what a formula may hold.
#'        `NULL` (the default) fits every column of `data` that can say
#'        something about the samples: not one with a single value, or none,
#'        nor names, categories of fewer than two samples each, such as the
#'        samples' own or those of subjects sampled once. A message says which
#'        were left out (see "Columns taken by default" in [mieco_missing]).
#'
#' @param permutations  The number of permutations. Default: `999`.
#'        Alternatively, a matrix with one permutation of `1:n` per row, as
#'        from `permute::shuffleSet()`, to use instead of random ones.
#'
#' @param strata  Permute samples only within these groups (blocks). With
#'        `data`, the name of one of its columns (which is then not fitted),
#'        or a vector with one value per row of `data`. Without `data`, a
#'        vector with one value per row of `ord`, matched to them by name when
#'        it has names, otherwise in the same order. Default: `NULL` (free
#'        permutation).
#'
#' @param seed  An integer seed for the random permutations. The same seed
#'        gives the same p-values. Default: `0`
#'
#' @param norm  Normalize `counts` before fitting them, as in
#'        [beta_div()]: `'none'`, `'percent'`, `'chord'`, `'hellinger'`,
#'        `'binary'`, `'clr'`, `'rclr'`, `'log'`, `'chisq'`, or a library-size
#'        normalization (`'css'`, `'tmm'`, `'rle'`, `'rle_poscounts'` or `'gmpr'`; see
#'        [size_factors()]), whose factors come from the samples that match
#'        `ord` only. Default: `'none'`. `margin`, `norm`, and
#'        `pseudocount` apply only to `counts`.
#'
#' @param na.rm  Leave out samples with missing values (`NA`) in `ord`, in
#'        any column of `data` or in `strata`, as `vegan::envfit(na.rm =
#'        TRUE)` does, with a warning of class `mieco_na_dropped` that names
#'        them (see [mieco_missing]). `FALSE` stops with an error of class
#'        `mieco_na_error` if there are any. `counts` must not have any.
#'        Default: `TRUE`.
#'
#' @param p_adjust  When `ord` is a split ordination (see [mieco_split]),
#'        which fits the variables within each level: how to adjust each
#'        variable's p-values over the levels, any method of
#'        [stats::p.adjust()] (`'holm'`, the default; `'BH'`; `'none'`; ...).
#'
#' @param split_adjust  When `ord` is a split ordination: `'all'` (the
#'        default) adjusts over the levels, `'level'` leaves each level's
#'        p-values as they are.
#'
#' @return A data frame with one row per numeric variable and per level of
#'   each factor of `data`, in the order of its columns, followed by one row
#'   per feature of `counts`. Its columns are:
#'
#'   * `variable`: The variable's name.
#'   * `level`: The factor level, or `NA` for numeric variables.
#'   * One column per axis of `ord` fitted, named as in `ord` (such as
#'     `PCoA1`, `PCoA2`). For a numeric variable, the direction of its
#'     arrow, as unit-length coordinates (multiply by `sqrt(r2)` for
#'     `vegan::scores(fit, "vectors")`'s arrows). For a factor level, the
#'     mean coordinates of its samples (the centroid).
#'   * `r2`: The squared correlation of a numeric variable with its fitted
#'     values, or for a factor, the proportion of the ordination's variance
#'     that is between its levels (repeated on each level's row).
#'   * `p_value`: The permutation p-value of `r2` (also repeated for
#'     factors).
#'   * `z`: The standardized effect size, `(r2 - mean(r2_perm)) /
#'     sd(r2_perm)`, for that variable's column of `r2_perm`.
#'
#'   Row names are the variables' names, and for factor levels, the
#'   variable's name pasted to the level's, as in `vegan::envfit()`. It is
#'   a mieco result (see [mieco]) of kind `envfit`, titled for `ord`, which
#'   `plot()` draws with [plot_envfit()] (see [envfit_plots]).
#'
#'   Attributes: `r2_perm`, a matrix of the \eqn{r^2} of each permutation
#'   (rows) for each variable (columns); `n_perm`, the number of
#'   permutations; and, when columns of `data` were left out, `left_out`,
#'   why, named by column.
#'
#' @details
#'
#' **Method**
#'
#' With \eqn{X} the \eqn{n \times k} centered coordinates of the axes and
#' \eqn{v} a variable, centered, the multiple regression \eqn{v \approx X
#' \beta} (Dargie 1984; Oksanen et al.) gives the variable's direction:
#' \eqn{\beta}, scaled to unit length. Its strength is
#' \eqn{r^2 = \|\hat{v}\|^2 / \|v\|^2}, the squared correlation between the
#' variable and its fitted values. For a factor, \eqn{r^2} is the sum of
#' squares between its levels' centroids divided by the total sum of squares
#' of \eqn{X}, as in a one-way MANOVA.
#'
#' The p-value is the proportion of permutations of the samples, counting
#' the observed data, with an \eqn{r^2} at least as large: \eqn{(1 +
#' \#\{r^2_{perm} \ge r^2\}) / (1 + permutations)}. As in `vegan::envfit()`,
#' permuted values within `sqrt(.Machine$double.eps)` of the observed one
#' count as ties.
#'
#'
#' **Speed and memory**
#'
#' With \eqn{Q} an orthonormal basis of \eqn{X}'s columns, \eqn{\|\hat{v}\|^2
#' = \|Q^T v\|^2}. A permutation of the samples permutes the rows of
#' \eqn{Q} instead of every variable, so each permutation costs \eqn{k}
#' multiply-adds per non-zero value of the table, with no refitting, and
#' zeros of a sparse table cost nothing. A factor's level sums cost \eqn{k}
#' additions per sample. Permutations run in parallel.
#'
#'
#' **Reproducibility**
#'
#' The permutations come from `seed`, not from R's random number generator,
#' so `set.seed()` has no effect, and each permutation has a random number
#' stream of its own: the same as [permanova()]'s for the same `seed` and
#' number of samples. P-values are identical from run to run and for any
#' number of `cpus`. The random permutations differ from `vegan`'s, so
#' p-values agree with it only up to sampling error, unless the same
#' `permutations` matrix is given to both.
#'
#'
#' **Differences from vegan::envfit()**
#'
#' * All of `ord`'s columns are fitted by default, not the first two.
#' * Columns of `data` that can't say anything about the samples (one
#'   value; a name for each sample) are left out, unless `formula` names
#'   them; `vegan` fits them.
#' * The result is one data frame, not a list of vectors and factors.
#' * A variable that has the same value in every sample (such as a taxon
#'   found in none of them) has \eqn{r^2 = 0}, an arrow of zeros, and a
#'   p-value and `z` of `NA`, where `vegan` gives a p-value of 1. So does a
#'   factor with one level.
#' * When the axes of `ord` are linearly dependent, the aliased axes get 0
#'   in the arrows, where `vegan` gives `NA` for every arrow.
#' * There are no weights (`w`): no mieco ordination has them. `vegan`
#'   uses them only for its CA and CCA results.
#' * `strata` permutes freely within strata. For other restricted designs,
#'   pass a `permutations` matrix from `permute::shuffleSet()`.
#' * When there are fewer possible permutations than requested, `vegan`
#'   (via `permute`) runs each of them once instead. `envfit()` always draws
#'   random permutations.
#'
#' @references
#' `r mieco_refs('dargie1984', 'vegan')`
#'
#' @seealso [pcoa()], [pca()], [nmds()], [permanova()]
#'
#' @seealso [mieco_seed], on seeds and random numbers.
#'
#' @export
#' @examples
#'     dm  <- bray(iris[, 1:4])
#'     ord <- pcoa(dm, n_axes = 2)
#'
#'     # An arrow for each measurement, a centroid for each species.
#'     fit <- envfit(ord, iris)
#'     fit
#'
#'     # A biplot: the fit drawn on the ordination.
#'     plot(ord, 'Species', iris)
#'     plot(fit, add = TRUE)
#'
envfit <- function (
    ord, data = NULL, counts = NULL, margin = 1L, norm = 'none',
    pseudocount = 'auto', axes = NULL, formula = NULL, na.rm = TRUE,
    permutations = 999L, strata = NULL, seed = 0L, p_adjust = 'holm',
    split_adjust = c('all', 'level'), cpus = n_cpus() ) {
  native_fn('envfit')
}



#------------------------------------------------------------------------------
# `ord` -> a numeric n x k matrix of the chosen axes, with row names (or
# NULL) and column names (Dim1, Dim2, ... if it had none).
#------------------------------------------------------------------------------
envfit_ord <- function (ord, axes) {

  if (is.data.frame(ord)) {
    if (!all(vapply(ord, is.numeric, logical(1))))
      stop_input('`ord` must be a numeric matrix or data frame of coordinates.', arg = 'ord')
    ord <- as.matrix(ord)
  }

  if (!is.matrix(ord) || !is.numeric(ord) || nrow(ord) < 1 || ncol(ord) < 1)
    stop_input('`ord` must be a numeric matrix of coordinates, one row per sample.', arg = 'ord')

  dn <- dimnames(ord)
  x  <- unclass(ord)
  attributes(x) <- list(dim = dim(ord))
  storage.mode(x) <- 'double'

  rn <- dn[[1]]
  cn <- dn[[2]]
  if (is.null(cn)) cn <- rep('', ncol(x))
  cn[is.na(cn) | cn == ''] <- paste0('Dim', seq_len(ncol(x)))[is.na(cn) | cn == '']

  if (!is.null(axes)) {
    if (is.character(axes)) {
      idx <- match(axes, cn)
      if (anyNA(idx))
        stop_input('`axes` not in `ord`: ', name_list(axes[is.na(idx)]), arg = 'axes')
      axes <- idx
    }
    if (!is.numeric(axes) || length(axes) < 1 || anyNA(axes) || any(axes %% 1 != 0) ||
        any(axes < 1 | axes > ncol(x)) || anyDuplicated(axes))
      stop_input('`axes` must be distinct column numbers or names of `ord`, ',
           'between 1 and ', ncol(x), '.', arg = 'axes')
    axes <- as.integer(axes)
  }
  else {
    axes <- seq_len(ncol(x))
  }

  x <- x[, axes, drop = FALSE]
  dimnames(x) <- list(rn, cn[axes])

  if (any(is.infinite(x)))
    stop_input('`ord` must not contain infinite values.', arg = 'ord')

  x
}
