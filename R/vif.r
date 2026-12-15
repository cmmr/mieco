# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit



#' Variance Inflation Factors of a Constrained Ordination
#'
#' How collinear the explanatory variables of an RDA, CCA or db-RDA are: one
#' variance inflation factor (VIF) per column of the model, as
#' `vegan::vif.cca()` gives them. Values above 10 (some authors use 20)
#' mark variables that are nearly linear combinations of the others, whose
#' biplot arrows and tests are then unstable; the usual remedy is to drop
#' the variable with the largest VIF, refit, and repeat.
#'
#' @param ord  A result of [rda()], [cca()], [dbrda()] or [capscale()] (or
#'        of [count_ord()] or [dist_ord()] with one of those methods) with
#'        at least one constraint.
#'
#' @return A named numeric vector with one value per column of the model
#'   matrix, conditions first, then constraints, named as
#'   [stats::model.matrix()] names them: a factor gets one value per
#'   contrast (level), and an interaction one per product column. Columns
#'   that the ordination dropped because they were linear combinations of
#'   the ones before them are `NA`. A mieco result of kind `vif`, titled
#'   after `ord`; `print()` names the values above 10 and the `NA`s below
#'   the values. Arithmetic gives plain values. The same numbers are the
#'   `vif` attribute of `ord`.
#'
#' @details
#'
#' **Method**
#'
#' The variance inflation factor of model column \eqn{j} is
#' \eqn{1 / (1 - R_j^2)}, where \eqn{R_j^2} is the \eqn{R^2} of the
#' regression of that column on all the other columns: the factor by which
#' collinearity inflates the variance of the column's regression
#' coefficient. It is 1 for a column uncorrelated with the others, and it
#' is the \eqn{j}th diagonal element of the inverse of the columns'
#' correlation matrix (Gross 2003). For [cca()], the regressions and
#' correlations are weighted by the samples' weights (their totals), as
#' CCA's own regressions are; for the others they are unweighted. The
#' response (the counts or distances) plays no part, so the same model
#' gives the same VIFs from [rda()], [dbrda()] and [capscale()].
#'
#' Conditions (`Condition()` terms) are analysed together with the
#' constraints, as in `vegan`: each column is regressed on all the other
#' columns, conditions included, and the conditions get VIFs of their own.
#'
#' The ordination computes the VIFs when it is fitted, from a QR
#' decomposition of the weighted, centred model matrix, and keeps them in
#' its `vif` attribute; `vif()` returns them as a result.
#'
#'
#' **Screening the constraints**
#'
#' The usual screening (see Borcard et al. 2018) drops the variable with
#' the largest VIF above 10, refits, and repeats until none is left above
#' 10. A factor's levels are judged together: drop the factor, not a
#' level. [forward_select()]
#' is the alternative: it adds only the variables that explain variation
#' not yet explained, so strongly collinear ones rarely enter together.
#'
#'
#' **Matching vegan**
#'
#' `vif()` gives the same values as `vegan::vif.cca()` on the same model,
#' with `NA` for the same aliased columns, and is an error, as there, for
#' an ordination without constraints.
#'
#'
#' **Same names in other packages**
#'
#' `car::vif()` (for `lm()` and other regression fits; generalized VIFs
#' for factors) and `usdm::vif()` (for a data frame of predictors) share
#' its name; whichever package was attached last masks the others. Write
#' `mieco::vif()` to be sure. `vegan::vif.cca()` computes the same values
#' under another name.
#'
#' @references
#' `r mieco_refs('gross2003', 'borcard2018')`
#'
#' @seealso [rda()], [cca()], [dbrda()], [capscale()], [forward_select()],
#'   [varpart()]
#'
#' @export
#' @examples
#'     # Petal area is nearly the product of petal length and width.
#'     counts <- round(iris[, 1:4] * 10)
#'     meta   <- data.frame(Petal.Area = iris$Petal.Length * iris$Petal.Width, iris)
#'     ord    <- rda(counts, ~ Petal.Area + Petal.Length + Petal.Width + Sepal.Width,
#'                   data = meta, norm = 'hellinger')
#'     vif(ord)
#'
#'     # Drop the variable with the largest VIF and refit, until none is
#'     # above 10.
#'     ord <- rda(counts, ~ Petal.Length + Petal.Width + Sepal.Width,
#'                data = meta, norm = 'hellinger')
#'     vif(ord)
#'     ord <- rda(counts, ~ Petal.Width + Sepal.Width, data = meta, norm = 'hellinger')
#'     vif(ord)
#'     attr(ord, 'vif')
#'
#'     # Conditions get VIFs too; CCA's are weighted by the sample totals.
#'     vif(cca(counts, ~ Petal.Width + Sepal.Width + Condition(Sepal.Length), data = meta))
#'
vif <- function (ord) {
  mieco_begin('vif')

  method <- if (is_mieco(ord, 'ord')) attr(ord, 'method', exact = TRUE)
  if (!isTRUE(method %in% VIF_METHODS))
    stop_input(
      '`ord` must be a result of rda(), cca(), dbrda() or capscale()',
      if (is_mieco(ord, 'prc')) ' (a principal_response_curves() result keeps its RDA as `$rda`)',
      if (!is.null(method)) paste0(', not of ', method, '()'), '.', arg = 'ord' )

  v <- attr(ord, 'vif', exact = TRUE)
  if (is.null(v))
    stop_input(
      '`ord` has no constraints (only conditions, or none): variance inflation ',
      'factors are for the constraints of a constrained ordination.', arg = 'ord' )

  new_mieco(
    stats::setNames(as.vector(v, 'double'), names(v)), 'vif',
    title = title_of('Variance Inflation Factors', mieco_title(ord)) )
}


VIF_METHODS <- c('rda', 'cca', 'dbrda', 'capscale')


# The values, then a footnote naming those above 10 and the aliased ones.
print_mieco_vif <- function (x, digits = max(3L, getOption('digits') - 3L), ...) {

  title <- mieco_title(x)
  if (!is.null(title)) cat(title, '\n\n', sep = '')

  # Fixed notation, also when some values are in the hundreds of thousands.
  v  <- alpha_plain(x)
  op <- options(scipen = max(getOption('scipen'), 12L))
  on.exit(options(op))
  print(v, digits = digits, ...)

  nm <- names(v)
  if (is.null(nm)) nm <- as.character(seq_along(v))
  high  <- which(!is.na(v) & v > 10)
  notes <- c(
    if (length(high)) paste0(
      'Above 10 (collinear): ', paste(nm[high], collapse = ', '),
      '. Drop the largest and refit.' ),
    if (anyNA(v)) paste0(
      'NA (aliased: linear combinations of the columns before them, dropped ',
      'from the model): ', paste(nm[is.na(v)], collapse = ', '), '.' ) )
  if (length(notes))
    cat('\n', paste0(unlist(lapply(notes, print_wrap, getOption('width'))), '\n'), sep = '')

  invisible(x)
}


format_mieco_vif <- function (x, ...) format(alpha_plain(x), ...)
