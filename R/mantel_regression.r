# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit



#' Multiple Regression on Distance Matrices
#'
#' Regresses one distance matrix on several others: for instance, how much
#' of the differences in community composition between samples is explained
#' by their geographic distances and by their differences in pH and
#' temperature, and which of these matter once the others are accounted
#' for. This is multiple regression on distance matrices (MRM), the
#' multiple-regression extension of the [mantel()] test. It gives the same
#' coefficients, \eqn{R^2}, \eqn{F}, and permutation p-values as
#' `ecodist::MRM()`, computed in parallel C straight from the distances.
#'
#' @inheritParams documentation
#'
#' @param dm  The response: a `dist` object, such as from [beta_div()] or
#'        [bray()], or a symmetric numeric matrix of distances. Must not
#'        contain `NA`s. Its samples are the ones permuted. Alternatively,
#'        a formula with the distances on its left-hand side and the
#'        explanatory variables on its right, such as `dm ~ ph + temp`,
#'        in place of `formula`.
#'
#' @param ...  Explanatory distances, each one term of the model, named as
#'        the term is to be called in the results (unnamed ones are called
#'        by what was written): such as `geo = dist(xy)`. Each is a `dist`
#'        object or a symmetric numeric matrix of distances, matched to `dm`'s
#'        samples by name when both have names, otherwise in the same order;
#'        or one value per sample (a vector, or, with `data`, the name of a
#'        column), whose differences are the distances, as for `formula`'s
#'        terms; or a numeric matrix or data frame of coordinates, one row per
#'        sample, whose Euclidean distances are used.
#'
#' @param data  Sample metadata: a data frame with one row per sample, whose
#'        columns `formula`, `...`, and `strata` can name. Rows are matched to
#'        the samples in `dm` by row name, and rows for other samples are
#'        ignored; without row names, they must be in the same order as `dm`.
#'        Default: `NULL`.
#'        Samples with a missing value (`NA`) in a variable the call uses are
#'        left out, with a warning: see [mieco_missing].
#'
#' @param formula  A one-sided formula naming variables in `data`, each one term of
#'        the model, such as `~ ph + temp + cbind(lat, lon)`. A numeric
#'        variable's distances are its absolute differences between samples,
#'        \eqn{|x_i - x_j|}, as for [mantel()]'s `y`; a numeric matrix's
#'        (such as `cbind(lat, lon)`) are its Euclidean distances; and a
#'        factor's, character's, or logical's are 0 for two samples with the
#'        same value and 1 for two with different values. Terms may be
#'        functions of the variables, such as `log(depth)`, but not
#'        interactions. `formula`'s terms come first in the results, then
#'        those of `...`. See [mieco_formula] for what a formula may hold.
#'        Default: `NULL`.
#'
#' @param method  `'pearson'`, for ordinary least squares regression of the
#'        distances, or `'spearman'`, for the same regression of their ranks:
#'        `ecodist::MRM()`'s `mrank = FALSE` and `mrank = TRUE`. Default:
#'        `'pearson'`.
#'
#' @param permutations  The number of permutations. Default: `999`.
#'        Alternatively, a matrix with one permutation of `1:n` per row, as
#'        from `permute::shuffleSet()`, to use instead of random ones. Give
#'        `0` for no p-values.
#'
#' @param backward  Whether to simplify the model by backward elimination
#'        (Lichstein 2007): remove the least significant term, refit, and
#'        repeat until every term left has a p-value of at most `alpha`. See
#'        **Backward elimination**. Default: `FALSE`.
#'
#' @param alpha  With `backward = TRUE`, the significance level a term's
#'        p-value must reach to stay in the model. Default: `0.05`.
#'
#' @param seed  An integer seed for the random permutations. The same seed
#'        gives the same p-values. Default: `0`
#'
#' @return A mieco result (see [mieco]) of kind `mantel_regression`: a
#'   list with:
#'
#'   * `coefficients`: A data frame with one row for the intercept and one
#'     per term, and columns:
#'     * `term`: `'(Intercept)'`, then the terms' names.
#'     * `estimate`: The regression coefficient, in units of `dm`'s
#'       distances per unit of the term's distances (of their ranks, for
#'       `'spearman'`). `ecodist::MRM()`'s `coef`.
#'     * `std_estimate`: The standardized coefficient,
#'       `estimate * sd(term) / sd(dm)` over the pairs, which can be
#'       compared between terms in different units. `NA` for the intercept.
#'     * `t`: The pseudo-t statistic, `estimate / se(estimate)`.
#'     * `p_value`: The permutation p-value of `t`, two-sided.
#'       `ecodist::MRM()`'s `pval`.
#'   * `r_squared`: \eqn{R^2}, the proportion of the variance of `dm`'s
#'     distances that the terms explain.
#'   * `F`: The \eqn{F} statistic of the whole model.
#'   * `p_value`: The permutation p-value of the whole model (of \eqn{F}, and
#'     equally of \eqn{R^2}).
#'   * `df`: The degrees of freedom of \eqn{F}: the number of terms, and the
#'     number of pairs less the number of terms less 1. They are not those
#'     of the test, which is by permutation: the pairs aren't independent.
#'   * `n_perm`: The number of permutations.
#'   * `method`: `'pearson'` or `'spearman'`.
#'   * `n`: The number of samples.
#'   * `permutation`: How samples were permuted: `'free'`, `'within strata'`,
#'     or `'supplied matrix'`.
#'
#'   With `backward = TRUE`, these describe the final model, and there are
#'   also:
#'
#'   * `alpha`: The significance level.
#'   * `elimination`: A data frame with one row per term removed, in order
#'     (no rows if none was): `step`, `term`, its `t` and `p_value` in the
#'     model it was removed from, and that model's \eqn{R^2}
#'     (`r_squared_before`) and the next one's (`r_squared_after`).
#'
#'   Attribute `f_perm` is a vector of the \eqn{F} statistics of the
#'   permutations, and attribute `t_perm` a matrix of their pseudo-t
#'   statistics, one row per permutation and one column per coefficient.
#'   `as.data.frame()` gives `coefficients`, and `plot()` draws the
#'   standardized coefficients with [plot_dotchart()] (see
#'   [mantel_regression_plots]).
#'
#' @details
#'
#' **Method**
#'
#' MRM (Smouse et al. 1986; Legendre et al. 1994; Lichstein 2007) unfolds
#' each matrix into the vector of its \eqn{N = n(n-1)/2} distances between
#' pairs of samples, and fits the linear regression of `dm`'s distances on
#' the terms', with an intercept, by least squares. The pairs aren't
#' independent of one another, so the p-values come from permutations of
#' the samples: the rows and columns of `dm` are shuffled together, the
#' explanatory distances are held fixed, and the regression is refitted
#' (Legendre et al. 1994). As in `ecodist::MRM()`:
#'
#' * Each coefficient is tested with its pseudo-t statistic (Legendre et al.
#'   1994), the coefficient divided by its standard error, rather than with
#'   the coefficient itself, two-sided: its p-value is the proportion of
#'   permutations, counting the observed one, with \eqn{|t|} at least as
#'   large.
#' * The whole model is tested with \eqn{F} (equivalently, with \eqn{R^2}):
#'   the proportion of permutations, counting the observed one, with an
#'   \eqn{F} at least as large.
#'
#' With `method = 'spearman'`, each set of distances is replaced by its
#' ranks (average ranks for ties) before the regression: `ecodist::MRM()`'s
#' `mrank = TRUE`.
#'
#' With a single term, \eqn{R^2} is the square of [mantel()]'s statistic,
#' and the test of \eqn{F} is the two-sided Mantel test.
#'
#' Terms whose distances are collinear (one a linear combination of the
#' others, or the same for every pair) are an error.
#'
#'
#' **Backward elimination**
#'
#' With `backward = TRUE`, the model is simplified by backward elimination,
#' as in Lichstein (2007): the term with the largest p-value is removed if that p-value
#' is above `alpha`, the model is refitted without it, and so on, until
#' every term left has a p-value of at most `alpha`. Among terms with equal
#' p-values (permutation p-values often tie), the one with the smallest
#' \eqn{|t|} goes first. Every refit uses the same permutations, so the
#' steps, like the p-values, are the same from run to run and for any number
#' of `cpus`. If every term is removed, only the intercept is left: then
#' \eqn{R^2} is 0, and \eqn{F} and its p-value are `NA`. The intercept is
#' never removed.
#'
#' The final model's p-values don't account for the selection, so they are
#' too small, as after any stepwise selection: report them as descriptive.
#' `ecodist::MRM()` has no backward elimination.
#'
#'
#' **Speed and memory**
#'
#' The explanatory distances are centred and orthonormalized once (by QR).
#' Every statistic of a permutation then follows from their \eqn{m} products
#' with `dm`'s permuted distances, computed in one pass over the pairs,
#' reading `dm` through the permutation: \eqn{O(n^2 m)} per permutation, for
#' \eqn{m} terms, with no \eqn{n \times n} matrix and no refit. Permutations
#' run in parallel.
#'
#'
#' **Reproducibility**
#'
#' The permutations come from `seed`, not from R's random number generator,
#' so `set.seed()` has no effect, and each permutation has a random number
#' stream of its own. P-values are identical from run to run and for any
#' number of `cpus`. The random permutations differ from `ecodist::MRM()`'s,
#' so p-values agree with it only up to sampling error, unless the same
#' permutations are given to both.
#'
#'
#' **Differences from ecodist::MRM()**
#'
#' * The explanatory distances can be given as a formula of sample
#'   metadata, as one value per sample, or as coordinates, as well as
#'   distance matrices, and samples are matched by name between them all.
#' * `strata` restricts the permutations.
#' * `permutations` counts the permutations besides the observed samples;
#'   `ecodist::MRM()`'s `nperm` counts the observed samples as one of them.
#'   So `permutations = 999` matches `nperm = 1000`.
#' * There's no `method = 'logistic'`, for logistic regression of a binary
#'   response.
#' * `backward` adds backward elimination of terms.
#'
#' @references
#' `r mieco_refs('legendre1994', 'lichstein2007', 'smouse1986')`
#'
#' @seealso [mantel()], [mantel_partial()], [mantel_correlogram()],
#'   [varpart()], [dbrda()]
#'
#' @seealso [mieco_seed], on seeds and random numbers.
#'
#' @export
#' @examples
#'     # 30 samples at random locations, along a pH gradient that shifts
#'     # the first five genera.
#'     set.seed(1)
#'     counts <- matrix(rpois(30 * 20, 5), 30, 20)
#'     rownames(counts) <- paste0('S', 1:30)
#'     meta <- data.frame(
#'       row.names = rownames(counts),
#'       ph   = round(runif(30, 6, 8), 1),
#'       temp = round(runif(30, 10, 20)),
#'       soil = sample(c('clay', 'sand'), 30, replace = TRUE),
#'       lat  = runif(30, 30, 35),
#'       lon  = runif(30, -100, -95) )
#'     counts[, 1:5] <- counts[, 1:5] + round(4 * (meta$ph - 6))
#'
#'     dm <- bray(counts)
#'
#'     # Community differences explained by differences in pH and
#'     # temperature, soil type (same or different), and geographic distance.
#'     res <- mantel_regression(dm ~ ph + temp + soil + cbind(lat, lon), data = meta)
#'     res
#'     plot(res)
#'
#'     # The same with distance matrices, and with ranks.
#'     geo <- dist(meta[, c('lat', 'lon')])
#'     mantel_regression(dm, ph = dist(meta$ph), geo = geo, method = 'spearman')
#'
#'     # Keep only the terms that matter, by backward elimination.
#'     mantel_regression(
#'       dm ~ ph + temp + soil + cbind(lat, lon), data = meta, backward = TRUE )
#'
mantel_regression <- function (
    dm, ..., data = NULL, formula = NULL, method = 'pearson',
    permutations = 999L, backward = FALSE, alpha = 0.05, strata = NULL,
    seed = 0L, cpus = n_cpus() ) {
  native_fn('mantel_regression')
}



#------------------------------------------------------------------------------
print_mieco_mantel_regression <- function (x, digits = max(3L, getOption('digits') - 3L), ...) {

  fmt <- function (v) if (is.na(v)) 'NA' else trimws(formatC(v, digits = digits, format = 'g'))

  title <- mieco_title(x)
  if (is.null(title)) title <- 'Multiple Regression on Distance Matrices'
  cat(title, '\n\n', sep = '')

  stat <- paste0('R2 = ', fmt(x$r_squared), ', F = ', fmt(x$F))
  if (x$n_perm > 0)
    stat <- paste0(stat, ', p = ', if (is.na(x$p_value)) 'NA' else format.pval(x$p_value, digits = digits))
  cat(stat, '\n', sep = '')
  cat('Permutations: ', x$n_perm, if (!is.null(x$permutation)) paste0(' (', x$permutation, ')'), '\n', sep = '')
  cat('Regression: ', switch(x$method,
        pearson  = 'least squares on the distances',
        spearman = 'least squares on the ranks of the distances' ), '\n', sep = '')
  cat('Samples: ', x$n, ' (', x$n * (x$n - 1) / 2, ' pairs)\n\n', sep = '')

  cf <- x$coefficients
  for (col in c('estimate', 'std_estimate', 't'))
    cf[[col]] <- ifelse(is.na(cf[[col]]), '', formatC(cf[[col]], digits = digits, format = 'g'))
  cf$p_value <- if (x$n_perm > 0) format.pval(cf$p_value, digits = digits) else NA
  print(cf, row.names = FALSE, right = TRUE)

  el <- x$elimination
  if (is.data.frame(el)) {
    cat('\nBackward elimination (alpha = ', fmt(x$alpha), '): ', sep = '')
    if (nrow(el) == 0) {
      cat('no term removed\n')
    }
    else {
      cat(nrow(el), if (nrow(el) == 1) ' term' else ' terms', ' removed\n', sep = '')
      el$t                <- formatC(el$t, digits = digits, format = 'g')
      el$p_value          <- format.pval(el$p_value, digits = digits)
      el$r_squared_before <- formatC(el$r_squared_before, digits = digits, format = 'g')
      el$r_squared_after  <- formatC(el$r_squared_after, digits = digits, format = 'g')
      print(el, row.names = FALSE, right = TRUE)
    }
  }

  invisible(x)
}



#------------------------------------------------------------------------------
as_data_frame_mieco_mantel_regression <- function (x, ...) x$coefficients



#' Plot of a Multiple Regression on Distance Matrices
#'
#' `plot()` of a [mantel_regression()] result calls [plot_dotchart()]:
#' each term's standardized coefficient (`std_estimate`), which can be
#' compared between terms in different units, filled for the terms whose
#' p-value is at most `alpha` and open for the others, with a dashed line
#' at 0. The subtitle gives the model's \eqn{R^2} and p-value.
#'
#' @section Arguments:
#' Given to `plot()` or to [plot_dotchart()], after `x`:
#'
#' * `alpha`: The significance level of the filled points, compared with
#'   each term's `p_value`. Default: `0.05`.
#' * `...`: Passed on to [graphics::dotchart()], such as `main`, `xlab`,
#'   `col`, `xlim`, or `sub`.
#'
#' @return `x`, invisibly.
#'
#' @seealso [mantel_regression()], [mieco_plots]
#'
#' @name mantel_regression_plots
#' @examples
#'     set.seed(1)
#'     meta <- data.frame(ph = runif(20, 6, 8), temp = runif(20, 10, 20))
#'     counts <- matrix(rpois(20 * 10, 5), 20, 10)
#'     counts[, 1:3] <- counts[, 1:3] + round(4 * (meta$ph - 6))
#'
#'     res <- mantel_regression(bray(counts), data = meta, formula = ~ ph + temp)
#'     plot(res)
NULL


# Draws a mantel_regression() result: plot_dotchart()
# (?mantel_regression_plots).
plot_mieco_mantel_regression <- function (x, alpha = 0.05, ...) {

  if (!is.numeric(alpha) || length(alpha) != 1 || is.na(alpha) || alpha < 0 || alpha > 1)
    stop_input('`alpha` must be a single number from 0 to 1.', arg = 'alpha')

  cf <- x$coefficients
  if (!is.data.frame(cf) || !all(c('term', 'std_estimate', 'p_value') %in% names(cf)))
    stop_input('`x` must be a mantel_regression() result.', arg = 'x')

  cf  <- cf[cf$term != '(Intercept)', , drop = FALSE]
  if (nrow(cf) == 0)
    stop_input('`x` has no terms to plot: backward elimination removed them all.', arg = 'x')
  idx <- rev(seq_len(nrow(cf)))  # dotchart() draws from the bottom up.
  est <- cf$std_estimate[idx]
  sig <- !is.na(cf$p_value[idx]) & cf$p_value[idx] <= alpha

  args <- list(...)
  col  <- plot_arg(args, 'col', 'black')
  sub  <- sprintf(
    'R2 = %s%s', plot_num(x$r_squared),
    if (isTRUE(x$n_perm > 0)) sprintf(', p = %s', plot_p(x$p_value)) else '' )

  plot_do(
    graphics::dotchart, c(list(est), plot_dot_args(plot_drop(args, 'col'))),
    list(
      labels = cf$term[idx], pch = ifelse(sig, 19, 1), color = col,
      xlim   = range(0, est, finite = TRUE),
      main   = plot_title(x, 'Multiple Regression on Distance Matrices'),
      sub    = plot_arg(args, 'sub', sub),
      xlab   = if (identical(x$method, 'spearman'))
                 'Standardized coefficient (ranks)' else 'Standardized coefficient' ))

  graphics::abline(v = 0, lty = 2, col = PLOT_MUTED)

  invisible(x)
}
