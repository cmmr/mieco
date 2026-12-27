# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# distance_decay() is written from Nekola & White (1999), Gomez-Rodriguez &
# Baselga (2018), Martinez-Santalla et al. (2022) and Martin-Devasa et al.
# (2022). betapart (GPL) was run only to check its outputs: decay.model()'s
# GLM fits, and boot.coefs.decay()'s and zdep()'s site-block bootstrap and
# Z statistic. The refits are in src/core/distance_decay.c.


#' Distance Decay of Similarity
#'
#' How fast does community similarity fall as samples get farther apart?
#' Fits the distance-decay relationship (DDR; Nekola & White 1999) to the
#' pairs of samples: similarity (\eqn{1 - d}) against geographic, temporal or
#' environmental distance, as a straight line or an exponential or power-law
#' curve. Gives each fit's slope (the rate of decay), its permutation test
#' (a Mantel test), the halving distance, and comparisons of the slopes of
#' groups of samples (habitats, seasons) by a site-block bootstrap, as
#' betapart's `decay.model()` and `zdep()` do.
#'
#' @inheritParams documentation
#'
#' @param dm  A `dist` object of community dissimilarities, such as from
#'        [beta_div()] or [bray()], or a symmetric numeric matrix of them.
#'        With `similarity = TRUE`, they must be at most 1.
#'
#' @param space  The samples' positions, whose distances are the x axis:
#'   * **Distances:** a `dist` object (such as great-circle distances from
#'     [geo_dist()]) or a square symmetric matrix with a zero diagonal.
#'   * **Coordinates:** a data frame, or a matrix that isn't square, with one
#'     row per sample and one numeric column per coordinate, or, with
#'     `data`, the names of two or more of its numeric columns. Distances
#'     between them are Euclidean. Project longitudes and latitudes first, or
#'     give great-circle distances from [geo_dist()].
#'   * **One value per sample**, such as a sampling time or a depth: a
#'     numeric vector, or the name of one numeric column of `data`. The
#'     distances are the absolute differences.
#'
#'   Samples are matched to `dm`'s by name when both have names, otherwise
#'   taken in the same order.
#'
#' @param groups  Fit each group of samples apart, from the pairs within the
#'        group (pairs of samples in different groups are left out), and
#'        compare the groups' slopes. With `data`, the name of one of its
#'        columns, or a vector with one value per row of `data`; without
#'        `data`, a vector with one value per sample. Default: `NULL` (one
#'        fit of every pair).
#'
#' @param data  Optional sample metadata: a data frame with one row per
#'        sample, whose columns `space`, `groups` and `strata` can name. Rows
#'        are matched to the samples in `dm` by row name, and rows for other
#'        samples are ignored; without row names, they must be in the same
#'        order as `dm`. Default: `NULL`.
#'        Samples with a missing value (`NA`) in a variable the call uses are
#'        left out, with a warning: see [mieco_missing].
#'
#' @param model  The shape of the decay, with \eqn{S} the similarity (or
#'        dissimilarity, with `similarity = FALSE`) and \eqn{x} the distance:
#'   * `'linear'`: \eqn{S = a + b x}, the most common in microbial studies,
#'     often with `log_space = TRUE` (\eqn{x = \log_{10}} distance).
#'   * `'exponential'`: \eqn{\ln S = a + b x}, the negative exponential
#'     model, whose similarity halves every \eqn{-\ln 2 / b} (the halving
#'     distance).
#'   * `'power'`: \eqn{\ln S = a + b \ln x}, the power law.
#'
#'   Default: `'linear'`.
#'
#' @param fit  How the exponential and power models are fitted:
#'   * `'ols'`: least squares on \eqn{\ln S}, as Nekola & White (1999) and
#'     most papers. Pairs whose similarity is 0 are an error, as their
#'     logarithm is \eqn{-\infty}.
#'   * `'glm'`: a Gaussian GLM with a log link, \eqn{S = e^{a + b x} +
#'     \varepsilon}, least squares on the similarities themselves, as
#'     betapart's `decay.model()` fits them. Pairs with similarity 0 are
#'     kept.
#'
#'   The linear model is always fitted by least squares (`'ols'`). Default:
#'   `'ols'`.
#'
#' @param log_space  `TRUE` to use the base-10 logarithm of the distances as
#'        \eqn{x}, with `model = 'linear'`. Pairs at distance 0 are then an
#'        error. Default: `FALSE`.
#'
#' @param similarity  `TRUE` to fit the similarities, \eqn{1 - d}, as Nekola
#'        & White (1999) do; `FALSE` to fit the dissimilarities `dm` as they
#'        are (an increase of dissimilarity with distance), with
#'        `model = 'linear'` only. Default: `TRUE`.
#'
#' @param permutations  The number of permutations for each fit's test.
#'        Default: `999`. Alternatively, without `groups`, a matrix with one
#'        permutation of `1:n` per row, as from `permute::shuffleSet()`, to
#'        use instead of random ones. Each permutation shuffles the samples
#'        of `dm`, with `space` held fixed, as in [mantel()]. `0` skips the
#'        tests.
#'
#' @param compare  `TRUE` to compare the slopes of every pair of groups,
#'        when there are two groups or more, by a site-block bootstrap with
#'        `n_draws` draws. Default: `TRUE`.
#'
#' @param n_draws  The number of bootstrap draws for comparing the slopes.
#'        Default: `1000`.
#'
#' @param p_adjust  How to adjust the comparisons' p-values for multiple
#'        testing: one of `stats::p.adjust.methods` (`'holm'`, `'hochberg'`,
#'        `'hommel'`, `'bonferroni'`, `'BH'`, `'BY'`, `'fdr'`, or `'none'`).
#'        Default: `'holm'`.
#'
#' @param seed  An integer seed for the permutations and bootstrap draws.
#'        The same seed gives the same results. Default: `0`.
#'
#' @param split  To fit the decay separately within each level of a column of `data`
#'        (each body site, say), on that level's samples alone: its name, or
#'        one value per sample. Unlike `groups`, whose slopes are compared, it
#'        makes an analysis of its own in each level, with its own `groups`.
#'        The slopes' p-values are then adjusted by `p_adjust` over the levels
#'        (and groups), and so are the comparisons'. The plot has a panel per
#'        level. See "Splitting" below, and [mieco_split]. `NULL` (the
#'        default) for one analysis of all the samples.
#'
#' @param split_adjust  With `split`: `'all'` (the default) adjusts the p-values by
#'        `p_adjust` over all the levels together, `'level'` within each level
#'        alone.
#'
#' @return A mieco result (see [mieco]) of kind `distance_decay`: a data
#'   frame with one row per fit (per group, or one row without `groups`):
#'
#'   * `group`: The group (`NA` without `groups`).
#'   * `n_samples`: The group's samples.
#'   * `n_pairs`: The pairs of samples fitted, \eqn{n(n - 1)/2}.
#'   * `intercept`, `slope`: The fit's \eqn{a} and \eqn{b}, on the scale of
#'     `model`: \eqn{\ln S} for the exponential and power models, so that
#'     \eqn{e^a} is the similarity at distance 0 (or 1 for the power model),
#'     betapart's `first.parameter`, and \eqn{b} its `second.parameter`.
#'     The slope is `NA` when there are fewer than 2 pairs (a group of 2
#'     samples has one), or the distances are all the same.
#'   * `p_value`: The slope's two-sided permutation p-value. `NA` for fewer
#'     than 3 samples, or `permutations = 0`.
#'   * `r_squared`: \eqn{R^2} of the pairs' regression (on the scale of
#'     \eqn{\ln S} for the exponential and power models fitted by least
#'     squares); for `fit = 'glm'`, betapart's pseudo-\eqn{R^2},
#'     \eqn{1 - RSS / TSS} on the similarities.
#'   * `slope_se`: The bootstrap standard error of the slope, from the
#'     comparison's draws; `NA` when no comparison was made.
#'   * `halving_distance`: For the exponential model, the distance over
#'     which similarity halves, \eqn{-\ln 2 / b}, when the slope is negative;
#'     otherwise `NA`.
#'
#'   Attributes: `model`, `fit`, `log_space`, `similarity`, `units` (the
#'   distances' units, such as [geo_dist()]'s `"km"`, when `space` is a
#'   distance matrix that records them; the slope is per unit, and the
#'   halving distance in units), `n_perm`,
#'   `permutation` (`'free'`, `'within strata'`, or `'supplied matrix'`),
#'   `n_draws` and `p_adjust`; `comparisons`, a data frame with a row per
#'   pair of groups (`group1`, `group2`, `slope_diff`, the difference of
#'   their slopes, `z`, `p_value` and `p_adjusted`), or `NULL` when there
#'   was no comparison; and `pairs`, the pairs fitted, for the plot.
#'   `as.data.frame()` gives the fits, and with `part = "comparisons"` or
#'   `part = "pairs"` the comparisons or the pairs (`item1`, `item2`,
#'   `group`, `distance`, and `similarity` or `dissimilarity`). `plot()`
#'   draws the pairs and the fitted curves with [plot_scatter()] (see
#'   [distance_decay_plots]).
#'
#' @details
#'
#' **Method**
#'
#' Each pair of samples is a point: its distance in `space` (\eqn{x}) and
#' its community similarity, \eqn{S = 1 - d} (Nekola & White 1999). The
#' slope \eqn{b} of the fitted line or curve is the rate of distance decay:
#' how much similarity is lost per unit of distance (per tenfold distance
#' with `log_space = TRUE`). Microbial studies mostly fit a straight line to
#' similarity against log distance (Martiny et al. 2011); the exponential
#' model's slope gives the halving distance, and the power law is a
#' straight line on log-log axes.
#'
#' The pairs share samples, so they are not independent, and the usual
#' standard errors and p-values of a regression do not apply. The slope is
#' tested by permutation instead: the samples of `dm` are shuffled (within
#' `strata`), with `space` held fixed, the model is refitted, and the
#' p-value is the proportion of permutations, counting the observed one,
#' whose slope is at least as far from 0,
#' \eqn{(1 + \#\{|b_{perm}| \ge |b|\}) / (1 + permutations)}. For least
#' squares this is the two-sided Mantel test of the fit's \eqn{S} (or
#' \eqn{\ln S}) against its \eqn{x}: a permutation keeps the variances of
#' both, so the permuted slopes are the permuted Pearson correlations times
#' a constant. mieco computes it as [mantel()] does. For `fit = 'glm'` every
#' permutation is refitted. Within groups, each group's samples are permuted
#' among themselves.
#'
#' **Comparing slopes**
#'
#' Papers compare slopes between groups by ANCOVA, which treats the pairs as
#' independent and so finds differences too often. The comparison here is
#' Martín-Devasa et al.'s (2022) \eqn{Z_{dep}}, as betapart's `zdep()`:
#' \deqn{Z = \frac{b_1 - b_2}{sd(b_1^* - b_2^*)}}
#' where \eqn{b_1^*} and \eqn{b_2^*} are the two groups' slopes in the same
#' bootstrap draw, and the p-value is \eqn{2 \Phi(-|Z|)}. Each draw is a
#' site-block resample (Martínez-Santalla et al. 2022), as betapart's
#' `boot.coefs.decay()` makes them: the group's \eqn{n} samples are drawn
#' with replacement; each brings its \eqn{n - 1} pairs with the group's other
#' samples; and \eqn{n(n - 1)/2} of those \eqn{n(n - 1)} pairs are drawn
#' without replacement and refitted. `slope_se` is the standard deviation of
#' a group's bootstrap slopes. The comparisons' p-values are adjusted with
#' `p_adjust`, over the pairs of groups.
#'
#' **Speed and reproducibility**
#'
#' Least-squares tests are one pass over the pairs per permutation, as in
#' [mantel()]; GLM permutations and the bootstrap draws refit in parallel C,
#' with no \eqn{n \times n} matrix. The permutations and draws come from
#' `seed`, each from a random number stream of its own, not from R's random
#' number generator, so `set.seed()` has no effect and results are identical
#' from run to run and for any number of `cpus`.
#'
#' **Differences from betapart**
#'
#' * betapart's `decay.model()` fits the exponential and power models by
#'   nonlinear least squares (`minpack.lm`), the same estimates as
#'   `fit = 'glm'`, to its convergence tolerance (about 1e-8). Its
#'   `first.parameter` is \eqn{e^a}, the similarity at distance 0. For
#'   `y.type = "dissimilarities"` it fits \eqn{1 - d}, as here.
#' * Its p-value is for the model's pseudo-\eqn{R^2} over 100 permutations;
#'   here it is for the slope, over `permutations`.
#' * `zdep()` also compares the intercepts; here only the slopes are
#'   compared, for every pair of groups, with adjusted p-values.
#'
#' @inheritSection mieco_split Splitting
#'
#' @references
#' `r mieco_refs('nekola1999', 'martiny2011', 'gomezrodriguez2018', 'martinezsantalla2022', 'martindevasa2022', 'baselga2012b')`
#'
#' @seealso [mantel()], [mantel_correlogram()], [mantel_regression()],
#'   [geo_dist()], [distance_decay_plots]
#'
#' @seealso [mieco_seed], on seeds and random numbers.
#'
#' @export
#' @examples
#'     # 30 sites on a 2-D landscape in two habitats, whose communities
#'     # change gradually across it.
#'     set.seed(1)
#'     sites <- data.frame(
#'       row.names = paste0('S', 1:30),
#'       east    = runif(30, 0, 100),
#'       north   = runif(30, 0, 100),
#'       habitat = rep(c('forest', 'grassland'), 15) )
#'     counts <- matrix(rpois(30 * 20, 5), 30, 20, dimnames = list(rownames(sites), NULL))
#'     counts[, 1:6] <- counts[, 1:6] + round(sites$east / 5)
#'
#'     dm <- bray(counts)
#'
#'     # How fast does similarity fall with distance?
#'     res <- distance_decay(dm, c('east', 'north'), data = sites, permutations = 199)
#'     res
#'     plot(res)
#'
#'     # The exponential model, and its halving distance.
#'     distance_decay(dm, sites[, 1:2], model = 'exponential', permutations = 199)
#'
#'     # The two habitats' slopes, compared.
#'     res <- distance_decay(
#'       dm, c('east', 'north'), 'habitat', sites,
#'       permutations = 199, n_draws = 200 )
#'     res
#'     attr(res, 'comparisons')
#'     plot(res)
#'
distance_decay <- function (
    dm, space, groups = NULL, data = NULL, model = 'linear', fit = 'ols',
    log_space = FALSE, similarity = TRUE, permutations = 999L, strata = NULL,
    compare = TRUE, n_draws = 1000L, p_adjust = 'holm', seed = 0L,
    split = NULL, split_adjust = c('all', 'level'),
    cpus = n_cpus() ) {
  native_fn('distance_decay')
}


#------------------------------------------------------------------------------
# One of `choices`, matched exactly or by a unique prefix.
#------------------------------------------------------------------------------
decay_choice <- function (v, choices, arg) {
  m <- if (is.character(v) && length(v) == 1 && !is.na(v)) pmatch(v, choices) else NA_integer_
  if (is.na(m))
    stop_input(
      '`', arg, '` must be one of ', paste0("'", choices, "'", collapse = ', '), '.',
      arg = arg )
  choices[[m]]
}


#------------------------------------------------------------------------------
# Printing and tables.
#------------------------------------------------------------------------------

print_mieco_distance_decay <- function (x, n = NULL, width = NULL, digits = 3L, ...) {
  df <- x
  class(df) <- 'data.frame'
  sym  <- print_sym()
  mdl  <- attr(x, 'model', exact = TRUE)
  u    <- attr(x, 'units', exact = TRUE)
  head <- c(
    sprintf('A data.frame: %d %s %d', nrow(df), sym$times, length(df)),
    print_df_label(x),
    if (is.character(mdl) && length(mdl) == 1) decay_model_line(x),
    if (is.character(u) && length(u) == 1) sprintf('Distances in %s', u) )
  cat(
    print_table_lines(
      df, head, n = n, width = width, digits = digits,
      attrs = print_attrs(x, c('names', 'row.names', 'class')) ),
    sep = '\n' )

  comp <- attr(x, 'comparisons', exact = TRUE)
  if (is.data.frame(comp) && nrow(comp)) {
    cat('\n')
    cat(
      print_table_lines(
        comp, sprintf('Slope comparisons (Z_dep, %d site-block bootstrap draws)',
                      attr(x, 'n_draws', exact = TRUE)),
        n = n, width = width, digits = digits, attrs = character(0) ),
      sep = '\n' )
  }
  invisible(x)
}


# "Model: ln S = a + b x (least squares), similarity S = 1 - d".
decay_model_line <- function (x) {
  mdl <- attr(x, 'model', exact = TRUE)
  sim <- isTRUE(attr(x, 'similarity', exact = TRUE))
  lgx <- isTRUE(attr(x, 'log_space', exact = TRUE))
  fit <- attr(x, 'fit', exact = TRUE)
  s   <- if (sim) 'S' else 'D'
  eq  <- switch(mdl,
    linear      = sprintf('%s = a + b %s', s, if (lgx) 'log10(x)' else 'x'),
    exponential = sprintf('ln %s = a + b x', s),
    power       = sprintf('ln %s = a + b ln(x)', s) )
  how <- if (identical(fit, 'glm')) 'Gaussian GLM, log link' else 'least squares'
  sprintf('Model: %s (%s), %s', eq, how,
          if (sim) 'S = 1 - d (similarity)' else 'D = d (dissimilarity)')
}


as_data_frame_mieco_distance_decay <- function (x, part = 'fits', ...) {

  if (part == 'comparisons') return (attr(x, 'comparisons', exact = TRUE))

  if (part == 'pairs') {
    pr  <- attr(x, 'pairs', exact = TRUE)
    lab <- pr$labels
    nm  <- function (i) if (is.null(lab)) as.character(i) else lab[i]
    out <- data.frame(
      item1    = nm(pr$item1),
      item2    = nm(pr$item2),
      group    = if (is.null(pr$levels)) rep(NA_character_, length(pr$item1)) else pr$levels[pr$group],
      distance = pr$distance,
      value    = pr$value,
      stringsAsFactors = FALSE )
    names(out)[[5]] <- if (isTRUE(attr(x, 'similarity', exact = TRUE))) 'similarity' else 'dissimilarity'
    return (out)
  }

  df <- x
  attributes(df) <- attributes(df)[c('names', 'row.names')]
  class(df) <- 'data.frame'
  df
}

has_parts_mieco_distance_decay <- function (x, part) {
  if (part == 'comparisons') return (is.data.frame(attr(x, 'comparisons', exact = TRUE)))
  if (part == 'pairs') return (is.list(attr(x, 'pairs', exact = TRUE)))
  TRUE
}


#' Plot of Distance Decay
#'
#' `plot()` of a [distance_decay()] result draws [plot_scatter()]: each pair
#' of samples as a point, its similarity against its distance, with each
#' fit's line or curve over it, one colour per group. The slopes and their
#' p-values are in the subtitle, and the model and permutations in the
#' caption. More than 50,000 pairs are drawn as a density of grey cells
#' instead of points.
#'
#' @section Arguments:
#' Given to `plot()` or to [plot_scatter()], after `x`:
#'
#' * `col`: The groups' colours (one colour without groups). Default: the
#'   palette's.
#' * `points`: `TRUE` to draw the pairs, `FALSE` for the curves alone.
#'   Default: `TRUE`.
#' * `legend`: Where the groups' legend goes, `'right'` or `'bottom'`, or
#'   `FALSE` for none. Default: `'right'`.
#' * `...`: Passed on to [graphics::plot()]: `main`, `xlab`, `ylab`,
#'   `xlim`, `ylim`, `cex`, `pch`, and so on.
#'
#' @return `x`, invisibly.
#'
#' @seealso [distance_decay()], [mieco_plots]
#'
#' @name distance_decay_plots
#' @examples
#'     set.seed(1)
#'     xy <- matrix(runif(60, 0, 10), 30, 2)
#'     counts <- matrix(rpois(30 * 10, 5), 30, 10)
#'     counts[, 1:3] <- counts[, 1:3] + round(2 * xy[, 1])
#'
#'     res <- distance_decay(bray(counts), xy, model = 'exponential', permutations = 99)
#'     plot(res)
#'     plot_scatter(res, points = FALSE, main = 'Distance decay')
NULL


# Draws a distance_decay() result: plot_scatter() (?distance_decay_plots).
plot_mieco_distance_decay <- function (x, col = NULL, points = TRUE, legend = 'right', ...) drawn_by_core()
