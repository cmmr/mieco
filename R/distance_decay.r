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
  mieco_begin('distance_decay')
  if (split_given(split, split_adjust)) return (split_run(environment()))

  validate_seed()
  validate_cpus()

  model    <- decay_choice(model, c('linear', 'exponential', 'power'), 'model')
  fit      <- decay_choice(fit, c('ols', 'glm'), 'fit')
  p_adjust <- decay_choice(p_adjust, stats::p.adjust.methods, 'p_adjust')

  for (arg in c('log_space', 'similarity', 'compare')) {
    v <- get(arg)
    if (!isTRUE(v) && !isFALSE(v))
      stop_input('`', arg, '` must be TRUE or FALSE.', arg = arg)
  }

  if (!is.numeric(n_draws) || length(n_draws) != 1 || !is.finite(n_draws) ||
      n_draws < 2 || n_draws %% 1 != 0 || n_draws > 1e7)
    stop_input('`n_draws` must be a whole number from 2 to 1e7.', arg = 'n_draws')
  n_draws <- as.integer(n_draws)

  if (model == 'linear' && fit == 'glm')
    stop_input(
      "`fit = 'glm'` is for the exponential and power models; the linear ",
      'model is fitted by least squares.', arg = 'fit' )
  if (model != 'linear' && log_space)
    stop_input(
      '`log_space = TRUE` is for the linear model. The power model already ',
      "takes the logarithm of distance, and is the exponential model's on log ",
      'distances.', arg = 'log_space' )
  if (model != 'linear' && !similarity)
    stop_input(
      'The exponential and power models describe the decay of similarity: ',
      'use `similarity = TRUE` (the fit of 1 - d is also betapart\'s fit of ',
      'dissimilarities).', arg = 'similarity' )

  if (missing(space) || is.null(space))
    stop_input(
      '`space` is required: distances, coordinates, one value per sample, or ',
      'column names of `data`.', arg = 'space' )


  #--------------------------------------------------------
  # The pairs: dm's (x) and space's (y) packed distances,
  # in dm's sample order, with the samples' strata codes.
  #--------------------------------------------------------
  na_rule(environment(), 'dm', c('space', 'groups', 'strata'))

  inp <- tryCatch(
    mantel_inputs(dm, space, data, NULL, strata, coords = TRUE),
    error = function (e) {
      msg <- gsub('`y`', '`space`', conditionMessage(e), fixed = TRUE)
      msg <- sub(' A Mantel test correlates distances;.*$', '', msg)
      restate_error(e, msg, arg = if (identical(e$arg, 'y')) 'space' else e$arg)
    })

  n      <- inp$n
  d      <- inp$x
  sp     <- inp$y
  strata <- inp$strata
  labels <- inp$labels
  units  <- decay_units(space)

  if (similarity && any(d > 1))
    stop_input(
      '`dm` has dissimilarities above 1 (the largest is ', format(max(d), digits = 4),
      '), so 1 - d is not a similarity. Give `similarity = FALSE`, or a ',
      'dissimilarity of at most 1, such as Bray-Curtis or Jaccard.', arg = 'similarity' )

  resp <- if (similarity) 1 - d else d


  #--------------------------------------------------------
  # The groups, each fitted from its own pairs.
  #--------------------------------------------------------
  grp <- decay_groups(groups, data, n, labels)
  lev <- levels(grp)
  K   <- length(lev)
  if (is.null(groups)) lev <- NA_character_

  pm <- perm_matrix(permutations, n)
  if (!is.null(pm$perms) && !is.null(strata))
    stop_input('Give `strata` or a `permutations` matrix, not both.')
  if (!is.null(pm$perms) && !is.null(groups))
    stop_input(
      'A `permutations` matrix permutes every sample, so it cannot be used ',
      'with `groups`, whose samples are permuted within each group.', arg = 'permutations' )

  fit_code <- if (fit == 'glm') 1L else 0L
  fits     <- vector('list', K)
  pairs    <- vector('list', K)

  for (k in seq_len(K)) {

    idx <- which(as.integer(grp) == k)
    m   <- length(idx)
    pos <- decay_pair_pos(idx, n)

    # The transformed distances (xt) and responses (yt) of
    # the model's fit.
    xt <- decay_x(sp[pos], model, log_space, idx, labels, n)
    yt <- decay_y(resp[pos], model, fit, idx, labels)

    obs <- .Call(C_decay_fit, xt, yt, fit_code)
    a   <- obs[[1]]
    b   <- obs[[2]]
    r2  <- obs[[3]]

    # The GLM diverges when the best fit is a step: similarities
    # of 0 on one side of a distance, and not on the other.
    if (obs[[4]] == 2) {
      warning(
        decay_where(lev[[k]]), 'the GLM fit did not converge (the best fit is ',
        'a step between pairs of similarity 0 and the others), so there is no slope.',
        call. = FALSE )
      a <- b <- r2 <- NA_real_
    }
    else if (length(pos) >= 2 && is.na(b))
      warning(
        decay_where(lev[[k]]),
        if (all(xt == xt[[1]])) 'every pair is at the same distance, so there is no slope.'
        else 'the mean similarity is 0, so the GLM has no fit.',
        call. = FALSE )


    #--------------------------------------------------------
    # The slope's permutation p-value.
    #--------------------------------------------------------
    p <- NA_real_
    if (m >= 3 && !is.na(b) && pm$n_perm > 0 && length(unique(yt)) > 1) {
      st <- if (is.null(strata)) NULL else strata_codes(strata[idx])
      if (fit == 'ols') {
        r_all <- mantel_cor(yt, list(xt), 'pearson', pm, st, seed, cpus)[1, ]
        p     <- perm_p(r_all[[1]], r_all[-1], 'two.sided')
      }
      else {
        b_all <- .Call(
          C_decay_refit, xt, yt, pm$perms, st,
          as.integer(c(m, fit_code, 0L, pm$n_perm, seed, cpus)) )
        p <- perm_p(b_all[[1]], b_all[-1], 'two.sided', tol = sqrt(.Machine$double.eps) * abs(b_all[[1]]))
      }
    }

    fits[[k]] <- list(
      idx = idx, xt = xt, yt = yt, m = m, n_pairs = length(pos),
      a = a, b = b, r2 = r2, p = p )

    pairs[[k]] <- list(pos = pos, group = rep.int(k, length(pos)))
  }


  #--------------------------------------------------------
  # Comparisons of the groups' slopes: Z_dep over
  # site-block bootstrap draws, paired by draw.
  #--------------------------------------------------------
  se   <- rep(NA_real_, K)
  comp <- NULL
  if (compare && K >= 2) {

    draws <- matrix(NA_real_, n_draws, K)
    for (k in seq_len(K)) {
      f <- fits[[k]]
      if (f$m < 3 || is.na(f$b)) next
      draws[, k] <- .Call(
        C_decay_refit, f$xt, f$yt, NULL, NULL,
        as.integer(c(f$m, fit_code, 1L, n_draws, .Call(C_pair_seed, seed, k), cpus)) )
      ok <- !is.na(draws[, k])
      if (sum(ok) >= 2) se[[k]] <- core_sd(draws[ok, k])
    }

    pr   <- utils::combn(K, 2)
    comp <- data.frame(
      group1     = lev[pr[1, ]],
      group2     = lev[pr[2, ]],
      slope_diff = NA_real_,
      z          = NA_real_,
      p_value    = NA_real_,
      stringsAsFactors = FALSE )
    for (i in seq_len(ncol(pr))) {
      g1 <- pr[1, i]
      g2 <- pr[2, i]
      comp$slope_diff[[i]] <- fits[[g1]]$b - fits[[g2]]$b
      dd <- draws[, g1] - draws[, g2]
      dd <- dd[!is.na(dd)]
      s  <- if (length(dd) >= 2) core_sd(dd) else NA_real_
      if (!is.na(comp$slope_diff[[i]]) && !is.na(s) && s > 0) {
        comp$z[[i]]       <- comp$slope_diff[[i]] / s
        comp$p_value[[i]] <- 2 * core_pnorm(-abs(comp$z[[i]]))
      }
    }
    comp$p_adjusted <- core_p_adjust(comp$p_value, p_adjust)
  }


  #--------------------------------------------------------
  # The result.
  #--------------------------------------------------------
  num <- function (nm) vapply(fits, function (f) as.double(f[[nm]]), numeric(1))
  b   <- num('b')

  out <- data.frame(
    group            = lev,
    n_samples        = vapply(fits, function (f) f$m, integer(1)),
    n_pairs          = vapply(fits, function (f) f$n_pairs, integer(1)),
    intercept        = num('a'),
    slope            = b,
    p_value          = num('p'),
    r_squared        = num('r2'),
    slope_se         = se,
    halving_distance = if (model == 'exponential') ifelse(!is.na(b) & b < 0, -log(2) / b, NA_real_)
                       else rep(NA_real_, K),
    stringsAsFactors = FALSE )

  pos <- unlist(lapply(pairs, `[[`, 'pos'))
  pr  <- decay_pair_samples(pos, n)

  attr(out, 'model')       <- model
  attr(out, 'fit')         <- fit
  attr(out, 'log_space')   <- log_space
  attr(out, 'similarity')  <- similarity
  attr(out, 'units')       <- units
  attr(out, 'n_perm')      <- pm$n_perm
  attr(out, 'permutation') <- if (!is.null(pm$perms)) 'supplied matrix'
                              else if (!is.null(strata)) 'within strata'
                              else 'free'
  attr(out, 'n_draws')     <- if (!is.null(comp)) n_draws
  attr(out, 'p_adjust')    <- if (!is.null(comp)) p_adjust
  attr(out, 'comparisons') <- comp
  attr(out, 'pairs')       <- list(
    item1    = pr$i,
    item2    = pr$j,
    group    = unlist(lapply(pairs, `[[`, 'group')),
    distance = sp[pos],
    value    = resp[pos],
    labels   = labels,
    levels   = if (!is.null(groups)) lev )

  new_mieco(
    out, 'distance_decay', base = 'data.frame',
    title = title_of('Distance decay', inp$from) )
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


# The units of the distances in `space`, when it carries them (geo_dist()'s
# "km" or "m"), else NULL.
decay_units <- function (space) {
  if (!inherits(space, 'dist') && !is.matrix(space)) return (NULL)
  u <- attr(space, 'units', exact = TRUE)
  if (is.character(u) && length(u) == 1L && !is.na(u) && nzchar(u)) u
}

# The x axis's title: "Distance", with the distances' units when the result
# has them ("Distance (km)"), and "log scale" with `log_space`.
decay_xlab <- function (x) {
  u   <- attr(x, 'units', exact = TRUE)
  lgx <- isTRUE(attr(x, 'log_space', exact = TRUE))
  notes <- c(if (is.character(u) && length(u) == 1L) u, if (lgx) 'log scale')
  if (length(notes)) paste0('Distance (', paste(notes, collapse = ', '), ')') else 'Distance'
}


# "In group "a", " (or nothing without groups), to start a warning.
decay_where <- function (g) {
  if (is.na(g)) '' else paste0('In group ', name_list(g), ', ')
}


#------------------------------------------------------------------------------
# Each sample's group, a factor (one level, NA, without `groups`).
#------------------------------------------------------------------------------
decay_groups <- function (groups, data, n, labels) {

  if (is.null(groups)) return (factor(rep.int(1L, n)))

  g <- test_groups(groups, data, n, labels)
  v <- g$data[[g$col]]
  droplevels(sorted_factor(v, exclude = NULL))
}


#------------------------------------------------------------------------------
# The packed positions (1-based, in dist order) of the pairs among samples
# `idx` (increasing) of n.
#------------------------------------------------------------------------------
decay_pair_pos <- function (idx, n) {
  m <- length(idx)
  if (m < 2) return (numeric(0))
  jj <- rep.int(seq_len(m - 1L), (m - 1L):1)
  ii <- jj + sequence((m - 1L):1)
  lo <- as.double(idx[jj])
  hi <- as.double(idx[ii])
  (lo - 1) * n - (lo - 1) * lo / 2 + hi - lo
}


# The samples of packed positions `pos` (1-based) of n samples: pair
# (hi, lo), hi > lo, is in column lo. Returns list(i = lo, j = hi).
decay_pair_samples <- function (pos, n) {
  if (!length(pos)) return (list(i = integer(0), j = integer(0)))
  start <- c(0, cumsum(as.double((n - 1L):1)))  # pairs before column lo
  lo    <- findInterval(pos - 1, start)
  hi    <- pos - start[lo] + lo
  list(i = as.integer(lo), j = as.integer(hi))
}


# The samples of a pair (`at`, among the pairs of samples `idx`): their
# names, or positions; and for messages.
decay_pair_samples_named <- function (at, idx, labels) {
  m  <- length(idx)
  jj <- rep.int(seq_len(m - 1L), (m - 1L):1)
  ii <- jj + sequence((m - 1L):1)
  s  <- idx[c(jj[[at]], ii[[at]])]
  if (is.null(labels)) s else labels[s]
}
decay_pair_names <- function (at, idx, labels) name_list(decay_pair_samples_named(at, idx, labels))


#------------------------------------------------------------------------------
# The model's x: distance, its base-10 log (log_space), or its natural log
# (power).
#------------------------------------------------------------------------------
decay_x <- function (x, model, log_space, idx, labels, n) {

  if (!(model == 'power' || log_space)) return (x)

  zero <- which(x <= 0)
  if (length(zero))
    stop_input(
      '`space` puts samples ', decay_pair_names(zero[[1]], idx, labels),
      ' at distance 0, whose logarithm is -Inf. ',
      if (model == 'power') 'The power model takes the logarithm of distance: use another model'
      else 'Use `log_space = FALSE`',
      ', or merge the samples at the same place.', arg = 'space' )

  if (model == 'power') log(x) else log10(x)
}


#------------------------------------------------------------------------------
# The model's y: the response, or its log (exponential and power models
# fitted by least squares).
#------------------------------------------------------------------------------
decay_y <- function (y, model, fit, idx, labels) {

  if (model == 'linear') return (y)

  if (any(y < 0)) # nocov start: similarities are 1 - d, with d at most 1
    stop_input('Similarities must not be negative.', arg = 'dm')
  # nocov end

  if (fit == 'glm') return (y)

  # A fit's setting, as the input-error convention has it: attached to
  # `fit`, the setting to change, with the pair's samples.
  zero <- which(y == 0)
  if (length(zero))
    stop_input(
      'The least-squares fit (`fit = "ols"`) of the ', model, ' model takes ',
      'the logarithm of similarity, and samples ',
      decay_pair_names(zero[[1]], idx, labels), ' have similarity 0',
      if (length(zero) > 1) sprintf(' (as do %d other pairs)', length(zero) - 1L),
      ', whose logarithm is -Inf. Fit the similarities themselves with ',
      '`fit = "glm"`, or use `model = "linear"`.',
      arg = 'fit', samples = decay_pair_samples_named(zero[[1]], idx, labels) )

  log(y)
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


# The subtitle: each fit's statistics `stat`, after its group's name (`groups`
# NULL: one fit). Where they don't fit one line, and in a panel of a split
# result's figure, a line for each of up to four groups, whose names are cut
# short to keep it one. (`args`: the user's, for the size of the text.)
decay_sub <- function (groups, stat, args) {
  if (is.null(groups)) return (stat)
  ts    <- plot_text_par(args, 'sub')
  panel <- panel_is_one()
  # (The panels' shared margin, or before it is known, a wide one.)
  width <- plot_title_w(if (panel) (PANEL$now$mai %||% c(1, 1))[[2]] else graphics::par('mai')[[2]])
  all   <- paste(paste0(groups, ': ', stat), collapse = '; ')
  if (length(groups) > 4L || (!panel && plot_text_w(all, ts$cex, ts$font) <= width)) return (all)
  # (The figure's caption says that they are slopes.)
  if (panel) stat <- sub('^slope ', '', stat)
  names <- plot_ellipsize(groups, width - plot_text_w(paste0(': ', stat), ts$cex, ts$font), ts$cex, ts$font)
  paste(paste0(names, ': ', stat), collapse = '\n')
}


# Draws a distance_decay() result: plot_scatter() (?distance_decay_plots).
plot_mieco_distance_decay <- function (x, col = NULL, points = TRUE, legend = 'right', ...) {

  if (!isTRUE(points) && !isFALSE(points))
    stop_input('`points` must be TRUE or FALSE.', arg = 'points')
  legend <- plot_legend_pos(legend)

  pr <- attr(x, 'pairs', exact = TRUE)
  if (!is.list(pr) || !all(c('slope', 'intercept') %in% names(x)))
    stop_input('`x` must be a distance_decay() result.', arg = 'x')

  mdl <- attr(x, 'model', exact = TRUE)
  sim <- isTRUE(attr(x, 'similarity', exact = TRUE))
  lgx <- isTRUE(attr(x, 'log_space', exact = TRUE))
  K   <- nrow(x)
  grouped <- !is.null(pr$levels)

  # The groups' colours: in panels, one for each group of any panel.
  keys <- if (grouped) panel_keys(x$group) else 'all'
  if (is.null(col)) col <- if (grouped) plot_palette(length(keys)) else 'black'
  kcol <- rep_len(col, length(keys))
  col  <- if (grouped) kcol[match(x$group, keys)] else kcol

  xv <- pr$distance
  yv <- pr$value
  ok <- is.finite(xv) & is.finite(yv) & (!lgx | xv > 0)
  if (!any(ok))
    stop_input('`x` has no pairs to plot.', arg = 'x')

  args  <- list(...)
  many  <- sum(ok) > 50000
  pcol  <- if (grouped) grDevices::adjustcolor(col, alpha.f = 0.35)[pr$group[ok]]
           else grDevices::adjustcolor(col[[1]], alpha.f = 0.35)

  # The subtitle: each fit's slope and p-value.
  fmt  <- function (v) formatC(v, digits = 3, format = 'g')
  stat <- vapply(seq_len(K), function (k) {
    p <- (x$p_adjusted %||% x$p_value)[[k]]  # (of a split, adjusted over the levels)
    if (!is.na(p)) panel_shows_p()
    s <- if (is.na(x$slope[[k]])) 'slope NA'
         else paste0('slope ', fmt(x$slope[[k]]),
                     if (!is.na(p)) paste0(', p = ', format.pval(p, digits = 2)))
    s
  }, character(1))

  n_perm <- attr(x, 'n_perm', exact = TRUE)
  cap <- paste0(
    decay_model_line(x),
    if (isTRUE(n_perm > 0)) sprintf('; p-values from %d permutations', n_perm),
    if (!panel_is_one()) sprintf('; %s pairs of samples', format(sum(ok), big.mark = ',')),
    if (many) ', drawn as their density',
    if (panel_is_one() && grouped && K <= 4L) "; over each panel: each group's slope" )

  plot_do(
    graphics::plot.default, plot_drop(args, 'col'),
    list(
      x    = xv[ok],
      y    = yv[ok],
      type = if (points && !many) 'p' else 'n',
      pch  = 16,
      col  = pcol,
      log  = if (lgx) 'x' else '',
      xlab = decay_xlab(x),
      ylab = if (sim) 'Similarity (1 - d)' else 'Dissimilarity',
      main = plot_title(x, 'Distance decay'),
      sub  = if (K > 4L && panel_is_one()) sprintf('%d of %d slopes with p <= 0.05', sum((x$p_adjusted %||% x$p_value) <= 0.05, na.rm = TRUE), K)
             else decay_sub(if (grouped) x$group, stat, args),
      caption = cap ),
    legend = if (grouped) plot_legend_spec(legend, keys, col = kcol, lty = 1, lwd = 2) )

  if (points && many) decay_density(xv[ok], yv[ok], lgx)

  # The fitted curves, over each group's range of distances.
  for (k in seq_len(K)) {
    if (is.na(x$slope[[k]])) next
    r <- range(xv[ok & pr$group == k])
    u <- if (lgx) 10 ^ seq(log10(r[[1]]), log10(r[[2]]), length.out = 200)
         else seq(r[[1]], r[[2]], length.out = 200)
    a <- x$intercept[[k]]
    b <- x$slope[[k]]
    v <- switch(mdl,
      linear      = a + b * (if (lgx) log10(u) else u),
      exponential = exp(a + b * u),
      power       = exp(a) * u ^ b )
    graphics::lines(u, v, col = col[[k]], lwd = 2)
  }

  invisible(x)
}


# More than 50,000 pairs: a grid of grey cells, darker where there are
# more pairs (on a log scale).
decay_density <- function (x, y, lgx) {
  xs <- if (lgx) log10(x) else x
  nb <- 100L
  bx <- seq(min(xs), max(xs), length.out = nb + 1L)
  by <- seq(min(y), max(y), length.out = nb + 1L)
  if (bx[[1]] == bx[[nb + 1L]]) bx <- seq(bx[[1]] - 0.5, bx[[1]] + 0.5, length.out = nb + 1L)
  if (by[[1]] == by[[nb + 1L]]) by <- seq(by[[1]] - 0.5, by[[1]] + 0.5, length.out = nb + 1L)
  ix  <- findInterval(xs, bx, rightmost.closed = TRUE, all.inside = TRUE)
  iy  <- findInterval(y,  by, rightmost.closed = TRUE, all.inside = TRUE)
  cnt <- tabulate((iy - 1L) * nb + ix, nb * nb)
  hit <- which(cnt > 0)
  lv  <- log1p(cnt[hit]) / log1p(max(cnt))
  gx  <- (hit - 1L) %% nb + 1L
  gy  <- (hit - 1L) %/% nb + 1L
  x0  <- bx[gx]
  x1  <- bx[gx + 1L]
  if (lgx) { x0 <- 10 ^ x0; x1 <- 10 ^ x1 }
  graphics::rect(
    x0, by[gy], x1, by[gy + 1L],
    col = grDevices::grey(0.85 - 0.75 * lv), border = NA )
}
