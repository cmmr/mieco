# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# Written from the papers (Baker & King 2010, 2013; King & Baker 2010;
# Dufrene & Legendre 1997) and from the documentation and outputs of
# TITAN2 (GPL-2; no code from it). See plans/titan.md.



#' Threshold Indicator Taxa Analysis (TITAN)
#'
#' Finds where along an environmental gradient each feature (taxon)
#' changes, and where many change together: Baker & King's (2010)
#' Threshold Indicator Taxa ANalysis. Every split of the samples, sorted
#' along the gradient, into a left and a right group is a candidate change
#' point; each feature's indicator value (IndVal) for the two groups is
#' standardized by permutation into a z score; a feature's change point is
#' the split of its largest z, and sums of z over the features that
#' decrease (z-) and increase (z+) along the gradient locate community
#' change points. Bootstrap resamples, each analysed in full, give each
#' feature's purity, reliability and change-point quantiles. Gives the
#' results of `TITAN2::titan()`, in parallel C on sparse tables.
#'
#' @inheritParams documentation
#'
#' @param counts  A feature table, such as taxa abundances: a numeric matrix
#'        (samples in rows, or in columns with `margin = 2`), a sparse
#'        matrix from \pkg{Matrix} or \pkg{slam}, or a `phyloseq`, `rbiom`,
#'        `SummarizedExperiment` or `moxi` object. Sparse tables are never made
#'        dense. Values must be non-negative, and are used as given: see
#'        **Normalization**.
#'
#' @param gradient  Each sample's value of the environmental gradient (a
#'        number): a numeric vector with one value per sample, matched to
#'        the samples in `counts` by name when both are named, else in the
#'        same order. Or, when `data` is given, the name of one of its
#'        numeric columns.
#'
#' @param data  Sample metadata: a data frame with one row per sample,
#'        holding the column named in `gradient`. Rows are matched to the
#'        samples in `counts` by row name, and rows for other samples are
#'        ignored; without row names, they must be in the same order as the
#'        samples. Default: `NULL`.
#'        Samples with a missing value (`NA`) in `gradient` are left out,
#'        with a warning: see [mieco_missing].
#'
#' @param min_split  The fewest samples on either side of a split. There
#'        must be at least `2 * min_split` samples. Baker & King advise at
#'        least 3. Default: `5` (TITAN2's `minSplt`).
#'
#' @param permutations  The number of permutations for each feature's z
#'        scores and p-values, at least 2. Default: `250` (TITAN2's
#'        `numPerm`; its authors suggest 500 or 1000 for final analyses).
#'        Alternatively, with `permute = 'gradient'`, a matrix with one
#'        permutation of `1:n` per row, to use instead of random ones for
#'        the observed data: sample `i` then takes the abundances of sample
#'        `permutations[k, i]`. The bootstrap resamples always draw their
#'        own.
#'
#' @param permute  How the samples are permuted: `'split'` (the default,
#'        as TITAN2): for each split apart, the samples are put at random
#'        into two groups of the split's sizes; `'gradient'`: the samples
#'        are permuted along the gradient, and every split is read off the
#'        same permutation, which is much faster (by about the number of
#'        splits, for features present in most samples). See
#'        **Permutations**.
#'
#' @param n_bootstraps  The number of bootstrap resamples: `0` for none
#'        (TITAN2's `boot = FALSE`), which leaves the bootstrap columns
#'        `NA`. Default: `500` (TITAN2's `nBoot`).
#'
#' @param change_point  How a feature's change point is chosen: `'z'`, the
#'        split of its largest z score (the default, TITAN2's `imax =
#'        FALSE`), or `'indval'`, the split of its largest IndVal (`imax =
#'        TRUE`). See **Change points**.
#'
#' @param index  The indicator value: `'indval_g'` (the default), with
#'        each group's mean abundance, as Dufrêne & Legendre (1997) and
#'        TITAN2's default; or `'indval'`, with each group's total
#'        abundance (TITAN2's `ivTot = TRUE`). The same two indices as
#'        [indicator_species()]'s. `'IndVal.g'` and `'IndVal'` are accepted
#'        too.
#'
#' @param alpha  The p-value a bootstrap resample's change point must
#'        reach to count towards `reliability`. Default: `0.05` (fixed in
#'        TITAN2).
#'
#' @param min_purity,min_reliability  The smallest purity and reliability
#'        of an indicator feature (inclusive), between 0 and 1. Defaults:
#'        `0.95` (TITAN2's `pur.cut`, `rel.cut`).
#'
#' @param seed  An integer seed for the random permutations, bootstrap
#'        resamples and the order of tied gradient values. The same seed
#'        gives the same results, with any `cpus`. Default: `0`.
#'
#' @return A data frame with one row per feature, in the order of `counts`,
#'   a mieco result (see [mieco]) of kind `c("titan", "features")` (see
#'   [mieco_kinds]; its plots are described in [titan_plots]), with
#'   columns:
#'
#'   * `feature`: The feature's name (its column number, as text, when
#'     `counts` has no feature names).
#'   * `n_present`: The number of samples with the feature (TITAN2's
#'     `freq`). Features in fewer than 3 samples are left out of the
#'     analysis, and their other columns are `NA`.
#'   * `group`: `"z-"` for a feature more abundant on the low side of its
#'     change point (a decreaser), `"z+"` for one more abundant on the high
#'     side (an increaser); `NA` when its two IndVals are equal (TITAN2's
#'     `maxgrp` 0).
#'   * `change_point`: The gradient value of its change point: the midpoint
#'     between the last sample below the split and the first above it.
#'   * `indval`: Its IndVal there, from 0 to 100.
#'   * `p_value`: The permutation p-value of that IndVal (see
#'     **p-values**).
#'   * `z`: Its z score there.
#'   * `q05`, `q10`, `q50`, `q90`, `q95`: Quantiles of its change point
#'     over the bootstrap resamples.
#'   * `purity`: The share of resamples whose `group` agrees with
#'     `group`.
#'   * `reliability`: The share of resamples whose `p_value` is at most
#'     `alpha`.
#'   * `z_median`: The median of the resamples' `z`.
#'   * `indicator`: Whether the feature is a pure and reliable indicator:
#'     `purity >= min_purity` and `reliability >= min_reliability`, with a
#'     `group` (TITAN2's `filter`).
#'
#'   The bootstrap columns are `NA` with `n_bootstraps = 0`, and for the
#'   features left out.
#'
#'   Attributes: `method` (`"titan"`), `change_point`, `index`,
#'   `min_split`, `n_perm`, `n_bootstraps`, `alpha`, `min_purity`,
#'   `min_reliability`; `community`, the community change points (TITAN2's
#'   `sumz.cp`): a data frame with rows `sumz-`, `sumz+` (the largest
#'   sum(z-) and sum(z+)), `fsumz-`, `fsumz+` (the same, filtered to the
#'   indicator features), and columns `change_point` and the bootstrap
#'   quantiles `q05` to `q95`; `sumz`, the sums along the gradient: a
#'   data frame with a row per split and columns `split` (its gradient
#'   value), `sumz_minus`, `sumz_plus`, `fsumz_minus`, `fsumz_plus`; the
#'   profiles behind them, features \eqn{\times} splits matrices `indval`,
#'   `z`, `p_values` and `groups` (0, 1 for z-, 2 for z+), with `splits`
#'   (each split's gradient value); `boot_change_points` (features
#'   \eqn{\times} resamples) and `boot_sumz` (resamples \eqn{\times} 4:
#'   the change points of sum(z-), sum(z+), and the filtered ones), for
#'   the plots; and `gradient`, the gradient's values in increasing order.
#'
#' @details
#'
#' **Splits and indicator values**
#'
#' The \eqn{n} samples are sorted along the gradient, and split after the
#' \eqn{g}-th for \eqn{g} = `min_split`, ..., \eqn{n -} `min_split`: \eqn{n
#' - 2} `min_split` \eqn{+ 1} splits. For a feature whose values sum to
#' \eqn{S_1} over the \eqn{n_1 = g} samples below a split and \eqn{S_2} over
#' the \eqn{n_2} above, present in \eqn{P_1} and \eqn{P_2} of them, the
#' indicator value of the low side is
#' \deqn{IV_1 = 100 \frac{S_1 / n_1}{S_1 / n_1 + S_2 / n_2} \frac{P_1}{n_1}}
#' (specificity, from the groups' mean abundances, times fidelity; with
#' `index = 'indval'`, \eqn{S_1 / (S_1 + S_2)}), and likewise \eqn{IV_2}.
#' The feature's IndVal at the split is the larger, and its `group` the
#' side it is on.
#'
#' **Tied gradient values** are put in a random order (from `seed`) and
#' split like any others, as TITAN2 does, so a split can fall between
#' samples with the same value; its gradient value is then that value. The
#' results at such splits depend on the order drawn.
#'
#' **z scores**
#'
#' IndVal depends on the sizes of the two groups, so it is standardized:
#' the samples are permuted along the gradient, the IndVal recomputed for
#' every split, and \eqn{z = (IV - \bar{IV}_{perm}) / sd(IV_{perm})}. A
#' large z means the feature's abundance and occurrence change sharply at
#' the split. When every permuted IndVal is the same (sd 0), z is 0.
#'
#' **Permutations**
#'
#' With `permute = 'split'`, as in TITAN2, each split's z score comes from
#' permutations of its own, so the Monte Carlo errors of neighbouring
#' splits are independent; with `'gradient'`, every split's comes from the
#' same permutations, and the errors of neighbouring splits are alike.
#' Each split's z has the same distribution either way, but where z peaks
#' (the change point) varies more with `'split'`, and bootstrap
#' change-point intervals are wider: on simulated data with 100
#' permutations, the 5% to 95% intervals of 12 clear-cut taxa were 15
#' units wide on average with TITAN2, 14 with `'split'` and 10 with
#' `'gradient'`; with 500 permutations they narrow (to about 8 and 7),
#' because both converge to the same values as permutations grow. So
#' `'gradient'` is closer, at a given number of permutations, to what many
#' permutations would give, and is much faster; `'split'` gives TITAN2's
#' results.
#'
#' **Change points**
#'
#' A feature's change point is the split of its largest z (the first, on
#' ties), or with `change_point = 'indval'` of its largest IndVal. Baker &
#' King (2013) discuss the choice: the z maximum is the default, and the
#' IndVal maximum avoids a bias of z towards the gradient's ends that the
#' permutations can introduce. `group`, `indval`, `p_value` and `z` are
#' those at the change point.
#'
#' **Community change points: sum(z)**
#'
#' At each split, the z scores of the features that are decreasers there
#' are summed into sum(z-), negative ones included, and those of the
#' increasers into sum(z+). Their peaks are where many features change
#' together: the community change points (`community`). The filtered sums
#' add, at every split, the z scores of the indicator features of each
#' direction (whatever their group at that split), so that impure or
#' unreliable features don't make peaks; Baker & King recommend checking
#' that both show the same pattern.
#'
#' **Bootstrap: purity and reliability**
#'
#' Each resample draws \eqn{n} samples with replacement (copies of a sample
#' are tied gradient values), and runs the whole analysis, with its own
#' permutations. A feature's **purity** is the share of resamples that give
#' it the same direction (z- or z+), and its **reliability** the share in
#' which its change point has a p-value of at most `alpha`. Features with
#' both at least 0.95 are robust indicators; quantiles of the resamples'
#' change points show how precisely their change points are known, and
#' those of the resamples' sum(z) maxima the community change points'.
#' Baker & King (2013) advise interpreting only bootstrapped results.
#'
#' **p-values**
#'
#' \eqn{p = (1 + \#\{perm \ge obs\}) / (1 + n_{perm})}, with permuted IndVals
#' within a relative \eqn{10^{-12}} of the observed one counting as equal.
#' They are not tests of significance: each feature's change point is the
#' best of many splits, and many features are analysed. TITAN2's vignette
#' says so, and uses them only for reliability.
#'
#' **Normalization**
#'
#' Specificity uses abundances and fidelity only presence, as in
#' [indicator_species()]: give relative abundances (`normalize(counts,
#' 'percent')`) unless the samples' totals are comparable. Baker & King
#' used log-transformed densities, and note that transformation is usually
#' unnecessary. Features present in fewer than 3 samples are left out
#' (TITAN2 refuses such tables); a feature present in every sample can
#' still change in abundance, but TITAN suits features that come and go.
#'
#' **Speed and memory**
#'
#' A feature's IndVal at every split takes one pass over the samples
#' (cumulative sums along the gradient). With `permute = 'gradient'`, so
#' does each permutation; with `'split'`, each permutation of each split
#' visits only the samples that have the feature, so it costs splits
#' \eqn{\times} the feature's occurrences. On TITAN2's example (126
#' samples, 164 taxa, 250 permutations, 500 resamples), which TITAN2 runs
#' in about an hour on one core, mieco takes about 5 minutes on one core
#' (2.5 with four) with `'split'`, and 10 seconds on four with
#' `'gradient'`. Resamples run in parallel, each with its own random
#' streams, so results are identical for any `cpus`. Memory is a few
#' features \eqn{\times} splits matrices, and the resamples' z profiles
#' while they fit in 256 MB; beyond that, the resamples are run a second
#' time, for the indicator features only, to sum their z scores.
#'
#' **Differences from TITAN2::titan()**
#'
#' * `permute = 'gradient'` is an addition: TITAN2 always permutes each
#'   split apart (`'split'`).
#' * p-values are \eqn{(1 + \#) / (1 + n_{perm})}, where TITAN2's are
#'   \eqn{(1 + \#) / n_{perm}} (which can exceed 1). With 250 permutations
#'   both put the 0.05 cutoff between 11 and 12 permuted values at least
#'   as large, so reliability is the same. TITAN2 counts permuted values
#'   equal to the observed one, or not, by rounding noise; mieco counts
#'   them all.
#' * Features present in fewer than 3 samples are left out, where TITAN2
#'   stops with an error.
#' * Random numbers come from mieco's own generator (PCG, with `seed`), so
#'   z scores, p-values and the bootstrap results differ from TITAN2's by
#'   sampling error. IndVals, groups and change points by IndVal are the
#'   same, given the same order of tied gradient values.
#' * Results are not rounded (TITAN2 rounds `sppmax`'s IndVal and z to 2
#'   decimals); `sppmax` is the data frame, `sumz.cp` is `community`,
#'   `ivz` and `ivz.f` are `sumz`, `ivzScores` is the four profile
#'   matrices. There is no `memory` argument: memory is never short.
#'
#' @section Same names in other packages:
#'   `TITAN2::titan()`, which `titan()` masks when both packages are
#'   attached.
#'
#' @references
#' `r mieco_refs('baker2010', 'baker2013', 'dufrene1997', 'king2010')`
#'
#' @seealso [indicator_species()], [titan_plots]
#'
#' @export
#' @examples
#'     # Two taxa that decline along a gradient, two that increase, one
#'     # everywhere.
#'     set.seed(1)
#'     env <- sort(runif(40, 0, 100))
#'     x <- cbind(
#'       a = rpois(40, ifelse(env < 40, 8, 1)),
#'       b = rpois(40, ifelse(env < 60, 5, 0)),
#'       c = rpois(40, ifelse(env > 50, 6, 0)),
#'       d = rpois(40, env / 10),
#'       e = rpois(40, 4) + 1 )
#'     res <- titan(x, env, n_bootstraps = 50, cpus = 1)
#'     res
#'     attr(res, 'community')
#'
#'     plot(res)
#'     plot_curve(res)
titan <- function (
    counts, gradient, data = NULL, margin = 1L, min_split = 5L,
    permutations = 250L, permute = c('split', 'gradient'), n_bootstraps = 500L,
    change_point = c('z', 'indval'), index = c('indval_g', 'indval'),
    alpha = 0.05, min_purity = 0.95, min_reliability = 0.95,
    seed = 0L, cpus = n_cpus() ) {
  mieco_begin('titan')

  if (missing(gradient))
    stop_input('`gradient` is required: one value per sample, or a column name of `data`.', arg = 'gradient')
  titan_run(environment())
}



#------------------------------------------------------------------------------
# The checks, the C calls, and the result.
#------------------------------------------------------------------------------
titan_run <- function (env) {

  validate_counts(env)
  validate_margin(env)
  na_rule(env, 'counts', 'gradient')
  validate_seed(env)
  validate_cpus(env)

  counts <- env$counts
  if (is.logical(counts) && is.matrix(counts)) storage.mode(counts) <- 'double'
  margin <- env$margin

  switch(
    EXPR = get_matrix_package(counts),
    'base'   = { dims <- dim(counts);                 dn <- dimnames(counts) },
    'slam'   = { dims <- c(counts$nrow, counts$ncol); dn <- counts$dimnames  },
    'Matrix' = { dims <- counts@Dim;                  dn <- counts@Dimnames  } )
  if (is.null(dn)) dn <- list(NULL, NULL)
  if (margin == 2L) { dims <- rev(dims); dn <- rev(dn) }

  n <- as.integer(dims[[1]])
  D <- as.integer(dims[[2]])
  features <- if (length(dn[[2]])) as.character(dn[[2]]) else as.character(seq_len(D))


  #--------------------------------------------------------
  # The gradient.
  #--------------------------------------------------------
  data <- env$data
  idx  <- NULL
  if (!is.null(data)) {
    if (!is.data.frame(data) && !is.matrix(data))
      stop_input('`data` must be a data.frame.', arg = 'data')
    data <- as.data.frame(data, stringsAsFactors = FALSE)
    rn   <- if (.row_names_info(data) > 0) rownames(data) else NULL
    idx  <- match_rows(dn[[1]], n, rn, nrow(data), ref = '`counts`')
  }
  src  <- if (!is.null(data) && is.character(env$gradient) && length(env$gradient) == 1 &&
              env$gradient %in% names(data)) env$gradient
  grad <- per_sample(env$gradient, 'gradient', data, idx, dn[[1]], n, ref = '`counts`')
  what <- if (is.null(src)) '`gradient`' else paste0('`data` column ', name_list(src))
  if (!is.numeric(grad) || is.factor(grad))
    stop_input(what, ' must be numeric: each sample\'s value of the gradient.', arg = 'gradient')
  if (!all(is.finite(grad)))
    stop_input(what, ' must be finite (no NA, NaN or infinite values).', arg = 'gradient')
  grad <- as.double(unname(grad))


  #--------------------------------------------------------
  # Settings.
  #--------------------------------------------------------
  whole <- function (v, arg, lo) {
    if (!is.numeric(v) || length(v) != 1L || is.na(v) || v %% 1 != 0 || v < lo || v > 1e9)
      stop_input('`', arg, '` must be a whole number of at least ', lo, '.', arg = arg)
    as.integer(v)
  }
  prob <- function (v, arg, open = FALSE) {
    if (!is.numeric(v) || length(v) != 1L || is.na(v) ||
        (if (open) v <= 0 || v >= 1 else v < 0 || v > 1))
      stop_input('`', arg, '` must be a single number ', if (open) 'strictly ', 'between 0 and 1.', arg = arg)
    as.double(v)
  }

  ms <- whole(env$min_split, 'min_split', 1)
  if (n < 2L * ms)
    stop_input(
      'There are ', n, ' samples, too few for `min_split = ', ms, '`: at least ',
      2L * ms, ' are needed (`min_split` on either side of a split).', arg = 'min_split' )

  pm <- perm_matrix(env$permutations, n)
  if (pm$n_perm < 2L)
    stop_input('`permutations` must be at least 2: z scores need a standard deviation.', arg = 'permutations')
  if (pm$n_perm > 1e6)
    stop_input('`permutations` must be at most 1e6.', arg = 'permutations')

  n_boot <- whole(env$n_bootstraps, 'n_bootstraps', 0)
  if (n_boot > 1e6)
    stop_input('`n_bootstraps` must be at most 1e6.', arg = 'n_bootstraps')

  permute      <- titan_choice(env$permute, c('split', 'gradient'), 'permute')
  if (!is.null(pm$perms) && permute == 'split')
    stop_input(
      "A `permutations` matrix permutes the samples along the whole gradient: ",
      "give `permute = 'gradient'` with it.", arg = 'permutations' )
  change_point <- titan_choice(env$change_point, c('z', 'indval'), 'change_point')
  index        <- titan_index(env$index)
  alpha        <- prob(env$alpha, 'alpha', open = TRUE)
  min_purity   <- prob(env$min_purity, 'min_purity')
  min_rel      <- prob(env$min_reliability, 'min_reliability')
  by_z         <- change_point == 'z'


  #--------------------------------------------------------
  # The observed analysis and the bootstraps.
  #--------------------------------------------------------
  res <- .Call(
    C_titan, counts, margin, grad, ms, index == 'indval', by_z, permute == 'split',
    pm$perms, env$seed, pm$n_perm, n_boot, alpha, min_purity, min_rel,
    as.double(getOption('mieco.titan_store', 2^28)), env$cpus )

  K      <- n - 2L * ms + 1L
  x      <- res$x
  g1     <- ms + seq_len(K) - 1L
  splits <- (x[g1] + x[g1 + 1L]) / 2
  use    <- res$npres >= 3L

  best <- res$best
  at   <- cbind(seq_len(D), best)
  grp  <- res$grp[at]

  out <- data.frame(
    feature      = features,
    n_present    = res$npres,
    group        = factor(c('z-', 'z+')[match(grp, 1:2)], levels = c('z-', 'z+')),
    change_point = splits[best],
    indval       = res$iv[at],
    p_value      = res$p[at],
    z            = res$z[at],
    stringsAsFactors = FALSE )

  na   <- rep(NA_real_, D)
  qs   <- matrix(NA_real_, D, 5L)
  pur  <- rel <- zmed <- na
  ind  <- res$ind > 0L     # purity and reliability are judged in C
  if (n_boot > 0L && any(use)) {
    pur[use]  <- rowSums(res$bgrp[use, , drop = FALSE] == grp[use]) / n_boot
    rel[use]  <- rowSums(res$bp[use, , drop = FALSE] <= alpha) / n_boot
    zmed[use] <- apply(res$bz[use, , drop = FALSE], 1L, stats::median)
    qs[use, ] <- t(apply(res$bcp[use, , drop = FALSE], 1L, stats::quantile,
                         probs = TITAN_PROBS, names = FALSE, type = 7))
  }
  out$q05 <- qs[, 1L]; out$q10 <- qs[, 2L]; out$q50 <- qs[, 3L]
  out$q90 <- qs[, 4L]; out$q95 <- qs[, 5L]
  out$purity      <- pur
  out$reliability <- rel
  out$z_median    <- zmed
  out$indicator   <- if (n_boot > 0L) ifelse(use, ind, NA) else rep(NA, D)


  #--------------------------------------------------------
  # sum(z), observed and filtered, and the community change
  # points.
  #--------------------------------------------------------
  zsum <- function (rows, grp_only) {
    z <- res$z[rows, , drop = FALSE]
    if (!is.null(grp_only)) z[!(res$grp[rows, , drop = FALSE] %in% grp_only)] <- 0
    z[is.na(z)] <- 0
    colSums(z)
  }
  s1 <- zsum(use, 1L)
  s2 <- zsum(use, 2L)
  f1 <- ind & grp %in% 1L
  f2 <- ind & grp %in% 2L
  fs1 <- if (any(f1)) zsum(f1, NULL) else rep(NA_real_, K)
  fs2 <- if (any(f2)) zsum(f2, NULL) else rep(NA_real_, K)

  bsum <- res$bsum
  dimnames(bsum) <- list(NULL, c('sumz-', 'sumz+', 'fsumz-', 'fsumz+'))

  peak <- function (s) if (all(is.na(s))) NA_real_ else splits[[which.max(s)]]
  bq   <- function (v) if (n_boot > 0L && !anyNA(v)) stats::quantile(v, TITAN_PROBS, names = FALSE, type = 7)
                       else rep(NA_real_, 5L)
  community <- data.frame(
    change_point = c(peak(s1), peak(s2), peak(fs1), peak(fs2)),
    do.call(rbind, lapply(1:4, function (j) bq(bsum[, j]))),
    row.names = c('sumz-', 'sumz+', 'fsumz-', 'fsumz+') )
  names(community)[-1L] <- TITAN_QNAMES

  sumz <- data.frame(
    split = splits, sumz_minus = s1, sumz_plus = s2,
    fsumz_minus = fs1, fsumz_plus = fs2 )


  #--------------------------------------------------------
  # The result.
  #--------------------------------------------------------
  prof <- function (m) { dimnames(m) <- list(features, NULL); m }

  attr(out, 'method')          <- 'titan'
  attr(out, 'change_point')    <- change_point
  attr(out, 'index')           <- index
  attr(out, 'min_split')       <- ms
  attr(out, 'n_perm')          <- pm$n_perm
  attr(out, 'permute')         <- permute
  attr(out, 'n_bootstraps')    <- n_boot
  attr(out, 'alpha')           <- alpha
  attr(out, 'min_purity')      <- min_purity
  attr(out, 'min_reliability') <- min_rel
  attr(out, 'community')       <- community
  attr(out, 'sumz')            <- sumz
  attr(out, 'splits')          <- splits
  attr(out, 'indval')          <- prof(res$iv)
  attr(out, 'z')               <- prof(res$z)
  attr(out, 'p_values')        <- prof(res$p)
  attr(out, 'groups')          <- prof(res$grp)
  attr(out, 'boot_change_points') <- prof(res$bcp)
  attr(out, 'boot_sumz')       <- bsum
  attr(out, 'gradient')        <- x
  attr(out, 'n_samples')       <- env_n_samples(env)
  new_mieco(out, c('titan', 'features'), base = 'data.frame')
}


TITAN_PROBS  <- c(0.05, 0.10, 0.50, 0.90, 0.95)
TITAN_QNAMES <- c('q05', 'q10', 'q50', 'q90', 'q95')


# One of `choices` from `v` (a choice argument's default is its choices).
titan_choice <- function (v, choices, arg) {
  if (identical(v, choices)) return (choices[[1]])
  if (!is.character(v) || length(v) != 1L || is.na(v) || !v %in% choices)
    stop_input('`', arg, '` must be ', paste0("'", choices, "'", collapse = ' or '), '.', arg = arg)
  v
}


# The index, from mieco's ids or TITAN2's / indicspecies' names.
titan_index <- function (index) {
  if (identical(index, c('indval_g', 'indval'))) return ('indval_g')
  msg <- "`index` must be 'indval_g' or 'indval'."
  if (!is.character(index) || length(index) != 1L || is.na(index))
    stop_input(msg, arg = 'index')
  i <- match(gsub('[^a-z]', '', tolower(index)), c('indvalg', 'indval'))
  if (is.na(i)) stop_input(msg, arg = 'index')
  c('indval_g', 'indval')[[i]]
}


# "TITAN (IndVal.g, z maxima)": the title of prints and plots.
titan_label <- function (x) {
  index <- attr(x, 'index', exact = TRUE)
  cp    <- attr(x, 'change_point', exact = TRUE)
  if (!is.character(index) || !is.character(cp)) return ('TITAN')
  sprintf('TITAN (%s, change points at %s maxima)',
          if (index == 'indval') 'IndVal' else 'IndVal.g',
          if (cp == 'z') 'z' else 'IndVal')
}



print_mieco_titan <- function (x, n = NULL, width = NULL, digits = 3L, ...) {

  cm <- attr(x, 'community', exact = TRUE)
  if (is.null(cm)) return (print_table_result(x, n = n, width = width, digits = digits, ...))

  df <- x
  class(df) <- 'data.frame'
  attributes(df) <- attributes(df)[c('names', 'row.names', 'class')]
  nb <- attr(x, 'n_bootstraps', exact = TRUE)
  ni <- sum(x$indicator %in% TRUE)

  cat(plot_title(x, titan_label(x)), '\n', sep = '')
  cat(sprintf(
    '%d permutations, %d bootstrap resamples%s\n',
    attr(x, 'n_perm', exact = TRUE), nb,
    if (nb > 0) sprintf('; %d pure and reliable indicators (%d z-, %d z+)',
                        ni, sum(x$indicator %in% TRUE & x$group %in% 'z-'),
                        sum(x$indicator %in% TRUE & x$group %in% 'z+')) else '' ))
  cat('Community change points (sum(z) maxima, with bootstrap quantiles):\n')
  print(cm, digits = digits)
  head <- sprintf('A data.frame: %d %s %d', nrow(df), print_sym()$times, length(df))
  cat(print_table_lines(df, head, n = n, width = width, digits = digits), sep = '\n')
  invisible(x)
}



#' Plots of TITAN Results
#'
#' `plot()` of a [titan()] result draws [plot_forest()] by default;
#' [plot_curve()] is also available.
#'
#' * [plot_forest()]: each feature's change point (a point), with the 5%
#'   to 95% quantiles of its bootstrap change points (a line), decreasers
#'   (z-) and increasers (z+) in two colours, each sorted by change point
#'   (TITAN2's `plot_taxa()`). The features drawn are the pure and
#'   reliable indicators when there are bootstrap resamples, else those
#'   with `p_value` at most `alpha`.
#' * [plot_curve()]: sum(z-) and sum(z+) along the gradient (TITAN2's
#'   `plot_sumz()`), with the community change points as dashed lines and,
#'   with bootstrap resamples, their 5% to 95% quantiles as bars at the
#'   top.
#'
#' @section Arguments:
#' Given to `plot()` or to the `plot_*()` function, after `x`:
#'
#' * `filter`: For [plot_curve()]: draw the sums of the indicator features
#'   only (the filtered sums). Default: `FALSE`.
#' * `n_features`: For [plot_forest()]: how many features to show at most,
#'   those with the largest z. Default: `60`.
#' * `col`: The colours of z- and z+. Default: blue and vermilion.
#' * `...`: Passed on to [graphics::plot.default()], such as `main`, `xlab`
#'   or `sub`.
#'
#' @return `x`, invisibly.
#'
#' @seealso [mieco_plots], [plot.mieco()]
#'
#' @name titan_plots
#' @examples
#'     set.seed(1)
#'     env <- sort(runif(40, 0, 100))
#'     x <- cbind(
#'       a = rpois(40, ifelse(env < 40, 8, 1)),
#'       b = rpois(40, ifelse(env < 60, 5, 0)),
#'       c = rpois(40, ifelse(env > 50, 6, 0)),
#'       d = rpois(40, env / 10) )
#'     res <- titan(x, env, n_bootstraps = 50, cpus = 1)
#'     plot(res)
#'     plot_curve(res, xlab = 'Gradient')
NULL



# The plots of titan() results (?titan_plots).
plot_mieco_titan <- function (
    x, type = c('forest', 'curve'), filter = FALSE, n_features = 60, col = NULL, ...) {

  type <- match.arg(type)
  args <- list(...)
  cols <- if (is.null(col)) c('#0072B2', '#D55E00') else rep_len(col, 2L)
  nb   <- attr(x, 'n_bootstraps', exact = TRUE)
  if (is.null(nb)) nb <- 0L
  labs <- c('z- (decreasers)', 'z+ (increasers)')

  if (type == 'curve') {

    if (!isTRUE(filter) && !isFALSE(filter))
      stop_input('`filter` must be TRUE or FALSE.', arg = 'filter')
    sz <- attr(x, 'sumz', exact = TRUE)
    cm <- attr(x, 'community', exact = TRUE)
    if (is.null(sz) || is.null(cm))
      stop_input('This TITAN result has lost its sums of z (subsetting drops them).')
    y1 <- if (filter) sz$fsumz_minus else sz$sumz_minus
    y2 <- if (filter) sz$fsumz_plus  else sz$sumz_plus
    if (filter && all(is.na(c(y1, y2))))
      stop_input('There are no filtered sums: they need bootstrap resamples and indicator features.', arg = 'filter')
    rows <- if (filter) c('fsumz-', 'fsumz+') else c('sumz-', 'sumz+')
    yr   <- range(c(0, y1, y2), na.rm = TRUE)
    top  <- yr[[2]] + 0.12 * diff(yr) + 1e-9
    cap  <- sprintf('Sum of the z scores of the %s features that are z- or z+ at each split%s',
                    if (filter) 'indicator' else 'analysed',
                    if (nb > 0) sprintf('; bars: 5%%-95%% of %d bootstrap maxima', nb) else '')
    sub  <- sprintf('Change points: z- %s, z+ %s',
                    plot_num(cm[rows[[1]], 'change_point']), plot_num(cm[rows[[2]], 'change_point']))

    xr <- range(c(sz$split, unlist(cm[rows, c('q05', 'q95')])), na.rm = TRUE)

    plot_do(
      graphics::plot.default, c(list(sz$split, ifelse(is.na(y1), 0, y1)), args),
      list(
        type = 'n', xlim = xr, ylim = c(min(yr[[1]], 0), top), las = 1,
        main = plot_title(x, 'Community change (TITAN)'), sub = sub, caption = cap, xlab = 'Gradient',
        ylab = if (filter) 'Filtered sum(z)' else 'sum(z)' ),
      frame = TRUE,
      legend = plot_legend_spec('right', labs, col = cols, pch = c(16, 1), lty = 1) )

    if (!all(is.na(y1))) {
      graphics::lines(sz$split, y1, col = cols[[1]])
      graphics::points(sz$split, y1, col = cols[[1]], pch = 16, cex = 0.7)
    }
    if (!all(is.na(y2))) {
      graphics::lines(sz$split, y2, col = cols[[2]])
      graphics::points(sz$split, y2, col = cols[[2]], pch = 1, cex = 0.7)
    }
    for (j in 1:2) {
      cp <- cm[rows[[j]], 'change_point']
      if (is.na(cp)) next
      graphics::abline(v = cp, col = cols[[j]], lty = 2)
      lo <- cm[rows[[j]], 'q05']
      hi <- cm[rows[[j]], 'q95']
      yy <- top - (j - 1) * 0.05 * diff(yr)
      if (!is.na(lo)) graphics::segments(lo, yy, hi, yy, col = cols[[j]], lwd = 3)
      graphics::points(cp, yy, col = cols[[j]], pch = 16)
    }
    return (invisible(x))
  }


  # Forest: the features' change points.
  nmax <- plot_count(n_features, 'n_features')
  if (nmax < 1) stop_input('`n_features` must be at least 1.', arg = 'n_features')
  alpha <- attr(x, 'alpha', exact = TRUE)
  if (is.null(alpha)) alpha <- 0.05
  keep <- if (nb > 0) which(x$indicator %in% TRUE)
          else which(x$p_value <= alpha & !is.na(x$group))
  n_keep <- length(keep)
  keep <- utils::head(keep[order(-x$z[keep])], nmax)
  keep <- keep[order(x$group[keep], x$change_point[keep])]
  kk   <- length(keep)
  y    <- rev(seq_len(kk))   # The first at the top.
  gi   <- as.integer(x$group[keep])

  lo <- if (nb > 0) x$q05[keep] else x$change_point[keep]
  hi <- if (nb > 0) x$q95[keep] else x$change_point[keep]
  xr <- if (kk) range(c(lo, hi, x$change_point[keep]), na.rm = TRUE)
  if (!kk || !all(is.finite(xr))) xr <- range(attr(x, 'gradient', exact = TRUE))

  sub <- sprintf('%d of %d features%s', n_keep, nrow(x),
                 if (nb > 0) ' pure and reliable' else sprintf(' with p <= %s', format(alpha)))
  cap <- if (nb > 0) sprintf('Points: observed change points; lines: 5%%-95%% of %d bootstrap change points', nb)
         else 'Observed change points; no bootstrap resamples'
  if (kk < n_keep) cap <- sprintf('%s; the %d with the largest z shown', cap, kk)

  plot_do(
    graphics::plot.default, c(list(xr, c(0.5, max(kk, 1) + 0.5)), args),
    list(
      type = 'n', xlim = xr, ylim = c(0.5, max(kk, 1) + 0.5),
      main = plot_title(x, 'Change points (TITAN)'), sub = sub, caption = cap,
      xlab = 'Change point', ylab = '' ),
    ycat = if (kk) list(at = y, labels = x$feature[keep], cex = 0.8),
    legend = if (kk) plot_legend_spec('right', labs, col = cols, pch = 16) )

  if (kk) {
    if (nb > 0) graphics::segments(lo, y, hi, y, col = cols[gi], lwd = 2)
    graphics::points(x$change_point[keep], y, pch = 16, col = cols[gi])
  }
  else {
    graphics::text(mean(xr), 1, 'No features found', col = PLOT_MUTED)
  }
  invisible(x)
}
