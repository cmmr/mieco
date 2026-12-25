# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# The random-matrix-theory (RMT) threshold of an association network, as
# the molecular ecological network approach (MENA) chooses it, written from
# Luo et al. (2006, 2007) and Deng et al. (2012). MENAP and iNAP publish no
# code; RMThreshold (GPL) was run for its outputs only, and none of its
# source was read. See plans/network_null_models.md and src/core/assoc_rmt.c.



#' Random-Matrix-Theory Threshold
#'
#' Chooses the cutoff of an association network from the data, as the
#' molecular ecological network approach (MENA; Zhou et al. 2010, Deng et
#' al. 2012) does with random matrix theory (RMT; Luo et al. 2007): the
#' associations are cut at each of a series of cutoffs, and the spacings
#' between the eigenvalues of what is left are compared with the two
#' limits of random matrix theory. While noise dominates, they follow the
#' Gaussian orthogonal ensemble (GOE); once only the network's structure is
#' left, a Poisson distribution. The cutoff is where they first follow the
#' Poisson distribution. `assoc_network(x, threshold = 'rmt')` builds the
#' network at that cutoff.
#'
#' @param x  Associations between features, as [assoc_network()] takes
#'        them: a result of [assoc_pearson()], [assoc_spearman()], [sparcc()]
#'        or another similarity of [feature_assoc()], or a symmetric matrix
#'        of correlations with 1 on the diagonal. MENA uses Pearson
#'        correlations of log-transformed abundances:
#'        `assoc_pearson(counts, norm = 'log')`.
#'
#' @param thresholds  The cutoffs to try, in increasing order: numbers from
#'        0 to 1. Default `seq(0.3, 0.99, by = 0.01)`, MENA's range and
#'        step.
#'
#' @param unfold  How the eigenvalues are unfolded (see **Details**):
#'        `'spline'` (the default), a cubic spline fitted to their
#'        cumulative count, or `'gaussian'`, a Gaussian kernel density.
#'
#' @param alpha  The level of the chi-square tests: the cutoff chosen is
#'        the first, once the spacings' fit to the GOE is rejected at this
#'        level, at which their fit to the Poisson distribution is not.
#'        Default `0.01`, MENA's (Deng et al. 2012; Luo et al. 2007 used
#'        0.001).
#'
#' @param cpus  How many threads to use (one cutoff each). Results are the
#'        same for any number.
#'
#' @return A data frame, a mieco result of kind `assoc_rmt` (see [mieco]),
#'   one row per cutoff (in increasing order), with `threshold`, `n_nodes`
#'   (the features with at least one association at or above it),
#'   `n_edges` (the pairs at or above it), `n_outliers` (the eigenvalues
#'   left out as outliers, see **Details**), the chi-square statistics and
#'   p-values of the spacings' fit to the Poisson distribution
#'   (`chisq_poisson`, `p_poisson`) and to the GOE (`chisq_goe`, `p_goe`),
#'   and their degrees of freedom `df`. The tests (and `n_outliers`) are
#'   `NA` at a cutoff that leaves fewer than 11 features, or 11 eigenvalues
#'   once the outliers are left out (10 spacings).
#'
#'   Attributes: `threshold` (the cutoff chosen: the first at or above
#'   `threshold_goe` at which `p_poisson >= alpha`, Luo et al.'s
#'   \eqn{r_h}; `NA`, with a warning, when there is none), `threshold_goe`
#'   (the first cutoff at which `p_goe < alpha`: where the spacings start
#'   to depart from the GOE, Luo et al.'s \eqn{r_l}; the two bound the
#'   transition), `alpha`, `unfold`, `method` (`"rmt"`), and
#'   `spacings` (the unfolded spacings at the chosen cutoff, or with none
#'   at the cutoff with the largest `p_poisson`) with `spacings_threshold`
#'   (that cutoff). Its title is "RMT Threshold of" the title of `x`.
#'
#'   `plot()` draws the p-values against the cutoff ([plot_curve()]), or
#'   the spacings at the chosen cutoff with the two limits
#'   ([plot_histogram()]); see [assoc_rmt_plots].
#'
#' @details
#' **The matrix.** As in MENA (Deng et al. 2012), the similarity of two
#' features is the absolute value \eqn{|r_{ij}|} of their association. At
#' cutoff \eqn{t}, the similarities below \eqn{t} are set to 0, and the
#' features left without any (other than their own 1 on the diagonal) are
#' dropped: each would only add an eigenvalue of exactly 1. Missing
#' associations count as 0. The eigenvalues of the \eqn{k \times k} matrix
#' that is left are computed densely.
#'
#' **Outliers.** A matrix of similarities has a few large eigenvalues
#' apart from the rest (one for the matrix's mean, one for each large
#' module), which random matrix theory does not describe and which would
#' distort the unfolding. Eigenvalues beyond Tukey's fences (more than 1.5
#' interquartile ranges below the first quartile or above the third, the
#' quartiles of [stats::quantile()]'s type 7) are left out, as
#' RMThreshold's `discard.outliers` leaves out the same ones; the bulk of
#' the spectrum is tested.
#'
#' **Unfolding.** Random matrix theory describes the spacings of
#' eigenvalues whose average density is constant, so the eigenvalues
#' \eqn{\lambda_1 \le \dots \le \lambda_k} left are first mapped through a
#' smooth estimate \eqn{N_{av}} of their cumulative count, \eqn{e_i =
#' N_{av}(\lambda_i)} (Deng et al. 2012, step f):
#'
#' * `'spline'`: a cubic spline through \eqn{(\lambda_{(j)}, j)} at
#'   \eqn{m = \max(4, \lceil k / 20 \rceil + 1)} ranks \eqn{j} evenly spread
#'   from 1 to \eqn{k} (one point every 20 eigenvalues or so), monotone
#'   (Fritsch & Carlson 1980, as [stats::splinefun()]'s `"monoH.FC"`).
#'   Eigenvalues equal at two of those ranks make one point, at their mean
#'   rank.
#' * `'gaussian'`: \eqn{N_{av}(\lambda) = \sum_j \Phi((\lambda -
#'   \lambda_j) / h)}, the cumulative count of a Gaussian kernel density
#'   with bandwidth \eqn{h} = [stats::bw.nrd0()] of the eigenvalues (as
#'   RMThreshold's default unfolding).
#'
#' The spacings \eqn{s_i = e_{i+1} - e_i} are rescaled to a mean of 1.
#'
#' **Tests.** The spacings are compared with the Poisson distribution,
#' \eqn{P(s) = e^{-s}}, and the Wigner surmise of the GOE, \eqn{P(s) =
#' \frac{\pi s}{2} e^{-\pi s^2 / 4}}, by Pearson's chi-square test (Deng et
#' al. 2012, step h): the \eqn{n} spacings fall in \eqn{K} bins
#' that each distribution makes equally likely, with \eqn{K = \max(2,
#' \min(\lceil 2 n^{2/5} \rceil, \lfloor n / 5 \rfloor))} (Moore 1986's
#' number of bins, with at least 5 spacings expected in each), and
#' \eqn{K - 1} degrees of freedom.
#'
#' **The cutoff** is the end of the transition from the GOE to the Poisson
#' distribution (Luo et al. 2007): the first cutoff at which the Poisson
#' fit is not rejected, among those at or above the first at which the GOE
#' fit is. With few features both fits can pass at once (the tests have
#' little power), and a cutoff before the spacings depart from the GOE is
#' not taken. MENA (Deng et al. 2012) tests the Poisson fit only, raising
#' the cutoff from 0.3 in steps of 0.1 until it is not rejected, then
#' searching the last step in steps of 0.01; with data whose spacings
#' start as the GOE's and change once, the two choose the same cutoff. A
#' matrix of noise alone can have such a cutoff too, as sparse random
#' graphs have Poisson spacings: check the `n_nodes` of the cutoff
#' chosen, and the curve of the scan.
#'
#' **Size.** Each cutoff takes \eqn{O(k^3)} time for its \eqn{k} features,
#' and cutoffs are split over `cpus` threads. With few samples, whose
#' correlations are large by chance, most features remain at most cutoffs:
#' with the default 70 cutoffs, 500 features take about 4 seconds on 4
#' threads and 1,000 about 30 (15 samples). With more samples fewer
#' remain and it is faster (1,000 features of 100 samples: 2 seconds).
#'
#' **Differences from MENAP and RMThreshold.** MENAP's unfolding and the
#' binning of its chi-square test are not published; those above are this
#' function's own, tested to give the GOE's and the Poisson distribution's
#' spacings for matrices of either kind. RMThreshold (1.1) cuts the matrix
#' as given (signed), reports distances (log-likelihoods or Kullback-Leibler
#' divergences) to the two distributions rather than tests, and leaves the
#' choice of cutoff to the user. Given the same matrix of absolute values,
#' its eigenvalues are these (scaled to a largest of 1), it leaves out the
#' same outliers, and its Gaussian unfolding gives these spacings to about
#' \eqn{10^{-3}} (it estimates the density on a grid). Luo et al. (2007)
#' cut the signed correlations, which have other eigenvalues than their
#' absolute values.
#'
#' @references
#' `r mieco_refs('luo2006', 'luo2007', 'zhou2010', 'deng2012', 'fritsch1980', 'moore1986')`
#'
#' @seealso [assoc_network()], [assoc_network_random()], [assoc_pearson()].
#'
#' @export
#' @examples
#'     # 60 samples of 60 taxa: four groups of 8 correlated taxa, and noise
#'     set.seed(1)
#'     basis <- matrix(rnorm(60 * 60), 60, 60)
#'     for (g in 0:3) {
#'       cols <- g * 8 + 1:8
#'       basis[, cols] <- basis[, cols] + 1.5 * rnorm(60)
#'     }
#'     counts <- matrix(
#'       rpois(3600, exp(basis + 3)), 60, 60,
#'       dimnames = list(NULL, paste0('OTU', 1:60)) )
#'     r <- assoc_pearson(counts, norm = 'log')
#'
#'     rmt <- assoc_rmt(r)
#'     attr(rmt, 'threshold')
#'     plot(rmt)
#'     plot_histogram(rmt)
#'
#'     net <- assoc_network(r, threshold = 'rmt')
#'     net
#'
assoc_rmt <- function (
    x, thresholds = seq(0.3, 0.99, by = 0.01), unfold = 'spline', alpha = 0.01,
    cpus = n_cpus() ) {
  mieco_begin('assoc_rmt')

  #--------------------------------------------------------
  # Arguments.
  #--------------------------------------------------------
  if (!is.numeric(thresholds) || length(thresholds) < 1L || !all(is.finite(thresholds)) ||
      any(thresholds < 0) || any(thresholds > 1))
    stop_input('`thresholds` must be numbers from 0 to 1.', arg = 'thresholds')
  thresholds <- sort(unique(as.double(thresholds)))

  unfold <- network_choice(unfold, c('spline', 'gaussian'), 'unfold')

  if (!is.numeric(alpha) || length(alpha) != 1L || is.na(alpha) || alpha <= 0 || alpha >= 1)
    stop_input('`alpha` must be a single number above 0 and below 1.', arg = 'alpha')
  alpha <- as.double(alpha)

  validate_cpus()

  a <- network_input(x)
  if (a$n < 11L)
    stop_input(
      '`x` must have at least 11 features: the spacings of fewer ',
      'eigenvalues are too few to test.', arg = 'x' )


  #--------------------------------------------------------
  # Eigenvalues at each cutoff (in C), then the spacings
  # and their tests.
  #--------------------------------------------------------
  v <- abs(as.double(a$values))
  v[is.na(v)] <- 0
  ev <- .Call(C_assoc_rmt, v, as.integer(a$n), thresholds, cpus)

  nt  <- length(thresholds)
  tab <- matrix(NA_real_, nt, 6L, dimnames = list(NULL, c('chisq_poisson', 'p_poisson', 'chisq_goe', 'p_goe', 'df', 'n_outliers')))
  sp  <- vector('list', nt)
  for (i in seq_len(nt)) {
    if (ev[[1]][[i]] < 11L) next
    s <- rmt_spacings(ev[[3]][[i]], unfold)
    if (is.null(s)) next
    sp[[i]] <- as.vector(s)
    po <- rmt_chisq(s, function (u) -log1p(-u))
    go <- rmt_chisq(s, function (u) sqrt(-4 * log1p(-u) / pi))
    tab[i, ] <- c(po[[1]], po[[3]], go[[1]], go[[3]], po[[2]], attr(s, 'n_outliers'))
  }

  out <- data.frame(
    threshold     = thresholds,
    n_nodes       = ev[[1]],
    n_edges       = as.integer(ev[[2]]),
    n_outliers    = as.integer(tab[, 'n_outliers']),
    chisq_poisson = tab[, 'chisq_poisson'],
    p_poisson     = tab[, 'p_poisson'],
    chisq_goe     = tab[, 'chisq_goe'],
    p_goe         = tab[, 'p_goe'],
    df            = as.integer(tab[, 'df']) )


  #--------------------------------------------------------
  # The cutoff: the first at which the Poisson fit isn't
  # rejected; and where the GOE fit first is.
  #--------------------------------------------------------
  goe  <- which(!is.na(out$p_goe) & out$p_goe < alpha)
  ok   <- which(!is.na(out$p_poisson) & out$p_poisson >= alpha)
  ok   <- if (length(goe)) ok[ok >= goe[[1]]] else integer(0)
  pick <- if (length(ok)) ok[[1]] else NA_integer_
  if (is.na(pick)) {
    tested <- which(!is.na(out$p_poisson))
    if (length(tested)) {
      best <- tested[which.max(out$p_poisson[tested])]
      warning(rmt_none(out, alpha), call. = FALSE)
    }
    else {
      best <- NA_integer_
      warning(rmt_untested(out), ': try lower `thresholds`.', call. = FALSE)
    }
  }
  else best <- pick

  out <- new_mieco(out, 'assoc_rmt', base = 'data.frame')
  attr(out, 'threshold')     <- if (is.na(pick)) NA_real_ else thresholds[[pick]]
  attr(out, 'threshold_goe') <- if (length(goe)) thresholds[[goe[[1]]]] else NA_real_
  attr(out, 'alpha')         <- alpha
  attr(out, 'unfold')        <- unfold
  attr(out, 'method')        <- 'rmt'
  attr(out, 'spacings')      <- if (is.na(best)) numeric(0) else sp[[best]]
  attr(out, 'spacings_threshold') <- if (is.na(best)) NA_real_ else thresholds[[best]]

  from <- if (inherits(x, 'dist')) mieco_title(x)
  set_mieco(out, title = title_of('RMT Threshold', from))
}



# The unfolded spacings of eigenvalues `ev`, without the outliers, rescaled
# to a mean of 1 (see ?assoc_rmt), with attribute `n_outliers`; or NULL
# when fewer than 11 eigenvalues are left, or they can't be unfolded (every
# eigenvalue the same).
rmt_spacings <- function (ev, unfold) {

  # Outliers: beyond Tukey's fences, 1.5 interquartile ranges from the
  # quartiles.
  ev  <- sort(as.double(ev))
  q   <- stats::quantile(ev, c(0.25, 0.75), names = FALSE, type = 7)
  iqr <- q[[2]] - q[[1]]
  out <- ev < q[[1]] - 1.5 * iqr | ev > q[[2]] + 1.5 * iqr
  ev  <- ev[!out]
  k   <- length(ev)
  if (k < 11L) return (NULL)

  e <- if (unfold == 'spline') {
    m  <- min(k, max(4L, ceiling(k / 20) + 1L))
    j  <- unique(round(1 + (k - 1) * (seq_len(m) - 1) / (m - 1)))
    kx <- ev[j]
    # Equal eigenvalues at two ranks: one point, at their mean rank.
    g  <- match(kx, unique(kx))
    ky <- as.vector(tapply(j, g, mean))
    kx <- unique(kx)
    if (length(kx) < 2L) return (NULL)
    stats::splinefun(kx, unname(ky), method = 'monoH.FC')(ev)
  }
  else {
    h <- stats::bw.nrd0(ev)
    # The cumulative count of the kernel density, in blocks of rows.
    cum <- numeric(k)
    for (b in split(seq_len(k), ceiling(seq_len(k) / 512))) {
      cum[b] <- rowSums(stats::pnorm(outer(ev[b], ev, '-') / h))
    }
    cum
  }

  d <- diff(e)
  if (!(sum(d) > 0)) return (NULL)
  structure(d / mean(d), n_outliers = sum(out))
}



# Pearson's chi-square test of spacings `s` against a distribution with
# quantile function `q`, on K bins equally likely under it (see ?assoc_rmt).
# Returns c(statistic, df, p-value).
rmt_chisq <- function (s, q) {
  n   <- length(s)
  K   <- max(2L, min(ceiling(2 * n^0.4), floor(n / 5)))
  brk <- c(0, q(seq_len(K - 1L) / K), Inf)
  obs <- tabulate(findInterval(s, brk), K)
  ex  <- n / K
  x   <- sum((obs - ex)^2) / ex
  c(x, K - 1, stats::pchisq(x, K - 1, lower.tail = FALSE))
}



# Why a scan `x` (made at level `alpha`) has no cutoff, when it tested some;
# with the advice to scan lower `thresholds` where it helps (`advice`).
rmt_none <- function (x, alpha, advice = TRUE) {
  goe <- which(!is.na(x$p_goe) & x$p_goe < alpha)
  if (!length(goe))
    return (paste0(
      'At no cutoff did the eigenvalue spacings depart from the GOE (p < ',
      format(alpha), '), so none ends the transition to the Poisson ',
      'distribution', if (advice) ': try lower `thresholds`' , '.' ))
  p    <- x$p_poisson
  p[seq_len(goe[[1]] - 1L)] <- NA
  best <- which.max(p)
  paste0(
    'At no cutoff from ', format(x$threshold[[goe[[1]]]]), ', where the ',
    'eigenvalue spacings depart from the GOE, did they follow the Poisson ',
    'distribution (p >= ', format(alpha), '): the largest p-value was ',
    format(signif(p[[best]], 3)), ', at ', format(x$threshold[[best]]), '.' )
}


# Why a scan `x` tested no cutoff: none left 11 features with an edge.
rmt_untested <- function (x) {
  lo <- which.min(x$threshold)
  paste0(
    'No cutoff left 11 or more features with an association that strong, ',
    'too few to test (the lowest, ', format(x$threshold[[lo]]), ', left ',
    x$n_nodes[[lo]], ')' )
}

# The error of a plot of a scan that tested no cutoff.
rmt_nothing <- function (x) {
  thr <- x$threshold
  stop_input(
    'There is nothing to plot: ',
    if (length(thr)) paste0(rmt_untested(x), '. Scan again with lower `thresholds`, ',
                            'or with more features.')
    else 'the scan has no cutoffs.', arg = 'x' )
}


# The cutoff of assoc_network(threshold = 'rmt'): the scan, and its cutoff,
# or an error when it has none.
network_rmt <- function (x, cpus) {
  scan <- suppressWarnings(assoc_rmt(x, cpus = cpus))
  thr  <- attr(scan, 'threshold', exact = TRUE)
  if (is.na(thr)) {
    msg <- if (all(is.na(scan$p_poisson))) paste0(rmt_untested(scan), '.')
           else rmt_none(scan, attr(scan, 'alpha', exact = TRUE), advice = FALSE)
    stop_input(
      '`threshold = "rmt"` found no cutoff. ', msg, ' Give `threshold` a ',
      'number instead: the smallest association (absolute value, 0 to 1) ',
      'that makes an edge. assoc_rmt() shows the scan, and can scan other ',
      'cutoffs.', arg = 'threshold' )
  }
  list(threshold = thr, scan = scan)
}



# The header of print().
assoc_rmt_label <- function (x) {
  title <- plot_title(x, 'RMT Threshold')
  thr   <- attr(x, 'threshold', exact = TRUE)
  i     <- if (!is.null(thr)) match(thr, x$threshold)
  # Rows taken with `[` may not hold the cutoff.
  if (is.null(thr) || (!is.na(thr) && is.na(i))) return (title)
  c(title, if (is.na(thr))
      sprintf('No cutoff at which the spacings follow the Poisson distribution (alpha = %s)',
              format(attr(x, 'alpha', exact = TRUE)))
    else sprintf(
      'Cutoff |r| >= %s: %d features, %d edges (Poisson p = %s)',
      format(thr), as.integer(x$n_nodes[[i]]), as.integer(x$n_edges[[i]]),
      plot_p(x$p_poisson[[i]]) ))
}



#' Plots of a Random-Matrix-Theory Threshold
#'
#' `plot()` of an [assoc_rmt()] result draws [plot_curve()] by default: the
#' p-values of the two chi-square tests against the cutoff. [plot_histogram()]
#' draws the unfolded eigenvalue spacings at the chosen cutoff, with the
#' two limits of random matrix theory.
#'
#' @section Arguments:
#' Given to `plot()` or to the `plot_*()` function, after `x`:
#'
#' * `...`: passed on to [graphics::plot()] or [graphics::hist()], such as
#'   `main`, `sub`, `caption` or `col`.
#'
#' @details
#' **Curve**: \eqn{-\log_{10}} of the p-values of the spacings' fit to the
#' Poisson distribution and to the GOE, against the cutoff, with a dashed
#' line at `alpha` and a vertical line at the cutoff chosen (and a dotted
#' one where the spacings first depart from the GOE). The p-values are
#' drawn down to \eqn{10^{-16}}. The caption gives the features left at the
#' cutoff chosen.
#'
#' **Histogram**: the density of the unfolded spacings at the cutoff
#' chosen (or, when there is none, at the cutoff with the largest Poisson
#' p-value), in bins of 0.1 (0.2 for fewer than 400 spacings, 0.25 for
#' fewer than 100), with the Poisson density \eqn{e^{-s}} and the
#' Wigner surmise \eqn{\frac{\pi s}{2} e^{-\pi s^2 / 4}}.
#'
#' @return `x`, invisibly.
#'
#' @seealso [assoc_rmt()], [mieco_plots]
#'
#' @name assoc_rmt_plots
#' @examples
#'     set.seed(1)
#'     basis <- matrix(rnorm(60 * 40), 60, 40)
#'     for (g in 0:3) basis[, g * 6 + 1:6] <- basis[, g * 6 + 1:6] + 1.5 * rnorm(60)
#'     counts <- matrix(rpois(2400, exp(basis + 3)), 60, 40,
#'                      dimnames = list(NULL, paste0('OTU', 1:40)))
#'     rmt <- assoc_rmt(assoc_pearson(counts, norm = 'log'))
#'     plot(rmt)
#'     plot_histogram(rmt)
#'
NULL


# Draws an assoc_rmt() result (see ?assoc_rmt_plots).
plot_mieco_assoc_rmt <- function (x, type = c('curve', 'histogram'), ...) {
  type <- test_plot_type(type, c('curve', 'histogram'))
  if (type == 'curve') rmt_plot_curve(x, ...) else rmt_plot_spacings(x, ...)
  invisible(x)
}


rmt_plot_curve <- function (x, ...) {

  args  <- list(...)
  df    <- as.data.frame(unclass(x))
  alpha <- attr(x, 'alpha', exact = TRUE)
  thr   <- attr(x, 'threshold', exact = TRUE)
  goe   <- attr(x, 'threshold_goe', exact = TRUE)
  ok    <- !is.na(df$p_poisson)
  if (!any(ok)) rmt_nothing(x)

  lp   <- function (p) -log10(pmax(p, 1e-16))
  cols <- plot_palette(2L)
  yl   <- c(0, max(lp(c(df$p_poisson[ok], df$p_goe[ok], alpha)), 1))
  i    <- match(thr, df$threshold)

  sub <- if (is.na(thr)) 'No cutoff at which the spacings follow the Poisson distribution'
         else sprintf('Cutoff %s (Poisson p = %s)', format(thr), plot_p(df$p_poisson[[i]]))
  cap <- sprintf(
    'Chi-square tests of the unfolded eigenvalue spacings (%s unfolding); dashed line: alpha = %s%s',
    attr(x, 'unfold', exact = TRUE), format(alpha),
    if (is.na(thr)) '' else sprintf('; %d features, %d edges at the cutoff',
                                    as.integer(df$n_nodes[[i]]), as.integer(df$n_edges[[i]])) )

  plot_do(
    graphics::plot, args,
    list(
      x = range(df$threshold[ok]), y = yl, type = 'n',
      xlab = 'Cutoff (|r|)', ylab = expression(-log[10] ~ p), las = 1,
      main = plot_title(x, 'RMT Threshold'), sub = sub, caption = cap ),
    legend = plot_legend_spec(
      'right', c('Poisson', 'GOE'), col = cols, lty = 1, lwd = 2, pch = 19 ))

  graphics::abline(h = lp(alpha), lty = 2, col = PLOT_MUTED)
  if (!is.na(goe)) graphics::abline(v = goe, lty = 3, col = PLOT_MUTED)
  if (!is.na(thr)) graphics::abline(v = thr, col = PLOT_HIGHLIGHT, lwd = 2)
  graphics::lines(df$threshold[ok], lp(df$p_poisson[ok]), col = cols[[1]], lwd = 2)
  graphics::points(df$threshold[ok], lp(df$p_poisson[ok]), col = cols[[1]], pch = 19, cex = 0.6)
  graphics::lines(df$threshold[ok], lp(df$p_goe[ok]), col = cols[[2]], lwd = 2)
  graphics::points(df$threshold[ok], lp(df$p_goe[ok]), col = cols[[2]], pch = 19, cex = 0.6)
  invisible(NULL)
}


rmt_plot_spacings <- function (x, ...) {

  args <- list(...)
  s    <- attr(x, 'spacings', exact = TRUE)
  at   <- attr(x, 'spacings_threshold', exact = TRUE)
  if (!length(s)) rmt_nothing(x)

  i    <- match(at, x$threshold)
  wd   <- if (length(s) >= 400L) 0.1 else if (length(s) >= 100L) 0.2 else 0.25
  top  <- max(4, ceiling(max(s) / wd) * wd)
  brk  <- plot_arg(args, 'breaks', seq(0, top, by = wd))
  args <- plot_drop(args, 'breaks')
  h    <- graphics::hist(s, breaks = brk, plot = FALSE)
  grid <- seq(0, top, length.out = 201)
  cols <- plot_palette(2L)

  plot_do(
    graphics::hist, c(list(s, breaks = brk), args),
    list(
      freq = FALSE, col = 'grey85', border = 'grey45', las = 1,
      ylim = c(0, max(1, h$density)),
      xlab = 'Unfolded eigenvalue spacing', ylab = 'Density',
      main = plot_title(x, 'RMT Threshold'),
      sub  = sprintf(
        'Cutoff %s: Poisson p = %s, GOE p = %s', format(at),
        plot_p(x$p_poisson[[i]]), plot_p(x$p_goe[[i]]) ),
      caption = sprintf(
        '%d spacings of %d features (%s unfolding)', length(s),
        as.integer(x$n_nodes[[i]]), attr(x, 'unfold', exact = TRUE)) ),
    legend = plot_legend_spec(
      'right', c('Poisson', 'GOE (Wigner)'), col = cols, lty = 1, lwd = 2 ))

  graphics::lines(grid, exp(-grid), col = cols[[1]], lwd = 2)
  graphics::lines(grid, pi * grid / 2 * exp(-pi * grid^2 / 4), col = cols[[2]], lwd = 2)
  invisible(NULL)
}
