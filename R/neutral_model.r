# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# neutral_model(): Sloan et al.'s (2006) neutral community model, fitted by
# least squares as Burns et al. (2016) do, with src/core/neutral_model.c for the
# per-feature sums. The model function (the probability that a feature of
# metacommunity abundance p is detected above 1/N), the definitions of the
# mean abundance and the occurrence frequency, the Wilson band around the
# fit and the above / below rule follow neufit.py (Michael Sieber; notice
# below), restructured for mieco, see plans/neutral_model.md: m is fitted
# by Brent's method over log m and polished by solving for a zero of the
# gradient, without neufit's bound m <= 1; neufit's rarefaction step is
# left to the user (rarefy()). Burns et al.'s code (no licence stated) was
# used only through its outputs (iCAMP::snm(), tyRa's fit_sncm()), never
# read.
#
# neufit's notice:
#
#   neufit: Fit a neutral community model to species abundances, e.g. from
#   an OTU table
#
#   Copyright (C) 2018 Michael Sieber (sieber.ecoevo.de)
#   All rights reserved.
#
#   Redistribution and use in source and binary forms, with or without
#   modification, are permitted provided that the following conditions are
#   met:
#
#   1. Redistributions of source code must retain the above copyright
#      notice, this list of conditions and the following disclaimer.
#   2. Redistributions in binary form must reproduce the above copyright
#      notice, this list of conditions and the following disclaimer in the
#      documentation and/or other materials provided with the distribution.
#
#   THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS
#   IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED
#   TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A
#   PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT OWNER
#   OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL,
#   EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO,
#   PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR
#   PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF
#   LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING
#   NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
#   SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.


#' Sloan's Neutral Community Model
#'
#' Fits Sloan et al.'s (2006) neutral community model to a count table, as
#' Burns et al. (2016) do: each feature's **occurrence frequency** (the
#' share of samples it is detected in) against its **mean relative
#' abundance**, with one free parameter, the immigration probability
#' \eqn{m}. Features detected more often than the fit predicts (above its
#' confidence band) may be favoured by the habitat or disperse well; those
#' detected less often (below it) may be dispersal-limited or selected
#' against.
#'
#' @inheritParams documentation
#'
#' @param counts  A count table (samples \eqn{\times} features) of whole
#'        numbers, or any of the objects listed under **Input Types**,
#'        **rarefied to equal depth** (see [rarefy()]). The depth \eqn{N}
#'        sets the detection limit \eqn{1/N}, so proportions are not
#'        accepted. With unequal depths, \eqn{N} is their mean, with a
#'        warning (as Burns et al.'s code does). Samples with no counts are
#'        left out, with a warning.
#'
#' @param groups  Optional: fit the model separately within each group of
#'        samples (a habitat, a host stage, ...). One value per sample,
#'        matched to the samples by name when both are named, else in the
#'        samples' order; or, with `data`, the name of one of its columns.
#'        Samples whose group is `NA` are left out. Each group needs at
#'        least 2 samples. Default: `NULL`, one fit to every sample.
#'
#' @param data  Optional sample metadata: a data frame with one row per
#'        sample, holding `groups` as a column. Rows are matched to the
#'        samples in `counts` by row name; without row names, they must be in
#'        the same order as the samples. Default: `NULL`.
#'        Samples with a missing value (`NA`) in a variable the call uses are
#'        left out, with a warning: see [mieco_missing].
#'
#' @param pool  Optional count table (samples \eqn{\times} features, the
#'        same `margin` as `counts`) of the **source metacommunity**: each
#'        feature's mean relative abundance \eqn{p} is its share of the
#'        pool's counts instead of the share of the counts in `counts`.
#'        Matched to the features of `counts` by name (or by position when
#'        either has no feature names); every feature present in `counts`
#'        must be in `pool`. Default: `NULL`, the samples themselves.
#'
#' @param conf_level  The confidence level of the interval for \eqn{m} and
#'        of the Wilson band around the fit: a number strictly between 0
#'        and 1. Default: `0.95`, as Burns et al. and neufit.
#'
#' @param split  To fit the model separately within each level of a column of `data`
#'        (each body site, say), on that level's samples alone: its name, or
#'        one value per sample. Without `pool`, the source community is each
#'        level's own. `as.data.frame(x, part = "fit")` compares the levels'
#'        migration rates and fits. The plots have a panel per level, of one
#'        group with `groups` (its `group`). See "Splitting other analyses"
#'        below, and [mieco_split]. `NULL` (the default) for one analysis of
#'        all the samples.
#'
#' @return A data frame, a mieco result (see [mieco]) of kinds
#'   `c("neutral_model", "features")` that [plot_neutral()] and
#'   [plot_binomial()] draw (see [neutral_model_plots]), one row per
#'   feature fitted (with `groups`, per group and feature),
#'   ordered by mean abundance (within each group), with columns:
#'   \describe{
#'     \item{`group`}{The group (a factor; only with `groups`).}
#'     \item{`feature`}{The feature's name (its index if it has none).}
#'     \item{`mean_abundance`}{\eqn{p}, its mean relative abundance in the
#'       metacommunity: its share of all the counts (of the group, or of
#'       `pool`).}
#'     \item{`occurrence`}{The share of the samples it is present in.}
#'     \item{`predicted`}{The neutral model's occurrence at the fitted
#'       \eqn{m}.}
#'     \item{`lower`, `upper`}{The Wilson interval (Wilson 1927) of a
#'       proportion `predicted` among `n_samples` samples, at `conf_level`.}
#'     \item{`partition`}{`"above"` (`occurrence > upper`), `"below"`
#'       (`occurrence < lower`) or `"neutral"`: a factor. A difference
#'       must exceed \eqn{10^{-12}}, so that rounding doesn't decide at the
#'       band's edges (at occurrence 1, the upper end is 1 to within
#'       rounding).}
#'     \item{`predicted_binomial`, `predicted_poisson`}{The occurrence that
#'       random sampling alone predicts: \eqn{1 - (1 - p)^N} (binomial) and
#'       \eqn{1 - e^{-Np}} (Poisson), with no parameter to fit.}
#'   }
#'   Features that are absent from every sample (of the group), or whose
#'   \eqn{p} is 0, can't be fitted and are left out (as Burns et al. do);
#'   their names are in attribute `dropped`.
#'
#'   Attributes, each a number (with `groups`, a named vector, one value per
#'   group):
#'   \describe{
#'     \item{`method`}{`"neutral_model"`.}
#'     \item{`m`, `m_lower`, `m_upper`}{The least-squares immigration
#'       probability and its profile confidence interval at `conf_level`
#'       (0 or `Inf` when the residual sum of squares stays within the
#'       cutoff on that side).}
#'     \item{`m_se`}{The standard error of `m` by the delta method, as
#'       neufit (lmfit) reports it.}
#'     \item{`nm`}{\eqn{Nm}, the number of immigrants per generation.}
#'     \item{`n_individuals`}{\eqn{N}, the reads per sample (their mean).}
#'     \item{`detection`}{The detection limit \eqn{1/N}.}
#'     \item{`n_samples`}{The number of samples fitted.}
#'     \item{`r_squared`, `rmse`, `aic`, `bic`}{The fit's \eqn{R^2}
#'       (\eqn{1 - SS_{res} / SS_{tot}}; it can be negative, and is `NA`
#'       when every feature has the same occurrence), the root mean squared
#'       error \eqn{\sqrt{SS_{res} / (K - 1)}} for \eqn{K} features, and
#'       the AIC and BIC of a Gaussian likelihood of the residuals (2
#'       parameters: \eqn{m} and the variance).}
#'     \item{`r_squared_binomial`, `rmse_binomial`, `aic_binomial`,
#'       `bic_binomial`, and the same with `_poisson`}{The same for the
#'       binomial and Poisson models, whose likelihoods have a fitted mean
#'       and variance (2 parameters), as Burns et al.'s. A lower AIC than
#'       the neutral model's means random sampling alone fits better.}
#'     \item{`conf_level`}{As given.}
#'     \item{`dropped`}{The features left out (with `groups`, a list by
#'       group).}
#'   }
#'
#' @details
#' **The model.** In a local community of \eqn{N} individuals that loses
#' one individual at random each step and replaces it, with probability
#' \eqn{m}, by an immigrant from a metacommunity where the feature has
#' relative abundance \eqn{p} (and otherwise by local reproduction), the
#' feature's local relative abundance \eqn{x} is, at equilibrium,
#' Beta-distributed with parameters \eqn{Nmp} and \eqn{Nm(1 - p)} (Sloan
#' et al. 2006). A feature is detected when \eqn{x > 1/N}, so its expected
#' occurrence is
#' \deqn{F(p) = 1 - I_{1/N}(Nmp,\; Nm(1 - p)),}
#' with \eqn{I} the regularized incomplete beta function
#' ([stats::pbeta()]). Small \eqn{m} (rare immigration) lets drift spread
#' the feature's abundance among communities, so it is often missing; large
#' \eqn{m} keeps every community close to the metacommunity, and the curve
#' approaches random sampling.
#'
#' **The fit.** \eqn{N} is fixed at the reads per sample, and \eqn{m} is
#' the value that minimizes the residual sum of squares \eqn{\sum_i
#' (f_i - F(p_i))^2} over the \eqn{K} features: Brent's method
#' ([stats::optimize()]) over \eqn{\log m} in \eqn{[10^{-12}, 10^4]},
#' started from the best of a grid of 61 values (a warning when two minima
#' are equally good), then polished by solving for the zero of the
#' gradient ([stats::uniroot()]). The profile interval holds the \eqn{m}
#' where \eqn{(SS(m) - SS(\hat m)) / s^2} is at most the `conf_level`
#' quantile of \eqn{F_{1, K-1}}, with \eqn{s^2 = SS(\hat m) / (K - 1)}:
#' what R's `confint()` gives for an `nls()` fit (Burns et al.'s
#' interval), with its ends solved for exactly instead of interpolated.
#' It assumes residuals of equal variance; occurrences are binomial, so in
#' simulations of the model its coverage is somewhat below `conf_level`
#' (about 87\% for a 95\% interval).
#'
#' **What it means.** The fit describes how far occurrence follows
#' abundance as drift and dispersal alone would make it; it is not a test of
#' neutrality, and a high \eqn{R^2} doesn't show that a community is
#' neutral. The model assumes equal sampling depths, a single
#' metacommunity, and communities at equilibrium. Features outside the band
#' are candidates for selection or dispersal effects, not proof of them.
#' \eqn{m} is a probability, but least squares can give \eqn{m > 1} on
#' near-saturated data (most features in most samples); it is then
#' reported, with a warning.
#'
#' @section Differences from Burns et al.'s code and neufit:
#' * \eqn{m} is the exact least-squares value (it agrees with a 40-digit
#'   computation to about \eqn{10^{-13}}). Burns et al.'s
#'   Levenberg-Marquardt `nlsLM()` and neufit's lmfit stop earlier: their
#'   \eqn{m} agree with it to about \eqn{10^{-5}} and \eqn{10^{-6}}.
#' * The interval for \eqn{m} has exact ends (R's `confint()` interpolates a
#'   sampled profile, so Burns et al.'s ends match to about \eqn{10^{-5}}).
#'   Burns et al. report the lower half-width only.
#' * \eqn{m} is not bounded above (neufit bounds it to \eqn{[0, 1]}), as in
#'   Burns et al.'s code, but a warning says when it exceeds 1.
#' * The AICs and BICs are computed in closed form (Burns et al. maximize
#'   the likelihoods numerically, with `stats4::mle()`, which agrees to
#'   about \eqn{10^{-6}}).
#' * The binomial prediction is \eqn{1 - (1 - p)^N} even when \eqn{N}, a
#'   mean depth, isn't a whole number.
#' * With `pool`, \eqn{p} is the feature's share of all the pool's counts.
#'   Burns et al. divide its mean count in the pool by the \eqn{N} of
#'   `counts`, which is the same when the pool is rarefied to the same
#'   depth.
#' * neufit rarefies the table itself (at random); `neutral_model()` warns
#'   about unequal depths and leaves rarefying to [rarefy()].
#' * A feature is above or below the band only by more than
#'   \eqn{10^{-12}}; the references' strict comparisons can flip on rounding
#'   at occurrence 1.
#' * `groups` fits each group on its own, as subsetting `counts` would.
#' * iCAMP's `snm()`, which builds on Burns et al.'s code, rounds a mean
#'   depth \eqn{N} to a whole number, and keeps features whose \eqn{p} in
#'   the pool is 0; Burns et al.'s `fit_sncm()` (in tyRa) and
#'   `neutral_model()` do neither.
#'
#' MicEco's `neutral.fit()` fits \eqn{m} by maximum likelihood (of a
#' binomial model of the occurrences) instead of least squares, so its
#' \eqn{m} differs a little from these.
#'
#' @section Same names in other packages:
#' The model is also known as the neutral community model (NCM) or Sloan's
#' neutral community model (SNCM): MicEco's `neutral.fit()`, tyRa's
#' `fit_sncm()` and iCAMP's `snm()` fit it too.
#'
#' @inheritSection documentation Input Types
#'
#' @inheritSection mieco_split Splitting other analyses
#'
#' @references
#' `r mieco_refs('sloan2006', 'burns2016', 'sieber2019', 'wilson1927')`
#'
#' @seealso [neutral_model_plots] for the fitted curve, and [rarefy()].
#'
#' @export
#' @examples
#'     # A neutral community: each sample draws its composition around the
#'     # metacommunity's (p), with immigration m = 0.05, then 1000 reads.
#'     set.seed(1)
#'     p <- rgamma(60, 0.3); p <- p / sum(p)
#'     counts <- t(replicate(30, {
#'       x <- rgamma(60, 1000 * 0.05 * p)
#'       as.vector(rmultinom(1, 1000, x / sum(x)))
#'     }))
#'     dimnames(counts) <- list(paste0('S', 1:30), paste0('F', 1:60))
#'
#'     res <- neutral_model(counts)
#'     res
#'     attr(res, 'm')
#'     plot(res)
#'     plot(res, 'binomial')
#'
#'     # One fit per group of samples
#'     res <- neutral_model(counts, groups = rep(c('A', 'B'), each = 15))
#'     attr(res, 'm')
#'     plot(res)
#'
neutral_model <- function (
    counts, groups = NULL, data = NULL, pool = NULL, margin = 1L,
    conf_level = 0.95, split = NULL, cpus = n_cpus() ) {
  native_fn('neutral_model')
}


#------------------------------------------------------------------------------
# print(): the header lines.
#------------------------------------------------------------------------------
neutral_model_label <- function (x) {

  m <- attr(x, 'm', exact = TRUE)
  if (is.null(m)) return ('Neutral Community Model')

  nm  <- attr(x, 'nm', exact = TRUE)
  r2  <- attr(x, 'r_squared', exact = TRUE)
  lo  <- attr(x, 'm_lower', exact = TRUE)
  hi  <- attr(x, 'm_upper', exact = TRUE)
  cl  <- attr(x, 'conf_level', exact = TRUE)
  grp <- names(m)

  part <- if ('group' %in% names(x)) split(x$partition, x$group) else list(x$partition)

  lines <- vapply(seq_along(m), function (k) {
    tab <- table(part[[k]])
    sprintf(
      '%sm = %s (%s%% CI %s to %s), Nm = %s, R2 = %s; %d above, %d neutral, %d below',
      if (is.null(grp)) '' else paste0(grp[[k]], ': '),
      plot_num(m[[k]], 4L), format(100 * cl), plot_num(lo[[k]], 4L), plot_num(hi[[k]], 4L),
      plot_num(nm[[k]], 4L), plot_num(r2[[k]], 3L),
      tab[['above']], tab[['neutral']], tab[['below']] )
  }, character(1))

  c('Neutral Community Model', lines)
}


#' Plots of a Neutral Community Model Fit
#'
#' `plot()` of a [neutral_model()] result draws [plot_neutral()] by
#' default: the occurrence frequency of each feature against its mean
#' relative abundance (log scale), with the neutral model's fitted curve
#' and its Wilson band, as Burns et al. (2016) and neufit draw it. Points
#' are coloured by partition: above the band, within it, or below it.
#' [plot_binomial()] draws the same with the binomial (random sampling)
#' model's curve too, \eqn{1 - (1 - p)^N}, dashed.
#'
#' The curve and the band are drawn from the result's attributes
#' (`n_individuals`, `m`, `n_samples` and `conf_level`) over a grid of
#' abundances from a tenth of the smallest to 1, as neufit does.
#'
#' @section Arguments:
#' Given to `plot()` or to the `plot_*()` function, after `x`:
#'
#' * `group`: with `groups`, which groups to draw (names or positions), one
#'   panel each. Default: `NULL`, all of them.
#'   With `split`, one group, which each level's panel shows.
#' * `legend`: where the legend goes, outside the plot: `"right"` (the default) or `"bottom"`, or `NULL` (or `FALSE`) for none.
#' * `...`: passed on to [graphics::plot()], such as `main`, `pch`, `cex`
#'   or `xlim`.
#'
#' @return `x`, invisibly.
#'
#' @seealso [neutral_model()], [mieco_plots]
#'
#' @name neutral_model_plots
#' @examples
#'     set.seed(1)
#'     p <- rgamma(60, 0.3); p <- p / sum(p)
#'     counts <- t(replicate(30, {
#'       x <- rgamma(60, 1000 * 0.05 * p)
#'       as.vector(rmultinom(1, 1000, x / sum(x)))
#'     }))
#'
#'     res <- neutral_model(counts)
#'     plot(res)
#'     plot(res, type = 'binomial', legend = 'right')
#'     plot_binomial(res)
#'
NULL


plot_mieco_neutral_model <- function (
    x, type = c('neutral', 'binomial'), group = NULL, legend = 'right', ...) drawn_by_core()
