# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# conqur() and conqur_tune(): ConQuR's conditional quantile
# regression batch correction (Ling et al. 2022), with src/core/batch_conqur.c,
# src/core/rq_simplex.c and src/core/cqr_simplex.c. Clean room (ConQuR is GPL-3):
# written from the paper, its supplement and ConQuR's documentation, with
# what they leave open settled from ConQuR 2.0's outputs and traced calls
# (plans/batch_correction.md, item 99).



#' ConQuR Batch Correction
#'
#' Removes batch effects from a count table by conditional quantile
#' regression (ConQuR; Ling et al. 2022), while keeping the effects of named
#' covariates. Each taxon's whole conditional distribution, its zeros
#' included, is aligned with the reference batch's: a logistic regression
#' models presence, quantile regressions model the non-zero counts, and each
#' count is moved to the same percentile of its batch-free distribution.
#' The corrected table is whole counts, and zeros can become non-zero (and
#' the reverse).
#'
#' @inheritParams mmuphin
#'
#' @param counts  A table of counts (samples \eqn{\times} taxa: whole
#'        numbers, not negative), or any of the objects listed under
#'        **Input Types**.
#'
#' @param batch  The batch of each sample: one value per sample (matched to
#'        the samples by name when both are named), or the name of a column
#'        of `data`. At least two batches.
#'
#' @param ref_batch  The reference batch, which the others are aligned with
#'        (ConQuR's `batch_ref`). Default `NULL`: the first batch (the first
#'        level of a factor, else the smallest value), as the paper's
#'        "standard ConQuR" figures. ConQuR's authors advise choosing it
#'        deliberately, or with [conqur_tune()].
#'
#' @param logistic_lasso  Fit presence by lasso logistic regression, with
#'        the penalty chosen by 10-fold cross-validation (`TRUE`), or by
#'        ordinary logistic regression (`FALSE`, the default). The lasso is
#'        used only for taxa present, and absent, in at least 9 samples.
#'
#' @param quantile_type  How the non-zero counts' quantiles are modelled:
#'        `"standard"` (the default): a quantile regression at each level of
#'        `taus`; `"lasso"`: L1-penalized quantile regressions;
#'        `"composite"`: composite quantile regression (the levels share
#'        their slopes; L1-penalized), which ConQuR's authors call
#'        aggressive.
#'
#' @param simple_match  Match each batch's empirical quantiles to the
#'        reference batch's, without regressions (and without the
#'        covariates). Default `FALSE`. With `TRUE`, `logistic_lasso`,
#'        `quantile_type`, `lambda_quantile` and `interpolate` are ignored.
#'
#' @param lambda_quantile  The penalty of the lasso and composite quantile
#'        regressions: `"2p/n"` (the default) or `"2p/logn"`, where p is the
#'        number of covariate and batch columns and n the number of non-zero
#'        counts.
#'
#' @param interpolate  Interpolate the conditional quantiles linearly
#'        between 0 and the quantile at \eqn{n^{-\delta}} above the
#'        zero-positive change point, where the regressions are least stable
#'        (ConQuR's `interplt`). Default `FALSE`.
#'
#' @param delta  The interpolation window's exponent, in (0, 0.5): a larger
#'        `delta` gives a narrower window. Default `0.4999`.
#'
#' @param taus  The quantile levels modelled, in (0, 1). Default `seq(0.005,
#'        0.995, by = 0.005)`. A finer grid is more precise.
#'
#' @param libsize  Model the library sizes (ConQuR's `ConQuR_libsize()`):
#'        presence depends on each sample's total, and the quantiles are
#'        those of the log relative abundances, so the corrected table keeps
#'        the samples' totals' between-batch differences. Default `FALSE`:
#'        library size differences between batches are removed as part of
#'        the batch effect.
#'
#' @param n_folds  The cross-validation folds of the logistic lasso.
#'        Default `10`, as ConQuR (glmnet's default).
#'
#' @param seed  Random seed (an integer) for the jitter added to the
#'        counts before their quantile regressions, and the logistic lasso's
#'        folds. Results are the same for any `cpus`. Default `0`.
#'
#' @return The corrected table: a dense numeric `matrix` of whole counts,
#'   a mieco result of kind `batch`, in the orientation of `counts` (an object's: samples in rows), with its
#'   names. Attributes:
#'   \describe{
#'     \item{`method`}{`"conqur"`.}
#'     \item{`adjusted`}{A logical per taxon: `FALSE` for taxa returned
#'       unchanged (absent everywhere, or with no more non-zero counts than
#'       the model has columns; for the lasso, fewer than 2; or, with a
#'       warning, whose quantile regressions could not be solved).}
#'     \item{`ref_batch`}{The reference batch.}
#'     \item{`batch_means`, `batch_means_adjusted`}{Taxon \eqn{\times}
#'       batch matrices of the mean counts, before and after.}
#'     \item{`overall_means`}{Each taxon's mean count over all samples,
#'       before.}
#'   }
#'   See [mmuphin()] for how the class behaves. ConQuR estimates no
#'   batch effect parameters, so `plot()` draws only the means.
#'
#' @details
#' **The model** (per taxon). Presence follows a logistic regression on the
#' covariates and the batch indicators (the reference batch the baseline).
#' The non-zero counts \eqn{Y} are jittered, \eqn{W = Y + U} with \eqn{U}
#' uniform on (0, 1) (Machado & Santos Silva 2005), and their quantiles are
#' linear in the same terms at each level \eqn{\tau} of `taus`. A sample's
#' conditional quantile function is 0 up to \eqn{1 - \hat\pi} (its absence
#' probability), and above it \eqn{\lceil \hat Q_W(\tau') - 1 \rceil} at the
#' level \eqn{\tau'} of `taus` nearest \eqn{(\tau - (1 - \hat\pi)) /
#' \hat\pi}. The batch-free function is the same with the sample moved to
#' the reference batch.
#'
#' **The matching.** A count is located on its own function: if the
#' function equals it at some levels, the corrected count is the rounded
#' mean of the batch-free function there; otherwise the batch-free value at
#' the highest level below it.
#'
#' **Which taxa.** Taxa need more non-zero counts than the model has
#' columns (intercept, covariates and batch indicators); others are
#' returned unchanged. The lasso and composite fits need 2. Batch and
#' covariate levels absent from a taxon's non-zero samples are left out of
#' its quantile regressions.
#'
#' **Which method.** ConQuR models each taxon's whole distribution without
#' parametric assumptions, so it suits zero-inflated, over-dispersed
#' microbiome counts, and its output is counts. Corrections can differ
#' between runs only through the jitter (`seed`). As with every batch
#' correction, covariates that differ between batches must be named in
#' `formula`, and corrected values are for exploration and pooled analyses
#' rather than for testing.
#'
#' @section Differences from ConQuR:
#'
#' `conqur()` is a clean-room implementation of ConQuR 2.0's
#' `ConQuR()` and `ConQuR_libsize()` (Wodan Ling and Michael C. Wu; GPL-3):
#' written from the paper and ConQuR's documentation, and checked against
#' its outputs. Given ConQuR's own random draws, it reproduces its corrected
#' counts, except:
#'
#' * `counts` may be samples \eqn{\times} taxa or the transpose (`margin`)
#'   and any of mieco's table types; covariates are a `formula` over
#'   `data` instead of a data frame; `ref_batch` defaults to the first
#'   batch.
#' * The jitter and the logistic lasso's folds come from mieco's random
#'   number generator (`seed`), not R's, so results match ConQuR's only in
#'   distribution unless its draws are supplied.
#' * The quantile regressions are solved exactly by a simplex method.
#'   Where a regression's solution is not unique (quantreg warns "Solution
#'   may be nonunique"), the solution chosen can differ from quantreg's,
#'   equally optimal; in the fixture, 0.4% of counts differ for that reason.
#' * The lasso quantile regressions are solved exactly; quantreg's
#'   interior-point `rq.fit.lasso()` stops short of the optimum in many
#'   fits, so `quantile_type = "lasso"` agrees with ConQuR in distribution
#'   rather than count by count.
#' * The composite quantile regression is solved exactly as a linear
#'   program (in a fraction of the time); ConQuR's cqrReg uses coordinate
#'   descent, which stops short of the optimum.
#' * The logistic lasso is mieco's own coordinate descent (glmnet's
#'   conventions: 100 penalties, its early stop, the CV deviance, the
#'   penalty with the smallest error, refitted), solved to convergence.
#' * With `libsize = TRUE` the counts are not jittered, so their quantile
#'   regressions often have many optimal solutions, and the corrected
#'   counts agree with ConQuR's in distribution (12% to 21% of counts
#'   differ in the fixtures). Given ConQuR's own regression coefficients,
#'   0.5% differ: a quantile equal to a count up to rounding is matched as
#'   equal here (to 1e-8, relative), where ConQuR compares exactly.
#' * Factor levels that are absent from a taxon's non-zero samples, and
#'   covariates collinear there, are left out of its quantile regressions.
#' * Errors are mieco's; nothing is printed.
#'
#' **Same names in other packages:** none. ConQuR's own functions are
#' `ConQuR()` and `ConQuR_libsize()`.
#'
#' @inheritSection documentation Input Types
#'
#' @references
#' `r mieco_refs('ling2022', 'koenker1978', 'machado2005', 'zou2008')`
#'
#' @seealso [conqur_tune()]; [batch_correct()]; [mmuphin()],
#'   [combat_seq()]; [batch_plots] (only [plot_means()]: ConQuR
#'   estimates no batch effects).
#'
#' @seealso [mieco_seed], on seeds and random numbers.
#'
#' @export
#' @examples
#'     # Three batches of 20 samples; batch b2 reads ten taxa 3x higher.
#'     set.seed(1)
#'     counts <- matrix(
#'       rnbinom(60 * 30, mu = 20, size = 1), 60, 30,
#'       dimnames = list(paste0('S', 1:60), paste0('T', 1:30)) )
#'     batch <- rep(c('b1', 'b2', 'b3'), each = 20)
#'     counts[21:40, 1:10] <- counts[21:40, 1:10] * 3
#'
#'     x <- conqur(counts, batch, taus = seq(0.05, 0.95, by = 0.05))
#'     x
#'
#'     # Batch's share of the variation, before and after.
#'     permanova(bray(counts), batch)$statistic
#'     permanova(bray(x), batch)$statistic
#'
#'     plot(x)
conqur <- function (
    counts, batch, formula = NULL, data = NULL, ref_batch = NULL,
    margin = 1L, logistic_lasso = FALSE, quantile_type = 'standard',
    simple_match = FALSE, lambda_quantile = '2p/n', interpolate = FALSE,
    delta = 0.4999, taus = seq(0.005, 0.995, by = 0.005), libsize = FALSE,
    n_folds = 10L, seed = 0L, cpus = n_cpus() ) {
  native_fn('conqur')
}



#' Tune ConQuR's Fitting Strategy
#'
#' Chooses [conqur()]'s reference batch and fitting strategy, as
#' ConQuR's `Tune_ConQuR()`: for each candidate reference batch, the taxa
#' are split into bands by prevalence (the share of samples where they are
#' present), and in each band every candidate strategy is run on the band's
#' taxa; the band keeps the strategy (or the original counts) whose
#' corrected taxa have the smallest PERMANOVA \eqn{R^2} of batch (on
#' Bray-Curtis dissimilarities). The reference batch whose combined table
#' has the smallest \eqn{R^2} is chosen.
#'
#' @inheritParams conqur
#'
#' @param ref_batch  The candidate reference batches (ConQuR's
#'        `batch_ref_pool`). Default `NULL`: every batch.
#'
#' @param logistic_lasso,quantile_type,simple_match,lambda_quantile,interpolate
#'        The candidate values of [conqur()]'s arguments (ConQuR's
#'        `*_pool` arguments). Every combination is tried, except that
#'        `lambda_quantile` only varies the lasso and composite fits, and
#'        `simple_match = TRUE` is one candidate. Defaults: `FALSE`,
#'        `c("standard", "lasso")`, `c(FALSE, TRUE)`, `"2p/n"`, `FALSE`.
#'
#' @param prevalence  A numeric vector of increasing band edges between 0 and 1:
#'        taxa with a prevalence in (edge, next edge] (the first band
#'        includes its lower edge) are tuned together. Default `seq(0, 1, by
#'        = 0.1)`, ConQuR's `cutoff = 0.1` over `frequencyL = 0` to
#'        `frequencyU = 1`. Taxa outside the edges are corrected with the
#'        standard strategy.
#'
#' @return The corrected table of the chosen reference batch and
#'   strategies, as [conqur()]'s (method `"conqur"`), with two more
#'   attributes:
#'   \describe{
#'     \item{`strategies`}{A data frame with a row per band: `band`
#'       (prevalence range), `taxa` (how many), `strategy` (`"original"`,
#'       `"simple_match"`, or the regressions, such as
#'       `"standard"` or `"logistic lasso + lasso (2p/n), interpolated"`),
#'       `r_squared` (its batch \eqn{R^2}) and `r_squared_original`.}
#'     \item{`r_squared`}{Per candidate reference batch, the combined
#'       table's batch \eqn{R^2}.}
#'   }
#'
#' @details
#' Every candidate is a full [conqur()] run on the band's taxa, so
#' tuning costs the number of reference batches times the number of
#' strategies. Each \eqn{R^2} uses the samples with any count in the table
#' scored.
#'
#' @section Differences from ConQuR:
#'
#' As [conqur()]'s, plus: the taxa keep their order (ConQuR's
#' `Tune_ConQuR()` returns them grouped by band); band edges are given
#' directly (`prevalence`) rather than by `frequencyL`, `frequencyU` and
#' `cutoff`; the \eqn{R^2} is [permanova()]'s; the strategies are returned
#' as a data frame.
#'
#' @references
#' `r mieco_refs('ling2022')`
#'
#' @seealso [conqur()]
#'
#' @export
#' @examples
#'     set.seed(1)
#'     counts <- matrix(
#'       rnbinom(60 * 30, mu = 20, size = 1), 60, 30,
#'       dimnames = list(paste0('S', 1:60), paste0('T', 1:30)) )
#'     batch <- rep(c('b1', 'b2', 'b3'), each = 20)
#'     counts[21:40, 1:10] <- counts[21:40, 1:10] * 3
#'
#'     x <- conqur_tune(
#'       counts, batch, ref_batch = c('b1', 'b2'),
#'       prevalence = c(0, 0.5, 1), taus = seq(0.05, 0.95, by = 0.05) )
#'     attr(x, 'strategies')
conqur_tune <- function (
    counts, batch, formula = NULL, data = NULL, ref_batch = NULL,
    margin = 1L, logistic_lasso = FALSE,
    quantile_type = c('standard', 'lasso'), simple_match = c(FALSE, TRUE),
    lambda_quantile = '2p/n', interpolate = FALSE,
    prevalence = seq(0, 1, by = 0.1), delta = 0.4999,
    taus = seq(0.005, 0.995, by = 0.005), libsize = FALSE, n_folds = 10L,
    seed = 0L, cpus = n_cpus() ) {
  native_fn('conqur_tune')
}



#------------------------------------------------------------------------------
# Internals.
#------------------------------------------------------------------------------
