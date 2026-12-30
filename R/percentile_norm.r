# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# percentile_norm(): percentile normalization of cases against the controls
# of their own batch (Gibbons, Duvallet & Alm 2018), with
# src/core/percentile_norm.c, a port of q2-perc-norm (BSD-3; see that file's
# header and plans/percentile_norm.md).



#' Percentile Normalization of Cases Against Controls
#'
#' Removes batch effects from case-control studies without a model
#' (Gibbons et al. 2018): within each batch (study, sequencing run), every
#' feature's relative abundance in every sample is replaced by its
#' **percentile among the batch's control samples**. The controls become
#' uniform on 0 to 100 in every batch, and the cases show how far they sit
#' from their own batch's controls, so that studies can be pooled and the
#' cases compared with the controls by a non-parametric test.
#'
#' @inheritParams mmuphin
#'
#' @param counts  A table of non-negative abundances (samples \eqn{\times}
#'        features): counts, proportions or other non-negative values, or
#'        any of the objects listed under **Input Types**. Only each
#'        sample's relative abundances matter.
#'
#' @param batch  The batch of each sample: one value per sample (matched to
#'        the samples by name when both are named), or the name of a column
#'        of `data`. Each batch needs at least `min_controls` controls.
#'        Default `NULL`: all the samples are one batch.
#'        With [mieco_key_defaults] on, a moxi file's `batch_key` when not
#'        given.
#'
#' @param groups  Each sample's group, of which one is the controls
#'        (`control`) and every other the cases: one value per sample, or
#'        the name of a column of `data`, as `batch`. Values are treated as
#'        categories, even if they are numbers; a logical vector (`TRUE`
#'        for the controls) works too, with `control = TRUE`.
#'
#' @param control  The value of `groups` that marks the control samples,
#'        such as `"healthy"`. Required.
#'
#' @param data  A data.frame of sample metadata, with the columns that
#'        `batch` and `groups` name. Rows are matched to the samples by
#'        name, or else by position.
#'        A missing value (`NA`) in a variable the call uses is an error, not
#'        left out: see [mieco_missing].
#'
#' @param min_prevalence  A feature is normalized in a batch when it is
#'        non-zero in at least this share of the batch's controls, or of
#'        its cases (q2-perc-norm's `otu_thresh`); in other batches its
#'        values are `NA`, and a feature kept in no batch is left out.
#'        Default `0.3`, below which the method's authors advise against
#'        going: the percentiles of a feature that is mostly zeros are mostly
#'        noise. `0` keeps every feature.
#'
#' @param min_controls  The fewest controls a batch may have (q2-perc-norm's
#'        `n_control_thresh`); a batch with fewer is an error. Default `10`.
#'        The method's authors discourage it below 30, as a percentile of
#'        few controls is coarse.
#'
#' @param seed  Random seed (an integer) for the noise that replaces the
#'        zeros. Results are the same for any `cpus`. Default `0`.
#'
#' @return The normalized table: a dense numeric `matrix` of percentiles
#'   (0 to 100), a mieco result of kind `batch` (see [mieco]), in the
#'   orientation of `counts` (an object's: samples in rows), with every
#'   sample and the features kept in at least one batch, in their input
#'   order, and their names. A feature's values are `NA` in the batches
#'   that didn't keep it. Attributes:
#'   \describe{
#'     \item{`method`}{`"percentile_norm"`.}
#'     \item{`adjusted`}{A logical per feature of the result: `TRUE`.}
#'     \item{`control`}{As given.}
#'     \item{`groups`, `batch`}{Each sample's group and batch, named by
#'       sample.}
#'     \item{`kept`}{A logical matrix, every feature of `counts` \eqn{\times}
#'       batch: whether the batch kept the feature.}
#'     \item{`batch_means`}{Feature \eqn{\times} batch: the batch's mean
#'       percentile of the feature against the controls of every batch
#'       pooled (percentile normalization without batches), for
#'       [plot_means()].}
#'     \item{`batch_means_adjusted`}{The batch's mean percentile against
#'       its own controls.}
#'     \item{`overall_means`}{Each feature's mean percentile against the
#'       pooled controls, over the batches that kept it.}
#'   }
#'   See [mmuphin()] for how the class behaves. `plot()` draws
#'   [plot_means()]: percentile normalization estimates no batch effects.
#'
#' @details
#' **The method** (per batch). Each sample's values become relative
#' abundances. A feature is kept when it is non-zero in at least
#' `min_prevalence` of the batch's controls or of its cases. Zeros are
#' replaced by noise, uniform between 0 and a tenth of the smallest
#' non-zero relative abundance of the batch's kept features, so that the
#' zeros are below every non-zero value, in a random order among
#' themselves. Each value \eqn{v} of a feature then becomes its percentile
#' among the batch's \eqn{n_c} control values \eqn{c} of the feature,
#' \deqn{\frac{100}{n_c} \cdot \frac{\#\{c < v\} + \#\{c \le v\}}{2},}
#' SciPy's `percentileofscore(kind = "mean")`. The controls are sorted once
#' per feature and batch: \eqn{O(n \log n)} per feature.
#'
#' **Cases and controls.** The controls are the samples whose group is
#' `control`; every other sample is a case. A batch needs at least
#' `min_controls` controls, and may have no cases (its controls are then
#' normalized alone, with the features kept by its controls).
#'
#' **What next.** The percentiles of the pooled batches are compared
#' between cases and controls with a rank test, such as [da_wilcoxon()]
#' with `norm = "none"`, best blocked by batch (`strata`). Those tests
#' refuse missing values, so give them the features kept in every batch
#' (the columns without `NA`), as the examples do. The percentiles are not
#' abundances: distances, ordinations and log ratios of them have no
#' compositional meaning.
#'
#' @section Differences from q2-perc-norm:
#'
#' `percentile_norm()` ports q2-perc-norm's `percentile_normalize()`
#' (Claire Duvallet; BSD-3), the QIIME 2 plugin of the method's authors.
#' Given the same noise in place of the zeros it gives the same
#' percentiles, except:
#'
#' * The noise comes from mieco's random number generator (`seed`), one
#'   stream per feature and batch, not NumPy's global generator, so
#'   the zeros' percentiles agree with q2-perc-norm's in distribution only.
#'   Its scale is the batch's smallest non-zero value (q2-perc-norm's is
#'   the whole table's), which changes no percentile.
#' * `groups` and `control` name the controls, and every other sample is a
#'   case; q2-perc-norm takes a column of `"case"` and `"control"` and drops
#'   the other samples.
#' * Samples keep their input order (q2-perc-norm returns each batch's
#'   controls, then its cases), and features theirs.
#' * A batch without cases is normalized (q2-perc-norm stops); one with too
#'   few controls is an error, as there.
#' * A missing batch or group is an error (q2-perc-norm drops the sample).
#' * `counts` may be counts or any of mieco's table types, either way round
#'   (`margin`); q2-perc-norm takes relative frequencies.
#'
#' **Same names in other packages:** none.
#'
#' @inheritSection documentation Input Types
#'
#' @references
#' `r mieco_refs('gibbons2018')`
#'
#' @seealso [batch_correct()]; [da_wilcoxon()] for the test that follows;
#'   [mmuphin()], [conqur()] for model-based corrections; [batch_plots]
#'   (only [plot_means()]).
#'
#' @seealso [mieco_seed], on seeds and random numbers.
#'
#' @export
#' @examples
#'     # Two studies of 40 samples, half controls; study s2 reads features
#'     # 1 to 5 four times higher, and the cases have more of feature 6.
#'     set.seed(1)
#'     meta <- data.frame(
#'       study     = rep(c('s1', 's2'), each = 40),
#'       diagnosis = rep(c('healthy', 'disease'), 40) )
#'     rownames(meta) <- paste0('S', 1:80)
#'     counts <- matrix(rnbinom(80 * 20, mu = 30, size = 1), 80, 20,
#'                      dimnames = list(rownames(meta), paste0('F', 1:20)))
#'     counts[41:80, 1:5] <- counts[41:80, 1:5] * 4
#'     sick <- meta$diagnosis == 'disease'
#'     counts[sick, 6] <- counts[sick, 6] * 3
#'
#'     pn <- percentile_norm(counts, 'study', 'diagnosis', 'healthy', meta)
#'     pn
#'     plot(pn)
#'
#'     # The cases against the controls, blocked by study, on the features
#'     # kept in both studies.
#'     both <- pn[, colSums(is.na(pn)) == 0]
#'     da <- da_wilcoxon(both, 'diagnosis', meta, strata = 'study', norm = 'none')
#'     head(da[order(da$p_value), ])
#'
#'     # The same through the wrapper.
#'     x <- batch_correct(counts, 'percentile_norm', 'study',
#'                        groups = 'diagnosis', control = 'healthy', data = meta)
#'     all.equal(x, pn)
percentile_norm <- function (
    counts, batch = NULL, groups, control, data = NULL, min_prevalence = 0.3,
    min_controls = 10L, margin = 1L, seed = 0L, cpus = n_cpus() ) {
  native_fn('percentile_norm')
}
