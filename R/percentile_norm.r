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
  mieco_begin('percentile_norm')

  if (missing(groups) || is.null(groups))
    stop_input('`groups` is required: one value per sample, or a column name of `data`.', arg = 'groups')
  if (missing(control))
    stop_input(
      '`control` is required: the value of `groups` that marks the control ',
      'samples, such as "healthy".', arg = 'control' )

  info <- batch_input()
  validate_seed()
  min_prevalence <- check_limits(min_prevalence, 'min_prevalence', 'percentile_norm')
  min_controls   <- as.integer(check_limits(min_controls, 'min_controls', 'percentile_norm'))

  d   <- pn_design(batch, groups, control, data, info, min_controls)
  res <- pn_core(info, d$codes, d$ctrl, length(d$levels), min_prevalence, seed, cpus)
  pn_result(res, info, d, control)
}


#------------------------------------------------------------------------------
# `batch`, `groups` and `control`, by mieco's per-sample rules: missing
# values are errors (a correction returns every sample). Returns
# list(batch (factor), levels, codes (0-based), groups (as given, per
# sample), ctrl (logical per sample)).
#------------------------------------------------------------------------------
pn_design <- function (batch, groups, control, data, info, min_controls) {

  n      <- info$n
  labels <- info$labels

  d <- if (is.null(batch)) list(batch = factor(rep('all', n)), levels = 'all', codes = integer(n))
       else batch_design(batch, NULL, data, info, min_size = 1L, min_batches = 1L)

  idx <- NULL
  if (!is.null(data)) {
    if (!is.data.frame(data) && !is.matrix(data))
      stop_input('`data` must be a data.frame of sample metadata.', arg = 'data')
    data <- as.data.frame(data, stringsAsFactors = FALSE)
  }
  if (!is.null(data)) {
    rn  <- if (.row_names_info(data) > 0) rownames(data) else NULL
    idx <- match_rows(labels, n, rn, nrow(data), ref = '`counts`')
  }

  grp <- per_sample(groups, 'groups', data, idx, labels, n, ref = '`counts`')
  if (anyNA(grp)) {
    bad <- if (is.null(labels)) which(is.na(grp)) else labels[is.na(grp)]
    stop_input(
      '`groups` has missing values (NA) for ', length(bad), ' sample',
      if (length(bad) > 1) 's', ': ', name_list(bad), '. A batch correction ',
      'returns every sample of `counts`, so it doesn\'t leave samples out: ',
      'give each sample a group, or remove those samples first.',
      arg = 'groups', samples = bad, columns = if (is.character(groups) && length(groups) == 1L) groups,
      class = 'mieco_na_error' )
  }

  # The controls: one value of `groups`, compared as text.
  vals <- if (is.factor(grp)) levels(grp) else sort(unique(as.character(grp)), method = 'radix')
  if (!is.atomic(control) || length(control) != 1L || is.na(control) ||
      !as.character(control) %in% as.character(grp))
    stop_input('`control` must be one of the values of `groups`: ', name_list(vals), '.', arg = 'control')
  ctrl <- as.character(grp) == as.character(control)
  if (all(ctrl))
    stop_input(
      'Every sample is a control: `groups` must have cases too, samples whose ',
      'group is not ', name_list(as.character(control)), '.', arg = 'groups' )

  nc  <- tabulate(d$codes[ctrl] + 1L, length(d$levels))
  few <- nc < min_controls
  if (any(few))
    stop_input(
      'Each batch needs at least ', min_controls, ' controls (`min_controls`); ',
      if (sum(few) == 1L) 'this one has' else 'these have', ' fewer: ',
      paste0(name_list(d$levels[few], max = 10L), ' (', paste(nc[few], collapse = ', '), ')'),
      '. Remove ', if (sum(few) == 1L) 'it' else 'them', ', or lower `min_controls`: ',
      'a percentile of few controls is coarse.',
      arg = if (is.null(batch)) 'groups' else 'batch' )

  list(
    batch  = d$batch,
    levels = d$levels,
    codes  = d$codes,
    groups = grp,
    ctrl   = ctrl )
}


# The C code's result (see src/core/percentile_norm.c); `draws`, an n x D
# matrix of uniforms for the zeros (a test's hook, to compare with
# q2-perc-norm given its draws).
pn_core <- function (info, codes, ctrl, B, min_prevalence, seed, cpus, draws = NULL) {
  .Call(
    C_percentile_norm, info$counts, info$margin, as.integer(codes),
    as.integer(ctrl), as.integer(B), as.double(min_prevalence),
    as.integer(seed), draws, as.integer(cpus) )
}


# The result: the features kept in any batch, as batch_result() builds a
# batch correction.
pn_result <- function (res, info, d, control) {

  lev  <- d$levels
  feat <- info$features
  kept <- res$kept
  dimnames(kept) <- list(feat, lev)
  keep <- rowSums(kept) > 0L
  if (!any(keep))
    stop_input(
      'No feature is kept: none is non-zero in at least `min_prevalence` of ',
      'a batch\'s controls or cases. Lower `min_prevalence`.', arg = 'min_prevalence' )

  j    <- which(keep)
  out  <- list(
    adjusted     = res$adjusted[, j, drop = FALSE],
    means_before = res$means_before[j, , drop = FALSE],
    means_after  = res$means_after[j, , drop = FALSE],
    overall      = res$overall[j] )

  # batch_result() reads the features from `info`.
  info2 <- info
  info2$D        <- length(j)
  info2$features <- if (!is.null(feat)) feat[j]
  k <- 3L - info$margin
  if (!is.null(info2$dn[[k]])) info2$dn[[k]] <- info2$dn[[k]][j]

  labels <- info$labels
  batch  <- stats::setNames(d$batch, labels)
  groups <- stats::setNames(d$groups, labels)
  if (is.factor(control)) control <- as.character(control)

  batch_result(
    out, info2, list(levels = lev), 'percentile_norm', rep(TRUE, length(j)),
    attrs = list(control = control, groups = groups, batch = batch, kept = kept) )
}
