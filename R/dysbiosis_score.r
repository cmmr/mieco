# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# dysbiosis_score(): Lloyd-Price et al.'s (2019) dysbiosis score, each
# sample's median dissimilarity to the control samples, leaving out the
# controls of its own subject, with the 90th percentile of the controls'
# own scores as the cut-off. Written from the paper's methods (see
# plans/dysbiosis_score.md); no code was copied.


#' Dysbiosis Score: Distance to the Controls
#'
#' How far each sample's community is from those of healthy controls: the
#' median dissimilarity of the sample to the control samples, leaving out
#' the controls of its own subject (Lloyd-Price et al. 2019, the iHMP study
#' of inflammatory bowel disease). A sample is *dysbiotic* when its score
#' is above the 90th percentile of the controls' own scores.
#'
#' @param dm  A distance matrix over samples: a `dist` object, such as from
#'        [beta_div()] or [bray()] (Bray-Curtis, as in the paper), or a
#'        symmetric numeric matrix. Its sample names are matched to `data`'s
#'        row names and to the names of `groups` and `subjects`.
#'
#' @param groups  Each sample's group, of which one is the controls
#'        (`control`): a vector or factor with one value per sample,
#'        matched to the samples in `dm` by name when both are named, else
#'        in the same order as `dm`. Or, when `data` is given, the name of
#'        one of its columns (or a vector with one value per row of
#'        `data`). Values are treated as categories, even if they are
#'        numbers; a logical vector (`TRUE` for the controls) works too,
#'        with `control = TRUE`.
#'
#' @param control  The value of `groups` that marks the control samples,
#'        such as `"nonIBD"` or `"healthy"`. Required.
#'
#' @param data  Optional sample metadata: a data frame with one row per
#'        sample, holding the columns named in `groups` and `subjects`.
#'        Rows are matched to the samples in `dm` by row name, and rows for
#'        other samples are ignored; without row names, they must be in the
#'        same order as `dm`. Default: `NULL`.
#'
#' @param subjects  Optional: the subject (individual) of each sample,
#'        given as `groups` is. With subjects, a sample's score leaves out
#'        every control of its own subject, for controls and other samples
#'        alike, as Lloyd-Price et al. did: a subject's repeated samples are
#'        more alike than samples of different people, and would pull its
#'        score down. `NULL` (the default): a control's score leaves out
#'        only the control itself. With
#'        [mieco_key_defaults] on, a moxi file's `subject_key` when not given.
#'
#' @param quantile  The quantile of the controls' scores that a sample's
#'        score must be above to be called dysbiotic: a number from 0 to 1.
#'        Default: `0.9`, the 90th percentile, as in the paper.
#'
#' @param average  How a sample's dissimilarities to the controls are
#'        combined: `"median"` (the default, as in the paper) or `"mean"`.
#'
#' @param split  To score the samples separately within each level of a column of
#'        `data` (each body site, say), on that level's samples alone: its
#'        name, or one value per sample. Each sample is then compared with the
#'        controls of its own level, and the cut-off is a quantile of their
#'        scores: another quantity than the score against the controls of all
#'        levels (see "Controls of each level"). See "Splitting other
#'        analyses" below, and [mieco_split]. `NULL` (the default) for one
#'        analysis of all the samples.
#'
#' @return A named numeric vector, the score of each sample of `dm`: a
#'   mieco result (see [mieco]) of kinds `dysbiosis_score` and `alpha`
#'   (sample values, see [mieco_alpha]), so that [alpha_test()] and its
#'   tests, [alpha_lm()] among them, take it as they take alpha diversity
#'   values. A sample with no control to compare it with (every control is
#'   of its own subject, or it is the only control) has the score `NA`.
#'   Its title (see [mieco]) is "Dysbiosis Score of" and the title of `dm`.
#'   Attributes:
#'
#'   * `method`: `"dysbiosis_score"`.
#'   * `cutoff`: The `quantile` quantile of the controls' scores (`NA`
#'     when no control has a score).
#'   * `quantile`, `average`, `control`: As given.
#'   * `groups`: The group of each sample, named by sample.
#'   * `dysbiotic`: Whether each sample's score is above `cutoff`
#'     (strictly), named by sample; `NA` where the score or the cut-off is.
#'
#'   `as.data.frame()` gives a row per sample: `sample`, `group`,
#'   `control` (whether the sample is a control), `dysbiosis_score` and
#'   `dysbiotic`. Arithmetic and subsetting give a plain vector, as for
#'   alpha diversity values.
#'
#' @details
#' The score of sample \eqn{i} is the median (or mean) of the
#' dissimilarities \eqn{d(i, j)} over the control samples \eqn{j \ne i}
#' that are not of \eqn{i}'s subject. It is computed for every sample, the
#' controls included, from the distance matrix's packed triangle, in
#' \eqn{O(n \cdot n_c)} time for \eqn{n} samples and \eqn{n_c} controls,
#' without forming the full matrix. The cut-off is the `quantile` quantile
#' of the controls' scores (R's [stats::quantile()], its default type 7),
#' and a sample is dysbiotic when its score is strictly above it, so that
#' about a tenth of the controls are dysbiotic too.
#'
#' Samples with a missing value (`NA`) in `groups` or `subjects` are left
#' out, with a warning (see [mieco_missing]). When no control has a score
#' (a single control, or the controls of a single subject), the cut-off is
#' `NA`, with a warning.
#'
#' Lloyd-Price et al. used Bray-Curtis dissimilarities of species
#' abundances, and as the reference set the non-IBD participants' samples
#' after their 20th week in the study (some had symptoms when they
#' enrolled). To use such a reference set, give a `groups` column that is
#' `TRUE` for exactly those samples, and `control = TRUE`. The cut-off is
#' then the quantile of the reference samples' scores; the paper took it
#' over every non-IBD sample's score, which is
#' `quantile(ds[non_ibd], 0.9, na.rm = TRUE)` for a logical `non_ibd`.
#' Later studies use other dissimilarities ([aitchison()],
#' [weighted_unifrac()]) and other control groups.
#'
#' **The microbial dysbiosis index** (MD-index; Gevers et al. 2014), the
#' other widely used dysbiosis score, is the log of the total abundance of
#' the taxa that increase in the disease over that of the taxa that
#' decrease: [log_ratio()] computes it,
#' `log_ratio(counts, numerator = up, denominator = down)`, in natural
#' logs (divide by `log(10)` for Gevers' \eqn{\log_{10}}).
#'
#' @section Plots:
#' `plot()` of a result draws [plot_box()]: a box of the scores of each
#' group, the controls first, each sample as a point, and a dashed line at
#' the cut-off. The subtitle gives the number of dysbiotic samples; samples
#' whose score is `NA` are left out. Given to `plot()` or to [plot_box()],
#' after `x`:
#'
#' * `...`: graphical parameters, such as
#'   `main`, `sub`, `caption`, `ylab` or `col`.
#'
#' @section Controls of each level:
#' With `split = "Body Site"`, a sample's score is its dissimilarity to the
#' controls **of its own site**, and the cut-off is a quantile of the scores
#' of that site's controls: how unusual it is among samples of its kind.
#' Without `split`, the controls of every site are pooled: where the sites
#' differ more than health does, every score is then large and says more of
#' the site than of the sample. (Each score of the first kind is that of a
#' call on the site's samples alone.) A level without controls has no scores,
#' and the `reason`.
#'
#' The result is a table with a row per sample, not a vector: to test the
#' scores, give its columns to a test, such as `x <-
#' as.data.frame(scores)` and `alpha_wilcoxon(x$dysbiosis_score, x$group,
#' split = x[["Body Site"]])`.
#'
#' @inheritSection mieco_split Splitting other analyses
#'
#' @references
#' `r mieco_refs('lloydprice2019', 'gevers2014')`
#'
#' @family longitudinal
#' @seealso [alpha_test()] and [alpha_lm()] to test the scores;
#'   [first_distances()] for each subject's distances between time points.
#' @export
#' @examples
#'     # Twelve people, four samples each: six controls and six patients,
#'     # whose communities drift away from the controls'.
#'     set.seed(1)
#'     meta <- data.frame(
#'       subject   = rep(sprintf('p%02d', 1:12), each = 4),
#'       diagnosis = rep(c('control', 'IBD'), each = 24),
#'       week      = rep(c(0, 4, 8, 12), 12) )
#'     rownames(meta) <- paste(meta$subject, meta$week, sep = '_')
#'     counts <- matrix(rpois(48 * 6, rep(c(40, 30, 20, 10, 5, 5), each = 48)), 48)
#'     ibd    <- meta$diagnosis == 'IBD'
#'     counts[ibd, 6] <- rpois(sum(ibd), 5 * (1 + meta$week[ibd] / 4)^2)
#'     dimnames(counts) <- list(rownames(meta), paste0('taxon', 1:6))
#'
#'     ds <- dysbiosis_score(bray(counts), 'diagnosis', 'control', meta,
#'                           subjects = 'subject')
#'     ds
#'     head(as.data.frame(ds))
#'     plot(ds)
#'
#'     # The scores of the patients over time, with a random intercept per
#'     # person.
#'     alpha_lm(ds, ~ diagnosis * week + (1 | subject), data = meta)
#'
#'     # Gevers' MD-index: taxon 6 increases, taxa 1 and 2 decrease.
#'     log_ratio(counts, 'taxon6', c('taxon1', 'taxon2')) / log(10)
#'
dysbiosis_score <- function (
    dm, groups, control, data = NULL, subjects = NULL,
    quantile = 0.9, average = 'median', split = NULL ) {
  native_fn('dysbiosis_score')
}


print_mieco_dysbiosis_score <- function (x, ...) {
  print(alpha_plain(x), ...)
  ctrl <- ds_is_control(x)
  dys  <- attr(x, 'dysbiotic', exact = TRUE)
  cat(sprintf(
    'Cut-off %s: the %s quantile of the %d controls\' scores. Dysbiotic: %d of %d other samples, %d of the controls.\n',
    format(attr(x, 'cutoff', exact = TRUE), digits = 4L), format(attr(x, 'quantile', exact = TRUE)),
    sum(ctrl), sum(dys[!ctrl] %in% TRUE), sum(!ctrl), sum(dys[ctrl] %in% TRUE) ))
  invisible(x)
}


# Whether each sample of a result is a control.
ds_is_control <- function (x) {
  as.character(attr(x, 'groups', exact = TRUE)) == as.character(attr(x, 'control', exact = TRUE))
}


as_data_frame_mieco_dysbiosis_score <- function (x, ...) {
  out <- sample_frame(alpha_plain(x), 'dysbiosis_score')
  grp <- attr(x, 'groups', exact = TRUE)
  out <- data.frame(
    sample = out$sample, group = unname(grp), control = ds_is_control(x),
    dysbiosis_score = out$dysbiosis_score,
    dysbiotic = unname(attr(x, 'dysbiotic', exact = TRUE)), stringsAsFactors = FALSE )
  out
}


# Draws a dysbiosis_score() result (see ?dysbiosis_score): a box per group,
# the controls first, and the cut-off.
plot_mieco_dysbiosis_score <- function (x, type = 'box', ...) drawn_by_core()
