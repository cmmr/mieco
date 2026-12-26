# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# core_features() and core_abundance(): the core microbiome by prevalence
# and detection, with src/core/feature_prevalence.c for the one pass over the
# table. Ported from two sources, restructured for mieco (see
# plans/core_features.md):
#
#  * q2-feature-table's core-features (q2_feature_table/_core_features/
#    _visualizer.py, 2026.10.1): a feature is core at fraction f when it is
#    present in at least f * n samples (inclusive), at q2's fractions
#    np.linspace(0.5, 1, 11); each feature's seven-number summary (the 2, 9,
#    25, 50, 75, 91 and 98th percentiles by linear interpolation). Here
#    "present" is "above `detection`" (q2's rule is detection 0 on counts),
#    and the count needed is rounded so that 0.85 * 60 asks for 51 samples,
#    not 52.
#  * The microbiome R package's prevalence(), core_members(),
#    core_abundance() and plot_core() (1.35.2): a sample has a feature when
#    its relative abundance is above `detection` (strict); the core's
#    abundance in each sample is the sum of its members' relative
#    abundances; plot_core()'s heatmap of prevalence over detection
#    thresholds log-spaced from 0.001 to the largest relative abundance,
#    features ordered by their sum of prevalences. Here a feature needs at
#    least, not more than, the prevalence (q2's rule), and an empty core has
#    abundance 0, not NA.
#
# q2-feature-table's notice:
#
#   Copyright (c) 2016-2026, QIIME 2 development team.
#   All rights reserved.
#
#   Redistribution and use in source and binary forms, with or without
#   modification, are permitted provided that the following conditions are
#   met:
#
#   * Redistributions of source code must retain the above copyright
#     notice, this list of conditions and the following disclaimer.
#
#   * Redistributions in binary form must reproduce the above copyright
#     notice, this list of conditions and the following disclaimer in the
#     documentation and/or other materials provided with the distribution.
#
#   * Neither the name of the copyright holder nor the names of its
#     contributors may be used to endorse or promote products derived from
#     this software without specific prior written permission.
#
#   THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS
#   IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED
#   TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A
#   PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER
#   OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL,
#   EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO,
#   PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR
#   PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF
#   LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING
#   NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
#   SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
#
# microbiome's notice (BSD_2_clause; its LICENSE file gives "YEAR:
# 2011-2017, COPYRIGHT HOLDER: Leo Lahti, Sudarshan Shetty, Jarkko
# Salojarvi"):
#
#   Copyright (c) 2011-2017, Leo Lahti, Sudarshan Shetty, Jarkko Salojarvi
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
#   PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER
#   OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL,
#   EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO,
#   PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR
#   PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF
#   LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING
#   NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
#   SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.



#' Core Features (the Core Microbiome)
#'
#' The **core microbiome**: the features (taxa, ASVs, genes) found in most
#' samples. A sample **has** a feature when the feature reaches
#' `detection` there, and a feature is **core** when it is in at least
#' `prevalence` of the samples: by default, non-zero in at least half of
#' them. `detection` and `prevalence` mean what they mean in
#' [filter_features()], fractions or counts (see **The rule**); only
#' `prevalence`'s default differs. `core_features()` reports every feature's
#' prevalence and abundance with the core at one (`detection`,
#' `prevalence`) pair, and keeps how the core changes over a grid of both,
#' which its [plot()][core_features_plots] draws. `core_abundance()`
#' returns only the core's share of each sample.
#'
#' @inheritParams documentation
#'
#' @param counts  A table of counts or of relative abundances (samples
#'        \eqn{\times}{x} features), or any of the objects listed under
#'        **Input Types**, with values of at least 0. Samples whose values
#'        are all 0 are left out, with a warning.
#'
#' @param groups  Optional: find the core separately within each group of
#'        samples (a habitat, a body site, a host stage, ...). One value per
#'        sample, matched to the samples by name when both are named, else
#'        in the samples' order; or, with `data`, the name of one of its
#'        columns. Samples whose group is `NA` are left out. Default:
#'        `NULL`, one core of every sample.
#'
#' @param data  Optional sample metadata: a data frame with one row per
#'        sample, holding `groups` as a column. Rows are matched to the
#'        samples in `counts` by row name; without row names, they must be in
#'        the same order as the samples. Default: `NULL`.
#'        Samples with a missing value (`NA`) in a variable the call uses are
#'        left out, with a warning: see [mieco_missing].
#'
#' @param detection  How abundant a feature must be in a sample for the
#'        sample to have it, **at least** (`>=`): a fraction (above 0 and
#'        below 1) is a share of the sample's total (`0.001` is 0.1%); 1 or
#'        more is in the table's own units, such as reads (exactly `1` is
#'        one read); `0` is any non-zero value (`> 0`). Default: `0`.
#'
#' @param prevalence  In how many samples (of its group) a feature must be
#'        for it to be core, **at least** (`>=`): a fraction (above 0 and
#'        below 1) is a share of the samples; a whole number of 1 or more is
#'        a number of samples (exactly `1` is one sample); `Inf` is every
#'        sample (of each group); `0` makes every feature core. Default:
#'        `0.5`, at least half of the samples ([filter_features()]'s default
#'        is `1`: a filter keeps anything observed, a core needs a
#'        majority).
#'
#' @param detections  The detection limits of the grid that the plots draw
#'        (`n_present_grid` and `core_sizes`), each read as `detection` is:
#'        all fractions, or all 1 or more (with 0 in either), and of the
#'        kind of `detection`. Default: `NULL`, 0 and then 19 values
#'        log-spaced from 0.001 to the largest relative abundance in the
#'        table (below 1), as microbiome's `plot_core()` draws them; with a
#'        `detection` of 1 or more, from 1 to the largest value.
#'        `detection` is added if missing.
#'
#' @param prevalences  The prevalence thresholds of the grid of core sizes
#'        (`core_sizes`), each read as `prevalence` is: fractions, numbers of
#'        samples, or both. Default: `NULL`, q2-feature-table's fractions
#'        from 0.5 to 0.95 (`seq(0.5, 1, length.out = 11)` without 1, which
#'        is one sample here; add `Inf` for every sample).
#'        `prevalence` is added if missing.
#'
#' @param split  To find the core separately within each level of a column of `data`
#'        (each body site, say), on that level's samples alone: its name, or
#'        one value per sample. The core is each level's own: what is
#'        prevalent in its samples. The curve and scatter plots show the
#'        levels; the heatmap of features is for one. See "Splitting other
#'        analyses" below, and [mieco_split]. `NULL` (the default) for one
#'        analysis of all the samples.
#'
#' @return `core_features()`: a data frame, a mieco result (see [mieco]) of
#'   kinds `c("core_features", "features")` (its plots:
#'   [core_features_plots]), with one row per feature
#'   that has a non-zero value in at least one sample (with `groups`, per
#'   group and feature: in one of the group's samples). Rows are ordered by
#'   group, then core features first, then by prevalence and by mean
#'   abundance (both descending), ties in the table's order. Columns:
#'   \describe{
#'     \item{`group`}{The group (a factor; only with `groups`).}
#'     \item{`feature`}{The feature's name (its index if it has none).}
#'     \item{`n_present`}{The number of samples that have the feature (at
#'       or above `detection`; above 0 for `detection = 0`).}
#'     \item{`prevalence`}{`n_present` over the number of samples (of the
#'       group).}
#'     \item{`mean_abundance`, `median_abundance`}{The mean and median of
#'       the feature's relative abundances (each sample divided by its
#'       total) over the samples (of the group), zeros included.}
#'     \item{`core`}{`TRUE` for a core feature.}
#'   }
#'   Attributes (with `groups`, a value per group where it says so):
#'   \describe{
#'     \item{`method`}{`"core_features"`.}
#'     \item{`detection`, `prevalence`}{As used.}
#'     \item{`n_samples`}{The samples used (a named integer per group).}
#'     \item{`n_absent`}{The features with no non-zero value, which have no
#'       row (per group).}
#'     \item{`n_left_out`}{The samples left out: those whose values are all
#'       0, and with `groups`, those whose group is `NA`.}
#'     \item{`core_abundance`}{Each sample's sum of the relative abundances
#'       of the core features, named by sample (`NA` for a sample whose
#'       values are all 0). With `groups`, a list by group of its samples'
#'       values, each sample's from its own group's core.}
#'     \item{`quantiles`}{q2-feature-table's seven-number summary of each
#'       row: a matrix with one row per row of the result and columns
#'       `"2%"`, `"9%"`, `"25%"`, `"50%"`, `"75%"`, `"91%"` and `"98%"`,
#'       the quantiles of the feature's relative abundances over the
#'       samples (of the group), zeros included, as [stats::quantile()] computes them (its
#'       default, type 7, is also pandas' linear interpolation). Like
#'       `n_present_grid`, it is not subset with the rows.}
#'     \item{`detections`, `prevalences`}{The grids, sorted.}
#'     \item{`n_present_grid`}{An integer matrix: the `n_present` of each
#'       row (rows as the result's) at each of `detections` (columns).}
#'     \item{`core_sizes`}{An integer matrix: the number of core features
#'       at each detection (rows) and prevalence (columns) of the grids;
#'       with `groups`, a list of such matrices, by group.}
#'   }
#'
#'   `core_abundance()`: the core abundance of each sample, a numeric vector
#'   with one value per sample, in their order (named when they are), `NA`
#'   for samples left out. It is a mieco result of kinds `core_abundance`
#'   and `alpha` (sample values, see [mieco_alpha]), titled "Core
#'   Abundance", which [alpha_test()] can test. With `groups`, each sample's from its own group's
#'   core.
#'
#' @details
#' **The rule** (the owner's decision of 2026-12-16: [filter_features()]'s,
#' which [shared_features()] reads too). Both thresholds are inclusive, and
#' each is a fraction when it is above 0 and below 1 and a count when it is
#' 1 or more:
#'
#' | `detection` | a sample has the feature when |
#' | :---------- | :---------------------------- |
#' | `0` (default) | its value is non-zero (`> 0`) |
#' | above 0, below 1 | its share of the sample's total is at least `detection` |
#' | 1 or more | its value (reads, or the table's units) is at least `detection` |
#'
#' | `prevalence` | a feature is core when it is in at least |
#' | :----------- | :--------------------------------------- |
#' | `0` | no sample: every feature is core |
#' | above 0, below 1 (default `0.5`) | \eqn{\lceil p \, n \rceil}{ceiling(p n)} of the \eqn{n} samples, and one |
#' | a whole number, 1 or more | that many samples |
#'
#' With the defaults, a feature is core when it is non-zero in at least half
#' of the samples (5 of 10 is enough). \eqn{p \, n}{p n} is rounded to
#' remove floating-point error, so \eqn{p = 0.85} of 60 samples needs 51.
#' Exactly `1` is a count (one read, one sample): the core of every sample
#' is `prevalence = Inf`. With `groups`, a fraction is a
#' share of each group's samples and a number is a number of samples in
#' each group: "every sample of each group", whatever the groups' sizes, is
#' `prevalence = Inf`.
#' Samples whose values are all 0 are left out, so \eqn{n} counts only the
#' others (unlike [filter_features()], which keeps every sample). The
#' abundances reported are always relative abundances, whatever the kind of
#' `detection`.
#'
#' **Thresholds.** Studies of the core use detection limits from 0.001% to
#' 4.5% and prevalences from 50% to 100% (100% the most common); Neu et
#' al. (2021) advise reporting the core at several of them, since a single
#' cutoff is arbitrary. The result keeps the core over a grid of both, which
#' the default plot shows.
#'
#' **Depth.** A feature's prevalence depends on how deeply the samples were
#' sequenced: rare features are detected more often in deeper samples.
#' Compare cores of samples rarefied to the same depth ([rarefy()]), or use
#' a detection limit above the shallowest samples' \eqn{1 / N}.
#'
#' The kernel is threaded over features, keeps sparse tables sparse, and
#' gives the same results for any `cpus`.
#'
#' @section Differences from microbiome and q2-feature-table:
#' * microbiome's `core_members()` keeps features **above** `detection` in
#'   **more than** a fraction `prevalence` of the samples (more than 50% by
#'   default); mieco's are at least `detection` in at least `prevalence`,
#'   as q2's. microbiome's `include.lowest = TRUE` makes both its tests
#'   inclusive, as here (but for `detection = 0`, which here means
#'   present). For counts, microbiome's strict `detection = d` is
#'   `detection = d + 1` here, and its strict `prevalence = p` of \eqn{n}
#'   samples `prevalence = floor(p * n) + 1` (a number of samples); where
#'   no value equals `d` and \eqn{p \, n}{p n} is no whole number, the two
#'   rules agree. microbiome's `detection` is always a relative abundance;
#'   here `detection = 1` or more is a count.
#' * microbiome's defaults are `detection = 1/100` in `core_members()` and
#'   `0.1/100` in `core_abundance()`; mieco has one default, 0, as q2 and
#'   mia.
#' * microbiome's `plot_core()` heatmap orders features with equal sums of
#'   prevalences by their order in the table; mieco's, by their order in
#'   the result.
#' * microbiome's `core_abundance()` returns `NA` when the core is empty;
#'   mieco's is 0.
#' * microbiome's `plot_core(plot.type = "lineplot")` multiplies
#'   `prevalences` by 0.01, so with prevalences from 0 to 1 (as its help
#'   asks) every line counts the features present in about one sample;
#'   mieco's `core_sizes` use the fractions as given.
#' * q2-feature-table counts non-zero values in the table it is given (here
#'   `detection = 0`), and needs `fraction * n` samples
#'   computed in floating point, so that at its fraction 0.85 of 60 samples
#'   it asks for 52 (\eqn{0.85 \times 60}{0.85 * 60} is a little above 51
#'   in binary); mieco asks for 51. The two agree at every other fraction
#'   up to 59 samples.
#'   Its largest fraction, 1 (every sample), is here the number of samples.
#' * q2's summaries are of the table it is given (counts); mieco's
#'   `quantiles`, means and medians are of relative abundances, as q2's of
#'   a table of relative frequencies.
#'
#' @section Same names in other packages:
#' microbiome has `core_members()`, `core_abundance()` (also
#' `core_abundance()` here: the same idea and arguments, see above) and
#' `plot_core()`; mia has `getCore()` and `getPrevalence()`; QIIME 2 has
#' `qiime feature-table core-features`. Attaching microbiome and mieco
#' together masks one `core_abundance()` with the other.
#'
#' @inheritSection documentation Input Types
#'
#' @inheritSection mieco_split Splitting other analyses
#'
#' @references
#' `r mieco_refs('shade2012', 'neu2021', 'bolyen2019', 'microbiome_package')`
#'
#' @seealso [core_features_plots], [rarefy()]
#'
#' @export
#' @examples
#'     # Features with any reads in at least half of the samples.
#'     res <- core_features(ex_counts)
#'     res
#'     attr(res, 'core_abundance')
#'
#'     # At least 0.1% of the community in every sample (all four: a
#'     # number of samples; prevalence = 1 would be one sample).
#'     core_features(ex_counts, detection = 0.001, prevalence = 4)
#'
#'     # At least 100 reads in at least 2 samples.
#'     core_features(ex_counts, detection = 100, prevalence = 2)
#'
#'     # The same features as filter_features() keeps.
#'     res <- core_features(ex_counts, detection = 0.01, prevalence = 0.75)
#'     res$feature[res$core]
#'     filter_features(ex_counts, detection = 0.01, prevalence = 0.75, value = 'names')
#'
#'     # One core per group.
#'     groups <- rep(c('A', 'B'), length.out = nrow(ex_counts))
#'     res <- core_features(ex_counts, groups)
#'     res
#'
#'     core_abundance(ex_counts, detection = 0.01)
#'
core_features <- function (
    counts, groups = NULL, data = NULL, detection = 0, prevalence = 0.5,
    detections = NULL, prevalences = NULL, margin = 1L,
    split = NULL, cpus = n_cpus() ) {
  mieco_begin('core_features')
  if (!is.null(split)) return (split_run(environment()))

  info <- core_input()
  res  <- core_compute(info, grids = TRUE)
  res
}


#' @rdname core_features
#' @export
core_abundance <- function (
    counts, groups = NULL, data = NULL, detection = 0, prevalence = 0.5,
    margin = 1L, cpus = n_cpus() ) {
  mieco_begin('core_abundance')

  info <- core_input(grids = FALSE)
  core_compute(info, grids = FALSE)
}



#------------------------------------------------------------------------------
# Checks the arguments of core_features(), core_abundance(),
# shared_features() and abundance_classes() (in the caller's environment),
# so that they read `counts`, `groups`, `data`, `detection` and
# `prevalence` the same way. Returns a list of what core_compute() needs.
# With `grids = FALSE` (core_abundance(), shared_features()), `detections`
# and `prevalences` are not read: the grids are `detection` and
# `prevalence` alone.
#
# `detection` and `prevalence` by filter_features()' rule
# (R/feature_rule.r); the abundances reported are always relative
# abundances.
#------------------------------------------------------------------------------
core_input <- function (env = parent.frame(), grids = TRUE) {

  validate_counts(env)
  validate_margin(env)
  kept <- na_rule(env, 'counts', 'groups')  # ?mieco_missing
  n_na <- if (is.null(kept)) 0L else sum(!kept)
  validate_cpus(env)

  counts <- env$counts
  margin <- env$margin
  if (is.logical(counts) && is.matrix(counts)) storage.mode(counts) <- 'double'

  vals <- stored_values(counts)
  if (!is.numeric(vals))
    stop_input('`counts` must be numeric.', arg = 'counts')
  if (!all(is.finite(vals)))
    stop_input('`counts` must not contain NA, NaN, or infinite values.', arg = 'counts')
  if (any(vals < 0))
    stop_input('`counts` must not contain negative values.', arg = 'counts')

  # filter_features()' rule: a fraction or a count each.
  detection  <- fr_detection(env$detection)
  prevalence <- fr_prevalence(env$prevalence)

  detections <- if (grids) env$detections else detection
  if (!is.null(detections)) {
    detections <- fr_detection(detections, 'detections', grid = TRUE)
    if (fr_mixed(c(detections, detection)))
      stop_input(
        '`detection` and `detections` must be of one kind: fractions below 1 ',
        '(shares of each sample\'s total) or values of 1 or more (in the ',
        'table\'s units); 0 goes with either.', arg = 'detections' )
  }

  prevalences <- if (grids) env$prevalences else prevalence
  if (!is.null(prevalences))
    prevalences <- fr_prevalence(prevalences, 'prevalences', grid = TRUE)
  else  # q2-feature-table's fractions but 1, which is now one sample
    prevalences <- seq(0.5, 1, length.out = 11L)[-11L]
  prevalences <- sort(unique(c(prevalences, prevalence)))

  # The kernel's units for the limits: the table's own for limits of 1 or
  # more, else shares (those of the summaries; 0 goes with either).
  lim <- c(detection, detections)
  det_counts <- !any(fr_frac(lim)) && any(lim >= 1)

  # Sizes and names.
  smp  <- count_samples(counts, margin)
  dn   <- switch(
    get_matrix_package(counts),
    base = dimnames(counts), slam = counts$dimnames, Matrix = counts@Dimnames )
  dims <- switch(
    get_matrix_package(counts),
    base = dim(counts), slam = c(counts$nrow, counts$ncol), Matrix = counts@Dim )
  n <- smp$n
  D <- as.integer(dims[[3L - margin]])
  features <- if (length(dn[[3L - margin]])) as.character(dn[[3L - margin]])
              else as.character(seq_len(D))

  # Groups of samples (one group without `groups`); NA groups are left out.
  data <- env$data
  idx  <- NULL
  if (!is.null(data)) {
    if (!is.data.frame(data) && !is.matrix(data))
      stop_input('`data` must be a data.frame.', arg = 'data')
    data <- as.data.frame(data, stringsAsFactors = FALSE)
    rn   <- if (.row_names_info(data) > 0) rownames(data) else NULL
    idx  <- match_rows(smp$labels, n, rn, nrow(data), ref = '`counts`')
  }

  groups  <- env$groups
  grouped <- !is.null(groups)
  if (grouped) {
    src <- if (!is.null(data) && is.character(groups) && length(groups) == 1 &&
               !is.na(groups) && groups %in% names(data)) groups
    g <- per_sample(groups, 'groups', data, idx, smp$labels, n, ref = '`counts`')
    f <- if (is.factor(g)) droplevels(name_na_level(g)) else sorted_factor(g)
    if (nlevels(f) == 0)
      # nocov start: na_rule() stops when every sample's group is NA
      stop_input(
        if (is.null(src)) '`groups`' else paste0('`data` column ', name_list(src)),
        ' has no groups: every value is NA.', arg = 'groups' )
      # nocov end
    lev  <- levels(f)
    code <- ifelse(is.na(f), -1L, as.integer(f) - 1L)
  }
  else {
    lev  <- NULL
    code <- rep(0L, n)
  }

  # Samples with no counts are left out.
  depth <- sample_totals(counts, margin)
  empty <- depth == 0 & code >= 0L
  if (all(empty[code >= 0L]))
    stop_input('Every sample in `counts` is empty (all values are 0).')
  if (any(empty))
    warning(
      'Left out ', sum(empty), ' sample', if (sum(empty) == 1) '' else 's',
      ' whose values are all 0: ',
      name_list(if (is.null(smp$labels)) which(empty) else smp$labels[empty]),
      '.', call. = FALSE )
  code0 <- code             # each sample's group, with the empty ones
  code[empty] <- -1L

  # The grid of detections: by default 0, then 19 values log-spaced from
  # 0.001 to the largest relative abundance (below 1, which is a count), or
  # with a `detection` of 1 or more, from 1 to the largest value, in the
  # samples used.
  if (is.null(detections)) {
    shares <- detection < 1
    tr  <- .Call(
      C_normalize, counts, margin, if (shares) NORM_PERCENT else NORM_NONE,
      numeric(0), FALSE, env$cpus )
    s   <- if (margin == 1L) tr$i else tr$j
    top <- max(tr$x[code[s + 1L] >= 0L])
    lo  <- if (shares) 0.001 else 1
    if (shares) top <- min(top, ac_below(1))
    # The ends exactly (the largest value is at the last limit, and counts),
    # and the rest to 10 digits: a limit that should be 10, or 1%, must not
    # miss it by a rounding that differs between maths libraries.
    detections <- if (top > lo)
      c(0, lo, signif(10 ^ seq(log10(lo), log10(top), length.out = 19L)[2:18], 10), top) else 0
  }
  detections <- sort(unique(c(as.double(detections), detection)))

  list(
    counts = counts, margin = margin, cpus = env$cpus, det_counts = det_counts,
    detection = detection, prevalence = prevalence,
    detections = detections, prevalences = prevalences,
    n = n, D = D, labels = smp$labels, features = features,
    grouped = grouped, lev = lev, code = code, code0 = code0, n_na = n_na )
}



#------------------------------------------------------------------------------
# One pass of C_feature_prevalence() over the table of core_input()'s list
# `info`: each group's and feature's samples at or above each detection
# limit `det_k` (above, for 0), in the limits' units (the table's own with
# `info$det_counts`, else shares), and with `sums`, the sums (and the
# quantiles `probs`) of the relative abundances: a second pass when the
# limits are in the table's units.
#------------------------------------------------------------------------------
core_kernel <- function (info, det_k, probs = numeric(0), sums = TRUE) {
  G    <- max(1L, length(info$lev))
  same <- !info$det_counts
  st <- .Call(
    C_feature_prevalence, info$counts, info$margin,
    if (same) NORM_PERCENT else NORM_NONE,
    as.integer(info$code), G, fr_cut(det_k), if (same) probs else numeric(0), info$cpus )
  if (sums && !same) {
    sm <- .Call(
      C_feature_prevalence, info$counts, info$margin, NORM_PERCENT,
      as.integer(info$code), G, 0, probs, info$cpus )
    st[c('sum', 'median', 'max', 'quantiles')] <- sm[c('sum', 'median', 'max', 'quantiles')]
  }
  st
}



#------------------------------------------------------------------------------
# core_features() (grids = TRUE) or core_abundance() (grids = FALSE) from
# core_input()'s list.
#------------------------------------------------------------------------------
core_compute <- function (info, grids) {

  G     <- max(1L, length(info$lev))
  probs <- if (grids) c(0.02, 0.09, 0.25, 0.5, 0.75, 0.91, 0.98) else numeric(0)
  det_k <- if (grids) sort(unique(c(0, info$detections))) else sort(unique(c(0, info$detection)))

  # The samples at or above each limit (above, for 0), in the limits'
  # units; the summaries of relative abundances.
  st   <- core_kernel(info, det_k, probs, sums = grids)
  need <- fr_need

  n_g    <- st$n_samples
  t_det  <- match(info$detection, det_k)
  t_zero <- match(0, det_k)
  nz     <- matrix(st$n_present[, , t_zero], G)   # non-zero values
  np     <- matrix(st$n_present[, , t_det],  G)   # values detected
  core   <- np >= need(info$prevalence, n_g)      # G x D (recycled by row)

  # Each sample's core abundance: its own group's core features' share of
  # its total.
  cab <- rep(NA_real_, info$n)
  for (k in seq_len(G)) {
    s <- which(info$code == (k - 1L))
    if (length(s) == 0) next
    if (!any(core[k, ])) { cab[s] <- 0; next }
    seg <- ifelse(core[k, ], 0L, -1L)
    cab[s] <- .Call(
      C_comp_bar_segments, info$counts, info$margin, seg, 1L, -1L,
      as.integer(s - 1L), NULL, 0L, 0, info$cpus )$proportions[1, ]
  }
  names(cab) <- info$labels

  if (!grids) {
    # Sample values (?mieco_alpha): alpha_test() can test them.
    attr(cab, 'method') <- 'core_abundance'
    return (new_mieco(cab, c('core_abundance', 'alpha'), title = 'Core Abundance'))
  }


  #--------------------------------------------------
  # The table: one row per group and present feature.
  #--------------------------------------------------
  rows <- vector('list', G)
  for (k in seq_len(G)) {
    j   <- which(nz[k, ] > 0)
    ng  <- n_g[[k]]
    df  <- data.frame(
      feature          = info$features[j],
      n_present        = np[k, j],
      prevalence       = np[k, j] / ng,
      mean_abundance   = st$sum[k, j] / ng,
      median_abundance = st$median[k, j],
      core             = core[k, j],
      stringsAsFactors = FALSE )
    o  <- order(!df$core, -df$prevalence, -df$mean_abundance, method = 'radix')
    df <- df[o, , drop = FALSE]
    j  <- j[o]
    if (info$grouped)
      df <- cbind(data.frame(group = factor(rep(info$lev[[k]], nrow(df)), levels = info$lev)), df)
    rows[[k]] <- list(
      df = df,
      q  = matrix(st$quantiles[k, j, ], length(j), length(probs)),
      g  = matrix(st$n_present[k, j, match(info$detections, det_k)], length(j), length(info$detections)) )
  }

  res <- do.call(rbind, lapply(rows, `[[`, 'df'))
  rownames(res) <- NULL

  quant <- do.call(rbind, lapply(rows, `[[`, 'q'))
  colnames(quant) <- paste0(format(100 * probs, trim = TRUE), '%')
  grid  <- do.call(rbind, lapply(rows, `[[`, 'g'))
  storage.mode(grid) <- 'integer'

  # Core sizes over the grid of detections x prevalences, per group.
  sizes <- lapply(seq_len(G), function (k) {
    nd <- need(info$prevalences, n_g[[k]])
    m <- vapply(
      match(info$detections, det_k),
      function (t) vapply(nd, function (q) sum(st$n_present[k, , t] >= q), integer(1)),
      integer(length(nd)) )
    m <- matrix(as.integer(m), length(nd))
    t(m)
  })

  one <- function (v) { if (info$grouped) names(v) <- info$lev; v }

  attr(res, 'method')         <- 'core_features'
  attr(res, 'detection')      <- info$detection
  attr(res, 'prevalence')     <- info$prevalence
  attr(res, 'n_samples')      <- one(as.integer(n_g))
  attr(res, 'n_absent')       <- one(as.integer(rowSums(nz == 0)))
  attr(res, 'n_left_out')     <- sum(info$code < 0L) + info$n_na
  attr(res, 'core_abundance') <- if (!info$grouped) cab else
    stats::setNames(lapply(seq_len(G) - 1L, function (k) cab[info$code0 == k]), info$lev)
  attr(res, 'quantiles')      <- quant
  attr(res, 'detections')     <- info$detections
  attr(res, 'prevalences')    <- info$prevalences
  attr(res, 'n_present_grid') <- grid
  attr(res, 'core_sizes')     <- if (info$grouped) stats::setNames(sizes, info$lev) else sizes[[1]]
  # The default plot first, as the old plot() chose it; 'groups' only with
  # groups. The abundances are relative (`norm` records it, as
  # abundance_classes() does).
  new_mieco(
    res, c('core_features', 'features'), base = 'data.frame', title = 'Core features',
    plots = if (info$grouped) c('groups', 'detection', 'curve', 'scatter')
            else c('detection', 'curve', 'scatter'),
    norm = 'percent' )
}



#------------------------------------------------------------------------------
# print(): the header's line for each group, e.g. "Core features: 23 of 412
# features, > 0 in >= 50% of samples (30 of 60)".
#------------------------------------------------------------------------------
core_features_label <- function (x) {

  title <- plot_title(x, 'Core features')
  p     <- attr(x, 'prevalence', exact = TRUE)
  d     <- attr(x, 'detection',  exact = TRUE)
  ns    <- attr(x, 'n_samples',  exact = TRUE)
  if (is.null(p) || is.null(d) || is.null(ns) || !'core' %in% names(x)) return (title)

  grouped <- 'group' %in% names(x)
  what    <- fr_text(d, p, if (!grouped && length(ns) == 1L) ns[[1]])

  if (!grouped)
    return (sprintf('%s: %d of %d features, %s', title, sum(x$core), nrow(x), what))

  lev   <- names(ns)
  lines <- vapply(lev, function (g) {
    in_g <- x$group == g
    sprintf('  %s: %d of %d (%d sample%s)', g, sum(x$core[in_g]), sum(in_g), ns[[g]],
            if (ns[[g]] == 1) '' else 's')
  }, character(1))
  c(sprintf('%s, %s:', title, what), lines)
}


# A fraction as a percentage: "50%", "12.5%".
core_pct <- function (p) {
  paste0(trimws(formatC(100 * p, digits = 3L, format = 'g')), '%')
}



#' Plots of Core Features
#'
#' `plot()` of a [core_features()] result draws, by default,
#' [plot_detection()] (without `groups`) or [plot_groups()] (with
#' `groups`); [plot_curve()] and [plot_scatter()] are also available:
#'
#' * [plot_detection()]: a heatmap of the prevalence of the `n_features`
#'   features with the largest sum of prevalences over `detections`
#'   (microbiome's `plot_core()` order), most prevalent at the top, at each
#'   detection limit (columns). The column at `detection` is outlined, and
#'   core features' names are bold.
#' * [plot_groups()] (only for a result made with `groups`): a heatmap of
#'   features \eqn{\times}{x} groups, coloured by prevalence at
#'   `detection`, with a dot on each group's core features; rows are the
#'   features that are core in any group (up to `n_features`, by their
#'   largest prevalence).
#' * [plot_curve()]: the number of core features (the core size) against
#'   the prevalence threshold (`prevalences`, as the share of the samples
#'   each asks for), one line for each of up to 5
#'   detection limits (always including `detection`); with `groups`, one
#'   line per group at `detection` (q2-feature-table's figure).
#' * [plot_scatter()]: each sample's core abundance, one strip of points
#'   per group.
#'
#' @section Arguments:
#' Given to `plot()` or to the `plot_*()` function, after `x`:
#'
#' * `group`: for [plot_detection()] with `groups`: which group to draw (a
#'   name or position). Default: the first.
#' * `n_features`: the most features to draw in the heatmaps. Default
#'   `30`.
#' * `col`: the heatmaps' scale of prevalence, a gradient's name ([list_gradients()], such as `"roma"`; `"-roma"` reverses it) or colours. Default:
#'   `"ylgnbu"`.
#' * `...`: passed on to [graphics::image()] (heatmaps) or
#'   [graphics::plot()], such as `main`, `sub` or `caption`.
#'
#' @return `x`, invisibly.
#'
#' @seealso [core_features()], [mieco_plots]
#'
#' @name core_features_plots
#' @examples
#'     res <- core_features(ex_counts)
#'     plot(res)
#'     plot_curve(res)
#'
#'     groups <- rep(c('A', 'B'), length.out = nrow(ex_counts))
#'     res <- core_features(ex_counts, groups)
#'     plot(res)
#'     plot_detection(res, group = 'B')
#'     plot(res, 'scatter')
#'
NULL


# Draws a core_features() result (see ?core_features_plots).
# (Of a split result without `groups`: one plot with the levels as its groups,
# plot_split_merged(): a strip, or a curve at `detection`, per level. The
# other limits that the curves are drawn at are each level's own.)
split_merge_mieco_core_features <- function (x, type) {
  fits <- attr(x, 'fits', exact = TRUE)
  if ('group' %in% names(x)) return (NULL)
  at  <- function (l, a) attr(fits[[l]], a, exact = TRUE)
  det <- at(1L, 'detection')
  function (nms) {
    y    <- split_with_rows(fits[[1L]], cbind(group = nms[[1L]], as.data.frame(fits[[1L]]), stringsAsFactors = FALSE))
    each <- function (f, none) stats::setNames(lapply(nms, function (l) if (is.null(fits[[l]])) none else f(l)), nms)
    prev <- at(1L, 'prevalences')
    attr(y, 'n_samples')      <- unlist(each(function (l) at(l, 'n_samples'), NA_integer_))
    attr(y, 'n_left_out')     <- sum(vapply(fits, attr, 0, 'n_left_out', exact = TRUE))
    attr(y, 'detections')     <- det
    attr(y, 'core_abundance') <- each(function (l) at(l, 'core_abundance'), NA_real_)
    attr(y, 'core_sizes')     <- each(
      function (l) at(l, 'core_sizes')[match(det, at(l, 'detections')), , drop = FALSE], matrix(NA_real_, 1L, length(prev)) )
    y
  }
}

plot_mieco_core_features <- function (
    x, type = c('detection', 'groups', 'curve', 'scatter'), group = NULL,
    n_features = 30L, col = NULL, ...) {

  args <- list(...)
  # The heat maps' gradient (list_gradients()).
  if (!is.null(col)) args$col <- col
  need <- c('n_samples', 'detections', 'prevalences', 'n_present_grid', 'core_sizes', 'core_abundance')
  if (any(vapply(need, function (a) is.null(attr(x, a, exact = TRUE)), logical(1))) ||
      !is.matrix(attr(x, 'n_present_grid', exact = TRUE)) ||
      nrow(attr(x, 'n_present_grid', exact = TRUE)) != nrow(x))
    stop_input(
      '`x` has lost the attributes its plots read (rows taken with `[` drop ',
      'them): plot the whole core_features() result.', arg = 'x' )

  grouped <- 'group' %in% names(x)
  type    <- if (missing(type)) { if (grouped) 'groups' else 'detection' } else match.arg(type)
  if (type == 'groups' && !grouped)
    stop_input('plot_groups() is only for a result made with `groups`.', arg = 'type')

  n_features <- plot_count(n_features, 'n_features')
  if (n_features < 1) stop_input('`n_features` must be at least 1.', arg = 'n_features')

  ns  <- attr(x, 'n_samples', exact = TRUE)
  lev <- if (grouped) names(ns) else NULL
  k   <- 1L
  if (!is.null(group)) {
    if (!grouped)
      stop_input('`group` is only for a result made with `groups`.', arg = 'group')
    k <- if (is.numeric(group)) group else match(group, lev)
    if (length(k) != 1 || is.na(k) || k < 1 || k > length(lev) || k != round(k))
      stop_input('`group` must name one group of `x`: ', name_list(lev), '.', arg = 'group')
  }

  switch(
    type,
    detection = core_plot_detection(x, k, lev, n_features, args),
    groups    = core_plot_groups(x, lev, n_features, args),
    curve     = core_plot_size(x, lev, args),
    scatter   = core_plot_abundance(x, lev, args) )

  invisible(x)
}



# A caption's note of the samples left out (no group, or all zeros).
core_left_out <- function (x) {
  m <- attr(x, 'n_left_out', exact = TRUE)
  if (is.null(m) || m == 0) NULL else sprintf('%d sample%s left out', m, if (m == 1) '' else 's')
}


# A heatmap of `z` (rows x columns, the first row at the top), coloured by
# prevalence from 0 to 1, with row labels `rlab` (bold where `bold`), column
# labels `clab` and the colour key; the caption under the x axis title.
core_heatmap <- function (z, rlab, bold, clab, main, caption, xlab, args) {

  R   <- nrow(z)
  C   <- ncol(z)
  pal <- scale_colors(plot_arg(args, 'col', NULL), 64L, name = 'ylgnbu')
  brk <- seq(0, 1, length.out = length(pal) + 1L)

  opar <- graphics::par('mai')
  on.exit(graphics::par(mai = opar))
  mai <- opar
  mai[2L] <- max(mai[2L], max(graphics::strwidth(rlab, 'inch', cex = 0.7, font = 2), 0) + 0.25)
  mai[1L] <- max(mai[1L], max(graphics::strwidth(clab, 'inch', cex = 0.7), 0) + 0.6)
  mai[4L] <- max(mai[4L], 1)
  # The x axis title, and the caption under it (the column labels take
  # the room plot_do() would give it).
  csi <- graphics::par('csi')
  xl  <- max(mai[1L] / csi - 1.5, 2)
  cap <- plot_caption_text(plot_arg(args, 'caption', caption), plot_title_w(mai[2L]), args)
  if (!is.null(cap$caption)) mai[1L] <- max(mai[1L], (xl + 1) * csi) + cap$height
  graphics::par(mai = mai)

  plot_do(
    graphics::image, c(list(seq_len(C), seq_len(R), t(z[rev(seq_len(R)), , drop = FALSE])), plot_drop(args, c('col', 'caption'))),
    list(
      col = pal, breaks = brk, axes = FALSE, xlab = '', ylab = '',
      main = main ))
  graphics::mtext(
    rev(rlab), side = 2, at = seq_len(R), las = 1, line = 0.3, cex = 0.7,
    font = ifelse(rev(bold), 2, 1) )
  plot_axis(1, at = seq_len(C), labels = clab, las = 2, tick = FALSE, cex.axis = 0.7)
  graphics::mtext(xlab, side = 1, line = xl, cex = 0.8)
  plot_draw_caption(cap$caption, cap$tc, plot_region()[[3L]] - (xl + 1) * csi - 0.3 * csi * graphics::par('mex'))
  graphics::box()
  dist_plot_key(pal, brk, 'Prevalence')
  invisible(NULL)
}


# The rows of the prevalence grid P to draw, top first: the `n` with the
# largest sums of prevalences, as microbiome's plot_core() orders them (ties
# keep their order in P, the later row drawn higher).
core_detection_rows <- function (P, n) {
  rev(utils::tail(order(rowSums(P), method = 'radix'), n))
}


core_plot_detection <- function (x, k, lev, n_features, args) {

  rows <- if (is.null(lev)) seq_len(nrow(x)) else which(x$group == lev[[k]])
  if (length(rows) == 0)
    stop_input('`x` has no features to plot', if (!is.null(lev)) paste0(' in group ', name_list(lev[[k]])), '.', arg = 'x')
  ng   <- attr(x, 'n_samples', exact = TRUE)[[k]]
  det  <- attr(x, 'detections', exact = TRUE)
  P    <- attr(x, 'n_present_grid', exact = TRUE)[rows, , drop = FALSE] / ng

  o    <- core_detection_rows(P, n_features)
  z    <- P[o, , drop = FALSE]
  feat <- x$feature[rows][o]
  core <- x$core[rows][o]

  cap <- paste(c(
    sprintf('%d sample%s', ng, if (ng == 1) '' else 's'),
    if (!is.null(lev)) paste('group', lev[[k]]),
    core_left_out(x),
    paste('core (bold):', fr_text(attr(x, 'detection', exact = TRUE), attr(x, 'prevalence', exact = TRUE), ng)) ),
    collapse = '; ' )

  core_heatmap(
    z, feat, core, fr_det_label(det),
    main = plot_title(x, 'Core features'), caption = plot_capitalise(cap),
    xlab = if (any(fr_frac(det))) 'Detection limit (share of the sample)' else 'Detection limit',
    args = args )

  # Outline the column of `detection`.
  j <- match(attr(x, 'detection', exact = TRUE), det)
  graphics::rect(j - 0.5, 0.5, j + 0.5, nrow(z) + 0.5, border = PLOT_HIGHLIGHT, lwd = 2, xpd = NA)
}


core_plot_groups <- function (x, lev, n_features, args) {

  feats <- unique(x$feature[x$core])
  if (length(feats) == 0)
    stop_input('`x` has no core features in any group to plot.', arg = 'x')

  G  <- length(lev)
  gi <- match(as.character(x$group), lev)
  fi <- match(x$feature, feats)
  ok <- !is.na(fi)
  P  <- matrix(0, length(feats), G)
  C  <- matrix(FALSE, length(feats), G)
  P[cbind(fi[ok], gi[ok])] <- x$prevalence[ok]
  C[cbind(fi[ok], gi[ok])] <- x$core[ok]

  # The features most prevalent in any group first; ties in order of
  # appearance.
  o <- order(-apply(P, 1, max), method = 'radix')
  o <- utils::head(o, n_features)
  P <- P[o, , drop = FALSE]
  C <- C[o, , drop = FALSE]

  cap  <- paste(c(
    paste('core (dots):', fr_text(attr(x, 'detection', exact = TRUE), attr(x, 'prevalence', exact = TRUE))),
    core_left_out(x) ),
    collapse = '; ' )

  core_heatmap(
    P, feats[o], rep(FALSE, length(o)), lev,
    main = plot_title(x, 'Core features'), caption = plot_capitalise(cap), xlab = 'Group', args = args )

  R  <- nrow(P)
  ij <- which(C, arr.ind = TRUE)
  if (nrow(ij))
    graphics::points(ij[, 2], R + 1 - ij[, 1], pch = 16, cex = 0.6, col = PLOT_HIGHLIGHT)
}


core_plot_size <- function (x, lev, args) {

  det   <- attr(x, 'detections', exact = TRUE)
  prev  <- attr(x, 'prevalences', exact = TRUE)
  sizes <- attr(x, 'core_sizes', exact = TRUE)
  ns    <- attr(x, 'n_samples', exact = TRUE)
  t0    <- match(attr(x, 'detection', exact = TRUE), det)

  # Each prevalence as the share of the samples it asks for (a fraction or
  # a number of samples: fr_need()), by group.
  share <- function (n) if (!is.na(n) && n > 0) fr_need(prev, n) / n else rep(NA_real_, length(prev))  # (a level of a split without a result)

  if (is.null(lev)) {
    # Up to 5 detection limits spread over the grid, with `detection`.
    ts  <- unique(round(seq(1, length(det), length.out = min(5L, length(det)))))
    if (!t0 %in% ts) ts[[which.min(abs(ts - t0))]] <- t0
    ts  <- sort(unique(ts))
    Y   <- t(sizes[ts, , drop = FALSE])
    X   <- matrix(share(ns[[1]]), length(prev), ncol(Y))
    lab <- ifelse(det[ts] == 0, '> 0', paste('>=', fr_det_label(det[ts])))
    ttl <- 'Detection limit'
  }
  else {
    Y   <- vapply(sizes, function (m) as.double(m[t0, ]), double(length(prev)))
    Y   <- matrix(Y, length(prev))
    X   <- vapply(ns, share, double(length(prev)))
    X   <- matrix(X, length(prev))
    lab <- lev
    ttl <- paste('Detected:', fr_det_text(det[[t0]]))
  }
  # In panels: a colour for each group of every panel.
  keys <- if (is.null(lev)) lab else panel_keys(lab)
  cols <- plot_palette(length(keys))
  xr   <- range(X, na.rm = TRUE)
  if (!all(is.finite(xr))) xr <- c(0, 1)  # nocov: as above
  if (xr[[1L]] == xr[[2L]]) xr[[1L]] <- max(0, xr[[1L]] - 0.5)  # one sample, so one threshold

  plot_do(
    graphics::plot.default, c(list(xr, c(0, max(Y, 1, na.rm = TRUE))), args),
    list(
      type = 'n', las = 1, main = plot_title(x, 'Core features'),
      caption = core_left_out(x),
      xlab = 'Prevalence threshold (share of samples)', ylab = 'Number of core features' ),
    legend = plot_legend_spec('right', keys, col = cols, pch = 16, lty = 1, title = ttl) )
  for (i in seq_len(ncol(Y))) {
    o <- order(X[, i], method = 'radix')
    graphics::lines(X[o, i], Y[o, i], type = 'o', pch = 16, col = cols[[match(lab[[i]], keys)]], lwd = 1.5)
  }
}


core_plot_abundance <- function (x, lev, args) {

  cab <- attr(x, 'core_abundance', exact = TRUE)
  if (!is.list(cab)) cab <- list(cab)
  strip <- rep(seq_along(cab), lengths(cab))
  y     <- unlist(cab, use.names = FALSE)
  ok    <- !is.na(y)
  strip <- strip[ok]
  y     <- y[ok]
  # In panels, a place for the groups of every panel.
  all   <- if (panel_is_one()) panel_places(lev) else lev
  at    <- if (is.null(all)) seq_along(cab) else match(lev, all)
  cols  <- plot_palette(max(length(all), length(cab)))
  strip <- at[strip]

  plot_do(
    graphics::plot.default, c(list(strip, y), args),
    list(
      col = cols[strip], pch = 16, xaxt = if (!plot_in_panel()) 'n', las = 1,
      xlim = c(0.5, max(length(all), length(cab)) + 0.5), ylim = c(0, max(y, 0.01)),
      main = plot_title(x, 'Core features'), caption = core_left_out(x),
      xlab = '', ylab = 'Core abundance (share of each sample)' ),
    xcat = if (plot_in_panel() && !is.null(all)) list(at = seq_along(all), labels = all))
  if (!plot_in_panel() && !is.null(lev)) plot_axis(1, at = seq_along(lev), labels = lev)
}
