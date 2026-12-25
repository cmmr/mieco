# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# abundance_classes(): abundant, rare, and conditionally rare or abundant
# taxa, by the published thresholds (Dai et al. 2016; Chen et al. 2019; see
# plans/abundance_classes.md). One pass of core_features()' kernel,
# C_feature_prevalence() (src/core/feature_prevalence.c), gives each feature's
# number of samples at or above each threshold, its smallest and largest
# relative abundance, and its sum; the classes follow from those.



#' Abundant, Rare and Conditionally Rare or Abundant Taxa
#'
#' Classes each feature (taxon, OTU, ASV) by its relative abundance in
#' every sample as **abundant**, **rare**, or **conditionally** rare or
#' abundant, the six classes that environmental microbiome studies use to
#' split a community into abundant and rare sub-communities (the "rare
#' biosphere") and repeat their analyses on each.
#'
#' @inheritParams documentation
#'
#' @param counts  A table of counts or of relative abundances (samples
#'        \eqn{\times}{x} features), or any of the objects listed under
#'        **Input Types**, with values of at least 0. Each sample is divided
#'        by its total. Samples whose values are all 0 are left out, with a
#'        warning.
#'
#' @param groups  Optional: class the features separately within each group
#'        of samples (a habitat, a season, ...), as studies that compare
#'        habitats do. One value per sample, matched to the samples by name
#'        when both are named, else in the samples' order; or, with `data`,
#'        the name of one of its columns. Samples whose group is `NA` are
#'        left out. Default: `NULL`, one set of classes over every sample.
#'
#' @param data  Optional sample metadata: a data frame with one row per
#'        sample, holding `groups` as a column. Rows are matched to the
#'        samples in `counts` by row name; without row names, they must be in
#'        the same order as the samples. Default: `NULL`.
#'        Samples with a missing value (`NA`) in a variable the call uses are
#'        left out, with a warning: see [mieco_missing].
#'
#' @param abundant  The threshold of abundance, a relative abundance: a
#'        feature is abundant in a sample when its relative abundance is
#'        **at least** `abundant`. A number between `rare` and 1. Default:
#'        `0.01` (1%).
#'
#' @param rare  The threshold of rarity, a relative abundance: a feature is
#'        rare in a sample when its relative abundance is **below** `rare`. A
#'        number between 0 and `abundant`. Default: `1e-4` (0.01%); some
#'        studies use `0.001` (0.1%).
#'
#' @param rule  How features are classed: `"all_samples"` (the default), by
#'        their relative abundance in each sample, into the six classes
#'        below; or `"mean"`, by their mean relative abundance over the
#'        samples, into abundant (at least `abundant`), rare (below `rare`)
#'        and moderate (the rest) only.
#'
#' @param split  To class the features separately within each level of a column of
#'        `data` (each body site, say), on that level's samples alone: its
#'        name, or one value per sample. A feature can be abundant in one
#'        level and rare in another. The plots have a panel per level. See
#'        "Splitting other analyses" below, and [mieco_split]. `NULL` (the
#'        default) for one analysis of all the samples.
#'
#' @return A data frame, a mieco result (see [mieco]) of kinds
#'   `c("abundance_classes", "features")` (its plots:
#'   [abundance_classes_plots]), with one row per feature, in the table's
#'   order (with `groups`, one per group and feature, by group). Columns:
#'   \describe{
#'     \item{`group`}{The group (a factor; only with `groups`).}
#'     \item{`feature`}{The feature's name (its index if it has none).}
#'     \item{`class`}{Only with `rule = "all_samples"`: a factor with
#'       levels `AAT`, `ART`, `MT`, `CRT`, `CAT` and `CRAT` (see Details);
#'       `NA` for a feature whose values are all 0 (in the group).}
#'     \item{`pooled`}{A factor with levels `abundant`, `moderate` and
#'       `rare`: with `rule = "all_samples"`, abundant for `AAT`, `CAT` and
#'       `CRAT`, moderate for `MT`, rare for `CRT` and `ART`; with `rule =
#'       "mean"`, the class by the mean. `NA` for a feature whose values are
#'       all 0.}
#'     \item{`min`, `max`, `mean`}{The smallest, largest and mean relative
#'       abundance of the feature over the samples (of the group), zeros
#'       included.}
#'     \item{`n_present`}{The number of samples with the feature (a value
#'       above 0).}
#'     \item{`n_abundant`, `n_rare`}{The number of samples in which the
#'       feature is abundant (at least `abundant`) and rare (below `rare`,
#'       zeros included).}
#'   }
#'   Attributes:
#'   \describe{
#'     \item{`method`}{`"abundance_classes"`.}
#'     \item{`abundant`, `rare`, `rule`}{As used.}
#'     \item{`n_samples`}{The samples used (with `groups`, a named integer
#'       per group).}
#'     \item{`n_left_out`}{The samples left out: those whose values are all
#'       0, and with `groups`, those whose group is `NA`.}
#'   }
#'
#' @details
#' With \eqn{a}{a} = `abundant` and \eqn{r}{r} = `rare`, the six classes of
#' Dai et al. (2016) and Chen et al. (2019), which each feature falls into
#' exactly one of:
#'
#' | Class | Name | Relative abundance |
#' |:------|:-----|:-------------------|
#' | `AAT` | always abundant | \eqn{\ge a}{>= a} in every sample |
#' | `ART` | always rare | \eqn{< r}{< r} in every sample |
#' | `MT` | moderate | \eqn{\ge r}{>= r} and \eqn{< a}{< a} in every sample |
#' | `CRT` | conditionally rare | \eqn{< a}{< a} in every sample, and \eqn{< r}{< r} in some, not all |
#' | `CAT` | conditionally abundant | \eqn{\ge r}{>= r} in every sample, and \eqn{\ge a}{>= a} in some, not all |
#' | `CRAT` | conditionally rare or abundant | \eqn{< r}{< r} in some samples and \eqn{\ge a}{>= a} in others |
#'
#' A zero counts as rare. The class depends only on the feature's smallest
#' and largest relative abundance (`min` and `max`), which [plot_scatter()]
#' draws against each other. Studies then pool the classes into the
#' abundant sub-community (`AAT`, `CAT` and `CRAT`, Chen et al.'s
#' "dominant" taxa) and the rare one (`CRT` and `ART`, which Chen et al.
#' also analyse apart), with `MT` in neither: the `pooled` column. Keep
#' one sub-community's features with
#' `counts[, res$feature[res$pooled %in% "rare"]]`, as the examples do.
#'
#' The **regional** rule (`rule = "mean"`) classes features by their mean
#' relative abundance over the samples instead, with the same thresholds
#' and edges.
#'
#' **Thresholds.** \eqn{a = 1\%}{a = 1\%} and \eqn{r = 0.01\%}{r = 0.01\%}
#' (Chen et al. 2019; Xue et al. 2018) are the most common; Dai et al.
#' (2016) used \eqn{r = 0.1\%}{r = 0.1\%}. The classes depend on how deeply
#' the samples were sequenced: a sample of \eqn{N} reads cannot hold a
#' non-zero relative abundance below \eqn{1 / N}, so compare samples of
#' similar depth (or rarefied ones, [rarefy()]).
#'
#' The kernel is [core_features()]' (one pass over the table, threaded over
#' features, keeping sparse tables sparse), so results are the same for any
#' `cpus`.
#'
#' @section Differences from the papers:
#' The papers apply the rules with their own scripts, which give no rule
#' for a feature absent from every sample (it would be `ART` by the
#' letter); here its class is `NA`, so the rare classes hold only features
#' that were seen.
#'
#' @inheritSection documentation Input Types
#'
#' @inheritSection mieco_split Splitting other analyses
#'
#' @references
#' `r mieco_refs('lynch2015', 'dai2016', 'xue2018', 'chen2019')`
#'
#' @seealso [abundance_classes_plots], [core_features()]
#'
#' @export
#' @examples
#'     res <- abundance_classes(ex_counts)
#'     res
#'
#'     # The rare sub-community, for further analyses.
#'     rare <- ex_counts[, res$feature[res$pooled %in% 'rare']]
#'
#'     # By mean relative abundance, with Dai et al.'s rare threshold.
#'     abundance_classes(ex_counts, rare = 0.001, rule = 'mean')
#'
#'     # Within each group.
#'     groups <- rep(c('A', 'B'), length.out = nrow(ex_counts))
#'     abundance_classes(ex_counts, groups)
#'
abundance_classes <- function (
    counts, groups = NULL, data = NULL, abundant = 0.01, rare = 1e-4,
    rule = 'all_samples', margin = 1L, split = NULL, cpus = n_cpus() ) {
  mieco_begin('abundance_classes')
  if (!is.null(split)) return (split_run(environment()))

  # core_input() checks the table, groups and samples as core_features()
  # does; it reads these two, which here are fixed.
  detection  <- 0
  prevalence <- 0.5
  info <- core_input(grids = FALSE)

  ok_frac <- function (v) is.numeric(v) && length(v) == 1 && is.finite(v) && v > 0 && v < 1
  if (!ok_frac(abundant))
    stop_input('`abundant` must be a single number between 0 and 1.', arg = 'abundant')
  if (!ok_frac(rare) || rare < .Machine$double.xmin)
    stop_input('`rare` must be a single number between 0 and 1.', arg = 'rare')
  abundant <- as.double(abundant)
  rare     <- as.double(rare)
  if (rare >= abundant)
    stop_input(
      '`rare` (', rare, ') must be below `abundant` (', abundant, ').', arg = 'rare' )

  k <- if (is.character(rule) && length(rule) == 1 && !is.na(rule))
         pmatch(tolower(rule), c('all_samples', 'mean'))
  if (is.null(k) || is.na(k))
    stop_input('`rule` must be "all_samples" or "mean".', arg = 'rule')
  rule <- c('all_samples', 'mean')[[k]]

  ac_compute(info, abundant, rare, rule)
}



# The largest double below each of `x` (positive, normal numbers): a value
# is at least x exactly when it is above this, so the kernel's strict
# detection limits count values at or above a threshold.
ac_below <- function (x) {
  e <- floor(log2(x))
  e <- e - (2 ^ e > x)          # in case log2() rounded up ...
  e <- e + (2 ^ (e + 1) <= x)   # ... or down
  ulp <- 2 ^ (e - 52)
  # Below a power of 2 the spacing halves, down to the smallest subnormal.
  ifelse(x == 2 ^ e, x - pmax(ulp / 2, 2 ^ -1074), x - ulp)
}


AC_CLASSES <- c('AAT', 'ART', 'MT', 'CRT', 'CAT', 'CRAT')
AC_POOLED  <- c('abundant', 'moderate', 'rare')
AC_NAMES   <- c(
  AAT = 'Always abundant', ART = 'Always rare', MT = 'Moderate',
  CRT = 'Conditionally rare', CAT = 'Conditionally abundant',
  CRAT = 'Conditionally rare or abundant' )


#------------------------------------------------------------------------------
# The result, from core_input()'s list.
#------------------------------------------------------------------------------
ac_compute <- function (info, abundant, rare, rule) {

  G   <- max(1L, length(info$lev))
  br  <- ac_below(rare)
  ba  <- ac_below(abundant)
  det <- sort(unique(c(0, br, ba)))

  # min is quantile type 7 at probability 0: the smallest value.
  st <- .Call(
    C_feature_prevalence, info$counts, info$margin, NORM_PERCENT,
    as.integer(info$code), G, det, 0, info$cpus )

  n_g  <- st$n_samples
  pres <- function (d) matrix(st$n_present[, , match(d, det)], G)
  nz   <- pres(0)    # values above 0
  ge_r <- pres(br)   # values at least `rare`
  ge_a <- pres(ba)   # values at least `abundant`

  rows <- vector('list', G)
  for (k in seq_len(G)) {

    ng   <- n_g[[k]]
    seen <- nz[k, ] > 0
    mn   <- st$quantiles[k, , 1L]
    mx   <- st$max[k, ]
    mean <- st$sum[k, ] / ng
    if (ng == 0) mn <- mx <- mean <- rep(NA_real_, info$D)

    if (rule == 'all_samples') {
      r_all  <- ge_r[k, ] == 0           # rare in every sample
      a_all  <- ge_a[k, ] == ng          # abundant in every sample
      r_some <- ge_r[k, ] < ng           # rare in some sample
      a_some <- ge_a[k, ] > 0            # abundant in some sample
      cls <- ifelse(a_all, 'AAT',
             ifelse(r_all, 'ART',
             ifelse(r_some & a_some, 'CRAT',
             ifelse(r_some, 'CRT',
             ifelse(a_some, 'CAT', 'MT') ))))
      cls[!seen] <- NA
      pooled <- c(
        AAT = 'abundant', CAT = 'abundant', CRAT = 'abundant', MT = 'moderate',
        CRT = 'rare', ART = 'rare' )[cls]
    }
    else {
      cls    <- NULL
      pooled <- ifelse(mean >= abundant, 'abundant', ifelse(mean < rare, 'rare', 'moderate'))
      pooled[!seen] <- NA
    }

    df <- data.frame(feature = info$features, stringsAsFactors = FALSE)
    if (!is.null(cls)) df$class <- factor(cls, levels = AC_CLASSES)
    df$pooled     <- factor(unname(pooled), levels = AC_POOLED)
    df$min        <- mn
    df$max        <- mx
    df$mean       <- mean
    df$n_present  <- as.integer(nz[k, ])
    df$n_abundant <- as.integer(ge_a[k, ])
    df$n_rare     <- as.integer(ng - ge_r[k, ])
    if (info$grouped)
      df <- cbind(data.frame(group = factor(rep(info$lev[[k]], info$D), levels = info$lev)), df)
    rows[[k]] <- df
  }

  res <- do.call(rbind, rows)
  rownames(res) <- NULL

  n_samples <- as.integer(n_g)
  if (info$grouped) names(n_samples) <- info$lev

  attr(res, 'method')     <- 'abundance_classes'
  attr(res, 'abundant')   <- abundant
  attr(res, 'rare')       <- rare
  attr(res, 'rule')       <- rule
  attr(res, 'n_samples')  <- n_samples
  attr(res, 'n_left_out') <- sum(info$code < 0L) + info$n_na
  new_mieco(
    res, c('abundance_classes', 'features'), base = 'data.frame',
    title = 'Abundance Classes', norm = 'percent' )
}



#------------------------------------------------------------------------------
# print(): the header's lines, e.g. "Abundance Classes: abundant at least 1%,
# rare below 0.01%, in each sample", then the count of each class.
#------------------------------------------------------------------------------
abundance_classes_label <- function (x) {

  title <- plot_title(x, 'Abundance Classes')
  a     <- attr(x, 'abundant', exact = TRUE)
  r     <- attr(x, 'rare',     exact = TRUE)
  rule  <- attr(x, 'rule',     exact = TRUE)
  if (is.null(a) || is.null(r) || is.null(rule) || !'pooled' %in% names(x)) return (title)

  head <- sprintf(
    '%s: abundant at least %s, rare below %s, %s', title, core_pct(a), core_pct(r),
    if (rule == 'mean') 'by mean relative abundance' else 'in each sample' )

  counts <- function (rows) {
    p  <- table(x$pooled[rows])
    na <- sum(is.na(x$pooled[rows]))
    if ('class' %in% names(x)) {
      cl  <- table(x$class[rows])
      sub <- list(abundant = c('AAT', 'CAT', 'CRAT'), moderate = 'MT', rare = c('CRT', 'ART'))
      txt <- vapply(AC_POOLED, function (p_) sprintf(
        '%s %d (%s)', p_, p[[p_]],
        paste(sub[[p_]], cl[sub[[p_]]], collapse = ', ') ), character(1))
    }
    else {
      txt <- sprintf('%s %d', AC_POOLED, as.integer(p[AC_POOLED]))
    }
    paste0(paste(txt, collapse = '; '), if (na) sprintf('; absent %d', na))
  }

  if (!'group' %in% names(x)) return (c(head, paste0('  ', counts(seq_len(nrow(x))))))
  lev <- levels(x$group)
  c(head, vapply(lev, function (g) sprintf('  %s: %s', g, counts(x$group == g)), character(1)))
}

print_mieco_abundance_classes <- function (x, ...) print_table_result(x, ...)



#' Plots of Abundance Classes
#'
#' `plot()` of an [abundance_classes()] result draws [plot_occurrence()]
#' by default; [plot_scatter()] is also available. Each point is a feature,
#' coloured by its class (with `rule = "mean"`, its pooled class); features
#' absent from every sample are not drawn.
#'
#' * [plot_occurrence()]: the abundance-occupancy plot, each feature's
#'   occurrence (the share of samples it is present in) against its mean
#'   relative abundance (log scale), with dashed lines at the two
#'   thresholds. With the default rule, the thresholds apply to each
#'   sample's relative abundance, not to the mean, so a feature's place
#'   relative to the lines only hints at its class.
#' * [plot_scatter()]: each feature's largest relative abundance against
#'   its smallest (both on log scales, a zero at the left edge, marked 0),
#'   with dashed lines at the two thresholds on both axes. The lines split
#'   the plot into the six classes' regions.
#'
#' @section Arguments:
#' Given to `plot()` or to the `plot_*()` function, after `x`:
#'
#' * `group`: for a result made with `groups`: which group to draw (a name
#'   or position). Default: the first.
#' * `legend`: where the legend goes, outside the plot: `"right"` (the default) or `"bottom"`, or `NULL` (or `FALSE`) for none.
#' * `...`: passed on to [graphics::plot()], such as `main`, `pch`, `cex`
#'   or `caption`. The axes of relative abundance are drawn in log10 units,
#'   labelled in percent: an `xlim` of `c(-4, -1)` runs from 0.01% to 10%.
#'
#' @return `x`, invisibly.
#'
#' @seealso [abundance_classes()], [mieco_plots]
#'
#' @name abundance_classes_plots
#' @examples
#'     res <- abundance_classes(ex_counts)
#'     plot(res)
#'     plot_scatter(res)
#'
NULL


AC_COLS <- c(
  AAT = '#B2182B', CAT = '#EF8A62', CRAT = '#9970AB', MT = 'grey55',
  CRT = '#67A9CF', ART = '#2166AC',
  abundant = '#B2182B', moderate = 'grey55', rare = '#2166AC' )


# Draws an abundance_classes() result (see ?abundance_classes_plots).
plot_mieco_abundance_classes <- function (
    x, type = c('occurrence', 'scatter'), group = NULL, legend = 'right', ...) {

  type <- match.arg(type)
  pos  <- plot_legend_pos(legend)
  args <- list(...)
  ns   <- attr(x, 'n_samples', exact = TRUE)
  a    <- attr(x, 'abundant',  exact = TRUE)
  r    <- attr(x, 'rare',      exact = TRUE)
  if (is.null(ns) || is.null(a) || is.null(r) || !all(c('pooled', 'min', 'max', 'mean') %in% names(x)))
    stop_input(
      '`x` has lost the attributes its plots read (rows taken with `[` drop ',
      'them): plot the whole abundance_classes() result.', arg = 'x' )

  grouped <- 'group' %in% names(x)
  lev     <- if (grouped) names(ns) else NULL
  k       <- 1L
  if (!is.null(group)) {
    if (!grouped)
      stop_input('`group` is only for a result made with `groups`.', arg = 'group')
    k <- if (is.numeric(group)) group else match(group, lev)
    if (length(k) != 1 || is.na(k) || k < 1 || k > length(lev) || k != round(k))
      stop_input('`group` must name one group of `x`: ', name_list(lev), '.', arg = 'group')
  }
  res <- x
  if (grouped) x <- x[x$group == lev[[k]], , drop = FALSE]

  by  <- if ('class' %in% names(x)) 'class' else 'pooled'
  cl  <- as.character(x[[by]])
  ok  <- !is.na(cl)
  if (!any(ok))
    stop_input(
      '`x` has no features to plot', if (grouped) paste0(' in group ', name_list(lev[[k]])), '.',
      arg = 'x' )
  n_absent <- sum(!ok)
  x   <- x[ok, , drop = FALSE]
  cl  <- cl[ok]
  ng  <- ns[[k]]

  one <- panel_is_one()  # what is only this panel's isn't for the figure's caption
  cap <- paste(c(
    if (!one) sprintf('%d sample%s', ng, if (ng == 1) '' else 's'),
    if (grouped) paste('group', lev[[k]]),
    if (!one) core_left_out(res),
    sprintf('dashed lines: %s and %s', core_pct(r), core_pct(a)),
    if (n_absent && !one) sprintf('%d absent feature%s not drawn', n_absent, if (n_absent == 1) '' else 's') ),
    collapse = '; ' )

  # The legend of the classes, outside the plot.
  leg <- NULL
  if (!is.null(pos)) {
    levs <- if (by == 'class') AC_CLASSES else AC_POOLED
    levs <- if (one) levs[levs %in% panel_keys(levs[levs %in% cl])] else levs[levs %in% cl]
    tab  <- table(factor(cl, levels = levs))
    lab  <- if (by == 'class') levs else plot_cap(levs)
    if (!one) lab <- sprintf('%s (%d)', lab, as.integer(tab))
    leg  <- plot_legend_spec(pos, lab, col = AC_COLS[levs], pch = 16)
  }

  if (type == 'occurrence') {
    # log10 of the abundances on a linear axis, labelled in percent.
    xv   <- log10(x$mean)
    yv   <- x$n_present / ng
    xlim <- plot_arg(args, 'xlim', range(xv, log10(c(r, a))))  # (panels': shared)
    plot_do(
      graphics::plot.default, c(list(xv, yv), args),
      list(
        main = plot_title(res, 'Abundance Classes'), caption = plot_capitalise(cap),
        las = 1, pch = 16, xlim = xlim, ylim = c(0, 1),
        col = grDevices::adjustcolor(AC_COLS[cl], 0.75),
        xlab = 'Mean relative abundance', ylab = 'Occurrence (share of samples)' ),
      xcat = ac_pct_ticks(xlim, c(r, a)), legend = leg )
    graphics::abline(v = log10(c(r, a)), lty = 2, col = PLOT_MUTED)
  }
  else {
    # Zeros (the smallest value is often 0) sit at a floor below the
    # smallest positive value, marked 0.
    pos_v <- c(x$min[x$min > 0], x$max, r)
    flr   <- panel_least(min(pos_v) / 4)
    xv    <- log10(ifelse(x$min > 0, x$min, flr))
    yv    <- log10(x$max)
    xlim  <- log10(range(flr, pos_v, a))
    ylim  <- plot_arg(args, 'ylim', c(min(yv, log10(r)), xlim[[2]]))
    xlim  <- plot_arg(args, 'xlim', xlim)
    plot_do(
      graphics::plot.default, c(list(xv, yv), args),
      list(
        main = plot_title(res, 'Abundance Classes'), caption = plot_capitalise(cap),
        las = 1, pch = 16, xlim = xlim, ylim = ylim,
        col = grDevices::adjustcolor(AC_COLS[cl], 0.75),
        xlab = 'Smallest relative abundance', ylab = 'Largest relative abundance' ),
      xcat = ac_pct_ticks(xlim, c(r, a), zero = if (any(x$min == 0) || panel_is_one()) log10(flr)),
      ycat = ac_pct_ticks(ylim, c(r, a)), legend = leg )
    graphics::abline(v = log10(c(r, a)), h = log10(c(r, a)), lty = 2, col = PLOT_MUTED)
    graphics::abline(0, 1, col = 'grey80')
  }

  invisible(res)
}


# The ticks of an axis of log10 relative abundances over `lim`, labelled in
# percent ("0.01%", "1%"): at each power of 10 (the thresholds `thr` when
# fewer than two fall within), with a tick marked 0 at `zero` (the floor,
# in log10, where zeros are drawn), if given.
ac_pct_ticks <- function (lim, thr, zero = NULL) {
  k  <- seq(ceiling(lim[[1]] - 1e-9), floor(lim[[2]] + 1e-9))
  at <- if (length(k) >= 2 && k[[1]] <= k[[length(k)]]) k else log10(thr)
  if (!is.null(zero)) at <- at[at > zero + log10(2.5)]
  lab <- vapply(100 * 10 ^ at, function (v) paste0(format(v, scientific = FALSE, drop0trailing = TRUE, digits = 3L), '%'), '')
  if (!is.null(zero)) { at <- c(zero, at); lab <- c('0', lab) }
  list(at = at, labels = lab)
}
