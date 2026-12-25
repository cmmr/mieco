# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


#' Composition Barplot
#'
#' Stacked bars of relative abundance, one per sample, drawn so that they
#' can be read: the samples ordered by their compositions (neighbouring bars
#' are similar), the most abundant features on the common baseline, and,
#' with `feature_groups`, one hue per higher-level group (such as a phylum)
#' with shades for its most abundant members (microshades' idea; Dahl et al.
#' 2022). An optional heatmap of centred log ratios below the bars gives
#' every drawn feature its own aligned row.
#'
#' The bars show **proportions only**: each sample closed to 1. They are not
#' a compositional analysis, and they say nothing about how much of anything
#' a sample held. For absolute loads, scale the counts with [qmp_scale()]
#' and draw them with [graphics::barplot()]; for compositional readings of
#' the same samples, see the heatmap (`heatmap = TRUE`), [aitchison()]
#' distances with [pcoa()], the covariance biplot of [pca()] with `norm =
#' "clr"` (`plot(..., scaling = "covariance")`), [plot_ternary()] for three
#' parts at a time, and [variation_array()].
#'
#' @inheritParams documentation
#'
#' @param counts  A count table (samples \eqn{\times} features), or
#'        proportions; see **Input Types**. Samples whose counts are all
#'        zero are left out, with a warning.
#'
#' @param groups  Draws the samples in panels, one per group, separated by
#'        a gap and labelled beneath: the name of a column of `data`, or a
#'        vector with one value per sample (matched by name when both are
#'        named, as for [permanova()]). Every distinct value is a group, in
#'        the order of a factor's levels or else sorted; `NA` is a group of
#'        its own. Samples are never averaged. Default: `NULL`, no panels.
#'
#' @param data  A data frame of sample metadata, with one row per sample, when
#'        `groups` names one of its columns.
#'        Samples with a missing group (`NA`) are drawn as a group of their
#'        own: see [mieco_missing].
#'
#' @param feature_groups  Each feature's higher-level group, such as its
#'        phylum: a vector with one value per feature, matched to the
#'        features by name when its values are named by every feature of
#'        `counts`, else by position. `NA` is the group `"Unassigned"`. Or, when `counts` is a phyloseq, rbiom,
#'        (Tree)SummarizedExperiment or moxi object with a taxonomy, the name
#'        of one of its ranks, such as `"Phylum"` (ignoring case).
#'        Default: `NULL`, no grouping.
#'
#' @param n_features  How many features to draw: without `feature_groups`,
#'        the `n_features` with the largest mean proportion (default `12`);
#'        with them, the `n_features` most abundant members of each drawn
#'        group (default `4`, microshades' maximum). A whole number of at
#'        least 1, or `Inf` for all.
#'
#' @param n_feature_groups  With `feature_groups`, how many groups to draw
#'        in colour: those with the largest mean proportion. The others are
#'        pooled as `"Other"`. A whole number of at least 1, or `Inf`.
#'        Default: `5`.
#'
#' @param clust  How to order the samples (within each group, with
#'        `groups`), from their [aitchison()] distances: `"pcoa"` (the
#'        default) along the first axis of [pcoa()], which is the first
#'        principal component of their centred log ratios; one of
#'        [stats::hclust()]'s linkage methods (`"average"`, `"complete"`,
#'        `"single"`, `"ward.D"`, `"ward.D2"`, `"mcquitty"`, `"median"` or
#'        `"centroid"`) for its leaf order; or `"none"`, `FALSE` or `NULL`
#'        for their input order. The same values as [beta_div()]'s `clust`.
#'
#' @param heatmap  Also draw, below the bars, a heatmap of the drawn
#'        features' centred log ratios (see Details). Default: `FALSE`.
#'
#' @param pseudocount  Added to every count before taking logs, for the
#'        ordering and the heatmap only: the bars show the proportions
#'        themselves. `"auto"` (the default) adds nothing when `counts` has no zeros, else
#'        half the smallest value above zero, to two significant digits (0.5
#'        for counts), and says so (see [mieco_conditions]); `NULL` is the
#'        same.
#'
#' @param legend  Where to draw the legend, outside the plot: `"right"` (the
#'        default), `"bottom"`, or `NULL` (or `FALSE`) for none.
#'
#' @param col  Colours to replace the defaults: one per drawn segment, in
#'        stack order (bottom to top), or named by segment (see Value) to
#'        replace only those.
#'
#' @param split  Draws a panel per level of a column of `data` (each body site,
#'        say), with one legend: its name, or one value per sample, as
#'        `groups`, which can then arrange the bars within each panel. The
#'        features, their colours and the order of the samples are chosen
#'        once, from the samples of every level, so that the panels can be
#'        compared. Samples with a missing value (`NA`) in it are left out.
#'        `NULL` (the default) for one plot. See [mieco_split]. Not with
#'        `heatmap = TRUE`, which divides the page itself.
#'
#' @param ...  Passed on to [graphics::barplot()], such as `ylab` or
#'        `cex.names`. `main` replaces the title (by default, such as
#'        "Composition of 49 Samples by site": the number of samples drawn,
#'        and `groups` when it names a column of `data`); `sub` adds a
#'        subtitle under it, and `caption` replaces the caption under the
#'        plot (`caption = ""` drops it). With `split`, also which levels to
#'        draw (`panels`), how many at most (`max_panels`) and which axes they
#'        share (`shared_axes`: `"y"`, the default, or `"both"` for bars of one
#'        width): see "Plots" in [mieco_split].
#'
#' @details
#' **Which features.** Each sample's counts are divided by their sum, and
#' the features are ranked by their mean proportion over the samples (ties
#' in their order in `counts`).
#'
#' * Without `feature_groups`: the `n_features` most abundant features are
#'   drawn, and the rest summed into `"Other"`.
#' * With `feature_groups`: the `n_feature_groups` groups with the largest
#'   mean proportion (the sum of their members') are drawn; within each,
#'   its `n_features` most abundant members, and the rest of the group as
#'   `"Other <group>"`. The remaining groups are pooled as `"Other"`.
#'   microshades ranks by the sum over samples instead, which ranks the
#'   same.
#'
#' Features whose proportion is zero in every sample are never drawn, and
#' segments that would hold nothing are left out.
#'
#' **Stack order**, from the bottom: the drawn groups from most to least
#' abundant, within each its members from most to least abundant and then
#' `"Other <group>"`; `"Other"` on top. Without groups, the features from
#' most to least abundant, then `"Other"`. The legend lists the segments
#' from the top down in this order (the most abundant first), each group's
#' under its name in bold.
#'
#' **Colours.** Group \eqn{g} of the \eqn{G} drawn has hue \eqn{h_g = 15 +
#' 360 (g - 1) / G}; its \eqn{k} drawn members are shaded
#' `hcl(h_g, c = 55, l = seq(35, 80, length.out = k + 1))`, darkest for
#' the most abundant, and its `"Other <group>"` takes the lightest. Without
#' groups, the features take the Okabe-Ito palette
#' (see [mieco_plots]). `"Other"` is `"grey80"`. These follow microshades' scheme (one
#' hue per group, shades from dark to light, the group's "Other" lightest),
#' re-derived in HCL rather than copied. Distinct hues with a luminance ramp
#' are reasonably robust to colour-vision deficiencies; for strict needs,
#' give `col`.
#'
#' **Sample order.** By `clust`, from the samples' [aitchison()] distances
#' (with `pseudocount`), as [beta_div()] orders them (`clust = "pcoa"` is
#' `order(pcoa(aitchison(counts))[, 1])`). With `groups`, the samples are
#' then sorted by group, keeping that order within each group. The
#' caption, under the plot, says how the samples are ordered, and how much
#' of the total `"Other"` holds (its mean proportion over the samples).
#'
#' **Heatmap.** With `heatmap = TRUE`, the drawn features' centred log
#' ratios: each sample's clr (\eqn{\log(x + c)} minus the sample's mean of
#' those logs over **every** feature, with \eqn{c} the pseudocount), minus
#' the feature's mean clr over the drawn samples. Red is above the
#' feature's average, blue below, on a scale symmetric about 0. Rows are in
#' the legend's order and columns line up with the bars. This is the
#' compositional (CoDa-consistent) reading of the same samples: a
#' feature's row compares it with the sample's geometric mean, which does
#' not depend on how the bars close each sample to 1.
#'
#' Up to 60 samples are labelled with their names, as large as the bars'
#' spacing allows; more samples, or bars too narrow for names that can be
#' read, are drawn without names (and above 60, with no space between bars,
#' except between groups). The groups' names are fitted to their groups'
#' widths: level, wrapped onto two lines, or turned 45 or 90 degrees.
#'
#' @section Why stacked bars mislead, and what this one does:
#' No peer-reviewed paper critiques microbiome stacked bars on their own:
#' the critiques below come from the motivations of tool papers, and from
#' tutorials and forum threads.
#'
#' | Critique (source) | How this plot answers it |
#' |:------------------|:-------------------------|
#' | Segments' lengths are hard to compare across bars (Peeters et al. 2024) | Samples are ordered by their compositions, so neighbouring bars are similar and gradients read as gradients; the most abundant feature sits on the common baseline; `heatmap = TRUE` gives every feature its own aligned row |
#' | "Other" hides rare taxa, and many taxa make colour hard (Dahl et al. 2022; Peeters et al. 2024) | Hierarchical shading: one hue per group, shades for its top members, the group's own "Other" lightest; the subtitle says how much "Other" holds |
#' | Averaging samples into one bar per group distorts (tutorials and forum threads, not peer reviewed) | Never averaged: one bar per sample, and groups are panels |
#' | Closure hides absolute load (Gloor et al. 2017) | The bars are proportions only; for loads, use [qmp_scale()] and a plain [graphics::barplot()] |
#' | Stacked bars ignore phylogeny and differential abundance (Cuisiniere & Santos 2024) | Out of scope: see [ord_plots] and the plots of [da_test()]'s results |
#'
#' @return Invisibly, a list of what was drawn:
#'
#' * `proportions`: a matrix of the segments (rows, in stack order from the
#'   bottom, named by feature, `"Other <group>"` or `"Other"`) by the drawn
#'   samples (columns, in their drawn order). Each column sums to 1.
#' * `col`: the segments' colours, named by segment.
#' * `order`: the drawn samples' positions in `counts`, in their drawn
#'   order.
#' * `x`: the bars' positions on the x axis, as [graphics::barplot()]
#'   returns them.
#' * `table`: the same as a data frame, a row per drawn sample and segment:
#'   `sample`, `group` (with `groups`), `feature` (the segment) and
#'   `proportion`; with `split`, after the split column.
#' * `level` and `split` (with `split`): each drawn sample's level, a factor,
#'   and what was split (`by`, `levels` and `samples`, as in [mieco_split]).
#'   The samples are in the order of the levels, and `x` is within each
#'   one's panel (`NA` for a level that wasn't drawn).
#' * `clr`: with `heatmap = TRUE`, the heatmap's values (drawn features by
#'   drawn samples).
#'
#' @references
#' `r mieco_refs('dahl2022', 'peeters2024', 'cuisiniere2024', 'gloor2017')`
#'
#' @seealso [plot_abundance()], [plot_ternary()], [aitchison()], [pcoa()],
#'   [normalize()], [qmp_scale()], [mieco_plots]
#'
#' @export
#' @examples
#'     # Four body sites (ex_counts has samples in rows).
#'     plot_composition(ex_counts)
#'
#'     # A larger table: 30 samples along a gradient, 40 features in 5 phyla.
#'     n <- 30; p <- 40
#'     grad   <- seq(0, 1, length.out = n)
#'     counts <- round(outer(1 - grad, 2^(-(1:p) / 6)) * 400 +
#'                     outer(grad, 2^(-(p:1) / 6)) * 400)
#'     dimnames(counts) <- list(paste0('S', 1:n), paste0('Genus', 1:p))
#'     counts <- counts[order((1:n * 7) %% n), ]   # shuffled
#'     phylum <- rep(c('Firmicutes', 'Bacteroidota', 'Proteobacteria',
#'                     'Actinobacteriota', 'Verrucomicrobiota'), each = 8)
#'
#'     plot_composition(counts, feature_groups = phylum, n_feature_groups = 3)
#'
#'     # With panels by group, and the clr heatmap below.
#'     site <- ifelse(as.integer(sub('S', '', rownames(counts))) <= n / 2, 'A', 'B')
#'     res  <- plot_composition(counts, groups = site, heatmap = TRUE, n_features = 8)
#'     res$proportions[, 1:4]
plot_composition <- function (
    counts, groups = NULL, data = NULL, feature_groups = NULL,
    n_features = NULL, n_feature_groups = 5L, clust = 'pcoa',
    heatmap = FALSE, margin = 1L, pseudocount = 'auto',
    legend = 'right', col = NULL, split = NULL, cpus = n_cpus(), ... ) {

  args <- list(...)
  data_from_counts(environment(), 'plot_composition')  # an object's metadata, for a column named
  data <- sample_data(data)  # rbiom's `.sample` column, or an object's metadata

  feature_groups <- feature_groups_rank(feature_groups, counts)
  validate_counts()
  validate_margin()
  validate_cpus()
  validate_clust()
  if (is.null(clust)) clust <- 'none'

  if (!isTRUE(heatmap) && !isFALSE(heatmap))
    stop_input('`heatmap` must be TRUE or FALSE.', arg = 'heatmap')
  if (heatmap && !is.null(split))
    stop_input(
      'The heatmap can\'t be drawn with the samples split into panels. Turn `heatmap` off, or draw ',
      'the samples of one level of `split` on their own.', arg = 'heatmap', class = 'mieco_split_plot_error' )
  if (is.null(split) && length(own <- intersect(names(args), SPLIT_PLOT_ARGS)))
    stop_input('`', own[[1L]], '` is only used with `split`.', arg = own[[1L]])
  legend <- cb_legend(legend)

  if (!is.null(n_features)) {
    n_features <- plot_count(n_features, 'n_features')
    if (n_features < 1) stop_input('`n_features` must be at least 1.', arg = 'n_features')
  }
  n_feature_groups <- plot_count(n_feature_groups, 'n_feature_groups')
  if (n_feature_groups < 1) stop_input('`n_feature_groups` must be at least 1.', arg = 'n_feature_groups')

  # With `split`, the samples of its levels: `split` is each one's level, and
  # those without one are left out.
  parts <- if (!is.null(split)) cb_split(environment())

  vals <- stored_values(counts)
  if (!all(is.finite(vals)))
    stop_input('`counts` must not contain NA, NaN, or infinite values.', arg = 'counts')
  if (any(vals < 0))
    stop_input('`counts` must not contain negative values.', arg = 'counts')
  if (is.logical(counts) && is.matrix(counts)) storage.mode(counts) <- 'double'


  #--------------------------------------------------
  # Names and sizes, by `margin`.
  #--------------------------------------------------
  switch(
    EXPR = get_matrix_package(counts),
    'base'   = { dims <- dim(counts);                 dn <- dimnames(counts) },
    'slam'   = { dims <- c(counts$nrow, counts$ncol); dn <- counts$dimnames  },
    'Matrix' = { dims <- counts@Dim;                  dn <- counts@Dimnames  } )
  n      <- dims[[margin]]
  p      <- dims[[3L - margin]]
  snames <- dn[[margin]]
  fnames <- dn[[3L - margin]]
  if (is.null(fnames)) fnames <- paste('Feature', seq_len(p))
  fnames <- as.character(fnames)


  #--------------------------------------------------
  # Each feature's mean proportion, over the samples with any counts.
  #--------------------------------------------------
  mt   <- .Call(C_comp_bar_means, counts, margin, cpus)
  keep <- which(mt$totals > 0)
  if (length(keep) == 0)
    stop_input('`counts` has no sample with counts above 0, so there is nothing to draw.', arg = 'counts')
  if (length(keep) < n) {
    drop <- setdiff(seq_len(n), keep)
    warning(
      sprintf('Left out %d sample%s whose counts are all zero: %s',
        length(drop), if (length(drop) == 1) '' else 's',
        name_list(if (is.null(snames)) drop else snames[drop]) ),
      call. = FALSE )
  }

  seg <- cb_select(mt$means, fnames, feature_groups, n_features, n_feature_groups, !is.null(dn[[3L - margin]]))
  K   <- length(seg$label)


  #--------------------------------------------------
  # The samples' order: by `clust`, then by group.
  #--------------------------------------------------
  need_pc <- heatmap || (clust != 'none' && length(keep) >= 3)
  pc <- if (need_pc || !is_auto(pseudocount)) cb_pseudocount(counts, pseudocount) else 0

  base <- seq_along(keep)
  if (clust != 'none' && length(keep) >= 3 && !(pc == 0 && min(vals) == max(vals))) {
    d <- aitchison(counts, margin = margin, pseudocount = if (pc > 0) pc, cpus = cpus)
    if (length(keep) < n) d <- cb_dist_subset(d, keep)
    # Identical samples (all distances 0) have no PCoA axis: pcoa() warns,
    # and their input order is kept.
    base <- withCallingHandlers(
      dist_clust_order(d, clust, cpus),
      warning = function (w) {
        if (grepl(AXES_LEFT_OUT, conditionMessage(w), fixed = TRUE)) invokeRestart('muffleWarning')
      } )
  }

  g     <- cb_groups(groups, data, n, snames)
  codes <- if (!is.null(g)) as.integer(g)[keep]
  part  <- if (!is.null(parts)) as.integer(parts$level)[keep]
  ord   <- base
  if (!is.null(codes)) ord <- ord[order(codes[ord])]   # stable: keeps `base` within groups
  if (!is.null(part))  ord <- ord[order(part[ord])]
  samples <- keep[ord]
  m       <- length(samples)
  title   <- function (m) paste0('Composition of ', plot_count_of(m, 'Sample'), plot_by(groups, data))


  #--------------------------------------------------
  # The segments' proportions, and the heatmap's clr.
  #--------------------------------------------------
  rows <- if (heatmap) seg$heat_row else NULL
  res  <- .Call(
    C_comp_bar_segments, counts, margin, seg$seg, K, seg$other,
    samples - 1L, rows, length(seg$heat), as.double(pc), cpus )

  cnames <- if (is.null(snames)) as.character(samples) else as.character(snames[samples])
  P <- res$proportions
  dimnames(P) <- list(seg$label, cnames)

  clr <- NULL
  if (heatmap) {
    clr <- res$clr
    clr <- clr - rowMeans(clr)
    dimnames(clr) <- list(seg$label[seg$heat], cnames)
  }

  cols <- cb_colours(seg, col)


  #--------------------------------------------------
  # Draw.
  #--------------------------------------------------
  if (!is.null(parts)) {
    x <- cb_draw_split(P, cols, seg, codes[ord], levels(g), part[ord], parts$info, clust, legend, title, args)
    return (invisible(list(
      proportions = P, col = cols, order = parts$kept[samples], x = x,
      table = cb_table(P, codes[ord], levels(g), parts$info, parts$level[samples], !is.na(x)),
      level = parts$level[samples], split = parts$info )))
  }
  if (!'main' %in% names(args)) args$main <- title(m)
  x <- cb_draw(P, cols, seg, clr, cb_runs(codes[ord], levels(g)), clust, !is.null(g), legend, args)

  out <- list(proportions = P, col = cols, order = samples, x = x, table = cb_table(P, codes[ord], levels(g)))
  if (heatmap) out$clr <- clr
  invisible(out)
}


# What was drawn as a table, a row per sample and segment: with a split
# (`info`, and each sample's `level`), its column first, as in a split result's
# tables, for the samples `drawn`; the sample, its group (`codes`, of `lev`)
# where there are groups, the segment and its proportion.
cb_table <- function (P, codes, lev, info = NULL, level = NULL, drawn = rep(TRUE, ncol(P))) {
  P    <- P[, drawn, drop = FALSE]
  each <- function (v) rep(v[drawn], each = nrow(P))
  out  <- list(sample = rep(colnames(P), each = nrow(P)))
  if (!is.null(codes)) out$group <- factor(lev[each(codes)], intersect(lev[!is.na(lev)], lev[codes[drawn]]))
  out$feature    <- rep(rownames(P), ncol(P))
  out$proportion <- as.vector(P)
  if (!is.null(info)) out <- c(stats::setNames(list(each(level)), split_column(info$by, names(out))), out)
  as.data.frame(out, stringsAsFactors = FALSE, optional = TRUE)
}


# The groups along the bars, whose samples' group codes (of `lev`) are
# `codes`: where each starts and ends, and its label. NULL without groups.
cb_runs <- function (codes, lev) {
  if (is.null(codes)) return (NULL)
  runs <- rle(codes)
  list(
    starts = cumsum(c(1L, utils::head(runs$lengths, -1L))),
    ends   = cumsum(runs$lengths),
    labels = ifelse(is.na(lev), 'NA', lev)[runs$values] )
}


# The `split` of plot_composition() or plot_abundance(), whose environment is `env`: each
# sample's `level` (a factor), `info` as split_info() gives it for a result,
# and which samples are `kept`. Those with a missing value in `split` are left
# out of `env`'s counts, `data` and other arguments with a value per sample
# (`vars`), with the usual warning.
cb_split <- function (env, vars = 'groups') {

  spec <- list(input = 'counts', vars = 'groups')
  split_check(env, spec)
  v    <- split_values(env, spec)
  split_check_levels(levels(v), length(v))
  by   <- if (is.character(env$split) && length(env$split) == 1L && env$split %in% data_cols(env$data)) env$split
  labs <- names(v)
  miss <- unname(is.na(v))
  if (any(miss)) {
    scan <- sample_scan(env, 'counts', c(vars, 'split'))
    sample_subset(env, scan, !miss)
    na_drop_warning(miss, labs, if (is.null(by)) '`split`' else paste0("`data` column '", by, "'"), by %||% 'split')
  }

  lev   <- levels(v)
  info  <- list(
    by      = by,
    column  = by %||% 'split',
    levels  = split_levels_table(lev, by %||% 'split', tabulate(v, length(lev)), rep(TRUE, length(lev)), rep(NA_character_, length(lev))),
    samples = v )
  list(level = unname(v)[!miss], info = info, kept = which(!miss))
}


# Draws the bars of each level of a split in a panel of its own
# (plot_panels()): the samples of level code `part`, whose group codes are
# `codes` (of `lev`); `title(m)` is the title of `m` samples. Returns the
# bars' x positions, each in its panel; NA for the levels not drawn.
cb_draw_split <- function (P, cols, seg, codes, lev, part, info, clust, legend, title, args) {

  # A level whose samples were all left out.
  none <- !seq_len(nrow(info$levels)) %in% part
  info$levels$tested[none] <- FALSE
  info$levels$reason[none] <- 'None of its samples has counts above 0.'

  # The caption is of all the samples: they were ordered together.
  caption <- cb_caption(P, seg, clust, !is.null(codes), over = info)

  # Whether there is room for the samples' names is the same in every panel:
  # that of the level with the most samples and the widest. So is how the
  # groups' names are written: each as its narrowest place needs.
  at   <- lapply(seq_len(nrow(info$levels)), function (i) which(part == i))
  runs <- lapply(at, function (j) cb_runs(codes[j], lev))
  pick <- setdiff(panel_choice(info, args$panels, args$max_panels %||% 12L), which(none))
  bars <- lapply(pick, function (i) cb_bars(length(at[[i]]), runs[[i]]))
  full <- list(
    most   = max(lengths(at[pick]), 0L),
    wide   = max(vapply(bars, function (b) diff(b$xlim), 0), 0),
    groups = do.call(rbind, Map(function (b, r) {
      if (!is.null(r)) data.frame(label = r$labels, span = cb_spans(b, r), of = diff(b$xlim), stringsAsFactors = FALSE)
    }, bars, runs[pick])) )

  x    <- rep(NA_real_, ncol(P))
  draw <- function (i, a) {
    p <- P[, at[[i]], drop = FALSE]
    x[at[[i]]] <<- if (PANEL$now$pass == 'plain') cb_draw_level(p, cols, seg, runs[[i]], clust, legend, title(ncol(p)), caption, a)
                   else cb_draw_panel(p, cols, seg, runs[[i]], full, legend, title(ncol(P)), caption, a)
  }

  if (!'ylim' %in% names(args)) args$ylim <- c(0, 1)
  own <- names(args) %in% SPLIT_PLOT_ARGS
  do.call(plot_split_panels, c(list(info, draw, args[!own], SPLIT_DRAWER_AXES[['plot_composition']]), args[own]))
  x
}


# The bars of the only level drawn, as an ordinary plot titled with it.
cb_draw_level <- function (P, cols, seg, panels, clust, legend, main, caption, args) {
  now <- PANEL$now
  tt  <- panel_text(list(
    main    = if ('main' %in% names(args)) args$main else main,
    caption = if ('caption' %in% names(args)) args$caption else caption ))
  args[c('main', 'caption')] <- list(tt$main, tt$caption)
  PANEL$now <- NULL
  on.exit(PANEL$now <- now)
  cb_draw(P, cols, seg, NULL, panels, clust, !is.null(panels), legend, args)
}


# One panel: its bars, and under them the samples' names, where the panel of
# the fullest level (`full`) has room for them, and the groups'. Returns the
# bars' x positions.
cb_draw_panel <- function (P, cols, seg, panels, full, legend, main, caption, args) {

  bars <- cb_bars(ncol(P), panels)
  ent  <- cb_legend_entries(seg, cols)
  leg  <- plot_legend_spec(
    legend, ent$text, fill = ent$fill, border = ifelse(is.na(ent$fill), NA, 'grey40'),
    text.font = ent$font, cex = 0.7 )

  side <- if (is.null(PANEL$now$mai)) c(0.6, 0.2) else PANEL$now$mai[c(2L, 4L)]
  xlim <- if (is.numeric(args$xlim)) args$xlim else bars$xlim
  pw   <- max(graphics::par('fin')[[1L]] - sum(side), 0.2)
  fit  <- cb_fit_names(colnames(P), bars, pw / diff(xlim) / 1.08, panels, cb_group_slots(full$groups, pw, args$xlim))
  fit$names_on <- fit$names_on && cb_names_cex(full$most, 1.1, pw / max(full$wide, diff(xlim)) / 1.08) >= 0.35
  namew <- if (fit$names_on) fit$namew else 0

  plot_do(
    graphics::barplot, c(list(height = P), args),
    list(
      space = bars$space, width = 1, col = cols, border = NA, xlim = bars$xlim,
      ylim = c(0, 1), names.arg = colnames(P), axisnames = FALSE, las = 1, xaxt = 'n',
      ylab = 'Proportion', main = main, caption = caption ),
    legend = leg, bottom = namew + fit$grph )
  panel_see('names', fit$names_on || !is.null(panels))
  if (fit$names_on) plot_draw_labels(1, bars$mids, list(labels = colnames(P), srt = 90, cex = fit$ncex), 0.05)
  if (!is.null(panels))
    plot_draw_labels(1, bars$centres, fit$gfit, namew + 0.1, font = 2, col = graphics::par('fg'))
  bars$mids
}


# The places of `m` bars of width 1: 0.1 apart (none above 60 samples), and
# one more bar width before each group of `panels` (cb_runs()) but the first.
cb_bars <- function (m, panels) {
  space <- rep(if (m > 60) 0 else 0.1, m)
  if (!is.null(panels)) {
    st <- panels$starts[-1L]
    space[st] <- space[st] + 1
  }
  right <- cumsum(space + 1)
  left  <- right - 1
  list(
    space = space, left = left, right = right, mids = left + 0.5, xlim = c(min(left), max(right)),
    centres = (left[panels$starts] + right[panels$ends]) / 2 )
}


# The room that each group of `panels` has for its name, in bar widths.
cb_spans <- function (bars, panels) bars$right[panels$ends] - bars$left[panels$starts] + 1

# Over the panels of a figure, the least room in inches that each group's
# name has (named by group), of plot regions `pw` inches wide: `groups` has
# the names' places (`span`, of panels `of` bar widths wide).
cb_group_slots <- function (groups, pw, xlim = NULL) {
  if (is.null(groups)) return (NULL)
  of   <- if (is.numeric(xlim)) diff(xlim) else groups$of
  slot <- groups$span * pw / of / 1.08
  vapply(split(slot, factor(groups$label, unique(groups$label))), min, 0)
}


# The size of the names of `m` samples, at 90 degrees, as large as the bars'
# spacing (`pitch` bar widths of `per` inches) allows, up to 0.6; 0 above 60
# samples.
cb_names_cex <- function (m, pitch, per) {
  if (m > 60) return (0)
  min(0.6, per * pitch / (1.05 * plot_line_h(1)))
}


# What goes under the bars: whether the samples have their names
# (`names_on`; not when they would be too small to read), at which size
# (`ncex`) and how high (`namew`, inches), and under those the groups' names,
# fitted to their groups' widths (`gfit`, plot_fit_labels(), and `grph`).
# `slots`: for a panel of a figure, the widths to fit every panel's groups
# to (cb_group_slots()), so that all are written alike.
cb_fit_names <- function (nms, bars, per, panels, slots = NULL) {
  m     <- length(nms)
  ncex  <- cb_names_cex(m, if (m > 1) min(1 + bars$space[-1L]) else 1.1, per)
  on    <- ncex >= 0.35
  gfit  <- NULL
  if (!is.null(panels)) {
    if (is.null(slots)) slots <- stats::setNames(cb_spans(bars, panels) * per, panels$labels)
    gfit <- plot_fit_labels(names(slots), slots, cex = 0.8, font = 2, max_h = 0.25 * graphics::par('fin')[[2]])
    own  <- match(panels$labels, names(slots))
    for (nm in c('labels', 'left', 'right')) gfit[[nm]] <- gfit[[nm]][own]
  }
  list(
    names_on = on, ncex = ncex,
    namew = if (on) max(graphics::strwidth(nms, 'inch', cex = ncex), 0) + 0.1 else 0,
    gfit = gfit, grph = if (is.null(gfit)) 0 else gfit$height + 0.1 )
}


# The caption: how the samples are ordered, and how much 'Other' holds.
# `over`: the split whose levels were ordered together.
cb_caption <- function (P, seg, clust, grouped, over = NULL) {
  s <- cb_order_name(clust, grouped)
  if (!is.null(s) && !is.null(over)) s <- paste0(s, ', over every level of ', split_label(over))
  if (any(seg$kind == 'other'))
    s <- c(s, paste0("'Other' holds ", plot_num(100 * mean(P[seg$kind == 'other', ]), 2), '% of the total'))
  if (length(s)) paste(s, collapse = '; ')
}



# Checks `legend`: "right", "bottom", or NULL, FALSE or NA for none.
cb_legend <- function (legend) {
  if (is.null(legend) || isFALSE(legend) || identical(legend, NA)) return (NULL)
  if (!is.character(legend) || length(legend) != 1 || !legend %in% c('right', 'bottom'))
    stop_input('`legend` must be "right", "bottom", or NULL for none.', arg = 'legend')
  legend
}


# The pseudocount of the ordering and the heatmap, by the shared rule
# (log_pseudocount()).
cb_pseudocount <- function (counts, pseudocount)
  log_pseudocount(counts, pseudocount, 'the Aitchison ordering', constant_ok = TRUE)


# The distances of `d` between the samples `keep` only, as a dist.
cb_dist_subset <- function (d, keep) {
  n  <- attr(d, 'Size', exact = TRUE)
  m  <- length(keep)
  ij <- which(lower.tri(matrix(0, m, m)), arr.ind = TRUE)
  i  <- keep[ij[, 2]]   # the smaller index of each pair, column by column
  j  <- keep[ij[, 1]]
  k  <- n * (i - 1) - i * (i - 1) / 2 + j - i
  lab <- attr(d, 'Labels', exact = TRUE)
  structure(
    as.vector(d)[k], Size = m, Labels = if (!is.null(lab)) lab[keep],
    Diag = FALSE, Upper = FALSE, method = attr(d, 'method', exact = TRUE),
    class = 'dist' )
}


# Each sample's group, as a factor with NA as a level (if any). Every
# distinct value is a group, numbers too. NULL without `groups`.
cb_groups <- function (groups, data, n, labels) {

  if (is.null(groups)) return (NULL)

  idx <- NULL
  if (!is.null(data)) {
    if (!is.data.frame(data) && !is.matrix(data))
      stop_input('`data` must be a data.frame.', arg = 'data')
    data <- as.data.frame(data, stringsAsFactors = FALSE)
    dn   <- if (.row_names_info(data) > 0) rownames(data) else NULL
    idx  <- match_rows(labels, n, dn, nrow(data), ref = '`counts`')
  }
  v <- per_sample(groups, 'groups', data, idx, labels, n, ref = '`counts`')

  f <- if (is.factor(v)) v else sorted_factor(v)
  if (anyNA(f)) f <- addNA(f, ifany = TRUE)
  f
}



# Which features make which segments. Returns a list:
#   label     each segment's name, in stack order (bottom first);
#   group     each segment's group (NA without feature groups, or for
#             "Other");
#   kind      each segment's kind: "feature", "group_other" or "other";
#   shade     each segment's position within its group (1 = darkest), and
#   n_shades  its group's number of drawn members plus 1;
#   groups    the drawn groups, most abundant first (NULL without);
#   seg       each feature's 0-based segment, or -1 (in "Other" or none);
#   other     the 0-based "Other" segment, or -1;
#   heat      the segments that are single features (the heatmap's rows,
#             in legend order), and heat_row each feature's 0-based row
#             among them, or -1.
cb_select <- function (means, fnames, feature_groups, n_features, n_feature_groups, named) {

  p    <- length(means)
  rank <- function (v) order(-v, seq_along(v))   # largest first; ties in order
  segs <- list()
  add  <- function (label, group, kind, feats, shade = NA, n_shades = NA)
    segs[[length(segs) + 1L]] <<- list(
      label = label, group = group, kind = kind, feats = feats,
      shade = shade, n_shades = n_shades )

  if (is.null(feature_groups)) {

    nf  <- if (is.null(n_features)) 12 else n_features
    pos <- rank(means)
    pos <- pos[means[pos] > 0]
    top <- utils::head(pos, nf)
    for (j in top) add(fnames[[j]], NA_character_, 'feature', j)
    rest <- setdiff(pos, top)
    if (length(rest)) add('Other', NA_character_, 'other', rest)
    drawn_groups <- NULL
  }

  else {

    fg  <- cb_feature_groups(feature_groups, fnames, p, named)
    lev <- attr(fg, 'levels_order')
    gm  <- vapply(lev, function (g) sum(means[fg == g]), double(1))
    gpos <- rank(gm)
    gpos <- gpos[gm[gpos] > 0]
    nfg  <- if (is.null(n_features)) 4 else n_features
    drawn_groups <- lev[utils::head(gpos, n_feature_groups)]

    for (g in drawn_groups) {
      mem <- which(fg == g)
      mem <- mem[rank(means[mem])]
      mem <- mem[means[mem] > 0]
      top <- utils::head(mem, nfg)
      rest <- setdiff(mem, top)
      k    <- length(top)
      for (i in seq_along(top)) add(fnames[[top[[i]]]], g, 'feature', top[[i]], i, k + 1L)
      if (length(rest)) add(paste('Other', g), g, 'group_other', rest, k + 1L, k + 1L)
    }

    rest <- which(!fg %in% drawn_groups & means > 0)
    if (length(rest)) add('Other', NA_character_, 'other', rest)
  }

  label <- make.unique(vapply(segs, `[[`, '', 'label'))
  kind  <- vapply(segs, `[[`, '', 'kind')
  K     <- length(segs)

  seg <- rep(-1L, p)
  for (k in seq_len(K)) if (kind[[k]] != 'other') seg[segs[[k]]$feats] <- k - 1L

  heat     <- which(kind == 'feature')
  heat_row <- rep(-1L, p)
  for (r in seq_along(heat)) heat_row[segs[[heat[[r]]]]$feats] <- r - 1L

  list(
    label    = label,
    group    = vapply(segs, function (s) s$group, ''),
    kind     = kind,
    shade    = vapply(segs, function (s) as.integer(s$shade), 0L),
    n_shades = vapply(segs, function (s) as.integer(s$n_shades), 0L),
    groups   = drawn_groups,
    seg      = seg,
    other    = if (any(kind == 'other')) which(kind == 'other') - 1L else -1L,
    heat     = heat,
    heat_row = heat_row )
}


# `feature_groups` as one character value per feature ("Unassigned" for
# NA), with attribute `levels_order`: the groups in the order that breaks
# ties (a factor's levels, else first appearance).
cb_feature_groups <- function (fg, fnames, p, named) {

  fg  <- match_feature_groups(fg, if (named) fnames, p)
  lev <- if (is.factor(fg)) levels(fg) else NULL
  fg  <- as.character(fg)
  fg[is.na(fg)] <- 'Unassigned'
  lev <- unique(c(lev, fg))
  lev <- lev[lev %in% fg]
  attr(fg, 'levels_order') <- lev
  fg
}


# The segments' colours, named by segment: microshades' scheme in HCL,
# then the user's `col`.
cb_colours <- function (seg, col) {

  K    <- length(seg$label)
  cols <- rep('grey80', K)
  feat <- seg$kind != 'other'

  if (is.null(seg$groups)) {
    cols[feat] <- plot_palette(sum(feat))
  }
  else {
    G   <- length(seg$groups)
    hue <- seq(15, 375, length.out = G + 1L)
    for (k in which(feat)) {
      h <- hue[[match(seg$group[[k]], seg$groups)]]
      l <- seq(35, 80, length.out = seg$n_shades[[k]])
      cols[[k]] <- grDevices::hcl(h, c = 55, l = l[[seg$shade[[k]]]])
    }
  }
  names(cols) <- seg$label

  if (!is.null(col)) {
    if (!is.character(col) && !is.numeric(col))
      stop_input('`col` must be a vector of colours.', arg = 'col')
    nm <- names(col)
    if (!is.null(nm) && all(nzchar(nm))) {
      bad <- setdiff(nm, seg$label)
      if (length(bad))
        stop_input('`col` names segments that are not drawn: ', name_list(bad), '.', arg = 'col')
      cols[nm] <- col
    }
    else if (length(col) == K) {
      cols[] <- col
    }
    else {
      stop_input(
        sprintf('`col` must have one colour per segment (%d), or be named by segment.', K), arg = 'col' )
    }
  }

  cols
}



# How the samples were ordered, for the subtitle.
cb_order_name <- function (clust, grouped) {
  how <- if (identical(clust, 'pcoa')) 'Samples ordered by Aitchison PCoA axis 1'
         else if (identical(clust, 'none')) return (NULL)
         else sprintf('Samples clustered by Aitchison distance (%s linkage)', clust)
  if (grouped) how <- paste(how, 'within groups')
  how
}


# The legend's entries, top down: each group's name (bold, no box), then
# its segments; segments in stack order. Returns list(text, fill, font).
cb_legend_entries <- function (seg, cols) {
  text <- character(0); fill <- character(0); font <- integer(0)
  for (k in seq_along(seg$label)) {
    g <- seg$group[[k]]
    if (!is.na(g) && (k == 1L || !identical(seg$group[[k - 1L]], g))) {
      text <- c(text, g); fill <- c(fill, NA); font <- c(font, 2L)
    }
    text <- c(text, seg$label[[k]]); fill <- c(fill, cols[[k]]); font <- c(font, 1L)
  }
  list(text = text, fill = fill, font = font)
}


# Draws the bars (and the heatmap, the legend and the group labels).
# Returns the bars' x positions.
cb_draw <- function (P, cols, seg, clr, panels, clust, grouped, legend, args) {

  K <- nrow(P)
  m <- ncol(P)
  heatmap <- !is.null(clr)

  bars  <- cb_bars(m, panels)
  space <- bars$space
  right <- bars$right
  left  <- bars$left
  mids  <- bars$mids
  xlim  <- bars$xlim
  lcex  <- 0.7

  # No statistics for a subtitle; the caption says how the samples are
  # ordered, and how much 'Other' holds.
  sub     <- args[['sub']]
  caption <- if ('caption' %in% names(args)) args[['caption']] else cb_caption(P, seg, clust, grouped)
  args <- plot_drop(args, c('sub', 'caption'))


  #--------------------------------------------------
  # Margins, in inches: room for the names, group labels and legend.
  #--------------------------------------------------
  old <- graphics::par(c('mai', 'cex', 'mfrow'))
  on.exit({
    if (heatmap) graphics::par(mfrow = old$mfrow)
    graphics::par(mai = old$mai, cex = old$cex)
  })
  if (heatmap) graphics::layout(matrix(1:2), heights = c(2, 1.4))

  csi   <- graphics::par('csi')
  fin   <- graphics::par('fin')
  ent   <- cb_legend_entries(seg, cols)
  entw  <- max(graphics::strwidth(ent$text, 'inch', cex = lcex, font = 2), 0) + 0.45
  entw  <- entw + 0.15

  mai <- graphics::par('mai')
  if (heatmap) {
    heatw    <- max(graphics::strwidth(rownames(clr), 'inch', cex = 0.7), 0) + 0.25
    mai[[2]] <- max(mai[[2]], heatw)
  }
  if (identical(legend, 'right')) mai[[4]] <- max(mai[[4]], entw)
  # The heatmap's key (dist_plot_key()) sits 4% to 8% of the plot's width
  # right of it, with its labels after: room for all of that.
  if (heatmap)
    mai[[4]] <- max(mai[[4]], (0.1 * (fin[[1]] - mai[[2]]) + 0.55) / 1.1)

  # The samples' names, at 90 degrees, as large as the bars' spacing
  # allows (up to cex 0.6), or none at all when that is too small to read;
  # and the groups' names under them, fitted to their groups' widths.
  pw    <- max(fin[[1]] - mai[[2]] - mai[[4]], 0.2)
  per   <- pw / diff(xlim) / 1.08          # barplot() pads xlim by 4% each side
  fit   <- cb_fit_names(colnames(P), bars, per, panels)
  names_on <- fit$names_on
  ncex  <- fit$ncex
  namew <- fit$namew
  gfit  <- fit$gfit
  grph  <- fit$grph

  # The title and subtitle, above the plot and clear of the top y label
  # (level, so half a line of it stands above the plot).
  main <- args$main
  args <- plot_drop(args, 'main')
  top  <- plot_top_text(main, sub, plot_title_w(mai[[2]]), args)
  topg <- 0.5 * plot_line_h(plot_arg(args, 'cex.axis', 1)) + 0.08
  mai[[3]] <- top$height + topg + 0.15

  lrows <- 0
  lcols <- 1L
  if (identical(legend, 'bottom')) {
    pw    <- graphics::par('fin')[[1]] - mai[[2]] - mai[[4]]
    lcols <- max(1L, floor(pw / entw))
    lrows <- ceiling(length(ent$text) / lcols)
  }
  legh <- if (lrows) lrows * csi * lcex * 1.2 + 0.2 else 0
  bot  <- namew + grph + 0.25
  cap  <- plot_caption_text(caption, plot_title_w(mai[[2]]), args)

  # The bars' panel: names, group labels and the legend below it unless the
  # heatmap is.
  mai1 <- mai
  mai1[[1]] <- if (heatmap) 0.15 else max(mai[[1]], bot + legh + cap$height)
  graphics::par(mai = plot_squash_mai(mai1))

  plot_do(
    graphics::barplot, c(list(height = P), args),
    list(
      space = space, width = 1, col = cols, border = NA, xlim = xlim,
      ylim = c(0, 1), names.arg = colnames(P), axisnames = FALSE, las = 1,
      ylab = 'Proportion', main = '' ))
  if (names_on && !heatmap)
    plot_draw_labels(1, mids, list(labels = colnames(P), srt = 90, cex = ncex), 0.05)
  plot_draw_top(top, topg)

  if (!is.null(legend) && identical(legend, 'right'))
    cb_draw_legend(ent, lcex, 'right', 0)

  bottom_panel <- function (offset) {
    if (!is.null(panels))
      plot_draw_labels(1, bars$centres, gfit, offset + 0.1, font = 2, col = graphics::par('fg'))
    if (identical(legend, 'bottom'))
      cb_draw_legend(ent, lcex, 'bottom', namew + grph + 0.15, lcols)
    plot_draw_caption(cap$caption, cap$tc, plot_region()[[3]] - (bot - 0.15) - legh)
  }

  if (!heatmap) {
    bottom_panel(namew)
    return (invisible(mids))
  }


  #--------------------------------------------------
  # The heatmap: one cell per bar, NA in the gaps.
  #--------------------------------------------------
  mai2 <- mai
  mai2[[1]] <- max(0.3, bot + legh + cap$height)
  mai2[[3]] <- 0.1
  graphics::par(mai = plot_squash_mai(mai2))

  # Cells: each bar's own [left, right], and an NA cell for each gap.
  R    <- nrow(clr)
  gap  <- c(FALSE, left[-1L] > right[-m] + 1e-9)
  bnd  <- c(left[[1]], as.vector(rbind(ifelse(gap, left, NA), right)))
  bnd  <- bnd[!is.na(bnd)]
  idx  <- as.vector(rbind(ifelse(gap, NA_integer_, -1L), seq_len(m)))
  idx  <- idx[is.na(idx) | idx > 0L]
  z    <- t(clr)[idx, rev(seq_len(R)), drop = FALSE]   # first row at the top
  fin <- is.finite(z)
  top <- if (any(fin)) max(abs(z[fin])) else 0
  if (!(top > 0)) top <- 1
  pal <- grDevices::hcl.colors(65, 'Blue-Red 3')
  brk <- seq(-top, top, length.out = length(pal) + 1L)

  graphics::image(
    x = bnd, y = seq(0.5, R + 0.5), z = z, col = pal, breaks = brk,
    xlim = xlim, xaxs = 'r', axes = FALSE, xlab = '', ylab = '' )
  rcex <- min(0.7, 0.9 * graphics::par('pin')[[2]] / R / csi)
  graphics::axis(2, at = R:1, labels = rownames(clr), las = 1, tick = FALSE, cex.axis = rcex)
  if (names_on)
    plot_draw_labels(1, mids, list(labels = colnames(clr), srt = 90, cex = ncex), 0.05)
  dist_plot_key(pal, brk, 'clr')

  bottom_panel(namew)
  invisible(mids)
}


# The legend, outside the plot region: on the right (top-aligned), or
# below it, `below` inches under the plot region's bottom, in `ncol`
# columns.
cb_draw_legend <- function (ent, cex, where, below, ncol = 1L) {
  usr <- graphics::par('usr')
  border <- ifelse(is.na(ent$fill), NA, 'grey40')
  if (where == 'right') {
    x <- graphics::grconvertX(graphics::grconvertX(usr[[2]], 'user', 'inches') + 0.1, 'inches', 'user')
    graphics::legend(
      x, usr[[4]], legend = ent$text, fill = ent$fill, border = border,
      text.font = ent$font, cex = cex, bty = 'n', xjust = 0, yjust = 1, xpd = NA )
  }
  else {
    y <- graphics::grconvertY(graphics::grconvertY(usr[[3]], 'user', 'inches') - below, 'inches', 'user')
    graphics::legend(
      mean(usr[1:2]), y, legend = ent$text, fill = ent$fill, border = border,
      text.font = ent$font, cex = cex, bty = 'n', xjust = 0.5, yjust = 1,
      ncol = ncol, xpd = NA )
  }
}
