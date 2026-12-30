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
#'        (Ties: [mieco_clustering].)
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
  runs <- cb_runs(codes[ord], levels(g))
  core_plot(cb_object(P, cols, seg, runs, title(m), cb_caption(P, seg, clust, !is.null(g)), clr = clr), 'composition', c(list(legend = legend), args))

  out <- list(proportions = P, col = cols, order = samples, x = cb_bars(m, runs)$mids, table = cb_table(P, codes[ord], levels(g)))
  if (heatmap) out$clr <- clr
  invisible(out)
}


# What the core draws (src/core/plot_table.c): the bars of the samples in `P`, whose
# groups are `runs` (cb_runs()).
cb_object <- function (P, cols, seg, runs, title, caption, title_all = title, clr = NULL, full = NULL) {
  core_object(list(
    proportions = P, col = unname(core_colors(cols)), entries = cb_legend_entries(seg, core_colors(cols)), runs = runs, clr = clr,
    title = title, title_all = title_all, caption = caption, full = full ), 'composition')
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
    label  = unlist(lapply(runs[pick], `[[`, 'labels')),
    span   = unlist(Map(function (b, r) if (!is.null(r)) cb_spans(b, r), bars, runs[pick])),
    of     = unlist(Map(function (b, r) rep(diff(b$xlim), length(r$labels)), bars, runs[pick])) )

  fits <- lapply(seq_along(at), function (i) if (length(at[[i]]))
    cb_object(P[, at[[i]], drop = FALSE], cols, seg, runs[[i]], title(length(at[[i]])), caption, title(ncol(P)), full = full))
  fig  <- core_draw(
    core_object(list(), 'composition', split = info, fits = stats::setNames(fits, split_names(info))), 'composition', c(list(legend = legend), args) )

  # Each bar's place, in its panel; those of the levels that there was no room for have none.
  x <- rep(NA_real_, ncol(P))
  for (i in match(vapply(fig$panels, `[[`, '', 'name'), split_names(info))) if (length(at[[i]])) x[at[[i]]] <- cb_bars(length(at[[i]]), runs[[i]])$mids
  x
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
