# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


# The plot_*() functions: one per kind of figure. Each draws every kind of
# result that has such a figure, with the drawing function of the result's
# kind, plot_mieco_<kind>(x, type = , ...).


#------------------------------------------------------------------------------
# The plots of each kind of result (the suffixes of the plot_*() functions),
# the default first. new_mieco() copies them to `.mieco$plots`; a result
# whose plots depend on what it holds is given them by its constructor.
#------------------------------------------------------------------------------
DA_PLOTS <- c('volcano', 'effect', 'ma', 'forest', 'rank')

MIECO_PLOTS <- list(

  # Distances, ordinations, tests.
  dist                = 'heatmap',
  ord                 = c('scatter', 'rank'),
  test                = 'null',
  mrpp                = c('bar', 'null'),
  permdisp            = c('bar', 'null'),
  procrustes_test     = c('scatter', 'null'),
  coinertia           = c('scatter', 'null'),
  mirkat              = c('bar', 'null'),
  alpha_test          = c('box', 'forest', 'scatter'),
  alpha_gam           = c('curve', 'box', 'forest', 'scatter'),
  alpha_clme          = 'box',

  # Differential abundance.
  ancom               = 'dotchart',
  ancombc             = DA_PLOTS,
  ancombc_pairwise    = 'heatmap',
  ancombc_dunnett     = 'heatmap',
  ancombc_global      = 'dotchart',
  ancombc_trend       = 'dotchart',
  da_ttest            = DA_PLOTS,
  da_wilcoxon         = c('volcano', 'ma', 'rank'),
  da_lm               = DA_PLOTS,
  dirmult_ttest       = DA_PLOTS,
  dirmult_lm          = DA_PLOTS,
  linda               = DA_PLOTS,
  fastancom           = c('dotchart', 'volcano', 'ma', 'forest', 'rank'),
  deseq2              = c('volcano', 'ma', 'forest', 'rank', 'dispersion'),
  edger               = c('volcano', 'ma', 'rank', 'dispersion'),
  edger_lrt           = c('volcano', 'ma', 'rank', 'dispersion'),
  edger_exact         = c('volcano', 'ma', 'rank', 'dispersion'),
  limma               = c('volcano', 'ma', 'forest', 'rank'),
  limma_voom          = c('volcano', 'ma', 'forest', 'rank', 'voom'),
  metagenomeseq       = c('volcano', 'ma', 'forest', 'rank'),
  metagenomeseq_zig   = c('volcano', 'ma', 'forest', 'rank'),
  corncob             = c('volcano', 'ma', 'forest', 'rank'),
  rademu              = c('forest', 'volcano', 'ma', 'rank'),
  maaslin2            = c('volcano', 'ma', 'forest', 'rank'),
  maaslin3            = c('volcano', 'ma', 'forest', 'rank'),
  lefse               = c('bar', 'tree'),
  indicator_species   = c('bar', 'heatmap'),
  da_sensitivity      = c('heatmap', 'curve'),

  # Feature tables.
  simper              = 'dotchart',
  core_features       = c('detection', 'groups', 'curve', 'scatter'),
  abundance_classes   = c('occurrence', 'scatter'),
  core_occupancy      = c('occurrence', 'curve'),
  shared_features     = c('venn', 'upset'),
  decontam            = c('histogram', 'scatter'),
  decontam_not        = c('histogram', 'scatter'),
  neutral_model       = c('neutral', 'binomial'),
  niche_breadth       = 'breadth',
  niche_breadth_test  = c('occurrence', 'breadth'),
  coda_lasso          = c('signature', 'path', 'cv', 'pr'),
  coda_lasso_pairwise = c('signature', 'path', 'cv', 'pr'),
  elastic_net         = c('signature', 'path', 'cv', 'pr'),

  # Associations and networks.
  cross_assoc         = 'heatmap',
  halla               = 'heatmap',
  network             = c('network', 'scatter'),
  network_compare     = 'network',
  network_diff        = 'network',
  network_robustness  = 'curve',
  network_vulnerability = 'dotchart',
  assoc_rmt           = c('curve', 'histogram'),
  network_random      = 'null',
  assoc_pairs         = 'dotchart',
  cohesion            = 'scatter',

  # Environment and space.
  envfit              = 'envfit',
  ord_surface         = 'contour',
  bioenv              = 'curve',
  forward_select      = 'curve',
  varpart             = 'venn',
  varpart_hierarchical = c('bar', 'venn'),
  mantel_correlogram  = 'correlogram',
  mantel_regression   = 'dotchart',
  distance_decay      = 'scatter',
  phylo_signal        = 'correlogram',
  titan               = c('forest', 'curve'),
  dbmem               = c('bar', 'map'),
  prc                 = 'prc',

  # Diversity, curves and composition.
  log_ratio           = 'log_ratio',
  variation_array     = 'heatmap',
  zero_pattern        = 'heatmap',
  rarefaction_curve   = 'curve',
  hill_extrapolation  = 'curve',
  species_accumulation      = c('curve', 'box'),
  species_pool_accumulation = 'curve',
  beta_partition      = 'scatter',
  beta_partition_multi = 'partition',
  nodf                = 'heatmap',
  nodf_test           = 'null',
  mpd_ses             = 'dotchart',
  mntd_ses            = 'dotchart',
  assembly            = c('bar', 'scatter'),
  stochasticity_ratio = c('bar', 'box'),
  icamp               = c('bar', 'heatmap'),
  source              = 'bar',
  types               = c('bar', 'curve', 'box'),
  batch               = c('shrinkage', 'means'),
  power               = 'curve',

  # Time.
  first_differences   = 'box',
  first_distances     = 'box',
  dysbiosis_score     = 'box',
  volatility          = 'volatility',
  feature_volatility  = 'volatility',

  # Models.
  random_forest       = c('bar', 'roc', 'pr', 'heatmap', 'scatter', 'curve'),
  splsda_tune         = 'curve',
  diablo              = c('scatter', 'diablo', 'variables', 'bar', 'circos'),
  diablo_tune         = 'curve' )


#------------------------------------------------------------------------------
# What each plot of each kind draws for a split result (R/split.r): the
# levels in 'panels', one per level; 'combined', one figure with the levels
# inside it, which the core draws; or 'none', an error that names the plots
# that can. Weighed in plans/facets.md ("Which plots"): how
# well panels compare at a glance, how much text each holds, whether the
# plot divides the page already, whether one figure reads better.
#
# Every plot of MIECO_PLOTS is here, for functions that don't take `split`
# yet too (SPLIT_FNS has those that do, and the schema shows only theirs).
# A plot that is here and not there is one that only split results have.
#------------------------------------------------------------------------------
# nocov start: run when the package is built
split_tiers <- function (panels = NULL, combined = NULL, none = NULL)
  c(stats::setNames(rep('panels', length(panels)), panels),
    stats::setNames(rep('combined', length(combined)), combined),
    stats::setNames(rep('none', length(none)), none))
# nocov end

SPLIT_PLOTS <- local({

  P <- function (...) split_tiers(panels = c(...))
  C <- function (...) split_tiers(combined = c(...))
  N <- function (...) split_tiers(none = c(...))

  out <- list(

    # Alpha diversity.
    alpha_test          = c(P('box', 'scatter'), C('forest')),
    alpha_gam           = c(P('curve', 'box', 'scatter'), C('forest')),
    alpha_clme          = P('box'),
    dysbiosis_score     = P('box'),

    # Ordinations (free axes) and what is drawn over them.
    ord                 = c(P('scatter'), N('rank')),
    envfit              = P('envfit'),
    ord_surface         = P('contour'),

    # Tests of distances: a dot chart with a row per level, which a result
    # without a split doesn't have.
    test                = c(C('dotchart'), P('null')),
    mrpp                = c(C('dotchart'), P('bar', 'null')),
    permdisp            = c(C('dotchart'), P('bar', 'null')),
    mirkat              = c(C('dotchart'), P('bar', 'null')),
    # Two configurations of each level's samples: the same chart, and the
    # samples' scatter (free axes).
    procrustes_test     = c(C('dotchart'), P('scatter', 'null')),
    coinertia           = c(C('dotchart'), P('scatter', 'null')),

    # Features against abundance, and curves.
    core_features       = c(P('curve', 'scatter'), N('detection', 'groups')),
    abundance_classes   = P('occurrence', 'scatter'),
    core_occupancy      = P('occurrence', 'curve'),
    neutral_model       = P('neutral', 'binomial'),
    niche_breadth       = P('breadth'),
    niche_breadth_test  = P('occurrence', 'breadth'),
    rarefaction_curve   = P('curve'),
    hill_extrapolation  = P('curve'),
    species_accumulation      = P('curve', 'box'),
    species_pool_accumulation = P('curve'),
    power               = P('curve'),

    # Samples and groups.
    cohesion            = P('scatter'),
    distance_decay      = P('scatter'),
    beta_partition      = P('scatter'),
    beta_partition_multi = C('partition'),
    mantel_correlogram  = P('correlogram'),
    phylo_signal        = P('correlogram'),
    assembly            = c(P('bar'), N('scatter')),
    stochasticity_ratio = P('bar', 'box'),
    icamp               = c(P('bar'), N('heatmap')),
    source              = P('bar'),
    first_differences   = P('box'),
    first_distances     = P('box'),
    volatility          = P('volatility'),

    # Prediction.
    random_forest       = c(C('roc', 'pr'), P('scatter'), N('bar', 'heatmap', 'curve')),
    coda_lasso          = c(C('pr'), N('signature', 'path', 'cv')),
    coda_lasso_pairwise = c(C('pr'), N('signature', 'path', 'cv')),
    elastic_net         = c(C('pr'), N('signature', 'path', 'cv')) )

  # Differential abundance: volcano and MA plots of every method.
  da <- names(MIECO_PLOTS)[vapply(MIECO_PLOTS, function (p) 'volcano' %in% p, logical(1))]
  for (k in da) out[[k]] <- {
    p <- MIECO_PLOTS[[k]]
    c(P(intersect(p, c('volcano', 'ma'))), N(setdiff(p, c('volcano', 'ma'))))
  }

  # The rest: plots that divide the page, heatmaps labelled on two sides,
  # networks, trees, and charts with a row per feature.
  for (k in setdiff(names(MIECO_PLOTS), names(out))) out[[k]] <- N(MIECO_PLOTS[[k]])
  out[names(MIECO_PLOTS)]
})

# The functions that draw the levels of a `split` of a count table themselves,
# and how.
SPLIT_DRAWERS <- c(plot_composition = 'panels', plot_abundance = 'combined')
# The axes that the panels of one share by default.
SPLIT_DRAWER_AXES <- c(plot_composition = 'y')

# What plot `plot` of a split result of kinds `kind` draws: 'panels',
# 'combined' or 'none'.
split_plot_tier <- function (kind, plot) {
  for (k in kind) if (!is.null(SPLIT_PLOTS[[k]])) {
    tier <- SPLIT_PLOTS[[k]][plot]
    return (if (is.na(tier)) 'none' else unname(tier))
  }
  'none'
}

# The plots that only a split result of kinds `kind` has: the first.
split_own_plots <- function (kind) {
  k <- Find(function (k) !is.null(SPLIT_PLOTS[[k]]), kind)
  if (is.null(k)) character(0) else setdiff(names(SPLIT_PLOTS[[k]]), MIECO_PLOTS[[k]])
}

# The axes that the panels of a plot share by default: both, except the
# axes of separate ordinations, which can't be compared.
SPLIT_FREE_AXES <- c('ord', 'envfit', 'ord_surface')
# (The scatter of two configurations too, though not the other plots of these.)
split_free <- function (kind, plot)
  any(kind %in% SPLIT_FREE_AXES) || (identical(plot, 'scatter') && any(kind %in% c('coinertia', 'procrustes_test')))
# (Counts of permutations, in bins of each panel's own width, can't be compared.)
# (Sample sizes are chosen from each level's own: from 20 samples in one to
# thousands in another.)
split_axes <- function (kind, plot) {
  if (split_free(kind, plot)) 'none'
  else if ('power' %in% kind) 'y'
  else if (identical(plot, 'null')) 'x'
  else 'both'
}


# The plots of a result of kinds `kind`: those of the first kind that has
# any, or NULL.
plots_of <- function (kind) {
  for (k in kind) if (!is.null(MIECO_PLOTS[[k]])) return (MIECO_PLOTS[[k]])
  NULL
}


# The plots that can draw `x`: its `.mieco$plots`.
mieco_plots <- function (x) {
  plots <- get_mieco(x, 'plots')
  if (is.character(plots)) plots else character(0)
}


# "plot_volcano(), plot_ma()" from c('volcano', 'ma').
plot_fn_names <- function (types) {
  paste0('plot_', types, '()', collapse = ', ')
}


#' Plot a mieco Result
#'
#' `plot()` draws a mieco result with one of mieco's `plot_*()` functions:
#' the one that `type` names, or else the result's default. The plots that
#' can draw a result are listed in its `.mieco` attribute (see [mieco]), as
#' the functions' suffixes, the default first: for
#' `c("volcano", "ma", "rank")`, `plot(x)` calls [plot_volcano()], and
#' `plot(x, type = "ma")` calls [plot_ma()]. When there are others, a
#' message names the one used and the rest: a condition of class
#' `mieco_plot_note`, which `options(mieco.plot_note = FALSE)` turns off
#' (for a server that draws many figures, say), as does
#' [suppressMessages()].
#'
#' @param x  A mieco result.
#'
#' @param type  The plot: one of `attr(x, ".mieco")$plots`. `NULL`, the
#'        default, draws the first. A value that isn't one of the
#'        result's plots, given without its name (`plot(ord, "Species",
#'        iris)`), is passed on to the default plot as its first argument.
#'
#' @param ...  Arguments for the `plot_*()` function.
#'
#' @return What the `plot_*()` function returns, invisibly.
#'
#' @seealso [mieco_plots] for the `plot_*()` functions.
#'
#' @export
#' @examples
#'     d <- bray(iris[, 1:4])
#'     attr(d, '.mieco')$plots
#'     plot(d)
#'
#'     ord <- pcoa(d)
#'     attr(ord, '.mieco')$plots
#'     plot(ord, 'Species', iris)
#'     plot(ord, type = 'scatter', groups = 'Species', data = iris)
plot.mieco <- function (x, type = NULL, ...) {

  stop_if_data(x)
  plots <- mieco_plots(x)
  if (!length(plots))
    stop_input(
      'This result has no plot',
      if (!length(mieco_kind(x))) ': its `.mieco` attribute is missing (see ?mieco)'
      else if (is_mieco(x, 'split')) ' that shows every level: take one out with split_level(), and plot that', '.',
      arg = 'x' )

  named <- 'type' %in% names(match.call(function (...) NULL, sys.call(), envir = parent.frame()))
  args  <- list(...)

  is_type <- is.character(type) && length(type) == 1 && !is.na(type) && type %in% plots
  if (!is_type && is.character(type) && length(type) == 1 && !is.na(type) &&
      type %in% PLOT_NAMES && is_mieco(x, 'split'))
    stop_split_plot(x, type, plots)
  if (!is_type && is.character(type) && length(type) == 1 && !is.na(type) &&
      type %in% PLOT_NAMES)
    stop_input(
      'plot_', type, '() cannot draw a result of ', get_mieco(x, 'fn'), '(), which has ',
      plot_fn_names(plots), '.', arg = 'type' )

  if (!is.null(type) && !is_type) {
    # A named `type` goes to the default plot when that takes one of its
    # own (plot.default()'s type = "n" for an ordination).
    if (named) args <- c(args, list(type = type))
    else       args <- c(list(type), args)
    type <- NULL
  }

  if (is.null(type)) {
    type <- plots[[1]]
    # A server that draws many figures turns it off with an option.
    if (length(plots) > 1 && !isFALSE(getOption('mieco.plot_note', TRUE)))
      message(structure(
        class = c('mieco_plot_note', 'message', 'condition'),
        list(call = NULL, message = paste0(
          'Plotting with plot_', type, '(). Also available for this object: ',
          plot_fn_names(plots[-1]), '.\n' ))))
  }

  invisible(do.call(plot_route, c(list(type, x), args)))
}


# Draws `x` as plot `type`: with the drawing function of its kind,
# plot_mieco_<kind>(), which is given `type` when it has more than one
# plot. An `x` that isn't a mieco result is made one first, when it has the
# shape of one that `type` draws (plot_input()).
plot_route <- function (.plot, x, ...) {

  # Named `.plot` so that a `type` in `...` (the user's own) is not taken
  # for it.
  type <- .plot

  # Plain data is made a result to draw it, and returned as it was given.
  given <- x
  plain <- !length(mieco_kind(x))
  if (plain) x <- plot_input(type, x)

  # A plain table of counts for plot_heatmap(): plot_abundance() draws it.
  if (inherits(x, 'mieco_plot_table')) return (invisible(plot_abundance(x$table, ...)))

  fn    <- paste0('plot_', type, '()')
  plots <- mieco_plots(x)
  f     <- mieco_method('plot', x)
  parts <- is_mieco(x, 'split')

  if (parts && !type %in% plots) stop_split_plot(x, type, plots)
  if (is.null(f) || !type %in% plots)
    stop_input(
      fn, ' cannot draw a result of ', get_mieco(x, 'fn'), '()',
      if (length(plots)) paste0(', which has ', plot_fn_names(plots)) else ', which has no plot',
      '.', arg = 'x' )

  if (!parts && length(own <- intersect(names(list(...)), SPLIT_PLOT_ARGS)))
    stop_input('`', own[[1L]], '` is for results made with `split`, and `x` is not one.', arg = own[[1L]])

  # (Its `type` first, so that `groups` given by position isn't taken for it.)
  args  <- list(...)
  typed <- 'type' %in% names(formals(f)) && !'type' %in% names(args)
  if (typed) args$type <- type
  else if (length(plots) > 1L && 'type' %in% names(formals(f)) && !identical(args$type, 'n') && !identical(args$type, 'p')) test_plot_type(args$type, plots)
  args <- plot_sample_data(f, args)
  # The core draws most (R/plot_core.r), and what follows is for the others.
  if (!parts && core_draws(x, type)) {
    own <- plot_name_args(f, args)
    if (typed) own$type <- NULL
    fig <- core_draw(x, type, own)
    # (Some give back more than the result: where a tree's nodes are.)
    return (invisible(if (!is.null(fig$value)) fig$value else if (plain) given else x))
  }
  if (parts) {
    if (typed) args$type <- NULL
    own <- (names(args) %||% rep('', length(args))) %in% SPLIT_PLOT_ARGS
    return (invisible(do.call(plot_split, c(list(x, type, args[!own]), args[own]))))
  }
  res <- do.call(f, c(list(x), args))
  invisible(if (plain && identical(res, x)) given else res)
}


# The error for a plot that can't show the split result `x`: the plots that
# can, and split_level().
stop_split_plot <- function (x, type, plots) {
  info <- split_info(x)
  stop_input(
    'plot_', type, '() can\'t show a split result of ', get_mieco(x, 'fn'), '(). ',
    if (length(plots)) paste0('To see every level of ', name_list(split_label(info)), ', use ', plot_fn_names(plots), '. '),
    'To plot one level, take its result out with split_level(), such as ',
    'split_level(x, "', split_names(info)[info$levels$tested][[1L]], '").', arg = 'x', class = 'mieco_split_plot_error' )
}


# The arguments `args` of the drawing function `f` (after `x`), with the one
# that is `f`'s `data`, by name or position, made sample metadata matched by
# row name (sample_data(): rbiom's `.sample` column, or an object's
# metadata).
plot_sample_data <- function (f, args) {
  if (!length(args)) return (args)
  nms <- names(args)
  if (is.null(nms)) nms <- rep('', length(args))
  if ('data' %in% nms) {
    at <- match('data', nms)
    if (!is.null(args[[at]])) args[at] <- list(sample_data(args[[at]]))
    return (args)
  }
  if (!'data' %in% names(formals(f))) return (args)
  at <- match('data', names(plot_name_args(f, args)))
  if (!is.na(at) && !is.null(args[[at]]))
    args[at] <- list(sample_data(args[[at]]))
  args
}


# The arguments `args` of the drawing function `f` (after `x`), with those
# given by position named: '' for one that `f` has no name for (in its `...`).
plot_name_args <- function (f, args) {
  if (!length(args)) return (args)
  nms <- names(args)
  if (is.null(nms)) nms <- rep('', length(args))
  ids <- paste0('.arg', seq_along(args))
  mc  <- tryCatch(
    match.call(f, as.call(c(list(as.name('f'), as.name('.x')), stats::setNames(lapply(ids, as.name), nms)))),
    error = function (e) NULL )
  for (nm in names(mc)[-1L]) {
    at <- if (nzchar(nm) && is.name(mc[[nm]])) match(as.character(mc[[nm]]), ids) else NA
    if (!is.na(at)) nms[[at]] <- nm
  }
  stats::setNames(args, nms)
}


# `x`, which is not a mieco result, as one that plot `type` draws; an error
# when it hasn't the shape of one.
plot_input <- function (type, x) {

  fn <- paste0('plot_', type, '()')

  # A dist, or a square symmetric matrix: distances.
  if (type == 'heatmap') {
    if ((is.matrix(x) || is.data.frame(x) || isS4(x) || inherits(x, c('simple_triplet_matrix', 'moxi'))) &&
        !inherits(x, 'dist') && !(is.matrix(x) && is.numeric(x) && nrow(x) == ncol(x) && isSymmetric(unname(x))))
      return (structure(list(table = x), class = 'mieco_plot_table'))
    if (is.matrix(x) && is.numeric(x) && nrow(x) == ncol(x) && isSymmetric(unname(x)))
      x <- stats::as.dist(x)
    if (inherits(x, 'dist'))
      return (new_mieco(x, 'dist', step = list()))
    stop_input(
      fn, ' draws a `dist`, a square symmetric matrix, or a mieco result that has a ',
      'heatmap, or a table of counts (drawn by plot_abundance()).', arg = 'x' )
  }

  # A numeric matrix with a row per sample and two or more axes.
  if (type == 'scatter') {
    if (is.data.frame(x) && all(vapply(x, is.numeric, logical(1)))) x <- as.matrix(x)
    if (is.matrix(x) && is.numeric(x) && ncol(x) >= 2 && nrow(x) >= 1) {
      cols <- colnames(x)
      return (ord_result(x, method = NULL, labels = rownames(x), cols = cols, prefix = if (is.null(cols)) 'Axis'))
    }
    stop_input(
      fn, ' draws a mieco result that has a scatter plot, such as an ordination, ',
      'or a numeric matrix with a row per sample and two or more columns.', arg = 'x' )
  }

  # A table with a row per feature: da_table()'s columns.
  if (type %in% c('volcano', 'rank')) {
    if (is.data.frame(x) && is.character(attr(x, 'split', exact = TRUE)))
      stop_input(
        fn, ' draws one test per feature, and `x` has every level of "', attr(x, 'split', exact = TRUE), '": plot the ',
        'split result itself, or the rows of one level.', arg = 'x' )
    if (is.data.frame(x) && all(c('feature', 'effect', 'p_value') %in% names(x))) {
      if (!'p_adjusted' %in% names(x)) x$p_adjusted <- core_p_adjust(x$p_value, 'BH')
      if (!'reject' %in% names(x))     x$reject     <- !is.na(x$p_adjusted) & x$p_adjusted <= 0.05
      return (new_mieco(x, c('da_table', 'da', 'features'), plots = c('volcano', 'rank'), step = list()))
    }
    stop_input(
      fn, ' draws a differential abundance result, or a data frame with a row ',
      'per feature and columns `feature`, `effect` and `p_value` (and, if you ',
      'have them, `p_adjusted` and `reject`), as da_table() returns.', arg = 'x' )
  }

  stop_input(
    fn, ' draws a mieco result that lists "', type, '" in its plots ',
    '(attr(x, ".mieco")$plots); `x` is not a mieco result.', arg = 'x' )
}
