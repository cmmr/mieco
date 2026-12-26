# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


# Community types: the result that enterotype(), valencia() and dmm()
# return, with its print() and plot() methods. See ?mieco_types and
# ?types_plots.



#' Community types
#'
#' [enterotype()], [valencia()] and [dmm()] assign each
#' sample to one of a few community types, and return a data frame, a mieco
#' result of kinds `<method>` and `types` (such as `c("dmm", "types")`; see
#' [mieco] and [mieco_kinds]), with one row per sample, in the input's
#' order, and the sample names as row names. Its title is the method's
#' name, such as "Dirichlet-Multinomial Mixtures".
#'
#' `plot()` draws [plot_bar()], each type's composition; [plot_curve()]
#' (the criterion that chose the number of types, for [enterotype()] and
#' [dmm()]) and [plot_box()] (the samples' scores, for [valencia()]) are
#' also available where they apply: see [types_plots].
#'
#' @section Columns:
#' * `sample`: the sample's name (or its position, for unnamed samples).
#' * `type`: the type assigned to it, a factor whose levels are the types in
#'   order: `"1"`, `"2"`, ... for [enterotype()] and [dmm()]; the sub-CSTs
#'   `"I-A"` to `"V"` for [valencia()].
#' * Columns of the method: for [enterotype()], `silhouette`, the sample's
#'   silhouette width; for [valencia()], `cst` (the higher-order community
#'   state type), `score` (the similarity to the assigned centroid) and
#'   `matched`; for [dmm()], `probability`, the posterior probability of the
#'   assigned type.
#'
#' @section Attributes:
#' * `types`: a data frame, one row per type: `type`, `n_samples`,
#'   `top_feature` (the feature of largest mean proportion, Arumugam et
#'   al.'s "driver"; `NA` without abundances), and columns of the method,
#'   such as [enterotype()]'s `medoid` and `silhouette`, [valencia()]'s
#'   `cst` and reference scores, or [dmm()]'s `weight` and `precision`.
#' * `profiles`: a types \eqn{\times} features matrix of each type's mean
#'   proportions (`NULL` without abundances); for [valencia()], the
#'   centroids; for [dmm()], the Dirichlet means.
#' * `selection`: a data frame, one row per number of types tried, with the
#'   criterion that chose among them, and `selected`, `TRUE` for the one
#'   chosen. Absent (`NULL`) for [valencia()], whose centroids fix the
#'   types.
#' * Attributes of the method, such as [valencia()]'s `scores` (every
#'   sample's similarity to every centroid), or [dmm()]'s `posterior` and
#'   `alpha`.
#' * `method`: the function that made the result, such as `"enterotype"`.
#'
#' @section Using the types:
#' `res$type` is a plain factor, so it can be given as `groups` to any test,
#' such as [permanova()], or to an ordination's `plot()`, to colour the
#' samples by type.
#'
#' @name mieco_types
#' @seealso [enterotype()], [valencia()], [dmm()], [types_plots]
#' @examples
#'     et <- enterotype(iris[, 1:4], n_types = 2:5)
#'     et
#'     table(et$type)
#'     attr(et, 'types')
#'     attr(et, 'selection')
#'
#'     # The types as groups.
#'     permanova(jensen(iris[, 1:4]), et$type)
NULL



# Facts about each method that makes community types (README: "Facts about a
# method live in a registry keyed by `method`"): its display name, and the
# `selection` column that chose the number of types, with its label and
# whether its largest ('max') or smallest ('min') value wins.
# valencia() has no criterion: its centroids fix the number of types, and
# its `selection` is NULL. dmm() can choose by another criterion (its
# `criterion` argument); the result's `criterion` attribute then names the
# column, labelled from TYPES_CRITERIA.
COMMUNITY_TYPES <- data.frame(
  stringsAsFactors = FALSE,
  id              = c('enterotype',              'valencia',                       'dmm'),
  name            = c('Enterotypes',             'VALENCIA Community State Types', 'Dirichlet-Multinomial Mixtures'),
  criterion       = c('ch',                      NA,                               'laplace'),
  criterion_label = c('Calinski-Harabasz index', NA,                               'Laplace approximation'),
  best            = c('max',                     NA,                               'min') )

TYPES_CRITERIA <- c(
  ch      = 'Calinski-Harabasz index',
  laplace = 'Laplace approximation',
  aic     = 'AIC',
  bic     = 'BIC' )


# The registry row of result `x`'s method, with its criterion; NULL for
# another method.
community_types_row <- function (x) {
  method <- attr(x, 'method', exact = TRUE)
  if (!is.character(method) || length(method) != 1L) return (NULL)
  i <- match(method, COMMUNITY_TYPES$id)
  if (is.na(i)) return (NULL)
  reg  <- COMMUNITY_TYPES[i, , drop = FALSE]
  crit <- attr(x, 'criterion', exact = TRUE)
  if (is.character(crit) && length(crit) == 1 && crit %in% names(TYPES_CRITERIA)) {
    reg$criterion       <- crit
    reg$criterion_label <- TYPES_CRITERIA[[crit]]
  }
  reg
}



# The result: `df` (sample, type, method columns) with its attributes, in
# the order listed in ?mieco_types, titled with the method's name, and
# listing the plots it can draw (see types_plots_of()).
new_mieco_types <- function (df, method, types, profiles, selection, ...) {
  if (anyNA(df$sample)) stop_input('Every sample must have a name, or none.')
  if (anyDuplicated(df$sample))
    stop_input('The samples must have different names; repeated: ', name_list(unique(df$sample[duplicated(df$sample)])), '.')
  rownames(df) <- df$sample
  extra <- list(...)
  attr(df, 'types')     <- types
  attr(df, 'profiles')  <- profiles
  attr(df, 'selection') <- selection
  for (nm in names(extra)) attr(df, nm) <- extra[[nm]]
  attr(df, 'method')    <- method
  reg <- community_types_row(df)
  new_mieco(
    df, c(method, 'types'), base = 'data.frame',
    title = if (!is.null(reg)) reg$name,
    plots = types_plots_of(df) )
}


# The plots a community types result `x` can draw: `bar` (the profiles)
# when it has profiles, `curve` when it has the criterion that chose the
# number of types, `box` (the scores) for valencia() when a sample has a
# type.
types_plots_of <- function (x) {
  reg <- community_types_row(x)
  sel <- attr(x, 'selection', exact = TRUE)
  tps <- attr(x, 'types', exact = TRUE)
  c(
    if (!is.null(attr(x, 'profiles', exact = TRUE))) 'bar',
    if (!is.null(reg) && is.data.frame(sel) && isTRUE(reg$criterion %in% names(sel))) 'curve',
    if (!is.null(attr(x, 'scores', exact = TRUE)) && is.data.frame(tps) &&
        'score' %in% names(x) && any(tps$n_samples > 0)) 'box' )
}



# Each type's mean proportions, from the samples' proportions `p` (samples x
# features) and their types `type` (a factor). A types x features matrix.
types_profiles <- function (p, type) {
  k   <- nlevels(type)
  out <- matrix(0, k, ncol(p), dimnames = list(levels(type), colnames(p)))
  for (t in seq_len(k)) {
    rows <- which(as.integer(type) == t)
    if (length(rows)) out[t, ] <- core_col_means(p[rows, , drop = FALSE])
  }
  out
}


# The feature of largest mean proportion in each type: its name, or its
# position when the features are unnamed. NA without profiles.
types_top_feature <- function (profiles, k) {
  if (is.null(profiles)) return (rep(NA_character_, k))
  nms <- colnames(profiles)
  if (is.null(nms)) nms <- as.character(seq_len(ncol(profiles)))
  nms[apply(profiles, 1L, which.max)]
}



#------------------------------------------------------------------------------
# print()
#------------------------------------------------------------------------------

# print() of a community types result.
print_mieco_types <- function (x, n = NULL, width = NULL, digits = 3L, ...) {

  sym   <- print_sym()
  types <- attr(x, 'types', exact = TRUE)
  sel   <- attr(x, 'selection', exact = TRUE)
  reg   <- community_types_row(x)
  title <- mieco_title(x)
  if (is.null(title) && !is.null(reg)) title <- reg$name

  k    <- if (is.data.frame(types)) nrow(types) else nlevels(x$type)
  used <- if (is.data.frame(types)) sum(types$n_samples > 0) else length(unique(stats::na.omit(x$type)))
  out  <- character(0)

  how <- ''
  if (is.data.frame(sel) && nrow(sel) > 1 && !is.null(reg) && reg$criterion %in% names(sel))
    how <- sprintf(
      ', chosen by the %s from %s',
      reg$criterion_label, print_range(sel$n_types) )
  if (used < k) how <- sprintf(' (%d with samples)%s', used, how)
  n_na <- sum(is.na(x$type))
  if (n_na) how <- sprintf('%s; %d without a type', how, n_na)
  out <- c(out, sprintf('# %s', title), sprintf('# %d samples in %d types%s', nrow(x), k, how))

  if (is.data.frame(types))
    out <- c(out, '#', print_table_lines(
      types, 'Types:', n = Inf, width = width, digits = digits, types = FALSE ))

  if (is.data.frame(sel) && nrow(sel) > 1)
    out <- c(out, '#', print_table_lines(
      sel, 'Selection:', n = Inf, width = width, digits = digits, types = FALSE ))

  df <- x
  class(df) <- 'data.frame'
  out <- c(out, '#', print_table_lines(
    df, sprintf('Samples: a data.frame: %d %s %d', nrow(df), sym$times, length(df)),
    n = n, width = width, digits = digits,
    attrs = print_attrs(x, c('names', 'row.names', 'class')) ))

  cat(out, sep = '\n')
  invisible(x)
}


# "2 to 10", "2, 4 and 7", or "3".
print_range <- function (v) {
  v <- sort(unique(v))
  if (length(v) == 1) return (as.character(v))
  if (all(diff(v) == 1)) return (sprintf('%d to %d', v[[1]], v[[length(v)]]))
  paste(paste(v[-length(v)], collapse = ', '), 'and', v[[length(v)]])
}



#------------------------------------------------------------------------------
# plot()
#------------------------------------------------------------------------------

#' Plots of Community Types
#'
#' `plot()` of a result of [enterotype()], [valencia()] or [dmm()] (see
#' [mieco_types]) draws [plot_bar()] of the types' profiles; [plot_curve()]
#' of the criterion that chose the number of types, and [plot_box()] of
#' the samples' scores, are also available where they apply. A result
#' lists the ones it can draw.
#'
#' * [plot_bar()]: stacked bars of each type's composition (for
#'   [enterotype()], its samples' mean proportions; for [valencia()], the
#'   centroids; for [dmm()], the Dirichlet means), with the `n_features`
#'   features that reach the largest proportion in any type, and the rest
#'   pooled as "Other". The bars are labelled with the type and its number
#'   of samples.
#' * [plot_curve()]: the criterion that chose the number of types (for
#'   [enterotype()], the Calinski-Harabasz index; for [dmm()], the Laplace
#'   approximation, or the AIC or BIC that chose) against the number of
#'   types, with the one chosen circled. Not for [valencia()], whose
#'   centroids fix the types.
#' * [plot_box()] ([valencia()] only): boxplots of the samples' scores
#'   (their similarity to their sub-CST's centroid), one per sub-CST with
#'   samples, in VALENCIA's colours, each beside a diamond and bar for the
#'   mean \eqn{\pm} standard deviation of VALENCIA's reference samples, as
#'   VALENCIA's own plot shows them.
#'
#' The types keep the order of `levels(x$type)` in every plot.
#'
#' @section Arguments:
#' Given to `plot()` or to the `plot_*()` function, after `x`:
#'
#' * `n_features`: for [plot_bar()], the number of features to show.
#'   Default `10`.
#' * `...`: passed on to [graphics::barplot()],
#'   [graphics::plot.default()] or [graphics::boxplot()], such as `main`,
#'   `ylab` or `col`.
#'
#' @return `x`, invisibly.
#'
#' @seealso [mieco_types], [mieco_plots]
#'
#' @name types_plots
#' @examples
#'     et <- enterotype(iris[, 1:4], n_types = 2:5)
#'     plot(et)
#'     plot(et, 'curve')
#'
#'     # VALENCIA on thirteen samples made from its centroids.
#'     counts <- round(valencia_centroids * 10000)
#'     rownames(counts) <- paste0('S', 1:13)
#'     vl <- valencia(counts)
#'     plot(vl)
#'     plot_box(vl)
NULL


# Draws a community types result (see ?types_plots).
plot_mieco_types <- function (x, type = c('bar', 'curve', 'box'), n_features = 10, ...) {

  type <- match.arg(type)
  args <- list(...)
  reg  <- community_types_row(x)
  main <- plot_title(x, if (!is.null(reg)) reg$name else 'Community types')

  if (type == 'box') return (invisible(plot_types_scores(x, args, main)))

  if (type == 'curve') {

    sel <- attr(x, 'selection', exact = TRUE)
    if (is.null(reg) || !is.data.frame(sel) || !reg$criterion %in% names(sel))
      stop_input('This result has no criterion to plot.')

    v <- sel[[reg$criterion]]
    i <- which(sel$selected)

    plot_do(
      graphics::plot.default, c(list(sel$n_types, v), args),
      list(
        type = 'b', pch = 16, xaxt = 'n', las = 1, main = main,
        sub  = sprintf('Chosen: %d types', sel$n_types[i]),
        xlab = 'Number of types',
        ylab = reg$criterion_label ))

    if (plot_x_axis(args)) graphics::axis(1, at = sel$n_types)
    if (length(i))
      graphics::points(sel$n_types[i], v[i], cex = 2.5, lwd = 2, col = PLOT_HIGHLIGHT)

    return (invisible(x))
  }


  # Profiles: stacked bars.
  prof <- attr(x, 'profiles', exact = TRUE)
  if (is.null(prof))
    stop_input(
      'This result has no profiles: give enterotype() a count table, ',
      'or `counts` along with distances.' )

  n_features <- plot_count(n_features, 'n_features')
  if (n_features < 1) stop_input('`n_features` must be at least 1.', arg = 'n_features')
  if (is.null(colnames(prof))) colnames(prof) <- as.character(seq_len(ncol(prof)))

  top  <- apply(prof, 2L, max)
  keep <- utils::head(order(-top, seq_along(top)), min(n_features, ncol(prof)))
  bars <- prof[, keep, drop = FALSE]
  rest <- 1 - rowSums(bars)
  if (any(rest > 1e-12)) bars <- cbind(bars, Other = pmax(rest, 0))

  types <- attr(x, 'types', exact = TRUE)
  sizes <- if (is.data.frame(types)) types$n_samples else as.vector(table(x$type))
  lab   <- sprintf('%s\n(n = %d)', rownames(prof), sizes)
  cex_n <- if (nrow(prof) > 8) 0.7 else 1

  col <- plot_palette(length(keep))
  if (ncol(bars) > length(keep)) col <- c(col, 'grey85')

  # Room for the legend in the right margin.
  leg  <- rev(colnames(bars))
  lcol <- rev(col)
  mar  <- graphics::par('mar')
  w    <- max(graphics::strwidth(leg, units = 'inches', cex = 0.8)) + 0.45
  lines_w <- w / graphics::par('csi')
  op <- graphics::par(mar = c(mar[1:3], max(mar[4], lines_w + 1)))
  on.exit(graphics::par(op), add = TRUE)

  mp <- plot_do(
    graphics::barplot, c(list(t(bars)), args),
    list(
      col = col, names.arg = lab, las = 1, border = NA, cex.names = cex_n,
      main = main, xlab = 'Type', ylab = 'Mean proportion',
      ylim = c(0, 1), axisnames = FALSE ))
  if (plot_x_axis(args)) plot_axis(1, at = mp, labels = lab, tick = FALSE, cex.axis = cex_n)

  graphics::legend(
    x = graphics::par('usr')[2], y = graphics::par('usr')[4],
    legend = leg, fill = lcol, border = NA, bty = 'n', cex = 0.8, xpd = NA )

  invisible(x)
}



# plot(type = 'box'), for valencia(): each sub-CST's scores (boxes, in
# VALENCIA's colours), beside VALENCIA's reference mean +/- sd (diamond and
# bar), for the sub-CSTs with samples, as Valencia.py's plot draws them.
plot_types_scores <- function (x, args, main) {

  types <- attr(x, 'types', exact = TRUE)
  if (is.null(attr(x, 'scores', exact = TRUE)) || !is.data.frame(types) ||
      !'score' %in% names(x))
    stop_input('Only valencia() results have scores to plot.')

  lev <- as.character(types$type[types$n_samples > 0])
  if (!length(lev))
    stop_input('No sample was assigned a type, so there are no scores to plot.')

  vals <- lapply(lev, function (l) x$score[which(x$type == l)])
  at   <- seq_along(lev)
  i    <- match(lev, as.character(types$type))
  m    <- types$reference_score_mean[i]
  s    <- types$reference_score_sd[i]
  col  <- valencia_colours(lev)

  plot_do(
    graphics::boxplot, c(list(vals), args),
    list(
      at = at - 0.15, boxwex = 0.4, col = col, names = lev, xaxt = 'n',
      xlim = c(0.5, length(lev) + 0.5), ylim = c(0, 1), las = 1,
      main = main, xlab = 'Sub-CST', ylab = 'Similarity to assigned sub-CST' ),
    legend = if (any(!is.na(m))) plot_legend_spec(
      'right', c('These samples', 'VALENCIA reference: mean +/- sd'),
      pch = c(22, 23), pt.bg = 'grey85', pt.cex = c(2, 1.2), lty = c(NA, 1) ))

  if (plot_x_axis(args)) plot_axis(1, at = at, labels = lev)

  ref <- which(!is.na(m))
  if (length(ref)) {
    graphics::segments(at[ref] + 0.25, m[ref] - s[ref], at[ref] + 0.25, m[ref] + s[ref], lwd = 1.5)
    graphics::points(at[ref] + 0.25, m[ref], pch = 23, bg = col[ref], cex = 1.2)
  }

  x
}


# `n_types` as given: whole numbers, in order, each once.
types_numbers <- function (x) {
  if (!is.numeric(x) || length(x) == 0 || any(!is.finite(x)) || any(x != floor(x)))
    stop_input('`n_types` must be whole numbers.', arg = 'n_types')
  sort(unique(as.integer(pmax(pmin(x, .Machine$integer.max), 0))))
}
