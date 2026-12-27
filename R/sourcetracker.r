# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# sourcetracker() follows SourceTracker2 2.0.1-dev (BSD-3; Copyright (c)
# 2016, Biota Technology): gibbs_helper() in sourcetracker/_gibbs.py, and
# collapse_source_data(), gibbs() and collate_gibbs_results() in
# sourcetracker/_sourcetracker.py. Its sampler is ported to C in
# src/core/sourcetracker.c, whose header holds that license in full. See
# inst/COPYRIGHTS.



# The source-tracking methods: their IDs (the results' `method`) and display
# names, for plot titles and print() headers.
SOURCE_TRACKERS <- data.frame(
  id   = c('sourcetracker', 'feast'),
  name = c('SourceTracker', 'FEAST'),
  stringsAsFactors = FALSE )

source_tracker_name <- function (method) {
  i <- match(method, SOURCE_TRACKERS$id)
  if (length(i) != 1 || is.na(i)) NULL else SOURCE_TRACKERS$name[[i]]
}



#' Microbial source tracking (SourceTracker)
#'
#' Estimates what share of each **sink** sample's community came from each
#' of several **source** environments, and from an **unknown** source, with
#' SourceTracker's Bayesian Gibbs sampler (Knights et al. 2011), as
#' SourceTracker2 implements it.
#'
#' @inheritParams documentation
#'
#' @param counts  A numeric matrix of whole-number counts (samples
#'        \eqn{\times} features), sources and sinks together, or any table
#'        type listed under "Input Types".
#'
#' @param sources  Each sample's source environment: a vector with one
#'        value per sample (matched by name when both are named), or the
#'        name of a column of `data`. **`NA` marks a sink.** Samples with the
#'        same label are pooled into one environment. To leave a sample out
#'        altogether, remove it from `counts`.
#'
#' @param data  Optional sample metadata: a data frame with one row per
#'        sample (matched to the samples by row name when both have names),
#'        for `sources` to name a column of.
#'
#' @param depth  The rarefaction depth of the pooled source environments, or
#'        `NULL` not to rarefy them. Default: `1000`.
#'
#' @param sink_depth  The rarefaction depth of the sinks, or `NULL` not to
#'        rarefy them. Sinks with fewer reads are left out, with a
#'        warning. Default: `depth`.
#'
#' @param alpha1  The prior count added to every feature of every known
#'        source environment. Higher values trust the sources less and smooth
#'        their feature distributions. Default: `0.001`.
#'
#' @param alpha2  The prior count of every feature in the unknown source, as
#'        a fraction of the sink's depth. Higher values make the unknown
#'        source smoother. Must be positive. Default: `0.1`.
#'
#' @param beta  The prior count of the sink's reads in each source (the
#'        unknown included). Must be positive. Default: `10`.
#'
#' @param n_restarts  The number of independent Gibbs chains for each sink.
#'        Default: `10`.
#'
#' @param n_draws  The number of draws taken from each chain. Default: `1`.
#'
#' @param n_burnin  The number of passes over the sink's reads before the
#'        first draw. SourceTracker calls this `burnin`. Default: `100`.
#'
#' @param thin  The number of passes between draws. SourceTracker calls this
#'        `delay`. Default: `1`, as in SourceTracker2 (SourceTracker 1's
#'        default is 10).
#'
#' @param loo  Leave one out: instead of the sinks, track each pooled and
#'        rarefied source environment in turn against the others. Samples
#'        with `NA` in `sources` are then ignored. Default: `FALSE`.
#'
#' @param features  Also return each sink's reads by source and feature
#'        (attribute `features`). Default: `FALSE`.
#'
#' @param seed  Random seed for the rarefaction and the Gibbs chains: any
#'        integer. The same `seed` gives the same result for any `cpus`.
#'        Default: `0`.
#'
#' @param split  To track the sources separately within each level of a column of
#'        `data` (each body site, say), on that level's samples alone: its
#'        name, or one value per sample. Each level's sinks are then traced to
#'        the sources of the same level, which must have both; sources without
#'        a level are left out. The plot has a panel per level. See "Splitting
#'        other analyses" below, and [mieco_split]. `NULL` (the default) for
#'        one analysis of all the samples.
#'
#' @return A numeric matrix, a mieco result of kind `source` (class
#'   `c("mieco", "matrix", "array")`; see [mieco]): one row per sink, and
#'   one column per source environment (in the order of `levels(sources)`
#'   for a factor, otherwise sorted by name in the C locale), then
#'   `"Unknown"`. Each row holds the sink's mean source proportions, and
#'   sums to 1. With `loo = TRUE`, there is one row per environment, and 0
#'   in each environment's own column.
#'
#'   Attributes:
#'   \describe{
#'     \item{`sd`}{The standard deviations of the proportions over the
#'       draws, in the same shape. With the defaults they rest on only 10
#'       draws (`n_restarts` \eqn{\times} `n_draws`).}
#'     \item{`n_draws`}{The number of draws in total for each sink:
#'       `n_restarts * n_draws`.}
#'     \item{`features`}{With `features = TRUE`: a list with one matrix per
#'       sink, of the sink's reads assigned to each source (rows, as the
#'       columns of the result) from each feature (columns), averaged over
#'       the draws. Each matrix sums to the sink's (rarefied) depth.}
#'     \item{`method`}{`"sourcetracker"`.}
#'   }
#'
#'   It is still a matrix: `x[, "Unknown"]`, `rowSums(x)` and
#'   `barplot(t(x))` work as for any other. `plot()` draws the usual
#'   stacked bar chart, with [plot_bar()] (see [source_plots]).
#'
#' @details
#' **Sinks, sources and the unknown source.** A *sink* is a community whose
#' origins are in question (say an infant's gut, or a hospital surface);
#' the *sources* are samples of the environments it may have come from
#' (the mother's skin, vagina and stool; patients' skin; tap water). Each
#' environment's samples are pooled, and each read of the sink is assigned,
#' by the Gibbs sampler, to one of the environments or to an *unknown*
#' source, whose composition is learned from the reads assigned to it. The
#' proportions are the shares of the sink's reads assigned to each, averaged
#' over the draws.
#'
#' The model assumes that a sink is a mixture of its sources (and the
#' unknown). It is not when communities change after they arrive (growth,
#' competition, a different habitat), which can make sources look more or
#' less important than they were (Shenhav et al. 2019). In their simulations,
#' SourceTracker also tended to underestimate the unknown source.
#'
#' **The pipeline**, as SourceTracker2's:
#' 1. Each environment's samples are pooled by their **mean**, truncated to
#'    whole numbers (as SourceTracker2 does, although its README says
#'    "rounded").
#' 2. The pooled environments are rarefied to `depth`, and the sinks to
#'    `sink_depth`, without replacement. A source environment with fewer
#'    reads than `depth` is an error. Sinks with fewer reads than
#'    `sink_depth` are left out with a warning (class
#'    `mieco_sinks_dropped`, see [mieco_conditions]), as [rarefy()] leaves
#'    out samples; it is an error only when no sink has enough. With `loo = TRUE`, the
#'    held-out environment is already rarefied, and `sink_depth` is unused.
#' 3. For each sink, `n_restarts` chains each start from a uniform random
#'    assignment of the reads, run `n_burnin + (n_draws - 1) * thin + 1`
#'    passes over the reads (each in a new random order), and take a draw
#'    (the reads' current assignment) after pass `n_burnin + 1` and every
#'    `thin` passes after that.
#'
#' A read of feature \eqn{t} is assigned to known source \eqn{v} with
#' weight \eqn{(m_{vt} + \alpha_1)/(m_v + \tau\alpha_1)\,(c_v + \beta)},
#' and to the unknown source with weight \eqn{(u_t + \alpha_2 n)/(U +
#' \alpha_2 n\tau)\,(c_U + \beta)}, where \eqn{m} are the rarefied source
#' counts, \eqn{c} the sink's reads currently assigned to each source,
#' \eqn{u} (sum \eqn{U}) those assigned to the unknown by feature, \eqn{n}
#' the sink's depth, and \eqn{\tau} the number of features: **every column
#' of `counts`**, including features that are zero everywhere, as in
#' SourceTracker2. Removing empty features therefore changes the result a
#' little.
#'
#' **Rarefaction depth matters.** Rarefying the sources to `depth` sets how
#' much evidence each environment's feature distribution carries; rarefying
#' the sinks to `sink_depth` sets how many reads are assigned, and so how
#' smooth the unknown source is (`alpha2` is per read of the sink). Results
#' at different depths aren't directly comparable, and a deeper `depth`
#' makes rare features of the sources count.
#'
#' **Reproducibility.** Rarefying sink \eqn{i} uses the same random stream
#' as [rarefy()] would for sample \eqn{i} of `counts`, so that each sink
#' is rarefied exactly as `rarefy(counts, sink_depth, seed = seed)`
#' rarefies it. Each chain has its own stream, chosen by the sink's
#' position in `counts` and the restart. The result is therefore the same
#' for any `cpus`, and a sink's result doesn't change when sinks after it
#' in `counts` are added or removed.
#'
#' **The stacked bar chart.** `plot(x)` draws one bar per sink, divided by
#' source, with the unknown in grey; `barplot(t(x), legend.text = TRUE)`
#' draws much the same with base graphics alone.
#'
#' @inheritSection documentation Input Types
#'
#' @section Differences from SourceTracker2:
#' * Each sink and restart has its own random stream of `seed`, so results
#'   are reproducible and identical for any `cpus`. SourceTracker2's
#'   `--jobs` workers either share one random state or start unseeded, so
#'   its results depend on `jobs` and the operating system. Its random
#'   numbers (NumPy's, and scikit-bio's subsampling) aren't reproduced, so
#'   results agree with SourceTracker2's in distribution, not draw for draw.
#' * One `sources` vector, with `NA` for sinks, replaces SourceTracker2's
#'   `SourceSink` and `Env` metadata columns.
#' * `sd` is the standard deviation of the per-draw proportions. SourceTracker2
#'   divides each draw's counts by the total over *all* draws before taking
#'   the standard deviation, so its reported values are these divided by
#'   the number of draws.
#' * `features` holds the mean over the draws. SourceTracker2's feature
#'   tables (its docstring says averages) are sums over the draws: multiply
#'   by `attr(x, "n_draws")` to get them.
#' * Counts must be whole numbers; SourceTracker2 truncates others.
#' * `loo = TRUE` works. SourceTracker2's leave-one-out (2.0.1-dev, with
#'   current pandas) fails: it keeps the held-out environment among the
#'   sources. mieco does what it intends, holding it out.
#'
#' @section Differences from SourceTracker 1:
#' The original R script's `delay` (here `thin`) defaults to 10, not 1.
#' Its leave-one-out holds out individual source samples; SourceTracker2's
#' (and so `loo = TRUE` here) holds out whole pooled environments.
#' SourceTracker 1's `tune.st()` (choosing `alpha1` and `alpha2` by
#' leave-one-out) isn't provided.
#'
#' @section Same names in other packages:
#' SourceTracker 1's R script defines `sourcetracker()`, the same method
#' (it isn't a package on CRAN). FEAST (Shenhav et al. 2019; package
#' 'FEAST' on GitHub) is the other common source-tracking method: see
#' [feast()].
#'
#' @inheritSection mieco_split Splitting other analyses
#'
#' @references
#' `r mieco_refs('knights2011', 'shenhav2019')`
#'
#' @seealso [mieco_seed], on seeds and random numbers.
#'
#' @export
#' @examples
#'     # Two source environments, three samples of each, and three sinks:
#'     # a mix of soil and water, mostly soil, and mostly something else.
#'     soil  <- c(300, 200, 100, 50, 0, 0, 0, 0)
#'     water <- c(0, 0, 50, 100, 200, 300, 0, 0)
#'     other <- c(0, 0, 0, 0, 0, 0, 300, 350)
#'     counts <- rbind(
#'       soil1  = soil + c(10, 0, 5, 0, 0, 0, 0, 0),
#'       soil2  = soil + c(0, 20, 0, 5, 0, 0, 0, 0),
#'       soil3  = soil,
#'       water1 = water + c(0, 0, 0, 0, 10, 0, 0, 0),
#'       water2 = water + c(0, 0, 0, 10, 0, 20, 0, 0),
#'       water3 = water,
#'       mix    = soil + water,
#'       soily  = 3 * soil + water,
#'       novel  = soil + 5 * other )
#'     sources <- c(rep('soil', 3), rep('water', 3), NA, NA, NA)
#'
#'     st <- sourcetracker(counts, sources, depth = 500, n_burnin = 20)
#'     st
#'
#'     plot(st)
#'
#'     # Leave one out: how distinct are the environments?
#'     sourcetracker(counts, sources, depth = 500, n_burnin = 20, loo = TRUE)
sourcetracker <- function (
    counts, sources, data = NULL, margin = 1L,
    depth = 1000L, sink_depth = depth,
    alpha1 = 1e-3, alpha2 = 0.1, beta = 10,
    n_restarts = 10L, n_draws = 1L, n_burnin = 100L, thin = 1L,
    loo = FALSE, features = FALSE, seed = 0L,
    split = NULL, cpus = n_cpus() ) {
  native_fn('sourcetracker')
}



#------------------------------------------------------------------------------
# Printing and plotting: shared by every source-tracking method (method
# `sourcetracker` and `feast`).
#------------------------------------------------------------------------------

print_mieco_source <- function (x, n = NULL, width = NULL, digits = 3L, ...) {

  att <- attributes(x)
  sym <- print_sym()
  k   <- ncol(x)
  nm  <- source_tracker_name(att$method)

  head <- c(
    sprintf('A matrix: %d sink%s %s %d source%s', nrow(x), if (nrow(x) == 1) '' else 's',
            sym$times, k, if (k == 1) '' else 's'),
    if (!is.null(nm)) sprintf('Source contributions (%s)', nm),
    if (is.numeric(att$n_draws)) sprintf('Mean of %d draw%s', att$n_draws, if (att$n_draws == 1) '' else 's') )

  m <- unclass(x)
  attributes(m) <- att[c('dim', 'dimnames')]
  df <- as.data.frame(m, stringsAsFactors = FALSE, optional = TRUE)
  if (is.null(colnames(m))) names(df) <- sprintf('[,%d]', seq_len(k))

  cat(
    print_table_lines(
      df, head, n = n, width = width, digits = digits, types = FALSE,
      rows = 'sinks', attrs = print_attrs(x, c('dim', 'dimnames', 'class')) ),
    sep = '\n' )
  invisible(x)
}


#' Plots of Source Contributions
#'
#' `plot()` of a [sourcetracker()] or [feast()] result draws [plot_bar()],
#' its only plot: the usual stacked bar chart of a source-tracking result, one bar
#' per sink, divided into its estimated proportions from each source, with
#' the unknown source last, in grey.
#'
#' @section Arguments:
#' Given to `plot()` or to [plot_bar()], after `x`:
#'
#' * `horiz`: Draw the bars horizontally. Default: `FALSE`.
#' * `legend`: Where to put the legend of sources, outside the plot: `"right"` (the default) or `"bottom"`, or `NULL` (or `FALSE`) for none.
#' * `...`: Passed on to [graphics::barplot()], such as `main`, `col`,
#'   `names.arg`, `las` or `border`.
#'
#' @return `x`, invisibly.
#'
#' @seealso [sourcetracker()], [feast()], [mieco_plots]
#'
#' @name source_plots
#' @examples
#'     counts <- rbind(
#'       a1 = c(90, 10, 0, 0), a2 = c(80, 20, 0, 0),
#'       b1 = c(0, 0, 70, 30), b2 = c(0, 5, 60, 35),
#'       s1 = c(45, 10, 30, 15), s2 = c(80, 15, 5, 0) )
#'     st <- sourcetracker(
#'       counts, c('a', 'a', 'b', 'b', NA, NA), depth = NULL, n_burnin = 10 )
#'     plot(st)
#'     plot_bar(st, horiz = TRUE)
NULL


# Draws a source-tracking result (see ?source_plots).
plot_mieco_source <- function (x, horiz = FALSE, legend = 'right', ...) {

  args <- list(...)
  pos  <- plot_legend_pos(legend)
  m    <- unclass(x)
  attributes(m) <- attributes(x)[c('dim', 'dimnames')]
  k    <- ncol(m)
  srcs <- colnames(m)
  if (is.null(srcs)) srcs <- sprintf('Source %d', seq_len(k))
  unk  <- identical(srcs[[k]], 'Unknown')
  col  <- if (unk) c(plot_palette(k - 1L), 'grey80') else plot_palette(k)
  col  <- plot_arg(args, 'col', col)

  # In a panel of a split: the colours of the sources of every level, and the
  # sinks' names, which are this panel's own.
  if (panel_is_one()) {
    keys <- panel_keys(setdiff(srcs, 'Unknown'))
    if (!'col' %in% names(args)) col <- c(plot_palette(length(keys)), 'grey80')
    keys <- c(keys, 'Unknown')
    all  <- matrix(0, nrow(m), length(keys), dimnames = list(rownames(m), keys))
    all[, srcs] <- m
    m    <- all
    srcs <- keys
    k    <- length(keys)
    panel_exact()
    panel_see('names', TRUE)
  }

  nm   <- source_tracker_name(attr(x, 'method', exact = TRUE))
  main <- plot_title(x, if (is.null(nm)) 'Source contributions' else sprintf('Source contributions (%s)', nm))

  # The legend of sources, outside the plot.
  leg <- plot_legend_spec(pos, rev(srcs), fill = rev(rep_len(col, k)))

  # In a panel, every sink's name, or none where they would be too small.
  xcat <- NULL
  if (panel_is_one() && !horiz) {
    fits <- nrow(m) * plot_line_h(0.4) <= graphics::par('fin')[[1L]]
    xcat <- list(at = 0.7 + 1.2 * (seq_len(nrow(m)) - 1), labels = if (fits) rownames(m) else rep('', nrow(m)), tick = FALSE)
    if (!'names.arg' %in% names(args)) args$axisnames <- FALSE
  }

  plot_do(
    graphics::barplot, c(list(t(m)), plot_drop(args, 'col')),
    list(
      col = col, horiz = horiz, las = 1, border = NA,
      main = main,
      xlab = if (horiz) 'Proportion' else '',
      ylab = if (horiz) '' else 'Proportion',
      xlim = if (horiz) c(0, 1),
      ylim = if (!horiz) c(0, 1) ),
    xcat = xcat, legend = leg )

  invisible(x)
}
