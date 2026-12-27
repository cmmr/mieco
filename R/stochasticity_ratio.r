# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# stochasticity_ratio() is written from Ning et al. (2019, PNAS, Eqs. 1-15),
# Liang et al. (2020) and NST's help pages. NST (GPL-2) was run only for its
# outputs: tNST(), cNST() and nst.boot(), and taxo.null()'s null tables; its
# code was not read. The draws are in src/core/stochasticity_ratio.c.


#' Stochasticity Ratios (NST, MST)
#'
#' How stochastic was the assembly of a group of communities? Compares the
#' observed similarities between the group's samples with those of null
#' communities that keep chosen properties of the table, and gives one
#' number per group: the normalized stochasticity ratio (**NST**; Ning et
#' al. 2019), the modified stochasticity ratio (**MST**; Liang et al. 2020)
#' and the stochasticity ratio (**ST**; Zhou et al. 2014), as the NST
#' package's `tNST()` does. Values above 0.5 (50%) are read as more
#' stochastic assembly, below as more deterministic. With `compare = TRUE`,
#' the groups are bootstrapped and every pair of groups compared, as NST's
#' `nst.boot()` does.
#'
#' @inheritParams documentation
#'
#' @param counts   A numeric matrix of counts (samples \eqn{\times}
#'        features, see `margin`), or any of the other objects listed in
#'        "Input Types". With `abundance_weighted = TRUE`, whole numbers
#'        (individuals are drawn into the null communities): rarefy first
#'        (see [rarefy()]) when the samples' depths differ, as abundance-based
#'        similarities depend on them. Every sample needs a count above 0.
#'
#' @param groups   The samples' groups (treatments, sites, times), whose
#'        ratios are computed apart from the pairs of samples within each:
#'        one value per sample, or the name of a column of `data`. The null
#'        communities are drawn from the whole table. Default: `NULL` (one
#'        group of all the samples).
#'
#' @param data   A data frame with one row per sample, holding `groups`.
#'        Matched to the samples by row names when it has them. Default:
#'        `NULL`.
#'        Samples with a missing value (`NA`) in a variable the call uses are
#'        left out, with a warning: see [mieco_missing].
#'
#' @param metric   The similarity of two samples: `'jaccard'` (Jaccard, or
#'        with abundances Ruzicka, \eqn{\sum \min / \sum \max}; NST's
#'        default) or `'bray'` (Sørensen, or with abundances 1 - Bray-Curtis).
#'        Default: `'jaccard'`.
#'
#' @param null_model   How the null tables are made, by NST's codes (Gotelli
#'        2000), the first letter for the features' occurrences, the second
#'        for the samples' richness:
#'   * `'pf'`: each sample keeps its richness, and its features are drawn
#'     with probabilities proportional to their occurrences (the number of
#'     samples they are in). NST's default.
#'   * `'pe'`: the table keeps its number of presences, which go to cells
#'     with probabilities proportional to their feature's occurrences; the
#'     samples' richness varies.
#'   * `'ff'`: both the features' occurrences and the samples' richness are
#'     kept.
#'
#'   Default: `'pf'`.
#'
#' @param abundance_weighted   `TRUE` to use abundances: the similarity is
#'        abundance-based, and each null community gets one individual of
#'        each of its features and the rest of the sample's individuals at
#'        random, in proportion to the features' total counts over the table.
#'        `FALSE` for presence and absence. Default: `TRUE`.
#'
#' @param n_draws   The number of null tables. Default: `1000` (NST's
#'        `rand`).
#'
#' @param compare   `TRUE` to bootstrap each group's samples, giving the
#'        variation of its ratios, and to compare every pair of groups.
#'        Default: `TRUE`.
#'
#' @param n_bootstraps   The number of bootstrap resamples of each group.
#'        Default: `999` (NST's `nst.boot()`).
#'
#' @param p_adjust   How the comparisons' p-values are adjusted, over the
#'        pairs of groups, for each ratio: one of `stats::p.adjust.methods`.
#'        Default: `'holm'`.
#'
#' @param seed   An integer seed for the null tables and the bootstrap. The
#'        same seed gives the same results. Default: `0`.
#'
#' @param split  To estimate the ratios separately within each level of a column of
#'        `data` (each body site, say), on that level's samples alone: its
#'        name, or one value per sample. The null communities are drawn from
#'        the level's own samples. The comparisons' p-values are adjusted by
#'        `p_adjust` over the levels, for each ratio. The plots have a panel
#'        per level; without `groups`, one figure with a bar (or box) for
#'        each. See "Splitting" below, and [mieco_split]. `NULL` (the default)
#'        for one analysis of all the samples.
#'
#' @param split_adjust  With `split`: `'all'` (the default) adjusts the p-values by
#'        `p_adjust` over all the levels together, `'level'` within each level
#'        alone.
#'
#' @return A mieco result (see [mieco]) of kind `stochasticity_ratio`: a
#'   data frame with one row per group:
#'
#'   * `group`: The group (`NA` without `groups`).
#'   * `n_samples`, `n_pairs`: Its samples, and the pairs of them.
#'   * `st`: The stochasticity ratio, ST.
#'   * `nst`: The normalized stochasticity ratio, NST.
#'   * `mst`: The modified stochasticity ratio, MST.
#'
#'   A group of one sample has no pairs, and `NA` ratios.
#'
#'   Attributes: `metric` (`'jaccard'`, `'ruzicka'`, `'sorensen'` or
#'   `'bray'`: the similarity used), `null_model`, `abundance_weighted`,
#'   `n_draws`, `n_bootstraps` and `p_adjust` (with `compare`); `pairs`, a
#'   data frame of the pairs of samples within groups (`item1`, `item2`,
#'   `group`, `similarity` (\eqn{C}), `null_similarity` (\eqn{\bar E}), and
#'   their `st` and `mst`); with `compare`, `bootstrap`, a summary of each
#'   group's bootstrap values of each ratio (`group`, `index`, `observed`,
#'   `mean`, `sd`, `min`, `q25`, `median`, `q75`, `max`), `comparisons`, a
#'   row per pair of groups and ratio (`index`, `group1`, `group2`,
#'   `difference`, `p_value`, `p_adjusted`), and `bootstrap_values`, a list
#'   of three matrices (`st`, `nst`, `mst`) with a column per group and a
#'   row per bootstrap value, the observed value first.
#'
#'   `as.data.frame()` gives the groups, and with `part = "pairs"`,
#'   `"bootstrap"` or `"comparisons"` the other tables.
#'
#' @details
#'
#' **Ratios.** For a pair of samples \eqn{i, j}, \eqn{C_{ij}} is their
#' similarity and \eqn{\bar E_{ij}} the mean of their null similarities
#' \eqn{E_{ij}^{(k)}} over the `n_draws` null tables. Deterministic
#' processes can make communities more similar than the null expectation,
#' or less; Ning et al.'s (2019) selection strength measures either
#' departure on its own side,
#' \deqn{\xi(x, y) = \frac{x - y}{x} \; (x > y), \quad
#'       \frac{y - x}{1 - x} \; (x < y), \quad 0 \; (x = y),}
#' and for a group of pairs:
#'
#' * \eqn{ST} is the mean over the pairs of \eqn{1 - \xi(C_{ij}, \bar E_{ij})}
#'   (Ning et al.'s Eqs. 1-10).
#' * \eqn{NST = 1 - \frac{\sum \xi(C_{ij}, \bar E_{ij}) - m}
#'   {\sum \xi(C^D_{ij}, \bar E_{ij}) - m}}, where \eqn{C^D_{ij}} is 1 when
#'   \eqn{C_{ij} \ge \bar E_{ij}} and 0 otherwise (complete determinism),
#'   and \eqn{m = \min_k \sum \xi(E_{ij}^{(k)}, \bar E_{ij})}, the selection
#'   strength of the null table that departs least (complete stochasticity;
#'   Eqs. 11-15). NST is 0 for completely deterministic assembly and 1 for
#'   completely stochastic; it can fall slightly outside 0 .. 1.
#' * \eqn{MST} is the mean over the pairs of \eqn{1 - \xi(C_{ij}, \bar E_{ij})
#'   / \xi(C^D_{ij}, \bar E_{ij})}: NST with \eqn{m = 0}, taking the observed
#'   similarity to equal its null mean under completely stochastic assembly
#'   (Liang et al. 2020). A pair with \eqn{C_{ij} = \bar E_{ij}} has ST and
#'   MST 1.
#'
#' NST depends on the groups (Ning et al. 2019): a group's \eqn{m} comes
#' from its own pairs, and assembly looks more stochastic over larger
#' spatial scales. Compare groups of similar size and extent.
#'
#' **Null tables.** The null communities of all the samples are drawn
#' together, from the whole table (NST's default `meta.group = NULL`), one
#' table per draw, and each sample's null community serves all its pairs.
#' The presences come from `null_model`; `'ff'` tables are drawn by
#' quasiswaps (Miklós & Podani 2004; as [nodf_test()]'s
#' `null_model = 'quasiswap'`), each independently from the observed table.
#' With `abundance_weighted = TRUE`, each null community has the sample's
#' number of individuals: one of each of its features, and the rest drawn at
#' random among them in proportion to the features' totals over the table
#' (Stegen et al. 2013; NST's `"region"` abundances). A `'pe'` community
#' with more features than the sample has individuals keeps one of each; two
#' empty `'pe'` communities count as identical.
#'
#' **Bootstrap** (`compare = TRUE`; NST's `nst.boot()`). A group's \eqn{q}
#' samples are drawn with replacement (again, until at least two differ),
#' and every pair of drawn positions that hold two different samples counts
#' once: a pair of samples drawn \eqn{a} and \eqn{b} times weighs \eqn{ab}.
#' The ratios are recomputed from those pairs' \eqn{C} and \eqn{\bar E}, and
#' \eqn{m} from the same null tables. As in NST, the observed value counts as
#' one of the \eqn{n_{\textrm{bootstraps}} + 1} values that the summaries and
#' comparisons use. Two groups are compared by all the pairs of their
#' values: with the observed difference \eqn{d}, the p-value is twice the
#' share of pairs whose difference is 0 or of the other sign (at most 1; 1
#' when \eqn{d = 0}). NST's `p.count` is this share (one-tailed; twice it
#' with `two.tail = TRUE`). p-values are adjusted with `p_adjust` over the
#' pairs of groups, for each ratio.
#'
#' **Speed.** A draw costs one null table and one pass over the pairs
#' within groups; draws run in parallel, each table from its own
#' random-number stream, and are made twice (once for \eqn{\bar E}, once for
#' \eqn{m}) when they don't fit in memory together. The bootstrap costs, for
#' each draw, a sum over the pairs of each resample. Results are identical
#' for any number of `cpus`, and `set.seed()` has no effect.
#'
#' **Differences from NST.** mieco draws with its own random numbers, so
#' values differ from `tNST()`'s by Monte Carlo error; given the same null
#' tables they agree exactly (with `cNST()`), and the bootstrap follows
#' `nst.boot()`'s resampling. Other differences:
#'
#' * NST's `"FF"` tables come from one chain of swaps, the \eqn{k}-th table
#'   after \eqn{k} rounds of swapping from the observed table, so that the
#'   first tables are close to it; mieco's are independent.
#' * NST offers more similarity metrics, null models, metacommunity
#'   settings, phylogenetic NST (`pNST()`), between-group ratios, and
#'   permutational ANOVA of the ratios (`nst.panova()`).
#' * `nst.boot()`'s Wilcoxon tests are left out: NST's documentation
#'   recommends `p.count`, the comparison above.
#'
#' @inheritSection mieco_split Splitting
#'
#' @references
#' `r mieco_refs('ning2019', 'zhou2014', 'liang2020', 'zhou2017', 'gotelli2000', 'stegen2013')`
#'
#' @section Plots:
#' `plot()` of a result draws [plot_bar()] by default: each group's NST (or
#' `index = 'mst'` or `'st'`), with a dashed line at 0.5; and with
#' `compare = TRUE`, [plot_box()]: each group's bootstrap values, with the
#' comparisons' adjusted p-values as brackets. See
#' [stochasticity_ratio_plots].
#'
#' @inheritSection documentation Input Types
#'
#' @family Community assembly
#' @seealso [assembly_processes()], [neutral_model()], [raup_crick_bray()],
#'   [stochasticity_ratio_plots]
#'
#' @seealso [mieco_seed], on seeds and random numbers.
#'
#' @export
#' @examples
#'     # Two groups of soils: one where a few features dominate every
#'     # sample (selection), one drawn at random from the pool.
#'     set.seed(1)
#'     pool  <- rexp(40)
#'     det   <- t(rmultinom(8, 300, pool * rep(c(20, 1), c(8, 32))))
#'     sto   <- t(rmultinom(8, 300, pool))
#'     soils <- rbind(det, sto)
#'     rownames(soils) <- paste0('S', 1:16)
#'     colnames(soils) <- paste0('F', 1:40)
#'     treatment <- rep(c('selected', 'random'), each = 8)
#'
#'     res <- stochasticity_ratio(soils, treatment, n_draws = 200, n_bootstraps = 199)
#'     res
#'     attr(res, 'comparisons')
#'     plot(res)
#'     plot_box(res)
#'
#'     # Presence and absence, Sorensen similarity, fixed margins.
#'     stochasticity_ratio(
#'       soils, treatment, metric = 'bray', null_model = 'ff',
#'       abundance_weighted = FALSE, n_draws = 200, compare = FALSE )
#'
stochasticity_ratio <- function (
    counts, groups = NULL, data = NULL, metric = 'jaccard', null_model = 'pf',
    abundance_weighted = TRUE, n_draws = 1000L, compare = TRUE,
    n_bootstraps = 999L, p_adjust = 'holm', margin = 1L, seed = 0L,
    split = NULL, split_adjust = c('all', 'level'),
    cpus = n_cpus() ) {
  native_fn('stochasticity_ratio')
}


#------------------------------------------------------------------------------
# Printing and tables.
#------------------------------------------------------------------------------

print_mieco_stochasticity_ratio <- function (x, n = NULL, width = NULL, digits = 3L, ...) {
  df <- x
  class(df) <- 'data.frame'
  sym  <- print_sym()
  head <- c(
    sprintf('A data.frame: %d %s %d', nrow(df), sym$times, length(df)),
    print_df_label(x),
    sr_method_line(x) )
  cat(
    print_table_lines(
      df, head, n = n, width = width, digits = digits,
      attrs = print_attrs(x, c('names', 'row.names', 'class', 'pairs', 'bootstrap',
                               'comparisons', 'bootstrap_values')) ),
    sep = '\n' )

  comp <- attr(x, 'comparisons', exact = TRUE)
  if (is.data.frame(comp) && nrow(comp)) {
    cat('\n')
    cat(
      print_table_lines(
        comp, sprintf('Comparisons (%d bootstrap resamples, p-values adjusted by %s)',
                      attr(x, 'n_bootstraps', exact = TRUE), attr(x, 'p_adjust', exact = TRUE)),
        n = n, width = width, digits = digits, attrs = character(0) ),
      sep = '\n' )
  }
  invisible(x)
}


# "Similarity: Ruzicka; null model PF; 1000 null tables".
sr_method_line <- function (x) {
  m  <- attr(x, 'metric', exact = TRUE)
  nm <- attr(x, 'null_model', exact = TRUE)
  nd <- attr(x, 'n_draws', exact = TRUE)
  if (!is.character(m) || !is.character(nm)) return (NULL)
  sim <- c(ruzicka = 'Ruzicka', jaccard = 'Jaccard', bray = '1 - Bray-Curtis', sorensen = 'Sorensen')[[m]]
  sprintf('Similarity: %s; null model %s; %s null tables', sim, toupper(nm), format(nd, big.mark = ','))
}


as_data_frame_mieco_stochasticity_ratio <- function (x, part = 'groups', ...) {
  if (part != 'groups') return (attr(x, part, exact = TRUE))
  df <- x
  attributes(df) <- attributes(df)[c('names', 'row.names')]
  class(df) <- 'data.frame'
  df
}

has_parts_mieco_stochasticity_ratio <- function (x, part) {
  part == 'groups' || is.data.frame(attr(x, part, exact = TRUE))
}


#' Plots of Stochasticity Ratios
#'
#' `plot()` of a [stochasticity_ratio()] result draws [plot_bar()]: each
#' group's ratio as a bar, with a dashed line at 0.5, the boundary between
#' more deterministic and more stochastic assembly. With bootstrap values
#' (`compare = TRUE`), [plot_box()] draws each group's bootstrap values as a
#' box, with brackets for the comparisons' adjusted p-values, as NST papers
#' show them.
#'
#' @section Arguments:
#' Given to `plot()` or to [plot_bar()] or [plot_box()], after `x`:
#'
#' * `type`: `'bar'` or `'box'`. Default: the first of the result's plots.
#' * `index`: The ratio to draw: `'nst'`, `'mst'` or `'st'`. Default:
#'   `'nst'`.
#' * `col`: The bars' colour (bar plot). Default: grey.
#' * `p_max`: In the box plot, brackets are drawn for the comparisons whose
#'   adjusted p-value is at most this. Default: `0.05`.
#' * `...`: Passed on to [graphics::barplot()], or graphical parameters of the boxes:
#'   `main`, `ylab`, `ylim`, and so on.
#'
#' @return `x`, invisibly.
#'
#' @seealso [stochasticity_ratio()], [mieco_plots]
#'
#' @name stochasticity_ratio_plots
#' @examples
#'     set.seed(1)
#'     counts <- matrix(rpois(12 * 30, 4), 12, 30)
#'     counts[1:6, 1:5] <- counts[1:6, 1:5] + 40
#'     res <- stochasticity_ratio(counts, rep(c('a', 'b'), each = 6),
#'                                n_draws = 100, n_bootstraps = 99)
#'     plot(res)
#'     plot_bar(res, index = 'mst')
#'     plot_box(res)
NULL


# Draws a stochasticity_ratio() result (?stochasticity_ratio_plots).
# (Of a split result without `groups`: a bar, or a box, per level,
# plot_split_merged().)
split_merge_mieco_stochasticity_ratio <- function (x, type) {
  fits <- attr(x, 'fits', exact = TRUE)
  if (!all(is.na(x$group))) return (NULL)
  # (Bars; the core has the boxes.)
  function (nms) split_with_rows(fits[[1L]], split_merge_rows(lapply(fits, function (f) as.data.frame(f)), nms))
}

plot_mieco_stochasticity_ratio <- function (
    x, type = c('bar', 'box'), index = c('nst', 'mst', 'st'), col = 'grey70',
    p_max = 0.05, ... ) {

  type  <- match.arg(type)
  index <- match.arg(index)
  args  <- list(...)
  if (!is.numeric(p_max) || length(p_max) != 1 || is.na(p_max) || p_max < 0 || p_max > 1)
    stop_input('`p_max` must be a number from 0 to 1.', arg = 'p_max')
  if (!all(c('group', 'st', 'nst', 'mst') %in% names(x)))
    stop_input('`x` must be a stochasticity_ratio() result.', arg = 'x')

  nm   <- c(nst = 'NST', mst = 'MST', st = 'ST')[[index]]
  full <- c(nst = 'Normalized stochasticity ratio', mst = 'Modified stochasticity ratio',
            st = 'Stochasticity ratio')[[index]]
  grp  <- if (all(is.na(x$group))) 'All samples' else as.character(x$group)
  main <- plot_title(x, 'Stochasticity Ratios')
  cap  <- paste0(sr_method_line(x), if (index != 'st') '; dashed line: 0.5')

  v <- x[[index]]
  b <- panel_bars(stats::setNames(v, grp))
  mp <- plot_do(
    graphics::barplot, c(list(b$values), args),
    c(list(col = col, border = NA, las = 1,
           ylim = c(0, max(1, v, na.rm = TRUE)),
           ylab = full, main = main, caption = cap,
           names.arg = names(b$values), axisnames = FALSE), if (!is.null(b$xlim)) list(xlim = b$xlim)),
    xcat = b$xcat )
  if (is.null(b$xcat) && plot_x_axis(args)) plot_axis(1, at = mp, labels = grp, tick = FALSE)
  if (index != 'st') graphics::abline(h = 0.5, lty = 2, col = PLOT_MUTED)
  invisible(x)
}
