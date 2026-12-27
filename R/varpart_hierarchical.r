# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit



#' Hierarchical Partitioning
#'
#' How much of the variation in a community each of several sets of
#' explanatory variables explains, shared fractions included: the
#' hierarchical partitioning of Chevan & Sutherland (1991), generalized to
#' redundancy analysis ([rda()]), distance-based redundancy analysis
#' ([dbrda()]) and canonical correspondence analysis ([cca()]) by Lai et al.
#' (2022), with the same results as `rdacca.hp::rdacca.hp()`. Each set's
#' **individual** importance is the fraction it explains on its own plus an
#' equal share of every fraction it shares with other sets, so that the
#' individual importances add up to the adjusted \eqn{R^2} of all the sets
#' together, and can be compared as percentages. An optional permutation
#' test of each individual importance is that of `rdacca.hp::permu.hp()`.
#'
#' @inheritParams varpart
#' @inherit pseudocount_section
#' @inheritSection documentation Input Types
#'
#' @param ...  Two or more sets of explanatory variables, each one of:
#'   * a one-sided formula over the columns of `data`, such as
#'     `~ ph + temp`;
#'   * a data frame, whose factor and character columns are coded as dummy
#'     variables, as `model.matrix()` codes them;
#'   * a numeric matrix, used as it is (such as spatial eigenvectors); or
#'   * a vector or factor (one variable).
#'
#'   Or **one** formula, data frame or matrix alone, with two or more terms
#'   or columns: each term or column is then a set of its own (each
#'   variable's importance, as `rdacca.hp(iv = )` with a data frame), named
#'   by it. A factor is one set (all its levels together).
#'
#'   As in [varpart()], the kinds may be mixed, rows are matched to the
#'   samples of `x` by name, and sets given as named arguments take those
#'   names (otherwise they are `X1`, `X2`, and so on). At most 20 sets: the
#'   method fits all \eqn{2^k - 1} unions of \eqn{k} sets, and warns above
#'   13.
#'
#' @param sets  The sets instead of `...`, for a program that names columns
#'        rather than writing formulas: a named list of sets, each a
#'        character vector of column names of `data` (an additive model of
#'        them) or a one-sided formula, such as `list(env = c("ph",
#'        "temp"), space = c("x", "y"))`. A list of one set is split into
#'        one set per column or term, as for one formula in `...`. Default:
#'        `NULL`, the sets of `...`.
#'
#' @param adjusted  Partition the adjusted \eqn{R^2} (`TRUE`, as
#'        `rdacca.hp(type = "adjR2")`), or \eqn{R^2} itself (`FALSE`, as
#'        `type = "R2"`), which is biased upwards and grows with the
#'        number of variables in a set. Default: `TRUE`.
#'
#' @param test_permutations  Test each set's individual importance with
#'        this many permutations (as `rdacca.hp::permu.hp()`); `0` for no
#'        test. When the sets were split from one formula, data frame or
#'        matrix (each a variable), every permutation shuffles each set's
#'        values on its own; when they were given as separate sets, it
#'        shuffles the samples' rows of all the sets together. In the second
#'        case it may be a matrix with one permutation of the samples per
#'        row (such as from `permute::shuffleSet()`). For RDA and db-RDA
#'        only, and for at most 13 sets. Default: `0`.
#'
#' @param permutations  With `chisquare = TRUE` and `adjusted = TRUE`: the
#'        number of permutations for each adjusted \eqn{R^2} of CCA (at
#'        least 1), or a matrix with one permutation of the samples per row,
#'        as in [varpart()]. Not the test's: see `test_permutations`.
#'        Default: `1000`.
#'
#' @param seed  The random seed for the permutations of `permutations` and
#'        of `test_permutations`. Default: `0`.
#'
#' @return A mieco result (see [mieco]) of kind `varpart_hierarchical`: a
#'   data frame with one row per set, and columns:
#'
#'   * `set`: The set's name.
#'   * `df`: The number of model columns of the set (its rank).
#'   * `unique`: The fraction that the set explains on its own, given all
#'     the others (`varpart()`'s unique fraction).
#'   * `average_share`: Its share of the fractions it has in common with
#'     other sets: each such fraction divided by the number of sets that
#'     share it, summed. May be negative.
#'   * `individual`: `unique + average_share`, the set's individual
#'     importance.
#'   * `individual_percent`: `individual` as a percentage of the sum of
#'     all sets' individual importances, which is the \eqn{R^2} (or
#'     adjusted \eqn{R^2}) of all the sets together.
#'   * `p_value`: With `test_permutations`, the permutation p-value of
#'     `individual`: the share of permutations, counting the data as one,
#'     whose individual importance is at least the observed one.
#'
#'   Attributes:
#'
#'   * `explained`: The \eqn{R^2}, or adjusted \eqn{R^2}, of all the sets
#'     together (rdacca.hp's `Total_explained_variation`).
#'   * `commonalities`: A data frame of every fraction of the commonality
#'     analysis (rdacca.hp's `Var.part`), the \eqn{2^k - 1} regions of the
#'     Venn diagram of the sets: `sets` (the sets that share it, such as
#'     `"env & space"`), `n_sets`, `fraction` and `percent` (of
#'     `explained`). The fractions of one set are the unique ones. For two
#'     to four sets they are [varpart()]'s fractions.
#'   * `unions`: A data frame of every union of sets: `sets` (joined by
#'     `+`), `df` (its rank), `r_squared` and `adj_r_squared`.
#'   * `adjusted`: Whether the adjusted \eqn{R^2} was partitioned.
#'   * `method`: `'rda'`, `'dbrda'`, or `'cca'`.
#'   * `norm`: The normalization, for RDA.
#'   * `total`: The total inertia, as in [varpart()].
#'   * `n`: The number of samples.
#'   * `set_labels`: The sets as given, named by their names.
#'   * `n_perm`: For CCA with `adjusted`, the number of permutations per
#'     adjusted \eqn{R^2}.
#'   * With `test_permutations`: `n_perm_test`, the number of permutations;
#'     `permuted`, `"each set"` or `"all sets together"`; and
#'     `individual_perm`, the individual importances of every permutation
#'     (one row per permutation, one column per set).
#'
#'   `as.data.frame()` gives the sets' table, and with `part =
#'   "commonalities"` or `"unions"` the others. `plot()` draws [plot_bar()]
#'   of the individual importances, and, for two to four sets,
#'   [plot_venn()] of the commonalities (see [varpart_hierarchical_plots]).
#'
#' @details
#'
#' **Method**
#'
#' For each of the \eqn{2^k - 1} non-empty unions \eqn{S} of the \eqn{k}
#' sets, the constrained ordination of `x` on the union's model columns
#' gives \eqn{R^2(S)} and its adjusted value, exactly as in [varpart()]
#' (Ezekiel's adjustment for RDA and db-RDA, permutations for CCA;
#' Peres-Neto et al. 2006), with \eqn{R^2(\emptyset) = 0}. Commonality
#' analysis (Seibold & McPhee 1979) turns them into the fraction
#' \eqn{C_W} shared by exactly the sets of \eqn{W}: with \eqn{A} all the
#' sets and \eqn{g(T) = R^2(A) - R^2(A \setminus T)}, the variation lost
#' when the sets of \eqn{T} are dropped,
#' \deqn{C_W = \sum_{T \subseteq W} (-1)^{|W| - |T|} g(T),}{C_W = sum over T in W of (-1)^(|W| - |T|) g(T),}
#' computed as a Möbius inversion over the lattice of subsets in
#' \eqn{O(k 2^k)} steps. Set \eqn{j}'s unique fraction is
#' \eqn{C_{\{j\}}}, and its individual importance (Lai et al. 2022)
#' \deqn{I_j = \sum_{W \ni j} C_W / |W|,}{I_j = sum over W containing j of C_W / |W|,}
#' which equals the average, over every order in which the sets can enter
#' a model, of the increase in \eqn{R^2} when set \eqn{j} enters (Chevan &
#' Sutherland 1991). The \eqn{I_j} add up to \eqn{R^2(A)}.
#'
#' The test (`rdacca.hp::permu.hp()`'s, found from its documentation and
#' outputs) recomputes every individual importance for each permutation of
#' the sets' rows, and gives \eqn{p = (b + 1) / (N + 1)} for \eqn{b} of
#' the \eqn{N} permutations whose importance is at least the observed one.
#' Sets split from one formula, data frame or matrix are each permuted
#' separately (so the variables lose their correlations with each other as
#' well as with `x`); sets given separately are permuted together (as
#' permuting the samples of `x` would).
#'
#'
#' **Speed**
#'
#' For RDA and db-RDA, one pass over the table's non-zeros (or the
#' distances) gives the cross products of all the sets' columns, and every
#' union's \eqn{R^2} follows from a small QR decomposition of its columns,
#' without another pass, as in [varpart()]. The test makes one such pass
#' per permutation; when the sets are permuted together, the unions' QR
#' decompositions are the same in every permutation and are made once, and
#' when each set is permuted on its own they are made again for each
#' permutation, which is the slower case. For CCA, each union is a [cca()]
#' with its permutations. Results are identical for any number of `cpus`.
#'
#'
#' **Differences from rdacca.hp**
#'
#' * One function: the sets' table, the commonalities (`var.part = TRUE`)
#'   and the test (`permu.hp()`) are all in the result.
#' * rdacca.hp rounds its values to four decimals, and its test compares
#'   the rounded values (strictly greater); mieco keeps full precision, and
#'   counts permutations whose importance is at least the observed one.
#' * Permutations come from mieco's own generator (`seed`), so p-values
#'   differ by chance alone, unless sets permuted together are given a
#'   permutation matrix.
#' * Normalizations are mieco's (`norm`); there is no `scale`, no `add` and
#'   no `sqrt.dist` for distances, and no `dbrdatype = "capscale"`.
#' * The CCA test is not offered (it nests the adjusted \eqn{R^2}'s
#'   permutations in the test's).
#'
#'
#' **Same names in other packages**
#'
#' `rdacca.hp::rdacca.hp()` and `hier.part::hier.part()` compute the same
#' partition under other names.
#'
#' @references
#' `r mieco_refs('chevan1991', 'lai2022', 'seibold1979', 'peresneto2006')`
#'
#' @seealso [varpart()], [rda()], [dbrda()], [cca()], [forward_select()]
#'
#' @seealso [mieco_seed], on seeds and random numbers.
#'
#' @export
#' @examples
#'     # 40 samples: two environmental variables, and coordinates.
#'     set.seed(1)
#'     meta <- data.frame(
#'       ph   = runif(40, 5, 8),
#'       temp = runif(40, 10, 20),
#'       x    = runif(40),
#'       y    = runif(40) )
#'     counts <- matrix(rpois(40 * 15, 4), 40, 15)
#'     counts[, 1:5] <- counts[, 1:5] + round(3 * meta$ph + 4 * meta$x)
#'
#'     # Each variable's importance in a tb-RDA of the Hellinger table.
#'     hp <- varpart_hierarchical(
#'       counts, ~ ph + temp + x + y, data = meta, norm = 'hellinger' )
#'     hp
#'     plot(hp)
#'
#'     # Two sets of variables, on Bray-Curtis distances, with a test.
#'     hp <- varpart_hierarchical(
#'       bray(counts), env = ~ ph + temp, space = ~ x + y, data = meta,
#'       test_permutations = 99 )
#'     hp
#'     plot_venn(hp)
#'
varpart_hierarchical <- function (
    x, ..., data = NULL, sets = NULL, norm = 'none', pseudocount = 'auto', margin = 1L,
    chisquare = FALSE, adjusted = TRUE, test_permutations = 0L, permutations = 1000L,
    seed = 0L, cpus = n_cpus() ) {
  native_fn('varpart_hierarchical')
}



print_mieco_varpart_hierarchical <- function (x, digits = 4L, ...) {

  method <- attr(x, 'method')
  n      <- attr(x, 'n')
  k      <- nrow(x)
  total  <- attr(x, 'total')
  what   <- if (isTRUE(attr(x, 'adjusted'))) 'adjusted R-squared' else 'R-squared'

  how <- switch(
    method,
    rda   = sprintf('RDA%s', if (!identical(attr(x, 'norm'), 'none')) sprintf(' (%s)', attr(x, 'norm')) else ''),
    dbrda = 'db-RDA',
    cca   = if (is.null(attr(x, 'n_perm'))) 'CCA'
            else sprintf('CCA (adjusted R-squared from %d permutations)', attr(x, 'n_perm')) )

  cat(sprintf('Hierarchical partitioning of the %s by %s: %d samples, %d sets\n', what, how, n, k))
  cat(sprintf(
    'Total inertia: %s%s\n', format(signif(total, 6)),
    if (method == 'rda') sprintf(' (sum of squares; variance %s)', format(signif(total / (n - 1), 6))) else '' ))
  fmt <- function (v) if (is.na(v)) 'NA' else formatC(v, format = 'f', digits = digits)
  cat(sprintf('Explained by all sets (%s): %s\n', what, fmt(attr(x, 'explained'))))
  if (!is.null(attr(x, 'n_perm_test')))
    cat(sprintf('Test: %d permutations of %s\n', attr(x, 'n_perm_test'), attr(x, 'permuted')))
  cat('\n')

  df <- as.data.frame(unclass(x)[names(x)], stringsAsFactors = FALSE)
  for (nm in c('unique', 'average_share', 'individual'))
    df[[nm]] <- round(df[[nm]], digits)
  df$individual_percent <- round(df$individual_percent, 2L)
  if ('p_value' %in% names(df)) df$p_value <- format.pval(df$p_value, digits = 3L)
  print(df, row.names = FALSE)

  invisible(x)
}



as_data_frame_mieco_varpart_hierarchical <- function (x, part = 'sets', ...) {
  part <- match.arg(part, c('sets', 'commonalities', 'unions'))
  if (part == 'sets') {
    out <- unclass(x)[names(x)]
    return (as.data.frame(out, stringsAsFactors = FALSE))
  }
  attr(x, part, exact = TRUE)
}



#' Plots of a Hierarchical Partitioning
#'
#' `plot()` of a [varpart_hierarchical()] result draws [plot_bar()]: a
#' horizontal bar of each set's individual importance, with its unique
#' fraction as a narrower, darker bar inside it, largest at the top, as
#' rdacca.hp's figures show them. For two to four sets, [plot_venn()]
#' draws the commonalities as a Venn diagram, as [varpart()]'s.
#'
#' @section Arguments:
#' Given to `plot()` or to the `plot_*()` function, after `x`:
#'
#' * `percent`: for [plot_bar()], show the individual importances as
#'   percentages of the variation that all the sets explain
#'   (`individual_percent`), as `rdacca.hp`'s `plot.perc = TRUE`.
#'   Default: `FALSE`.
#' * `digits`: for [plot_venn()], the number of decimal places of the
#'   fractions. Default `2`.
#' * `col`: the colour of the bars, or the sets' colours in the Venn
#'   diagram (one per set; by default the Okabe-Ito palette, see
#'   [mieco_plots]).
#' * `layout`: for [plot_venn()]: `"fixed"` (the default) draws the same diagram whatever
#'   the values, with every region about the same size; `"proportional"`
#'   sizes the regions to their fractions, as nearly as `shape` allows
#'   (an area-proportional Euler diagram: see *Areas in
#'   proportion* in [shared_features_plots]).
#' * `shape`: for `layout = "proportional"`: `"circle"` (the default) or
#'   `"ellipse"`, which fits more closely, and often exactly for three sets,
#'   but whose sizes are harder to judge by eye.
#' * `loss`: for `layout = "proportional"`: what the fit makes as small as
#'   it can, between the regions' areas and their values.
#'   `"sum_squared"` (the default): the sum of the squared differences, which
#'   the largest regions decide. `"sum_absolute"`: of the absolute
#'   differences. `"sum_squared_region_error"` and
#'   `"sum_absolute_region_error"`: the same, of shares of the total.
#'   `"stress"`: the sum of squares left by the best scaling of the values.
#'   `"log_sum_absolute"`: the absolute differences of the logarithms (of 1
#'   more), which counts small regions for more.
#' * `...`: Passed on to [graphics::plot.default()], such as `main`, `sub`
#'   or `cex`; and `caption`, which replaces the caption.
#'
#' @details
#' The bars' labels give each set's p-value when the result has a test.
#' A negative average share (sets that explain more together than apart)
#' makes a set's individual importance smaller than its unique fraction,
#' so its inner bar is the longer.
#'
#' With `layout = "proportional"`, the area of each region is in proportion to
#' its fraction (its commonality). A negative fraction can't have an area: it is taken as 0,
#' and named in the caption with its value. So is a set that has no fraction
#' above 0, which has no shape. The residuals are not drawn: their
#' value is in the corner, as in the fixed layout.
#'
#' @return `x`, invisibly; or, with `layout = "proportional"`, the data frame of
#'   the regions that [shared_features_plots] describes, whose `size` is the
#'   fraction.
#'
#' @seealso [varpart_hierarchical()], [varpart_plots], [mieco_plots]
#'
#' @name varpart_hierarchical_plots
#' @examples
#'     hp <- varpart_hierarchical(
#'       iris[, 1:2], ~ Species + Petal.Length + Petal.Width,
#'       data = iris, norm = 'hellinger' )
#'     plot(hp)
#'     plot_bar(hp, percent = TRUE)
#'     plot_venn(hp, digits = 3)
#'     plot_venn(hp, layout = 'proportional')
NULL


# Draws a varpart_hierarchical() result: plot_bar() or plot_venn()
# (?varpart_hierarchical_plots).
plot_mieco_varpart_hierarchical <- function (
    x, type = c('bar', 'venn'), percent = FALSE, digits = 2L, col = NULL,
    layout = c('fixed', 'proportional'), shape = c('circle', 'ellipse'), loss = c(
      'sum_squared', 'sum_absolute', 'sum_squared_region_error',
      'sum_absolute_region_error', 'stress', 'log_sum_absolute' ), ... ) {

  type <- match.arg(type)
  adj  <- isTRUE(attr(x, 'adjusted', exact = TRUE))
  what <- if (adj) 'Adjusted R-squared' else 'R-squared'
  lc   <- if (adj) 'adjusted R-squared' else 'R-squared'
  nms  <- x$set
  k    <- length(nms)

  if (type == 'venn') {
    comm <- attr(x, 'commonalities', exact = TRUE)
    if (k > 4)
      stop_input('plot_venn() draws two to four sets; `x` has ', k, '. Use plot_bar().', arg = 'x')
    regions <- varpart_regions(k)
    key     <- function (s) paste(nms[s], collapse = ' & ')
    vals    <- comm$fraction[match(vapply(regions, key, ''), comm$sets)]
    fit <- plot_venn_fractions(
      vals, 1 - attr(x, 'explained', exact = TRUE), nms, varpart_how(x),
      sprintf('%s of each fraction (commonality), %d samples', what, as.integer(attr(x, 'n', exact = TRUE))),
      digits, col, layout, shape, loss, ... )
    return (invisible(if (is.null(fit)) x else fit))
  }

  if (!isTRUE(percent) && !isFALSE(percent))
    stop_input('`percent` must be TRUE or FALSE.', arg = 'percent')

  args  <- list(...)
  scale <- if (percent) 100 / attr(x, 'explained', exact = TRUE) else 1
  ind   <- x$individual * scale
  uni   <- x$unique * scale
  rows  <- rev(order(-ind, seq_along(ind)))    # largest at the top
  y     <- seq_len(k)
  v     <- ind[rows]
  u     <- uni[rows]
  labs  <- nms[rows]
  if ('p_value' %in% names(x))
    labs <- sprintf('%s (p = %s)', labs, vapply(x$p_value[rows], plot_p, ''))

  lo <- min(0, v, u, na.rm = TRUE)
  hi <- max(0, v, u, na.rm = TRUE)
  if (!(hi > lo)) hi <- lo + 1

  col <- if (is.null(col)) PLOT_MUTED else col[[1L]]
  plot_do(
    graphics::plot.default, c(list(0, 0), args),
    list(
      type = 'n', xlim = c(lo, hi), ylim = c(0.5, k + 0.5),
      main = sprintf('Hierarchical partitioning by %s', varpart_how(x)),
      sub  = sprintf('%s of all sets: %s', what, plot_num(attr(x, 'explained', exact = TRUE))),
      xlab = if (percent) sprintf('Individual importance (%% of the %s explained)', lc)
             else sprintf('Individual importance (%s)', lc),
      ylab = '',
      caption = sprintf(
        'Inner bars: unique fractions; %d samples%s', as.integer(attr(x, 'n', exact = TRUE)),
        if (!is.null(attr(x, 'n_perm_test'))) sprintf('; p-values from %d permutations', attr(x, 'n_perm_test')) else '' )),
    ycat = list(at = y, labels = labs, cex = 0.8, tick = FALSE) )
  graphics::rect(0, y - 0.35, v, y + 0.35, col = grDevices::adjustcolor(col, alpha.f = 0.45), border = NA)
  graphics::rect(0, y - 0.15, u, y + 0.15, col = col, border = NA)
  graphics::abline(v = 0, col = PLOT_MUTED)

  invisible(x)
}
