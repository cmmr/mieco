# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# The p-values follow scipy.stats.pearsonr(), spearmanr() and
# kendalltau(method = 'asymptotic') (SciPy 1.18, BSD-3; see
# src/core/cross_assoc.c and inst/COPYRIGHTS).


# Display names of cross_assoc()'s methods, keyed by its `method` attribute.
CROSS_ASSOCS <- c(
  spearman = 'Spearman Correlation',
  pearson  = 'Pearson Correlation',
  kendall  = "Kendall's tau-b" )



#' Associations Between Two Tables
#'
#' Correlates every feature of one table (taxa) with every variable of
#' another measured on the same samples (environmental factors, metabolites,
#' clinical variables): the correlation, its p-value and a p-value adjusted
#' for testing every pair. `plot()` draws the familiar heatmap with stars on
#' the significant cells.
#'
#' @inheritParams documentation
#'
#' @param x  A count table (samples \eqn{\times} features), or any of the
#'        objects listed under **Input Types**, or any numeric table
#'        (metabolites, host gene expression) with `norm = 'none'`.
#'
#' @param y  The second table, with **samples in rows**: a numeric matrix,
#'        a data frame of numeric or logical columns, a numeric vector (one
#'        variable), or a count table of any type listed under **Input
#'        Types**, such as another rbiom or phyloseq object of the same
#'        samples. Or, with `data`, the names of columns of `data`. Logical columns become 0/1; factor and character columns
#'        are an error. May contain `NA`s (see **Missing values**). Samples
#'        are matched to `x`'s by name when both have names, otherwise taken
#'        in the same order.
#'
#' @param data  A data frame of sample metadata, with one row per sample,
#'        for `y`, `given` and `strata` given as column names (or `given` as
#'        a formula). Rows are matched to `x`'s samples by name when it has
#'        row names, otherwise taken in the same order. Default: `NULL`.
#'        Samples with a missing value (`NA`) in a variable the call uses are
#'        left out, with a warning: see [mieco_missing].
#'
#' @param method  The correlation coefficient: `'spearman'` (the default),
#'        `'pearson'`, or `'kendall'` (tau-b).
#'
#' @param norm  How `x` is transformed first: any of [normalize()]'s norms
#'        (`'percent'`, `'clr'`, `'log'`, `'rclr'`, `'hellinger'`, `'tmm'`,
#'        ..., `'none'`). Default: `'percent'` (relative abundances).
#'
#' @param y_norm  How `y` is transformed first, as `norm`. Default: `'none'`.
#'        Any other choice needs `y` to be a table of non-negative values
#'        without `NA`s, such as a second count table.
#'
#' @param pseudocount  For `norm` or `y_norm` `'clr'` or `'log'`: the value
#'        added to every count first. `"auto"` (the default) adds nothing when `counts` has no zeros, else
#'        half the smallest value above zero, to two significant digits (0.5
#'        for counts), and says so (see [mieco_conditions]); `NULL` is the
#'        same. See **Pseudocount**.
#'
#' @param given  Covariates to partial out, for partial correlations: a
#'        one-sided formula over the columns of `data` (such as `~ age +
#'        sex`), the names of columns of `data`, or a data frame or matrix
#'        with one row per sample. Not available for Kendall. Samples with
#'        `NA` in `given` are left out of everything, with a warning.
#'        Default: `NULL`.
#'
#' @param permutations  `0` (the default) for p-values from the
#'        coefficient's distribution (see **P-values**); a number of
#'        permutations for permutation p-values; or a matrix with one
#'        permutation of `1:n` per row (`n` the samples), to use instead of
#'        random ones.
#'
#' @param seed  An integer seed for the random permutations. Default: `0`.
#'
#' @param alpha  The significance level of the adjusted p-values: `reject`
#'        is `p_adjusted <= alpha`. Default: `0.05`.
#'
#' @param p_adjust  How to adjust the p-values for testing every pair: any
#'        method of [stats::p.adjust()], over all the pairs at once. Default:
#'        `'BH'` (Benjamini-Hochberg false discovery rate).
#'
#' @param min_samples  Pairs with fewer samples (after leaving out `NA`s)
#'        get `NA`. At least 3 (the default), more with `given`.
#'
#' @return A data frame, a mieco result of kind `cross_assoc` (see
#'   [mieco]), with one row per pair, in `x`-major order (all of `y` for the first
#'   feature of `x`, then the next), and columns:
#'
#'   * `x`, `y`: the feature and the variable (their input positions, as
#'     text, when unnamed);
#'   * `association`: the correlation;
#'   * `statistic`: Student's t (Pearson, Spearman) or the normal z (Kendall)
#'     behind the p-value;
#'   * `p_value`, `p_adjusted` and `reject` (`p_adjusted <= alpha`);
#'   * `n`: the samples used, when this differs between pairs (with `NA`s in
#'     `y`).
#'
#'   Attributes: `method` (`"spearman"`, `"pearson"` or `"kendall"`),
#'   `alpha`, `p_adjust`, `n_samples`, `given` (the covariates' names, with
#'   `given`), `n_perm` (with permutations), and `x_features`, `y_features`
#'   (each table's names in input order).
#'
#'   `as.matrix(res)` gives the \eqn{p \times q} matrix of correlations
#'   (features of `x` in rows), and `as.matrix(res, 'p_adjusted')` that of
#'   any other column. `plot(res)` draws it as a heatmap
#'   ([plot_heatmap()]): see [cross_assoc_plots].
#'
#' @details
#' Pearson's \eqn{r} correlates the (transformed) values; Spearman's
#' \eqn{\rho} is Pearson's \eqn{r} of their ranks (ties given their average
#' rank); Kendall's \eqn{\tau_b} counts concordant and discordant pairs of
#' samples, corrected for ties. All three are the values of
#' [stats::cor()].
#'
#' **Which transformation.** Spearman and Kendall depend only on the order
#' of each feature's values across samples, so transformations of one
#' feature at a time (logs, ranks) don't change them. Transformations of one
#' sample at a time do: relative abundances (`norm = 'percent'`, the
#' default, and what most papers correlate) rank the samples differently
#' from raw counts. Relative abundances are compositional, so a taxon can
#' appear to correlate with a variable only because other taxa do (closure;
#' see [vlr()]); `norm = 'clr'` (with `pseudocount`) is the safer choice,
#' with any method. With many zeros, Spearman's \eqn{\rho} on relative
#' abundances is dominated by presence and absence: every zero gets the same
#' rank.
#'
#' **Partial correlations** (`given`): both tables' values (their ranks,
#' for Spearman, and the covariates' ranks too) are residualised on the
#' covariates (with an intercept) by least squares, and the result is
#' Pearson's \eqn{r} of the residuals, with \eqn{n - 2 - k} degrees of
#' freedom for \eqn{k} covariates. This is `ppcor::pcor.test()`'s
#' definition.
#'
#' **Speed.** The correlations are computed in C, in parallel over the
#' features of `x`, without forming the joint \eqn{(p + q) \times (p + q)}
#' matrix that [stats::cor()] of the two tables bound together computes.
#' Sparse tables stay sparse: the sums run over each feature's non-zero
#' samples only.
#'
#' @section P-values:
#'   With `permutations = 0`, Pearson's and Spearman's p-values are
#'   two-sided, from Student's \eqn{t = r \sqrt{(n - 2 - k) / (1 - r^2)}}
#'   with \eqn{n - 2 - k} degrees of freedom (\eqn{k = 0} without `given`),
#'   as `scipy.stats.pearsonr()` and `spearmanr()`, `Hmisc::rcorr()` and
#'   `psych::corr.test()` compute them. \eqn{|r| = 1} gives \eqn{p = 0}.
#'   Kendall's is the normal approximation with the tie-corrected variance
#'   (Kendall 1970), as `scipy.stats.kendalltau(method = 'asymptotic')`.
#'
#'   With `permutations`, the rows of `y` are permuted, the same permutation
#'   for every pair (which keeps the correlations within each table), and
#'   \eqn{p = (1 + \#\{|r_b| \ge |r|\}) / (B + 1)} for \eqn{B}
#'   permutations. With `given`, the residuals of `y` are permuted (ter
#'   Braak 1992). With `NA`s in `y`, the variables with the same samples
#'   missing share their permutations, of their own samples; a
#'   `permutations` matrix then can't be used.
#'
#'   The p-values are then adjusted over **all** \eqn{p \times q} pairs at
#'   once (Benjamini & Hochberg 1995 by default). None of these p-values
#'   allows for the correlations between taxa, or between variables, which
#'   make the pairs' tests far from independent.
#'
#' @section Missing values:
#'   `x` can't contain `NA`s. Each pair uses the samples where its `y`
#'   variable is not `NA` (pairwise complete observations, as
#'   `Hmisc::rcorr()` and `cor(use = 'pairwise.complete.obs')`), and the
#'   ranks are taken over those samples. Pairs with fewer than
#'   `min_samples` samples, and pairs with a feature or variable that is
#'   constant over their samples, get `NA` (the latter with a warning, as
#'   [stats::cor()]).
#'
#' @section Differences from cor.test(), Hmisc, psych and microeco:
#'   * [stats::cor.test()] gives Spearman's p-value from the exact
#'     distribution of \eqn{\rho} (AS 89) for fewer than 1290 samples without
#'     ties, and Kendall's from its exact distribution for fewer than 50
#'     samples without ties; `cor.test(exact = FALSE)` gives the
#'     approximations used here (the same values, ties included).
#'   * `Hmisc::rcorr()` correlates the two tables bound together, the whole
#'     \eqn{(p + q) \times (p + q)} matrix, with the same p-values; it
#'     computes them as one minus a probability, so those below about
#'     \eqn{10^{-8}} are accurate only to about \eqn{10^{-16}} absolutely.
#'     It doesn't adjust them.
#'   * `psych::corr.test(x, y, adjust = 'BH')` gives the same values and
#'     p-values, adjusted over the \eqn{p \times q} pairs, as here.
#'   * microeco's `trans_env$cal_cor(method = 'spearman')` uses
#'     [stats::cor.test()], so its p-values are exact (above) for pairs
#'     without ties; by default (`p_adjust_type = 'All'`) it adjusts over
#'     all pairs too, and it can instead adjust within each taxon or each
#'     variable.
#'   * `ppcor::pcor.test()` gives the same partial correlations and
#'     p-values, one pair at a time (ranking the covariates too, for
#'     Spearman).
#'
#' @inheritSection pseudocount_section Pseudocount
#' @inheritSection documentation Input Types
#'
#' @references
#' `r mieco_refs('benjamini1995', 'kendall1970', 'knight1966', 'spearman1904', 'braak1992')`
#'
#' @seealso [mieco_seed], on seeds and random numbers;
#'   [cross_assoc_plots]; [feature_assoc()], [rho_p()] and
#'   [sparcc()] for associations between the features of one table;
#'   [envfit()] to fit variables onto an ordination.
#'
#' @export
#' @examples
#'     # Taxa against three simulated environmental variables
#'     set.seed(1)
#'     counts <- matrix(rpois(30 * 8, 20), 30, 8,
#'       dimnames = list(paste0('S', 1:30), paste0('Taxon', 1:8)))
#'     env <- data.frame(
#'       pH   = counts[, 1] / 10 + rnorm(30),
#'       temp = rnorm(30, 15),
#'       salt = c(rnorm(28), NA, NA),
#'       row.names = rownames(counts) )
#'
#'     res <- cross_assoc(counts, env)
#'     res
#'
#'     # The p x q matrix of correlations
#'     round(as.matrix(res), 2)
#'
#'     plot(res)
#'
cross_assoc <- function (
    x, y, data = NULL, method = 'spearman', margin = 1L,
    norm = 'percent', y_norm = 'none', pseudocount = 'auto',
    given = NULL, permutations = 0L, strata = NULL,
    alpha = 0.05, p_adjust = 'BH', min_samples = 3L,
    seed = 0L, cpus = n_cpus() ) {
  native_fn('cross_assoc')
}



#------------------------------------------------------------------------------
# Methods.
#------------------------------------------------------------------------------

# Header of print(): e.g. "Spearman Correlation: 120 x 12 features, 37 pairs
# with BH-adjusted p <= 0.05".
cross_assoc_label <- function (x) {
  m <- attr(x, 'method', exact = TRUE)
  if (is.null(m)) return (NULL)   # rows subset with `[` drop attributes
  a  <- attr(x, 'alpha', exact = TRUE)
  pa <- attr(x, 'p_adjust', exact = TRUE)
  sprintf(
    '%s: %d x %d features, %d pair%s with %s-adjusted p <= %s',
    cross_assoc_name(x),
    length(attr(x, 'x_features', exact = TRUE)),
    length(attr(x, 'y_features', exact = TRUE)),
    sum(x$reject, na.rm = TRUE), if (sum(x$reject, na.rm = TRUE) == 1) '' else 's',
    pa, format(a) )
}


# The display name of a result's method.
cross_assoc_name <- function (x) {
  m  <- attr(x, 'method', exact = TRUE)
  nm <- if (is.null(m) || !m %in% names(CROSS_ASSOCS)) 'Correlation' else CROSS_ASSOCS[[m]]
  if (!is.null(attr(x, 'given', exact = TRUE))) nm <- paste('Partial', nm)
  nm
}



ca_or <- function (a, b) if (is.null(a)) b else a


# as.matrix() of a cross_assoc() result: one of its columns as a matrix,
# features of `x` in rows and variables of `y` in columns.
as_matrix_mieco_cross_assoc <- function (x, what = 'association', ...) {

  if (!is.character(what) || length(what) != 1 || !what %in% names(x))
    stop_input('`what` must be the name of a column of `x`, such as "association" ',
         'or "p_adjusted".', arg = 'what')

  xf <- attr(x, 'x_features', exact = TRUE)
  yf <- attr(x, 'y_features', exact = TRUE)
  if (is.null(xf)) xf <- unique(x$x)
  if (is.null(yf)) yf <- unique(x$y)

  v <- x[[what]]
  m <- matrix(if (is.logical(v)) NA else NA_real_, length(xf), length(yf),
              dimnames = list(xf, yf))
  m[cbind(match(x$x, xf), match(x$y, yf))] <- v
  m
}



#' Plots of Associations Between Two Tables
#'
#' `plot()` of a [cross_assoc()] result draws [plot_heatmap()]: one row per
#' feature of `x`, one column per variable of `y`, coloured by the
#' correlation, with stars on the cells whose adjusted p-values are small.
#'
#' @section Arguments:
#' Given to `plot()` or to [plot_heatmap()], after `x`:
#'
#' * `n_x`, `n_y`: the most features of `x` (rows) and variables of `y`
#'   (columns) to show: those with the smallest adjusted p-value (ties
#'   broken by the largest \eqn{|r|}). Default: `30` each.
#' * `clust`: `'average'` (the default) orders the rows and the columns by
#'   average-linkage clustering ([stats::hclust()]) on \eqn{1 - r} between
#'   their profiles of correlations in the shown block. The values are those
#'   of [beta_div()]'s `clust`: another linkage method of
#'   [stats::hclust()], by its full name; `'pcoa'`, along the first axis of
#'   [pcoa()]; or `'none'`, `FALSE` or `NULL` to keep the input order.
#' * `stars`: thresholds of the adjusted p-values for `*`, `**`, `***`
#'   (any number of them, largest first). Default: `c(0.05, 0.01, 0.001)`.
#'   `NULL` marks the cells with `reject` by a dot instead.
#' * `col`: the scale from -1 to 1: a gradient's name ([list_gradients()], such as `"roma"`; `"-roma"` reverses it) or colours.
#'   Default: the diverging `"bluered"`, `hcl.colors(65, "Blue-Red 3")`.
#' * `key`: whether to draw the colour key. Default: `TRUE`.
#' * `...`: passed on to [graphics::image()], such as `main`, `xlab` and
#'   `ylab`.
#'
#' @return `x`, invisibly.
#'
#' @seealso [cross_assoc()], [mieco_plots]
#'
#' @name cross_assoc_plots
#' @examples
#'     set.seed(1)
#'     counts <- matrix(rpois(30 * 8, 20), 30, 8,
#'       dimnames = list(NULL, paste0('Taxon', 1:8)))
#'     env <- data.frame(pH = counts[, 1] / 10 + rnorm(30), temp = rnorm(30))
#'     plot(cross_assoc(counts, env))
#'
NULL


# The order of the rows of the correlations `m`, by `clust` (dist_clust_order())
# on 1 - the correlation between their profiles (1 where that is undefined).
# Fewer than 3 keep their order.
ca_clust_order <- function (m, clust) {
  if (nrow(m) < 3) return (seq_len(nrow(m)))
  d <- 1 - core_cor_pairwise(t(m))
  d[!is.finite(d)] <- 1
  ah_order(stats::as.dist(d), clust, 1L)$order
}


# Draws a cross_assoc() result (see ?cross_assoc_plots).
plot_mieco_cross_assoc <- function (
    x, n_x = 30, n_y = 30, clust = 'average',
    stars = c(0.05, 0.01, 0.001), col = NULL, key = TRUE, ... ) {

  args <- list(...)
  if (!isTRUE(key) && !isFALSE(key))
    stop_input('`key` must be TRUE or FALSE.', arg = 'key')
  for (a in c('n_x', 'n_y')) {
    v <- get(a)
    if (!is.numeric(v) || length(v) != 1 || is.na(v) || v < 1)
      stop_input('`', a, '` must be a number of at least 1.', arg = a)
  }
  validate_clust()
  if (is.null(clust)) clust <- 'none'
  if (!is.null(stars) && (!is.numeric(stars) || anyNA(stars) || any(stars <= 0 | stars > 1)))
    stop_input('`stars` must be NULL or p-value thresholds between 0 and 1.', arg = 'stars')

  r  <- as.matrix(x, 'association')
  pa <- as.matrix(x, 'p_adjusted')
  rj <- as.matrix(x, 'reject')
  P  <- nrow(r); Q <- ncol(r)
  if (P == 0 || Q == 0) stop_input('`x` has no pairs to plot.', arg = 'x')


  #--------------------------------------------------
  # The rows and columns shown.
  #--------------------------------------------------
  pick <- function (pmin, rmax, k) {
    o <- order(pmin, -rmax, na.last = TRUE)
    sort.int(o[seq_len(min(k, length(o)))])
  }
  na_inf <- function (v) ifelse(is.na(v), Inf, v)
  rmax_of <- function (m, dim) apply(abs(m), dim, function (v) if (all(is.na(v))) -Inf else max(v, na.rm = TRUE))
  pmin_of <- function (m, dim) apply(m, dim, function (v) if (all(is.na(v))) Inf else min(v, na.rm = TRUE))
  rows <- pick(pmin_of(pa, 1L), rmax_of(r, 1L), n_x)
  cols <- pick(pmin_of(pa[rows, , drop = FALSE], 2L), rmax_of(r[rows, , drop = FALSE], 2L), n_y)
  r  <- r[rows, cols, drop = FALSE]
  pa <- pa[rows, cols, drop = FALSE]
  rj <- rj[rows, cols, drop = FALSE]

  if (clust != 'none') {
    ro <- ca_clust_order(r, clust)
    co <- ca_clust_order(t(r), clust)
    r  <- r[ro, co, drop = FALSE]
    pa <- pa[ro, co, drop = FALSE]
    rj <- rj[ro, co, drop = FALSE]
  }
  p <- nrow(r); q <- ncol(r)


  #--------------------------------------------------
  # Colours and margins.
  #--------------------------------------------------
  pal <- scale_colors(col, 65L, 'diverging')
  brk <- seq(-1, 1, length.out = length(pal) + 1L)

  opar <- graphics::par('mai', 'mar')
  on.exit(graphics::par(opar))
  mai <- graphics::par('mai')
  mai[2L] <- max(mai[2L], max(graphics::strwidth(rownames(r), 'inch', cex = 0.7), 0, na.rm = TRUE) + 0.25)
  mai[1L] <- max(mai[1L], max(graphics::strwidth(colnames(r), 'inch', cex = 0.7), 0, na.rm = TRUE) + 0.6)
  # The key sits 4% to 8% of the plot's width right of it, its labels
  # after (as composition_barplot()'s): room for all of that.
  if (key) mai[4L] <- max(mai[4L], (0.1 * (graphics::par('fin')[[1L]] - mai[2L]) + 0.55) / 1.1)

  cap <- c(
    if (P > p) sprintf('%d of %d features shown', p, P),
    if (Q > q) sprintf('%d of %d variables shown', q, Q),
    if (!is.null(stars))
      sprintf('stars: %s-adjusted p < %s', ca_or(attr(x, 'p_adjust', exact = TRUE), 'adjusted'),
              paste(vapply(sort(stars, decreasing = TRUE), format, ''), collapse = ', '))
    else
      sprintf('dots: %s-adjusted p <= %s', ca_or(attr(x, 'p_adjust', exact = TRUE), 'adjusted'),
              format(ca_or(attr(x, 'alpha', exact = TRUE), 0.05))) )

  # The caption, under the column labels (they take the room plot_do()
  # would give it).
  cap  <- plot_caption_text(
    plot_arg(args, 'caption', plot_capitalise(paste(cap, collapse = '; '))), plot_title_w(mai[2L]), args )
  args <- plot_drop(args, 'caption')
  cap_y <- mai[1L] - 0.25
  mai[1L] <- mai[1L] + cap$height
  # In a small figure, the margins shrink so that some plot remains.
  graphics::par(mai = plot_squash_mai(mai))

  # image() draws its first row at the bottom: rows reversed, to put the
  # first feature at the top.
  z <- t(r[rev(seq_len(p)), , drop = FALSE])
  z[!is.na(z) & z > 1] <- 1
  z[!is.na(z) & z < -1] <- -1

  plot_do(
    graphics::image, c(list(seq_len(q), seq_len(p), z), args),
    list(
      col = pal, breaks = brk, axes = FALSE, xlab = '', ylab = '',
      main = cross_assoc_name(x) ))

  plot_axis(2, at = p - seq_len(p) + 1, labels = rownames(r), las = 1, tick = FALSE, cex.axis = 0.7)
  plot_axis(1, at = seq_len(q), labels = colnames(r), las = 2, tick = FALSE, cex.axis = 0.7)
  graphics::box()
  plot_draw_caption(cap$caption, cap$tc, plot_region()[[3L]] - cap_y)


  #--------------------------------------------------
  # Marks.
  #--------------------------------------------------
  yy <- p - row(r) + 1
  xx <- col(r)
  if (!is.null(stars)) {
    s   <- sort(stars, decreasing = TRUE)
    lev <- matrix(0L, p, q)
    for (k in seq_along(s)) lev <- lev + (!is.na(pa) & pa < s[[k]])
    lab <- strrep('*', lev)
    on  <- lev > 0
    if (any(on))
      graphics::text(xx[on], yy[on], lab[on], cex = 0.8, xpd = NA)
  }
  else {
    on <- !is.na(rj) & rj
    if (any(on)) graphics::points(xx[on], yy[on], pch = 20, cex = 0.8)
  }

  if (key) dist_plot_key(pal, brk, 'r')

  invisible(x)
}
