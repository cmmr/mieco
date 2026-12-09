# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit



#' Strongly Associated Pairs of Features
#'
#' Lists the pairs of features whose correlation is at least `threshold` in
#' absolute value, and optionally significant, from a [sparcc()] or
#' [rho_p()] result, or the edges of a [spiec_easi_mb()] or
#' [spiec_easi_glasso()] network: one row per pair, strongest first.
#'
#' @param x  Correlations between features: a result of [sparcc()],
#'        [rho_p()], [spiec_easi_mb()] or [spiec_easi_glasso()], or a
#'        symmetric matrix of correlations with 1 on the diagonal (such as
#'        from [stats::cor()]).
#'
#' @param threshold  Keep the pairs whose correlation is at least this in
#'        absolute value (\eqn{|r| \ge} `threshold`), both positive and
#'        negative ones. `"auto"` (the default) is the result's own cutoff
#'        when its method chooses one, as for [assoc_network()]: the
#'        non-zero entries of a selected network ([spiec_easi_mb()],
#'        [spiec_easi_glasso()]); otherwise `0.3`, the SparCC paper's
#'        cutoff for a network. A message says which (see
#'        [mieco_conditions]); `NULL` is the same. `0` keeps every pair.
#'
#' @param alpha  Also keep only the pairs whose adjusted p-value is at most
#'        this. `NULL` (the default) for no p-value filter. Needs p-values:
#'        an [assoc_spearman()] or [assoc_pearson()] result, or a [sparcc()]
#'        result made with `permutations`.
#'
#' @param p_adjust  How to adjust the p-values for testing every pair: one
#'        of [stats::p.adjust.methods]. Default `'BH'` (Benjamini &
#'        Hochberg's false discovery rate). The adjustment is over all the
#'        pairs of `x`, not just those kept. Used only when `x` has
#'        p-values.
#'
#' @return A data frame, a mieco result of kind `assoc_pairs` (see
#'   [mieco]; it has no plot), one row per pair kept, ordered from the largest \eqn{|r|} to the
#'   smallest, with columns:
#'
#'   * `from`, `to`: the two features' names (their positions, as text,
#'     when the features have no names), `from` being the one that comes
#'     first in the input table.
#'   * `association`: their correlation, with its sign.
#'   * `p_value`, `p_adjusted`: when `x` has p-values, the pair's p-value
#'     and its adjustment by `p_adjust` over all pairs.
#'
#'   Attributes: `method` (the method that made `x`, such as `"sparcc"`;
#'   absent for a matrix), `threshold`, and, when used, `alpha` and
#'   `p_adjust`.
#'
#'   With no pair kept, the data frame has no rows.
#'
#' @details
#' Pairs whose correlation is `NA` or `NaN` are never kept. `threshold` and
#' `alpha` both apply when both are given; use `threshold = 0` to filter on
#' p-values alone. The pairs kept are the edges of a correlation network
#' with this cutoff.
#'
#' **Enough permutations.** A permutation p-value is at least \eqn{1 / (B +
#' 1)} for \eqn{B} null datasets, and adjusting it for testing every pair
#' multiplies it by up to the number of pairs \eqn{m}. So with too few
#' permutations no pair can pass `alpha`, however strong. With
#' Benjamini-Hochberg, \eqn{k} pairs at the smallest p-value pass only
#' when \eqn{m / (k (B + 1)) \le} `alpha`: 20 features (190 pairs) and
#' one strong pair need about 3,800.
#'
#' Only correlations are accepted. [vlr()] and [phi_s()] are dissimilarities
#' (smaller means more proportional), so "above a cutoff" doesn't apply to
#' them: use [rho_p()], their correlation-scale counterpart.
#'
#' With a [spiec_easi_mb()] or [spiec_easi_glasso()] network, the pairs
#' have a column `stability` after `association`: the fraction of StARS's
#' subsamples in which they are linked (see the `stability` attribute),
#' which Kurtz et al. (2015) use to rank the edges.
#'
#' @seealso [assoc_pairs_plots] to plot the pairs; [sparcc()], [rho_p()],
#'   [spiec_easi_mb()], [stats::p.adjust()].
#'
#' @export
#' @examples
#'     # 60 samples of 20 taxa, with five correlated pairs
#'     set.seed(1)
#'     basis <- matrix(rnorm(60 * 20), 60, 20)
#'     for (i in c(1, 3, 5, 7, 9))
#'       basis[, i + 1] <- basis[, i] + rnorm(60, sd = 0.5)
#'     counts <- matrix(
#'       rpois(1200, exp(basis + 4)), 60, 20,
#'       dimnames = list(NULL, paste0('OTU', 1:20)) )
#'
#'     r <- sparcc(counts, n_draws = 20)
#'     assoc_pairs(r)
#'
#'     # Only the strongest
#'     assoc_pairs(r, threshold = 0.5)
#'
#'     # Significant pairs, from 999 null datasets
#'     r <- sparcc(counts, n_draws = 10, permutations = 999)
#'     assoc_pairs(r, alpha = 0.05)
#'
#'     # Correlations from elsewhere
#'     assoc_pairs(cor(log(counts + 1)), threshold = 0.5)
#'
assoc_pairs <- function (x, threshold = 'auto', alpha = NULL, p_adjust = 'BH') {
  mieco_begin('assoc_pairs')

  #--------------------------------------------------------
  # Arguments.
  #--------------------------------------------------------
  if (!is_auto(threshold) &&
      (!is.numeric(threshold) || length(threshold) != 1L || !is.finite(threshold) || threshold < 0))
    stop_input('`threshold` must be "auto" or a single non-negative number.', arg = 'threshold')

  if (!is.null(alpha) && (!is.numeric(alpha) || length(alpha) != 1L || is.na(alpha) || alpha <= 0 || alpha > 1))
    stop_input('`alpha` must be NULL or a single number above 0 and at most 1.', arg = 'alpha')

  if (!is.character(p_adjust) || length(p_adjust) != 1L || !p_adjust %in% stats::p.adjust.methods)
    stop_input(
      '`p_adjust` must be one of ',
      paste0('"', stats::p.adjust.methods, '"', collapse = ', '), '.', arg = 'p_adjust' )

  a <- assoc_pairs_input(x)

  if (!is.null(alpha) && is.null(a$p_value))
    stop_input(
      '`alpha` needs p-values, and `x` has none. ',
      'Use assoc_spearman() or assoc_pearson(), or sparcc() with ',
      '`permutations`, to get them.', arg = 'alpha' )


  cut       <- assoc_threshold(x, a$method, threshold)
  threshold <- cut$threshold
  sel <- assoc_select(a, threshold, alpha, p_adjust, strict = cut$strict)
  res <- sel$pairs
  res$pos_from <- res$pos_to <- NULL

  res <- new_mieco(res, 'assoc_pairs', base = 'data.frame')
  if (!is.null(a$method))   attr(res, 'method')    <- a$method
  attr(res, 'threshold') <- threshold
  if (cut$strict)           attr(res, 'strict')    <- TRUE
  if (!is.null(alpha))      attr(res, 'alpha')     <- as.double(alpha)
  if (!is.null(a$p_value))  attr(res, 'p_adjust')  <- p_adjust
  res
}



# The pairs of `a` (from assoc_pairs_input()) that pass the filters:
# |r| >= threshold (|r| > threshold when `strict`), and, when `alpha` is
# given, a p-value adjusted by `p_adjust` over all pairs of at most alpha.
# Returns list(pairs, p_adjusted): `pairs` is a data frame with `from`, `to`
# (labels; `from` is the one first in the input table), `association`,
# `stability` (when `a` has it), `p_value` and `p_adjusted` (when `a` has
# p-values), and `pos_from`,
# `pos_to` (the two features' input positions), strongest first, ties in
# packed order; `p_adjusted` holds every pair's adjusted p-value (packed
# order), or NULL. Shared by assoc_pairs() and assoc_network().
assoc_select <- function (a, threshold, alpha = NULL, p_adjust = 'BH', strict = FALSE) {

  v    <- a$values
  keep <- !is.na(v) & (if (strict) abs(v) > threshold else abs(v) >= threshold)
  p_adj <- NULL
  if (!is.null(a$p_value)) {
    p_adj <- stats::p.adjust(a$p_value, p_adjust)
    if (!is.null(alpha)) keep <- keep & !is.na(p_adj) & p_adj <= alpha
  }
  k <- which(keep)
  k <- k[order(-abs(v[k]), k)]

  # Packed index k (1-based) -> positions i < j in x's order.
  n      <- a$n
  starts <- c(0, cumsum(seq.int(n - 1L, 1L, by = -1L)))
  i      <- findInterval(k - 1, starts)
  j      <- k - starts[i] + i

  # `from` is the one that comes first in the input table.
  pi    <- a$position[i]
  pj    <- a$position[j]
  first <- pi < pj

  res <- data.frame(
    from        = as.character(ifelse(first, a$labels[i], a$labels[j])),
    to          = as.character(ifelse(first, a$labels[j], a$labels[i])),
    association = v[k],
    stringsAsFactors = FALSE )
  if (!is.null(a$stability)) res$stability <- a$stability[k]
  if (!is.null(a$p_value)) {
    res$p_value    <- a$p_value[k]
    res$p_adjusted <- p_adj[k]
  }
  res$pos_from <- as.integer(pmin(pi, pj))
  res$pos_to   <- as.integer(pmax(pi, pj))
  rownames(res) <- NULL

  list(pairs = res, p_adjusted = p_adj)
}



# The correlations of `x` for assoc_pairs(): the packed values (as a dist
# stores them), the number of features `n`, their labels and input
# positions (in x's order), the method, and the parallel p-values and
# stability (or NULL).
assoc_pairs_input <- function (x) {

  msg <- paste0(
    '`x` must be correlations between features: a result of sparcc() or ',
    'rho_p(), or a symmetric matrix of correlations with 1 on the diagonal.' )

  if (inherits(x, 'dist')) {

    m    <- dist_metric_of(x)
    info <- feature_assoc_info(m)
    if (is.null(info)) stop_input(msg)
    if (!identical(info$kind, 'similarity'))
      stop_input(
        '`x` is from ', m, '(), a dissimilarity, not a correlation. ',
        'Use rho_p() for proportionality on a correlation scale.', arg = 'x' )

    n   <- as.integer(attr(x, 'Size', exact = TRUE))
    lab <- attr(x, 'Labels', exact = TRUE)
    ord <- attr(x, 'order', exact = TRUE)
    pos <- if (is.numeric(ord) && length(ord) == n) as.integer(ord) else seq_len(n)
    if (is.null(lab)) lab <- as.character(pos)
    p   <- attr(x, 'p_value', exact = TRUE)
    if (!is.numeric(p) || length(p) != length(x)) p <- NULL
    st  <- attr(x, 'stability', exact = TRUE)
    if (!is.numeric(st) || length(st) != length(x)) st <- NULL

    return (list(
      values    = as.vector(unclass(x)),
      n         = n,
      labels    = as.character(lab),
      position  = pos,
      method    = m,
      p_value   = p,
      stability = st ))
  }

  if (is.matrix(x) && is.numeric(x) && nrow(x) == ncol(x) && nrow(x) >= 2L) {

    d <- diag(x)
    if (!isTRUE(all.equal(unname(x), unname(t(x)))) || anyNA(d) || any(abs(d - 1) > 1e-8))
      stop_input(msg)

    n   <- nrow(x)
    lab <- colnames(x)
    if (is.null(lab)) lab <- rownames(x)
    if (is.null(lab)) lab <- as.character(seq_len(n))

    return (list(
      values   = x[lower.tri(x)],
      n        = n,
      labels   = as.character(lab),
      position = seq_len(n),
      method   = NULL,
      p_value  = NULL ))
  }

  stop_input(msg)
}



# The cutoff of assoc_pairs() and assoc_network(): `threshold` when given;
# for "auto", the method's own (`x` from a method `m` of FEATURE_ASSOCS):
# its non-zero entries for a `sparse` method (|r| > 0), its `threshold`
# attribute when it has one (with `>` for a `strict` method); else 0.3,
# said with say_auto(). Returns list(threshold, strict).
assoc_threshold <- function (x, m, threshold) {
  if (!is_auto(threshold))
    return (list(threshold = as.double(threshold), strict = FALSE))
  info <- feature_assoc_info(m)
  own  <- attr(x, 'threshold', exact = TRUE)
  out  <- if (!is.null(info) && isTRUE(info$sparse))
            list(threshold = 0, strict = TRUE, why = 'the non-zero entries of the selected network')
          else if (!is.null(info) && is.numeric(own) && length(own) == 1L && is.finite(own))
            list(threshold = as.double(own), strict = isTRUE(info$strict), why = "the method's own cutoff")
          else list(threshold = 0.3, strict = FALSE, why = NULL)
  say_auto('threshold', out$threshold, auto_line('threshold', out$threshold, out$why))
  out[c('threshold', 'strict')]
}



# The header of print(): e.g. "SparCC Correlation: 12 pairs with |r| >= 0.3".
assoc_pairs_label <- function (x) {
  thr <- attr(x, 'threshold', exact = TRUE)
  if (is.null(thr)) return (NULL)   # rows subset with `[` drop attributes
  m    <- attr(x, 'method', exact = TRUE)
  name <- if (is.null(m)) 'Correlations' else FEATURE_ASSOCS$name[match(m, FEATURE_ASSOCS$id)]
  out  <- sprintf(
    '%s: pairs with |r| %s %s', name,
    if (isTRUE(attr(x, 'strict', exact = TRUE))) '>' else '>=', format(thr) )
  a    <- attr(x, 'alpha', exact = TRUE)
  if (!is.null(a))
    out <- sprintf('%s and %s-adjusted p <= %s', out, attr(x, 'p_adjust', exact = TRUE), format(a))
  out
}



#' Plots of Associated Pairs
#'
#' `plot()` of an [assoc_pairs()] result draws [plot_dotchart()]: the
#' strongest pairs, one row each ("from - to"), at their association,
#' strongest at the top, coloured by sign as [plot_network()] colours the
#' edges.
#'
#' @section Arguments:
#' Given to `plot()` or to [plot_dotchart()], after `x`:
#'
#' * `n_pairs`: How many pairs to draw, the strongest. Default `30`; `Inf`
#'   for all.
#' * `...`: passed on to [graphics::dotchart()], such as `main`, `xlab` or
#'   `cex`; and `sub` or `caption`, which replace the subtitle (how many
#'   pairs passed) and the caption (the threshold, and `alpha`).
#'
#' @details
#' A dashed line marks 0. The pairs are those of the result, which are
#' sorted strongest first: for others, call [assoc_pairs()] with another
#' `threshold` or `alpha`.
#'
#' @return `x`, invisibly.
#'
#' @seealso [assoc_pairs()], [mieco_plots]
#'
#' @name assoc_pairs_plots
#' @examples
#'     set.seed(1)
#'     counts <- matrix(rpois(40 * 12, 20), 40, 12, dimnames = list(NULL, paste0('F', 1:12)))
#'     counts[, 2] <- counts[, 1] + rpois(40, 3)
#'     pairs <- assoc_pairs(rho_p(counts), threshold = 0.2)
#'     plot(pairs)
NULL


# The plot of assoc_pairs() results (?assoc_pairs_plots).
plot_mieco_assoc_pairs <- function (x, n_pairs = 30, ...) {

  n_pairs <- plot_count(n_pairs, 'n_pairs')
  if (n_pairs < 1) stop_input('`n_pairs` must be at least 1.', arg = 'n_pairs')
  args <- list(...)

  df <- as.data.frame(unclass(x), stringsAsFactors = FALSE)
  df <- df[!is.na(df$association), , drop = FALSE]
  if (nrow(df) == 0L)
    stop_input('There are no pairs to plot: give assoc_pairs() a lower `threshold` or a higher `alpha`.')
  shown <- utils::head(df[order(-abs(df$association), seq_len(nrow(df))), , drop = FALSE], n_pairs)

  # dotchart() draws its first value at the bottom: strongest at the top.
  v <- rev(shown$association)
  names(v) <- rev(paste(shown$from, '-', shown$to))
  thr <- attr(x, 'threshold', exact = TRUE)
  alp <- attr(x, 'alpha', exact = TRUE)
  sub <- sprintf(
    '%d pair%s%s', nrow(df), if (nrow(df) == 1L) '' else 's',
    if (nrow(shown) < nrow(df)) sprintf(', the %d strongest shown', nrow(shown)) else '' )
  cap <- plot_join_notes(c(
    if (is.numeric(thr)) sprintf('|r| >= %s', format(thr)),
    if (is.numeric(alp)) sprintf('%s-adjusted p <= %s', attr(x, 'p_adjust', exact = TRUE), format(alp)) ))
  lim <- range(0, v, finite = TRUE)

  plot_do(
    graphics::dotchart,
    c(plot_dot_args(args), args[intersect('sub', names(args))]),
    list(
      x = v, pch = 19, color = network_sign_col(sign(v)), xlim = lim,
      xlab = 'Association', main = plot_title(x, 'Associated Pairs'),
      sub = sub, caption = cap ))
  graphics::abline(v = 0, lty = 2, col = PLOT_MUTED)

  invisible(x)
}

