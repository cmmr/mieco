# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# Clean room: written from Doledec & Chessel (1994), Dray, Chessel &
# Thioulouse (2003) and Robert & Escoufier (1976), and from ade4's
# documentation; ade4 (GPL) was run for its outputs only. The RV
# coefficient is hoggorm's RVcoeff() (BSD-2), and the co-inertia of two
# centred PCAs is scikit-learn's PLSSVD (BSD-3): see plans/coinertia.md.


# The analyses coinertia() applies to each table, and their names.
COINERTIA_METHODS <- c(
  pca        = 'PCA',
  pca_scaled = 'scaled PCA',
  ca         = 'CA',
  pcoa       = 'PCoA' )



#' Co-inertia Analysis of Two Tables of the Same Samples
#'
#' Finds the axes along which two tables of the same samples vary
#' together: taxa and metabolites, say, or a community and its
#' environment, or the same samples under two distance metrics. Co-inertia
#' analysis (Dolédec & Chessel 1994; Dray et al. 2003) analyses each table
#' on its own (a PCA, a correspondence analysis, or a PCoA of distances),
#' then finds pairs of axes, one in each table's space, whose sample scores
#' have the largest covariance. The RV coefficient (Robert & Escoufier 1976)
#' measures how much structure the two tables share overall, from 0 (none)
#' to 1, and a permutation test asks whether it is more than chance. Gives
#' the same eigenvalues, scores, loadings and RV coefficient as
#' `ade4::coinertia()`.
#'
#' @inheritParams documentation
#'
#' @param x  The first table: a numeric matrix or data frame with one row
#'        per sample (a count table, or other measurements such as
#'        metabolites or environmental variables), any table type that
#'        [bray()] takes (see **Input Types** there), a `dist` object such
#'        as from [beta_div()], or an ordination such as from [pcoa()] or
#'        [umap()], whose coordinates are used as a table. A numeric vector,
#'        one value per sample, is a table of one column.
#'
#' @param y  The second table, of the same samples: any of the types `x`
#'        may be. Or, with `data`, the names of columns of `data` (numeric
#'        or logical, `TRUE` as 1). When both tables have sample names,
#'        `y`'s samples are matched to `x`'s by name; otherwise they must be
#'        in the same order.
#'
#' @param data  A data frame of sample metadata, with one row per sample,
#'        for `y` given as the names of its columns. Rows are matched to
#'        `x`'s samples by name when it has row names, otherwise taken in
#'        the same order. Default: `NULL`.
#'
#' @param x_method,y_method  The analysis of each table, which gives it
#'        its row and column weights:
#'        * `'pca'`: principal component analysis of the centred table.
#'        * `'pca_scaled'`: the same, with each column scaled to unit
#'          variance first, for measurements in different units (such as
#'          environmental variables). Constant columns are left at zero.
#'        * `'ca'`: correspondence analysis, for counts. Its samples'
#'          weights (their shares of the table's total) are used for both
#'          tables, so the other table's PCA is weighted by them; only one
#'          table can be analysed by CA.
#'        * `'pcoa'`: principal coordinates analysis, for a `dist` object.
#'
#'        Default: `NULL`, `'pcoa'` for a `dist` object and `'pca'`
#'        otherwise. An ordination takes `'pca'` or `'pca_scaled'`.
#'
#' @param n_axes  The number of co-inertia axes to return. Fewer are
#'        returned when the tables share fewer dimensions. Default: `3`.
#'
#' @param permutations  The number of permutations for the RV test, or `0`
#'        for no test. Default: `999`. Alternatively, a matrix with one
#'        permutation of `1:n` per row, to use instead of random ones.
#'
#' @param seed  An integer seed for the random permutations. The same seed
#'        gives the same p-value. Default: `0`.
#'
#' @param p_adjust  With `split`, how to adjust the levels' p-values: any method of
#'        [stats::p.adjust()]. Giving it without `split` is an error. Default:
#'        `'holm'`.
#'
#' @param split  To analyse the two tables separately within each level of a column
#'        of `data` (each body site, say), on that level's samples alone: its
#'        name, or one value per sample. The result is then a row per level
#'        with its RV coefficient and p-value, and a chart of them. See
#'        "Splitting" below, and [mieco_split]. `NULL` (the default) for one
#'        analysis of all the samples.
#'
#' @param split_adjust  With `split`: `'all'` (the default) adjusts the p-values by
#'        `p_adjust` over all the levels together, `'level'` within each level
#'        alone.
#'
#' @return A list, a mieco result of kind `"coinertia"` (see [mieco]),
#'   with:
#'
#'   * `x_scores`, `y_scores`: The samples' scores on the co-inertia axes
#'     (`CoIA1`, `CoIA2`, ...) from each table: ordinations (kind `ord`),
#'     `ade4::coinertia()`'s `lX` and `lY`. Each has attributes `eig` and
#'     `prop` (as the whole result's, for its axes), `loadings` (the
#'     table's loadings below), `rv` and `analysis` (`x_method` or
#'     `y_method`), so that `plot(res$x_scores)` draws a biplot of the
#'     samples and the table's features.
#'   * `x_loadings`, `y_loadings`: The co-inertia axes in each table's
#'     space, one row per column of the table (or PCoA axis, for
#'     distances), each of unit length in the table's column weights:
#'     `ade4::coinertia()`'s `c1` and `l1`. A table's scores are its
#'     centred (and weighted) table times these.
#'   * `axes`: A data frame, one row per returned axis: `axis`,
#'     `eigenvalue` (the squared covariance of the two scores), `proportion`
#'     (of the total co-inertia), `covariance`, `sd_x` and `sd_y` (the
#'     scores' standard deviations, weighted), `correlation` (between the
#'     two scores), and `x_inertia_ratio` and `y_inertia_ratio`: the
#'     variance of each table's scores on axes 1 to this one, as a share
#'     of the most its own analysis gives on as many axes. As
#'     `summary(ade4::coinertia())`.
#'   * `eig`, `prop`: Every non-zero eigenvalue of the co-inertia, and its
#'     share of their sum (the total co-inertia).
#'   * `rv`: The RV coefficient.
#'   * `test`: The RV test, a mieco result of kind `c("rv_test", "test")`
#'     (see [mieco_kinds]): `statistic` (`c(RV = ...)`), `p_value`, `z`,
#'     `n_perm`, `n_samples`, `permutation`, and attribute `rv_perm`, the
#'     permuted values. `NULL` with `permutations = 0`.
#'   * `x_method`, `y_method`: The analyses used.
#'   * `n`: The number of samples.
#'
#'   `as.data.frame()` gives the `axes`, and with `part`, `"x_scores"`,
#'   `"y_scores"`, `"x_loadings"`, `"y_loadings"` or `"test"`. `plot()`
#'   draws [plot_scatter()] (see [coinertia_plots]).
#'
#' @details
#'
#' **Method**
#'
#' Each table is analysed as a triplet: the table \eqn{X} (centred, and
#' scaled or transformed by its analysis), its column weights \eqn{Q} and
#' the samples' weights \eqn{D}, which the two tables share (Dray et al.
#' 2003). A PCA has \eqn{Q = I} and \eqn{D = I/n}; a CA of counts
#' \eqn{P = N / N_{++}} has the table \eqn{p_{ij} / (p_{i+} p_{+j}) - 1},
#' \eqn{Q} the columns' shares \eqn{p_{+j}} and \eqn{D} the samples'
#' shares \eqn{p_{i+}}; a PCoA has the principal coordinates of all the
#' positive eigenvalues of the doubly centred matrix
#' \eqn{-\frac12 \Delta^2}, centred with weights \eqn{D}.
#'
#' The co-inertia axes come from the singular value decomposition
#' \deqn{Q_y^{1/2} Y^\top D X Q_x^{1/2} = U \Sigma V^\top.}
#' The loadings are \eqn{Q_x^{-1/2} V} and \eqn{Q_y^{-1/2} U}, the
#' scores \eqn{X Q_x} and \eqn{Y Q_y} times them, and the eigenvalues the
#' squared singular values: each is the squared covariance (weighted by
#' \eqn{D}) of the two tables' scores on its axis, the largest possible
#' for axes orthogonal to those before. With two centred PCAs this is
#' Tucker's inter-battery analysis, scikit-learn's `PLSSVD`.
#'
#' The RV coefficient is
#' \deqn{RV = \frac{\mathrm{tr}(W_x D W_y D)}{\sqrt{\mathrm{tr}((W_x D)^2)\,
#'   \mathrm{tr}((W_y D)^2)}}, \qquad W = X Q X^\top,}
#' the sum of the eigenvalues over the geometric mean of the tables' own
#' total squared inertias. With uniform weights it is hoggorm's
#' `RVcoeff()` and FactoMineR's `coeffRV()`.
#'
#' The test permutes the samples of `y`'s weighted table (its rows of
#' \eqn{D^{1/2} Y Q_y^{1/2}}) and recomputes the RV coefficient, as
#' `ade4::RV.rtest()` does for two PCAs. The p-value is
#' \eqn{(1 + \#\{RV_{perm} \ge RV\}) / (1 + permutations)}. With a CA's
#' weights this is a test of the two weighted cross-product matrices, as
#' a Mantel test is of two distance matrices.
#'
#'
#' **Speed and reproducibility**
#'
#' Each table is reduced to at most \eqn{n} dimensions first, by a
#' singular value decomposition (or, for distances, an eigendecomposition
#' of the \eqn{n \times n} matrix), so large tables of thousands of
#' features cost \eqn{O(n^2 p)}. Each permutation then costs
#' \eqn{O(n\, r_x r_y)} for tables of ranks \eqn{r_x} and \eqn{r_y}, or
#' \eqn{O(n^2)} when that is less; permutations run in parallel. They
#' come from `seed`, not from R's random number generator, so p-values
#' are identical from run to run and for any number of `cpus`.
#'
#'
#' **Differences from ade4::coinertia()**
#'
#' * One call takes the two tables and their analyses: ade4 takes two
#'   `dudi` objects made beforehand, with the same row weights.
#' * The default analysis of a table is an unscaled PCA, as
#'   `dudi.pca(scale = FALSE)`; ade4's `dudi.pca()` scales by default
#'   (`'pca_scaled'` here).
#' * With a CA, the other table's analysis takes its samples' weights
#'   (in ade4, `dudi.pca(row.w = coa$lw)`).
#' * Each axis's signs are chosen so that the sample with the largest
#'   score from `x` on it has a positive score (ade4's are arbitrary).
#' * The RV test is part of the result, with its permutations from `seed`.
#'
#'
#' **Same names in other packages**
#'
#' `ade4::coinertia()` takes two `dudi` objects (see above). When both
#' packages are attached, the one attached last masks the other: call
#' `mieco::coinertia()` to be sure.
#'
#' @inheritSection mieco_split Splitting
#'
#' @references
#' `r mieco_refs('doledec1994', 'dray2003', 'robert1976')`
#'
#' @seealso [coinertia_plots], [procrustes()], [procrustes_test()],
#'   [cross_assoc()], [diablo()]
#'
#' @seealso [mieco_seed], on seeds and random numbers.
#'
#' @export
#' @examples
#'     # 30 samples: 12 taxa and 5 metabolites, two of which follow the
#'     # first taxa.
#'     set.seed(1)
#'     taxa  <- matrix(rpois(30 * 12, 10), 30, 12,
#'                     dimnames = list(paste0('S', 1:30), paste0('taxon', 1:12)))
#'     metab <- matrix(rnorm(30 * 5), 30, 5,
#'                     dimnames = list(paste0('S', 1:30), paste0('m', 1:5)))
#'     metab[, 1] <- metab[, 1] + taxa[, 1] / 3
#'     metab[, 2] <- metab[, 2] - taxa[, 2] / 3
#'
#'     res <- coinertia(normalize(taxa, 'clr'), metab, y_method = 'pca_scaled')
#'     res
#'     res$rv
#'     as.data.frame(res, part = 'x_loadings')
#'
#'     # Each sample's arrow joins its places in the two tables.
#'     plot(res)
#'     plot(res$y_scores)
#'
#'     # The second table as columns of the sample metadata.
#'     coinertia(taxa, c('m1', 'm2'), data = as.data.frame(metab), permutations = 0)
#'
#'     # A CA of the counts, or a PCoA of their distances.
#'     coinertia(taxa, metab, x_method = 'ca', y_method = 'pca_scaled')
#'     coinertia(bray(taxa), metab, y_method = 'pca_scaled', permutations = 0)
#'
coinertia <- function (
    x, y, data = NULL, x_method = NULL, y_method = NULL, n_axes = 3L,
    permutations = 999L, seed = 0L, p_adjust = 'holm', split = NULL,
    split_adjust = c('all', 'level'), cpus = n_cpus() ) {
  mieco_begin('coinertia')
  if (split_given(split, split_adjust)) {
    x <- coin_split_table(x, 'x', cpus)
    y <- coin_split_table(y, 'y', cpus)
    return (split_run(environment()))
  }
  if (!missing(p_adjust))
    stop_input('`p_adjust` is only used with `split`.', arg = 'p_adjust')

  validate_seed()
  validate_cpus()
  k <- ord_k(n_axes)
  if (!is.null(data) && !is.data.frame(data))
    stop_input('`data` must be a data frame.', arg = 'data')


  #--------------------------------------------------------
  # The two tables, on x's samples.
  #--------------------------------------------------------
  sx <- coin_input(x, 'x', x_method, cpus)

  # y as columns of `data`: their table, as cross_assoc() makes it.
  idx <- if (!is.null(data))
    match_rows(sx$labels, sx$n, cross_row_names(data), nrow(data), ref = '`x`', what = '`data`')
  if (is.character(y) && is.null(dim(y))) {
    y <- cross_y(y, data, idx, sx$labels, sx$n)
    rownames(y) <- sx$labels
  }
  sy <- coin_input(y, 'y', y_method, cpus)

  if (sx$method == 'ca' && sy$method == 'ca')
    stop_input(
      "Only one of `x_method` and `y_method` can be 'ca': co-inertia needs ",
      "one set of sample weights, and each CA has its own. Analyse the other ",
      "table by 'pca' (it then takes the CA's weights), or give it as distances ",
      "(such as chisq_distance()) with 'pcoa'.", arg = 'y_method' )

  idx    <- coin_match(sx$labels, sy$labels, sx$n, sy$n)
  sy     <- coin_rows(sy, idx)
  n      <- sx$n
  labels <- if (!is.null(sx$labels)) sx$labels else sy$labels

  if (n < 2) stop_input('`x` and `y` must have at least 2 samples.', arg = 'x')

  pm <- perm_matrix(permutations, n)


  #--------------------------------------------------------
  # The samples' weights: a CA's, or uniform.
  #--------------------------------------------------------
  w <- if (sx$method == 'ca') coin_ca_weights(sx, 'x')
       else if (sy$method == 'ca') coin_ca_weights(sy, 'y')
       else rep(1 / n, n)

  fx <- coin_factor(sx, w, 'x')
  fy <- coin_factor(sy, w, 'y')


  #--------------------------------------------------------
  # The co-inertia axes: the SVD of the two factors'
  # cross-product, fy' fx = Q_y^1/2 Y' D X Q_x^1/2 in the
  # factors' bases.
  #--------------------------------------------------------
  s       <- la_svd(la_crossprod(fy$f, fx$f))
  eig_all <- s$d^2
  rank    <- sum(eig_all > sqrt(.Machine$double.eps) * max(eig_all, 0))
  if (rank == 0)
    stop_input(
      '`x` and `y` share no structure: every co-inertia is zero, so there ',
      'are no axes.', arg = 'y' )
  eig_all <- eig_all[seq_len(rank)]
  k       <- min(k, rank)

  rx <- s$v[, seq_len(k), drop = FALSE]
  ry <- s$u[, seq_len(k), drop = FALSE]

  sw <- sqrt(w)
  lx <- la_matmul(fx$f, rx) / sw
  # Signs: each axis's largest score from x is positive.
  sgn <- vapply(seq_len(k), function (a) {
    v <- lx[, a]
    i <- which(abs(v) >= max(abs(v)) * (1 - 1e-8))[[1]]
    if (v[[i]] < 0) -1 else 1
  }, numeric(1))
  rx <- sweep(rx, 2, sgn, '*')
  ry <- sweep(ry, 2, sgn, '*')
  lx <- sweep(lx, 2, sgn, '*')
  ly <- la_matmul(fy$f, ry) / sw

  axes <- paste0('CoIA', seq_len(k))
  x_load <- fx$load(rx)
  y_load <- fy$load(ry)
  dimnames(x_load) <- list(fx$cols, axes)
  dimnames(y_load) <- list(fy$cols, axes)

  eig  <- eig_all
  prop <- eig / core_sum(eig)

  rv_den <- sqrt(core_sum((fx$d^2)^2) * core_sum((fy$d^2)^2))


  #--------------------------------------------------------
  # Each axis: covariance, standard deviations, correlation,
  # and the inertia kept of each table's own analysis.
  #--------------------------------------------------------
  cov  <- s$d[seq_len(k)]
  sd_x <- sqrt(core_col_sums(w * lx^2))
  sd_y <- sqrt(core_col_sums(w * ly^2))
  tab  <- data.frame(
    axis            = axes,
    eigenvalue      = eig[seq_len(k)],
    proportion      = prop[seq_len(k)],
    covariance      = cov,
    sd_x            = sd_x,
    sd_y            = sd_y,
    correlation     = cov / (sd_x * sd_y),
    x_inertia_ratio = core_cumsum(sd_x^2) / core_cumsum(coin_pad(fx$d^2, k)),
    y_inertia_ratio = core_cumsum(sd_y^2) / core_cumsum(coin_pad(fy$d^2, k)),
    stringsAsFactors = FALSE )


  #--------------------------------------------------------
  # The RV coefficient and its test, in C.
  #--------------------------------------------------------
  num <- coin_rv_num(fx$f, fy$f, pm, n, seed, cpus)
  rv  <- num[[1]] / rv_den

  title_x <- sx$title
  title_y <- sy$title
  both    <- if (!is.null(title_x) && !is.null(title_y)) paste(title_x, 'and', title_y)

  test <- if (pm$n_perm > 0) {
    rv_perm <- num[-1] / rv_den
    new_mieco_test(
      kind        = 'rv_test',
      title       = 'RV Test',
      statistic   = c(RV = rv),
      p_value     = perm_p(rv, rv_perm, 'greater'),
      z           = perm_z(rv, rv_perm),
      n_perm      = pm$n_perm,
      n_samples   = n,
      perm        = rv_perm,
      permutation = if (!is.null(pm$perms)) 'supplied matrix' else 'free',
      from        = both )
  }

  scores <- function (l, load, method, title)
    ord_result(
      l, 'coinertia', labels, cols = axes,
      eig      = eig[seq_len(k)],
      prop     = prop[seq_len(k)],
      loadings = load,
      rv       = rv,
      analysis = method,
      weights  = if (sx$method == 'ca' || sy$method == 'ca') stats::setNames(w, labels),
      from     = title )

  out <- list(
    x_scores   = scores(lx, x_load, sx$method, title_x),
    y_scores   = scores(ly, y_load, sy$method, title_y),
    x_loadings = x_load,
    y_loadings = y_load,
    axes       = tab,
    eig        = stats::setNames(eig, paste0('CoIA', seq_along(eig))),
    prop       = stats::setNames(prop, paste0('CoIA', seq_along(eig))),
    rv         = rv,
    test       = test,
    x_method   = sx$method,
    y_method   = sy$method,
    n          = as.integer(n) )

  new_mieco(
    out, 'coinertia',
    title = title_of('Co-inertia Analysis', both),
    plots = c('scatter', if (!is.null(test)) 'null') )
}



#------------------------------------------------------------------------------
# One of coinertia()'s inputs, `v` (argument `arg`, 'x' or 'y'), with its
# analysis `method` (x_method or y_method; NULL for the default):
# list(type ('table', 'ord' or 'dist'), method, n, labels, title, and m (an
# n x p double matrix with column names) or d2 (the n x n squared
# distances)).
#------------------------------------------------------------------------------
coin_input <- function (v, arg, method, cpus) {

  marg <- paste0(arg, '_method')
  a    <- paste0('`', arg, '`')
  type <- if (inherits(v, 'dist')) 'dist' else if (is_mieco(v, 'ord')) 'ord' else 'table'

  if (is.null(method)) method <- if (type == 'dist') 'pcoa' else 'pca'
  if (!is.character(method) || length(method) != 1 || is.na(method) ||
      !method %in% names(COINERTIA_METHODS))
    stop_input(
      '`', marg, "` must be 'pca', 'pca_scaled', 'ca' or 'pcoa'.", arg = marg )

  if (type == 'dist' && method != 'pcoa')
    stop_input(
      a, ' is a distance matrix, so `', marg, "` must be 'pcoa' (or NULL).", arg = marg )
  if (type != 'dist' && method == 'pcoa')
    stop_input(
      '`', marg, " = 'pcoa'` needs distances: give ", a, ' as a dist object, ',
      'such as from beta_div().', arg = marg )
  if (type == 'ord' && method == 'ca')
    stop_input(
      a, ' is an ordination, so `', marg, "` must be 'pca' or 'pca_scaled'.", arg = marg )


  #--------------------------------------------------------
  # Distances.
  #--------------------------------------------------------
  if (type == 'dist') {
    dv <- tryCatch(
      dist_vector(v),
      error = function (e) restate_error(
        e, gsub('`dm`', a, conditionMessage(e), fixed = TRUE), arg = arg ))
    n  <- dv$n
    d2 <- matrix(0, n, n)
    d2[lower.tri(d2)] <- dv$dm^2
    d2 <- d2 + t(d2)
    return (list(
      type = type, method = method, n = n, labels = dv$labels,
      title = dv$title, d2 = d2 ))
  }


  #--------------------------------------------------------
  # An ordination's coordinates.
  #--------------------------------------------------------
  if (type == 'ord') {
    m  <- unclass(v)
    dn <- dimnames(v)
    attributes(m) <- list(dim = dim(v))
    storage.mode(m) <- 'double'
    if (ncol(m) == 0 || nrow(m) == 0)
      stop_input(a, ' has no axes.', arg = arg)
    if (!all(is.finite(m)))
      stop_input(a, ' must not contain NA, NaN, or infinite values.', arg = arg)
    cn <- if (is.null(dn[[2]])) paste0('Dim', seq_len(ncol(m))) else dn[[2]]
    dimnames(m) <- list(NULL, cn)
    return (list(
      type = type, method = method, n = nrow(m), labels = dn[[1]],
      title = mieco_title(v), m = m ))
  }


  #--------------------------------------------------------
  # A table.
  #--------------------------------------------------------
  tb <- coin_table(v, arg, cpus)
  list(
    type = type, method = method, n = nrow(tb$m), labels = tb$labels,
    title = NULL, m = tb$m )
}



# A table that split_run() is to divide by sample: one that isn't a matrix, a
# data frame, distances, column names or a vector (a sparse table, an object)
# as a matrix with a row per sample.
coin_split_table <- function (v, arg, cpus) {
  if (is.null(v) || inherits(v, c('dist', 'data.frame')) || is.matrix(v) || (is.atomic(v) && is.null(dim(v)))) return (v)
  tb <- coin_table(v, arg, cpus)
  rownames(tb$m) <- tb$labels
  tb$m
}


#------------------------------------------------------------------------------
# A table of any type that mieco reads, as list(m = an n x p double matrix
# with column names, samples in rows; labels = the samples' names, or
# NULL).
#------------------------------------------------------------------------------
coin_table <- function (v, arg, cpus) {

  # A vector: one value per sample, a table of one column.
  if (is.atomic(v) && is.null(dim(v)) && (is.numeric(v) || is.logical(v)))
    v <- matrix(as.double(v), ncol = 1L, dimnames = list(names(v), arg))

  counts <- v
  margin <- 1L
  a      <- paste0('`', arg, '`')
  re     <- function (e)
    restate_error(e, sub('`counts`', a, conditionMessage(e), fixed = TRUE), arg = arg)

  if (is.data.frame(counts)) {
    ok <- vapply(counts, function (u) (is.numeric(u) || is.logical(u)) && is.null(dim(u)), logical(1))
    if (!all(ok))
      stop_input(a, ' column ', name_list(names(counts)[!ok]), ' is not numeric.', arg = arg)
  }

  tryCatch(validate_counts(), error = re)

  if (is.logical(counts) && is.matrix(counts)) storage.mode(counts) <- 'double'
  if (is.matrix(counts) && !is.numeric(counts))
    stop_input(a, ' must be numeric.', arg = arg)

  if (!all(is.finite(stored_values(counts))))
    stop_input(a, ' must not contain NA, NaN, or infinite values.', arg = arg)

  dims <- cca_dims(counts, margin)
  n    <- dims$n
  p    <- dims$p
  dn   <- dims$dn

  if (get_matrix_package(counts) == 'base') {
    m <- if (margin == 2L) t(counts) else counts
    m <- matrix(as.double(m), n, p)
  }
  else {
    tr <- splsda_triplets(counts, margin, cpus)
    m  <- matrix(0, n, p)
    m[cbind(tr$i, tr$j)] <- tr$v
  }

  cn <- dn[[2]]
  if (is.null(cn)) cn <- as.character(seq_len(p))
  dimnames(m) <- list(NULL, as.character(cn))

  list(m = m, labels = dn[[1]])
}



#------------------------------------------------------------------------------
# `y`'s rows in `x`'s sample order: by name when both have names, else in
# the same order. Returns the indices into y's rows, or NULL for as they
# are.
#------------------------------------------------------------------------------
coin_match <- function (lx, ly, nx, ny) {

  if (!is.null(lx) && !is.null(ly)) {

    if (anyDuplicated(lx)) stop_input('`x` has duplicate sample names.', arg = 'x')
    if (anyDuplicated(ly)) stop_input('`y` has duplicate sample names.', arg = 'y')

    miss_y <- setdiff(lx, ly)
    miss_x <- setdiff(ly, lx)
    if (length(miss_y) || length(miss_x)) {
      which_arg <- if (length(miss_y)) c('y', 'x') else c('x', 'y')
      miss      <- if (length(miss_y)) miss_y else miss_x
      stop_input(
        '`', which_arg[1], '` has no samples named ',
        paste0('"', utils::head(miss, 5), '"', collapse = ', '),
        if (length(miss) > 5) sprintf(', and %d more', length(miss) - 5),
        ', which `', which_arg[2], '` has. Both must have the same samples.',
        arg = which_arg[1] )
    }
    return (match(lx, ly))
  }

  if (nx != ny)
    stop_input('`x` has ', nx, ' samples, but `y` has ', ny, '.', arg = 'y')
  NULL
}


# Input `s` with its samples in the order `idx` (NULL: unchanged).
coin_rows <- function (s, idx) {
  if (is.null(idx)) return (s)
  if (!is.null(s[['m']]))  s[['m']]  <- s[['m']][idx, , drop = FALSE]
  if (!is.null(s[['d2']])) s[['d2']] <- s[['d2']][idx, idx, drop = FALSE]
  s$labels <- s$labels[idx]
  s
}


# The samples' weights of a table analysed by CA: their shares of its
# total. Negative values, and samples or tables with nothing in them,
# are errors.
coin_ca_weights <- function (s, arg) {
  a <- paste0('`', arg, '`')
  if (any(s[['m']] < 0))
    stop_input(
      a, ' has negative values, which correspondence analysis (`', arg,
      "_method = 'ca'`) cannot take.", arg = arg )
  r <- core_row_sums(s[['m']])
  if (any(r == 0)) {
    idx <- which(r == 0)
    nm  <- if (is.null(s$labels)) idx else s$labels[idx]
    stop_input(
      a, ' has ', length(idx), ' sample', if (length(idx) > 1) 's',
      ' with no observations (all zero), which correspondence analysis cannot place: ',
      name_list(nm), '. Remove ', if (length(idx) > 1) 'them' else 'it', ' first.',
      arg = arg )
  }
  r / core_sum(r)
}


# `v` (a vector) padded with zeros to length k, or its first k values.
coin_pad <- function (v, k) c(v, rep(0, max(0, k - length(v))))[seq_len(k)]



#------------------------------------------------------------------------------
# Input `s` analysed with the samples' weights `w`: a factor of its
# weighted cross-product matrix, as list(
#   f    = the n x r factor U d, with f f' = D^1/2 X Q X' D^1/2 (r its rank),
#   d    = the r singular values (the analysis's eigenvalues are d^2),
#   load = a function of an r x k matrix R of axes in the factor's basis,
#          giving the axes in the table's columns, Q^-1/2 V R (unit length
#          in Q),
#   cols = the names of those columns ).
#------------------------------------------------------------------------------
coin_factor <- function (s, w, arg) {

  a   <- paste0('`', arg, '`')
  sw  <- sqrt(w)
  tol <- sqrt(.Machine$double.eps)

  none <- function ()
    stop_input(a, ' has no variation: every sample is the same.', arg = arg)

  if (s$method == 'pcoa') {

    # Gower's centring, weighted: G = -1/2 (I - 1 w') D2 (I - w 1').
    d2  <- s[['d2']]
    rw  <- drop(la_matmul(d2, w))
    tot <- core_sum(w * rw)
    g   <- -0.5 * (d2 - outer(rw, rw, '+') + tot)
    e   <- la_eigen(sw * g * rep(sw, each = length(sw)))
    lam <- e$values
    if (!(lam[[1]] > 0)) none()
    keep <- lam > tol * lam[[1]]
    d    <- sqrt(lam[keep])
    u    <- ord_flip(e$vectors[, keep, drop = FALSE])
    r    <- length(d)
    return (list(
      f    = sweep(u, 2, d, '*'),
      d    = d,
      load = function (R) R,
      cols = paste0('PCo', seq_len(r)) ))
  }

  m <- s[['m']]

  if (s$method == 'ca') {
    tot <- core_sum(m)
    pm  <- m / tot
    cw  <- core_col_sums(pm)
    use <- cw > 0
    a_m <- (pm[, use, drop = FALSE] - outer(w, cw[use])) /
           outer(sw, sqrt(cw[use]))
    isq <- 1 / sqrt(cw[use])
    cols <- colnames(m)[use]
  }
  else {
    mu  <- core_col_sums(w * m)
    a_m <- sweep(m, 2, mu)
    const <- apply(m, 2, function (u) all(u == u[[1]]))
    a_m[, const] <- 0
    if (s$method == 'pca_scaled') {
      sdv <- sqrt(core_col_sums(w * a_m^2))
      sdv[const] <- 1
      a_m <- sweep(a_m, 2, sdv, '/')
    }
    a_m  <- sw * a_m
    isq  <- rep(1, ncol(m))
    cols <- colnames(m)
  }

  sv <- la_svd(a_m)
  if (!length(sv$d) || !(sv$d[[1]] > 0)) none()
  keep <- sv$d^2 > tol * sv$d[[1]]^2
  d    <- sv$d[keep]
  u    <- sv$u[, keep, drop = FALSE]
  v    <- sv$v[, keep, drop = FALSE]

  list(
    f    = sweep(u, 2, d, '*'),
    d    = d,
    load = function (R) isq * la_matmul(v, R),
    cols = cols )
}



#------------------------------------------------------------------------------
# The numerators of the RV coefficient of the factors fx and fy (n x rx and
# n x ry), for the observed samples and each permutation of pm (from
# perm_matrix()), in C: by the factors' rx x ry cross-product when that is
# cheaper, else by the n x n cross-product matrices.
#------------------------------------------------------------------------------
coin_rv_num <- function (fx, fy, pm, n, seed, cpus) {

  opts <- as.integer(c(n, pm$n_perm, seed, cpus))

  if (as.double(ncol(fx)) * ncol(fy) <= n / 2)
    .Call(C_coinertia_rv, t(fx), t(fy), NULL, NULL, pm$perms, opts)
  else
    .Call(C_coinertia_rv, NULL, NULL, la_tcrossprod(fx), la_tcrossprod(fy), pm$perms, opts)
}



#------------------------------------------------------------------------------
# print(), as.data.frame() and plot().
#------------------------------------------------------------------------------

print_mieco_coinertia <- function (x, digits = 4L, ...) {

  fmt <- function (v) format(signif(v, digits))
  nx  <- nrow(x$x_loadings)
  ny  <- nrow(x$y_loadings)
  what <- function (method, p) {
    if (method == 'pcoa') sprintf('%d PCoA axes', p)
    else sprintf('%d column%s (%s)', p, if (p == 1) '' else 's', COINERTIA_METHODS[[method]])
  }

  cat(sprintf('%s: %d samples\n', mieco_title(x), x$n))
  cat(sprintf('x: %s; y: %s\n', what(x$x_method, nx), what(x$y_method, ny)))
  cat(sprintf('RV coefficient: %s', fmt(x$rv)))
  t <- x$test
  if (!is.null(t))
    cat(sprintf(', p = %s (%d permutations), z = %s',
                format.pval(t$p_value, digits = 3L), t$n_perm, fmt(t$z)))
  cat('\n')
  cat(sprintf('Total co-inertia: %s, over %d axes\n\n', fmt(sum(x$eig)), length(x$eig)))

  tab <- x$axes
  for (nm in names(tab)[-1]) tab[[nm]] <- signif(tab[[nm]], digits)
  print(tab, row.names = FALSE)

  invisible(x)
}


as_data_frame_mieco_coinertia <- function (x, part = 'axes', ...) {
  v <- unclass(mieco_plain(x))
  switch(
    part,
    axes       = v$axes,
    x_scores   = id_frame(unclass(mieco_plain(v$x_scores)), 'sample'),
    y_scores   = id_frame(unclass(mieco_plain(v$y_scores)), 'sample'),
    x_loadings = id_frame(v$x_loadings, 'feature'),
    y_loadings = id_frame(v$y_loadings, 'feature'),
    test       = as.data.frame(v$test) )
}
has_parts_mieco_coinertia <- function (x, part) part != 'test' || !is.null(x$test)



#' Plots of a Co-inertia Analysis
#'
#' `plot()` of a [coinertia()] result draws [plot_scatter()]: the samples on
#' two co-inertia axes, each with an arrow from its place in `x` to its place
#' in `y`, as `ade4`'s plot of `coinertia()` matches them. Both tables'
#' scores are scaled to unit variance (`ade4::coinertia()`'s `mX` and
#' `mY`), so short arrows are samples on which the two tables agree.
#' [plot_null()] draws the RV test's permuted values (see [test_plots]).
#'
#' Each table's scores, with its features' loadings, are an ordination of
#' their own: `plot(res$x_scores)` and `plot(res$y_scores)` draw them as
#' biplots, and [plot_rank()] their loadings on one axis (see
#' [ord_plots]).
#'
#' @section Arguments:
#' Given to `plot()` or to the `plot_*()` function, after `x`:
#'
#' * `groups`, `data`, `axes`, `legend`, `col`, `pch`, `ellipses`,
#'   `conf_level`, `hulls`, `spiders`, `fill`: As for an ordination (see
#'   [ord_plots]), for the samples' places in `x`.
#' * `target`: Whether to draw an arrow from each sample's place in `x` to
#'   its place in `y`. Default: `TRUE`; without them, the samples' places in
#'   `x` alone are drawn.
#' * `...`: Passed on to [graphics::plot.default()], such as `main`, `sub`
#'   or `xlim`; and `caption`, which replaces the caption.
#'
#' @details
#' The title names both inputs when both have titles (such as two distance
#' matrices); the subtitle gives the RV coefficient and, with a test, its
#' p-value.
#'
#' @return `x`, invisibly.
#'
#' @seealso [coinertia()], [mieco_plots]
#'
#' @name coinertia_plots
#' @examples
#'     set.seed(1)
#'     taxa  <- matrix(rpois(30 * 12, 10), 30, 12,
#'                     dimnames = list(paste0('S', 1:30), paste0('taxon', 1:12)))
#'     metab <- matrix(rnorm(30 * 5), 30, 5,
#'                     dimnames = list(paste0('S', 1:30), paste0('m', 1:5)))
#'     metab[, 1] <- metab[, 1] + taxa[, 1] / 3
#'
#'     res <- coinertia(normalize(taxa, 'clr'), metab, y_method = 'pca_scaled')
#'     plot(res, groups = rep(c('a', 'b'), 15))
#'     plot_null(res)
NULL


# Draws a coinertia() result: plot_scatter() (the samples, x to y, with an
# ordination's arguments), or plot_null() (the RV test).
# The panels of a split result: the arguments of its scatter, as an
# ordination's; and its chart, a row per level (?test_plots).
split_args_mieco_coinertia <- function (x, levels, args) {
  attr(x, 'fits') <- lapply(attr(x, 'fits', exact = TRUE), function (f) f$x_scores)
  split_args_mieco_ord(x, levels, args)
}
plot_combined_mieco_coinertia <- function (x, ...) plot_combined_mieco_test(x, ...)

plot_mieco_coinertia <- function (
    x, type = c('scatter', 'null'), groups = NULL, data = NULL, axes = c(1, 2),
    target = TRUE, legend = 'right', col = NULL, pch = NULL, ellipses = 'none',
    conf_level = 0.95, hulls = FALSE, spiders = FALSE, fill = 0, ... ) {

  type <- test_plot_type(type, c('scatter', 'null'))
  if (type == 'null') {
    if (is.null(x$test))
      stop_input('There is no RV test to plot: run coinertia() with `permutations` above 0.', arg = 'x')
    test <- x$test
    test['p_adjusted'] <- list(x$p_adjusted)  # (of a split, over the levels)
    do.call(test_plot_null, c(list(test), null_plot_args(col, axes), list(...)))
    return (invisible(x))
  }
  if (!isTRUE(target) && !isFALSE(target))
    stop_input('`target` must be TRUE or FALSE.', arg = 'target')

  # Both tables' scores at unit variance (with the samples' weights).
  sx <- x$x_scores
  sy <- x$y_scores
  w  <- coin_weights(x)
  nrm <- function (s) {
    m <- unclass(mieco_plain(s))
    attributes(m) <- attributes(s)[c('dim', 'dimnames')]
    sweep(m, 2, sqrt(colSums(w * m^2)), '/')
  }
  mx <- nrm(sx)
  my <- nrm(sy)

  ord <- ord_result(
    mx, 'coinertia', rownames(mx), cols = colnames(mx),
    eig = attr(sx, 'eig'), prop = attr(sx, 'prop'), target = if (target) my, unit_variance = TRUE )

  sub <- sprintf('RV = %s', plot_num(x$rv))
  if (!is.null(x$test)) {
    panel_shows_p()
    sub <- sprintf('%s, p = %s', sub, plot_p(x$p_adjusted %||% x$test$p_value))  # (of a split, over the levels)
  }

  # The defaults, which the user's own `main` and `sub` replace. (Given to
  # plot_route() itself, so that the margins are sized for them; the
  # caption is ord_caption()'s.)
  args <- utils::modifyList(list(main = mieco_title(x), sub = sub), list(...))
  do.call(plot_route, c(
    list(
      'scatter', ord, groups = groups, data = data, axes = axes, legend = legend, col = col,
      pch = pch, ellipses = ellipses, conf_level = conf_level, hulls = hulls,
      spiders = spiders, fill = fill ),
    args ))

  invisible(x)
}


# The samples' weights of a coinertia() result, from its scores: those
# for which the scores from x and from y have the covariances stored.
# (Uniform unless one table was analysed by CA, whose weights are its
# samples' shares; kept in the x scores' attribute `weights`.)
coin_weights <- function (x) {
  w <- attr(x$x_scores, 'weights', exact = TRUE)
  if (is.null(w)) rep(1 / x$n, x$n) else unname(w)
}
