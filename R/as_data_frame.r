# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


#' A Result as a Data Frame
#'
#' Every mieco result can be tabled with `as.data.frame()`, in the same
#' way whatever made it, so that a program can show or save any result
#' without knowing its shape.
#'
#' The rules:
#'
#' * What each row is about is in columns, never only in the row names:
#'   `sample` for one row per sample (alpha diversity, log ratios, an
#'   ordination's scores), `feature` for one row per feature, and `item1`
#'   and `item2` for one row per pair (a distance matrix, or associations
#'   between features). Row names are plain row numbers.
#' * A value column is named for what it holds: the metric's ID for alpha
#'   diversity and distances (`"shannon"`, `"bray"`), `"log_ratio"` or
#'   `"balance"`, and so on.
#' * A result made of several tables (a random forest's importances and
#'   its predictions, say) gives its first table by default, and each
#'   other with `part`: `as.data.frame(x, part = "predictions")`. The
#'   parts a function's results can have are in its [mieco_schema()]
#'   entry's `returns$parts` (see **Parts**), and those a result has in
#'   `result_parts(x)`. A table of one row holds a result's single values (such as
#'   a random forest's accuracy).
#' * Count tables ([rarefy()], [normalize()], [batch_correct()] and the
#'   like) are the exception: they stay samples by features, with the
#'   samples as row names, as [as.data.frame()] makes any matrix.
#' * As a column of [data.frame()] or [cbind()] (which call
#'   `as.data.frame(x, optional = TRUE)`), a result of one value per
#'   sample is one column with the samples as row names, as a named vector
#'   would be: `data.frame(shannon = shannon(counts))`.
#'
#' @section Parts:
#'
#' | Kind of result | Parts, the default first |
#' | :--- | :--- |
#' | tests (`test`) | `test`, `table` (with `by`), `pairwise` (with `pairwise = TRUE`), `kernels` ([mirkat()]: each distance matrix) |
#' | ordinations (`ord`) | `scores`, `axes` (eigenvalues; gradient lengths for [dca()]), `loadings`, `biplot`, `fit` (one row: stress, R-squared, [capda()]'s test, ..., of the methods that have them), `cv_error` ([rpca_joint()]), `state_loadings`, `trajectories`, `feature_trajectories` ([ctf()]) |
#' | [assoc_network()] | `nodes`, `edges`, `global` |
#' | [assoc_network_compare()] | `nodes`, `global`, `jaccard`, `clusters`, `edges_x`, `edges_y`, `ari` |
#' | [beta_partition_multi()] | `value`, `draws` (with `n_sites`) |
#' | [hill_extrapolation()] | `size`, `coverage`, `asymptotic`, `info` |
#' | [random_forest()] | `importance`, `predictions`, `performance`, `confusion`, `roc`, `pr` |
#' | [feature_volatility()] | `features`, `means`, `samples`, `predictions`, `performance` |
#' | [volatility()] | `means`, `trajectories`, `global` |
#' | [principal_response_curves()] | `coefficients`, `weights`, `axes`, `test` |
#' | [splsda_tune()] | `error`, `n_features`, `error_class` |
#' | [diablo_tune()] | `error`, `performance`, `n_features`, `error_class` |
#' | [sourcetracker()] | `proportions`, `sd` |
#' | [feast()] | `proportions`, `fit` (each sink's `n_iters`, `converged` and `log_lik`) |
#' | [variation_array()] | `pairs`, `features` |
#' | [varpart_hierarchical()] | `sets`, `commonalities`, `unions` |
#' | [zero_pattern()] | `samples`, `patterns`, `features` |
#' | [distance_decay()] | `fits`, `comparisons` (with groups), `pairs` |
#' | [core_occupancy()] | `features`, `curve` |
#' | [phylo_signal()] | `classes`, `optima` |
#' | [alpha_kruskal()] | `tests`, `pairwise` (with `pairwise = TRUE`) |
#' | [alpha_lm()] | `tests`, `pairwise` (with `pairwise = TRUE`), `means` (with `pairwise`, `at` or `trend`), `random_effects` (with random slopes) |
#' | [alpha_gam()] | `tests` (the parametric coefficients), `smooths`, `pairwise` (with `pairwise = TRUE`), `means`, `curves` |
#' | [alpha_clme()] | `tests`, `means`, `constraints`, `coef` (with covariates) |
#' | [da_lm()] | `tests`, `pairwise` (with `pairwise = TRUE`), `means` (with `pairwise`, `at` or `trend`) |
#' | [limma()], [limma_voom()], [edger()] | `tests`, `f_test` (of all the contrasts together) |
#' | [edger_lrt()] | `tests`, `lr_test` (of all the contrasts together) |
#' | a result made with `split` ([mieco_split]) | those of the same result without it, each with a column for the level (of a result that has one table, it has a name too, such as `tests`, `curves` or `features`), and `levels` |
#' | [coinertia()] | `axes`, `x_scores`, `y_scores`, `x_loadings`, `y_loadings`, `test` (with permutations) |
#' | [stochasticity_ratio()] | `groups`, `pairs`, `bootstrap` and `comparisons` (with `compare`) |
#' | [icamp()] | `pairs`, `groups`, `bins`, `contributions`, `taxa` |
#' | [assembly_processes()] | `pairs`, `proportions` (of each process, overall and in each group) |
#' | [assoc_cohesion()] | `samples`, `connectedness` (of each feature) |
#' | [neutral_model()] | `features`, `fit` (a row per group: the migration rate, its interval, and the fit of each model) |
#'
#' A part that a result doesn't have (a random forest fitted without
#' cross-validation has no `roc`) is an error that names those it has.
#'
#' @param x  A mieco result.
#' @param row.names,optional  As for [as.data.frame()]; `row.names`
#'        replaces the row numbers.
#' @param ...  Passed on.
#' @param part  `NULL` (the default) for the result's first table, or the
#'        name of one of its parts (see **Parts**).
#'
#' @return A data frame.
#'
#' @seealso [mieco] for results, [mieco_kinds].
#'
#' @name as.data.frame.mieco
#' @aliases result_parts
#' @export
#' @examples
#'     as.data.frame(shannon(ex_counts))
#'     head(as.data.frame(bray(ex_counts)))
#'
#'     ord <- pcoa(bray(ex_counts))
#'     as.data.frame(ord)
#'     as.data.frame(ord, part = 'axes')
#'     result_parts(ord)
as.data.frame.mieco <- function (x, row.names = NULL, optional = FALSE, ..., part = NULL) {

  stop_if_data(x)
  parts <- result_parts(x)
  asked <- !is.null(part)
  if (asked) {
    if (!is.character(part) || length(part) != 1L || is.na(part))
      stop_input('`part` must be the name of one of the result\'s tables.', arg = 'part')
    if (!part %in% parts)
      stop_input(
        if (length(parts) > 1L)
          paste0('This result has no part "', part, '". Its parts: ', paste0('"', parts, '"', collapse = ', '), '.')
        else paste0('This result has one table, so it has no part "', part, '": leave `part` out.'),
        arg = 'part' )
  }
  if (is.null(part) && length(parts)) part <- parts[[1L]]

  # A column of data.frame() or cbind(), which ask with `optional = TRUE`:
  # sample values stay one column, as a plain vector's would.
  if (isTRUE(optional) && is.atomic(x) && is.null(dim(x)) && !asked) {
    v <- mieco_plain(x)
    v <- if (is_mieco(x, 'alpha')) alpha_plain(x) else unclass(v)
    attributes(v) <- attributes(v)['names']
    return (as.data.frame(v, row.names = row.names, optional = TRUE))
  }

  f   <- if (is_mieco(x, 'split') && length(parts)) split_part else mieco_method('as_data_frame', x)
  out <- if (!is.null(f)) f(x, part = part, ...)
         else             as.data.frame(mieco_plain(x), optional = optional, ...)

  # Row names are row numbers, apart from a count table's samples.
  if (!is.null(f) || is.data.frame(x)) out <- tidy_rows(out, mieco_kind(x))
  if (!is.null(row.names)) row.names(out) <- row.names
  out
}


# Character row names of a result's table: dropped when a column holds
# them already (or ROW_NAME_COLUMNS says they repeat others), else kept as
# a column (named by ROW_NAME_COLUMNS, or `name`).
ROW_NAME_COLUMNS <- list(varpart = 'fraction', envfit = NA, lefse = NA)

tidy_rows <- function (df, kind) {
  rn <- attr(df, 'row.names')
  if (is.character(rn)) {
    k  <- intersect(kind, names(ROW_NAME_COLUMNS))[1L]
    id <- if (!is.na(k)) ROW_NAME_COLUMNS[[k]] else 'name'
    dup <- any(vapply(df, function (v) identical(as.character(v), rn), logical(1)))
    if (!dup && !is.na(id) && !id %in% names(df))
      df <- cbind(stats::setNames(data.frame(rn, stringsAsFactors = FALSE), id), df)
  }
  rownames(df) <- NULL
  df
}


#' @rdname as.data.frame.mieco
#' @return `result_parts()`: the names of the parts that `x` has, the
#'   default first; `character(0)` for a result of one table.
#' @export
result_parts <- function (x) {
  if (is_mieco(x, 'split') && is.list(attr(x, 'split', exact = TRUE))) return (split_parts(x))
  parts <- kind_parts(mieco_kind(x))
  if (!length(parts)) return (character(0))
  f <- mieco_method('has_parts', x)
  if (is.null(f)) parts else parts[vapply(parts, function (p) isTRUE(f(x, p)), logical(1))]
}


# The parts a result of these kinds can have (the first kind that has
# parts), the default first.
RESULT_PARTS <- list(
  test               = c('test', 'table', 'pairwise', 'kernels'),
  ord                = c('scores', 'axes', 'loadings', 'biplot', 'fit', 'cv_error', 'state_loadings', 'trajectories', 'feature_trajectories'),
  network            = c('nodes', 'edges', 'global'),
  network_compare    = c('nodes', 'global', 'jaccard', 'clusters', 'edges_x', 'edges_y', 'ari'),
  beta_partition_multi = c('value', 'draws'),
  hill_extrapolation = c('size', 'coverage', 'asymptotic', 'info'),
  random_forest      = c('importance', 'predictions', 'performance', 'confusion', 'roc', 'pr'),
  feature_volatility = c('features', 'means', 'samples', 'predictions', 'performance'),
  volatility         = c('means', 'trajectories', 'global'),
  prc                = c('coefficients', 'weights', 'axes', 'test'),
  splsda_tune        = c('error', 'n_features', 'error_class'),
  diablo_tune        = c('error', 'performance', 'n_features', 'error_class'),
  source             = c('proportions', 'sd', 'fit'),
  variation_array    = c('pairs', 'features'),
  varpart_hierarchical = c('sets', 'commonalities', 'unions'),
  zero_pattern       = c('samples', 'patterns', 'features'),
  distance_decay     = c('fits', 'comparisons', 'pairs'),
  core_occupancy     = c('features', 'curve'),
  halla              = c('blocks', 'members', 'associations'),
  phylo_signal       = c('classes', 'optima'),
  alpha_kruskal      = c('tests', 'pairwise'),
  alpha_lm           = c('tests', 'pairwise', 'means', 'random_effects'),
  alpha_gam          = c('tests', 'smooths', 'pairwise', 'means', 'curves'),
  alpha_clme         = c('tests', 'means', 'constraints', 'coef'),
  coinertia          = c('axes', 'x_scores', 'y_scores', 'x_loadings', 'y_loadings', 'test'),
  stochasticity_ratio = c('groups', 'pairs', 'bootstrap', 'comparisons'),
  assembly           = c('pairs', 'proportions'),
  cohesion           = c('samples', 'connectedness'),
  neutral_model      = c('features', 'fit'),
  icamp              = c('pairs', 'groups', 'bins', 'contributions', 'taxa'),
  da_lm              = c('tests', 'pairwise', 'means'),
  limma              = c('tests', 'f_test'),
  limma_voom         = c('tests', 'f_test'),
  edger              = c('tests', 'f_test'),
  edger_lrt          = c('tests', 'lr_test') )

kind_parts <- function (kind) {
  for (k in kind) if (!is.null(RESULT_PARTS[[k]])) return (RESULT_PARTS[[k]])
  character(0)
}



#------------------------------------------------------------------------------
# Helpers.
#------------------------------------------------------------------------------

# A data frame with an id column first, from the row names of `m` (a
# matrix or data frame); NULL row names give positions.
id_frame <- function (m, id) {
  ids <- rownames(m)
  if (is.null(ids) && nrow(m)) ids <- as.character(seq_len(nrow(m)))
  df  <- as.data.frame(m, stringsAsFactors = FALSE, optional = TRUE)
  if (is.matrix(m) && is.null(colnames(m)) && ncol(m)) names(df) <- paste0('V', seq_len(ncol(m)))
  out <- data.frame(id = if (is.null(ids)) character(0) else ids, stringsAsFactors = FALSE)
  names(out) <- id
  out <- if (ncol(df)) cbind(out, df[setdiff(names(df), id)]) else out
  rownames(out) <- NULL
  out
}

# A data frame, with its meaningful row names as a column `id` (unless it
# has that column), and plain row numbers.
plain_rows <- function (df, id) {
  df <- as.data.frame(df, stringsAsFactors = FALSE, optional = TRUE)
  rn <- attr(df, 'row.names')
  if (is.character(rn) && !id %in% names(df)) {
    df <- cbind(stats::setNames(data.frame(rn, stringsAsFactors = FALSE), id), df)
  }
  rownames(df) <- NULL
  df
}

# Single values (a named vector or list) as one row.
one_row <- function (v) {
  v <- as.list(v)
  if (is.null(names(v))) names(v) <- paste0('V', seq_along(v))
  v <- lapply(v, function (e) if (length(e) == 1L) unname(e) else paste(e, collapse = ', '))
  as.data.frame(v, stringsAsFactors = FALSE, optional = TRUE)
}

# A matrix as a long table: one row per cell, with its row and column.
cell_frame <- function (m, row, col, value) {
  rn <- rownames(m) %||% as.character(seq_len(nrow(m)))
  cn <- colnames(m) %||% as.character(seq_len(ncol(m)))
  out <- data.frame(
    rep(rn, times = ncol(m)), rep(cn, each = nrow(m)), as.vector(m),
    stringsAsFactors = FALSE )
  names(out) <- c(row, col, value)
  out
}

# The part `part` of a list result: a data frame (row names as `id`), a
# matrix (with `id`), single values as one row.
list_part <- function (x, part, id = 'name') {
  v <- unclass(mieco_plain(x))[[part]]
  if (is.null(v)) stop_input('This result has no part "', part, '".', arg = 'part')
  if (is.data.frame(v)) return (plain_rows(v, id))
  if (is.matrix(v))     return (id_frame(v, id))
  one_row(v)
}

# Whether a list result holds part `part`.
has_list_part <- function (x, part) {
  v <- unclass(mieco_plain(x))[[part]]
  !is.null(v) && !(is.data.frame(v) && !nrow(v))
}



#------------------------------------------------------------------------------
# One row per sample.
#------------------------------------------------------------------------------

# A named vector of sample values as `sample` and a column `name`.
sample_frame <- function (v, name) {
  ids <- names(v)
  if (is.null(ids)) ids <- as.character(seq_along(v))
  out <- data.frame(sample = ids, value = as.vector(v), stringsAsFactors = FALSE)
  names(out)[[2L]] <- name
  out
}

as_data_frame_mieco_alpha <- function (x, ...) {
  m <- attr(x, 'method', exact = TRUE)
  sample_frame(alpha_plain(x), if (is.character(m) && length(m) == 1L) m else 'value')
}

as_data_frame_mieco_log_ratio <- function (x, ...) {
  m <- attr(x, 'method', exact = TRUE)
  sample_frame(unclass(mieco_plain(x)), if (is.character(m) && length(m) == 1L) m else 'log_ratio')
}

as_data_frame_mieco_zero_pattern <- function (x, part = 'samples', ...) {
  v <- unclass(mieco_plain(x))
  switch(
    part,
    samples  = sample_frame(stats::setNames(as.integer(v), names(v)), 'pattern'),
    patterns = {
      pat <- attr(x, 'patterns', exact = TRUE)
      data.frame(
        pattern       = seq_len(nrow(pat)),
        n_samples     = as.integer(attr(x, 'n_samples', exact = TRUE)),
        n_zeros       = as.integer(rowSums(pat)),
        zero_features = unname(apply(pat, 1L, function (r) paste(colnames(pat)[r], collapse = ', '))),
        stringsAsFactors = FALSE )
    },
    features = {
      z <- attr(x, 'zeros', exact = TRUE)
      data.frame(feature = names(z), zero_fraction = unname(z), stringsAsFactors = FALSE)
    } )
}



#------------------------------------------------------------------------------
# One row per pair.
#------------------------------------------------------------------------------

# A dist as pairs: `item1`, `item2`, then the value named `name`, then any
# other values that the result holds per pair (`p_value`, ...).
pairs_frame <- function (d, name = 'distance', extra = list()) {
  n   <- attr(d, 'Size')
  lab <- attr(d, 'Labels')
  if (is.null(lab)) lab <- as.character(seq_len(n))
  if (n < 2L) {
    out <- data.frame(item1 = character(0), item2 = character(0), value = numeric(0), stringsAsFactors = FALSE)
    names(out)[[3L]] <- name
    return (out)
  }
  j   <- rep(seq_len(n - 1L), (n - 1L):1)
  i   <- unlist(lapply(seq_len(n - 1L), function (k) (k + 1L):n))
  out <- data.frame(item1 = lab[j], item2 = lab[i], value = as.vector(unclass(d)), stringsAsFactors = FALSE)
  names(out)[[3L]] <- name
  for (nm in names(extra)) out[[nm]] <- as.vector(extra[[nm]])
  out
}

as_data_frame_mieco_dist <- function (x, ...) {
  m     <- attr(x, 'method', exact = TRUE)
  name  <- if (is.character(m) && length(m) == 1L && !m %in% c('item1', 'item2')) m else 'distance'
  a     <- attributes(x)
  # (`order` is of the items, of which three have as many as they have pairs.)
  keep  <- setdiff(names(a), c('Size', 'Labels', 'Diag', 'Upper', 'method', 'call', 'order', 'class', '.mieco', name))
  extra <- a[keep]
  extra <- extra[vapply(extra, function (v) is.numeric(v) && is.null(dim(v)) && length(v) == length(x), logical(1))]
  pairs_frame(x, name, extra)
}

as_data_frame_mieco_beta_partition <- function (x, ...) {
  parts <- unclass(mieco_plain(x))
  out   <- pairs_frame(parts[[1L]], names(parts)[[1L]])
  for (nm in names(parts)[-1L]) out[[nm]] <- as.vector(unclass(parts[[nm]]))
  out
}

as_data_frame_mieco_variation_array <- function (x, part = 'pairs', ...) {
  m <- unclass(mieco_plain(x))
  if (part == 'features') {
    v <- attr(x, 'clr_var', exact = TRUE)
    return (data.frame(feature = names(v), clr_variance = unname(v),
                       share = unname(v) / attr(x, 'total_var', exact = TRUE), stringsAsFactors = FALSE))
  }
  n   <- nrow(m)
  lab <- rownames(m) %||% as.character(seq_len(n))
  if (n < 2L) return (data.frame(feature1 = character(0), feature2 = character(0),  # nocov start: variation_array() refuses fewer than 2 features
                                 log_ratio_variance = numeric(0), log_ratio_mean = numeric(0)))  # nocov end
  a   <- rep(seq_len(n - 1L), (n - 1L):1)
  b   <- unlist(lapply(seq_len(n - 1L), function (k) (k + 1L):n))
  # Above the diagonal, the variances; below, the means of
  # log(row / column): the mean of log(feature1 / feature2) is minus m[b, a].
  data.frame(
    feature1 = lab[a], feature2 = lab[b],
    log_ratio_variance = m[cbind(a, b)],
    log_ratio_mean     = -m[cbind(b, a)],
    stringsAsFactors = FALSE )
}



#------------------------------------------------------------------------------
# Single values.
#------------------------------------------------------------------------------

as_data_frame_mieco_nodf <- function (x, ...) one_row(unclass(mieco_plain(x))[names(x)])

as_data_frame_mieco_beta_partition_multi <- function (x, part = 'value', ...) {
  v <- unclass(mieco_plain(x))
  if (part == 'draws') {
    d <- v$draws
    return (cbind(data.frame(draw = seq_len(nrow(d))), as.data.frame(d, optional = TRUE)))
  }
  out <- one_row(v$value)
  if (!is.null(v$mean)) {
    for (nm in names(v$mean)) {
      out[[paste0(nm, '_mean')]] <- unname(v$mean[[nm]])
      out[[paste0(nm, '_sd')]]   <- unname(v$sd[[nm]])
    }
  }
  out
}
has_parts_mieco_beta_partition_multi <- function (x, part) part == 'value' || has_list_part(x, part)

as_data_frame_mieco_methods_text <- function (x, ...) {
  v <- unclass(mieco_plain(x))
  data.frame(key = names(v), text = unname(v), stringsAsFactors = FALSE)
}



#------------------------------------------------------------------------------
# Matrices.
#------------------------------------------------------------------------------

as_data_frame_mieco_ord <- function (x, part = 'scores', ...) {
  switch(
    part,
    scores = ord_scores_frame(x),
    axes   = {
      eig  <- attr(x, 'eig', exact = TRUE)
      prop <- attr(x, 'prop', exact = TRUE)
      k    <- ncol(x)
      out  <- data.frame(
        axis       = colnames(x) %||% as.character(seq_len(k)),
        eigenvalue = if (length(eig) >= k) eig[seq_len(k)] else rep(NA_real_, k),
        proportion = if (length(prop) >= k) prop[seq_len(k)] else rep(NA_real_, k),
        stringsAsFactors = FALSE )
      # dca()'s gradient lengths.
      len  <- attr(x, 'axis_lengths', exact = TRUE)
      if (!is.null(len)) {
        out$dispersion <- unname(attr(x, 'dispersion', exact = TRUE))
        out$length     <- unname(len)
      }
      out
    },
    loadings = ord_loadings_frame(attr(x, 'loadings', exact = TRUE)),
    biplot   = id_frame(attr(x, 'biplot', exact = TRUE), 'variable'),
    fit      = one_row(attributes(x)[ord_fit_names(x)]),
    cv_error = attr(x, 'cv_error', exact = TRUE),
    state_loadings       = ctf_state_frame(x),
    trajectories         = attr(x, 'trajectories', exact = TRUE),
    feature_trajectories = attr(x, 'feature_trajectories', exact = TRUE) )
}
has_parts_mieco_ord <- function (x, part) {
  if (part %in% c('scores', 'axes')) return (TRUE)
  if (part == 'fit') return (length(ord_fit_names(x)) > 0L)
  m <- attr(x, part, exact = TRUE)
  if (part %in% c('cv_error', 'trajectories', 'feature_trajectories')) return (is.data.frame(m))
  is.matrix(m) && nrow(m) > 0L
}

# How well the ordination fits, or separates the groups: the single numbers
# of its method that say so, those it has.
ORD_FIT <- c('stress', 'kl_divergence', 'r_squared', 'adj_r_squared', 'r2x', 'r2y', 'ss', 'rv', 'trace_stat', 'p_value', 'n_perm')
ord_fit_names <- function (x) {
  a  <- attributes(x)
  nm <- intersect(ORD_FIT, names(a))
  # (Without constraints, rda() and cca() explain nothing by them.)
  if (!is.null(a$constrained_eig) && !length(a$constrained_eig)) nm <- setdiff(nm, c('r_squared', 'adj_r_squared'))
  nm[vapply(a[nm], function (v) is.numeric(v) && length(v) == 1L, logical(1))]
}

# An ordination's scores, with a column `test` after the samples when it
# has test samples (rpca_joint()).
ord_scores_frame <- function (x) {
  m    <- unclass(mieco_plain(x))
  test <- attr(x, 'test', exact = TRUE)
  attributes(m) <- attributes(m)[c('dim', 'dimnames')]
  df <- id_frame(m, 'sample')
  if (is.logical(test) && length(test) == nrow(df))
    df <- cbind(df[1L], test = test, df[-1L])
  df
}

# The loadings, with a column `table` after the features when they come
# from several tables (rpca_joint()).
ord_loadings_frame <- function (ld) {
  tab <- attr(ld, 'table', exact = TRUE)
  df  <- id_frame(ld, 'feature')
  if (is.factor(tab) && length(tab) == nrow(df))
    df <- cbind(df[1L], table = as.character(tab), df[-1L], stringsAsFactors = FALSE)
  df
}

as_data_frame_mieco_dbmem <- function (x, ...) id_frame(unclass(mieco_plain(x)), 'sample')

as_data_frame_mieco_source <- function (x, part = 'proportions', ...) {
  if (part == 'sd') return (id_frame(attr(x, 'sd', exact = TRUE), 'sample'))
  if (part == 'fit') {
    m <- unclass(mieco_plain(x))
    out <- data.frame(
      sample    = if (is.null(rownames(m))) as.character(seq_len(nrow(m))) else rownames(m),
      n_iters   = unname(attr(x, 'n_iters', exact = TRUE)),
      converged = unname(attr(x, 'converged', exact = TRUE)),
      log_lik   = unname(attr(x, 'log_lik', exact = TRUE)),
      stringsAsFactors = FALSE )
    return (out)
  }
  m <- unclass(mieco_plain(x))
  attributes(m) <- attributes(m)[c('dim', 'dimnames')]
  id_frame(m, 'sample')
}
has_parts_mieco_source <- function (x, part) switch(
  part,
  proportions = TRUE,
  sd          = is.matrix(attr(x, 'sd', exact = TRUE)),
  fit         = !is.null(attr(x, 'log_lik', exact = TRUE)) )

as_data_frame_mieco_hill_standardize <- function (x, ...) {
  m   <- unclass(mieco_plain(x))
  lo  <- attr(x, 'lower', exact = TRUE)
  hi  <- attr(x, 'upper', exact = TRUE)
  out <- cell_frame(m, 'sample', 'q', 'estimate')
  out$q <- as.numeric(sub('^q', '', out$q))
  out$lower <- if (is.null(lo)) NA_real_ else as.vector(lo)
  out$upper <- if (is.null(hi)) NA_real_ else as.vector(hi)
  for (a in c('depth', 'coverage', 'method')) {
    v <- attr(x, a, exact = TRUE)
    if (length(v) == nrow(m)) out[[a]] <- unname(v)[match(out$sample, rownames(m))]
  }
  out
}



#------------------------------------------------------------------------------
# Results of several tables.
#------------------------------------------------------------------------------

as_data_frame_mieco_test <- function (x, part = 'test', row.names = NULL, optional = FALSE, ...) {
  if (part == 'table') {
    tab <- x$table
    attributes(tab) <- attributes(tab)[c('names', 'row.names', 'class')]
    class(tab) <- 'data.frame'
    tab <- plain_rows(tab, 'term')
    # vegan's and stats' column names, as plain ones.
    nm  <- names(tab)
    map <- c(Df = 'df', SumOfSqs = 'sum_sq', 'Sum Sq' = 'sum_sq', 'Mean Sq' = 'mean_sq',
             MeanSqs = 'mean_sq', R2 = 'r_squared', F = 'f', 'F.Model' = 'f', 'Pr(>F)' = 'p_value',
             'N.Perm' = 'n_perm', Variance = 'variance', 'Pr(>Chi)' = 'p_value')
    hit <- nm %in% names(map)
    nm[hit] <- map[nm[hit]]
    names(tab) <- make.unique(gsub('[^a-z0-9_]+', '_', tolower(nm)))
    tab$term <- gsub('`', '', tab$term, fixed = TRUE)
    return (tab)
  }
  if (part == 'pairwise') return (plain_rows(x$pairwise, 'pair'))
  if (part == 'kernels')  return (plain_rows(x$kernels, 'metric'))
  # One row of the core fields, with the same columns for every test, so
  # that results from different tests can be rbind()-ed.
  data.frame(
    test        = mieco_kind(x)[[1]],
    stat_name   = names(x$statistic),
    statistic   = unname(x$statistic),
    p_value     = x$p_value,
    z           = x$z,
    n_perm      = x$n_perm,
    n_samples   = if (is.null(x$n_samples)) NA_integer_ else x$n_samples,
    stringsAsFactors = FALSE )
}
has_parts_mieco_test <- function (x, part) part == 'test' || is.data.frame(unclass(x)[[part]])

as_data_frame_mieco_network <- function (x, part = 'nodes', ...) list_part(x, part, 'feature')
has_parts_mieco_network <- has_list_part

as_data_frame_mieco_network_compare <- function (x, part = 'nodes', ...) list_part(x, part)
has_parts_mieco_network_compare <- has_list_part

as_data_frame_mieco_hill_extrapolation <- function (x, part = 'size', ...) list_part(x, part, 'sample')
has_parts_mieco_hill_extrapolation <- has_list_part

as_data_frame_mieco_random_forest <- function (x, part = 'importance', ...) {
  if (part == 'confusion') {
    cm <- unclass(mieco_plain(x))$confusion
    return (cell_frame(cm, 'observed', 'predicted', 'n'))
  }
  list_part(x, part, 'feature')
}
has_parts_mieco_random_forest <- has_list_part

as_data_frame_mieco_feature_volatility <- function (x, part = 'features', ...) list_part(x, part, 'feature')
has_parts_mieco_feature_volatility <- has_list_part

as_data_frame_mieco_volatility <- function (x, part = 'means', ...) list_part(x, part)
has_parts_mieco_volatility <- has_list_part

as_data_frame_mieco_prc <- function (x, part = 'coefficients', ...) {
  v <- unclass(mieco_plain(x))
  if (part == 'axes')
    return (data.frame(axis = names(v$eig), eigenvalue = unname(v$eig),
                       proportion = unname(v$prop)[seq_along(v$eig)], stringsAsFactors = FALSE))
  if (part == 'weights') return (id_frame(v$weights, 'feature'))
  list_part(x, part, 'term')
}
has_parts_mieco_prc <- function (x, part) part == 'axes' || has_list_part(x, part)

tune_part <- function (x, part) {
  v <- unclass(mieco_plain(x))
  if (part == 'error_class') {
    m <- v$error_class
    return (cell_frame(m, 'class', 'component', 'error'))
  }
  if (part == 'n_features') {
    nf <- v$n_features
    if (is.list(nf))
      return (do.call(rbind, lapply(names(nf), function (b) data.frame(
        block = b, component = names(nf[[b]]) %||% as.character(seq_along(nf[[b]])),
        n_features = unname(nf[[b]]), stringsAsFactors = FALSE ))))
    return (data.frame(component = names(nf) %||% as.character(seq_along(nf)),
                       n_features = unname(nf), stringsAsFactors = FALSE))
  }
  list_part(x, part)
}
as_data_frame_mieco_splsda_tune <- function (x, part = 'error', ...) tune_part(x, part)
has_parts_mieco_splsda_tune <- has_list_part
as_data_frame_mieco_diablo_tune <- function (x, part = 'error', ...) tune_part(x, part)
has_parts_mieco_diablo_tune <- has_list_part


as_data_frame_mieco_assembly <- function (x, part = 'pairs', ...)
  if (part == 'pairs') as.data.frame(mieco_plain(x)) else attr(x, part, exact = TRUE)
has_parts_mieco_assembly <- function (x, part)
  part == 'pairs' || is.data.frame(attr(x, part, exact = TRUE))

as_data_frame_mieco_cohesion <- function (x, part = 'samples', ...)
  if (part == 'samples') as.data.frame(mieco_plain(x)) else attr(x, part, exact = TRUE)
has_parts_mieco_cohesion <- function (x, part)
  part == 'samples' || is.data.frame(attr(x, part, exact = TRUE))

# The fit of each group's model, a row for each.
NEUTRAL_FIT <- c(
  'n_samples', 'm', 'm_lower', 'm_upper', 'm_se', 'nm', 'n_individuals', 'detection',
  'r_squared', 'rmse', 'aic', 'bic', 'r_squared_binomial', 'rmse_binomial', 'aic_binomial', 'bic_binomial',
  'r_squared_poisson', 'rmse_poisson', 'aic_poisson', 'bic_poisson' )
as_data_frame_mieco_neutral_model <- function (x, part = 'features', ...) {
  if (part == 'features') return (as.data.frame(mieco_plain(x)))
  m   <- attr(x, 'm', exact = TRUE)
  out <- lapply(stats::setNames(nm = NEUTRAL_FIT), function (nm) unname(attr(x, nm, exact = TRUE)))
  data.frame(c(if (!is.null(names(m))) list(group = names(m)), out), stringsAsFactors = FALSE)
}
has_parts_mieco_neutral_model <- function (x, part) part == 'features' || !is.null(attr(x, 'm', exact = TRUE))


#------------------------------------------------------------------------------
# Alpha diversity tests: the result's own table, and those beside it.
#------------------------------------------------------------------------------
as_data_frame_mieco_alpha_test <- function (x, part = 'tests', ...) {
  if (is.null(part) || part == 'tests') as.data.frame(mieco_plain(x)) else attr(x, part, exact = TRUE)
}

has_parts_mieco_alpha_test <- function (x, part)
  part == 'tests' || is.data.frame(attr(x, part, exact = TRUE))


#------------------------------------------------------------------------------
# Differential abundance: the result's own table, and those beside it.
#------------------------------------------------------------------------------
as_data_frame_mieco_da <- function (x, part = 'tests', ...) {
  if (is.null(part) || part == 'tests') as.data.frame(mieco_plain(x)) else attr(x, part, exact = TRUE)
}

has_parts_mieco_da <- function (x, part)
  part == 'tests' || is.data.frame(attr(x, part, exact = TRUE))
