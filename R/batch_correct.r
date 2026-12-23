# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


# Batch correction: the batch_correct() wrapper, and what mmuphin(),
# combat(), combat_seq(), conqur() and percentile_norm() share.
#
#   BATCH_CORRECTIONS   Facts about each method, keyed by `method` (the id):
#                       its display name (plot titles), its aliases for
#                       batch_correct(), and what the "means" plot shows.
#   batch_correct(), list_batch_corrections(), match_batch_correction()
#   batch_input()       Checks `counts`, `margin` and `cpus`.
#   batch_design()      `batch`, `formula` and `data`: the batch codes and
#                       the design (batch indicators, then covariates).
#   batch_result()      The corrected table, with its attributes.
#   print_mieco_batch() and plot_mieco_batch(): the printout and plots of
#                       a result of kind 'batch'.
BATCH_CORRECTIONS <- local({

  df <- read.table(
    header           = TRUE,
    sep              = ",",
    quote            = "",
    strip.white      = TRUE,
    stringsAsFactors = FALSE,
    na.strings       = "",
    text             = "
      name,                       id,         means,              alt_ids
      MMUPHin Batch Correction,   mmuphin,    relative abundance, zicombat adjustbatch
      ComBat,                     combat,     value,
      ComBat-seq,                 combat_seq, count,              combatseq
      ConQuR,                     conqur,     count,              conditionalquantileregression
      Percentile Normalization,   percentile_norm, percentile,    percentilenormalization percnorm
  " )

  return (df)
})



#' Batch Correction
#'
#' Removes batch effects (study, sequencing run, extraction kit) from a
#' table, while keeping the effects of named covariates. Runs any of
#' mieco's batch correction methods by name, as [replace_zeros()] does for
#' zero replacements.
#'
#' @param counts  The table to correct (samples \eqn{\times} features), or
#'        any of the objects listed under **Input Types**: counts for
#'        `mmuphin`, `combat_seq` and `conqur`; continuous values (or counts
#'        with `norm`) for `combat`; any non-negative abundances for
#'        `percentile_norm`.
#'
#' @param method  The name of a batch correction method: `"mmuphin"`,
#'        `"combat"`, `"combat_seq"`, `"conqur"` or `"percentile_norm"`. Flexible matching is
#'        supported (see below). Programmatic access via
#'        `list_batch_corrections()`. Required: there is no default.
#'
#' @param batch  The batch of each sample: one value per sample (matched to
#'        the samples by name when both are named), or the name of a column
#'        of `data`. `NULL` is an error, except for `percentile_norm`, whose
#'        samples are then one batch.
#'
#' @param formula  A one-sided formula over the columns of `data` naming the
#'        covariates whose effects are **kept**, such as `~ disease + age`.
#'        Default `NULL`: none. `percentile_norm` keeps none, and refuses
#'        one.
#'
#' @param data  A data.frame of sample metadata, with the columns that
#'        `batch` and `formula` name. Rows are matched to the samples by
#'        name, or else by position.
#'        A missing value (`NA`) in a variable the call uses is an error, not
#'        left out: see [mieco_missing].
#'
#' @param ...  Further arguments for the method's function, such as
#'        `margin`, `cpus`, [combat()]'s `norm`, [conqur()]'s
#'        `ref_batch`, or [percentile_norm()]'s `groups` and `control`
#'        (required). Each method keeps its own defaults.
#'
#' @return The method's result: the corrected table, a mieco result of
#'   kind `batch` (see [mieco]), with the method's attributes.
#'   `batch_correct(counts, 'conqur', batch, ...)` is the same as
#'   `conqur(counts, batch, ...)`.
#'
#' @details
#' **List of Batch Correction Methods**
#'
#' | Option / Function Name | Method Name                                |
#' | :--------------------- | :----------------------------------------- |
#' | `mmuphin`              | MMUPHin's zero-inflated empirical Bayes ([mmuphin()]) |
#' | `combat`               | ComBat, for continuous values ([combat()]) |
#' | `combat_seq`           | ComBat-seq, negative binomial ([combat_seq()]) |
#' | `conqur`               | ConQuR, conditional quantile regression ([conqur()]) |
#' | `percentile_norm`      | Percentiles of each batch's controls, for case-control studies ([percentile_norm()]) |
#'
#' `mmuphin` and `conqur` were designed for zero-inflated microbiome counts;
#' `combat` for continuous, roughly normal values (log intensities, clr
#' values); `combat_seq` for RNA-seq counts. Covariates that differ between
#' batches must be named in `formula`, or their effects are removed with the
#' batches'. Corrected tables are for exploration and pooled analyses
#' (ordination, PERMANOVA, prediction); differential abundance across
#' batches is better tested with batch as a covariate. `percentile_norm`
#' fits no model: it turns each case-control study's values into
#' percentiles of its own controls, for a pooled rank test of cases
#' against controls.
#'
#' **Flexible name matching**
#'
#' Case insensitive and partial matching, ignoring anything but letters.
#' E.g. `method = 'ComBat-seq'` or `'combatseq'` selects `combat_seq`.
#' MMUPHin's function name `'adjust_batch'` and `'zicombat'` select
#' `mmuphin`; `'conditional quantile regression'` selects `conqur`;
#' `'percnorm'` selects `percentile_norm`.
#'
#' Finished code should always use the full primary option name to avoid
#' ambiguity with future additions to the list of methods.
#'
#' **Same names in other packages**
#'
#' None known.
#'
#' @inheritSection documentation Input Types
#'
#' @seealso [mmuphin()], [combat()], [combat_seq()],
#'   [conqur()], [percentile_norm()], [list_batch_corrections()]; [batch_plots].
#'
#' @export
#' @examples
#'     set.seed(1)
#'     counts <- matrix(
#'       rpois(20 * 30, 20), 20, 30,
#'       dimnames = list(paste0('S', 1:20), paste0('F', 1:30)) )
#'     batch <- rep(c('run1', 'run2'), each = 10)
#'     counts[11:20, 1:10] <- counts[11:20, 1:10] * 3
#'
#'     x <- batch_correct(counts, 'mmuphin', batch)
#'     x
#'
#'     # Every method, and its batch R^2 after.
#'     sapply(c('mmuphin', 'combat_seq', 'conqur'), function (m) {
#'       y <- batch_correct(counts, m, batch)
#'       permanova(bray(y), batch)$r2[[1]]
#'     })
batch_correct <- function (counts, method, batch = NULL, formula = NULL, data = NULL, ...) {
  mieco_begin('batch_correct')

  if (missing(method))
    stop_input(
      '`method` is required: the batch correction method, one of ',
      paste(collapse = ', ', sort(BATCH_CORRECTIONS$id)), '.', arg = 'method' )

  method <- match_batch_correction(method)

  # percentile_norm() keeps no covariates: it takes no `formula`.
  takes_formula <- 'formula' %in% method$params
  if (!takes_formula && !is.null(formula))
    stop_input(
      '`formula` is not used by ', method$name, ' (`method = "', method$id,
      '"`), which keeps no covariates: leave it out.', arg = 'formula' )

  # quote(counts), so that a large table isn't copied into the call.
  do.call(
    method$func,
    c(list(quote(counts), batch = quote(batch)),
      if (takes_formula) list(formula = quote(formula)),
      list(data = quote(data)), list(...)) )
}



#' Find and Browse Batch Correction Methods
#'
#' Programmatic access to the list of batch correction methods that
#' [batch_correct()] runs, and their associated functions.
#'
#' @param method   The name of a batch correction method to search for.
#'        Supports partial matching. All non-alpha characters are ignored.
#'
#' @param val   Sets the return value for this function call. See "Value"
#'        section below. Default: `"data.frame"`
#'
#' @param nm   What value to use for the names of the returned object.
#'        Default is `"id"` when `val` is `"list"` or `"func"`, otherwise the
#'        default is `NA` (no name).
#'
#' @return
#' **`match_batch_correction()`**
#'
#' A `list` with the following elements.
#' * `name` : Method name, e.g. `"ComBat-seq"`
#' * `id` : Method ID, e.g. `"combat_seq"`
#' * `means` : What [plot_means()] shows (see [batch_plots]).
#' * `func` : The function for this method, e.g. `mieco::combat_seq`
#' * `params` : Formal args for `func`.
#' * `design`, `seed`, `tree`, `added` : As in [list_methods()]
#'
#' **`list_batch_corrections()`**
#'
#' The returned object's type and values are controlled with the `val` and
#' `nm` arguments.
#' * `val = "data.frame"` : The data.frame from which the below options are sourced.
#' * `val = "list"` : A list of objects as returned by `match_batch_correction()` (above).
#' * `val = "func"` : A list of functions.
#' * `val = "id"` : A character vector of method IDs.
#' * `val = "name"` : A character vector of method names.
#'
#' If `nm` is set, then the names of the vector or list will be the method
#' ID (`nm="id"`) or name (`nm="name"`). When `val="data.frame"`, the names
#' will be applied to the `rownames()` property of the `data.frame`.
#'
#' @rdname batch_corrections
#' @export
#' @examples
#'     # A data.frame of all available methods.
#'     list_batch_corrections()
#'
#'     # Find the method for MMUPHin's adjust_batch().
#'     match_batch_correction('adjust_batch')$id
list_batch_corrections <- function (
    val = c('data.frame', 'list', 'func', 'id', 'name'),
    nm  = c(NA, 'id', 'name') ) {

  val <- match.arg(val)

  if (missing(nm)) { nm <- ifelse(val %in% c('list', 'func'), 'id', NA) }
  else             { nm <- match.arg(nm)                                }

  df <- BATCH_CORRECTIONS

  if (val == 'data.frame') {
    df <- registry_table(df, '', 'batch', wrapper = 'batch_correct')
    if (!is.na(nm)) rownames(df) <- df[[nm]]
    return (df)
  }

  if (val == 'list') {
    result <- lapply(df$id, function (id) batch_correction_info(df[df$id == id,]))
    if (!is.na(nm)) names(result) <- df[[nm]]
    return (result)
  }

  if (val == 'func') {
    result <- mget(df$id, ENV)
    names(result) <- if (is.na(nm)) NULL else df[[nm]]
    return (result)
  }

  result <- df[[val]]
  if (!is.na(nm)) names(result) <- df[[nm]]
  return (result)
}


#' @rdname batch_corrections
#' @export
#'
match_batch_correction <- function (method) {

  if (!is.character(method)) stop_input('`method` must be a character vector', arg = 'method')
  if (length(method) != 1)   stop_input('`method` must be length 1', arg = 'method')
  if (is.na(method))         stop_input('`method` must not be NA', arg = 'method')

  df <- BATCH_CORRECTIONS

  # Exact match
  if (method %in% df$id)
    return (batch_correction_info(df[df$id == method,]))

  # Use partial matching
  needle <- gsub('[^a-z]', '', tolower(method))
  if (nchar(needle) == 0) stop_input('`method` must contain alphabetic characters', arg = 'method')

  match <- match_name(needle, 'BATCH_CORRECTIONS', df$id)

  if (length(match) > 1) stop_input(
    '`method = "', method, '"` matches multiple options: ',
    paste(collapse = ', ', sort(match)), arg = 'method' )

  if (length(match) == 0) stop_input(
    '`method = "', method, '"` does not match any option: ',
    paste(collapse = ', ', sort(df$id)), arg = 'method' )

  batch_correction_info(df[df$id == match,])
}


# One row of BATCH_CORRECTIONS as a list, with the method's function
# (batch_<id>) and its args.
batch_correction_info <- function (row) {
  info         <- as.list(row)
  info$alt_ids <- NULL
  info$func    <- get(info$id, ENV)
  info$params  <- names(formals(info$func))
  registry_info(info, 'batch')
}


# The display name of a batch correction method, or NULL.
batch_method_name <- function (method) {
  if (!is.character(method) || length(method) != 1) return (NULL)
  i <- match(method, BATCH_CORRECTIONS$id)
  if (is.na(i)) NULL else BATCH_CORRECTIONS$name[[i]]
}



#------------------------------------------------------------------------------
# Checks the caller's `counts`, `margin` and `cpus` (as validate_*() do, in
# the caller's environment), and that the steps `steps` may follow what
# `counts` recorded (?mieco_norm; 'batch' may follow anything, but combat()'s
# `norm` may not). `nonneg`: refuse negative values. Returns
# list(counts, margin, n, D, labels (samples' names or NULL), features
# (names or NULL), dn (counts' dimnames), vals (the stored values)).
#------------------------------------------------------------------------------
batch_input <- function (env = parent.frame(), nonneg = TRUE, steps = 'batch') {

  validate_counts(env)
  norm_gate(norm_record(env$counts), steps)
  validate_margin(env)
  validate_cpus(env)

  counts <- env$counts
  if (is.logical(counts) && is.matrix(counts)) {
    storage.mode(counts) <- 'double'
    env$counts <- counts
  }

  vals <- stored_values(counts)
  if (!is.numeric(vals))
    stop_input('`counts` must be numeric.', arg = 'counts')
  if (!all(is.finite(vals)))
    stop_input('`counts` must not contain NA, NaN, or infinite values.', arg = 'counts')
  if (nonneg && any(vals < 0))
    stop_input('`counts` must not contain negative values.', arg = 'counts')

  margin <- env$margin
  pkg    <- get_matrix_package(counts)
  dims   <- switch(pkg, base = dim(counts), slam = c(counts$nrow, counts$ncol), Matrix = counts@Dim)
  dn     <- switch(pkg, base = dimnames(counts), slam = counts$dimnames, Matrix = counts@Dimnames)
  if (is.null(dn)) dn <- list(NULL, NULL)

  list(
    counts   = counts,
    margin   = margin,
    n        = as.integer(dims[[margin]]),
    D        = as.integer(dims[[3L - margin]]),
    labels   = if (length(dn[[margin]])) as.character(dn[[margin]]),
    features = if (length(dn[[3L - margin]])) as.character(dn[[3L - margin]]),
    dn       = dn,
    vals     = vals,
    sparse   = pkg != 'base' && length(vals) < prod(as.double(dims)) )
}



#------------------------------------------------------------------------------
# `batch`, `formula` and `data`, by mieco's per-sample rules.
#
#   batch     One value per sample, or the name of a column of `data`.
#   formula   NULL, or a one-sided formula over `data` naming the covariates
#             whose effects are kept.
#   data      NULL, or a data.frame of sample metadata (rows matched to the
#             samples by name, else by position).
#   info      batch_input()'s result.
#   min_size  The fewest samples a batch may have.
#   min_batches  The fewest batches (percentile_norm() takes one).
#
# Returns list(batch (a factor, one value per sample), levels, codes
# (0-based), sizes, mod (n x q covariates, no intercept), X (n x (B + q):
# the batch indicators, then mod)).
#------------------------------------------------------------------------------
batch_design <- function (batch, formula, data, info, min_size = 2L, min_batches = 2L) {

  n      <- info$n
  labels <- info$labels

  if (is.null(batch))
    stop_input('`batch` is required: the batch of each sample, or the name of a column of `data`.', arg = 'batch')

  idx <- NULL
  if (!is.null(data)) {
    if (!is.data.frame(data) && !is.matrix(data))
      stop_input('`data` must be a data.frame of sample metadata.', arg = 'data')
    data <- as.data.frame(data, stringsAsFactors = FALSE)
    rn   <- if (.row_names_info(data) > 0) rownames(data) else NULL
    idx  <- match_rows(labels, n, rn, nrow(data), ref = '`counts`')
  }


  #--------------------------------------------------------
  # The batches: a factor's levels in order, other values
  # sorted.
  #--------------------------------------------------------
  b <- per_sample(batch, 'batch', data, idx, labels, n, ref = '`counts`')
  # An exception to ?mieco_missing: a correction returns every sample.
  if (anyNA(b)) {
    bad <- if (is.null(labels)) which(is.na(b)) else labels[is.na(b)]
    stop_input(
      '`batch` has missing values (NA) for ', length(bad), ' sample',
      if (length(bad) > 1) 's', ': ', name_list(bad), '. A batch correction ',
      'returns every sample of `counts`, so it doesn\'t leave samples out: ',
      'give each sample a batch, or remove those samples first.',
      arg = 'batch', samples = bad, columns = if (is.character(batch) && length(batch) == 1L) batch,
      class = 'mieco_na_error' )
  }
  fac <- if (is.factor(b)) droplevels(b)
         else factor(as.character(b), levels = as.character(sort(unique(b), method = 'radix')))

  lev <- levels(fac)
  B   <- length(lev)
  if (B < min_batches)
    stop_input('`batch` must have at least two batches; it has one: ', name_list(lev), '.', arg = 'batch')

  sizes <- tabulate(fac, B)
  small <- lev[sizes < min_size]
  if (length(small))
    stop_input(
      'Each batch needs at least ', min_size, ' samples; ',
      if (length(small) == 1) 'this one has' else 'these have', ' fewer: ',
      name_list(small), '.', arg = 'batch' )

  codes <- as.integer(fac) - 1L
  bmod  <- matrix(0, n, B, dimnames = list(NULL, lev))
  bmod[cbind(seq_len(n), codes + 1L)] <- 1


  #--------------------------------------------------------
  # The covariates, and confounding.
  #--------------------------------------------------------
  mod <- batch_covariates(formula, data, idx, n)

  if (ncol(mod) && qr(mod)$rank < ncol(mod))
    stop_input(
      'The covariates in `formula` are confounded: some of their columns are ',
      'combinations of the others. Remove one or more of them.', arg = 'formula' )

  if (ncol(mod) && qr(cbind(bmod, mod))$rank < B + ncol(mod))
    stop_input(
      'Covariates and batch are confounded: a covariate in `formula` is a ',
      'combination of the batch indicators (for example, constant within each ',
      'batch), so its effect can\'t be told apart from the batches\'. Remove it.', arg = 'formula' )

  list(
    batch  = fac,
    levels = lev,
    codes  = codes,
    sizes  = sizes,
    mod    = mod,
    X      = cbind(bmod, mod) )
}


# The covariates of `formula`: an n x q model matrix without the intercept
# (treatment contrasts; characters and logicals as factors with sorted
# levels).
batch_covariates <- function (formula, data, idx, n) {

  if (is.null(formula)) return (matrix(0, n, 0))

  if (is.character(formula) && length(formula) == 1L && !is.na(formula)) {
    f <- formula_lang(formula, data_cols(data))
    if (!is.call(f) || !identical(f[[1]], as.name('~')))
      stop_input(
        '`formula` must be a one-sided formula, such as `~ disease + age`.',
        backtick_hint(formula, data_cols(data)), arg = 'formula' )
    formula <- eval(f)
    environment(formula) <- globalenv()
  }
  if (!inherits(formula, 'formula'))
    stop_input('`formula` must be a one-sided formula, such as `~ disease + age`.', arg = 'formula')
  if (length(formula) == 3L) {
    env     <- environment(formula)
    formula <- formula[-2L]
    environment(formula) <- if (is.null(env)) globalenv() else env
  }

  if (is.null(data))
    stop_input(
      '`formula` needs `data`: a data.frame of sample metadata with the ',
      'variables it names.', arg = 'formula' )
  data <- data[idx, , drop = FALSE]

  tt <- tryCatch(
    stats::terms(formula, data = data),
    error = function (e) stop_input('Invalid `formula`: ', conditionMessage(e), arg = 'formula') )

  vars    <- all.vars(tt)
  missing <- vars[!vars %in% names(data)]
  if (length(missing))
    stop_input('Not found in `data`: ', name_list(missing), backtick_hint(formula, names(data), '.'), arg = 'formula')

  # An exception to ?mieco_missing: a correction returns every sample.
  na <- vars[vapply(data[vars], anyNA, logical(1))]
  if (length(na)) {
    miss <- !stats::complete.cases(data[na])
    bad  <- if (.row_names_info(data) > 0) rownames(data)[miss] else which(miss)  # nocov: data[idx, ] above always has row names
    stop_input(
      'Missing values (NA) in `data` column', if (length(na) > 1) 's', ': ',
      name_list(na), ', for ', length(bad), ' sample', if (length(bad) > 1) 's',
      ': ', name_list(bad), '. A batch correction returns every sample of ',
      '`counts`, so it doesn\'t leave samples out: fill in the covariates, ',
      'leave them out of `formula`, or remove those samples first.',
      arg = 'data', samples = bad, columns = na, class = 'mieco_na_error' )
  }

  inf <- vars[vapply(data[vars], function (v) is.numeric(v) && !all(is.finite(v)), logical(1))]
  if (length(inf))
    stop_input('Infinite values in `data` column', if (length(inf) > 1) 's', ': ',
         name_list(inf), arg = 'formula')

  if (length(attr(tt, 'term.labels')) == 0L) return (matrix(0, n, 0))
  attr(tt, 'intercept') <- 1L

  for (v in vars) {
    x <- data[[v]]
    if (is.factor(x))         data[[v]] <- droplevels(x)
    else if (is.logical(x))   data[[v]] <- factor(x, levels = c(FALSE, TRUE)[c(FALSE, TRUE) %in% x])
    else if (is.character(x)) data[[v]] <- factor(x, levels = sort(unique(x), method = 'radix'))
  }

  mf <- stats::model.frame(tt, data, na.action = stats::na.pass)
  is_fac <- vapply(mf, is.factor, logical(1))
  one    <- names(mf)[is_fac][vapply(mf[is_fac], nlevels, integer(1)) < 2L]
  if (length(one))
    stop_input(
      'A categorical variable in `formula` has a single value, so its effect ',
      'can\'t be told apart from the batches\': ', name_list(one), arg = 'formula' )

  X <- tryCatch(
    stats::model.matrix(tt, mf),
    error = function (e) stop_input('Invalid `formula`: ', conditionMessage(e), arg = 'formula') )
  X <- X[, colnames(X) != '(Intercept)', drop = FALSE]
  attr(X, 'assign') <- attr(X, 'contrasts') <- NULL
  rownames(X) <- NULL
  storage.mode(X) <- 'double'
  X
}



#------------------------------------------------------------------------------
# The corrected table, from the C code's list `res`: dense, in the
# orientation of `counts` with its dimnames, a mieco result of kind 'batch',
# with its attributes (see ?mmuphin, "Value"). Its plots are both batch
# plots, or only "means" when there are no batch effects (ConQuR); its
# record (?mieco_norm) adds `norm` (combat()'s own), then 'batch'.
#
#   res     adjusted (n x D), gamma_hat, gamma_star, delta_hat, delta_star
#           (D x B), means_before, means_after (D x B), overall (D).
#   info    batch_input()'s result.
#   design  batch_design()'s result.
#   method  The method's id.
#   adjusted  D logicals: the features adjusted.
#   attrs   Further attributes (named list), after batch_effects and
#           adjusted, and before the means.
#------------------------------------------------------------------------------
batch_result <- function (
    res, info, design, method, adjusted, attrs = list(), norm = NULL ) {

  # In the orientation of `counts`; an object's (rbiom, ...) with the
  # samples in rows (object_rows()).
  object <- isTRUE(mieco_step()$object)
  out <- res$adjusted
  if (info$margin == 2L && !object) out <- t(out)
  dn <- if (info$margin == 2L && object) rev(info$dn) else info$dn
  dimnames(out) <- if (all(vapply(dn, is.null, logical(1)))) NULL else dn

  D     <- info$D
  lev   <- design$levels
  B     <- length(lev)
  feats <- if (is.null(info$features)) seq_len(D) else info$features

  effects <- if (!is.null(res$gamma_hat)) data.frame(
    feature    = rep(feats, B),
    batch      = factor(rep(lev, each = D), levels = lev),
    gamma_hat  = as.vector(res$gamma_hat),
    gamma_star = as.vector(res$gamma_star),
    delta_hat  = as.vector(res$delta_hat),
    delta_star = as.vector(res$delta_star),
    stringsAsFactors = FALSE )
  if (!is.null(effects))
    for (k in 3:6) effects[[k]][is.nan(effects[[k]])] <- NA_real_

  names(adjusted) <- info$features

  dn2 <- list(info$features, lev)
  m0  <- matrix(res$means_before, D, B, dimnames = dn2)
  m1  <- matrix(res$means_after,  D, B, dimnames = dn2)
  ov  <- res$overall
  names(ov) <- info$features

  attr(out, 'method')        <- method
  if (!is.null(effects)) attr(out, 'batch_effects') <- effects
  attr(out, 'adjusted')      <- adjusted
  for (nm in names(attrs)) attr(out, nm) <- attrs[[nm]]
  attr(out, 'batch_means')          <- m0
  attr(out, 'batch_means_adjusted') <- m1
  attr(out, 'overall_means')        <- ov
  new_mieco(
    out, 'batch', base = c('matrix', 'array'),
    plots = if (is.null(effects)) 'means' else c('shrinkage', 'means'),
    norm  = c(norm, 'batch') )
}


# `tol` and `max_iters`, checked.
batch_iter_args <- function (tol, max_iters) {
  if (!is.numeric(tol) || length(tol) != 1 || is.na(tol) || !(tol > 0) || !is.finite(tol))
    stop_input('`tol` must be a single positive number.', arg = 'tol')
  if (!is.numeric(max_iters) || length(max_iters) != 1 || is.na(max_iters) ||
      max_iters < 1 || max_iters %% 1 != 0 || max_iters > .Machine$integer.max)
    stop_input('`max_iters` must be a single positive integer.', arg = 'max_iters')
  list(tol = as.double(tol), max_iters = as.integer(max_iters))
}


# TRUE or FALSE, for `arg`.
batch_flag <- function (v, arg) {
  if (!is.logical(v) || length(v) != 1 || is.na(v))
    stop_input('`', arg, '` must be TRUE or FALSE.', arg = arg)
  v
}



#------------------------------------------------------------------------------
# Printing and plotting.
#------------------------------------------------------------------------------

# Arithmetic gives plain values; as.matrix() the corrected table alone.
after_math_mieco_batch <- function (res) math_plain(res)
as_matrix_mieco_batch  <- function (x, ...) math_plain(x)

print_mieco_batch <- function (x, n = NULL, width = NULL, digits = 3L, ...) {

  att <- attributes(x)
  sym <- print_sym()
  adj <- att$adjusted

  # Samples are rows unless the features' names (or number) say otherwise.
  rows_are_features <- if (!is.null(names(adj)) && !is.null(rownames(x)) &&
                           identical(rownames(x), names(adj)) &&
                           !identical(colnames(x), names(adj))) TRUE
                       else if (is.null(names(adj))) length(adj) == nrow(x) && length(adj) != ncol(x)
                       else FALSE
  rows <- if (rows_are_features) 'features' else 'samples'
  cols <- if (rows_are_features) 'samples'  else 'features'
  nm   <- batch_method_name(att$method)

  head <- c(
    sprintf('A matrix: %d %s %s %d %s', nrow(x), rows, sym$times, ncol(x), cols),
    if (!is.null(nm)) sprintf('Batch-corrected (%s)', nm),
    if (!is.null(adj)) sprintf('%d of %d features adjusted', sum(adj), length(adj)) )

  m <- unclass(x)
  attributes(m) <- att[c('dim', 'dimnames')]
  df <- as.data.frame(m, stringsAsFactors = FALSE, optional = TRUE)
  if (is.null(colnames(m))) names(df) <- sprintf('[,%d]', seq_len(ncol(m)))

  cat(
    print_table_lines(
      df, head, n = n, width = width, digits = digits, types = FALSE,
      rows = rows, attrs = print_attrs(x, c('dim', 'dimnames', 'class')) ),
    sep = '\n' )
  invisible(x)
}


#' Plots of a Batch Correction
#'
#' `plot()` of a [batch_correct()], [mmuphin()], [combat()] or
#' [combat_seq()] result draws [plot_shrinkage()] by default;
#' [plot_means()] is also available. A [conqur()] or [percentile_norm()]
#' result has only [plot_means()]: neither estimates batch effects. Together they are
#' MMUPHin's diagnostic figure for a corrected table, in base graphics.
#'
#' * [plot_shrinkage()]: each feature's location effect in each batch,
#'   \eqn{\hat\gamma} (x), against its shrunken value \eqn{\gamma^*} (y),
#'   coloured by batch, with the 1:1 line. Points below the line in the
#'   upper right (and above it in the lower left) were pulled towards the
#'   batch's average effect. [combat_seq()]'s effects are on the log scale
#'   of the mean counts, and are shrunk only with `shrink = TRUE` (the
#'   caption says when they are not).
#' * [plot_means()]: for each feature (one vertical line of points per
#'   feature), its mean in each batch (y) against its mean over all samples
#'   (x), before the correction (black) and after (red, just to the right),
#'   with the 1:1 line. A batch effect spreads a feature's batch means away
#'   from the line; the correction draws them together. [mmuphin()]'s
#'   means are of relative abundances; [combat()]'s are of the values it
#'   corrected; [combat_seq()]'s and [conqur()]'s are of counts;
#'   [percentile_norm()]'s are of percentiles, before against the controls
#'   of every batch pooled, after against the batch's own (so its controls'
#'   mean is 50).
#'
#' @section Arguments:
#' Given to `plot()` or to the `plot_*()` function, after `x`:
#'
#' * `legend`: Where to put the legend, outside the plot: `"right"` (the default) or `"bottom"`, or `NULL` (or `FALSE`) for none.
#' * `...`: Passed on to [graphics::plot()], such as `main`, `xlab`, `ylab`,
#'   `log`, `pch`, `cex`, `col` ([plot_shrinkage()]: one colour per batch;
#'   [plot_means()]: before and after).
#'
#' @return `x`, invisibly.
#'
#' @details
#' The plot reads only the attributes stored with the result, so a table
#' taken apart with `[` can't be plotted. The real check of a correction is
#' an ordination coloured by batch, and the PERMANOVA \eqn{R^2} of batch,
#' before and after (see the examples of [mmuphin()]).
#'
#' @seealso [batch_correct()], [mmuphin()], [combat()],
#'   [combat_seq()], [conqur()], [percentile_norm()]; [mieco_plots].
#'
#' @name batch_plots
#' @examples
#'     set.seed(1)
#'     counts <- matrix(rpois(20 * 30, 20), 20, 30)
#'     batch  <- rep(c('run1', 'run2'), each = 10)
#'     counts[11:20, 1:10] <- counts[11:20, 1:10] * 3
#'
#'     x <- mmuphin(counts, batch)
#'     plot(x)
#'     plot(x, type = 'means')
#'     plot_means(x, legend = NULL)
NULL


# Draws a batch correction (see ?batch_plots).
plot_mieco_batch <- function (x, type = c('shrinkage', 'means'), legend = 'right', ...) {

  eff <- attr(x, 'batch_effects', exact = TRUE)
  m0  <- attr(x, 'batch_means', exact = TRUE)
  m1  <- attr(x, 'batch_means_adjusted', exact = TRUE)
  ov  <- attr(x, 'overall_means', exact = TRUE)
  if (is.null(m0) || is.null(m1) || is.null(ov))
    stop_input(
      '`x` has lost the attributes of its correction (parts taken with `[` ',
      'drop them): plot the whole result.', arg = 'x' )

  # ConQuR and percentile normalization estimate no batch effects: their
  # default is the means.
  if (missing(type) && is.null(eff)) type <- 'means'
  type <- test_plot_type(type, c('shrinkage', 'means'))
  pos  <- plot_legend_pos(legend)
  args <- list(...)
  if (type == 'shrinkage' && is.null(eff))
    stop_input(
      'This correction estimates no batch effects (ConQuR matches quantiles), ',
      'so there is nothing to shrink: use type = "means".' )

  method <- attr(x, 'method', exact = TRUE)
  main   <- plot_title(x, batch_method_name(method))
  if (is.null(main)) main <- 'Batch Correction'

  if (type == 'shrinkage') {

    ok  <- !is.na(eff$gamma_hat) & !is.na(eff$gamma_star)
    lev <- levels(eff$batch)
    col <- plot_arg(args, 'col', plot_palette(length(lev)))
    col <- rep_len(col, length(lev))
    cap <- if (isTRUE(attr(x, 'mean_only', exact = TRUE))) 'Locations only (mean_only)'
           else if (any(ok) && identical(eff$gamma_hat[ok], eff$gamma_star[ok])) 'Not shrunk (shrink = FALSE)'
           else NULL
    rng <- range(c(eff$gamma_hat[ok], eff$gamma_star[ok]), finite = TRUE)
    if (!all(is.finite(rng))) rng <- c(-1, 1)

    plot_do(
      graphics::plot, c(list(eff$gamma_hat[ok], eff$gamma_star[ok]), plot_drop(args, 'col')),
      list(
        main = main, caption = cap, type = 'p', las = 1, pch = 16,
        col  = col[as.integer(eff$batch[ok])],
        xlim = rng, ylim = rng,
        xlab = 'Batch location effect (gamma hat)',
        ylab = 'Shrunken (gamma star)' ),
      legend = plot_legend_spec(pos, lev, col = col, pch = 16, title = 'Batch') )
    graphics::abline(0, 1, col = PLOT_MUTED, lty = 2)
  }

  else {

    what <- BATCH_CORRECTIONS$means[match(method, BATCH_CORRECTIONS$id)]
    if (is.na(what)) what <- 'value'
    col  <- plot_arg(args, 'col', c('black', PLOT_HIGHLIGHT))
    col  <- rep_len(col, 2L)
    D    <- length(ov)
    B    <- ncol(m0)
    logx <- grepl('x', plot_arg(args, 'log', ''), fixed = TRUE)
    logy <- grepl('y', plot_arg(args, 'log', ''), fixed = TRUE)

    # MMUPHin draws the adjusted means 1% of the largest overall mean to the
    # right, so that the two sets don't overlap.
    x0 <- ov
    x1 <- if (logx) ov * 1.02 else ov + 0.01 * max(abs(ov[is.finite(ov)]), 0)
    xx <- c(rep(x0, B), rep(x1, B))
    yy <- c(as.vector(m0), as.vector(m1))
    ok <- is.finite(xx) & is.finite(yy)
    if (logx) ok <- ok & xx > 0
    if (logy) ok <- ok & yy > 0

    plot_do(
      graphics::plot, c(list(xx[ok], yy[ok]), plot_drop(args, 'col')),
      list(
        main = main, type = 'n', las = 1,
        caption = if (identical(method, 'percentile_norm'))
          'Original: percentiles against the controls of every batch pooled; adjusted: against the batch\'s own',
        xlab = paste('Overall mean', what),
        ylab = paste('Batch mean', what) ),
      legend = plot_legend_spec(pos, c('Original', 'Adjusted'), col = col, pch = 16) )
    graphics::abline(0, 1, col = PLOT_MUTED, lty = 2)

    for (f in seq_len(D)) {
      for (k in 1:2) {
        xv <- if (k == 1) x0[[f]] else x1[[f]]
        yv <- if (k == 1) m0[f, ] else m1[f, ]
        keep <- is.finite(yv) & is.finite(xv)
        if (logx) keep <- keep & xv > 0
        if (logy) keep <- keep & yv > 0
        if (sum(keep) > 1) graphics::lines(c(xv, xv), range(yv[keep]), col = col[[k]])
      }
    }
    graphics::points(
      xx[ok], yy[ok], col = rep(rep(col, each = D * B))[ok],
      pch = plot_arg(args, 'pch', 16), cex = plot_arg(args, 'cex', 0.7) )
  }

  invisible(x)
}
