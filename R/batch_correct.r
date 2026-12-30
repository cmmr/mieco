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
#'        With [mieco_key_defaults] on, a moxi file's `batch_key` when not
#'        given.
#'
#' @param formula  A one-sided formula over the columns of `data` naming the covariates
#'        whose effects are **kept**, such as `~ disease + age`. See
#'        [mieco_formula] for what a formula may hold. Default `NULL`: none.
#'        `percentile_norm` keeps none, and refuses one.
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
  native_fn('batch_correct')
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


# The covariates of `formula`: an n x q model matrix without the intercept
# (treatment contrasts, an ordered factor's too; text as factors with levels
# sorted by code point), the core's (R/formula.r). A correction returns every
# sample, so a missing value is an error: an exception to ?mieco_missing.
batch_covariates <- function (formula, data, idx, n) {

  if (is.null(formula)) return (matrix(0, n, 0))
  if (is.null(formula_text(formula)))
    stop_input('`formula` must be a one-sided formula, such as `~ disease + age`.', arg = 'formula')

  X <- formula_call(
    'batch_covariates', formula = formula_text(formula), data = data, rows = as.integer(idx) - 1L,
    row_names = if (!is.null(data) && .row_names_info(data) > 0) rownames(data) )$x
  if (!ncol(X)) return (matrix(0, n, 0))
  attributes(X) <- list(dim = dim(X), dimnames = list(NULL, colnames(X)))
  X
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
plot_mieco_batch <- function (x, type = c('shrinkage', 'means'), legend = 'right', ...) drawn_by_core()
