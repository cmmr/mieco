# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit



#' Errors and Warnings mieco Raises
#'
#' Every error that mieco's R code raises is a condition of class
#' `mieco_error`, and most are of the subclass `mieco_input_error`. Other
#' packages and scripts can catch them by class with [tryCatch()] or
#' [withCallingHandlers()], tell a problem with the input apart from a
#' failure of the computation, and re-word a message in their own terms.
#'
#' @details
#'
#' **Errors**
#'
#' | Class | Raised when | Fields |
#' | :---- | :---------- | :----- |
#' | `mieco_error` | Any error from mieco's R code: the parent of the classes below. Alone, the computation failed on input that was valid (a model that didn't converge, memory that couldn't be allocated). | `message` |
#' | `mieco_input_error` | An argument is invalid, or the data can't support the method (too few samples, a single group). | `arg`, `samples`, `columns` |
#' | `mieco_match_error` | The samples of the input and of the metadata (`data`, or a per-sample vector) can't be matched: missing, extra or duplicate names, or different numbers. A `mieco_input_error`. | `arg`, `samples` |
#' | `mieco_na_error` | A missing value (`NA`) where the method can't leave a sample out (see [mieco_missing]). A `mieco_input_error`. | `arg`, `samples`, `columns` |
#'
#' The class vector of an input error is, for example,
#' `c("mieco_na_error", "mieco_input_error", "mieco_error", "error",
#' "condition")`, so `inherits(e, "mieco_input_error")` is `TRUE` for each
#' subclass.
#'
#' Fields, which are `NULL` when they don't apply:
#'
#' * `arg` : The name of the argument at fault, such as `"groups"` or
#'   `"permutations"`, without backticks.
#' * `samples` : The names (or, for unnamed samples, the positions) of the
#'   samples at fault.
#' * `columns` : The columns of `data` at fault.
#'
#' Messages name the argument in backticks, say what is wrong, and, where
#' it isn't plain, what to do. `arg` is set wherever one argument is at
#' fault; it is `NULL` for errors about the data as a whole (too few
#' samples for a method, a design that can't be fitted). Errors from mieco's
#' C code, and from checks of internal arguments that only the tests use,
#' are plain errors, as R's own are.
#'
#' **Warnings**
#'
#' | Class | Raised when | Fields |
#' | :---- | :---------- | :----- |
#' | `mieco_warning` | The parent of mieco's classed warnings. | `message` |
#' | `mieco_na_dropped` | Samples with a missing value in a variable the call uses were left out (see [mieco_missing]). A `mieco_warning`. | `samples`, `columns`, `n_dropped`, `n_used` |
#' | `mieco_sinks_dropped` | Sinks with fewer reads than [sourcetracker()]'s `sink_depth` were left out. A `mieco_warning`. | `samples` |
#' | `mieco_pseudocount` | The counts have zeros and no `pseudocount` was given, so one was chosen: half the smallest value above zero. A `mieco_warning`. | `pseudocount` |
#' | `mieco_default_chosen` | An argument left at its default, `NULL`, was given a value worked out from the data, because the usual one would fail: fewer cross-validation folds than usual for a small class ([random_forest()]'s and [coda_lasso()]'s `n_folds`, ...), or fewer candidates than every column of `data` ([forward_select()] and [bioenv()] leave out the columns that can't be a term). A `mieco_warning`. | `arg`, `value`, `columns` |
#'
#' `samples` are the samples left out, `columns` the variables (columns of
#' `data`, or argument names) whose missing values left them out, and
#' `n_dropped` and `n_used` the numbers left out and analysed. For
#' `mieco_default_chosen`, `arg` is the argument, `value` the value used
#' (for candidate columns, the names of those used), and `columns` the
#' columns of `data` left out (`NULL` when none were). Other warnings are
#' plain.
#'
#' @seealso [mieco_missing] for the rule on missing values.
#'
#' @name mieco_conditions
#' @aliases mieco_error mieco_input_error mieco_match_error mieco_na_error mieco_warning mieco_na_dropped mieco_pseudocount mieco_sinks_dropped mieco_default_chosen
#'
#' @examples
#'
#'     dm   <- bray(ex_counts)
#'     meta <- data.frame(
#'       row.names = rownames(ex_counts),
#'       site      = c('gut', 'gut', 'skin', 'skin'),
#'       ph        = c(6.1, NA, 7.2, 6.8) )
#'
#'     # An input error: its class, the argument at fault, and the message.
#'     e <- tryCatch(
#'       permanova(dm, 'site', meta, permutations = -1),
#'       mieco_input_error = function (e) e )
#'     class(e)
#'     e$arg
#'     conditionMessage(e)
#'
#'     # Re-word an error in your own argument names.
#'     try(tryCatch(
#'       permanova(dm, 'habitat', meta),
#'       mieco_input_error = function (e) {
#'         if (identical(e$arg, 'groups'))
#'           stop('`habitat` is not a column of the sample table.', call. = FALSE)
#'         stop(e) }))
#'
#'     # Samples that have no row in `data`.
#'     tryCatch(
#'       permanova(dm, 'site', meta[-1, ]),
#'       mieco_match_error = function (e) e$samples )
#'
#'     # The samples left out for a missing value, and a quiet run.
#'     withCallingHandlers(
#'       mantel(dm, 'ph', meta, permutations = 99, seed = 1),
#'       mieco_na_dropped = function (w) {
#'         message('Left out: ', paste(w$samples, collapse = ', '))
#'         invokeRestart('muffleWarning') })
#'
NULL



# A condition object: `message`, `call` (always NULL: mieco's messages name
# the argument, not the internal function), then the fields in `...`.
mieco_condition <- function (message, class, ...) {
  structure(
    class = class,
    list(message = message, call = NULL, ...) )
}


#------------------------------------------------------------------------------
# An error caused by the input: an invalid argument, or data that can't
# support the method. The message is the pieces in `...`, pasted together
# as stop() does.
#
#   arg      The argument's name, without backticks, or NULL.
#   samples  The samples at fault (names, or positions), or NULL.
#   columns  The columns of `data` at fault, or NULL.
#   class    Subclasses before 'mieco_input_error', such as 'mieco_na_error'.
#------------------------------------------------------------------------------
stop_input <- function (..., arg = NULL, samples = NULL, columns = NULL, class = NULL) {
  stop(mieco_condition(
    .makeMessage(...),
    c(class, 'mieco_input_error', 'mieco_error', 'error', 'condition'),
    arg = arg, samples = samples, columns = columns ))
}


# An error that the arguments didn't cause: a computation that failed on
# valid input.
stop_mieco <- function (..., class = NULL) {
  stop(mieco_condition(
    .makeMessage(...),
    c(class, 'mieco_error', 'error', 'condition') ))
}


# Re-raise the error `e`, caught from a shared helper, in the caller's terms:
# `message` replaces its message and `arg`, when given, its argument. One of
# mieco's errors keeps its class and other fields; any other becomes an
# input error.
restate_error <- function (e, message, arg = NULL) {
  if (inherits(e, 'mieco_error')) {
    e$message <- message
    if (!is.null(arg)) e$arg <- arg
    stop(e)
  }
  stop_input(message, arg = arg)
}


# Samples left out for missing values (na_rule()): a classed warning.
warn_na_dropped <- function (message, samples, columns, n_dropped, n_used) {
  warning(mieco_condition(
    message,
    c('mieco_na_dropped', 'mieco_warning', 'warning', 'condition'),
    samples = samples, columns = columns, n_dropped = n_dropped, n_used = n_used ))
}


# The pseudocount chosen for a table with zeros (validate_pseudocount()).
warn_pseudocount <- function (pseudocount) {
  warning(mieco_condition(
    paste0(
      'The counts have zeros, so a pseudocount of ', format(pseudocount, digits = 3),
      ' (half the smallest value above zero) was added to every value before taking ',
      'logs. Give `pseudocount` to choose it yourself.' ),
    c('mieco_pseudocount', 'mieco_warning', 'warning', 'condition'),
    pseudocount = pseudocount ))
}


# A value worked out from the data for an argument left at its default
# (NULL), where the usual value would fail: the message says what was
# chosen and why, and how to choose it yourself.
#
#   message  What was chosen and why, as a sentence.
#   arg      The argument.
#   value    The value used.
#   columns  The columns of `data` left out, if any.
warn_default <- function (message, arg, value, columns = NULL) {
  warning(mieco_condition(
    paste0(message, ' Give `', arg, '` to choose ', if (is.null(columns)) 'it' else 'them', ' yourself.'),
    c('mieco_default_chosen', 'mieco_warning', 'warning', 'condition'),
    arg = arg, value = value, columns = columns ))
}


# Sinks too shallow for sourcetracker()'s `sink_depth`, left out.
warn_sinks_dropped <- function (samples, why) {
  n <- length(samples)
  warning(mieco_condition(
    sprintf(
      '%d sink%s %s %s, and %s left out: %s.',
      n, if (n == 1) '' else 's', if (n == 1) 'has' else 'have', why,
      if (n == 1) 'was' else 'were', name_list(samples) ),
    c('mieco_sinks_dropped', 'mieco_warning', 'warning', 'condition'),
    samples = samples ))
}


# Runs `expr`, a .Call() whose C code refuses a sample by its number
# ("Sample 12 has no counts ..."): the error names the sample instead, as
# an input error with its `samples`. An error that names the sample itself
# ("Sample 'S1' has ...") becomes an input error as it is.
c_sample_error <- function (expr, samples) {
  tryCatch(expr, error = function (e) {
    m   <- conditionMessage(e)
    hit <- regmatches(m, regexec('^Sample ([0-9]+) ', m))[[1L]]
    if (length(hit) == 2L && length(samples)) {
      i <- as.integer(hit[[2L]])
      if (!is.na(i) && i >= 1L && i <= length(samples))
        stop_input(sub('^Sample [0-9]+', paste0('Sample "', samples[[i]], '"'), m), samples = samples[[i]])
    }
    # C code that names the sample itself: "Sample 'S1' has ...".
    hit <- regmatches(m, regexec("^Sample '([^']+)' ", m))[[1L]]
    if (length(hit) == 2L) stop_input(m, samples = hit[[2L]])
    stop(e)
  })
}
