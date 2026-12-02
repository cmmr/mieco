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
#' Every message names the argument in backticks, says what is wrong, and
#' what to do. A few errors come from mieco's C code; these are plain
#' errors, as R's own are.
#'
#' **Warnings**
#'
#' | Class | Raised when | Fields |
#' | :---- | :---------- | :----- |
#' | `mieco_warning` | The parent of mieco's classed warnings. | `message` |
#' | `mieco_na_dropped` | Samples with a missing value in a variable the call uses were left out (see [mieco_missing]). A `mieco_warning`. | `samples`, `columns`, `n_dropped`, `n_used` |
#'
#' `samples` are the samples left out, `columns` the variables (columns of
#' `data`, or argument names) whose missing values left them out, and
#' `n_dropped` and `n_used` the numbers left out and analysed. Other
#' warnings are plain.
#'
#' @seealso [mieco_missing] for the rule on missing values.
#'
#' @name mieco_conditions
#' @aliases mieco_error mieco_input_error mieco_match_error mieco_na_error
#'   mieco_warning mieco_na_dropped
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


# Samples left out for missing values (na_rule()): a classed warning.
warn_na_dropped <- function (message, samples, columns, n_dropped, n_used) {
  warning(mieco_condition(
    message,
    c('mieco_na_dropped', 'mieco_warning', 'warning', 'condition'),
    samples = samples, columns = columns, n_dropped = n_dropped, n_used = n_used ))
}
