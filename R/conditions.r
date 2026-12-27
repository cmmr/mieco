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
#' | `mieco_dependency_error` | A function needs a package that is not installed: one of R's recommended packages that mieco suggests, such as \pkg{mgcv} for [ord_surface()]. Not an input error. | `package` |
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
#' Those of [mieco_check()] have `code`, `levels`, `features` and `problems` too,
#' for a program that calls it.
#'
#' Messages name the argument in backticks, say what is wrong, and, where
#' it isn't plain, what to do. `arg` is set wherever one argument is at
#' fault; it is `NULL` for errors about the data as a whole (too few
#' samples for a method, a design that can't be fitted). The C code's errors
#' about the data or the arguments (a normalization undefined for the data,
#' such as `norm = 'rle'` with no feature in every sample, or values a
#' method can't take) are input errors too, with their `arg` (and
#' `samples`, where one sample is at fault). Errors from checks of internal
#' arguments that only the tests use, and from failed computations, are
#' plain errors, as R's own are.
#'
#' **Warnings**
#'
#' | Class | Raised when | Fields |
#' | :---- | :---------- | :----- |
#' | `mieco_warning` | The parent of mieco's classed warnings. | `message` |
#' | `mieco_na_dropped` | Samples with a missing value in a variable the call uses were left out (see [mieco_missing]). A `mieco_warning`. | `samples`, `columns`, `n_dropped`, `n_used` |
#' | `mieco_sinks_dropped` | Sinks with fewer reads than [sourcetracker()]'s `sink_depth` or [feast()]'s `depth` (or with no reads) were left out. A `mieco_warning`. | `samples` |
#' | `mieco_invalid_distances` | Distances computed by a metric (see [beta_div()]) are not finite (NaN or infinite), or are negative for a metric that can't be: the metric isn't defined for some of the values, as an abundance metric isn't for negative ones. A `mieco_warning`. | `samples` |
#'
#' `samples` are the samples left out, `columns` the variables (columns of
#' `data`, or argument names) whose missing values left them out, and
#' `n_dropped` and `n_used` the numbers left out and analysed. Other
#' warnings are plain.
#'
#' **Messages**
#'
#' | Class | Signalled when | Fields |
#' | :---- | :------------- | :----- |
#' | `mieco_auto` | An argument given as `"auto"` (its default, where it has one) was chosen from the data, such as [random_forest()]'s `n_folds`, or the `pseudocount` of a table with zeros; or the default candidates of [forward_select()] and [bioenv()] left columns out. Of class `c("mieco_auto", "message", "condition")`. | `fn`, `arg`, `value`, `columns` |
#'
#' Saying what `"auto"` chose is what it is for, not a sign of trouble: the
#' `message` is one short line, such as `"n_folds = 2: the smallest class
#' has 2 samples."`, which mieco prints to the standard output (not, as
#' [message()] does, to the standard error). `fn` is the function whose
#' argument it is (the outermost one running that takes the argument, so a
#' wrapper's name rather than its method's), `arg` the argument, `value`
#' the value chosen, ready to show (one value, or a few; a number that
#' isn't round, such as [tsne()]'s `perplexity`, to 3 or 4 digits, which
#' the history keeps whole), and `columns` the columns of `data` left out
#' (`NULL` otherwise). Each argument is said once per call, however many
#' fits the call makes. Nothing is said where the choice changes nothing
#' (no pseudocount for a table without zeros). As for any message,
#' [suppressMessages()] silences it, and a calling handler for
#' `"mieco_auto"` (or `"message"`) can take it and muffle it with
#' [invokeRestart()]`("muffleMessage")`. The result records the value
#' chosen, not `"auto"`, in its history (see [methods_text()]).
#'
#' @seealso [mieco_missing] for the rule on missing values.
#'
#' @name mieco_conditions
#' @aliases mieco_error mieco_input_error mieco_match_error mieco_na_error mieco_dependency_error mieco_warning mieco_na_dropped mieco_sinks_dropped mieco_invalid_distances mieco_auto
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


# The text of a message, as stop() makes it of its arguments, but that it stays as it is
# marked (UTF-8) in a locale that is not: stop() puts it in the locale's encoding.
message_text <- function (...) paste(unlist(lapply(list(...), as.character)), collapse = '')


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
    message_text(...),
    c(class, 'mieco_input_error', 'mieco_error', 'error', 'condition'),
    arg = arg, samples = samples, columns = columns ))
}


# `fn` (an exported function's name) needs the package `pkg`, one of R's
# recommended packages that mieco lists in Suggests: stops with an error of
# class mieco_dependency_error when it can't be loaded.
need_package <- function (pkg, fn) {
  if (requireNamespace(pkg, quietly = TRUE)) return (invisible(TRUE))
  stop(mieco_condition(
    paste0(
      fn, "() needs the '", pkg, "' package, one of R's recommended packages, ",
      "which is not installed. Install it with install.packages('", pkg, "')." ),
    c('mieco_dependency_error', 'mieco_error', 'error', 'condition'),
    package = pkg ))
}


# An error that the arguments didn't cause: a computation that failed on
# valid input.
stop_mieco <- function (..., class = NULL) {
  stop(mieco_condition(
    message_text(...),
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


# A warning of class `class` about `samples` (also the core's:
# src/conditions.c).
warn_classed <- function (message, class, samples) {
  warning(mieco_condition(
    message, c(class, 'mieco_warning', 'warning', 'condition'), samples = samples ))
}


# Samples left out for missing values (na_rule()): a classed warning.
warn_na_dropped <- function (message, samples, columns, n_dropped, n_used) {
  warning(mieco_condition(
    message,
    c('mieco_na_dropped', 'mieco_warning', 'warning', 'condition'),
    samples = samples, columns = columns, n_dropped = n_dropped, n_used = n_used ))
}


#------------------------------------------------------------------------------
# Says what "auto" chose (?mieco_conditions, "Messages"): signals a condition
# of class c('mieco_auto', 'message', 'condition') and, unless a handler
# muffles it (suppressMessages(), or invokeRestart('muffleMessage')), prints
# its one line to the standard output. The exported functions now running
# (mieco_step()) that take `arg` and weren't given it record `record` as
# its value in their histories; the outermost of them is `fn`. An argument
# already said in this call (a wrapper's many fits) is not said again.
# Returns `value`, invisibly.
#
#   arg      The argument.
#   value    The value chosen, ready to show: one value or a few, numbers
#            rounded where the function rounds them.
#   line     What it chose, one short line: "n_folds = 2: the smallest
#            class has 2 samples." (auto_line() makes it).
#   columns  The columns of `data` left out, if any.
#   fn       The function whose argument it is: by default, the outermost
#            exported function now running that takes `arg` and wasn't
#            given it, else the innermost one running.
#   record   What the history records: `value`, or NULL for nothing.
#------------------------------------------------------------------------------
say_auto <- function (arg, value, line, columns = NULL, fn = NULL, record = value) {

  # The exported functions running, outermost first: those that recorded
  # their call (mieco_begin()), and those called by name that didn't (the
  # plot_*() functions). Those that take the argument and weren't given it
  # record the value; the outermost remembers what was said.
  ns     <- asNamespace('mieco')
  frames <- list()
  fnames <- character(0)
  for (i in seq_len(sys.nframe())) {
    env <- sys.frame(i)
    if (exists('.mieco_quiet_auto', envir = env, inherits = FALSE)) return (invisible(value))
    # One level of a split analysis chooses for itself, and split_run()
    # says what each chose.
    if (exists('.mieco_split_level', envir = env, inherits = FALSE)) { frames <- list(); fnames <- character(0) }
    nm <- if (exists('.mieco_step', envir = env, inherits = FALSE))
            as.character(get('.mieco_step', envir = env, inherits = FALSE)$fn)[1L]
          else auto_export_name(sys.call(i), sys.function(i), ns)
    if (is.null(nm) || is.na(nm)) next
    frames[[length(frames) + 1L]] <- env
    fnames <- c(fnames, nm)
  }
  takes <- vapply(seq_along(frames), function (k) {
    st <- get0('.mieco_step', envir = frames[[k]], inherits = FALSE)
    f  <- get0(fnames[[k]], envir = ns, mode = 'function', inherits = FALSE)
    !is.null(f) && arg %in% names(formals(f)) &&
      (is.null(st) || arg %in% st$auto || !arg %in% names(st$step$args))
  }, logical(1))
  if (!any(takes) && length(frames)) takes[[length(frames)]] <- TRUE
  if (is.null(fn) && any(takes)) fn <- fnames[[which(takes)[[1L]]]]
  kept <- step_value(record)
  for (env in frames[takes]) {
    st <- get0('.mieco_step', envir = env, inherits = FALSE)
    if (!is.null(st) && !is.null(kept) && !is.null(st$step) && !arg %in% st$auto) {
      st$step$args[arg] <- list(kept)
      st$auto <- c(st$auto, arg)
      assign('.mieco_step', st, envir = env)
    }
  }

  if (length(frames)) {
    outer <- frames[[1L]]
    said  <- get0('.mieco_said', envir = outer, inherits = FALSE)
    key   <- paste(fn, arg)
    if (key %in% said) return (invisible(value))
    assign('.mieco_said', c(said, key), envir = outer)
  }

  signal_line(line, 'mieco_auto', fn, arg, value, columns)
  invisible(value)
}


# Signals a message of class `class` with the fields of a mieco_auto one
# and, unless a handler muffles it, prints its `line` to the standard
# output. (Also the core's messages: src/mieco_call.c.)
signal_line <- function (line, class, fn, arg, value, columns = NULL) {
  cnd <- mieco_condition(
    line, c(class, 'message', 'condition'),
    fn = fn, arg = arg, value = value, columns = columns )
  withRestarts(
    { signalCondition(cnd); cat(line, '\n', sep = '') },
    muffleMessage = function () NULL )
  invisible()
}


# The name of the exported function a frame runs (its call `cl`, its
# function `f`), when it was called by its name (`fn()` or `mieco::fn()`),
# else NULL.
auto_export_name <- function (cl, f, ns) {
  head <- cl[[1L]]
  if (is.call(head) && length(head) == 3L && as.character(head[[1L]]) %in% c('::', ':::'))
    head <- head[[3L]]
  if (!is.symbol(head)) return (NULL)
  nm <- as.character(head)
  g  <- get0(nm, envir = ns, mode = 'function', inherits = FALSE)
  if (is.null(g) || !identical(g, f) || !nm %in% getNamespaceExports(ns)) return (NULL)
  nm
}


# Records, without saying it, the value "auto" chose for `arg` of the
# exported function now running, in its history (for the methods text):
# for a choice that changes nothing, such as log_ratio()'s pseudocount of
# 0 when every sample's sums are positive.
record_auto <- function (arg, value) {
  env <- mieco_step_env()
  if (is.null(env)) return (invisible(value))
  st <- get('.mieco_step', envir = env, inherits = FALSE)
  if (!is.null(st$step) && !arg %in% st$auto) {
    st$step$args[arg] <- list(value)
    st$auto <- c(st$auto, arg)
    assign('.mieco_step', st, envir = env)
  }
  invisible(value)
}


# Evaluates `expr` with say_auto() silent: nothing said or recorded (for a
# caller that says what was chosen itself, once, as diablo() for its
# blocks).
quiet_auto <- function (expr) {
  .mieco_quiet_auto <- TRUE
  expr
}


# The line say_auto() prints: "n_folds = 5." or, with a reason, "n_folds =
# 2: the smallest class has 2 samples."
auto_line <- function (arg, value, why = NULL)
  paste0(arg, ' = ', paste(format(value, trim = TRUE), collapse = ', '), if (!is.null(why)) paste0(': ', why), '.')


# Whether `x` is "auto" (or NULL, which means the same where "auto" is
# the default).
is_auto <- function (x) is.null(x) || identical(x, 'auto')


# Sinks too shallow for sourcetracker()'s `sink_depth` or feast()'s `depth`,
# or empty, left out.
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
