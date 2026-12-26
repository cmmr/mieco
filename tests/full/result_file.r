# For test-result_file.r of both tiers: what write_result() writes, read_result() reads.

# The same but for the environments of formulas, which no file holds.
without_env <- function (x) {
  if (is.language(x)) { attr(x, '.Environment') <- NULL; return (x) }
  a <- attributes(x)
  if (is.list(x)) {
    cl <- oldClass(x)
    x  <- unclass(x)
    for (i in seq_along(x)) if (!is.null(x[[i]])) x[[i]] <- without_env(x[[i]])
    oldClass(x) <- cl
  }
  for (n in setdiff(names(a), c('names', 'class', 'dim', 'dimnames', 'row.names', 'levels'))) attr(x, n) <- without_env(a[[n]])
  x
}

# The classes and kinds of the results of these functions' probes (schema_probes.r), each
# written, read and compared. `held`: those that a file can't hold.
result_trips <- function (fns, held = character(0)) {
  fx   <- schema_fixtures()
  file <- tempfile(fileext = '.moxi')
  on.exit(unlink(file))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  seen <- character(0)
  for (fn in fns) {
    utils::capture.output(x <- suppressWarnings(suppressMessages(eval(SCHEMA_PROBES[[fn]], fx))))
    if (fn %in% held) { expect_error(write_result(x, file), 'can\'t hold an R object', class = 'mieco_input_error', info = fn); next }
    expect_identical(write_result(x, file), file, info = fn)
    expect_identical(without_env(read_result(file)), without_env(x), info = fn)
    seen <- union(seen, c(class(x), if (is_mieco(x)) mieco_kind(x)))
  }
  seen
}
