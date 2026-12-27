# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# From R/conditions.r, for the tests alone: README.md, here.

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
