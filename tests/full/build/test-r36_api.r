# (Build tier.)

# mieco supports R 3.6, so its code, and its tests', use nothing newer:
# no function added to R's own packages since, nor an argument added to
# one, by name or by position (sequence(len, from), of R 4.0, once stopped
# rpca_joint() there). ../expected/r36_api.rds lists them
# (data-raw/expected/r36_api.r). New syntax (|>, \(x), r"(...)") needs no
# check: R 3.6 can't parse it, so nor can it install the package.
#
# Calls are read, not run. A function that a method finds at run time
# (do.call('name', ...), an S3 method) is not seen.

api <- readRDS(file.path('..', 'expected', 'r36_api.rds'))
expect_identical(api$args$sequence[1:2], c('from', 'by'))

# What to look for, by function name: TRUE for a new function, else the new
# arguments of an old one. Not the names of mieco's own functions, nor the
# arguments of generics it has methods for (print(x, width = )).
newer <- list2env(c(as.list(api$args), as.list(stats::setNames(rep(TRUE, length(api$functions)), api$functions))),
                  envir = new.env(parent = emptyenv()))
own   <- ls(asNamespace('mieco'), all.names = TRUE)
rm(list = intersect(ls(newer), c(own, sub('\\.mieco$', '', grep('\\.mieco$', own, value = TRUE)))), envir = newer)

# The calls in `e` (a function, call or expression) to what R 3.6 lacks.
newer_than_r36 <- function (e) {

  if (is.function(e))
    return (if (!is.primitive(e)) unique(c(newer_than_r36(formals(e)), newer_than_r36(body(e)))))
  if (!is.call(e) && !is.expression(e) && !is.pairlist(e)) return (NULL)

  out <- NULL
  if (is.call(e)) {
    f <- e[[1L]]
    if (is.call(f) && length(f) == 3L && (identical(f[[1L]], quote(`::`)) || identical(f[[1L]], quote(`:::`)))) f <- f[[3L]]
    new <- if (is.symbol(f)) get0(as.character(f), newer, inherits = FALSE)
    if (isTRUE(new)) out <- paste0(f, '()')
    else if (!is.null(new)) {
      # The arguments' names, those given by position too.
      def   <- get0(paste0(f, '.default'), baseenv(), mode = 'function')
      if (is.null(def)) def <- get0(as.character(f), mode = 'function')
      dots  <- vapply(as.list(e), identical, logical(1), quote(...))
      named <- if (is.function(def)) tryCatch(
        names(match.call(if (is.primitive(def)) args(def) else def, as.call(as.list(e)[!dots]))),
        error = function (err) NULL )
      bad   <- intersect(c(names(e), named), new)
      if (length(bad)) out <- paste0(f, '(', bad, ' = )')
    }
  }

  # (`x[i, ]` has an empty argument, which can't be passed on.)
  for (i in seq_along(e))
    if (is.language(e[[i]]) && !is.symbol(e[[i]]) || is.pairlist(e[[i]]) || is.function(e[[i]]))
      out <- c(out, newer_than_r36(e[[i]]))
  unique(out)
}

# It finds them, by name and by position, and leaves the rest alone.
if (getRversion() >= '4.0') expect_identical(newer_than_r36(quote(f(sequence(a, b + 1L)))), 'sequence(from = )')
expect_identical(newer_than_r36(quote(sequence(a, from = b))), 'sequence(from = )')
expect_identical(newer_than_r36(function (x, y = deparse1(x)) base::isa(x[1, ], 'a')), c('deparse1()', 'isa()'))
expect_null(newer_than_r36(quote(sequence(len) + trimws(x, whitespace = 'a') + str2lang(y) + bray(x))))

# mieco's functions, and the test files that every push runs.
# (all.names() first: most call nothing that has changed.)
changed <- ls(newer, all.names = TRUE)
for (fn in own) {
  f   <- get(fn, asNamespace('mieco'))
  bad <- if (is.function(f) && any(all.names(as.call(c(quote(f), as.list(f)))) %in% changed)) newer_than_r36(f)
  expect_identical(length(bad), 0L, info = paste0(fn, '(): ', paste(bad, collapse = ', ')))
}

files <- list.files(file.path('..', c('.', 'build', '../cran')), '\\.[rR]$', full.names = TRUE)
expect_true(length(files) > 100L)
for (file in files[basename(files) != 'test-r36_api.r']) {
  bad  <- newer_than_r36(parse(file, keep.source = FALSE))
  # Not those that the file defines itself.
  defs <- grep('^ *[A-Za-z0-9._]+ *<- *function', readLines(file, warn = FALSE), value = TRUE)
  bad  <- bad[!sub('\\(.*', '', bad) %in% sub('^ *([A-Za-z0-9._]+) .*', '\\1', defs)]
  expect_identical(length(bad), 0L, info = paste0(basename(file), ': ', paste(bad, collapse = ', ')))
}
