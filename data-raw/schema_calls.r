# The stored calls of mieco_resolve() and mieco_check() and their answers
# (tests/full/expected/schema_calls.rds, read by tests/full/build/test-schema_calls.r).
# The answers were first those of the R code that the core replaced. After a change that
# is meant (a new argument, another message): install mieco, run this, read what it
# prints, and commit the file. It never adds a call.
#
#   Rscript data-raw/schema_calls.r          shows what differs, and stores it
#   Rscript data-raw/schema_calls.r --check  only shows it

suppressMessages(library(mieco))
file   <- 'tests/full/expected/schema_calls.rds'
stored <- readRDS(file)
ask    <- function (f, z) suppressWarnings(tryCatch(do.call(f, z, quote = TRUE), error = function (e) list(ERR = conditionMessage(e), arg = e$arg, cls = class(e)[1L])))
n      <- 0L
for (k in seq_along(stored$calls)) {
  one <- stored$calls[[k]]
  z   <- one$call
  z['data'] <- stored$data[one$data]
  new <- list(resolve = ask(mieco_resolve, z), check = ask(mieco_check, z))
  new$resolve$problems <- lapply(new$resolve$problems, `[`, c('arg', 'message', 'type'))
  for (what in names(new)) if (!identical(new[[what]], one[[what]])) {
    n <- n + 1L
    cat('call', k, z$fn, what, '\n')
    d <- setdiff(names(new[[what]]), names(Filter(isTRUE, Map(identical, new[[what]], one[[what]][names(new[[what]])]))))
    for (f in d) {
      a <- utils::capture.output(utils::str(one[[what]][[f]], give.attr = FALSE))
      b <- utils::capture.output(utils::str(new[[what]][[f]], give.attr = FALSE))
      cat(paste0('  ', f, ' - ', setdiff(a, b)), paste0('  ', f, ' + ', setdiff(b, a)), sep = '\n')
    }
    stored$calls[[k]][what] <- new[what]
  }
}
cat(n, 'answers differ\n')
if (n > 0L && !'--check' %in% commandArgs(TRUE)) saveRDS(stored, file, compress = 'xz', version = 2)
if (n > 0L && '--check' %in% commandArgs(TRUE)) quit(status = 1L)
