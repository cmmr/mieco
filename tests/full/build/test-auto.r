# (Build tier. The validation tier's tests/full/validation/test-auto.r has the rest.)

# Arguments whose default is "auto" (?mieco_conditions, "Messages"): each
# defaults to "auto" in formals() and in mieco_schema() (with its `auto`
# text); a call that has to choose signals exactly one mieco_auto condition
# for it, naming the function and the argument; giving the value chosen
# gives the same result; and a value given is said nothing about.

source('../schema_probes.r', local = TRUE)
fx <- schema_fixtures()
local(envir = fx, {
  cz5  <- cz[, 1:5]
  ord_c <- pcoa(bray(counts))
})


# A result without its histories (the order in which they list the
# arguments differs), at any depth of a list.
strip <- function (x, ignore = NULL) {
  attr(x, '.mieco') <- NULL
  for (a in ignore) attr(x, a) <- NULL
  if (is.list(x) && !is.data.frame(x)) for (k in seq_along(x)) if (!is.null(x[[k]])) x[[k]] <- strip(x[[k]])
  x
}

grDevices::pdf(NULL)
grDevices::dev.off()


# No pseudocount is said for a table without zeros, nor where the norm
# takes no logs.
expect_identical(capture.output(r <- aitchison(fx$counts)), character(0))
expect_identical(capture.output(r <- bray(fx$cz)), character(0))
expect_identical(capture.output(r <- normalize(fx$cz, 'percent')), character(0))

# A wrapper's own name, once, however many fits it makes.
m <- list()
r <- withCallingHandlers(
  beta_div_rarefied(fx$ec, 'aitchison', depth = 40, times = 3),
  mieco_auto = function (x) { m[[length(m) + 1L]] <<- x; invokeRestart('muffleMessage') })
expect_identical(vapply(m, `[[`, '', 'arg'), 'pseudocount')
expect_identical(m[[1L]]$fn, 'beta_div_rarefied')

# NULL is "auto", and isn't recorded as a value given.
expect_identical(
  strip(suppressMessages(aitchison(fx$cz, pseudocount = NULL))),
  strip(suppressMessages(aitchison(fx$cz))) )

# The pseudocount is half the smallest value above zero, to two
# significant digits.
z <- fx$counts / 7
z[1, 1] <- 0
m <- tryCatch(aitchison(z), mieco_auto = identity)
expect_identical(m$value, signif(min(z[z > 0]) / 2, 2))
