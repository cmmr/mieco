# edger()'s and combat_seq()'s common dispersion, edger_exact()'s, and the prior
# degrees of freedom of edger() and limma() (limma's fitFDistUnequalDF1()) are the
# maxima of their likelihoods, where edgeR's and limma's searches stop within a
# tolerance of them (eb_top(), src/core/ebayes.c; plans/edger.md, "The maxima
# themselves"). That they are higher is checked in src/core/tests/test_core.c; here,
# that they are as near to the searches' as those say, and what the results move by.

set.seed(20261226)
n   <- 12L
x   <- matrix(rnbinom(n * 80L, mu = rep(exp(rnorm(80L, 3, 1)), each = n), size = 1.5), n, dimnames = list(paste0('s', 1:n), paste0('f', 1:80)))
d   <- data.frame(g = rep(c('a', 'b', 'c'), 4L), z = rnorm(n), row.names = rownames(x))
at  <- function (on, expr) { was <- .Call(C_search_as_reference, on); on.exit(.Call(C_search_as_reference, was)); force(expr) }
rel <- function (a, b) max(abs(a - b) / pmax(abs(a), abs(b), 1e-3))

for (f in list(quote(edger(x, ~ g, d)), quote(edger(x, ~ z + g, d)), quote(edger(x, ~ g, d, robust = TRUE)), quote(edger_exact(x, ifelse(d$g == 'a', 'a', 'b'))))) {
  max <- eval(call('at', FALSE, f)); ref <- eval(call('at', TRUE, f)); again <- eval(call('at', FALSE, f)); lab <- deparse(f)
  expect_identical(max, again, info = lab)
  expect_true(rel(attr(max, 'dispersion')[[1L]], attr(ref, 'dispersion')[[1L]]) < 1e-4, info = lab)   # (1e-5 of its fourth root, or 1e-6 of phi / (1 + phi).)
  expect_true(max(abs(max$p_value - ref$p_value), na.rm = TRUE) < 1e-2, info = lab)
  expect_true(max(abs(max$log2_fc - ref$log2_fc), na.rm = TRUE) < 1e-3, info = lab)
}
# The switch is off, and says what it was.
expect_false(.Call(C_search_as_reference, FALSE))
