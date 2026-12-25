# (Validation tier. The build tier's tests/full/build/test-core_ancombc.r has
# the edge cases.) The M-step of ancombc()'s bias EM: 20,000 random ones end
# at a minimum; and 40 random tables' results don't depend on the order of
# the arithmetic. (Measured: biases within 7e-15, p-values within 9e-13 of
# theirs. With Nelder-Mead alone, 2e-8 and 4e-6.)

source('../core_ancombc.r')

set.seed(1)
wrong <- character()
for (i in 1:20000) { k <- kappa_wrong(random_kappa()); wrong <- c(wrong, names(k)[k]) }
expect_identical(wrong, character(), info = paste(names(table(wrong)), table(wrong), collapse = ', '))

# Another start within 1e-6 is another path to the same minimum, or in rare
# cases to another one (f can have two).
moved <- 0L
for (i in 1:5000) {
  a <- random_kappa()
  x <- with(a, kappa_c(var, sq, resp, x0 * c(1, 1 + 1e-6, 1 - 1e-6)))
  if (any(abs(x - x[[1L]]) > 1e-9 * (x[[1L]] + min(a$var)))) moved <- moved + 1L
}
expect_true(moved <= 5L, info = moved)

worst <- c(bias = 0, p = 0)
for (i in 1:40) {
  tb <- random_table(sample(c(20L, 40L, 80L), 1L), sample(c(30L, 100L, 400L), 1L))
  v2 <- i %% 2L == 0L
  m  <- order_moves(if (v2) ancombc2 else ancombc, tb$x, ~ g + z, tb$data, pseudocount = if (v2) 0 else 0.5)
  worst <- pmax(worst, c(m$bias, m$p))
  expect_identical(attr(m$a, 'n_iters'), attr(m$b, 'n_iters'), info = i)
  expect_identical(m$a$reject, m$b$reject, info = i)
}
expect_true(worst[['bias']] < 1e-12, info = worst[['bias']])
expect_true(worst[['p']]    < 1e-10, info = worst[['p']])
