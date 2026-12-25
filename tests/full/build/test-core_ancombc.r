# The M-step of ancombc()'s bias EM ends at its maximum, not where
# Nelder-Mead stops (plans/core_linalg.md, "ANCOM-BC's Newton steps").
# tests/full/validation/test-core_ancombc.r has the dense sweeps;
# core_ancombc.r has what is asked of a minimum.

source('../core_ancombc.r')

# Where every `var` is v: the weighted mean of `sq` less v, or 0.
sq <- c(9, 1.5, 4, 12)
w  <- c(0.5, 1, 0.25, 0.25)
x0 <- c(0, 1e-9, 1e-7, 0.3, 3, 28, 4000)
expect_equal(kappa_c(rep(2, 4), sq, w, x0), rep(3, 7), tolerance = 1e-15)
expect_identical(kappa_c(rep(6, 4), sq, w, x0), rep(0, 7))

# SciPy's Nelder-Mead ends at 0 here, where the objective still falls: a
# step clipped there leaves its simplex no length.
var <- c(5.1, 2.9, 1.9, 8.7)
sq  <- c(2.7, 1.9, 19.8, 15.2)
w   <- c(0.7, 0.9, 0.1, 0.6)
expect_equal(kappa_c(var, sq, w, 30 + c(0, 1e-6, -1e-6)), rep(1.416755017501278, 3), tolerance = 4e-15)

# It stops at once at 1e-9 here, where the objective is concave.
expect_equal(kappa_c(c(1, 100), c(0, 300), c(1, 100), 1e-9), 195.5558049349064, tolerance = 4e-15)

# No weight, and missing values, end too.
expect_true(is.finite(kappa_c(var, sq, 0 * w, 1)))
expect_silent(kappa_c(var, sq, c(NaN, w[-1]), 1))

set.seed(20261225)
wrong <- character()
for (i in 1:500) { k <- kappa_wrong(random_kappa()); wrong <- c(wrong, names(k)[k]) }
expect_identical(wrong, character(), info = paste(names(table(wrong)), table(wrong), collapse = ', '))

# So results don't depend on the order of the arithmetic: biases moved by up
# to 2e-8, and p-values by up to 4e-6 of theirs, before.
for (i in 1:4) {
  tb  <- random_table(40L, 100L)
  fn  <- if (i %% 2L) ancombc else ancombc2
  m   <- order_moves(fn, tb$x, ~ g + z, tb$data, pseudocount = if (i %% 2L) 0.5 else 0)
  expect_true(m$bias < 1e-12, info = paste(i, m$bias))
  expect_true(m$p < 1e-9,     info = paste(i, m$p))
}
