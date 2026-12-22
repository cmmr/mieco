# (Validation tier. The build tier's tests/full/build/test-percentile_norm.r has the rest.)

# percentile_norm(): percentile normalization of cases against the controls
# of their own batch (Gibbons et al. 2018), a port of q2-perc-norm. Against
# q2-perc-norm's own percentile_normalize(), given the same uniforms for the
# zeros (data-raw/expected/percentile_norm.r and .py), the percentiles are
# identical; with its own generator, those of the non-zero values are.

if (!requireNamespace('Matrix', quietly = TRUE)) exit_file('Matrix is not installed')
plain  <- function (x) { m <- unclass(x); attributes(m) <- attributes(x)[c('dim', 'dimnames')]; m }
grDevices::pdf(NULL)
grDevices::dev.off()



# Larger tables: cpus 1, 2 and 4 identical, and dense and sparse.
set.seed(2)
n <- 600; p <- 400
big <- matrix(stats::rnbinom(n * p, mu = 20, size = 0.3), n, p)
bb  <- sample(c('s1', 's2', 's3'), n, replace = TRUE)
gg  <- sample(c('ctl', 'cd', 'uc'), n, replace = TRUE)
r1  <- percentile_norm(big, bb, gg, 'ctl', cpus = 1L)
for (cpus in c(2L, 4L))
  expect_identical(percentile_norm(big, bb, gg, 'ctl', cpus = cpus), r1, info = cpus)
expect_identical(plain(percentile_norm(Matrix::Matrix(big, sparse = TRUE), bb, gg, 'ctl', cpus = 3L)), plain(r1))
expect_identical(plain(percentile_norm(t(big), bb, gg, 'ctl', margin = 2L, cpus = 2L)), t(plain(r1)))
