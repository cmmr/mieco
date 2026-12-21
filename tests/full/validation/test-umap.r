# (Validation tier. The build tier's tests/full/build/test-umap.r has the rest.)

#test_that("umap", {

  # Reference results, from data-raw/expected/umap.r.
  ref <- readRDS('../expected/umap.rds')

  c1 <- ref$case1

  # The per-vertex seeds that uwot's batch mode draws from R's RNG after
  # set.seed(seed): two per vertex per epoch.
  batch_seeds <- function (seed, n, n_epochs) {
    set.seed(seed)
    floor(runif(2 * n * n_epochs) * 4294967295)
  }


  #--------------------------------------------------
  # Defaults.
  #--------------------------------------------------
  u <- umap(c1$d)

  # Deterministic, for any number of cpus, and R's RNG untouched.
  set.seed(1)
  rs <- .Random.seed
  expect_identical(umap(c1$d, cpus = 4), u)
  expect_identical(.Random.seed, rs)

  # With enough samples for several threads to share the work.
  set.seed(2)
  d5 <- dist(matrix(rnorm(700 * 4), 700))
  u5 <- umap(d5, n_epochs = 30, cpus = 1)
  expect_identical(umap(d5, n_epochs = 30, cpus = 8), u5)

#})
