# The references' searches stop within a tolerance of the maximum, and mieco's are at it:
# here they stop where edgeR's and limma's do, so that all that follows is compared to
# the digits it has. (test-edger_maximum.r has the maxima themselves.)
invisible(.Call(mieco:::C_search_as_reference, TRUE))

# (Validation tier. The build tier's tests/full/build/test-batch_combat_seq.r has the rest.)

#test_that("combat_seq", {

  # combat_seq(): against sva's ComBat_seq() (Artistic-2.0) and the
  # edgeR outputs that its clean-room parts reproduce, stored by
  # data-raw/expected/batch_combat_seq.r; invariants; threads and table
  # classes; arguments; printing and plotting.

  if (!requireNamespace('Matrix', quietly = TRUE)) exit_file('Matrix is not installed')
  if (!requireNamespace('slam', quietly = TRUE)) exit_file('slam is not installed')

  fx <- readRDS(file.path('..', 'expected', 'batch_combat_seq.rds'))

  plain <- function (x) { m <- unclass(x); attributes(m) <- attributes(x)[c('dim', 'dimnames')]; m }
  rel_diff <- function (a, b) {
    ok <- !is.na(a) & !is.na(b)
    if (!any(ok)) return (0)
    max(abs(a[ok] - b[ok]) / pmax(abs(b[ok]), 1e-300))
  }

  dat <- data.frame(g = factor(fx$group), g2 = factor(fx$group2), x = fx$x)


  #--------------------------------------------------
  # The corrected counts and the estimates.
  #--------------------------------------------------


  # edgeR's glmFit(prior.count = 1e-4) with a dispersion per observation:
  # its coefficients (prior counts) and fitted values (without).
  e <- fx$edger
  k <- fx$results$group$keep
  y <- t(fx$counts)[k, ]
  g <- .Call(mieco:::C_combat_seq_glm, y, e$design, e$phi, log(colSums(y)))
  expect_true(max(abs(g[[1]] - e$coefficients)) < 2e-4)
  expect_true(rel_diff(g[[2]], e$fitted) < 2e-4)

  # The common and genewise dispersions of batch b1 (with `~ g`).
  d <- mieco:::batch_combat_seq_details(fx$counts, fx$batch, ~ g, dat)
  expect_true(rel_diff(d$common[[1]], e$common) < 1e-9)
  expect_true(rel_diff(d$delta_hat[k, 1], e$tagwise) < 1e-9)


  #--------------------------------------------------
  # Threads, table classes and orientation.
  #--------------------------------------------------
  x  <- fx$counts
  r1 <- combat_seq(x, fx$batch, ~ g, dat, shrink = TRUE, cpus = 1L)
  for (cpus in c(2L, 4L))
    expect_identical(combat_seq(x, fx$batch, ~ g, dat, shrink = TRUE, cpus = cpus), r1)
  r2 <- combat_seq(x, fx$batch, ~ g, dat, shrink = TRUE, n_shrink_features = 20, seed = 3L, cpus = 1L)
  expect_identical(combat_seq(x, fx$batch, ~ g, dat, shrink = TRUE, n_shrink_features = 20, seed = 3L, cpus = 4L), r2)
  expect_false(identical(plain(r2), plain(r1)) && identical(attr(r2, 'batch_effects'), attr(r1, 'batch_effects')))

  r0 <- combat_seq(x, fx$batch, cpus = 1L)
  expect_identical(plain(combat_seq(Matrix::Matrix(x, sparse = TRUE), fx$batch, cpus = 1L)), plain(r0))
  expect_identical(plain(combat_seq(slam::as.simple_triplet_matrix(x), fx$batch, cpus = 1L)), plain(r0))
  expect_identical(t(plain(combat_seq(t(x), fx$batch, margin = 2L, cpus = 1L))), plain(r0))
  xi <- x; storage.mode(xi) <- 'integer'
  expect_identical(combat_seq(xi, fx$batch, cpus = 1L), r0)

  # Zeros stay zero; counts of 1 are kept.
  expect_true(all(plain(r0)[x <= 1] == x[x <= 1]))

  # Permuting the samples permutes the result.
  o <- c(26:1)
  expect_identical(plain(combat_seq(x[o, ], fx$batch[o], cpus = 1L)), plain(r0)[o, ])

  # The wrapper.
  expect_identical(batch_correct(x, 'combat_seq', fx$batch, ~ g, dat, cpus = 1L),
                   combat_seq(x, fx$batch, ~ g, dat, cpus = 1L))
  expect_identical(no_mieco(batch_correct(x, 'ComBat-seq', 'b', data = data.frame(b = fx$batch), cpus = 1L)), no_mieco(r0))


  #--------------------------------------------------
  # Shrinkage on the log scale: a large batch, where
  # sva's products of densities underflow to 0, still
  # shrinks.
  #--------------------------------------------------
  set.seed(7)
  big <- matrix(stats::rnbinom(300 * 12, mu = rep(stats::rgamma(12, 2, 0.02), each = 300), size = 3), 300, 12)
  bb  <- rep(c('u', 'v'), each = 150)
  big[bb == 'v', 1:4] <- big[bb == 'v', 1:4] * 2
  s1 <- combat_seq(big, bb, shrink = TRUE, cpus = 1L)
  s0 <- combat_seq(big, bb, cpus = 1L)
  e1 <- attr(s1, 'batch_effects')
  expect_true(all(is.finite(e1$gamma_star)) && any(e1$gamma_star != e1$gamma_hat))
  expect_identical(attr(s0, 'batch_effects')$gamma_star, attr(s0, 'batch_effects')$gamma_hat)


  #--------------------------------------------------
  # Printing and plotting.
  #--------------------------------------------------
  out <- utils::capture.output(print(r0))
  expect_true(any(grepl('Batch-corrected (ComBat-seq)', out, fixed = TRUE)))
  grDevices::pdf(NULL)
  expect_silent(plot(r0))
  expect_silent(plot(r1, type = 'means'))
  grDevices::dev.off()


  #--------------------------------------------------
  # Arguments and errors.
  #--------------------------------------------------

  expect_error(combat_seq(x, fx$batch, shrink_disp = 1), '`shrink_disp` must be TRUE or FALSE')
  expect_error(combat_seq(x, fx$batch, seed = 1.5), '`seed` must be an integer')
  expect_error(combat_seq(x, fx$batch, n_shrink_features = 0), '`n_shrink_features` must be NULL')

#})

invisible(.Call(mieco:::C_search_as_reference, FALSE))
