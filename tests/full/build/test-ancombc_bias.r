# (Build tier. The validation tier's tests/full/validation/test-ancombc_bias.r has the rest.)

#test_that("ancombc_bias", {

  # ancombc2(bias_counts =): scikit-bio 0.7.4's ancombc2(aggregator =)
  # (data-raw/expected/ancombc_bias.py) and ANCOMBC 2.16.0's
  # ancombc2(data =, aggregate_data =) with its sensitivity analysis and
  # post-hoc tests (data-raw/expected/ancombc_bias.r); invariances,
  # threading, input types, sample matching and argument checks.

  ref <- readRDS(file.path('..', 'expected', 'ancombc_bias.rds'))
  no_m <- function (r) {
    r <- no_mieco(r)
    sens <- attr(r, 'sensitivity')
    if (!is.null(sens)) {
      sens$fits <- lapply(sens$fits, no_mieco)
      attr(r, 'sensitivity') <- sens
    }
    r
  }


  # -----------------------------------------------------------------------
  # scikit-bio: biases and sampling fractions from the ASVs, the fit of
  # their sums by genus
  # -----------------------------------------------------------------------

  expect_identical(length(ref$skbio), 3L)


  # -----------------------------------------------------------------------
  # ANCOMBC 2.16.0, data = the ASVs, aggregate_data = their genus sums or
  # the prevalent ASVs; its sensitivity analysis adds each pseudocount to
  # both tables, as mieco does. Where its EM converges the results agree
  # to about 1e-8; agg_pc's runs to max_iters on nloptr's path, not
  # SciPy's, and agrees to 1e-5.
  # -----------------------------------------------------------------------

  expect_identical(length(ref$ancombc), 4L)


  # -----------------------------------------------------------------------
  # Invariances: the same table as `bias_counts` is the same as none; the
  # biases and sampling fractions are those of the bias table's own fit
  # -----------------------------------------------------------------------

  tb   <- ref$tables$agg
  x    <- tb$asv
  sums <- tb$sums
  meta <- tb$data
  ts <- ref$tables$sparse
  r0 <- ancombc2(ts$asv, ~ trt + age, ts$data, cpus = 1L)
  expect_identical(no_m(ancombc2(ts$asv, ~ trt + age, ts$data, bias_counts = ts$asv, cpus = 1L)), no_m(r0))

  # The fits of the sensitivity analysis are the same calls at each
  # pseudocount, with `bias_counts`.
  rs <- ancombc2(sums, ~ site + ph, meta, term = 'site', bias_counts = x, cpus = 1L)
  for (k in 1:3) {
    pc <- c(0.1, 0.5, 1)[[k]]
    expect_identical(
      no_mieco(attr(rs, 'sensitivity')$fits[[k]]),
      no_mieco(ancombc2(sums, ~ site + ph, meta, term = 'site', pseudocount = pc,
                        sensitivity = FALSE, bias_counts = x, cpus = 1L)), info = pc )
  }

  # -----------------------------------------------------------------------
  # Threads, input types and orientation: identical results
  # -----------------------------------------------------------------------

  r1 <- ancombc2(sums, ~ site + ph, meta, term = 'site', bias_counts = x, cpus = 1L)
  for (cpus in c(2L, 3L, 8L))
    expect_identical(ancombc2(sums, ~ site + ph, meta, term = 'site', bias_counts = x, cpus = cpus), r1, info = cpus)
  sl <- slam::as.simple_triplet_matrix(x)
  expect_identical(no_m(ancombc2(sums, ~ site + ph, meta, term = 'site', bias_counts = sl, cpus = 2L)), no_m(r1))
  expect_identical(no_m(ancombc2(t(sums), ~ site + ph, meta, term = 'site', margin = 2L, bias_counts = t(x), cpus = 2L)), no_m(r1))


  # -----------------------------------------------------------------------
  # Samples: matched by name (others left out), else by position
  # -----------------------------------------------------------------------

  r1 <- ancombc2(sums, ~ site + ph, meta, sensitivity = FALSE, bias_counts = x, cpus = 1L)
  o  <- rev(seq_len(nrow(x)))
  extra <- rbind(x[o, ], X1 = x[1, ] + 1L)
  expect_identical(no_m(ancombc2(sums, ~ site + ph, meta, sensitivity = FALSE, bias_counts = extra, cpus = 1L)), no_m(r1))
  ux <- unname(x)
  expect_identical(no_m(ancombc2(sums, ~ site + ph, meta, sensitivity = FALSE, bias_counts = ux, cpus = 1L)), no_m(r1))
  e <- tryCatch(ancombc2(sums, ~ site + ph, meta, sensitivity = FALSE, bias_counts = x[-2, ], cpus = 1L), error = identity)
  expect_true(inherits(e, 'mieco_match_error'))
  expect_identical(e$arg, 'bias_counts')
  expect_identical(e$samples, rownames(x)[[2]])
  expect_error(ancombc2(sums, ~ site + ph, meta, sensitivity = FALSE, bias_counts = ux[-2, ], cpus = 1L),
               '`bias_counts` has 29 samples, but `counts` has 30 samples', class = 'mieco_match_error')
  dup <- x; rownames(dup)[2] <- rownames(dup)[1]
  expect_error(ancombc2(sums, ~ site + ph, meta, sensitivity = FALSE, bias_counts = dup, cpus = 1L),
               'duplicate sample names', class = 'mieco_match_error')

  # Samples left out for a missing value: by name, and by position (the
  # same samples left out of `bias_counts`), sensitivity fits included.
  mna <- meta; mna$ph[c(3, 17)] <- NA
  keep <- -c(3, 17)
  ref1 <- ancombc2(sums[keep, ], ~ site + ph, meta[keep, ], term = 'site', bias_counts = x[keep, ], cpus = 1L)
  r2 <- suppressWarnings(ancombc2(sums, ~ site + ph, mna, term = 'site', bias_counts = x, cpus = 1L))
  expect_identical(no_m(r2), no_m(ref1))
  us <- unname(sums)
  r3 <- suppressWarnings(ancombc2(us, ~ site + ph, mna, term = 'site', bias_counts = ux, cpus = 1L))
  r4 <- ancombc2(us[keep, ], ~ site + ph, meta[keep, ], term = 'site', bias_counts = ux[keep, ], cpus = 1L)
  no_d <- function (r) {   # the design's row names: the samples' names, or none
    r <- no_m(r)
    attr(r, 'design') <- NULL
    sens <- attr(r, 'sensitivity')
    sens$fits <- lapply(sens$fits, function (g) { attr(g, 'design') <- NULL; g })
    attr(r, 'sensitivity') <- sens
    r
  }
  expect_identical(no_d(r3), no_d(r4))
  r5 <- suppressWarnings(ancombc2(t(us), ~ site + ph, mna, term = 'site', margin = 2L, bias_counts = Matrix::t(Matrix::Matrix(ux, sparse = TRUE)), cpus = 1L))
  expect_identical(no_m(r5)[seq_along(r5)], no_m(r3)[seq_along(r3)])
  expect_identical(attr(r5, 'bias'), attr(r3, 'bias'))


  # -----------------------------------------------------------------------
  # Argument checks and interactions
  # -----------------------------------------------------------------------

  expect_false('bias_counts' %in% names(formals(ancombc)))
  expect_null(formals(ancombc2)$bias_counts)

  # `zeros` closes each sample to proportions, on another scale.
  e <- tryCatch(ancombc2(sums, ~ site, meta, zeros = 'multiplicative', bias_counts = x), error = identity)
  expect_true(inherits(e, 'mieco_input_error'))
  expect_identical(e$arg, 'bias_counts')
  expect_true(grepl('`zeros`', conditionMessage(e)))

  chk <- function (b, msg) {
    e <- tryCatch(ancombc2(sums, ~ site, meta, sensitivity = FALSE, bias_counts = b, cpus = 1L), error = identity)
    expect_true(inherits(e, 'mieco_input_error'), info = msg)
    expect_identical(e$arg, 'bias_counts', info = msg)
    expect_true(grepl(msg, conditionMessage(e), fixed = TRUE), info = msg)
  }
  bad <- x; bad[1, 1] <- -1L
  chk(bad, '`bias_counts` must not contain negative values')
  bad <- x * 1; bad[1, 1] <- NA
  chk(bad, '`bias_counts` must not contain NA')
  chk(x[, 1, drop = FALSE], '`bias_counts` must have at least 2 features')
  bad <- x; storage.mode(bad) <- 'character'
  chk(bad, '`bias_counts` must be numeric')
  chk(mean, '`bias_counts` must be a valid numeric matrix')
  # A sample with no counts: an error with zeros as missing values, as for
  # `counts`.
  bad <- x; bad[4, ] <- 0L
  chk(bad, 'A sample has only zeros in `bias_counts`')
  expect_true(all(is.finite(ancombc2(sums, ~ site, meta, pseudocount = 1, sensitivity = FALSE, bias_counts = bad, cpus = 1L)$log_fc)))

  # Features that don't vary within the groups say nothing of the biases:
  # an error, where every estimate was NaN (or rounding noise).
  flat <- matrix(rep(c(5, 10, 20), each = nrow(x)), nrow(x), 3)
  same <- flat; same[meta$site == meta$site[[1]], 1] <- 9
  for (b in list(flat, same, flat * seq_len(nrow(x))))
    chk(b, 'No feature of `bias_counts` varies among samples that are alike in the model')
  e <- tryCatch(ancombc2(flat, ~ site, meta, cpus = 1L), error = identity)
  expect_true(inherits(e, 'mieco_input_error') && identical(e$arg, 'counts'))
  # One feature that varies is enough.
  flat[1, 1] <- 6
  expect_true(all(is.finite(ancombc2(sums, ~ site, meta, sensitivity = FALSE, bias_counts = flat, cpus = 1L)$log_fc)))

  # The default sensitivity pseudocounts are on the scale of counts.
  expect_warning(ancombc2(sums, ~ site, meta, bias_counts = x / rowSums(x), cpus = 1L), '`bias_counts` are not whole numbers')
  expect_silent(ancombc2(sums, ~ site, meta, sensitivity = c(1e-4, 1e-3), bias_counts = x / rowSums(x), max_iters = 5000L, cpus = 1L))

  # Through da_test().
  d <- da_test(sums, 'ancombc2', data = meta, formula = ~ site + ph, bias_counts = x, cpus = 1L)
  expect_identical(attr(d, 'bias'), attr(ancombc2(sums, ~ site + ph, meta, bias_counts = x, cpus = 1L), 'bias'))

#})
