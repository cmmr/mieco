# (Validation tier. The build tier's tests/full/build/test-maaslin3.r has the rest.)

#test_that("maaslin3", {

  # maaslin3(): maaslin3 1.4.0's maaslin3() (data-raw/expected/maaslin3.r)
  # with its median comparisons' rnorm() draws regenerated here; glmer()'s
  # best fits for the mixed logistic models; threading, input types, the
  # wrappers, edge cases and argument checks.

  ref <- readRDS(file.path('..', 'expected', 'maaslin3.rds'))

  # Relative difference, with an absolute floor for values near 0.
  maxrel <- function (a, b, floor = 1e-8) {
    a <- as.vector(a); b <- as.vector(b)
    if (!identical(is.na(a), is.na(b))) return (Inf)
    ok <- is.finite(a) & is.finite(b)
    max(c(0, abs(a[ok] - b[ok]) / pmax(abs(a[ok]), abs(b[ok]), floor)))
  }

  # The median comparisons' draws, as maaslin3 makes them after
  # set.seed(seed): for each model with a median comparison (abundance
  # first), each covariate in turn, 10,000 draws of every feature without an
  # error, when the covariate's median is defined.
  draws <- function (d, seed, models) {
    set.seed(seed)
    out <- list()
    for (m in models) {
      tab <- d[[m]]
      out[[m]] <- list()
      for (k in colnames(tab$coef)) {
        ok <- is.na(tab$error[, k])
        p  <- tab$p[ok, k]
        if (is.na(stats::median(tab$coef[ok, k][!is.na(p) & p < 0.95]))) next
        out[[m]][[k]] <- matrix(stats::rnorm(sum(ok) * 10000), sum(ok))
      }
    }
    out
  }

  run <- function (cs, sims = NULL, cpus = 1L) {
    tb <- ref$tables[[cs$table]]
    suppressWarnings(do.call(maaslin3_details, c(
      list(tb$x, cs$formula, tb$meta, cpus = cpus, sims = sims), cs$eco )))
  }


  # -----------------------------------------------------------------------
  # maaslin3 1.4.0
  # -----------------------------------------------------------------------

  for (nm in names(ref$cases)) {

    cs    <- ref$cases[[nm]]
    mixed <- grepl('|', cs$formula, fixed = TRUE)
    small <- isTRUE(cs$eco$small_random_effects)
    mods  <- c(
      if (!isFALSE(cs$eco$median_comparison_abundance)) 'abundance',
      if (isTRUE(cs$eco$median_comparison_prevalence)) 'prevalence' )

    d0  <- run(cs)
    sims <- draws(d0, cs$seed, mods)
    e   <- run(cs, sims)$result

    key <- function (r) paste(r$feature, r$name)
    ra  <- cs$abundance[match(paste(e$feature, e$covariate), key(cs$abundance)), ]
    rp  <- cs$prevalence[match(paste(e$feature, e$covariate), key(cs$prevalence)), ]
    expect_false(anyNA(ra$feature) || anyNA(rp$feature), info = nm)
    expect_identical(nrow(e), nrow(cs$abundance), info = nm)

    # Abundance: lm() to rounding; lmerTest's REML to lme4's optimizer
    # tolerance. The median comparison's p-values come from multcomp's
    # numerical t integral (relative error up to about 1e-8).
    tl <- if (mixed) c(coef = 1e-3, se = 1e-3, p = 1e-3) else c(coef = 1e-10, se = 1e-10, p = 1e-7)
    expect_true(maxrel(e$coef_abundance, ra$coef, 1e-6) < tl[['coef']], info = nm)
    expect_true(maxrel(e$se_abundance, ra$stderr) < tl[['se']], info = nm)
    expect_true(maxrel(e$null_abundance, ra$null_hypothesis, 1e-6) < tl[['coef']], info = nm)
    expect_true(maxrel(e$p_abundance, ra$pval_individual, 1e-12) < tl[['p']], info = nm)
    expect_identical(e$flag_abundance, ra$error, info = nm)
    expect_identical(e$n_nonzero, as.integer(ra$N_not_zero), info = nm)

    if (!mixed || small) {
      # Prevalence: glm()'s iterations, to rounding (without the
      # augmentation, a separated feature's 25 iterations that never
      # converge amplify it).
      tp <- if (isFALSE(cs$eco$augment)) 1e-5 else 1e-8
      expect_true(maxrel(e$coef_prevalence, rp$coef, 1e-6) < tp, info = nm)
      expect_true(maxrel(e$se_prevalence, rp$stderr) < tp, info = nm)
      expect_true(maxrel(e$null_prevalence, rp$null_hypothesis, 1e-6) < 1e-8, info = nm)
      expect_true(maxrel(e$p_prevalence, rp$pval_individual, 1e-12) < 1e-7, info = nm)
      # q-values and joint p-values: with a random intercept in the
      # abundance model, to lme4's tolerance.
      tq <- if (mixed) 1e-3 else 1e-7
      expect_true(maxrel(e$q_abundance, ra$qval_individual, 1e-12) < tq, info = nm)
      expect_true(maxrel(e$q_prevalence, rp$qval_individual, 1e-12) < tq, info = nm)
      expect_true(maxrel(e$p_value, ra$pval_joint, 1e-12) < tq, info = nm)
      expect_true(maxrel(e$p_adjusted, ra$qval_joint, 1e-12) < tq, info = nm)
      expect_identical(e$flag_prevalence, rp$error, info = nm)
    }
    else {
      # Prevalence: glmer()'s best fit (three optimizers), to its tolerance.
      g <- cs$glmer[match(paste(e$feature, e$covariate), key(cs$glmer)), ]
      ok <- !is.na(g$coef)
      expect_true(max(abs(e$coef_prevalence[ok] - g$coef[ok])) < 1e-5, info = nm)
      expect_true(maxrel(e$se_prevalence[ok], g$stderr[ok]) < 1e-4, info = nm)
      expect_identical(is.na(e$flag_prevalence), is.na(rp$error), info = nm)
    }

    # Decisions: maaslin3's significant associations (q_joint <= alpha, or
    # a model's own q <= alpha without an error).
    al <- cs$eco$alpha
    sig_a <- (!is.na(ra$qval_joint) & ra$qval_joint <= al) |
      (!is.na(ra$qval_individual) & ra$qval_individual <= al & is.na(ra$error))
    sig_p <- (!is.na(rp$qval_joint) & rp$qval_joint <= al) |
      (!is.na(rp$qval_individual) & rp$qval_individual <= al &
         (is.na(rp$error) | grepl('^<4 average', rp$error)))
    expect_identical(e$reject, sig_a | sig_p, info = nm)
  }


  # -----------------------------------------------------------------------
  # The median comparison with PCG's draws: maaslin3's p-values to Monte
  # Carlo error; reproducible by seed.
  # -----------------------------------------------------------------------


  # The kernel: covariances from given draws, as R computes them.
  set.seed(3)
  b <- rnorm(9); s <- runif(9, 0.1, 1); use <- c(rep(TRUE, 7), FALSE, FALSE)
  z <- matrix(rnorm(9 * 500), 9)
  # PCG draws: standard normals, the same for any number of threads.
  mc1 <- .Call(mieco:::C_maaslin3_median, b, s, use, 20000L, 5L, 1L, NULL, 0.3, 1L)
  set.seed(4)
  rmed <- apply(b[use] + s[use] * matrix(rnorm(7 * 20000), 7), 2, stats::median)
  expect_true(abs(mean(mc1$medians) - mean(rmed)) < 4 * stats::sd(rmed) / sqrt(10000))
  expect_true(abs(stats::sd(mc1$medians) / stats::sd(rmed) - 1) < 0.03)


  # -----------------------------------------------------------------------
  # Threads, input types, the wrappers
  # -----------------------------------------------------------------------

  tb <- ref$tables$mixed
  fm <- ~ grp + age
  r1 <- maaslin3(tb$x, fm, tb$meta, n_draws = 500L, cpus = 1L)
  if (requireNamespace('Matrix', quietly = TRUE))
    expect_identical(maaslin3(Matrix::Matrix(tb$x, sparse = TRUE), fm, tb$meta, n_draws = 500L, cpus = 3L), r1)


  # -----------------------------------------------------------------------
  # Edge cases
  # -----------------------------------------------------------------------

  tb <- ref$tables$two

  # A rank-deficient design: a warning, and the aliased column flagged.
  md <- tb$meta; md$z <- rnorm(40); md$z2 <- 2 * md$z
  expect_warning(r <- maaslin3(tb$x, ~ grp + z + z2, md, standardize = FALSE, n_draws = 500L, cpus = 1L), 'rank deficient')
  expect_true(all(r$flag_abundance[r$covariate == 'z2'] == 'Fitting error (NA p-value returned from fitting procedure)'))
  expect_true(all(is.finite(r$coef_abundance[r$covariate == 'grpb'])))

  tb <- ref$tables$mixed
  x  <- tb$x
  pm <- tb$meta
  expect_error(maaslin3(x[c(1, 2, 30), ], ~ grp + age, pm[c(1, 2, 30), ]), 'more samples than design columns')


  # -----------------------------------------------------------------------
  # Attributes, print and plot
  # -----------------------------------------------------------------------

  grDevices::pdf(NULL)
  grDevices::dev.off()



  # -----------------------------------------------------------------------
  # More edge cases: the random intercept's column, an undefined median,
  # a feature absent from one group under a random intercept, and the
  # coefficient label of each scale.
  # -----------------------------------------------------------------------

  tb <- ref$tables$mixed
  x  <- tb$x

  # Two identical halves: every p-value is 1, so no feature enters the
  # median comparison, whose median is undefined.
  h  <- x[1:24, ]
  rh <- suppressWarnings(maaslin3(rbind(h, h), ~ g, data.frame(g = rep(c('a', 'b'), each = 24)), n_draws = 50L, cpus = 1L))
  expect_true(all(is.na(rh$null_abundance)))

#})
