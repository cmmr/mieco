# (Build tier. The validation tier's tests/full/validation/test-maaslin3.r has the rest.)
source('../figure_parts.r', local = TRUE)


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
  # The median comparison with PCG's draws: maaslin3's p-values to Monte
  # Carlo error; reproducible by seed.
  # -----------------------------------------------------------------------

  cs <- ref$cases$three
  tb <- ref$tables$three
  e  <- run(cs)$result
  ra <- cs$abundance[match(paste(e$feature, e$covariate), paste(cs$abundance$feature, cs$abundance$name)), ]
  # (Relative differences of -log p: the Monte Carlo error of the
  # covariances is amplified in the tails.)
  ok <- !is.na(ra$pval_individual)
  expect_true(maxrel(-log(e$p_abundance[ok]), -log(ra$pval_individual[ok]), 0.1) < 0.02)
  expect_identical(e$coef_abundance, run(cs)$result$coef_abundance)
  e1 <- maaslin3(tb$x, ~ trt + age + sex, tb$meta, seed = 1L, cpus = 1L)
  e2 <- maaslin3(tb$x, ~ trt + age + sex, tb$meta, seed = 2L, cpus = 1L)
  expect_false(identical(e1$p_abundance, e2$p_abundance))
  expect_identical(e1$coef_abundance, e2$coef_abundance)
  expect_identical(e1, maaslin3(tb$x, ~ trt + age + sex, tb$meta, seed = 1L, cpus = 1L))
  expect_true(maxrel(-log(e1$p_abundance), -log(e2$p_abundance), 0.1) < 0.02)

  # The kernel: covariances from given draws, as R computes them.
  set.seed(3)
  b <- rnorm(9); s <- runif(9, 0.1, 1); use <- c(rep(TRUE, 7), FALSE, FALSE)
  z <- matrix(rnorm(9 * 500), 9)
  mc <- .Call(mieco:::C_maaslin3_median, b, s, use, 500L, 0L, 1L, z, 0.3, 1L)
  xs <- b + s * z
  med <- apply(xs[use, ], 2, stats::median)
  expect_equal(mc$medians, med, tolerance = 1e-14)
  expect_equal(mc$cov, apply(xs, 1, function (v) stats::cov(v, med)), tolerance = 1e-10)
  # PCG draws: standard normals, the same for any number of threads.
  mc1 <- .Call(mieco:::C_maaslin3_median, b, s, use, 20000L, 5L, 1L, NULL, 0.3, 1L)
  mc4 <- .Call(mieco:::C_maaslin3_median, b, s, use, 20000L, 5L, 1L, NULL, 0.3, 4L)
  expect_identical(mc1, mc4)
  set.seed(4)


  # -----------------------------------------------------------------------
  # Threads, input types, the wrappers
  # -----------------------------------------------------------------------

  tb <- ref$tables$mixed
  fm <- ~ grp + age
  r1 <- maaslin3(tb$x, fm, tb$meta, n_draws = 500L, cpus = 1L)
  for (cp in c(2L, 4L))
    expect_identical(maaslin3(tb$x, fm, tb$meta, n_draws = 500L, cpus = cp), r1, info = cp)
  rm1 <- maaslin3(tb$x, ~ grp + age + (1 | id), tb$meta, n_draws = 500L, cpus = 1L)
  expect_identical(maaslin3(tb$x, ~ grp + age + (1 | id), tb$meta, n_draws = 500L, cpus = 4L), rm1)
  expect_identical(no_mieco(maaslin3(t(tb$x), fm, tb$meta, margin = 2L, n_draws = 500L, cpus = 2L)), no_mieco(r1))
  xd <- tb$x; storage.mode(xd) <- 'double'
  expect_identical(maaslin3(xd, fm, tb$meta, n_draws = 500L, cpus = 1L), r1)
  if (requireNamespace('slam', quietly = TRUE))
    expect_identical(maaslin3(slam::as.simple_triplet_matrix(tb$x), fm, tb$meta, n_draws = 500L, cpus = 1L), r1)
  # Proportions: the same as the counts (percent normalization).
  expect_equal(maaslin3(tb$x / rowSums(tb$x), fm, tb$meta, n_draws = 500L, cpus = 1L)$coef_abundance,
               r1$coef_abundance, tolerance = 1e-12)

  expect_identical(da_test(tb$x, 'maaslin3', 'grp', tb$meta, formula = fm, n_draws = 500L, cpus = 1L),
                   maaslin3(tb$x, fm, tb$meta, term = 'grp', n_draws = 500L, cpus = 1L))
  expect_identical(da_test(tb$x, 'MaAsLin 3', 'grp', tb$meta, n_draws = 500L, cpus = 1L),
                   maaslin3(tb$x, groups = 'grp', data = tb$meta, n_draws = 500L, cpus = 1L))
  expect_error(match_da_test('maaslin'), 'maaslin2, maaslin3')
  expect_identical(match_da_test('MaAsLin3')$id, 'maaslin3')
  expect_identical(match_da_test('MaAsLin2')$id, 'maaslin2')
  expect_identical(list_da_tests()$effect[list_da_tests()$id == 'maaslin3'], 'coef_abundance')

  # da_sensitivity(): maaslin3 varies its norm; its prevalence model needs
  # the zeros, and it has no pseudocount or scale.
  s <- da_sensitivity(tb$x, 'maaslin3', 'grp', tb$meta, n_draws = 10L, cpus = 1L)
  expect_identical(attr(s, 'runs')$setting, c('base', 'norm = none'))
  expect_error(da_sensitivity(tb$x, 'maaslin3', 'grp', tb$meta, pseudocount = TRUE), "can't vary it")
  expect_error(da_sensitivity(tb$x, 'maaslin3', 'grp', tb$meta, zeros = TRUE), 'presence')
  expect_error(da_sensitivity(tb$x, 'maaslin3', 'grp', tb$meta, scale_sd = TRUE), "can't vary it")


  # -----------------------------------------------------------------------
  # Edge cases
  # -----------------------------------------------------------------------

  tb <- ref$tables$two
  x  <- tb$x
  x[, 1] <- 0L                      # absent everywhere
  x[, 2] <- x[, 2] + 1L             # present everywhere
  x[, 3] <- c(5L, rep(0L, 39))      # in one sample
  x[, 4] <- c(rep(3L, 10), rep(0L, 30))   # only in group a
  r <- maaslin3(x, ~ grp, tb$meta, n_draws = 500L, cpus = 1L)
  expect_identical(nrow(r), ncol(x))
  expect_identical(r$flag_abundance[1:4], c(
    'All linear values are the same', NA, 'All linear values are the same',
    'contrasts can be applied only to factors with 2 or more levels' ))
  expect_identical(r$flag_prevalence[1:2], rep('All logistic values are the same', 2))
  expect_true(all(is.nan(c(r$coef_abundance[c(1, 3, 4)], r$coef_prevalence[1:2]))))
  expect_true(is.finite(r$coef_prevalence[3]) && is.finite(r$coef_abundance[2]))
  expect_identical(r$n_nonzero[1:4], c(0L, 40L, 1L, 10L))
  # The joint p-value of a feature with one model is that model's.
  expect_identical(r$p_value[2], r$p_abundance[2])
  expect_identical(r$p_value[3], r$p_prevalence[3])
  expect_true(is.nan(r$p_value[1]))

  # Separation: the augmentation keeps the prevalence estimate finite.
  xs <- tb$x; xs[1:20, 5] <- 0L; xs[21:40, 5] <- xs[21:40, 5] + 1L
  r <- maaslin3(xs, ~ grp, tb$meta, n_draws = 500L, cpus = 1L)
  expect_true(is.finite(r$coef_prevalence[5]) && abs(r$coef_prevalence[5]) < 10)
  r <- maaslin3(xs, ~ grp, tb$meta, augment = FALSE, warn_prevalence = FALSE, n_draws = 500L, cpus = 1L)
  expect_true(r$coef_prevalence[5] > 20)

  # Few samples per random intercept group: the prevalence rows' flag.
  tb <- ref$tables$small
  r <- maaslin3(tb$x, ~ trt + age + (1 | id), tb$meta, n_draws = 500L, cpus = 1L)
  expect_true(all(grepl('^<4 average', r$flag_prevalence) | !is.na(r$flag_prevalence)))
  expect_identical(attr(r, 'random'), 'id')
  rs <- maaslin3(tb$x, ~ trt + age + (1 | id), tb$meta, small_random_effects = TRUE, n_draws = 500L, cpus = 1L)
  expect_false(any(grepl('^<4 average', rs$flag_prevalence)))
  expect_identical(rs$coef_abundance, r$coef_abundance)

  # A random intercept and separation (plans/maaslin3.md, "The random-effects
  # fit"): no estimate, by any covariate, and a flag; as a fixed effect, one.
  # Too few samples with the feature for the intercept's variance: the same of
  # the abundance model.
  n  <- 24L
  d  <- data.frame(g = rep(c('a', 'b'), 12), z = (seq_len(n) * 7) %% 24, id = rep(1:6, each = 4))
  x  <- matrix((seq_len(n * 6L) * 7919L) %% 31L + 1L, n)
  x[(seq_len(n * 6L) * 104729L) %% 5L < 2L] <- 0L
  x[, 1L] <- ifelse(d$g == 'a', 0L, 5L + seq_len(n))              # In every sample of b, and none of a.
  x[, 2L] <- ifelse(d$g == 'a' & seq_len(n) %% 3L > 0L, 0L, 4L + seq_len(n))   # In all of b, and some of a.
  x[, 3L] <- ifelse(d$z < 10, 0L, 3L + seq_len(n))                # By a line.
  x[, 4L] <- 0L; x[c(1L, 4L, 5L, 6L, 8L), 4L] <- c(3L, 8L, 2L, 9L, 5L)   # In two subjects.
  x[, 5L] <- 0L; x[c(1L, 2L, 5L), 5L] <- c(3L, 8L, 2L)            # In three samples of two.
  r  <- maaslin3(x, ~ g + z + (1 | id), d, n_draws = 50L, cpus = 1L)
  by <- split(r, factor(r$feature, unique(r$feature)))
  for (k in 1:3) {
    expect_true(all(is.nan(unlist(by[[k]][c('coef_prevalence', 'se_prevalence', 'p_prevalence', 'q_prevalence')]))), info = k)
    expect_true(all(startsWith(by[[k]]$flag_prevalence, 'The covariates separate presence from absence')), info = k)
    expect_identical(by[[k]]$p_value, by[[k]]$p_abundance, info = k)
    expect_false(any(by[[k]]$reject_prevalence), info = k)
  }
  expect_true(all(is.finite(by[[6L]]$coef_prevalence)))
  expect_identical(by[[5L]]$flag_abundance, rep('The model could not be fitted', 2L))   # (Three samples, three coefficients.)
  r1 <- maaslin3(x, ~ g + (1 | id), d, n_draws = 50L, cpus = 1L)
  expect_true(startsWith(r1$flag_abundance[5L], 'Too few samples to tell the random intercept'))
  expect_true(all(is.nan(unlist(r1[5L, c('coef_abundance', 'se_abundance', 'dof_abundance', 'p_abundance')]))))
  expect_true(is.nan(attr(r1, 'random_sd')[[5L]]) && is.finite(attr(r1, 'random_sd')[[4L]]))
  rs <- maaslin3(x, ~ g + z + (1 | id), d, small_random_effects = TRUE, n_draws = 50L, cpus = 1L)
  expect_true(all(is.finite(rs$coef_prevalence[1:6])))

  # Which features are separated, against corncob()'s own test of it.
  set.seed(20261226)
  for (k in 1:40) {
    d$z <- rnorm(n)
    y   <- matrix(rbinom(n * 5L, 1L, plogis(outer(4 * d$z * (k %% 3L) + 3 * (d$g == 'b'), seq(-2, 2), '+'))), n)
    y[, colSums(y) %in% c(0L, n)] <- rep(0:1, n / 2)
    out <- suppressWarnings(maaslin3(y * 5L + (y > 0) * seq_len(n), ~ g + z + (1 | id), d, n_draws = 2L, cpus = 1L))
    sep <- vapply(1:5, function (j) .Call(C_corncob_separated, as.double(y[, j]), rep(1, n), cbind(1, d$g == 'b', d$z), FALSE), NA)
    expect_identical(grepl('separate', out$flag_prevalence[c(1, 3, 5, 7, 9)]), sep, info = k)
  }

  # As many samples of each group with the feature: a coefficient of 0 but for
  # rounding, which has no direction for `warn_prevalence`.
  x[, 6L] <- c(0L, 0L, 9L, 900L, 7L, 800L, 0L, 0L, 11L, 990L, 8L, 700L)
  r <- maaslin3(x, ~ g, d, n_draws = 50L, alpha = 0.5, cpus = 1L)
  expect_true(abs(r$coef_prevalence[6L]) < 1e-9 && is.na(r$flag_prevalence[6L]))

  tb <- ref$tables$mixed
  x  <- tb$x
  pm <- tb$meta
  mna <- pm; mna$age[3] <- NA
  expect_warning(maaslin3(x, ~ age, mna), class = 'mieco_na_dropped')
  expect_error(maaslin3(x, ~ age, transform(pm, age = 1)), 'standardized')
  expect_error(maaslin3(x, ~ 1, pm), 'besides the intercept')
  expect_error(maaslin3(-x, ~ grp, pm), 'negative')
  expect_error(maaslin3(x, ~ grp, pm, norm = 'clr'), 'norm')
  expect_error(maaslin3(x, ~ grp, pm, transform = 'plog'), 'transform')
  expect_error(maaslin3(x, ~ grp, pm, norm = 'rclr', warn_prevalence = FALSE), 'rclr values are logs')
  expect_error(maaslin3(x, ~ grp, pm, norm = 'rclr', transform = 'none'), 'warn_prevalence = FALSE')
  expect_error(maaslin3(x, ~ grp, pm, transform = 'none'), 'warn_prevalence = FALSE')
  expect_error(maaslin3(x, ~ grp, pm, small_random_effects = TRUE), 'random intercept')
  expect_error(maaslin3(x, ~ grp + (1 | age), pm), 'fewer values than there are samples')
  expect_error(maaslin3(x, ~ grp + (age | id), pm), 'one random intercept')
  expect_error(maaslin3(x, ~ grp, pm, augment = NA), '`augment`')
  expect_error(maaslin3(x, ~ grp, pm, median_comparison_abundance_threshold = -1), 'threshold')
  expect_error(maaslin3(x, ~ grp, pm, n_draws = 1), 'n_draws')
  expect_error(maaslin3(x, ~ grp, pm, alpha = 2), 'alpha')
  expect_error(maaslin3(x, ~ grp, pm, p_adjust = 'nope'))
  expect_error(maaslin3(x), 'formula')


  # -----------------------------------------------------------------------
  # Attributes, print and plot
  # -----------------------------------------------------------------------

  r <- maaslin3(x, ~ grp + age, pm, term = 'grp', n_draws = 500L, cpus = 1L)
  expect_identical(class(r), c('mieco', 'data.frame'))
  expect_identical(get_mieco(r, 'kind'), c('maaslin3', 'da', 'features'))
  expect_identical(names(r), c(
    'feature', 'covariate', 'coef_abundance', 'se_abundance', 'dof_abundance',
    'null_abundance', 'p_abundance', 'q_abundance', 'coef_prevalence',
    'se_prevalence', 'null_prevalence', 'p_prevalence', 'q_prevalence',
    'n_nonzero', 'flag_abundance', 'flag_prevalence', 'p_value', 'p_adjusted',
    'reject', 'reject_abundance', 'reject_prevalence' ))
  expect_identical(unique(r$covariate), c('grpb', 'age'))
  expect_identical(attr(r, 'method'), 'maaslin3')
  expect_identical(attr(r, 'log_base'), 2)
  expect_identical(attr(r, 'alpha'), 0.05)
  expect_identical(attr(r, 'p_adjust'), 'BH')
  expect_identical(attr(r, 'term'), 'grp')
  expect_identical(names(attr(r, 'mean')), colnames(x))
  expect_equal(unname(attr(r, 'prevalence')), unname(colMeans(x > 0)))
  expect_true(all(r$null_prevalence == 0))
  expect_true(all(r$reject == (r$p_adjusted <= 0.05 & !is.na(r$p_adjusted)) | r$reject_abundance | r$reject_prevalence))
  expect_identical(attr(maaslin3(x, ~ grp, pm, norm = 'rclr', transform = 'none',
                                 warn_prevalence = FALSE, n_draws = 500L), 'log_base'), exp(1))
  expect_null(attr(r, 'display'))
  expect_true(is.list(attr(r, '.mieco')))
  expect_true(any(grepl('MaAsLin 3', utils::capture.output(print(r)))))
  # subtract_median: the coefficients minus the median, the same p-values.
  rsub <- maaslin3(x, ~ grp + age, pm, subtract_median = TRUE, n_draws = 500L, cpus = 1L)
  expect_equal(rsub$coef_abundance, r$coef_abundance - r$null_abundance, tolerance = 1e-14)
  expect_identical(rsub$p_abundance, r$p_abundance)
  # Without a median comparison: tested against 0.
  r0 <- maaslin3(x, ~ grp + age, pm, median_comparison_abundance = FALSE, cpus = 1L)
  expect_true(all(r0$null_abundance == 0))
  expect_equal(r0$p_abundance, 2 * stats::pt(-abs(r0$coef_abundance / r0$se_abundance), r0$dof_abundance))

  expect_identical(figure_text('title', r, 'volcano'), 'Volcano plot of MaAsLin 3')
  grDevices::pdf(NULL)
  expect_identical(withVisible(plot(r))$visible, FALSE)
  expect_silent(plot(r))
  expect_silent(plot(r, 'age', model = 'prevalence', labels = 0, main = 'x'))
  for (ty in c('ma', 'forest', 'rank')) {
    expect_silent(plot(r, type = ty))
    expect_silent(plot(r, type = ty, model = 'prevalence'))
  }
  expect_silent(plot(rm1, type = 'forest', n_features = 5, conf_level = 0.9))
  expect_identical(figure_text('title', r, 'forest'), 'Forest plot of MaAsLin 3')
  expect_error(plot(r, 'nope'), '`covariate`')
  expect_error(plot(r, model = 'nope'))
  expect_error(plot(r, type = 'effect'))
  expect_error(plot(r, type = 'forest', conf_level = 1), 'conf_level')
  grDevices::dev.off()



  # -----------------------------------------------------------------------
  # More edge cases: the random intercept's column, an undefined median,
  # a feature absent from one group under a random intercept, and the
  # coefficient label of each scale.
  # -----------------------------------------------------------------------

  tb <- ref$tables$mixed
  x  <- tb$x
  pm <- tb$meta
  expect_error(maaslin3(x, ~ grp + (1 | zz), pm), "Not found in `data`: 'zz'")
  pn <- pm; pn$id[2] <- NA
  expect_warning(maaslin3(x, ~ grp + (1 | id), pn), class = 'mieco_na_dropped')
  pc <- pm; pc$id <- 'p'
  expect_error(maaslin3(x, ~ grp + (1 | id), pc), 'must have at least two values')

  # Given draws of the wrong shape.
  expect_error(
    maaslin3_details(x, ~ grp + age, pm, n_draws = 50L, sims = list(abundance = list(grpb = matrix(0, 2, 2)))),
    '`sims` for grpb must be 20 x 50' )

  # A feature absent from group b: its abundance model, on the samples
  # where it is present, can't estimate grp.
  x2 <- x; x2[pm$grp == 'b', 1] <- 0
  r2 <- suppressWarnings(maaslin3(x2, ~ grp + age + (1 | id), pm, n_draws = 50L, cpus = 1L))
  expect_true(is.na(r2$coef_abundance[r2$feature == colnames(x)[1] & r2$covariate == 'grpb']))
  # Or with a random intercept and covariates collinear where it is
  # present: the column left out has no coefficient.
  x2 <- x; x2[1:10, 1] <- 0
  pz <- pm; pz$z <- 2 * pz$age; pz$z[1:10] <- seq(-1, 1, length.out = 10)
  r2 <- suppressWarnings(maaslin3(x2, ~ grp + age + z + (1 | id), pz, n_draws = 50L, cpus = 1L))
  f1 <- r2[r2$feature == colnames(x)[1], ]
  expect_identical(is.na(f1$coef_abundance), c(FALSE, FALSE, TRUE))

  # The forest plot's axis label follows the abundance scale.
  grDevices::pdf(NULL)
  r3 <- maaslin3(x, ~ grp, pm, transform = 'none', warn_prevalence = FALSE, n_draws = 50L, cpus = 1L)
  expect_identical(attr(r3, 'log_base'), NA_real_)
  expect_true(is_mieco(plot(r3, type = 'forest'), 'maaslin3'))
  r4 <- maaslin3(x, ~ grp, pm, norm = 'rclr', transform = 'none', warn_prevalence = FALSE, n_draws = 50L, cpus = 1L)
  expect_true(is_mieco(plot(r4, type = 'forest'), 'maaslin3'))
  grDevices::dev.off()

#})
