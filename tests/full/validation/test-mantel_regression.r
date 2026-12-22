# (Validation tier. The build tier's tests/full/build/test-mantel_regression.r has the rest.)

#test_that("mantel_regression", {

  ex <- readRDS('../expected/mantel_regression.rds')
  x  <- ex$x

  # dist(ex$xy) as on x86-64, where ecodist's results were made: R's own
  # dist() is fused-multiply-add arithmetic on Apple silicon, which breaks
  # some ties among the grid's distances and so moves the ranks.
  geo   <- mieco:::coord_dist(as.matrix(ex$xy))
  dens  <- dist(ex$env$SubsDens)
  water <- dist(ex$env$WatrCont)
  topo  <- as.dist(outer(ex$env$Topo, ex$env$Topo, '!=') * 1)
  shrub <- as.dist(outer(ex$env$Shrub, ex$env$Shrub, '!=') * 1)
  terms <- list(geo = geo, dens = dens, water = water, topo = topo, shrub = shrub)



  # Same coefficients, R^2, F and p-values as ecodist::MRM(), given its
  # permutations: stored results. ====

  for (cs in ex$cases) {

    info <- paste(cs$formula, cs$mrank)
    nms  <- all.vars(stats::as.formula(cs$formula))[-1]

    res <- do.call(mantel_regression, c(
      list(x), terms[nms],
      list(method = if (cs$mrank) 'spearman' else 'pearson',
           permutations = ex$perms, cpus = 1) ))
    cf <- res$coefficients

    expect_identical(cf$term, c('(Intercept)', nms), info = info)
    expect_equal(cf$estimate, cs$estimate, tolerance = 1e-12, info = info)
    # ecodist's R^2 has absolute rounding errors of about 1e-16.
    expect_true(abs(res$r_squared - cs$r_squared) < 1e-13, info = info)
    expect_equal(res$F, cs$F, tolerance = 1e-10, info = info)
    expect_identical(cf$p_value, cs$p_value, info = info)
    expect_identical(res$p_value, cs$F_p, info = info)
    expect_identical(res$p_value, cs$r2_p, info = info)
    expect_identical(res$n_perm, nrow(ex$perms), info = info)
    expect_identical(res$permutation, 'supplied matrix', info = info)
  }



  # Live references: lm() on the unfolded distances, and mantel(). ====

  set.seed(2)
  m    <- 25
  xy   <- matrix(runif(m * 2), m, 2, dimnames = list(paste0('S', 1:m), c('lat', 'lon')))
  meta <- data.frame(
    row.names = rownames(xy),
    ph   = round(runif(m, 5, 8), 1),
    temp = runif(m, 10, 20),
    soil = sample(c('clay', 'sand', 'loam'), m, replace = TRUE),
    wet  = sample(c(TRUE, FALSE), m, replace = TRUE),
    lat  = xy[, 1],
    lon  = xy[, 2],
    blk  = rep(1:5, 5),
    stringsAsFactors = FALSE )
  counts <- matrix(rpois(m * 15, 5), m, 15, dimnames = list(rownames(xy), NULL))
  counts[, 1:4] <- counts[, 1:4] + round(3 * meta$ph)
  dm <- bray(counts)

  vec  <- function (d) as.vector(d)
  dph  <- dist(stats::setNames(meta$ph, rownames(meta)))
  dtmp <- dist(stats::setNames(meta$temp, rownames(meta)))
  dgeo <- dist(xy)
  dsoil <- as.dist(outer(stats::setNames(meta$soil, rownames(meta)), meta$soil, '!=') * 1)

  for (meth in c('pearson', 'spearman')) {
    info <- meth
    tr <- if (meth == 'spearman') rank else identity
    fit <- summary(stats::lm(tr(vec(dm)) ~ tr(vec(dph)) + tr(vec(dtmp)) + tr(vec(dgeo)) + tr(vec(dsoil))))
    res <- mantel_regression(
      dm, ph = dph, temp = dtmp, geo = dgeo, soil = dsoil, method = meth,
      permutations = 99, cpus = 1 )
    cf <- res$coefficients

    expect_true(is_mieco(res, 'mantel_regression'), info = info)
    expect_equal(cf$estimate, unname(stats::coef(fit)[, 1]), tolerance = 1e-12, info = info)
    expect_equal(cf$t, unname(stats::coef(fit)[, 3]), tolerance = 1e-12, info = info)
    expect_equal(res$r_squared, fit$r.squared, tolerance = 1e-12, info = info)
    expect_equal(res$F, unname(fit$fstatistic[[1]]), tolerance = 1e-12, info = info)
    expect_identical(res$df, unname(c(fit$fstatistic[[2]], fit$fstatistic[[3]])), info = info)
    expect_identical(res$method, meth, info = info)
    expect_identical(res$n, as.integer(m), info = info)

    # Standardized coefficients: those of the standardized vectors.
    sc  <- function (v) (v - mean(v)) / stats::sd(v)
    fs  <- stats::lm(sc(tr(vec(dm))) ~ sc(tr(vec(dph))) + sc(tr(vec(dtmp))) + sc(tr(vec(dgeo))) + sc(tr(vec(dsoil))))
    expect_equal(cf$std_estimate[-1], unname(stats::coef(fs)[-1]), tolerance = 1e-12, info = info)
    expect_true(is.na(cf$std_estimate[[1]]), info = info)

    # Permuted statistics: the same lm() of the permuted response.
    perms <- t(replicate(5, sample(m)))
    res   <- mantel_regression(
      dm, ph = dph, temp = dtmp, geo = dgeo, soil = dsoil, method = meth,
      permutations = perms, cpus = 1 )
    dmm <- as.matrix(dm)
    for (k in 1:5) {
      yk  <- vec(stats::as.dist(dmm[perms[k, ], perms[k, ]]))
      fk  <- summary(stats::lm(tr(yk) ~ tr(vec(dph)) + tr(vec(dtmp)) + tr(vec(dgeo)) + tr(vec(dsoil))))
      expect_equal(unname(attr(res, 't_perm')[k, ]), unname(stats::coef(fk)[, 3]), tolerance = 1e-10, info = info)
      expect_equal(attr(res, 'f_perm')[[k]], unname(fk$fstatistic[[1]]), tolerance = 1e-10, info = info)
    }
    expect_identical(colnames(attr(res, 't_perm')), c('(Intercept)', 'ph', 'temp', 'geo', 'soil'), info = info)

    # One term: R^2 is mantel()'s r squared, and the test of F is its
    # two-sided test.
    r1 <- mantel_regression(dm, dph, method = meth, permutations = 199, cpus = 1)
    mt <- mantel(dm, dph, method = meth, alternative = 'two.sided', permutations = 199, cpus = 1)
    expect_equal(r1$r_squared, unname(mt$statistic)^2, tolerance = 1e-12, info = info)
    expect_identical(r1$p_value, mt$p_value, info = info)
    expect_equal(r1$coefficients$std_estimate[[2]], unname(mt$statistic), tolerance = 1e-12, info = info)
    expect_identical(r1$coefficients$term, c('(Intercept)', 'dph'), info = info)
  }



  # The ways of giving terms agree. ====

  ref <- mantel_regression(dm, ph = dph, temp = dtmp, soil = dsoil, geo = dgeo, permutations = 49)
  same <- function (res, info) {
    expect_identical(res$coefficients$term, ref$coefficients$term, info = info)
    expect_equal(res$coefficients[, -1], ref$coefficients[, -1], tolerance = 1e-13, info = info)
    expect_equal(res$F, ref$F, tolerance = 1e-13, info = info)
    expect_identical(res$p_value, ref$p_value, info = info)
  }

  geo_name <- function (res) { res$coefficients$term[[5]] <- 'geo'; res }

  # Named samples are matched: shuffled metadata, distances and vectors.
  sh <- sample(m)
  same(geo_name(mantel_regression(dm ~ ph + temp + soil + cbind(lat, lon), data = meta[sh, ], permutations = 49)), 'shuffled data')
  dsh <- stats::as.dist(as.matrix(dph)[sh, sh])
  same(mantel_regression(dm, ph = dsh, temp = stats::setNames(meta$temp, rownames(meta))[sh],
                         soil = dsoil, geo = xy[sh, ], permutations = 49), 'shuffled inputs')


  # Permutations: seeds, strata, any number of cpus. ====


  # Within strata: the same as those permutations given as a matrix.
  s  <- mantel_regression(dm, ph = dph, geo = dgeo, data = meta, strata = 'blk', permutations = 99, seed = 3)
  s2 <- mantel_regression(dm, ph = dph, geo = dgeo, strata = stats::setNames(meta$blk, rownames(meta))[sh],
                          permutations = 99, seed = 3)
  expect_identical(s2$coefficients, s$coefficients)


  # Results: title, print, as.data.frame, plot. ====

  grDevices::pdf(NULL)
  grDevices::dev.off()

  # plot() takes its title from the result, and R^2 for its subtitle.
  titles <- function (x, ...) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    grDevices::dev.control('enable')
    plot(x, ...)
    txt <- unlist(lapply(grDevices::recordPlot()[[1]], function (op) {
      a <- unlist(op[[2]], recursive = TRUE)
      a[vapply(a, is.character, logical(1))]
    }))
    gsub('\n', ' ', unique(unlist(txt)))
  }


  # Backward elimination. ====

  set.seed(5)
  noise <- lapply(1:3, function (i) dist(stats::setNames(rnorm(m), rownames(meta))))
  names(noise) <- paste0('noise', 1:3)
  all_terms <- c(list(ph = dph, temp = dtmp, soil = dsoil, geo = dgeo), noise)

  # A supplied matrix and strata are used at every step; any cpus.
  pmat <- t(replicate(99, sample(m)))
  b1 <- do.call(mantel_regression, c(list(dm), all_terms, list(permutations = pmat, backward = TRUE, alpha = 0.2, cpus = 1)))
  for (cpus in c(2, 3, 4, 8)) {
    b2 <- do.call(mantel_regression, c(list(dm), all_terms, list(permutations = pmat, backward = TRUE, alpha = 0.2, cpus = cpus)))
    expect_identical(b2, b1, info = paste('cpus', cpus))
  }

#})
