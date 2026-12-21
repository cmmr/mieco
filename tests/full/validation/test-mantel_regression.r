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


  drawn <- function (x, ...) {
    v <- withVisible(plot(x, ...))
    identical(v$value, x) && !v$visible
  }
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

  bw <- do.call(mantel_regression, c(list(dm), all_terms, list(permutations = 99, backward = TRUE, seed = 7)))
  el <- bw$elimination

  expect_identical(names(bw), c(
    'coefficients', 'r_squared', 'F', 'p_value', 'df', 'n_perm', 'method', 'n',
    'permutation', 'alpha', 'elimination' ))
  expect_identical(bw$alpha, 0.05)
  expect_identical(names(el), c('step', 'term', 't', 'p_value', 'r_squared_before', 'r_squared_after'))
  expect_true(nrow(el) >= 1)
  expect_identical(el$step, seq_len(nrow(el)))
  expect_true(all(bw$coefficients$p_value[-1] <= 0.05))
  expect_true('ph' %in% bw$coefficients$term)
  expect_identical(sort(c(bw$coefficients$term[-1], el$term)), sort(names(all_terms)))

  # Each step: refit the terms left, with the same permutations; the term
  # removed has the largest p-value (above alpha), and among ties the
  # smallest |t|.
  left <- names(all_terms)
  for (k in seq_len(nrow(el))) {
    fk <- do.call(mantel_regression, c(list(dm), all_terms[left], list(permutations = 99, seed = 7)))
    cf <- fk$coefficients[-1, ]
    info <- paste('step', k)
    expect_identical(el$term[[k]], cf$term[order(-cf$p_value, abs(cf$t))[[1]]], info = info)
    expect_true(el$p_value[[k]] > 0.05, info = info)
    expect_identical(el$p_value[[k]], cf$p_value[cf$term == el$term[[k]]], info = info)
    expect_identical(el$t[[k]], cf$t[cf$term == el$term[[k]]], info = info)
    expect_identical(el$r_squared_before[[k]], fk$r_squared, info = info)
    left <- setdiff(left, el$term[[k]])
  }
  expect_identical(el$r_squared_after[-nrow(el)], el$r_squared_before[-1])

  # The final model is the plain fit of the terms left.
  fin <- do.call(mantel_regression, c(list(dm), all_terms[left], list(permutations = 99, seed = 7)))
  expect_identical(bw$coefficients, fin$coefficients)
  expect_identical(bw$r_squared, fin$r_squared)
  expect_identical(utils::tail(el$r_squared_after, 1), fin$r_squared)
  expect_identical(attr(bw, 'f_perm'), attr(fin, 'f_perm'))
  expect_identical(attr(bw, 't_perm'), attr(fin, 't_perm'))
  expect_identical(bw[1:9], fin[1:9])

  # A supplied matrix and strata are used at every step; any cpus.
  pmat <- t(replicate(99, sample(m)))
  b1 <- do.call(mantel_regression, c(list(dm), all_terms, list(permutations = pmat, backward = TRUE, alpha = 0.2, cpus = 1)))
  for (cpus in c(2, 3, 4, 8)) {
    b2 <- do.call(mantel_regression, c(list(dm), all_terms, list(permutations = pmat, backward = TRUE, alpha = 0.2, cpus = cpus)))
    expect_identical(b2, b1, info = paste('cpus', cpus))
  }
  expect_identical(b1$alpha, 0.2)
  expect_true(all(b1$coefficients$p_value[-1] <= 0.2))
  bs <- mantel_regression(dm, ph = dph, temp = dtmp, soil = dsoil, data = meta, strata = 'blk',
                          permutations = 99, backward = TRUE, seed = 3)
  expect_identical(bs$permutation, 'within strata')

  # Nothing to remove: the full model, and an empty table.
  b0 <- mantel_regression(dm, ph = dph, permutations = 99, backward = TRUE)
  expect_identical(b0[1:9], mantel_regression(dm, ph = dph, permutations = 99)[1:9])
  expect_identical(nrow(b0$elimination), 0L)
  expect_identical(names(b0$elimination), names(el))
  b1 <- mantel_regression(dm, ph = dph, n1 = noise$noise1, permutations = 99, backward = TRUE)
  expect_identical(b1$elimination$term, 'n1')

  # Everything removed: the intercept alone, the mean distance.
  ba <- mantel_regression(dm, n1 = noise$noise1, n2 = noise$noise2, permutations = 99,
                          backward = TRUE, alpha = 0)
  cf2 <- mantel_regression(dm, n1 = noise$noise1, n2 = noise$noise2, permutations = 99)$coefficients[-1, ]
  expect_identical(ba$elimination$term, cf2$term[order(-cf2$p_value, abs(cf2$t))])
  expect_identical(ba$coefficients$term, '(Intercept)')
  expect_equal(ba$coefficients$estimate, mean(vec(dm)), tolerance = 1e-14)
  fit0 <- summary(stats::lm(vec(dm) ~ 1))
  expect_equal(ba$coefficients$t, unname(stats::coef(fit0)[1, 3]), tolerance = 1e-12)
  expect_identical(ba$coefficients$p_value, 1)
  expect_identical(ba$r_squared, 0)
  expect_true(is.na(ba$F) && is.na(ba$p_value))
  expect_identical(ba$df, c(0, m * (m - 1) / 2 - 1))
  expect_identical(utils::tail(ba$elimination$r_squared_after, 1), 0)
  expect_identical(dim(attr(ba, 't_perm')), c(99L, 1L))
  expect_identical(length(attr(ba, 'f_perm')), 99L)
  grDevices::pdf(NULL)
  expect_true(drawn(bw))
  grDevices::dev.off()

  out <- capture.output(bw)
  expect_true(any(grepl(sprintf('Backward elimination (alpha = 0.05): %d term', nrow(el)), out, fixed = TRUE)))
  expect_true(any(grepl('r_squared_before', out, fixed = TRUE)))

  # Without backward elimination, no such fields.
  expect_false(any(c('alpha', 'elimination') %in% names(fin)))
  expect_error(mantel_regression(dm, ph = dph, backward = NA), '`backward` must be TRUE or FALSE')
  expect_error(mantel_regression(dm, ph = dph, alpha = NA), '`alpha` must be a single number')



  # -----------------------------------------------------------------------
  # Terms at the edges, print() without a title, and as.data.frame().
  # -----------------------------------------------------------------------

  set.seed(1)
  xy6  <- matrix(stats::runif(12), 6, dimnames = list(letters[1:6], NULL))
  dm6  <- stats::dist(xy6)
  md6  <- data.frame(row.names = letters[1:6], ph = 1:6)
  rows <- function (v) matrix(v, 6, dimnames = list(letters[1:6], NULL))
  expect_warning(
    mantel_regression(dm6, z = rows(c(1:5, NA, 1:6)), permutations = 9),
    class = 'mieco_na_dropped' )

  r6 <- mantel_regression(dm6, data = md6, formula = ~ ph, permutations = 9)
  attr(r6, '.mieco')$title <- NULL


  # The result as mieco records it. ====

  inf <- attr(r6, '.mieco')
  expect_identical(inf$fn, 'mantel_regression')
  expect_identical(inf$kind, 'mantel_regression')
  expect_identical(inf$plots, 'dotchart')
  grDevices::pdf(NULL)
  expect_identical(plot_dotchart(r6), r6)
  expect_error(plot_null(r6), 'cannot draw')

#})
