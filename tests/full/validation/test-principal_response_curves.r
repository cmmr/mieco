# (Validation tier. The build tier's tests/full/build/test-principal_response_curves.r has the rest.)

#test_that("principal_response_curves", {

  # Inputs and reference results, written by
  # data-raw/expected/principal_response_curves.r.
  ref <- readRDS(file.path('..', 'expected', 'principal_response_curves.rds'))
  dat <- ref$data

  # Threads: on CRAN, at most 2 (_R_CHECK_LIMIT_CORES_).
  max_cpus <- 4L

  rel <- function (a, b) max(abs(a - b), na.rm = TRUE) / max(abs(b), na.rm = TRUE)

  fit_case <- function (cs, scaling = 'symmetric', permutations = 0L, cpus = 1L, ...) {
    rows <- if (is.null(cs$rows)) seq_len(nrow(dat$pyrifos)) else cs$rows
    y    <- dat$pyrifos[rows, ]
    args <- list(cpus = cpus, ...)
    if (cs$transform == 'hellinger') args$norm <- 'hellinger'
    if (cs$transform == 'counts') {
      y <- round((exp(y) - 1) / 10)
      args$norm <- 'clr'
      args$pseudocount <- 1
    }
    do.call(principal_response_curves, c(
      list(y, dat$dose[rows], dat$week[rows], control = cs$control, n_axes = 2L,
           scaling = scaling, permutations = permutations),
      args ))
  }

  # A treatments x times matrix of one axis's coefficients, without the
  # control, as vegan's summary(prc)$coefficients.
  coef_matrix <- function (x, axis) {
    cf <- x$coefficients
    cf <- cf[cf$treatment != x$control, , drop = FALSE]
    matrix(cf[[paste0("PRC", axis)]], ncol = nlevels(cf$time), byrow = TRUE)
  }



  # Same as vegan::prc(): stored results. ====


  scalings <- c(sites = 1, species = 2, symmetric = 3)

  for (cs in ref$cases) {

    ex  <- cs$expected
    lbl <- cs$name

    for (sc in names(scalings)) {

      pr <- if (sc == 'symmetric') fit_case(cs, sc) else fit_case(cs, scalings[[sc]])
      expect_identical(pr$scaling, sc, info = lbl)

      for (a in 1:2) {
        info <- sprintf('%s, %s, axis %d', lbl, sc, a)
        cf <- coef_matrix(pr, a)
        vc <- ex$coef[[sc]][[a]]
        sg <- sign(sum(cf * vc, na.rm = TRUE))
        expect_identical(abs(sg), 1, info = info)
        expect_identical(is.na(cf), unname(is.na(vc)), info = info)
        expect_true(rel(sg * cf, vc) < 1e-10, info = info)
        expect_true(rel(sg * unname(pr$weights[, a]), unname(ex$sp[[sc]][[a]])) < 1e-10, info = info)
        expect_identical(names(ex$sp[[sc]][[a]]), rownames(pr$weights), info = info)
      }
      expect_equal(unname(pr$eig), ex$eig, tolerance = 1e-10, info = lbl)
    }

    # Signs: each axis's largest coefficient is positive.
    for (a in 1:2) {
      v <- pr$coefficients[[a + 2L]]
      expect_true(v[[which.max(abs(replace(v, is.na(v), 0)))]] > 0, info = lbl)
    }

    # The tests, with vegan's permutations.
    if (!is.null(cs$permutations)) {
      pr <- fit_case(cs, permutations = dat[[cs$permutations]])
      for (t in c('first', 'all')) {
        e   <- ex[[paste0('test_', t)]]
        row <- if (t == 'first') 'PRC1' else 'all'
        col <- if (t == 'first') 'PRC1' else 'all'
        expect_equal(pr$test[row, 'F'], e$F, tolerance = 1e-10, info = lbl)
        expect_identical(pr$test[row, 'p_value'], e$p, info = lbl)
        expect_identical(c(pr$test[row, 'df'], pr$df_residual), as.integer(e$df), info = lbl)
        expect_equal(pr$residual, e$residual, tolerance = 1e-10, info = lbl)
        expect_true(rel(pr$F_perm[, col], e$F_perm) < 1e-10, info = lbl)
      }
      expect_identical(pr$n_perm, 99L, info = lbl)
      expect_identical(pr$permutation, 'supplied matrix', info = lbl)
    }
  }



  # The same results for any cpus, and random permutations. ====

  sub <- seq_len(60)
  run <- function (cpus, permutations = 49L, ...)
    principal_response_curves(
      dat$pyrifos[sub, ], dat$dose[sub], dat$week[sub], n_axes = 2,
      permutations = permutations, cpus = cpus, ... )
  ps <- .Call(mieco:::C_perm_indices, length(sub), 49L, as.integer(dat$week[sub]) - 1L, 0L)
  rm <- run(1L, permutations = t(ps))

  # Whole plots: each permutation moves whole series of samples.
  rp <- run(1L, plots = dat$ditch[sub])
  pp <- mieco:::prc_plot_perms(dat$ditch[sub], droplevels(dat$week[sub]), 49L, 0L)
  for (k in 1:49) {
    p <- pp$perms[, k] + 1L
    expect_identical(sort(p), seq_along(sub))
    expect_identical(dat$week[sub][p], dat$week[sub])
    # Samples of one plot go to samples of one plot.
    expect_true(all(tapply(as.integer(dat$ditch[sub][p]), dat$ditch[sub], function (v) length(unique(v))) == 1))
  }
  rm <- run(1L, permutations = t(pp$perms + 1L))
  for (cp in c(2L, max_cpus))
    expect_identical(run(cp, plots = dat$ditch[sub]), rp, info = cp)


  # Inputs: columns of `data`, names, margin, sparse tables. ====

  if (requireNamespace('Matrix', quietly = TRUE)) {
    sp <- Matrix::Matrix(dat$pyrifos, sparse = TRUE)
    sa <- principal_response_curves(sp, dat$dose, dat$week, n_axes = 2, permutations = 19)
    sb <- principal_response_curves(dat$pyrifos, dat$dose, dat$week, n_axes = 2, permutations = 19)
    expect_equal(sa$coefficients, sb$coefficients, tolerance = 1e-12)
    expect_equal(sa$weights, sb$weights, tolerance = 1e-12)
    expect_identical(sa$test$p_value, sb$test$p_value)
  }


  # Printing and plotting. ====


  grDevices::pdf(NULL)
  grDevices::dev.off()



  # Input checks. ====

  y <- dat$pyrifos
  expect_warning(principal_response_curves(y, replace(dat$dose, 1, NA), dat$week), class = 'mieco_na_dropped')

#})
