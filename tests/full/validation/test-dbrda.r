# (Validation tier. The build tier's tests/full/build/test-dbrda.r has the rest.)

#test_that("dbrda", {

  # Inputs and reference results, written by data-raw/expected/dbrda.r.
  ref <- readRDS(file.path('..', 'expected', 'dbrda.rds'))

  case_formula <- function (cs) {
    rhs <- c(cs$constraints, if (!is.null(cs$conditions)) paste0('Condition(', cs$conditions, ')'))
    stats::as.formula(paste('~', paste(rhs, collapse = ' + ')))
  }

  fit_case <- function (cs, cpus = 1) {
    if (is.null(cs$dm)) cs$dm <- dist(cs$counts)
    suppressMessages(dbrda(cs$dm, data = cs$data, formula = case_formula(cs), n_axes = cs$k, cpus = cpus))
  }



  # Same as the reference, up to the sign of each axis: stored results. ====


  for (cs in ref$cases) {

    exp <- cs$expected
    k   <- ncol(exp$sites)
    lbl <- cs$name

    # Euclidean distances between counts, or the distances themselves.
    if (is.null(cs$dm)) cs$dm <- dist(cs$counts)

    if (is.null(cs$warn)) {
      ord <- fit_case(cs)
    } else {
      expect_warning(ord <- fit_case(cs), cs$warn, info = lbl)
    }

    expect_identical(dim(ord), c(attr(cs$dm, 'Size'), k), info = lbl)
    expect_identical(dimnames(ord), dimnames(exp$sites), info = lbl)

    # Flip axes to match the reference.
    s <- sign(colSums(unclass(ord) * exp$sites))
    expect_equal(sweep(unclass(ord), 2, s, '*'), exp$sites, check.attributes = FALSE, tolerance = 1e-10, info = lbl)

    expect_equal(attr(ord, 'eig'),             exp$eig,             tolerance = 1e-10, info = lbl)
    expect_equal(attr(ord, 'prop'),            exp$prop,            tolerance = 1e-10, info = lbl)
    expect_equal(attr(ord, 'trace'),           exp$trace,           tolerance = 1e-10, info = lbl)
    expect_equal(
      attr(ord, 'inertia'),
      c(conditional = exp$conditional, constrained = exp$constrained, unconstrained = exp$unconstrained),
      tolerance = 1e-10, info = lbl )
    expect_equal(attr(ord, 'constrained_eig'), exp$constrained_eig, tolerance = 1e-10, info = lbl)

    # vegan gives no R-squared without constraints; dbrda() gives 0.
    if (length(exp$r_squared) == 0) {
      expect_identical(attr(ord, 'r_squared'),     0, info = lbl)
      expect_identical(attr(ord, 'adj_r_squared'), 0, info = lbl)
    } else {
      expect_equal(attr(ord, 'r_squared'),     exp$r_squared,     tolerance = 1e-10, info = lbl)
      expect_equal(attr(ord, 'adj_r_squared'), exp$adj_r_squared, tolerance = 1e-10, info = lbl)
    }

    bp <- attr(ord, 'biplot')
    if (is.null(exp$biplot)) { # Conditions only: no constraints.
      expect_identical(nrow(bp), 0L, info = lbl)
    } else {
      expect_identical(dimnames(bp), dimnames(exp$biplot), info = lbl)
      expect_equal(sweep(bp, 2, s, '*'), exp$biplot, tolerance = 1e-10, info = lbl)
    }

    cn <- attr(ord, 'centroids')
    if (is.null(exp$centroids)) {
      expect_null(cn, info = lbl)
    } else {
      expect_identical(dimnames(cn), dimnames(exp$centroids), info = lbl)
      expect_equal(sweep(cn, 2, s, '*'), exp$centroids, tolerance = 1e-10, info = lbl)
    }
  }

#})
