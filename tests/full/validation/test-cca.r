# (Validation tier. The build tier's tests/full/build/test-cca.r has the rest.)

#test_that("cca", {

  # Inputs and reference results, written by data-raw/expected/cca.r.
  ref <- readRDS(file.path('..', 'expected', 'cca.rds'))

  # Threads compared for identical results.
  max_cpus <- 4L

  case_formula <- function (cs) {
    rhs <- c(cs$constraints, if (!is.null(cs$conditions)) paste0('Condition(', cs$conditions, ')'))
    if (length(rhs) == 0) return (NULL)
    stats::as.formula(paste('~', paste(rhs, collapse = ' + ')))
  }

  fit_case <- function (cs, cpus = 1, counts = cs$counts, ...) {
    f <- case_formula(cs)
    suppressMessages(if (is.null(f)) {
      cca(counts, n_axes = cs$k, permutations = cs$permutations, cpus = cpus, ...)
    } else {
      cca(counts, data = cs$data, formula = f, n_axes = cs$k,
          permutations = cs$permutations, cpus = cpus, ...)
    })
  }

  case <- function (name) {
    for (cs in ref$cases) if (cs$name == name) return (cs)
    stop('no case ', name)
  }



  # Same as vegan::cca(), up to the sign of each axis: stored results, so at
  # home only. ====


  for (cs in ref$cases) {

    exp <- cs$expected
    k   <- ncol(exp$sites)
    lbl <- cs$name

    if (is.null(cs$warn)) {
      ord <- fit_case(cs)
    } else {
      expect_warning(ord <- fit_case(cs), cs$warn, info = lbl)
    }

    expect_identical(dim(ord), c(nrow(cs$counts), k), info = lbl)
    expect_identical(dimnames(ord), dimnames(exp$sites), info = lbl)

    # Flip axes to match the reference.
    s <- sign(colSums(unclass(ord) * exp$sites))
    expect_equal(sweep(unclass(ord), 2, s, '*'), exp$sites, check.attributes = FALSE, tolerance = 1e-10, info = lbl)

    ld <- attr(ord, 'loadings')
    expect_identical(dimnames(ld), dimnames(exp$loadings), info = lbl)
    expect_equal(sweep(ld, 2, s, '*'), exp$loadings, tolerance = 1e-10, info = lbl)

    expect_equal(attr(ord, 'eig'),             exp$eig,             tolerance = 1e-10, info = lbl)
    expect_equal(attr(ord, 'prop'),            exp$prop,            tolerance = 1e-10, info = lbl)
    expect_equal(attr(ord, 'trace'),           exp$trace,           tolerance = 1e-10, info = lbl)
    expect_equal(
      attr(ord, 'inertia'),
      c(conditional = exp$conditional, constrained = exp$constrained, unconstrained = exp$unconstrained),
      tolerance = 1e-10, info = lbl )
    expect_equal(attr(ord, 'constrained_eig'), exp$constrained_eig, tolerance = 1e-10, info = lbl)

    # vegan gives no R-squared without constraints; cca() gives 0.
    if (length(exp$r_squared) == 0) {
      expect_identical(attr(ord, 'r_squared'),     0, info = lbl)
      expect_identical(attr(ord, 'adj_r_squared'), 0, info = lbl)
    } else {
      expect_equal(attr(ord, 'r_squared'), exp$r_squared, tolerance = 1e-10, info = lbl)
      if (length(exp$adj_r_squared) == 0) { # No residual inertia.
        expect_identical(attr(ord, 'adj_r_squared'), NA_real_, info = lbl)
      } else {
        expect_equal(attr(ord, 'adj_r_squared'), exp$adj_r_squared, tolerance = 1e-10, info = lbl)
      }
    }

    bp <- attr(ord, 'biplot')
    if (is.null(exp$biplot)) { # No constraints.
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



  # Result format. ====

  cs  <- case('dune, factor + numeric')

  # The total inertia is Pearson's chi-square over the grand total.
  x  <- cs$counts



  # The adjusted R-squared, by permutation. ====

  meta <- cs$data



  # Ways to give the model, as rda(). ====

  counts <- x



  # Sparse and dense input, and either margin, give the same result. ====

  d1 <- cca(counts, data = meta, formula = ~ Management + Condition(A1), n_axes = 5, cpus = 1)
  tc <- t(counts)
  if (requireNamespace('Matrix', quietly = TRUE)) {
    sp <- Matrix::Matrix(tc, sparse = TRUE)
    expect_true(inherits(sp, 'dgCMatrix'))
    expect_equal(no_mieco(cca(sp, data = meta, formula = ~ Management + Condition(A1), margin = 2,
                     n_axes = 5, cpus = 1)), no_mieco(d1), tolerance = 1e-12)
  }



  # Deterministic, for any number of threads. ====

  for (nm in c('n = 110, partial', 'n = 110, 2 groups', 'varespec, 12 numeric')) {
    cs  <- case(nm)
    ord <- fit_case(cs, cpus = 1)
    expect_identical(fit_case(cs, cpus = 1),        ord, info = nm)
    expect_identical(fit_case(cs, cpus = 2),        ord, info = nm)
    expect_identical(fit_case(cs, cpus = max_cpus), ord, info = nm)
    expect_identical(fit_case(cs, cpus = 3), ord, info = nm)
  }

  # A larger, sparse table, where the products run in several blocks, and
  # random permutations for the adjusted R-squared.
  set.seed(7)
  nb   <- 300
  bigc <- matrix(rpois(nb * 150, 2) * rbinom(nb * 150, 1, 0.2), nb, 150,
                 dimnames = list(paste0('S', 1:nb), paste0('F', 1:150)))
  bigc[, 1] <- bigc[, 1] + 1
  bigm <- data.frame(row.names = rownames(bigc), g = rep(letters[1:3], each = 100), x = rnorm(nb))
  ob   <- cca(bigc, data = bigm, formula = ~ g + Condition(x), n_axes = 6, cpus = 1)
  expect_identical(colnames(ob), c('CCA1', 'CCA2', paste0('CA', 1:4)))
  expect_identical(cca(bigc, data = bigm, formula = ~ g + Condition(x), n_axes = 6, cpus = max_cpus), ob)
  oa <- cca(bigc, data = bigm, formula = ~ g + x, n_axes = 3, permutations = 200, cpus = 1)
  expect_identical(cca(bigc, data = bigm, formula = ~ g + x, n_axes = 3, permutations = 200, cpus = max_cpus), oa)

  # Unconstrained axes are weighted-orthogonal to the constraints, the
  # conditions and the constant.
  rb  <- rowSums(bigc) / sum(bigc)
  des <- cbind(1, model.matrix(~ g + x, bigm)[, -1])
  ca_ <- unclass(ob)[, 3:6]
  wc  <- crossprod(des * rb, ca_) / sqrt(crossprod(des ^ 2, rb) %*% t(crossprod(ca_ ^ 2, rb)))
  expect_true(max(abs(wc)) < 1e-10)


  # Edge cases. ====


  # A single non-zero cell per sample, all in one feature: no inertia.
  expect_warning(os <- cca(matrix(c(1, 2, 3, 0, 0, 0), 3), c(1, 2, 4), cpus = 1), 'The result has no axes')
  expect_identical(ncol(os), 0L)
  expect_identical(attr(os, 'trace'), 0)

  # No variation at all: no axes, with a warning.
  expect_warning(oz <- cca(matrix(1, 5, 3), c(1, 2, 3, 4, 6), cpus = 1), 'The result has no axes')
  expect_identical(ncol(oz), 0L)

#})
