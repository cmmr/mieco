# (Validation tier. The build tier's tests/full/build/test-rda.r has the rest.)

#test_that("rda", {

  # Inputs and reference results, written by data-raw/expected/rda.r.
  ref <- readRDS(file.path('..', 'expected', 'rda.rds'))

  # Threads: on CRAN, at most 2 (_R_CHECK_LIMIT_CORES_).
  max_cpus <- if (at_home()) 4L else 2L

  case_formula <- function (cs) {
    rhs <- c(cs$constraints, if (!is.null(cs$conditions)) paste0('Condition(', cs$conditions, ')'))
    if (length(rhs) == 0) return (NULL)
    stats::as.formula(paste('~', paste(rhs, collapse = ' + ')))
  }

  fit_case <- function (cs, cpus = 1, counts = cs$counts, ...) {
    f <- case_formula(cs)
    suppressMessages(if (is.null(f)) {
      rda(counts, norm = cs$norm, pseudocount = cs$pseudocount, scale = cs$scale,
          n_axes = cs$k, cpus = cpus, ...)
    } else {
      rda(counts, data = cs$data, formula = f, norm = cs$norm,
          pseudocount = cs$pseudocount, scale = cs$scale, n_axes = cs$k, cpus = cpus, ...)
    })
  }

  case <- function (name) {
    for (cs in ref$cases) if (cs$name == name) return (cs)
    stop('no case ', name)
  }



  # Same as vegan::rda(), up to the sign of each axis: stored results, so at
  # home only. ====

  if (at_home()) {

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

      # vegan gives no R-squared without constraints; rda() gives 0.
      if (length(exp$r_squared) == 0) {
        expect_identical(attr(ord, 'r_squared'),     0, info = lbl)
        expect_identical(attr(ord, 'adj_r_squared'), 0, info = lbl)
      } else {
        expect_equal(attr(ord, 'r_squared'),     exp$r_squared,     tolerance = 1e-10, info = lbl)
        expect_equal(attr(ord, 'adj_r_squared'), exp$adj_r_squared, tolerance = 1e-10, info = lbl)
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


    # The permutation test of an RDA is PERMANOVA of Euclidean distances
    # between the normalized samples: vegan's anova.cca() pseudo-F and
    # p-value, for the same permutations.
    pr <- ref$perm
    de <- euclidean(pr$counts, norm = 'hellinger', cpus = 1)
    for (m in pr[c('full', 'partial')]) {
      pm <- permanova(de, data = pr$data, formula = stats::as.formula(m$formula),
                      permutations = pr$permutations, cpus = 1)
      expect_equal(unname(pm$statistic), m$f, tolerance = 1e-10, info = m$formula)
      expect_equal(pm$p_value, m$p, info = m$formula)
      ord <- rda(pr$counts, data = pr$data, formula = stats::as.formula(m$formula), norm = 'hellinger', cpus = 1)
      if (m$formula == '~ Management + A1')
        expect_equal(attr(ord, 'r_squared'), pm$r2, tolerance = 1e-10)
    }


    # scikit-bio's rda() in scaling 2, every axis. Its "eigvals" are
    # singular values s of the centred table: rda()'s eig is s^2 / (n - 1).
    sk  <- ref$skbio
    m   <- ncol(sk$sites)
    ord <- rda(sk$counts, data = sk$x, formula = ~ ManagementHF + ManagementNM + ManagementSF + A1,
               norm = 'hellinger', n_axes = m, cpus = 1)
    expect_identical(ncol(ord), m)
    s <- sign(colSums(unclass(ord) * sk$sites))
    expect_equal(sweep(unclass(ord), 2, s, '*'),         sk$sites,   check.attributes = FALSE, tolerance = 1e-10)
    expect_equal(sweep(attr(ord, 'loadings'), 2, s, '*'), sk$species, check.attributes = FALSE, tolerance = 1e-10)
    expect_equal(sweep(attr(ord, 'biplot'), 2, s, '*'),   sk$biplot,  check.attributes = FALSE, tolerance = 1e-10)
    expect_equal(attr(ord, 'eig'), unname(sk$eigvals ^ 2 / (nrow(sk$counts) - 1)), tolerance = 1e-10)
  }



  # Result format. ====

  cs  <- case('dune, hellinger, factor + numeric')



  # Ways to give the model, as dbrda(). ====

  counts <- cs$counts
  meta   <- cs$data



  # Unconstrained: a PCA. Same eig, prop and trace as pca(), and the same
  # directions, in vegan's scaling 2. ====

  for (sc in c(FALSE, TRUE)) {
    for (nm in c('none', 'hellinger', 'clr')) {
      lbl <- paste(nm, sc)
      pc  <- pca(counts, norm = nm, pseudocount = if (nm == 'clr') 1, scale = sc, n_axes = 4, cpus = 1)
      ru  <- rda(counts, norm = nm, pseudocount = if (nm == 'clr') 1, scale = sc, n_axes = 4, cpus = 1)
      n   <- nrow(counts)
      expect_identical(colnames(ru), colnames(pc), info = lbl)
      expect_equal(attr(ru, 'eig'),   attr(pc, 'eig'),   tolerance = 1e-10, info = lbl)
      expect_equal(attr(ru, 'prop'),  attr(pc, 'prop'),  tolerance = 1e-10, info = lbl)
      expect_equal(attr(ru, 'trace'), attr(pc, 'trace'), tolerance = 1e-12, info = lbl)
      const <- sqrt(sqrt((n - 1) * attr(pc, 'trace'))) / sqrt((n - 1) * attr(pc, 'eig'))
      s     <- sign(colSums(unclass(ru) * unclass(pc)))
      expect_equal(sweep(unclass(ru), 2, s, '*'), sweep(unclass(pc), 2, const, '*'),
                   check.attributes = FALSE, tolerance = 1e-8, info = lbl)
      # Species scores: pca()'s unit loadings times sqrt(eig / trace) * const.
      lc <- sqrt(attr(pc, 'eig') / attr(pc, 'trace')) * sqrt(sqrt((n - 1) * attr(pc, 'trace')))
      expect_equal(sweep(attr(ru, 'loadings'), 2, s, '*'), sweep(attr(pc, 'loadings'), 2, lc, '*'),
                   check.attributes = FALSE, tolerance = 1e-8, info = lbl)
      expect_equal(attr(ru, 'inertia')[['unconstrained']], attr(ru, 'trace'), info = lbl)
    }
  }



  # Sparse and dense input, and either margin, give the same result. ====

  for (nm in c('hellinger', 'clr', 'none')) {
    pc  <- if (nm == 'clr') 0.5
    d1  <- rda(counts, data = meta, formula = ~ Management + Condition(A1), norm = nm,
               pseudocount = pc, n_axes = 5, cpus = 1)
    tc  <- t(counts)
    expect_identical(no_mieco(rda(tc, data = meta, formula = ~ Management + Condition(A1), margin = 2,
                         norm = nm, pseudocount = pc, n_axes = 5, cpus = 1)), no_mieco(d1), info = nm)
    if (requireNamespace('Matrix', quietly = TRUE)) {
      sp <- Matrix::Matrix(tc, sparse = TRUE)
      expect_true(inherits(sp, 'dgCMatrix'))
      expect_equal(no_mieco(rda(sp, data = meta, formula = ~ Management + Condition(A1), margin = 2,
                       norm = nm, pseudocount = pc, n_axes = 5, cpus = 1)), no_mieco(d1), tolerance = 1e-12, info = nm)
    }
    if (requireNamespace('slam', quietly = TRUE)) {
      st <- slam::as.simple_triplet_matrix(counts)
      expect_equal(rda(st, data = meta, formula = ~ Management + Condition(A1),
                       norm = nm, pseudocount = pc, n_axes = 5, cpus = 1), d1, tolerance = 1e-12, info = nm)
    }
  }



  # Deterministic, for any number of threads. ====

  for (nm in c('n = 110, hellinger, partial', 'n = 110, none, partial', 'dune, scale')) {
    cs  <- case(nm)
    ord <- fit_case(cs, cpus = 1)
    expect_identical(fit_case(cs, cpus = 1),        ord, info = nm)
    expect_identical(fit_case(cs, cpus = 2),        ord, info = nm)
    expect_identical(fit_case(cs, cpus = max_cpus), ord, info = nm)
    if (at_home()) expect_identical(fit_case(cs, cpus = 3), ord, info = nm)
  }

  # A larger, sparse table, where the products run in several blocks.
  set.seed(7)


  # Edge cases. ====


  # No variation at all: no axes, with a warning.
  expect_warning(oz <- rda(matrix(1, 5, 3), c(1, 2, 3, 4, 6), cpus = 1), 'The result has no axes')
  expect_identical(ncol(oz), 0L)
  expect_identical(attr(oz, 'trace'), 0)

#})
