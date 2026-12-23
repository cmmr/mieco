# (Validation tier. The build tier's tests/full/build/test-lda.r has the rest.)

#test_that("lda", {

  # Inputs and reference results, written by data-raw/expected/lda.r.
  ref <- readRDS(file.path('..', 'expected', 'lda.rds'))

  # Threads compared for identical results.
  max_cpus <- 4L

  fit_case <- function (cs, cpus = 1, counts = cs$counts, ...)
    lda(counts, cs$groups, norm = cs$norm, pseudocount = cs$pseudocount,
        prior = cs$prior, cpus = cpus, ...)

  case <- function (name) {
    for (cs in ref$cases) if (cs$name == name) return (cs)
    stop('no case ', name)
  }

  # `x` (without attributes) with each column's sign matched to `y`'s.
  match_signs <- function (x, y) {
    x <- unclass(x)
    attributes(x) <- list(dim = dim(x))
    sweep(x, 2, sign(colSums(x * y)), '*')
  }



  # Same as MASS::lda() and scikit-learn's LinearDiscriminantAnalysis, up to
  # the sign of each axis (and, for scikit-learn, a constant factor):
  # stored results. ====


  for (cs in ref$cases) {

    lbl <- cs$name
    n   <- nrow(cs$x)
    g   <- nlevels(cs$groups)
    ms  <- cs$expected$mass
    sk  <- cs$expected$sklearn
    r   <- length(ms$svd)
    ord <- fit_case(cs, n_axes = r)

    expect_identical(dim(ord), c(n, r), info = lbl)
    expect_identical(rownames(ord), rownames(cs$counts), info = lbl)
    expect_identical(colnames(ord), paste0('LD', seq_len(r)), info = lbl)

    # MASS: scores, scaling, eig = svd^2, proportion of trace, means, prior.
    expect_equal(match_signs(ord, ms$scores), ms$scores, tolerance = 1e-10, info = lbl)
    s <- sign(colSums(unclass(ord) * ms$scores))
    expect_equal(unname(sweep(attr(ord, 'scaling'), 2, s, '*')), ms$scaling, tolerance = 1e-10, info = lbl)
    expect_equal(attr(ord, 'eig'), ms$svd^2, tolerance = 1e-10, info = lbl)
    expect_equal(attr(ord, 'prop'), ms$svd^2 / sum(ms$svd^2), tolerance = 1e-10, info = lbl)
    expect_equal(unname(attr(ord, 'means')), ms$means, tolerance = 1e-12, info = lbl)
    expect_equal(unname(attr(ord, 'prior')), ms$prior, tolerance = 1e-15, info = lbl)

    # scikit-learn: the same axes, larger by sqrt(n / (n - g)).
    f <- sqrt(n / (n - g))
    expect_equal(match_signs(ord, sk$scores) * f, sk$scores, tolerance = 1e-10, info = lbl)
    expect_equal(unname(sweep(attr(ord, 'scaling'), 2, s * f, '*')),
                 unname(sweep(sk$scalings, 2, sign(colSums(sk$scores * ms$scores)), '*')),
                 tolerance = 1e-10, info = lbl)
    expect_equal(attr(ord, 'prop'), sk$evr[seq_len(r)], tolerance = 1e-10, info = lbl)
    expect_equal(unname(attr(ord, 'means')), sk$means, tolerance = 1e-12, info = lbl)

    # The scores are the table, minus prior %*% means, times scaling.
    xbar <- drop(attr(ord, 'prior') %*% attr(ord, 'means'))
    expect_equal(unname(xbar), sk$xbar, tolerance = 1e-12, info = lbl)
    expect_equal(matrix(unclass(ord), n), sweep(cs$x, 2, xbar) %*% attr(ord, 'scaling'),
                 tolerance = 1e-12, check.attributes = FALSE, info = lbl)

    # Leave-one-out classification (the core of capda()): MASS's CV = TRUE
    # for every number of leading columns.
    pr  <- unname(attr(ord, 'prior'))
    loo <- mieco:::lda_loo(cs$x, cs$groups, pr, 1L)
    expect_identical(loo$class, ms$loo_class, info = lbl)
    expect_equal(loo$posterior, ms$loo_post, tolerance = 1e-10, info = lbl)
  }


  # Sparse input: the same results.
  cs  <- case('big_site')
  ord <- fit_case(cs)
  if (requireNamespace('Matrix', quietly = TRUE)) {
    expect_equal(fit_case(cs, counts = Matrix::Matrix(cs$counts, sparse = TRUE)), ord, tolerance = 1e-12)
    expect_equal(fit_case(cs, counts = methods::as(Matrix::Matrix(cs$counts, sparse = TRUE), 'TsparseMatrix')), ord, tolerance = 1e-12)
  }



  # Identical for any number of threads. ====

  big <- local({
    set.seed(3)
    n <- 700
    m <- matrix(rpois(n * 150, 3), n, 150, dimnames = list(paste0('S', 1:n), paste0('F', 1:150)))
    g <- factor(sample(letters[1:5], n, TRUE))
    m[g == 'b', 1:5] <- m[g == 'b', 1:5] + 2
    list(m = m, g = g)
  })
  for (nm in c('big_site', 'iris', 'big')) {
    if (nm == 'big') { x <- big$m; gr <- big$g } else { x <- case(nm)$counts; gr <- case(nm)$groups }
    one <- lda(x, gr, cpus = 1)
    lo1 <- mieco:::lda_loo(x + 0, gr, as.vector(table(gr)) / length(gr), 1L)
    for (cpus in unique(c(2L, max_cpus))) {
      expect_identical(lda(x, gr, cpus = cpus), one, info = paste(nm, cpus))
      expect_identical(mieco:::lda_loo(x + 0, gr, as.vector(table(gr)) / length(gr), cpus), lo1, info = paste(nm, cpus))
    }
  }

#})
