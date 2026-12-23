# (Validation tier. The build tier's tests/full/build/test-plsda.r has the rest.)

#test_that("plsda", {

  # Inputs and reference results, written by data-raw/expected/plsda.r.
  ref <- readRDS(file.path('..', 'expected', 'plsda.rds'))

  fit_case <- function (cs, cpus = 1, counts = cs$counts, ...)
    plsda(counts, cs$groups, norm = cs$norm, pseudocount = cs$pseudocount,
          scale = cs$scale, n_axes = cs$k, cpus = cpus, ...)

  case <- function (name) {
    for (cs in ref$cases) if (cs$name == name) return (cs)
    stop('no case ', name)
  }

  # `x` with each column's sign matched to `y`'s.
  match_signs <- function (x, y) {
    x <- unclass(x)
    attributes(x) <- list(dim = dim(x))
    sweep(x, 2, sign(colSums(x * y)), '*')
  }

  # VIP straight from the formula (Wold et al. 2001; Mehmood et al. 2012),
  # for the first a components, a = 1..k.
  vip_formula <- function (ord) {
    w   <- attr(ord, 'weights')
    ssy <- colSums(unclass(ord)^2) * colSums(attr(ord, 'y_loadings')^2)
    p   <- nrow(w)
    vapply(seq_len(ncol(w)), function (a) {
      ws <- w[, seq_len(a), drop = FALSE]
      sqrt(p * colSums(t(ws^2) * ssy[seq_len(a)]) / sum(ssy[seq_len(a)]))
    }, numeric(p))
  }



  # Same as scikit-learn's PLSRegression and mixOmics::plsda(), up to the
  # sign of each component: stored results, so at home only. ====

  if (at_home()) {

    for (cs in ref$cases) {

      lbl <- cs$name
      ord <- fit_case(cs)
      k   <- cs$k
      sk  <- cs$expected$sklearn

      expect_identical(dim(ord), c(nrow(cs$counts), as.integer(k)), info = lbl)
      expect_identical(rownames(ord), rownames(cs$counts), info = lbl)
      expect_identical(colnames(ord), paste0('PLSDA', seq_len(k)), info = lbl)

      expect_equal(match_signs(ord, sk$scores), sk$scores, tolerance = 1e-10, info = lbl)
      s <- sign(colSums(unclass(ord) * sk$scores))
      expect_equal(unname(sweep(attr(ord, 'weights'),    2, s, '*')), unname(sk$weights),    tolerance = 1e-10, info = lbl)
      expect_equal(unname(sweep(attr(ord, 'loadings'),   2, s, '*')), unname(sk$loadings),   tolerance = 1e-10, info = lbl)
      expect_equal(unname(sweep(attr(ord, 'y_loadings'), 2, s, '*')), unname(sk$y_loadings), tolerance = 1e-10, info = lbl)

      # scikit-learn's defaults: NIPALS converges at once with two groups.
      skd <- cs$expected$sklearn_default
      if (!is.null(skd))
        expect_equal(match_signs(ord, skd$scores), skd$scores, tolerance = 1e-10, info = lbl)

      mx <- cs$expected$mixomics
      if (!is.null(mx)) {
        expect_equal(match_signs(ord, mx$scores), mx$scores, tolerance = 1e-10, info = lbl)
        expect_equal(match_signs(attr(ord, 'weights'), mx$weights), mx$weights, tolerance = 1e-10, info = lbl)
        expect_equal(attr(ord, 'prop'), mx$prop, tolerance = 1e-10, info = lbl)
        if (cs$scale) {
          expect_equal(unname(attr(ord, 'vip')), mx$vip, tolerance = 1e-10, info = lbl)
        } else {
          # mixOmics weights each component by its squared correlations with
          # the dummy columns, which is the same only when they are scaled.
          w   <- attr(ord, 'weights')
          y   <- outer(as.integer(cs$groups), seq_along(levels(cs$groups)), '==') + 0
          ssy <- colSums(stats::cor(y, unclass(ord)[, ])^2)
          mv  <- vapply(seq_len(k), function (a)
            sqrt(nrow(w) * colSums(t(w[, seq_len(a), drop = FALSE]^2) * ssy[seq_len(a)]) / sum(ssy[seq_len(a)])),
            numeric(nrow(w)) )
          expect_equal(unname(mv), mx$vip, tolerance = 1e-10, info = lbl)
          expect_false(isTRUE(all.equal(unname(attr(ord, 'vip')), mx$vip)), info = lbl)
        }
      }

      # eig and trace: prop * trace, and the variance of the normalized
      # (scaled) table.
      x <- cs$x
      if (cs$scale) {
        x <- x[, apply(x, 2, stats::sd) > 0, drop = FALSE]
        x <- scale(x)
      }
      expect_equal(attr(ord, 'trace'), sum(apply(x, 2, stats::var)), tolerance = 1e-10, info = lbl)
      expect_equal(attr(ord, 'eig'), attr(ord, 'prop') * attr(ord, 'trace'), tolerance = 1e-12, info = lbl)

      expect_equal(attr(ord, 'vip'), vip_formula(ord), tolerance = 1e-12, check.attributes = FALSE, info = lbl)
    }


    # Sparse input: the same results.
    cs  <- case('big_site')
    ord <- fit_case(cs)
    if (requireNamespace('Matrix', quietly = TRUE)) {
      expect_equal(fit_case(cs, counts = Matrix::Matrix(cs$counts, sparse = TRUE)), ord, tolerance = 1e-12)
      expect_equal(fit_case(cs, counts = methods::as(Matrix::Matrix(cs$counts, sparse = TRUE), 'TsparseMatrix')), ord, tolerance = 1e-12)
    }
    if (requireNamespace('slam', quietly = TRUE))
      expect_equal(fit_case(cs, counts = slam::as.simple_triplet_matrix(cs$counts)), ord, tolerance = 1e-12)
    expect_equal(no_mieco(fit_case(cs, counts = t(cs$counts), margin = 2L)), no_mieco(ord), tolerance = 1e-12)
  }

#})
