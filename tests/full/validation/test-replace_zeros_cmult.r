# (Validation tier. The build tier's tests/full/build/test-replace_zeros_cmult.r has the rest.)

#test_that("replace_zeros_czm, _gbm, _sq, _bl", {

  ref <- readRDS(file.path('..', 'expected', 'replace_zeros_cmult.rds'))

  plain  <- function (x) { attributes(x) <- list(dim = dim(x)); x }
  maxrel <- function (a, b) max(abs(plain(a) - b) / abs(b))

  fns <- list(czm = replace_zeros_czm, gbm = replace_zeros_gbm,
              sq = replace_zeros_sq, bl = replace_zeros_bl)

  run <- function (cs, x, ...) {
    args <- list(x, frac = cs$frac, adjust = cs$adjust, ...)
    if (cs$method == 'czm') args$threshold <- cs$threshold
    suppressWarnings(do.call(fns[[cs$method]], args))  # probe_real isn't whole
  }


  # -----------------------------------------------------------------------
  # zCompositions 1.6.2 cmultRepl(output = "prop", z.delete = FALSE)
  # -----------------------------------------------------------------------

  for (cs in ref$cases) {
    x <- ref$tables[[cs$table]]
    r <- run(cs, x)
    expect_true(maxrel(r, cs$result) < 1e-13, info = cs$id)
    expect_identical(attr(r, 'method'), cs$method, info = cs$id)
    expect_identical(attr(r, 'n_replaced'), as.double(sum(x == 0)), info = cs$id)

    # Features x samples gives the transpose.
    r2 <- run(cs, t(x), margin = 2L)
    expect_identical(plain(r2), t(plain(r)), info = cs$id)

    # Sparse tables give the same bits.
    if (requireNamespace('Matrix', quietly = TRUE)) {
      expect_identical(run(cs, Matrix::Matrix(x, sparse = TRUE)), r, info = cs$id)
      expect_identical(plain(run(cs, Matrix::Matrix(t(x), sparse = TRUE), margin = 2L)),
                       plain(r2), info = cs$id)
    }
    if (requireNamespace('slam', quietly = TRUE))
      expect_identical(run(cs, slam::as.simple_triplet_matrix(x)), r, info = cs$id)
  }


  # -----------------------------------------------------------------------
  # Properties
  # -----------------------------------------------------------------------

  set.seed(1)
  m <- matrix(rpois(30 * 20, 20), 30, 20, dimnames = list(paste0('S', 1:30), paste0('F', 1:20)))
  m[runif(length(m)) < 0.4] <- 0

  for (id in names(fns)) {
    r <- fns[[id]](m)
    expect_true(is.matrix(r) && is.double(r), info = id)
    expect_identical(dimnames(r), dimnames(m), info = id)
    expect_identical(names(attributes(r)), c('dim', 'dimnames', 'method', 'n_adjusted', 'n_replaced', 'class', '.mieco'), info = id)
    expect_identical(attr(r, 'method'), id, info = id)
    expect_identical(attr(r, 'n_replaced'), as.double(sum(m == 0)), info = id)
    expect_true(attr(r, 'n_adjusted') >= 0 && attr(r, 'n_adjusted') <= sum(m == 0), info = id)
    expect_identical(attr(fns[[id]](m, adjust = FALSE), 'n_adjusted'), 0, info = id)
    expect_true(all(r > 0), info = id)
    expect_true(max(abs(rowSums(r) - 1)) < 1e-15, info = id)

    # Non-zero parts keep their ratios.
    for (i in c(1, 17, 30)) {
      nz <- which(m[i, ] > 0)
      expect_equal(unname(r[i, nz] / r[i, nz[1]]), unname(m[i, nz] / m[i, nz[1]]), tolerance = 1e-14, info = id)
    }

    # Same inputs, same bits; and through the wrapper.
    expect_identical(fns[[id]](m), r, info = id)
    expect_identical(replace_zeros(m, id), r, info = id)
    expect_identical(replace_zeros(t(m), id, margin = 2L, frac = 0.5),
                     fns[[id]](t(m), margin = 2L, frac = 0.5), info = id)

    # Input types.
    mi <- m; storage.mode(mi) <- 'integer'
    expect_identical(fns[[id]](mi), r, info = id)
    expect_identical(fns[[id]](as.data.frame(m)), r, info = id)
    expect_null(dimnames(fns[[id]](unname(m))), info = id)
    expect_identical(plain(fns[[id]](unname(m))), plain(r), info = id)
    if (requireNamespace('Matrix', quietly = TRUE))
      expect_identical(fns[[id]](methods::as(Matrix::Matrix(m, sparse = TRUE), 'TsparseMatrix')), r, info = id)

    # No zeros: proportions.
    expect_equal(plain(fns[[id]](m + 1)), plain((m + 1) / rowSums(m + 1)), tolerance = 1e-15, info = id)
    expect_identical(attr(fns[[id]](m + 1), 'n_replaced'), 0, info = id)

    # Downstream: no pseudocount needed.
    expect_silent(aitchison(r))
    expect_silent(ilr(r))
  }

#})
