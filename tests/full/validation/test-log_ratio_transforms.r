# (Validation tier. The build tier's tests/full/build/test-log_ratio_transforms.r has the rest.)

#test_that("log_ratio_transforms", {

  # alr() and ilr(): scikit-bio 0.7.4's outputs (data-raw/expected/
  # log_ratio_transforms.py), compositions' as a cross-check, identities with
  # normalize(norm = 'clr') and aitchison(), and argument checks.


  ref <- readRDS(file.path('..', 'expected', 'log_ratio_transforms.rds'))

  # Relative difference, scaled by the largest value.
  rel <- function (a, b) max(abs(a - b)) / max(1, max(abs(b)))

  # The values alone, as a matrix: no dimnames or other attributes.
  plain <- function (m) { attributes(m) <- list(dim = dim(m)); m }


  # -----------------------------------------------------------------------
  # scikit-bio's outputs
  # -----------------------------------------------------------------------

  for (i in seq_along(ref$skbio)) {
    cs  <- ref$skbio[[i]]
    tab <- ref$tables[[cs$table]]
    pc  <- if (cs$pc == 0) NULL else cs$pc
    info <- paste(i, cs$table, cs$fn, cs$ref_idx, cs$kind)

    res <- if (cs$fn == 'alr') {
      alr(tab, cs$ref_idx + 1L, pseudocount = pc, cpus = 1L)
    } else {
      ilr(tab, basis = cs$basis, pseudocount = pc, cpus = 1L)
    }

    if (cs$fn == 'alr') {
      # The same subtractions of the same logs: identical.
      expect_identical(plain(res), cs$result, info = info)
    } else {
      expect_true(rel(plain(res), cs$result) < 1e-12, info = info)
    }
    expect_identical(attr(res, 'pseudocount'), cs$pc, info = info)
  }


  # -----------------------------------------------------------------------
  # Identities
  # -----------------------------------------------------------------------

  set.seed(1)
  n <- 130L; D <- 9L
  cm <- matrix(rpois(n * D, 3) * rep(c(1, 5, 20), length.out = D), n, D, byrow = TRUE,
    dimnames = list(paste0('S', 1:n), paste0('F', 1:D)) )
  sbp <- rbind(
    c( 1,  1,  1,  1, -1, -1, -1, -1, -1),
    c( 1,  1, -1, -1,  0,  0,  0,  0,  0),
    c( 1, -1,  0,  0,  0,  0,  0,  0,  0),
    c( 0,  0,  1, -1,  0,  0,  0,  0,  0),
    c( 0,  0,  0,  0,  1,  1, -1, -1, -1),
    c( 0,  0,  0,  0,  1, -1,  0,  0,  0),
    c( 0,  0,  0,  0,  0,  0,  1, -1, -1),
    c( 0,  0,  0,  0,  0,  0,  0,  1, -1) )
  colnames(sbp) <- colnames(cm)
  rownames(sbp) <- paste0('b', 1:8)

  # SBP: its sbp_basis() matrix, and row names as coordinate names.
  rs <- ilr(cm, basis = sbp, pseudocount = 0.5)

  # Sparse and dense agree.
  if (requireNamespace('Matrix', quietly = TRUE)) {
    sp <- Matrix::Matrix(cm, sparse = TRUE)
    expect_identical(ilr(sp, pseudocount = 0.5), ilr(cm, pseudocount = 0.5))
    expect_identical(ilr(sp, basis = sbp, pseudocount = 0.5), rs)
    expect_identical(alr(sp, 3, pseudocount = 0.5), alr(cm, 3, pseudocount = 0.5))
    expect_identical(ilr(Matrix::t(sp), margin = 2L, pseudocount = 0.5),
                     ilr(t(cm), margin = 2L, pseudocount = 0.5))
    expect_identical(ilr(methods::as(sp, 'TsparseMatrix'), pseudocount = 0.5),
                     ilr(cm, pseudocount = 0.5))
  }

#})
