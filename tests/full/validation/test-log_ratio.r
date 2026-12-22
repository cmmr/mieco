# (Validation tier. The build tier's tests/full/build/test-log_ratio.r has the rest.)

#test_that("log_ratio", {

  # log_ratio() and balance(): scikit-bio 0.7.4's and Qurro 0.9.0's outputs
  # (data-raw/expected/log_ratio.py), compositions' balance() as a
  # cross-check, identities with ilr() and the base-R formulas, and argument
  # checks.

  ref <- readRDS(file.path('..', 'expected', 'log_ratio.rds'))

  # The values alone.
  plain <- function (v) { attributes(v) <- NULL; v }

  # A full SBP whose first row is num (+1) vs den (-1), the others chains.
  full_sbp <- function (num, den, D) {
    chain <- function (p) lapply(seq_len(length(p) - 1L), function (k) {
      r <- numeric(D); r[p[k]] <- 1; r[p[-seq_len(k)]] <- -1; r })
    first <- numeric(D); first[num] <- 1; first[den] <- -1
    rows  <- c(list(first), chain(num), chain(den))
    rest  <- setdiff(seq_len(D), c(num, den))
    if (length(rest)) {
      top <- numeric(D); top[c(num, den)] <- 1; top[rest] <- -1
      rows <- c(rows, list(top), chain(rest))
    }
    do.call(rbind, rows)
  }


  # -----------------------------------------------------------------------
  # References: scikit-bio, Qurro, compositions
  # -----------------------------------------------------------------------

  for (i in seq_along(ref$cases)) {
    cs <- ref$cases[[i]]
    x  <- ref$tables[[cs$table]]
    info <- paste(cs$table, i)

    if (cs$pc > 0) expect_message(balance(x, cs$num, cs$den), 'pseudocount = ', class = 'mieco_auto', info = info)
    b <- balance(x, cs$num, cs$den, pseudocount = if (cs$pc > 0) cs$pc)
    expect_identical(attr(b, 'pseudocount'), cs$pc, info = info)
    expect_equal(plain(b), cs$skbio,  tolerance = 1e-12, info = info)
    expect_equal(plain(b), cs$closed, tolerance = 1e-12, info = info)
    if (!is.null(ref$compositions))
      expect_equal(plain(b), ref$compositions$values[[i]], tolerance = 1e-12, info = info)

    # The matching ilr() coordinate, to the last bit.
    sbp <- full_sbp(cs$num, cs$den, ncol(x))
    expect_identical(plain(b), unname(ilr(x, sbp, pseudocount = if (cs$pc > 0) cs$pc)[, 1]), info = info)

    # Qurro's log ratio of the raw counts: NA where it drops a sample.
    l <- suppressWarnings(log_ratio(x, cs$num, cs$den, pseudocount = 0))
    if (cs$table != 'prop')
      expect_identical(plain(l), cs$qurro, info = info)
    base <- log(rowSums(x[, cs$num, drop = FALSE]) / rowSums(x[, cs$den, drop = FALSE]))
    base[!is.finite(base)] <- NA
    expect_equal(plain(l), base, tolerance = 1e-14, info = info)
    expect_equal(
      plain(log_ratio(x, cs$num, cs$den, pseudocount = 1)), cs$lr_pc1,
      tolerance = 1e-14, info = info )
  }


  # -----------------------------------------------------------------------
  # Selectors, names, attributes
  # -----------------------------------------------------------------------

  set.seed(1)
  x <- matrix(rpois(10 * 8, 4) + 1L, 10, 8,
    dimnames = list(paste0('s', 1:10), paste0('f', 1:8)) )
  lgl <- function (i) seq_len(8) %in% i

  for (fn in c(log_ratio, balance)) {
    a <- fn(x, c(2, 5), c(7, 1, 3))
    expect_identical(names(a), rownames(x))
    expect_identical(attr(a, 'numerator'),   c('f2', 'f5'))
    expect_identical(attr(a, 'denominator'), c('f1', 'f3', 'f7'))   # in feature order
    expect_identical(attr(a, 'pseudocount'), 0)
    expect_identical(no_mieco(fn(x, c('f5', 'f2'), c('f1', 'f3', 'f7'))), no_mieco(a))
    expect_identical(no_mieco(fn(x, lgl(c(2, 5)), lgl(c(1, 3, 7)))), no_mieco(a))
    expect_identical(no_mieco(fn(x, c('f2', 'f5'), c(1L, 3L, 7L))), no_mieco(a))          # mixed forms
    expect_identical(no_mieco(fn(x, factor(c('f2', 'f5')), lgl(c(1, 3, 7)))), no_mieco(a))

    # margin = 2: the same named vector.
    expect_identical(no_mieco(fn(t(x), c(2, 5), c(7, 1, 3), margin = 2)), no_mieco(a))

    # Other input types.
    expect_identical(no_mieco(fn(as.data.frame(x), c(2, 5), c(1, 3, 7))), no_mieco(a))
    expect_identical(no_mieco(fn(Matrix::Matrix(x, sparse = TRUE), c(2, 5), c(1, 3, 7))), no_mieco(a))
    expect_identical(no_mieco(fn(slam::as.simple_triplet_matrix(x), c(2, 5), c(1, 3, 7))), no_mieco(a))

    # Unnamed: indices as attributes, no names.
    u <- fn(unname(x), c(2, 5), c(7, 1, 3))
    expect_null(names(u))
    expect_identical(attr(u, 'numerator'),   c(2L, 5L))
    expect_identical(attr(u, 'denominator'), c(1L, 3L, 7L))
    expect_identical(plain(u), plain(a))

    # A vector is one sample.
    v <- fn(x[3, ], 1, 2)
    expect_identical(length(v), 1L)
    expect_identical(plain(v), plain(fn(x, 1, 2))[3])

    # Swapping the sides flips the sign; scale doesn't matter.
    expect_equal(plain(fn(x, c(1, 3, 7), c(2, 5))), -plain(a), tolerance = 1e-14)
    expect_equal(no_mieco(fn(x * 7.5, c(2, 5), c(1, 3, 7))), no_mieco(a), tolerance = 1e-14)
    expect_equal(no_mieco(fn(x / rowSums(x), c(2, 5), c(1, 3, 7))), no_mieco(a), tolerance = 1e-14)
  }

#})
