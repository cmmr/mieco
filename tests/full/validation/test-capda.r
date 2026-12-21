# (Validation tier. The build tier's tests/full/build/test-capda.r has the rest.)

#test_that("capda", {

  # Inputs and reference results, written by data-raw/expected/capda.r.
  ref <- readRDS(file.path('..', 'expected', 'capda.rds'))

  # Threads compared for identical results.
  max_cpus <- 4L

  # `x` (without attributes) with each column's sign matched to `y`'s.
  match_signs <- function (x, y) {
    x <- unclass(x)
    attributes(x) <- list(dim = dim(x))
    sweep(x, 2, sign(colSums(x * y)), '*')
  }



  # Same as BiodiversityR::CAPdiscrim(): m, the classification success for
  # every m, the leave-one-out classes, delta^2, Pillai's trace and the
  # scores. Stored results. ====


  for (cs in ref$cases) {

    lbl <- cs$name
    ex  <- cs$expected
    n   <- length(cs$groups)
    g   <- nlevels(cs$groups)

    # mmax = 10, as CAPdiscrim()'s default.
    ord <- capda(cs$dm, cs$groups, max_pcoa_axes = 10, permutations = 0, cpus = 1)
    m   <- attr(ord, 'n_pcoa_axes')
    suc <- attr(ord, 'success')
    k   <- min(g - 1L, m)

    expect_identical(m, as.integer(ex$m), info = lbl)
    expect_identical(suc$n_pcoa_axes, 1:10, info = lbl)
    expect_equal(suc$overall * 100, ex$by_m[1:10], tolerance = 1e-12, info = lbl)
    expect_equal(unlist(suc[m, levels(cs$groups)]) * 100, ex$percent_level, tolerance = 1e-12, info = lbl)
    expect_identical(as.character(attr(ord, 'loo_class')), ex$cv, info = lbl)
    expect_identical(
      unclass(attr(ord, 'loo_table')),
      unclass(table(group = cs$groups, loo_class = factor(ex$cv, levels(cs$groups)))), info = lbl )
    expect_identical(dim(ord), c(n, min(k, 3L)), info = lbl)
    expect_equal(attr(ord, 'eig'), ex$delta2[seq_len(ncol(ord))], tolerance = 1e-10, info = lbl)
    expect_equal(attr(ord, 'trace_stat'), ex$pillai, tolerance = 1e-10, info = lbl)
    all_ax <- capda(cs$dm, cs$groups, n_pcoa_axes = m, n_axes = 99, permutations = 0)
    expect_equal(sum(attr(all_ax, 'eig')), ex$pillai, tolerance = 1e-10, info = lbl)
    x <- ex$x[, seq_len(ncol(ord)), drop = FALSE]
    expect_equal(match_signs(ord, x), x, tolerance = 1e-10, info = lbl)
    expect_equal(attr(ord, 'prop'), attr(ord, 'eig') / ex$pillai, tolerance = 1e-10, info = lbl)

    # The default search, up to 50 axes: every positive PCoA axis here.
    # Leave-one-out refits agree for every m; CAPdiscrim() agrees but where
    # MASS's posteriors underflow (mite, sample 67, m >= 20).
    ord <- capda(cs$dm, cs$groups, permutations = 0, cpus = 1)
    suc <- attr(ord, 'success')
    ok  <- if (lbl == 'mite_shrub') 1:19 else seq_along(ex$by_m)
    expect_identical(suc$n_pcoa_axes, seq_along(ex$by_m), info = lbl)
    expect_equal(suc$overall * 100, ex$by_m_exact, tolerance = 1e-12, info = lbl)
    expect_equal(suc$overall[ok] * 100, ex$by_m[ok], tolerance = 1e-12, info = lbl)
    expect_identical(attr(ord, 'n_pcoa_axes'), which.max(ex$by_m_exact), info = lbl)
  }



  # The same scores as lda() on pcoa()'s axes. ====

  set.seed(1)
  n   <- 36
  cts <- matrix(rpois(n * 15, 3), n, 15, dimnames = list(sprintf('S%02d', 1:n), NULL))


  # Permutations: strata, seeds, and any number of threads. ====


  # A supplied matrix: row 1 the identity gives the observed trace.
  pm <- rbind(seq_len(n), t(replicate(9, sample(n))))

  big_n <- 300
  set.seed(2)
  bc  <- matrix(rpois(big_n * 30, 2), big_n, 30)
  bg  <- sample(letters[1:5], big_n, TRUE)
  bc[bg == 'a', 1:4] <- bc[bg == 'a', 1:4] + 1L
  bdm <- bray(bc)
  r1  <- capda(bdm, bg, permutations = 999, cpus = 1)
  for (cpus in 2:max_cpus)
    expect_identical(capda(bdm, bg, permutations = 999, cpus = cpus), r1, info = cpus)

#})
