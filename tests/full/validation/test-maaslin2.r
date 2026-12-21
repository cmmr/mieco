# (Validation tier. The build tier's tests/full/build/test-maaslin2.r has the rest.)

#test_that("maaslin2", {

  # maaslin2(): Maaslin2 1.28.0's Maaslin2() (data-raw/expected/maaslin2.r);
  # the filters, normalizations and transforms against R's own lm(); threading,
  # input types, the wrappers, edge cases and argument checks.

  ref <- readRDS(file.path('..', 'expected', 'maaslin2.rds'))

  # Relative difference, with an absolute floor for values near 0.
  maxrel <- function (a, b, floor = 1e-8) {
    a <- as.vector(a); b <- as.vector(b)
    if (!identical(is.na(a), is.na(b))) return (Inf)
    ok <- is.finite(a) & is.finite(b)
    max(c(0, abs(a[ok] - b[ok]) / pmax(abs(a[ok]), abs(b[ok]), floor)))
  }

  run <- function (nm, cpus = 1L) {
    tb <- ref$tables[[ref$case_table[[nm]]]]
    args <- ref$cases[[nm]]
    if (is.null(args$p_adjust)) args$p_adjust <- 'holm'   # the stored results' adjustment
    do.call(maaslin2, c(list(tb$x, data = tb$meta, cpus = cpus), args))
  }


  # -----------------------------------------------------------------------
  # Maaslin2 1.28.0
  # -----------------------------------------------------------------------

  for (nm in names(ref$cases)) {

    cs    <- ref$cases[[nm]]
    mixed <- grepl('|', cs$formula, fixed = TRUE)
    e     <- run(nm)
    rr    <- ref$results[[nm]]$results
    tb    <- ref$tables[[ref$case_table[[nm]]]]

    # The features kept: those MaAsLin 2 kept; the others flagged.
    fl   <- e$flag[!duplicated(e$feature)]
    kept <- unique(e$feature)[is.na(fl) | !startsWith(fl, 'Filtered')]
    expect_identical(kept, ref$results[[nm]]$kept, info = nm)
    expect_true(all(is.nan(e$coef[e$feature %in% setdiff(colnames(tb$x), kept)])), info = nm)

    # Every row of MaAsLin 2's results, matched by feature and design column.
    i <- match(paste(rr$feature, rr$name), paste(e$feature, e$covariate))
    expect_false(anyNA(i), info = nm)
    expect_identical(sum(e$feature %in% kept), nrow(rr), info = nm)
    ei <- e[i, ]

    # lm() to rounding; lmerTest's REML to lme4's optimizer tolerance.
    tl <- if (mixed) c(coef = 1e-6, se = 1e-6, p = 1e-5) else c(coef = 1e-10, se = 1e-10, p = 1e-10)
    expect_true(maxrel(ei$coef, rr$coef, 1e-6) < tl[['coef']], info = nm)
    expect_true(maxrel(ei$se, rr$stderr) < tl[['se']], info = nm)
    expect_true(maxrel(ei$p_value, rr$pval, 1e-12) < tl[['p']], info = nm)
    expect_true(maxrel(ei$p_adjusted, rr$qval, 1e-12) < tl[['p']], info = nm)
    expect_identical(ei$n, as.integer(rr$N), info = nm)
    expect_identical(ei$n_nonzero, as.integer(rr$N.not.zero), info = nm)
    expect_identical(ei$reject, rr$qval <= (if (is.null(cs$alpha)) 0.05 else cs$alpha), info = nm)
  }


  # -----------------------------------------------------------------------
  # Threads, input types and the wrappers.
  # -----------------------------------------------------------------------

  tb <- ref$tables$mixed
  fm <- ~ grp + age
  r1 <- maaslin2(tb$x, fm, tb$meta, cpus = 1L)
  if (requireNamespace('Matrix', quietly = TRUE))
    expect_identical(maaslin2(Matrix::Matrix(tb$x, sparse = TRUE), fm, tb$meta, cpus = 3L), r1)

#})
