# (Validation tier. The build tier's tests/full/build/test-varpart.r has the rest.)

#test_that("varpart", {

  # Inputs and reference results, written by data-raw/expected/varpart.r.
  ref <- readRDS(file.path('..', 'expected', 'varpart.rds'))
  dat <- ref$data

  # Threads: on CRAN, at most 2 (_R_CHECK_LIMIT_CORES_).
  max_cpus <- 4L

  case_x <- function (cs) {
    y <- dat[[cs$x$table]]
    switch(
      cs$x$kind,
      hellinger = y,
      chisquare = y,
      bray      = bray(y),
      euclidean = euclidean(y, norm = 'hellinger') )
  }

  case_sets <- function (cs) {
    lapply(cs$sets, function (s) {
      if (!is.null(s$formula)) return (stats::as.formula(s$formula))
      t <- dat[[s$table]]
      if (!is.null(s$cols)) t <- t[, s$cols, drop = FALSE]
      as.data.frame(t)
    })
  }

  fit_case <- function (cs, cpus = 1L, ...) {
    args <- c(
      list(case_x(cs)), case_sets(cs),
      list(data = dat[[cs$env]], cpus = cpus),
      switch(
        cs$x$kind,
        hellinger = list(norm = 'hellinger'),
        chisquare = list(chisquare = TRUE, permutations = cs$permutations),
        list() ),
      list(...) )
    suppressWarnings(do.call(varpart, args))
  }

  case <- function (name) {
    for (cs in ref$cases) if (cs$name == name) return (cs)
    stop('no case ', name)
  }

  # vegan's "[a+d] = X1 | X3" -> c("[ad]", "X1 | X3").
  split_name <- function (s) {
    parts <- strsplit(s, ' = ', fixed = TRUE)
    list(
      fractions = gsub('+', '', vapply(parts, `[[`, '', 1L), fixed = TRUE),
      label     = trimws(vapply(parts, function (p) if (length(p) > 1) p[[2]] else '', '')) )
  }



  # Same as vegan::varpart(): stored results. ====


  for (cs in ref$cases) {

    exp <- cs$expected
    lbl <- cs$name
    k   <- length(cs$sets)

    vp <- fit_case(cs)
    expect_inherits(vp, 'data.frame', info = lbl); expect_true(is_mieco(vp, 'varpart'), info = lbl)

    # The Venn fractions, in vegan's order.
    expect_equal(vp$adj_r_squared, unname(exp$indfract), tolerance = 1e-10, info = lbl)
    expect_identical(rownames(vp), paste0('[', letters[seq_along(exp$indfract)], ']'), info = lbl)
    expect_identical(vp$testable, c(rep(TRUE, k), rep(FALSE, nrow(vp) - k)), info = lbl)
    expect_equal(sum(vp$adj_r_squared), 1, tolerance = 1e-12, info = lbl)
    expect_equal(sum(vp$r_squared), 1, tolerance = 1e-12, info = lbl)

    # The sets and their unions.
    un <- attr(vp, 'unions')
    fr <- exp$fract
    nm <- split_name(rownames(fr))
    expect_equal(un$adj_r_squared, fr$Adj.R.square, tolerance = 1e-10, info = lbl)
    expect_equal(un$r_squared, fr$R.square, tolerance = 1e-10, info = lbl)
    expect_identical(un$df, as.integer(fr$Df), info = lbl)
    expect_identical(gsub('+', '', un$fractions, fixed = TRUE), nm$fractions, info = lbl)
    # vegan calls the union of three or four sets "All".
    expect_identical(
      c(rownames(un)[-nrow(un)], if (k == 2) rownames(un)[[nrow(un)]] else 'All'),
      nm$label, info = lbl )

    # Each set given some of the others.
    cn <- attr(vp, 'conditional')
    if (k == 2) {
      expect_null(cn, info = lbl)
    }
    else {
      ex <- split_name(names(exp$contr))
      i  <- match(ex$label, rownames(cn))
      expect_false(anyNA(i), info = lbl)
      expect_identical(nrow(cn), length(exp$contr), info = lbl)
      expect_equal(cn$adj_r_squared[i], unname(exp$contr), tolerance = 1e-10, info = lbl)
      expect_identical(gsub('+', '', cn$fractions[i], fixed = TRUE), ex$fractions, info = lbl)
    }

    # Total inertia.
    expect_equal(attr(vp, 'total'), exp$SS.Y, tolerance = 1e-10, info = lbl)

    # vegan warns of collinear sets, and so does mieco.
    if (any(grepl('collinearity', exp$warning)))
      expect_warning(do.call(varpart, c(
        list(case_x(cs)), case_sets(cs), list(data = dat[[cs$env]]),
        if (cs$x$kind == 'hellinger') list(norm = 'hellinger') )), 'collinear', info = lbl)
  }



  # Identical for any cpus. ====

  for (nm in c('mite3_hel', 'mite4_bray', 'mite2_chi')) {
    cs <- case(nm)
    a  <- fit_case(cs, cpus = 1L)
    for (cpus in 2:max_cpus)
      expect_identical(fit_case(cs, cpus = cpus), a, info = paste(nm, cpus))
  }



  # Agreement with mieco's own constrained ordinations. ====

  vare <- dat$varespec
  chem <- dat$varechem



  # Inputs. ====

  base <- varpart(vare, ~ N + P, ~ pH, data = chem, norm = 'hellinger')
  same <- function (vp) expect_equal(vp$adj_r_squared, base$adj_r_squared, tolerance = 1e-12)

  # Sparse tables, and samples in columns.
  same(varpart(Matrix::Matrix(vare, sparse = TRUE), ~ N + P, ~ pH, data = chem, norm = 'hellinger'))

#})
