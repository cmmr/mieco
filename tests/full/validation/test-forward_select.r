# (Validation tier. The build tier's tests/full/build/test-forward_select.r has the rest.)

#test_that("forward_select", {

  # Inputs and reference results, written by data-raw/expected/forward_select.r.
  ref <- readRDS(file.path('..', 'expected', 'forward_select.rds'))
  dat <- ref$data

  # Threads compared for identical results.
  max_cpus <- 4L

  case_x <- function (cs) {
    y <- dat[[cs$x$table]]
    switch(cs$x$kind, hellinger = y, bray = bray(y))
  }

  # Without the formula of the selected variables, whose environment is
  # the caller's.
  strip <- function (x) { attr(x, 'selected') <- NULL; x }

  fit_case <- function (cs, cpus = 1L, ...) {
    args <- c(
      list(case_x(cs), stats::as.formula(cs$formula), dat[[cs$env]], cpus = cpus),
      if (cs$x$kind == 'hellinger') list(norm = 'hellinger'),
      list(...) )
    do.call(forward_select, args)
  }



  # Same as vegan::ordiR2step(): stored results. ====


  for (cs in ref$cases) {

    lbl <- cs$name
    exp <- cs$expected
    fs  <- fit_case(cs, permutations = dat[[cs$permutations]], global_test = FALSE)
    k   <- length(exp$variable)

    # The same variables, in the same order, and the same stopping point.
    expect_identical(fs$variable, exp$variable, info = lbl)
    expect_identical(fs$df, as.integer(exp$df), info = lbl)
    expect_equal(fs$adj_r_squared_cum, exp$adj, tolerance = 1e-10, info = lbl)
    expect_equal(fs$F, exp$F, tolerance = 1e-10, info = lbl)
    expect_identical(fs$p_value, exp$p, info = lbl)
    expect_equal(attr(fs, 'global')$adj_r_squared, exp$global, tolerance = 1e-10, info = lbl)

    # The increments add up.
    expect_equal(cumsum(fs$adj_r_squared), fs$adj_r_squared_cum, tolerance = 1e-12, info = lbl)
    expect_equal(cumsum(fs$r_squared), fs$r_squared_cum, tolerance = 1e-12, info = lbl)
    expect_identical(
      attr(fs, 'selected'),
      if (k) stats::reformulate(exp$variable, env = environment(attr(fs, 'selected')))
      else stats::as.formula(~ 1, env = environment(attr(fs, 'selected'))), info = lbl )
  }



  # Results don't depend on the number of threads. ====

  cs <- ref$cases[[which(vapply(ref$cases, `[[`, '', 'name') == 'mite_cond')]]
  a  <- fit_case(cs, permutations = 49L, seed = 2L)
  for (cpus in 2:max_cpus)
    expect_identical(strip(fit_case(cs, cpus = cpus, permutations = 49L, seed = 2L)), strip(a), info = cpus)

#})
