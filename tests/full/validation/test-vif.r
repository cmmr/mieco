# (Validation tier. The build tier's tests/full/build/test-vif.r has the rest.)

#test_that("vif", {

  # Inputs and vegan::vif.cca() results, written by data-raw/expected/vif.r.
  ref <- readRDS(file.path('..', 'expected', 'vif.rds'))

  plain <- function (v) { nm <- names(v); v <- as.vector(unclass(v), 'double'); names(v) <- nm; v }

  fit_case <- function (cs, cpus = 1L) {
    f <- stats::as.formula(paste('~', cs$formula))
    suppressMessages(switch(
      cs$method,
      rda      = rda(cs$y, f, cs$data, cpus = cpus),
      cca      = cca(cs$y, f, cs$data, permutations = 0, cpus = cpus),
      dbrda    = dbrda(beta_div(cs$y, cs$dist), f, cs$data, cpus = cpus),
      capscale = capscale(beta_div(cs$y, cs$dist), f, cs$data, cpus = cpus) ))
  }



  # Same as vegan::vif.cca(). ====

  for (cs in ref$cases) {
    lbl <- cs$name
    ord <- fit_case(cs)
    v   <- vif(ord)
    expect_identical(names(v), names(cs$expected), info = lbl)
    expect_identical(is.na(plain(v)), is.na(cs$expected), info = lbl)
    expect_equal(plain(v), cs$expected, tolerance = 1e-10, info = lbl)
    expect_identical(plain(v), attr(ord, 'vif'), info = lbl)
  }

#})
