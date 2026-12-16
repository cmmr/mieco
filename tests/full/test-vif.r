#test_that("vif", {

  # Inputs and vegan::vif.cca() results, written by data-raw/expected/vif.r.
  ref <- readRDS(file.path('expected', 'vif.rds'))

  # Threads: on CRAN, at most 2 (_R_CHECK_LIMIT_CORES_).
  max_cpus <- if (at_home()) 4L else 2L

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



  # The textbook formula: the diagonal of the inverse correlation matrix,
  # weighted for CCA. ====

  case <- function (name) {
    for (cs in ref$cases) if (cs$name == name) return (cs)
    stop('no case ', name)
  }

  cs  <- case('varespec rda, chemistry')
  x   <- as.matrix(cs$data[, all.vars(stats::as.formula(paste('~', cs$formula)))])
  expect_equal(plain(vif(fit_case(cs))), diag(solve(stats::cor(x))), tolerance = 1e-10)

  cs  <- case('varespec cca, chemistry')
  w   <- rowSums(cs$y) / sum(cs$y)
  wc  <- stats::cov.wt(x, wt = w, cor = TRUE)$cor
  expect_equal(plain(vif(fit_case(cs))), diag(solve(wc)), tolerance = 1e-10)

  # The response plays no part: the same design gives the same VIFs from
  # rda(), dbrda() and capscale(), and through the wrappers.
  cs  <- case('dune rda, ordered factor condition')
  f   <- ~ A1 + Management + Condition(Moisture)
  v   <- plain(vif(fit_case(cs)))
  y   <- cs$y
  env <- cs$data
  expect_equal(plain(vif(rda(y, f, env, norm = 'hellinger'))), v, tolerance = 1e-12)
  expect_equal(plain(vif(dbrda(bray(y), f, env))), v, tolerance = 1e-12)
  expect_equal(plain(vif(capscale(jaccard(y), f, env))), v, tolerance = 1e-12)
  expect_equal(plain(vif(count_ord(y, 'rda', formula = f, data = env))), v, tolerance = 1e-12)
  expect_equal(plain(vif(dist_ord(bray(y), 'dbrda', formula = f, data = env))), v, tolerance = 1e-12)

  # Conditions come first, as in vegan.
  expect_identical(names(v)[1:3], c('Moisture.L', 'Moisture.Q', 'Moisture.C'))

  # groups: one variable.
  expect_identical(plain(vif(rda(y, 'A1', env))), c(A1 = 1))
  two <- plain(vif(rda(y, 'Management', env)))
  expect_identical(names(two), c('ManagementHF', 'ManagementNM', 'ManagementSF'))
  expect_true(all(two > 1))

  # Exactly collinear: NA for the aliased column, with the ordination's
  # message, and the others computed without it.
  cs <- case('sim rda, exactly collinear')
  expect_message(ord <- rda(cs$y, ~ x1 + x2 + x4 + grp, cs$data), 'x4')
  v  <- plain(vif(ord))
  expect_true(is.na(v[['x4']]))
  ok <- plain(vif(rda(cs$y, ~ x1 + x2 + grp, cs$data)))
  expect_equal(v[names(ok)], ok, tolerance = 1e-12)



  # Results: identical for any number of threads. ====

  cs <- case('sim cca, near-collinear')
  v1 <- vif(fit_case(cs, cpus = 1L))
  for (cpus in 2:max_cpus)
    expect_identical(vif(fit_case(cs, cpus = cpus)), v1, info = cpus)



  # Result format. ====

  cs  <- case('dune rda, numeric + factor')
  ord <- fit_case(cs)
  v   <- vif(ord)
  expect_identical(class(v), 'mieco')
  expect_true(is_mieco(v, 'vif'))
  expect_identical(mieco:::mieco_kind(v), 'vif')
  expect_identical(mieco_title(v), 'Variance Inflation Factors of Redundancy Analysis')
  expect_identical(
    mieco_title(vif(dbrda(bray(cs$y), ~ A1 + Management, cs$data))),
    paste('Variance Inflation Factors of', mieco_title(dbrda(bray(cs$y), ~ A1 + Management, cs$data))) )
  expect_true(is.double(v) && is.null(dim(v)))
  expect_identical(names(attributes(v)), c('names', 'class', '.mieco'))

  # Arithmetic and subsets give plain values.
  expect_identical(class(v + 0), 'numeric')
  expect_identical(class(v[1:2]), 'numeric')
  expect_identical(format(v), format(plain(v)))

  # The ordinations keep them; none without constraints.
  expect_true('vif' %in% names(attributes(ord)))
  expect_null(attr(rda(cs$y), 'vif'))
  expect_null(attr(cca(cs$y), 'vif'))
  expect_null(attr(rda(cs$y, ~ Condition(A1), cs$data), 'vif'))
  expect_null(attr(dbrda(bray(cs$y), ~ Condition(A1), cs$data), 'vif'))

  # print(): the values, and notes on those above 10 and the aliased ones.
  out <- capture.output(print(v))
  expect_identical(out[[1]], 'Variance Inflation Factors of Redundancy Analysis')
  expect_true(any(grepl('ManagementNM', out, fixed = TRUE)))
  expect_false(any(grepl('Above 10', out, fixed = TRUE)))
  expect_false(any(grepl('aliased', out, fixed = TRUE)))
  expect_identical(capture.output(r <- print(v)), out)
  expect_identical(r, v)

  out <- capture.output(print(vif(fit_case(case('dune rda, all variables (one aliased)')))))
  expect_true(any(grepl('# Above 10: ManagementNM, ManagementSF, Manure.L,', out, fixed = TRUE)))
  expect_true(any(grepl("Manure^4.", out, fixed = TRUE)))
  expect_true(any(grepl('# NA (aliased', out, fixed = TRUE)))

  # Only NA: the note on the aliased ones, after a blank line.
  vn   <- v
  vn[] <- NA
  out  <- capture.output(print(vn))
  i    <- grep('^# NA \\(aliased', out)
  expect_identical(length(i), 1L)
  expect_identical(out[[i - 1L]], '')
  expect_false(any(grepl('Above 10', out, fixed = TRUE)))

  # Unnamed values are named by position.
  out <- capture.output(print(mieco:::new_mieco(c(20, 1), 'vif')))
  expect_true(any(grepl('Above 10: 1.', out, fixed = TRUE)))
  expect_false(any(grepl('refit', out, fixed = TRUE)))

  # Fewer than two samples: NA (cord_vif()).
  expect_identical(
    mieco:::cord_vif(matrix(1, 1, 2, dimnames = list(NULL, c('a', 'b'))), c(TRUE, TRUE)),
    c(a = NA_real_, b = NA_real_) )
  expect_identical(
    mieco:::cord_vif(matrix(1:4, 2, 2, dimnames = list(NULL, c('a', 'b'))), c(FALSE, FALSE)),
    c(a = NA_real_, b = NA_real_) )



  # Errors. ====

  y   <- cs$y
  env <- cs$data
  expect_error(vif(rda(y)), 'no constraints', class = 'mieco_input_error')
  expect_error(vif(cca(y, ~ Condition(A1), env)), 'no constraints', class = 'mieco_input_error')
  expect_error(vif(pcoa(bray(y))), 'not of pcoa()', fixed = TRUE)
  expect_error(vif(ca(y)), 'not of ca()', fixed = TRUE)
  expect_error(vif(mieco:::mieco_plain(ord)), 'must be a result of rda()', fixed = TRUE)
  expect_error(vif(ord[, 1:2]), 'must be a result of rda()', fixed = TRUE)
  expect_error(vif(env), 'must be a result of rda()', fixed = TRUE)
  expect_error(vif(NULL), 'must be a result of rda()', fixed = TRUE)

  prc <- suppressWarnings(principal_response_curves(
    y, rep(c('c', 'd'), 10), rep(1:2, each = 10), permutations = 9 ))
  expect_error(vif(prc), '$rda', fixed = TRUE)
  expect_true(is.numeric(attr(prc$rda, 'vif')))

#})
