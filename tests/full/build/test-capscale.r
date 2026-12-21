# (Build tier. The validation tier's tests/full/validation/test-capscale.r has the rest.)

#test_that("capscale", {

  # Inputs and reference results, written by data-raw/expected/capscale.r.
  ref <- readRDS(file.path('..', 'expected', 'capscale.rds'))

  case_formula <- function (cs) {
    rhs <- c(cs$constraints, if (!is.null(cs$conditions)) paste0('Condition(', cs$conditions, ')'))
    stats::as.formula(paste('~', paste(rhs, collapse = ' + ')))
  }

  fit_case <- function (cs, cpus = 1, fn = capscale) {
    suppressMessages(fn(cs$dm, data = cs$data, formula = case_formula(cs), n_axes = cs$k, cpus = cpus))
  }

  case <- function (name) ref$cases[[match(name, vapply(ref$cases, `[[`, '', 'name'))]]



  # Result format. ====

  cs   <- case('bray, factor + continuous')
  d    <- cs$dm
  ord  <- fit_case(cs)

  expect_true(is.matrix(ord) && is.double(ord))
  expect_identical(class(ord), c('mieco', 'matrix', 'array'))
  expect_identical(
    names(attributes(no_mieco(ord))),
    c('dim', 'dimnames', 'method', 'eig', 'prop', 'trace', 'inertia',
      'constrained_eig', 'r_squared', 'adj_r_squared', 'biplot', 'centroids', 'vif', 'class') )
  expect_identical(attr(ord, 'method'), 'capscale')
  expect_identical(colnames(ord), c('CAP1', 'CAP2', 'CAP3'))
  expect_identical(names(attr(ord, 'inertia')), c('conditional', 'constrained', 'unconstrained', 'imaginary'))

  # Bray-Curtis distances have negative eigenvalues: imaginary inertia.
  ine <- attr(ord, 'inertia')
  expect_true(ine[['imaginary']] < 0)
  expect_equal(attr(ord, 'trace'), sum(ine))
  real <- attr(ord, 'trace') - ine[['imaginary']]
  expect_equal(attr(ord, 'r_squared'), ine[['constrained']] / real)
  expect_equal(attr(ord, 'adj_r_squared'), 1 - (1 - attr(ord, 'r_squared')) * 19 / 15)
  expect_equal(attr(ord, 'prop'), attr(ord, 'eig') / real)

  # The total inertia is dbrda()'s (and pcoa()'s, as no distance is 4 or more).
  db <- fit_case(cs, fn = dbrda)
  expect_equal(attr(ord, 'trace'), attr(db, 'trace'))
  expect_equal(attr(ord, 'trace'), attr(pcoa(d, cpus = 1), 'trace'))
  expect_true(max(abs(attr(ord, 'eig') - attr(db, 'eig'))) > 1e-3)

#})
