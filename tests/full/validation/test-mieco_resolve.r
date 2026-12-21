# (Validation tier. The build tier's tests/full/build/test-mieco_resolve.r has the rest.)

#test_that("mieco_resolve() says what a form needs, as mieco_check() checks it", {

  meta <- data.frame(
    treatment = rep(c('a', 'b', 'c', 'd', 'e', 'f'), each = 4),
    status    = rep(c('x', 'y'), 12),
    age       = seq(20, 66, by = 2),
    subject   = c(NA, rep(sprintf('s%d', 1:6), length.out = 23)),
    stringsAsFactors = FALSE )
  msgs <- function (x) vapply(x$problems, `[[`, '', 'message')

  # A numeric column's distinct values: the groups of a function that reads
  # numbers as groups (n_levels, levels_below_samples), not an outcome's
  # (min_levels, max_levels). Unknown (no `n_distinct`), they hold.
  m2 <- data.frame(dose = rep(c(1.5, 3, 4.5), 8), conc = rep(c(1.5, 3, 4.5, 6), 6), age = meta$age, status = meta$status)
  i2 <- mieco_data(data = m2)
  expect_true(mieco_resolve('plot_ternary', list(groups = 'dose'), i2)$ok)


  # A test of two groups, of six: refused as a data problem, with every
  # problem reported; the tests the data allow.
  x <- mieco_resolve('alpha_test', list(test = 'alpha_wilcoxon', groups = 'treatment'), meta)


  # A DA test: the method's rules under the wrapper (`zeros` and
  # `pseudocount` at most one), its needs (whole-number counts), and every
  # problem at once.
  sm <- c(mieco_data(data = meta), list(values = 'proportions', n_features = 30L))
  r <- mieco_resolve('da_test', list(test = 'linda', groups = 'treatment', zeros = 'mult', pseudocount = 0.5), sm)
  expect_identical(r$method, 'linda')
  expect_identical(msgs(r), '`pseudocount` can\'t be given when `zeros` is given.')
  expect_false(r$params$pseudocount$active)
  # mieco_check() and mieco_resolve() agree, request by request.
  reqs <- list(
    list('da_test', list(test = 'Mann-Whitney', groups = 'status'), meta),
    list('beta_div', list(metric = 'braycurtis', norm = 'TSS')),
    list('pcoa', list(n_axes = 0)),
    list('plot_scatter', list(groups = 'status', ellipses = 'conf'), meta, 'ord'),
    list('plot_volcano', list(), NULL, 'ord'),
    list('alpha_lm', list(groups = 'status', alternative = 'less')) )
  for (q in reqs) {
    res <- mieco_resolve(q[[1]], q[[2]], q[3][[1]], q[4][[1]])
    chk <- tryCatch(mieco_check(q[[1]], q[[2]], q[3][[1]], q[4][[1]]), mieco_input_error = function (e) e)
    expect_identical(inherits(chk, 'error'), !res$ok, info = q[[1]])
    if (res$ok) expect_identical(chk, res$args, info = q[[1]])
    else        expect_identical(conditionMessage(chk), res$problems[[1]]$message, info = q[[1]])
  }

  # Everything serializes as JSON.
  if (requireNamespace('jsonlite', quietly = TRUE)) {
    expect_true(nchar(jsonlite::toJSON(x, auto_unbox = TRUE, null = 'null')) > 100)
    expect_true(nchar(jsonlite::toJSON(mieco_schema(), auto_unbox = TRUE, null = 'null')) > 1e5)
  }

#})
