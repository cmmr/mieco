# (Build tier. The validation tier's tests/full/validation/test-schema_choices.r has the rest.)

#test_that("every choice the schema offers is one its function takes", {

  # plans/fn_schema.md, "Choices the functions take". Every choice of every
  # `choice` argument of every function, a registry's (`norm`, `metric`,
  # `test`, `method`, `zeros`, ...) as well as fixed ones, is run through
  # the function's probe (schema_probes.r), with the probe's other
  # arguments, any `when` of the argument met and the function's rules
  # kept. A choice the function refuses must be one that mieco_resolve()
  # rules out for the same call (marked in its `choices`, or a problem that
  # the probe's own call doesn't have), or be listed in SCHEMA_PROBE_SKIP
  # with the reason the probe can't take it. The other way round, each row
  # of a registry that the schema leaves out of a function's choices
  # (`subset`) must be refused by the function.

  source('../schema_probes.r', local = TRUE)

  grDevices::pdf(NULL)
  grDevices::dev.off()

  # A metric that takes only some norms has its rule under the wrappers.
  use_schema_source('FN_NORMS', 'BETA_METRIC_NORMS')
  expect_identical(sort(intersect(names(FN_NORMS), list_metrics(div = 'beta', val = 'id'))), sort(BETA_METRIC_NORMS))
  expect_identical(intersect(names(FN_NORMS), list_metrics(div = 'alpha', val = 'id')), character(0))

  # A choice ruled out by a rule is marked, with the reason, and refused.
  r <- mieco_resolve('maaslin2', list(groups = 'g', transform = 'log'))
  expect_true(grepl('can\'t be "clr"', r$choices$norm$clr, fixed = TRUE))
  expect_null(r$choices$norm$percent)
  expect_null(r$choices$norm$chord)    # not offered at all
  expect_false('chord' %in% names(r$choices$norm))
  expect_error(mieco_check('maaslin2', list(groups = 'g', norm = 'clr')), 'clr', class = 'mieco_input_error')
  expect_true(mieco_resolve('maaslin2', list(groups = 'g', norm = 'clr', transform = 'none'))$ok)
  r <- mieco_resolve('maaslin2', list(groups = 'g', norm = 'clr'))
  expect_true(grepl('clr', r$choices$transform$log, fixed = TRUE))
  expect_null(r$choices$transform$none)
  expect_true(grepl('"percent" or "none"', r$choices$transform$logit, fixed = TRUE))
  r <- mieco_resolve('varpart', list(chisquare = TRUE))
  expect_null(r$choices$norm$none)
  expect_true(grepl('chisquare', r$choices$norm$hellinger))
  expect_error(mieco_check('varpart', list(chisquare = TRUE, norm = 'hellinger')), class = 'mieco_input_error')
  r <- mieco_resolve('beta_partition', list(index = 'sorensen'))
  expect_true(!is.null(r$choices$norm$percent))
  expect_null(mieco_resolve('beta_partition', list(index = 'bray'))$choices$norm$percent)
  expect_error(mieco_check('decontam', list(norm = 'clr')), 'must be one of', class = 'mieco_input_error')
  expect_false(mieco_resolve('decontam', list(norm = 'clr'), supplies = 'counts')$ok)

#})
