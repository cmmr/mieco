# (Validation tier. The build tier's tests/full/build/test-schema_labels.r has the rest.)

#test_that("mieco_resolve() and mieco_check() speak the caller's words only when asked", {

  # plans/fn_schema.md, "Messages in the caller's words". Without `labels`,
  # the messages name arguments as R does, in backticks, and quote the
  # choices: the wording below is pinned, so that a change can't alter it
  # by accident. With `labels`, the same messages use the labels given.

  err  <- function (expr) tryCatch({ expr; NA_character_ }, error = function (e) conditionMessage(e))
  msgs <- function (r) vapply(r$problems, `[[`, '', 'message')


  # 1. No labels: the messages as they were (2026-12-09).

  expect_identical(err(mieco_check('pcoa', list(n_axes = 0))), "`n_axes` must be at least 1.")
  expect_identical(msgs(mieco_resolve('da_test', list(test = 'deseq2', groups = 'treatment'), list(values = 'proportions'))),
                   "`test = \"deseq2\"`: Needs whole-number counts; the table holds proportions.")

#})
