# (Build tier. The validation tier's tests/full/validation/test-topics.r has the rest.)

#test_that("every export is placed under a task, and the README and index are as generated", {

  ns      <- asNamespace('mieco')
  exports <- sort(getNamespaceExports(ns))

  # Every export has one row, with a task of TOPIC_TASKS and a section of
  # TOPIC_SECTIONS; every other row is a page that isn't an export.
  fns <- TOPICS[nzchar(TOPICS$task), , drop = FALSE]
  expect_identical(sort(fns$name), exports)
  expect_false(anyDuplicated(TOPICS$name) > 0)
  expect_true(all(fns$task %in% TOPIC_TASKS$task))
  expect_true(all(TOPICS$section %in% TOPIC_SECTIONS$key))
  expect_false(any(TOPICS$name[!nzchar(TOPICS$task)] %in% exports))
  expect_true(all(TOPIC_TASKS$wrapper[nzchar(TOPIC_TASKS$wrapper)] %in% exports))
  expect_true(all(TOPIC_TASKS$wrapper[nzchar(TOPIC_TASKS$wrapper)] %in% list_wrappers()$wrapper))
  expect_true(all(TOPICS$readme >= 0))

  # Rows are in index order: a section's rows together, sections in order.
  runs <- rle(TOPICS$section)$values
  expect_false(anyDuplicated(runs) > 0)
  expect_identical(runs, intersect(TOPIC_SECTIONS$key, runs))

  # The README's table and the pkgdown index are as data-raw/topics.r writes
  # them (from a source checkout).
  root <- normalizePath(file.path('..', '..'), mustWork = FALSE)
  if (file.exists(file.path(root, 'README.md')) && file.exists(file.path(root, 'pkgdown', '_pkgdown.yml'))) {
    readme <- readLines(file.path(root, 'README.md'), encoding = 'UTF-8')
    start  <- grep('<!-- topics:start', readme, fixed = TRUE)
    end    <- grep('<!-- topics:end', readme, fixed = TRUE)
    expect_identical(length(start), 1L)
    expect_identical(readme[(start + 1L):(end - 1L)], topics_readme_table())
    yml <- readLines(file.path(root, 'pkgdown', '_pkgdown.yml'), encoding = 'UTF-8')
    ref <- grep('^reference:', yml)
    expect_identical(yml[ref:length(yml)], topics_pkgdown())
  }

#})
