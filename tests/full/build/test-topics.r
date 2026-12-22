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

  # Every entry of the index is a help page or an alias of one, and every
  # export's page documents it.
  db      <- tools::Rd_db('mieco')
  aliases <- lapply(db, function (rd) {
    tags <- vapply(rd, function (x) paste0('', attr(x, 'Rd_tag')), '')
    trimws(unlist(lapply(rd[tags == '\\alias'], function (x) paste(unlist(x), collapse = ''))))
  })
  names(aliases) <- sub('\\.Rd$', '', names(db))
  all_aliases <- unlist(aliases)
  expect_true(all(TOPICS$page %in% c(names(aliases), all_aliases)),
              info = paste(setdiff(TOPICS$page, c(names(aliases), all_aliases)), collapse = ' '))
  page_of <- function (entry) {
    if (entry %in% names(aliases)) return (aliases[[entry]])
    for (a in aliases) if (entry %in% a) return (a)
    character(0)
  }
  for (i in which(nzchar(TOPICS$task)))
    expect_true(TOPICS$name[[i]] %in% page_of(TOPICS$page[[i]]), info = TOPICS$name[[i]])

  # The README's table and the pkgdown index, as data-raw/topics.r writes
  # them: a row per task, and an index entry per section.
  tab <- topics_readme_table()
  expect_true(startsWith(tab[[1]], '| Task') && startsWith(tab[[2]], '| :-'))
  expect_identical(length(tab), 2L + sum(TOPIC_TASKS$task %in% TOPICS$task))
  yml <- topics_pkgdown()
  expect_identical(yml[[1]], 'reference:')
  expect_identical(sum(grepl('^- (title|subtitle): ', yml)), nrow(TOPIC_SECTIONS))
  # And, from a source checkout, what the files hold.
  root <- normalizePath(file.path('..', '..', '..'), mustWork = FALSE)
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
