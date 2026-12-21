# (Validation tier. The build tier's tests/full/build/test-topics.r has the rest.)

#test_that("every export is placed under a task, and the README and index are as generated", {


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

#})
