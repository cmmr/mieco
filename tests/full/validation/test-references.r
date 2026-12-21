# (Validation tier. The build tier's tests/full/build/test-references.r has the rest.)

#test_that("one references table serves the help pages and the registries", {

  refs <- list_references()

  # Every reference is cited by a help page (rendered from the table), and
  # every page renders the table's text. The pages' text is read from the
  # parsed Rd (rd_text()), not rendered: tools::Rd2txt() writes accented
  # letters differently in a session without a UTF-8 locale. Both sides
  # are compared as UTF-8 bytes.
  db    <- tools::Rd_db('mieco')
  cited <- unlist(lapply(db, function (rd) {
    tags <- vapply(rd, function (x) paste0('', attr(x, 'Rd_tag')), '')
    if (!any(tags == '\\references')) return (NULL)
    gsub('\\s+', ' ', enc2utf8(rd_text(rd[tags == '\\references'][[1L]])))
  }))
  cited <- paste(cited, collapse = ' ')
  firsts <- vapply(refs$title, function (t) if (is.na(t)) '' else substr(t, 1L, 30L), '')
  found  <- vapply(seq_along(firsts), function (i) {
    probe <- if (nzchar(firsts[[i]])) firsts[[i]] else substr(gsub('[*`]', '', refs$text[[i]]), 1L, 30L)
    grepl(enc2utf8(gsub('\\s+', ' ', probe)), cited, fixed = TRUE, useBytes = TRUE)
  }, logical(1))
  expect_true(all(found), info = paste('not cited:', paste(refs$key[!found], collapse = ' ')))

#})
