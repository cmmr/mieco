#test_that("one references table serves the help pages and the registries", {

  refs <- list_references()
  expect_identical(nrow(refs), length(REFERENCES))
  expect_identical(refs$key, sort(names(REFERENCES)))
  expect_false(anyDuplicated(refs$key) > 0)
  expect_true(all(grepl('^[a-z][a-z0-9_]*$', refs$key)))

  # Every dated reference parses: authors, year and title; its DOI when it
  # has one.
  dated <- grepl('\\(\\d{4}', refs$text)
  expect_true(all(!is.na(refs$year[dated])), info = paste(refs$key[dated & is.na(refs$year)], collapse = ' '))
  expect_true(all(nzchar(refs$authors[dated]) & !is.na(refs$authors[dated])))
  expect_true(all(!is.na(refs$title[dated]) & nzchar(refs$title[dated])),
              info = paste(refs$key[dated & (is.na(refs$title) | !nzchar(refs$title))], collapse = ' '))
  has_doi <- grepl('\\doi{', refs$text, fixed = TRUE)
  expect_identical(!is.na(refs$doi), has_doi)
  expect_identical(anyDuplicated(tolower(refs$doi[has_doi])), 0L)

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

  # Lookup by key, in the order given.
  z <- list_references(c('zhou2022b', 'bray1957'))
  expect_identical(z$key, c('zhou2022b', 'bray1957'))
  expect_identical(z$year, c(2022L, 1957L))
  expect_identical(z$source[[2]], 'Ecological Monographs')
  expect_identical(z$doi[[2]], '10.2307/1942268')
  expect_error(list_references('nobody1900'), class = 'mieco_input_error')
  expect_error(list_references(1), class = 'mieco_input_error')
  expect_error(mieco_refs('nobody1900'), 'Unknown reference key')
  expect_identical(mieco_refs('bray1957'), REFERENCES[['bray1957']])

#})
