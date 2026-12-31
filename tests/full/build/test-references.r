# (Build tier. The validation tier's tests/full/validation/test-references.r has the rest.)

#test_that("one references table serves the help pages and the registries", {

  refs <- list_references()
  expect_identical(nrow(refs), length(REFERENCES))
  expect_identical(refs$text, unname(REFERENCES[refs$key]))   # (The core's: run data-raw/references.r.)
  expect_identical(refs$key, sort(names(REFERENCES), method = 'radix'))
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

  # What the core has is written from the table, and of the help pages' titles.
  script <- file.path('..', '..', '..', 'data-raw', 'references.r')
  if (file.exists(script)) {
    env <- new.env()
    sys.source(script, env)
    expect_identical(readLines(file.path('..', '..', '..', 'src', 'core', 'references_data.c')), env$references_lines(), info = 'src/core/references_data.c is stale: run data-raw/references.r')
  }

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
