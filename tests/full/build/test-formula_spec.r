# (Build tier.)

#test_that("the formula specification's test vectors are what R gives now", {

  # tests/full/expected/formula_spec.json, made by
  # data-raw/expected/formula_spec.r, is what a formula and design matrix
  # written without R (plans/formula_spec.md) is tested against. It is made
  # again here, by the same functions, and compared line by line: a line is a
  # case, a data frame or a name.

  # The file was written on Linux, and holds what R up to 4.6 says. Which
  # letters beyond ASCII a name may have without backticks is the C
  # library's choice (Windows and macOS differ from glibc for some scripts),
  # and R-devel words one error of contrasts anew: there the file is not
  # stale, only from elsewhere. The C written from it has its own tests.
  if (Sys.info()[['sysname']] != 'Linux' || getRversion() >= '4.7.0')
    tinytest::exit_file('formula_spec.json is compared with R on Linux, up to R 4.6')

  source('../formula_spec.r', local = TRUE)

  file <- readLines('../expected/formula_spec.json', encoding = 'UTF-8', warn = FALSE)
  now  <- formula_spec_lines('../expected/formula_spec.txt')

  # What the platform's C library takes for a letter is its own affair.
  at   <- which(startsWith(file, '"letters":'))
  file <- c(file[seq_len(at - 1L)], '}')

  # Names beyond ASCII need a locale that has them.
  if (!l10n_info()[['UTF-8']])
    file <- file[!grepl('^"unicode":|"id":"design-unicode-|"utf8":true', file, useBytes = TRUE)]

  comma <- function (x) sub(',$', '', enc2utf8(x))
  file  <- comma(file)
  now   <- comma(now)

  # Two lines agree when their text does, and their numbers to 1e-12: the last
  # digits of a polynomial contrast, or of a mean, are the platform's.
  number <- '-?[0-9]+(\\.[0-9]+)?(e[-+]?[0-9]+)?'
  agree  <- function (a, b) {
    if (a == b) return (TRUE)
    if (gsub(number, '#', a) != gsub(number, '#', b)) return (FALSE)
    x <- lapply(regmatches(c(a, b), gregexpr(number, c(a, b))), as.numeric)
    all(abs(x[[1L]] - x[[2L]]) <= 1e-12 * pmax(1, abs(x[[2L]])))
  }

  how <- 'tests/full/expected/formula_spec.json is stale: see data-raw/expected/formula_spec.r.'
  expect_identical(length(now), length(file), info = how)
  if (length(now) == length(file)) {
    ok  <- mapply(agree, now, file, USE.NAMES = FALSE)
    bad <- which(!ok)
    expect_true(!length(bad), info = paste(c(
      how, 'R (or mieco) now gives:', substr(utils::head(now[bad], 5L), 1L, 300L),
      'and the file has:', substr(utils::head(file[bad], 5L), 1L, 300L) ), collapse = '\n'))
  }

  # Any JSON library reads the file.
  if (requireNamespace('jsonlite', quietly = TRUE)) {
    read <- jsonlite::fromJSON('../expected/formula_spec.json', simplifyVector = FALSE)
    ids  <- vapply(c(read$cases, read$mieco), `[[`, '', 'id')
    expect_identical(anyDuplicated(ids), 0L)
    expect_true(length(read$cases) > 1500L)
  }

#})
