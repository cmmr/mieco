# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# Writes src/core/references_data.c: the references that mieco cites (REFERENCES,
# R/references.r, which the help pages are made from too), for list_references() and
# methods_text() in every binding; and the titles of the help pages of the functions
# that methods_text() has no sentence for.
#
#   Rscript data-raw/references.r [--check]      # with the package installed
#
# Run it after a change to a reference, or to which functions there are, and install
# again. tests/full/build/test-references.r fails until it is run (as `--check` does).

references_lines <- function (ns = asNamespace('mieco')) {

  # Text in ASCII, whatever it holds (and no `??`, which begins a trigraph).
  str <- function (x) {
    b   <- as.integer(charToRaw(enc2utf8(x)))
    out <- ifelse(b < 128L, rawToChar(as.raw(pmin(b, 127L)), multiple = TRUE), sprintf('\\%03o', b))
    odd <- b %in% c(34L, 92L, 63L)
    out[odd] <- paste0('\\', out[odd])
    paste0('"', paste(out, collapse = ''), '"')
  }
  row <- function (a, b) paste0('  { ', str(a), ', ', str(b), ' },')

  refs <- ns$REFERENCES[sort(names(ns$REFERENCES), method = 'radix')]
  stopifnot(!anyDuplicated(names(refs)), nchar(refs, 'bytes') < 4000L)

  # The functions that are no method of a wrapper, and have no sentence.
  rows <- unlist(lapply(setdiff(ns$list_wrappers()$wrapper, 'normalize'), function (w)
    paste0(if (w == 'replace_zeros') 'replace_zeros_', ns$list_methods(w)$id)))
  own  <- ns$native_run('.methods_sentences', list(), list())$fn
  fns  <- setdiff(ns$schema_functions(), c(rows, own))
  titles <- vapply(fns, function (fn) {
    t <- Find(function (x) identical(attr(x, 'Rd_tag'), '\\title'), ns$rd_page(fn))
    trimws(gsub('\\s+', ' ', paste(ns$rd_text(t), collapse = ' ')))
  }, '')

  c('// Copyright (c) 2026 mieco authors',
    '// Licensed under the MIT License: https://opensource.org/license/mit',
    '//',
    '// The references that mieco cites, and titles of help pages (references.h).',
    '// Written by data-raw/references.r: change them in R/references.r.',
    '',
    '#include "references.h"',
    '',
    'const mi_reference_t MI_REFERENCES[] = {', unname(mapply(row, names(refs), refs)), '  { 0, 0 }', '};',
    '',
    'const mi_words_t MI_HELP_TITLES[] = {', unname(mapply(row, fns, titles)), '  { 0, 0 }', '};')
}

if (sys.nframe() == 0L) {
  file  <- 'src/core/references_data.c'
  lines <- references_lines()
  if ('--check' %in% commandArgs(TRUE)) {
    if (!identical(readLines(file), lines)) stop(file, ' is stale: run data-raw/references.r.')
  } else {
    con <- file(file, 'wb')
    writeLines(lines, con, sep = '\n', useBytes = TRUE)
    close(con)
  }
}
