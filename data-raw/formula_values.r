# src/core/tests/formula_values.h, for src/core/tests/test_core.c, which runs
# without R on every platform: some of the vectors of
# tests/full/expected/formula_spec.json (plans/formula_spec.md), and the two
# data frames that they use. tests/full/build/test-core_formula.r runs all.
#
# Run from the package root:  Rscript data-raw/formula_values.r

source('tests/full/core_formula.r')
spec <- formula_spec('tests/full/expected/formula_spec.json')
ids  <- vapply(spec$cases, `[[`, '', 'id')

# Each group's, spread over it.
some <- function (group, k) {
  at <- grep(sprintf('^%s-[0-9]+$', group), ids)
  ids[at[unique(round(seq(1, length(at), length.out = k)))]]
}
take <- c(
  some('terms-basic', 5), some('terms-interaction', 5), some('terms-nesting', 6), some('terms-power', 6), some('terms-minus', 7),
  some('terms-intercept', 9), some('terms-response', 5), some('terms-offset', 5), some('terms-special', 8), some('terms-labels', 15),
  some('terms-arithmetic', 44), some('terms-keep_order', 2), some('random-terms', 8), some('error', 40), 'error-dot', some('outside', 40), some('function', 100),
  some('design-full_or_contrasts', 16), some('design-columns', 24), some('design-missing-omit', 6), some('design-missing-pass', 6),
  some('design-missing-fail', 2), some('design-contr.sum', 2), some('design-contr.helmert', 2), some('design-contr.SAS', 2) )
stopifnot(!anyDuplicated(take))

# C's: bytes beyond ASCII and control characters in octal, always 3 digits.
c_string <- function (x) if (is.null(x) || is.na(x)) 'NULL' else {
  b   <- as.integer(charToRaw(enc2utf8(x)))
  odd <- b < 32L | b > 126L
  s   <- ifelse(b == 34L, '\\"', ifelse(b == 92L, '\\\\', ''))
  s[s == ''] <- rawToChar(as.raw(ifelse(odd, 63L, b)), multiple = TRUE)[s == '']
  s[odd]     <- sprintf('\\%03o', b[odd])
  paste0('"', paste(s, collapse = ''), '"')
}
c_number <- function (x) ifelse(is.nan(x), 'NAN', ifelse(is.na(x), 'NA', ifelse(is.finite(x), sprintf('%.17g', x), ifelse(x > 0, 'INFINITY', '-INFINITY'))))
c_wrap   <- function (x, indent) paste(strwrap(paste(x, collapse = ', '), 110, prefix = strrep(' ', indent)), collapse = '\n')

# What a case gives, as test_core.c writes it too: a line for the intercept,
# the response and the variables; one for each term, its label and its column
# of `factors`; one for each column, its name and its term; and the rows.
as_text <- function (k) {
  if (!is.null(k$outside)) return ('outside\n')
  if (!is.null(k$error))   return (paste0(k$error$stage, if (k$error$stage != 'parse') paste0(' ', k$error$r), '\n'))
  t <- k$terms
  line <- function (...) paste0(paste(..., collapse = '', sep = ''), '\n')
  paste0(c(
    line(t$intercept, ' ', t$response, if (length(t$variables)) paste0(' [', strs(t$variables), ']', collapse = '')),
    vapply(seq_along(t$labels), function (j) line(t$labels[[j]], paste0(' ', ints(t$factors[[j]]), collapse = '')), ''),
    if (!is.null(k$design)) c(
      vapply(seq_along(k$design$columns), function (j) line(k$design$columns[[j]], ' ', k$design$assign[[j]]), ''),
      line('rows', paste0(' ', ints(k$design$rows), collapse = '')) ) ), collapse = '')
}

frame <- function (nm) {
  d    <- spec$frames[[nm]]
  col  <- function (j) {
    v <- d[[j]]
    if (is.factor(v)) sprintf('static const char *const F_%s_%d_L[] = { %s };\nstatic const int F_%s_%d[] = {\n%s };', nm, j,
                              paste(vapply(levels(v), c_string, ''), collapse = ', '), nm, j,
                              c_wrap(ifelse(is.na(v), 'NA_INT', as.integer(v)), 2L))
    else if (is.character(v)) sprintf('static const char *const F_%s_%d[] = {\n%s };', nm, j, paste0('  ', paste(vapply(v, c_string, ''), collapse = ', ')))
    else if (is.double(v))    sprintf('static const double F_%s_%d[] = {\n%s };', nm, j, c_wrap(c_number(v), 2L))
    else                      sprintf('static const int F_%s_%d[] = {\n%s };', nm, j, c_wrap(ifelse(is.na(v), 'NA_INT', as.integer(v)), 2L))
  }
  entry <- function (j) {
    v <- d[[j]]
    sprintf('  { %s, %s, F_%s_%d, %s, %d, %d }', c_string(names(d)[[j]]),
            if (is.double(v)) 'MI_T_DOUBLE' else if (is.character(v)) 'MI_T_STRING' else if (is.logical(v)) 'MI_T_LOGICAL' else 'MI_T_INTEGER',
            nm, j, if (is.factor(v)) sprintf('F_%s_%d_L', nm, j) else 'NULL', nlevels(v), is.ordered(v))
  }
  c(vapply(seq_along(d), col, ''),
    sprintf('#define F_%s_N %d', nm, nrow(d)),
    sprintf('static const formula_column_t F_%s[] = {', nm), paste(vapply(seq_along(d), entry, ''), collapse = ',\n'), '};', '')
}

x     <- double(0)
cases <- character(0)
for (id in take) {
  k  <- spec$cases[[match(id, ids)]]
  at <- length(x)
  if (!is.null(k$design)) x <- c(x, mat(k$design$x))
  cases <- c(cases, sprintf('  { %s, %s, %s, %s, %s, %s, %d, %d, %d,\n    %s }',
    c_string(id), c_string(k$formula), c_string(k$frame), c_string(k$na), c_string(k$contrasts[[1]]), c_string(k$contrasts[[2]]),
    !is.null(k$keep_order), at, length(x) - at, c_string(as_text(k)) ))
}

con <- file('src/core/tests/formula_values.h', 'wb')
writeLines(c(
  '// Copyright (c) 2026 mieco authors',
  '// Licensed under the MIT License: https://opensource.org/license/mit',
  '//',
  '// Written by data-raw/formula_values.r: do not edit. Test vectors of',
  '// plans/formula_spec.md: a formula, its data frame and settings, where its',
  '// matrix starts in FORMULA_X and how many values it has, and what it gives.',
  '',
  '// (NA is no constant in C: test_core.c puts it where this stands.)',
  '#define NA     -9e99',
  '#define NA_INT MI_NODE_NA_INT',
  '',
  'typedef struct {',
  '  const char        *name;',
  '  int                type;',
  '  const void        *values;',
  '  const char *const *levels;',
  '  int                n_levels, ordered;',
  '} formula_column_t;',
  '',
  frame('main'), frame('missing'),
  'static const struct {',
  '  const char *id, *formula, *frame, *na, *contrasts, *contrasts_ordered;',
  '  int         keep_order, at, n;',
  '  const char *gives;',
  '} FORMULA_CASES[] = {',
  paste(cases, collapse = ',\n'),
  '};',
  '',
  'static const double FORMULA_X[] = {',
  c_wrap(c_number(x), 2L),
  '};' ), con, useBytes = TRUE)
close(con)
cat(length(take), 'cases,', length(x), 'values,', file.size('src/core/tests/formula_values.h'), 'bytes\n')
