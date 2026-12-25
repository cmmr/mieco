# Expected values for the core's distribution and special functions
# (src/core/dist.h).
#
#   python3 data-raw/expected/core_math.py    # the exact values: truth.csv
#   Rscript data-raw/expected/core_math.r
#
# Adds R's own values and writes
#   tests/full/expected/core_math.rds   for test-core_math.r (tests/full/)
#   src/core/tests/dist_values.h        for src/core/tests/test_core.c, which
#                                       runs without R, on every platform
# In both, `expected` is R's value (to 17 digits, by R 4.3.3) where that is
# within 1e-14 of the exact one, and the exact one where R's is further off
# (`from`: "R" or "exact").

d <- utils::read.csv('data-raw/expected/core_math/truth.csv')

# (r_math(), CORE_FNS and core_flags().)
source('tests/full/core_math.r')

d$r <- vapply(seq_len(nrow(d)), FUN.VALUE = 0, function (i) {
  args <- as.list(unlist(d[i, c('x', 'a', 'b')]))
  as.double(r_math(d$fn[[i]], args[!is.na(args)], d$lower[[i]] == 1, d$log[[i]] == 1))
})

close_to   <- !is.na(d$r) & abs(d$r - d$value) <= 1e-14 * abs(d$value)
d$expected <- ifelse(close_to, d$r, d$value)
d$from     <- ifelse(close_to, 'R', 'exact')

cat(R.version.string, '\n')
print(table(d$fn, d$from))

# Every combination of missing, infinite, zero, negative and plain
# arguments, by R alone. Left out, because R's own answer there is not the
# limit: a gamma of infinite shape and a finite x (NaN for some x and not for
# others), the F density at Inf (NaN with few df), a t quantile of 1/2 (3e-16
# for some df), and choose() with an infinite n and qnbinom() with an
# infinite size (NaN or Inf).
plain <- c(NA, NaN, -Inf, -1, 0, 0.3, 0.5, 1, 2, 3.5, 40, Inf)
special <- list()
for (fn in CORE_FNS) {
  k   <- if (fn %in% CORE_ONE) 1 else if (fn %in% CORE_TWO) 2 else 3
  a   <- unname(as.list(do.call(expand.grid, rep(list(plain), k))))
  inf <- function (i) !is.na(a[[i]]) & is.infinite(a[[i]])
  out <- switch(fn,
    pgamma  = , pchisq = inf(2) & !inf(1),
    df      = inf(1),
    choose  = , lchoose = inf(1),
    qnbinom = inf(2),
    qt      = !is.na(a[[1L]]) & a[[1L]] == 0.5,
    rep(FALSE, length(a[[1L]])) )
  a <- lapply(a, `[`, !out)
  for (f in core_flags(fn))
    special[[length(special) + 1L]] <- list(
      fn = fn, args = a, lower = f[[1L]], log = f[[2L]], value = r_math(fn, a, f[[1L]], f[[2L]]) )
}

saveRDS(list(values = d, special = special), 'tests/full/expected/core_math.rds', version = 2)

num <- function (x) ifelse(is.na(x), 'NAN', formatC(x, digits = 17, format = 'g', width = 1))
writeLines(con = 'src/core/tests/dist_values.h', c(
  '// Copyright (c) 2026 mieco authors',
  '// Licensed under the MIT License: https://opensource.org/license/mit',
  '//',
  '// Written by data-raw/expected/core_math.r: do not edit. A function, its',
  '// arguments (NAN: none), lower_tail, log, and what to expect: R 4.3.3\'s',
  '// value, or, marked "exact", the value in ball arithmetic where R\'s is not',
  '// within 1e-14 of it.',
  '',
  'static const struct {',
  '  const char *fn;',
  '  double x, a, b;',
  '  int    lower, log;',
  '  double value;',
  '} DIST_VALUES[] = {',
  sprintf('  { "%s", %s, %s, %s, %d, %d, %s }%s%s',
    d$fn, num(d$x), num(d$a), num(d$b), d$lower, d$log, num(d$expected),
    ifelse(seq_len(nrow(d)) < nrow(d), ',', ''), ifelse(d$from == 'exact', '  // exact', '')),
  '};' ))
