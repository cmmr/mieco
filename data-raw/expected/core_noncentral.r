# Expected values for the core's noncentral distributions
# (src/core/dist_noncentral.c).
#
#   python3 data-raw/expected/core_noncentral.py   # the exact values (see there)
#   Rscript data-raw/expected/core_noncentral.r
#
# Writes
#   tests/full/expected/core_noncentral.rds   for test-core_noncentral.r
#   src/core/tests/noncentral_values.h        for src/core/tests/test_core.c,
#                                             which runs without R
# and prints how far R's own pt(ncp = ), pchisq(), pf() and pbeta() are from the
# exact values. They are too far to be what is expected (only the special
# values, of missing, infinite, zero and negative arguments, are R's).

read <- function (f) utils::read.csv(file.path('data-raw/expected/core_noncentral', f))
d    <- read('truth.csv')
rand <- read('random.csv')

r_nc <- function (fn, x, a, b, ncp, lower, log) suppressWarnings(switch(fn,
  pt     = stats::pt(x, a, ncp, lower.tail = lower, log.p = log),
  pchisq = stats::pchisq(x, a, ncp, lower.tail = lower, log.p = log),
  pf     = stats::pf(x, a, b, ncp, lower.tail = lower, log.p = log),
  pbeta  = stats::pbeta(x, a, b, ncp, lower.tail = lower, log.p = log) ))
cat(R.version.string, '\n')
for (z in list(d, rand)) for (fn in unique(z$fn)) {
  y <- z[z$fn == fn & z$log == 0, ]
  v <- mapply(r_nc, y$fn, y$x, y$a, y$b, y$ncp, y$lower == 1, FALSE)
  e <- abs(v - y$value) / y$value
  cat(sprintf('%-7s %4d values: relative error of R\'s, median %.1e, above 1e-10 in %d, above 0.01 in %d; absolute, at most %.1e\n',
              fn, nrow(y), stats::median(e), sum(!(e < 1e-10)), sum(!(e < 0.01)), max(abs(v - y$value), na.rm = TRUE)))
}

plain   <- c(NA, NaN, -Inf, -1, 0, 0.3, 1, 2, 3.5, Inf)
special <- list()
for (fn in c('pt', 'pchisq', 'pf', 'pbeta')) {
  a <- unname(as.list(do.call(expand.grid, rep(list(plain), if (fn %in% c('pt', 'pchisq')) 3 else 4))))
  # (Finite arguments are for the exact values. Out of its support, R's pbeta()
  # doesn't look at the shapes.)
  a <- lapply(a, `[`, Reduce(`|`, lapply(a, function (v) !(v %in% c(0.3, 1, 2, 3.5)))))
  if (fn == 'pbeta') a <- lapply(a, `[`, Reduce(`&`, lapply(a[-1L], function (v) is.na(v) | (v > 0 & v < Inf))))
  b <- if (length(a) == 4L) a[[3L]] else NA
  for (lower in c(TRUE, FALSE)) for (log in c(TRUE, FALSE))
    special[[length(special) + 1L]] <- list(
      fn = fn, args = a, lower = lower, log = log, value = r_nc(fn, a[[1L]], a[[2L]], b, a[[length(a)]], lower, log) )
}

saveRDS(list(values = d, random = rand, special = special), 'tests/full/expected/core_noncentral.rds', version = 2)

num <- function (x) ifelse(is.na(x), 'NAN', formatC(x, digits = 17, format = 'g', width = 1))
writeLines(con = 'src/core/tests/noncentral_values.h', c(
  '// Copyright (c) 2026 mieco authors',
  '// Licensed under the MIT License: https://opensource.org/license/mit',
  '//',
  '// Written by data-raw/expected/core_noncentral.r: do not edit. A noncentral',
  '// distribution, its arguments (NAN: none), lower_tail, log, and the value in',
  '// ball arithmetic.',
  '',
  'static const struct {',
  '  const char *fn;',
  '  double x, a, b, ncp;',
  '  int    lower, log;',
  '  double value;',
  '} NC_VALUES[] = {',
  sprintf('  { "%s", %s, %s, %s, %s, %d, %d, %s }%s',
    d$fn, num(d$x), num(d$a), num(d$b), num(d$ncp), d$lower, d$log, num(d$value),
    ifelse(seq_len(nrow(d)) < nrow(d), ',', '')),
  '};' ))
