# (Validation tier.) mieco's R functions and the core's designs against R's
# model.matrix(), on random formulas and data; and the core's functions
# (log(), scale(), poly(), ns(), bs(), factor()) against R's.

if (!requireNamespace('splines', quietly = TRUE)) exit_file('splines is not installed')
source('../formula_functions.r', local = TRUE)
source('../formula_spec.r', local = TRUE)

#------------------------------------------------------------------------------
# Random formulas of columns of every kind, with functions among them.
#------------------------------------------------------------------------------
set.seed(20261225)
VARS <- c('a', 'b', 'a', 'b', 's', 'l', 'o', 'x', 'z', '`Body Site`', 'log(z)', 'I(x^2)', 'scale(x)', 'poly(x, 2)', 'ns(z, 2)', 'factor(i)', 'sqrt(z + 1)')
E_ACUTE <- if (l10n_info()[['UTF-8']]) '\u00e9' else 'e'   # (R's names are of the locale.)
frame <- function (n) {
  pick <- function (v) sample(rep_len(v, n))
  data.frame(
    a = factor(pick(c('p', 'q', 'r')), levels = c('unused', 'r', 'p', 'q')), b = pick(c('u', 'v')), s = pick(c('b', 'B', '_', '1', E_ACUTE)), l = pick(c(TRUE, FALSE)),
    o = factor(pick(c('lo', 'mid', 'hi')), levels = c('lo', 'mid', 'hi'), ordered = TRUE), x = round(rnorm(n), 3), z = round(runif(n, 1, 9), 2), i = pick(3:5),
    `Body Site` = pick(c('gut', 'skin (dry)')), check.names = FALSE, stringsAsFactors = FALSE, row.names = paste0('r', seq_len(n)) )
}
bad <- character(0)
for (f in fs_random(1500L, VARS, 3L, 77)) bad <- c(bad, check_design(f, frame(sample(c(12L, 40L, 90L), 1L))))
expect_identical(bad, character(0), info = paste(utils::head(bad, 10L), collapse = '\n'))
expect_true(WORST_OFF$da_design < 1e-11, info = WORST_OFF$da_design)


#------------------------------------------------------------------------------
# The functions, on values of many kinds. The core's poly() is within
# 1e-14 of the exact values at every degree tried, to 9, where R's own loses
# digits with the degree, and from degree 6 on can give another polynomial
# altogether for a few skewed values (plans/core_formula.md): so it is held to
# R's to degree 5, less closely as the degree grows.
#------------------------------------------------------------------------------
values <- function (n) switch(sample(6L, 1L),
  rnorm(n), runif(n, 1e3, 1.01e3), sample(0:12, n, TRUE), rexp(n) * 1e4, seq_len(n) / 7, round(rnorm(n, 50, 10)))
worst <- numeric(0)
where <- character(0)
note  <- function (what, now, want, f, x) {
  off <- if (identical(dim(now), dim(want))) max(abs(now - want)) else Inf
  if (is.na(off)) off <- Inf
  if (!what %in% names(worst) || off > worst[[what]]) {
    worst[[what]] <<- off
    where[[what]] <<- sprintf('%s, x = %s', f, paste(deparse(x), collapse = ''))
  }
}
quiet  <- function (expr) suppressWarnings(tryCatch(expr, error = function (e) NULL))
design <- function (f, x, fit = NULL) formula_call('design', formula = f, data = data.frame(x = x), fit = fit, own = 1L)
R43    <- getRversion() >= '4.3.0'   # Before, knots at the ends of the values stayed there.

n_end  <- 0L
for (r in 1:3000) {
  n <- sample(5:120, 1L)
  x <- values(n)
  u <- length(unique(x))
  y <- runif(9L, min(x) - diff(range(x)) / 4, max(x) + diff(range(x)) / 4)

  g <- sample(1:5, 1L)
  if (g < u && !is.null(p <- quiet(stats::poly(x, g)))) {
    f   <- sprintf('~ 0 + poly(x, %d)', g)
    now <- design(f, x)
    note(paste('poly', g), unname(now$design[, seq_len(g), drop = FALSE]), unname(unclass(p)[, seq_len(g), drop = FALSE]), f, x)
    if (g <= 4L) {
      want <- unname(unclass(stats::predict(p, y)))
      note('poly, new data', unname(design(f, y, now$fit)$design[, seq_len(g), drop = FALSE]) / max(1, abs(want)), want[, seq_len(g), drop = FALSE] / max(1, abs(want)), f, x)
    }
  }

  for (fn in c('ns', 'bs')) {
    k <- sample(if (fn == 'ns') 1:8 else 3:9, 1L)
    b <- quiet(getExportedValue('splines', fn)(x, k))
    f <- sprintf('~ 0 + %s(x, %d)', fn, k)
    e <- quiet(design(f, x))
    if (is.null(b)) { if (R43) expect_null(e, info = f); next }
    kn <- attr(b, 'knots')
    if (!R43 && (any(kn <= min(x)) || any(kn >= max(x)))) next
    # A quantile that is an end of the values but for R's rounding (12 less
    # 2e-15) is a knot there in R, and is moved inside in the core.
    if (any(kn - min(x) < 1e-9 * diff(range(x))) || any(max(x) - kn < 1e-9 * diff(range(x)))) { n_end <- n_end + 1L; next }
    note(fn, unname(e$design[, seq_len(k), drop = FALSE]), unname(unclass(b)[, seq_len(k), drop = FALSE]), f, x)
    want <- quiet(unname(unclass(stats::predict(b, y))))
    note(paste0(fn, ', new data'), unname(design(f, y, e$fit)$design[, seq_len(k), drop = FALSE]) / max(1, abs(want)), want[, seq_len(k), drop = FALSE] / max(1, abs(want)), f, x)
  }

  now <- design('~ 0 + scale(x)', x)
  note('scale', unname(now$design[, 1L, drop = FALSE]), matrix(as.vector(scale(x)), n), 'scale', x)
  pos <- abs(x) + 0.5
  now <- design('~ 0 + log(x) + log(x, 2) + log(x, 3) + log10(x) + log1p(x) + sqrt(x) + exp(-x)', pos)$design
  want <- cbind(log(pos), log(pos, 2), log(pos, 3), log10(pos), log1p(pos), sqrt(pos), exp(-pos), deparse.level = 0)
  # (Of its own size: R's sqrt() on Windows, before 4.6, is off in the last
  # bit for one value in 4,096: MinGW's rounds twice, on the x87.)
  note('log, sqrt, exp', unname(now[, seq_len(7L)]) / pmax(1, abs(want)), want / pmax(1, abs(want)), 'log', x)
  # (R writes some numbers of more than 15 digits with the last one other
  # than rounding makes it.)
  x   <- signif(x, 12)
  now <- design('~ 0 + factor(x)', x)$design
  if (!identical(colnames(now), paste0('factor(x)', levels(factor(x))))) expect_true(FALSE, info = paste('factor(x):', deparse(x)))
}

tol <- c(`poly 1` = 1e-13, `poly 2` = 1e-13, `poly 3` = 1e-13, `poly 4` = 1e-12, `poly 5` = 1e-11, `poly, new data` = 1e-10, ns = 1e-12, bs = 1e-12, `ns, new data` = 1e-12,
         `bs, new data` = 1e-11, scale = 1e-12, `log, sqrt, exp` = 1e-14)
expect_true(n_end < 20L)
for (w in names(tol)) expect_true(worst[[w]] <= tol[[w]], info = paste(w, 'is off by', worst[[w]], 'for', where[[w]]))
cat(paste(names(worst), signif(worst, 2), collapse = '; '), '\n')
