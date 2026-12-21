# Every function's probe call (../schema_probes.r), once:
#
# 1. Regression. Each result, and the tables as.data.frame() makes of it,
#    hold the values stored in ../expected/regression.rds (see
#    ../regression.r), to 1e-8. A difference is a change in a result. If
#    the change is intended (a fix, a new default), run the validation tier,
#    then
#
#        Rscript data-raw/expected/regression.r
#
#    and commit the new expected/regression.rds with the change.
#
# 2. The result contract. A mieco result names its function and kind, and
#    the plots that draw it, each of which draws it and gives it back
#    invisibly; it has a methods sentence; as.data.frame() gives a data
#    frame for it and for each of its parts. test-result_contract.r checks
#    the finer points, function by function.

source('../schema_probes.r', local = TRUE)
source('../regression.r', local = TRUE)

stored  <- readRDS('../expected/regression.rds')
results <- probe_results()


# 1. Regression. ====

expect_identical(setdiff(names(results), names(stored)), character(0),
                 info = 'functions without stored values: run data-raw/expected/regression.r')
expect_identical(setdiff(names(stored), names(results)), character(0),
                 info = 'stored values of functions without a probe: run data-raw/expected/regression.r')

for (fn in intersect(names(results), names(stored))) {
  d <- regression_diff(regression_entry(results[[fn]]), stored[[fn]])
  expect_null(d, info = paste0(fn, '(): ', d))
}

# mgcv's model objects are not stored: their QR factors differ in sign
# between BLAS libraries (Windows, OpenBLAS). ord_surface()'s probe keeps
# them (keep_gam = TRUE); its own results are stored.
expect_true(inherits(attr(results$ord_surface, 'gam')[[1]], 'gam'))
expect_false(any(grepl('@gam', names(stored$ord_surface), fixed = TRUE)))
expect_true(any(startsWith(names(stored$ord_surface), 'x$result$edf')))


# 2. The result contract. ====

# Plots that need more than the result to draw.
NEEDS_MORE <- c('dbmem:map')

grDevices::pdf(NULL)
for (fn in names(results)) {
  r <- results[[fn]]
  if (!is_mieco(r) || identical(fn, 'methods_text')) next

  m <- attr(r, '.mieco')
  expect_true(identical(m$fn, fn) || is.character(m$fn) && length(m$fn) == 1L, info = fn)
  expect_true(is.character(m$kind) && length(m$kind) >= 1L, info = fn)

  for (p in m$plots) {
    if (paste0(fn, ':', p) %in% NEEDS_MORE) next
    v <- withVisible(suppressWarnings(suppressMessages(get(paste0('plot_', p))(r))))
    expect_true(identical(v$value, r) && !v$visible, info = paste0(fn, ': plot_', p, '()'))
  }

  txt <- methods_text(r)
  expect_true(is.character(txt) && nzchar(txt[['text']]) && all(nzchar(names(txt))),
              info = paste0(fn, ': methods_text()'))

  for (part in c(list(NULL), as.list(result_parts(r)))) {
    d <- if (is.null(part)) as.data.frame(r) else as.data.frame(r, part = part)
    expect_true(is.data.frame(d) && ncol(d) > 0L, info = paste0(fn, ': as.data.frame(part = ', part %||% 'NULL', ')'))
  }
}
grDevices::dev.off()
