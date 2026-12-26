# Every function's probe call (../schema_probes.r), once:
#
# 1. Regression. Each result, and the tables as.data.frame() makes of it,
#    hold the values stored in ../expected/regression.rds (see
#    ../regression.r), to 1e-6 of each value or of its vector's scale (see
#    regression_diff() there). A difference is a change in a result. If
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

# alpha_gam() and ord_surface() give mgcv's numbers, stored from mgcv 1.9;
# 1.8 (R 3.6 has 1.8-31) computes the smooth terms' p-values otherwise, so
# they are compared only from 1.9.
mgcv_fns <- c('alpha_gam', 'ord_surface')
mgcv19   <- !requireNamespace('mgcv', quietly = TRUE) || utils::packageVersion('mgcv') >= '1.9'
# combat_seq() maps counts with R's qnbinom(), which before R 4.2 can be one
# off (in R 3.6, qnbinom(pnbinom(k)) isn't k for one count in seven).
qnbinom_fns <- c('batch_correct', 'combat_seq')
skip <- c(if (!mgcv19) mgcv_fns, if (getRversion() < '4.2') qnbinom_fns)
for (fn in setdiff(intersect(names(results), names(stored)), skip)) {
  d <- regression_diff(regression_entry(results[[fn]]), stored[[fn]])
  expect_null(d, info = paste0(fn, '(): ', d))
}

# The rule: 1e-6 of each value, floored at 1/1000 of its vector's scale.
# Platform differences seen on CI pass (deseq2()'s lfc_se on Windows, 1e-7
# relative; ancombc2()'s near-zero log_fc with OpenBLAS); changes don't.
st <- list(v = c(0.0419, -0.416, -0.000859002136725643, 0.2259), w = c(0.348184005939187, 0.41))
mv <- function (v, w = st$w) list(v = v, w = w)
expect_null(regression_diff(mv(c(0.0419, -0.416, -0.000859002102229062, 0.2259)), st))
expect_null(regression_diff(mv(st$v, c(0.348184041806898, 0.41)), st))
expect_true(grepl('^v\\[3\\]', regression_diff(mv(c(0.0419, -0.416, -0.00086, 0.2259)), st)))
expect_true(grepl('^w\\[1\\]', regression_diff(mv(st$v, c(0.3481845, 0.41)), st)))
expect_true(grepl('^v\\[2\\]', regression_diff(mv(c(0.0419, -0.41601, -0.000859002136725643, 0.2259)), st)))
expect_null(regression_diff(list(z = c(0, 1e-12)), list(z = c(0, 0))))
expect_true(grepl('^z', regression_diff(list(z = c(0, 1e-10)), list(z = c(0, 0)))))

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
# Parts that a function's results can have, but its probe's doesn't.
PARTS_SOMETIMES <- list(
  anosim = 'pairwise', mrpp = 'pairwise', permanova = 'pairwise', permdisp = 'pairwise', dist_test = c('pairwise', 'kernels'),
  count_ord = c('biplot', 'fit'), dist_ord = c('biplot', 'fit'), rda = c('biplot', 'fit'),  # with constraints
  beta_partition_multi = 'draws',                             # with `n_sites`
  da_lm = c('pairwise', 'means'), da_test = c('pairwise', 'means'), edger = 'f_test', edger_lrt = 'lr_test',
  alpha_kruskal = 'pairwise', alpha_test = 'pairwise', split_level = 'pairwise',
  alpha_lm = c('pairwise', 'means', 'random_effects'), alpha_gam = c('pairwise', 'means') )

for (fn in names(results)) {
  r <- results[[fn]]
  if (!is_mieco(r) || identical(fn, 'methods_text')) next

  # read_moxi()'s object is data with the class `mieco` (so that it prints as
  # a summary), not a result: the functions that read a result say so.
  if (inherits(r, 'moxi')) {
    expect_null(attr(r, '.mieco'), info = fn)
    expect_identical(result_parts(r), character(0), info = fn)
    expect_true(any(grepl('^<moxi>', utils::capture.output(print(r)))), info = fn)
    for (f in list(as.data.frame, function (x) as.data.frame(x, part = 'table'), plot, methods_text,
                   function (x) split_level(x, 'a'), stats::predict)) {
      e <- tryCatch(f(r), error = function (e) e)
      expect_inherits(e, 'mieco_input_error', info = fn)
      expect_true(grepl('is a moxi object', conditionMessage(e), fixed = TRUE), info = fn)
    }
    next
  }

  # The schema lists the parts that the function's results have, in order.
  # (A split call's, "<function>:split", are in test-split.r.)
  if (!grepl(':', fn, fixed = TRUE)) {
    listed <- as.character(mieco_schema(fn)$returns$parts)
    # (Those of a split result alone: the levels, and a name for an only table.)
    if ('levels' %in% listed) listed <- setdiff(listed, 'levels')
    if (length(listed) == 1L && identical(listed, SPLIT_FNS[[fn]]$main) && !length(result_parts(r))) listed <- character(0)
    expect_identical(result_parts(r), setdiff(listed, PARTS_SOMETIMES[[fn]]), info = paste0(fn, ': parts'))
    expect_true(all(PARTS_SOMETIMES[[fn]] %in% listed), info = paste0(fn, ': parts'))
  }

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
    # The core makes the same tables of a result, as text, with the same parts, for the
    # program that has no R. (zero_pattern()'s samples lose their names in R's.)
    if (fn != 'zero_pattern') for (side in if (is.null(part) && any(c('table', 'batch') %in% m$kind)) CLI_SIDES else 'columns') expect_identical(
      .Call(C_mieco_call, '.write_table', c(list(x = r, samples = side), if (!is.null(part)) list(part = part)), cpu_limits()),
      paste(cli_table_text(cli_table(r, part, side)), collapse = ''), info = paste0(fn, ': the core\'s table, part ', part %||% 'NULL') )
  }
  expect_identical(.Call(C_mieco_call, '.result_parts', list(x = r), cpu_limits()), result_parts(r), info = paste0(fn, ': the core\'s parts'))
}
grDevices::dev.off()
