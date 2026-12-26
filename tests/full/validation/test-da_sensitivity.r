# (Validation tier. The build tier's tests/full/build/test-da_sensitivity.r has the rest.)

#test_that("da_sensitivity", {

  # da_sensitivity(): every run equals the direct call with that setting;
  # the settings come from `...`, else the registry's defaults; ANCOM-BC's
  # pseudocount runs are the fits behind its `passed_ss`; the runs, the
  # table and the summary; threading; errors; plots. And the `zeros`
  # argument of the methods that take a table without zeros.

  set.seed(3)
  n <- 16L; D <- 12L
  x <- matrix(rpois(n * D, 12), n, D, dimnames = list(paste0('S', 1:n), paste0('F', 1:D)))
  x[sample(length(x), 30)] <- 0L
  x[1:8, 1:3] <- x[1:8, 1:3] * 6L
  x[9:16, 4]  <- x[9:16, 4] * 6L
  x[, 5]      <- c(3L, 4L, 2L, 5L, 3L, 2L, 4L, 3L, 0L, 0L, 1L, 0L, 0L, 2L, 0L, 0L)
  meta <- data.frame(
    row.names = rownames(x),
    grp = rep(c('a', 'b'), each = 8),
    age = c(31, 45, 52, 38, 29, 61, 44, 50, 36, 58, 41, 47, 33, 55, 39, 60),
    stringsAsFactors = FALSE )


  # -----------------------------------------------------------------------
  # The methods' `zeros`: the method of replace_zeros()'s table.
  # -----------------------------------------------------------------------

  zf <- list_da_tests()
  zf <- zf$id[zf$zero_free_ok]
  for (m in zf) {
    a <- list(x, m, 'grp', meta, cpus = 1)
    if (m == 'lefse') a$n_bootstraps <- 5L
    if (m %in% c('ancombc', 'ancombc2')) a$sensitivity <- FALSE
    for (z in c('mult', 'gbm')) {
      r1 <- suppressWarnings(do.call(da_test, c(a, list(zeros = z))))
      a2 <- a
      a2[[1]] <- replace_zeros(x, z)
      r2 <- suppressWarnings(do.call(da_test, a2))
      expect_identical(no_mieco(r1), no_mieco(r2), info = paste(m, z))
      # The history records the replacement, and the norm its step.
      h <- get_mieco(r1, 'history')
      expect_identical(h[[length(h)]]$args$zeros, z, info = m)
      expect_identical(get_mieco(r1, 'norm')[[1]], 'zeros', info = m)
    }
  }


  # -----------------------------------------------------------------------
  # The registry of settings.
  # -----------------------------------------------------------------------

  for (i in seq_len(nrow(DA_SETTINGS))) {
    r <- DA_SETTINGS[i, ]
    expect_true(r$setting %in% names(formals(get(r$id))), info = paste(r$id, r$setting))
    expect_true(r$id %in% list_da_tests('id'), info = r$id)
  }
  # Every method but two has a default setting; list_da_tests() lists them.
  li <- list_da_tests()
  for (id in li$id[!is.na(li$settings)]) {
    parts <- strsplit(strsplit(li$setting_values[li$id == id], '; ', fixed = TRUE)[[1]], ': ', fixed = TRUE)
    expect_identical(vapply(parts, `[[`, '', 1L), strsplit(li$settings[li$id == id], ', ', fixed = TRUE)[[1]], info = id)
    expect_identical(
      lapply(parts, function (p) strsplit(p[[2]], ', ', fixed = TRUE)[[1]]),
      unname(lapply(da_settings(id), function (s) as.character(s$values))), info = id )
  }


  # -----------------------------------------------------------------------
  # The default settings, when the call varies none.
  # -----------------------------------------------------------------------

  tests <- Filter(function (p) p$name == 'test', mieco_schema('da_sensitivity')$params)[[1]]
  ids   <- vapply(tests$choices, `[[`, '', 'id')
  expect_identical(ids, with(list_da_tests(), id[!is.na(settings)]))
  expect_false(any(c('indicator_species', 'metagenomeseq_zig') %in% ids))
  # Each choice says the values its settings are varied over.
  expect_identical(tests$choices[[match('deseq2', ids)]]$setting_values, match_da_test('deseq2')$setting_values)


  # -----------------------------------------------------------------------
  # Identical for any cpus.
  # -----------------------------------------------------------------------

  for (m in c('ancombc2', 'dirmult_ttest', 'da_lm', 'ancom')) {
    grids <- switch(m,
      dirmult_ttest = list(pseudocount = TRUE, scale_sd = c(0, 1)),
      list(pseudocount = TRUE, zeros = TRUE) )
    run <- function (cpus) suppressWarnings(do.call(
      da_sensitivity,
      c(list(x, m, 'grp', meta, cpus = cpus), if (m == 'dirmult_ttest') list(n_draws = 16L), grids) ))
    r1 <- run(1L)
    expect_identical(run(2L), r1, info = m)
    expect_identical(run(4L), r1, info = m)
  }


  # -----------------------------------------------------------------------
  # Printing and plots.
  # -----------------------------------------------------------------------

  res <- suppressWarnings(da_sensitivity(x, 'da_ttest', 'grp', meta, pseudocount = c(0.5, 2), zeros = TRUE, norm = 'log', cpus = 1))
  grDevices::pdf(NULL)
  # Statistics in the subtitle, notes in the caption (grey): the texts the
  # plot draws with text() or mtext(), sorted by colour.
  heads <- function (x, ...) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    grDevices::dev.control('enable')
    plot(x, ...)
    out <- list(sub = character(0), caption = character(0))
    for (cl in grDevices::recordPlot()[[1]]) {
      a  <- cl[[2]]
      nm <- a[[1]]$name
      if (!nm %in% c('C_text', 'C_mtext')) next
      lab <- if (nm == 'C_text') a[[3]] else a[[2]]
      col <- if (nm == 'C_text') a[[9]] else a[[10]]
      k   <- if (isTRUE(col %in% c('grey30', '#4D4D4D'))) 'caption' else 'sub'
      if (is.character(lab)) out[[k]] <- c(out[[k]], gsub('\n', ' ', lab))
    }
    out
  }
  expect_true('Mine' %in% heads(res, sub = 'Mine')$sub)

#})
