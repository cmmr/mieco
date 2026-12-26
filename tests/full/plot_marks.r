# Figures by their marks (tests/full/expected/plot_marks.rds): 931 calls on stored
# results, with the marks that the PDF of each has (core_plots.r). They were made while
# R's own drawing code was still there: 913 are the marks that both it and the core
# drew, to 0.01 points; for those with `own`, whose differences plans/core_plots.md
# lists, the marks are the core's. And 290 mistakes, with what is said of each (`errors`).
#
# data-raw/plot_marks.r draws them again, when a figure is changed on purpose.

source('../core_plots.r', local = TRUE)

# Marks as three vectors and a table of their words: numbers in hundredths of a point,
# as differences, which files hold in less.
pack_marks <- function (m) {
  word <- vapply(m, function (x) paste(c(x$what, x$style), collapse = '\t'), '')
  at   <- lapply(m, function (x) as.integer(round(100 * x$at)))
  u    <- unique(word)
  at   <- as.integer(unlist(at))
  list(words = u, word = match(word, u), n = lengths(lapply(m, `[[`, 'at')), at = if (length(at) > 2L) c(at[1:2], diff(at, 2L)) else at)
}
unpack_marks <- function (p) {
  end <- cumsum(p$n)
  at  <- if (length(p$at) > 2L) diffinv(p$at[-(1:2)], 2L, 1L, p$at[1:2]) else p$at
  lapply(seq_along(p$word), function (i) {
    w <- strsplit(paste0(p$words[[p$word[[i]]]], '\t.'), '\t', fixed = TRUE)[[1L]]
    list(what = w[[1L]], style = w[-c(1L, length(w))], at = at[seq_len(p$n[[i]]) + end[[i]] - p$n[[i]]] / 100)
  })
}

# Sorted, for the marks whose order says nothing.
unordered <- function (m) {
  if (!length(m)) return (m)
  at <- t(vapply(m, function (p) c(p$at, numeric(6))[1:6], numeric(6)))
  m[order(vapply(m, `[[`, '', 'what'), round(at[, 5]), round(at[, 6]), round(at[, 1]), round(at[, 2]), vapply(m, function (p) paste(p$style, collapse = ''), ''))]
}

# The marks that a case draws now.
case_marks <- function (case, env) {
  m <- suppressWarnings(suppressMessages(pdf_marks(function () eval(case$call, env), w = case$size[[1L]], h = case$size[[2L]])))
  m <- unpack_marks(pack_marks(m))
  if (isTRUE(case$unordered)) unordered(m) else m
}

# Expects of the cases whose names `pattern` finds (every `by`-th) that they draw their
# marks. (R's own ramps round a colour otherwise before 4.0, and its axes have other gaps.)
expect_marks <- function (pattern, by = 1L) {
  f   <- readRDS('../expected/plot_marks.rds')
  env <- list2env(f$x, parent = parent.frame())
  f$cases <- f$cases[grepl(pattern, vapply(f$cases, `[[`, '', 'name'), perl = TRUE)]
  worst   <- 0
  for (case in f$cases[seq(1L, length(f$cases), by)]) {
    d <- marks_differ(unpack_marks(case$marks), case_marks(case, env))
    # (The weights' names beside response curves are spread by the font's height.)
    ok <- isTRUE(d < if (grepl(' prc ', case$name)) 1.5 else 0.0201)
    if (!is.na(d) && !grepl(' prc ', case$name)) worst <- max(worst, d)
    # (The stored marks are of the PDF device of the machine that made them: other
    # platforms and versions of R place text up to 0.2 points off and write some
    # letters otherwise. Elsewhere each figure is drawn, and not compared, until
    # the comparison is made to hold everywhere: MIECO_SAME_BITS=1 says where.)
    if (!identical(Sys.getenv('MIECO_SAME_BITS'), '1')) { expect_true(is.numeric(d) || is.na(d)); next }
    expect_true(ok, info = paste(case$name, paste(deparse(case$call, 500L), collapse = ''), format(as.vector(d)), attr(d, 'why'), attr(d, 'at')))
  }
  invisible(worst)
}

# And that the mistakes are refused in the same words, with no page begun.
expect_refused <- function (by = 1L) {
  f   <- readRDS('../expected/plot_marks.rds')
  env <- list2env(f$x, parent = parent.frame())
  for (e in f$errors[seq(1L, length(f$errors), by)]) {
    file <- tempfile(fileext = '.pdf')
    grDevices::pdf(file, compress = FALSE)
    err <- tryCatch({ suppressWarnings(suppressMessages(eval(e$call, env))); NULL }, error = identity)
    grDevices::dev.off()
    info <- paste(deparse(e$call, 500L), collapse = '')
    expect_inherits(err, 'mieco_input_error', info = info)
    expect_identical(conditionMessage(err), e$says, info = info)
    # (Of a split, the axes that a level has are known once its panels are measured.)
    if (!grepl('split_', info)) expect_false(any(grepl('/Type /Page ', readLines(file, warn = FALSE), fixed = TRUE)), info = info)
    unlink(file)
  }
}
