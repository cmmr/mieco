# Figures by their marks (tests/full/expected/plot_marks.rds): calls on stored
# results, with the marks that the PDF of each has (core_plots.r). They were made while
# R's own drawing code was still there, and are the marks that both it and the core
# drew, to 0.01 points; for those with `own`, whose differences plans/core_plots.md
# lists, the marks are the core's. (`unordered`: drawn in another order, which shows nowhere.) And 290 mistakes, with what is said of each (`errors`).
#
# `figures` is what is compared everywhere: a digest of what the core laid out.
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

# The largest distance between marks whose order says nothing: each with the nearest one
# that is of its kind and style.
unordered_differ <- function (a, b) {
  flat <- function (m) lapply(m, function (p) if (startsWith(p$what, 're ')) whole_path(strsplit(p$what, ' ', fixed = TRUE)[[1L]], p$style, p$at) else p)
  key  <- function (m) vapply(m, function (p) paste(c(p$what, p$style), collapse = '\t'), '')
  a <- flat(a); b <- flat(b)
  ka <- key(a); kb <- key(b); u <- unique(c(ka, kb))
  na <- tabulate(match(ka, u), length(u)); nb <- tabulate(match(kb, u), length(u))
  if (any(na != nb)) {
    i <- which(na != nb)
    return (structure(NA_real_, why = paste0(length(a), ' and ', length(b), ' marks: ', paste(utils::head(paste0(gsub('\t', ',', u[i]), ' ', na[i], '/', nb[i]), 5), collapse = ' | '))))
  }
  worst <- structure(0, at = '')
  ga <- split(seq_along(a), factor(ka, u)); gb <- split(seq_along(b), factor(kb, u))
  for (k in seq_along(u)) {
    n <- unique(lengths(lapply(c(a[ga[[k]]], b[gb[[k]]]), `[[`, 'at')))
    if (length(n) != 1L) return (structure(NA_real_, why = paste('another number of points:', u[[k]])))
    if (!n) next
    x <- matrix(unlist(lapply(a[ga[[k]]], `[[`, 'at')), n); y <- matrix(unlist(lapply(b[gb[[k]]], `[[`, 'at')), n)
    left <- seq_len(ncol(y))
    for (i in seq_len(ncol(x))) {
      d <- if (n == 1L) abs(y[, left] - x[, i]) else do.call(pmax, lapply(seq_len(n), function (r) abs(y[r, left] - x[r, i])))
      j <- which.min(d)
      if (d[[j]] > worst) worst <- structure(d[[j]], at = gsub('\t', ',', u[[k]]))
      left <- left[-j]
    }
  }
  worst
}

# The marks that a case draws now.
case_marks <- function (case, env) {
  m <- suppressWarnings(suppressMessages(pdf_marks(function () eval(case$call, env), w = case$size[[1L]], h = case$size[[2L]])))
  unpack_marks(pack_marks(m))
}
case_differs <- function (case, m) (if (isTRUE(case$unordered)) unordered_differ else marks_differ)(unpack_marks(case$marks), m)

# The figures that a case's call lays out, as the core has them for a device of the case's size
# whose text it measures by its own tables: numbers that no device, version of R or platform
# has a part in. (What a PDF has depends on all three: R's metrics of its fonts are of whole
# points, 4.6 and 3.6 round others than 4.3 does, and each writes letters that aren't
# ASCII in its own way.)
case_figures <- function (case, env) {
  out <- list()
  PLOT_CORE$seen <- function (x, type, args) {
    d <- core_device()
    d[c('width', 'height')] <- as.list(graphics::par('fin'))
    d$ascii <- FALSE
    out[[length(out) + 1L]] <<- figure_digest(core_figure(x, type, args, d))
  }
  # (A number is a colour of the palette, which R 4.0 changed.)
  old <- grDevices::palette(c('black', '#DF536B', '#61D04F', '#2297E6', '#28E2E5', '#CD0BBC', '#F5C710', 'gray62'))
  on.exit({ PLOT_CORE$seen <- NULL; grDevices::palette(old) })
  grDevices::pdf(NULL, case$size[[1L]], case$size[[2L]])
  tryCatch(suppressWarnings(suppressMessages(eval(case$call, env))), finally = grDevices::dev.off())
  out
}

# A figure in a few numbers: of each panel and mark, what it is, a number of all its text
# (colours too), and how many numbers it has, their sum, each weighted by its place, and how
# large they are.
figure_digest <- function (fig) {
  one <- function (what, m) {
    m   <- m[order(names(m))]
    txt <- unlist(m[vapply(m, is.character, NA)], use.names = FALSE)
    num <- as.double(unlist(m[vapply(m, function (v) is.numeric(v) || is.logical(v), NA)], use.names = FALSE))
    txt <- paste(ifelse(is.na(txt), '-', enc2utf8(txt)), collapse = '\n')
    code <- if (nzchar(txt)) utf8ToInt(txt) else 0
    ok  <- is.finite(num)
    w   <- 1 + (seq_along(num) %% 7) / 7
    data.frame(what = what, text = sum(code * (seq_along(code) %% 97 + 1)), n = sum(ok), none = sum(!ok), sum = signif(sum((num * w)[ok]), 11), size = signif(sum(abs(num * w)[ok]), 6), stringsAsFactors = FALSE)
  }
  marks <- function (m) lapply(m, function (m) one(paste(m$type, m$role), m))
  if (isTRUE(fig$over)) {   # (Drawn over a plot, whose window is the device's.)
    d <- do.call(rbind, marks(fig$panels[[1L]]$marks))
    d[c('n', 'sum', 'size')] <- 0
    return (d)
  }
  do.call(rbind, c(
    list(one('figure', fig[c('width', 'height', 'title', 'background')])), marks(fig$marks),
    unlist(lapply(fig$panels, function (p) c(list(one('panel', p[c('name', 'cell', 'margins', 'text_size', 'window')])), marks(p$marks))), recursive = FALSE) ))
}

# '' when two digests are of the same figure, to 1e-7 of its numbers' size; else what differs.
digests_differ <- function (a, b) {
  if (length(a) != length(b)) return (paste(length(a), 'and', length(b), 'figures'))
  for (i in seq_along(a)) {
    p <- a[[i]]; q <- b[[i]]
    if (!identical(p$what, q$what)) return (paste('other marks:', paste(setdiff(p$what, q$what), collapse = ', '), '|', paste(setdiff(q$what, p$what), collapse = ', '), '|', nrow(p), 'and', nrow(q)))
    if (length(k <- which(p$n != q$n | p$none != q$none))) return (paste('another number of values:', p$what[[k[[1L]]]]))
    if (length(k <- which(abs(p$sum - q$sum) > 1e-7 * p$size + 1e-9))) return (paste('moved:', p$what[[k[[1L]]]], format(p$sum[[k[[1L]]]], digits = 10), format(q$sum[[k[[1L]]]], digits = 10)))
    if (length(k <- which(p$text != q$text))) return (paste('other text or colours:', p$what[[k[[1L]]]]))
  }
  ''
}

# Expects of the cases whose names `pattern` finds (every `by`-th) that their figures are
# those stored, on any platform; and on the machine that made the marks (MIECO_SAME_BITS=1:
# R 4.3 on Linux, pdf()'s Helvetica), that their PDFs have the same marks too, which R's own
# code drew.
expect_marks <- function (pattern, by = 1L) {
  f   <- readRDS('../expected/plot_marks.rds')
  env <- list2env(f$x, parent = parent.frame())
  f$cases <- f$cases[grepl(pattern, vapply(f$cases, `[[`, '', 'name'), perl = TRUE)]
  worst   <- 0
  for (case in f$cases[seq(1L, length(f$cases), by)]) {
    info <- paste(case$name, paste(deparse(case$call, 500L), collapse = ''))
    why  <- digests_differ(case$figures, case_figures(case, env))
    expect_identical(why, '', info = paste(info, why))
    if (!identical(Sys.getenv('MIECO_SAME_BITS'), '1')) next
    d <- case_differs(case, case_marks(case, env))
    # (The weights' names beside response curves are spread by the font's height.)
    ok <- isTRUE(d < if (grepl(' prc ', case$name)) 1.5 else 0.0201)
    if (!is.na(d) && !grepl(' prc ', case$name)) worst <- max(worst, d)
    expect_true(ok, info = paste(info, format(as.vector(d)), attr(d, 'why'), attr(d, 'at')))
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
