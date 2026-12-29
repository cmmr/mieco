# For test-core_plots.r of both tiers: what a plot draws, as marks, read from the
# PDF that R's device writes of it, and the difference between two plots of them.

# The marks that `draw()` leaves on a page of `w` by `h` inches: a list of
# list(what, style, at): "text" with its string, or a path's operators; the colours,
# width and dashes it is drawn with; and its numbers, in points (to 0.01).
pdf_marks <- function (draw, w = 7, h = 7, ...) {
  file <- tempfile(fileext = '.pdf')
  on.exit(unlink(file))
  grDevices::pdf(file, w, h, useDingbats = FALSE, compress = FALSE, useKerning = FALSE, encoding = 'ISOLatin1.enc', ...)
  tryCatch(draw(), finally = grDevices::dev.off())
  x <- readBin(file, 'raw', file.size(file))
  x[x > as.raw(126)] <- as.raw(63)
  x[x == as.raw(0)]  <- as.raw(63)
  x <- strsplit(rawToChar(x), '\r?\n')[[1L]]
  out <- list()
  a <- grep('^stream', x); b <- grep('endstream', x, fixed = TRUE)
  # (R 3.6 ends a path on the line that begins it: "1 2 m 3 4 l S".)
  for (i in seq_along(a)) if (any(grepl('[0-9] (m|re|Tm)( |$)', y <- x[(a[[i]] + 1L):(b[[i]] - 1L)]))) out <- c(out, stream_marks(y))
  out
}

stream_marks <- function (x) {
  num   <- function (s) as.numeric(regmatches(s, gregexpr('-?[0-9]+\\.?[0-9]*', s))[[1L]])
  style <- c(fill = '', stroke = '', width = '', dash = '')
  path  <- character(); at <- numeric(); out <- list(); clip <- ''
  for (s in x) {
    s <- trimws(s)
    if (endsWith(s, ' scn')) style[['fill']] <- s
    else if (endsWith(s, ' SCN')) style[['stroke']] <- s
    else if (endsWith(s, ' w')) style[['width']] <- s
    else if (endsWith(s, ' d')) style[['dash']] <- s
    else if (startsWith(s, 'Q q')) clip <- s
    else if (grepl('Tj$', s)) {
      p   <- regexpr('Tm (', s, fixed = TRUE)
      out <- c(out, list(list(what = paste('text', substring(s, p + 3L)), style = c(style[['fill']], sub(' .*', '', s)), at = num(sub('^/F[0-9]+ 1 Tf', '', substr(s, 1L, p - 1L))))))
    }
    else if (grepl('( (m|l|c|re)|^(S|f|B|h|h S|h f|h B))( +(S|f|B|l|h))*$', s)) {
      # "1 2 m 3 4 l  S": the operators, and the numbers.
      ops  <- strsplit(gsub('-?[0-9]+\\.?[0-9]*', '', s), ' +')[[1L]]
      ops  <- ops[nzchar(ops)]
      path <- c(path, ops)
      at   <- c(at, num(s))
      if (any(ops %in% c('S', 'f', 'B'))) {
        paint <- ops[ops %in% c('S', 'f', 'B')][[1L]]
        use   <- c(if (paint != 'S') 'fill', if (paint != 'f') c('stroke', 'width', 'dash'))
        out   <- c(out, list(whole_path(path, style[use], at)))
        path  <- character(); at <- numeric()
      }
    }
  }
  out
}

# A closed polygon from its first point in order, so that one drawn from another
# vertex, or the other way round, is the same mark; a segment from its left end.
whole_path <- function (path, style, at) {
  ops <- path[!path %in% c('S', 'f', 'B', 'h')]
  # (A rectangle from its lower left corner.)
  if (identical(ops, 're')) for (k in 1:2) if (at[[k + 2L]] < 0) { at[[k]] <- at[[k]] + at[[k + 2L]]; at[[k + 2L]] <- -at[[k + 2L]] }
  shut <- 'h' %in% path || 'f' %in% path
  if (all(ops %in% c('m', 'l')) && sum(ops == 'm') == 1L && (shut || length(ops) == 2L)) {
    xy <- matrix(at, 2L)
    n  <- ncol(xy)
    if (n > 2L && all(xy[, 1L] == xy[, n])) { xy <- xy[, -n, drop = FALSE]; n <- n - 1L; path <- path[-2L] }
    i  <- order(xy[1L, ], xy[2L, ])[[1L]]
    xy <- xy[, (i + seq_len(n) - 2L) %% n + 1L, drop = FALSE]
    if (n > 2L && (xy[2L, 2L] - xy[2L, 1L]) * (xy[1L, n] - xy[1L, 1L]) < (xy[2L, n] - xy[2L, 1L]) * (xy[1L, 2L] - xy[1L, 1L]))
      xy <- xy[, c(1L, n:2), drop = FALSE]
    at <- as.vector(xy)
  }
  list(what = paste(path, collapse = ' '), style = unname(style), at = at)
}

# The largest distance, in points, between the marks of two plots, mark by mark in
# the order drawn; NA, with why as an attribute, when they are not the same ones.
marks_differ <- function (a, b) {
  flat <- function (m) lapply(m, function (p) if (startsWith(p$what, 're ')) whole_path(strsplit(p$what, ' ', fixed = TRUE)[[1L]], p$style, p$at) else p)
  a <- flat(a); b <- flat(b)
  why <- function (...) structure(NA_real_, why = paste0(...))
  what <- function (m) vapply(m, `[[`, '', 'what')
  if (length(a) != length(b) || !identical(what(a), what(b))) {
    x <- setdiff(what(a), what(b)); y <- setdiff(what(b), what(a))
    return (why(length(a), ' and ', length(b), ' marks; only in the first: ', paste(utils::head(x, 5), collapse = ' | '),
                '; only in the second: ', paste(utils::head(y, 5), collapse = ' | ')))
  }
  bad <- which(!mapply(function (p, q) identical(p$style, q$style), a, b))
  if (length(bad)) return (why('another style: ', what(a)[[bad[[1L]]]], ' ', paste(a[[bad[[1L]]]]$style, collapse = ','), ' and ', paste(b[[bad[[1L]]]]$style, collapse = ',')))
  d <- mapply(function (p, q) if (length(p$at)) max(abs(p$at - q$at)) else 0, a, b)
  i <- which.max(d)
  structure(max(d, 0), at = if (length(d)) what(a)[[i]])
}
