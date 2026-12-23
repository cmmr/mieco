# Splits test files written for the old layout (tests/full/test-<name>.r,
# before 2026-12-21) into the build and validation tiers
# (plans/testing.md). Run from the package root, with mieco installed
# (an -O2 build) and tinytest:
#
#     Rscript data-raw/split_tests.r tests/full/test-<name>.r ...
#
# For each file it runs the tests once, timing each top-level expression
# and counting its checks, then writes tests/full/build/test-<name>.r and
# tests/full/validation/test-<name>.r (or only one of them) and deletes the
# original. A file with a line "# ---- validation ----" is split there:
# the tests above it go to build, those below to validation. Otherwise an
# expression goes to the validation tier when it takes more
# than 0.25 s, makes more than 40 checks, calls at_home(), or compares
# thread counts above 2 (but one such comparison per file, the cheapest,
# stays in build); else to build, unless it needs the result of a
# validation expression or of a setup expression that takes more than
# 0.5 s. Each file gets the setup expressions (fixtures, inputs, helper
# functions) that its expressions read, so some setup is in both. Paths to
# the shared files become relative to the tier's directory
# ('../expected/<name>.rds', source('../schema_probes.r')).
#
# Then run both tiers. The split follows the names each test reads, the R
# random-number stream, and the graphics device (a test that reads par()
# needs the drawing before it); state shared in other ways (options(),
# environment variables, a trace()) it can miss, and a test then fails in
# one of the files. Run again on the original (git checkout it) with
# --stream (every test that draws needs the one before it) or
# --whole=build / --whole=validation (no split). Then check coverage of
# cran + build (plans/testing.md) and move or add build-tier tests for any
# line that only the validation tier reaches. Read the two files: the
# split is mechanical.

CONTROL <- c("exit_file", "exit_if_not", "source", "sys.source", "library", "require", "requireNamespace", "set.seed",
             "options", "Sys.setenv", "Sys.setlocale", "pdf", "png", "dev.off", "RNGkind", "suppressPackageStartupMessages",
             "attach", "detach", "setwd", "Sys.unsetenv", "loadNamespace", "plain_alpha_metrics", "trace", "untrace",
             "Sys.setLanguage", "setClass", "setMethod", "setGeneric", "setValidity", "removeClass", "removeMethod", "rm",
             "registerS3method")
RNG <- c("set.seed", "rnorm", "runif", "rpois", "rbinom", "sample", "sample.int", "rexp", "rgamma", "rbeta", "rnbinom",
         "rmultinom", "rlnorm", "rt", "rchisq", "rcauchy", "rweibull", "rlogis", "rgeom", "rhyper", "rsignrank", "rwilcox", "RNGkind", "rdirichlet")

WRITERS <- c("saveRDS", "save", "writeLines", "write", "write.csv", "write.table", "sink", "file.create",
             "writeBin", "writeChar", "dump", "unlink", "file.remove", "file.copy", "file.rename", "dir.create",
             "system", "system2")
GRAPHICS <- c("plot", "barplot", "hist", "image", "layout", "par", "legend", "text", "lines", "points", "abline", "polygon",
              "rect", "segments", "mtext", "axis", "title", "box", "plot.new", "plot.window", "pdf", "png", "dev.off",
              "dev.cur", "dev.list", "dev.new", "dev.set", "recordPlot", "replayPlot", "persp", "contour", "matplot", "pairs",
              "curve", "arrows", "grid", "rug", "frame", "strheight", "strwidth", "grconvertX", "grconvertY", "symbols",
              "trace", "untrace", "split.screen", "screen", "close.screen", "clip", "locator", "xinch", "yinch")
defs_of <- function (e) {
  out <- character(0)
  walk <- function (x) {
    if (is.call(x)) {
      f <- x[[1L]]
      if (is.symbol(f)) {
        fn <- as.character(f)
        if (fn == "function") return()            # function bodies: local
        if (fn %in% c("<-", "=", "<<-", "assign")) {
          lhs <- x[[2L]]
          rhs <- if (length(x) >= 3L) x[[3L]] else NULL
          # (a value that may be a function: one made, fetched or named)
          if (is.symbol(rhs) || any(c("function", "Vectorize", "get", "get0", "match.fun", "Negate", "Reduce", "local", "cmpfun",
                                      "with", "eval", "::", ":::", "getFromNamespace", "[[", "$") %in% all.names(rhs))) {
            l2 <- lhs; while (is.call(l2)) l2 <- l2[[2L]]
            if (is.symbol(l2) || is.character(l2)) out <<- c(out, paste0("()", as.character(l2)))
          }
          if (fn == "assign" && is.character(lhs)) out <<- c(out, lhs)
          if (fn == "assign" && length(x) > 3L) for (a in as.list(x)[-(1:3)]) if (!missing(a)) out <<- c(out, all.vars(a))
          while (is.call(lhs)) lhs <- lhs[[2L]]     # x[1] <- , attr(x, 'a') <- , x$a <-
          if (is.symbol(lhs)) out <<- c(out, as.character(lhs))
          if (is.character(lhs)) out <<- c(out, lhs)
        }
        if (fn == "for") out <<- c(out, as.character(x[[2L]]))
        # Writing a file (or a connection) changes what later reads of it see.
        if (fn %in% WRITERS) for (a in as.list(x)[-1L]) if (!missing(a)) out <<- c(out, all.vars(a))
        # local(envir = e, ...), evalq(..., e), sys.source(..., envir = e): define in e
        if (fn %in% c("local", "evalq", "eval", "sys.source", "list2env")) {
          a <- as.list(x)[-1L]
          ev <- if (!is.null(names(a)) && "envir" %in% names(a)) a[["envir"]] else if (fn %in% c("evalq", "eval") && length(a) >= 2L) a[[2L]] else if (fn == "list2env" && length(a) >= 2L) a[[2L]] else NULL
          if (!is.null(ev)) out <<- c(out, all.vars(ev))
        }
        if (fn %in% c("local")) return()            # local(): its own scope (but may define via <<-)
      }
      for (a in as.list(x)[-1L]) if (!missing(a)) walk(a)
    }
  }
  walk(e)
  unique(out)
}
superassign <- function (e) {
  # names assigned with <<- anywhere (including in local() and functions)
  out <- character(0)
  walk <- function (x) if (is.call(x)) {
    if (identical(x[[1L]], as.name("<<-"))) { lhs <- x[[2L]]; while (is.call(lhs)) lhs <- lhs[[2L]]; if (is.symbol(lhs)) out <<- c(out, as.character(lhs)) }
    for (a in as.list(x)) if (!missing(a)) walk(a)
  }
  walk(e); unique(out)
}

analyze_file <- function (path) {
  lines <- readLines(path, warn = FALSE)
  p <- parse(text = lines, keep.source = TRUE)
  sr <- attr(p, "srcref")
  n <- length(p)
  fst <- vapply(sr, function (s) s[1], 1L); lst <- vapply(sr, function (s) s[3], 1L)
  prev_end <- c(0L, lst[-n])
  # leading block: lines after previous expression's last line (excluding a trailing comment on that same line)
  lead_from <- prev_end + 1L
  sect <- character(n); cur <- ""
  for (i in seq_len(n)) {
    if (fst[i] > lead_from[i]) {
      blk <- lines[lead_from[i]:(fst[i] - 1L)]
      h <- grep("====|^\\s*#\\s*-{5,}|^\\s*#\\s*={5,}", blk)
      if (length(h)) {
        # section header: from the first banner line's paragraph start to the last banner line
        hl <- max(h)
        # take the comment paragraph containing hl
        a <- hl; while (a > 1 && grepl("^\\s*#", blk[a - 1])) a <- a - 1
        cur <- paste(blk[a:hl], collapse = "\n")
        if (grepl("^\\s*#\\s*=+\\s*$", blk[hl]) && hl < length(blk)) {
          # a ===== banner: header continues to the closing banner
          b <- hl + 1; while (b <= length(blk) && grepl("^\\s*#", blk[b])) b <- b + 1
          cur <- paste(blk[a:(b - 1)], collapse = "\n")
        }
      }
    }
    sect[i] <- cur
  }
  calls <- lapply(p, function (e) all.names(e))
  uses <- lapply(p, free_vars)
  defs <- lapply(p, function (e) unique(c(defs_of(e), superassign(e))))
  rng  <- vapply(calls, function (cn) any(cn %in% RNG), NA)
  ctrl <- vapply(calls, function (cn) any(cn %in% CONTROL), NA)
  home <- vapply(calls, function (cn) "at_home" %in% cn, NA)
  gfx0 <- vapply(calls, function (cn) any(cn %in% c(GRAPHICS, "grDevices", "graphics", "dev.control") | startsWith(cn, "plot")), NA)
  expects <- lapply(calls, function (cn) unique(grep("^expect_", cn, value = TRUE)))
  isfor <- vapply(p, function (e) is.call(e) && identical(e[[1L]], as.name("for")), NA)
  data.frame(i = seq_len(n), fst = fst, lst = lst, lead = lead_from, sect = sect, rng = rng, ctrl = ctrl, home = home,
             isfor = isfor, gfx0 = gfx0, n_lines = lst - fst + 1L, stringsAsFactors = FALSE) -> d
  d$uses <- uses; d$defs <- defs; d$expects <- expects
  attr(d, "lines") <- lines
  d
}

# Free variables of an expression, in evaluation order: names read before
# the expression itself assigns them.
free_vars <- function (e) {
  assigned <- character(0); free <- character(0)
  rd <- function (nm) if (!nm %in% assigned) free <<- c(free, nm)
  walk <- function (x) {
    if (is.symbol(x)) { nm <- as.character(x); if (nzchar(nm)) rd(nm); return(invisible()) }
    if (!is.call(x)) return(invisible())
    f <- x[[1L]]
    fn <- if (is.symbol(f)) as.character(f) else ""
    args <- as.list(x)[-1L]
    if (fn == "bquote") {
      # only what .() unquotes is evaluated
      uq <- function (y) if (is.call(y)) { if (identical(y[[1L]], as.name("."))) walk(y[[2L]]) else for (z in as.list(y)) if (!missing(z)) uq(z) }
      for (a in args) if (!missing(a)) uq(a)
      return(invisible())
    }
    if (fn %in% c("quote", "expression")) return(invisible())
    if (fn %in% c("$", "@")) { walk(args[[1L]]); return(invisible()) }
    if (fn %in% c("<-", "=", "<<-") && length(args) == 2L) {
      walk(args[[2L]])
      lhs <- args[[1L]]
      if (is.call(lhs)) {
        # replacement: f(x, ...) <- v reads x and the other arguments
        base <- lhs; while (is.call(base)) { for (a in as.list(base)[-(1:2)]) if (!missing(a) && !is.character(a)) walk(a); base <- base[[2L]] }
        if (is.symbol(base)) { rd(as.character(base)); assigned <<- c(assigned, as.character(base)) }
      } else if (is.symbol(lhs) || is.character(lhs)) assigned <<- c(assigned, as.character(lhs))
      return(invisible())
    }
    if (fn == "for") { walk(args[[2L]]); assigned <<- c(assigned, as.character(args[[1L]])); walk(args[[3L]]); return(invisible()) }
    if (fn == "function") {
      fv <- free_vars(args[[2L]])
      # default values are evaluated in the function's frame too
      for (dv in as.list(args[[1L]])) if (!missing(dv) && !identical(dv, quote(expr = ))) fv <- c(fv, free_vars(dv))
      free <<- c(free, setdiff(fv, c(names(args[[1L]]), assigned)))
      return(invisible())
    }
    # A name called as a function finds only functions: it depends on the
    # last definition of a function of that name ("()name").
    if (is.symbol(f)) { if (nzchar(fn) && !fn %in% assigned) free <<- c(free, paste0("()", fn)) } else walk(f)
    for (a in args) if (!missing(a)) walk(a)
  }
  walk(e)
  unique(free)
}


# Units: top-level expressions, merged where they share a line.
units_of <- function (path) {
  d <- analyze_file(path); lines <- attr(d, "lines")
  g <- integer(nrow(d)); k <- 0L; last <- -1L
  for (i in seq_len(nrow(d))) { if (d$fst[i] > last) k <- k + 1L; g[i] <- k; last <- max(last, d$lst[i]) }
  u <- do.call(rbind, lapply(split(seq_len(nrow(d)), g), function (ix) data.frame(
    unit = g[ix[1]], first_i = min(ix), last_i = max(ix), fst = min(d$fst[ix]), lst = max(d$lst[ix]), lead = d$lead[ix[1]],
    sect = d$sect[ix[1]], rng = any(d$rng[ix]), ctrl = any(d$ctrl[ix]), home = any(d$home[ix]), isfor = any(d$isfor[ix]),
    gfx0 = any(d$gfx0[ix]),
    stringsAsFactors = FALSE)))
  u$uses <- lapply(split(seq_len(nrow(d)), g), function (ix) unique(unlist(d$uses[ix])))
  u$defs <- lapply(split(seq_len(nrow(d)), g), function (ix) unique(unlist(d$defs[ix])))
  u$expects <- lapply(split(seq_len(nrow(d)), g), function (ix) unique(unlist(d$expects[ix])))
  u$expr_ix <- split(seq_len(nrow(d)), g)
  rownames(u) <- NULL
  attr(u, "lines") <- lines
  u
}

# Units a set of units needs: for every name a unit reads, the latest
# definition before it and the latest before the selected unit it serves
# (a function defined earlier reads globals when it is called); the R
# random-number stream for units that draw random numbers, and the
# graphics device for units that draw or read it (u$gfx, when set);
# transitively; plus every check-free control unit before the last one.
CLEANUP <- c("dev.off", "graphics.off", "options", "Sys.setenv", "Sys.unsetenv", "detach", "unlink", "setwd", "par",
             "Sys.setlocale", "removeClass", "untrace", "close", "sink")
closure <- function (u, sel, checks, ctrl = TRUE) {
  if (is.null(attr(u, "defidx"))) {
    idx <- new.env(hash = TRUE)
    for (j in seq_len(nrow(u))) for (nm in u$defs[[j]]) idx[[nm]] <- c(idx[[nm]], j)
    attr(u, "defidx") <- idx
  }
  idx <- attr(u, "defidx")
  latest <- function (nm, before) { d <- idx[[nm]]; if (is.null(d)) return(integer(0)); d <- d[d < before]; if (length(d)) max(d) else integer(0) }
  stream <- function (flag, before) { if (is.null(flag)) return(integer(0)); d <- which(flag); d <- d[d < before]; if (length(d)) max(d) else integer(0) }
  need <- sel
  todo <- cbind(sel, sel)
  while (nrow(todo)) {
    i <- todo[1, 1]; r <- todo[1, 2]; todo <- todo[-1, , drop = FALSE]
    js <- integer(0)
    for (nm in u$uses[[i]]) js <- c(js, latest(nm, i), if (r != i) latest(nm, r))
    if (u$rng[i]) js <- c(js, stream(u$rng, i))
    if (!is.null(u$gfx) && u$gfx[i]) js <- c(js, stream(u$gfx, i))
    if (!is.null(u$gfxr) && u$gfxr[i]) js <- c(js, stream(u$gfxw, i))
    js <- setdiff(unique(js), need)
    if (length(js)) { need <- c(need, js); todo <- rbind(todo, cbind(js, r)) }
  }
  if (ctrl && length(need)) {
    # and, after the last, the check-free units that undo what came before
    # (dev.off(), options(old), ...), so that a file leaves no device open
    undo <- vapply(u$uses, function (x) any(sub("^[(][)]", "", x) %in% CLEANUP), NA) & lengths(u$defs) == 0L
    late <- setdiff(which(u$ctrl & checks == 0 & undo & seq_len(nrow(u)) > max(need)), need)
    ctl  <- which(u$ctrl & checks == 0 & seq_len(nrow(u)) <= max(need))
    if (length(setdiff(ctl, need))) need <- closure(u, union(need, ctl), checks)
    if (length(late)) {
      # (the names they read, but not the streams: they only undo)
      # (and only where that takes no tests and no time)
      u0 <- u; u0$rng[] <- FALSE; u0$gfx <- NULL; u0$gfxr <- NULL
      nm <- lapply(u$uses, function (x) sub("^[(][)]", "", x))
      opens  <- vapply(nm, function (x) any(x %in% c("pdf", "png", "jpeg", "svg", "dev.new", "cairo_pdf")), NA) & lengths(u$defs) == 0L
      closes <- vapply(nm, function (x) any(x %in% c("dev.off", "graphics.off")), NA)
      for (i in late) {
        # a device closed only if this file opened it and hasn't closed it
        if (closes[i]) {
          o <- which(opens & seq_len(nrow(u)) < i); o <- o[o %in% need]
          if (!length(o) || any(which(closes) %in% need & which(closes) > max(o) & which(closes) < i)) next
        }
        add <- setdiff(closure(u0, i, checks, ctrl = FALSE), need)
        if (all(checks[add] == 0) && (is.null(u$el) || sum(u$el[add]) < 0.05)) need <- union(need, add)
      }
    }
  }
  sort(unique(need))
}

write_tier <- function (u, keep, file, note = NULL) {
  lines <- attr(u, "lines")
  out <- character(0)
  hdr_end <- u$lead[1] - 1L
  # The file's own header: the comment lines before the first unit's leading block,
  # or the first unit's leading block when it's the header.
  if (u$fst[1] > 1) out <- lines[1:(u$fst[1] - 1L)]
  if (!is.null(note)) out <- c(note, out)
  cur <- ""
  for (i in keep) {
    from <- if (i == 1L) u$fst[1] else u$lead[i]
    blk <- if (from <= u$lst[i]) lines[from:u$lst[i]] else character(0)
    if (nzchar(u$sect[i]) && !identical(u$sect[i], cur)) {
      lead_txt <- if (u$lead[i] < u$fst[i]) paste(lines[(if (i == 1L) 1L else u$lead[i]):(u$fst[i] - 1L)], collapse = "\n") else ""
      if (!grepl(u$sect[i], lead_txt, fixed = TRUE)) out <- c(out, "", "", strsplit(u$sect[i], "\n")[[1]], "")
      cur <- u$sect[i]
    }
    out <- c(out, blk)
  }
  tail_from <- max(u$lst) + 1L
  if (tail_from <= length(lines)) out <- c(out, lines[tail_from:length(lines)])
  # no runs of more than three blank lines
  res <- character(0); nb <- 0L
  for (ln in out) {
    if (!nzchar(trimws(ln))) { nb <- nb + 1L; if (nb > 3L) next } else nb <- 0L
    res <- c(res, ln)
  }
  writeLines(res, file)
}

# Runs `path` as tests/tinytest.r would, and returns the time (s) and the
# number of checks of each top-level expression.
time_file <- function (path) {
  ns <- asNamespace('tinytest')
  f <- get('run_test_file', ns)
  b <- deparse(body(f))
  i <- grep('^        if \\(!o\\$exit\\) $', b)
  j <- grep('^        else break$', b)
  if (length(i) != 1L || length(j) != 1L) stop('This version of tinytest is not one this script knows.')
  b[i] <- '        .n0 <- length(o$gimme()); .t0 <- proc.time()[[3]]; if (!o$exit) '
  b[j] <- '        else break; TIMES[[length(TIMES) + 1L]] <<- c(i = i, el = proc.time()[[3]] - .t0, checks = length(o$gimme()) - .n0)'
  g <- f
  body(g) <- parse(text = paste(b, collapse = '\n'))[[1]]
  env <- new.env(parent = ns)
  env$TIMES <- list()
  environment(g) <- env
  res <- g(path, at_home = TRUE, verbose = 0, color = FALSE)
  if (any(!as.logical(res))) { print(res[!as.logical(res)]); stop(path, ': tests fail; fix them before splitting.') }
  as.data.frame(do.call(rbind, env$TIMES))
}

split_rule <- function (u) {
  tier <- ifelse(u$checks == 0, 'S', ifelse(u$checks > 40 | u$el > 0.25 | u$home | u$cpus3, 'V', 'B'))
  th <- which(tier == 'V' & u$cpus3 & !u$home & u$el <= 0.25 & u$checks <= 40 &
              vapply(u$expects, function (e) 'expect_identical' %in% e, NA))
  if (length(th)) tier[th[which.min(u$el[th])]] <- 'B'
  repeat {
    changed <- FALSE
    for (i in which(tier == 'B')) {
      cl <- closure(u, i, u$checks)
      if (any(tier[cl] == 'V') || any(tier[cl] == 'S' & u$el[cl] > 0.5)) { tier[i] <- 'V'; changed <- TRUE }
    }
    if (!changed) break
  }
  tier
}

fix_paths <- function (x) {
  x <- gsub("(['\"])expected/", "\\1../expected/", x)
  x <- gsub("file.path\\((['\"])expected\\1", "file.path('..', 'expected'", x)
  x <- gsub("source\\((['\"])(schema_[a-z_]+\\.r|regression\\.r)\\1", "source('../\\2'", x)
  x
}

# Graphics: a test that reads the device's state (par(), recordPlot(), ...)
# needs the drawing before it; with `stream`, every test that draws needs
# the one before it too. Helper functions that draw make their callers draw.
GFX_READERS <- c('par', 'recordPlot', 'dev.cur', 'dev.list', 'strheight', 'strwidth', 'grconvertX', 'grconvertY',
                 'xinch', 'yinch', 'dev.size')
add_graphics <- function (u, stream = FALSE) {
  lines <- attr(u, 'lines')
  isfun <- vapply(seq_len(nrow(u)), function (i) any(grepl('function', lines[u$fst[i]:u$lst[i]], fixed = TRUE)), NA)
  g <- u$gfx0
  repeat {
    G  <- unique(unlist(u$defs[g & isfun]))
    g2 <- g | vapply(u$uses, function (x) any(x %in% G), NA)
    if (identical(g2, g)) break
    g <- g2
  }
  u$gfxw <- g
  u$gfxr <- vapply(u$uses, function (x) any(sub('^[(][)]', '', x) %in% GFX_READERS), NA) & u$checks > 0
  if (stream) u$gfx <- g
  u
}

SEPARATOR <- '^\\s*#\\s*-{2,}\\s*validation\\s*-{2,}\\s*$'

split_file <- function (path, full = dirname(path), stream = FALSE, whole = NULL) {
  f  <- basename(path)
  tm <- local({ owd <- setwd(full); on.exit(setwd(owd)); time_file(f) })
  u  <- units_of(path)
  lines <- attr(u, 'lines')
  u$el     <- vapply(u$expr_ix, function (ix) sum(tm$el[tm$i %in% ix]), 1)
  u$checks <- vapply(u$expr_ix, function (ix) sum(tm$checks[tm$i %in% ix]), 1)
  txt <- vapply(seq_len(nrow(u)), function (i) paste(lines[u$fst[i]:u$lst[i]], collapse = '\n'), '')
  u$cpus3 <- grepl('cpus\\s*=\\s*([3-9]|1[0-9])\\b|for\\s*\\(\\s*cpus\\s+in|max_cpus|c\\(1L?,\\s*2L?,\\s*(3|4)', txt)
  u$rng <- u$rng | grepl('.Random.seed', txt, fixed = TRUE)
  u <- add_graphics(u, stream)
  # The author's split, when the file has one: tests above a line
  # "# ---- validation ----" are build, those below are validation.
  sep <- grep(SEPARATOR, lines)
  if (length(sep) > 1L) stop(f, ': more than one "# ---- validation ----" line.')
  if (length(sep)) {
    t <- ifelse(u$checks == 0, 'S', ifelse(u$fst < sep, 'B', 'V'))
    lines[sep] <- ''
    attr(u, 'lines') <- lines
  }
  else t <- split_rule(u)
  if (!is.null(whole)) t[t != 'S'] <- c(build = 'B', validation = 'V')[[whole]]
  outB <- file.path(full, 'build', f); outV <- file.path(full, 'validation', f)
  for (o in c(outB, outV)) if (file.exists(o)) stop(o, ' exists: merge by hand.')
  hasB <- any(t == 'B'); hasV <- any(t == 'V')
  if (!hasV) writeLines(fix_paths(lines), outB)
  else if (!hasB) writeLines(fix_paths(lines), outV)
  else {
    write_tier(u, closure(u, which(t == 'B'), u$checks), outB,
               c(sprintf("# (Build tier. The validation tier's tests/full/validation/%s has the rest.)", f), ''))
    write_tier(u, closure(u, which(t == 'V'), u$checks), outV,
               c(sprintf("# (Validation tier. The build tier's tests/full/build/%s has the rest.)", f), ''))
    for (o in c(outB, outV)) writeLines(fix_paths(readLines(o)), o)
  }
  unlink(path)
  cat(sprintf('%s: build %d checks (%.1f s), validation %d checks (%.1f s)\n', f,
              as.integer(sum(u$checks[t == 'B'])), sum(u$el[t != 'V']),
              as.integer(sum(u$checks[t == 'V'])), sum(u$el[t == 'V'])))
}

if (!interactive()) {
  args   <- commandArgs(TRUE)
  stream <- '--stream' %in% args
  whole  <- sub('^--whole=', '', grep('^--whole=', args, value = TRUE))
  whole  <- if (length(whole)) match.arg(whole, c('build', 'validation')) else NULL
  files  <- args[!startsWith(args, '--')]
  if (!length(files)) stop('Give the test files to split.')
  suppressMessages(library(tinytest))
  attach(loadNamespace('mieco'), name = 'all_mieco')
  rm(list = '.__NAMESPACE__.', envir = as.environment('all_mieco'))  # (see tests/tinytest.r)
  full <- normalizePath(dirname(files[1]))
  local({ owd <- setwd(full); on.exit(setwd(owd)); sys.source('helper.r', envir = globalenv()) })
  for (p in files) split_file(normalizePath(p), stream = stream, whole = whole)
}
