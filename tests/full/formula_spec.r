# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

# The test vectors of plans/formula_spec.md: formulas, small data frames, and
# what R (terms(), model.frame(), model.matrix()) and mieco's own layer
# (model_design() and the rest) make of them. Shared by
# data-raw/expected/formula_spec.r, which writes them to
# tests/full/expected/formula_spec.json, and
# tests/full/build/test-formula_spec.r, which fails when that file is stale.
# In base R, so that the test needs no JSON package. The file's layout is in
# plans/formula_spec.md, section 9.
#
# R's functions are only called here: nothing in this file, or in the
# specification, was written from their source.
#
# Both callers attach mieco's namespace first (see tests/tinytest.r). The
# formulas of mieco's own tests and examples are listed in
# tests/full/expected/formula_spec.txt.


#------------------------------------------------------------------------------
# JSON.
#------------------------------------------------------------------------------
fs_string <- function (x) {
  x <- enc2utf8(as.character(x))
  x <- gsub('\\', '\\\\', x, fixed = TRUE)
  x <- gsub('"', '\\"', x, fixed = TRUE)
  x <- gsub('\n', '\\n', x, fixed = TRUE)
  x <- gsub('\t', '\\t', x, fixed = TRUE)
  paste0('"', x, '"')
}

fs_number <- function (x) {
  out <- ifelse(is.nan(x), '"NaN"', ifelse(is.na(x), 'null', ifelse(x == Inf, '"Inf"', '"-Inf"')))
  ok  <- is.finite(x)
  for (d in 15:17) {
    now <- ok & !(suppressWarnings(as.numeric(out)) %in% x[ok] & suppressWarnings(as.numeric(out)) == x)
    now[is.na(now)] <- TRUE
    now <- now & ok
    out[now] <- formatC(x[now], digits = d, width = 1L, format = 'g')
  }
  out[ok & x == 0] <- '0'
  out
}

# Lists with names are objects; other lists, and every vector, arrays;
# fs_one() marks a single value.
fs_one  <- function (x) structure(list(x), class = 'fs_one')
fs_json <- function (x) {
  if (inherits(x, 'fs_one')) {
    v <- x[[1L]]
    if (is.null(v)) return ('null')
    return (substring(fs_json(v), 2L, nchar(fs_json(v)) - 1L))
  }
  if (is.list(x)) {
    if (!is.null(names(x))) {
      x <- x[!vapply(x, is.null, logical(1))]
      if (!length(x)) return ('{}')
      return (paste0('{', paste(fs_string(names(x)), vapply(x, fs_json, ''), sep = ':', collapse = ','), '}'))
    }
    return (paste0('[', paste(vapply(x, fs_json, ''), collapse = ','), ']'))
  }
  if (is.null(x)) return ('[]')
  v <- if (is.logical(x)) ifelse(is.na(x), 'null', ifelse(x, 'true', 'false'))
       else if (is.numeric(x)) fs_number(as.double(x))
       else ifelse(is.na(x), 'null', fs_string(x))
  paste0('[', paste(v, collapse = ','), ']')
}


#------------------------------------------------------------------------------
# The data frames. Numbers are eighths, so that their products are exact.
#------------------------------------------------------------------------------
fs_frames <- function (corpus_vars) {

  df <- function (...) data.frame(..., stringsAsFactors = FALSE, check.names = FALSE)

  n    <- 16L
  main <- df(
    a = factor(c('p','q','r','p','q','r','p','q','r','p','q','r','p','q','r','r'), levels = c('p', 'q', 'r')),
    b = factor(c('u','u','u','v','v','v','u','u','u','v','v','v','v','u','u','v'), levels = c('u', 'v')),
    c = factor(c('m','k','l','l','m','k','k','l','m','m','k','l','k','l','m','k'), levels = c('m', 'k', 'l')),
    s = rep(c('B', 'a', 'C', 'a'), 4),
    l = c(TRUE, FALSE, FALSE, TRUE, TRUE, FALSE, TRUE, FALSE, TRUE, FALSE, FALSE, TRUE, FALSE, TRUE, TRUE, FALSE),
    o = factor(rep(c('lo', 'mid', 'hi', 'top', 'mid'), length.out = n), levels = c('lo', 'mid', 'hi', 'top'), ordered = TRUE),
    x = c(1, 5, 2, -3, 8, 0, 4, 7, -2, 6, 3, 9, 10, -5, 11, 12) / 4,
    z = c(3, -1, 4, 1, -5, 9, 2, 6, -5, 3, 5, 8, 9, 7, -9, 3) / 8,
    i = c(4L, 2L, 7L, 1L, 0L, 3L, 9L, 5L, 6L, 8L, 2L, 1L, 4L, 3L, 7L, 5L),
    y = c(2, 7, 1, 8, 2, 8, 1, 8, 2, 8, 4, 5, 9, 0, 4, 5) / 2 )
  main[['Body Site']] <- rep(c('oral', 'gut', 'gut', 'skin (dry)'), each = 4)
  main[['Age (yr)']]  <- c(21, 34, 55, 41, 28, 63, 19, 47, 33, 52, 60, 25, 38, 44, 30, 57)
  main[['pH:water']]  <- c(7, 6.5, 6, 7.5, 8, 7, 6, 6.25, 7.25, 7, 5.5, 6, 6.75, 7, 8.5, 6)

  # What a `.` stands for.
  dot <- df(a = main$a, x = main$x, `Body Site` = main[['Body Site']], y = main$y)

  # Kinds of columns, and levels.
  kinds <- df(
    one     = factor(rep('w', n)),
    one_chr = rep('w', n),
    all_t   = rep(TRUE, n),
    all_f   = rep(FALSE, n),
    empty   = factor(as.character(main$a), levels = c('n', 'p', 'q', 'r', 't')),
    half    = factor(rep('w', n), levels = c('w', 'v')),
    digits  = rep(c('10', '9', '-1', '9'), 4),
    case    = rep(c('b', 'B', 'a', 'A', '_', ' ', '1', '~'), 2),
    odd     = factor(rep(c('', 'a:b', '`q`', 'TRUE', '(Intercept)', 'x y', 'a\\b', '1'), 2),
                     levels = c('x y', '', 'a:b', '`q`', 'TRUE', '(Intercept)', 'a\\b', '1')),
    na_lev  = addNA(factor(rep(c('u', NA, 'v', 'u'), 4))),
    o2      = factor(as.character(main$b), levels = c('v', 'u'), ordered = TRUE),
    o6      = factor(rep(letters[1:6], length.out = n), ordered = TRUE),
    x       = main$x,
    a       = main$a )

  missing <- main[1:12, c('a', 'b', 's', 'l', 'o', 'x', 'z')]
  missing$x[2]  <- NA
  missing$z[3]  <- NaN
  missing$s[4]  <- NA
  missing$a[5]  <- NA
  missing$l[6]  <- NA
  missing$o[7]  <- NA
  missing$z[8]  <- Inf
  missing$s[9]  <- 'only'
  missing$x[9]  <- NA
  rownames(missing) <- NULL

  unicode <- df(
    rep(c('\u00e9', 'z', '\u540d', '\U0001f9a0'), 4),
    main$x, main$z, main$z * 2 )
  names(unicode) <- c('\u00e9tat', '\u540d\u524d', 'x\u00b2', 'a\u00a0b')

  # A column for every variable of mieco's own formulas: text of two or three
  # groups for those that name groups, else numbers.
  groups <- c(
    'a', 'a3', 'abx_use', 'arm', 'b', 'batch', 'block', 'body', 'site', 'Body Site', 'c', 'community', 'cond',
    'cond2', 'diagnosis', 'diet', 'diet2', 'dx', 'f', 'fac', 'flag', 'g', 'g2', 'g3', 'gb', 'GI_6wks', 'group',
    'group1', 'groups', 'grp', 'grp2', 'Gut Region', 'h', 'id', 'idf', 'kind', 'Management', 'mouse', 'my site',
    'pair', 'Region', 's', 'Salinity', 'sex', 'Sex', 'Shrub', 'smoker', 'smoking', 'soil', 'Species', 'status',
    'subj', 'subject', 'Subject', 'Substrate', 'Topo', 'treatment', 'Treatment', 'Treatment Group', 'trt', 'trt4',
    'type', 'Use', 'visit', 'water', 'ZooID', 'ZooNo' )
  corpus <- list()
  k <- 0L
  for (v in corpus_vars) {
    k <- k + 1L
    corpus[[v]] <- if (v %in% groups) c('n', 'y', 'w')[(seq_len(n) + k + seq_len(n) %/% (k %% 4L + 2L)) %% (2L + k %% 2L) + 1L]
                   else ((seq_len(n) * (2L * k + 1L + ((2L * k + 1L) %% 17L == 0L)) + k) %% 17L - 4L) / 4
  }
  corpus <- structure(corpus, class = 'data.frame', row.names = seq_len(n))

  list(main = main, dot = dot, kinds = kinds, missing = missing, unicode = unicode, corpus = corpus)
}

fs_frame_json <- function (d) {
  cols <- lapply(names(d), function (nm) {
    v <- d[[nm]]
    c(list(name = fs_one(nm)),
      if (is.factor(v)) list(type = fs_one(if (is.ordered(v)) 'ordered' else 'factor'), levels = levels(v), codes = as.integer(v))
      else list(type = fs_one(if (is.character(v)) 'character' else if (is.logical(v)) 'logical'
                              else if (is.integer(v)) 'integer' else 'double'), values = v))
  })
  list(n = fs_one(nrow(d)), columns = cols)
}


#------------------------------------------------------------------------------
# What R makes of a formula.
#------------------------------------------------------------------------------
fs_text <- function (e) paste(deparse(e, width.cutoff = 500L), collapse = ' ')

fs_terms <- function (tt) {
  a <- attributes(tt)
  list(
    variables = vapply(as.list(a$variables)[-1L], fs_text, ''),
    labels    = as.character(a$term.labels),
    order     = as.integer(a$order),
    intercept = fs_one(a$intercept),
    response  = fs_one(a$response),
    offset    = if (length(a$offset)) as.integer(a$offset),
    condition = if (length(a$specials$Condition)) as.integer(a$specials$Condition),
    rows      = if (length(a$factors)) rownames(a$factors) else character(0),
    factors   = if (length(a$factors)) lapply(seq_len(ncol(a$factors)), function (j) unname(a$factors[, j])) else list() )
}

fs_matrix <- function (X) lapply(seq_len(ncol(X)), function (j) as.double(X[, j]))

# The last warning of `expr`, muffled, as attribute of nothing: a list of its
# value and the warning's message.
fs_try <- function (expr) {
  w <- NULL
  v <- tryCatch(
    withCallingHandlers(expr, warning = function (e) { w <<- conditionMessage(e); invokeRestart('muffleWarning') }),
    error = function (e) e )
  list(value = v, warning = w, error = if (inherits(v, 'error')) conditionMessage(v))
}

fs_design <- function (tt, data, na = 'omit', contrasts = NULL, xlev = NULL) {
  old <- options(contrasts = if (is.null(contrasts)) c('contr.treatment', 'contr.poly') else contrasts)
  on.exit(options(old))
  rownames(data) <- NULL
  mf  <- stats::model.frame(tt, data, na.action = switch(na, omit = stats::na.omit, pass = stats::na.pass, fail = stats::na.fail), xlev = xlev)
  X   <- stats::model.matrix(tt, mf)
  ctr <- attr(X, 'contrasts')
  list(
    columns   = as.character(colnames(X)),
    assign    = as.integer(attr(X, 'assign')),
    contrasts = if (length(ctr)) lapply(ctr, fs_one),
    rows      = as.integer(rownames(mf)),
    x         = fs_matrix(X) )
}

# Where a formula's functions are found: R's own, ns() and bs() included,
# whatever is attached.
FS_ENV <- new.env(parent = asNamespace('stats'))
FS_ENV$ns <- splines::ns
FS_ENV$bs <- splines::bs

# One case: the terms of `formula` (text) and, with `frame`, its design.
fs_case <- function (id, formula, frames, frame = NULL, design = !is.null(frame), na = 'omit', contrasts = NULL,
                     keep_order = FALSE, outside = NULL, functions = FALSE, note = NULL) {

  out <- list(
    id = fs_one(id), formula = fs_one(formula),
    frame      = if (!is.null(frame)) fs_one(frame),
    na         = if (na != 'omit') fs_one(na),
    contrasts  = contrasts,
    keep_order = if (keep_order) fs_one(TRUE),
    outside    = if (!is.null(outside)) fs_one(outside),
    functions  = if (functions) fs_one(TRUE),
    note       = if (!is.null(note)) fs_one(note) )

  e <- tryCatch(str2lang(formula), error = function (e) NULL)
  if (is.null(e) || !is.call(e) || !identical(e[[1L]], as.name('~')))
    return (c(out, list(error = list(stage = fs_one('parse')))))
  f <- eval(e, globalenv())
  environment(f) <- FS_ENV

  data <- if (!is.null(frame)) frames[[frame]]
  tt   <- fs_try(stats::terms(f, data = data, specials = 'Condition', keep.order = keep_order))
  if (!is.null(tt$error)) return (c(out, list(error = list(stage = fs_one('terms'), r = fs_one(tt$error)))))
  out$terms <- fs_terms(tt$value)

  if (design) {
    mm <- fs_try(fs_design(tt$value, data, na, contrasts))
    if (!is.null(mm$error)) return (c(out, list(error = list(stage = fs_one('design'), r = fs_one(mm$error)))))
    out$design <- mm$value
    if (!is.null(mm$warning)) out$warning <- fs_one(mm$warning)
  }
  out
}


#------------------------------------------------------------------------------
# Random formulas: `k` of them over the variables `vars`, always the same.
#------------------------------------------------------------------------------
fs_random <- function (k, vars, depth, seed) {
  state <- seed
  draw  <- function (m) {   # 1 .. m
    state <<- (state * 16807) %% 2147483647
    as.integer((state %/% 7) %% m) + 1L
  }
  ops  <- c('+', '+', '+', '+', ':', ':', '*', '*', '/', '%in%', '-', '^')
  leaf <- function () {
    r <- draw(14L)
    if (r == 1L) '1' else if (r == 2L) '0' else vars[[draw(length(vars))]]
  }
  expr <- function (d) {
    if (d == 0L || draw(5L) == 1L) return (leaf())
    op <- ops[[draw(length(ops))]]
    a  <- expr(d - 1L)
    if (op == '^') return (paste0('(', a, ')^', 1L + draw(2L)))
    b  <- expr(d - 1L)
    wrap <- function (e) if (draw(2L) == 1L && grepl(' ', e, fixed = TRUE)) paste0('(', e, ')') else e
    paste(wrap(a), op, wrap(b))
  }
  out <- character(0)
  while (length(out) < k) {
    e <- expr(depth)
    if (grepl(' ', e, fixed = TRUE)) out <- unique(c(out, paste('~', e)))
  }
  out
}


#------------------------------------------------------------------------------
# The cases, by group. FS_SETS are formulas without data; the rest, with.
#------------------------------------------------------------------------------
FS_TERMS <- list(

  basic = c(
    '~ a', '~a', '~ a + b', '~ b + a', 'y ~ a + b', '~ a + a', '~ a + b + a', '~ (a)', '~ ((a + b)) + c', '~ + a', '~ ~a',
    '~ 1', '~ 0', '~ -1', '~ NULL', '~ a + NULL', '~\n  a +\n  b  # with a comment', '~a+b*c', '~ a.b + .c + ..d + e_1' ),

  interaction = c(
    '~ a:b', '~ b:a', '~ a:b + b:a', '~ a:b + a', '~ a + b + b:a', '~ b:a + a + b', '~ a:a', '~ a*a', '~ a:a:b', '~ a:b:c',
    '~ c:a:b', '~ a*b', '~ b*a', '~ a*b*c', '~ (a + b):c', '~ c:(a + b)', '~ (a + b):(c + d)', '~ (a + b)*(c + d)',
    '~ (a + b:c)*(b + d)', '~ a:b*c', '~ a*b:c', '~ a:(b*c)', '~ d + c:a + b + a:b + d:a' ),

  nesting = c(
    '~ a/b', '~ a/b/c', '~ a/(b/c)', '~ (a + b)/c', '~ (a*b)/c', '~ a/(b + c)', '~ a/(b*c)', '~ a:b/c', '~ a*b/c', '~ a/b*c',
    '~ a/b:c', '~ (a + b)/(c + d)', '~ (a:b + c)/d', '~ a/a', '~ a/b/a', '~ a %in% b', '~ b %in% a', '~ a + b %in% a',
    '~ (a + b) %in% c', '~ a %in% (b + c)', '~ (a + b) %in% (c + d)', '~ a*b %in% c', '~ a %in% b %in% c', '~ a %in% (b*c)',
    '~ a:b %in% c', '~ a %in% b:c', '~ a %in% a' ),

  power = c(
    '~ (a + b)^2', '~ (a + b + c)^2', '~ (a + b + c)^3', '~ (a + b + c)^9', '~ (a + b + c + d)^3', '~ (a + b*c)^2',
    '~ (a:b + c + d)^2', '~ (a:b + c + d)^3', '~ (c + a:d + b)^3', '~ a^2', '~ (a:b)^2', '~ a^2:b', '~ a:b^2', '~ (a + b)^2:c',
    '~ (a + b) ** 2', '~ (a + b + c)^2.5', '~ (a + b + c)^2.999', '~ (a + b)^2L', '~ (a + b)^0x2', '~ (a + b)^2e0',
    '~ ((a + b)^2 + c)^2', '~ (a + 1)^2', '~ (a + b - 1)^2', '~ (a - a)^2', '~ 1^2', '~ (a + b)^3 - (a + b)^2' ),

  minus = c(
    '~ a - a', '~ a - b', '~ a*b - a:b', '~ a*b - b:a', '~ a*b - a', '~ a*b - b', '~ a*b - a - b', '~ (a + b + c)^2 - a:b',
    '~ a*b*c - a:b:c', '~ a + b - (a + b)', '~ a + b - a + a', '~ a + b - a + c + a', '~ -a', '~ -a + b', '~ a + -b',
    '~ a - -b', '~ a + -a', '~ a - (b - a)', '~ a - (b + a - b)', '~ a + b - (a - b)', '~ a*b - (a*b - a)', '~ -(a + b) + a',
    '~ b + a:c - c:a', '~ a*b - a %in% b', '~ (a - a)*b', '~ b*(a - a)', '~ (a - a):b', '~ b:(a - a)', '~ b/(a - a)',
    '~ (a - a)/b', '~ b %in% (a - a)', '~ (a - a) %in% b', '~ a:-b', '~ a*-b', '~ (a + b + c + d)^3 - (a + b)^2 - c:d' ),

  intercept = c(
    '~ a - 1', '~ -1 + a', '~ 0 + a', '~ a + 0', '~ a - 0', '~ a - 1 - 0', '~ 1 - 1', '~ a + 1 - 1', '~ a - 1 + 1', '~ 0 + a + 1',
    '~ 0 + 1', '~ 1 + 0', '~ -(-1)', '~ a + (-1)', '~ a + (-1 + 1)', '~ a + (b - 1)', '~ a - (b - 1)', '~ 0 + (a + 1)',
    '~ 1 - (1 - 1)', '~ a - (1 - 1)', '~ 0 - (0 + 1)', '~ 0 - (1 + 0)', '~ a - (0 - 1)', '~ a - (a - 1)', '~ -(1 + a)',
    '~ (a + 0)^2', '~ (a - 1)^2', '~ (a - 1):b', '~ a:(b - 1)', '~ a:(1 + b)', '~ (1 + a):b', '~ a/(1 + b)', '~ a/(1 + b) - 1',
    '~ a/(b - 1)', '~ (1 + a)/b', '~ (1 + a)*(1 + b)', '~ a:1', '~ 1:a', '~ a:0', '~ 0:a', '~ a*1', '~ a*0', '~ 1*a', '~ a/1',
    '~ 1/a', '~ a %in% 1', '~ 1 %in% a', '~ a %in% (1 + b)', '~ 0 + 1*a', '~ 0 + a:1', '~ 1L + a', '~ 0L + a', '~ 1.0 + a',
    '~ 1e0 + a', '~ 0x0 + a', '~ 0.0 + a', '~ (0) + a', '~ (1) + a', '~ TRUE + a', '~ FALSE + a', '~ a - FALSE', '~ a - TRUE',
    '~ a - NULL', '~ a*NULL', '~ NULL*a', '~ a:NULL', '~ a:b - 1', '~ T + a' ),

  response = c(
    'y ~ a', 'log(y) ~ a', 'cbind(y, z) ~ a', 'y + z ~ a', '`Body Site` ~ a', '(y) ~ a', 'y ~ y + a', 'y ~ a + y:a', 'y ~ y*a',
    'y ~ a + y - y', 'y ~ 1', 'y ~ 0' ),

  offset = c(
    '~ offset(z)', '~ a + offset(z)', '~ offset(z) + a', '~ a - offset(z)', '~ a + offset(z) + b + offset(x)', '~ a*offset(z)',
    '~ a:offset(z)', '~ a/offset(z)', '~ a %in% offset(z)', '~ (a + b + offset(z))^2', '~ 0 + offset(z)', 'y ~ offset(z) + a',
    '~ offset', '~ a + offset(z):b', '~ offset(z) + z' ),

  special = c(
    '~ a + Condition(b)', '~ Condition(b) + a', '~ Condition(b)', '~ Condition( a+b )', '~ Condition(a, b)', '~ Condition(a:b) + c',
    '~ a + Condition(b) + Condition(c)', '~ a - Condition(b)', '~ a:Condition(b)', '~ a*Condition(b)', '~ Condition(`Body Site`) + a',
    '~ a + Condition(b) + Condition(b)', '~ (1 | g)', '~ a + (1 | g)', '~ a + (1 || g)', '~ a + (x | g)', '~ a + (0 + x || g)',
    '~ a + 1 | g', '~ a + (1 | g:b)', '~ I(x^2)', '~ I( x+z )', '~ I(x^2):a', '~ x + I(x^2) + I(x^2)', '~ I(x) + x' ),

  labels = c(
    '~ `Body Site`', '~ `Body Site`:a', '~ a*`Age (yr)`', '~ `a`', '~ `a.b`', '~ `pH:water` + pH:water', '~ `1`', '~ `TRUE` + `if`',
    '~ `(Intercept)`', '~ `a\\`b`', '~ `a\\\\b`', '~ `a\\tb`', '~ `_a` + `.2way` + ._a + `2nd`', '~ `a+b` + a + b', "~ `it's`" ),

  # How R writes the arithmetic inside I().
  arithmetic = paste0('~ I(', c(
    'x+z', 'x-z', 'x*z', 'x/z', 'x^2', 'x**2', 'x%%2', 'x%/%2', '-x', '+x', '-x^2', '(-x)^2', '2*-x', 'x- -1', '(x+z)/2', '((x))',
    'x+z+i', 'x+(z+i)', 'x*(z+i)', 'x/z/i', 'x^(1/2)', 'x^-1', '`Age (yr)`/10', 'x*100000', 'x*1e5', 'x*123456', 'x*0.1', 'x*.5',
    'x*5.', 'x*1e-5', 'x*0.0001', 'x*0.00012', 'x*1e15', 'x*123456789012', 'x*0.1234567890123456789', 'x*1L', 'x*0x10', 'x*1000000',
    'x*1234567.5', 'x*3e5', 'x*250000', 'x*1/3', 'x*1e300', 'x*0.1e-6' ), ')') )

FS_KEEP_ORDER <- c('~ a:b + a', '~ a*b + c', '~ (a + b + c)^2', '~ a:b:c + a:b + a', '~ (a + b + c)^3', '~ a + b:c + b + a:b:c')

# Errors, and what is outside mieco's grammar.
FS_ERRORS <- c(
  '~ a +', '~', 'a', 'a + b', '~ a b', '~ (a', '~ a)', '~ a, b', '~ `a b', '~ 2a', '~ a@', '~ a */ b', '~ a %in b', '~ ()',
  '~ a\n+ b', '~ a; b', '', "~ 'a", '~ ``', '~ Body Site',
  '~ 2', '~ a + 2', '~ a - 2', '~ a:2', '~ a + .5', '~ NA', "~ 'a'", '~ a + "b"', '~ (a + b)^1', '~ (a + b)^0', '~ (a + b)^1.5',
  '~ (a + b)^-1', '~ (a + b)^c', '~ (a + b)^(2)', '~ (a + b)^(1 + 1)', '~ (a + b)^TRUE', "~ (a + b)^'2'", '~ a^2^2', '~ a^b',
  "'y' ~ a" )

FS_CALLS <- c(
  '~ s(x)', '~ sin(x)', '~ rank(x) + a', '~ round( x )', '~ interaction(a, b)', '~ ordered(a)', '~ as.numeric(x)', '~ x > 2', '~ !l',
  '~ a & b', '~ x %% 2', '~ x %% 2 + a', '~ x %*% z', '~ d$x', '~ x[1]', '~ {x}', '~ stats::offset(z)', '~ C(a, sum)', '~ relevel(a, "q") + b',
  '~ I(sin(x))', '~ log(rank(x))', '~ I(x > 2)', '~ I(a == "p")', '~ -x > 2', '~ Age (yr)', '~ mgcv::s(x)', '~ stats::log(x)', '~ base::poly(x, 2)',
  '~ I(poly(x, 2))', '~ scale(ns(x, 3))', '~ log(factor(a))', '~ factor(factor(a))', '~ scale(x)[, 1]' )

# Functions that the core has (section 5.5), of data without values that
# they are not defined for.
FS_FUNCTIONS <- list('main', c(
  # One number per row.
  '~ log(i + 1)', '~ log( `Age (yr)` )+a', '~ log(`Age (yr)`):a', '~ log(`Age (yr)`, 2)', '~ log(`Age (yr)`, base = 10)', '~ log(base=2, `Age (yr)`)',
  '~ log(`Age (yr)`, 3)', '~ log(`Age (yr)`, exp(1))', '~ log2(`pH:water`)', '~ log10(`pH:water`) - 1', '~ log1p(i)', '~ exp(x)', '~ sqrt(i)*b',
  '~ abs(x)', '~ base::log(`Age (yr)`)', '~ log((i + 1)^2/3)', '~ I(log(`Age (yr)`)^2)', '~ log(I(`Age (yr)`))', '~ sqrt(abs(x)) + I(exp(-x))',
  '~ (log(i + 1) + a)^2', '~ a - log(i + 1)', '~ a/log(i + 1)', '~ log(l + 1)',
  # scale()
  '~ scale(x)', '~ scale(x):a', '~ scale(x, scale = FALSE)', '~ scale(x, FALSE)', '~ scale(x, 2, 3)', '~ scale(x, center=-1) + a', '~ I(scale(x)^2)',
  '~ scale(log(`Age (yr)`))',
  # poly()
  '~ poly(x, 1)', '~ poly(x, 2)', '~ poly(x,degree=2)', '~ poly(x, 3L)', '~ poly(x, 2):a', '~ poly(x, 2)*b - 1', '~ poly(i, 5)', '~ poly(x, 2, raw = TRUE)',
  '~ poly(x, 1, raw = TRUE)', '~ poly(sqrt(`Age (yr)`), 2)', '~ stats::poly(x, 2)',
  # ns(), bs()
  '~ ns(x, 3)', '~ ns(x)', '~ ns(x, 1)', '~ splines::ns(x, 3)*a', '~ ns(x, df = 2)', '~ ns(x, knots = c(0, 1.5))', '~ ns(x, knots = 1)', '~ ns(x, 3, intercept = TRUE) - 1',
  '~ ns(x, 3, Boundary.knots = c(-1, 2))', '~ b*ns(`Age (yr)`, 4)', '~ ns(log(`Age (yr)`), 2)', '~ bs(x)', '~ bs(x, 5)', '~ bs(x, degree = 1)',
  '~ bs(x, knots = c(0, 1), degree = 2)', '~ bs(x, 5, intercept = TRUE) - 1', '~ splines::bs(x, df = 4):b',
  # cbind()
  '~ cbind(x, z)', '~ a + cbind(x):b', '~ cbind(z, `Age (yr)`, l):a',
  # factor()
  '~ factor(a)', '~ factor(i)', '~ factor(x) - 1', '~ as.factor(i):x', '~ factor(s)*b', '~ factor(l)', '~ factor(o)', '~ base::factor(`Body Site`)', '~ factor(2*i - 1)' ))

# Their arguments wrong, or data that they are not for: errors of the core's
# own words, whatever R makes of them.
FS_FUNCTION_ERRORS <- c(
  '~ log()', '~ log(x, 0)', '~ log(x, z)', '~ log(x, 2, 3)', '~ log(x, bas = 2)', '~ log(a)', '~ exp(x, 2)', '~ scale(x, z)', '~ poly(x, 0)', '~ poly(x, 1.5)', '~ poly(x, 21)',
  '~ poly(x, z)', '~ poly(x, 2, 3)', '~ poly(b, 2)', '~ poly(I(x*0), 1)', '~ poly(l + 0, 2)', '~ ns(x, 0)', '~ ns(x, k)', '~ ns(x, 3, knots = 1)', '~ ns(x, knots = z)',
  '~ ns(x, knots = 100)', '~ ns(l, 4)', '~ bs(x, 2)', '~ bs(x, degree = 0)', '~ factor(x, 1)', '~ factor()', '~ log(2)', '~ cbind(x, z + 1)', '~ cbind(x, a)' )


# Formulas with a design, each with its frame.
FS_DESIGNS <- list(

  full_or_contrasts = list('main', c(
    '~ a', '~ a - 1', '~ a + b', '~ a + b - 1', '~ b + a - 1', '~ x + a - 1', '~ x + a + b - 1', '~ a*b', '~ a*b - 1', '~ a:b', '~ a:b - 1',
    '~ a + a:b', '~ a + a:b - 1', '~ b + a:b', '~ b + a:b - 1', '~ a/b', '~ a/b - 1', '~ a:x', '~ x:a', '~ x:a - 1', '~ x*a', '~ x*a - 1',
    '~ a*x - 1', '~ x + x:a', '~ x + x:a - 1', '~ x:a + b', '~ x:a + b - 1', '~ a + x:a', '~ a + x:a - 1', '~ a:b + c', '~ a:b + c - 1',
    '~ a:b + x - 1', '~ x:z', '~ x:z - 1', '~ x:z:a', '~ x*z*a', '~ x*z*a - 1', '~ a:b:c', '~ a + b:c', '~ a + b:c - 1', '~ a*b*c',
    '~ a*b*c - 1', '~ (a + b + c)^2 - 1', '~ a:b + b:c', '~ a:b + b:c - 1', '~ a:b + a:c + b:c', '~ a + a:b + a:c', '~ a + a:b + a:c + a:b:c',
    '~ a:b + a:b:c', '~ a:b + a:x', '~ a:x + b:x', '~ a:x + x:z', '~ x:z + x:a', '~ x:z + x:a - 1', '~ x:z + x:z:a - 1', '~ x + x:a + x:b',
    '~ x + x:a + x:b - 1', '~ x + z + x:a + z:b - 1', '~ x + z + x:z + x:z:a - 1', '~ x + x:a:b - 1', '~ x + x:a + z:a - 1',
    '~ x:z + z:a + a:b - 1', '~ x + x:l + a:b - 1', '~ x + z + z:a + x:b + a:b - 1', '~ x*z + a:x:z - 1', '~ a:x + a:z', '~ a:b + a:x + x:b',
    '~ a:b + x + a:x:b', '~ a*b - a', '~ a*b - b', '~ a*b - a - 1', '~ a*b*c - a:b', '~ a*b*c - a', '~ a*b*c - a:b:c - b', '~ (a + b)/c - 1',
    '~ (a + x)^2 - x', '~ a*x*b - a:x', '~ 0 + x:a:b + c:x', '~ 0 + x:a + x:b + x:a:b' )),

  columns = list('main', c(
    '~ s', '~ s - 1', '~ l', '~ l - 1', '~ a + l - 1', '~ l:a', '~ l:x', '~ l*x', '~ l*s', '~ i', '~ i:a', '~ o', '~ o - 1', '~ o + a - 1',
    '~ o:x', '~ x + o:x', '~ o:a', '~ o*a', '~ s:a:l', '~ 1', '~ 0', '~ a - a', '~ 0 + a - a', '~ x - 1', '~ x + a - a', '~ `Body Site`',
    '~ `Body Site` - 1', '~ `Body Site`*x', '~ a:`Body Site`', '~ `Age (yr)`', '~ `Age (yr)`:a', '~ `Body Site`*`Age (yr)` + `pH:water`',
    '~ offset(z)', '~ a + offset(z)', 'y ~ a + x', 'y ~ a*b', 'y ~ 0 + a', '~ I(x^2)', '~ x + I(x^2) + a', '~ I(x*z):a', '~ I(x - z)',
    '~ I((x + z)/2)', '~ I(-x)', '~ I(x*l)', '~ I(i*2)', '~ I(i %% 3)', '~ I(i %/% 3)', '~ I(x^3)', '~ I(1/`Age (yr)`)' )),

  dot = list('dot', c(
    '~ .', '~ . - a', '~ . - 1', '~ a + .', '~ . + a', '~ .*a', '~ .:a', '~ a:.', '~ .^2', '~ (.)^2', '~ . - `Body Site`', '~ . - (a + x)', '~ . - .',
    '~ . + .', '~ `Body Site`:a + .', 'y ~ .', 'y ~ . - x', 'y ~ .^2', '`Body Site` ~ .', '~ I(x^2) + .', '~ . + I(x^2)' )),

  kinds = list('kinds', c(
    '~ one', '~ one - 1', '~ x + one', '~ x:one', '~ x + one - one', '~ one_chr', '~ all_t', '~ all_t - 1', '~ all_f', '~ all_f:x', '~ empty',
    '~ empty - 1', '~ empty:x', '~ empty*a', '~ half', '~ half - 1', '~ digits', '~ case', '~ odd', '~ odd - 1', '~ odd:x', '~ na_lev', '~ na_lev - 1',
    '~ o2', '~ o6', '~ o6 - 1', '~ o2*o6' )),

  aliased = list('main', c(
    '~ a + a:b + b', '~ a + `Body Site` + a:`Body Site`', '~ a*b*c*l', '~ x + I(2*x)', '~ l + I(l*1)', '~ a:b + a + c:b:a' )) )

FS_MISSING <- c('~ x', '~ z', '~ s', '~ a', '~ l', '~ o', '~ b', '~ x + s + a', '~ a:x', '~ b + x - x', '~ s*x', '~ 1', '~ a + l')

FS_CODINGS <- c('~ a', '~ a - 1', '~ a*b', '~ a:x', '~ a:b', '~ l', '~ s', '~ b:c + a')


#------------------------------------------------------------------------------
# mieco's own layer.
#------------------------------------------------------------------------------
fs_mieco_error <- function (e) list(
  message = fs_one(conditionMessage(e)),
  class   = fs_one(class(e)[[1L]]),
  arg     = if (!is.null(e$arg)) fs_one(e$arg),
  columns = if (length(e$columns)) as.character(e$columns),
  own     = fs_one(inherits(e, 'mieco_error')) )

# Runs `expr`; its value goes through `show` to become the case's `result`.
fs_mieco <- function (id, fn, args, expr, show, frame = NULL) {
  r <- fs_try(expr)
  c(list(id = fs_one(id), fn = fs_one(fn), frame = if (!is.null(frame)) fs_one(frame)), args,
    if (is.null(r$error)) list(result = show(r$value)) else list(error = fs_mieco_error(r$value)),
    if (!is.null(r$warning)) list(warning = fs_one(r$warning)))
}

fs_show_model_design <- function (d) list(
  term_labels = as.character(d$term_labels),
  columns     = as.character(colnames(d$x)),
  assign      = as.integer(d$assign),
  x           = fs_matrix(d$x),
  z_columns   = if (!is.null(d$z)) as.character(colnames(d$z)),
  z           = if (!is.null(d$z)) fs_matrix(d$z),
  strata      = if (!is.null(d$strata)) as.integer(d$strata) )

fs_show_da_design <- function (d) list(
  term_labels = as.character(attr(d$X, 'term.labels')),
  columns     = as.character(colnames(d$X)),
  assign      = as.integer(attr(d$X, 'assign')),
  x           = fs_matrix(d$X),
  xlevels     = attr(d$X, 'xlevels'),
  intercept   = fs_one(d$intercept),
  factors     = unname(d$factors),
  term        = if (!is.null(d$groups)) fs_one(d$groups) )

fs_show_random <- function (r) list(
  # As given, when there is no random term to take out of it.
  fixed  = fs_one(if (is.character(r$fixed)) r$fixed else fs_text(r$fixed)),
  random = if (!is.null(r$random)) fs_one(r$random),
  slopes = if (!is.null(r$rhs)) fs_one(paste(deparse(r$rhs, width.cutoff = 500L, backtick = TRUE), collapse = ' ')),
  term   = if (!is.null(r$term)) fs_one(fs_text(r$term)),
  diag   = if (isTRUE(r$diag)) fs_one(TRUE) )


# Of model_design(): formula, and optionally strata, allow_empty, frame.
FS_MODEL_DESIGN <- list(
  main = c(
    '~ a', '~ a + x', '~ 0 + a', '~ a*b', '~ s', '~ l', '~ o', 'y ~ a', 'nobody ~ a + b', '~ a + Condition(b)', '~ Condition(b) + a', '~ a + Condition(b + x)',
    '~ a + Condition(b, x)', '~ a + Condition(b) + Condition(x)', '~ a + Condition(b*x)', '~ a + Condition(0 + b)', '~ 0 + a + Condition(b)',
    '~ x:a + a + Condition(b)', '~ x:a + a', '~ a*x + Condition(b)', '~ a:b + c + Condition(x)', '~ a + b - b + Condition(x)', '~ a - Condition(b)',
    '~ a + Condition(a)', '~ `Body Site` + Condition(`Age (yr)`)', '~ a + Condition(1)', '~ I(x^2) + a', '~ offset(z) + a',
    '~ Condition(b)', '~ 1', '~ 0', '~ a - a', '~ a:Condition(b)', '~ a*Condition(b)', '~ nobody', '~ a + nobody + nothing', '~ a + Condition(nobody)',
    '~ Body Site', '~ Age (yr)', '~ Age', 'a', 'Body Site', '~ a +', '~ a + 2', '~ (a + b)^1', '~ a + Condition()', '~ a + (1 | b)',
    '~ log(`Age (yr)`) + a', '~ poly(x, 2)*a', '~ a + Condition(ns(x, 2))', '~ factor(i) + Condition(scale(z))', '~ a + rank(x)', '~ log(x)', '~ a + Condition(sin(x))', '~ a:log(x + 9)' ),
  kinds   = c('~ one', '~ x + one', '~ one + one_chr', '~ all_t', '~ empty', '~ half', '~ na_lev', '~ odd'),
  missing = c('~ b', '~ x', '~ a + s', '~ z', '~ b + Condition(x)'),
  dot     = c('~ .', '~ . - x', 'y ~ .', '~ . + Condition(x)', '~ a + Condition(.)') )

FS_DA_DESIGN <- list(
  main = c(
    '~ a', '~ a + x', '~ 0 + a', '~ 0 + x + a', '~ a*b', '~ a:x', '~ s', '~ l', '~ o', '~ o - 1', 'y ~ a', '~ x', '~ `Body Site` + `Age (yr)`',
    '~ a - a', '~ 0', '~ 1', 'a', 'Body Site', 'a + b', '~ Body Site', '~ nobody', '~ a + nobody', '~ a*b*c', '~ a + Condition(b)', '~ x + I(2*x)',
    '~ a + (1 | b)', '~ I(x^2) + a', '~ log(`Age (yr)`) + a', '~ a*splines::ns(x, 3)', '~ poly(x, 2)', '~ factor(l)*x', '~ rank(x)', '~ log(x)', '~ I(1/i)' ),
  kinds   = c('~ one', '~ x + one + one_chr', '~ all_t', '~ empty', '~ empty + x', '~ half', '~ o6', '~ o2 + x'),
  missing = c('~ b', '~ x', '~ a + s', '~ z') )

FS_RANDOM <- c(
  '~ a', '~ a + (1 | b)', '~ (1 | b) + a', '~ a*x + (1 | b) + c', '~ 0 + a + (1 | b)', '~ 1 + (1 | b)', '~ (1 | b)', '~ a + (x | b)', '~ a + (x || b)',
  '~ a + (1 || b)', '~ a + (1 + x | b)', '~ a + (0 + x | b)', '~ a + (x - 1 | b)', '~ a + (x + z | b)', '~ a + (1 | b) + (1 | c)', '~ a + (1 | b:c)',
  '~ a + (1 | b/c)', '~ a + 1 | b', '~ a + (1 | b)*x', '~ a + ((1 | b))', '~ a - (1 | b)', '~ a:(1 | b)', '~ a + I(1 | b)', '~ a + (1 | `Body Site`)',
  '~ `Age (yr)` + (`Age (yr)` | `Body Site`)', 'a + (1 | b)', 'a', 'y ~ a + (1 | b)', '~ a + (1 + 1 | b)', '~ a + (2 | b)', '~ a + (1L | b)', '~ (a + (1 | b))',
  '~ a + (x + 0 | b)', '~ a - b + (1 | c)', '~ a + b - c + (1 | s)', '~ a + (I(x^2) | b)',
  '~ log(x) + (splines::ns(x, 2) | b)', '~ a + (poly(x, 2) || b)', '~ a + (rank(x) | b)', '~ a + (ns(x, 2) + z | b)' )

fs_mieco_cases <- function (frames, corpus) {

  out <- list()
  add <- function (x) out[[length(out) + 1L]] <<- x

  design <- function (id, f, frame, strata = NULL, allow_empty = FALSE, extra = list()) {
    d <- frames[[frame]]
    rownames(d) <- NULL
    v <- if (grepl('~', f, fixed = TRUE)) f else f
    add(fs_mieco(
      id, 'model_design', c(list(formula = fs_one(f)), extra),
      model_design(d, v, n = nrow(d), strata = strata, allow_empty = allow_empty, env = globalenv()),
      fs_show_model_design, frame ))
  }
  for (fr in names(FS_MODEL_DESIGN)) for (k in seq_along(FS_MODEL_DESIGN[[fr]]))
    design(sprintf('model_design-%s-%02d', fr, k), FS_MODEL_DESIGN[[fr]][[k]], fr)
  design('model_design-empty', '~ Condition(b)', 'main', allow_empty = TRUE, extra = list(allow_empty = fs_one(TRUE)))
  design('model_design-strata', '~ a', 'main', strata = 's', extra = list(strata = fs_one('s')))
  dot <- frames$dot
  add(fs_mieco('model_design-null', 'model_design', list(formula = fs_one(NULL)),
               model_design(dot, NULL, n = nrow(dot)), fs_show_model_design, 'dot'))
  add(fs_mieco('model_design-null-strata', 'model_design', list(formula = fs_one(NULL), strata = fs_one('Body Site')),
               model_design(dot, NULL, n = nrow(dot), strata = 'Body Site'), fs_show_model_design, 'dot'))

  for (fr in names(FS_DA_DESIGN)) for (k in seq_along(FS_DA_DESIGN[[fr]])) {
    f <- FS_DA_DESIGN[[fr]][[k]]
    d <- frames[[fr]]
    add(fs_mieco(sprintf('da_design-%s-%02d', fr, k), 'da_design', list(formula = fs_one(f)),
                 da_design(f, d, NULL, NULL, nrow(d), 'A linear model'), fs_show_da_design, fr))
  }
  for (k in seq_along(FS_FUNCTION_ERRORS)) {
    f <- FS_FUNCTION_ERRORS[[k]]
    add(fs_mieco(sprintf('da_design-function-%02d', k), 'da_design', list(formula = fs_one(f)),
                 da_design(f, frames$main, NULL, NULL, 16L, 'A linear model'), fs_show_da_design, 'main'))
  }
  for (g in c('a', 'Body Site', 'x', 'nobody'))
    add(fs_mieco(paste0('da_design-groups-', make.names(g)), 'da_design', list(formula = fs_one(NULL), groups = fs_one(g)),
                 da_design(NULL, frames$main, g, NULL, 16L, 'A linear model'), fs_show_da_design, 'main'))
  for (g in c('a', 'x', 'b', 'Body Site'))
    add(fs_mieco(paste0('da_design-term-', make.names(g)), 'da_design', list(formula = fs_one('~ a*x + `Body Site`'), groups = fs_one(g)),
                 da_design('~ a*x + `Body Site`', frames$main, g, NULL, 16L, 'A linear model'), fs_show_da_design, 'main'))

  for (slopes in c(FALSE, TRUE)) for (k in seq_along(FS_RANDOM)) {
    f <- FS_RANDOM[[k]]
    add(fs_mieco(sprintf('formula_random-%s-%02d', if (slopes) 'slopes' else 'intercept', k), 'formula_random',
                 list(formula = fs_one(f), slopes = fs_one(slopes)), formula_random(f, slopes), fs_show_random))
  }

  covariates <- list(main = c('~ a', '~ 0 + a', '~ a + x - 1', '~ o', '~ s*l', '~ 1', 'a', '~ nobody', '~ Body Site', '~ log(`Age (yr)`) + a', '~ rank(x)'),
                     kinds = c('~ one', '~ empty', '~ all_t'), missing = c('~ x', '~ a + s'))
  for (fr in names(covariates)) for (k in seq_along(covariates[[fr]])) {
    f <- covariates[[fr]][[k]]
    d <- frames[[fr]]
    add(fs_mieco(sprintf('batch_covariates-%s-%02d', fr, k), 'batch_covariates', list(formula = fs_one(f)),
                 batch_covariates(f, d, seq_len(nrow(d)), nrow(d)),
                 function (X) list(columns = as.character(colnames(X)), x = fs_matrix(X)), fr))
  }

  # The model as its parts, or as text, with columns c(pH, `Body Site`, ...).
  cols <- lapply(list(a = 'text', x = 'numeric', `Body Site` = 'text', `Age (yr)` = 'numeric'), function (k)
    if (k == 'numeric') list(class = 'numeric', n_distinct = 9L) else list(class = 'categorical', levels = c('u', 'v')))
  spec <- list(model = list(random = 'slopes', condition = TRUE, splines = TRUE, columns = TRUE))
  parts <- list(
    list(terms = c('a', 'Body Site')),
    list(terms = 'a', interactions = list(c('a', 'Age (yr)'))),
    list(terms = 'a', random = list(group = 'Body Site')),
    list(terms = 'a', random = list(group = 'Body Site', slope = 'Age (yr)')),
    list(terms = 'a', random = list(group = 'Body Site', slope = 'x', correlated = FALSE)),
    list(terms = 'x', condition = c('a', 'Body Site')),
    list(terms = 'nobody'), list(interactions = list('a')), list(random = list(slope = 'x')), list(terms = character(0)), list(term = 'a') )
  nested <- function (x) if (is.list(x)) lapply(x, nested) else x
  for (k in seq_along(parts))
    add(fs_mieco(sprintf('schema_model-parts-%02d', k), 'schema_model', list(parts = nested(parts[[k]])),
                 core_value(c(list(type = 'model'), spec), parts[[k]], list(columns = cols), arg = 'formula'), fs_one))
  text <- c('~ a+x', 'a', 'Body Site', 'a + x', '~ Body Site', '~ nobody', '~ a +', '~ a + (x|a)', 'y ~ a', '~ splines::ns(x,3)*a', '~ a+rank(x)', '~ .')
  for (k in seq_along(text))
    add(fs_mieco(sprintf('schema_model-text-%02d', k), 'schema_model', list(formula = fs_one(text[[k]])),
                 core_value(c(list(type = 'model'), spec), text[[k]], list(columns = cols), arg = 'formula'), fs_one))

  # mieco's own formulas: random terms split off, then the design of the rest.
  for (k in seq_along(corpus)) {
    f <- corpus[[k]]
    e <- str2lang(f)
    if (!any(c('|', '||', 'Condition') %in% all.names(e))) next
    bar <- any(c('|', '||') %in% all.names(e))
    if (bar)
      add(fs_mieco(sprintf('corpus-random-%03d', k), 'formula_random', list(formula = fs_one(f), slopes = fs_one(TRUE)),
                   formula_random(f, TRUE), fs_show_random))
    else design(sprintf('corpus-condition-%03d', k), f, 'corpus', allow_empty = TRUE, extra = list(allow_empty = fs_one(TRUE)))
  }
  out
}


#------------------------------------------------------------------------------
# Names, contrasts, and changes to a model.
#------------------------------------------------------------------------------
FS_NAMES <- c(
  'a', 'a.b', 'a_b', '.a', '..a', '._a', '..1a', 'T', 'F', 'I', 'offset', 'e1', 'C', 'Body Site', 'Age (yr)', 'pH:water', '2nd', '.2way', '_a',
  ' a', 'a ', 'a-b', 'a+b', "it's", 'say "x"', 'a`b', '`', 'a\\b', 'a\tb', 'a\nb', '1', '1e5', '(Intercept)', '~', '%in%', 'TRUE', 'FALSE', 'NULL',
  'NA', 'Inf', 'NaN', 'NA_integer_', 'NA_real_', 'NA_complex_', 'NA_character_', 'if', 'else', 'repeat', 'while', 'function', 'for', 'in',
  'next', 'break', 'null', 'na', 'true', 'If', 'g__[Eubacterium] hallii' )
FS_NAMES_UTF8 <- c(
  '\u00e9', 'caf\u00e9', '\u540d\u524d', '\u03b1', '\u00df', 'x\u00b2', '\u00bd', 'a\u00a0b', '\u00b5', 'a\u0301', '\u0661', 'a\u0661', '\u00aa',
  '\u2177', '\U0001f9a0', 'a\u2013b', '\u00d7', '\u0915\u093e', 'a\u20ac' )

fs_names <- function (x, utf8 = FALSE) lapply(x, function (nm) {
  tt <- stats::terms(eval(call('~', as.name(nm))))
  c(list(name = fs_one(nm), label = fs_one(attr(tt, 'term.labels')), name_code = fs_one(name_code(nm)),
         label_name = fs_one(label_name(attr(tt, 'term.labels')))),
    if (utf8) list(utf8 = fs_one(TRUE)))
})

fs_codings <- function () {
  out <- list()
  for (f in c('contr.treatment', 'contr.sum', 'contr.helmert', 'contr.poly', 'contr.SAS')) for (n in 2:7) {
    m <- get(f, envir = asNamespace('stats'))(letters[seq_len(n)])
    out[[length(out) + 1L]] <- list(coding = fs_one(f), n = fs_one(n), columns = as.character(colnames(m)), x = fs_matrix(m))
  }
  out
}

FS_SCOPE <- c(
  '~ a', '~ a + b', '~ a*b', '~ a*b*c', '~ a + b + a:c', '~ a:b', '~ a/b', '~ a*b + c', '~ 1', '~ 0 + a', '~ a:b + b:c + a', '~ offset(z) + a',
  '~ a:b:c + a:b + c', '~ a*b - a', '~ (a + b + c)^2', '~ `Body Site`*a + x', '~ x + I(x^2)', '~ a*ns(x, 3)' )

# A model without some of its terms, as model_design() takes the terms of
# Condition() out of it: the terms' numbers, and what is left.
fs_drop <- function () lapply(list(
  list('~ a + Condition(b)', 2L), list('~ 0 + a + Condition(b)', 2L), list('~ b:a + a + Condition(c)', 2L), list('~ b*a + Condition(c)', 3L),
  list('~ a + b - b + Condition(c)', 2L), list('~ `Body Site`*a + Condition(b)', 3L), list('~ I(x^2):b + Condition(b)', 1L),
  list('~ a*b*c', c(1L, 4L)), list('~ x:a + b:a + a', 1L), list('~ c:b + b:a + a + c', c(1L, 2L))
), function (k) {
  tt <- stats::terms(eval(str2lang(k[[1L]]), globalenv()), specials = 'Condition')
  r  <- stats::drop.terms(tt, k[[2L]])
  list(formula = fs_one(k[[1L]]), drop = k[[2L]], left = fs_one(fs_text(stats::formula(r))), terms = fs_terms(r))
})

# The design of new samples with the levels of a fit.
fs_new_data <- function (frames) {
  fit <- frames$main
  new <- list(
    list('~ a*x', data.frame(a = c('q', 'r', 'q'), x = c(1, 2, 3), stringsAsFactors = FALSE)),
    list('~ a + s', data.frame(a = factor(c('r', 'q')), s = c('C', 'C'), stringsAsFactors = FALSE)),
    list('~ l + x', data.frame(l = c(TRUE, TRUE), x = c(0.5, 1))),
    list('~ 0 + `Body Site`:x', data.frame(`Body Site` = 'gut', x = 2, check.names = FALSE, stringsAsFactors = FALSE)),
    list('~ a', data.frame(a = c('q', 'new'), stringsAsFactors = FALSE)),
    list('~ a + s', data.frame(a = c('q', 'new'), s = c('x', 'y'), stringsAsFactors = FALSE)),
    # With the fit's centres, polynomials and knots, beyond its range too.
    list('~ scale(x) + a', data.frame(a = c('q', 'r', 'p'), x = c(1, 7, -9), stringsAsFactors = FALSE)),
    list('~ I(scale(x)^2)', data.frame(x = c(1, 7, -9))),
    list('~ poly(x, 3)*b', data.frame(b = c('u', 'v', 'v'), x = c(1, 7, -9), stringsAsFactors = FALSE)),
    list('~ ns(x, 3) + bs(x, 4)', data.frame(x = c(1, 0.3, -1, 3, -1.25))),
    list('~ ns(x, 3)', data.frame(x = c(7, -9))),
    list('~ log(`Age (yr)`) + ns(`Age (yr)`, knots = c(30, 45))', data.frame(`Age (yr)` = c(20, 30, 70), check.names = FALSE)),
    list('~ factor(i)', data.frame(i = c(3, 0, 9))), list('~ factor(i)', data.frame(i = c(33, 3))) )
  lapply(new, function (k) {
    tt <- eval(str2lang(k[[1L]]), globalenv())
    environment(tt) <- FS_ENV
    mf <- stats::model.frame(tt, fit)
    tt <- attr(mf, 'terms')
    xl <- stats::.getXlevels(tt, mf)
    if (grepl('scale(x)^2', k[[1L]], fixed = TRUE)) {   # Which R's model.frame() centres anew.
      m  <- c(mean(fit$x), stats::sd(fit$x))
      tt <- str2lang(sprintf('~ I(((x - %.17g)/%.17g)^2)', m[[1L]], m[[2L]]))
      r  <- fs_try(fs_design(stats::terms(eval(tt)), k[[2L]], 'pass'))
      r$value$columns[[2L]] <- 'I(scale(x)^2)'
      return (list(formula = fs_one(k[[1L]]), frame = fs_one('main'), xlevels = xl, new = fs_frame_json(k[[2L]]), design = r$value, functions = fs_one(TRUE)))
    }
    r  <- fs_try(fs_design(tt, k[[2L]], 'pass', xlev = xl))
    c(list(formula = fs_one(k[[1L]]), frame = fs_one('main'), xlevels = xl, new = fs_frame_json(k[[2L]])),
      if (grepl('(', k[[1L]], fixed = TRUE) && k[[1L]] != '~ 0 + `Body Site`:x') list(functions = fs_one(TRUE)),
      if (is.null(r$error)) list(design = r$value) else list(error = list(stage = fs_one('design'), r = fs_one(r$error))))
  })
}


# The characters beyond ASCII that R takes for letters, so that a name of
# them needs no backticks: ranges of code points, each c(first, last). It is
# the platform's C library that says (here, glibc's), so that the test does not
# compare them.
fs_letters <- function () {
  cp  <- c(0x80:0xD7FF, 0xE000:0xFFFD, 0x10000:0x323AF, 0xE0100:0xE01EF)
  yes <- !startsWith(vapply(intToUtf8(cp, multiple = TRUE), function (x) deparse(as.name(x), backtick = TRUE), ''), '`')
  at  <- cp[yes]
  end <- which(c(diff(at) != 1, TRUE))
  split_ends <- at[end]
  Map(c, at[c(1L, end[-length(end)] + 1L)], split_ends)
}


#------------------------------------------------------------------------------
# Everything, as lines of text: a line is a case, a frame, or a name.
#------------------------------------------------------------------------------
FS_ABOUT <- paste(
  'Test vectors for an implementation of R\'s model formulas and design matrices without R, and of what mieco adds to them.',
  'What each part holds is in plans/formula_spec.md, section 9. Written by data-raw/expected/formula_spec.r from the output of R\'s own',
  'terms(), model.frame() and model.matrix(); do not edit.' )

formula_spec_parts <- function (corpus_file) {

  # Text in one language, with plain quotes, sorted by its bytes, wherever
  # this runs.
  lang  <- Sys.getenv('LANGUAGE', NA)
  order <- Sys.getlocale('LC_COLLATE')
  quote <- options(useFancyQuotes = FALSE)
  Sys.setenv(LANGUAGE = 'en')
  invisible(Sys.setlocale('LC_COLLATE', 'C'))
  on.exit({
    options(quote)
    if (is.na(lang)) Sys.unsetenv('LANGUAGE') else Sys.setenv(LANGUAGE = lang)
    Sys.setlocale('LC_COLLATE', order)
  })

  lines  <- strsplit(readLines(corpus_file, encoding = 'UTF-8', warn = FALSE), '\t', fixed = TRUE)
  corpus <- vapply(lines, `[[`, '', 1L)
  langs  <- lapply(corpus, str2lang)
  ops    <- c('~', '+', '-', '*', ':', '^', '/', '%in%', '(', 'I', 'offset', 'Condition', '|', '||')
  # The functions that the core has, with constants for all but the first
  # argument.
  fns    <- c('log', 'log2', 'log10', 'log1p', 'exp', 'sqrt', 'abs', 'scale', 'poly', 'ns', 'bs', 'factor', 'cbind', 'as.factor')
  fn_of  <- function (e) {
    h <- e[[1L]]
    if (is.call(h) && identical(h[[1L]], as.name('::'))) h <- h[[3L]]
    if (is.name(h)) as.character(h) else ''
  }
  fixed  <- function (e) !length(all.vars(e))
  inside <- function (e) {
    if (is.name(e)) return (TRUE)
    if (is.numeric(e)) return (length(e) == 1L)
    if (!is.call(e)) return (FALSE)
    if (fn_of(e) == 'cbind') return (all(vapply(as.list(e)[-1L], is.name, NA)))
    if (fn_of(e) %in% fns) return (inside(e[[2L]]) && all(vapply(as.list(e)[-(1:2)], fixed, NA)))
    if (!is.name(e[[1L]]) || !as.character(e[[1L]]) %in% ops) return (FALSE)
    all(vapply(as.list(e)[-1L], inside, logical(1)))
  }
  calls  <- function (e) is.call(e) && (fn_of(e) %in% fns || any(vapply(as.list(e)[-1L], calls, NA)))
  ok     <- vapply(langs, inside, logical(1))
  # `.` stands for no column here, and is in frame 'dot'.
  names_ <- sort(setdiff(unique(unlist(lapply(langs[ok], all.vars))), '.'), method = 'radix')

  frames <- fs_frames(names_)
  cases  <- list()
  add    <- function (...) cases[[length(cases) + 1L]] <<- fs_case(..., frames = frames)

  for (g in names(FS_TERMS)) for (k in seq_along(FS_TERMS[[g]]))
    add(sprintf('terms-%s-%02d', g, k), FS_TERMS[[g]][[k]])
  for (k in seq_along(FS_KEEP_ORDER)) add(sprintf('terms-keep_order-%02d', k), FS_KEEP_ORDER[[k]], keep_order = TRUE)
  for (k in seq_along(FS_ERRORS))     add(sprintf('error-%02d', k), FS_ERRORS[[k]])
  for (k in seq_along(FS_CALLS))      add(sprintf('outside-%02d', k), FS_CALLS[[k]], outside = 'a call that mieco\'s grammar does not have')
  for (k in seq_along(FS_FUNCTIONS[[2L]])) add(sprintf('function-%02d', k), FS_FUNCTIONS[[2L]][[k]], frame = FS_FUNCTIONS[[1L]], functions = TRUE)
  add('error-dot', '~ .')
  # A `.` leaves out every column named on the left, however it is written.
  for (k in 1:3) add(sprintf('terms-dot-%02d', k), c('log(y) ~ .', 'y + x ~ .', 'cbind(y, `Body Site`) ~ . - a')[[k]], frame = 'dot', design = FALSE)

  for (g in names(FS_DESIGNS)) for (k in seq_along(FS_DESIGNS[[g]][[2L]]))
    add(sprintf('design-%s-%02d', g, k), FS_DESIGNS[[g]][[2L]][[k]], frame = FS_DESIGNS[[g]][[1L]])
  for (na in c('omit', 'pass', 'fail')) for (k in seq_along(FS_MISSING))
    add(sprintf('design-missing-%s-%02d', na, k), FS_MISSING[[k]], frame = 'missing', na = na)
  for (o in list(c('contr.sum', 'contr.poly'), c('contr.helmert', 'contr.poly'), c('contr.SAS', 'contr.poly'), c('contr.poly', 'contr.poly')))
    for (k in seq_along(FS_CODINGS))
      add(sprintf('design-%s-%02d', o[[1L]], k), FS_CODINGS[[k]], frame = 'main', contrasts = o)
  for (k in 1:3)
    add(sprintf('design-ordered-treatment-%02d', k), c('~ o', '~ o*b', '~ 0 + o')[[k]], frame = 'main', contrasts = c('contr.treatment', 'contr.treatment'))
  if (l10n_info()[['UTF-8']])
    for (k in 1:4)
      add(sprintf('design-unicode-%02d', k), frame = 'unicode', formula = c(
        '~ \u00e9tat', '~ \u540d\u524d:\u00e9tat', '~ `x\u00b2`*\u540d\u524d', '~ `a\u00a0b` + `\u00e9tat`')[[k]] )

  # mieco's own formulas.
  for (k in seq_along(corpus)) {
    f <- corpus[[k]]
    n <- all.names(langs[[k]])
    id <- sprintf('corpus-%03d', k)
    if (!ok[[k]])                                     add(id, f, outside = 'a call that mieco\'s grammar does not have')
    else if ('.' %in% n)                              add(id, f, note = 'a `.`, with no data')
    else if (any(c('|', '||', 'Condition') %in% n))   add(id, f)
    else                                              add(id, f, frame = 'corpus', functions = calls(langs[[k]]))
  }

  # Random ones.
  fuzz <- fs_random(260L, c('a', 'b', 'c', 'x', 'z', 'l'), 3L, 20261225)
  for (k in seq_along(fuzz)) {
    p <- fs_try(ncol(stats::model.matrix(eval(str2lang(fuzz[[k]]), globalenv()), frames$main)))$value
    if (is.numeric(p) && p <= 40) add(sprintf('random-%03d', k), fuzz[[k]], frame = 'main')
    else                          add(sprintf('random-%03d', k), fuzz[[k]])
  }
  fuzz <- fs_random(160L, c('a', 'b', 'c', 'd', 'e'), 4L, 1225)
  for (k in seq_along(fuzz)) add(sprintf('random-terms-%03d', k), fuzz[[k]])

  list(
    frames   = lapply(if (l10n_info()[['UTF-8']]) frames else frames[names(frames) != 'unicode'], fs_frame_json),
    cases    = cases,
    names    = c(fs_names(FS_NAMES), if (l10n_info()[['UTF-8']]) fs_names(FS_NAMES_UTF8, TRUE)),
    codings  = fs_codings(),
    scope    = lapply(FS_SCOPE, function (f) list(formula = fs_one(f), droppable = stats::drop.scope(eval(str2lang(f), globalenv())))),
    drop     = fs_drop(),
    new_data = fs_new_data(frames),
    mieco    = fs_mieco_cases(frames, corpus[ok]) )
}

formula_spec_lines <- function (corpus_file, letters = FALSE) {
  parts <- formula_spec_parts(corpus_file)
  if (letters) parts$letters <- unname(fs_letters())
  out   <- c('{', paste0('"about":', fs_json(fs_one(FS_ABOUT)), ','))
  for (p in names(parts)) {
    x    <- parts[[p]]
    keys <- names(x)
    rows <- vapply(x, fs_json, '', USE.NAMES = FALSE)
    if (p == 'letters')   # ten ranges to a line
      rows <- vapply(split(rows, (seq_along(rows) - 1L) %/% 10L), paste, '', collapse = ',', USE.NAMES = FALSE)
    if (!is.null(keys)) rows <- paste0(fs_string(keys), ':', rows)
    if (length(rows) > 1L) rows[-length(rows)] <- paste0(rows[-length(rows)], ',')
    ends <- if (is.null(keys)) c('[', ']') else c('{', '}')
    out  <- c(out, paste0('"', p, '":', ends[[1L]]), rows, paste0(ends[[2L]], if (p != names(parts)[[length(parts)]]) ','))
  }
  c(out, '}')
}
