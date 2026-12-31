# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


# JSON for the command-line program (R/cli.r; plans/cli.md), in base R:
# a writer and a strict reader (RFC 8259), for the records of calls and what
# `mieco check` and `mieco schema` print. No package that mieco depends on has
# either.
#
# Numbers are written with the fewest of 15, 16 and 17 significant digits
# that C's strtod() reads back as the same double, and read with strtod()
# itself: R's own as.numeric() computes with long doubles, which some
# platforms lack, and can then be off in the last bit.



#------------------------------------------------------------------------------
# Numbers.
#------------------------------------------------------------------------------

# Strings that are numbers as doubles, correctly rounded. `x` must hold
# nothing but numbers as C reads them, "Inf", "-Inf", "NaN" and "NA".
# unserialize() of R's text format calls sscanf("%lg") for each.
strtod <- function (x) {
  n <- length(x)
  if (!n) return (numeric(0))
  # Whole numbers of up to 15 digits are exact however they are read.
  # (serialize.c reads words of up to 127 characters.)
  if (all(grepl('^[0-9]{1,15}$', x)) || any(nchar(x, 'bytes') > 100L)) return (as.numeric(x))
  unserialize(charToRaw(paste0('A\n2\n262144\n131840\n14\n', n, '\n', paste(x, collapse = '\n'), '\n')))
}


# Doubles as text. Not finite ones as "NA", "NaN", "Inf" and "-Inf".
number_text <- function (x) {
  if (is.integer(x)) return (paste0('', x))
  x   <- as.double(x)
  out <- sprintf('%.15g', x)
  fin <- is.finite(x)
  chk <- which(fin & !(abs(x) < 1e15 & x == floor(x)))
  for (digits in c('%.16g', '%.17g')) {
    if (!length(chk)) break
    chk <- chk[strtod(out[chk]) != x[chk]]
    out[chk] <- sprintf(digits, x[chk])
  }
  if (!all(fin)) out[!fin] <- paste0('', x[!fin])
  out
}



#------------------------------------------------------------------------------
# Writing.
#------------------------------------------------------------------------------

JSON_CONTROL <- c(
  '\\u0001', '\\u0002', '\\u0003', '\\u0004', '\\u0005', '\\u0006', '\\u0007', '\\b', '\\t', '\\n', '\\u000b',
  '\\f', '\\r', sprintf('\\u%04x', 14:31) )

# Strings as JSON strings; NA as null.
json_string <- function (x) {
  if (!length(x)) return (character(0))
  out <- as.character(x)
  # Before the conversion: R 4.0 writes a byte that is no UTF-8 as "<ff>".
  bad <- !validUTF8(out) & (Encoding(out) == 'UTF-8' | (Encoding(out) == 'unknown' & isTRUE(l10n_info()[['UTF-8']])))
  out <- enc2utf8(out)
  if (any(bad) || !all(validUTF8(out))) stop_mieco('Text that is not valid UTF-8 can\'t be written as JSON.')
  if (any(grepl('["\\\\[:cntrl:]]', out))) {
    out <- gsub('\\', '\\\\', out, fixed = TRUE)
    out <- gsub('"', '\\"', out, fixed = TRUE)
    for (i in which(grepl('[\001-\037]', out)))
      for (k in 1:31) out[[i]] <- gsub(intToUtf8(k), JSON_CONTROL[[k]], out[[i]], fixed = TRUE)
  }
  out <- paste0('"', out, '"')
  out[is.na(x)] <- 'null'
  Encoding(out) <- 'UTF-8'
  out
}

# The values of an atomic vector as JSON values. Missing values are null;
# the numbers that JSON lacks are the strings "NaN", "Inf" and "-Inf".
json_scalars <- function (x) {
  if (is.factor(x)) x <- as.character(x)
  if (is.character(x)) return (json_string(x))
  if (is.logical(x))   return (ifelse(is.na(x), 'null', ifelse(x, 'true', 'false')))
  out <- number_text(x)
  odd <- !is.finite(x)
  if (any(odd)) out[odd] <- ifelse(is.na(x[odd]) & !is.nan(x[odd]), 'null', paste0('"', out[odd], '"'))
  out
}


# An R value made of lists and vectors as JSON text: a named list is an
# object, another list an array, a vector an array, or a value when it has
# one element and is not marked with I(), and NULL null. With `indent`, one
# member or element per line, but for arrays of values.
json_text <- function (x, indent = FALSE, level = 0L) {

  if (is.null(x)) return ('null')
  if (is.atomic(x)) {
    v <- json_scalars(if (inherits(x, 'AsIs')) unclass(x) else x)
    if (length(v) == 1L && !inherits(x, 'AsIs')) return (v)
    return (paste0('[', paste(v, collapse = if (indent) ', ' else ','), ']'))
  }
  if (!is.list(x)) stop_mieco('Internal error: a ', typeof(x), ' has no JSON form.')

  nms <- names(x)
  if (!length(x)) return (if (is.null(nms)) '[]' else '{}')
  v <- vapply(unclass(x), json_text, '', indent = indent, level = level + 1L, USE.NAMES = FALSE)
  if (!is.null(nms)) v <- paste0(json_string(nms), if (indent) ': ' else ':', v)
  ends <- if (is.null(nms)) c('[', ']') else c('{', '}')
  if (!indent) return (paste0(ends[[1L]], paste(v, collapse = ','), ends[[2L]]))
  pad <- strrep('  ', level)
  paste0(ends[[1L]], '\n', paste0(pad, '  ', v, collapse = ',\n'), '\n', pad, ends[[2L]])
}



#------------------------------------------------------------------------------
# Reading. json_parse() turns a text into R values: an object into a named
# list; an array of only strings, only numbers or only true and false (with
# or without null, which is NA) into a vector; any other array into a list;
# null into NULL. Anything RFC 8259 doesn't allow is an input error, and so
# is a name used twice in an object.
#------------------------------------------------------------------------------
JSON_TOKEN  <- '[ \\t\\r\\n]*+("(?:[^"\\\\\\x00-\\x1f]++|\\\\[^\\x00-\\x1f])*+"|[][{}:,]|[^][{}:," \\t\\r\\n]++)[ \\t\\r\\n]*+'
JSON_NUMBER <- '^-?(0|[1-9][0-9]*)([.][0-9]+)?([eE][-+]?[0-9]+)?$'

json_parse <- function (txt, what = 'The text') {

  bad <- function (...) stop_input(what, ' is not valid JSON: ', ...)
  if (!validUTF8(txt)) bad('it is not UTF-8.')

  # One token per line: a string can't hold a line break. What is no token
  # (a quote without its pair) stays joined to one, which is then refused.
  tok <- gsub(JSON_TOKEN, '\\1\n', txt, perl = TRUE, useBytes = TRUE)
  tok <- strsplit(tok, '\n', fixed = TRUE, useBytes = TRUE)[[1L]]
  Encoding(tok) <- 'UTF-8'
  n <- length(tok)
  if (!n) bad('it is empty.')

  open  <- tok %in% c('[', '{')
  punct <- open | tok %in% c(']', '}')
  after <- c(rev(cummin(rev(ifelse(punct, seq_len(n), n + 1L)))), n + 1L)  # the next bracket at or after each
  pos   <- 1L

  text_of <- function (v) {
    ok <- startsWith(v, '"') & endsWith(v, '"') & nchar(v, 'bytes') > 1L
    if (!all(ok)) bad('unexpected ', json_excerpt(v[!ok][[1L]]), '.')
    json_unescape(substring(v, 2L, nchar(v) - 1L), bad)
  }
  values <- function (v) {
    null <- v == 'null'
    rest <- v[!null]
    if (!length(rest)) return (rep(NA, length(v)))
    out <- if (all(startsWith(rest, '"')))                  text_of(rest)
           else if (all(rest == 'true' | rest == 'false')) rest == 'true'
           else if (all(grepl(JSON_NUMBER, rest)))         strtod(rest)
           else return (lapply(v, function (e) if (e != 'null') values(e)))
    if (!any(null)) return (out)
    all <- rep(out[NA_integer_], length(v))
    all[!null] <- out
    all
  }
  one <- function (v) {
    if (v == 'null') return (NULL)
    if (!startsWith(v, '"') && v != 'true' && v != 'false' && !grepl(JSON_NUMBER, v))
      bad('unexpected ', json_excerpt(v), '.')
    values(v)
  }
  take <- function () {
    if (pos > n) bad('it ends too soon.')
    v   <- tok[[pos]]
    pos <<- pos + 1L
    v
  }

  value <- function () {
    v <- take()
    if (v == '[') {
      end <- after[[pos]]
      if (end <= n && tok[[end]] == ']') {   # an array of values only
        k   <- if (end > pos) tok[pos:(end - 1L)] else character(0)
        pos <<- end + 1L
        if (!length(k)) return (list())
        odd <- seq_along(k) %% 2L == 1L
        if (length(k) %% 2L == 0L || any(k[!odd] != ',') || any(k[odd] == ',' | k[odd] == ':'))
          bad('an array is not a list of values separated by commas.')
        k   <- k[odd]
        odd <- !startsWith(k, '"') & k != 'null' & k != 'true' & k != 'false'
        odd[odd] <- !grepl(JSON_NUMBER, k[odd])
        if (any(odd)) bad('unexpected ', json_excerpt(k[odd][[1L]]), '.')
        return (values(k))
      }
      out <- list()
      repeat {
        out[length(out) + 1L] <- list(value())
        sep <- take()
        if (sep == ']') return (out)
        if (sep != ',') bad('unexpected ', json_excerpt(sep), ' in an array.')
      }
    }
    if (v == '{') {
      out  <- list()
      keys <- character(0)
      if (pos <= n && tok[[pos]] == '}') { pos <<- pos + 1L; return (stats::setNames(list(), character(0))) }
      repeat {
        key <- take()
        if (!startsWith(key, '"')) bad('unexpected ', json_excerpt(key), ' where a name should be.')
        key <- text_of(key)
        if (key %in% keys) bad('the name ', json_excerpt(key), ' is used twice in an object.')
        if (take() != ':') bad('the name ', json_excerpt(key), ' has no value.')
        keys <- c(keys, key)
        out[length(out) + 1L] <- list(value())
        sep <- take()
        if (sep == '}') return (stats::setNames(out, keys))
        if (sep != ',') bad('unexpected ', json_excerpt(sep), ' in an object.')
      }
    }
    one(v)
  }

  out <- value()
  if (pos <= n) bad('it goes on after its end, with ', json_excerpt(tok[[pos]]), '.')
  out
}

json_excerpt <- function (x) if (nchar(x) > 30L) paste0(substr(x, 1L, 30L), '...') else x

json_unescape <- function (x, bad) {
  for (i in which(grepl('\\', x, fixed = TRUE))) {
    if (!grepl('^(?:[^\\\\]++|\\\\["\\\\/bfnrt]|\\\\u[0-9A-Fa-f]{4})*+$', x[[i]], perl = TRUE)) bad('a string has an escape that JSON has not.')
    part <- regmatches(x[[i]], gregexpr('(\\\\u[0-9A-Fa-f]{4})+|\\\\.|[^\\\\]+', x[[i]], perl = TRUE))[[1L]]
    esc  <- startsWith(part, '\\')
    part[esc] <- vapply(part[esc], function (e) {
      if (!startsWith(e, '\\u'))
        return (c(b = '\b', f = '\f', n = '\n', r = '\r', t = '\t')[substr(e, 2L, 2L)] %|NA|% substr(e, 2L, 2L))
      u  <- strtoi(strsplit(substring(e, 3L), '\\u', fixed = TRUE)[[1L]], 16L)
      hi <- which(u >= 0xD800 & u <= 0xDBFF)
      lo <- which(u >= 0xDC00 & u <= 0xDFFF)
      if (!identical(hi + 1L, lo) || any(u == 0L)) bad('a string has a \\u escape that is no character.')
      if (length(hi)) {
        u[hi] <- 0x10000 + (u[hi] - 0xD800) * 1024 + (u[lo] - 0xDC00)
        u     <- u[-lo]
      }
      intToUtf8(u)
    }, '')
    x[[i]] <- paste(part, collapse = '')
  }
  x
}

`%|NA|%` <- function (a, b) if (is.na(a)) b else unname(a)
