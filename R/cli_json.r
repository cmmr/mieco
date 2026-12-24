# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


# JSON for the command-line program (R/cli.r; plans/cli.md), in base R:
# a writer, a strict reader (RFC 8259), and the encoding of an R object that
# result files hold. No package that mieco depends on has any of these.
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
  out <- enc2utf8(as.character(x))
  if (!all(validUTF8(out))) stop_mieco('Text that is not valid UTF-8 can\'t be written as JSON.')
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



#------------------------------------------------------------------------------
# Base64 of little-endian doubles, for long vectors: 10.7 characters a number.
#------------------------------------------------------------------------------
BASE64 <- charToRaw('ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/')

# As text, in pieces.
base64_doubles <- function (x) {
  x[is.na(x) & !is.nan(x)] <- NA_real_
  step <- 98304L  # doubles in a piece: whole groups of three bytes
  vapply(seq(1, length(x), by = step), function (i) {
    b   <- as.integer(writeBin(x[i:min(length(x), i + step - 1L)], raw(), size = 8L, endian = 'little'))
    pad <- (3L - length(b) %% 3L) %% 3L
    b   <- matrix(c(b, integer(pad)), 3L)
    v   <- b[1L, ] * 65536L + b[2L, ] * 256L + b[3L, ]
    out <- BASE64[1L + rbind(v %/% 262144L, v %/% 4096L %% 64L, v %/% 64L %% 64L, v %% 64L)]
    if (pad) out[length(out) + 1L - seq_len(pad)] <- charToRaw('=')
    rawToChar(out)
  }, '')
}

doubles_base64 <- function (txt) {
  bad  <- function () stop_input('The result file has base64 text that does not hold doubles.')
  b    <- charToRaw(txt)
  if (!length(b) || length(b) %% 4L) bad()
  pad  <- sum(utils::tail(b, 2L) == charToRaw('='))
  key  <- rep(NA_integer_, 256L)
  key[as.integer(BASE64) + 1L] <- 0:63
  step <- 1048576L
  out  <- lapply(seq(1, length(b), by = step), function (i) {
    last <- min(length(b), i + step - 1L)
    v    <- key[as.integer(b[i:last]) + 1L]
    if (last == length(b) && pad) v[length(v) + 1L - seq_len(pad)] <- 0L
    if (anyNA(v)) bad()
    v <- matrix(v, 4L)
    v <- v[1L, ] * 262144L + v[2L, ] * 4096L + v[3L, ] * 64L + v[4L, ]
    as.raw(rbind(v %/% 65536L, v %/% 256L %% 256L, v %% 256L))
  })
  out <- do.call(c, out)
  n   <- length(out) - pad
  if (n %% 8L) bad()
  readBin(out[seq_len(n)], 'double', n / 8, size = 8L, endian = 'little')
}



#------------------------------------------------------------------------------
# An R object as JSON, without loss: a "node" (plans/cli.md, "Nodes"), an
# object with the `type` of the values, the attributes that other languages
# need under names of their own (`class`, `names`, `row_names`, `levels`,
# `dim`, `dimnames`, `axes`), the `values` (or `base64`), and any other
# attribute, itself a node, in `attributes`.
#------------------------------------------------------------------------------

# A vector of doubles longer than this is written as base64, unless all of
# it is whole numbers.
NODE_BASE64 <- 1000L

# The error for what a result file can't hold.
stop_unsupported <- function (...) stop_mieco(..., class = 'mieco_cli_unsupported')

# Passes the text of the node of `x` to `add()`, piece by piece.
node_write <- function (x, add) {

  if (is.null(x)) return (add('{"type":"null"}'))
  strings <- function (v) paste0('[', paste(json_string(v), collapse = ','), ']')
  att     <- attributes(x)

  # Formulas and other calls, as their text. (Their environment is R's own.)
  if (is.language(x)) {
    plain <- x
    attributes(plain) <- NULL
    if (is.expression(x)) stop_unsupported('A result file can\'t hold an R expression vector.')
    add('{"type":', if (inherits(x, 'formula')) '"formula"' else '"language"')
    if (!is.null(att$class)) add(',"class":', strings(att$class))
    add(',"text":', json_string(paste(deparse(plain, width.cutoff = 500L), collapse = '\n')))
    att <- att[setdiff(names(att), c('class', '.Environment', 'srcref'))]
  }
  else {
    type <- if (isS4(x)) 'S4' else typeof(x)
    name <- c(logical = 'logical', integer = 'integer', double = 'double', character = 'string', list = 'list')[type]
    if (is.na(name)) stop_unsupported(
      'A result file can\'t hold an R object of type "', type, '" (class "', class(x)[[1L]], '"), which this result has.')

    add('{"type":"', name, '"')
    if (!is.null(att$class)) add(',"class":', strings(att$class))
    if (!is.null(att$names)) add(',"names":', strings(att$names))
    rn <- att$row.names
    # Row numbers, as their count. (Any other integers stay an attribute.)
    if (is.character(rn))                                                 add(',"row_names":', strings(rn))
    else if (!is.null(rn) && identical(as.integer(rn), seq_along(rn))) { add(',"row_names":', length(rn)); rn <- '' }
    if (!is.null(att$levels) && is.character(att$levels)) add(',"levels":', strings(att$levels))
    if (!is.null(att$dim))   add(',"dim":[', paste(att$dim, collapse = ','), ']')
    if (!is.null(att$dimnames)) {
      add(',"dimnames":[', paste(vapply(att$dimnames, function (v) if (is.null(v)) 'null' else strings(v), ''), collapse = ','), ']')
      if (!is.null(names(att$dimnames))) add(',"axes":', strings(names(att$dimnames)))
    }
    att <- att[setdiff(names(att), c('class', 'names', if (is.character(rn)) 'row.names', 'dim', 'dimnames', if (is.character(att$levels)) 'levels'))]

    v <- x
    attributes(v) <- NULL
    if (type == 'list') {
      add(',"values":[')
      for (i in seq_along(v)) {
        if (i > 1L) add(',')
        node_write(v[[i]], add)
      }
      add(']')
    }
    else if (type == 'double' && length(v) > NODE_BASE64 && !all(is.finite(v) & v == floor(v))) {
      add(',"base64":"')
      for (piece in base64_doubles(v)) add(piece)
      add('"')
    }
    else add(',"values":[', paste(json_scalars(v), collapse = ','), ']')
  }

  if (length(att)) {
    add(',"attributes":{')
    for (i in seq_along(att)) {
      if (i > 1L) add(',')
      add(json_string(names(att)[[i]]), ':')
      node_write(att[[i]], add)
    }
    add('}')
  }
  add('}')
}


# The object of a node, as json_parse() read it.
node_read <- function (node) {

  bad  <- function (...) stop_input('The result file is damaged: ', ...)
  type <- if (is.list(node) && !is.null(names(node))) node[['type']]
  if (!is.character(type) || length(type) != 1L) bad('a value has no type.')
  if (type == 'null') return (NULL)

  chr <- function (v) if (is.null(v)) NULL else as.character(unlist(v))
  v   <- node[['values']]

  x <- switch(
    type,
    formula = , language = {
      e <- tryCatch(str2lang(node$text), error = function (e) bad('a formula can\'t be read.'))
      if (type == 'formula') attr(e, '.Environment') <- globalenv()
      e
    },
    logical = as.logical(unlist(v)),
    integer = as.integer(unlist(v)),
    string  = chr(v) %||% character(0),
    double  = if (!is.null(node[['base64']])) doubles_base64(node$base64)
              else if (is.list(v)) as.double(vapply(v, function (e) if (is.null(e)) NA_real_ else if (is.character(e)) strtod(e) else e, 0))
              else if (is.character(v)) strtod(ifelse(is.na(v), 'NA', v))
              else as.double(v),
    list    = lapply(v, node_read),
    bad('a value has the unknown type "', type, '".') )

  if (!is.null(node$dim)) {
    if (prod(node$dim) != length(x)) bad('a table has the wrong number of values.')
    dim(x) <- as.integer(node$dim)
  }
  if (!is.null(node$dimnames)) {
    dn <- node$dimnames
    dn <- if (is.list(dn)) lapply(dn, chr) else rep(list(NULL), length(dn))
    names(dn) <- chr(node$axes)
    dimnames(x) <- dn
  }
  if (!is.null(node$names)) {
    if (length(node$names) != length(x)) bad('the names and the values differ in number.')
    attr(x, 'names') <- chr(node$names)
  }
  if (!is.null(node$levels)) attr(x, 'levels') <- chr(node$levels)
  for (nm in names(node$attributes)) attr(x, nm) <- node_read(node$attributes[[nm]])
  rn <- node$row_names
  if (!is.null(rn))
    attr(x, 'row.names') <- if (is.numeric(rn)) seq_len(rn) else chr(rn) %||% character(0)
  if (!is.null(node$class)) oldClass(x) <- chr(node$class)
  x
}
