# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


# The files of the command-line program (R/cli.r): what each kind is, how it
# is read and written. plans/cli.md has the rules, which another
# implementation must follow to the byte: a rule changed here is changed
# there.



#------------------------------------------------------------------------------
# Reading.
#
# An input is a list: `file`; `part`, what follows "::" (a matrix of a moxi
# file, a column of a table); and the options that apply to its kind
# (`samples`, the side they are on in a table of counts, `categorical`,
# `numeric`, `levels` and `missing` of a metadata table, `underscores` of a
# tree). cli_read() returns its object. `wants` says which kinds the argument
# takes, `arg` is the argument's name for messages.
#------------------------------------------------------------------------------
MOXI_START <- as.raw(c(0x89, 0x4D, 0x4F, 0x58, 0x49, 0x0D, 0x0A, 0x1A, 0x0A))
BOM        <- as.raw(c(0xEF, 0xBB, 0xBF))

# A file, opened: list(bytes, zipped, kind). Of a gzipped file the bytes are
# those in it: from the core's reader (src/core/gzip.c), as gzfile() gives what
# comes before the damage in a file, and no error. The kind is worked out from
# how the file starts (names say nothing in Galaxy, where every file is a
# .dat): 'moxi' (a result file, too), 'biom' (its `form` is biom_form()'s),
# 'newick' or 'tsv'.
cli_open <- function (file, arg) {

  bad <- function (...) stop_input(msg_arg(arg), ': the file "', file, '" ', ..., arg = arg)
  if (!file.exists(file) || dir.exists(file)) stop_input(msg_arg(arg), ': there is no file "', file, '".', arg = arg)
  bytes <- tryCatch({
    con <- suppressWarnings(file(file, 'rb', raw = TRUE))
    on.exit(close(con))
    out <- list()
    while (length(b <- readBin(con, 'raw', 16777216L))) out[[length(out) + 1L]] <- b
    if (length(out) == 1L) out[[1L]] else as.raw(unlist(out))
  }, error = function (e) NULL)
  if (is.null(bytes)) bad('can\'t be read.')  # nocov: a file without permission, which root can read

  starts <- function (x, with) length(x) >= length(with) && identical(x[seq_along(with)], with)
  zipped <- starts(bytes, as.raw(c(0x1F, 0x8B)))
  if (zipped) {
    bytes <- .Call(C_gunzip, bytes)
    if (is.null(bytes)) bad('is gzipped, and damaged or not complete.')
  }
  else if (length(bytes) >= 6L && (starts(bytes, charToRaw('BZh')) || starts(bytes, as.raw(c(0xFD, 0x37, 0x7A, 0x58, 0x5A, 0x00)))))
    bad('is compressed by another program than gzip.')

  head <- bytes[seq_len(min(512L, length(bytes)))]
  if (starts(head, BOM)) head <- head[-(1:3)]
  head <- head[!head %in% charToRaw(' \t\r\n')]
  form <- biom_form(bytes)
  kind <- if (starts(bytes, MOXI_START)) 'moxi'
          else if (nzchar(form)) 'biom'
          else if (length(head) && head[[1L]] %in% charToRaw('([')) 'newick' else 'tsv'
  list(bytes = bytes, zipped = zipped, kind = kind, form = form)
}


# The text of a file, gzipped or not, as one UTF-8 string without a byte
# order mark.
cli_text <- function (file, arg, open = cli_open(file, arg)) {
  out <- open$bytes
  if (length(out) >= 3L && identical(out[1:3], BOM)) out <- out[-(1:3)]
  if (any(out == 0)) stop_input(msg_arg(arg), ': the file "', file, '" is not a text file.', arg = arg)
  out <- rawToChar(out)
  if (!validUTF8(out)) stop_input(msg_arg(arg), ': the file "', file, '" is not in UTF-8.', arg = arg)
  Encoding(out) <- 'UTF-8'
  out
}


cli_read <- function (input, wants, arg, open = cli_open(input$file, arg)) {

  file <- input$file
  what <- open$kind
  bad  <- function (...) stop_input(msg_arg(arg), ': the file "', file, '" ', ..., arg = arg)

  if (what != 'tsv' && length(unlist(input[c('categorical', 'numeric', 'levels', 'missing')])))
    bad('is not a table of text: its columns have their types.')

  if (what == 'moxi') {
    # A matrix over the samples, such as what an earlier result was made from.
    if ('dist' %in% wants && !is.null(input$part)) {
      d <- cli_distances(input, arg, open)
      if (!is.null(d)) return (d)
      if (!'counts' %in% wants) stop_input(msg_arg(arg), ': the matrix "', input$part, '" of the file "', file, '" is not a table of distances.', arg = arg)
    }
    if (!any(c('counts', 'metadata', 'tree') %in% wants)) bad('is a moxi file, which this argument doesn\'t take.')
    return (cli_moxi(input, arg, open))
  }

  if (what == 'biom') {
    if (!any(c('counts', 'metadata') %in% wants)) bad('is a BIOM table, which this argument doesn\'t take.')
    if (open$form == 'table' && identical(input$samples, 'rows'))
      bad('is a BIOM table, by its first header field, whose samples are in columns: leave out --samples rows. ',
          'If the table was turned, and its samples are in rows, give that field another name.')
    x <- cli_moxi(input, arg, open)
    if (open$form == 'table') attr(x, 'side') <- 'columns'
    return (x)
  }

  if (what == 'newick') {
    if (!'tree' %in% wants) bad('looks like a Newick tree, which this argument doesn\'t take.')
    return (tryCatch(
      read_tree(cli_text(file, arg, open), underscores = isTRUE(input$underscores)),
      error = function (e) bad('can\'t be read as a tree: ', conditionMessage(e)) ))
  }

  if (identical(wants, 'tree'))   bad('is not a Newick tree.')
  if (identical(wants, 'result')) bad('is not a result file: write one with the --result flag of the command that makes the result.')

  tab <- cli_table_read(file, arg, open)

  if ('metadata' %in% wants) return (cli_frame(tab, input, arg, file))
  if ('dist' %in% wants && (identical(wants, 'dist') || cli_is_dist(tab))) return (cli_dist(tab, input, arg, file))
  if (!any(c('counts', 'matrix', 'table', 'ordination') %in% wants)) return (cli_values(tab, input, arg, file))
  if ('table' %in% wants && !all(cli_numeric(tab$cells, 'NA') | tab$cells %in% c('', 'NA')))
    return (cli_frame(tab, input, arg, file))
  if ('counts' %in% wants) tab <- cli_taxonomy(tab, input$samples, arg, file)
  x <- cli_matrix(tab, arg, file)
  if ('counts' %in% wants) cli_side(x, tab, input$samples, 'ordination' %in% wants, bad) else x
}


# The matrix of a moxi file that `::` names as distances, or NULL when it is one of
# samples by features.
cli_distances <- function (input, arg, open) {
  path <- input$file
  if (open$zipped) {
    path <- tempfile(fileext = '.moxi')
    on.exit(unlink(path))
    writeBin(open$bytes, path)
  }
  .Call(C_mieco_call, '.read_distances', list(
    file = enc2utf8(input$file), path = enc2utf8(path), matrix = input$part, arg = arg, label = msg_arg(arg)), cpu_limits())
}


# A moxi file, or a BIOM table. (A gzipped one is unpacked to a file, as moxi's
# reader takes no bytes from R.)
cli_moxi <- function (input, arg, open) {
  file <- path <- input$file
  if (open$kind == 'biom') {
    path <- tempfile(fileext = '.moxi')
    on.exit(unlink(path))
    biom_to_moxi(if (open$form == 'hdf5') open$bytes else cli_text(file, arg, open), path, file, arg, msg_arg(arg))
  }
  else if (open$zipped) {
    path <- tempfile(fileext = '.moxi')
    on.exit(unlink(path))
    writeBin(open$bytes, path)
  }
  x <- tryCatch(
    read_moxi(path, matrix = input$part),
    mieco_input_error = function (e) {
      text <- sub(paste0('"', path, '"'), paste0('"', file, '"'), conditionMessage(e), fixed = TRUE)
      restate_error(e, sub('`file`', msg_arg(arg), text, fixed = TRUE), arg)
    } )
  # Which matrix, in the words of the command line.
  bad <- function (...) stop_input(msg_arg(arg), ': ', ..., arg = arg)
  if (!length(x$matrices)) bad('the file "', file, '" has no matrices.')
  if (length(x$matrices) > 1L && is.null(x$attributes[['default']]))
    bad('the file "', file, '" has ', length(x$matrices), ' matrices and names none to use: ',
        paste0('"', names(x$matrices), '"', collapse = ', '), '. Name one, as in "', file, '::', names(x$matrices)[[1L]], '".')
  tryCatch(moxi_part(x, 'margin', arg), mieco_input_error = function (e) bad(
    sub('^[^:]*: ', '', sub('Name another matrix with read_moxi(matrix = ).', paste0('Name another matrix, as in "', file, '::name".'), conditionMessage(e), fixed = TRUE)) ))
  x
}


# A table of counts without its last column when that is a taxonomy, by its
# name, and the samples are in columns, as pipelines write it. With the samples in
# rows the column is a feature, and one of text is refused.
cli_taxonomy <- function (tab, said, arg, file) {
  p <- length(tab$columns)
  if (!tolower(tab$columns[[p]]) %in% CLI_TAXONOMY) return (tab)
  if (!identical(said, 'rows')) {
    if (p == 1L) stop_input(msg_arg(arg), ': the table "', file, '" has no column but its taxonomy, "', tab$columns, '".', arg = arg)
    tab$columns <- tab$columns[-p]
    tab$cells   <- tab$cells[, -p, drop = FALSE]
    return (tab)
  }
  i <- which(!cli_numeric(tab$cells[, p], 'NA') & !tab$cells[, p] %in% c('', 'NA'))
  if (length(i)) stop_input(
    msg_arg(arg), ': the table "', file, '" has text in its last column, "', tab$columns[[p]], '", where --samples rows says that the counts of a feature are: "',
    tab$cells[i[[1L]], p], '" of "', tab$ids[[i[[1L]]]], '". Take the column out; or, if the samples are in columns, leave out --samples rows: a taxonomy is then left out.',
    arg = arg )
  tab
}
CLI_TAXONOMY <- c('taxonomy', 'consensus lineage')


# A table of counts with its samples in rows, and the side they were on in
# the file as the attribute `side`. `said` is what --samples or a call record
# says, or NULL.
cli_side <- function (x, tab, said, ordination, bad) {
  # What --out writes of an ordination could be either.
  if (ordination && is.null(said) && tab$corner == 'sample')
    bad('starts with "sample", as a table with a row per sample does: say where its samples are, with --samples rows or --samples columns.')
  side <- said %||% 'columns'
  if (side == 'columns') x <- t(x)
  attr(x, 'side') <- side
  x
}



#------------------------------------------------------------------------------
# Tables of tab-separated text.
#------------------------------------------------------------------------------

# A table as list(ids, columns, cells, corner, types): `cells` a character
# matrix, `corner` the header of the first column, `types` the QIIME 2
# directive's types by column, when there is one.
cli_table_read <- function (file, arg, open = cli_open(file, arg)) {

  bad   <- function (...) stop_input(msg_arg(arg), ': the table "', file, '" ', ..., arg = arg)
  lines <- strsplit(cli_text(file, arg, open), '\n', fixed = TRUE)[[1L]]
  lines <- sub('\r$', '', lines)
  no    <- seq_along(lines)
  keep  <- nzchar(lines)
  lines <- lines[keep]
  no    <- no[keep]

  # Comments before the header: lines that start with "#" and have no tab.
  while (length(lines) && startsWith(lines[[1L]], '#') && !grepl('\t', lines[[1L]], fixed = TRUE)) {
    lines <- lines[-1L]
    no    <- no[-1L]
  }
  if (length(lines) < 2L) bad(if (length(lines)) 'has a header and no rows.' else 'is empty.')

  # (strsplit() drops an empty last field; the mark keeps it.)
  cells <- strsplit(paste0(lines, '\t\001'), '\t', fixed = TRUE)
  width <- lengths(cells) - 1L
  p     <- width[[2L]]
  head  <- cells[[1L]][seq_len(width[[1L]])]
  # A header one field short has no name for the first column, as R writes it.
  if (length(head) == p - 1L) head <- c('', head)
  if (length(head) != p || any(width[-1L] != p)) {
    i <- if (length(head) != p) 2L else 1L + which(width[-1L] != p)[[1L]]
    bad('has ', width[[i]], ' fields in line ', no[[i]], ', but ', if (length(head) != p) length(head) else p, ' in ',
        if (length(head) != p) 'its header.' else paste0('line ', no[[2L]], '.'))
  }
  if (p < 2L) bad('has one column: is it separated by tabs?')
  cells <- matrix(unlist(cells[-1L], use.names = FALSE), p + 1L)[-(p + 1L), , drop = FALSE]
  cells <- t(cells)

  unquote <- function (x) {
    q <- startsWith(x, '"') & endsWith(x, '"') & nchar(x) > 1L
    if (any(q)) x[q] <- gsub('""', '"', substring(x[q], 2L, nchar(x[q]) - 1L), fixed = TRUE)
    x
  }
  head    <- unquote(head)
  cells[] <- unquote(cells)
  ids     <- cells[, 1L]
  cells   <- cells[, -1L, drop = FALSE]
  corner  <- head[[1L]]
  head    <- head[-1L]

  # QIIME 2's directive, a row of the columns' types.
  types <- NULL
  if (length(ids) && ids[[1L]] == '#q2:types') {
    types <- cells[1L, ]
    ids   <- ids[-1L]
    cells <- cells[-1L, , drop = FALSE]
  }
  if (!length(ids)) bad('has a header and no rows.')

  # One row per pair, as a table of distances is written: its ids repeat.
  pairs <- corner == 'item1' && head[[1L]] == 'item2'

  for (k in list(if (!pairs) list(ids, 'rows', 'id'), list(head, 'columns', 'name'))) {
    if (is.null(k)) next
    if (!all(nzchar(k[[1L]])))  bad('has ', k[[2L]], ' without a', if (k[[3L]] == 'id') 'n', ' ', k[[3L]], '.')
    if (anyDuplicated(k[[1L]])) bad('has two ', k[[2L]], ' with the ', k[[3L]], ' "', k[[1L]][duplicated(k[[1L]])][[1L]], '".')
  }

  list(ids = ids, columns = head, cells = cells, corner = corner, types = types, pairs = pairs)
}


CLI_NUMBER <- '^([-+]?([0-9]+[.]?[0-9]*|[.][0-9]+)([eE][-+]?[0-9]+)?|[-+]?Inf|NaN)$'

# Which cells are numbers.
cli_numeric <- function (x, missing) grepl(CLI_NUMBER, x) & !x %in% missing

# Cells as numbers, missing ones NA: integers when every one is written as
# one, and fits, as R's own read.delim() has it.
cli_numbers <- function (x, missing) {
  out <- rep(NA_real_, length(x))
  has <- !x %in% missing
  int <- all(grepl('^[-+]?[0-9]+$', x[has]))
  out[has] <- strtod(sub('^[+]', '', x[has]))
  if (int && all(abs(out[has]) <= .Machine$integer.max)) as.integer(out) else out
}


# A table of numbers as a matrix, as it is written.
cli_matrix <- function (tab, arg, file) {
  none <- c('', 'NA')
  ok   <- cli_numeric(tab$cells, none) | tab$cells %in% none
  if (!all(ok)) {
    at <- which(matrix(!ok, length(tab$ids)), arr.ind = TRUE)[1L, ]
    stop_input(
      msg_arg(arg), ': the table "', file, '" has "', tab$cells[at[[1L]], at[[2L]]], '", which is not a number, in column "',
      tab$columns[[at[[2L]]]], '" of "', tab$ids[[at[[1L]]]], '".', arg = arg )
  }
  matrix(cli_numbers(as.vector(tab$cells), none), length(tab$ids), dimnames = list(tab$ids, tab$columns))
}


# Sample metadata, a data frame: the column types are worked out by the
# rules of plans/cli.md ("Column types"), or as `input` says.
cli_frame <- function (tab, input, arg, file) {

  none  <- c('', input$missing %||% 'NA')
  named <- unique(c(input$categorical, input$numeric, names(input$levels)))
  # (One set of options serves every metadata table of a call.)
  if (length(miss <- setdiff(named, tab$columns)))
    stop_input(msg_arg(arg), ': the table "', file, '" has no column "', miss[[1L]], '", whose type is given. Its columns: ',
               paste(tab$columns, collapse = ', '), '.', arg = arg)

  out <- lapply(seq_along(tab$columns), function (j) {
    nm  <- tab$columns[[j]]
    x   <- tab$cells[, j]
    na  <- x %in% none
    num <- cli_numeric(x, none)
    lev <- unlist(input$levels[[nm]])
    if (length(lev)) {
      if (anyDuplicated(lev))
        stop_input(msg_arg(arg), ': column "', nm, '" is given the level "', lev[duplicated(lev)][[1L]], '" twice.', arg = arg)
      if (length(miss <- setdiff(x[!na], lev)))
        stop_input(msg_arg(arg), ': column "', nm, '" has the value "', miss[[1L]], '", which is not among the levels given for it.', arg = arg)
      return (factor(ifelse(na, NA, x), levels = lev))
    }
    q2   <- if (!is.null(tab$types)) tolower(tab$types[[j]])
    kind <- if (nm %in% input$categorical) 'categorical' else if (nm %in% input$numeric) 'numeric'
            else if (isTRUE(q2 %in% c('categorical', 'numeric'))) q2 else ''
    if (kind == 'numeric' && !all(num | na))
      stop_input(msg_arg(arg), ': column "', nm, '" has "', x[!num & !na][[1L]], '", which is not a number. If it means a missing value, ',
                 'say so with --data.missing.', arg = arg)
    if (kind == 'numeric' || (kind == '' && all(num | na) && !all(na))) return (cli_numbers(x, none))
    x[na] <- NA
    if (kind == '' && !all(na) && all(x[!na] %in% c('TRUE', 'True', 'true', 'FALSE', 'False', 'false')))
      return (tolower(x) == 'true')
    # Categories that are numbers are in the order of the numbers.
    if (kind == 'categorical' && all(num | na) && !all(na)) {
      lev <- unique(x[!na])
      return (factor(x, levels = lev[order(strtod(lev))]))
    }
    x
  })
  structure(stats::setNames(out, tab$columns), row.names = tab$ids, class = 'data.frame')
}


# One value per row, named: the column that "::" names, or the only one.
cli_values <- function (tab, input, arg, file) {
  j <- if (!is.null(input$part)) match(input$part, tab$columns) else if (length(tab$columns) == 1L) 1L else NA
  if (is.na(j))
    stop_input(
      msg_arg(arg), ': ', if (is.null(input$part)) paste0('name the column to use, as in "@', file, '::', tab$columns[[1L]], '"')
      else paste0('the table "', file, '" has no column "', input$part, '"'),
      '. Its columns: ', paste(tab$columns, collapse = ', '), '.', arg = arg )
  one <- tab
  one$columns <- tab$columns[[j]]
  one$cells   <- tab$cells[, j, drop = FALSE]
  one$types   <- tab$types[j]
  stats::setNames(cli_frame(one, list(), arg, file)[[1L]], tab$ids)
}



#------------------------------------------------------------------------------
# Distances: a square table with the same ids in rows and columns, or one row
# per pair, as --out writes them.
#------------------------------------------------------------------------------
cli_is_dist <- function (tab) {
  if (tab$pairs) return (TRUE)
  length(tab$ids) == length(tab$columns) && setequal(tab$ids, tab$columns) &&
    all(grepl('^[-+]?0*[.]?0*$', tab$cells[cbind(seq_along(tab$ids), match(tab$ids, tab$columns))]))
}

cli_dist <- function (tab, input, arg, file) {

  bad  <- function (...) stop_input(msg_arg(arg), ': the table "', file, '" ', ..., arg = arg)

  if (tab$pairs) {
    j <- if (!is.null(input$part)) match(input$part, tab$columns) else if (length(tab$columns) == 2L) 2L else NA
    if (is.na(j) || j < 2L)
      bad('has a row per pair, with the values ', paste(tab$columns[-1L], collapse = ', '),
          ': name one of them, as in "', file, '::', tab$columns[length(tab$columns)], '".')
    items <- unique(as.vector(rbind(tab$ids, tab$cells[, 1L])))
    n     <- length(items)
    a     <- match(tab$ids, items)
    b     <- match(tab$cells[, 1L], items)
    at    <- cbind(pmax(a, b), pmin(a, b))
    if (any(a == b) || anyDuplicated(at) || nrow(at) != n * (n - 1) / 2)
      bad('must have every pair of its ', n, ' items in one row, and only one.')
    m <- matrix(0, n, n, dimnames = list(items, items))
    tab$cells <- tab$cells[, j, drop = FALSE]
    tab$columns <- tab$columns[[j]]
    m[at] <- cli_matrix(tab, arg, file)
  }
  else {
    if (!setequal(tab$ids, tab$columns))
      bad('is not a table of distances: its rows and its columns have different names.')
    m <- cli_matrix(tab, arg, file)
    m <- m[, rownames(m), drop = FALSE]
    if (any(diag(m) != 0, na.rm = TRUE) || anyNA(diag(m)))  bad('is not a table of distances: its diagonal is not 0.')
    if (any(abs(m - t(m)) > 1e-8 * pmax(1, abs(m)), na.rm = TRUE)) bad('is not a table of distances: it is not symmetric.')
  }
  structure(as.double(m[lower.tri(m)]), Size = nrow(m), Labels = rownames(m), Diag = FALSE, Upper = FALSE, class = 'dist')
}



#------------------------------------------------------------------------------
# Writing. A file is written under another name beside it and renamed when it
# is complete, so that a run that fails leaves no part of one. "-" is the
# standard output.
#------------------------------------------------------------------------------
cli_write <- function (path, write) {
  to <- function (con) write(function (...) writeLines(enc2utf8(paste0(..., collapse = '')), con, sep = '', useBytes = TRUE))
  if (path == '-') return (invisible(to(stdout())))
  cli_put(path, function (tmp) {
    con <- if (grepl('[.]gz$', path)) gzfile(tmp, 'wb') else file(tmp, 'wb')
    on.exit(close(con))
    to(con)
  })
}

cli_put <- function (path, make) {
  cli_can_write(path)
  if (grepl('^/(dev|proc)/', path)) return (invisible(make(path)))  # nocov: a device can't be renamed over
  if (file.exists(path)) path <- normalizePath(path)  # (what a link points to is replaced, not the link)
  tmp <- tempfile('.mieco-', dirname(path))
  on.exit(unlink(tmp))
  make(tmp)
  if (!file.exists(tmp) || !file.rename(tmp, path)) stop_mieco('"', path, '" can\'t be written.')  # nocov: a disk that fills up
  invisible()
}

# Checked before the work starts.
cli_can_write <- function (path) {
  if (path == '-') return (invisible())
  if (dir.exists(path)) stop_input('"', path, '" is a folder, not a file to write.')
  if (!dir.exists(dirname(path)) || file.access(dirname(path), 2L) != 0L)
    stop_input('There is no folder "', dirname(path), '" that "', basename(path), '" can be written in.')
}


# A data frame as tab-separated text, its columns alone.
cli_table_text <- function (df) {
  cols <- lapply(df, function (x) {
    if (is.list(x)) return (vapply(x, function (v) paste(if (is.numeric(v)) number_text(v) else as.character(v), collapse = ';'), ''))
    if (is.factor(x)) x <- as.character(x)
    if (is.numeric(x)) return (number_text(x))
    x <- as.character(x)
    x[is.na(x)] <- 'NA'
    x
  })
  plain <- function (x) gsub('[\t\r\n]', ' ', enc2utf8(x))
  rows  <- if (nrow(df)) do.call(paste, c(lapply(cols, plain), list(sep = '\t')))
  paste0(c(paste(plain(names(df)), collapse = '\t'), rows), '\n')
}


# A result as a data frame whose columns say all: as.data.frame() of a mieco
# result, and what stands for it for the others. A table of the input's kind
# (rarefied counts) is written with its samples on `side`.
cli_table <- function (x, part = NULL, side = 'columns') {

  if (identical(part, 'matrix')) {
    return (cli_ids(unclass(as.matrix(mieco_plain(x))), ''))  # as QIIME 2 writes a distance matrix
  }
  if (any(c('table', 'batch') %in% mieco_kind(x))) {
    m <- as.matrix(mieco_plain(x))
    return (if (side == 'columns') cli_ids(t(m), 'feature') else cli_ids(m, 'sample'))
  }
  # (Those of no table of their own, ord_biplot()'s and vif()'s, are what they are:
  # a matrix or a vector, with its names.)
  if (is_mieco(x) && (is.data.frame(x) || !is.null(mieco_method('as_data_frame', x)))) return (as.data.frame(x, part = part))
  # (plot_composition() returns what it drew as `table`, beside the rest.)
  if (is.list(x) && is.data.frame(x$table)) x <- x$table
  if (is.data.frame(x)) return (tidy_rows(x, 'plain'))
  if (length(dim(x)) == 2L) return (id_frame(as.matrix(mieco_plain(x)), 'name'))
  if (is.list(x) && all(vapply(x, is.atomic, NA)))
    return (data.frame(name = rep(names(x), lengths(x)), value = unlist(x, use.names = FALSE), stringsAsFactors = FALSE))
  if (is.atomic(x)) return (data.frame(
    c(if (!is.null(names(x))) list(name = names(x)), list(value = as.vector(x))), stringsAsFactors = FALSE))
  stop_unsupported('This result has no table: write it with --result.')
}


# A matrix as a table, its rows' names first, under the name `id`. (Not
# id_frame(), whose columns have names of their own: here a sample may be
# called "feature".)
cli_ids <- function (m, id) {
  ids <- rownames(m) %||% as.character(seq_len(nrow(m)))
  out <- c(list(ids), lapply(seq_len(ncol(m)), function (j) as.vector(m[, j])))
  structure(out, names = c(id, colnames(m) %||% paste0('V', seq_len(ncol(m)))), row.names = seq_along(ids), class = 'data.frame')
}


# A phylo tree in Newick format, on one line. Labels of anything but letters,
# digits, "." and "-" are quoted, "_" among them, so that they read back the
# same whatever a reader makes of underscores.
cli_newick <- function (tree) {
  label <- function (x) {
    x <- enc2utf8(x)
    q <- nzchar(x) & !grepl('^[A-Za-z0-9.-]+$', x)
    x[q] <- paste0("'", gsub("'", "''", x[q], fixed = TRUE), "'")
    x
  }
  n    <- length(tree$tip.label)
  text <- c(label(tree$tip.label), if (!is.null(tree$node.label)) label(tree$node.label) else character(tree$Nnode))
  size <- if (!is.null(tree$edge.length)) paste0(':', number_text(tree$edge.length)) else character(nrow(tree$edge))
  kids <- split(seq_len(nrow(tree$edge)), tree$edge[, 1L])

  # Nodes from the tips up: the reverse of the order in which a walk from
  # the root meets them.
  root <- setdiff(tree$edge[, 1L], tree$edge[, 2L])[[1L]]
  todo <- root
  walk <- integer(0)
  while (length(todo)) {
    walk <- c(walk, todo)
    todo <- tree$edge[unlist(kids[as.character(todo)], use.names = FALSE), 2L]
    todo <- todo[todo > n]
  }
  for (node in rev(walk)) {
    e <- kids[[as.character(node)]]
    text[[node]] <- paste0('(', paste0(text[tree$edge[e, 2L]], size[e], collapse = ','), ')', text[[node]])
  }
  paste0(text[[root]], ';\n')
}



#------------------------------------------------------------------------------
# Result files: moxi files, which the core writes and reads
# (src/core/moxi_result.c; plans/cli.md, "Result files").
#------------------------------------------------------------------------------

# The error for what a result file can't hold.
stop_unsupported <- function (...) stop_mieco(..., class = 'mieco_cli_unsupported')

# Stops at an object of a type that the core has none for, in `x` or anywhere in it.
result_check <- function (x) {
  att <- attributes(x)
  if (is.expression(x)) stop_unsupported('A result file can\'t hold an R expression vector.')
  if (is.language(x)) att <- att[setdiff(names(att), c('.Environment', 'srcref'))]
  else if (isS4(x) && inherits(x, c('dgCMatrix', 'dgTMatrix', 'dgeMatrix'))) return (invisible())
  else {
    type <- if (isS4(x)) 'S4' else typeof(x)
    if (!type %in% c('NULL', 'logical', 'integer', 'double', 'character', 'list')) stop_unsupported(
      'A result file can\'t hold an R object of type "', type, '" (class "', class(x)[[1L]], '"), which this result has.')
    if (type == 'list') for (v in unclass(x)) result_check(v)
  }
  for (a in att) result_check(a)
}

# `record`: the call, or NULL (write_result()'s). `study`: what the call was given, for the
# core's `.write_result` (cli_study()).
cli_result_write <- function (x, record, path, study = list()) {

  result_check(x)
  text <- if (length(mieco_info(x)$history) && getOption('mieco.cli_methods', TRUE)) tryCatch(methods_text(x), error = function (e) NULL)
  args <- c(study, list(
    date       = file_time(),
    call       = if (!is.null(record)) json_text(record),
    methods    = if (!is.null(text)) text[['text']],
    references = if (length(text) > 1L) stats::setNames(as.character(text)[-1L], names(text)[-1L]) ))
  args <- c(list(x = x), args[!vapply(args, is.null, NA)])
  cli_put_moxi(path, function (file) .Call(C_mieco_call, '.write_result', c(args, list(out = enc2utf8(normalizePath(file, mustWork = FALSE)))), cpu_limits()))
}

# `make(file)` writes a moxi file: that one, or one that is then gzipped.
cli_put_moxi <- function (path, make) {
  cli_put(path, function (tmp) {
    if (!grepl('[.]gz$', path)) return (make(tmp))
    plain <- tempfile(fileext = '.moxi')
    on.exit(unlink(plain))
    make(plain)
    con <- gzfile(tmp, 'wb')
    on.exit(close(con), add = TRUE)
    writeBin(readBin(plain, 'raw', file.size(plain)), con)
  })
}


# The result in a moxi file as list(value, alone, call), or NULL when it holds none; `alone`,
# whether the file has no counts beside it. Without `value`, the call only.
cli_result_read <- function (file, arg, open = cli_open(file, arg), value = TRUE) {
  path <- file
  if (open$zipped) {
    path <- tempfile(fileext = '.moxi')
    on.exit(unlink(path))
    writeBin(open$bytes, path)
  }
  r <- .Call(C_mieco_call, '.read_result', list(
    file = enc2utf8(file), path = enc2utf8(path), arg = arg, label = msg_arg(arg), only_call = !value), cpu_limits())
  if (r$is_result) list(value = r$value, alone = r$alone, call = if (!is.null(r$call)) json_parse(r$call, paste0(msg_arg(arg), ': the call in the file "', file, '"')))
}

# Whether an argument that takes `wants` takes the result `x` in a moxi file, and not
# the study: one of a kind that it is for, or any where it takes no study or, as
# counts, the file has none (`alone`).
cli_takes <- function (x, wants, alone) {
  if (!any(c('counts', 'metadata', 'tree') %in% wants)) return (TRUE)
  kind <- mieco_kind(x)
  fits <- c(
    counts     = alone || any(c('table', 'batch') %in% kind),
    metadata   = 'types' %in% kind,
    tree       = inherits(x, 'phylo'),
    dist       = inherits(x, 'dist'),
    ordination = 'ord' %in% kind,
    matrix     = is.matrix(x),
    values     = is.atomic(x) && is.null(dim(x)) && !inherits(x, 'dist'),
    result     = 'tree' %in% mieco_plots(x) )   # (Those of plot_tree(), beside trees.)
  any(fits[intersect(wants, names(fits))])
}



#------------------------------------------------------------------------------
# Figures: `draw()` on a device that writes `path`.
#------------------------------------------------------------------------------
CLI_FIGURES <- c('svg', 'pdf', 'png')

# Whether this R can draw with cairo, which svg and png need. An R that
# was built with it may still fail to load it (macOS without XQuartz), and
# svg() then only warns and opens nothing: so one is opened, once.
CLI_DEVICES <- new.env(parent = emptyenv())

cli_cairo <- function () {
  if (!is.null(CLI_DEVICES$cairo)) return (CLI_DEVICES$cairo)
  ok <- isTRUE(unname(capabilities('cairo')))
  # CRAN's R for macOS links cairo to XQuartz's libraries. Without them the
  # device fails to load, and in R 4.5 the next package loaded after that
  # failure crashes R (in dyn.load()): there it isn't tried.
  if (ok && Sys.info()[['sysname']] == 'Darwin' && startsWith(R.home(), '/Library/Frameworks/R.framework') &&
      !file.exists('/opt/X11/lib/libXrender.1.dylib')) ok <- FALSE  # nocov: macOS without XQuartz
  if (ok) {
    tmp    <- tempfile(fileext = '.svg')
    before <- grDevices::dev.cur()
    ok <- tryCatch({
      suppressWarnings(grDevices::svg(tmp, 1, 1))
      opened <- !identical(grDevices::dev.cur(), before)
      if (opened) grDevices::dev.off()
      opened
    }, error = function (e) FALSE)  # nocov: an error where a warning is usual
    if (before > 1L && before %in% grDevices::dev.list()) grDevices::dev.set(before)  # nocov: a device open before
    unlink(tmp)
  }
  CLI_DEVICES$cairo <- ok
  ok
}

cli_figure <- function (path, format, width, height, dpi, draw) {
  if (format != 'pdf' && !cli_cairo())
    stop_unsupported('This R can\'t draw with cairo (it was built without it, or can\'t load it: on macOS that needs XQuartz), so it can\'t write ', toupper(format), ' figures: write a PDF.')  # nocov: R without cairo
  cli_put(path, function (tmp) {
    switch(
      format,
      svg = grDevices::svg(tmp, width, height),
      pdf = if (cli_cairo()) grDevices::cairo_pdf(tmp, width, height, onefile = TRUE)
            else grDevices::pdf(tmp, width, height),  # nocov: R without cairo
      png = grDevices::png(tmp, width, height, units = 'in', res = dpi, type = 'cairo') )
    dev <- grDevices::dev.cur()
    on.exit(grDevices::dev.off(dev))
    draw()
  })
}
