# read_moxi(), on moxi files that this test writes itself, byte by byte: the
# parts of the format that the moxi package never writes, and files that break
# each of its rules. D7.1 in brackets in a message is section 7.1 of the
# specification's rules (github.com/cmmr/moxi, spec/development.md).
# test-read_moxi.r reads the moxi package's own files.


# A writer of moxi files. ====

# Bytes of whole numbers, `n` for each, little-endian. NA is NONE, "no such
# record".
le <- function (x, n) {
  x <- as.double(x)
  x[is.na(x)] <- 256 ^ n - 1
  neg    <- which(x < 0)
  x[neg] <- -x[neg] - 1
  out <- matrix(0, n, length(x))
  for (i in seq_len(n)) {
    q <- floor(x / 256)
    out[i, ] <- x - q * 256
    x <- q
  }
  out[, neg] <- 255 - out[, neg]
  as.raw(out)
}

bitmap <- function (x) packBits(c(x, logical(-length(x) %% 8L)))
pad8   <- function (x) c(x, raw(-length(x) %% 8L))

# The CRC-32 of some bytes: gzip files end with it. Those of short ones are
# kept, since most files here have most of their blocks in common.
CRCS  <- new.env()
crc32 <- function (bytes) {
  if (!length(bytes)) return (0)
  key <- if (length(bytes) < 200L) paste(bytes, collapse = '') else 'long'
  if (!is.null(CRCS[[key]])) return (CRCS[[key]])
  tmp <- tempfile()
  on.exit(unlink(tmp))
  con <- gzfile(tmp, 'wb', compression = 1)
  writeBin(bytes, con)
  close(con)
  gz <- readBin(tmp, 'raw', file.size(tmp))
  crc <- sum(as.integer(gz[length(gz) - 7:4]) * 256 ^ (0:3))
  if (key != 'long') CRCS[[key]] <- crc
  crc
}

# The SHA-256 of some bytes (FIPS 180-4). Words are doubles below 2^32.
sha256 <- function (bytes) {
  halves <- function (f, x, y) f(x %/% 65536, y %/% 65536) * 65536 + f(x %% 65536, y %% 65536)
  `%x%`  <- function (x, y) halves(bitwXor, x, y)
  `%a%`  <- function (x, y) halves(bitwAnd, x, y)
  turn   <- function (x, n) x %/% 2 ^ n + (x %% 2 ^ n) * 2 ^ (32 - n)
  primes <- Filter(function (p) all(p %% seq_len(sqrt(p))[-1L] != 0), 2:311)
  frac   <- function (x) floor((x %% 1) * 2 ^ 32)
  k      <- frac(primes ^ (1 / 3))
  h      <- frac(sqrt(primes[1:8]))

  n <- length(bytes)
  b <- as.integer(c(bytes, as.raw(0x80), raw((55L - n) %% 64L), rev(le(8 * n, 8))))
  w <- matrix(colSums(matrix(b, 4L) * 256 ^ (3:0)), 16L)
  w <- rbind(w, matrix(0, 48L, ncol(w)))
  for (i in 17:64) {
    p <- w[i - 15L, ]
    q <- w[i - 2L, ]
    w[i, ] <- (w[i - 16L, ] + (turn(p, 7) %x% turn(p, 18) %x% (p %/% 8)) +
               w[i - 7L, ] + (turn(q, 17) %x% turn(q, 19) %x% (q %/% 1024))) %% 2 ^ 32
  }
  for (j in seq_len(ncol(w))) {
    s <- h
    for (i in 1:64) {
      e  <- s[[5L]]
      a  <- s[[1L]]
      t1 <- s[[8L]] + (turn(e, 6) %x% turn(e, 11) %x% turn(e, 25)) +
        (s[[7L]] %x% (e %a% (s[[6L]] %x% s[[7L]]))) + k[[i]] + w[i, j]
      t2 <- (turn(a, 2) %x% turn(a, 13) %x% turn(a, 22)) +
        ((a %a% (s[[2L]] %x% s[[3L]])) %x% (s[[2L]] %a% s[[3L]]))
      s  <- c(t1 + t2, s[1:3], s[[4L]] + t1, s[5:7]) %% 2 ^ 32
    }
    h <- (h + s) %% 2 ^ 32
  }
  as.vector(matrix(le(h, 4), 4L)[4:1, ])
}

# Zstandard frames of uncompressed blocks. `size`: the content size to write.
# `head`: the bytes of the frame's header, in place of the ones below.
zstd <- function (bytes, size = length(bytes), head = c(as.raw(0xA0), le(size, 4)), type = 0, tail = raw(0))
  c(as.raw(c(0x28, 0xB5, 0x2F, 0xFD)), head, le(1 + 2 * type + 8 * length(bytes), 3), bytes, tail)

# The tables, and the width of each member of their records. NAMED: those whose
# records have a name, or key, in the table `names`, in this order.
TYPES  <- c('bool', 'int8', 'int16', 'int32', 'int64', 'uint8', 'uint16', 'uint32', 'uint64', 'float32', 'float64', 'string', 'list')
WIDTH  <- c(bool = 0, int8 = 1, int16 = 2, int32 = 4, int64 = 8, uint8 = 1, uint16 = 2, uint32 = 4, uint64 = 8, list = 8)
TABLES <- list(
  names       = NULL,
  blocks      = c(offset = 8, stored = 8, decoded = 8, crc = 4, codec = 1, filter = 1, item = 1, reserved = 1),
  arrays      = c(type = 1, logical = 1, flags = 2, validity = 4, data = 4, extra = 4, child = 4, param = 4, length = 8, nulls = 8),
  axes        = c(flags = 1, reserved = 3, ids = 4, length = 8),
  fields      = c(on = 1, reserved = 3, owner = 4, array = 4, reason = 4),
  matrices    = c(rows = 4, cols = 4, row_map = 4, col_map = 4, n_rows = 8, n_cols = 8, stored = 8,
                  chunk = 4, chunks = 4, type = 1, flags = 1, reserved = 6),
  chunks      = c(start = 8, n = 8, values = 4, indices = 4, offsets = 4, reserved = 4),
  trees       = c(axis = 4, flags = 4, nodes = 8, parent = 4, length = 4, label = 4, support = 4),
  hierarchies = c(axis = 4, level = 4, levels = 4, reserved = 4),
  levels      = c(field = 4, confidence = 4),
  attrs       = c(on = 1, flags = 1, reserved = 2, owner = 4, array = 4, reserved2 = 4) )
NAMED  <- c('axes', 'fields', 'matrices', 'trees', 'hierarchies', 'attrs')
NONE   <- NA
# The flags of a matrix.
SPARSE    <- 1
MISSING   <- 2   # (Implicit: of a cell that isn't stored.)
SYMMETRIC <- 4
ROOT   <- 2 ^ 32 - 1   # NONE among the elements of an array, where NA is a missing one

# An array of the elements `x`, NA where missing (but not NaN). For a list, `x`
# has the offsets. `...` sets other members of its record.
arr <- function (type, x, ...) {
  lost <- is.na(x) & !(is.numeric(x) & is.nan(x))
  if (type == 'string') {
    bytes <- lapply(x, function (s) if (is.na(s)) raw(0) else charToRaw(s))
    data  <- le(cumsum(c(0, lengths(bytes))), 8)
  } else {
    x[lost] <- 0
    data <- switch(type,
      bool    = bitmap(as.logical(x)),
      float32 = writeBin(as.double(x), raw(), size = 4L, endian = 'little'),
      float64 = writeBin(as.double(x), raw(), size = 8L, endian = 'little'),
      le(x, WIDTH[[type]]) )
  }
  utils::modifyList(
    list(type = match(type, TYPES), data = data, validity = if (any(lost)) bitmap(!lost), child = NONE,
         extra = if (type == 'string') c(raw(0), unlist(bytes)), length = length(x) - (type == 'list'), nulls = sum(lost)),
    list(...) )
}

# The bytes of the file that `s` describes: `s$arrays`, whose blocks are raw
# vectors, or lists of `bytes`, as stored, and members of the block's record;
# and a list of records for each other table. A record names an array, or has
# its number. `s$names` changes the bytes of the names, `s$dir` makes the
# directory's block of its bytes, `s$more` has further tables, `s$entries`
# changes the list of tables, and `s$pad` makes the records of a table longer.
moxi_bytes <- function (s, hash = TRUE) {

  file   <- c(as.raw(c(0x89, 0x4D, 0x4F, 0x58, 0x49, 0x0D, 0x0A, 0x1A, 0x0A)), le(c(0, 3), 1), raw(5))
  block  <- function (b) {
    if (is.raw(b)) b <- list(bytes = b)
    at   <- length(file)
    file <<- pad8(c(file, b$bytes))
    n    <- length(b$bytes)
    utils::modifyList(list(offset = at, stored = n, decoded = n, crc = crc32(b$bytes), item = 1), b[names(b) != 'bytes'])
  }
  # The bytes of the records of one table.
  encode  <- function (records, layout) {
    column <- function (m) {
      v <- lapply(records, `[[`, m)
      matrix(le(vapply(v, function (v) {
        if (is.null(v)) 0 else if (is.character(v)) match(v, names(s$arrays)) - 1 else as.double(v)
      }, 0), layout[[m]]), layout[[m]])
    }
    if (length(records)) do.call(rbind, lapply(names(layout), column))
  }

  s$blocks <- list()
  s$arrays <- lapply(s$arrays, function (a) {
    for (m in c('validity', 'data', 'extra')) {
      if (is.null(a[[m]])) a[[m]] <- NONE
      if (is.raw(a[[m]]) || is.list(a[[m]])) {
        s$blocks[[length(s$blocks) + 1L]] <<- block(a[[m]])
        a[[m]] <- length(s$blocks) - 1
      }
    }
    a
  })

  tables <- lapply(names(TABLES)[-1L], function (t) {
    layout <- TABLES[[t]]
    bytes  <- encode(s[[t]], layout)
    longer <- if (is.null(s$pad[[t]])) 0 else s$pad[[t]]
    if (length(bytes)) bytes <- rbind(bytes, matrix(as.raw(0xFF), longer, ncol(bytes)))
    list(id = match(t, names(TABLES)), flags = 1, size = sum(layout) + longer, count = length(s[[t]]), bytes = as.vector(bytes))
  })
  names <- unlist(lapply(unlist(s[NAMED], recursive = FALSE), function (r)
    c(if (is.raw(r$name)) r$name else charToRaw(r$name), raw(1)) ))
  if (!is.null(s$names)) names <- s$names(names)
  tables <- c(list(list(id = 1, flags = 1, size = 1, count = length(names), bytes = names)), tables, s$more)
  names(tables)[seq_along(TABLES)] <- names(TABLES)
  at <- 8 + 24 * length(tables)
  for (i in seq_along(tables)) {
    tables[[i]]$offset <- at
    at <- at + length(pad8(tables[[i]]$bytes))
  }
  body <- unlist(lapply(tables, function (t) pad8(t$bytes)))
  if (!is.null(s$entries)) tables <- s$entries(tables)
  entry <- encode(tables, c(id = 2, flags = 2, size = 4, count = 8, offset = 8))
  dir   <- c(le(c(length(tables), 0), 4), entry, as.raw(body))
  dir   <- block(if (is.null(s$dir)) dir else s$dir(dir))

  file <- c(file, encode(list(dir), TABLES$blocks), le(length(file) + 80, 8), as.raw(0x89), charToRaw('MOXIEND'))
  c(file, if (hash) sha256(file) else raw(32))
}

tmp <- tempfile(fileext = '.moxi')
put <- function (bytes) { writeBin(bytes, tmp); tmp }

# Three samples, four taxa, and a record of every kind. Each array has one use,
# but for the map of the symmetric matrix.
BASE <- list(
  arrays = list(
    ids     = arr('string',  c('s1', 's2', 's3')),
    taxa    = arr('string',  c('t1', 't2', 't3', 't4')),
    default = arr('string',  'counts'),
    writer  = arr('string',  'test'),
    written = arr('int64',   1e15, logical = 3),
    cells   = arr('uint8',   1:12),
    values  = arr('float64', c(1.5, 0, -1)),   # (Of `sparse`, where a stored zero is a missing cell.)
    indices = arr('uint32',  c(0, 3, 1)),
    offsets = arr('uint64',  c(0, 2, 2, 3)),
    half    = arr('int16',   c(0, 1, 0, -2, 3, NA)),
    order   = arr('uint32',  c(2, 0, 1)),
    age     = arr('int32',   c(30, NA, 50)),
    why     = arr('uint8',   c(NA, 1, NA), logical = 1, child = 'reasons'),
    reasons = arr('string',  c('lost', 'not asked')),
    day     = arr('int32',   c(1, 2, 3), logical = 2),
    phylum  = arr('uint8',   c(0, 0, 1, NA), logical = 1, child = 'phyla'),
    phyla   = arr('string',  c('P1', 'P2')),
    genus   = arr('string',  c('G1', 'G2', NA, NA)),
    sure    = arr('float32', c(1, 0.5, NA, NA)),
    tools   = arr('string',  c('a', 'b')),
    parent  = arr('uint32',  c(4, 4, 5, ROOT, 5, ROOT)),
    length  = arr('float64', c(1, 1, 2, NA, 1, NA)),
    label   = arr('string',  c('ab', NA)),
    support = arr('float64', c(0.5, NA)),
    order2  = arr('uint32',  c(2, 0, 1)) ),
  axes = list(
    list(name = 'samples', flags = 0, ids = 'ids',  length = 3),
    list(name = 'taxon',  flags = 1, ids = 'taxa', length = 4) ),
  fields = list(
    list(name = 'age',      on = 1, owner = 0, array = 'age', reason = 'why'),
    list(name = 'phylum',   on = 1, owner = 1, array = 'phylum', reason = NONE),
    list(name = 'genus',    on = 1, owner = 1, array = 'genus',  reason = NONE),
    list(name = 'sure',     on = 1, owner = 1, array = 'sure',   reason = NONE),
    list(name = 'run_date', on = 6, owner = 0, array = 'day',    reason = NONE),
    list(name = 'tool',     on = 8, owner = 0, array = 'tools',  reason = NONE) ),
  matrices = list(
    list(name = 'counts', rows = 0, cols = 1, row_map = NONE, col_map = NONE, n_rows = 3, n_cols = 4, stored = 12,
         chunk = 0, chunks = 1, type = 6),
    list(name = 'sparse', rows = 0, cols = 1, row_map = 'order', col_map = NONE, n_rows = 3, n_cols = 4, stored = 3,
         chunk = 1, chunks = 1, type = 11, flags = SPARSE),
    list(name = 'distance', rows = 0, cols = 0, row_map = 'order2', col_map = 'order2', n_rows = 3, n_cols = 3, stored = 6,
         chunk = 2, chunks = 1, type = 3, flags = SYMMETRIC) ),
  chunks = list(
    list(start = 0, n = 3, values = 'cells',  indices = NONE,      offsets = NONE),
    list(start = 0, n = 3, values = 'values', indices = 'indices', offsets = 'offsets'),
    list(start = 0, n = 3, values = 'half',   indices = NONE,      offsets = NONE) ),
  trees = list(
    list(name = 'phylogeny', axis = 1, flags = 1, nodes = 6, parent = 'parent', length = 'length', label = 'label', support = 'support') ),
  hierarchies = list(list(name = 'taxonomy', axis = 1, level = 0, levels = 2)),
  levels = list(list(field = 1, confidence = NONE), list(field = 2, confidence = 3)),
  attrs  = list(
    list(name = 'default',      on = 0, flags = 1, array = 'default'),
    list(name = 'file_writer',  on = 0, flags = 1, array = 'writer'),
    list(name = 'file_written', on = 0, flags = 1, array = 'written') ))

# Reads `s` after `change`, code that changes it.
changed <- function (change, hash = FALSE) {
  env <- new.env()
  env$s <- BASE
  eval(change, env)
  moxi_bytes(env$s, hash)
}
good <- function (change = NULL, ...) read_moxi(put(changed(substitute(change), TRUE)), ...)

# The file must be refused with an input error that says `message`, and with the
# right class by the C code: what it doesn't know (D1), what is too
# large (D17.2), or what is wrong.
refused <- function (bytes, message, ...) {
  e  <- tryCatch(read_moxi(put(bytes), ...), error = identity)
  ok <- inherits(e, 'mieco_input_error') && identical(e$arg, 'file') && grepl(message, conditionMessage(e), fixed = TRUE)
  expect_true(ok, info = paste0(message, '\n  is not in\n', if (inherits(e, 'error')) conditionMessage(e) else 'a result'))
  text <- if (inherits(e, 'error')) conditionMessage(e) else ''
  want <- if (grepl('(D17.2)', text, fixed = TRUE)) 'limit'
          else if (grepl('(D1)', text, fixed = TRUE) && !grepl('never valid', text, fixed = TRUE)) 'unsupported'
          else 'invalid'
  expect_identical(attr(.Call(C_moxi_r_validate, tmp), 'result'), want, info = message)
}
bad <- function (message, change, ...) refused(changed(substitute(change)), message, ...)

# The cells as the C code gives them, in its four forms: the matrix, transposed,
# and compressed by row and by column. The last three, turned into the first.
forms <- function (no) {
  get    <- function (form) .Call(C_moxi_r_matrix, tmp, no, form)
  expand <- function (s, by_col) {
    major <- rep(seq_len(length(s$p) - 1L), diff(s$p))
    out   <- matrix(vector(typeof(s$x), 1L), s$dim[[1L]], s$dim[[2L]])
    out[if (by_col) cbind(s$j + 1L, major) else cbind(major, s$j + 1L)] <- s$x
    out
  }
  list(get(0L), t(get(1L)), expand(get(2L), FALSE), expand(get(3L), TRUE))
}
expect_forms <- function (no, want, info = NULL) expect_identical(forms(no), rep(list(want), 4L), info = info)



# The file as it is. ====

x    <- good()
ids  <- list(c('s1', 's2', 's3'), c('t1', 't2', 't3', 't4'))
cell <- function (x, name) x$matrices[[name]]$values
expect_identical(x$version, '0.3')
expect_identical(x$attributes, list(default = 'counts', file_writer = 'test', file_written = as.POSIXct(1e9, origin = '1970-01-01', tz = 'UTC')))
expect_identical(x$axes$samples$fields$age, c(30L, NA, 50L))
expect_identical(x$axes$samples$field_info, list(age = list(reason = factor(c(NA, 'not asked', NA), levels = c('lost', 'not asked')))))
expect_identical(cell(x, 'counts'), matrix(1:12, 3, byrow = TRUE, dimnames = ids))
expect_identical(x$matrices$counts$row_fields$run_date, as.Date(c('1970-01-02', '1970-01-03', '1970-01-04')))
expect_identical(cell(x, 'sparse'), rbind(s3 = c(t1 = 1.5, t2 = 0, t3 = 0, t4 = NA), s1 = 0, s2 = c(0, -1, 0, 0)))
expect_identical(cell(x, 'distance'), matrix(
  c(0L, 1L, -2L,  1L, 0L, 3L,  -2L, 3L, NA), 3, dimnames = list(c('s3', 's1', 's2'), c('s3', 's1', 's2')) ))
expect_identical(x$trees$phylogeny[c('rooted', 'parent', 'length', 'label', 'support')], list(
  rooted = TRUE, parent = c(5L, 5L, 6L, NA, 6L, NA), length = c(1, 1, 2, NA, 1, NA), label = c('ab', NA), support = c(0.5, NA) ))
expect_identical(moxi_part(x, 'tree')$tip.label, c('t1', 't2', 't3'))
expect_identical(moxi_part(x, 'tree')$node.label, c('', 'ab'))
expect_identical(x$history, data.frame(tool = c('a', 'b'), stringsAsFactors = FALSE))
expect_identical(read_moxi(tmp, verify = FALSE), x)

# What else the C code has: other forms of a matrix, and what is wrong with a
# file as text, NULL for nothing. Its errors have classes.
for (i in 0:2) expect_forms(i, unname(cell(x, i + 1L)), info = i)
expect_null(.Call(C_moxi_r_validate, tmp))
expect_error(.Call(C_moxi_r_matrix, tmp, 3L, 0L), 'no such matrix', class = 'moxi_usage')
expect_error(.Call(C_moxi_r_matrix, tmp, 0L, 4L), 'form must be 0, 1, 2 or 3', class = 'moxi_usage')
expect_error(.Call(C_moxi_r_validate, NA_character_), 'must be one string', class = 'moxi_usage')
expect_error(.Call(C_moxi_r_directory, tempfile('none'), TRUE, 0L), 'cannot open', class = 'moxi_io')

# A path too long for the message is cut between two characters, wherever the
# cut falls.
for (pad in c('', 'a')) {
  msg <- .Call(C_moxi_r_validate, paste0(tempfile('none'), pad, strrep(intToUtf8(233L), 150L)))
  expect_true(validUTF8(msg) && grepl('cannot open', msg, fixed = TRUE), info = pad)
}
expect_identical(class(tryCatch(.Call(C_moxi_r_matrix, tmp, 3L, 0L), error = identity)), c('moxi_usage', 'moxi_error', 'error', 'condition'))
expect_identical(vapply(.Call(C_moxi_r_directory, tmp, TRUE, 0L)$axes, `[[`, '', 'name'), c('samples', 'taxon'))



# What the format allows and the moxi package doesn't write. ====

# Records longer than this version's, and a table that a later version might
# add.
y <- good({
  s$pad  <- list(arrays = 8, axes = 16, matrices = 8, attrs = 8)
  s$more <- list(list(id = 40, flags = 0, size = 8, count = 1, bytes = raw(8)))
})
expect_identical(y[names(y) != 'sha256'], x[names(x) != 'sha256'])

# One empty matrix without chunks.
y <- good({
  s$arrays$none  <- arr('string', character(0))
  s$axes[[3]]    <- list(name = 'nothing', flags = 0, ids = 'none', length = 0)
  s$matrices[[4]] <- list(name = 'empty', rows = 2, cols = 1, row_map = NONE, col_map = NONE, n_rows = 0, n_cols = 4, stored = 0,
                          chunk = 3, chunks = 0, type = 8, flags = SPARSE)
})
expect_identical(y$matrices[1:3], x$matrices)
expect_identical(cell(y, 'empty'), matrix(0L, 0, 4, dimnames = list(NULL, ids[[2]])))
expect_forms(3L, matrix(0L, 0, 4))
if (requireNamespace('Matrix', quietly = TRUE)) {
  y <- read_moxi(tmp, 'sparse', sparse = TRUE)
  expect_inherits(cell(y, 'sparse'), 'dgCMatrix')
  expect_identical(as.matrix(cell(y, 'sparse')), cell(x, 'sparse'))
  expect_identical(dim(cell(y, 'empty')), c(0L, 4L))
}

# Cells of every type, zero and missing ones among them, stored as dense.
for (type in TYPES[1:11]) {
  v <- if (type == 'bool') c(1, 0, NA, 1, 0, 0, 0, 0, 1, 0, NA, 1) else c(1, 0, NA, 2, 0, 0, 0, 0, 100, 0, NA, 7)
  y <- good({ s$arrays$cells <- arr(type, v); s$matrices[[1]]$type <- match(type, TYPES) })
  v <- matrix(if (type == 'bool') as.logical(v) else if (startsWith(type, 'float')) v else as.integer(v), 3, byrow = TRUE, dimnames = ids)
  expect_identical(cell(y, 'counts'), v, info = type)
  expect_null(y$matrices$counts$type, info = type)
  expect_forms(0L, unname(v), info = type)
}

# A sparse matrix of what isn't missing: a zero that it stores is a zero, and what it
# doesn't store is NA. Of symmetric ones, the other half too. No binding is given it as a
# sparse table, in which those cells would be zeros.
y <- good({
  s$matrices[[2]]$flags <- SPARSE + MISSING
  s$matrices[[3]] <- utils::modifyList(s$matrices[[3]], list(stored = 3, flags = SPARSE + MISSING + SYMMETRIC))
  s$arrays$half     <- arr('int16',  c(0, 5, 0))
  s$arrays$half_col <- arr('uint32', c(0, 0, 1))
  s$arrays$half_off <- arr('uint64', c(0, 1, 2, 3))
  s$chunks[[3]] <- list(start = 0, n = 3, values = 'half', indices = 'half_col', offsets = 'half_off')
})
known <- rbind(s3 = c(t1 = 1.5, t2 = NA, t3 = NA, t4 = 0), s1 = NA, s2 = c(NA, -1, NA, NA))
expect_identical(cell(y, 'sparse'), known)
expect_identical(cell(y, 'distance'), matrix(c(0L, 5L, NA, 5L, NA, 0L, NA, 0L, NA), 3, dimnames = dimnames(cell(x, 'distance'))))
expect_identical(.Call(C_moxi_r_matrix, tmp, 1L, 0L), unname(known))
expect_identical(moxi_part(read_moxi(tmp, 'sparse'), 'counts'), known)
if (requireNamespace('Matrix', quietly = TRUE)) {
  z <- read_moxi(tmp, 'sparse', sparse = TRUE)
  expect_identical(z$matrices, y$matrices)
  # As moxi::moxi_read(sparse = TRUE) gives it: with a mark that mieco looks at.
  z$matrices$sparse$values   <- methods::new('dgCMatrix', i = c(0L, 2L, 0L), p = c(0L, 1L, 2L, 2L, 3L), x = c(1.5, -1, 0), Dim = 3:4, Dimnames = dimnames(known))
  z$matrices$sparse$implicit <- 'missing'
  expect_identical(moxi_part(z, 'counts'), known)
  v <- structure(z$matrices$sparse$values, moxi_implicit = 'missing')
  expect_identical(native_counts(v), known)
  expect_identical(no_mieco(shannon(structure(abs(v), moxi_implicit = 'missing'))), no_mieco(shannon(abs(known))))
  for (cls in c('TsparseMatrix', 'RsparseMatrix')) expect_identical(moxi_known(methods::as(v, cls), 'missing'), known, info = cls)
  expect_identical(moxi_known(v, 'zero'), v)
  half <- methods::new('dsCMatrix', i = c(0L, 0L), p = c(0L, 1L, 2L), x = c(1, 2), Dim = c(2L, 2L), uplo = 'U')
  expect_identical(moxi_known(half, 'missing'), matrix(c(1, 2, 2, NA), 2))
}

# The lower triangle of a symmetric matrix, stored as sparse, in two chunks; as
# numbers, and as the places of what is true.
for (type in c('int8', 'bool')) {
  y <- good({
    s$arrays$v1 <- arr('int8',   c(5, 0))
    s$arrays$v2 <- arr('int8',   c(2, 1))
    s$arrays$i1 <- arr('uint32', c(0, 0))
    s$arrays$i2 <- arr('uint32', c(1, 3))
    s$arrays$o1 <- arr('uint64', c(0, 1, 2))
    s$arrays$o2 <- arr('uint64', c(0, 0, 2))
    s$matrices[[4]] <- list(name = 'linked', rows = 1, cols = 1, row_map = NONE, col_map = NONE, n_rows = 4, n_cols = 4, stored = 4,
                            chunk = 3, chunks = 2, type = match(type, TYPES), flags = SPARSE + SYMMETRIC)
    s$chunks[4:5] <- list(
      list(start = 0, n = 2, values = if (type == 'bool') NONE else 'v1', indices = 'i1', offsets = 'o1'),
      list(start = 2, n = 2, values = if (type == 'bool') NONE else 'v2', indices = 'i2', offsets = 'o2') )
  })
  v <- matrix(c(5L, NA, 0L, 0L,  NA, 0L, 0L, 2L,  0L, 0L, 0L, 0L,  0L, 2L, 0L, 1L), 4)
  if (type == 'bool') v <- is.na(v) | v > 0L
  expect_identical(cell(y, 'linked'), structure(v, dimnames = ids[c(2, 2)]), info = type)
  expect_true(y$matrices$linked$symmetric)
  expect_forms(3L, v, info = type)
}

# A column that refers to the entries of another axis, such as the subjects, has their names. The axis can
# have any name but that of the samples, and its entries can be features.
linked <- quote({
  s$arrays$people  <- arr('string', c('anna', 'ben'))
  s$axes[[3]]      <- list(name = 'subjects', flags = 0, ids = 'people', length = 2)
  s$arrays$who     <- arr('uint32', c(1, 0, NA), logical = 4, param = 2)
  s$fields         <- c(s$fields[1], list(list(name = 'who', on = 1, owner = 0, array = 'who', reason = NONE)), s$fields[-1])
  s$levels         <- list(list(field = 2, confidence = NONE), list(field = 3, confidence = 4))
})
y <- read_moxi(put(changed(linked, TRUE)))
expect_identical(vapply(y$axes, `[[`, NA, 'feature'), c(samples = FALSE, taxon = TRUE, subjects = FALSE))
expect_identical(sample_data(y)$who, c('ben', 'anna', NA))
# They stay when the file is written again.
out <- tempfile(fileext = '.moxi')
for (name in c('subjects', 'person')) {
  biom_convert(list(file = put(changed(bquote({ .(linked); s$axes[[3]]$name <- .(name) }), TRUE))), 'moxi', out)
  y <- read_moxi(out)
  expect_identical(names(y$axes), c('samples', 'taxon', name))
  expect_identical(attr(y$axes$samples$fields$who, 'moxi_ref'), name)
  expect_identical(sample_data(y)$who, c('ben', 'anna', NA), info = name)
}
unlink(out)
y <- read_moxi(put(changed(bquote({ .(linked); s$axes[[3]]$flags <- 1 }), TRUE)))
expect_identical(sample_data(y)$who, c('ben', 'anna', NA))
# Subjects that are text, with no table of their own.
y <- read_moxi(put(changed(bquote({ .(linked); s$arrays$who <- arr('string', c('ben', 'anna', 'ben')) }), TRUE)))
expect_identical(sample_data(y)$who, c('ben', 'anna', 'ben'))
# What were keys of the format are a user's own attributes, of any value, for which nothing is checked.
y <- read_moxi(put(changed(bquote({ .(linked); s$arrays$subject <- arr('string', 'none'); s$attrs[[4]] <- list(name = 'subject_key', on = 0, flags = 1, array = 'subject') }), TRUE)))
expect_identical(y$attributes$subject_key, 'none')
# The sample axis has its one name, and no other axis has that or its singular, in any letter case.
named <- 'axis 0 is the sample axis, and its name is not `samples` (D8.1)'
bad(named, s$axes[[1]]$name <- 'sample')
bad(named, s$axes[[1]]$name <- 'Samples')
bad(named, s$axes[[1]]$name <- 'people')
for (name in c('sample', 'samples', 'SAMPLE', 'Samples'))
  refused(changed(bquote(s$axes[[2]]$name <- .(name))), 'axis 1: only axis 0 can be called `sample` or `samples`, in any letter case (D8.1)')
for (name in c('sampled', 'sampler', 'simple', 'sample 1')) expect_identical(names(read_moxi(put(changed(bquote(s$axes[[2]]$name <- .(name)), TRUE)))$axes), c('samples', name))

# A dataset of samples only.
y <- good(s <- list(arrays = s$arrays, axes = s$axes[1], attrs = s$attrs[-1]))
expect_identical(lengths(unclass(y)[c('axes', 'matrices', 'trees', 'hierarchies', 'history')]),
                 c(axes = 1L, matrices = 0L, trees = 0L, hierarchies = 0L, history = 0L))
# The lines of the object, without what draws the tree before them.
said <- function (x) gsub('\u00d7', 'x', substring(moxi_lines(x), ifelse(grepl('<.+>$', moxi_lines(x)), 5L, 1L)), fixed = TRUE)
expect_identical(utils::tail(said(y), 2L), c('axes', 'samples <n = 3, 0 fields>'))
expect_error(read_moxi(tmp, 'counts'), '`file` has no matrix "counts". It has none.', class = 'mieco_input_error')
expect_error(bray(y), 'without matrices', class = 'mieco_input_error')

# A tree with none of the taxa.
y <- good({
  s$arrays$parent <- arr('uint32', rep(ROOT, 4))
  s$trees <- list(list(name = 'phylogeny', axis = 1, nodes = 4, parent = 'parent', length = NONE, label = NONE, support = NONE))
})
expect_identical(y$trees$phylogeny[c('rooted', 'parent')], list(rooted = FALSE, parent = rep(NA_integer_, 4)))
expect_null(moxi_part(y, 'tree'))
expect_error(faith(mieco::ex_counts, tree = y), 'has no tree of its features', class = 'mieco_input_error')

# A sequence of one element: marked with I(), but not where the format says that
# the key has a sequence.
y <- good({
  s$arrays$one <- arr('string', 'A')
  s$arrays$two <- arr('string', 'B')
  s$attrs <- c(list(list(name = 'data_owner', on = 0, array = 'one')), s$attrs, list(list(name = 'x:own', on = 0, array = 'two')))
})
expect_identical(y$attributes[c('data_owner', 'x:own')], list(data_owner = 'A', `x:own` = I('B')))

# Numbers at the ends of their types: -2^31 is R's NA, and doubles hold whole
# numbers only up to 2^53. Integers that R has as doubles are marked.
wide <- quote({
  s$arrays$age   <- arr('int32',  c(-2 ^ 31, NA, 70000))
  s$arrays$large <- arr('int64',  c(2 ^ 60, NA, -5))
  s$arrays$count <- arr('int64',  c(70000, NA, -1))
  s$arrays$match <- arr('uint32', c(2, NA, 0), logical = 4)
  s$fields <- c(s$fields[1], lapply(c('large', 'count', 'match'), function (n)
    list(name = n, on = 1, owner = 0, array = n, reason = NONE)), s$fields[-1])
  s$levels <- list(list(field = 4, confidence = NONE), list(field = 5, confidence = 6))

  s$arrays$none <- arr('string', character(0))
  s$axes[[3]]   <- list(name = 'nothing', flags = 0, ids = 'none', length = 0)
  s$arrays$a1   <- arr('int32', c(1:7, NA))
  s$arrays$a2   <- arr('int32', c(-2 ^ 31, NA, 0, 5))
  s$arrays$b    <- arr('int32', c(-2 ^ 31, 0, 7))
  s$arrays$void <- arr('int32', numeric(0))
  s$arrays$huge <- arr('uint64', c(2 ^ 60, 0, 7))
  s$arrays$fits <- arr('uint64', c(2 ^ 31 - 1, 0, 7))
  for (n in 2:4) {
    s$arrays[[paste0('indices', n)]] <- s$arrays$indices
    s$arrays[[paste0('offsets', n)]] <- s$arrays$offsets
  }
  to <- function (name, chunk, chunks, type, flags, stored) list(
    name = name, rows = 0, cols = 1, row_map = NONE, col_map = NONE, n_rows = 3, n_cols = 4, stored = stored,
    chunk = chunk, chunks = chunks, type = type, flags = flags)
  s$matrices[4:8] <- list(
    to('dense32', 3, 2, 4, 0, 12), to('sparse32', 5, 1, 4, SPARSE, 3), to('huge', 6, 1, 9, SPARSE, 3),
    utils::modifyList(to('void', 7, 1, 4, 0, 0), list(cols = 2, n_cols = 0)), to('fits', 8, 1, 9, SPARSE, 3) )
  s$chunks[4:9] <- list(
    list(start = 0, n = 2, values = 'a1',   indices = NONE,       offsets = NONE),
    list(start = 2, n = 1, values = 'a2',   indices = NONE,       offsets = NONE),
    list(start = 0, n = 3, values = 'b',    indices = 'indices2', offsets = 'offsets2'),
    list(start = 0, n = 3, values = 'huge', indices = 'indices3', offsets = 'offsets3'),
    list(start = 0, n = 3, values = 'void', indices = NONE,       offsets = NONE),
    list(start = 0, n = 3, values = 'fits', indices = 'indices4', offsets = 'offsets4') )
})
rounded <- 'may have rounded them'
expect_warning(y <- read_moxi(put(changed(wide, TRUE))), rounded)
y <- suppressWarnings(read_moxi(tmp, verify = FALSE))
expect_identical(y$axes$samples$fields$age,   structure(c(-2 ^ 31, NA, 70000), moxi_type = 'integer'))
expect_identical(y$axes$samples$fields$large, structure(c(2 ^ 60, NA, -5), moxi_type = 'integer'))
expect_identical(y$axes$samples$fields$count, c(70000L, NA, -1L))
expect_identical(y$axes$samples$fields$match, structure(c(3L, NA, 1L), moxi_ref = 'samples'))
expect_identical(sample_data(y)$age, c(-2 ^ 31, NA, 70000))
expect_identical(sample_data(y)$match, c('s3', NA, 's1'))
expect_identical(cell(y, 'dense32'), matrix(c(1:7, NA, -2 ^ 31, NA, 0, 5), 3, byrow = TRUE, dimnames = ids))
expect_identical(cell(y, 'sparse32'), matrix(c(-2 ^ 31, 0, 0, NA, 0, 0, 0, 0, 0, 7, 0, 0), 3, byrow = TRUE, dimnames = ids))
expect_identical(cell(y, 'huge'),     matrix(c(2 ^ 60,  0, 0, NA, 0, 0, 0, 0, 0, 7, 0, 0), 3, byrow = TRUE, dimnames = ids))
expect_identical(cell(y, 'void'),     matrix(0L, 3, 0, dimnames = list(ids[[1]], NULL)))
expect_identical(cell(y, 'fits'),     matrix(c(.Machine$integer.max, 0L, 0L, NA, 0L, 0L, 0L, 0L, 0L, 7L, 0L, 0L), 3, byrow = TRUE, dimnames = ids))
expect_identical(lapply(y$matrices, `[[`, 'type')[4:8], list(dense32 = 'integer', sparse32 = 'integer', huge = 'integer', void = NULL, fits = NULL))
expect_identical(grep('^(distance|dense32|sparse32) ', said(y), value = TRUE),
                 c('distance <integer: 3 samples x 3 samples, symmetric>', 'dense32 <integer: 3 samples x 4 taxon>', 'sparse32 <integer: 3 samples x 4 taxon>'))
for (i in 3:7) suppressWarnings(expect_forms(i, unname(cell(y, i + 1L)), info = i))
expect_warning(y <- .Call(C_moxi_r_matrix, tmp, 5L, 2L), rounded)
expect_identical(y, list(dim = 3:4, p = c(0L, 2L, 2L, 3L), j = c(0L, 3L, 1L), x = c(2 ^ 60, NA, 7)))
expect_warning(y <- .Call(C_moxi_r_matrix, tmp, 5L, 3L), rounded)
expect_identical(y, list(dim = 3:4, p = c(0L, 1L, 2L, 2L, 3L), j = c(0L, 2L, 0L), x = c(2 ^ 60, 7, NA)))

# Names in UTF-8, found by the same text in another encoding.
name <- intToUtf8(c(0x6E, 0xE9))
y <- good(s$matrices[[2]]$name <- as.raw(c(0x6E, 0xC3, 0xA9)))
expect_identical(names(y$matrices)[[2]], name)
expect_identical(read_moxi(tmp, iconv(name, 'UTF-8', 'latin1'))$attributes$default, name)



# Every rule of the format, broken. ====

# The header and the trailer.
base <- moxi_bytes(BASE)
end  <- length(base)
set  <- function (at, to) { base[at + seq_along(to) - 1] <- as.raw(to); base }
refused(base[1:95],          'too short to be a moxi file')
refused(set(3, 0),           'the magic bytes are wrong (D3)')
refused(set(10, 1),          'unknown format version: format version 1.3 is not supported (D1)')
refused(set(11, 2),          'format version 0.2 is not supported (D1)')
refused(base[-end],          'the end magic is wrong: the file is truncated')
refused(c(base, raw(8)),     'the end magic is wrong')
refused(base[-(17:24)],      'file_size in the trailer does not match the file (D4)')
refused(set(end - 31, 0:1),  'checksum mismatch: the SHA-256 at the end does not match')
refused(set(12, 1),          'the SHA-256 at the end does not match')   # a reserved byte
expect_identical(read_moxi(put(set(12, 1)), verify = FALSE)$sha256, x$sha256)
v <- .Call(C_moxi_r_validate, put(set(12, 1)))
expect_true(grepl('SHA-256', v) && identical(attr(v, 'result'), 'invalid'))
v <- .Call(C_moxi_r_validate, put(set(11, 1)))
expect_true(grepl('version 0.1', v) && identical(attr(v, 'result'), 'unsupported'))
# Files that aren't there: one in the home folder, and a name that isn't UTF-8.
name <- rawToChar(as.raw(c(0xFF, 0x61)))
Encoding(name) <- 'UTF-8'
for (f in c(tempfile('none'), '~/no such folder/none.moxi', name))
  expect_identical(attr(.Call(C_moxi_r_validate, f), 'result'), 'io')
expect_true(grepl('cannot open', .Call(C_moxi_r_validate, tempfile('none'))))

# The directory's block.
bad('directory 0: offset is not a multiple of 8',      s$dir <- function (b) list(bytes = b, offset = 17))
bad('directory 0: lies outside the data area',         s$dir <- function (b) list(bytes = b, offset = 8))
bad('directory 0: lies outside the data area',         s$dir <- function (b) list(bytes = b, stored = length(b) + 8))
bad('gap of 8 or more bytes between the directory',    s$dir <- function (b) list(bytes = c(b, raw(8)), stored = length(b), decoded = length(b)))
bad('directory: CRC-32 mismatch in the block',         s$dir <- function (b) list(bytes = b, crc = 1))
bad('the file decodes to 34359738368 bytes, which exceeds the limit of 17179869184 (D17.2)',
    s$dir <- function (b) list(bytes = b, codec = 1, decoded = 2 ^ 35))
bad('the directory is too short (D6.1)',               s$dir <- function (b) b[1:4])
bad('the table entries run past the directory (D6.1)', s$dir <- function (b) b[1:8])

# The list of tables.
entry <- function (i, ...) { force(i); new <- list(...); function (t) { t[[i]] <- utils::modifyList(t[[i]], new); t } }
extra <- function (...) list(utils::modifyList(list(id = 40, flags = 0, size = 8, count = 0, bytes = raw(0)), list(...)))
bad('table entries are not sorted by id (D6.1)',       s$entries <- function (t) t[c(2, 1, 3:11)])
bad('table 4 does not start at a multiple of 8 (D6.1)', s$entries <- entry('axes', offset = 12))
bad('table 4 runs past the directory (D6.1)',          s$entries <- entry('axes', count = 2 ^ 40))
bad('table 4: unknown flag bits (D1)',                 s$entries <- entry('axes', flags = 3))
bad('table 4 has an invalid record_size 8 (D6.1)',     s$entries <- entry('axes', size = 8))
bad('table 4 has an invalid record_size 20 (D6.1)',    s$entries <- entry('axes', size = 20))
bad('table 1 has an invalid record_size 2 (D6.1)',     s$entries <- entry('names', size = 2, count = 1))
bad('table 4 must have the critical bit set (D6.2)',   s$entries <- entry('axes', flags = 0))
bad('directory tables overlap (D6.1)',                 s$entries <- entry('axes', offset = 8))
bad('table 11 is absent (D6.2)',                       s$entries <- function (t) t[1:10])
bad('not supported by this reader: unknown critical table 40 (D1)', s$more <- extra(flags = 1))
bad('table 40 has an invalid record_size 4 (D6.1)',    s$more <- extra(size = 4))
bad('table 40 has too many records (D6.1)',            s$more <- extra(size = 0, count = 2 ^ 33))

# Names.
bad('NAMES has fewer names than there are records',    s$names <- function (b) raw(0))
for (n in cumsum(lengths(BASE[NAMED])))   # without the last name of each table
  bad('NAMES has fewer names than there are records (D6.3)', s$names <- function (b) b[seq_len(which(b == 0)[[n]] - 1)])
bad('NAMES has more names than there are records',     s$names <- function (b) c(b, raw(1)))

# Blocks. In `s$arrays$cells$data`, the bytes of 1:12.
cells <- BASE$arrays$cells$data
bad('block 9: offset is not a multiple of 8',          s$arrays$cells$data <- list(bytes = cells, offset = 19))
bad('lies outside the data area (D5.1)',               s$arrays$cells$data <- list(bytes = cells, offset = 0))
bad('unknown codec 2 (D1)',                            s$arrays$cells$data <- list(bytes = cells, codec = 2))
bad('unknown filter 3 (D1)',                           s$arrays$cells$data <- list(bytes = cells, filter = 3))
bad('item_size must be 1, 2, 4 or 8 (D5.1)',           s$arrays$cells$data <- list(bytes = cells, filter = 1, item = 3))
bad('item_size must be 1 without a filter (D5.1)',     s$arrays$cells$data <- list(bytes = cells, item = 4))
bad('decoded_size is not a multiple of item_size',     s$arrays$cells$data <- list(bytes = cells, filter = 1, item = 8))
bad('an empty block must be stored empty',             s$arrays$cells$data <- list(bytes = cells, decoded = 0))
bad('stored and decoded sizes differ without a codec', s$arrays$cells$data <- list(bytes = cells, decoded = 13))
bad('blocks overlap at offset 16 (D5.1)',              s$arrays$cells$data <- list(bytes = cells, offset = 16))
bad('gap of 8 or more bytes before offset',            s$arrays$cells$data <- list(bytes = c(cells, raw(20)), stored = 12, decoded = 12))
bad('gap of 8 or more bytes before the directory',     s$arrays$extra      <- arr('uint8', 1, data = list(bytes = raw(20), stored = 1, decoded = 1)))
bad('array 5: CRC-32 mismatch in the block',           s$arrays$cells$data <- list(bytes = cells, crc = 1))

# Arrays that would decode to more than 16 GiB: all together, or one by itself,
# in a file so long that together they may (1024 bytes for each of its own).
claim <- function (type, n) arr(type, 0, length = n, data = list(bytes = raw(1), codec = 1, decoded = n * max(WIDTH[[type]], 1)))
bad('bytes, which exceeds the limit of 17179869184 (D17.2)', for (n in c('a', 'b', 'c')) s$arrays[[n]] <- claim('uint8', 2 ^ 33))
bad('the file decodes to 18446744073709551615 bytes or more, which exceeds', for (n in c('a', 'b')) s$arrays[[n]] <- claim('uint8', 2 ^ 63))
bad('array 26: a block of 17179869185 bytes exceeds the limit of 17179869184 (D17.2)', {
  s$arrays$long  <- arr('uint8', 0, length = 2 ^ 24 + 2 ^ 20, data = raw(2 ^ 24 + 2 ^ 20))
  s$arrays$large <- claim('uint8', 2 ^ 34 + 1)
})

# Compressed and filtered blocks: as the uncompressed one, or refused.
frame <- function (...) list(bytes = zstd(...), decoded = 12, codec = 1)
shuffled <- as.vector(matrix(cells, 6, byrow = TRUE))
steps    <- as.raw(c(1, diff(as.integer(cells))))
for (b in list(
  frame(cells), frame(cells, head = as.raw(c(0, 0))), c(frame(steps), filter = 2),
  list(bytes = shuffled, filter = 1, item = 2) )) {
  y <- BASE
  y$arrays$cells$data <- b
  expect_identical(cell(read_moxi(put(moxi_bytes(y))), 'counts'), cell(x, 'counts'))
}
bad('must be exactly one frame (D5.2)',                s$arrays$cells$data <- frame(cells, tail = raw(1)))
bad('must be exactly one frame (D5.2)',                s$arrays$cells$data <- frame(cells, type = 3))
bad('must be one ordinary frame (D5.2)',               s$arrays$cells$data <- list(bytes = cells, codec = 1))
bad('must be one ordinary frame (D5.2)',               s$arrays$cells$data <- list(
  bytes = c(as.raw(c(0x50, 0x2A, 0x4D, 0x18)), le(4, 4), raw(4)), decoded = 12, codec = 1 ))
bad('the header of a zstd frame is invalid (D5.2)',    s$arrays$cells$data <- frame(cells, head = as.raw(c(0x08, 0))))
bad('must not use a dictionary (D5.2)',                s$arrays$cells$data <- frame(cells, head = as.raw(c(0x01, 0, 7))))
bad('needs a window larger than 2^27 bytes (D5.2)',    s$arrays$cells$data <- frame(cells, head = as.raw(c(0, 18 * 8))))
bad('disagrees with decoded_size (D5.2)',              s$arrays$cells$data <- frame(cells, size = 13))
bad('decoded to the wrong length (D5.2)',              s$arrays$cells$data <- frame(cells[1:9], head = as.raw(c(0, 0))))
bad('zstd: ',                                          s$arrays$cells$data <- frame(c(cells, cells), head = as.raw(c(0, 0))))
bad('zstd: ',                                          s$arrays$cells$data <- frame(cells, type = 2))
bad('zstd: ',                                          s$arrays$cells$data <- frame(cells, head = c(as.raw(0xA4), le(12, 4)), tail = raw(4)))

# Arrays.
bad('array 5: type 0 is never valid (D1)',             s$arrays$cells$type <- 0)
bad('array 5: unknown type 14 (D1)',                   s$arrays$cells$type <- 14)
bad('array 5: unknown logical type 5 (D1)',            s$arrays$cells$logical <- 5)
bad('array 5: unknown flag bits (D1)',                 s$arrays$cells$flags <- 2)
bad('array 5: the ordered flag is for enum arrays',    s$arrays$cells$flags <- 1)
bad('array 5: data_block out of range (D7.1)',         s$arrays$cells$data <- 1000)
bad('array 5: validity_block out of range (D7.1)',     s$arrays$cells$validity <- 1000)
bad('array 0: a string array needs an extra_block',    s$arrays$ids$extra <- 1000)
bad('array 5: extra_block must be NONE',               s$arrays$cells$extra <- 0)
bad('array 12: child_array missing or out of range',   s$arrays$why$child <- 1000)
bad('array 5: child_array must be NONE',               s$arrays$cells$child <- 0)
bad('array 6: enum codes must be uint8, uint16 or',    { s$arrays$values$logical <- 1; s$arrays$values$child <- 'reasons' })
bad('array 5: a date must be int32 (D7.4)',            s$arrays$cells$logical <- 2)
bad('array 5: a datetime must be int64 (D7.4)',        s$arrays$cells$logical <- 3)
bad('array 5: a ref must be uint32 (D7.4)',            s$arrays$cells$logical <- 4)
bad('ref points at an axis that does not exist (D7.4)', { s$arrays$order$logical <- 4; s$arrays$order$param <- 2 })
bad('array 5: logical_param must be zero (D7.1)',      s$arrays$cells$param <- 1)
bad('array 5: null_count exceeds length (D7.3)',       s$arrays$cells$nulls <- 13)
bad('array 5: null_count without a validity block',    s$arrays$cells$nulls <- 1)
bad('array 5: validity block has the wrong size',      s$arrays$cells$validity <- as.raw(255))
bad('array 5: data block has the wrong size for its',  s$arrays$cells$length <- 13)
bad('array 0: data block has the wrong size for its',  s$arrays$ids$length <- 2 ^ 63)
bad('array 25: a list of lists (D7.2)',                s$arrays$list <- arr('list', c(0, 1), child = 'list'))
bad('enum levels must be a string array with nothing', s$arrays$why$child <- 'cells')

# What arrays hold. Checked where the array is read, also with `verify = FALSE`.
for (v in c(TRUE, FALSE)) {
  bad('unused bits of the validity bitmap are set (D2)', s$arrays$age$validity <- as.raw(0xF5), verify = v)
  bad('null_count does not match the validity bitmap',   s$arrays$age$nulls <- 2, verify = v)
  bad('data under missing element 1 is not zero (D7.3)', s$arrays$age$data <- le(1:3, 4), verify = v)
  bad('unused bits of a bool array are set (D2)',        s$arrays$age <- arr('bool', c(NA, 1, NA), data = as.raw(0x0A)), verify = v)
  bad('data under a missing element is not zero (D7.3)', s$arrays$age <- arr('bool', c(NA, 1, NA), data = as.raw(0x03)), verify = v)
  bad('the first offset is not zero (D7.2)',             s$arrays$ids$data <- le(c(1, 2, 4, 6), 8), verify = v)
  bad('offsets decrease at element 1 (D7.2)',            s$arrays$ids$data <- le(c(0, 2, 1, 6), 8), verify = v)
  bad('an offset runs past the end at element 1 (D7.2)', s$arrays$ids$data <- le(c(0, 2, 1e9, 6), 8), verify = v)
  bad('the last offset does not match the data it',     s$arrays$ids$data <- le(c(0, 2, 4, 5), 8), verify = v)
  bad('missing element 2 is not empty (D7.3)',           { s$arrays$genus$data <- le(c(0, 1, 2, 4, 4), 8) }, verify = v)
  bad('element 1 is out of range for its levels (D7.4)', s$arrays$why$data <- as.raw(c(0, 2, 0)), verify = v)
  bad('element 0 is out of range for its axis (D7.4)',   s$arrays$age <- arr('uint32', c(3, NA, 0), logical = 4), verify = v)
}

# Text that isn't UTF-8, and text that is.
text  <- function (...) { b <- as.raw(c(...)); arr('string', c('', 'a', 'a'), data = le(c(0, length(b), length(b), length(b)), 8), extra = b) }
for (b in list(0, 0x80, 0xC1, c(0xC3, 0x28), 0xC3, c(0xE2, 0x28, 0xA1), c(0xE2, 0x82), c(0xE0, 0x9F, 0x80), c(0xED, 0xA0, 0x80),
               c(0xF0, 0x28, 0x8C, 0xBC), c(0xF0, 0x9F, 0x98), c(0xF0, 0x8F, 0x80, 0x80), c(0xF4, 0x90, 0x80, 0x80), 0xF5))
  bad('element 0 is not valid UTF-8 without zero bytes (D2)', { s$arrays$age <- text(b); s$fields[[1]]$reason <- NONE })
b <- c(0x61, 0xC3, 0xA9, 0xE2, 0x82, 0xAC, 0xF0, 0x9F, 0x98, 0x80)
y <- BASE
y$arrays$age         <- text(b)
y$fields[[1]]$reason <- NONE
expect_identical(read_moxi(put(moxi_bytes(y, FALSE)), verify = FALSE)$axes$samples$fields$age, c(intToUtf8(c(0x61, 0xE9, 0x20AC, 0x1F600)), '', ''))

# Axes.
bad('the file has no sample axis (D8.1)',              s$axes <- list())
bad('axis 1: the name is empty',                       s$axes[[2]]$name <- '')
bad('axis 1: the name is not valid UTF-8 (D2)',        s$axes[[2]]$name <- as.raw(0xFF))
bad('axis 1: unknown flags (D8.1)',                    s$axes[[2]]$flags <- 2)
bad('axis 1: unknown flags (D8.1)',                    s$axes[[2]]$flags <- 129)
bad('axis 1: it has more than 2^32 - 2 entries (D8.1)', s$axes[[2]]$length <- 2 ^ 32 - 1)
bad('axis 0 is the sample axis, and has the feature',  s$axes[[1]]$flags <- 1)
bad('ids_array must be a complete string array',       s$axes[[2]]$length <- 5)
bad('ids_array must be a complete string array',       s$axes[[2]]$ids <- 1000)
bad('an axis and another one have the same name, `taxon` (D2.1)',              s$axes[[3]] <- list(name = 'taxon', flags = 0, ids = 'writer', length = 1))
bad('identifiers of axis 0: element 1 is empty',       s$arrays$ids <- arr('string', c('a', '', 'b')))
bad('identifiers of axis 0: two elements are the same', s$arrays$ids <- arr('string', c('a', 'b', 'a')))
bad('enum levels of array 12: two elements are',       s$arrays$reasons <- arr('string', c('a', 'a')))

# Matrices.
bad('matrix 0: the name is empty',                     s$matrices[[1]]$name <- '')
bad('matrix 0: axis out of range (D10.1)',             s$matrices[[1]]$cols <- 2)
bad('matrix 0: elem_type 0 is never valid (D1)',       s$matrices[[1]]$type <- 0)
bad('matrix 0: unknown elem_type 14 (D1)',             s$matrices[[1]]$type <- 14)
bad('matrix 0: elem_type must be bool or a number',    s$matrices[[1]]$type <- 12)
bad('matrix 0: a flag bit is set that must be zero (D10.1)', s$matrices[[1]]$flags <- 8)
bad('matrix 0: a dense matrix has the flag for implicit missing (D10.1)', s$matrices[[1]]$flags <- MISSING)
bad('the values_array of a sparse matrix has a validity bitmap (D10.2)', s$arrays$values <- arr('float64', c(1.5, NA, -1)))
bad('without a map the shape must equal the axis',     s$matrices[[1]]$n_cols <- 5)
bad('a map must be a complete uint32 array of the',    s$matrices[[1]]$row_map <- 'cells')
bad('a symmetric matrix needs the same axis, map and', s$matrices[[1]]$flags <- SYMMETRIC)
bad('a symmetric matrix needs the same axis, map and', s$matrices[[3]]$col_map <- 'order')
bad('its chunks must follow those of the matrix',      s$matrices[[1]]$chunk <- 1)
bad('its chunks must follow those of the matrix',      s$matrices[[3]]$chunks <- 2)
bad('chunks must cover the rows in order',             s$chunks[[1]]$start <- 1)
bad('chunks must cover the rows in order',             s$chunks[[1]]$n <- 0)
bad('chunks must cover the rows in order',             s$chunks[[1]]$n <- 4)
bad('values_array must have the matrix\'s elem_type',  s$chunks[[1]]$values <- 'values')
bad('a dense chunk has only a values_array of the',    s$chunks[[1]]$indices <- 'indices')
bad('offsets_array must be a complete uint64 array',   s$chunks[[2]]$offsets <- 'indices')
bad('indices_array must be a complete uint32 array',   s$chunks[[2]]$indices <- 'offsets')
bad('only a bool matrix may omit values_array (D10.3)', s$chunks[[2]]$values <- NONE)
bad('values and indices differ in length (D10.3)',     s$arrays$indices <- arr('uint32', 0:1))
bad('matrix 0: the chunks do not cover every row',     { s$chunks[[1]]$n <- 2; s$arrays$cells <- arr('uint8', 1:8) })
bad('matrix 0: n_stored does not match the chunks',    s$matrices[[1]]$stored <- 11)
bad('CHUNK has 4 records but the matrices have 3 chunks (D10.1)', s$chunks[[4]] <- s$chunks[[1]])
bad('a matrix and another one have the same name, `counts` (D2.1)',         s$matrices[[2]]$name <- 'counts')
bad('matrix 1: a map value is out of range or',        s$arrays$order <- arr('uint32', c(0, 1, 3)))
bad('matrix 1: a map value is out of range or',        s$arrays$order <- arr('uint32', c(0, 1, 1)))
bad('matrix 0: a map value is out of range or',        { s$arrays$map <- arr('uint32', c(0, 1, 2, 4)); s$matrices[[1]]$col_map <- 'map' })
bad('a map points past the end of its axis (D10.1)',   s$arrays$order <- arr('uint32', c(0, 1, 3)), verify = FALSE)

# Cells of sparse matrices.
for (v in c(TRUE, FALSE)) {
  bad('chunk 0: offsets do not span the entries (D10.3)', s$arrays$offsets <- arr('uint64', c(0, 2, 2, 4)), verify = v)
  bad('chunk 0: offsets decrease or overrun (D10.3)',    s$arrays$offsets <- arr('uint64', c(0, 2, 1, 3)), verify = v)
  bad('out of range or out of order in row 0 (D10.3)',   s$arrays$indices <- arr('uint32', c(0, 4, 1)), verify = v)
  bad('out of range or out of order in row 0 (D10.3)',   s$arrays$indices <- arr('uint32', c(3, 0, 1)), verify = v)
  bad('a cell above the diagonal is stored in row 0 (D10.2)', {
    s$matrices[[2]] <- utils::modifyList(s$matrices[[2]], list(cols = 0, col_map = 'order', n_cols = 3, flags = SPARSE + SYMMETRIC))
    s$arrays$indices <- arr('uint32', c(0, 2, 1))
  }, verify = v)
}

# Sizes that no file holds. Opening the file finds those that overflow; the
# others are too large for R.
big <- function (..., row_map = 'map', col_map = 'map')
  list(utils::modifyList(BASE$matrices[[1]], list(row_map = row_map, col_map = col_map, ...)))
bad('matrix 0, chunk 0: size overflow', {
  s$arrays$map <- claim('uint32', 2 ^ 61)
  s$matrices   <- big(n_rows = 2 ^ 61, n_cols = 2 ^ 61)
  s$chunks     <- list(list(start = 0, n = 2 ^ 61, values = 'cells', indices = NONE, offsets = NONE))
})
bad('matrix 0, chunk 1: size overflow', {
  s$arrays$map <- claim('uint32', 2 ^ 61)
  s$arrays$row <- arr('uint8', 1)
  s$matrices   <- big(n_rows = 2 ^ 61, n_cols = 2 ^ 61, cols = 0, flags = SYMMETRIC, chunks = 2)
  s$chunks     <- list(list(start = 0, n = 1, values = 'row',             indices = NONE, offsets = NONE),
                       list(start = 1, n = 2 ^ 60, values = 'cells', indices = NONE, offsets = NONE))
})
bad('matrix 0: size overflow', {
  s$arrays$map <- arr('uint32', 0:7)
  s$arrays$two <- arr('uint64', c(0, 0))
  s$arrays$all <- claim('uint32', 2 ^ 61)
  s$matrices   <- big(n_rows = 8, n_cols = 8, type = 1, flags = SPARSE, chunks = 8)
  s$chunks     <- lapply(0:7, function (i) list(start = i, n = 1, values = NONE, indices = 'all', offsets = 'two'))
})
for (n in 2 ^ c(30, 31)) {
  put(changed(quote({
    s$arrays$rows <- claim('uint32', n)
    s$arrays$cols <- claim('uint32', 2 ^ 23)
    s$arrays$off  <- claim('uint64', n + 1)
    s$arrays$idx  <- arr('uint32', numeric(0))
    s$arrays$val  <- arr('uint8', numeric(0))
    s$matrices    <- big(n_rows = n, n_cols = 2 ^ 23, row_map = 'rows', col_map = 'cols', type = 6, flags = SPARSE, stored = 0)
    s$chunks      <- list(list(start = 0, n = n, values = 'val', indices = 'idx', offsets = 'off'))
    if (n == 2 ^ 31) {   # as dense, without columns: the offsets would be beyond the limit
      s$arrays$off  <- NULL
      s$arrays$cols <- arr('uint32', numeric(0))
      s$matrices[[1]] <- utils::modifyList(s$matrices[[1]], list(n_cols = 0, flags = 0))
      s$chunks[[1]]   <- list(start = 0, n = n, values = 'val', indices = NONE, offsets = NONE)
    }
    s$fields      <- s$fields[-5]
  })))
  expect_error(.Call(C_moxi_r_matrix, tmp, 0L, 0L), class = 'moxi_limit',
               if (n == 2 ^ 31) 'more rows or columns than R allows' else 'more cells than R allows')
}

# Fields.
bad('field 0: the name is empty',                      s$fields[[1]]$name <- '')
bad('field 0: array out of range (D9.1)',              s$fields[[1]]$array <- 1000)
bad('field 5: a history field has owner 0 (D9.2)',     s$fields[[6]]$owner <- 1)
bad('field 5: unknown owner code 9 (D1)',              s$fields[[6]]$on <- 9)
bad('field 0: owner code 0 cannot own fields (D9.2)',  s$fields[[1]]$on <- 0)
bad('field 4: owner out of range (D9.2)',              s$fields[[5]]$owner <- 3)
bad('field 4: owner out of range (D9.2)',              { s$fields[[5]]$owner <- 3; s$fields[[5]]$on <- 7 })
bad('field 3: owner out of range (D9.2)',              s$fields[[4]]$owner <- 2)
bad('field 0: its length differs from its owner\'s',   s$fields[[1]]$array <- 'cells')
bad('field 4: its length differs from its owner\'s',   s$fields[[5]]$on <- 7)
bad('reason_array must be an enum array of the same',  s$fields[[1]]$reason <- 'age')
bad('the FIELD table is not sorted by owner (D9.3)',   s$fields <- s$fields[c(2:4, 1, 5, 6)])
bad('two fields of one owner have the same name',      s$fields[[3]]$name <- 'phylum')
bad('two fields of one owner have the same name',      s$fields[[3]]$name <- 'PHYLUM')
bad('both a value and a reason for missing it (D9.4)', s$arrays$why <- arr('uint8', c(1, NA, NA), logical = 1, child = 'reasons'))
bad('must be a date or datetime (D15.3)',              s$arrays$day$logical <- 0)
bad('`run_date` both as an attribute and as a field',  { s$arrays$when <- arr('int32', 1, logical = 2); s$attrs[[4]] <- list(name = 'run_date', on = 3, flags = 1, array = 'when') })

# Trees.
bad('tree 0: the name is empty',                       s$trees[[1]]$name <- '')
bad('tree 0: axis out of range (D11.1)',               s$trees[[1]]$axis <- 2)
bad('tree 0: unknown flag bits (D1)',                  s$trees[[1]]$flags <- 2)
bad('tree 0: n_nodes is less than the axis length',    s$trees[[1]]$nodes <- 3)
bad('tree 0: it has more than 2^32 - 2 nodes (D11.2)', s$trees[[1]]$nodes <- 2 ^ 32 - 1)
bad('parent_array must be a complete uint32 array',    s$trees[[1]]$parent <- 'cells')
bad('length_array must be a float64 array of n_nodes', s$trees[[1]]$length <- 'support')
bad('label_array must be a string array, one per',     s$trees[[1]]$label <- 'ids')
bad('support_array must be a float64 array, one per',  s$trees[[1]]$support <- 'length')

# Axes, matrices, trees and hierarchies have one set of names, whatever the letter case.
bad('a tree and another one have the same name, `phylogeny` (D2.1)', s$trees[[2]] <- s$trees[[1]])
bad('an axis and a matrix have the same name, `taxon` (D2.1)',       s$matrices[[1]]$name <- 'taxon')
bad('an axis and a tree have the same name but for letter case, `taxon` (D2.1)', s$trees[[1]]$name <- 'Taxon')
bad('a tree is called `SAMPLE`, and only axis 0 can be called',      s$trees[[1]]$name <- 'SAMPLE')
bad('a tree is called `counts_attached_rows`, which stands for the rows of the matrix `counts` (D2.1)', s$trees[[1]]$name <- 'counts_attached_rows')
bad('tip 3 is not in the tree but has a branch',       s$arrays$length <- arr('float64', c(1, 1, 2, 1, 1, NA)))
for (v in c(TRUE, FALSE)) {
  bad('internal node 4 has no parent and is not the root (D11.2)', s$arrays$parent <- arr('uint32', c(4, 4, 5, ROOT, ROOT, ROOT)), verify = v)
  for (p in list(c(1, 4, 5, ROOT, 5, ROOT), c(6, 4, 5, ROOT, 5, ROOT)))
    bad('the parent of node 0 is not an internal node that comes after it (D11.2)', s$arrays$parent <- arr('uint32', p), verify = v)
  bad('the parent of node 4 is not an internal node that comes after it (D11.2)', s$arrays$parent <- arr('uint32', c(4, 4, 5, ROOT, 4, ROOT)), verify = v)
  bad('internal node 4 has no children (D11.2)',         s$arrays$parent <- arr('uint32', c(5, 5, 5, ROOT, 5, ROOT)), verify = v)
}

# Hierarchies.
bad('hierarchy 0: the name is empty',                  s$hierarchies[[1]]$name <- '')
bad('hierarchy 0: axis out of range (D12)',            s$hierarchies[[1]]$axis <- 2)
bad('hierarchy 0: it has no levels (D12)',             s$hierarchies[[1]]$levels <- 0)
bad('its levels must follow those of the hierarchy',   s$hierarchies[[1]]$level <- 1)
bad('LEVEL has 3 records but the hierarchies have 2 levels (D12)', s$levels[[3]] <- list(field = 2, confidence = NONE))
bad('hierarchy 0, level 0: field out of range (D12)',  s$levels[[1]]$field <- 6)
bad('level 0: the field belongs to another owner',     s$levels[[1]]$field <- 0)
bad('level 0: a level must be a string or enum field', s$levels[[1]]$field <- 3)
bad('level 1: confidence_field out of range (D12)',    s$levels[[2]]$confidence <- 6)
bad('level 1: confidence_field must be a numeric',     s$levels[[2]]$confidence <- 1)
bad('a field appears twice in one hierarchy (D12)',    s$levels[[2]]$field <- 1)
bad('a hierarchy and another one have the same name',  { s$hierarchies[[2]] <- list(name = 'taxonomy', axis = 1, level = 2, levels = 1); s$levels[[3]] <- list(field = 1, confidence = NONE) })
bad('level 1: a present value is an empty string',     s$arrays$genus <- arr('string', c('G1', '', NA, NA)))

# Attributes.
bad('attribute 2: owner code 6 cannot own attributes', s$attrs[[3]]$on <- 6)
bad('attribute 2: unknown owner code 9 (D1)',          s$attrs[[3]]$on <- 9)
kinds <- c('file', 'axis', 'field', 'matrix', 'tree', 'hierarchy')
for (i in 0:5) bad(paste('attribute 3: its', kinds[[i + 1]], 'owner is out of range (D13)'),
                   s$attrs[[4]] <- list(name = 'x', on = i, owner = 100, array = 'ids'))
bad('attribute 0: unknown flag bits (D1)',             s$attrs[[1]]$flags <- 2)
bad('attribute 0: array out of range (D13)',           s$attrs[[1]]$array <- 1000)
bad('attribute 0: a scalar value must have length 1',  s$attrs[[1]]$array <- 'ids')
bad('attribute 0: the key is empty (D13)',              s$attrs[[1]]$name <- '')
for (b in c(0x01, 0x09, 0x0A, 0x1F, 0x7F))
  bad('attribute 0: the key has a control character (D13)', s$attrs[[1]]$name <- as.raw(c(0x61, b, 0x62)))
bad('attribute 0: the key is not valid UTF-8 (D2)',    s$attrs[[1]]$name <- as.raw(c(0x61, 0xFF)))
# Any other text is a user's own, whatever the format's own keys look like.
for (key in list('Title', '1a', 'a:', ':a', 'a:b:c', '_a', ' ', 'pH (water)', 'default_x', '\\', as.raw(c(0xC2, 0x80)), as.raw(c(0xF0, 0x9F, 0x98, 0x80)))) {
  y <- BASE
  y$attrs <- c(y$attrs, list(list(name = key, on = 1, owner = 0, flags = 1, array = 'mine')))
  y$arrays$mine <- arr('string', 'x')
  y <- read_moxi(put(moxi_bytes(y)))$axes$samples$attributes
  expect_identical(unname(y), list('x'))
  expect_identical(charToRaw(enc2utf8(names(y))), if (is.raw(key)) key else charToRaw(key))
}
bad('attribute 1: the ATTR table is not sorted (D13)',  s$attrs <- s$attrs[c(2, 1, 3)])
bad('attribute 4: the ATTR table is not sorted (D13)',  s$attrs[4:5] <- list(list(name = 'x:a', on = 1, owner = 1, array = 'ids'), list(name = 'x:a', on = 1, owner = 0, array = 'ids')))
bad('attribute 1: the key is repeated for one owner',  s$attrs <- s$attrs[c(1, 1, 2, 3)])
bad('the file has no `file_writer` attribute (D15.1)', s$attrs <- s$attrs[-2])
bad('the file has no `file_written` attribute (D15.1)', s$attrs <- s$attrs[-3])
bad('`file_writer` is a missing value (D15.1)',        s$arrays$writer <- arr('string', NA))
bad('`file_written` is a missing value (D15.1)',       s$arrays$written <- arr('int64', NA, logical = 3))
bad('`file_writer` is empty (D15.1)',                  s$arrays$writer <- arr('string', ''))
bad('`identifier` is empty (D15.4)',                   { s$arrays$blank <- arr('string', ''); s$attrs[[4]] <- list(name = 'identifier', on = 0, flags = 1, array = 'blank') })
bad('names a matrix that does not exist (D15.2)',      s$arrays$default <- arr('string', 'none'))
bad('the `default` attribute is a missing value',       s$arrays$default <- arr('string', NA))

# A key that the format registers for this kind of owner has its type, one value or a sequence as listed,
# when the value is missing, too (D13.1). On other owners, and in other letters, it is the user's own.
typed <- function (key, on, array, flags = 1, owner = 0) list(name = key, on = on, owner = owner, flags = flags, array = array)
bad('`default` of the file must be one string, and is a sequence of type string (D13.1)',     s$attrs[[1]]$flags <- 0)
bad('`file_writer` of the file must be one string, and is a sequence of type string (D13.1)', s$attrs[[2]]$flags <- 0)
bad('`file_written` of the file must be one datetime, and is one value of type string (D13.1)', s$attrs[[3]]$array <- 'writer')
wrong <- function (message, on, key, array, flags = 1) refused(changed(bquote({
  s$arrays$own <- .(array)
  s$attrs      <- if (.(on) == 0 && .(key) < 'default') c(list(typed(.(key), 0, 'own', .(flags))), s$attrs) else c(s$attrs, list(typed(.(key), .(on), 'own', .(flags))))
})), paste0('`', key, '` of ', message, ' (D13.1)'))
wrong('the file must be one string, and is one value of type float64',           0, 'title', arr('float64', 1))
wrong('the file must be one string, and is a sequence of type string',           0, 'title', arr('string', 'A'), 0)
wrong('the file must be one string, and is one value of type bool',              0, 'title', arr('bool', NA))
wrong('the file must be one string, and is one value of type date',              0, 'title', arr('int32', 1, logical = 2))
wrong('the file must be a sequence of strings, and is one value of type string', 0, 'data_owner', arr('string', 'A'))
wrong('axis 0 must be one string, and is one value of type int8',                1, 'feature_type', arr('int8', 1))
wrong('field 0 must be one string, and is one value of type float64',            2, 'unit', arr('float64', 1))
wrong('matrix 0 must be one number, and is one value of type string',            3, 'depth', arr('string', '1000'))
wrong('matrix 0 must be one date or datetime, and is one value of type string',  3, 'run_date', arr('string', '2026-01-01'))
wrong('tree 0 must be one string, and is one value of type int8',                4, 'source', arr('int8', 1))
wrong('hierarchy 0 must be one string, and is one value of type float64',        5, 'version', arr('float64', 138.1))
y <- good({
  s$arrays$a <- arr('float64', 1)
  s$arrays$b <- arr('int8', 2)
  s$arrays$c <- arr('string', NA)
  s$attrs <- c(s$attrs, list(typed('title', 0, 'c'), typed('Unit', 2, 'a'), typed('title', 3, 'b')))
})
expect_identical(y$attributes$title, NA_character_)
expect_identical(y$axes$samples$field_info$age$attributes, list(Unit = 1))
expect_identical(y$matrices$counts$attributes, list(title = 2L))

# So has a column of the history with a registered name (D14).
steps <- function (change) bquote({
  s$fields[[6]]$name <- .(change[[1L]])
  s$arrays$tools     <- .(change[[2L]])
  .(change[[3L]])
})
bad_step <- function (message, name, array, more = NULL) refused(changed(steps(list(name, array, more))), message)
bad_step('`version` of the history must have the type string, and has the type float64 (D14)',        'version', arr('float64', 1:2))
bad_step('`time` of the history must have the type datetime, and has the type string (D14)',          'time', arr('string', c('a', 'b')))
bad_step('`duration` of the history must have the type number, and has the type string (D14)',        'duration', arr('string', c('a', 'b')))
bad_step('`citations` of the history must have the type list of string, and has the type string (D14)', 'citations', arr('string', c('a', 'b')))
bad_step('the history has a column `Version`, which is the registered name `version` but for letter case (D14)', 'Version', arr('float64', 1:2))
y <- read_moxi(put(changed(steps(list('Versions', arr('float64', 1:2), NULL)), TRUE)))
expect_identical(y$history, data.frame(Versions = c(1, 2)))

# Everything has one use.
bad('array 7: it has a block that is used before (D7.1)',      s$arrays$indices$data <- 9)
bad('array 15: it has an array that is used elsewhere (D7.1)', s$arrays$phylum$child <- 'reasons')
bad('axis 1: it has an array that is used elsewhere (D7.1)',   s$arrays$phylum$child <- 'taxa')
bad('field 5: it has an array that is used elsewhere (D7.1)',  { s$fields[[6]]$name <- 'x'; s$fields[[6]]$array <- 'age' })
bad('matrix 2: it has an array that is used elsewhere (D7.1)', s$matrices[[3]][c('row_map', 'col_map')] <- 'order')
bad('chunk 1: it has an array that is used elsewhere (D7.1)',  s$chunks[[2]]$indices <- 'order2')
bad('tree 1: it has an array that is used elsewhere (D7.1)',   s$trees[[2]] <- utils::modifyList(s$trees[[1]], list(name = 'other')))
bad('attribute 3: it has an array that is used elsewhere (D7.1)', s$attrs[[4]] <- list(name = 'x:a', on = 1, owner = 0, array = 'tools'))



# Errors by class, whatever their messages say. ====

# What the C code says of the file is an input error, a lack of memory isn't,
# and the rest passes as it is: other errors of the C code, and R's own.
kind <- function (class) {
  e <- simpleError('out of memory')
  if (!is.null(class)) class(e) <- c(class, 'moxi_error', class(e))
  got <- tryCatch(moxi_try('a.moxi', stop(e)), error = identity)
  if (identical(got, e)) 'as it is' else class(got)[[1L]]
}
for (class in c('moxi_invalid', 'moxi_unsupported', 'moxi_limit', 'moxi_io'))
  expect_identical(kind(class), 'mieco_input_error', info = class)
expect_identical(kind('moxi_memory'), 'mieco_error')
expect_identical(kind('moxi_usage'), 'as it is')
expect_identical(kind(NULL), 'as it is')
for (m in c('cannot allocate vector of size 8.0 Gb', 'vector memory limit of 16.0 Gb reached, see mem.maxVSize()')) {
  e <- tryCatch(moxi_try('a.moxi', stop(m)), error = identity)
  expect_identical(class(e), c('simpleError', 'error', 'condition'), info = m)
  expect_identical(conditionMessage(e), m)
}

# So does an interrupt.
e <- tryCatch(moxi_try('a.moxi', stop(structure(class = c('interrupt', 'condition'), list(message = '', call = NULL)))), interrupt = identity)
expect_identical(class(e), c('interrupt', 'condition'))

# A bad file whose name speaks of memory.
tmp2 <- file.path(tempdir(), 'cannot allocate, out of memory.moxi')
writeBin(charToRaw('{"id": null}'), tmp2)
e <- tryCatch(read_moxi(tmp2), error = identity)
expect_identical(class(e)[[1L]], 'mieco_input_error')
expect_true(grepl('out of memory.moxi"): the file is not a valid moxi file: too short', conditionMessage(e), fixed = TRUE))

unlink(c(tmp, tmp2))
