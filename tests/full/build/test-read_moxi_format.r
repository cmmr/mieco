# read_moxi(), on moxi files that this test writes itself, byte by byte: the
# parts of the format that the moxi package never writes, and files that break
# each of its rules. The numbers in brackets in the messages are the sections
# of the specification (github.com/cmmr/moxi, spec/moxi-format.md).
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

# The CRC-32 of some bytes: gzip files end with it.
crc32 <- function (bytes) {
  if (!length(bytes)) return (0)
  tmp <- tempfile()
  on.exit(unlink(tmp))
  con <- gzfile(tmp, 'wb', compression = 1)
  writeBin(bytes, con)
  close(con)
  gz <- readBin(tmp, 'raw', file.size(tmp))
  sum(as.integer(gz[length(gz) - 7:4]) * 256 ^ (0:3))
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

# The tables, and the width of each member of their records.
TYPES  <- c('bool', 'int8', 'int16', 'int32', 'int64', 'uint8', 'uint16', 'uint32', 'uint64', 'float32', 'float64', 'string', 'list')
WIDTH  <- c(bool = 0, int8 = 1, int16 = 2, int32 = 4, int64 = 8, uint8 = 1, uint16 = 2, uint32 = 4, uint64 = 8, list = 8)
TABLES <- list(
  strings     = NULL,
  blocks      = c(offset = 8, stored = 8, decoded = 8, crc = 4, codec = 1, filter = 1, item = 1, reserved = 1),
  arrays      = c(type = 1, logical = 1, flags = 2, validity = 4, data = 4, extra = 4, child = 4, param = 4, length = 8, nulls = 8),
  axes        = c(name = 0, role = 1, reserved = 3, ids = 4, length = 8),
  fields      = c(name = 0, on = 1, reserved = 3, owner = 4, array = 4, reason = 4),
  matrices    = c(name = 0, rows = 4, cols = 4, row_map = 4, col_map = 4, n_rows = 8, n_cols = 8, stored = 8,
                  chunk = 4, chunks = 4, type = 1, layout = 1, flags = 2, reserved = 4),
  chunks      = c(start = 8, n = 8, values = 4, indices = 4, offsets = 4, reserved = 4),
  trees       = c(name = 0, axis = 4, flags = 4, nodes = 8, parent = 4, length = 4, label = 4, support = 4),
  hierarchies = c(name = 0, axis = 4, level = 4, levels = 4, reserved = 4),
  levels      = c(field = 4, confidence = 4),
  attrs       = c(name = 0, on = 1, flags = 1, reserved = 2, owner = 4, array = 4, reserved2 = 4) )
NONE <- NA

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
# its number. `s$dir` makes the directory's block of its bytes, `s$more` has
# further tables, `s$entries` changes the list of tables, and `s$pad` makes the
# records of a table longer.
moxi_bytes <- function (s, hash = TRUE) {

  file   <- c(as.raw(c(0x89, 0x4D, 0x4F, 0x58, 0x49, 0x0D, 0x0A, 0x1A, 0x0A)), le(c(0, 1), 1), raw(5))
  block  <- function (b) {
    if (is.raw(b)) b <- list(bytes = b)
    at   <- length(file)
    file <<- pad8(c(file, b$bytes))
    n    <- length(b$bytes)
    utils::modifyList(list(offset = at, stored = n, decoded = n, crc = crc32(b$bytes), item = 1), b[names(b) != 'bytes'])
  }
  # The bytes of the records of one table.
  strings <- raw(0)
  encode  <- function (records, layout) {
    column <- function (m) {
      v <- lapply(records, `[[`, m)
      if (m == 'name') matrix(vapply(v, function (v) {
        if (is.numeric(v)) return (le(v, 4))
        if (is.character(v)) v <- charToRaw(v)
        at <- length(strings)
        strings <<- c(strings, v)
        le(c(at, length(v)), 4)
      }, raw(8)), 8L)
      else matrix(le(vapply(v, function (v) {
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
    list(id = match(t, names(TABLES)), flags = 1, size = sum(layout) + 8 * ('name' %in% names(layout)) + longer,
         count = length(s[[t]]), bytes = as.vector(bytes))
  })
  tables <- c(list(list(id = 1, flags = 1, size = 1, count = length(strings), bytes = strings)), tables, s$more)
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

  file <- c(file, encode(list(dir), TABLES$blocks), le(length(file) + 80, 8), raw(32), as.raw(0x89), charToRaw('MOXIEND'))
  if (hash) file[length(file) - 39:8] <- sha256(file)
  file
}

tmp <- tempfile(fileext = '.moxi')
put <- function (bytes) { writeBin(bytes, tmp); tmp }

# Three samples, four taxa, and a record of every kind.
BASE <- list(
  arrays = list(
    ids     = arr('string',  c('s1', 's2', 's3')),
    taxa    = arr('string',  c('t1', 't2', 't3', 't4')),
    default = arr('string',  'counts'),
    writer  = arr('string',  'test'),
    written = arr('int64',   1e15, logical = 3),
    cells   = arr('uint8',   1:12),
    values  = arr('float64', c(1.5, NA, -1)),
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
    parent  = arr('uint32',  c(4, 4, 5, 6, 5, 6)),
    length  = arr('float64', c(1, 1, 2, NA, 1, NA)),
    label   = arr('string',  c('ab', NA)),
    support = arr('float32', c(0.5, NA)) ),
  axes = list(
    list(name = 'sample', role = 1, ids = 'ids',  length = 3),
    list(name = 'taxon',  role = 2, ids = 'taxa', length = 4) ),
  fields = list(
    list(name = 'age',      on = 1, owner = 0, array = 'age', reason = 'why'),
    list(name = 'phylum',   on = 1, owner = 1, array = 'phylum', reason = NONE),
    list(name = 'genus',    on = 1, owner = 1, array = 'genus',  reason = NONE),
    list(name = 'sure',     on = 1, owner = 1, array = 'sure',   reason = NONE),
    list(name = 'run_date', on = 6, owner = 0, array = 'day',    reason = NONE),
    list(name = 'tool',     on = 8, owner = 0, array = 'tools',  reason = NONE) ),
  matrices = list(
    list(name = 'counts', rows = 0, cols = 1, row_map = NONE, col_map = NONE, n_rows = 3, n_cols = 4, stored = 12,
         chunk = 0, chunks = 1, type = 6, layout = 1),
    list(name = 'sparse', rows = 0, cols = 1, row_map = 'order', col_map = NONE, n_rows = 3, n_cols = 4, stored = 3,
         chunk = 1, chunks = 1, type = 11, layout = 2),
    list(name = 'distance', rows = 0, cols = 0, row_map = 'order', col_map = 'order', n_rows = 3, n_cols = 3, stored = 6,
         chunk = 2, chunks = 1, type = 3, layout = 1, flags = 1) ),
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

# The file must be refused with an input error that says `message`.
refused <- function (bytes, message, ...) {
  e  <- tryCatch(read_moxi(put(bytes), ...), error = identity)
  ok <- inherits(e, 'mieco_input_error') && identical(e$arg, 'file') && grepl(message, conditionMessage(e), fixed = TRUE)
  expect_true(ok, info = paste0(message, '\n  is not in\n', if (inherits(e, 'error')) conditionMessage(e) else 'a result'))
}
bad <- function (message, change, ...) refused(changed(substitute(change)), message, ...)



# The file as it is. ====

x    <- good()
ids  <- list(c('s1', 's2', 's3'), c('t1', 't2', 't3', 't4'))
cell <- function (x, name) x$matrices[[name]]$values
expect_identical(x$attributes, list(default = 'counts', file_writer = 'test', file_written = as.POSIXct(1e9, origin = '1970-01-01', tz = 'UTC')))
expect_identical(x$axes$sample$fields$age, structure(c(30L, NA, 50L), moxi_type = 'int32'))
expect_identical(x$axes$sample$field_info, list(age = list(reason = factor(c(NA, 'not asked', NA), levels = c('lost', 'not asked')))))
expect_identical(cell(x, 'counts'), matrix(1:12, 3, byrow = TRUE, dimnames = ids))
expect_identical(x$matrices$counts$row_fields$run_date, as.Date(c('1970-01-02', '1970-01-03', '1970-01-04')))
expect_identical(cell(x, 'sparse'), rbind(s3 = c(t1 = 1.5, t2 = 0, t3 = 0, t4 = NA), s1 = 0, s2 = c(0, -1, 0, 0)))
expect_identical(cell(x, 'distance'), matrix(
  c(0L, 1L, -2L,  1L, 0L, 3L,  -2L, 3L, NA), 3, dimnames = list(c('s3', 's1', 's2'), c('s3', 's1', 's2')) ))
expect_identical(moxi_part(x, 'tree')$tip.label, c('t1', 't2', 't3'))
expect_identical(moxi_part(x, 'tree')$node.label, c('', 'ab'))
expect_identical(x$history, data.frame(tool = c('a', 'b'), stringsAsFactors = FALSE))
expect_identical(read_moxi(tmp, verify = FALSE), x)

# The other forms that the C code has: the transposed matrix, and what is
# wrong with a file as text, NULL for nothing.
for (i in 0:2) expect_identical(
  .Call(C_moxi_r_matrix, tmp, i, 1L), t(.Call(C_moxi_r_matrix, tmp, i, 0L)), info = i)
expect_null(.Call(C_moxi_r_validate, tmp))
expect_error(.Call(C_moxi_r_matrix, tmp, 3L, 0L), 'no such matrix')
expect_error(.Call(C_moxi_r_matrix, tmp, 0L, 3L), 'form must be 0, 1 or 2')
expect_error(.Call(C_moxi_r_validate, NA_character_), 'must be one string')
expect_identical(vapply(.Call(C_moxi_directory, tmp, TRUE, 0L)$axes, `[[`, '', 'name'), c('sample', 'taxon'))



# What the format allows and the moxi package doesn't write. ====

# Records longer than this version's, a table that a later version might
# add, one empty matrix without chunks, and numbers in the widest types.
y <- good({
  s$pad  <- list(arrays = 8, axes = 16, matrices = 8, attrs = 8)
  s$more <- list(list(id = 40, flags = 0, size = 5, count = 1, bytes = raw(5)))
})
expect_identical(y[names(y) != 'sha256'], x[names(x) != 'sha256'])

y <- good({
  s$arrays$none  <- arr('string', character(0))
  s$arrays$order <- arr('uint64', c(2, 0, 1))
  s$axes[[3]]    <- list(name = 'nothing', role = 3, ids = 'none', length = 0)
  s$matrices[[4]] <- list(name = 'empty', rows = 2, cols = 1, row_map = NONE, col_map = NONE, n_rows = 0, n_cols = 4, stored = 0,
                          chunk = 3, chunks = 0, type = 8, layout = 2)
  s$arrays$parent <- arr('uint64', c(4, 4, 5, 6, 5, 6))
})
expect_identical(y$matrices[c('sparse', 'distance')], x$matrices[c('sparse', 'distance')])
expect_identical(cell(y, 'empty'), matrix(0, 0, 4, dimnames = list(NULL, ids[[2]])))
expect_identical(y$trees$phylogeny$parent, structure(x$trees$phylogeny$parent, moxi_type = 'uint64'))
expect_identical(moxi_part(y, 'tree'), moxi_part(x, 'tree'))
if (requireNamespace('Matrix', quietly = TRUE)) {
  y <- read_moxi(tmp, 'sparse', sparse = TRUE)
  expect_identical(as.matrix(cell(y, 'sparse')), cell(x, 'sparse'))
  expect_identical(dim(cell(y, 'empty')), c(0L, 4L))
}

# Levels that no hierarchy uses: moxi's own check of the file would read
# outside of its arrays, or crash, when they aren't fields of text.
y <- good(s$levels[[3]] <- list(field = 2, confidence = NONE))
expect_identical(y$hierarchies, x$hierarchies)
for (f in c(4e9, 0)) {
  bad('has levels of no hierarchy, which are not fields of text (12)', s$levels[[3]] <- list(field = f, confidence = NONE))
  expect_identical(read_moxi(tmp, verify = FALSE)$hierarchies, x$hierarchies)
}

# A dataset of samples only.
y <- good(s <- list(arrays = s$arrays, axes = s$axes[1], attrs = s$attrs[-1]))
expect_identical(lengths(unclass(y)[c('axes', 'matrices', 'trees', 'hierarchies', 'history')]),
                 c(axes = 1L, matrices = 0L, trees = 0L, hierarchies = 0L, history = 0L))
expect_identical(utils::capture.output(print(y))[-(1:3)], c('axes:', '  sample  sample  3 entries, 0 fields'))
expect_error(read_moxi(tmp, 'counts'), '`file` has no matrix "counts". It has none.', class = 'mieco_input_error')
expect_error(bray(y), 'without matrices', class = 'mieco_input_error')

# A tree with none of the taxa.
y <- good({
  s$arrays$parent <- arr('uint32', rep(4, 4))
  s$trees <- list(list(name = 'phylogeny', axis = 1, nodes = 4, parent = 'parent', length = NONE, label = NONE, support = NONE))
})
expect_identical(y$trees$phylogeny[c('rooted', 'parent')], list(rooted = FALSE, parent = rep(NA_integer_, 4)))
expect_null(moxi_part(y, 'tree'))
expect_error(faith(ex_counts, tree = y), 'has no tree of its features', class = 'mieco_input_error')

# Numbers at the ends of their types: -2^31 is R's NA, and doubles hold whole
# numbers only up to 2^53.
wide <- quote({
  s$arrays$age   <- arr('int32',  c(-2 ^ 31, NA, 70000))
  s$arrays$large <- arr('int64',  c(2 ^ 60, NA, -5))
  s$arrays$count <- arr('int32',  c(70000, 0, 1))
  s$arrays$match <- arr('uint64', c(2, NA, 0), logical = 4)
  s$fields <- c(s$fields[1], lapply(c('large', 'count', 'match'), function (n)
    list(name = n, on = 1, owner = 0, array = n, reason = NONE)), s$fields[-1])
  s$levels <- list(list(field = 4, confidence = NONE), list(field = 5, confidence = 6))

  s$arrays$none <- arr('string', character(0))
  s$axes[[3]]   <- list(name = 'nothing', role = 3, ids = 'none', length = 0)
  s$arrays$a1   <- arr('int32', c(1:7, NA))
  s$arrays$a2   <- arr('int32', c(-2 ^ 31, NA, 0, 5))
  s$arrays$b    <- arr('int32', c(-2 ^ 31, NA, 7))
  s$arrays$void <- arr('int32', numeric(0))
  s$arrays$huge <- arr('uint64', c(2 ^ 60, NA, 7))
  to <- function (name, chunk, chunks, type, layout, stored) list(
    name = name, rows = 0, cols = 1, row_map = NONE, col_map = NONE, n_rows = 3, n_cols = 4, stored = stored,
    chunk = chunk, chunks = chunks, type = type, layout = layout)
  s$matrices[4:7] <- list(
    to('dense32', 3, 2, 4, 1, 12), to('sparse32', 5, 1, 4, 2, 3), to('huge', 6, 1, 9, 2, 3),
    utils::modifyList(to('void', 7, 1, 4, 1, 0), list(cols = 2, n_cols = 0)) )
  s$chunks[4:8] <- list(
    list(start = 0, n = 2, values = 'a1',   indices = NONE,      offsets = NONE),
    list(start = 2, n = 1, values = 'a2',   indices = NONE,      offsets = NONE),
    list(start = 0, n = 3, values = 'b',    indices = 'indices', offsets = 'offsets'),
    list(start = 0, n = 3, values = 'huge', indices = 'indices', offsets = 'offsets'),
    list(start = 0, n = 3, values = 'void', indices = NONE,      offsets = NONE) )
})
rounded <- 'may have rounded them'
expect_warning(y <- read_moxi(put(changed(wide, TRUE))), rounded)
y <- suppressWarnings(read_moxi(tmp, verify = FALSE))
expect_identical(y$axes$sample$fields$age,   structure(c(-2 ^ 31, NA, 70000), moxi_type = 'int32'))
expect_identical(y$axes$sample$fields$large, structure(c(2 ^ 60, NA, -5), moxi_type = 'int64'))
expect_identical(y$axes$sample$fields$count, structure(c(70000L, 0L, 1L), moxi_type = 'int32'))
expect_identical(y$axes$sample$fields$match, structure(c(3L, NA, 1L), moxi_ref = 'sample', moxi_type = 'uint64'))
expect_identical(sample_data(y)$match, c('s3', NA, 's1'))
expect_identical(cell(y, 'dense32'), matrix(c(1:7, NA, -2 ^ 31, NA, 0, 5), 3, byrow = TRUE, dimnames = ids))
expect_identical(cell(y, 'sparse32'), matrix(c(-2 ^ 31, 0, 0, NA, 0, 0, 0, 0, 0, 7, 0, 0), 3, byrow = TRUE, dimnames = ids))
expect_identical(cell(y, 'huge'),     matrix(c(2 ^ 60,  0, 0, NA, 0, 0, 0, 0, 0, 7, 0, 0), 3, byrow = TRUE, dimnames = ids))
expect_identical(cell(y, 'void'),     matrix(0L, 3, 0, dimnames = list(ids[[1]], NULL)))
for (i in 3:6) expect_identical(
  suppressWarnings(.Call(C_moxi_r_matrix, tmp, i, 1L)), suppressWarnings(t(.Call(C_moxi_r_matrix, tmp, i, 0L))), info = i)
expect_warning(y <- .Call(C_moxi_r_matrix, tmp, 5L, 2L), rounded)
expect_identical(y, list(dim = 3:4, p = c(0L, 2L, 2L, 3L), j = c(0L, 3L, 1L), x = c(2 ^ 60, NA, 7)))

# Names in UTF-8, found by the same text in another encoding.
name <- intToUtf8(c(0x6E, 0xE9))
y <- good(s$matrices[[2]]$name <- as.raw(c(0x6E, 0xC3, 0xA9)))
expect_identical(names(y$matrices)[[2]], name)
expect_identical(read_moxi(tmp, iconv(name, 'UTF-8', 'latin1'))$attributes$default, name)

# How the moxi package would write a vector: the types that no file here has.
expect_identical(moxi_default_type(structure(1L, levels = as.character(1:65537), class = 'factor')), 'uint32')



# Every rule of the format, broken. ====

# The header and the trailer.
base <- moxi_bytes(BASE)
end  <- length(base)
set  <- function (at, to) { base[at + seq_along(to) - 1] <- as.raw(to); base }
refused(base[1:95],          'too short to be a moxi file')
refused(set(3, 0),           'the magic bytes are wrong (3)')
refused(set(10, 1),          'unknown format version: format version 1.1 is not supported (17)')
refused(set(11, 2),          'format version 0.2 is not supported')
refused(base[-end],          'the end magic is wrong: the file is truncated')
refused(c(base, raw(8)),     'the end magic is wrong')
refused(base[-(17:24)],      'file_size in the trailer does not match the file (4)')
refused(set(end - 39, 0:1),  'checksum mismatch: the SHA-256 in the trailer does not match')
refused(set(12, 1),          'the SHA-256 in the trailer does not match')   # a reserved byte
expect_identical(read_moxi(put(set(12, 1)), verify = FALSE)$sha256, x$sha256)
expect_true(grepl('SHA-256', .Call(C_moxi_r_validate, put(set(12, 1)))))
expect_true(grepl('end magic', .Call(C_moxi_r_validate, put(base[-end]))))
expect_identical(.Call(C_moxi_r_validate, tempfile('none')) == '', FALSE)

# The directory's block.
bad('directory 0: offset is not a multiple of 8',      s$dir <- function (b) list(bytes = b, offset = 17))
bad('directory 0: lies outside the data area',         s$dir <- function (b) list(bytes = b, offset = 8))
bad('directory 0: lies outside the data area',         s$dir <- function (b) list(bytes = b, stored = length(b) + 8))
bad('gap of 8 or more bytes between the directory',    s$dir <- function (b) list(bytes = c(b, raw(8)), stored = length(b), decoded = length(b)))
bad('directory: CRC-32 mismatch in the block',         s$dir <- function (b) list(bytes = b, crc = 1))
bad('directory: a block of 34359738368 bytes exceeds', s$dir <- function (b) list(bytes = b, codec = 1, decoded = 2 ^ 35))
bad('the directory is too short (6.1)',                s$dir <- function (b) b[1:4])
bad('the table entries run past the directory (6.1)',  s$dir <- function (b) b[1:8])

# The list of tables.
entry <- function (i, ...) { force(i); new <- list(...); function (t) { t[[i]] <- utils::modifyList(t[[i]], new); t } }
bad('table entries are not sorted by id (6.1)',        s$entries <- function (t) t[c(2, 1, 3:11)])
bad('table 4 does not start at a multiple of 8 (6.1)', s$entries <- entry('axes', offset = 12))
bad('table 4 runs past the directory (6.1)',           s$entries <- entry('axes', count = 2 ^ 40))
bad('table 4 has an invalid record_size 16 (6.1)',     s$entries <- entry('axes', size = 16))
bad('table 4 has an invalid record_size 28 (6.1)',     s$entries <- entry('axes', size = 28))
bad('table 1 has an invalid record_size 2 (6.1)',      s$entries <- entry('strings', size = 2))
bad('table 4 must have the critical bit set (6.2)',    s$entries <- entry('axes', flags = 0))
bad('directory tables overlap (6.1)',                  s$entries <- entry('axes', offset = 8))
bad('table 11 is absent (6.2)',                        s$entries <- function (t) t[1:10])
bad('not supported by this build: unknown critical table 40 (6.1)',
    s$more <- list(list(id = 40, flags = 1, size = 1, count = 0, bytes = raw(0))))
for (t in c('axes', 'fields', 'matrices', 'trees', 'hierarchies', 'attrs'))
  bad('a string reference lies outside STRINGS (6.3)', s[[t]][[1]]$name <- c(0, 1e6))

# Blocks. In `s$arrays$cells$data`, the bytes of 1:12.
cells <- BASE$arrays$cells$data
bad('block 9: offset is not a multiple of 8',         s$arrays$cells$data <- list(bytes = cells, offset = 19))
bad('lies outside the data area (5.1)',                s$arrays$cells$data <- list(bytes = cells, offset = 0))
bad('unknown codec 2',                                 s$arrays$cells$data <- list(bytes = cells, codec = 2))
bad('unknown filter 3',                                s$arrays$cells$data <- list(bytes = cells, filter = 3))
bad('item_size must be 1, 2, 4 or 8 (5.1)',            s$arrays$cells$data <- list(bytes = cells, filter = 1, item = 3))
bad('item_size must be 1 without a filter (5.1)',      s$arrays$cells$data <- list(bytes = cells, item = 4))
bad('decoded_size is not a multiple of item_size',     s$arrays$cells$data <- list(bytes = cells, filter = 1, item = 8))
bad('an empty block must be stored empty',             s$arrays$cells$data <- list(bytes = cells, decoded = 0))
bad('stored and decoded sizes differ without a codec', s$arrays$cells$data <- list(bytes = cells, decoded = 13))
bad('blocks overlap at offset 16 (5.1)',               s$arrays$cells$data <- list(bytes = cells, offset = 16))
bad('gap of 8 or more bytes before offset',            s$arrays$cells$data <- list(bytes = c(cells, raw(20)), stored = 12, decoded = 12))
bad('gap of 8 or more bytes before the directory',     s$arrays$extra      <- arr('uint8', 1, data = list(bytes = raw(20), stored = 1, decoded = 1)))
bad('array 5: CRC-32 mismatch in the block',           s$arrays$cells$data <- list(bytes = cells, crc = 1))
bad('array 5: a block of 34359738368 bytes exceeds the limit of 17179869184 (5.3)',
    { s$arrays$cells <- arr('uint8', 0, length = 2 ^ 35, data = list(bytes = cells, codec = 1, decoded = 2 ^ 35)); s$matrices <- s$chunks <- list(); s$fields <- s$fields[-5]; s$attrs <- s$attrs[-1] })

# Compressed and filtered blocks: as the uncompressed one, or refused.
frame <- function (...) list(bytes = zstd(...), decoded = 12, codec = 1)
shuffled <- as.vector(matrix(cells, 6, byrow = TRUE))
for (b in list(
  frame(cells), frame(cells, head = as.raw(c(0, 0))), frame(as.raw(c(1, diff(as.integer(cells))))),
  list(bytes = shuffled, filter = 1, item = 2) )) {
  y <- BASE
  y$arrays$cells$data <- b
  y <- cell(read_moxi(put(moxi_bytes(y, FALSE)), verify = FALSE), 'counts')
  if (length(b$bytes) == 12 || b$bytes[length(b$bytes)] == 12) expect_identical(y, cell(x, 'counts'))
  else expect_identical(y[], 0L * y + 1L)
}
bad('must be exactly one frame (5.2)',                 s$arrays$cells$data <- frame(cells, tail = raw(1)))
bad('must be exactly one frame (5.2)',                 s$arrays$cells$data <- list(bytes = cells, codec = 1))
bad('must be exactly one frame (5.2)',                 s$arrays$cells$data <- frame(cells, type = 3))
bad('must not use a dictionary (5.2)',                 s$arrays$cells$data <- frame(cells, head = as.raw(c(0x01, 0, 7))))
bad('needs a window larger than 2^27 bytes (5.2)',     s$arrays$cells$data <- frame(cells, head = as.raw(c(0, 18 * 8))))
bad('must be one ordinary frame (5.2)',                s$arrays$cells$data <- list(
  bytes = c(as.raw(c(0x50, 0x2A, 0x4D, 0x18)), le(4, 4), raw(4)), decoded = 12, codec = 1 ))
bad('disagrees with decoded_size (5.2)',               s$arrays$cells$data <- frame(cells, size = 13))
bad('decoded to the wrong length (5.2)',               s$arrays$cells$data <- frame(cells[1:9], head = as.raw(c(0, 0))))
bad('zstd: ',                                          s$arrays$cells$data <- frame(c(cells, cells), head = as.raw(c(0, 0))))
bad('zstd: ',                                          s$arrays$cells$data <- frame(cells, type = 2))
bad('zstd: ',                                          s$arrays$cells$data <- frame(cells, head = c(as.raw(0xA4), le(12, 4)), tail = raw(4)))

# Arrays.
bad('array 5: unknown type 14',                        s$arrays$cells$type <- 14)
bad('array 5: unknown logical type 5',                 s$arrays$cells$logical <- 5)
bad('array 5: unknown flag bits',                      s$arrays$cells$flags <- 2)
bad('array 5: the ordered flag is for enum arrays',    s$arrays$cells$flags <- 1)
bad('array 5: data_block out of range (7.1)',          s$arrays$cells$data <- 1000)
bad('array 5: validity_block out of range (7.1)',      s$arrays$cells$validity <- 1000)
bad('array 0: a string array needs an extra_block',    s$arrays$ids$extra <- 1000)
bad('array 5: extra_block must be NONE',               s$arrays$cells$extra <- 0)
bad('array 12: child_array missing or out of range',   s$arrays$why$child <- 1000)
bad('array 5: child_array must be NONE',               s$arrays$cells$child <- 0)
bad('array 6: enum codes must be uint8, uint16 or',    { s$arrays$values$logical <- 1; s$arrays$values$child <- 'reasons' })
bad('array 5: a date must be int32 (7.4)',             s$arrays$cells$logical <- 2)
bad('array 5: a datetime must be int64 (7.4)',         s$arrays$cells$logical <- 3)
bad('array 5: a ref must be uint32 or uint64 (7.4)',   s$arrays$cells$logical <- 4)
bad('ref points at an axis that does not exist (7.4)', { s$arrays$order$logical <- 4; s$arrays$order$param <- 2 })
bad('array 5: logical_param must be zero (7.4)',       s$arrays$cells$param <- 1)
bad('array 5: null_count exceeds length (7.3)',        s$arrays$cells$nulls <- 13)
bad('array 5: null_count without a validity block',    s$arrays$cells$nulls <- 1)
bad('array 5: validity block has the wrong size',      s$arrays$cells$validity <- as.raw(255))
bad('array 5: data block has the wrong size for its',  s$arrays$cells$length <- 13)
bad('array 0: data block has the wrong size for its',  s$arrays$ids$length <- 2 ^ 63)
bad('array 24: child references form a cycle',         s$arrays$list <- arr('list', c(0, 1), child = 'list'))
bad('enum levels must be a string array with nothing', s$arrays$why$child <- 'cells')

# What arrays hold. Checked where the array is read, also with `verify = FALSE`.
for (v in c(TRUE, FALSE)) {
  bad('unused bits of the validity bitmap are set (2)',  s$arrays$age$validity <- as.raw(0xF5), verify = v)
  bad('null_count does not match the validity bitmap',   s$arrays$age$nulls <- 2, verify = v)
  bad('data under missing element 1 is not zero (7.3)',  s$arrays$age$data <- le(1:3, 4), verify = v)
  bad('unused bits of a bool array are set (2)',         s$arrays$age <- arr('bool', c(NA, 1, NA), data = as.raw(0x0A)), verify = v)
  bad('data under a missing element is not zero (7.3)',  s$arrays$age <- arr('bool', c(NA, 1, NA), data = as.raw(0x03)), verify = v)
  bad('the first offset is not zero (7.2)',              s$arrays$ids$data <- le(c(1, 2, 4, 6), 8), verify = v)
  bad('offsets decrease at element 1 (7.2)',             s$arrays$ids$data <- le(c(0, 2, 1, 6), 8), verify = v)
  bad('an offset runs past the end at element 1 (7.2)',  s$arrays$ids$data <- le(c(0, 2, 1e9, 6), 8), verify = v)
  bad('the last offset does not match the data it',     s$arrays$ids$data <- le(c(0, 2, 4, 5), 8), verify = v)
  bad('missing element 2 is not empty (7.3)',            { s$arrays$genus$data <- le(c(0, 1, 2, 4, 4), 8) }, verify = v)
  bad('element 1 is out of range for its levels (7.4)',  s$arrays$why$data <- as.raw(c(0, 2, 0)), verify = v)
  bad('element 0 is out of range for its axis (7.4)',    s$arrays$age <- arr('uint32', c(3, NA, 0), logical = 4), verify = v)
}

# Text that isn't UTF-8, and text that is.
text  <- function (...) { b <- as.raw(c(...)); arr('string', c('', 'a', 'a'), data = le(c(0, length(b), length(b), length(b)), 8), extra = b) }
for (b in list(0, 0x80, 0xC1, c(0xC3, 0x28), 0xC3, c(0xE2, 0x28, 0xA1), c(0xE2, 0x82), c(0xE0, 0x9F, 0x80), c(0xED, 0xA0, 0x80),
               c(0xF0, 0x28, 0x8C, 0xBC), c(0xF0, 0x9F, 0x98), c(0xF0, 0x8F, 0x80, 0x80), c(0xF4, 0x90, 0x80, 0x80), 0xF5))
  bad('element 0 is not valid UTF-8 (7.2)', { s$arrays$age <- text(b); s$fields[[1]]$reason <- NONE })
b <- c(0x61, 0xC3, 0xA9, 0xE2, 0x82, 0xAC, 0xF0, 0x9F, 0x98, 0x80)
y <- BASE
y$arrays$age         <- text(b)
y$fields[[1]]$reason <- NONE
expect_identical(read_moxi(put(moxi_bytes(y, FALSE)), verify = FALSE)$axes$sample$fields$age, c(intToUtf8(c(0x61, 0xE9, 0x20AC, 0x1F600)), '', ''))

# Axes.
bad('the file has no sample axis (8.1)',               s$axes <- list())
bad('axis 1: the name is empty',                       s$axes[[2]]$name <- '')
bad('axis 1: the name is not valid UTF-8 (2)',         s$axes[[2]]$name <- as.raw(0xFF))
bad('axis 1: unknown role 4',                          s$axes[[2]]$role <- 4)
bad('axis 0, and only axis 0, has the sample role',    s$axes[[2]]$role <- 1)
bad('ids_array must be a complete string array',       s$axes[[2]]$length <- 5)
bad('ids_array must be a complete string array',       s$axes[[2]]$ids <- 1000)
bad('two axes have the same name (8.1)',               s$axes[[2]]$name <- 'sample')
bad('identifiers of axis 0: element 1 is empty',       s$arrays$ids <- arr('string', c('a', '', 'b')))
bad('identifiers of axis 0: two elements are the same', s$arrays$ids <- arr('string', c('a', 'b', 'a')))
bad('enum levels of array 12: two elements are',       s$arrays$reasons <- arr('string', c('a', 'a')))

# Matrices.
bad('matrix 0: the name is empty',                     s$matrices[[1]]$name <- '')
bad('matrix 0: axis out of range (10.1)',              s$matrices[[1]]$cols <- 2)
bad('matrix 0: elem_type must be bool or a number',    s$matrices[[1]]$type <- 12)
bad('matrix 0: unknown layout 3',                      s$matrices[[1]]$layout <- 3)
bad('matrix 0: unknown flag bits',                     s$matrices[[1]]$flags <- 2)
bad('without a map the shape must equal the axis',     s$matrices[[1]]$n_cols <- 5)
bad('a map must be a complete uint32 or uint64',       s$matrices[[1]]$row_map <- 'cells')
bad('a symmetric matrix needs the same axis, map and', s$matrices[[1]]$flags <- 1)
bad('its chunks must follow those of the matrix',      s$matrices[[1]]$chunk <- 1)
bad('its chunks must follow those of the matrix',      s$matrices[[3]]$chunks <- 2)
bad('chunks must cover the rows in order',             s$chunks[[1]]$start <- 1)
bad('chunks must cover the rows in order',             s$chunks[[1]]$n <- 0)
bad('chunks must cover the rows in order',             s$chunks[[1]]$n <- 4)
bad('values_array must have the matrix\'s elem_type',  s$chunks[[1]]$values <- 'values')
bad('a dense chunk has only a values_array of the',    s$chunks[[1]]$indices <- 'indices')
bad('offsets_array must be a complete uint64 array',   s$chunks[[2]]$offsets <- 'indices')
bad('indices_array has the wrong type (10.3)',         s$chunks[[2]]$indices <- 'offsets')
bad('only a bool matrix may omit values_array (10.3)', s$chunks[[2]]$values <- NONE)
bad('values and indices differ in length (10.3)',      s$arrays$indices <- arr('uint32', 0:1))
bad('matrix 0: the chunks do not cover every row',     { s$chunks[[1]]$n <- 2; s$arrays$cells <- arr('uint8', 1:8) })
bad('matrix 0: n_stored does not match the chunks',    s$matrices[[1]]$stored <- 11)
bad('two matrices have the same name (10.1)',          s$matrices[[2]]$name <- 'counts')
bad('matrix 1: a map value is out of range or',        s$arrays$order <- arr('uint32', c(0, 1, 3)))
bad('matrix 1: a map value is out of range or',        s$arrays$order <- arr('uint32', c(0, 1, 1)))
bad('matrix 2: a symmetric matrix needs equal maps',   { s$arrays$other <- arr('uint32', 0:2); s$matrices[[3]]$col_map <- 'other' })
bad('a map points past the end of its axis (10.1)',    s$arrays$order <- arr('uint32', c(0, 1, 3)), verify = FALSE)

# Cells of sparse matrices.
for (v in c(TRUE, FALSE)) {
  bad('chunk 0: offsets do not span the entries (10.3)', s$arrays$offsets <- arr('uint64', c(0, 2, 2, 4)), verify = v)
  bad('chunk 0: offsets decrease or overrun (10.3)',     s$arrays$offsets <- arr('uint64', c(0, 2, 1, 3)), verify = v)
  bad('out of range or out of order in row 0 (10.3)',    s$arrays$indices <- arr('uint32', c(0, 4, 1)), verify = v)
  bad('out of range or out of order in row 0 (10.3)',    s$arrays$indices <- arr('uint32', c(3, 0, 1)), verify = v)
  bad('a zero is stored explicitly in row 2 (10.2)',     s$arrays$values <- arr('float64', c(1.5, NA, 0)), verify = v)
}

# Sizes that no file holds. Opening the file finds those that overflow; the
# others are too large for R.
claim <- function (type, n) arr(type, 0, length = n, data = list(bytes = raw(1), codec = 1, decoded = n * WIDTH[[type]]))
big   <- function (...) list(utils::modifyList(BASE$matrices[[1]], list(row_map = 'map', col_map = 'map', ...)))
bad('matrix 0, chunk 0: size overflow', {
  s$arrays$map <- claim('uint32', 2 ^ 61)
  s$matrices   <- big(n_rows = 2 ^ 61, n_cols = 2 ^ 61)
  s$chunks     <- list(list(start = 0, n = 2 ^ 61, values = 'cells', indices = NONE, offsets = NONE))
})
bad('matrix 0, chunk 1: size overflow', {
  s$arrays$map <- claim('uint32', 2 ^ 61)
  s$arrays$row <- arr('uint8', 1)
  s$matrices   <- big(n_rows = 2 ^ 61, n_cols = 2 ^ 61, cols = 0, flags = 1, chunks = 2)
  s$chunks     <- list(list(start = 0, n = 1, values = 'row',             indices = NONE, offsets = NONE),
                       list(start = 1, n = 2 ^ 60, values = 'cells', indices = NONE, offsets = NONE))
})
bad('matrix 0: size overflow', {
  s$arrays$map <- arr('uint32', 0:7)
  s$arrays$two <- arr('uint64', c(0, 0))
  s$arrays$all <- claim('uint32', 2 ^ 61)
  s$matrices   <- big(n_rows = 8, n_cols = 8, type = 1, layout = 2, chunks = 8)
  s$chunks     <- lapply(0:7, function (i) list(start = i, n = 1, values = NONE, indices = 'all', offsets = 'two'))
})
bad('tree 0: too many nodes for uint32 parents (11.2)', {
  s$arrays$parent <- claim('uint32', 2 ^ 33)
  s$trees[[1]]$nodes <- 2 ^ 33
})
for (n in c(2 ^ 30, 2 ^ 32)) {
  put(changed(quote({
    s$arrays$map <- claim('uint32', n)
    s$arrays$off <- claim('uint64', n + 1)
    s$arrays$idx <- arr('uint32', numeric(0))
    s$matrices   <- big(n_rows = n, n_cols = n, type = 1, layout = 2, stored = 0)
    s$chunks     <- list(list(start = 0, n = n, values = NONE, indices = 'idx', offsets = 'off'))
    s$fields     <- s$fields[-5]
  })))
  expect_error(.Call(C_moxi_r_matrix, tmp, 0L, 0L), if (n > 2 ^ 31) 'more rows or columns than R allows' else 'more cells than R allows')
}

# Fields.
bad('field 0: the name is empty',                      s$fields[[1]]$name <- '')
bad('field 0: array out of range (9.1)',               s$fields[[1]]$array <- 1000)
bad('field 5: a history field has owner 0 (9.2)',      s$fields[[6]]$owner <- 1)
bad('field 5: owner code 9 cannot own fields (9.2)',   s$fields[[6]]$on <- 9)
bad('field 0: owner code 0 cannot own fields (9.2)',   s$fields[[1]]$on <- 0)
bad('field 4: owner out of range (9.1)',               s$fields[[5]]$owner <- 3)
bad('field 4: owner out of range (9.1)',               { s$fields[[5]]$owner <- 3; s$fields[[5]]$on <- 7 })
bad('field 3: owner out of range (9.1)',               s$fields[[4]]$owner <- 2)
bad('field 0: its length differs from its owner\'s',   s$fields[[1]]$array <- 'cells')
bad('field 4: its length differs from its owner\'s',   s$fields[[5]]$on <- 7)
bad('reason_array must be an enum array of the same',  s$fields[[1]]$reason <- 'age')
bad('the FIELD table is not sorted by owner (9.3)',    s$fields <- s$fields[c(2:4, 1, 5, 6)])
bad('two fields of one owner have the same name',      s$fields[[3]]$name <- 'phylum')
bad('both a value and a reason for missing it (9.4)',  s$arrays$why <- arr('uint8', c(1, NA, NA), logical = 1, child = 'reasons'))
bad('must be a date or datetime (15.4)',               s$arrays$day$logical <- 0)
bad('`run_date` both as an attribute and as a field',  s$attrs[[4]] <- list(name = 'run_date', on = 3, array = 'day'))

# Trees.
bad('tree 0: the name is empty',                       s$trees[[1]]$name <- '')
bad('tree 0: axis out of range (11.1)',                s$trees[[1]]$axis <- 2)
bad('tree 0: unknown flag bits',                       s$trees[[1]]$flags <- 2)
bad('tree 0: n_nodes is less than the axis length',    s$trees[[1]]$nodes <- 3)
bad('parent_array must be a complete uint32 or uint',  s$trees[[1]]$parent <- 'cells')
bad('length_array must be a float array of n_nodes',   s$trees[[1]]$length <- 'support')
bad('label_array must be a string array, one per',     s$trees[[1]]$label <- 'ids')
bad('support_array must be a float array, one per',    s$trees[[1]]$support <- 'length')
bad('two trees on one axis have the same name (11.1)', s$trees[[2]] <- s$trees[[1]])
bad('internal node 4 has no parent and is not the',    s$arrays$parent <- arr('uint32', c(4, 4, 5, 6, 6, 6)))
bad('tree 0: node 0 has an invalid parent (11.2)',     s$arrays$parent <- arr('uint32', c(1, 4, 5, 6, 5, 6)))
bad('tree 0: internal node 4 has no children (11.2)',  s$arrays$parent <- arr('uint32', c(5, 5, 5, 6, 5, 6)))
bad('tip 3 is not in the tree but has a branch',       s$arrays$length <- arr('float64', c(1, 1, 2, 1, 1, NA)))
bad('has more than one root (11.2)',                   s$arrays$parent <- arr('uint32', c(4, 4, 5, 6, 6, 6)), verify = FALSE)
bad('out of range or does not follow its child',       s$arrays$parent <- arr('uint32', c(4, 4, 5, 6, 4, 6)), verify = FALSE)

# Hierarchies.
bad('hierarchy 0: the name is empty',                  s$hierarchies[[1]]$name <- '')
bad('hierarchy 0: axis out of range (12)',             s$hierarchies[[1]]$axis <- 2)
bad('hierarchy 0: it has no levels (12)',              s$hierarchies[[1]]$levels <- 0)
bad('its levels must follow those of the hierarchy',   s$hierarchies[[1]]$level <- 1)
bad('hierarchy 0, level 0: field out of range (12)',   s$levels[[1]]$field <- 6)
bad('level 0: the field belongs to another owner',     s$levels[[1]]$field <- 0)
bad('level 0: a level must be a string or enum field', s$levels[[1]]$field <- 3)
bad('level 1: confidence_field out of range (12)',     s$levels[[2]]$confidence <- 6)
bad('level 1: confidence_field must be a numeric',     s$levels[[2]]$confidence <- 1)
bad('a field appears twice in one hierarchy (12)',     s$levels[[2]]$field <- 1)
bad('two hierarchies on one axis have the same name',  { s$hierarchies[[2]] <- list(name = 'taxonomy', axis = 1, level = 2, levels = 1); s$levels[[3]] <- list(field = 1, confidence = NONE) })
bad('level 1: a present value is an empty string',     s$arrays$genus <- arr('string', c('G1', '', NA, NA)))

# Attributes.
bad('attribute 2: owner code 6 cannot own attributes', s$attrs[[3]]$on <- 6)
bad('attribute 2: owner code 9 cannot own attributes', s$attrs[[3]]$on <- 9)
kinds <- c('file', 'axis', 'field', 'matrix', 'tree', 'hierarchy')
for (i in 0:5) bad(paste('attribute 3: its', kinds[[i + 1]], 'owner is out of range (13)'),
                   s$attrs[[4]] <- list(name = 'x', on = i, owner = 100, array = 'ids'))
bad('attribute 0: unknown flag bits',                  s$attrs[[1]]$flags <- 2)
bad('attribute 0: array out of range (13)',            s$attrs[[1]]$array <- 1000)
bad('attribute 0: a scalar value must have length 1',  s$attrs[[1]]$array <- 'ids')
for (key in c('', 'Title', '1a', 'a:', ':a', 'a:b:c', '_a'))
  bad('the key is not of the form name or namespace:', s$attrs[[1]]$name <- key)
bad('attribute 1: the ATTR table is not sorted (13)',  s$attrs <- s$attrs[c(2, 1, 3)])
bad('attribute 4: the ATTR table is not sorted (13)',  s$attrs[4:5] <- list(list(name = 'x:a', on = 1, owner = 1, array = 'ids'), list(name = 'x:a', on = 1, owner = 0, array = 'ids')))
bad('attribute 1: the key is repeated for one owner',  s$attrs <- s$attrs[c(1, 1, 2, 3)])
bad('the file has no `file_writer` attribute (15.1)',  s$attrs <- s$attrs[-2])
bad('the file has no `file_written` attribute (15.1)', s$attrs <- s$attrs[-3])
bad('`file_writer` must be one string (15.1)',         s$attrs[[2]]$flags <- 0)
bad('`file_written` must be one datetime (15.1)',      s$attrs[[3]]$array <- 'writer')
bad('`file_writer` is empty (15.1)',                   s$arrays$writer <- arr('string', ''))
bad('`identifier` is empty (15.1)',                    { s$arrays$blank <- arr('string', ''); s$attrs[[4]] <- list(name = 'identifier', on = 0, flags = 1, array = 'blank') })
bad('the `default` attribute must be one string',      s$attrs[[1]]$flags <- 0)
bad('names a matrix that does not exist (15.1)',       s$arrays$default <- arr('string', 'none'))

# Memory that runs out isn't the file's fault; the name of the file is no sign
# of that. The messages of the C code, and of R without and with a limit.
kind <- function (message) class(tryCatch(moxi_try('out of memory.moxi', stop(message)), error = identity))[[1]]
expect_identical(kind('not a valid moxi file'), 'mieco_input_error')
for (m in c('out of memory: out of memory', 'cannot allocate vector of size 8.0 Gb', 'vector memory limit of 16.0 Gb reached, see mem.maxVSize()'))
  expect_identical(kind(m), 'mieco_error', info = m)

unlink(tmp)
