# Copies moxi's reader from a checkout of github.com/cmmr/moxi into src/moxi/:
# the C library, the decoder of the Zstandard library it bundles, and the file
# that turns a moxi file into R lists. src/moxi_lib.c, src/moxi_zstd.c and
# src/moxi_glue.c compile them. The copies differ from moxi's files only in the
# comments that this script adds at the end of some lines: covr's markers
# (`# nocov`) for the lines that no test of read_moxi() can reach, listed in
# `unreached` below. Lines keep their numbers.
# Zstandard's decoder and its two headers are in moxi's zstd-decoder.tar.gz,
# which becomes src/moxi/zstd.tar.gz and which src/Makevars unpacks when the
# package is built.
# Never edit the copies: change moxi, then run this from the package root:
#
#     Rscript data-raw/sync_moxi.r            copy
#     Rscript data-raw/sync_moxi.r --check    fail when a copy differs
#
# The moxi checkout is ../moxi, or the folder given as another argument.
# When the version of moxi or of Zstandard changes, change it in
# inst/COPYRIGHTS too. When this stops because a line in `unreached` isn't in
# moxi's file any more, find what became of it: mark its new form, or drop it
# from the list and test it (tests/full/build/test-read_moxi_format.r).

args  <- commandArgs(trailingOnly = TRUE)
check <- '--check' %in% args
from  <- setdiff(args, '--check')
if (!length(from)) from <- file.path('..', 'moxi')
stopifnot(length(from) == 1L, file.exists('DESCRIPTION'), dir.exists(from))

files <- c(
  'moxi.c'           = 'c/moxi.c',
  'moxi.h'           = 'c/moxi.h',
  'moxi_r_read.c'    = 'r/src/moxi_r_read.c',
  'zstd.tar.gz'      = 'c/vendor/zstd/zstd-decoder.tar.gz',
  'LICENSE.txt'      = 'LICENSE',
  'LICENSE-zstd.txt' = 'c/vendor/zstd/LICENSE' )

# The lines without a test, by the reason. An element is a run of lines, given
# in full; those after an NA are marked, those before it only say where. One
# that ends with `{ ... }` is the function that starts so, all of it. Each must
# be in the file exactly once.
unreached <- list(

  'moxi_r_read.c' = list(
    'more than 2^31 - 1 elements' = list(
      '        else REAL(out)[i] = (double)v + 1.0;',
      '        else REAL(out)[i] = none ? NA_REAL : (double)v + 1.0;',
      '        else REAL(p)[i] = (double)c->offsets[i];' )),

  'moxi.c' = list(

    'an allocation failed' = list(
      '    case MOXI_E_NOMEM: return "out of memory";',
      c('    if (keys == NULL || level_keys == NULL) {', NA,
        '        rc = mx_fail(e, MOXI_E_NOMEM, "out of memory");'),
      c('        if (plain == NULL) {', NA,
        '            mx_free(&f->al, stored);',
        '            return mx_fail(&f->err, MOXI_E_NOMEM, "out of memory");'),
      c('        if (result == NULL) {', NA,
        '            mx_free(&f->al, plain);',
        '            return mx_fail(&f->err, MOXI_E_NOMEM, "out of memory");'),
      c('        !m->hiers || !m->levels || !m->attrs)', NA,
        '        return mx_fail(e, MOXI_E_NOMEM, "out of memory");'),
      c('        if (out->indices == NULL || out->values == NULL || (s.n_missing > 0 && out->validity == NULL))', NA,
        '            rc = mx_fail(&f->err, MOXI_E_NOMEM, "out of memory");') ),

    'the file changed, or its disk failed, while it was read' = list(
      c('        if (f->src.read_at(f->src.ctx, b->offset, stored, (size_t)b->stored_size) != 0) {', NA,
        '            mx_free(&f->al, stored);',
        '            return mx_fail(&f->err, MOXI_E_IO, "cannot read %llu bytes at offset %llu", MX_U(b->stored_size), MX_U(b->offset));'),
      '        return mx_fail(e, MOXI_E_IO, "cannot read the header");',
      '        return mx_fail(e, MOXI_E_IO, "cannot read the trailer");',
      c('        if (f->src.read_at(f->src.ctx, pos, buf, (size_t)n) != 0) {', NA,
        '            mx_free(&f->al, buf);',
        '            return mx_fail(&f->err, MOXI_E_IO, "cannot read %llu bytes at offset %llu", MX_U(n), MX_U(pos));') ),

    'a big-endian computer' = list(
      '        return mx_fail(e, MOXI_E_UNSUPPORTED, "this implementation needs a little-endian host");' ),

    'a directory of more than 4 GiB' = list(
      '            rc = mx_fail(e, MOXI_E_FORMAT, "table %u has too many records", id);' ),

    'the callers rule it out' = list(
      '    case MOXI_OK: return "success";',
      '    case MOXI_E_ARG: return "invalid argument";',
      '    case MOXI_E_RANGE: return "a value does not fit the requested type";',
      '    default: return "unknown status";',
      c('    case MOXI_LIST: return 8;', NA,
        '    default: return 0;'),
      c('        *len = m->matrices[owner].n_cols;', '        return 1;', NA,
        '    default: return 0;'),
      '        return mx_fail(&f->err, MOXI_E_RANGE, "matrix %u has too many columns for 32-bit column numbers", number);' ),

    'read_moxi() has no use for it' = list(
      'int moxi_open(const moxi_source *source, const moxi_open_options *options, moxi_file **out) { ... }',
      'static int mx_mem_read(void *ctx, uint64_t offset, void *buf, size_t n) { ... }',
      'int moxi_open_memory(const void *data, size_t size, const moxi_open_options *options, moxi_file **out) { ... }',
      'MX_GETTER(moxi_get_block, moxi_block_info, blocks, n_blocks)',
      'uint32_t moxi_find_axis(const moxi_file *f, const char *name, size_t name_len) { ... }',
      'void moxi_fields_of(const moxi_file *f, uint8_t owner_type, uint32_t owner, uint32_t *first, uint32_t *count) { ... }',
      'void moxi_attrs_of(const moxi_file *f, uint8_t owner_type, uint32_t owner, uint32_t *first, uint32_t *count) { ... }',
      'uint32_t moxi_find_field(const moxi_file *f, uint8_t owner_type, uint32_t owner, const char *name, size_t name_len) { ... }',
      'static int mx_double_to_i64(double v, int64_t *out) { ... }',
      'static int mx_double_to_u64(double v, uint64_t *out) { ... }',
      'MX_CONVERT(moxi_array_as_i64, int64_t,',
      'static int mx_dense_f64_cb(void *ctx, uint64_t r, uint64_t c, double v, int valid) { ... }',
      'static int mx_dense_i32_cb(void *ctx, uint64_t r, uint64_t c, double v, int valid) { ... }',
      'static int mx_matrix_cells(moxi_file *f, uint32_t number, uint64_t *cells) { ... }',
      'int moxi_read_matrix_dense_f64(moxi_file *f, uint32_t number, double *out, double na) { ... }',
      'int moxi_read_matrix_dense_i32(moxi_file *f, uint32_t number, int32_t *out, int32_t na) { ... }' )))

# `bytes`, the text of a C file, with the markers for `runs`.
mark <- function (bytes, runs, name) {

  # (The last element is what follows the last line's end: nothing.)
  lines <- strsplit(paste0(rawToChar(bytes), '\n'), '\n', fixed = TRUE)[[1L]]
  first <- last <- integer(0)
  why   <- character(0)

  for (reason in names(runs)) for (run in runs[[reason]]) {
    all   <- grepl(' { ... }', run[[1L]], fixed = TRUE)
    run   <- sub(' { ... }', '', run, fixed = TRUE)
    text  <- run[!is.na(run)]
    at    <- which(lines == text[[1L]])
    at    <- at[vapply(at, function (i) identical(lines[i + seq_along(text) - 1L], text), NA)]
    if (length(at) != 1L)
      stop(name, ' has these lines ', length(at), ' times, not once:\n', paste(text, collapse = '\n'))
    end   <- if (all) min(which(lines == '}' & seq_along(lines) > at)) else at + length(text) - 1L
    first <- c(first, if (anyNA(run)) at + which(is.na(run)) - 1L else at)
    last  <- c(last, end)
    why   <- c(why, reason)
  }

  o <- order(first)
  if (any(first[o][-1L] <= last[o][-length(o)])) stop(name, ': two runs of lines overlap.')
  one <- first == last
  add <- function (i, text) lines[i] <<- paste0(lines[i], ' /* # nocov', text, ' */')
  add(first[one],  paste0(': ', why[one]))
  add(first[!one], paste0(' start: ', why[!one]))
  add(last[!one],  ' end')

  charToRaw(paste(lines, collapse = '\n'))
}

read_bytes <- function (path) if (file.exists(path)) readBin(path, 'raw', file.size(path))

differ <- character(0)
for (to in names(files)) {
  src  <- read_bytes(file.path(from, files[[to]]))
  copy <- file.path('src', 'moxi', to)
  if (is.null(src)) stop('There is no file ', file.path(from, files[[to]]))
  if (to %in% names(unreached)) src <- mark(src, unreached[[to]], to)
  if (identical(src, read_bytes(copy))) next
  differ <- c(differ, copy)
  if (check) next
  dir.create(dirname(copy), showWarnings = FALSE)
  writeBin(src, copy)
}

cat(if (!length(differ)) 'src/moxi/ is up to date.\n'
    else paste0(if (check) 'Differs: ' else 'Copied: ', differ, '\n'), sep = '')
if (check && length(differ)) quit(status = 1L)
