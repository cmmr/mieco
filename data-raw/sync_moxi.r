# Copies moxi's C library from a checkout of github.com/cmmr/moxi: into
# src/core/moxi/ the library, its BIOM code and the Zstandard library it
# bundles, and into src/moxi/ the file that turns a moxi file into R lists.
# src/core/moxi_lib.c, src/core/moxi_biom_lib.c, src/core/moxi_zstd.c and
# src/moxi_glue.c compile them. The copies differ from moxi's files only in
# the comments that this script adds at the end of some lines: covr's markers
# (`# nocov`) for the lines that no test of read_moxi() can reach, listed in
# `unreached` below, and for the parts that moxi's own tests cover, `upstream`.
# Lines keep their numbers.
# Zstandard and its two headers become src/core/moxi/zstd.tar.gz, without
# their comments (two thirds of the compressed size: plans/tarball_size.md),
# which src/Makevars and CMakeLists.txt unpack when mieco is built.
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
  'moxi_biom.c'      = 'c/moxi_biom.c',
  'moxi_biom.h'      = 'c/moxi_biom.h',
  'moxi_r_read.c'    = 'r/src/moxi_r_read.c',
  'zstd.tar.gz'      = 'c/vendor/zstd',
  'LICENSE.txt'      = 'LICENSE',
  'LICENSE-zstd.txt' = 'c/vendor/zstd/LICENSE' )

# The lines without a test, by the reason. An element is a run of lines, given
# in full; those after an NA are marked, those before it only say where. One
# that ends with `{ ... }` is the function that starts so, all of it. Each must
# be in the file exactly once.
unreached <- list(

  'moxi_r_read.c' = list(
    'more than 2^31 - 1 elements' = list(
      '            else REAL(out)[i] += 1.0;',
      '        else REAL(out)[i] = (double)v + 1.0;',
      '        else REAL(out)[i] = none ? NA_REAL : (double)parent[i] + 1.0;',
      '        else REAL(p)[i] = (double)s->offsets[i];' ),

    'the format has no lists of lists' = list(
      c('            default:',
        '                for (k = 0; k < len; k++) SET_VECTOR_ELT(e, k, VECTOR_ELT(child, from + k));',
        '                break;') ),

    'the callers rule it out' = list(
      '    Rf_error("%s", message); /* stop() does not return */',
      '        mxr_stop(x, MOXI_E_ARG, "the matrix has no such rows");' )),

  'moxi.c' = list(

    'an allocation failed' = list(
      '    case MOXI_E_NOMEM: return "out of memory";',
      '    case MOXI_E_NOMEM: return "memory";',
      c('    if (keys == NULL || level_keys == NULL) {', NA,
        '        rc = mx_fail(e, MOXI_E_NOMEM, "out of memory");'),
      c('        if (plain == NULL) {', NA,
        '            mx_free(call->al, stored);',
        '            return mx_fail(&call->err, MOXI_E_NOMEM, "out of memory");'),
      c('        if (result == NULL) {', NA,
        '            mx_free(call->al, plain);',
        '            return mx_fail(&call->err, MOXI_E_NOMEM, "out of memory");'),
      c('        !m->hiers || !m->levels || !m->attrs)', NA,
        '        return mx_fail(e, MOXI_E_NOMEM, "out of memory");'),
      c('        mx_reserve(call->al, &out->validity, &g->c_validity, mx_bitmap_bytes(n), mx_bitmap_bytes(need), 1) != MOXI_OK)', NA,
        '        return mx_fail(&call->err, MOXI_E_NOMEM, "out of memory");'),
      c('        mx_free(call->al, offsets);',
        '        mx_free(call->al, indices);',
        '        mx_fail(&call->err, rc, "out of memory");'),
      c('            mx_fail(&call->err, rc, "out of memory");',
        '            mx_free(call->al, offsets);',
        '            mx_free(call->al, indices);') ),

    'the file changed, or its disk failed, while it was read' = list(
      c('        if (f->src.read_at(f->src.ctx, b->offset, stored, (size_t)b->stored_size) != 0) {', NA,
        '            mx_free(call->al, stored);',
        '            return mx_fail(&call->err, MOXI_E_IO, "cannot read %" PRIu64 " bytes at offset %" PRIu64, MX_U(b->stored_size), MX_U(b->offset));'),
      '        return mx_fail(e, MOXI_E_IO, "cannot read the header");',
      '        return mx_fail(e, MOXI_E_IO, "cannot read the trailer");',
      c('        if (f->src.read_at(f->src.ctx, pos, buf, (size_t)n) != 0) {', NA,
        '            mx_free(call->al, buf);',
        '            return mx_fail(&call->err, MOXI_E_IO, "cannot read %" PRIu64 " bytes at offset %" PRIu64, MX_U(n), MX_U(pos));') ),

    'no message is longer than its buffer' = list(
      c('    if (n >= 0 && (size_t)n < size) return;', NA,
        "    buf[size - 1] = '\\0';",
        '    len = i = strlen(buf);',
        '    while (i > 0 && len - i < 3 && ((unsigned char)buf[i - 1] & 0xC0) == 0x80) i--;',
        '    if (i == 0) return;',
        '    lead = (unsigned char)buf[i - 1];',
        '    have = len - i + 1;',
        "    if (lead >= 0xC0 && have < (size_t)(lead >= 0xF0 ? 4 : lead >= 0xE0 ? 3 : 2)) buf[i - 1] = '\\0';") ),

    'a big-endian computer' = list(
      'static void mx_swap_bytes(uint8_t *p, uint64_t n, unsigned s) { ... }' ),

    'a directory of more than 4 GiB' = list(
      c('        } else if (count > (id == MX_T_NAMES ? 0xFFFFFFFFu : MX_MAX_RECORDS)) {', NA,
        '            rc = mx_fail(e, MOXI_E_FORMAT, "table %u has too many records (D6.1)", id);') ),

    'the callers rule it out' = list(
      '    case MOXI_OK: return "success";',
      '    case MOXI_E_ARG: return "invalid argument";',
      '    case MOXI_E_RANGE: return "a value does not fit the requested type";',
      '    default: return "unknown status";',
      '    case MOXI_OK: return "ok";',
      c('    case MOXI_LIST: return 8;', NA,
        '    default: return 0;'),
      c('        *len = m->matrices[owner].n_cols;', '        return 1;', NA,
        '    default: return 0;'),
      '        return mx_fail(&call->err, MOXI_E_ARG, "matrix %u has %" PRIu64 " rows, and not all that are asked for", number, MX_U(x->n_rows));',
      '        return mx_fail(&call->err, MOXI_E_LIMIT, "matrix %u is too large to hold densely", number);',
      '        return mx_fail(&call->err, MOXI_E_LIMIT, "matrix %u is %" PRIu64 " x %" PRIu64 ", which exceeds the limit", number, MX_U(x->n_rows), MX_U(x->n_cols));' ),

    'read_moxi() reads integers as int32 or float64, and the rest as float64' = list(
      'static int mx_double_to_i64(double v, int64_t *out) { ... }',
      'static int mx_double_to_u64(double v, uint64_t *out) { ... }',
      'static uint64_t mx_double_bits(double v) { ... }',
      'static int mx_negative_zero(double v) { return mx_double_bits(v) == (uint64_t)1 << 63; }',
      'static int mx_zero(const mx_run *r, uint64_t i) { return r->kind == MX_REAL ? r->v.d[i] == 0.0 : r->v.u[i] == 0; }',
      c('    case MOXI_BOOL:',
        '        MX_EACH {',
        '            int one = !mx_zero(r, i);',
        '            if (!r->ok[i]) continue;',
        '            if (one ? (r->kind == MX_REAL ? r->v.d[i] != 1.0 : r->v.u[i] != 1) : r->kind == MX_REAL && mx_negative_zero(r->v.d[i])) return i;',
        '            if (one) ((uint8_t *)data)[at >> 3] |= (uint8_t)(1u << (at & 7));',
        '        }',
        '        return n;',
        '    case MOXI_INT8: MX_STORE(int8_t, v >= INT8_MIN && v <= INT8_MAX, v <= INT8_MAX);',
        '    case MOXI_INT16: MX_STORE(int16_t, v >= INT16_MIN && v <= INT16_MAX, v <= INT16_MAX);'),
      c('    case MOXI_INT64: MX_STORE(int64_t, 1, v <= INT64_MAX);',
        '    case MOXI_UINT8: MX_STORE(uint8_t, v >= 0 && v <= UINT8_MAX, v <= UINT8_MAX);',
        '    case MOXI_UINT16: MX_STORE(uint16_t, v >= 0 && v <= UINT16_MAX, v <= UINT16_MAX);',
        '    case MOXI_UINT32: MX_STORE(uint32_t, v >= 0 && v <= (int64_t)UINT32_MAX, v <= UINT32_MAX);',
        '    case MOXI_UINT64: MX_STORE(uint64_t, v >= 0, 1);'),
      c('                if (v >= float_end || v <= -float_end) return i;',
        '                narrow = v > float_max ? float_max : v < -float_max ? -float_max : (double)(float)v;',
        '                if (!round && r->kind == MX_REAL && narrow != v) return i;',
        '                v = narrow;'),
      '                if (r->kind == MX_SIGNED ? !mx_double_to_i64(v, &s) || s != r->v.s[i] : !mx_double_to_u64(v, &u) || u != r->v.u[i]) return i;' ),

    'read_moxi() has no use for it' = list(
      'MX_LOWER(mx_first_field, moxi_field)',
      c('        moxi_values m;', NA,
        '        memset(&m, 0, sizeof m);',
        '        m.data = x->missing;',
        '        m.type = x->type;',
        '        mx_load(&m, mx_from(0, 1), 1, &one);',
        '        for (i = 0; i < n; i++)',
        '            if (r->kind != MX_REAL ? r->v.u[i] == one.v.u[0]',
        '                : one.v.d[0] == one.v.d[0] ? r->v.d[i] == one.v.d[0]',
        '                : r->v.d[i] != r->v.d[i] &&',
        '                  (x->type == MOXI_FLOAT32 || (uint32_t)mx_double_bits(r->v.d[i]) == (uint32_t)mx_double_bits(one.v.d[0])))',
        '                r->ok[i] = 0;'),
      c('        unsigned es = mx_elem_size(type);',
        '        if (n > 0) memcpy((uint8_t *)data + to.base * es, (const uint8_t *)x->data + from.base * es, (size_t)(n * es));',
        '        return MOXI_OK;'),
      'int moxi_open(const moxi_source *source, const moxi_open_options *options, moxi_file **out) { ... }',
      'static int mx_mem_read(void *ctx, uint64_t offset, void *buf, size_t n) { ... }',
      'int moxi_open_memory(const void *data, size_t size, const moxi_open_options *options, moxi_file **out) { ... }',
      'MX_GETTER(moxi_get_block, moxi_block_info, blocks, n_blocks)',
      'MX_GETTER(moxi_get_chunk, moxi_chunk, chunks, n_chunks)',
      'uint32_t moxi_find_axis(const moxi_file *f, const char *name, size_t name_len) { ... }',
      'MX_RUN_OF(moxi_fields_of, mx_first_field, fields, n_fields)',
      'MX_RUN_OF(moxi_attrs_of, mx_first_attr, attrs, n_attrs)',
      'uint32_t moxi_find_field(const moxi_file *f, uint8_t owner_type, uint32_t owner, const char *name, size_t name_len) { ... }',
      c('        memset(out->validity, 0xFF, (size_t)mx_bitmap_bytes(cells));',
        '        if (cells % 8 != 0) out->validity[cells / 8] = (uint8_t)((1u << (cells % 8)) - 1u);') )))

# What moxi's own tests cover, in full: from one line to another, each once in
# its file. (All of moxi_biom.c is, too: .covrignore names it.)
upstream <- list(
  'moxi.c' = c(
    '/*  Writer                                                                   */',
    '#endif /* MOXI_NO_WRITER */' ))

# `bytes`, the text of a C file, with the markers for `runs` and `part`.
mark <- function (bytes, runs, part, name) {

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

  if (length(part)) {
    ends <- lapply(part, function (x) which(lines == x))
    if (any(lengths(ends) != 1L)) stop(name, ' has other lines than those that `upstream` names.')
    first <- c(first, ends[[1L]])
    last  <- c(last,  ends[[2L]])
    why   <- c(why, "moxi's own tests cover it")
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

# Zstandard's files in the folder `dir`, each as one string.
zstd_in <- function (dir)
  sapply(c('zstd.c', 'zstd.h', 'zstd_errors.h'), function (f)
    readChar(file.path(dir, f), file.size(file.path(dir, f)), useBytes = TRUE) )

# Those of the archive `path`; NULL when there is none, or it has others.
unpack <- function (path) {
  if (!file.exists(path)) return (NULL)
  dir <- tempfile('zstd')
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE))
  utils::untar(path, exdir = dir, tar = 'internal')
  if (!file.exists(file.path(dir, 'zstd.c'))) return (NULL)
  zstd_in(dir)
}

# C code without its comments, trailing blanks and empty lines, under a notice
# of its own. (It compiles to the same object code, to the byte. An empty line
# after one that ends with a backslash ends a macro, and stays.)
ZSTD_NOTICE <- paste0(
  '/* From Zstandard (github.com/facebook/zstd), without its comments, which\n',
  ' * mieco\'s data-raw/sync_moxi.r took out.\n',
  ' *\n',
  ' * Copyright (c) Meta Platforms, Inc. and affiliates. All rights reserved.\n',
  ' * (xxHash: Copyright (c) Yann Collet - Meta Platforms, Inc)\n',
  ' *\n',
  ' * This source code is licensed under both the BSD-style license (here\n',
  ' * LICENSE-zstd.txt) and the GPLv2. You may select, at your option, one of\n',
  ' * the above-listed licenses. */\n' )
no_comments <- function (code) {
  code <- gsub(
    '(?s)("(?:[^"\\\\\n]|\\\\.)*+"|\'(?:[^\'\\\\\n]|\\\\.)*+\')|//[^\n]*+|/\\*.*?\\*/',
    '\\1', code, perl = TRUE, useBytes = TRUE )
  code <- gsub('[ \t]+\n', '\n', code, useBytes = TRUE)
  paste0(ZSTD_NOTICE, gsub('(?<![\\\\\n])\n{2,}', '\n', code, perl = TRUE, useBytes = TRUE))
}

# Writes the texts `code` (by file name) to the archive `path`: the same bytes
# for the same texts (ustar, dates of 1970, no owner).
pack <- function (code, path) {
  oct <- function (x, n) c(charToRaw(formatC(as.character(as.octmode(x)), width = n - 1L, flag = '0')), as.raw(0))
  pad <- function (x, n) c(x, raw(n - length(x)))
  out <- raw(0)
  for (f in names(code)) {
    body <- charToRaw(code[[f]])
    head <- c(
      pad(charToRaw(f), 100L), oct(420L, 8L), oct(0L, 8L), oct(0L, 8L), oct(length(body), 12L), oct(0L, 12L),
      rep(charToRaw(' '), 8L), charToRaw('0'), raw(100L), charToRaw('ustar'), as.raw(0), charToRaw('00'), raw(247L) )
    head[149:156] <- c(oct(sum(as.integer(head)), 7L), charToRaw(' '))
    out  <- c(out, head, pad(body, ceiling(length(body) / 512) * 512))
  }
  con <- gzfile(path, 'wb', compression = 9L)
  writeBin(c(out, raw(1024L)), con)
  close(con)
}

differ <- character(0)
for (to in names(files)) {
  src  <- if (to != 'zstd.tar.gz') read_bytes(file.path(from, files[[to]]))
  copy <- if (to == 'moxi_r_read.c') file.path('src', 'moxi', to) else file.path('src', 'core', 'moxi', to)
  if (!file.exists(file.path(from, files[[to]]))) stop('There is no file ', file.path(from, files[[to]]))
  if (to == 'zstd.tar.gz') {
    code <- vapply(zstd_in(file.path(from, files[[to]])), no_comments, '')
    if (identical(code, unpack(copy))) next
    differ <- c(differ, copy)
    if (!check) pack(code, copy)
    next
  }
  if (to %in% names(unreached)) src <- mark(src, unreached[[to]], upstream[[to]], to)
  if (identical(src, read_bytes(copy))) next
  differ <- c(differ, copy)
  if (check) next
  dir.create(dirname(copy), showWarnings = FALSE)
  writeBin(src, copy)
}

cat(if (!length(differ)) 'moxi\'s files are up to date.\n'
    else paste0(if (check) 'Differs: ' else 'Copied: ', differ, '\n'), sep = '')
if (check && length(differ)) quit(status = 1L)
