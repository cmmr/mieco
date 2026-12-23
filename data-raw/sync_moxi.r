# Copies moxi's reader, unmodified, from a checkout of
# github.com/cmmr/moxi into src/moxi/: the C library, the decoder of the
# Zstandard library it bundles, and the file that turns a moxi file into R
# lists. src/moxi_lib.c, src/moxi_zstd.c and src/moxi_glue.c compile them.
# The three files of Zstandard go into src/moxi/zstd.tar.gz, which
# src/Makevars unpacks when the package is built.
# Never edit the copies: change moxi, then run this from the package root:
#
#     Rscript data-raw/sync_moxi.r            copy
#     Rscript data-raw/sync_moxi.r --check    fail when a copy differs
#
# The moxi checkout is ../moxi, or the folder given as another argument.
# When the version of moxi or of Zstandard changes, change it in
# inst/COPYRIGHTS too.

args  <- commandArgs(trailingOnly = TRUE)
check <- '--check' %in% args
from  <- setdiff(args, '--check')
if (!length(from)) from <- file.path('..', 'moxi')
stopifnot(length(from) == 1L, file.exists('DESCRIPTION'), dir.exists(from))

files <- c(
  'moxi.c'           = 'c/moxi.c',
  'moxi.h'           = 'c/moxi.h',
  'moxi_r_read.c'    = 'r/src/moxi_r_read.c',
  'LICENSE.txt'      = 'LICENSE',
  'LICENSE-zstd.txt' = 'c/vendor/zstd/LICENSE' )

zstd <- c('zstddeclib.c', 'zstd.h', 'zstd_errors.h')  # in c/vendor/zstd
pack <- file.path('src', 'moxi', 'zstd.tar.gz')

read_bytes <- function (path) if (file.exists(path)) readBin(path, 'raw', file.size(path))

differ <- character(0)
for (to in names(files)) {
  src  <- read_bytes(file.path(from, files[[to]]))
  copy <- file.path('src', 'moxi', to)
  if (is.null(src)) stop('There is no file ', file.path(from, files[[to]]))
  if (identical(src, read_bytes(copy))) next
  differ <- c(differ, copy)
  if (check) next
  dir.create(dirname(copy), showWarnings = FALSE)
  writeBin(src, copy)
}

# A gzipped tar archive of files, under their base names. Written here, field
# by field, so that it has no dates, user names or anything else of the
# machine in it, and is the same bytes for the same files.
write_tar_gz <- function (archive, paths) {
  field <- function (x, width) {
    x <- if (is.numeric(x)) c(charToRaw(sprintf('%0*o', width - 1L, x)), as.raw(0)) else charToRaw(x)
    c(x, raw(width - length(x)))
  }
  con <- gzfile(archive, 'wb', compression = 9L)
  on.exit(close(con))
  for (path in paths) {
    size <- file.size(path)
    head <- c(
      field(basename(path), 100L), field(420, 8L), field(0, 8L), field(0, 8L),  # name, mode 0644, uid, gid
      field(size, 12L), field(0, 12L), charToRaw('        '), charToRaw('0'),    # size, mtime, checksum, type
      raw(100L), field('ustar', 6L), charToRaw('00'), raw(32L + 32L + 8L + 8L + 155L + 12L) )
    stopifnot(length(head) == 512L)
    head[149:156] <- c(charToRaw(sprintf('%06o', sum(as.integer(head)))), as.raw(0), charToRaw(' '))
    writeBin(head, con)
    writeBin(readBin(path, 'raw', size), con)
    writeBin(raw((512 - size %% 512) %% 512), con)
  }
  writeBin(raw(1024L), con)
}

# The archive is rewritten only when a file in it differs from its source.
tmp <- tempfile('zstd')
dir.create(tmp)
if (file.exists(pack)) utils::untar(pack, exdir = tmp)
same <- TRUE
for (f in zstd) {
  src <- read_bytes(file.path(from, 'c', 'vendor', 'zstd', f))
  if (is.null(src)) stop('There is no file ', file.path(from, 'c', 'vendor', 'zstd', f))
  if (!identical(src, read_bytes(file.path(tmp, f)))) same <- FALSE
}
if (!same) {
  differ <- c(differ, pack)
  if (!check) write_tar_gz(pack, file.path(from, 'c', 'vendor', 'zstd', zstd))
}
unlink(tmp, recursive = TRUE)

cat(if (!length(differ)) 'src/moxi/ is up to date.\n'
    else paste0(if (check) 'Differs: ' else 'Copied: ', differ, '\n'), sep = '')
if (check && length(differ)) quit(status = 1L)
