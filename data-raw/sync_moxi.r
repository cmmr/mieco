# Copies moxi's reader, unmodified, from a checkout of
# github.com/cmmr/moxi into src/moxi/: the C library, the decoder of the
# Zstandard library it bundles, and the file that turns a moxi file into R
# lists. src/moxi_lib.c, src/moxi_zstd.c and src/moxi_glue.c compile them.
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
  'zstd.tar.gz'      = 'c/vendor/zstd/zstd-decoder.tar.gz',
  'LICENSE.txt'      = 'LICENSE',
  'LICENSE-zstd.txt' = 'c/vendor/zstd/LICENSE' )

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

cat(if (!length(differ)) 'src/moxi/ is up to date.\n'
    else paste0(if (check) 'Differs: ' else 'Copied: ', differ, '\n'), sep = '')
if (check && length(differ)) quit(status = 1L)
