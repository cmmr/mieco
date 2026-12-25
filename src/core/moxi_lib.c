// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit

// The reader of moxi files: moxi's C library, in src/core/moxi/, unmodified but
// for `# nocov` comments (data-raw/sync_moxi.r copies it and adds them; see
// inst/COPYRIGHTS). Only the files directly in src/core/ are compiled, so its
// parts are by moxi_lib.c and moxi_zstd.c, without the writer, which mieco
// doesn't use. moxi_read.c makes nodes of a file's contents, for every binding,
// and src/moxi_glue.c R's lists of them, for read_moxi().

#define MOXI_NO_WRITER

// moxi.c defines these before its first header, for files of more than 2 GiB
// where a long has 32 bits. Here moxi_hidden.h has headers before that.
#ifndef _WIN32
#ifndef _XOPEN_SOURCE
#define _XOPEN_SOURCE 700
#endif
#ifndef _FILE_OFFSET_BITS
#define _FILE_OFFSET_BITS 64
#endif
#endif

#include "moxi_hidden.h"
#include "moxi/moxi.c"
