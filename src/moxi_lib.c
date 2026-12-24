// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit

// The reader of moxi files, for read_moxi(): moxi's C library, in src/moxi/,
// unmodified but for `# nocov` comments (data-raw/sync_moxi.r copies it and
// adds them; see inst/COPYRIGHTS). R compiles only the files directly in src/,
// so its parts are compiled by moxi_lib.c, moxi_zstd.c and moxi_glue.c, without
// the writer, which mieco doesn't use.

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
