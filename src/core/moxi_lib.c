// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit

// The reader and the writer of moxi files: moxi's C library, in src/core/moxi/,
// unmodified but for `# nocov` comments (data-raw/sync_moxi.r copies it and adds
// them; see inst/COPYRIGHTS). Only the files directly in src/core/ are compiled,
// so its parts are by moxi_lib.c, moxi_biom_lib.c (tables in the BIOM format) and
// moxi_zstd.c. moxi_read.c makes nodes of a file's contents, for every binding,
// and src/moxi_glue.c R's lists of them, for read_moxi().

// moxi.c defines these before its first header, for files of more than 2 GiB
// where a long has 32 bits, and for flock(). Here moxi_hidden.h has headers
// before that. (macOS and the BSDs hide flock() when _XOPEN_SOURCE is asked for.)
#ifndef _WIN32
#if !defined(_XOPEN_SOURCE) && !defined(__APPLE__) && !defined(__FreeBSD__) && !defined(__NetBSD__) && !defined(__OpenBSD__) && !defined(__DragonFly__)
#define _XOPEN_SOURCE 700
#endif
#ifndef _FILE_OFFSET_BITS
#define _FILE_OFFSET_BITS 64
#endif
#endif

#include "moxi_hidden.h"
#include "moxi/moxi.c"
