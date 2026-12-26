// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit

// Zstandard (Meta Platforms, BSD-3-Clause), as one file, without its comments
// (data-raw/sync_moxi.r takes them out; see moxi_lib.c and inst/COPYRIGHTS).
// moxi files are compressed with it. The file is in src/core/moxi/zstd.tar.gz with
// its two headers, and Makevars and CMakeLists.txt unpack them before this is
// compiled.

#include "moxi_hidden.h"

// Under the address and memory sanitizers (CRAN runs both) Zstandard would call
// their functions itself, which it declares where everything is hidden, so the
// library couldn't be linked.
#define ZSTD_ASAN_DONT_POISON_WORKSPACE 1
#define ZSTD_MSAN_DONT_POISON_WORKSPACE 1

#include "moxi/zstd.c"
