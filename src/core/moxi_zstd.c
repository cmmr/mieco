// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit

// The decoder of Zstandard (Meta Platforms, BSD-3-Clause), as one file,
// without its comments (data-raw/sync_moxi.r takes them out; see moxi_lib.c and
// inst/COPYRIGHTS). moxi files are compressed with Zstandard. The file is in src/core/moxi/zstd.tar.gz with its two headers, and
// Makevars and CMakeLists.txt unpack them before this is compiled.

#include "moxi_hidden.h"
#include "moxi/zstddeclib.c"
