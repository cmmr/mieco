// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit

// Included before each file of moxi's and Zstandard's: keeps the functions of moxi and
// Zstandard private to mieco's shared library. On ELF systems (Linux, BSD) a
// call to a visible function goes to the first library of the process
// that has one of that name, and R itself may be linked with another version
// of Zstandard. Windows and macOS resolve them within the library.
//
// The pragma also applies to functions that are only declared, which a system
// header's mustn't be, so the headers that those files use come first (R's,
// for the one that uses them, in moxi_glue.c).

#ifndef MOXI_HIDDEN_H
#define MOXI_HIDDEN_H

#define ZSTDLIB_VISIBLE
#define ZSTDERRORLIB_VISIBLE

#if defined(__ELF__) && defined(__GNUC__)

#include <assert.h>
#include <errno.h>
#include <fcntl.h>
#include <limits.h>
#include <locale.h>
#include <math.h>
#include <stdarg.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/file.h>
#include <sys/stat.h>
#include <sys/types.h>
#include <time.h>
#include <unistd.h>

#pragma GCC visibility push(hidden)

#endif

#endif
