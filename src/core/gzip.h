// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Gzipped files, read and written without zlib (gzip.c), so that every
// binding finds the same damage in the same file.

#ifndef MIECO_GZIP_H
#define MIECO_GZIP_H

#include "text_out.h"

// What the n bytes of a gzipped file hold, *n_out bytes and a further NUL; or
// NULL where the file is damaged, or not complete.
char *mi_gunzip(const char *in, size_t n, size_t *n_out);

// Writes text gzipped, piece by piece, to `to`.
typedef struct mi_gz mi_gz_t;
mi_gz_t *mi_gz_new(const mi_out_t *to);
void     mi_gz_put(mi_gz_t *z, const char *s, size_t n);
void     mi_gz_end(mi_gz_t *z);

#endif
