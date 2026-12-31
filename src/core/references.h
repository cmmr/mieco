// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The references that mieco cites (references_data.c, written by
// data-raw/references.r from R/references.r), and what list_references() and
// methods_text() read in their text. Ported from mieco's own R code (MIT, the
// owner's): parse_reference() (R/references.r), methods_cite() and
// methods_reference() (R/methods_text.r), as they were on 2026-12-30.

#ifndef MIECO_REFERENCES_H
#define MIECO_REFERENCES_H

#include "frame_data.h"

typedef struct { const char *key, *text; } mi_reference_t;   // In the order of the keys' bytes.
extern const mi_reference_t MI_REFERENCES[];                  // Ends with a NULL key, as the next.
extern const mi_words_t     MI_HELP_TITLES[];                 // Of the functions that methods_text() has no sentence for.

const mi_reference_t *mi_reference(const char *key);   // Or NULL.

// "Authors (Year). Title. *Source*, ...", in parts: NULL (MI_NA_INT) for what it lacks.
typedef struct { const char *authors, *title, *source, *doi; int year; } mi_cited_t;
void mi_reference_read(const char *text, mi_cited_t *out);

// How a text cites it: "Bray & Curtis 1957"; its key when it has no authors or no year.
const char *mi_reference_label(const mi_reference_t *r);

// The text as plain text, or as markdown.
const char *mi_reference_text(const char *text, int markdown);

#endif
