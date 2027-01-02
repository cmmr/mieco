// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// moxi files and tables of the BIOM format, opened, and what mieco takes from
// one, as nodes, for every binding: the counts of one matrix, the metadata of
// its samples, and the taxonomy and the tree of its features. All of it is
// read with moxi's own library (moxi/moxi.h, moxi/moxi_biom.h), whose
// `moxi_file` is an open file or a dataset in memory alike. The parts are
// ported from mieco's R code: moxi_part() and what it calls
// (R/moxi_object.r), whose results these are, of what read_moxi() returns.
// moxi_write.h makes datasets and files.

#ifndef MIECO_MOXI_READ_H
#define MIECO_MOXI_READ_H

#include "text_out.h"
#include "mieco_api.h"
#include "moxi/moxi.h"

enum { MI_MOXI_COUNTS = 1, MI_MOXI_DATA = 2, MI_MOXI_TREE = 4, MI_MOXI_TAXONOMY = 8 };

typedef struct {
  const char *matrix;     // The matrix's name.
  int         margin;     // Where its samples are: 1 (rows) or 2 (columns).
  mi_node    *samples, *features;   // Their names, in the matrix.
  mi_node    *counts;     // A matrix as it is stored, with names, and `margin`
                          // as its attribute `.margin`.
  mi_node    *data;       // A data frame (frame_data.h), a row per sample of the
                          // matrix; NULL: the file has no metadata of them.
  mi_node    *taxonomy;   // Text: the features of the matrix by the ranks. NULL:
                          // none.
  mi_node    *tree;       // Of class "phylo", numbered as read_tree()'s. NULL:
                          // none.
  const char *more_trees, *more_taxonomies;   // To be said as a warning by who wants
                          // it: there are several, with no usual name, and the
                          // first is taken; else NULL.
} mi_moxi_t;

// A moxi file: the n bytes at `bytes`, or, when they are NULL, the file `path`,
// whose name is UTF-8 on Windows. The whole file is checked, with its
// hash: an input error of `src` when it breaks a rule of the format.
moxi_file *mi_moxi_open(const char *path, const char *bytes, size_t n, const mi_source_t *src);

// 1 for the start of a table of the BIOM format: JSON's `{`, or a table of text
// whose header begins with `#OTU ID` (2), or HDF5, which mi_moxi_biom() refuses (3).
enum { MI_BIOM_JSON = 1, MI_BIOM_TABLE = 2, MI_BIOM_HDF5 = 3 };
int mi_biom_form(const char *s, size_t n);

// Such a table as a dataset in memory: its samples, features and counts, their
// metadata, and the taxonomy. An input error of `src` when it is none, or
// has two samples or features of one name. A warning says which columns of metadata got another name, as
// theirs differs from one before it by letter case alone: NAME_1; but not
// of a table that was read before (`again`). `text` stays the caller's.
moxi_file *mi_moxi_biom(const char *text, size_t n, const mi_source_t *src, int again);

// `want` of the matrix `matrix` of a file (NULL: the one that the file names, or
// its first). An input error, of `src`, when it has no such matrix, or when
// that is no table with samples on one side alone.
void mi_moxi_parts(moxi_file *f, const char *matrix, int want, const mi_source_t *src, mi_moxi_t *out);

// The matrix `matrix` of a file as distances (a `dist`, with its `method` where the file
// says one), or NULL when it is one of samples by features, not over the entries of
// one axis. An input error of `src` when the file has none of that name, or
// when it is square but holds no distances.
mi_node *mi_moxi_distances(moxi_file *f, const char *matrix, const mi_source_t *src);

// Whether a value per sample says what each is in MIxS's words (`samp_category`,
// MIXS:0001383): text, or a factor, of nothing but them. And those values as whether a
// sample is a negative control: missing where that isn't known, and for what is neither
// that nor a sample (a positive control, a PCR standard, "Other").
int      mi_is_category(const mi_node *x);
mi_node *mi_category_negative(const mi_node *x);

// The field of an owner that is called so, whatever the case of the letters A to Z, or MOXI_NONE: no two
// of one owner can have names that differ in that alone.
uint32_t mi_moxi_field(const moxi_file *f, uint8_t owner_type, uint32_t owner, const char *name);

// The tree (`trees`), or the classification, of an axis that mi_moxi_parts() takes: the one
// called "phylogeny" ("taxonomy"), in any letter case, else the first. MOXI_NONE: there is none.
// `several`: as `more_trees` above, or NULL.
uint32_t mi_moxi_pick(moxi_file *f, uint32_t axis, int trees, const char **several);

// A column of a file, as mi_moxi_parts() has them.
mi_node *mi_moxi_column_at(moxi_file *f, uint32_t array, const mi_source_t *src);

// The values of an array of a file, whatever holds it, as a node of the type `type`:
// numbers with their bits as they are, the codes of an enum as those of a factor,
// references as the names that they stand for. NULL when it is of another kind.
mi_node *mi_moxi_values(moxi_file *f, uint32_t array, int type);

// Files and writers that are closed when the call ends, however it does (call.c,
// mi_call_reset()), and the memory that moxi's library takes for them: it is freed
// then, too. The files above are of these.
moxi_allocator mi_moxi_memory(void);
moxi_file     *mi_moxi_keep(moxi_file *f);
moxi_writer   *mi_moxi_keep_writer(moxi_writer *w);
void           mi_moxi_let_go(void);
void           mi_moxi_drop_arrays(void);   // Those that an error left half read: before any file is closed.

// What outlives the call: after mi_moxi_lasting(), until the call ends, the files
// opened and made can. An error still frees them; mi_moxi_outlive(), when nothing can
// fail any more, leaves all their memory to them. And mi_moxi_take() gives a file that
// is kept to the caller, who closes it.
void       mi_moxi_lasting(void);
void       mi_moxi_outlive(void);
moxi_file *mi_moxi_take(moxi_file *f);

#endif
