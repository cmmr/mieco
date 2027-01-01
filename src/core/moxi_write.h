// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Datasets of moxi's made from nodes: a study (a count table, the metadata of
// its samples, the taxonomy and the tree of its features), and its table as a
// BIOM file. The opposite of moxi_read.h. All of it is written with moxi's own
// library (moxi/moxi.h, moxi/moxi_biom.h).

#ifndef MIECO_MOXI_WRITE_H
#define MIECO_MOXI_WRITE_H

#include "formula.h"     // mi_names_t
#include "frame.h"
#include "moxi_read.h"

// What a study is, in memory. Any part but the first may be NULL.
typedef struct {
  const mi_node *counts;     // A count table in any form that mi_table_read()
                             // takes, or NULL: the samples are those of `data`.
  int            margin;     // Where its samples are, unless it says so itself.
  const char    *matrix;     // The name that the matrix gets.
  const mi_node *data;       // A data frame. By its row names, or in the order of
                             // the samples when it has none.
  const mi_node *taxonomy;   // Text: features by ranks, with row names or in order.
  const mi_node *tree;       // Of class "phylo".
  const mi_node *samples;    // Without counts: their names, when they are not those of
                             // the rows of `data`.
  const char    *key[MI_N_KEYS];   // Columns of `data` that are the file's keys, or NULL.
} mi_study_t;

// `keys`, text with the names "subject", "time" and "batch" or a list of it, as the keys of a
// study. An input error of `keys` when it is something else.
void mi_study_keys(const mi_node *keys, mi_study_t *s);

// The places of a study's objects, MOXI_NONE for those that it hasn't.
typedef struct {
  uint32_t samples, features;       // Axes.
  uint32_t matrix;
} mi_study_at_t;

// Adds a study to a writer that has nothing yet. An input error of the argument
// `counts`, `data`, `taxonomy` or `tree` when one can't be kept: two samples of one
// name, say. Axes are named "sample" and "feature"; the tree "phylogeny", and the
// classification "taxonomy". The subjects that a key names are entries of an axis
// "subject", and the column refers to them. An input error of `keys` when there is no
// such column, or it can't be what the key says.
void mi_moxi_add_study(moxi_writer *w, const mi_study_t *s, mi_study_at_t *at);

// The columns of a data frame as fields of an axis whose entries have the names `ids`.
// `key`: the columns, if any, that are the samples' keys: that of the subjects is written as
// references to them, those of `from` (a dataset that the writer has, or NULL) when it has all
// of them, and that of the batches as text or a factor. What `from` says of a column of its
// samples holds for one of the same name: its attributes, and that it refers to an axis, when
// all of its values are entries of that.
void mi_moxi_add_data(moxi_writer *w, uint32_t axis, const mi_node *data, const mi_node *ids, const char *const key[MI_N_KEYS], moxi_file *from);

// A tree over such an axis, called `name`: its number, or MOXI_NONE when it is none. Without
// `lost`, the tips must all be entries, or there is no tree; with it, the others are left out, and
// their names added there, unless none is one. (Distances are as they were: the nodes stay.)
uint32_t mi_moxi_add_tree(moxi_writer *w, uint32_t axis, const char *name, const mi_node *tree, const mi_node *ids, mi_names_t *lost);

// A classification of an axis, "taxonomy", and its ranks as fields.
void mi_moxi_add_taxonomy(moxi_writer *w, uint32_t axis, const mi_node *taxonomy, const mi_node *ids);

// All of a file, with the keys that `s` gives (moxi_derive.h has the rest of what a study is changed by).
moxi_file *mi_moxi_with_keys(moxi_file *f, const mi_study_t *s);

// A writer of a dataset in memory, and the dataset that it makes, both kept
// until the call ends (mi_moxi_keep()). `check`: every rule of the format, when it is
// finished; not needed of a file that was checked, with nothing new but a step of the history.
moxi_writer *mi_moxi_new(void);
moxi_writer *mi_moxi_writer(int check);
moxi_file   *mi_moxi_finish(moxi_writer *w);

// Ends the call with the writer's own error, unless `rc` is MOXI_OK.
void mi_moxi_ok(moxi_writer *w, int rc);

// Whether a column can be what key MI_KEY_* says: text, numbers or a factor for a
// subject or a batch; and for a time, numbers, dates or a factor.
int mi_moxi_key_fits(int key, const mi_node *x);

// Arrays from nodes: the number of the new array. MOXI_NONE for what moxi has no
// type for (a column that is a matrix, or a list of lists).
uint32_t mi_moxi_strings(moxi_writer *w, const char *const *s, size_t n);
uint32_t mi_moxi_column(moxi_writer *w, const mi_node *x);

// Attributes of an owner: one text (NULL: a missing one), and a sequence of them.
void mi_moxi_text(moxi_writer *w, uint8_t owner_type, uint32_t owner, const char *key, const char *value);
void mi_moxi_texts(moxi_writer *w, uint8_t owner_type, uint32_t owner, const char *key, const char *const *value, size_t n);

// Matrix `matrix` of a dataset as a BIOM table, JSON or (`table`) text, made at `date`:
// microseconds since 1970.
void mi_biom_write(const mi_out_t *out, moxi_file *f, uint32_t matrix, int table, double date);

// A dataset as a moxi file, written at `date`: piece by piece to `out`, or, when that
// is NULL, to the file `path` (UTF-8 on Windows), which is complete or absent.
void mi_moxi_save(const mi_out_t *out, const char *path, moxi_file *f, double date);

// What files say wrote them: "mieco 0.1.0 (moxi-c 0.7.0)", and "mieco 0.1.0".
const char *mi_moxi_program(void);
const char *mi_program(void);

#endif
