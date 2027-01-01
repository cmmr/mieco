// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// A file made from others: what it keeps of them, and what it says of them
// (plans/core_moxi.md, 7). It keeps all that the file holds which it is made from, unless
// the call gives something else in the place of a part; it lists the files that were read in
// `derived_from`; and it has their histories, and a step for what was done (moxi's
// spec/standard-usage.md, U3.6 and U4.5). Said in notes: what can't be kept, and why.

#ifndef MIECO_MOXI_DERIVE_H
#define MIECO_MOXI_DERIVE_H

#include "moxi_write.h"
#include "step_ran.h"

// Other moxi files that a call read, beside the one that is changed: the metadata's, say.
typedef struct {
  moxi_file  **f;
  const char **name;   // What they are called in a note.
  int          n;
  int          known;  // These are all: a step says so, also when there is none.
} mi_parents_t;
void mi_parents_add(mi_parents_t *p, moxi_file *f, const char *name);

// To a writer that has just got all of `f` (NULL: that has a study of its own): that it comes from `f`
// and the others, and the steps of these, after those of `f`; one that they have in common is there
// once. (Of an `f` in memory, `derived_from` is there already; with others, leave it out first.)
void mi_moxi_join(moxi_writer *w, moxi_file *f, const mi_parents_t *others);

// A step of mieco's for the history. Its `inputs` are the hashes of `f` and of the others: of a
// dataset in memory, those of the files that it came from. They are not known when there
// is no `f`, and `others->known` is 0. `citations`: text, or NULL, not known. `ran`: what it ran with,
// and for how long, which the environment variables of mi_ran_told() can change.
void mi_moxi_step(moxi_writer *w, moxi_file *f, const mi_parents_t *others, const char *action, const char *parameters, const mi_node *citations, mi_ran_t ran);

// What `f` becomes by what a call gives with it. All is kept but:
// - The metadata of `s` (whose columns are fields of the samples) take the place of the columns of the
//   same names, or, when `whole`, of all. A column of that name that belongs to the rows of
//   `matrix` goes, too. But a column that says what that of the file does stays as it is there, with
//   its type and the reasons for its missing values. What the file says of a column holds for the new one: its unit, its description,
//   that it is a key, and the axis that it refers to.
// - The tree of `s` takes the place of the one of the features of `matrix`, and a taxonomy that of theirs.
// - With `choose`, `matrix` is the file's default.
// - What the file says of a result of mieco's that it holds itself goes with `drop_result`, or when
//   its values were among columns that go.
typedef struct {
  uint32_t            matrix;        // MOXI_NONE: none is used.
  int                 whole, choose, drop_result;
  const mi_parents_t *others;        // Or NULL.
} mi_revise_t;
moxi_file *mi_moxi_revise(moxi_file *f, const mi_study_t *s, const mi_revise_t *how);

// A study in another form (`mieco convert`, mieco.Dataset.save()): `s` alone, or the file `f` with
// what `s` gives in the place of its parts, as above with `whole`; and the number of the matrix in
// it. `matrix`: the name of the one that is used, where the call says it, or NULL: as
// mi_moxi_parts() has it. For a moxi file (`moxi`) the history has a step, when the study came from one.
// The arrays of a file that are kept are copied as they are stored, not compressed again: so the same
// study has the same content, whichever program writes it, but not always the same bytes.
// `taken`: what was read of `f` is the result in it, of which `s` has the values. When that is a table of
// counts, its matrix is the one that is used; else only a moxi file can have all of `f`, and a BIOM table
// is made of the values.
typedef struct {
  moxi_file          *f;
  int                 taken;
  const char         *matrix;
  const mi_source_t  *src;
  const mi_parents_t *others;
  int                 moxi;
  double              date;          // For the step: microseconds since 1970,
  double              began;         // when the conversion began, by mi_seconds(),
  const char         *environment;   // and mi_environment().
} mi_convert_t;
void mi_study_convert(const mi_study_t *s, const mi_convert_t *how, moxi_file **out, uint32_t *number);

// Says in a note what a BIOM table of a matrix leaves out of its dataset, if anything. `more`: what
// else there was, or NULL.
void mi_biom_leaves(moxi_file *f, uint32_t matrix, int table, const mi_node *more);

#endif
