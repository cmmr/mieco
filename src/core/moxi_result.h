// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// A result of mieco's in a moxi file, and back (plans/core_moxi.md, 4;
// plans/cli.md, "Result files"). The file holds the study that the call was given;
// the result by the format's own conventions (spec/standard-usage.md, U6),
// for any program that reads moxi files; a row of the history; and, under the
// namespace `mieco:` (U2.1), what makes the same R object, or Python Result, of it again.

#ifndef MIECO_MOXI_RESULT_H
#define MIECO_MOXI_RESULT_H

#include "json.h"
#include "moxi_derive.h"

// The version of what the namespace holds, which this reads and writes.
#define MI_RESULT_VERSION 2

// What a result file has beside the result. All may be NULL.
typedef struct {
  moxi_file       *base;      // A file that the call was given: all of it goes along,
  const char      *used;      // with the name of the matrix of it that the call used.
  mi_study_t       study;     // What else it was given (`counts` not with a base).
  const mi_node   *dm;        // Distances that it was given as a table.
  mi_parents_t     others;    // Further moxi files that it was given.
  const mi_json_t *call;      // The record of the call.
  const char      *methods;   // methods_text()'s, which the command-line programs give:
  const mi_node   *references;   // text, with names.
  double           date;      // For the history: microseconds since 1970.
} mi_result_from_t;

// The dataset that a result file holds, kept until the call ends.
moxi_file *mi_result_dataset(const mi_node *x, const mi_result_from_t *from);

// Whether the result in a file, if any, has the values of field `name` of axis `axis`.
int mi_result_refers(moxi_file *f, const char *axis, const char *name);

// Whether a file holds a result of mieco's.
int mi_result_in(const moxi_file *f);

// The result in it. An input error of `src` when the file was changed so that it is
// no result any more, or when a later mieco wrote it.
mi_node *mi_result_take(moxi_file *f, const mi_source_t *src);

// The name of the matrix of samples by features that the result in a file is, or NULL.
const char *mi_result_counts(moxi_file *f);

// The text of the record of the call that made it, or NULL.
const char *mi_result_call(moxi_file *f);

// The name of the matrix, or the axis, that holds the result itself, for what is made
// from it (`computed_from`), or NULL.
const char *mi_result_object(moxi_file *f);

// The name of the matrix of a file that a call used, `matrix` or the one that the
// file names; or, when it `taken` the result in it, mi_result_object().
const char *mi_result_used(moxi_file *f, const char *matrix, int taken);

// Whether a file has no count table beside the result: none was given, or known.
int mi_result_alone(moxi_file *f);

// Whether a result is of one of the kinds (`.mieco`'s), words with a space between.
int mi_result_is(const mi_node *x, const char *kinds);

#endif
