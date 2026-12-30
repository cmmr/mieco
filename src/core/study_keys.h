// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What a study says of its samples, in place of an argument that a call lacks
// (plans/core_moxi.md, "Keys"): whom each sample is of (`subject_key`), when it was taken
// (`time_key`), in which batch it was processed (`batch_key`), and which are negative
// controls (`samp_category`). Only when the user has turned such key defaults on; then every
// function that takes such an argument takes it from the study of `data`, or, without `data`,
// of `counts`, and says so.

#ifndef MIECO_STUDY_KEYS_H
#define MIECO_STUDY_KEYS_H

#include "frame.h"
#include "moxi_read.h"

// Whether key defaults are on: as the binding's own setting has it, 1 or 0; or, where that says
// nothing (-1), the environment variable MIECO_KEY_DEFAULTS, which is read here alone. An
// input error when that is neither 1, true, 0, false nor empty.
int mi_key_defaults(int said);

// The setting that a binding gives as a logical; -1 for NULL.
int mi_key_setting(const mi_node *x);

// An argument that a study's key stands for, and which (MI_KEY_*).
typedef struct { const char *arg; int key; } mi_key_use_t;
#define MI_MAX_KEY_USES 8

// Whether `name` is that of a key: "subject", "time", "batch" or "controls".
int mi_key_named(const char *name);

// Those of a call of `fn` with `args`, which are by name: the arguments that `fn`, or
// the method that a wrapper such as da_test() runs, takes and that weren't given. (An argument
// given as NULL was given.) Of the values, only those of `test`, `measure`, `strata` and
// `permutations` are read. How many.
int mi_key_uses(const char *fn, const mi_node *args, mi_key_use_t *use);

// The columns of a study by MI_KEY_*, from text with the names of keys; NULL for those that
// it hasn't, or for all when `x` is NULL.
void mi_key_columns(const mi_node *x, const char *column[MI_N_ROLES]);

// `args` with what the study's keys stand for, by the name of a column, marked with
// `.key`: the key's word in a file. `said`: mi_key_defaults()'; when off, nothing is
// filled in. The attribute `.no_keys` of the arguments then has, by argument, what an error is to
// add that one is missing: that the study can't say either, or what it would say.
const mi_node *mi_key_fill(const char *fn, const mi_node *args, const char *const column[MI_N_ROLES], int said);

// The columns that the marked ones among `args` name, by argument, and the words of
// their keys; 0 when there is none.
int mi_key_marks(const mi_node *args, mi_node **columns, mi_node **words);

// Says which columns were taken so: one line, a message of class "mieco_keys".
void mi_key_say(const char *fn, const mi_node *args);

// Of that line, what is said of one argument of `fn` (a wrapper's method; or NULL).
const char *mi_key_text(const char *fn, const char *arg, const char *column, const char *word);

// The end of an error of a required argument that wasn't given: a sentence of `.no_keys`, or "".
const char *mi_no_key(const mi_frame_t *f, const char *arg);

#endif
