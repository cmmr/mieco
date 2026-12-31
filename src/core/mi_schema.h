// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The schema: what each function takes and gives (mieco_schema()), the check
// of a call against it and against what is known of the data (mieco_check()),
// and which of the arguments apply, with their defaults (mieco_resolve()): the
// one implementation, for every binding (plans/core_schema.md).
//
//   schema_data.c     the entries as text, generated,
//   schema_read.c     as nodes; and the methods by their names
//   schema_facts.c    what is known of the data
//   schema_words.c    the words of messages; findings
//   schema_values.c   one argument's value
//   schema_rules.c    conditions, and the rules made of them
//   schema_split.c    what a `split` will give
//   schema_resolve.c  a whole request
//   call_schema.c     by name: .schema, .check, .resolve, ...

#ifndef MIECO_SCHEMA_H
#define MIECO_SCHEMA_H

#include "mieco_core.h"
#include "mieco_api.h"


//======================================================
// The data (schema_data.c). An `at` is a place in
// MI_SCHEMA_TEXT, where the text of a value begins; it
// may go on in the next strings.
//======================================================
typedef struct {
  const char *name;
  int         at;
  const char *kinds;             // Of its result, words, or NULL.
  int         split_least;       // The fewest samples that a level can have,
  int         split_one_group;   // whether one group in a level will do,
  const char *split_na_ok;       // and the arguments (words) whose missing values
} mi_schema_fn_t;                // leave no sample out, or NULL.

typedef struct { const char *from, *id; int at; } mi_schema_row_t;   // Those of a registry together.
typedef struct { const char *kind, *plots; }      mi_schema_kind_t;

extern const int              MI_SCHEMA_VERSION;
extern const char *const      MI_SCHEMA_TEXT[];
extern const mi_schema_fn_t   MI_SCHEMA_FNS[];     // By name; ends with a NULL name, as those below.
extern const mi_schema_fn_t   MI_SCHEMA_COMMANDS[];   // Those that are no function (`mieco predict`): not listed.
extern const int              MI_SCHEMA_ARGS[];
extern const int              MI_SCHEMA_N_ARGS;
extern const mi_schema_row_t  MI_SCHEMA_ROWS[];
extern const mi_schema_kind_t MI_SCHEMA_KINDS[];


//======================================================
// Entries as nodes, as mieco_schema() gives them. Each
// part is read once in a call, and then shared: nobody
// writes to them.
//======================================================
typedef struct mi_schema mi_schema_t;
mi_schema_t *mi_schema_open(mi_pool *pool);   // NULL: the call's own memory

const mi_schema_fn_t *mi_schema_fn(const char *fn);                                   // NULL: no such function
const mi_node *mi_schema_entry(mi_schema_t *s, const char *fn);                       // NULL: likewise
const mi_node *mi_schema_row(mi_schema_t *s, const char *from, const char *id);       // A registry's row, or NULL

// The id of the method, metric, norm, ... that `word` names in the registry
// `from`, or NULL.
const char *mi_schema_match(const char *from, const char *word);
// The normalizations that `word` names, or begins the names of: how many, their ids in *hits.
int         mi_schema_norms(const char *word, const char ***hits);

// Argument `name` of an entry (or of a kind of result that plot_mieco_<kind>
// draws), or NULL.
const mi_node *mi_schema_arg(mi_schema_t *s, const char *fn, const char *name);


//======================================================
// What is wrong with a request.
//======================================================
typedef struct {
  const char    *arg;       // The argument that it is about, or NULL: the data alone.
  const char    *message;   // A sentence.
  const char    *type;      // "missing", "invalid" or "data".
  const char    *code;      // What it is, whatever the words: ?mieco_resolve, "Codes".
  const mi_node *samples;   // Text, or NULL: the samples (of an error that a binding found),
  const mi_node *columns;   // the columns of the metadata,
  const mi_node *levels;    // the levels
  const mi_node *features;  // and the features concerned.
} mi_finding_t;

typedef struct { mi_finding_t *all; int n, cap; } mi_findings_t;

void     mi_finding_add(mi_findings_t *all, const mi_finding_t *f);
mi_node *mi_findings_node(mi_pool *pool, const mi_findings_t *all);   // As mieco_resolve()'s `problems`.


//======================================================
// A request: the arguments of mieco_resolve(). NULL for
// one not given.
//======================================================
typedef struct {
  const char    *fn;
  const mi_node *entry;      // NULL: that of `fn`.
  const mi_node *args;       // A list by name.
  const mi_node *data;       // A data frame, or a summary of one, as a list.
  const mi_node *kind;       // A result, or its kinds.
  const mi_node *supplies;
  const mi_node *labels;
  int            key_defaults;   // Whether a study's keys stand for what `args` lacks: mi_key_defaults()'.
} mi_request_t;

typedef struct {
  const char    *method;     // The function of a wrapper's method, or NULL.
  mi_findings_t  problems;   // None: the request is good, and
  mi_node       *args;       // these are the arguments as the function reads
  const char   **as_given;   // them. Of each: its name if it is as it was given,
                             // the same node; else NULL.
  mi_node       *notes, *params, *choices;   // (The last two with `full`.)
} mi_answer_t;

void mi_schema_resolve(const mi_request_t *q, int full, mi_answer_t *a);

// The arguments that function `fn` takes when its selector names `chosen` (NULL:
// its default; "": none), each with its spec, by name: its own, those of the method,
// and what a plot of the kinds `kinds` (or NULL: of any) takes.
mi_node *mi_schema_takes(mi_schema_t *s, mi_pool *pool, const char *fn, const char *chosen, const mi_node *kinds);

#endif
