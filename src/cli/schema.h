// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What the program knows of the functions: schema_data.c, which
// data-raw/cli_schema.r writes from the R package's schema, and the checks
// of arguments against it (schema.c).

#ifndef MIECO_CLI_SCHEMA_H
#define MIECO_CLI_SCHEMA_H

#include "json.h"
#include "mieco_api.h"

enum { P_COUNTS, P_TREE, P_DIST, P_CHOICE, P_INTEGER, P_NUMBER, P_LOGICAL };
enum { FROM_NONE, FROM_NORMS, FROM_ALPHA, FROM_BETA };
enum { KIND_ALPHA, KIND_DIST };

typedef struct {
  const char *name;
  int         type;       // P_*
  int         from;       // Whose names the choices are: FROM_*
  const char *choices;    // Their ids, with a space between; or NULL.
  int         numeric;    // The choices are numbers.
  double      min, max;   // NaN: none.
  int         above_min, below_max;   // The limit itself is not allowed.
  int         or_logical; // It may also be true or false.
  int         one;        // One value only.
  int         required;
  int         r_only;     // Given as a file (or `cpus`): not checked here.
  int         or_null;
  int         has_auto;
  const char *dflt;       // As the help shows it, or NULL.
  const char *desc;
} cli_param_t;

typedef struct {
  const char *metrics;    // It holds for these; NULL: for any.
  int         tree;       // ... and when `tree` is given.
  const char *arg;        // Then this argument can't be given,
  const char *is;         // ... or can't be one of these.
  const char *message;
} cli_rule_t;

#define MAX_PARAMS 16

typedef struct {
  const char *name;
  int         kind;       // KIND_*
  int         n_params;
  int         params[MAX_PARAMS];     // In CLI_PARAMS.
  int         rules, n_rules;         // In CLI_RULES.
  const char *title;
} cli_fn_t;

typedef struct { const char *name, *why; }       cli_other_t;
typedef struct { const char *id, *name, *more; } cli_name_t;

extern const cli_param_t CLI_PARAMS[];
extern const cli_rule_t  CLI_RULES[];
extern const cli_fn_t    CLI_FNS[];      // Ends with a NULL name, as those below.
extern const cli_other_t CLI_OTHERS[];   // The functions that only R runs.
extern const cli_name_t  CLI_NORMS[];

// Argument `name` of a function, or NULL.
const cli_param_t *cli_param(const cli_fn_t *fn, const char *name);
// Its place among them, or -1.
int cli_param_at(const cli_fn_t *fn, const char *name);

// 1 if `word` is one of `words`, which have a space between.
int cli_among(const char *word, const char *words);

// The words of an argument as the first of its types that they all are, else
// as text (cli_typed(), R/cli.r).
mi_json_t *cli_typed(const cli_param_t *p, const char *const *words, int n);

// What is wrong with a call.
typedef struct { const char *arg, *message, *type; } cli_problem_t;

typedef struct {
  cli_problem_t *all;
  int            n, cap;
} cli_problems_t;

// The arguments of a call (`args`, of the record), each checked and put in
// the form that the function takes (an id for its alias), as mieco_check()
// does. `inputs` are those given as files.
void cli_check_args(const cli_fn_t *fn, mi_json_t *args, const mi_json_t *inputs, cli_problems_t *out);

// A checked argument as a node.
mi_node *cli_arg_node(const cli_param_t *p, const mi_json_t *x);

#endif
