// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What the program knows of the functions as commands: schema_data.c, which
// data-raw/cli_schema.r writes from the R package's schema. What a call's arguments
// must be is the core's to say (core/mi_schema.h).

#ifndef MIECO_CLI_SCHEMA_H
#define MIECO_CLI_SCHEMA_H

#include "json.h"
#include "mi_schema.h"


//======================================================
// The types of arguments (?mieco_schema, "Arguments").
// The first are R objects, and files here.
//======================================================
enum {
  P_NONE = 0,
  P_COUNTS, P_METADATA, P_DIST, P_TREE, P_RESULT, P_ORDINATION, P_ALPHA, P_TABLE, P_OBJECT,
  P_CHOICE, P_INTEGER, P_NUMBER, P_LOGICAL, P_STRING, P_SAMPLES, P_COLUMNS, P_FEATURES, P_LEVELS, P_RANK, P_MODEL, P_FORMULA,
  P_COLUMN_SETS, P_LIST,
  P_VALUES, P_MATRIX, P_FUNCTION      // Forms only.
};
#define BIT(type) (1u << (type))

enum { DFLT_NONE, DFLT_TEXT, DFLT_NUMBER, DFLT_LOGICAL, DFLT_SET };   // SET: an expression of R's.

#define MAX_FORMS 7
typedef struct {
  const char   *name;
  unsigned char type;               // P_*
  unsigned char forms[MAX_FORMS];   // Others that it takes, in order; then 0.
  const char   *from;       // Whose names the choices are: a registry's
                            // (mi_schema_match()), or NULL.
  const char   *choices;    // Their ids, with a space between; or NULL.
  int           numeric;    // The choices are numbers.
  double        min, max;   // NaN: none.
  int           above_min, below_max;   // The limit itself is not allowed.
  int           max_n;      // At most so many values; 0: any number.
  int           required;
  int           r_only;     // Given as a file (or `cpus`): not checked here.
  int           has_auto;
  int           varied;     // da_sensitivity() varies it: "NA" among its values is the base run's.
  int           dflt_is;    // DFLT_*
  const char   *dflt;       // As the help shows it (several with a space between), or NULL.
  const char   *desc;
} cli_param_t;


//======================================================
// The functions, and the methods of those that run one
// of several.
//======================================================
#define MAX_PARAMS 48

typedef struct {
  const char *id, *name;
  int         params, n_params;   // Its own arguments, in CLI_ARGS.
} cli_method_t;

typedef struct {
  const char *name;
  const char *kinds;        // Of its result, the first the most specific; or NULL.
  int         params, n_params;       // In CLI_ARGS, which has their places in CLI_PARAMS.
  const char *parts;        // Of the result, for --part, or NULL.
  const char *plots;        // Of the result, the default first, or NULL.
  const char *selector;     // The argument that chooses the method, or NULL.
  int         methods, n_methods;     // In CLI_METHODS.
  const char *title;
  const char *draws;        // The plot that it is: plot_<draws>(), of a result in a file; or CLI_OWN, of a
                            // table, which its result says how to draw (core/call_drawn.h). Or NULL.
} cli_fn_t;

#define CLI_OWN "own"

// A plot that the core draws of a kind of result, and its arguments: as a
// function's, the last being those of a split result (n_split) and those
// that every figure takes (n_graphic).
typedef struct {
  const char *kind, *plot;
  cli_fn_t    fn;
  int         n_split, n_graphic;
} cli_figure_t;

typedef struct { const char *name, *why; }       cli_other_t;
typedef struct { const char *task, *fns; }       cli_task_t;

extern const cli_param_t  CLI_PARAMS[];
extern const short        CLI_ARGS[];
extern const cli_method_t CLI_METHODS[];
extern const cli_fn_t     CLI_FNS[];      // Ends with a NULL name, as those below.
extern const cli_figure_t CLI_FIGURES[];
extern const cli_method_t CLI_MODELS[];   // Of `mieco predict`: by the kind of the model, its `id`.
extern const cli_other_t  CLI_OTHERS[];   // The functions that only R runs.
extern const cli_task_t   CLI_TASKS[];    // CLI_FNS by what they are for.


//======================================================
// A function with the arguments that a command has:
// cli_specs(). Those of the method chosen come after its
// own.
//======================================================
typedef struct {
  const cli_fn_t     *fn;
  const cli_method_t *method;             // Or NULL.
  int                 n;
  const cli_param_t  *param[MAX_PARAMS];
} cli_specs_t;

// `chosen`: the word that names the method, or NULL for the default one; "" for
// none.
cli_specs_t *cli_specs(const cli_fn_t *fn, const char *chosen);

// Whether a command is `mieco predict`, whose arguments are those of the model's kind; and
// these, for the model `x`, or NULL when it is none.
int                cli_predicts(const cli_fn_t *fn);
const cli_specs_t *cli_model_specs(const cli_fn_t *fn, const mi_node *x);

// Argument `name`, or NULL; and its place among them, or -1.
const cli_param_t *cli_param(const cli_specs_t *s, const char *name);
int                cli_param_at(const cli_specs_t *s, const char *name);

// Its types, as bits.
unsigned cli_types(const cli_param_t *p);

// How an argument takes a file: cli_file_form().
enum { FORM_NO, FORM_PATH, FORM_AT, FORM_TABLES };
int cli_file_form(const cli_param_t *p);
// What the file can be, as bits: cli_wants().
unsigned cli_wants(const cli_param_t *p);
// Whether it takes a table whose samples may be on either side: cli_sided().
int cli_sided(const cli_param_t *p);

// Whether its values, text or features, can have names, "name=value": cli_by_name().
int cli_by_name(const cli_param_t *p);

// 1 if `word` is one of `words`, which have a space between.
int cli_among(const char *word, const char *words);

// The words of an argument as the first of its types that they all are, else
// as text (cli_typed()); and "name=value" words as an object, the values of a name
// together (cli_named(); `once`: an error for a name given twice).
mi_json_t *cli_typed(const cli_param_t *p, const char *const *words, int n);
mi_json_t *cli_untyped(const char *const *words, int n);
void       cli_named(const char *arg, const char *const *words, int n, int once, mi_json_t *out, mi_json_t *(*make)(const char *arg, const char *const *words, int n));

// The arguments of a call, checked by the core, as mieco_check() does, and as the
// function takes them (an id for its alias), in `args` and in *nodes (by argument;
// NULL for one not given).
typedef struct {
  const cli_specs_t *specs;
  mi_json_t         *args;                  // Of the record: values,
  const mi_json_t   *inputs;                // and files.
  const mi_node     *given;                 // What else is at hand (a figure's result), or NULL.
  const mi_node     *data;                  // The metadata of the samples, or NULL.
  const mi_node     *keys;                  // The columns that the keys of the study in a file name, or NULL: none is one,
  int                key_defaults;          // and whether they stand for what isn't given (study_keys.h).
  const mi_node     *drawn;                 // Of a plot (or of `mieco predict`): its result, and
  const cli_specs_t *own;                   // the arguments that it has for that; or NULL: none, or
                                            // it isn't one that the plot draws.
  const mi_node     *values[MAX_PARAMS];    // Values per sample read from a file, in the
                                            // order of the samples, by argument; or NULL.
} cli_call_t;
void cli_check_args(const cli_call_t *c, mi_node **nodes, mi_findings_t *out);

#endif
