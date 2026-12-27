// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What the program knows of the functions: schema_data.c and schema_json.c,
// which data-raw/cli_schema.r writes from the R package's schema, and the checks
// of arguments against it (schema.c, rules.c).

#ifndef MIECO_CLI_SCHEMA_H
#define MIECO_CLI_SCHEMA_H

#include "json.h"
#include "mieco_api.h"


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
enum { CLASS_ANY, CLASS_NUMERIC, CLASS_CATEGORICAL };

#define MAX_FORMS 7
typedef struct {
  const char   *name;
  unsigned char type;               // P_*
  unsigned char forms[MAX_FORMS];   // Others that it takes, in order; then 0.
  const char   *from;       // Whose names the choices are: a registry's
                            // (CLI_NAMES), or NULL.
  const char   *choices;    // Their ids, with a space between; or NULL.
  int           numeric;    // The choices are numbers.
  double        min, max;   // NaN: none.
  int           above_min, below_max;   // The limit itself is not allowed.
  int           min_n;      // Of P_COLUMN_SETS.
  int           max_n;      // At most so many values; 0: any number.
  int           required;
  int           r_only;     // Given as a file (or `cpus`): not checked here.
  int           or_null;
  int           has_auto;
  int           of_class;   // CLASS_*, of P_SAMPLES and P_COLUMNS.
  const char   *of;         // P_LEVELS: whose.
  const char   *model;      // P_MODEL: what it may hold: "random=slopes splines".
  int           dflt_is;    // DFLT_*
  const char   *dflt;       // As the help shows it (several with a space between), or NULL.
  const char   *desc;
} cli_param_t;


//======================================================
// Rules between arguments, and what they are made of
// (?mieco_schema, "Entries" and `when`).
//======================================================
enum {
  C_NAMED,          // The argument itself: that it is set, or given.
  C_IS, C_NOT,      // One of `words`, or none of them.
  C_SOME, C_NONE,   // The same, of several values.
  C_GIVEN, C_NULL,
  C_ABOVE,          // More than the argument `words`.
  C_RANGE,          // From x to y, or beyond them (`strict`: 1 x, 2 y).
  C_CLASS,          // "numeric" or "categorical" (`words`).
  C_LEVELS, C_MIN_LEVELS, C_MAX_LEVELS, C_PER_LEVEL,   // Of x levels, ...
  C_COMPLETE, C_ORDERED,
  C_BELOW_SAMPLES,  // Fewer levels than x (or the argument `words`) of the samples.
  C_CONSTANT,       // The same within each level of the argument `words`.
  C_ANY             // One of the `n` conditions from CLI_CONDS[from].
};
#define IS_DATA_COND(c) ((c)->is >= C_CLASS && (c)->is <= C_CONSTANT)

typedef struct {
  const char *arg;
  int         is;           // C_*
  const char *words;
  int         text;         // The words are text, which messages quote.
  double      x, y;
  int         strict;
  int         from, n;
} cli_cond_t;

typedef struct { int from, n; } cli_range_t;    // Of CLI_CONDS.

typedef struct {
  cli_range_t when, one_of, any_of, need, forbid;
  const char *why;
} cli_rule_t;


//======================================================
// The functions, and the methods of those that run one
// of several.
//======================================================
#define MAX_PARAMS 48

typedef struct {
  const char *id, *name, *fn;     // `fn`: the function that it is.
  const char *design, *random;    // What it takes of a model, or NULL.
  int         params, n_params;   // Its own arguments, in CLI_ARGS.
  int         rules, n_rules;     // In CLI_RULES.
  int         min_samples;
  int         split_least, split_one_group;
  const char *split_na_ok;
} cli_method_t;

typedef struct {
  const char *name;
  const char *kinds;        // Of its result, the first the most specific; or NULL.
  int         params, n_params;       // In CLI_ARGS, which has their places in CLI_PARAMS.
  int         rules, n_rules;         // In CLI_RULES.
  const char *parts;        // Of the result, for --part, or NULL.
  const char *plots;        // Of the result, the default first, or NULL.
  int         min_samples;  // That it needs.
  int         split_least;            // The fewest samples that a level of a
                                      // split can have; 0: no `split`.
  int         split_one_group;        // One group in a whole level will do.
  const char *split_na_ok;  // Whose missing values leave no sample out, or NULL.
  const char *selector;     // The argument that chooses the method, or NULL.
  int         methods, n_methods;     // In CLI_METHODS.
  const char *title;
  const char *draws;        // The plot that it is: plot_<draws>(), of a result in a file. Or NULL.
} cli_fn_t;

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
// A name of a registry `div`: as mi_registry_t (frame.h).
typedef struct { const char *id, *div, *name, *more; } cli_name_t;

extern const cli_param_t  CLI_PARAMS[];
extern const short        CLI_ARGS[];
extern const cli_cond_t   CLI_CONDS[];
extern const cli_rule_t   CLI_RULES[];
extern const cli_method_t CLI_METHODS[];
extern const cli_fn_t     CLI_FNS[];      // Ends with a NULL name, as those below.
extern const cli_figure_t CLI_FIGURES[];
extern const cli_other_t  CLI_OTHERS[];   // The functions that only R runs.
extern const cli_task_t   CLI_TASKS[];    // CLI_FNS by what they are for.
extern const cli_name_t   CLI_NAMES[];    // Each registry's rows together.

// What `mieco schema` prints of each of CLI_FNS (schema_json.c).
extern const unsigned char CLI_SCHEMA[];
extern const size_t        CLI_SCHEMA_LEN;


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

// 1 if `word` is one of `words`, which have a space between.
int cli_among(const char *word, const char *words);
// The id that `word` names in the registry `from`, or NULL.
const char *cli_match(const char *from, const char *word);
const char *cli_name_of(const char *from, const char *id);

// The words of an argument as the first of its types that they all are, else
// as text (cli_typed()); and "name=value" words as an object, the values of a name
// together (cli_named(); `once`: an error for a name given twice).
mi_json_t *cli_typed(const cli_param_t *p, const char *const *words, int n);
mi_json_t *cli_untyped(const char *const *words, int n);
void       cli_named(const char *arg, const char *const *words, int n, int once, mi_json_t *out, mi_json_t *(*make)(const char *arg, const char *const *words, int n));

// What is wrong with a call.
typedef struct { const char *arg, *message, *type; } cli_problem_t;

typedef struct {
  cli_problem_t *all;
  int            n, cap;
} cli_problems_t;

void cli_problem(cli_problems_t *out, const char *arg, const char *message, const char *type);

// What the arguments are checked against.
typedef struct {
  const mi_node *data;                  // The metadata of the samples, or NULL.
  const mi_node *values[MAX_PARAMS];    // Values per sample read from a file,
                                        // in the order of the samples, by
                                        // argument; NULL: not known, or none.
} cli_facts_t;

// A call as its checks see it.
typedef struct {
  const cli_specs_t *specs;
  mi_json_t         *args;       // Of the record: values,
  const mi_json_t   *inputs;     // and files.
  const cli_facts_t *facts;
} cli_call_t;

// The arguments of a call, each checked and put in the form that the function
// takes (an id for its alias), as mieco_check() does.
// *as gets, by argument, the type or form that its values are read as.
void cli_check_args(const cli_call_t *c, int *as, cli_problems_t *out);

// ... of which the rules between arguments, the design of a wrapper's method, the
// split, and what the data must be are in rules.c. `bad` marks those whose
// value was refused.
void cli_check_rules(const cli_call_t *c, const int *bad, cli_problems_t *out);

// What an argument has for a value: nothing (NULL, or not given), a file that is
// not looked at, words (`json`: given, or the default), or values from a file.
enum { V_NONE, V_FILE, V_WORDS, V_VALUES };
typedef struct {
  int              kind;
  const mi_json_t *json;
  const mi_node   *values;
} cli_value_t;
cli_value_t cli_value_of(const cli_call_t *c, const char *arg);

// Its values, one by one: a JSON array's, or the one that it is.
const mi_json_t *cli_value_at(const mi_json_t *x, size_t k);
size_t           cli_n_values(const mi_json_t *x);
const char      *cli_value_text(const mi_json_t *x);   // As R's as.character().
const char      *cli_one_string(const cli_value_t *v); // The string that it is, or NULL.

// Column `name` of the metadata, or NULL; the names of all; and the levels of the
// column that an argument of the type P_LEVELS is about.
const mi_node *cli_column(const mi_node *data, const char *name);
const char    *cli_column_names(const mi_node *data);

// The levels of a variable of categories (a factor's own, whether or not a sample
// has them), or NULL for numbers, of which *n is how many differ.
const char *const *cli_levels(const mi_node *x, int *n);

// The first term of a model, when it is a variable: its name, or NULL.
const char *cli_first_term(const mi_json_t *f);
// The variables that are terms of their own: *n of them.
const char *const *cli_main_effects(const mi_json_t *f, int *n);

// A checked argument as a node: whole numbers that are read `as` such as integers.
mi_node *cli_arg_node(const cli_param_t *p, const mi_json_t *x, int as);

#endif
