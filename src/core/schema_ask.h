// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// A request while it is judged (mi_schema.h): what the schema_*.c files have in
// common. Ported from mieco's own R code (R/mieco_schema.r and
// R/mieco_resolve.r before 2026-12-27): a comment names the function of R's that
// one here is.
//
// A value is a node. R's NULL is a null node, or no node at all: is_null().

#ifndef MIECO_SCHEMA_ASK_H
#define MIECO_SCHEMA_ASK_H

#include "mi_schema.h"
#include "frame_data.h"

#include <math.h>
#include <string.h>


//======================================================
// Nodes, as R's functions look at them.
//======================================================
static inline int same    (const char *a, const char *b) { return a && b && strcmp(a, b) == 0; }
static inline int is_null (const mi_node *x) { return !x || x->type == MI_T_NULL; }

const mi_node *ask_get(const mi_node *list, const char *name);     // An element, or NULL; also of what is no list.
const char    *ask_text(const mi_node *list, const char *name);    // ... that is one string, or NULL.
int            ask_true(const mi_node *list, const char *name);    // isTRUE() of it.
int            ask_number(const mi_node *list, const char *name, double *x);    // 1 when it is one number.
const char    *ask_one(const mi_node *x);                          // The string that a value is, or NULL.
size_t         ask_length(const mi_node *x);                       // length()
int            ask_has(const mi_node *x, const char *word);        // Whether text has a value.
int            ask_among(const char *word, const char *words);     // Of words with a space between.
int            ask_is_vector(const mi_node *x);                    // is.atomic(), of what has a value
int            ask_flat(const mi_node *x);                         // A list of single values, as JSON's arrays come.
const mi_node *ask_unlist(const mi_node *x);                       // unlist(x, use.names = FALSE); itself if it is no list.
const char *const *ask_strings(const mi_node *x);                  // as.character()
const mi_node *ask_words(const char *const *s, int n);             // A node of text (not copied).
const mi_node *ask_word(const char *s);


//======================================================
// The data: schema_data(), data_column().
//======================================================
enum { OF_UNKNOWN = 0, OF_NUMBERS, OF_CATEGORIES };
#define NONE (-1)          // Of a count: not known.

typedef struct {
  const char        *name;        // Of the column, or NULL.
  int                cls;         // OF_*
  const char *const *levels;      // Of categories; `n_levels` NONE: not known.
  int                n_levels;
  const double      *size;        // Samples in each level, or NULL.
  double             n_distinct;  // Of numbers, or NONE.
  double             n_missing, n_samples;   // Or NONE.
  const char *const *constant;    // The columns that are the same in each value;
  int                n_constant;  // or NONE.
  int                factor;      // 1, 0, or NONE.
  const mi_node     *x;           // The column itself, or NULL.
} facts_t;

typedef struct {
  int                has_columns, n_columns;
  const char *const *names;
  facts_t           *column;      // Of a data frame, read when it is asked for.
  const mi_node     *features, *ranks;   // Text, or NULL.
  int                n_samples, n_features, tree;   // Or NONE.
  const char        *values;      // Or NULL.
  const mi_node     *frame;       // The data frame, where that was given.
  const mi_node     *kinds_of;    // The columns with no more than whether each is
                                  // of numbers: what a formula's check looks at.
  const mi_node     *keys;        // The columns that the study's keys name (study_keys.h),
                                  // text by "subject", ...; NULL: it is no study.
} info_t;

const char    *ask_data(const mi_node *data, info_t *info);    // What is wrong with it, or NULL.
int            ask_column_at(const info_t *info, const char *name);   // Or -1.
const facts_t *ask_column(const info_t *info, const char *name);      // Or NULL.
void           ask_describe(const mi_node *x, facts_t *f);     // data_column() of values
const mi_node *ask_columns_node(info_t *info);                 // `kinds_of`, or NULL.


//======================================================
// The words of messages: msg_arg() and the like.
//======================================================
typedef struct {                  // Arguments' specs, by name, in order.
  const char    **name;
  const mi_node **spec;
  int             n, cap;
} specs_t;

void           ask_put(specs_t *s, const char *name, const mi_node *spec);    // In the place of one of that name, or last.
const mi_node *ask_spec(const specs_t *s, const char *name);

typedef struct {
  const mi_node *labels;          // As given, checked; or NULL.
  specs_t        specs;           // Whose choices have names.
} words_t;

void        ask_labels(const mi_node *labels);                   // An input error for what are none.
const char *ask_arg(const words_t *w, const char *arg);                       // "`norm`", or its label
const char *ask_choice(const words_t *w, const char *arg, const mi_node *x, size_t k);   // "\"clr\"", or its name
const char *ask_choices(const words_t *w, const char *arg, const mi_node *x);  // "a, b or c"
const char *ask_joined(const char *const *s, int n, const char *sep);
const char *ask_num(double x);    // As R writes it.


//======================================================
// The request.
//======================================================
typedef struct ask ask_t;
struct ask {
  mi_schema_t   *s;
  const char    *fn;
  words_t        words;
  info_t         info;
  const mi_node *supplies;        // Text, or NULL: not said.
  const mi_node *args;            // Those given that the function has.
};

// Values by argument: schema_state() and resolve_state().
typedef struct {
  const ask_t   *a;
  const specs_t *specs;
  const mi_node *args;            // As checked.
  const mi_node *row;             // The registry's row of a wrapper's method, or NULL.
  const char    *wrapper;         // Or NULL.
} state_t;

const mi_node *state_value(const state_t *s, const char *arg);   // Its value, or NULL.
int            state_given(const state_t *s, const char *arg);
int            state_set(const state_t *s, const char *arg);
int            state_r_only(const state_t *s, const char *arg);  // Not known whether it is given.
int            state_offer(const state_t *s, const char *arg);   // The caller can give it.
extern const mi_node ASK_SUPPLIED;                               // A value that isn't known here.
#define IS_SUPPLIED(x) ((x) == &ASK_SUPPLIED)

// What the wrapper calls the method's argument (WRAPPER_ARG_NAMES).
const char *ask_wrapper_name(const char *wrapper, const mi_node *row, const char *arg);


//======================================================
// One value: schema_value(). NULL, with *bad, for one that is refused; else
// it as the function reads it (the node given, when nothing changes).
//======================================================
const mi_node *ask_value(ask_t *a, const char *arg, const mi_node *spec, const mi_node *value, mi_finding_t *bad);
const char    *ask_first_term(const mi_node *formula);             // formula_first_term()
int            ask_terms(const mi_node *formula, mi_terms_t *t);   // formula_model_or_null(): 0 for what is none
const char    *ask_one_term(const mi_node *formula);               // formula_one_term()


//======================================================
// Conditions and rules (schema_rules.c).
//======================================================
int         rule_holds(const state_t *s, const mi_node *cond, const mi_node *value);
const char *rule_text(const state_t *s, const mi_node *cond);
const char *rule_when(const state_t *s, const mi_node *when, const mi_node *of);       // `of`: what the sentence names, or NULL
const char *rule_must(const state_t *s, const mi_node *cond, int negate);
const char *rule_fact(const state_t *s, const mi_node *cond, const mi_node *value, mi_finding_t *f);   // cond_fact(); NULL
int         rule_whens(const state_t *s, const mi_node *rule);     // Whether all of `when` hold.
int         rule_names(const mi_node *rule, const char *arg);      // Whether the rule is about `arg`,
int         rule_when_names(const mi_node *rule, const char *arg); // and whether its `when` is.
void        rule_problems(const state_t *s, const mi_node *rule, const char *const *skip, int n_skip, mi_findings_t *out);

// The rules of a wrapper's method, with the wrapper's names of the arguments:
// method_rules(). A list.
const mi_node *ask_method_rules(ask_t *a, const char *wrapper, const mi_node *row);
// Whether an argument is the wrapper's own to give: wrapper_own().
int            ask_is_own(ask_t *a, const char *wrapper, const char *method, const char *arg);
int            ask_has_design(const char *fn);                     // DESIGN_WRAPPERS
int            ask_covariates(const char *fn, const char *id);     // MODEL_COVARIATES
void           design_problems(const state_t *s, const char *fn, const char *selector, mi_findings_t *out);
void           needs_unmet(const state_t *s, const mi_node *needs, const char *arg, const char *before, mi_findings_t *out);

// (schema_split.c)
void     split_problems(const state_t *s, mi_findings_t *out);
mi_node *split_outlook(const state_t *s, const char *fn, mi_findings_t *out);   // The note, or NULL.
int      few_per_level(double levels, double n);

void ask_problem(mi_findings_t *out, const char *arg, const char *type, const char *code, const char *message);

#endif
