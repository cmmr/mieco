// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Model formulas and design matrices: "~ a*x + Condition(b)" and a data
// frame to a matrix with named columns, without R.
//
//   text -> tree     mi_formula_parse()    formula_parse.c
//   tree -> terms    mi_formula_terms()    formula_terms.c
//   data -> frame    mi_model_frame()      formula_frame.c
//   frame -> matrix  mi_model_matrix()     formula_design.c
//   mieco's own functions on these         formula_model.c
//
// Written from plans/formula_spec.md and its test vectors
// (tests/full/expected/formula_spec.json) and nothing else: a clean room.
// R's source was not read, nor any other implementation of such formulas,
// and R was not asked where the specification is silent. Such places are
// marked "spec:" and listed in plans/core_formula.md. "Section 4.2" in a
// comment is that document's.
//
// Every function returns MI_F_OK or the kind of what is wrong, which `err`
// then describes; none raises an error of its own for its input (memory
// apart). mi_formula_raise() makes an input error of it. All memory is the
// call's (mi_alloc()); nothing is static, so threads may each parse their
// own, where mi_alloc() may be called.

#ifndef MIECO_FORMULA_H
#define MIECO_FORMULA_H

#include "mieco_core.h"
#include "mieco_api.h"


//======================================================
// What is wrong, and where it was found.
//======================================================
enum {
  MI_F_OK = 0,
  MI_F_PARSE,      // The text is not a formula.
  MI_F_TERMS,      // It is one, but no model ("~ a + 2").
  MI_F_OUTSIDE,    // R would call a function: "~ log(x)" (section 2).
  MI_F_DATA        // The data do not fit it.
};

typedef struct {
  int                 kind;       // MI_F_*
  const char         *text;       // The message, for the user.
  const char         *arg;        // The argument at fault: "formula", "data".
  const char         *cls;        // "mieco_na_error", or NULL: an input error.
  const char *const  *columns;    // The columns of `data` at fault.
  int                 n_columns;
} mi_formula_err_t;

// Ends the call with an input error of `err`.
MI_NORET void mi_formula_raise(const mi_formula_err_t *err);

// err, filled in; returns `kind`.
int mi_formula_fail(mi_formula_err_t *err, int kind, const char *arg, const char *text);


//======================================================
// The tree (section 3).
//======================================================
enum {
  MI_E_NAME, MI_E_NUMBER, MI_E_STRING,
  MI_E_TRUE, MI_E_FALSE, MI_E_NULL,
  MI_E_NA,                               // NA, NaN, Inf, NA_integer_, ...
  MI_E_PAREN, MI_E_PLUS1, MI_E_MINUS1,   // ( l ), + l, - l
  MI_E_CALL,                             // name(args)
  MI_E_TILDE,                            // l ~ r, or ~ r (l is NULL)
  MI_E_BAR, MI_E_BAR2,                   // |, ||
  MI_E_PLUS, MI_E_MINUS, MI_E_MUL, MI_E_DIV,
  MI_E_IN, MI_E_MOD, MI_E_IDIV,          // %in%, %%, %/%
  MI_E_COLON, MI_E_POW,
  MI_E_OTHER                             // R's, not a formula's: x > 2, d$x
};

typedef struct mi_expr mi_expr_t;
struct mi_expr {
  int          op;        // MI_E_*
  int          whole;     // A number with the suffix L.
  int          odd;       // A call with a named or an empty argument.
  double       num;       // A number's value.
  const char  *name;      // A name, a call's function, a constant as written.
  mi_expr_t   *l, *r;     // Operands. (Of MI_E_OTHER, args.)
  mi_expr_t  **args;      // A call's arguments.
  int          n_args;
  const char  *src;       // Where it stands in the formula's text,
  int          len;       // and how long it is there.
};

typedef struct {
  const char *text;
  mi_expr_t  *lhs;        // NULL when it has none.
  mi_expr_t  *rhs;
} mi_formula_t;

// Reads `text`, UTF-8, which must be one formula.
int mi_formula_parse(const char *text, mi_formula_t *f, mi_formula_err_t *err);

// The text of an expression or a formula as R writes it (section 3.3): one
// text for one expression, however it was spaced. `keep_l`: whether a
// number keeps its suffix L (it does in a formula, not in a label). Calls
// that a formula of mieco's can't have are as the user wrote them.
const char *mi_expr_text(const mi_expr_t *e, int keep_l);
const char *mi_formula_text(const mi_formula_t *f);

// A tree's nodes, made: an operator, a name, and a function of one name.
mi_expr_t *mi_expr_new(int op, mi_expr_t *l, mi_expr_t *r);
mi_expr_t *mi_expr_name(const char *name);

// The distinct names in `e` that stand for values (no functions'), in
// order, added to the `n` that `names` (a growing array) has.
typedef struct { const char **s; int n, cap; } mi_names_t;
void mi_names_add(mi_names_t *names, const char *name);
int  mi_names_find(const mi_names_t *names, const char *name);   // Or -1.
void mi_expr_names(const mi_expr_t *e, mi_names_t *names);

// The first part of a right side (or of the argument of I(), with
// `arith`) that mieco's formulas do not have, or NULL.
const mi_expr_t *mi_expr_outside(const mi_expr_t *e, int arith);

// The operand furthest left of a chain of binary operators, whose nodes,
// from the innermost out, *spine gets (NULL when there is none): so that
// a + b + c + ... of any length is walked without recursion.
const mi_expr_t *mi_expr_spine(const mi_expr_t *e, const mi_expr_t ***spine, int *n);
int              mi_expr_is_binary(const mi_expr_t *e);


//======================================================
// Names (section 3.2).
//======================================================

// 1 when a name needs no backticks.
int         mi_name_is_syntactic(const char *name);

// A name as code: "`Body Site`", with escapes (mieco's name_code()).
const char *mi_name_code(const char *name);

// The column that the label of a term of one variable names; any other
// label as it is (label_name()).
const char *mi_label_column(const char *label);

// 'a', 'b', the first five, and 3 more (name_list()).
const char *mi_name_list(const char *const *names, int n);

// Text that grows.
typedef struct { char *s; size_t n, cap; } mi_text_t;
void mi_text_add(mi_text_t *t, const char *s, size_t n);
void mi_text_adds(mi_text_t *t, const char *s);
const char *mi_text_end(mi_text_t *t);


//======================================================
// Settings, all 0 or NULL by default: R's behaviour.
//======================================================
enum { MI_NA_OMIT = 0, MI_NA_FAIL, MI_NA_PASS };

typedef struct {

  // Terms.
  int  keep_order;        // Terms as written, not sorted by their order.
  int  no_dot;            // `.` is a name, not the columns of `data`.
  // The specification's open questions 7, 9 and 10: its recommendations.
  int  no_offset;         // offset() is an error.
  int  plain_errors;      // Say what is wrong, not R's "invalid model
                          // formula in ExtractVars".
  int  max_terms;         // An error beyond so many terms.

  // The frame.
  const int     *rows;    // The rows of `data` to use, in order, from 0;
  int            n_rows;  // NULL: all.
  int            na;      // MI_NA_*
  int            drop_levels;    // Only levels that occur: of factors,
  int            drop_logical;   // and of logical columns.
  int            standardize;    // Numeric columns to mean 0 and sd 1.
  const mi_node *xlevels;        // A fit's levels: a list of string nodes
                                 // named by column (section 6.5).

  // The design.
  const char *contrasts;         // Of unordered categories, and
  const char *contrasts_ordered; // of ordered ones: "contr.treatment"
                                 // (unordered: the default), "contr.poly"
                                 // (ordered), "contr.sum", "contr.helmert"
                                 // or "contr.SAS".
} mi_formula_opts_t;


//======================================================
// Terms (section 4).
//======================================================
enum {
  MI_V_COLUMN,       // A name.
  MI_V_ARITHMETIC,   // I(...)
  MI_V_OFFSET,       // offset(...)
  MI_V_CONDITION,    // Condition(...)
  MI_V_RANDOM,       // 1 | group
  MI_V_RESPONSE      // The left side, when it is not a name.
};

typedef struct {
  int              kind;    // MI_V_*
  const mi_expr_t *expr;
  const char      *text;    // As it is: a column's name, or an expression.
  const char      *code;    // As labels and column names have it.
} mi_var_t;

typedef struct {
  int         order;        // The number of its variables,
  int        *var;          // which these are, from 0, increasing;
  int        *code;         // and how each is coded (4.5): 1 by contrasts,
  const char *label;        // 2 in full.
} mi_term_t;

typedef struct {
  int        n_vars;
  mi_var_t  *vars;
  int        n_terms;
  mi_term_t *terms;
  int        intercept;     // 1 or 0
  int        response;      // 1 when vars[0] is the left side.
} mi_terms_t;

// `data`: a data frame, for a `.`, or NULL. `opts` may be NULL.
int mi_formula_terms(const mi_formula_t *f, const mi_node *data, const mi_formula_opts_t *opts,
                     mi_terms_t *t, mi_formula_err_t *err);

// The model without the terms for which drop[k] is not 0, made again from
// the labels of those left (section 4.7).
void mi_terms_drop(const mi_terms_t *t, const char *drop, mi_terms_t *out);

// can[k] is 1 for each term that no other term contains (drop.scope()).
// Returns how many.
int mi_terms_droppable(const mi_terms_t *t, char *can);

// The model as a formula, "~a + b - 1", without the terms `drop` marks (or
// NULL).
const char *mi_terms_text(const mi_terms_t *t, const char *drop);

// Every column that the variables name, in order, those of the left side
// left out.
void mi_terms_names(const mi_terms_t *t, mi_names_t *names);


//======================================================
// The model frame (section 5).
//======================================================
typedef struct {
  int           category;   // 0: a number.
  const double *x;          // A number's values.
  const int    *code;       // A category's levels from 0, or -1.
  int           n_levels;
  const char  **levels;     // A NULL one is the level NA.
  int           n_used;     // How many of them occur.
  int           ordered, logical;
} mi_column_t;

typedef struct {
  int          n;           // Rows kept,
  int         *rows;        // and which, from 0.
  mi_column_t *col;         // One per variable of the terms.
} mi_model_frame_t;

int mi_model_frame(const mi_terms_t *t, const mi_node *data, const mi_formula_opts_t *opts,
                   mi_model_frame_t *mf, mi_formula_err_t *err);

// Row and column counts of a data frame's node, and its column of a name
// (the first) or NULL. n is -1 when `data` is no data frame.
void           mi_data_dim(const mi_node *data, int *n, int *p);
const char    *mi_data_name(const mi_node *data, int k);
const mi_node *mi_data_column(const mi_node *data, const char *name);

// The levels of a factor, text or logical column's rows, as categories.
int mi_column_read(const mi_node *x, const char *name, const mi_formula_opts_t *opts,
                   mi_column_t *col, mi_formula_err_t *err);

// The mean of n numbers, rounded once: the same on every machine.
double mi_mean_exact(const double *x, int n);


//======================================================
// The design matrix (section 6).
//======================================================
typedef struct {
  int          n, p;
  double      *x;              // n x p, column by column.
  const char **columns;
  int         *assign;         // Each column's term, from 1; 0: intercept.
  int          n_contrasts;    // The categories, by their column's name,
  const char **contrast_vars;
  const char **contrasts;      // and the contrasts of each.
} mi_design_t;

int mi_model_matrix(const mi_terms_t *t, const mi_model_frame_t *mf, const mi_formula_opts_t *opts,
                    mi_design_t *d, mi_formula_err_t *err);

// All four steps.
int mi_formula_design(const char *text, const mi_node *data, const mi_formula_opts_t *opts,
                      mi_terms_t *t, mi_model_frame_t *mf, mi_design_t *d, mi_formula_err_t *err);

// The contrasts called `name` for n levels: n x (n - 1) values, and the
// columns' names after a variable's (from `levels`, or numbers). Returns 0
// when there is no such name, and -1 for more than 95 levels of
// polynomials.
int mi_contrasts(const char *name, int n, const char *const *levels, double **x, const char ***suffix);

// Without the columns of term 0 (the intercept), or those named so.
void mi_design_no_intercept(mi_design_t *d);

// Each column minus its mean.
void mi_design_centre(mi_design_t *d);


//======================================================
// mieco's own layer (section 8, formula_model.c). Each
// checks its formula against `data` in one order: the
// text, the terms, names not found, missing values,
// infinite ones.
//======================================================

// A formula as the exported functions take it: with `data` (or NULL), the
// name of a column stands for that column, and text without `~` is its
// right side. The left side is removed. `msg`: the message for text that
// is no formula ("`formula` must be a formula, such as ...").
int mi_formula_read(const char *text, const mi_node *data, const char *msg,
                    mi_formula_t *f, mi_formula_err_t *err);

// How to write a column whose name needs backticks, when `text` seems to
// hold one without (section 8.5): `lead` and a sentence, or "".
const char *mi_backtick_hint(const char *text, const mi_node *data, const char *lead);

// model_design(): PERMANOVA, constrained ordination, varpart() (8.2).
typedef struct {
  mi_terms_t   terms;      // Without Condition()'s.
  mi_design_t  x;          // Centred, without an intercept.
  int          has_z;
  mi_design_t  z;          // The conditions', likewise.
  int         *strata;     // Codes from 0, or NULL.
} mi_model_design_t;

// `text`: a formula with its `~`, or NULL for every column of `data` but
// `strata`, a column's name or NULL. `rows`: as in mi_formula_opts_t: the
// row of each sample. `allow_empty`: a model of conditions alone is one.
int mi_model_design(const char *text, const mi_node *data, const char *strata, const int *rows, int n_rows,
                    int allow_empty, mi_model_design_t *d, mi_formula_err_t *err);

// da_design(): the differential abundance models (8.3).
typedef struct {
  int  standard;           // 1: by contrasts, so its first level has no
  int  rebase;             // column. 1: that, in no interaction, with an
  int  n_levels;           // intercept.
  int *column;             // Each level's column, from 0, or -1.
  int *code;               // Each sample's level, from 0.
} mi_da_factor_t;

typedef struct {
  mi_terms_t        terms;
  mi_model_frame_t  frame;       // For the levels of each factor.
  mi_design_t       x;
  int               intercept;   // Its column, from 0, or -1.
  int               n_factors;   // Those with a main effect, for ancombc().
  mi_da_factor_t   *factors;
  int               term;        // The term of interest, from 0, or -1.
} mi_da_design_t;

// `text` or `groups` (a column's name) may be NULL. `what`: who asks, for a
// message ("A linear model"). That the design has full rank is not checked:
// that is the fit's business.
int mi_da_design(const char *text, const mi_node *data, const char *groups, const int *rows, int n_rows,
                 const char *what, int standardize, mi_da_design_t *d, mi_formula_err_t *err);

// batch_covariates(): `row_names` for a message, or NULL.
int mi_batch_covariates(const char *text, const mi_node *data, const int *rows, int n_rows,
                        const char *const *row_names, mi_design_t *d, mi_formula_err_t *err);

// formula_random(): a random term split from its formula (8.4).
typedef struct {
  int              found;       // 0: none, and nothing else is set.
  mi_formula_t     fixed;       // The rest.
  const char      *group;
  const mi_expr_t *slopes;      // NULL: a random intercept.
  const mi_expr_t *term;        // The term as written, with slopes.
  int              diag;        // (x || g)
} mi_random_t;

int mi_formula_random(const char *text, int slopes, mi_random_t *r, mi_formula_err_t *err);

// The slopes' columns, the intercept first (random_slope_z(), but for the
// check of their rank).
int mi_random_slopes(const mi_random_t *r, const mi_node *data, const int *rows, int n_rows,
                     mi_design_t *d, mi_formula_err_t *err);

// schema_model(): a model given as its parts (a list with `terms`,
// `interactions`, `splines`, `random`, `condition`) or as text, as a
// formula's text, its columns checked against `data` (or NULL).
int mi_formula_from_parts(const mi_node *model, const mi_node *data, const char **text, mi_formula_err_t *err);


//======================================================
// As nodes (mieco_api.h), for the bindings.
//======================================================

// A list: variables, labels, order, intercept, response, offset, condition,
// rows and factors (the matrix of 4.5, by row and column name).
mi_node *mi_terms_node(mi_pool *pool, const mi_terms_t *t);

// A matrix with `dimnames`, `assign` and, when it has any, `contrasts`.
mi_node *mi_design_node(mi_pool *pool, const mi_design_t *d);

#endif
