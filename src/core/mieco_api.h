// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The core's public interface: one entry point for every function,
//
//   mieco_call("bray", args, pool, &result)
//
// and one type for what goes in and comes out, the node (mi_node): a
// value as R has it, a vector or a list with attributes. It is the node of
// a result file (plans/cli.md, "Nodes"), so a result is the same thing in
// memory, in a file, and in every binding (plans/core_call.md).
//
// A binding converts its own objects to nodes and back, once, for all
// functions: R's does in src/mieco_call.c, Python's in python/.

#ifndef MIECO_API_H
#define MIECO_API_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif


//======================================================
// Nodes.
//
// A node's values are a C array of its type; its
// attributes are R's, in R's order: `names`, `dim`,
// `dimnames`, `class`, `levels`, `row.names`, and any
// other, `.mieco` among them (a result's title, kinds
// and history). So:
//
//   a matrix      a double or integer node with `dim`
//                 (2 integers), column by column, and
//                 perhaps `dimnames` (a list of 2: a
//                 string node, or a null node)
//   a factor      an integer node (from 1) with `levels`
//                 and class "factor"
//   a table       a list of columns with `names`,
//                 `row.names` and class "data.frame":
//                 text for rows with names, else
//                 integers 1 .. n. Sample metadata is
//                 one: frame_data.h says what its
//                 columns can be
//   dates         a double node of days since 1970,
//                 of class "Date"
//   distances     a double node of class "dist", the
//                 lower triangle column by column, with
//                 `Size` and `Labels`
//
// Missing values are R's: MI_NA_INT (INT_MIN) for a
// logical or an integer, MI_NA_REAL for a double (the
// NaN whose low word is 1954: mi_node_na_real(),
// mi_node_is_na()), and NULL for a string. Strings are
// UTF-8.
//======================================================
enum {
  MI_T_NULL = 0,
  MI_T_LOGICAL,    // int: 0, 1 or MI_NA_INT
  MI_T_INTEGER,    // int
  MI_T_DOUBLE,     // double
  MI_T_STRING,     // const char *, NULL for a missing one
  MI_T_LIST,       // mi_node *
  MI_T_FORMULA,    // one string: the formula as R writes it
  MI_T_LANGUAGE,   // one string: a call as R writes it
  MI_T_DATASET     // one mi_dataset_t: see "Datasets"
};

typedef struct mi_node mi_node;

struct mi_node {
  int     type;     // MI_T_*
  size_t  n;        // Values (a matrix: rows x columns).
  union {
    int          *i;     // MI_T_LOGICAL, MI_T_INTEGER
    double       *d;     // MI_T_DOUBLE
    const char  **s;     // MI_T_STRING, MI_T_FORMULA, MI_T_LANGUAGE
    mi_node     **list;  // MI_T_LIST; never NULL elements (a null node)
    void         *any;
  } v;
  int           n_attr;
  const char  **attr_name;
  mi_node     **attr;
};


//======================================================
// Pools: whose memory a node is.
//
// A binding makes a pool, builds the arguments in it,
// passes it to mieco_call() for the result's nodes too,
// and frees it when it has converted the result. A node
// may point at the binding's own arrays instead of a
// copy (mi_node_wrap()): they must outlive the call, and
// the core never writes to them.
//
// With a NULL pool, memory is the call's own (mi_alloc()
// of mieco_core.h): for the kernels' side of a call, and
// for R's binding, whose memory R frees.
//======================================================
typedef struct mi_pool mi_pool;

mi_pool *mi_pool_new(void);                 // NULL if there is no memory
void     mi_pool_free(mi_pool *pool);
void    *mi_pool_alloc(mi_pool *pool, size_t n, size_t size);   // zeroed

// A node of `n` values, zeroed (strings NULL, list elements null nodes).
mi_node *mi_node_new(mi_pool *pool, int type, size_t n);

// A node over the caller's array of n values, not copied. For
// MI_T_STRING, an array of n pointers to strings.
mi_node *mi_node_wrap(mi_pool *pool, int type, const void *values, size_t n);

// One value.
mi_node *mi_node_null(mi_pool *pool);
mi_node *mi_node_logical(mi_pool *pool, int value);
mi_node *mi_node_integer(mi_pool *pool, int value);
mi_node *mi_node_double(mi_pool *pool, double value);
mi_node *mi_node_string(mi_pool *pool, const char *value);      // copied

// A copy of `s` in the pool, or NULL for NULL.
const char *mi_pool_string(mi_pool *pool, const char *s);

// Sets or replaces an attribute (the name is copied); a NULL value
// removes it. New attributes go last.
void     mi_node_set_attr(mi_pool *pool, mi_node *node, const char *name, mi_node *value);
// An attribute, or NULL if the node has none of that name.
mi_node *mi_node_attr(const mi_node *node, const char *name);

// The element of a list called `name` by its `names`, or NULL.
mi_node *mi_node_get(const mi_node *list, const char *name);
// Element i of a list gets `value`, and the name `name` if not NULL
// (`names` is made, with "" for the others, when the list has none).
void     mi_node_set(mi_pool *pool, mi_node *list, size_t i, const char *name, mi_node *value);

// 1 if the node's class attribute has `cls`.
int      mi_node_inherits(const mi_node *node, const char *cls);

double   mi_node_na_real(void);
int      mi_node_is_na(double x);
#define  MI_NODE_NA_INT (-2147483647 - 1)

// A deep copy of `node` into `pool`: values, strings and attributes.
mi_node *mi_node_copy(mi_pool *pool, const mi_node *node);

// 1 if two nodes are the same: types, values (bit for bit, so NA and NaN
// are told apart), and attributes whatever their order.
int      mi_node_identical(const mi_node *a, const mi_node *b);


//======================================================
// Datasets: a study that is held between calls.
//
// A count table with the metadata of its samples, and
// the taxonomy and the tree of its features, read once
// from a moxi file or a BIOM table, or made of nodes:
//
//   .dataset(file)                     a moxi file,
//   .dataset(text)                     a BIOM table,
//   .dataset(counts, margin, data, taxonomy, tree, keys)
//                                      or these
//     (matrix: which of a file, or how that is called;
//     sparse: a matrix stored as sparse stays so)
//   .dataset_parts(x)                  what it holds
//   .convert(x, to, out, date, keys)   as a file
//
// The first gives a node of the type MI_T_DATASET, whose
// `v.any` is a mi_dataset_t: the caller's, until
// mieco_dataset_free(). A node over it
// (mi_node_wrap(pool, MI_T_DATASET, d, 1)) can be given
// as `counts` and other tables, `data` and `tree` of any
// function. It never changes, and calls of any thread
// can share it. With a dataset as `counts`, and no
// `data`, its metadata is used when another argument
// names a column of it.
//======================================================
typedef struct mi_dataset mi_dataset_t;
void mieco_dataset_free(mi_dataset_t *dataset);   // From any thread; NULL: nothing.


//======================================================
// Calls.
//======================================================
#define MIECO_OK          0
#define MIECO_ERROR       1   // The computation failed.
#define MIECO_INPUT_ERROR 2   // The data or an argument is wrong.
#define MIECO_INTERRUPT   3   // The binding's interrupt hook said stop.
#define MIECO_NO_FUNCTION 4   // The core has no function of that name.
#define MIECO_NOT_NATIVE  5   // It has the function, but not for these arguments,
                              // which are valid: mieco_error_arg() names the
                              // one, and mieco_error() says what is missing.

// Runs function `fn` with `args`, a list node whose `names` are the
// arguments' (those not named keep their defaults), and gives the result
// in *result, made in `pool`. Returns MIECO_OK or the kind of failure,
// whose message mieco_error() then gives the calling thread, with the
// argument and the sample at fault when the error names them.
//
// One call runs at a time: others wait. Not for R's binding, which calls
// mi_call(): its errors are R's own.
int mieco_call(const char *fn, const mi_node *args, mi_pool *pool, mi_node **result);

const char *mieco_error(void);
const char *mieco_error_arg(void);      // NULL if none
const char *mieco_error_sample(void);   // NULL if none
// What kind of input error, for those that have a name of their own, which
// is the condition class R gives them ("mieco_norm_error"); else NULL.
const char *mieco_error_class(void);
// Its fields, as a list with names: `arg`, `samples` (all of them: names, or
// positions from 1) and `columns` (of the metadata), those that it has; NULL
// for an error with no more than an argument and a sample.
const mi_node *mieco_error_fields(void);

// The same without the guard, for a binding whose hooks leave the call on
// an error (mi_hooks_t in mieco_core.h). The result is made in `pool`, or
// with a NULL pool in the call's own memory.
mi_node *mi_call(const char *fn, const mi_node *args, mi_pool *pool);

// What the core can run: mieco_has("bray"), and the names in order.
int         mieco_has(const char *fn);
int         mieco_n_functions(void);
const char *mieco_function(int i);

// mieco's version, as DESCRIPTION has it.
const char *mieco_version(void);

#ifdef __cplusplus
}
#endif

#endif
