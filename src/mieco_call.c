// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/call.c: mi_call(), with R's objects as nodes
// (core/mieco_api.h) on the way in and back. R's memory holds everything:
// the nodes are in R_alloc()'s, which .Call() frees, and point into the
// arguments, whose numbers are not copied.

#include "mieco.h"
#include "mieco_api.h"
#include "call.h"
#include "cpus.h"


// The class of the node of an R object that nodes have no type for. No
// check of an argument accepts it, and it can't come back as a result.
#define NO_TYPE ".unsupported"


//======================================================
// R to nodes. What R makes on the way (a list of an
// object's attributes) is kept in `keep`, a pairlist
// that C_mieco_call() protects.
//======================================================
static mi_node *to_node (SEXP x, SEXP keep);

static SEXP kept (SEXP x, SEXP keep) {
  PROTECT(x);
  SETCDR(keep, CONS(x, CDR(keep)));
  UNPROTECT(1);
  return x;
}

// A call of a function of the package's (R/native_call.r), or of base R.
static SEXP call_r (const char *fn, SEXP x, SEXP keep) {
  SEXP ns   = PROTECT(R_FindNamespace(PROTECT(mkString("mieco"))));
  SEXP arg  = PROTECT(lang2(install("quote"), x));
  SEXP call = PROTECT(lang2(install(fn), arg));
  SEXP res  = kept(eval(call, ns), keep);
  UNPROTECT(4);
  return res;
}

static const char *utf8 (SEXP s) {
  if (s == NA_STRING) return NULL;
  return getCharCE(s) == CE_BYTES ? CHAR(s) : translateCharUTF8(s);
}

static mi_node *strings_node (SEXP x) {
  R_xlen_t n    = XLENGTH(x);
  mi_node *node = mi_node_new(NULL, MI_T_STRING, (size_t) n);
  for (R_xlen_t i = 0; i < n; i++) node->v.s[i] = utf8(STRING_ELT(x, i));
  return node;
}

// The attributes of `x` but those that `skip` names, in R's order. (Not
// with ATTRIB(), which is not of R's API; row names are then in full.)
static void add_attributes (mi_node *node, SEXP x, const char *const *skip, SEXP keep) {
  SEXP att = call_r("attributes", x, keep);
  if (isNull(att)) return;
  SEXP names = PROTECT(getAttrib(att, R_NamesSymbol));
  for (int k = 0; k < length(att); k++) {
    const char *nm = CHAR(STRING_ELT(names, k));
    int         s  = 0;
    while (skip && skip[s] && strcmp(skip[s], nm) != 0) s++;
    if (!skip || !skip[s]) mi_node_set_attr(NULL, node, nm, to_node(VECTOR_ELT(att, k), keep));
  }
  UNPROTECT(1);
  // Row names that are 1 .. n and yet count as names (of head(df), say), which
  // R tells by the sign of a number that attributes() doesn't give: c(NA, n).
  mi_node *rn = mi_node_attr(node, "row.names");
  if (rn && rn->type == MI_T_INTEGER && rn->n && rn->v.i[0] == 1 && inherits(x, "data.frame") &&
      asInteger(call_r(".row_names_info", x, keep)) > 0) {
    mi_node *own = mi_node_new(NULL, MI_T_INTEGER, 2);
    own->v.i[0] = MI_NA_INT;
    own->v.i[1] = (int) rn->n;
    if (rn->v.i[rn->n - 1] == (int) rn->n) mi_node_set_attr(NULL, node, "row.names", own);
  }
}

// A matrix of the Matrix package: a list of its slots.
static const char *const SLOTS_C[] = { "i", "p", "x", "Dim", "Dimnames", "factors", "class", NULL };
static const char *const SLOTS_T[] = { "i", "j", "x", "Dim", "Dimnames", "factors", "class", NULL };
static const char *const SLOTS_E[] = { "x", "Dim", "Dimnames", "factors", "class", NULL };

static mi_node *matrix_node (SEXP x, const char *cls, const char *const *slots, SEXP keep) {
  size_t n = 0;
  while (strcmp(slots[n], "factors") != 0) n++;   // (A cache of Matrix's own.)
  mi_node *node = mi_node_new(NULL, MI_T_LIST, n);
  for (size_t k = 0; k < n; k++)
    mi_node_set(NULL, node, k, slots[k], to_node(kept(R_do_slot(x, install(slots[k])), keep), keep));
  mi_node_set_attr(NULL, node, "class", mi_node_string(NULL, cls));
  add_attributes(node, x, slots, keep);
  return node;
}

static mi_node *to_node (SEXP x, SEXP keep) {
  
  static const char *const NOT_TEXT[] = { ".Environment", "srcref", NULL };
  size_t   n    = (size_t) xlength(x);
  mi_node *node = NULL;
  
  if (isS4(x)) {
    if (inherits(x, "dgCMatrix")) return matrix_node(x, "dgCMatrix", SLOTS_C, keep);
    if (inherits(x, "dgTMatrix")) return matrix_node(x, "dgTMatrix", SLOTS_T, keep);
    if (inherits(x, "dgeMatrix")) return matrix_node(x, "dgeMatrix", SLOTS_E, keep);
  }
  else switch (TYPEOF(x)) {
    case NILSXP:  return mi_node_null(NULL);
    case LGLSXP:  node = mi_node_wrap(NULL, MI_T_LOGICAL, LOGICAL(x), n); break;
    case INTSXP:  node = mi_node_wrap(NULL, MI_T_INTEGER, INTEGER(x), n); break;
    case REALSXP: node = mi_node_wrap(NULL, MI_T_DOUBLE,  REAL(x),    n); break;
    case STRSXP:  node = strings_node(x); break;
    case VECSXP:
      node = mi_node_new(NULL, MI_T_LIST, n);
      for (size_t k = 0; k < n; k++) node->v.list[k] = to_node(VECTOR_ELT(x, (R_xlen_t) k), keep);
      break;
    // A formula or a call, as its text.
    case LANGSXP:
    case SYMSXP:
      node = strings_node(call_r("native_text", x, keep));
      node->type = inherits(x, "formula") ? MI_T_FORMULA : MI_T_LANGUAGE;
      add_attributes(node, x, NOT_TEXT, keep);
      return node;
  }
  
  if (!node) {
    node = mi_node_string(NULL, isS4(x) ? "S4" : type2char(TYPEOF(x)));
    node->type = MI_T_LANGUAGE;
    mi_node_set_attr(NULL, node, "class", mi_node_string(NULL, NO_TYPE));
    return node;
  }
  
  add_attributes(node, x, NULL, keep);
  return node;
}


//======================================================
// Nodes to R.
//======================================================
static SEXP from_node (const mi_node *node);

static SEXP string_elt (const char *s) {
  return s ? mkCharCE(s, CE_UTF8) : NA_STRING;
}

static void set_attribute (SEXP x, const mi_node *node, const char *name) {
  const mi_node *a = mi_node_attr(node, name);
  if (!a) return;
  SEXP v = PROTECT(from_node(a));
  // Row names 1, 2, ..., n are kept as R keeps them when it numbers the
  // rows itself, c(NA, -n). R from 4.0 makes that of them here; R 3.6
  // made c(NA, n), which is not identical() to a data frame's own.
  if (strcmp(name, "row.names") == 0 && TYPEOF(v) == INTSXP) {
    R_xlen_t n = XLENGTH(v), k = 0;
    const int *iv = INTEGER(v);
    while (k < n && iv[k] == (int) (k + 1)) k++;
    if (k == n && n > 0) {
      SEXP c = PROTECT(allocVector(INTSXP, 2));
      INTEGER(c)[0] = NA_INTEGER;
      INTEGER(c)[1] = -(int) n;
      setAttrib(x, R_RowNamesSymbol, c);
      UNPROTECT(2);
      return;
    }
  }
  setAttrib(x, install(name), v);
  UNPROTECT(1);
}

// An object that only R can make: `fn` of R/native_call.r's, on `x`.
static SEXP made_by_r (const char *fn, SEXP x) {
  SEXP keep = PROTECT(CONS(R_NilValue, R_NilValue));
  SEXP res  = call_r(fn, x, keep);
  UNPROTECT(1);
  return res;
}

// A matrix of the Matrix package, from the list of its slots.
static SEXP matrix_of (const mi_node *node, const char *cls, const char *const *slots) {
  SEXP arg  = PROTECT(mkString("Matrix"));
  SEXP call = PROTECT(lang2(install("loadNamespace"), arg));
  eval(call, R_BaseEnv);
  SEXP def  = PROTECT(R_getClassDef(cls));
  SEXP x    = PROTECT(R_do_new_object(def));
  for (int k = 0; strcmp(slots[k], "factors") != 0; k++) {
    SEXP v = PROTECT(from_node(mi_node_get(node, slots[k])));
    R_do_slot_assign(x, install(slots[k]), v);
    UNPROTECT(1);
  }
  for (int k = 0; k < node->n_attr; k++) {
    const char *nm = node->attr_name[k];
    if (strcmp(nm, "names") != 0 && strcmp(nm, "class") != 0) set_attribute(x, node, nm);
  }
  UNPROTECT(4);
  return x;
}

static SEXP from_node (const mi_node *node) {
  
  R_xlen_t n = (R_xlen_t) node->n;
  SEXP     x = R_NilValue;
  
  if (mi_node_inherits(node, NO_TYPE))
    error("mieco's core has no type for an R object of type \"%s\".", node->v.s[0]);
  
  switch (node->type) {
    case MI_T_NULL: return R_NilValue;
    case MI_T_DATASET: // # nocov start: of other bindings (core/mieco_api.h, "Datasets")
      mieco_dataset_free((mi_dataset_t *) node->v.any);
      error("mieco's R package holds no datasets of its core's.");
                       // # nocov end
    case MI_T_LOGICAL:
      x = PROTECT(allocVector(LGLSXP, n));
      if (n) memcpy(LOGICAL(x), node->v.i, node->n * sizeof(int));
      break;
    case MI_T_INTEGER:
      x = PROTECT(allocVector(INTSXP, n));
      if (n) memcpy(INTEGER(x), node->v.i, node->n * sizeof(int));
      break;
    case MI_T_DOUBLE:
      x = PROTECT(allocVector(REALSXP, n));
      if (n) memcpy(REAL(x), node->v.d, node->n * sizeof(double));
      break;
    case MI_T_LIST:
      if (mi_node_inherits(node, "dgCMatrix")) return matrix_of(node, "dgCMatrix", SLOTS_C);
      if (mi_node_inherits(node, "dgTMatrix")) return matrix_of(node, "dgTMatrix", SLOTS_T);
      if (mi_node_inherits(node, "dgeMatrix")) return matrix_of(node, "dgeMatrix", SLOTS_E);
      x = PROTECT(allocVector(VECSXP, n));
      for (R_xlen_t k = 0; k < n; k++) SET_VECTOR_ELT(x, k, from_node(node->v.list[k]));
      break;
    default:
      x = PROTECT(allocVector(STRSXP, n));
      for (R_xlen_t k = 0; k < n; k++) SET_STRING_ELT(x, k, string_elt(node->v.s[k]));
  }
  int np = 1;
  
  if (node->type == MI_T_FORMULA || node->type == MI_T_LANGUAGE) {
    x = PROTECT(made_by_r(node->type == MI_T_FORMULA ? "native_formula" : "native_language", x));
    np++;
    if (TYPEOF(x) == SYMSXP) { UNPROTECT(np); return x; }
  }
  
  // `dimnames` needs `dim` first.
  set_attribute(x, node, "dim");
  for (int k = 0; k < node->n_attr; k++)
    if (strcmp(node->attr_name[k], "dim") != 0 && strcmp(node->attr_name[k], ".order") != 0) set_attribute(x, node, node->attr_name[k]);
  
  UNPROTECT(np);
  return x;
}


//======================================================
// The conditions that the core raises with nodes among
// their fields (r_hooks.c), each made by a function of
// the package's (R/conditions.r, R/native_call.r).
//======================================================
static SEXP text_sexp (const char *s) {
  return s ? ScalarString(string_elt(s)) : R_NilValue;
}

static SEXP node_sexp (const mi_node *node) {
  return node ? from_node(node) : R_NilValue;
}

// mi_message(): what "auto" chose, as native_said() signals and prints it; or
// a line of text, or a message that split_run() passes on, as message() does.
void mieco_message (const mi_message_t *m) {
  SEXP ns   = PROTECT(R_FindNamespace(PROTECT(mkString("mieco"))));
  SEXP text = PROTECT(text_sexp(m->text));
  SEXP cls  = PROTECT(text_sexp(m->cls));
  SEXP fn   = PROTECT(text_sexp(m->fn));
  SEXP arg  = PROTECT(text_sexp(m->arg));
  SEXP val  = PROTECT(node_sexp(m->value));
  SEXP call = PROTECT(lang6(install(m->cls && !m->relayed ? "native_said" : "native_message"), text, cls, fn, arg, val));
  eval(call, ns);
  UNPROTECT(8);
}

// mi_raise() and mi_warn(). The first doesn't return.
void mieco_condition (const mi_condition_t *c, int is_error) {
  SEXP ns   = PROTECT(R_FindNamespace(PROTECT(mkString("mieco"))));
  SEXP text = PROTECT(text_sexp(c->text));
  SEXP cls  = PROTECT(text_sexp(c->cls));
  SEXP arg  = PROTECT(text_sexp(c->arg));
  SEXP sam  = PROTECT(node_sexp(c->samples));
  SEXP col  = PROTECT(node_sexp(c->columns));
  SEXP num  = PROTECT(allocVector(INTSXP, 2));
  INTEGER(num)[0] = c->n_dropped;
  INTEGER(num)[1] = c->n_used;
  SEXP last = PROTECT(lcons(num, R_NilValue));
  SEXP args = PROTECT(list5(text, cls, arg, sam, col));   // (Before install(), which can allocate too.)
  SEXP call = PROTECT(lcons(install(is_error ? "native_error" : "native_warning"), args));
  SETCDR(CDDR(CDDR(CDR(call))), last);
  eval(call, ns);
  UNPROTECT(11);
}


//======================================================
// R interface: function `fn` of the core's, with `args`,
// a named list. sexp_limits: cpu_limits(). Its errors
// are R's own, raised by the core's hooks (r_hooks.c).
//======================================================
typedef struct { const char *fn; const mi_node *args; } mieco_call_t;

static SEXP run_call (void *data) {
  const mieco_call_t *c = (const mieco_call_t *) data;
  return from_node(mi_call(c->fn, c->args, NULL));
}

// However the call ended: none is running, and none waits for an error
// (mi_try()), which another .Call() could then raise.
static void end_call (void *data) {
  (void) data;
  mi_call_reset();
}

SEXP C_mieco_call (SEXP sexp_fn, SEXP sexp_args, SEXP sexp_limits) {
  
  mi_call_reset();
  set_cpu_limits(INTEGER(sexp_limits)[0], INTEGER(sexp_limits)[1]);
  
  SEXP         keep = PROTECT(CONS(R_NilValue, R_NilValue));
  mieco_call_t c    = { CHAR(STRING_ELT(sexp_fn, 0)), to_node(sexp_args, keep) };
  SEXP         res  = R_ExecWithCleanup(run_call, &c, end_call, NULL);
  
  UNPROTECT(1);
  return res;
}


//======================================================
// list(mieco's version, the names of the functions).
//======================================================
SEXP C_mieco_functions (void) {
  int  n   = mieco_n_functions();
  SEXP res = PROTECT(allocVector(VECSXP, 2));
  SET_VECTOR_ELT(res, 0, mkString(mieco_version()));
  SEXP fns = allocVector(STRSXP, n);
  SET_VECTOR_ELT(res, 1, fns);
  for (int i = 0; i < n; i++) SET_STRING_ELT(fns, i, mkChar(mieco_function(i)));
  UNPROTECT(1);
  return res;
}
