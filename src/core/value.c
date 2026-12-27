// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Nodes and pools (mieco_api.h).

#include "mieco_core.h"
#include "mieco_api.h"


//======================================================
// Pools: a list of malloc()ed blocks.
//======================================================
typedef struct pool_block {
  struct pool_block *next;
  size_t             pad;   // Keeps what follows aligned as malloc() aligns.
} pool_block_t;

struct mi_pool {
  pool_block_t *blocks;
};

// Above 0 while a call runs (call.c) on this thread: then no memory is an
// error of the call's, raised as any other; outside a call, and on any
// other thread, a NULL for the binding. Each thread has its own, so that
// a binding that builds nodes on one thread while another's call runs
// never jumps into that call.
MI_THREAD_LOCAL int mi_call_depth = 0;

// # nocov start: R's calls have no pool (test_core.c)
mi_pool *mi_pool_new (void) {
  mi_pool *pool = (mi_pool *) malloc(sizeof(mi_pool));
  if (pool) pool->blocks = NULL;
  return pool;
}

void mi_pool_free (mi_pool *pool) {
  if (!pool) return;
  while (pool->blocks) {
    pool_block_t *next = pool->blocks->next;
    free(pool->blocks);
    pool->blocks = next;
  }
  free(pool);
}
// # nocov end

void *mi_pool_alloc (mi_pool *pool, size_t n, size_t size) {
  if (size && n > (SIZE_MAX - sizeof(pool_block_t)) / size) { // # nocov start
    if (mi_call_depth) mi_no_memory("cannot allocate %g bytes", (double) n * (double) size);
    return NULL;
  }                                                           // # nocov end
  size_t bytes = n * size;
  void  *p;
  if (!pool) {
    // The call's own memory, which the binding's alloc() never fails to give.
    p = mi_alloc(bytes ? bytes : 1, 1);
  } else { // # nocov start: R's calls have no pool
    pool_block_t *b = (pool_block_t *) malloc(sizeof(pool_block_t) + (bytes ? bytes : 1));
    if (!b) {
      if (mi_call_depth) mi_no_memory("cannot allocate %g bytes", (double) bytes);
      return NULL;
    }
    b->next      = pool->blocks;
    pool->blocks = b;
    p = (void *) (b + 1);
  }        // # nocov end
  memset(p, 0, bytes);
  return p;
}

const char *mi_pool_string (mi_pool *pool, const char *s) {
  if (!s) return NULL;
  size_t len = strlen(s) + 1;
  char  *t   = (char *) mi_pool_alloc(pool, len, 1);
  if (t) memcpy(t, s, len);
  return t;
}


//======================================================
// Nodes.
//======================================================
static size_t type_size (int type) {
  switch (type) {
    case MI_T_LOGICAL:
    case MI_T_INTEGER:  return sizeof(int);
    case MI_T_DOUBLE:   return sizeof(double);
    case MI_T_STRING:
    case MI_T_FORMULA:
    case MI_T_LANGUAGE: return sizeof(const char *);
    case MI_T_LIST:     return sizeof(mi_node *);
    default:            return 0; // # nocov
  }
}

static mi_node *node_shell (mi_pool *pool, int type, size_t n) {
  mi_node *node = (mi_node *) mi_pool_alloc(pool, 1, sizeof(mi_node));
  if (!node) return NULL;
  node->type = type;
  node->n    = type == MI_T_NULL ? 0 : n;
  return node;
}

#define MANY 4096

mi_node *mi_node_new (mi_pool *pool, int type, size_t n) {
  mi_node *node = node_shell(pool, type, n);
  if (!node || type == MI_T_NULL) return node;
  // (Many numbers of a call without a pool: the binding's own vector, if it gives one.)
  if (!pool && n >= MANY && (type == MI_T_DOUBLE || type == MI_T_INTEGER || type == MI_T_LOGICAL) && (node->v.any = mi_vector(type, n)) != NULL) {
    memset(node->v.any, 0, n * type_size(type));
    return node;
  }
  node->v.any = mi_pool_alloc(pool, n, type_size(type));
  if (!node->v.any) return NULL;
  if (type == MI_T_LIST)
    for (size_t k = 0; k < n; k++) {
      node->v.list[k] = node_shell(pool, MI_T_NULL, 0);
      if (!node->v.list[k]) return NULL;
    }
  return node;
}

mi_node *mi_node_wrap (mi_pool *pool, int type, const void *values, size_t n) {
  mi_node *node = node_shell(pool, type, n);
  if (node) node->v.any = (void *) values;   // Never written to.
  return node;
}

mi_node *mi_node_null (mi_pool *pool) {
  return node_shell(pool, MI_T_NULL, 0);
}

mi_node *mi_node_logical (mi_pool *pool, int value) {
  mi_node *node = mi_node_new(pool, MI_T_LOGICAL, 1);
  if (node) node->v.i[0] = value;
  return node;
}

mi_node *mi_node_integer (mi_pool *pool, int value) {
  mi_node *node = mi_node_new(pool, MI_T_INTEGER, 1);
  if (node) node->v.i[0] = value;
  return node;
}

mi_node *mi_node_double (mi_pool *pool, double value) {
  mi_node *node = mi_node_new(pool, MI_T_DOUBLE, 1);
  if (node) node->v.d[0] = value;
  return node;
}

mi_node *mi_node_string (mi_pool *pool, const char *value) {
  mi_node *node = mi_node_new(pool, MI_T_STRING, 1);
  if (node) node->v.s[0] = mi_pool_string(pool, value);
  return node;
}

mi_node *mi_node_attr (const mi_node *node, const char *name) {
  if (!node) return NULL;
  for (int k = 0; k < node->n_attr; k++)
    if (strcmp(node->attr_name[k], name) == 0) return node->attr[k];
  return NULL;
}

void mi_node_set_attr (mi_pool *pool, mi_node *node, const char *name, mi_node *value) {
  for (int k = 0; k < node->n_attr; k++)
    if (strcmp(node->attr_name[k], name) == 0) { // # nocov start: other bindings' (test_core.c)
      if (value) { node->attr[k] = value; return; }
      for (int j = k + 1; j < node->n_attr; j++) {
        node->attr_name[j - 1] = node->attr_name[j];
        node->attr[j - 1]      = node->attr[j];
      }
      node->n_attr--;
      return;
    }                                            // # nocov end
  if (!value) return;

  // Room for a few more each time.
  if (node->n_attr % 4 == 0) {
    size_t        cap   = (size_t) node->n_attr + 4;
    const char  **names = (const char **) mi_pool_alloc(pool, cap, sizeof(const char *));
    mi_node     **attrs = (mi_node **)    mi_pool_alloc(pool, cap, sizeof(mi_node *));
    if (!names || !attrs) return;
    if (node->n_attr) {
      memcpy(names, node->attr_name, (size_t) node->n_attr * sizeof(const char *));
      memcpy(attrs, node->attr,      (size_t) node->n_attr * sizeof(mi_node *));
    }
    node->attr_name = names;
    node->attr      = attrs;
  }
  node->attr_name[node->n_attr] = mi_pool_string(pool, name);
  node->attr[node->n_attr]      = value;
  node->n_attr++;
}

mi_node *mi_node_get (const mi_node *list, const char *name) {
  if (!list || list->type != MI_T_LIST) return NULL;
  const mi_node *names = mi_node_attr(list, "names");
  if (!names || names->type != MI_T_STRING) return NULL;
  for (size_t k = 0; k < list->n && k < names->n; k++)
    if (names->v.s[k] && strcmp(names->v.s[k], name) == 0) return list->v.list[k];
  return NULL;
}

void mi_node_set (mi_pool *pool, mi_node *list, size_t i, const char *name, mi_node *value) {
  list->v.list[i] = value;
  if (!name) return;
  mi_node *names = mi_node_attr(list, "names");
  if (!names) {
    names = mi_node_new(pool, MI_T_STRING, list->n);
    if (!names) return;
    for (size_t k = 0; k < list->n; k++) names->v.s[k] = "";
    mi_node_set_attr(pool, list, "names", names);
  }
  names->v.s[i] = mi_pool_string(pool, name);
}

int mi_node_inherits (const mi_node *node, const char *cls) {
  const mi_node *c = mi_node_attr(node, "class");
  if (!c || c->type != MI_T_STRING) return 0;
  for (size_t k = 0; k < c->n; k++)
    if (c->v.s[k] && strcmp(c->v.s[k], cls) == 0) return 1;
  return 0;
}

// For bindings without the core's inline functions.
double mi_node_na_real (void) { return MI_NA_REAL; }      // # nocov
int    mi_node_is_na (double x) { return mi_is_na(x); }   // # nocov

mi_node *mi_node_copy (mi_pool *pool, const mi_node *node) {
  if (!node) return NULL;
  mi_node *out = mi_node_new(pool, node->type, node->n);
  if (!out) return NULL;
  switch (node->type) {
    case MI_T_NULL: break;
    case MI_T_DATASET: out->v.any = node->v.any; break;   // The same one.
    case MI_T_LIST:
      for (size_t k = 0; k < node->n; k++) {
        out->v.list[k] = mi_node_copy(pool, node->v.list[k]);
        if (!out->v.list[k]) return NULL;
      }
      break;
    case MI_T_STRING:
    case MI_T_FORMULA:
    case MI_T_LANGUAGE:
      for (size_t k = 0; k < node->n; k++) out->v.s[k] = mi_pool_string(pool, node->v.s[k]);
      break;
    default:
      if (node->n) memcpy(out->v.any, node->v.any, node->n * type_size(node->type));
  }
  for (int k = 0; k < node->n_attr; k++) {
    mi_node *a = mi_node_copy(pool, node->attr[k]);
    if (!a) return NULL;
    mi_node_set_attr(pool, out, node->attr_name[k], a);
  }
  return out;
}

// # nocov start: R has identical() (test_core.c)
int mi_node_identical (const mi_node *a, const mi_node *b) {
  if (a == b) return 1;
  if (!a || !b) return 0;
  if (a->type != b->type || a->n != b->n || a->n_attr != b->n_attr) return 0;
  switch (a->type) {
    case MI_T_NULL: break;
    case MI_T_DATASET: if (a->v.any != b->v.any) return 0; break;
    case MI_T_LIST:
      for (size_t k = 0; k < a->n; k++)
        if (!mi_node_identical(a->v.list[k], b->v.list[k])) return 0;
      break;
    case MI_T_STRING:
    case MI_T_FORMULA:
    case MI_T_LANGUAGE:
      for (size_t k = 0; k < a->n; k++) {
        const char *x = a->v.s[k], *y = b->v.s[k];
        if ((x == NULL) != (y == NULL)) return 0;
        if (x && strcmp(x, y) != 0) return 0;
      }
      break;
    default:
      // Bit for bit: NA is not NaN, and -0 is not 0.
      if (a->n && memcmp(a->v.any, b->v.any, a->n * type_size(a->type)) != 0) return 0;
  }
  for (int k = 0; k < a->n_attr; k++)
    if (!mi_node_identical(a->attr[k], mi_node_attr(b, a->attr_name[k]))) return 0;
  return 1;
}
// # nocov end
