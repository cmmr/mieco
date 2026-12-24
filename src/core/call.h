// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// For the files that hold mi_call()'s handlers (plans/core_call.md).

#ifndef MIECO_CALL_H
#define MIECO_CALL_H

#include "mieco_core.h"
#include "mieco_api.h"

// A function the core runs by name: `run` gets the arguments (a list node
// with names, or a null node) and returns the result, made in
// mi_result_pool(). Its scratch is mi_alloc()'s; its errors, mi_error()'s
// and mi_input_error()'s.
typedef struct {
  const char *name;
  mi_node  *(*run)(const mi_node *args);
} mi_fn_t;

// Where the running call's result goes: the binding's pool, or NULL for
// the call's own memory.
mi_pool *mi_result_pool(void);

// After an error left a call (the bindings' entry points do this before
// each outermost call): no call is running.
void mi_call_reset(void);

#endif
