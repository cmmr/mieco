// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The nodes of a result file (plans/cli.md, "Nodes"): a node of
// mieco_api.h as JSON, and back. Ported from node_write() and node_read()
// (R/cli_json.r).

#ifndef MIECO_RESULT_FILE_H
#define MIECO_RESULT_FILE_H

#include "json.h"
#include "mieco_api.h"

// The version of the format of result files that this reads and writes.
#define MI_RESULT_VERSION 1

void mi_out_node(const mi_out_t *out, const mi_node *x);

// The node that `x` describes, in the call's own memory; its strings are
// those of `x`. An input error, without an argument, when it describes none.
mi_node *mi_json_node(const mi_json_t *x);

// The result in the document of a result file, and the record of the call
// that made it (NULL: it has none).
mi_node *mi_result_read(const mi_json_t *doc, const mi_source_t *src, const mi_json_t **call);

#endif
