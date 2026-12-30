// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// A study that a binding holds between calls (mieco_api.h, "Datasets"): a thin
// adapter over moxi's `moxi_file`, whose arrays are in memory, with the parts
// that mieco's functions take from it as nodes (plans/core_moxi.md, 3).

#ifndef MIECO_DATASET_H
#define MIECO_DATASET_H

#include "frame.h"
#include "moxi_read.h"

struct mi_dataset {
  moxi_file *f;         // Its own, loaded: nothing of it is in a file any more.
  mi_pool   *pool;      // Of the nodes.
  moxi_array cells;     // What the counts lie in, when they are not copied.
  mi_moxi_t  part;      // `counts` as moxi has them: a column per sample where its
                        // rows are samples.
};

// `matrix` of a file (as mi_moxi_parts() has it), whose arrays are in memory that
// can outlive the call (mi_moxi_lasting()). The file is the dataset's from then on.
// `sparse`: a matrix that is stored as sparse stays so, and what functions make of
// it is sparse, too. (How it is stored is the writer's choice, so by default nobody
// sees it.)
mi_dataset_t *mi_dataset_new(moxi_file *f, const char *matrix, int sparse, const mi_source_t *src);

// Until mi_dataset_made(), an error frees the one that mi_dataset_new() made last
// (mi_call_reset(), by mi_dataset_let_go()): its maker calls it when nothing can fail
// any more.
void mi_dataset_made(void);
void mi_dataset_let_go(void);

// The arguments of a call of `fn` with a dataset's part in the place of each
// dataset, and columns of its metadata for those that its keys stand for (mi_key_arg()):
// `args` itself when there is none.
const mi_node *mi_dataset_args(const char *fn, const mi_arg_t *table, const mi_node *args);

// The arguments that a study's keys stand for when a call hasn't them, k = 0, 1, ...:
// the key, MI_KEY_*, of argument *arg of `fn` (with `measure`, or NULL), or MI_KEY_NONE
// when `fn` has no such argument, or doesn't need it; -1 after the last.
#define MI_KEY_NONE (MI_KEY_CONTROLS + 1)
int mi_key_arg(int k, const char *fn, const char *measure, const char **arg);

// The dataset that a node is, or NULL.
const mi_dataset_t *mi_dataset_in(const mi_node *x);

#endif
