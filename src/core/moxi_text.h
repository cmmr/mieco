// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What a moxi file says, as text: for the tests that two files have the same content, whose bytes may differ.

#ifndef MIECO_MOXI_TEXT_H
#define MIECO_MOXI_TEXT_H

#include "moxi_read.h"

// Everything that the file holds, in its order, a line for each thing: attributes, axes, matrices, trees,
// classifications and the history, with the type of every array and every value. With `plain`,
// without what differs between two runs of one command: the file's `file_written`, and of the steps
// that are mieco's their `time`, `environment` and `duration`, in whose place is whether there is one. How the arrays
// are stored (their blocks, compression and chunks) and the file's hash are never in it.
void mi_moxi_text_out(const mi_out_t *out, moxi_file *f, int plain);

#endif
