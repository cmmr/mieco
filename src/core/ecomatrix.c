// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// A count table as the kernels read it (ecomatrix_t, mieco_core.h). A
// binding fills one from its own objects: R's does in src/ecomatrix.c.

#include "mieco_core.h"


//=========================================================
// Ensure we don't overwrite values in the caller's objects.
//=========================================================

static void rw_vec (void **ptr, size_t n_bytes) {

  if (is_safe_ptr(*ptr)) return;

  void *new_ptr = safe_malloc(n_bytes);
  if (*ptr) memcpy(new_ptr, *ptr, n_bytes);
  *ptr = new_ptr;
}

int* rw_pos_vec (ecomatrix_t *em) {
  rw_vec((void**)&(em->pos_vec), ((size_t) em->n_samples + 1) * sizeof(int));
  return em->pos_vec;
}

int* rw_otu_vec (ecomatrix_t *em) {
  rw_vec((void**)&(em->otu_vec), (size_t) em->nnz * sizeof(int));
  return em->otu_vec;
}

double* rw_val_vec (ecomatrix_t *em) {
  rw_vec((void**)&(em->val_vec), (size_t) em->nnz * sizeof(double));
  return em->val_vec;
}

double* rw_clr_vec (ecomatrix_t *em) {
  rw_vec((void**)&(em->clr_vec), (size_t) em->n_samples * sizeof(double));
  return em->clr_vec;
}
