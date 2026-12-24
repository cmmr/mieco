// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/rarefy.c.

#include "mieco.h"
#include "rarefy.h"


// The arguments that every class of table shares.
typedef struct {
  uint32_t *target;    // One per sample, or one for all.
  int       n_target;
  uint64_t  seed;
  int       margin;
  int       n_threads;
} rarefy_args_t;


// `depth`: one target for every sample, or one per sample.
static void check_n_target(const rarefy_args_t *a, int n_sams) {
  if (a->n_target != 1 && a->n_target != n_sams)
    error("`depth` must have one value, or one per sample."); // # nocov
}



/*
 * Each rarefies the values of sexp_res_mtx, a duplicate of the input. For
 * `VECSXP`s like slam and Matrix objects, the vector of values is replaced
 * by a copy that takes the rarefied ones.
 */

// Base R dense `matrix`
static void rarefy_base(const rarefy_args_t *a, SEXP sexp_val_mtx, SEXP sexp_res_mtx) {
  
  int n_sams = (a->margin == 1) ? nrows(sexp_val_mtx) : ncols(sexp_val_mtx);
  int n_otus = (a->margin == 1) ? ncols(sexp_val_mtx) : nrows(sexp_val_mtx);
  check_n_target(a, n_sams);
  
  rarefy_matrix(
    a->target, a->n_target, a->seed, a->margin, REAL(sexp_val_mtx),
    REAL(sexp_res_mtx), n_sams, n_otus, a->n_threads );
}


// `Matrix` package's `dgeMatrix` dense matrix
static void rarefy_dgeMatrix(const rarefy_args_t *a, SEXP sexp_res_mtx) {
  
  SEXP sexp_dim_vec = PROTECT(R_do_slot(sexp_res_mtx, install("Dim")));
  SEXP sexp_val_vec = PROTECT(R_do_slot(sexp_res_mtx, install("x")));
  SEXP sexp_res_vec = PROTECT(duplicate(sexp_val_vec));
  R_do_slot_assign(sexp_res_mtx, install("x"), sexp_res_vec);
  
  int n_sams = INTEGER(sexp_dim_vec)[(a->margin == 1) ? 0 : 1];
  int n_otus = INTEGER(sexp_dim_vec)[(a->margin == 1) ? 1 : 0];
  check_n_target(a, n_sams);
  
  rarefy_matrix(
    a->target, a->n_target, a->seed, a->margin, REAL(sexp_val_vec),
    REAL(sexp_res_vec), n_sams, n_otus, a->n_threads );
  
  UNPROTECT(3);
}


// `slam` package's `simple_triplet_matrix`, whose indices are 1-based
static void rarefy_slam(const rarefy_args_t *a, SEXP sexp_res_mtx) {
  
  SEXP sexp_val_vec = PROTECT(get(sexp_res_mtx, "v"));
  SEXP sexp_i       = PROTECT(get(sexp_res_mtx, "i"));
  SEXP sexp_j       = PROTECT(get(sexp_res_mtx, "j"));
  SEXP sexp_nrow    = PROTECT(get(sexp_res_mtx, "nrow"));
  SEXP sexp_ncol    = PROTECT(get(sexp_res_mtx, "ncol"));
  
  SEXP sexp_res_vec = PROTECT(duplicate(sexp_val_vec));
  set(sexp_res_mtx, "v", sexp_res_vec);
  
  int *sam_vec = INTEGER((a->margin == 1) ? sexp_i : sexp_j);
  int  n_sams  = INTEGER((a->margin == 1) ? sexp_nrow : sexp_ncol)[0];
  check_n_target(a, n_sams);
  
  rarefy_triplets(
    a->target, a->n_target, a->seed, 1, sam_vec, REAL(sexp_val_vec),
    REAL(sexp_res_vec), LENGTH(sexp_val_vec), n_sams, a->n_threads );
  
  UNPROTECT(6);
}


// `Matrix` package's `dgTMatrix` triplet matrix
static void rarefy_dgTMatrix(const rarefy_args_t *a, SEXP sexp_res_mtx) {
  
  SEXP sexp_val_vec = PROTECT(R_do_slot(sexp_res_mtx, install("x")));
  SEXP sexp_i       = PROTECT(R_do_slot(sexp_res_mtx, install("i")));
  SEXP sexp_j       = PROTECT(R_do_slot(sexp_res_mtx, install("j")));
  SEXP sexp_dim     = PROTECT(R_do_slot(sexp_res_mtx, install("Dim")));
  
  SEXP sexp_res_vec = PROTECT(duplicate(sexp_val_vec));
  R_do_slot_assign(sexp_res_mtx, install("x"), sexp_res_vec);
  
  int *sam_vec = INTEGER((a->margin == 1) ? sexp_i : sexp_j);
  int  n_sams  = INTEGER(sexp_dim)[(a->margin == 1) ? 0 : 1];
  check_n_target(a, n_sams);
  
  rarefy_triplets(
    a->target, a->n_target, a->seed, 0, sam_vec, REAL(sexp_val_vec),
    REAL(sexp_res_vec), LENGTH(sexp_val_vec), n_sams, a->n_threads );
  
  UNPROTECT(5);
}


// `Matrix` package's `dgCMatrix` compressed sparse matrix
static void rarefy_dgCMatrix(const rarefy_args_t *a, SEXP sexp_res_mtx) {
  
  SEXP sexp_val_vec = PROTECT(R_do_slot(sexp_res_mtx, install("x")));
  SEXP sexp_i       = PROTECT(R_do_slot(sexp_res_mtx, install("i")));
  SEXP sexp_p       = PROTECT(R_do_slot(sexp_res_mtx, install("p")));
  SEXP sexp_dim     = PROTECT(R_do_slot(sexp_res_mtx, install("Dim")));
  
  SEXP sexp_res_vec = PROTECT(duplicate(sexp_val_vec));
  R_do_slot_assign(sexp_res_mtx, install("x"), sexp_res_vec);
  
  int n_sams = INTEGER(sexp_dim)[(a->margin == 1) ? 0 : 1];
  check_n_target(a, n_sams);
  
  if (a->margin == 1)
    rarefy_triplets(
      a->target, a->n_target, a->seed, 0, INTEGER(sexp_i), REAL(sexp_val_vec),
      REAL(sexp_res_vec), LENGTH(sexp_val_vec), n_sams, a->n_threads );
  else
    rarefy_by_sample(
      a->target, a->n_target, a->seed, INTEGER(sexp_p), REAL(sexp_val_vec),
      REAL(sexp_res_vec), n_sams, a->n_threads );
  
  UNPROTECT(5);
}


/*
 * Compacts a slam::simple_triplet_matrix (S3 object)
 * uses "v", "i", "j" components.
 */
static void compact_slam(SEXP sexp_mtx) {
    SEXP sexp_v = PROTECT(get(sexp_mtx, "v"));
    SEXP sexp_i = PROTECT(get(sexp_mtx, "i"));
    SEXP sexp_j = PROTECT(get(sexp_mtx, "j"));
    
    int n_all   = LENGTH(sexp_v);
    int nnz_new = count_nonzero(REAL(sexp_v), n_all);
    
    if (nnz_new == n_all) { UNPROTECT(3); return; }
    
    SEXP sexp_new_v = PROTECT(allocVector(REALSXP, nnz_new));
    SEXP sexp_new_i = PROTECT(allocVector(INTSXP,  nnz_new));
    SEXP sexp_new_j = PROTECT(allocVector(INTSXP,  nnz_new));
    
    compact_triplets(
      INTEGER(sexp_i), INTEGER(sexp_j), REAL(sexp_v), n_all,
      INTEGER(sexp_new_i), INTEGER(sexp_new_j), REAL(sexp_new_v) );
    
    set(sexp_mtx, "v", sexp_new_v);
    set(sexp_mtx, "i", sexp_new_i);
    set(sexp_mtx, "j", sexp_new_j);
    
    UNPROTECT(6);
}


/*
 * Compacts a dgCMatrix by removing explicit zeros (0.0) from the
 * x and i slots and updating the p slot.
 */
static void compact_dgCMatrix(SEXP sexp_mtx) {
    SEXP sexp_p = PROTECT(R_do_slot(sexp_mtx, install("p")));
    SEXP sexp_i = PROTECT(R_do_slot(sexp_mtx, install("i")));
    SEXP sexp_x = PROTECT(R_do_slot(sexp_mtx, install("x")));
    
    int *p       = INTEGER(sexp_p);
    int  ncol    = LENGTH(sexp_p) - 1;
    int  nnz_old = p[ncol];
    int  nnz_new = count_nonzero(REAL(sexp_x), nnz_old);
    
    // Optimization: If no zeros were created, do nothing.
    if (nnz_new == nnz_old) { UNPROTECT(3); return; }
    
    SEXP sexp_new_i = PROTECT(allocVector(INTSXP, nnz_new));
    SEXP sexp_new_x = PROTECT(allocVector(REALSXP, nnz_new));
    
    compact_columns(
      p, INTEGER(sexp_i), REAL(sexp_x), ncol,
      INTEGER(sexp_new_i), REAL(sexp_new_x) );
    
    R_do_slot_assign(sexp_mtx, install("i"), sexp_new_i);
    R_do_slot_assign(sexp_mtx, install("x"), sexp_new_x);
    
    UNPROTECT(5);
}


/*
 * Compacts a Matrix::dgTMatrix (S4 object)
 * uses "x", "i", "j" slots.
 */
static void compact_dgTMatrix(SEXP sexp_mtx) {
    SEXP sexp_x = PROTECT(R_do_slot(sexp_mtx, install("x")));
    SEXP sexp_i = PROTECT(R_do_slot(sexp_mtx, install("i")));
    SEXP sexp_j = PROTECT(R_do_slot(sexp_mtx, install("j")));
    
    int n_all   = LENGTH(sexp_x);
    int nnz_new = count_nonzero(REAL(sexp_x), n_all);
    
    if (nnz_new == n_all) { UNPROTECT(3); return; }
    
    SEXP sexp_new_x = PROTECT(allocVector(REALSXP, nnz_new));
    SEXP sexp_new_i = PROTECT(allocVector(INTSXP,  nnz_new));
    SEXP sexp_new_j = PROTECT(allocVector(INTSXP,  nnz_new));
    
    compact_triplets(
      INTEGER(sexp_i), INTEGER(sexp_j), REAL(sexp_x), n_all,
      INTEGER(sexp_new_i), INTEGER(sexp_new_j), REAL(sexp_new_x) );
    
    R_do_slot_assign(sexp_mtx, install("x"), sexp_new_x);
    R_do_slot_assign(sexp_mtx, install("i"), sexp_new_i);
    R_do_slot_assign(sexp_mtx, install("j"), sexp_new_j);
    
    UNPROTECT(6);
}



//======================================================
// R interface.
//======================================================
SEXP C_rarefy(
    SEXP sexp_otu_mtx, SEXP sexp_depth,
    SEXP sexp_seed,    SEXP sexp_margin,
    SEXP sexp_n_threads ) {
  
  init_n_ptrs(10);
  
  rarefy_args_t a;
  
  // `depth`: one target for every sample, or one per sample (checked in R).
  a.n_target = LENGTH(sexp_depth);
  a.target   = (uint32_t*) safe_malloc(a.n_target * sizeof(uint32_t));
  for (int i = 0; i < a.n_target; i++)
    a.target[i] = (uint32_t) ((TYPEOF(sexp_depth) == INTSXP) ?
      INTEGER(sexp_depth)[i] : REAL(sexp_depth)[i]);
  
  a.seed      = (uint64_t) asInteger(sexp_seed);
  a.margin    = asInteger(sexp_margin);
  a.n_threads = asInteger(sexp_n_threads);
  
  
  /*
   * Shallow copy input matrix to result matrix.
   * For `VECSXP`s like slam and Matrix objects,
   * the underlying `REALSXP`s are still shared by
   * the input and result `SEXP`s at this point.
   */
  SEXP sexp_res_mtx = PROTECT(duplicate(sexp_otu_mtx));
  
  
  if (isMatrix(sexp_otu_mtx))                               { rarefy_base(&a, sexp_otu_mtx, sexp_res_mtx); }
  else if (inherits(sexp_otu_mtx, "simple_triplet_matrix")) { rarefy_slam(&a, sexp_res_mtx);      }
  else if (inherits(sexp_otu_mtx, "dgCMatrix"))             { rarefy_dgCMatrix(&a, sexp_res_mtx); }
  else if (inherits(sexp_otu_mtx, "dgTMatrix"))             { rarefy_dgTMatrix(&a, sexp_res_mtx); }
  else if (inherits(sexp_otu_mtx, "dgeMatrix"))             { rarefy_dgeMatrix(&a, sexp_res_mtx); }
  else   { error("Unrecognized matrix format."); } // # nocov
  
  
  // Post-process: Remove explicit zeros to restore sparsity
  if      (inherits(sexp_res_mtx, "simple_triplet_matrix")) { compact_slam(sexp_res_mtx);      }
  else if (inherits(sexp_res_mtx, "dgCMatrix"))             { compact_dgCMatrix(sexp_res_mtx); }
  else if (inherits(sexp_res_mtx, "dgTMatrix"))             { compact_dgTMatrix(sexp_res_mtx); }
  
  free_all();
  UNPROTECT(1);
  return sexp_res_mtx;
}
