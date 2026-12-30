// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// A count table as the kernels read it (ecomatrix_t, mieco_core.h), made
// from the arrays of a dense matrix, of compressed columns or of triplets
// (ecomatrix.h). A binding unpacks its own objects into those: R's does in
// src/core/ecomatrix.c, and frame_inputs.c does it for mi_call()'s nodes.

#include "mieco_core.h"
#include "ecomatrix.h"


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



//=========================================================
// Building one.
//=========================================================

// An integer or logical value as a double, keeping NA as NA, as R does.
#define INT_TO_DBL(x) ((x) == MI_NA_INT ? MI_NA_REAL : (double)(x))


// Frees mieco's allocations, then raises an error.
MI_NORET static void import_error (const char *msg) {
  free_all();
  mi_error("%s", msg);
}


// A sparse matrix's index vector must be an integer vector of
// the given length (that of its values).
static const int* index_vec (em_index_t idx, int nnz, const char *what) {
  if (!idx.v || idx.n != (size_t) nnz) {
    free_all();
    mi_error("Sparse matrix is invalid: `%s` must be an integer vector as long as its values.", what);
  }
  return idx.v;
}


// Values may be doubles, integers, or logicals.
static void check_values (em_values_t x) {
  if (!x.d && !x.i) mi_error("Input must be numeric"); // # nocov
}


static void assign_sparse_vals (ecomatrix_t *em, em_values_t x) {
  
  check_values(x);
  
  if (x.d) {
    em->val_vec = (double *) x.d;   // rw_val_vec() copies it first.
  }
  else {
    
    double *val_vec = rw_val_vec(em);
    
    int nnz = em->nnz;
    for (int i = 0; i < nnz; i++) {
      val_vec[i] = INT_TO_DBL(x.i[i]);
    }
  }
}


static void assign_dense_vals (ecomatrix_t *em, em_values_t x, int mtx_len, int margin) {
  
  int n_samples = em->n_samples;
  int n_otus    = em->n_otus;
  
  const double *dbl_vals = x.d;
  const int    *int_vals = x.i;
  
  if (!dbl_vals && !int_vals) mi_error("Input must be numeric");
  
  
  // Count the number of non-zero entries.
  // --------------------------------------------
  
  int nnz = 0;
  
  if (dbl_vals != NULL) {
    for (int i = 0; i < mtx_len; i++) {
      if (dbl_vals[i]) nnz++;
    }
  }
  else {
    for (int i = 0; i < mtx_len; i++) {
      if (int_vals[i]) nnz++;
    }
  }
  em->nnz = nnz;
  
  
  // Allocate based on n_samples and nnz
  int    *pos_vec = rw_pos_vec(em);
  int    *otu_vec = rw_otu_vec(em);
  double *val_vec = rw_val_vec(em);
  if (!(pos_vec && otu_vec && val_vec)) return;
  
  pos_vec[n_samples] = nnz;
  
  
  
  // Four modes: int|dbl * margin1|margin2
  // --------------------------------------------
  
  int i = 0;
  
  if (margin == 1) {
    
    int n_rows = n_samples;
    int n_cols = n_otus;
    
    if (dbl_vals != NULL) { // Importing doubles
      
      for (int row = 0; row < n_rows; row++) {
        pos_vec[row] = i;
        for (int col = 0; col < n_cols; col++) {
          double v = dbl_vals[row + n_rows * col];
          if (v) {
            otu_vec[i] = col;
            val_vec[i] = v;
            i++;
          }
        }
      }
      
    }
    else { // Importing integers/logicals
      
      for (int row = 0; row < n_rows; row++) {
        pos_vec[row] = i;
        for (int col = 0; col < n_cols; col++) {
          int v = int_vals[row + n_rows * col];
          if (v) {
            otu_vec[i] = col;
            val_vec[i] = INT_TO_DBL(v);
            i++;
          }
        }
      }
      
    }
    
  }
  else { // margin == 2
    
    int n_cols = n_samples;
    int n_rows = n_otus;
    
    if (dbl_vals != NULL) { // Importing doubles
    
      for (int col = 0; col < n_cols; col++) {
        pos_vec[col] = i;
        for (int row = 0; row < n_rows; row++) {
          double v = dbl_vals[row + n_rows * col];
          if (v) {
            otu_vec[i] = row;
            val_vec[i] = v;
            i++;
          }
        }
      }
      
    }
    else { // Importing integers/logicals
      
      for (int col = 0; col < n_cols; col++) {
        pos_vec[col] = i;
        for (int row = 0; row < n_rows; row++) {
          int v = int_vals[row + n_rows * col];
          if (v) {
            otu_vec[i] = row;
            val_vec[i] = INT_TO_DBL(v);
            i++;
          }
        }
      }
      
    }
    
  }
  
  
}



//=========================================================
// Sparse input that isn't already sample-major (dgCMatrix
// with margin = 1, dgTMatrix, slam) is reordered so each
// sample's entries are contiguous with otus increasing.
//
// Stable counting sorts make this O(nnz + n_samples +
// n_otus). Since (sample, otu) pairs are unique, the order
// is fully determined. Duplicate pairs, if any, are kept
// as separate entries, adjacent and in input order.
//=========================================================


// Every index must be in [base, base + n). Indices become
// memory offsets below, so out-of-range ones are fatal.
static void check_indices (const int *idx_vec, int nnz, int n, int base) {
  
  for (int i = 0; i < nnz; i++) {
    int idx = idx_vec[i];
    if (idx < base || idx - base >= n) {
      free_all();
      mi_error("Sparse matrix has an index out of range.");
    }
  }
}


// Allocate pos_vec and set pos_vec[s] to where sample s's
// entries start; pos_vec[n_samples] = nnz.
static int* count_samples (ecomatrix_t *em, const int *sam_in, int base) {
  
  int  n_samples = em->n_samples;
  int  nnz       = em->nnz;
  int *pos_vec   = rw_pos_vec(em);
  
  memset(pos_vec, 0, ((size_t) n_samples + 1) * sizeof(int));
  
  for (int i = 0; i < nnz; i++)
    pos_vec[sam_in[i] - base + 1]++;
  
  for (int sam = 0; sam < n_samples; sam++)
    pos_vec[sam + 1] += pos_vec[sam];
  
  return pos_vec;
}


// Scattering with ptr_vec[b]++ as bucket b's write cursor
// leaves ptr_vec[b] at bucket b + 1's start. Shift back.
static void unshift_ptrs (int *ptr_vec, int n_buckets) {
  
  for (int b = n_buckets; b > 0; b--)
    ptr_vec[b] = ptr_vec[b - 1];
  
  ptr_vec[0] = 0;
}


// Entries grouped by otu (column-compressed: col_ptr[otu]
// is where otu's entries start) are scattered by sample.
// Visiting otus in increasing order and keeping each
// otu's entries in order makes the scatter stable.
static void scatter_by_sample (
    ecomatrix_t *em, const int *sam_in, int base, const int *col_ptr, 
    const double *dbl_in, const int *int_in ) {
  
  int n_samples = em->n_samples;
  int n_otus    = em->n_otus;
  
  int    *pos_vec = count_samples(em, sam_in, base);
  int    *otu_vec = rw_otu_vec(em);
  double *val_vec = rw_val_vec(em);
  
  for (int otu = 0; otu < n_otus; otu++) {
    int end = col_ptr[otu + 1];
    for (int i = col_ptr[otu]; i < end; i++) {
      int dst = pos_vec[sam_in[i] - base]++;
      otu_vec[dst] = otu;
      val_vec[dst] = dbl_in ? dbl_in[i] : INT_TO_DBL(int_in[i]);
    }
  }
  
  unshift_ptrs(pos_vec, n_samples);
}



//=========================================================
// Import (sample, otu, value) triplets given in any order.
// Indices are 0-based (Matrix) or 1-based (slam).
//=========================================================

static void import_triplet (ecomatrix_t *em, const int *sam_in, const int *otu_in, em_values_t x, int base) {
  
  int n_samples = em->n_samples;
  int n_otus    = em->n_otus;
  int nnz       = em->nnz;
  
  const double *dbl_in = x.d;
  const int    *int_in = x.i;
  check_values(x);
  
  check_indices(sam_in, nnz, n_samples, base);
  check_indices(otu_in, nnz, n_otus,    base);
  
  
  // Note how the input is already ordered.
  // --------------------------------------------
  
  int sam_sorted = 1; // by sample, then otu
  int otu_sorted = 1; // by otu
  
  for (int i = 1; i < nnz; i++) {
    int prev_sam = sam_in[i - 1], sam = sam_in[i];
    int prev_otu = otu_in[i - 1], otu = otu_in[i];
    if (prev_otu > otu) {
      otu_sorted = 0;
      if (prev_sam == sam) sam_sorted = 0;
    }
    if (prev_sam > sam) sam_sorted = 0;
  }
  
  
  // Already in (sample, otu) order.
  // --------------------------------------------
  
  if (sam_sorted) {
    
    count_samples(em, sam_in, base);
    
    if (base == 0) {
      em->otu_vec = (int *) otu_in;   // rw_otu_vec() copies it first.
    }
    else {
      int *otu_vec = rw_otu_vec(em);
      for (int i = 0; i < nnz; i++)
        otu_vec[i] = otu_in[i] - base;
    }
    
    assign_sparse_vals(em, x);
    return;
  }
  
  
  // Where each otu's entries start, once grouped by otu.
  // --------------------------------------------
  
  int *col_ptr = (int*) safe_malloc(((size_t) n_otus + 1) * sizeof(int));
  memset(col_ptr, 0, ((size_t) n_otus + 1) * sizeof(int));
  
  for (int i = 0; i < nnz; i++)
    col_ptr[otu_in[i] - base + 1]++;
  
  for (int otu = 0; otu < n_otus; otu++)
    col_ptr[otu + 1] += col_ptr[otu];
  
  
  // Already grouped by otu, in order. Matrix and slam
  // build triplets this way (column-major).
  // --------------------------------------------
  
  if (otu_sorted) {
    scatter_by_sample(em, sam_in, base, col_ptr, dbl_in, int_in);
  }
  
  
  // Otherwise, a stable counting sort by otu moves the
  // (sample, value) pairs into column-compressed order.
  // --------------------------------------------
  
  else {
    
    int    *csc_sam = (int*)    safe_malloc((size_t) nnz * sizeof(int));
    double *csc_val = (double*) safe_malloc((size_t) nnz * sizeof(double));
    
    for (int i = 0; i < nnz; i++) {
      int dst = col_ptr[otu_in[i] - base]++;
      csc_sam[dst] = sam_in[i] - base;
      csc_val[dst] = dbl_in ? dbl_in[i] : INT_TO_DBL(int_in[i]);
    }
    unshift_ptrs(col_ptr, n_otus);
    
    scatter_by_sample(em, csc_sam, 0, col_ptr, csc_val, NULL);
    
    free_one(csc_sam);
    free_one(csc_val);
  }
  
  free_one(col_ptr);
}



//=========================================================
// Import a column-compressed matrix whose rows are samples.
//=========================================================

// Each entry must belong to exactly one column: col_ptr has
// n_cols + 1 elements, from 0 up to nnz, never decreasing.
static void check_col_ptr (em_index_t p, int n_cols, int nnz) {

  if (!p.v || p.n != (size_t) n_cols + 1)
    import_error("Sparse matrix has invalid column pointers.");

  const int *col_ptr = p.v;
  int        bad_ptr = col_ptr[0] != 0 || col_ptr[n_cols] != nnz;
  for (int col = 0; col < n_cols && !bad_ptr; col++)
    if (col_ptr[col] > col_ptr[col + 1]) bad_ptr = 1;
  if (bad_ptr)
    import_error("Sparse matrix has invalid column pointers.");
}


static void import_csc_by_row (ecomatrix_t *em, const int *row_in, const int *col_ptr, em_values_t x) {

  int n_samples = em->n_samples;
  int nnz       = em->nnz;

  check_values(x);
  check_indices(row_in, nnz, n_samples, 0);

  scatter_by_sample(em, row_in, 0, col_ptr, x.d, x.i);
}



//=========================================================
// Explicitly stored zeros are dropped, and repeated
// (sample, otu) entries summed, as the Matrix package
// defines them, so that sparse input gives the same
// results as dense input. Each sample's entries are in
// order of otu, so repeats are adjacent.
//=========================================================

static void compact_entries (ecomatrix_t *em) {

  int     n_samples = em->n_samples;
  int    *pos_vec   = em->pos_vec;
  int    *otu_vec   = em->otu_vec;
  double *val_vec   = em->val_vec;

  // Most inputs need nothing done: look before copying.
  int needed = 0;
  for (int sam = 0; sam < n_samples && !needed; sam++)
    for (int i = pos_vec[sam]; i < pos_vec[sam + 1]; i++)
      if (val_vec[i] == 0 || (i > pos_vec[sam] && otu_vec[i] == otu_vec[i - 1])) {
        needed = 1;
        break;
      }
  if (!needed) return;

  pos_vec = rw_pos_vec(em);
  otu_vec = rw_otu_vec(em);
  val_vec = rw_val_vec(em);

  int dst = 0;
  for (int sam = 0; sam < n_samples; sam++) {

    int start = dst;
    int end   = pos_vec[sam + 1];

    for (int i = pos_vec[sam]; i < end; i++) {
      if (dst > start && otu_vec[dst - 1] == otu_vec[i]) {
        val_vec[dst - 1] += val_vec[i];
      }
      else {
        otu_vec[dst] = otu_vec[i];
        val_vec[dst] = val_vec[i];
        dst++;
      }
    }

    // Drop zeros, including sums that cancel to zero.
    int keep = start;
    for (int i = start; i < dst; i++) {
      if (val_vec[i] != 0) {
        otu_vec[keep] = otu_vec[i];
        val_vec[keep] = val_vec[i];
        keep++;
      }
    }
    dst = keep;

    pos_vec[sam] = start;
  }

  pos_vec[n_samples] = dst;
  em->nnz            = dst;
}



//=========================================================
// A table of n_rows x n_cols, whose samples are its rows
// (margin 1) or its columns (margin 2).
//=========================================================

static ecomatrix_t* em_shell (int n_rows, int n_cols, int margin, int nnz) {
  
  ecomatrix_t *em  = (ecomatrix_t*) safe_malloc(sizeof(ecomatrix_t));
  em->n_samples    = margin == 1 ? n_rows : n_cols;
  em->n_otus       = margin == 1 ? n_cols : n_rows;
  em->nnz          = nnz;
  em->sam_vec      = NULL;
  em->pos_vec      = NULL;
  em->otu_vec      = NULL;
  em->val_vec      = NULL;
  em->clr_vec      = NULL;
  em->sample_names = NULL;
  em->sample_ids   = NULL;
  
  return em;
}


ecomatrix_t* ecomatrix_from_dense (em_values_t x, int len, int n_rows, int n_cols, int margin) {
  
  ecomatrix_t *em = em_shell(n_rows, n_cols, margin, 0);
  
  // Dense input has neither zeros nor repeats among its entries.
  assign_dense_vals(em, x, len, margin);
  return em;
}


// Can NOT assume that i and j are sorted.
ecomatrix_t* ecomatrix_from_triplets (
    em_index_t i, em_index_t j, em_values_t x, int nnz, int base,
    int n_rows, int n_cols, int margin ) {
  
  if (n_rows == MI_NA_INT || n_cols == MI_NA_INT || n_rows < 0 || n_cols < 0)
    import_error("Sparse matrix is invalid: bad `nrow` or `ncol`."); // # nocov: validate_counts() needs nrow, ncol > 0
  
  const int *i_in = index_vec(i, nnz, "i");
  const int *j_in = index_vec(j, nnz, "j");
  
  ecomatrix_t *em = em_shell(n_rows, n_cols, margin, nnz);
  
  if (margin == 1) import_triplet(em, i_in, j_in, x, base);
  else             import_triplet(em, j_in, i_in, x, base);
  
  compact_entries(em);
  return em;
}


// CAN assume that i is sorted within each column.
ecomatrix_t* ecomatrix_from_csc (
    em_index_t i, em_index_t p, em_values_t x, int nnz,
    int n_rows, int n_cols, int margin ) {
  
  // Pointers and indices become memory offsets: check them all.
  const int *i_in = index_vec(i, nnz, "i");
  check_col_ptr(p, n_cols, nnz);
  
  ecomatrix_t *em = em_shell(n_rows, n_cols, margin, nnz);
  
  if (margin == 1) {
    import_csc_by_row(em, i_in, p.v, x);
  }
  else {
    check_indices(i_in, nnz, n_rows, 0);
    em->pos_vec = (int *) p.v;    // rw_pos_vec() and rw_otu_vec()
    em->otu_vec = (int *) i_in;   // copy them first.
    assign_sparse_vals(em, x);
  }
  
  compact_entries(em);
  return em;
}


//=========================================================
// Missing abundances (mieco_core.h). mi_alloc()'s memory.
//=========================================================
unsigned char *mi_missing (const ecomatrix_t *em) {
  unsigned char *missing = NULL;
  for (int s = 0; s < em->n_samples; s++)
    for (int e = em->pos_vec[s]; e < em->pos_vec[s + 1]; e++) {
      if (!mi_isnan(em->val_vec[e])) continue;
      if (!missing) {
        missing = (unsigned char *) mi_alloc((size_t) em->n_samples, 1);
        memset(missing, MISSING_NONE, (size_t) em->n_samples);
      }
      if (mi_is_na(em->val_vec[e]))          missing[s] = MISSING_NA;
      else if (missing[s] == MISSING_NONE) missing[s] = MISSING_NAN;
    }
  return missing;
}

static double missing_value (int how) {
  return how == MISSING_NA ? MI_NA_REAL : NAN;
}

void mi_missing_samples (double *v, int n, const unsigned char *missing) {
  if (missing) for (int s = 0; s < n; s++) if (missing[s]) v[s] = missing_value(missing[s]);
}

// d: a dist object's packed triangle, with the pairs that were asked for (their
// places, from 1), or NULL for all. `shared`: 1 if `norm` took something from all the
// samples together, so that a NaN of any pair can come from another's NA; 2 if all it gives
// depends on all of them.
void mi_missing_pairs (double *d, int n, const int *pairs, int n_pairs, int shared, const unsigned char *missing) {
  if (!missing) return;
  size_t         n_dist = (size_t) n * ((size_t) n - 1) / 2, k = 0;
  unsigned char *asked  = NULL;
  int            any    = 0;
  if (pairs) {
    asked = (unsigned char *) mi_alloc(n_dist + 1, 1);
    memset(asked, 0, n_dist + 1);
    for (int p = 0; p < n_pairs; p++) asked[pairs[p] - 1] = 1;
  }
  if (shared) for (int s = 0; s < n; s++) if (missing[s] > any) any = missing[s];
  for (int i = 0; i < n - 1; i++)
    for (int j = i + 1; j < n; j++, k++) {
      if (asked && !asked[k]) continue;
      int how = missing[i] > missing[j] ? missing[i] : missing[j];
      if (any && (how || shared == 2 || mi_isnan(d[k]))) how = any;
      if (how) d[k] = missing_value(how);
    }
}
