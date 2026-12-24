// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit

#include "mieco_core.h"
#include "rarefy.h"

static uint32_t *target_vec; // One per sample, or one for all.
static int       n_targets;
static uint64_t  seed;
static int       margin;
static int      *sam_vec;
static int      *pos_vec;
static double   *val_vec;
static double   *res_vec;
static int       n_sams;
static int       n_otus;
static int       n_vals;
static uint32_t *depth_vec;
static int       sam_offset; // 1 where the sample indices are 1-based (slam).


#define TARGET(sam) target_vec[(n_targets == 1) ? 0 : (sam)]


typedef struct {
  uint32_t tried;
  uint32_t kept;
  pcg32_random_t rng;
} knuth_t;



/*
 * Functions for base matrix and dgeMatrix
 * 
 * Traversing a matrix by row (margin == 1) or by
 * column (margin == 2) is handled by the
 * rarefy_dense function by changing the otu_step
 * and sam_step variables.
 * 
 */

static void *rarefy_dense(void *arg) {
  
  int thread_i  = ((worker_t *)arg)->i;
  int n_threads = ((worker_t *)arg)->n;
  
  // Offsets into the table, which can pass 2^31 cells: size_t.
  size_t  otu_step    = (margin == 1) ? (size_t) n_sams : 1;
  size_t  sam_step    = (margin == 1) ? 1 : (size_t) n_otus;
  size_t  thread_step = (size_t) n_threads * sam_step;
  double *val_begin   = val_vec + (size_t) thread_i * sam_step;
  double *res_begin   = res_vec + (size_t) thread_i * sam_step;
  
  for (int sam = thread_i; sam < n_sams; sam += n_threads) {
    
    uint32_t depth  = depth_vec[sam];
    uint32_t target = TARGET(sam);
    
    // Sample can be be rarefied.
    if (depth > target) {
      
      // Seed the PRNG for this sample.
      pcg32_random_t rng;
      pcg32_srandom_r(&rng, seed, sam);
      
      double *val = val_begin; // Current # of observations
      double *res = res_begin; // Rarefied # of observations
      
      // Knuth algorithm for choosing target seqs from depth.
      uint32_t tried = 0, kept = 0;
      for (int otu = 0; otu < n_otus; otu++) {
        *res = 0;                
        
        for (int seq = 0; seq < *val && kept < target; seq++) {
          
          uint32_t not_tried  = depth - tried;
          uint32_t still_need = target - kept;
          uint32_t rand_int   = pcg32_random_r(&rng);
          
          if (rand_int % not_tried < still_need) {
            (*res)++; // retain this observation
            kept++;
          }
          
          tried++;
        }
        
        val += otu_step;
        res += otu_step;
      }
    }
    
    res_begin += thread_step;
    val_begin += thread_step;
  }
  
  return NULL;
}

static pthread_func_t setup_dense(void) {
  
  depth_vec = (uint32_t*) safe_malloc(n_sams * sizeof(uint32_t));
  memset(depth_vec, 0, n_sams * sizeof(uint32_t));
  
  if (margin == 1) {
    
    for (int sam = 0; sam < n_sams; sam++) {
      
      double  depth = 0;
      double *val   = val_vec + sam;
      
      for (int otu = 0; otu < n_otus; otu++) {
        depth += *val;
        val   += n_sams;
      }
      
      depth_vec[sam] = (uint32_t) depth;
    }
  }
  
  else {
    
    for (int sam = 0; sam < n_sams; sam++) {
      
      double  depth     = 0;
      double *val_begin = val_vec + ((size_t) sam * n_otus);
      
      for (int otu = 0; otu < n_otus; otu++) {
        depth += val_begin[otu];
      }
      
      depth_vec[sam] = (uint32_t) depth;
    }
  }
  
  return rarefy_dense;
}




/*
 * Functions for slam, dgTMatrix, and margin 1 dgCMatrix
 * 
 */

static knuth_t *rarefy_triplet_knuth_vec;

static void *rarefy_triplet(void *arg) {
  
  int      thread_i  = ((worker_t *)arg)->i;
  int      n_threads = ((worker_t *)arg)->n;
  knuth_t *knuth_vec = rarefy_triplet_knuth_vec;
  
  // Initialize RNGs for this thread's samples. Each sample's stream is its
  // 0-based position, as for every other class, so that slam input draws
  // the same observations as the same table in any other class.
  for (uint64_t sam = thread_i; sam < n_sams; sam += n_threads) {
    knuth_vec[sam].tried = 0;
    knuth_vec[sam].kept  = 0;
    if (sam >= (uint64_t) sam_offset)
      pcg32_srandom_r(&(knuth_vec[sam].rng), seed, sam - sam_offset);
  }
  
  // Iterate over all tuples (sam,otu,val though otu is ignored).
  // Cannot assume any particular ordering.
  for (int i = 0; i < n_vals; i++) {
    
    int sam = sam_vec[i]; // Sample index
    
    // Only work on samples assigned to this thread.
    if (sam % n_threads == thread_i) {
      
      knuth_t  *knuth = &knuth_vec[sam]; // Tracks: tried, kept, and rng.
      uint32_t  depth  = depth_vec[sam];  // Total observations in sample
      uint32_t  target = TARGET(sam);     // Observations to keep
      double    val   = val_vec[i];      // Current OTU # of observations
      double   *res   = res_vec + i;     // Rarefied OTU # of observations
      
      // Sample can be be rarefied.
      if (depth > target) {
        *res = 0;
        
        // Knuth algorithm for choosing target seqs from depth.
        for (int seq = 0; seq < val && knuth->kept < target; seq++) {
          
          uint32_t not_tried  = depth - knuth->tried;
          uint32_t still_need = target - knuth->kept;
          uint32_t rand_int   = pcg32_random_r(&(knuth->rng));
          
          if (rand_int % not_tried < still_need) {
            (*res)++; // retain this observation
            knuth->kept++;
          }
          
          knuth->tried++;
        }
      }
      
    }
  }
  
  return NULL;
}

static pthread_func_t setup_triplet(void) {
  
  rarefy_triplet_knuth_vec = (knuth_t*)  safe_malloc(n_sams * sizeof(knuth_t));
  depth_vec                = (uint32_t*) safe_malloc(n_sams * sizeof(uint32_t));
  
  // Use a single pass to sum all samples' depths
  memset(depth_vec, 0, n_sams * sizeof(uint32_t));
  for (int i = 0; i < n_vals; i++) {
    depth_vec[sam_vec[i]] += (uint32_t) val_vec[i];
  }
  
  return rarefy_triplet;
}




/*
 * Functions for compressed tables, by sample (margin 2 dgCMatrix)
 * 
 */

static void *rarefy_compressed (void *arg) {
  
  int thread_i  = ((worker_t *)arg)->i;
  int n_threads = ((worker_t *)arg)->n;
  
  for (int sam = thread_i; sam < n_sams; sam += n_threads) {
    
    uint32_t depth     = depth_vec[sam];
    uint32_t target    = TARGET(sam);
    int      pos_begin = pos_vec[sam];
    int      pos_end   = pos_vec[sam + 1];
    
    
    // Sample can be be rarefied.
    if (depth > target) {
      
      // Seed the PRNG for this sample.
      pcg32_random_t rng;
      pcg32_srandom_r(&rng, seed, sam);
      
      // Knuth algorithm for choosing target seqs from depth.
      uint32_t tried = 0, kept = 0; // These are local to the sample
      for (int pos = pos_begin; pos < pos_end; pos++) {
        
        double  val = val_vec[pos];  // Current # of observations
        double *res = res_vec + pos; // Rarefied # of observations
        
        *res = 0;
        for (uint32_t seq = 0; seq < val && kept < target; seq++) {
          
          uint32_t not_tried  = depth - tried;
          uint32_t still_need = target - kept;
          uint32_t rand_int   = pcg32_random_r(&rng);
          
          if (rand_int % not_tried < still_need) {
            (*res)++;
            kept++;
          }
          
          tried++;
        }
      }
    }
    
  }
  
  return NULL;
}

static pthread_func_t setup_compressed(void) {
  
  depth_vec = (uint32_t*) safe_malloc(n_sams * sizeof(uint32_t));
  for (int sam = 0; sam < n_sams; sam++) {
    depth_vec[sam] = 0;
    int pos_begin = pos_vec[sam];
    int pos_end   = pos_vec[sam + 1];
    for (int i = pos_begin; i < pos_end; i++)
      depth_vec[sam] += (uint32_t) val_vec[i];
  }
  
  return rarefy_compressed;
}




/*
 * The kernel's entry points, one per layout of table.
 * 
 * target:    the depth to rarefy to: one for every sample (n_target 1), or
 *            one per sample.
 * val, res:  the table's values, and the rarefied ones: res starts as a
 *            copy of val, and only the samples deeper than their target are
 *            written.
 * 
 * Their memory is safe_malloc()'s: the caller's free_all() frees it.
 * 
 */

static void set_targets(uint32_t *target, int n_target, uint64_t seed_) {
  target_vec = target;
  n_targets  = n_target;
  seed       = seed_;
  sam_offset = 0;
}


// A dense table: samples in rows for margin 1, in columns for margin 2.
void rarefy_matrix(
    uint32_t *target, int n_target, uint64_t seed_, int margin_, double *val,
    double *res, int n_samples, int n_features, int n_threads ) {
  
  set_targets(target, n_target, seed_);
  margin  = margin_;
  val_vec = val;
  res_vec = res;
  n_sams  = n_samples;
  n_otus  = n_features;
  
  pthread_func_t rarefy_func = setup_dense();
  run_parallel(rarefy_func, n_threads, n_sams);
}


// (sample, value) pairs in any order; base: the first sample's index, 0 or 1.
void rarefy_triplets(
    uint32_t *target, int n_target, uint64_t seed_, int base, int *sam,
    double *val, double *res, int n_values, int n_samples, int n_threads ) {
  
  set_targets(target, n_target, seed_);
  sam_vec = sam;
  val_vec = val;
  res_vec = res;
  n_vals  = n_values;
  n_sams  = n_samples;
  
  // With 1-based indices sample k is at index k, and index 0 is
  // an empty sample that is never rarefied.
  if (base == 1) {
    sam_offset = 1;
    n_sams     = n_samples + 1;
  }
  
  pthread_func_t rarefy_func = setup_triplet();
  
  if (base == 1 && n_targets > 1) {
    uint32_t *shifted = (uint32_t*) safe_malloc(n_sams * sizeof(uint32_t));
    shifted[0] = 0;
    for (int i = 1; i < n_sams; i++) shifted[i] = target_vec[i - 1];
    target_vec = shifted;
    n_targets  = n_sams;
  }
  
  run_parallel(rarefy_func, n_threads, n_sams);
}


// Sample s's values are val[pos[s] .. pos[s + 1] - 1].
void rarefy_by_sample(
    uint32_t *target, int n_target, uint64_t seed_, int *pos, double *val,
    double *res, int n_samples, int n_threads ) {
  
  set_targets(target, n_target, seed_);
  pos_vec = pos;
  val_vec = val;
  res_vec = res;
  n_sams  = n_samples;
  
  pthread_func_t rarefy_func = setup_compressed();
  run_parallel(rarefy_func, n_threads, n_sams);
}



/*
 * Removing the explicit zeros that rarefying leaves in a sparse table.
 * 
 */

int count_nonzero(const double *v, int n_all) {
    int nnz_new = 0;
    for (int k = 0; k < n_all; k++) {
        if (v[k] != 0.0) nnz_new++;
    }
    return nnz_new;
}


// The entries (i, j, v) that aren't 0, into new_*, of count_nonzero() each.
void compact_triplets(
    const int *i, const int *j, const double *v, int n_all,
    int *new_i, int *new_j, double *new_v ) {
    
    int idx = 0;
    for (int k = 0; k < n_all; k++) {
        if (v[k] != 0.0) {
            new_v[idx] = v[k];
            new_i[idx] = i[k];
            new_j[idx] = j[k];
            idx++;
        }
    }
}


// The same for a column-compressed table (0-based row i, value x); its
// column pointers p (ncol + 1) are updated in place.
void compact_columns(
    int *p, const int *i, const double *x, int ncol, int *new_i, double *new_x ) {
    
    // We must be careful updating 'p' in-place because it defines 
    // the boundaries of the data we are currently reading.
    
    int write_idx = 0;
    int col_start = p[0]; // Always 0
    
    for (int col = 0; col < ncol; col++) {
        int col_end = p[col + 1]; // Save old end before overwriting

        for (int k = col_start; k < col_end; k++) {
            if (x[k] != 0.0) {
                new_x[write_idx] = x[k];
                new_i[write_idx] = i[k];
                write_idx++;
            }
        }
        
        // Update p for the *next* column boundary
        p[col + 1] = write_idx; 
        
        // Move to next column
        col_start = col_end; 
    }
}
