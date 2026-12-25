// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/metagenomeseq.c gives its bindings (R's: src/r_metagenomeseq.c).

#ifndef MIECO_METAGENOMESEQ_H
#define MIECO_METAGENOMESEQ_H

#include "mieco_core.h"

// Where metagenomeseq_ffm()'s results go: vectors of the caller's (D
// features), numbers, and per-sample vectors that it allocates (mi_alloc()).
typedef struct {
  double *log_fc, *se, *adj_factor;             // D
  int    *n_pos;                                // D x 2
  double *mean_log;                             // D
  int    *exclude, *zero_exclude, *fallback;    // D
  double *fitln, *fitzero;                      // D x 4, D x 5
  int    *glm_warn;                             // D
  double  smode_pos, smode_zero, tau_pos, tau_zero, df_prior, s2_prior;
  double  fb_df_prior, fb_s2_prior, quantile;
  int     flags;
  int     n;                                    // samples in use
  double *size_factors, *norm_factors, *scaling; // n
} mgs_ffm_t;

// Where metagenomeseq_zig()'s go: the caller's vectors, and z (mi_alloc()).
typedef struct {
  double *coef, *sdu;                           // D x P
  double *sigma, *df, *amean, *n_effective;     // D
  int    *active;                               // D
  double *nll;                                  // D
  double *zero_coef;                            // 2
  double *lib_size;                             // n
  double  zero_sigma;
  int     n_iters;
  double *z;                                    // n x D
} mgs_zig_t;

void metagenomeseq_ffm (
    ecomatrix_t *em, int norm, const int *use, const double *x,
    int shrink_pos, int shrink_zero, const double *v_given, int n_thr,
    mgs_ffm_t *out );
void metagenomeseq_zig (
    const ecomatrix_t *em, const char **names, const double *X, int P,
    int df_modified, int max_iters, double tol, int n_thr, mgs_zig_t *out );

// The mode of a Gaussian kernel density estimate of x, and its bandwidth.
double mgs_density_mode (const double *x, int n, double *bw_out);

#endif
