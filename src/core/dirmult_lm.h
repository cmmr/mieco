// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/dirmult_lm.c gives its bindings (R's: src/dirmult_lm.c).

#ifndef MIECO_DIRMULT_LM_H
#define MIECO_DIRMULT_LM_H

#include "mieco_core.h"

// What dirmult_lm() reads.
typedef struct {
  int           n, D;            // the table, by sample: samples, features, and
  const int    *pos, *otu;       //   its values as ecomatrix_t's, in memory
  const double *val;             //   that an error or an interrupt frees
  double        pc;              // pseudocount
  int           n_draws;
  const double *X;               // n x P: the design (full rank)
  int           P;
  int           se_type;         // 0 classical, 1 HC0, 2 HC3
  int           mode;            // 0 clr, 1 tss, 2 load, 3 given scale
  double        gam;             // gamma (clr, tss), in log2 units
  const double *mu;              // log2 load per sample (load), or NULL
  const double *lsd;             // load_sd per sample (load), or NULL
  const int    *groups;          // 1-based random-intercept groups, or NULL
  int           seed;
  const double *given;           // NULL, or n x D x n_draws Gamma draws
  const double *gscale;          // NULL, or n x n_draws log2 scales (mode 3)

  // The adjusted p-values of the D p-values p, into out; or NULL for none.
  // Called on the main thread only, with padj_ctx.
  void        (*padj)(const double *p, int D, double *out, void *ctx);
  void         *padj_ctx;
} dirmult_lm_args_t;

// Where its results go: the caller's memory.
typedef struct {
  double *estimate, *se, *df, *p_value, *p_adjusted;   // P x D
  double *resid_sd, *mean;                             // D
  // NULL, or each draw's: estimate, se, df, tails (P x D x n_draws), scale
  // (n x n_draws, log2: Y - log2 comp) and shift (P or, mode 2, n x n_draws:
  // L, or the load's normal deviates times load_sd).
  double *d_estimate, *d_se, *d_df, *d_p_lower, *d_p_upper, *d_scale, *d_shift;
} dirmult_lm_t;

void dirmult_lm (const dirmult_lm_args_t *a, int n_thr, const dirmult_lm_t *out);

#endif
