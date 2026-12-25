// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/sourcetracker.c gives its bindings (R's: src/r_sourcetracker.c).

#ifndef MIECO_SOURCETRACKER_H
#define MIECO_SOURCETRACKER_H

#include "mieco_core.h"

void st_collapse (const ecomatrix_t *em, const int *env, int E, double *res);

typedef struct {
  const ecomatrix_t *em;       // the table of the sinks, or NULL with loo;
                               // free_all() frees it once read
  const int *sink_rows;        // n_sinks: their rows of em (0-based)
  int        n_sinks;
  int        E, F;             // environments (sources), features
  int        depth;            // rarefaction depths of the sources and sinks;
  int        sink_depth;       //   0 for none
  double     alpha1, alpha2, beta;
  int        n_restarts;
  const int *pass_rec;         // n_passes: 1 if a draw is taken after the pass
  int        n_passes;
  int        loo;              // 1: each source is a sink, the others its sources
  int        seed;
} sourcetracker_in_t;

// Where the results go: the caller's memory. V: E states with loo, else E + 1;
// n_sinks: E with loo.
typedef struct {
  int     *draws;      // V x (n_restarts x draws) x n_sinks counts of reads per
                       // state, restart by restart
  double **features;   // NULL, or per sink the V x F reads per state and
                       // feature, summed over the draws
  double  *sinks;      // NULL, or the rarefied sinks, n_sinks x F
} sourcetracker_t;

void sourcetracker (const sourcetracker_in_t *in, int n_thr, double *src, const sourcetracker_t *out);
void st_cond_prob (
    const double *src, int E, int F, double alpha1, double a2, double beta,
    double n, int xi, double m_xiV, double m_V, const int *c, double *res );

#endif
