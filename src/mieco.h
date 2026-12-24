// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What the R binding's C adds to the core's header (core/mieco_core.h):
// R's own headers, and the declarations that take or give R's objects.
// A file that includes this one is glue, or is not yet split into its
// kernel (src/core/) and its glue (plans/core_library.md).

#ifndef MIECO_H
#define MIECO_H

// First: its pragma against fused multiply-adds must come before any
// #include, so that inline functions from headers are compiled the same
// way.
#include "mieco_core.h"

#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h> // R_registerRoutines, R_useDynamicSymbols

// The core's name for what the files not yet split still call by R's.
#define user_interrupted mi_interrupted

/* --- r_hooks.c --- */
// Points the core's hooks at R: memory from R_alloc(), errors as R's
// errors, interrupts as R's. Called when the package is loaded.
void init_r_hooks(void);

// ecomatrix data structure
typedef struct {
  int     n_samples;
  int     n_otus;
  int     nnz;
  int    *sam_vec;
  int    *pos_vec;
  int    *otu_vec;
  double *val_vec;
  double *clr_vec;
  SEXP    sexp_sample_names;
} ecomatrix_t;

ecomatrix_t* new_ecomatrix(SEXP sexp_matrix, SEXP sexp_margin);
double* rw_val_vec(ecomatrix_t *em);
double* rw_clr_vec(ecomatrix_t *em);
ecotree_t* new_ecotree(SEXP sexp_phylo_tree);
SEXP get(SEXP, const char *);
NORET void mieco_input_error(const char *arg, const char *sample, const char *fmt, ...);
void set(SEXP, const char *, SEXP);
void perm_source_init(perm_source_t *ps, int n, SEXP sexp_perms, SEXP sexp_strata, int seed);
void normalize(ecomatrix_t *em, int norm, int n_threads, double pseudocount_,
               const int *use);
void sf_compute(ecomatrix_t *em, int norm, int n_threads, const int *use,
                double *sf, sf_info_t *info);
void da_table_init(SEXP sexp_counts, SEXP sexp_margin, int norm, double pc,
                   int n_threads, da_table_t *t);
void          ysrc_init(SEXP sexp_Y, int n_threads, ysrc_t *s);
void lim_prepare(SEXP sexp_counts, SEXP sexp_margin, int norm, const double *Xd,
                 int P, int filter, int n_thr, lim_prep_t *pp);
SEXP rpca_core(int n, int m, int *rpos, int *ridx, double *rval,
               int r, int max_iter, double tol, int want_dm, int debug,
               double step, int n_threads, const char *no_var);
SEXP rpca_list_append(SEXP x, const char **names, SEXP *vals, int k);
SEXP   rpca_dist(const double *U, int n, int r, int n_threads);
double pca_table_init(SEXP counts, SEXP margin, int norm, double pseudocount,
                      int scale, int n_threads, pca_table_t *t);
void   spls_project(const ecomatrix_t *em, const double *mu, const double *w,
                    const double *Ws, int p, int k, double *out, double *a);
double        cca_table_init(SEXP counts, SEXP margin, int n_threads, int *n,
                             int *p, int **empty);
double        cca_table_init_down(SEXP counts, SEXP margin, int n_threads, int *n,
                                  int *p, int **empty, int downweight, double **down);
void nw_build(nw_graph_t *g, int n, SEXP sexp_from, SEXP sexp_to, SEXP sexp_val);
SEXP C_stop_thread_pool(void);

#endif
