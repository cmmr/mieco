// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The tests of the coefficients of many linear and mixed models at once: what
// lm_tests.c's kernel gives its bindings, and lm_model.c.

#ifndef MIECO_LM_TESTS_H
#define MIECO_LM_TESTS_H

#include "mieco_core.h"

// Of a contrast `l` of the p coefficients, for each of m models: l'b, from the
// coefficients b (m x p); and l'A l, from their matrices A (m x p x p). Only
// the coefficients that l uses enter: another that is NaN (aliased) does not
// make these so.
void lm_along(const double *l, int m, int p, const double *b, double *out);
void lm_quad(const double *l, int m, int p, const double *A, double *out);

// The degrees of freedom of the t-test of l'b in mixed models: Satterthwaite's,
// from v = l'V l, dV and A (alpha_lmm_fits()'s dvdt and amat) and sigma; and
// Kenward and Roger's, from lmm_slopes()'s Phi, P (m x p x p x K) and W
// (m x K x K).
void lm_satterthwaite_df(const double *l, int m, int p, const double *v, const double *dV, const double *A, const double *sigma, double *out);
void lm_kenward_df(const double *l, int m, int p, const double *Phi, const double *P, int K, const double *W, double *out);

// Tests of the contrasts L b = 0 (L is l x p) of one model, whose matrices
// are p x p: out gets F and its denominator degrees of freedom. `work` has
// lm_test_wlen() doubles, `iwork` 2 max(l, p). The Wald test's chi-square
// is returned.
size_t lm_test_wlen(int l, int p, int K);   // K: 0 but for lm_ftest_kr()
void   lm_ftest(const double *L, int l, int p, const double *b, const double *V, const double *dV, const double *A, double sigma,
                double *work, double *out);
void   lm_ftest_kr(const double *L, int l, int p, const double *b, const double *Phi, const double *PhiA, const double *P, int K,
                   const double *W, double *work, int *iwork, double *out);
double lm_wald(const double *L, int l, int p, const double *b, const double *V, double *work, int *iwork);

#endif
