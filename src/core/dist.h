// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The core's distribution and special functions, which every binding uses
// (R's included), so that they give the same numbers. Arguments, special
// values and rounding of whole numbers are as in R's functions of the same
// names (without `mi_`): lower_tail 0 for P(X > x), log_p for logarithms,
// NaN for parameters out of range, a missing argument's own NaN back.
//
// None has state, allocates or raises an error: threads may call them all.
// The files say what each was written from; plans/core_library.md,
// "Distributions", has their measured accuracy.

#ifndef MIECO_DIST_H
#define MIECO_DIST_H

#include "mieco_core.h"

/* --- dist_normal.c --- */
double mi_dnorm(double x, double mu, double sigma, int give_log);
double mi_pnorm(double x, double mu, double sigma, int lower_tail, int log_p);
double mi_qnorm(double p, double mu, double sigma, int lower_tail, int log_p);
double mi_plogis(double x, double location, double scale, int lower_tail, int log_p);
double mi_pcauchy(double x, double location, double scale, int lower_tail, int log_p);

/* --- dist_gamma.c --- */
double mi_pgamma(double x, double shape, double scale, int lower_tail, int log_p);
double mi_qgamma(double p, double shape, double scale, int lower_tail, int log_p);
double mi_pchisq(double x, double df, int lower_tail, int log_p);
double mi_qchisq(double p, double df, int lower_tail, int log_p);
double mi_dchisq(double x, double df, int give_log);

/* --- dist_beta.c --- */
double mi_pbeta(double x, double a, double b, int lower_tail, int log_p);
double mi_qbeta(double p, double a, double b, int lower_tail, int log_p);
double mi_pt(double x, double n, int lower_tail, int log_p);
double mi_qt(double p, double n, int lower_tail, int log_p);
double mi_df(double x, double df1, double df2, int give_log);   // The F density.
double mi_pf(double x, double df1, double df2, int lower_tail, int log_p);
double mi_qf(double p, double df1, double df2, int lower_tail, int log_p);

/* --- dist_noncentral.c --- */
// R's of the same names with `ncp`. (An infinite df or ncp: NaN, as in R, but
// for pt()'s, and pf()'s df2.)
double mi_pt_nc(double x, double n, double ncp, int lower_tail, int log_p);
double mi_pchisq_nc(double x, double df, double ncp, int lower_tail, int log_p);
double mi_pf_nc(double x, double df1, double df2, double ncp, int lower_tail, int log_p);
double mi_pbeta_nc(double x, double a, double b, double ncp, int lower_tail, int log_p);

/* --- dist_discrete.c --- */
double mi_pnbinom(double x, double size, double prob, int lower_tail, int log_p);
double mi_qnbinom(double p, double size, double prob, int lower_tail, int log_p);
double mi_pnbinom_mu(double x, double size, double mu, int lower_tail, int log_p);
double mi_qnbinom_mu(double p, double size, double mu, int lower_tail, int log_p);

// The distribution of Wilcoxon's signed rank statistic for n (at most
// MI_SIGNRANK_MAX) values. `work` is the caller's scratch, of
// mi_psignrank_wlen(n) doubles.
#define MI_SIGNRANK_MAX 60000
double mi_psignrank(double x, double n, int lower_tail, int log_p, double *work);
size_t mi_psignrank_wlen(double n);

/* --- dist_finite.c --- */
double mi_pbinom(double x, double n, double prob, int lower_tail, int log_p);
double mi_dhyper(double x, double m, double n, double k, int give_log);
double mi_phyper(double x, double m, double n, double k, int lower_tail, int log_p);
double mi_hyper_two_sided(double x, double m, double n, double k);   // fisher.test()'s p-value

// Wilcoxon's rank sum statistic W of samples of m and n without ties (m n at
// most MI_WILCOX_MAX), Kendall's number of concordant pairs of n without
// ties, and Spearman's sum of squared differences of ranks (n at most
// MI_SPEARMAN_MAX): P(X <= x), or P(X > x). `work` is scratch of as many
// doubles as the _wlen() of the same sizes.
#define MI_WILCOX_MAX   1e9
#define MI_SPEARMAN_MAX 9
double mi_pwilcox(double x, double m, double n, int lower_tail, int log_p, double *work);
size_t mi_pwilcox_wlen(double m, double n);
// For many W of the same whole m and n above 0: P(W = 0 .. u), u at most
// (m n - 1) / 2; and from them (up to min(x, m n - x - 1)) P(W <= x), or
// P(W > x), of a whole x.
void   mi_wilcox_chances(double m, double n, long u, double *work);
double mi_wilcox_tail(const double *chances, double x, double m, double n, int lower_tail, int log_p);
double mi_pkendall(double x, int n, int lower_tail, double *work);
size_t mi_pkendall_wlen(int n);
double mi_pspearman(double s, int n, int lower_tail, double *work);
size_t mi_pspearman_wlen(int n);

/* --- special_gamma.c --- */
double mi_lgammafn(double x);            // log(|gamma(x)|)
double mi_digamma(double x);
double mi_trigamma(double x);
double mi_choose(double n, double k);
double mi_lchoose(double n, double k);   // log(|choose(n, k)|)

/* --- p_adjust.c --- */
#define MI_PADJ_NONE       0
#define MI_PADJ_BONFERRONI 1
#define MI_PADJ_HOLM       2
#define MI_PADJ_HOCHBERG   3
#define MI_PADJ_HOMMEL     4
#define MI_PADJ_BH         5   // Also "fdr".
#define MI_PADJ_BY         6
int    mi_p_adjust_method(const char *name);   // One of the above, or -1.

// R's p.adjust(p, method, n). p has len values, missing ones among them; n
// is the number of comparisons, 0 for as many as there are p-values. `out`
// may be p itself; `work` is scratch of mi_p_adjust_wlen(len) doubles.
void   mi_p_adjust(const double *p, int len, int method, double n, double *out, double *work);
size_t mi_p_adjust_wlen(int len);

#endif
