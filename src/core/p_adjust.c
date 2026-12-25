// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// P-values adjusted for multiple comparisons, as R's p.adjust() gives
// them, bit for bit.
//
// Written from the methods' definitions (no code was ported): Bonferroni;
// Holm (1979, Scandinavian Journal of Statistics 6:65-70); Hochberg (1988,
// Biometrika 75:800-802); Hommel (1988, Biometrika 75:383-386) by the
// algorithm in the appendix of Wright (1992, Biometrics 48:1005-1013);
// Benjamini and Hochberg (1995, JRSS B 57:289-300); Benjamini and
// Yekutieli (2001, Annals of Statistics 29:1165-1188). The order of the
// operations is the one that gave the same bits as R's results.
//
// No state, no allocation, no error: threads may call it.

#include "dist.h"

int mi_p_adjust_method (const char *name) {
  static const struct { const char *name; int code; } METHODS[] = {
    { "holm",       MI_PADJ_HOLM       }, { "hochberg", MI_PADJ_HOCHBERG },
    { "hommel",     MI_PADJ_HOMMEL     }, { "BH",       MI_PADJ_BH       },
    { "bonferroni", MI_PADJ_BONFERRONI }, { "BY",       MI_PADJ_BY       },
    { "fdr",        MI_PADJ_BH         }, { "none",     MI_PADJ_NONE     } };
  for (int k = 0; k < 8; k++)
    if (strcmp(name, METHODS[k].name) == 0) return METHODS[k].code;
  return -1;
}

// 1 + 1/2 + ... + 1/n as R adds it up: in the 64 bits of an x86 long
// double, whatever this platform's is. s + e is the sum, e below half a
// unit of s; each addition's result is rounded to 64 bits, 2^-11 of the
// unit of s.
static double harmonic (double n) {
  double s = 0, e = 0;
  for (double i = 1; i <= n; i++) {
    double x = 1 / i;
    double t = s + x, z = t - s;
    double r = (s - (t - z)) + (x - z);        // s + x = t + r exactly
    r += e;                                    // Exact: few bits.
    s = t + r;
    e = r - (s - t);
    int k;
    (void) frexp(s, &k);
    double big = ldexp(1.5, k - 64 + 52);      // Whose unit is 2^(k - 64).
    e = (e + big) - big;
  }
  return s + e;
}

size_t mi_p_adjust_wlen (int len) {
  return 4 * (size_t) len + 2;
}

// o: the indices of p's values, by increasing value (a merge sort).
static void order_values (const double *p, int *o, int *buf, int m) {
  for (int w = 1; w < m; w = w > m / 2 ? m : 2 * w) {
    for (int lo = 0; lo < m; lo += 2 * w) {
      int mid = m - lo > w ? lo + w : m, hi = m - mid > w ? mid + w : m;
      int i = lo, j = mid, k = lo;
      while (i < mid && j < hi) buf[k++] = p[o[j]] < p[o[i]] ? o[j++] : o[i++];
      while (i < mid) buf[k++] = o[i++];
      while (j < hi)  buf[k++] = o[j++];
      if (hi == m) break;
    }
    memcpy(o, buf, (size_t) m * sizeof(int));
  }
}

// q (m values, increasing) and n - m ones after them.
static void hommel (double *q, int m, double n, double *a, double *c) {
  for (int i = 0; i < m; i++) a[i] = q[i];
  double pad = 1;                              // The ones' share of the minimum.
  for (double k = n; k >= 2; k--) {            // Of the k largest.
    double lo = n - k;                         // The first of them (from 0).
    double cmin = INFINITY;
    if (n > m) {
      // k * 1 / (k + i - n), i from 1, is smallest at i = n: 1.
      cmin = pad;
    }
    for (int i = lo < m ? (int) lo : m; i < m; i++) {
      double v = k * q[i] / (k + (i + 1) - n);
      if (v < cmin) cmin = v;
    }
    for (int i = 0; i < m; i++) {
      double v = cmin;
      if (i < lo && k * q[i] < v) v = k * q[i];
      if (v > a[i]) a[i] = v;
    }
  }
  for (int i = 0; i < m; i++) c[i] = a[i] > q[i] ? a[i] : q[i];
}

void mi_p_adjust (const double *p, int len, int method, double n, double *out, double *work) {
  double *q = work, *a = work + len;
  int    *o = (int *) (work + 2 * (size_t) len), *buf = o + len;
  int     m = 0;
  for (int i = 0; i < len; i++) {
    if (mi_isnan(p[i])) continue;
    o[m++] = i;
  }
  if (!(n > 0)) n = m;
  if (n <= 1 || method == MI_PADJ_NONE || m == 0) {
    if (out != p) memcpy(out, p, (size_t) len * sizeof(double));
    return;
  }
  order_values(p, o, buf, m);
  for (int i = 0; i < m; i++) q[i] = p[o[i]];

  double run;
  switch (n == 2 && method == MI_PADJ_HOMMEL ? MI_PADJ_HOCHBERG : method) {
    case MI_PADJ_BONFERRONI:
      for (int i = 0; i < m; i++) a[i] = n * q[i];
      break;
    case MI_PADJ_HOLM:
      run = -INFINITY;
      for (int i = 0; i < m; i++) {
        double v = (n - i) * q[i];
        if (v > run) run = v;
        a[i] = run;
      }
      break;
    case MI_PADJ_HOMMEL:
      hommel(q, m, n, a, a);
      break;
    default: {                                 // Step-up: from the largest.
      double h = method == MI_PADJ_BY ? harmonic(n) : 1;
      run = INFINITY;
      for (int i = m - 1; i >= 0; i--) {
        double v = method == MI_PADJ_BH ? n / (i + 1) * q[i]
                 : method == MI_PADJ_BY ? h * n / (i + 1) * q[i]
                 :                        (n - i) * q[i];
        if (v < run) run = v;
        a[i] = run;
      }
    }
  }
  if (out != p) memcpy(out, p, (size_t) len * sizeof(double));   // The missing ones.
  for (int i = 0; i < m; i++) out[o[i]] = a[i] < 1 ? a[i] : 1;
}
