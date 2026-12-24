// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The sums behind plot_ternary(): each sample's three part sums (samples
// mode), or each feature's mean relative abundance in each of three sample
// groups (features mode). Read sparsely, as an ecomatrix_t.
// Single-threaded, with every sum in the samples' and the stored values'
// order, so the results do not depend on anything but the input. Written
// from the formulas in plans/ternary_plot.md (clean room).

#include "mieco_core.h"
#include "ternary_plot.h"


//======================================================
// Each sample's sum over the features of each of the three
// parts, into out (n x 3).
//
// part: for each feature, its 0-based part (0, 1 or 2), or
//       -1 for none.
//======================================================
void ternary_sums (const ecomatrix_t *em, const int *part, double *out) {

  int n = em->n_samples;

  for (int s = 0; s < n; s++) {
    double sum[3] = {0, 0, 0};
    for (int e = em->pos_vec[s]; e < em->pos_vec[s + 1]; e++) {
      int k = part[em->otu_vec[e]];
      if (k >= 0) sum[k] += em->val_vec[e];
    }
    for (int k = 0; k < 3; k++) out[s + (size_t) n * k] = sum[k];
  }
}



//======================================================
// Each feature's mean relative abundance in
// each of three groups of samples, and over all of them.
// Each sample is closed over every feature first; samples
// whose total is not above 0 are left out.
//
// group: for each sample, its 0-based group (0, 1 or 2),
//        or -1 for none.
//
// Fills means (p x 3), overall (p), totals (n), and sizes
// (3): the samples used in each group.
//======================================================
void ternary_means (const ecomatrix_t *em, const int *group, double *means,
                    double *overall, double *totals, int *sizes) {

  int n = em->n_samples, p = em->n_otus;

  for (size_t i = 0; i < (size_t) p * 3; i++) means[i] = 0;
  for (int j = 0; j < p; j++) overall[j] = 0;
  for (int k = 0; k < 3; k++) sizes[k] = 0;

  for (int s = 0; s < n; s++) {
    double total = 0;
    for (int e = em->pos_vec[s]; e < em->pos_vec[s + 1]; e++) total += em->val_vec[e];
    totals[s] = total;
    int k = group[s];
    if (k < 0 || !(total > 0)) continue;
    sizes[k]++;
    double *col = means + (size_t) p * k;
    for (int e = em->pos_vec[s]; e < em->pos_vec[s + 1]; e++) {
      double v = em->val_vec[e] / total;
      col[em->otu_vec[e]] += v;
      overall[em->otu_vec[e]] += v;
    }
  }

  int used = sizes[0] + sizes[1] + sizes[2];
  for (int k = 0; k < 3; k++) {
    double *col = means + (size_t) p * k;
    for (int j = 0; j < p; j++) col[j] = sizes[k] ? col[j] / sizes[k] : NAN;
  }
  for (int j = 0; j < p; j++) overall[j] = used ? overall[j] / used : NAN;
}
